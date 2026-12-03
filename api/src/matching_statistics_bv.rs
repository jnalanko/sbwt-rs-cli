//! Matching statistics with the suffix group marks of the SBWT ([Sufgroups]) instead of the LCS
//! array: [MatchingStatisticsBvIndex].

use std::ops::Range;

use crate::kmer_lookup_index::{table_index, Sufgroups};
use crate::sbwt::SbwtIndex;
use crate::subsetseq::SubsetSeq;
use crate::util::ACGT_TO_0123;

/// Number of queries searched together in lockstep by
/// [MatchingStatisticsBvIndex::matching_statistics_batched_with].
const MS_BV_SLOTS: usize = 32;

/// Computes matching statistics with the (k-1)-suffix group marks of the SBWT ([Sufgroups])
/// instead of an LCS array: the same values as [crate::MatchingStatisticsIndex] with the LCS
/// array, for each position i of a query the length d of the longest suffix of
/// `query[i-k+1..=i]` that is found in the index, and the colexicographic interval of that
/// match.
///
/// The suffix group marks give the suffix group of a k-mer, i.e. a contraction from length k to k - 1 only,
/// so a match shorter than k cannot be shortened from the left as with the LCS array
/// ([crate::ContractLeft]). The search goes forward from start positions instead (a "restart
/// search"): a search from start `s` extends `query[s..]` one character at a time, and the match
/// ending at position `e` is that of the first start whose search reaches `e` (every substring of
/// a substring in the index is in the index, so later starts give shorter matches). After a
/// k-mer is found, the k-mer at the next start is its (k-1)-suffix extended by one character:
/// first extended directly from the k-mer (in the SBWT the outgoing edges of a suffix group are
/// stored at one of its k-mers only), and only if that fails from its suffix group, found with
/// the suffix group marks. Otherwise the search restarts at the next start, from the prefix lookup table of
/// the index when no position within its first p characters still needs a result.
///
/// The queries are searched 32 at a time in lockstep (one per slot), with prefetching
/// ([MatchingStatisticsBvIndex::matching_statistics_batched_with]): give it many queries at once.
/// A one-orientation index is searched in both orientations
/// ([MatchingStatisticsBvIndex::matching_statistics_batched_oriented_with]).
/// The Copy trait is implemented because this struct contains only references to components of the
/// index, so it can be copied around cheaply.
#[derive(Clone, Copy, Eq, PartialEq, Debug)]
pub struct MatchingStatisticsBvIndex<'a, SS: SubsetSeq> {
    pub sbwt: &'a SbwtIndex<SS>,
    pub sufgroups: &'a Sufgroups,
    /// Whether a query is searched in both orientations, as in [crate::MatchingStatisticsIndex]:
    /// set for a one-orientation index ([SbwtIndex::rev_comp_property] Disjoint), or with
    /// [MatchingStatisticsBvIndex::both_orientations].
    pub canonical: bool,
    pub n: usize, // The empty string has colex range [0,n)
    pub k: usize, // Maximum length of a match
}

impl<'a, SS: SubsetSeq> MatchingStatisticsBvIndex<'a, SS> {

    /// Create a new matching statistics index from an SBWT index and its suffix group marks.
    /// [MatchingStatisticsBvIndex::canonical] is taken from [SbwtIndex::rev_comp_property]
    /// (Disjoint). Panics if the suffix group marks do not have one mark per node of the SBWT.
    pub fn new(sbwt: &'a SbwtIndex<SS>, sufgroups: &'a Sufgroups) -> Self {
        assert_eq!(sufgroups.len(), sbwt.n_sets(), "the suffix-group bit vector does not belong to the SBWT");
        let canonical = sbwt.rev_comp_property() == crate::RevCompProperty::Disjoint;
        MatchingStatisticsBvIndex{sbwt, sufgroups, canonical, n: sbwt.n_sets(), k: sbwt.k()}
    }

    /// Search both orientations of each query, as [crate::MatchingStatisticsIndex::both_orientations].
    pub fn both_orientations(mut self) -> Self {
        self.canonical = true;
        self
    }

    pub fn k(&self) -> usize {
        self.k
    }

    pub fn sbwt_len(&self) -> usize {
        self.n
    }

    /// The matching statistics of every query of `queries`: result `r` is that of `queries[r]`,
    /// the same as [crate::MatchingStatisticsIndex::matching_statistics_batched] with the LCS
    /// array. See [MatchingStatisticsBvIndex::matching_statistics_batched_with].
    pub fn matching_statistics_batched(&self, queries: &[&[u8]]) -> Vec<Vec<(usize, Range<usize>)>> {
        let mut results: Vec<Vec<(usize, Range<usize>)>> = queries.iter().map(|q| Vec::with_capacity(q.len())).collect();
        self.matching_statistics_batched_with(queries, |r, _, d, interval| results[r].push((d, interval.clone())));
        results
    }

    /// The matching statistics of every query of `queries` with the orientation of each interval,
    /// the same as [crate::MatchingStatisticsIndex::matching_statistics_batched_oriented_with]
    /// with the LCS array: each query's results in the order of its positions, the queries one
    /// after another; without [MatchingStatisticsBvIndex::canonical], `reverse` is always false.
    ///
    /// With [MatchingStatisticsBvIndex::canonical], a query Q and its reverse complement R are
    /// searched, 32 of each at a time. The reverse complement of a match ending at position `i` of
    /// Q starts at position `|Q| - 1 - i` of R, so it is the longest match starting there: the
    /// search of R gives it, with its interval, at the moment it leaves that start (the suffix group marks
    /// cannot shorten a match below k - 1, as the LCS array does). The matches starting after the
    /// last start the search was at end at the end of R; those are searched on their own, only
    /// where they are longer than the forward match. As with the LCS array, the longer of the two
    /// is reported, the forward one if they are as long.
    pub fn matching_statistics_batched_oriented_with(&self, queries: &[&[u8]], mut on_result: impl FnMut(usize, usize, usize, &Range<usize>, bool)) {
        if !self.canonical {
            // The batched search, MS_BV_SLOTS queries at a time, each group's results in query order
            for (b, group) in queries.chunks(MS_BV_SLOTS).enumerate() {
                let base = b * MS_BV_SLOTS;
                let mut results: Vec<Vec<(usize, Range<usize>)>> = group.iter().map(|q| Vec::with_capacity(q.len())).collect();
                self.batched_core::<false>(group, |q, _, d, interval| results[q].push((d, interval.clone())), |_, _, _, _| {});
                for (q, result) in results.iter().enumerate() {
                    for (i, (d, interval)) in result.iter().enumerate() {
                        on_result(base + q, i, *d, interval, false);
                    }
                }
            }
            return;
        }
        for (b, group) in queries.chunks(MS_BV_SLOTS).enumerate() {
            let base = b * MS_BV_SLOTS;
            let rcs: Vec<Vec<u8>> = group.iter().map(|q| {
                let mut rc = q.to_vec();
                crate::util::reverse_complement_in_place(&mut rc);
                rc
            }).collect();
            let rc_slices: Vec<&[u8]> = rcs.iter().map(|rc| rc.as_slice()).collect();
            let mut forward: Vec<Vec<(usize, Range<usize>)>> = group.iter().map(|q| Vec::with_capacity(q.len())).collect();
            self.batched_core::<false>(group, |q, _, d, interval| forward[q].push((d, interval.clone())), |_, _, _, _| {});
            // The longest match starting at each position of the reverse complement, where known
            let mut from_start: Vec<Vec<Option<(usize, Range<usize>)>>> = rcs.iter().map(|rc| vec![None; rc.len()]).collect();
            self.batched_core::<true>(&rc_slices, |_, _, _, _| {}, |q, s, l, interval| from_start[q][s] = Some((l, interval.clone())));
            for r in 0..group.len() {
                let m = group[r].len();
                for (i, (d, interval)) in forward[r].iter().enumerate() {
                    let s = m - 1 - i;
                    let searched;
                    let (l, rc_interval) = match &from_start[r][s] {
                        Some((l, rc_interval)) => (*l, rc_interval),
                        // Not given by the search: it is at most m - s long
                        None if m - s > *d => {
                            searched = self.longest_from(&rcs[r], s);
                            (searched.0, &searched.1)
                        }
                        None => (0, interval),
                    };
                    if l > *d {
                        on_result(base + r, i, l, rc_interval, true);
                    } else {
                        on_result(base + r, i, *d, interval, false);
                    }
                }
            }
        }
    }

    // The longest match starting at position s of read (at most k) and its interval, searched
    // from the empty match.
    #[allow(non_snake_case)]
    fn longest_from(&self, read: &[u8], s: usize) -> (usize, Range<usize>) {
        let (mut l, mut I) = (0, 0..self.n);
        while l < self.k && s + l < read.len() {
            let c = ACGT_TO_0123[read[s + l] as usize] as usize;
            if c >= 4 {
                break;
            }
            let J = self.sbwt.lf_step_interval(&I, c);
            if J.is_empty() {
                break;
            }
            (l, I) = (l + 1, J);
        }
        (l, I)
    }

    /// The matching statistics of every query of `queries`, the same values as
    /// [crate::MatchingStatisticsIndex::matching_statistics] with the LCS array, given to
    /// `on_result(query, position, match_len, interval)` as they are found: for each query in the
    /// order of its positions, but the queries interleaved.
    ///
    /// The queries are searched 32 at a time in lockstep: in each round, every unfinished query
    /// does one step and prefetches the memory of its next one, so that the memory accesses of
    /// different queries overlap. The steps of a query are:
    /// - continuation (the k-mer at the previous start was found): one extension directly from
    ///   that k-mer; prefetched: the rank data at the k-mer;
    /// - group (the direct extension failed): the suffix group of the k-mer and one extension
    ///   from it; prefetched: the suffix group marks around the k-mer;
    /// - restart: the prefix lookup table entry of the p-mer at the start (if the table may be
    ///   used, else the empty match); prefetched: the entry;
    /// - search step: one extension of the current match; prefetched: the rank data at both ends
    ///   of the interval for the next character.
    ///
    /// No length bound. With [MatchingStatisticsBvIndex::canonical], the matching statistics in
    /// both orientations ([MatchingStatisticsBvIndex::matching_statistics_batched_oriented_with],
    /// without the orientations), each query's results in order, the queries one after another.
    pub fn matching_statistics_batched_with(&self, queries: &[&[u8]], mut on_result: impl FnMut(usize, usize, usize, &Range<usize>)) {
        if self.canonical {
            self.matching_statistics_batched_oriented_with(queries, |r, i, d, interval, _| on_result(r, i, d, interval));
            return;
        }
        for (b, group) in queries.chunks(MS_BV_SLOTS).enumerate() {
            let base = b * MS_BV_SLOTS;
            self.batched_core::<false>(group, |q, e, d, interval| on_result(base + q, e, d, interval), |_, _, _, _| {});
        }
    }

    // The search of matching_statistics_batched_with on at most MS_BV_SLOTS queries, one per slot.
    // With STARTS, also on_start(query, s, len, interval) for every start s that the search leaves:
    // the longest match starting at s (at most k) and its interval. The search stops when the last
    // position of a query has its result, so the starts after the last one it was at are not
    // given; their matches end at the last position of the query.
    #[allow(non_snake_case)]
    fn batched_core<const STARTS: bool>(&self, reads: &[&[u8]], mut on_result: impl FnMut(usize, usize, usize, &Range<usize>), mut on_start: impl FnMut(usize, usize, usize, &Range<usize>)) {
        const CONTINUE: u8 = 0;
        const RESTART: u8 = 1;
        const SEARCH: u8 = 2;
        const GROUP: u8 = 3;
        debug_assert!(reads.len() <= MS_BV_SLOTS && MS_BV_SLOTS <= 64, "the slots are tracked with 64-bit masks");
        let (sbwt, marks, n, k) = (self.sbwt, self.sufgroups, self.n, self.k);
        let table = sbwt.get_lookup_table();
        let p = table.prefix_length;
        let extend = |I: &Range<usize>, c: usize| sbwt.lf_step_interval(I, c);

        let mut start = [0_usize; MS_BV_SLOTS]; // Current start position s
        let mut e_next = [0_usize; MS_BV_SLOTS]; // Next end position to report
        let mut step = [RESTART; MS_BV_SLOTS]; // Next step
        let mut len = [0_usize; MS_BV_SLOTS]; // Current match length (SEARCH)
        let mut intervals: [Range<usize>; MS_BV_SLOTS] = std::array::from_fn(|_| 0..n); // Current interval (SEARCH)
        let mut prev_kmer = [0_usize; MS_BV_SLOTS]; // Colex rank of the k-mer at s - 1 (CONTINUE, GROUP)

        // Whether the restart at s may start from the prefix lookup table.
        let use_table = |q: usize, s: usize, e_next: usize| p > 0 && s + p <= reads[q].len() && s + p - 1 <= e_next;
        // Prefetches for the next step of query q (with its state already updated).
        let prefetch_restart = |q: usize, s: usize, e_next: usize| {
            if use_table(q, s, e_next) {
                if let Some(idx) = table_index(reads[q], s, p) {
                    crate::util::prefetch_read(table.ranges.as_ptr().wrapping_add(idx));
                }
            }
        };
        let prefetch_continue = |q: usize, e_next: usize, x: usize| {
            if let Some(&c) = reads[q].get(e_next) {
                let c = ACGT_TO_0123[c as usize];
                if c < 4 {
                    sbwt.prefetch_lf_step_interval(&(x..x + 1), c as usize);
                }
            }
        };

        let mut active = 0_u64;
        for (q, read) in reads.iter().enumerate() {
            if !read.is_empty() {
                active |= 1 << q;
                prefetch_restart(q, 0, 0);
            }
        }

        while active != 0 {
            let mut to_visit = active;
            while to_visit != 0 {
                let q = to_visit.trailing_zeros() as usize;
                to_visit &= to_visit - 1; // Clear the lowest set bit
                let read = reads[q];
                let s = start[q];
                match step[q] {
                    CONTINUE | GROUP => {
                        // Extend the k-mer at s - 1 (directly, or from its suffix group) by the
                        // character at e_next = s + k - 1.
                        let e = e_next[q];
                        let x = prev_kmer[q];
                        let c = ACGT_TO_0123[read[e] as usize] as usize;
                        let mut J = 0..0;
                        let mut group = None; // The suffix group of x, if looked up
                        if c < 4 {
                            J = if step[q] == CONTINUE {
                                extend(&(x..x + 1), c)
                            } else {
                                let G = marks.group(x);
                                let J = extend(&G, c);
                                group = Some(G);
                                J
                            };
                            if J.is_empty() && step[q] == CONTINUE {
                                // Not this k-mer: try its suffix group in the next round.
                                step[q] = GROUP;
                                marks.prefetch(x);
                                continue;
                            }
                        }
                        start[q] = s + 1;
                        if STARTS {
                            // The k-mer at s, or else the (k-1)-suffix of the k-mer at s - 1: its
                            // suffix group
                            if !J.is_empty() {
                                on_start(q, s, k, &J);
                            } else {
                                on_start(q, s, k - 1, &group.unwrap_or_else(|| marks.group(x)));
                            }
                        }
                        if !J.is_empty() {
                            on_result(q, e, k, &J);
                            e_next[q] = e + 1;
                            prev_kmer[q] = J.start;
                            step[q] = CONTINUE;
                            if e + 1 == read.len() {
                                active &= !(1 << q);
                            } else {
                                prefetch_continue(q, e + 1, J.start);
                            }
                        } else {
                            step[q] = RESTART;
                            prefetch_restart(q, s + 1, e);
                        }
                    }
                    RESTART => {
                        let e = e_next[q];
                        (len[q], intervals[q]) = (0, 0..n);
                        if use_table(q, s, e) {
                            let J = table_index(read, s, p).map_or(0..0, |idx| table.ranges[idx].clone());
                            if J.is_empty() {
                                // Cannot happen (the p-mer lies in a match found before), but
                                // then this start could not reach e_next: skip it.
                                start[q] = s + 1;
                                prefetch_restart(q, s + 1, e);
                                continue;
                            }
                            (len[q], intervals[q]) = (p, J);
                            if s + p - 1 == e {
                                on_result(q, e, p, &intervals[q]);
                                e_next[q] = e + 1;
                                if e + 1 == read.len() {
                                    if STARTS {
                                        on_start(q, s, p, &intervals[q]); // Ends at the end of the read
                                    }
                                    active &= !(1 << q);
                                    continue;
                                }
                            }
                        }
                        step[q] = SEARCH;
                    }
                    _ => {
                        // One extension, unless the match cannot grow any more.
                        let (l, e) = (len[q], e_next[q]);
                        let c = if l < k && s + l < read.len() { ACGT_TO_0123[read[s + l] as usize] as usize } else { 4 };
                        let J = if c < 4 { extend(&intervals[q], c) } else { 0..0 };
                        if !J.is_empty() {
                            len[q] = l + 1;
                            intervals[q] = J;
                            if s + l == e {
                                on_result(q, e, l + 1, &intervals[q]);
                                e_next[q] = e + 1;
                                if e + 1 == read.len() {
                                    if STARTS {
                                        on_start(q, s, l + 1, &intervals[q]); // Ends at the end of the read
                                    }
                                    active &= !(1 << q);
                                    continue;
                                }
                            }
                            if l + 1 == k {
                                // The k-mer at s is found: continue from it.
                                if STARTS {
                                    on_start(q, s, k, &intervals[q]);
                                }
                                prev_kmer[q] = intervals[q].start;
                                start[q] = s + 1;
                                step[q] = CONTINUE;
                                prefetch_continue(q, e_next[q], prev_kmer[q]);
                                continue;
                            }
                            // Stays in the search (prefetched below).
                        } else {
                            // The search from s ends here.
                            if STARTS {
                                on_start(q, s, l, &intervals[q]);
                            }
                            let mut e = e;
                            if s == e {
                                // No match ends at e.
                                on_result(q, e, 0, &(0..n));
                                e += 1;
                                e_next[q] = e;
                                if e == read.len() {
                                    active &= !(1 << q);
                                    continue;
                                }
                            }
                            start[q] = s + 1;
                            step[q] = RESTART;
                            prefetch_restart(q, s + 1, e);
                            continue;
                        }
                    }
                }
                // Query q is in a search step next: prefetch its extension.
                if step[q] == SEARCH {
                    let (l, s) = (len[q], start[q]);
                    if l < k && s + l < read.len() {
                        let c = ACGT_TO_0123[read[s + l] as usize];
                        if c < 4 {
                            sbwt.prefetch_lf_step_interval(&intervals[q], c as usize);
                        }
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BitPackedKmerSortingMem, MatchingStatisticsIndex};

    // The matching statistics with the suffix group marks equal those with the LCS array, for
    // every query: indexes with and without reverse complements, of two subset sequence types,
    // several k (also k <= p, the length of the prefix lookup table); query counts around the
    // number of slots; mosaic queries of indexed pieces (some substituted, some reverse-complemented)
    // and random pieces, with N, empty queries and queries shorter than k.
    #[test]
    fn matching_statistics_with_marks_match_lcs() {
        use rand::{Rng, SeedableRng};
        let mut rng = rand::rngs::StdRng::seed_from_u64(11);
        let seqs: Vec<Vec<u8>> = (0..20).map(|_| (0..rng.gen_range(50, 800)).map(|_| b"ACGT"[rng.gen_range(0, 4)]).collect()).collect();
        let mut queries: Vec<Vec<u8>> = (0..100).map(|_| {
            let mut q = Vec::new();
            while q.len() < 250 {
                let len = rng.gen_range(1, 60);
                if rng.gen_bool(0.6) {
                    let s = &seqs[rng.gen_range(0, seqs.len())];
                    let len = len.min(s.len());
                    let start = rng.gen_range(0, s.len() - len + 1);
                    let mut piece = s[start..start + len].to_vec();
                    if rng.gen_bool(0.3) {
                        crate::reverse_complement_in_place(&mut piece);
                    }
                    if rng.gen_bool(0.3) {
                        let i = rng.gen_range(0, piece.len());
                        piece[i] = b"ACGT"[rng.gen_range(0, 4)];
                    }
                    q.extend_from_slice(&piece);
                } else {
                    q.extend((0..len).map(|_| b"ACGT"[rng.gen_range(0, 4)]));
                }
                if rng.gen_bool(0.05) {
                    q.push(b'N');
                }
            }
            q
        }).collect();
        queries[3].clear();
        queries[40] = b"ACG".to_vec();
        queries[41] = b"NNNN".to_vec();
        fn check<SS: SubsetSeq>(sbwt: &SbwtIndex<SS>, lcs: &crate::LcsArray, queries: &[Vec<u8>], what: &str) {
            let with_lcs = MatchingStatisticsIndex::new(sbwt, lcs);
            let sufgroups = Sufgroups::from_lcs(lcs, sbwt.k());
            let index = MatchingStatisticsBvIndex::new(sbwt, &sufgroups);
            for n_queries in [0, 1, 31, 32, 33, queries.len()] {
                let qs: Vec<&[u8]> = queries[..n_queries].iter().map(|q| q.as_slice()).collect();
                let expected: Vec<Vec<(usize, Range<usize>)>> = qs.iter().map(|q| with_lcs.matching_statistics(q)).collect();
                assert_eq!(index.matching_statistics_batched(&qs), expected, "{}, {} queries", what, n_queries);
                // The callback form: every position of every query once, each query in order
                let mut got: Vec<Vec<(usize, Range<usize>)>> = vec![vec![]; n_queries];
                index.matching_statistics_batched_with(&qs, |r, i, d, I| {
                    assert_eq!(i, got[r].len(), "{}: positions of query {} in order", what, r);
                    got[r].push((d, I.clone()));
                });
                assert_eq!(got, expected, "{}, {} queries, callback", what, n_queries);
                let mut oriented: Vec<Vec<(usize, Range<usize>)>> = vec![vec![]; n_queries];
                index.matching_statistics_batched_oriented_with(&qs, |r, i, d, I, reverse| {
                    assert!(!reverse);
                    assert_eq!(i, oriented[r].len());
                    oriented[r].push((d, I.clone()));
                });
                assert_eq!(oriented, expected, "{}, {} queries, oriented", what, n_queries);
                check_both_orientations(&MatchingStatisticsIndex { canonical: true, ..with_lcs }, &MatchingStatisticsBvIndex { canonical: true, ..index }, &qs, &format!("{}, {} queries", what, n_queries));
            }
        }
        let slices: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        for k in [3, 4, 7, 8, 9, 15, 31, 32, 33, 63] {
            for rc in [false, true] {
                let (sbwt, lcs) = BitPackedKmerSortingMem::new_from_slices(&slices, k).add_rev_comp(rc).build_lcs(true).run();
                let lcs = lcs.unwrap();
                check(&sbwt, &lcs, &queries, &format!("bit matrix, k = {}, rc = {}", k, rc));
                let (sbwt, _) = BitPackedKmerSortingMem::new_from_slices(&slices, k).add_rev_comp(rc).subset_seq::<crate::SubsetInterleavedMatrix>().run();
                check(&sbwt, &lcs, &queries, &format!("interleaved matrix, k = {}, rc = {}", k, rc));
            }
        }
    }

    // Both orientations with the suffix group marks equal those with the LCS array: the lengths, intervals and
    // orientations, through every entry point.
    fn check_both_orientations<SS: SubsetSeq>(with_lcs: &MatchingStatisticsIndex<SbwtIndex<SS>, crate::LcsArray>, index: &MatchingStatisticsBvIndex<SS>, qs: &[&[u8]], what: &str) {
        assert!(with_lcs.canonical && index.canonical);
        let mut expected: Vec<Vec<(usize, Range<usize>, bool)>> = vec![vec![]; qs.len()];
        with_lcs.matching_statistics_batched_oriented_with(qs, |r, _, d, I, reverse| expected[r].push((d, I.clone(), reverse)));
        let mut got: Vec<Vec<(usize, Range<usize>, bool)>> = vec![vec![]; qs.len()];
        index.matching_statistics_batched_oriented_with(qs, |r, i, d, I, reverse| {
            assert_eq!(i, got[r].len(), "{}: positions of query {} in order", what, r);
            got[r].push((d, I.clone(), reverse));
        });
        assert_eq!(got, expected, "{}, both orientations, oriented", what);
        let plain: Vec<Vec<(usize, Range<usize>)>> = expected.iter().map(|e| e.iter().map(|(d, I, _)| (*d, I.clone())).collect()).collect();
        assert_eq!(index.matching_statistics_batched(qs), plain, "{}, both orientations", what);
    }

    // An index built one-orientation (recorded Disjoint) is searched in both orientations without
    // asking, with the same results as the LCS array.
    #[test]
    fn disjoint_index_both_orientations() {
        let seqs: Vec<Vec<u8>> = (0..8_u64).map(|i| crate::util::gen_random_dna_string(400, 60 + i)).collect();
        let slices: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let mut queries: Vec<Vec<u8>> = Vec::new();
        for (i, seq) in seqs.iter().enumerate() {
            queries.push(seq[20..220].to_vec());
            let mut rc = seq[100..300].to_vec();
            crate::reverse_complement_in_place(&mut rc);
            if i % 2 == 0 {
                rc[50] = b'A';
                rc[120] = b'N';
            }
            queries.push(rc);
        }
        queries.push(crate::util::gen_random_dna_string(150, 3));
        let qs: Vec<&[u8]> = queries.iter().map(|q| q.as_slice()).collect();
        for k in [15, 31, 32, 33, 63] {
            let (sbwt, lcs) = BitPackedKmerSortingMem::new_from_slices(&slices, k).one_orientation(true).build_lcs(true).run();
            let lcs = lcs.unwrap();
            assert_eq!(sbwt.rev_comp_property(), crate::RevCompProperty::Disjoint);
            let sufgroups = Sufgroups::from_lcs(&lcs, k);
            let with_lcs = MatchingStatisticsIndex::new(&sbwt, &lcs);
            let index = MatchingStatisticsBvIndex::new(&sbwt, &sufgroups);
            check_both_orientations(&with_lcs, &index, &qs, &format!("one-orientation index, k = {}", k));
            // Some reverse complements win
            let mut reversed = 0;
            index.matching_statistics_batched_oriented_with(&qs, |_, _, _, _, reverse| reversed += reverse as usize);
            assert!(reversed > 0, "k = {}", k);
        }
    }
}
