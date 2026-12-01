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
/// The marks give the suffix group of a k-mer, i.e. a contraction from length k to k - 1 only,
/// so a match shorter than k cannot be shortened from the left as with the LCS array
/// ([crate::ContractLeft]). The search goes forward from start positions instead (a "restart
/// search"): a search from start `s` extends `query[s..]` one character at a time, and the match
/// ending at position `e` is that of the first start whose search reaches `e` (every substring of
/// a substring in the index is in the index, so later starts give shorter matches). After a
/// k-mer is found, the k-mer at the next start is its (k-1)-suffix extended by one character:
/// first extended directly from the k-mer (in the SBWT the outgoing edges of a suffix group are
/// stored at one of its k-mers only), and only if that fails from its suffix group, found with
/// the marks. Otherwise the search restarts at the next start, from the prefix lookup table of
/// the index when no position within its first p characters still needs a result.
///
/// The queries are searched 32 at a time in lockstep (one per slot), with prefetching
/// ([MatchingStatisticsBvIndex::matching_statistics_batched_with]): give it many queries at once.
/// Searching both orientations of a one-orientation index is not supported yet.
/// The Copy trait is implemented because this struct contains only references to components of the
/// index, so it can be copied around cheaply.
#[derive(Clone, Copy, Eq, PartialEq, Debug)]
pub struct MatchingStatisticsBvIndex<'a, SS: SubsetSeq> {
    pub sbwt: &'a SbwtIndex<SS>,
    pub sufgroups: &'a Sufgroups,
    /// Whether a query is searched in both orientations, as in [crate::MatchingStatisticsIndex]:
    /// set for a one-orientation index ([SbwtIndex::rev_comp_property] Disjoint), or with
    /// [MatchingStatisticsBvIndex::both_orientations]. Not supported yet: the searches panic
    /// if it is set.
    pub canonical: bool,
    pub n: usize, // The empty string has colex range [0,n)
    pub k: usize, // Maximum length of a match
}

impl<'a, SS: SubsetSeq> MatchingStatisticsBvIndex<'a, SS> {

    /// Create a new matching statistics index from an SBWT index and its suffix group marks.
    /// [MatchingStatisticsBvIndex::canonical] is taken from [SbwtIndex::rev_comp_property]
    /// (Disjoint). Panics if the marks do not have one mark per node of the SBWT.
    pub fn new(sbwt: &'a SbwtIndex<SS>, sufgroups: &'a Sufgroups) -> Self {
        assert_eq!(sufgroups.len(), sbwt.n_sets(), "the suffix group marks do not belong to the SBWT");
        let canonical = sbwt.rev_comp_property() == crate::RevCompProperty::Disjoint;
        MatchingStatisticsBvIndex{sbwt, sufgroups, canonical, n: sbwt.n_sets(), k: sbwt.k()}
    }

    /// Search both orientations of each query, as [crate::MatchingStatisticsIndex::both_orientations].
    /// Not supported yet (see [MatchingStatisticsBvIndex::canonical]).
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
    /// as [crate::MatchingStatisticsIndex::matching_statistics_batched_oriented_with]: each
    /// query's results in the order of its positions, the queries one after another, `reverse`
    /// always false (one orientation). Panics if [MatchingStatisticsBvIndex::canonical] is set
    /// (not supported yet).
    pub fn matching_statistics_batched_oriented_with(&self, queries: &[&[u8]], mut on_result: impl FnMut(usize, usize, usize, &Range<usize>, bool)) {
        let results = self.matching_statistics_batched(queries);
        for (r, result) in results.iter().enumerate() {
            for (i, (d, interval)) in result.iter().enumerate() {
                on_result(r, i, *d, interval, false);
            }
        }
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
    ///   from it; prefetched: the marks around the k-mer;
    /// - restart: the prefix lookup table entry of the p-mer at the start (if the table may be
    ///   used, else the empty match); prefetched: the entry;
    /// - search step: one extension of the current match; prefetched: the rank data at both ends
    ///   of the interval for the next character.
    ///
    /// No length bound. Panics if [MatchingStatisticsBvIndex::canonical] is set (not supported
    /// yet).
    pub fn matching_statistics_batched_with(&self, queries: &[&[u8]], mut on_result: impl FnMut(usize, usize, usize, &Range<usize>)) {
        assert!(!self.canonical, "matching statistics in both orientations with the suffix group marks are not supported yet");
        for (b, group) in queries.chunks(MS_BV_SLOTS).enumerate() {
            let base = b * MS_BV_SLOTS;
            self.batched_core(group, |q, e, d, interval| on_result(base + q, e, d, interval));
        }
    }

    // The search of matching_statistics_batched_with on at most MS_BV_SLOTS queries, one per slot.
    #[allow(non_snake_case)]
    fn batched_core(&self, reads: &[&[u8]], mut on_result: impl FnMut(usize, usize, usize, &Range<usize>)) {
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
                        if c < 4 {
                            J = if step[q] == CONTINUE { extend(&(x..x + 1), c) } else { extend(&marks.group(x), c) };
                            if J.is_empty() && step[q] == CONTINUE {
                                // Not this k-mer: try its suffix group in the next round.
                                step[q] = GROUP;
                                marks.prefetch(x);
                                continue;
                            }
                        }
                        start[q] = s + 1;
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
                                    active &= !(1 << q);
                                    continue;
                                }
                            }
                            if l + 1 == k {
                                // The k-mer at s is found: continue from it.
                                prev_kmer[q] = intervals[q].start;
                                start[q] = s + 1;
                                step[q] = CONTINUE;
                                prefetch_continue(q, e_next[q], prev_kmer[q]);
                                continue;
                            }
                            // Stays in the search (prefetched below).
                        } else {
                            // The search from s ends here.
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

    // Both orientations are not supported yet: the searches panic on a canonical index.
    #[test]
    #[should_panic(expected = "not supported yet")]
    fn both_orientations_not_supported_yet() {
        let seqs: Vec<&[u8]> = vec![b"ACGTACGGTACCAGT"];
        let (sbwt, _) = BitPackedKmerSortingMem::new_from_slices(&seqs, 5).run();
        let sufgroups = Sufgroups::from_sbwt(&sbwt, 1, false);
        MatchingStatisticsBvIndex::new(&sbwt, &sufgroups).both_orientations().matching_statistics_batched(&[b"ACGTA"]);
    }

    // The same on an index built one-orientation (recorded Disjoint), without asking for both orientations.
    #[test]
    #[should_panic(expected = "not supported yet")]
    fn disjoint_index_not_supported_yet() {
        let seq = crate::util::gen_random_dna_string(300, 41);
        let (sbwt, _) = BitPackedKmerSortingMem::new_from_slices(&[seq.as_slice()], 21).one_orientation(true).run();
        assert_eq!(sbwt.rev_comp_property(), crate::RevCompProperty::Disjoint);
        let sufgroups = Sufgroups::from_sbwt(&sbwt, 1, false);
        MatchingStatisticsBvIndex::new(&sbwt, &sufgroups).matching_statistics_batched(&[&seq[..50]]);
    }
}
