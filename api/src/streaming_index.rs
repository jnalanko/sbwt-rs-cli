//! A streaming query index that uses right extensions and left contractions to find matches.

use std::ops::Range;

use crate::subsetseq::*;
use crate::sbwt::*;
use rayon::iter::IndexedParallelIterator;
use rayon::iter::IntoParallelRefMutIterator;
use rayon::iter::ParallelIterator;
use simple_sds_sbwt::ops::Access;
use simple_sds_sbwt::ops::Push;
use simple_sds_sbwt::ops::Vector;
use simple_sds_sbwt::serialize::Serialize;

/// Extending a search pattern to the right.
pub trait ExtendRight {
    /// Takes the interval I of a pattern P in an SBWT and returns the interval of
    /// pattern Pc.
    fn extend_right(&self, I: std::ops::Range<usize>, c: u8) -> std::ops::Range<usize>;

    /// Hints the CPU to start loading the memory that [ExtendRight::extend_right] of `I` by `c`
    /// will read, for the batched searches ([MatchingStatisticsIndex::matching_statistics_batched]).
    /// Does not affect any results. The default does nothing.
    #[allow(non_snake_case)]
    #[inline]
    fn prefetch_extend_right(&self, I: &std::ops::Range<usize>, c: u8) {
        let _ = (I, c);
    }
}

/// Contracting a search pattern from the left.
pub trait ContractLeft {
    /// Takes the interval I of a pattern cP in an SBWT, where c is a single character, and returns the interval of
    /// pattern P. If I is the empty string, then this should return back the interval
    /// of the empty string.
    fn contract_left(&self, I: std::ops::Range<usize>, target_len: usize) -> std::ops::Range<usize>;

    /// Hints the CPU to start loading the memory that [ContractLeft::contract_left] of `I` will
    /// read first, for the batched searches ([MatchingStatisticsIndex::matching_statistics_batched]).
    /// Does not affect any results. The default does nothing.
    #[allow(non_snake_case)]
    #[inline]
    fn prefetch_contract_left(&self, I: &std::ops::Range<usize>) {
        let _ = I;
    }
}

/// An index that uses right extensions and left contractions to find matches in a streaming fashion.
/// The Copy trait is implemented because this struct contains only references to components of the
/// index, so it can be copied around cheaply.
///
/// Formerly `StreamingIndex` (still there as a deprecated alias). `support` is the streaming
/// support that contracts a match from the left, e.g. the [LcsArray]; it was the field
/// `contract_left`.
#[derive(Clone, Copy, Eq, PartialEq, Debug)]
pub struct MatchingStatisticsIndex<'a, E: ExtendRight, C: ContractLeft> {
    pub extend_right: &'a E,
    pub support: &'a C,
    /// Whether a query is searched in both orientations, as in [crate::KmerLookupIndex]: set for a
    /// one-orientation index ([SbwtIndex::rev_comp_property] Disjoint), or with
    /// [MatchingStatisticsIndex::both_orientations]. Then the match lengths are those of the index
    /// with the reverse complements of its k-mers added, and the intervals are of either
    /// orientation (see [MatchingStatisticsIndex::matching_statistics_oriented]). The bounded
    /// matching statistics, [MatchingStatisticsIndex::matching_statistics_update_step] and
    /// [MatchingStatisticsIndex::shortest_freq_bound_suffixes] do not support it (they panic).
    pub canonical: bool,
    pub n: usize, // The empty string has colex range [0,n)
    pub k: usize, // Maximum length of a match
}

/// The former name of [MatchingStatisticsIndex].
#[deprecated(note = "renamed to MatchingStatisticsIndex (and its field contract_left to support)")]
pub type StreamingIndex<'a, E, C> = MatchingStatisticsIndex<'a, E, C>;


impl<'a, SS: SubsetSeq> MatchingStatisticsIndex<'a, SbwtIndex<SS>, LcsArray> {

    /// Create a new streaming index using an SBWT index for right extensions
    /// and an LCS array for left contractions.
    /// [MatchingStatisticsIndex::canonical] is taken from [SbwtIndex::rev_comp_property] (Disjoint).
    pub fn new(sbwt: &'a SbwtIndex<SS>, lcs: &'a LcsArray) -> Self {
        MatchingStatisticsIndex{support: lcs, extend_right: sbwt, canonical: sbwt.rev_comp_property() == crate::RevCompProperty::Disjoint, n: sbwt.n_sets(), k: sbwt.k()}
    }

    pub fn k(&self) -> usize {
        self.k
    }

    pub fn sbwt_len(&self) -> usize {
        self.n
    }
}
/// An array that stores the lengths of the longest common suffixes of consecutive k-mers in 
/// colexicographic order. 
#[derive(Clone, Eq, PartialEq, Debug)]
pub struct LcsArray {
    lcs: simple_sds_sbwt::int_vector::IntVector,
}

impl ContractLeft for LcsArray {

    /// Expands the interval by scanning left and right until the LCS value is less than `target_len`.
    /// This has worst case time complexity equal to the length of LCS array, but if used on short intervals, the
    /// performance is typically quite good. 
    #[allow(non_snake_case)]
    fn contract_left(&self, I: std::ops::Range<usize>, target_len: usize) -> std::ops::Range<usize> {
        let mut new_start = I.start;
        let mut new_end = I.end;
        while new_start > 0 && self.lcs.get(new_start) >= target_len as u64 {
            new_start -= 1;
        }
        let n = self.lcs.len();
        while new_end < n && self.lcs.get(new_end) >= target_len as u64 {
            new_end += 1;
        }
        new_start..new_end
    }

    /// Prefetches the LCS values at both ends of `I`, where [ContractLeft::contract_left] starts.
    #[allow(non_snake_case)]
    #[inline]
    fn prefetch_contract_left(&self, I: &std::ops::Range<usize>) {
        self.prefetch(I.start);
        self.prefetch(I.end);
    }
}

// Any SbwtIndex can be used for right extensions.
impl<SS: SubsetSeq> ExtendRight for SbwtIndex<SS> {

    /// Right extensions implemented time O(t), where t is the time for a rank query in the
    /// subset rank query implementation of `SS`. This is O(1) for [SubsetMatrix]. 
    #[allow(non_snake_case)]
    fn extend_right(&self, I: std::ops::Range<usize>, c: u8) -> std::ops::Range<usize> {
        let c_idx = self.char_idx(c);
        self.lf_step(I.start, c_idx)..self.lf_step(I.end, c_idx)
    }

    /// Prefetches the rank data of both ends of `I` for `c` ([SbwtIndex::prefetch_lf_step_interval]);
    /// nothing for a character other than A, C, G and T.
    #[allow(non_snake_case)]
    #[inline]
    fn prefetch_extend_right(&self, I: &std::ops::Range<usize>, c: u8) {
        if crate::util::is_dna(c) {
            self.prefetch_lf_step_interval(I, self.char_idx(c));
        }
    }

}

/// An LCS array implementation using ceil(log(k)) bits per element. 
impl LcsArray {

    /// Construct from a pre-built LCS array stored in an [IntVector](simple_sds_sbwt::int_vector::IntVector).
    pub fn new(v: simple_sds_sbwt::int_vector::IntVector) -> Self {
        Self{lcs: v}
    }
    
    /// Access the LCS value at position i.
    pub fn access(&self, i: usize) -> usize {
        self.lcs.get(i) as usize
    }

    /// Hints the CPU to start loading the word that holds the LCS value at position `i`. Does not
    /// affect any results; any `i` is allowed.
    #[inline]
    pub fn prefetch(&self, i: usize) {
        let raw: &simple_sds_sbwt::raw_vector::RawVector = self.lcs.as_ref();
        let words: &[u64] = raw.as_ref();
        // Plain address arithmetic, no bounds check: a prefetch of any address is harmless.
        crate::util::prefetch_read(words.as_ptr().wrapping_add(i * self.lcs.width() / 64));
    }

    /// Returns the number of elements in the LCS array.
    pub fn len(&self) -> usize {
        self.lcs.len()
    }

    /// Returns true iff the length of the array is zero.
    pub fn is_empty(&self) -> bool {
        self.lcs.len() == 0
    }

    /// Returns the number of bytes used by the LCS array.
    pub fn size_in_bytes(&self) -> usize {
        self.lcs.size_in_bytes()
    }

    /// Serialize the LCS array to the given writer.
    /// The array can then later be loaded with [LcsArray::load].
    /// Returns number of bytes written.
    pub fn serialize<W: std::io::Write>(&self, out: &mut W) -> std::io::Result<usize>{
        let mut n_written = 0_usize;
        self.lcs.serialize(out)?;
        n_written += self.lcs.size_in_bytes();
        Ok(n_written)
    }

    /// Load an LCS array that was previously serialized with [LcsArray::serialize].
    pub fn load<R: std::io::Read>(input: &mut R) -> std::io::Result<Self>{
        let lcs = simple_sds_sbwt::int_vector::IntVector::load(input)?;
        Ok(Self{lcs})
    }

    /// Build an LCS array using the given SBWT index. This runs an O(nk) time algorithm, where
    /// n is the number of k-mers in the padded spectrum encoded in the SBWT, and k is the length
    /// of the k-mers. The algorithm works by inverting the SBWT column by column, which takes
    /// 2n bytes of extra working space, or less if optimize_peak_ram is true. The algorithm is described in the paper
    /// [Longest Common Prefix Arrays for Succinct k-spectra](https://doi.org/10.48550/arXiv.2306.04850).
    pub fn from_sbwt<SS: SubsetSeq + Sync>(sbwt: &SbwtIndex<SS>, n_threads: usize, optimize_peak_ram: bool) -> Self {
        let thread_pool = rayon::ThreadPoolBuilder::new().num_threads(n_threads).build().unwrap();

        // The array stores values in the range [0..k-1], so we need
        // ceil(log2(k)) = bits per element.
        let k = sbwt.k();
        let bit_width = 64 - u64::leading_zeros((k as isize -1) as u64);

        // We store 1 byte per value before IntVector compression, and use lcs[i] = k to
        // mark that the value has not been computed yet. So the maximum k we can support
        // is k = 255.
        assert!(k <= 255);

        log::info!("Initializing...");
        // The value of k is used to denote that a value has not been computed yet.
        // This is okay since all LCS value are strictly smaller than k.
        let mut lcs = vec![k as u8; sbwt.n_sets()];

        lcs[0] = 0; // By definition

        // Iterate columns from right to left
        log::info!("Building column {} of the SBWT matrix", k-1);
        if optimize_peak_ram {
            let mut labels_in = sbwt.build_last_column_compact();
            let mut labels_out = labels_in.clone();
            for round in 0..k {
                if round > 0 {
                    log::info!("Building column {} of the SBWT matrix", k-1-round);
                    sbwt.push_all_labels_forward_compact(&labels_in, &mut labels_out, n_threads);
                }
                log::info!("Storing LCS values of {}", round);
                thread_pool.install(||{
                    lcs.par_iter_mut().enumerate().for_each(|(i, x)| {
                        if *x == k as u8 && labels_out.get(i) != labels_out.get(i-1) {
                            *x = round as u8;
                        }
                    });
                });
                (labels_in, labels_out) = (labels_out, labels_in);
            }
        } else {
            let mut labels_in = sbwt.build_last_column();
            let mut labels_out = labels_in.clone();
            for round in 0..k {
                if round > 0 {
                    log::info!("Building column {} of the SBWT matrix", k-1-round);
                    sbwt.push_all_labels_forward(&labels_in, &mut labels_out, n_threads);
                }
                log::info!("Storing LCS values of {}", round);
                thread_pool.install(||{
                    lcs.par_iter_mut().enumerate().for_each(|(i, x)| {
                        if *x == k as u8 && labels_out[i] != labels_out[i-1] {
                            *x = round as u8;
                        }
                    });
                });
                (labels_in, labels_out) = (labels_out, labels_in);
            }
        }

        log::info!("Compressing into log(k) bits per element");
        let mut compressed_lcs = simple_sds_sbwt::int_vector::IntVector::with_capacity(sbwt.n_sets(), bit_width as usize).unwrap();
        for x in lcs {
            compressed_lcs.push(x as u64);
        }

        log::info!("LCS construction complete");

        Self{lcs: compressed_lcs}

    }

}


impl<'index, E: ExtendRight, C: ContractLeft> MatchingStatisticsIndex<'index, E, C>{

    /// Search the queries in both orientations, also if the index is not marked as a
    /// one-orientation index, as [crate::KmerLookupIndex::both_orientations] (see
    /// [MatchingStatisticsIndex::canonical]).
    pub fn both_orientations(mut self) -> Self {
        self.canonical = true;
        self
    }

    /// Returns an array A of length `query.len()`, where A\[i\] is a pair (d, I) where d is the length of the shortest suffix
    /// of `query[0..=i]` that occurs at most `freq_bound` times in the de Bruijn graph of the k-mers in the index, and
    /// I is the colexicographic interval of that suffix. Such match may not exist, in which case A\[i\] is None.
    /// The algorithm is described in the paper [Finimizers: Variable-length bounded-frequency minimizers for k-mer sets](https://doi.org/10.1101/2024.02.19.580943).
    #[allow(non_snake_case)]
    pub fn shortest_freq_bound_suffixes(&self, query: &[u8], freq_bound: usize) -> Vec<Option<(usize, std::ops::Range<usize>)>> {
        assert!(!self.canonical, "shortest_freq_bound_suffixes counts occurrences, which needs both intervals on a one-orientation index: not supported in both orientations");
        let mut SFS = vec![None; query.len()];
        let mut I = 0..self.n;
        let mut d = 0_usize; // String length of interval I
        for i in 0..query.len() {
            if crate::util::is_dna(query[i]) {
                let mut Ic = self.extend_right.extend_right(I.clone(), query[i]);
                while d > 0 && Ic.is_empty() {
                    I = self.support.contract_left(I, d-1);
                    d -= 1;
                    Ic = self.extend_right.extend_right(I.clone(), query[i]);
                }

                if !Ic.is_empty() {
                    I = Ic;
                    d = std::cmp::min(self.k, d+1);
                }
            } else {
                I = 0..self.n;
                d = 0;
            };

            // Contract I to the sortest frequency-bounded suffix
            while I.len() <= freq_bound && d > 0 {
                let J = self.support.contract_left(I.clone(), d-1);
                if J.len() <= freq_bound {
                    I = J;
                    d -= 1;
                } else {
                    break
                }
            }

            if I.len() <= freq_bound {
                SFS[i] = Some((d, I.clone()));
            }
        }
        SFS
    }

    /// Returns an array A of length `query.len()`, where A\[i\] is a pair (d, I) where d is the length of the longest
    /// suffix of `query[i-k+1..=i]` that is found in the index, and I is the colexicographic interval of the match.
    /// The algorithm is described in the paper [Finimizers: Variable-length bounded-frequency minimizers for k-mer sets](https://doi.org/10.1101/2024.02.19.580943).
    /// For a length-bounded version, see [Self::bounded_matching_statistics].
    #[allow(non_snake_case)]
    pub fn matching_statistics(&self, query: &[u8]) -> Vec<(usize, std::ops::Range<usize>)> {
        let iter = self.matching_statistics_iter(query);
        iter.collect()
    }

    /// Returns an array A of length `query.len()`, where A\[i\] is a pair (d, I) where d is the length of the longest
    /// suffix of `query[i-k+1..=i]` that is found in the index, *up to the given length bound*, and I is the colexicographic interval of the match.
    /// If the length bound is significantly shorter than k, then the intervals can be very long, so the [ContractLeft] implementation
    /// needs to have good worst-case time complexity.
    #[allow(non_snake_case)]
    pub fn bounded_matching_statistics(&self, query: &[u8], length_bound: usize) -> Vec<(usize, std::ops::Range<usize>)> {
        let iter = self.bounded_matching_statistics_iter(query, length_bound);
        iter.collect()
    }

    /// Runs one step of the matching statistic algorithm. To run the whole
    /// algorithm, use [MatchingStatisticsIndex::matching_statistics]`.
    /// c: the next character
    /// I: the current colex interval
    /// d: the current match length
    /// Returns the new match length and new colex interval
    pub fn matching_statistics_update_step(&self, c: u8, mut I: Range<usize>, mut d: usize, length_bound: usize) -> (usize, Range<usize>) {
        assert!(!self.canonical, "matching_statistics_update_step searches one orientation: not supported in both orientations");
        if !crate::util::is_dna(c) { // Invalid character. Attempting to right-extend would panic, and anyway
            // we would need to contract all the way to the empty string, and that would
            // take a long time with the current LCS-scanning implementation.
            // So, we just reset the interval to the interval of the empty string.
            (0, 0..self.n)
        } else {
            let mut Ic = self.extend_right.extend_right(I.clone(), c);
            while d > 0 && Ic.is_empty() {
                I = self.support.contract_left(I, d-1);
                d -= 1;
                Ic = self.extend_right.extend_right(I.clone(), c);
            }
            if !Ic.is_empty() {
                I = Ic;
                d = std::cmp::min(self.k, d+1);
            } else {
                // Ic can be empty if d=0 and the extension still fails.
                // In this case character c is not in the index at all, so
                // I should be set to the interval of the empty string.
                // In that case, I is already correct here, so we do not
                // need to do anything. TODO: is this case covered by tests?
            } 
            while d > length_bound {
                I = self.support.contract_left(I, d-1);
                d -= 1;
            }
            (d, I)
        }
    }

    /// Returns a [MatchingStatisticsIterator] for streaming the matching statistics.
    ///
    /// If [MatchingStatisticsIndex::canonical] is set, the matching statistics in both orientations
    /// ([MatchingStatisticsIndex::matching_statistics_oriented], without the orientations) are
    /// computed when the iterator is created, and the iterator hands them out.
    pub fn matching_statistics_iter<'a>(&self, query: &'a [u8]) -> MatchingStatisticsIterator<'index, 'a, E, C> {
        if self.canonical {
            let results: Vec<(usize, Range<usize>)> = self.matching_statistics_oriented(query).into_iter().map(|(d, I, _)| (d, I)).collect();
            let forward = MatchingStatisticsIndex { extend_right: self.extend_right, support: self.support, canonical: false, n: self.n, k: self.k };
            let mut iter = forward.bounded_matching_statistics_iter(query, usize::MAX);
            iter.precomputed = Some(results.into_iter());
            return iter;
        }
        self.bounded_matching_statistics_iter(query, usize::MAX)
    }

    /// Returns a [MatchingStatisticsIterator] for streaming the matching statistics with a given length bound
    /// smaller than [Self::k()]
    pub fn bounded_matching_statistics_iter<'a>(&self, query: &'a [u8], length_bound: usize) -> MatchingStatisticsIterator<'index, 'a, E, C> {
        assert!(!self.canonical, "bounded matching statistics are not supported in both orientations");
        MatchingStatisticsIterator { 
            colex_range: 0..self.n, 
            match_len: 0, 
            query_pos: 0,
            streaming_index: MatchingStatisticsIndex { 
                extend_right: self.extend_right, 
                support: self.support, 
                canonical: self.canonical,
                n: self.n, k: self.k 
            },
            query,
            length_bound,
            precomputed: None,
        }
    }

}

/// Number of queries searched in lockstep by [MatchingStatisticsIndex::matching_statistics_batched].
const MS_SLOTS: usize = 32;

impl<E: ExtendRight, C: ContractLeft> MatchingStatisticsIndex<'_, E, C> {

    /// [MatchingStatisticsIndex::matching_statistics] of every query of `queries`, searched in
    /// 32 slots: result `r` is that of `queries[r]`. See
    /// [MatchingStatisticsIndex::matching_statistics_batched_with].
    pub fn matching_statistics_batched(&self, queries: &[&[u8]]) -> Vec<Vec<(usize, Range<usize>)>> {
        let mut results: Vec<Vec<(usize, Range<usize>)>> = queries.iter().map(|q| Vec::with_capacity(q.len())).collect();
        self.matching_statistics_batched_with(queries, |r, _, d, interval| results[r].push((d, interval.clone())));
        results
    }

    /// The matching statistics of every query of `queries`, the same values as
    /// [MatchingStatisticsIndex::matching_statistics], given to `on_result(query, position,
    /// match_len, interval)` as they are found: for each query in the order of its positions, but
    /// the queries interleaved.
    ///
    /// The queries are searched 32 at a time in lockstep, so that the memory accesses of different
    /// queries overlap. In each round, every unfinished query does one step and prefetches the
    /// memory of its next one ([ExtendRight::prefetch_extend_right],
    /// [ContractLeft::prefetch_contract_left]): either it extends its match by its next character,
    /// or, after the extension failed, it shortens the match by one character and extends again
    /// at once, and if that fails too, goes on shortening and extending without prefetching, as
    /// [MatchingStatisticsIndex::matching_statistics_update_step] does. Only the first contraction
    /// of a character is prefetched: the ones after it mostly find their data in the cache.
    /// The queries that contract in a round go before the ones that extend. No length bound.
    ///
    /// If [MatchingStatisticsIndex::canonical] is set: the matching statistics in both orientations
    /// ([MatchingStatisticsIndex::matching_statistics_batched_oriented_with], without the
    /// orientations), each query's results in order, the queries one after another.
    pub fn matching_statistics_batched_with(&self, queries: &[&[u8]], mut on_result: impl FnMut(usize, usize, usize, &Range<usize>)) {
        if self.canonical {
            self.matching_statistics_batched_oriented_with(queries, |r, i, d, interval, _| on_result(r, i, d, interval));
        } else {
            self.batched_core(queries, on_result);
        }
    }

    // The batched search of matching_statistics_batched_with in the forward orientation only.
    #[allow(non_snake_case)]
    fn batched_core(&self, queries: &[&[u8]], mut on_result: impl FnMut(usize, usize, usize, &Range<usize>)) {
        let (n, k) = (self.n, self.k);
        for (b, batch) in queries.chunks(MS_SLOTS).enumerate() {
            let base = b * MS_SLOTS;
            let mut pos = [0_usize; MS_SLOTS];
            let mut len = [0_usize; MS_SLOTS]; // Match length
            let mut I: [Range<usize>; MS_SLOTS] = std::array::from_fn(|_| 0..n);
            // Bit q of `extending` (`contracting`) is set iff the next step of query q is an
            // extension (a contraction). Finished queries are in neither.
            let (mut extending, mut contracting) = (0_u64, 0_u64);
            for (q, query) in batch.iter().enumerate() {
                if let Some(&c) = query.first() {
                    extending |= 1 << q;
                    self.extend_right.prefetch_extend_right(&I[q], c);
                }
            }
            while extending | contracting != 0 {
                let (round_extending, round_contracting) = (extending, contracting);
                // Shorten, then extend at once
                let mut to_visit = round_contracting;
                while to_visit != 0 {
                    let q = to_visit.trailing_zeros() as usize;
                    to_visit &= to_visit - 1; // Clear the lowest set bit
                    let c = batch[q][pos[q]];
                    loop {
                        // len[q] > 0: the extension at this length failed
                        I[q] = self.support.contract_left(I[q].clone(), len[q] - 1);
                        len[q] -= 1;
                        let Ic = self.extend_right.extend_right(I[q].clone(), c);
                        if !Ic.is_empty() {
                            I[q] = Ic;
                            len[q] = std::cmp::min(k, len[q] + 1);
                            break;
                        }
                        if len[q] == 0 {
                            break; // The character is not in the index at all
                        }
                    }
                    on_result(base + q, pos[q], len[q], &I[q]);
                    pos[q] += 1;
                    contracting &= !(1 << q);
                    if let Some(&c) = batch[q].get(pos[q]) {
                        extending |= 1 << q;
                        self.extend_right.prefetch_extend_right(&I[q], c);
                    }
                }
                // Extend
                let mut to_visit = round_extending;
                while to_visit != 0 {
                    let q = to_visit.trailing_zeros() as usize;
                    to_visit &= to_visit - 1;
                    let c = batch[q][pos[q]];
                    if !crate::util::is_dna(c) {
                        // As matching_statistics_update_step: back to the empty match.
                        (len[q], I[q]) = (0, 0..n);
                    } else {
                        let Ic = self.extend_right.extend_right(I[q].clone(), c);
                        if !Ic.is_empty() {
                            I[q] = Ic;
                            len[q] = std::cmp::min(k, len[q] + 1);
                        } else if len[q] > 0 {
                            // Shorten in the next round, after prefetching.
                            extending &= !(1 << q);
                            contracting |= 1 << q;
                            self.support.prefetch_contract_left(&I[q]);
                            continue;
                        }
                        // Otherwise the character is not in the index at all: the match stays empty.
                    }
                    on_result(base + q, pos[q], len[q], &I[q]);
                    pos[q] += 1;
                    match batch[q].get(pos[q]) {
                        Some(&c) => self.extend_right.prefetch_extend_right(&I[q], c),
                        None => extending &= !(1 << q), // Query finished
                    }
                }
            }
        }
    }
}

/// Number of queries whose matching statistics in both orientations are computed together (their
/// own and those of their reverse complements, in one batched search) by
/// [MatchingStatisticsIndex::matching_statistics_batched_oriented_with].
const MS_BOTH_GROUP: usize = 1024;

impl<E: ExtendRight, C: ContractLeft> MatchingStatisticsIndex<'_, E, C> {

    /// [MatchingStatisticsIndex::matching_statistics] of `query` with the orientation of each
    /// interval: `(d, I, reverse)`, where `reverse` tells that `I` is the interval of the reverse
    /// complement of the match. Without [MatchingStatisticsIndex::canonical] `reverse` is always
    /// false. See [MatchingStatisticsIndex::matching_statistics_batched_oriented_with].
    pub fn matching_statistics_oriented(&self, query: &[u8]) -> Vec<(usize, Range<usize>, bool)> {
        let mut results = Vec::with_capacity(query.len());
        self.matching_statistics_batched_oriented_with(&[query], |_, _, d, interval, reverse| results.push((d, interval.clone(), reverse)));
        results
    }

    /// The matching statistics of every query of `queries` with the orientation of each interval,
    /// given to `on_result(query, position, match_len, interval, reverse)`: each query's results
    /// in the order of its positions, the queries one after another.
    ///
    /// With [MatchingStatisticsIndex::canonical] set, `match_len` at position `i` of a query `Q`
    /// is the length of the longest suffix P of `Q[..=i]` (at most k) such that P or its reverse
    /// complement is in the index: the matching statistics of the index with the reverse
    /// complements of its k-mers added. With `reverse` false, `interval` is that of P; with
    /// `reverse` true, that of the reverse complement of P (when both are as long, P's). Without
    /// [MatchingStatisticsIndex::canonical], the results of
    /// [MatchingStatisticsIndex::matching_statistics_batched_with] with `reverse` false.
    ///
    /// In both orientations, `Q` and its reverse complement `R` are searched with the batched
    /// search, 1024 queries and their reverse complements at a time. P = `Q[i + 1 - l..=i]` has its
    /// reverse complement at position `|Q| - 1 - i` of `R`, extending to the right; the longest
    /// match starting at position `s` of `R` ends at the last position `e` whose match in `R`
    /// starts at `s` or before it (such starts never decrease, so one pass finds them), and its
    /// interval is that of the match at `e` contracted to the shorter length.
    #[allow(non_snake_case)]
    pub fn matching_statistics_batched_oriented_with(&self, queries: &[&[u8]], mut on_result: impl FnMut(usize, usize, usize, &Range<usize>, bool)) {
        if !self.canonical {
            let mut results: Vec<Vec<(usize, Range<usize>)>> = queries.iter().map(|q| Vec::with_capacity(q.len())).collect();
            // Through the batched search, then in query order
            for (g, group) in queries.chunks(MS_BOTH_GROUP).enumerate() {
                let base = g * MS_BOTH_GROUP;
                self.batched_core(group, |r, _, d, interval| results[base + r].push((d, interval.clone())));
                for r in 0..group.len() {
                    for (i, (d, interval)) in std::mem::take(&mut results[base + r]).into_iter().enumerate() {
                        on_result(base + r, i, d, &interval, false);
                    }
                }
            }
            return;
        }
        for (g, group) in queries.chunks(MS_BOTH_GROUP).enumerate() {
            let base = g * MS_BOTH_GROUP;
            let rcs: Vec<Vec<u8>> = group.iter().map(|q| {
                let mut rc = q.to_vec();
                crate::util::reverse_complement_in_place(&mut rc);
                rc
            }).collect();
            // The queries of the group, then their reverse complements
            let both: Vec<&[u8]> = group.iter().copied().chain(rcs.iter().map(|rc| rc.as_slice())).collect();
            let mut results: Vec<Vec<(usize, Range<usize>)>> = both.iter().map(|q| Vec::with_capacity(q.len())).collect();
            self.batched_core(&both, |r, _, d, interval| results[r].push((d, interval.clone())));
            let (forward, reverse) = results.split_at(group.len());
            for r in 0..group.len() {
                let (fw, rc) = (&forward[r], &reverse[r]);
                let m = fw.len();
                // The length of the longest match starting at each position s of the reverse
                // complement, and the end e of the match whose interval gives its interval
                let starts_at = |e: usize| e + 1 - rc[e].0; // Start of the match ending at e
                let mut from_start = Vec::<(usize, usize)>::with_capacity(m);
                let mut last: Option<usize> = None; // The last e whose match starts at s or before
                for s in 0..m {
                    while let Some(e) = last.map_or(Some(0), |e| Some(e + 1)).filter(|&e| e < m && starts_at(e) <= s) {
                        last = Some(e);
                    }
                    from_start.push(match last {
                        Some(e) if e >= s => (e + 1 - s, e),
                        _ => (0, 0),
                    });
                }
                for (i, (d, interval)) in fw.iter().enumerate() {
                    let (l, e) = from_start[m - 1 - i];
                    if l > *d {
                        // Contracted only here: the contraction scans the LCS array over the
                        // interval of the shorter match, which is large for a short one
                        let rc_interval = if l == rc[e].0 { rc[e].1.clone() } else { self.support.contract_left(rc[e].1.clone(), l) };
                        on_result(base + r, i, l, &rc_interval, true);
                    } else {
                        on_result(base + r, i, *d, interval, false);
                    }
                }
            }
        }
    }
}

/// An iterator that produces values of the matching statistics one by one. Create with [MatchingStatisticsIndex::matching_statistics_iter()]. Useful for
/// streaming over the matching statistics without having to keep the values in memory all at once.
/// Using [Iterator::collect] on the iterator will give the same vector as [MatchingStatisticsIndex::matching_statistics].
pub struct MatchingStatisticsIterator<'a, 'b, E: ExtendRight, C: ContractLeft> {
    // Algorithm state
    colex_range: Range<usize>,
    match_len: usize,
    query_pos: usize,

    // Index
    streaming_index: MatchingStatisticsIndex<'a, E, C>,

    // Query
    query: &'b [u8],
    length_bound: usize,

    // The results in both orientations, computed beforehand (MatchingStatisticsIndex::canonical)
    precomputed: Option<std::vec::IntoIter<(usize, Range<usize>)>>,
}

impl<E: ExtendRight, C: ContractLeft> Iterator for MatchingStatisticsIterator<'_, '_, E, C> {
    type Item = (usize, Range<usize>); // Left, colex interval

    fn next(&mut self) -> Option<Self::Item> {
        if let Some(results) = self.precomputed.as_mut() {
            return results.next();
        }
        if self.query_pos < self.query.len() {
            (self.match_len, self.colex_range) = self.streaming_index.matching_statistics_update_step(self.query[self.query_pos], self.colex_range.clone(), self.match_len, self.length_bound);
            self.query_pos += 1;
            Some((self.match_len, self.colex_range.clone()))
        } else {
            None // End of iteration
        }
    }
}

#[cfg(test)]
mod tests {

    use crate::BitPackedKmerSortingMem;

    use super::*;

    #[test_log::test]
    #[allow(non_snake_case)]
    fn LCS_paper_example() {
        let seqs: Vec<&[u8]> = vec![b"AGGTAAA", b"ACAGGTAGGAAAGGAAAGT"];

        let (sbwt, lcs) = BitPackedKmerSortingMem::new_from_slices(&seqs, 4).build_lcs(true).run();
        let lcs = lcs.unwrap();
        let from_sbwt = LcsArray::from_sbwt(&sbwt, 3, false);

        let true_lcs = [0,0,1,3,2,2,1,1,1,0,0,2,2,1,3,3,0,2];
        for i in 0..lcs.len() {
            println!("LCS {}", lcs.access(i));
            assert_eq!(true_lcs[i], lcs.access(i));
            assert_eq!(true_lcs[i], from_sbwt.access(i));
        }

        // Test streaming support
        let SS = MatchingStatisticsIndex::<SbwtIndex::<SubsetMatrix>, LcsArray>{support: &lcs, extend_right: &sbwt, canonical: false, n: sbwt.n_sets(), k: sbwt.k()};
        let mut I = 0..sbwt.sbwt.len();
        I = SS.extend_right.extend_right(I, b'A') ;
        I = SS.extend_right.extend_right(I, b'G') ;
        I = SS.extend_right.extend_right(I, b'G') ;
        assert_eq!(I, 13..16);

        let I3 = SS.support.contract_left(I.clone(), 3);
        assert_eq!(I3, 13..16);

        let I2 = SS.support.contract_left(I.clone(), 2);
        assert_eq!(I2, 13..16);

        let I1 = SS.support.contract_left(I.clone(), 1);
        assert_eq!(I1, 10..16);

        let I0 = SS.support.contract_left(I.clone(), 0);
        assert_eq!(I0, 0..18);
        dbg!(I3, I2, I1, I0);

    }

    #[test]
    #[allow(non_snake_case)]
    fn finimizer_paper_example(){

        // This is a pretty weak test but it's something.
        // Using the example from the finimizer paper.
        let seqs: Vec<&[u8]> = vec![b"GTAAGTCT", b"AGGAAA", b"ACAGG", b"GTAGG", b"AGGTA"];
        let k = 4;

        let (sbwt, lcs) = BitPackedKmerSortingMem::new_from_slices(&seqs, k).build_lcs(true).run();
        let lcs = lcs.unwrap();
        let SS = MatchingStatisticsIndex::new(&sbwt, &lcs);
        let MS = SS.matching_statistics(b"AAGTAA");
        eprintln!("{:?}", MS);
        let true_MS_lengths: [usize; 6] = [1,2,3,4,3,4];
        let true_MS_freqs: [usize; 6] = [7,3,1,1,1,1];
        let true_MS_colex_starts: [usize; 6] = [2,3,11,17,8,5];
        assert_eq!(MS.len(), true_MS_lengths.len());
        for i in 0..MS.len(){
            assert_eq!(MS[i].0, true_MS_lengths[i]);
            assert_eq!(MS[i].1.len(), true_MS_freqs[i]);
            assert_eq!(MS[i].1.start + 1, true_MS_colex_starts[i]); // Paper has 1-indexing
        }

        let mut SFS = SS.shortest_freq_bound_suffixes(b"AAGTAA", 1);

        let true_SFS = [None, None, Some((3,11..12)), Some((3, 17..18)), Some((2, 8..9)), Some((3, 5..6))];

        // Put our SFS in 1-based indexing
        for item in SFS.iter_mut(){
            if let Some(X) = item{
                *item = Some((X.0, X.1.start + 1..X.1.end + 1));
            }

        }
        eprintln!("{:?}", SFS);

        assert_eq!(SFS, true_SFS);

        // Let's try a query that has an invalid character
        let mut SFS = SS.shortest_freq_bound_suffixes(b"AANAAGTAA", 1);

        let true_SFS = [None, None, None, None, None, Some((3,11..12)), Some((3, 17..18)), Some((2, 8..9)), Some((3, 5..6))];

        // Put our SFS in 1-based indexing
        for item in SFS.iter_mut(){
            if let Some(X) = item{
                *item = Some((X.0, X.1.start + 1..X.1.end + 1));
            }

        }
        assert_eq!(SFS, true_SFS);

        eprintln!("{:?}", SFS);
    }

    // matching_statistics_batched (and _with) gives what matching_statistics gives for every
    // query: indexes with and without reverse complements, of two subset sequence types, several
    // k; query counts around the number of slots; mosaic queries of indexed pieces (some substituted,
    // some reverse-complemented) and random pieces, with N, empty queries and queries shorter
    // than k.
    #[test]
    fn matching_statistics_batched_matches_one_at_a_time() {
        use rand::{Rng, SeedableRng};
        let mut rng = rand::rngs::StdRng::seed_from_u64(7);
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
        fn check<SS: SubsetSeq>(sbwt: &SbwtIndex<SS>, lcs: &LcsArray, queries: &[Vec<u8>], what: &str) {
            let index = MatchingStatisticsIndex::new(sbwt, lcs);
            for n_queries in [0, 1, 31, 32, 33, queries.len()] {
                let qs: Vec<&[u8]> = queries[..n_queries].iter().map(|q| q.as_slice()).collect();
                let expected: Vec<Vec<(usize, Range<usize>)>> = qs.iter().map(|q| index.matching_statistics(q)).collect();
                assert_eq!(index.matching_statistics_batched(&qs), expected, "{}, {} queries", what, n_queries);
                // The callback form: every position of every query once, each query in order
                let mut got: Vec<Vec<(usize, Range<usize>)>> = vec![vec![]; n_queries];
                index.matching_statistics_batched_with(&qs, |r, i, d, I| {
                    assert_eq!(i, got[r].len(), "{}: positions of query {} in order", what, r);
                    got[r].push((d, I.clone()));
                });
                assert_eq!(got, expected, "{}, {} queries, callback", what, n_queries);
            }
        }
        let slices: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        for k in [3, 4, 7, 15, 31, 32, 33, 63] {
            for rc in [false, true] {
                let (sbwt, lcs) = BitPackedKmerSortingMem::new_from_slices(&slices, k).add_rev_comp(rc).build_lcs(true).run();
                let lcs = lcs.unwrap();
                check(&sbwt, &lcs, &queries, &format!("bit matrix, k = {}, rc = {}", k, rc));
                let (sbwt, _) = BitPackedKmerSortingMem::new_from_slices(&slices, k).add_rev_comp(rc).subset_seq::<crate::SubsetInterleavedMatrix>().run();
                check(&sbwt, &lcs, &queries, &format!("interleaved matrix, k = {}, rc = {}", k, rc));
            }
        }
    }

    // Matching statistics in both orientations (a one-orientation index, canonical) have the
    // lengths of the full index (with the reverse complements), with every method; each interval
    // is that of the match, or with reverse set that of its reverse complement, in the
    // one-orientation index, and reverse is set only when the reverse complement gives a longer
    // match. both_orientations() on a full index changes nothing.
    #[test]
    #[allow(non_snake_case)]
    fn matching_statistics_in_both_orientations() {
        use rand::{Rng, SeedableRng};
        let mut rng = rand::rngs::StdRng::seed_from_u64(9);
        let seqs: Vec<Vec<u8>> = (0..15).map(|_| (0..rng.gen_range(50, 600)).map(|_| b"ACGT"[rng.gen_range(0, 4)]).collect()).collect();
        let mut queries: Vec<Vec<u8>> = (0..70).map(|_| {
            let mut q = Vec::new();
            while q.len() < 200 {
                let s = &seqs[rng.gen_range(0, seqs.len())];
                let len = rng.gen_range(1, 60).min(s.len());
                let start = rng.gen_range(0, s.len() - len + 1);
                let mut piece = if rng.gen_bool(0.7) { s[start..start + len].to_vec() } else { (0..len).map(|_| b"ACGT"[rng.gen_range(0, 4)]).collect() };
                if rng.gen_bool(0.5) {
                    crate::reverse_complement_in_place(&mut piece);
                }
                if rng.gen_bool(0.2) {
                    let i = rng.gen_range(0, piece.len());
                    piece[i] = b"ACGT"[rng.gen_range(0, 4)];
                }
                q.extend_from_slice(&piece);
                if rng.gen_bool(0.05) {
                    q.push(b'N');
                }
            }
            q
        }).collect();
        queries[5].clear();
        queries[6] = b"AC".to_vec();
        let slices: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let rc = |p: &[u8]| { let mut v = p.to_vec(); crate::reverse_complement_in_place(&mut v); v };
        for k in [3, 5, 11, 31, 32, 33] {
            let (full, full_lcs) = BitPackedKmerSortingMem::new_from_slices(&slices, k).add_rev_comp(true).build_lcs(true).run();
            let full_lcs = full_lcs.unwrap();
            let one_seqs = crate::sbwt::one_orientation_pieces(&seqs, k); // One orientation of the k-mers of seqs
            let (one, one_lcs) = BitPackedKmerSortingMem::new_from_vecs(&one_seqs, k).one_orientation(true).build_lcs(true).run();
            let one_lcs = one_lcs.unwrap();
            let full_index = MatchingStatisticsIndex::new(&full, &full_lcs);
            let index = MatchingStatisticsIndex::new(&one, &one_lcs);
            assert!(index.canonical, "a one-orientation index is searched in both orientations");
            let forward = MatchingStatisticsIndex { canonical: false, ..index };
            // The interval of a pattern in the one-orientation index
            let interval_of = |p: &[u8]| p.iter().fold(0..one.n_sets(), |I, &c| one.extend_right(I, c));
            let qs: Vec<&[u8]> = queries.iter().map(|q| q.as_slice()).collect();
            let batched = index.matching_statistics_batched(&qs);
            for (r, q) in qs.iter().enumerate() {
                let expected_lengths: Vec<usize> = full_index.matching_statistics(q).iter().map(|x| x.0).collect();
                let oriented = index.matching_statistics_oriented(q);
                assert_eq!(oriented.iter().map(|x| x.0).collect::<Vec<_>>(), expected_lengths, "k = {}, query {}", k, r);
                let forward_ms = forward.matching_statistics(q);
                for (i, (d, I, reverse)) in oriented.iter().enumerate() {
                    let p = &q[i + 1 - d..=i];
                    if *reverse {
                        assert!(*d > forward_ms[i].0, "k = {}, query {}, position {}: reverse only when longer", k, r, i);
                        assert_eq!(*I, interval_of(&rc(p)), "k = {}, query {}, position {}: interval of the reverse complement", k, r, i);
                    } else {
                        assert_eq!((*d, I.clone()), forward_ms[i], "k = {}, query {}, position {}: the forward match", k, r, i);
                    }
                }
                let plain: Vec<(usize, Range<usize>)> = oriented.into_iter().map(|(d, I, _)| (d, I)).collect();
                assert_eq!(index.matching_statistics(q), plain, "k = {}, query {}", k, r);
                assert_eq!(index.matching_statistics_iter(q).collect::<Vec<_>>(), plain, "k = {}, query {}, iterator", k, r);
                assert_eq!(batched[r], plain, "k = {}, query {}, batched", k, r);
            }
            // both_orientations() on the full index: the same results as without
            let both = MatchingStatisticsIndex::new(&full, &full_lcs).both_orientations();
            for q in &qs {
                let lengths: Vec<usize> = both.matching_statistics(q).iter().map(|x| x.0).collect();
                assert_eq!(lengths, full_index.matching_statistics(q).iter().map(|x| x.0).collect::<Vec<_>>(), "k = {}, full index in both orientations", k);
            }
        }
    }

    // The methods that do not support both orientations refuse them.
    #[test]
    #[should_panic(expected = "bounded matching statistics are not supported in both orientations")]
    fn bounded_matching_statistics_refuse_both_orientations() {
        let seqs: Vec<&[u8]> = vec![b"ACGTTGCAAGT"];
        let (sbwt, lcs) = BitPackedKmerSortingMem::new_from_slices(&seqs, 5).build_lcs(true).run();
        let lcs = lcs.unwrap();
        MatchingStatisticsIndex::new(&sbwt, &lcs).both_orientations().bounded_matching_statistics(b"ACGTT", 3);
    }

    #[test]
    fn lcs_of_tiny_indexes_with_many_threads() {
        // An index with only the root (no k-mers, e.g. an empty intersection) and indexes with
        // fewer nodes than threads: the low-memory construction splits the nodes into one range
        // per thread, and then the first range has no edges and the ranges after it are empty.
        let k = 5;
        let cases: Vec<Vec<Vec<u8>>> = vec![
            vec![],
            vec![b"ACGTA".to_vec()],
            vec![b"ACGTACG".to_vec(), b"TTTTT".to_vec()],
        ];
        for kmers_seqs in cases {
            let (sbwt, _) = BitPackedKmerSortingMem::new_from_vecs(&kmers_seqs, k).run();
            let expected = LcsArray::from_sbwt(&sbwt, 1, false);
            for n_threads in [1, 2, 3, 8, 64] {
                for optimize_peak_ram in [false, true] {
                    let lcs = LcsArray::from_sbwt(&sbwt, n_threads, optimize_peak_ram);
                    assert_eq!(lcs, expected, "n_sets={} n_threads={n_threads} optimize_peak_ram={optimize_peak_ram}", sbwt.n_sets());
                }
            }
        }
    }
}
