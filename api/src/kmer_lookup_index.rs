//! A k-mer lookup index that uses the suffix group marks of the SBWT instead of the LCS array.

use std::ops::Range;

use crate::sbwt::SbwtIndex;
use crate::subsetseq::SubsetSeq;
use crate::util::ACGT_TO_0123;
use crate::Orientation;

/// Looks up the k-mers of a batch of reads in an SBWT, using its (k-1)-suffix group marks
/// ([Sufgroups]) instead of an LCS array. The batching and prefetching are done inside
/// [KmerLookupIndex::streaming_search]: give it many reads at once.
/// The Copy trait is implemented because this struct contains only references to components of the
/// index, so it can be copied around cheaply.
#[derive(Clone, Copy, Eq, PartialEq, Debug)]
pub struct KmerLookupIndex<'a, SS: SubsetSeq> {
    pub sbwt: &'a SbwtIndex<SS>,
    pub sufgroups: &'a Sufgroups,
    /// Whether a k-mer of a read is looked up in both orientations (as given to
    /// [KmerLookupIndex::new]; [crate::sbwt_index_variant::SbwtIndexVariant::lookup_kmers] chooses
    /// it from the [crate::RevCompProperty] of the index).
    pub canonical: bool,
    pub n: usize, // The empty string has colex range [0,n)
    pub k: usize,
}

impl<'a, SS: SubsetSeq> KmerLookupIndex<'a, SS> {

    /// Create a new k-mer lookup index from an SBWT index and its suffix group marks. With
    /// `both_orientations`, a k-mer is found if it or its reverse complement is in the index (as
    /// needed for a one-orientation index, [crate::RevCompProperty::Disjoint]); without, only the
    /// k-mers as they are in the reads are looked up.
    pub fn new(sbwt: &'a SbwtIndex<SS>, sufgroups: &'a Sufgroups, both_orientations: bool) -> Self {
        assert_eq!(sufgroups.len(), sbwt.n_sets(), "the suffix-group bit vector does not belong to the SBWT");
        KmerLookupIndex{sbwt, sufgroups, canonical: both_orientations, n: sbwt.n_sets(), k: sbwt.k()}
    }

    pub fn k(&self) -> usize {
        self.k
    }

    pub fn sbwt_len(&self) -> usize {
        self.n
    }

    /// For each read of `queries`, the colex rank of each of its k-mers in order, or None if the
    /// k-mer is not in the index (including k-mers with characters other than ACGT). A read
    /// shorter than k has no k-mers.
    ///
    /// If [canonical](KmerLookupIndex::canonical) is set, a k-mer is looked up in both
    /// orientations, and the colex rank is that of the orientation found (if both are in the index,
    /// either of them).
    ///
    /// The result of a k-mer found is its colex rank and the orientation found: with
    /// [Orientation::Forward], the colex rank is that of the k-mer as it is in the read; with
    /// [Orientation::Reverse], that of its reverse complement. Without
    /// [canonical](KmerLookupIndex::canonical), the orientation is always [Orientation::Forward].
    pub fn streaming_search(&self, queries: &[&[u8]]) -> Vec<Vec<Option<(usize, Orientation)>>> {
        // 32 reads in flight, their searches from scratch 16 at a time
        const SLOTS: usize = 32;
        const WAVE: usize = 16;
        let k = self.k;
        let mut result: Vec<Vec<Option<(usize, Orientation)>>> = queries.iter().map(|q| vec![None; (q.len() + 1).saturating_sub(k)]).collect();
        if self.canonical {
            let rcs: Vec<Vec<u8>> = queries.iter().map(|q| {
                let mut rc = q.to_vec();
                crate::util::reverse_complement_in_place(&mut rc);
                rc
            }).collect();
            both_orientations_kmers_queued::<SS, &[u8], SLOTS, WAVE>(self.sbwt, self.sufgroups, queries, &rcs, |r, s, x, orientation| {
                result[r][s] = Some((x, orientation));
            });
            return result;
        }
        restart_kmers_queued_fskip::<SS, &[u8], SLOTS, WAVE>(self.sbwt, self.sufgroups, queries, |r, s, x| {
            result[r][s] = Some((x, Orientation::Forward));
        });
        result
    }
}

/// The suffix group of node `x` in the suffix group marks `marks` (see [Sufgroups::group]).
#[inline]
pub(crate) fn suffix_group(marks: &bitvec::vec::BitVec, x: usize) -> Range<usize> {
    const W: usize = usize::BITS as usize;
    let words = marks.as_raw_slice();
    let n = marks.len();
    let (w, b) = (x / W, x % W);
    // Bits 0..=b of word w
    let at_or_before = words[w] & (usize::MAX >> (W - 1 - b));
    let start = if at_or_before != 0 {
        w * W + W - 1 - at_or_before.leading_zeros() as usize
    } else {
        let mut w = w;
        loop {
            w -= 1; // Node 0 is marked, so this stops
            if words[w] != 0 {
                break w * W + W - 1 - words[w].leading_zeros() as usize;
            }
        }
    };
    // Bits b+1.. of word w, then the next words (the end is at most n: the bits of the last
    // word past n are not looked at)
    let after = if b == W - 1 { 0 } else { words[w] & (usize::MAX << (b + 1)) };
    let end = if after != 0 {
        w * W + after.trailing_zeros() as usize
    } else {
        let mut w = w + 1;
        loop {
            if w * W >= n {
                break n;
            }
            if words[w] != 0 {
                break w * W + words[w].trailing_zeros() as usize;
            }
            w += 1;
        }
    };
    start..std::cmp::min(end, n)
}

/// The (k-1)-suffix group marks of an SBWT: one bit per node, set for the first node of each group
/// of nodes whose k-mers have the same last k-1 characters (the suffix group marks of
/// [Dbg::k_minus_1_marks](crate::dbg::Dbg::k_minus_1_marks)). Built with the construction by
/// e.g. [run_with_sufgroups](crate::BitPackedKmerSortingMem::run_with_sufgroups).
///
/// The file format is that of the suffix group marks of Themisto 2 (`kmers.sufgroups`): the number
/// of bits as a little-endian u64, then the bits in 64-bit words, little-endian.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Sufgroups {
    marks: bitvec::vec::BitVec,
}

impl Sufgroups {

    /// Construct from the suffix group marks, one bit per node of the SBWT.
    pub fn new(marks: bitvec::vec::BitVec) -> Self {
        Self{marks}
    }

    /// The suffix group marks from the LCS array of an SBWT with k-mers of length `k`: node i is marked iff
    /// lcs\[i\] < k - 1, and node 0 (the root dummy) always.
    pub fn from_lcs(lcs: &crate::LcsArray, k: usize) -> Self {
        let mut marks: bitvec::vec::BitVec = (0..lcs.len()).map(|i| lcs.access(i) + 1 < k).collect();
        if !marks.is_empty() {
            marks.set(0, true); // Node 0 (the root dummy) starts the first suffix group
        }
        Self{marks}
    }

    /// [Sufgroups::from_lcs] from an LCS array file (as written by [crate::LcsArray::serialize]),
    /// read as a stream: only the suffix group marks are kept in memory, not the LCS array. The file is that
    /// of an `IntVector` of `simple_sds_sbwt`: the number of values, the bits per value, the number
    /// of bits, the number of 64-bit words and the words, all little-endian u64; value i in bits
    /// i * width.. (i + 1) * width, from the lowest bit of a word up.
    pub fn from_lcs_reader<R: std::io::Read>(input: &mut R, k: usize) -> std::io::Result<Self> {
        use std::io::{Error, ErrorKind};
        let read_u64 = |input: &mut R| -> std::io::Result<u64> {
            let mut b = [0_u8; 8];
            input.read_exact(&mut b)?;
            Ok(u64::from_le_bytes(b))
        };
        let (len, width, n_bits, n_words) = (read_u64(input)? as usize, read_u64(input)? as usize, read_u64(input)? as usize, read_u64(input)? as usize);
        if width == 0 || width > 64 || len.checked_mul(width) != Some(n_bits) || n_bits.div_ceil(64) != n_words {
            return Err(Error::new(ErrorKind::InvalidData, "not an LCS array file"));
        }
        let mask: u128 = (1_u128 << width) - 1;
        let mut marks = bitvec::vec::BitVec::with_capacity(len);
        let (mut acc, mut acc_bits) = (0_u128, 0_usize); // Bits read but not used yet, lowest first
        let mut buf = vec![0_u8; 8 << 16];
        let mut words_left = n_words;
        let mut next_word = 0; // In buf
        let mut words_in_buf = 0;
        while marks.len() < len {
            if acc_bits < width {
                if next_word == words_in_buf {
                    words_in_buf = words_left.min(buf.len() / 8);
                    input.read_exact(&mut buf[..8 * words_in_buf])?;
                    words_left -= words_in_buf;
                    next_word = 0;
                }
                let w = u64::from_le_bytes(buf[8 * next_word..8 * next_word + 8].try_into().unwrap());
                next_word += 1;
                acc |= (w as u128) << acc_bits;
                acc_bits += 64;
            }
            let value = (acc & mask) as usize;
            acc >>= width;
            acc_bits -= width;
            marks.push(value + 1 < k);
        }
        if !marks.is_empty() {
            marks.set(0, true); // Node 0 (the root dummy) starts the first suffix group
        }
        Ok(Self{marks})
    }

    /// The suffix group marks computed from the SBWT alone, by inverting its columns (as
    /// [Dbg](crate::dbg::Dbg) does without an LCS array). If `low_ram`, the labels of the inversion
    /// take 3 bits per node instead of a byte, and it takes about twice as long.
    pub fn from_sbwt<SS: SubsetSeq + Sync>(sbwt: &SbwtIndex<SS>, n_threads: usize, low_ram: bool) -> Self {
        Self{marks: if low_ram { sbwt.mark_k_minus_1_mers_low_memory(n_threads) } else { sbwt.mark_k_minus_1_mers(n_threads) }}
    }

    /// The suffix group marks, one bit per node of the SBWT.
    pub fn marks(&self) -> &bitvec::vec::BitVec {
        &self.marks
    }

    /// The suffix group marks, one bit per node of the SBWT, e.g. for
    /// [Dbg::new_with_k_minus_1_marks](crate::dbg::Dbg::new_with_k_minus_1_marks).
    pub fn into_marks(self) -> bitvec::vec::BitVec {
        self.marks
    }

    /// Returns the number of suffix group marks (the number of nodes of the SBWT).
    pub fn len(&self) -> usize {
        self.marks.len()
    }

    /// Returns true iff there are no suffix group marks.
    pub fn is_empty(&self) -> bool {
        self.marks.is_empty()
    }

    /// Returns the number of bytes used by the suffix group marks.
    pub fn size_in_bytes(&self) -> usize {
        self.marks.as_raw_slice().len() * std::mem::size_of::<usize>()
    }

    /// The suffix group of node `x`: from the last mark at or before `x` to the next mark after
    /// `x` (or the end). Requires that node 0 is marked, as it always is.
    #[inline]
    pub fn group(&self, x: usize) -> Range<usize> {
        suffix_group(&self.marks, x)
    }

    /// Hints the CPU to load the suffix group marks around node `x`. Does not affect any results.
    #[inline]
    pub fn prefetch(&self, x: usize) {
        crate::util::prefetch_read(self.marks.as_raw_slice().as_ptr().wrapping_add(x / usize::BITS as usize));
    }

    /// Serialize the suffix group marks to the given writer.
    /// They can then later be loaded with [Sufgroups::load].
    /// Returns number of bytes written.
    pub fn serialize<W: std::io::Write>(&self, out: &mut W) -> std::io::Result<usize> {
        out.write_all(&(self.marks.len() as u64).to_le_bytes())?;
        let n_words = self.marks.len().div_ceil(64);
        for word in self.marks.as_raw_slice()[..n_words].iter() {
            out.write_all(&(*word as u64).to_le_bytes())?;
        }
        Ok(8 + 8 * n_words)
    }

    /// Load suffix group marks that were previously serialized with [Sufgroups::serialize].
    pub fn load<R: std::io::Read>(input: &mut R) -> std::io::Result<Self> {
        let mut buf = [0_u8; 8];
        input.read_exact(&mut buf)?;
        let len = u64::from_le_bytes(buf) as usize;
        let n_words = len.div_ceil(64);
        let mut words = Vec::<usize>::with_capacity(n_words);
        for _ in 0..n_words {
            input.read_exact(&mut buf)?;
            words.push(u64::from_le_bytes(buf) as usize);
        }
        let mut marks = bitvec::vec::BitVec::from_vec(words);
        marks.truncate(len);
        Ok(Self{marks})
    }
}

// What a slot of restart_kmers_queued_fskip is doing. The phase decides how the result of the
// slot's pending continuation or search from scratch is used (see the macro `handle`), and which
// of the windows (`s_`, `t_`, `w_`, ...) it is about.
#[derive(Clone, Copy, PartialEq, Eq)]
enum FskipPhase {
    // A continuation or search from scratch of window `s` (the forward run).
    Run,
    // The look-ahead search of window `t` over the undecided windows `lo..`.
    Probe,
    // The search of window `w`, from right to left down to `lo`.
    Back,
    // The left gallop: window `bf_w` was found; galloping to the left for the first window of
    // its run, probe at `w` ...
    BackGallop,
    // ... bisection between `left` and `run_s`, probe at `w` ...
    BackBisect,
    // ... and the continuations from `run_s` towards `bf_w`, window `s` now.
    BackCont,
}

// For the tests: how often `handle` in restart_kmers_queued_fskip took each step: the results in
// the phases Run, Probe, Back (not found), BackGallop, BackBisect and BackCont (indexes as in
// FskipPhase), a window found in Back (6), and a gap found in a run by the continuations (7).
#[cfg(test)]
static FSKIP_STEPS: [std::sync::atomic::AtomicUsize; 8] = [const { std::sync::atomic::AtomicUsize::new(0) }; 8];

// The restart search with the look-ahead skip (fskip), for an index with both orientations of its
// k-mers, over many reads at once. Calls `on_kmer(r, s, x)` for every window (k-mer) s of read r
// that is in the index, with its colex rank x; the windows are reported in no particular order,
// and the windows not reported are not in the index. Requires `WAVE <= SLOTS <= 64`.
//
// The search of one read. A window found is followed by the next window with a continuation: one
// LF step from the found k-mer with the next character of the read, or, if that fails, from the
// k-mer's (k-1)-suffix group (all k-mers ending with the same k-1 characters, found with the
// suffix group marks). Otherwise a window is searched from scratch, starting from the prefix lookup table. A
// search that fails after l characters shows that the windows w + l - k..=w, which all contain
// those l characters, are absent, so after a window that is not found the read looks ahead
// (the look-ahead window is chosen from the length at which the last search failed), and the
// windows the look-ahead leaves undecided are searched from right to left. A window found there
// starts a gallop to the left end of its run of found windows (probes at growing distances, then
// a bisection), and the run is then covered by continuations instead of searches from scratch.
//
// Many reads at once. SLOTS slots each hold one read and its state, in arrays indexed by slot
// (`s_`, `phase`, `prev_kmer`, ...) and in bit masks with one bit per slot: `active` (holds a
// read), `cont` (its next step is a continuation), `group` (that continuation is retried from the
// suffix group), `waiting` (a search from scratch is queued) and `run_search`. A slot that has
// finished its read takes the next one. The steps of a slot from one state to the next are the
// macros below (`run_from`, `probe_from`, `start_gallop`, ...; `handle` decides what a result
// means): macros rather than closures or methods, because they change many of these local
// variables and call each other, and measured faster than the same steps as methods of a struct.
// The main loop alternates two steps until no slot holds a read:
// - a continuation round: one continuation for every slot that has one, all independent of each
//   other, so that their memory accesses overlap (and each prefetches the memory of its next one);
// - the searches from scratch: when WAVE are queued, they go out as one wave
//   (SbwtIndex::search_wave_from_len, with prefetching). When fewer are queued and no slot
//   can continue (few reads, or the end of the reads), two or more go out as one wave padded
//   with repeats of its first search (their results are not used), and a single one is searched
//   alone.
#[allow(non_snake_case)]
fn restart_kmers_queued_fskip<'a, SS: SubsetSeq, R: AsRef<[u8]>, const SLOTS: usize, const WAVE: usize>(
    sbwt: &SbwtIndex<SS>,
    marks: &Sufgroups,
    reads: &'a [R],
    mut on_kmer: impl FnMut(usize, usize, usize),
) {
    assert!(WAVE <= SLOTS && SLOTS <= 64, "requires WAVE <= SLOTS <= 64");
    let (n, k) = (sbwt.n_sets(), sbwt.k());
    let table = sbwt.get_lookup_table();
    let p = table.prefix_length;
    assert!(p <= k, "the prefix lookup table is longer than k");
    let extend = |I: &Range<usize>, c: usize| sbwt.lf_step(I.start, c)..sbwt.lf_step(I.end, c);

    // The state of each slot: its read (and the read's index in `reads`) and what it is doing
    let mut read_of = [0_usize; SLOTS];
    let mut slot_read: [&'a [u8]; SLOTS] = [&[]; SLOTS];
    let mut phase = [FskipPhase::Run; SLOTS];
    let mut s_ = [0_usize; SLOTS]; // Run: current window
    let mut lo_ = [0_usize; SLOTS]; // Probe/Back: first undecided window
    let mut t_ = [0_usize; SLOTS]; // Probe: look-ahead window
    let mut w_ = [0_usize; SLOTS]; // Back: current window
    let mut resume_x: [Option<usize>; SLOTS] = [None; SLOTS]; // Back: continue from the found probe t, ...
    let mut resume_run = [false; SLOTS]; // ... or search t + 1 from scratch (after a targeted probe), or look ahead from t + 1
    let mut targeted = [false; SLOTS]; // Probe: of the last window over the base of a failed continuation
    let mut run_search = 0_u64; // Run: the pending step is a search from scratch (not a continuation)
    let mut l_est = [15.min(k); SLOTS]; // The length at which the slot's last search failed (where to look ahead)
    let mut prev_kmer = [0_usize; SLOTS]; // The colex rank of the k-mer the next continuation starts from
    let mut active = 0_u64; // Slots that hold a read
    let mut cont = 0_u64; // Slots whose next step is a continuation
    let mut group = 0_u64; // Slots whose continuation from the k-mer failed: retried from its suffix group
    let mut waiting = 0_u64; // Slots with a search from scratch queued, of window search_win[q] ...
    let mut search_win = [0_usize; SLOTS];
    let mut table_idx: [Option<usize>; SLOTS] = [None; SLOTS]; // ... starting from this entry of the lookup table
    let mut next_read = 0; // The next read of `reads` to give to a slot
    // The left gallop: the found window whose run is looked for and its rank, the first window
    // of the run found so far and its rank, the first window not known absent left of it, the
    // rightmost failed probe and its length, and the ranges left by a gap in a run.
    let mut bf_w = [0_usize; SLOTS];
    let mut bf_x = [0_usize; SLOTS];
    let mut run_s = [0_usize; SLOTS];
    let mut run_s_x = [0_usize; SLOTS];
    let mut left = [0_usize; SLOTS];
    let mut gd = [0_usize; SLOTS];
    let mut absent: [Option<(usize, usize)>; SLOTS] = [None; SLOTS];
    let mut pending: [Vec<(usize, usize)>; SLOTS] = std::array::from_fn(|_| Vec::new());

    // The steps of a slot q from one state to the next.
    // Slot q queues the search of window win from scratch (and prefetches its lookup table entry).
    macro_rules! enqueue {
        ($q:expr, $win:expr) => {
            let (q, win): (usize, usize) = ($q, $win);
            waiting |= 1 << q;
            run_search |= 1 << q;
            search_win[q] = win;
            if p > 0 {
                table_idx[q] = table_index(slot_read[q], win, p);
                if let Some(idx) = table_idx[q] {
                    crate::util::prefetch_read(table.ranges.as_ptr().wrapping_add(idx));
                }
            }
        };
    }
    // Slot q takes the next read of at least k characters (and queues the search of its first
    // window), or becomes empty if there is none.
    macro_rules! load {
        ($q:expr) => {
            let q: usize = $q;
            while next_read < reads.len() && reads[next_read].as_ref().len() < k {
                next_read += 1;
            }
            if next_read < reads.len() {
                (read_of[q], slot_read[q], s_[q], phase[q], l_est[q]) = (next_read, reads[next_read].as_ref(), 0, FskipPhase::Run, 15.min(k));
                pending[q].clear();
                next_read += 1;
                active |= 1 << q;
                enqueue!(q, 0);
            } else {
                active &= !(1 << q);
            }
        };
    }
    // Slot q continues its run at window s from k-mer x (or loads the next read after the last window).
    macro_rules! run_from {
        ($q:expr, $s:expr, $x:expr) => {
            let (q, s, x): (usize, usize, usize) = ($q, $s, $x);
            if s == slot_read[q].len() - k + 1 {
                load!(q);
            } else {
                (phase[q], s_[q], prev_kmer[q]) = (FskipPhase::Run, s, x);
                cont |= 1 << q;
                run_search &= !(1 << q);
                let c = ACGT_TO_0123[slot_read[q][s + k - 1] as usize];
                if c < 4 {
                    sbwt.prefetch_lf_step_interval(&(x..x + 1), c as usize);
                }
            }
        };
    }
    // Slot q searches window s from scratch in its run (or loads the next read after the last window).
    macro_rules! run_search_at {
        ($q:expr, $s:expr) => {
            let (q, s): (usize, usize) = ($q, $s);
            if s == slot_read[q].len() - k + 1 {
                load!(q);
            } else {
                (phase[q], s_[q]) = (FskipPhase::Run, s);
                enqueue!(q, s);
            }
        };
    }
    // Slot q looks ahead from the undecided window lo (or loads the next read if there is none).
    macro_rules! probe_from {
        ($q:expr, $lo:expr) => {
            let (q, lo): (usize, usize) = ($q, $lo);
            let m = slot_read[q].len() - k + 1;
            if lo >= m {
                load!(q);
            } else {
                let t = (lo + k.saturating_sub(l_est[q]).max(1)).min(m - 1);
                (phase[q], lo_[q], t_[q], targeted[q]) = (FskipPhase::Probe, lo, t, false);
                enqueue!(q, t);
            }
        };
    }
    // Slot q ends a right-to-left pass: continues from the found probe, or looks ahead after it.
    macro_rules! end_back {
        ($q:expr) => {
            let q: usize = $q;
            match resume_x[q] {
                Some(x) => {
                    run_from!(q, t_[q] + 1, x);
                }
                None if resume_run[q] => {
                    run_search_at!(q, t_[q] + 1);
                }
                None => {
                    probe_from!(q, t_[q] + 1);
                }
            }
        };
    }
    // The range lo_..= of the right-to-left pass of slot q is decided: the next range left by a
    // gap, or the end of the pass.
    macro_rules! back_range_done {
        ($q:expr) => {
            let q: usize = $q;
            match pending[q].pop() {
                Some((lo, hi)) => {
                    (phase[q], lo_[q], w_[q]) = (FskipPhase::Back, lo, hi);
                    enqueue!(q, hi);
                }
                None => {
                    end_back!(q);
                }
            }
        };
    }
    // Slot q has decided the run ending at bf_w: the pass goes on left of the windows the failed
    // probe next to it showed absent, or the range is done.
    macro_rules! back_after_run {
        ($q:expr) => {
            let q: usize = $q;
            let mut next = None;
            if let Some((a, l)) = absent[q] {
                l_est[q] = l;
                let c = (a + l).saturating_sub(k);
                if c > lo_[q] {
                    next = Some(c - 1);
                }
            }
            match next {
                Some(w2) => {
                    (phase[q], w_[q]) = (FskipPhase::Back, w2);
                    enqueue!(q, w2);
                }
                None => {
                    back_range_done!(q);
                }
            }
        };
    }
    // The next bisection probe of slot q, or the continuations from the first window of the run.
    macro_rules! back_bisect {
        ($q:expr) => {
            let q: usize = $q;
            if left[q] < run_s[q] {
                let mid = left[q] + (run_s[q] - left[q]) / 2;
                (phase[q], w_[q]) = (FskipPhase::BackBisect, mid);
                enqueue!(q, mid);
            } else {
                on_kmer(read_of[q], run_s[q], run_s_x[q]);
                if run_s[q] + 1 < bf_w[q] {
                    let (s, x) = (run_s[q] + 1, run_s_x[q]);
                    (phase[q], s_[q], prev_kmer[q]) = (FskipPhase::BackCont, s, x);
                    cont |= 1 << q;
                    run_search &= !(1 << q);
                    let c = ACGT_TO_0123[slot_read[q][s + k - 1] as usize];
                    if c < 4 {
                        sbwt.prefetch_lf_step_interval(&(x..x + 1), c as usize);
                    }
                } else {
                    if run_s[q] < bf_w[q] {
                        on_kmer(read_of[q], bf_w[q], bf_x[q]);
                    }
                    back_after_run!(q);
                }
            }
        };
    }
    // The left gallop of slot q from the found window bf_w: the next probe, or the bisection.
    macro_rules! back_gallop {
        ($q:expr) => {
            let q: usize = $q;
            if bf_w[q] - lo_[q] >= gd[q] {
                let probe = bf_w[q] - gd[q];
                (phase[q], w_[q]) = (FskipPhase::BackGallop, probe);
                enqueue!(q, probe);
            } else {
                left[q] = lo_[q];
                back_bisect!(q);
            }
        };
    }
    // Slot q starts the left gallop from window w, found with rank x.
    macro_rules! start_gallop {
        ($q:expr, $w:expr, $x:expr) => {
            let (q, w, x): (usize, usize, usize) = ($q, $w, $x);
            (bf_w[q], bf_x[q], run_s[q], run_s_x[q], absent[q], gd[q]) = (w, x, w, x, None, 1);
            back_gallop!(q);
        };
    }
    // The result of the pending continuation or search of slot q (Err(l): the first l characters
    // are in no k-mer; l = k for a failed continuation).
    macro_rules! handle {
        ($q:expr, $res:expr) => {
            let (q, res): (usize, Result<usize, usize>) = ($q, $res);
            #[cfg(test)]
            FSKIP_STEPS[if phase[q] == FskipPhase::Back && res.is_ok() { 6 } else { phase[q] as usize }].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            match phase[q] {
                FskipPhase::Run => match res {
                    Ok(x) => {
                        on_kmer(read_of[q], s_[q], x);
                        run_from!(q, s_[q] + 1, x);
                    }
                    Err(l) => {
                        let s = s_[q];
                        let m = slot_read[q].len() - k + 1;
                        if run_search & (1 << q) != 0 {
                            // A failed search from scratch: a stretch not in the index.
                            l_est[q] = l;
                            probe_from!(q, s + 1);
                        } else if s + 1 >= m {
                            load!(q);
                        } else {
                            // A failed continuation: look ahead to the last window over its base.
                            let t = (s + k - 1).min(m - 1);
                            (phase[q], lo_[q], t_[q], targeted[q]) = (FskipPhase::Probe, s + 1, t, true);
                            enqueue!(q, t);
                        }
                    }
                },
                FskipPhase::Probe => {
                    let (lo, t) = (lo_[q], t_[q]);
                    match res {
                        Err(l) => {
                            l_est[q] = l;
                            let c = (t + l).saturating_sub(k);
                            if c > lo {
                                (phase[q], w_[q], resume_x[q], resume_run[q]) = (FskipPhase::Back, c - 1, None, targeted[q]);
                                enqueue!(q, c - 1);
                            } else if targeted[q] {
                                run_search_at!(q, t + 1);
                            } else {
                                probe_from!(q, t + 1);
                            }
                        }
                        Ok(x) => {
                            if t > lo {
                                resume_x[q] = Some(x);
                                start_gallop!(q, t, x);
                            } else {
                                on_kmer(read_of[q], t, x);
                                run_from!(q, t + 1, x);
                            }
                        }
                    }
                }
                // A window found starts the gallop to the left end of its run.
                FskipPhase::Back if res.is_ok() => {
                    let (w, x) = (w_[q], res.unwrap());
                    start_gallop!(q, w, x);
                }
                FskipPhase::BackGallop => match res {
                    Ok(x) => {
                        (run_s[q], run_s_x[q]) = (w_[q], x);
                        gd[q] = 2 * gd[q] + 1;
                        back_gallop!(q);
                    }
                    Err(l) => {
                        (absent[q], left[q]) = (Some((w_[q], l)), w_[q] + 1);
                        back_bisect!(q);
                    }
                },
                FskipPhase::BackBisect => {
                    match res {
                        Ok(x) => (run_s[q], run_s_x[q]) = (w_[q], x),
                        Err(l) => (absent[q], left[q]) = (Some((w_[q], l)), w_[q] + 1),
                    }
                    back_bisect!(q);
                }
                FskipPhase::BackCont => {
                    let (s, w) = (s_[q], bf_w[q]);
                    match res {
                        Ok(x) => {
                            on_kmer(read_of[q], s, x);
                            if s + 1 == w {
                                on_kmer(read_of[q], w, bf_x[q]);
                                back_after_run!(q);
                            } else {
                                s_[q] = s + 1;
                                prev_kmer[q] = x;
                                cont |= 1 << q;
                                let c = ACGT_TO_0123[slot_read[q][s + 1 + k - 1] as usize];
                                if c < 4 {
                                    sbwt.prefetch_lf_step_interval(&(x..x + 1), c as usize);
                                }
                            }
                        }
                        Err(_) => {
                            // A gap the probes missed: windows s + 1..w are decided later.
                            if s + 1 < w {
                                pending[q].push((s + 1, w - 1));
                                #[cfg(test)]
                                FSKIP_STEPS[7].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            }
                            on_kmer(read_of[q], w, bf_x[q]);
                            back_after_run!(q);
                        }
                    }
                }
                // Not found: windows w + l - k..=w contain the first l characters of window w.
                FskipPhase::Back => {
                    let (lo, w) = (lo_[q], w_[q]);
                    let l = res.unwrap_err();
                    l_est[q] = l;
                    let c = (w + l).saturating_sub(k);
                    if c > lo {
                        w_[q] = c - 1;
                        enqueue!(q, c - 1);
                    } else {
                        back_range_done!(q);
                    }
                }
            }
        };
    }

    fn start_of<'b>(seq: &'b [u8], win: usize, idx: Option<usize>, ranges: &[Range<usize>], n: usize, p: usize, k: usize) -> (Range<usize>, &'b [u8]) {
        let I = if p == 0 { 0..n } else { idx.map_or(0..0, |idx| ranges[idx].clone()) };
        (I, &seq[win + p..win + k])
    }

    // Every slot takes a read, then the main loop until no slot holds one.
    for q in 0..SLOTS {
        load!(q);
    }
    while active != 0 {
        // One continuation round: a continuation for every slot that has one.
        let mut to_visit = cont;
        while to_visit != 0 {
            let q = to_visit.trailing_zeros() as usize;
            to_visit &= to_visit - 1;
            let read = slot_read[q];
            let x = prev_kmer[q];
            let c = ACGT_TO_0123[read[s_[q] + k - 1] as usize] as usize;
            let J = if c >= 4 {
                0..0
            } else if group & (1 << q) != 0 {
                group &= !(1 << q);
                extend(&marks.group(x), c)
            } else {
                let J = extend(&(x..x + 1), c);
                if J.is_empty() {
                    group |= 1 << q;
                    marks.prefetch(x);
                    continue;
                }
                J
            };
            cont &= !(1 << q);
            handle!(q, if J.is_empty() { Err(k) } else { Ok(J.start) });
        }
        // Searches from scratch: a full wave, ...
        if waiting.count_ones() as usize >= WAVE {
            let slots = take_wave::<WAVE>(&mut waiting, WAVE);
            let results = search_wave(sbwt, &slots, |q| start_of(slot_read[q], search_win[q], table_idx[q], &table.ranges, n, p, k));
            for (i, result) in results.into_iter().enumerate() {
                handle!(slots[i], result.map(|I| I.start).map_err(|c| p + c));
            }
        } else if cont == 0 && waiting.count_ones() >= 2 {
            // ... or, with fewer than WAVE waiting and nothing else to do, one wave
            // padded with repeats of its first search, ...
            let count = waiting.count_ones() as usize;
            let slots = take_wave::<WAVE>(&mut waiting, count);
            let results = search_wave(sbwt, &slots, |q| start_of(slot_read[q], search_win[q], table_idx[q], &table.ranges, n, p, k));
            for (i, result) in results.into_iter().enumerate().take(count) {
                handle!(slots[i], result.map(|I| I.start).map_err(|c| p + c));
            }
        } else if cont == 0 {
            // ... or a single search waiting, alone
            let mut to_visit = waiting;
            waiting = 0;
            while to_visit != 0 {
                let q = to_visit.trailing_zeros() as usize;
                to_visit &= to_visit - 1;
                let result = {
                    let (I, rest) = start_of(slot_read[q], search_win[q], table_idx[q], &table.ranges, n, p, k);
                    search_from_len(sbwt, I, rest)
                };
                handle!(q, result.map(|I| I.start).map_err(|c| p + c));
            }
        }
    }
}

// What a read of both_orientations_kmers_queued is doing (its steps).
#[derive(Clone, Copy, PartialEq, Eq)]
enum RunsPhase {
    // Forward run: window `cur` of the read, up to `hi`.
    Forward,
    // Reverse run from the last window of the read down to `stop` (once per read).
    ReverseEnd,
    // Is the reverse complement of window `f` (not found forward) in the index?
    RcCheck,
    // Galloping for the right end of the reverse run starting at `f`: probe at `probe`.
    Gallop,
    // Bisection between `last` (found reverse-complemented) and `bound` (not): probe at `probe`.
    Bisect,
    // Reverse run from `e` down to `stop` = `f`.
    ReverseMiddle,
    // Skip: the reverse complements of windows `f..=skip_end` are not in the index; their
    // forward k-mers are searched from `skip_end` down to `bf_lo` (`skip_low`, or the start of a
    // range left by a gap), window `cur` now.
    Skip,
    // With the left gallop: window `bf_w` of the skip was found; galloping to
    // the left for the first window of its run, probe at `probe` ...
    SkipGallop,
    // ... bisection between `left` and `run_s`, probe at `probe` ...
    SkipBisect,
    // ... and the continuations from `run_s` towards `bf_w`, window `cur` now.
    SkipCont,
}

// The state of one read in flight in both_orientations_kmers_queued.
struct RunsSlot<'a> {
    read: &'a [u8],
    rc: &'a [u8],
    r: usize, // Index of the read
    m: usize, // Number of windows
    phase: RunsPhase,
    first: bool, // The reverse run from the end has not been done yet
    cur: usize,  // Window of the current run
    hi: usize,   // End of the current range of windows
    stop: usize, // Last window of the current reverse run
    pos: usize,  // Next window of the current range after a reverse run in the middle
    f: usize,
    e: usize,
    last: usize,
    last_x: usize, // Colex rank of the reverse complement of window `last`
    bound: usize,
    probe: usize,
    d: usize,
    skip_end: usize,
    skip_low: usize, // f, or f + 1 if window f is known not to be found forward
    run_x: Option<usize>, // Colex rank of window `skip_end` if found forward in the skip
    bf_lo: usize, // The left gallop: first window of the range being decided,
    bf_w: usize,  // the found window whose run is being looked for, and its rank,
    bf_x: usize,
    run_s: usize, // the first window of the run found so far, and its rank,
    run_s_x: usize,
    left: usize, // the first window not known absent left of run_s,
    absent: Option<(usize, usize)>, // the rightmost failed probe and its length,
    pending: Vec<(usize, usize)>, // ranges left by a failed continuation in a run
    x: usize, // Colex rank of the k-mer before a continuation
    search_rc: bool, // The pending search from scratch is of the reverse complement ...
    search_win: usize, // ... at this window of the read or the reverse complement
    table_idx: Option<usize>, // Prefix lookup table index of the pending search
    stack: Vec<(usize, usize)>, // Ranges of windows still to be processed (step 3)
}

// The reads in flight of both_orientations_kmers_queued and their transitions.
struct RunsQueue<'a, 's, SS: SubsetSeq, R: AsRef<[u8]>, F: FnMut(usize, usize, usize, Orientation), const SLOTS: usize> {
    sbwt: &'s SbwtIndex<SS>,
    k: usize,
    p: usize,
    slots: [RunsSlot<'a>; SLOTS],
    reads: &'a [R],
    rcs: &'a [Vec<u8>],
    next_read: usize,
    active: u64,
    cont: u64,
    group: u64,
    waiting: u64,
    on_kmer: F,
}

impl<'a, 's, SS: SubsetSeq, R: AsRef<[u8]>, F: FnMut(usize, usize, usize, Orientation), const SLOTS: usize> RunsQueue<'a, 's, SS, R, F, SLOTS> {
    // The next character of the continuing run of slot q (its current window is `cur`).
    #[inline]
    fn cont_char(&self, q: usize) -> usize {
        let s = &self.slots[q];
        let c = match s.phase {
            RunsPhase::Forward | RunsPhase::SkipCont => s.read[s.cur + self.k - 1],
            _ => s.rc[s.m - 1 - s.cur + self.k - 1],
        };
        ACGT_TO_0123[c as usize] as usize
    }

    // Slot q continues its run at window `cur` from k-mer x.
    #[inline]
    fn start_cont(&mut self, q: usize, x: usize) {
        self.slots[q].x = x;
        self.cont |= 1 << q;
        let c = self.cont_char(q);
        if c < 4 {
            self.sbwt.prefetch_lf_step_interval(&(x..x + 1), c);
        }
    }

    // Slot q waits for a search from scratch of window `win` of the read or its reverse
    // complement; the table entry is prefetched.
    #[inline]
    fn start_search(&mut self, q: usize, rc: bool, win: usize) {
        let p = self.p;
        let s = &mut self.slots[q];
        (s.search_rc, s.search_win) = (rc, win);
        if p > 0 {
            let seq = if rc { s.rc } else { s.read };
            s.table_idx = table_index(seq, win, p);
            if let Some(idx) = s.table_idx {
                crate::util::prefetch_read(self.sbwt.get_lookup_table().ranges.as_ptr().wrapping_add(idx));
            }
        }
        self.waiting |= 1 << q;
    }

    // Puts the next read with at least one k-mer into slot q.
    fn load(&mut self, q: usize) {
        let k = self.k;
        while self.next_read < self.reads.len() && self.reads[self.next_read].as_ref().len() < k {
            self.next_read += 1;
        }
        if self.next_read == self.reads.len() {
            self.active &= !(1 << q);
            return;
        }
        let r = self.next_read;
        self.next_read += 1;
        let s = &mut self.slots[q];
        (s.read, s.rc, s.r) = (self.reads[r].as_ref(), &self.rcs[r], r);
        s.m = s.read.len() - k + 1;
        (s.phase, s.first, s.cur, s.hi) = (RunsPhase::Forward, true, 0, s.m);
        s.stack.clear();
        s.pending.clear();
        self.active |= 1 << q;
        self.start_search(q, false, 0);
    }

    // Forward run of slot q from window `pos` of its range, or the next range.
    fn forward_from(&mut self, q: usize) {
        let s = &mut self.slots[q];
        if s.pos < s.hi {
            (s.phase, s.cur) = (RunsPhase::Forward, s.pos);
            let pos = s.pos;
            self.start_search(q, false, pos);
        } else {
            self.next_range(q);
        }
    }

    // Slot q checks the reverse complement of window f: one not found forward, or (if
    // `fwd_unknown`) the window after a skip, whose forward k-mer is then searched in the next
    // skip (a forward search first would only show windows to its left absent).
    fn rc_check(&mut self, q: usize, f: usize, fwd_unknown: bool) {
        let s = &mut self.slots[q];
        (s.phase, s.f) = (RunsPhase::RcCheck, f);
        s.skip_low = if fwd_unknown { f } else { f + 1 };
        let win = s.m - 1 - f;
        self.start_search(q, true, win);
    }

    // The next range of slot q (its first window is not found forward), or the next read.
    fn next_range(&mut self, q: usize) {
        match self.slots[q].stack.pop() {
            Some((lo, hi)) => {
                self.slots[q].hi = hi;
                self.rc_check(q, lo, false);
            }
            None => self.load(q),
        }
    }

    fn gallop(&mut self, q: usize) {
        let s = &mut self.slots[q];
        let t = s.f + s.d;
        if t < s.hi {
            (s.phase, s.probe) = (RunsPhase::Gallop, t);
            let win = s.m - 1 - t;
            self.start_search(q, true, win);
        } else {
            s.bound = s.hi;
            self.bisect(q);
        }
    }

    fn bisect(&mut self, q: usize) {
        let s = &mut self.slots[q];
        if s.bound - s.last > 1 {
            let mid = s.last + (s.bound - s.last) / 2;
            (s.phase, s.probe) = (RunsPhase::Bisect, mid);
            let win = s.m - 1 - mid;
            self.start_search(q, true, win);
        } else {
            // The reverse run from e = last down to f, starting from the probe that found e.
            (s.phase, s.e, s.stop) = (RunsPhase::ReverseMiddle, s.last, s.f);
            let (r, e, x, f) = (s.r, s.last, s.last_x, s.f);
            (self.on_kmer)(r, e, x, Orientation::Reverse);
            if e == f {
                self.after_reverse_middle(q);
            } else {
                self.slots[q].cur = e - 1;
                self.start_cont(q, x);
            }
        }
    }

    fn after_reverse_middle(&mut self, q: usize) {
        let s = &mut self.slots[q];
        s.pos = s.e + 1;
        self.forward_from(q);
    }

    // The end of the skip of slot q: the forward run continues from window `skip_end` if it was
    // found forward, otherwise the reverse complement of the next window is checked.
    fn after_skip(&mut self, q: usize) {
        let s = &mut self.slots[q];
        let next = s.skip_end + 1;
        match s.run_x {
            Some(x) if next < s.hi => {
                (s.phase, s.cur) = (RunsPhase::Forward, next);
                self.start_cont(q, x);
            }
            None if next < s.hi => self.rc_check(q, next, true),
            _ => self.next_range(q),
        }
    }

    // The left gallop of slot q from the found window `bf_w`: the next probe, or the bisection.
    fn skip_gallop(&mut self, q: usize) {
        let s = &mut self.slots[q];
        if s.bf_w - s.bf_lo >= s.d {
            (s.phase, s.probe) = (RunsPhase::SkipGallop, s.bf_w - s.d);
            let probe = s.probe;
            self.start_search(q, false, probe);
        } else {
            s.left = s.bf_lo;
            self.skip_bisect(q);
        }
    }

    // The next bisection probe of slot q, or the continuations from the first window of the run.
    fn skip_bisect(&mut self, q: usize) {
        let s = &mut self.slots[q];
        if s.left < s.run_s {
            let mid = s.left + (s.run_s - s.left) / 2;
            (s.phase, s.probe) = (RunsPhase::SkipBisect, mid);
            self.start_search(q, false, mid);
            return;
        }
        let (r, rs, rx, w) = (s.r, s.run_s, s.run_s_x, s.bf_w);
        (self.on_kmer)(r, rs, rx, Orientation::Forward);
        if rs + 1 < w {
            let s = &mut self.slots[q];
            (s.phase, s.cur) = (RunsPhase::SkipCont, rs + 1);
            self.start_cont(q, rx);
        } else {
            if rs < w {
                let x = self.slots[q].bf_x;
                (self.on_kmer)(r, w, x, Orientation::Forward);
            }
            self.skip_after_run(q);
        }
    }

    // Slot q has decided the run ending at `bf_w`: the search goes on left of the windows the
    // failed probe next to it showed absent, or the range is done.
    fn skip_after_run(&mut self, q: usize) {
        let s = &mut self.slots[q];
        if let Some((a, l)) = s.absent {
            let c = (a + l).saturating_sub(self.k);
            if c > s.bf_lo {
                (s.phase, s.cur) = (RunsPhase::Skip, c - 1);
                self.start_search(q, false, c - 1);
                return;
            }
        }
        self.skip_range_done(q);
    }

    // The range of the skip of slot q is decided: the next range left by a gap, or the end of the skip.
    fn skip_range_done(&mut self, q: usize) {
        let s = &mut self.slots[q];
        match s.pending.pop() {
            Some((lo, hi)) => {
                (s.phase, s.bf_lo, s.cur) = (RunsPhase::Skip, lo, hi);
                self.start_search(q, false, hi);
            }
            None => self.after_skip(q),
        }
    }

    // The result of the pending continuation or search from scratch of slot q: the colex rank,
    // or Err(l) if the first l characters of the k-mer are in no k-mer of the index (l = k for a
    // failed continuation).
    fn handle(&mut self, q: usize, res: Result<usize, usize>) {
        let s = &mut self.slots[q];
        match s.phase {
            RunsPhase::Forward => match res {
                Ok(x) => {
                    let (r, cur) = (s.r, s.cur);
                    (self.on_kmer)(r, cur, x, Orientation::Forward);
                    let s = &mut self.slots[q];
                    if cur + 1 == s.hi {
                        self.next_range(q);
                    } else {
                        s.cur = cur + 1;
                        self.start_cont(q, x);
                    }
                }
                Err(_) => {
                    let f = s.cur;
                    if s.first {
                        s.first = false;
                        (s.phase, s.stop, s.cur) = (RunsPhase::ReverseEnd, f, s.m - 1);
                        self.start_search(q, true, 0);
                    } else {
                        self.rc_check(q, f, false);
                    }
                }
            },
            RunsPhase::ReverseEnd | RunsPhase::ReverseMiddle => {
                let end = s.phase == RunsPhase::ReverseEnd;
                match res {
                    Ok(x) => {
                        let (r, cur, stop) = (s.r, s.cur, s.stop);
                        (self.on_kmer)(r, cur, x, Orientation::Reverse);
                        if cur == stop {
                            if end { self.next_range(q) } else { self.after_reverse_middle(q) }
                        } else {
                            self.slots[q].cur = cur - 1;
                            self.start_cont(q, x);
                        }
                    }
                    Err(_) => {
                        // Window g is found in neither orientation if it is the window where the
                        // forward run stopped; otherwise the windows stop..=g are left for later.
                        let g = s.cur;
                        if g > s.stop {
                            s.stack.push((s.stop, g + 1));
                        }
                        if end { self.next_range(q) } else { self.after_reverse_middle(q) }
                    }
                }
            }
            RunsPhase::RcCheck => match res {
                Err(l) => {
                    // The reverse complements of windows f..=r contain the first l characters of
                    // that of window f, so none of them is in the index (see
                    // both_orientations_kmers_queued); their forward k-mers are searched from r down.
                    let r = (s.f + self.k - l).min(s.hi - 1);
                    (s.skip_end, s.run_x, s.bf_lo) = (r, None, s.skip_low);
                    if r >= s.skip_low {
                        (s.phase, s.cur) = (RunsPhase::Skip, r);
                        self.start_search(q, false, r);
                    } else {
                        self.after_skip(q);
                    }
                }
                Ok(x) => {
                    (s.last, s.last_x, s.bound, s.d) = (s.f, x, s.hi, 1);
                    self.gallop(q);
                }
            },
            RunsPhase::Gallop => match res {
                Ok(x) => {
                    (s.last, s.last_x) = (s.probe, x);
                    s.d = 2 * s.d + 1;
                    self.gallop(q);
                }
                Err(_) => {
                    s.bound = s.probe;
                    self.bisect(q);
                }
            },
            RunsPhase::Bisect => {
                match res {
                    Ok(x) => (s.last, s.last_x) = (s.probe, x),
                    Err(_) => s.bound = s.probe,
                }
                self.bisect(q);
            }
            RunsPhase::Skip => {
                let (w, low) = (s.cur, s.bf_lo);
                match res {
                    // A window found starts the gallop to the left end of its run.
                    Ok(x) => {
                        if w == s.skip_end {
                            s.run_x = Some(x);
                        }
                        (s.bf_w, s.bf_x, s.run_s, s.run_s_x, s.absent, s.d) = (w, x, w, x, None, 1);
                        self.skip_gallop(q);
                    }
                    // Windows w + l - k..=w contain the first l characters of window w.
                    Err(l) => {
                        let c = (w + l).saturating_sub(self.k);
                        if c > low {
                            self.slots[q].cur = c - 1;
                            self.start_search(q, false, c - 1);
                        } else {
                            self.skip_range_done(q);
                        }
                    }
                }
            }
            RunsPhase::SkipGallop => {
                match res {
                    Ok(x) => {
                        (s.run_s, s.run_s_x) = (s.probe, x);
                        s.d = 2 * s.d + 1;
                        self.skip_gallop(q);
                    }
                    Err(l) => {
                        (s.absent, s.left) = (Some((s.probe, l)), s.probe + 1);
                        self.skip_bisect(q);
                    }
                }
            }
            RunsPhase::SkipBisect => {
                match res {
                    Ok(x) => (s.run_s, s.run_s_x) = (s.probe, x),
                    Err(l) => (s.absent, s.left) = (Some((s.probe, l)), s.probe + 1),
                }
                self.skip_bisect(q);
            }
            RunsPhase::SkipCont => {
                let (r, cur, w) = (s.r, s.cur, s.bf_w);
                match res {
                    Ok(x) => {
                        (self.on_kmer)(r, cur, x, Orientation::Forward);
                        if cur + 1 == w {
                            let bx = self.slots[q].bf_x;
                            (self.on_kmer)(r, w, bx, Orientation::Forward);
                            self.skip_after_run(q);
                        } else {
                            self.slots[q].cur = cur + 1;
                            self.start_cont(q, x);
                        }
                    }
                    Err(_) => {
                        // A gap the probes missed: windows cur + 1..w are decided later.
                        if cur + 1 < w {
                            s.pending.push((cur + 1, w - 1));
                        }
                        let bx = s.bf_x;
                        (self.on_kmer)(r, w, bx, Orientation::Forward);
                        self.skip_after_run(q);
                    }
                }
            }
        }
    }
}

// The k-mers of reads looked up in both orientations, for an index that may have a k-mer in one
// orientation only (a one-orientation index). `rcs[r]` must be the reverse complement of
// `reads[r]`; window `i` of a read (its k-mer starting at `i`) is window `m - 1 - i` of its reverse
// complement, where `m` is the number of windows. Calls `on_kmer(r, i, x, orientation)` exactly once for every
// window `i` of read `r` whose k-mer or its reverse complement is in the index, with `x` the colex
// rank of the one found (windows not in order). The method of the RECOMB prototype ("runs").
// `orientation` is Reverse if `x` is the colex rank of the reverse complement of the k-mer.
//
// On a one-orientation index a read alternates between runs of windows found forward and runs
// found reverse-complemented, and the runs are long (the reorientation joins consecutive unitigs).
// Searching both orientations of every window costs a failing search for half the windows;
// instead the read is covered by runs:
// 1. Forward run: from the first unresolved window, search forward (a search from scratch, then
//    continuations) until a window is not found, at `f`.
// 2. Reverse run at the end: the first time, search the reverse complement from the last window
//    of the read backwards (forward in the reverse complement) until a window is not found. If the
//    read has one orientation switch, the two runs meet and the read is done, with two failing
//    windows.
// 3. Reverse runs in the middle: window `f` is not found forward; if its reverse complement is not
//    in the index either, it is not found. Otherwise it starts a run of windows found
//    reverse-complemented, which can only be followed from its right end (the SBWT extends to the
//    right, and moving right in the read is moving left in its reverse complement). Its right end
//    `e` is found by galloping (the reverse complements of windows `f + 1, f + 3, f + 7, ...`
//    searched from scratch until one is not found), then bisection; then the reverse complement is
//    searched from `e` back to `f` with continuations, and step 1 continues at `e + 1`. If that
//    search fails early (the run had a gap, so the bisection was misled), the windows left are
//    processed again the same way.
// 4. Skip: if the reverse complement of window `f` fails after `l` characters, the reverse
//    complements of windows `f..=r`, `r = f + k - l`, are not in the index either; their forward
//    k-mers are searched from `r` down (each failure skipping further left), and a window found
//    starts a gallop to the left end of its run of found windows, which is then covered by
//    continuations instead of a search from scratch per window. If window `r` is found forward, the
//    forward run continues from it with continuations; otherwise the reverse complement of window
//    `r + 1` is checked next, before its forward k-mer (in a stretch absent in both orientations,
//    two searches per skip).
//
// Many reads at once, as in restart_kmers_queued_fskip: up to SLOTS reads are in flight, each
// doing these steps as a small state machine (RunsQueue). In each round, every read in a run does
// its continuation (prefetched when it was set up; from the suffix group in the next round if the
// direct extension fails, with the suffix group marks prefetched). Every search from scratch (the start of a
// run, a probe of a gallop or bisection) waits in a queue with its prefix lookup table entry
// prefetched, and whenever at least WAVE reads wait, WAVE of them are searched
// together with SbwtIndex::search_wave_from_len; when fewer wait and no read can continue,
// two or more are searched as one wave padded with repeats of its first search, and a single one
// alone. Requires WAVE <= SLOTS <= 64.
#[allow(non_snake_case)]
fn both_orientations_kmers_queued<'a, SS: SubsetSeq, R: AsRef<[u8]>, const SLOTS: usize, const WAVE: usize>(
    sbwt: &SbwtIndex<SS>,
    marks: &Sufgroups,
    reads: &'a [R],
    rcs: &'a [Vec<u8>],
    on_kmer: impl FnMut(usize, usize, usize, Orientation),
) {
    assert!(WAVE <= SLOTS && SLOTS <= 64, "requires WAVE <= SLOTS <= 64");
    assert_eq!(reads.len(), rcs.len());
    let (n, k) = (sbwt.n_sets(), sbwt.k());
    let table = sbwt.get_lookup_table();
    let p = table.prefix_length;
    assert!(p <= k, "the prefix lookup table is longer than k");
    let extend = |I: &Range<usize>, c: usize| sbwt.lf_step(I.start, c)..sbwt.lf_step(I.end, c);
    let empty: &[u8] = &[];
    let mut queue = RunsQueue::<SS, R, _, SLOTS> {
        sbwt,
        k,
        p,
        slots: std::array::from_fn(|_| RunsSlot {
            read: empty, rc: empty, r: 0, m: 0, phase: RunsPhase::Forward, first: true, cur: 0, hi: 0, stop: 0, pos: 0,
            f: 0, e: 0, last: 0, last_x: 0, bound: 0, probe: 0, d: 0, skip_end: 0, skip_low: 0, run_x: None, bf_lo: 0, bf_w: 0, bf_x: 0, run_s: 0, run_s_x: 0, left: 0, absent: None,
            pending: Vec::new(), x: 0, search_rc: false, search_win: 0, table_idx: None, stack: Vec::new(),
        }),
        reads,
        rcs,
        next_read: 0,
        active: 0,
        cont: 0,
        group: 0,
        waiting: 0,
        on_kmer,
    };
    // Starting interval of the pending search of slot q (from the table) and the rest of its k-mer.
    fn start_of<'a>(s: &RunsSlot<'a>, ranges: &[Range<usize>], n: usize, p: usize, k: usize) -> (Range<usize>, &'a [u8]) {
        let seq = if s.search_rc { s.rc } else { s.read };
        let I = if p == 0 { 0..n } else { s.table_idx.map_or(0..0, |idx| ranges[idx].clone()) };
        (I, &seq[s.search_win + p..s.search_win + k])
    }

    for q in 0..SLOTS {
        queue.load(q);
    }
    while queue.active != 0 {
        // One continuation round.
        let mut to_visit = queue.cont;
        while to_visit != 0 {
            let q = to_visit.trailing_zeros() as usize;
            to_visit &= to_visit - 1;
            let x = queue.slots[q].x;
            let c = queue.cont_char(q);
            let J = if c >= 4 {
                0..0
            } else if queue.group & (1 << q) != 0 {
                queue.group &= !(1 << q);
                extend(&marks.group(x), c)
            } else {
                let J = extend(&(x..x + 1), c);
                if J.is_empty() {
                    // Not this k-mer: try its suffix group in the next round.
                    queue.group |= 1 << q;
                    marks.prefetch(x);
                    continue;
                }
                J
            };
            queue.cont &= !(1 << q);
            queue.handle(q, if J.is_empty() { Err(k) } else { Ok(J.start) });
        }
        // Searches from scratch.
        if queue.waiting.count_ones() as usize >= WAVE {
            let slots = take_wave::<WAVE>(&mut queue.waiting, WAVE);
            let results = search_wave(sbwt, &slots, |q| start_of(&queue.slots[q], &table.ranges, n, p, k));
            // A k-mer whose p-mer is not in the table counts as failing after p characters (it
            // may fail earlier, which only means that fewer windows are skipped).
            for (i, result) in results.into_iter().enumerate() {
                queue.handle(slots[i], result.map(|I| I.start).map_err(|n| p + n));
            }
        } else if queue.cont == 0 && queue.waiting.count_ones() >= 2 {
            // Fewer than WAVE waiting and nothing else to do: one wave padded with repeats of its
            // first search, as in restart_kmers_queued_fskip
            let count = queue.waiting.count_ones() as usize;
            let slots = take_wave::<WAVE>(&mut queue.waiting, count);
            let results = search_wave(sbwt, &slots, |q| start_of(&queue.slots[q], &table.ranges, n, p, k));
            for (i, result) in results.into_iter().enumerate().take(count) {
                queue.handle(slots[i], result.map(|I| I.start).map_err(|n| p + n));
            }
        } else if queue.cont == 0 {
            let mut to_visit = queue.waiting;
            queue.waiting = 0;
            while to_visit != 0 {
                let q = to_visit.trailing_zeros() as usize;
                to_visit &= to_visit - 1;
                let result = {
                    let (I, rest) = start_of(&queue.slots[q], &table.ranges, n, p, k);
                    search_from_len(sbwt, I, rest)
                };
                queue.handle(q, result.map(|I| I.start).map_err(|n| p + n));
            }
        }
    }
}

// What a read of lookup_kmers_queued is doing.
#[derive(Clone, Copy, PartialEq, Eq)]
enum ScratchPhase {
    // Searching the forward k-mers, from the last window to the first.
    Forward,
    // Searching the reverse complements of the windows not found forward, from the first window to the last.
    Rc,
}

// The state of one read in flight in lookup_kmers_queued.
#[derive(Clone, Copy)]
struct ScratchSlot {
    r: usize, // Index of the read
    m: usize, // Number of windows
    phase: ScratchPhase,
    w: usize, // Window of the pending search
    table_idx: Option<usize>, // Prefix lookup table index of the pending search
}

// The reads in flight of lookup_kmers_queued and their transitions.
struct ScratchQueue<'a, SS: SubsetSeq, R: AsRef<[u8]>, const SLOTS: usize> {
    sbwt: &'a SbwtIndex<SS>,
    reads: &'a [R],
    k: usize, // The window length (k of the index; the k' of a search with k' < k, once added)
    p: usize,
    both_orientations: bool,
    slots: [ScratchSlot; SLOTS],
    // The reverse complement of the read of each slot, written once when the slot starts its Rc
    // phase (start_rc): the windows not found forward are then searched as windows of this
    // sequence, read like the forward read (seq_win), instead of complementing every character
    // on the fly. One buffer per slot, reused from read to read.
    rc_bufs: [Vec<u8>; SLOTS],
    result: Vec<Vec<Option<(usize, Orientation)>>>, // Colex rank and the orientation found
    next_read: usize,
    active: u64,
    waiting: u64,
}

impl<'a, SS: SubsetSeq, R: AsRef<[u8]>, const SLOTS: usize> ScratchQueue<'a, SS, R, SLOTS> {
    // The sequence and window of the pending search of slot q: window w of the read, or for the
    // reverse complement of window w, window m - 1 - w of the read's reverse complement.
    #[inline]
    fn seq_win(&self, q: usize) -> (&[u8], usize) {
        let s = &self.slots[q];
        match s.phase {
            ScratchPhase::Forward => (self.reads[s.r].as_ref(), s.w),
            ScratchPhase::Rc => (&self.rc_bufs[q], s.m - 1 - s.w),
        }
    }

    // Slot q waits for the search of its window; the table entry is prefetched.
    #[inline]
    fn enqueue(&mut self, q: usize) {
        if self.p > 0 {
            let (seq, win) = self.seq_win(q);
            let idx = table_index(seq, win, self.p);
            self.slots[q].table_idx = idx;
            if let Some(idx) = idx {
                crate::util::prefetch_read(self.sbwt.get_lookup_table().ranges.as_ptr().wrapping_add(idx));
            }
        }
        self.waiting |= 1 << q;
    }

    // Puts the next read with at least one k-mer into slot q, starting from its last window.
    fn load(&mut self, q: usize) {
        let k = self.k;
        while self.next_read < self.reads.len() && self.reads[self.next_read].as_ref().len() < k {
            self.next_read += 1;
        }
        if self.next_read == self.reads.len() {
            self.active &= !(1 << q);
            return;
        }
        let r = self.next_read;
        self.next_read += 1;
        let m = self.reads[r].as_ref().len() - k + 1;
        self.slots[q] = ScratchSlot{r, m, phase: ScratchPhase::Forward, w: m - 1, table_idx: None};
        self.active |= 1 << q;
        self.enqueue(q);
    }

    // The forward k-mers of slot q are decided: the reverse complements of the windows not found,
    // or the next read.
    fn start_rc(&mut self, q: usize) {
        if !self.both_orientations {
            return self.load(q);
        }
        let r = self.slots[q].r;
        let mut rc = std::mem::take(&mut self.rc_bufs[q]);
        rc.clear();
        rc.extend_from_slice(self.reads[r].as_ref());
        crate::util::reverse_complement_in_place(&mut rc);
        self.rc_bufs[q] = rc;
        self.slots[q].phase = ScratchPhase::Rc;
        self.rc_from(q, 0);
    }

    // Slot q searches the reverse complement of the first window from `w` on that was not found
    // forward, or takes the next read.
    fn rc_from(&mut self, q: usize, mut w: usize) {
        let (r, m) = (self.slots[q].r, self.slots[q].m);
        while w < m && self.result[r][w].is_some() {
            w += 1;
        }
        if w >= m {
            return self.load(q);
        }
        self.slots[q].w = w;
        self.enqueue(q);
    }

    // The result of the pending search of slot q: the colex rank, or Err(l) if the first l
    // characters of the k-mer are in no k-mer of the index.
    fn handle(&mut self, q: usize, res: Result<usize, usize>) {
        let ScratchSlot{r, phase, w, ..} = self.slots[q];
        let k = self.k;
        match (phase, res) {
            (ScratchPhase::Forward, Ok(x)) => {
                self.result[r][w] = Some((x, Orientation::Forward));
                if w == 0 {
                    self.start_rc(q);
                } else {
                    self.slots[q].w = w - 1;
                    self.enqueue(q);
                }
            }
            // read[w..w + l] is in no k-mer, so neither are windows w + l - k..=w, which contain it
            (ScratchPhase::Forward, Err(l)) => {
                let c = (w + l).saturating_sub(k);
                if c == 0 {
                    self.start_rc(q);
                } else {
                    self.slots[q].w = c - 1;
                    self.enqueue(q);
                }
            }
            (ScratchPhase::Rc, Ok(x)) => {
                self.result[r][w] = Some((x, Orientation::Reverse));
                self.rc_from(q, w + 1);
            }
            // The first l characters of the reverse complement of window w are in no k-mer, so
            // neither are the reverse complements of windows w..=w + k - l, which contain them
            // (moving right in the read is moving left in its reverse complement)
            (ScratchPhase::Rc, Err(l)) => self.rc_from(q, w + k - l + 1),
        }
    }
}

// For each read, the colex rank of each of its k-mers in order, or None if it is not in the index,
// with every k-mer searched from scratch (no suffix group marks): the search of SbwtIndex::lookup_kmers.
//
// A search of window w that fails after l characters shows that read[w..w + l] is in no k-mer of
// the index, so neither are the windows w + l - k..=w, which all contain it: windows to the left of
// w. So the forward k-mers of a read are searched from its last window to its first, and after a
// failure the search goes on left of those windows; a stretch of windows not in the index then
// costs about one search per k - l + 1 windows instead of one per window. If both_orientations,
// the reverse complements of the windows not found forward are then searched in the other
// direction, from the first window to the last: there a failure after l characters shows the
// reverse complements of windows w..=w + k - l absent, to the right of w. A window found forward is
// not searched in the other orientation, so the forward rank is reported if both are in the index.
// Each rank is given with the orientation found, Reverse if it is that of the reverse complement.
//
// Many reads at once: up to SLOTS reads are in flight, each with one search waiting, its prefix
// lookup table entry prefetched when it was queued. The searches go out WAVE at a time as
// one wave (SbwtIndex::search_wave_from_len), taken in turn from the slots not
// searched in the previous wave, so that their table entries have had time to arrive. With
// fewer than WAVE reads left, the wave is padded with repeats of its first search, and
// a single search is done alone. A lookup table longer than k is not used. Requires
// WAVE <= SLOTS <= 64.
#[allow(non_snake_case)]
pub(crate) fn lookup_kmers_queued<SS: SubsetSeq, R: AsRef<[u8]>, const SLOTS: usize, const WAVE: usize>(
    sbwt: &SbwtIndex<SS>,
    reads: &[R],
    both_orientations: bool,
) -> Vec<Vec<Option<(usize, Orientation)>>> {
    assert!(WAVE <= SLOTS && SLOTS <= 64, "requires WAVE <= SLOTS <= 64");
    let (n, k) = (sbwt.n_sets(), sbwt.k());
    let table = sbwt.get_lookup_table();
    let p = if table.prefix_length <= k { table.prefix_length } else { 0 };
    let result: Vec<Vec<Option<(usize, Orientation)>>> = reads.iter().map(|r| vec![None; (r.as_ref().len() + 1).saturating_sub(k)]).collect();
    let mut queue = ScratchQueue::<SS, R, SLOTS> {
        sbwt, reads, k, p, both_orientations,
        slots: [ScratchSlot{r: 0, m: 0, phase: ScratchPhase::Forward, w: 0, table_idx: None}; SLOTS],
        rc_bufs: std::array::from_fn(|_| Vec::new()),
        result, next_read: 0, active: 0, waiting: 0,
    };
    // Starting interval of the pending search of slot q (from the table) and the rest of its k-mer.
    fn start_of<'b, SS: SubsetSeq, R: AsRef<[u8]>, const SLOTS: usize>(queue: &'b ScratchQueue<SS, R, SLOTS>, q: usize, ranges: &[Range<usize>], n: usize) -> (Range<usize>, &'b [u8]) {
        let (p, k) = (queue.p, queue.k);
        let (seq, win) = queue.seq_win(q);
        let I = if p == 0 { 0..n } else { queue.slots[q].table_idx.map_or(0..0, |idx| ranges[idx].clone()) };
        (I, &seq[win + p..win + k])
    }

    for q in 0..SLOTS {
        queue.load(q);
    }
    let mut previous = 0_u64; // The slots of the previous wave
    while queue.active != 0 {
        let mut candidates = queue.waiting & !previous;
        if (candidates.count_ones() as usize) < WAVE {
            candidates = queue.waiting;
        }
        let count = (candidates.count_ones() as usize).min(WAVE);
        let slots = take_wave::<WAVE>(&mut candidates, count);
        previous = 0;
        for &q in slots.iter().take(count) {
            previous |= 1 << q;
        }
        queue.waiting &= !previous;
        if count == 1 {
            let result = {
                let (I, rest) = start_of(&queue, slots[0], &table.ranges, n);
                search_from_len(sbwt, I, rest)
            };
            queue.handle(slots[0], result.map(|I| I.start).map_err(|c| p + c));
        } else {
            let results = search_wave(sbwt, &slots, |q| start_of(&queue, q, &table.ranges, n));
            // A k-mer whose p-mer is not in the table counts as failing after p characters (it
            // may fail earlier, which only means that fewer windows are skipped).
            for (i, result) in results.into_iter().enumerate().take(count) {
                queue.handle(slots[i], result.map(|I| I.start).map_err(|c| p + c));
            }
        }
    }
    queue.result
}

// Takes the slots of the lowest `count` bits of `waiting` (count <= WAVE) and clears those bits;
// the rest of the wave is filled with the first slot (a padded wave, whose extra results are
// not used).
#[inline(always)]
fn take_wave<const WAVE: usize>(waiting: &mut u64, count: usize) -> [usize; WAVE] {
    debug_assert!(count >= 1 && count <= WAVE && count <= waiting.count_ones() as usize);
    let mut slots = [0_usize; WAVE];
    for slot in slots.iter_mut().take(count) {
        *slot = waiting.trailing_zeros() as usize;
        *waiting &= *waiting - 1;
    }
    for i in count..WAVE {
        slots[i] = slots[0];
    }
    slots
}

// The searches of `slots` as one wave of SbwtIndex::search_wave_from_len: `start_of(q)` is the
// starting interval of slot q's search (from the prefix lookup table) and the rest of its k-mer.
#[inline(always)]
#[allow(non_snake_case)]
pub(crate) fn search_wave<'b, SS: SubsetSeq, const WAVE: usize>(sbwt: &SbwtIndex<SS>, slots: &[usize; WAVE], start_of: impl Fn(usize) -> (Range<usize>, &'b [u8])) -> [Result<Range<usize>, usize>; WAVE] {
    let starts: [(Range<usize>, &[u8]); WAVE] = std::array::from_fn(|i| start_of(slots[i]));
    let patterns: [&[u8]; WAVE] = std::array::from_fn(|i| starts[i].1);
    let intervals: [Range<usize>; WAVE] = std::array::from_fn(|i| starts[i].0.clone());
    sbwt.search_wave_from_len(intervals, &patterns)
}

// Index of the p-mer `read[s..s + p]` in the prefix lookup table (as in
// PrefixLookupTable::lookup), or None if it contains a character that is not A, C, G or T.
#[inline]
pub(crate) fn table_index(read: &[u8], s: usize, p: usize) -> Option<usize> {
    let mut idx = 0_usize;
    for (i, &c) in read[s..s + p].iter().rev().enumerate() {
        let c = ACGT_TO_0123[c as usize];
        if c >= 4 {
            return None;
        }
        idx |= (c as usize) << (2 * i);
    }
    Some(idx)
}

// [SbwtIndex::search_from], also returning for a pattern that is not found how many of its
// characters were consumed (0 if the starting interval is empty).
#[allow(non_snake_case)]
pub(crate) fn search_from_len<SS: SubsetSeq>(sbwt: &SbwtIndex<SS>, mut I: Range<usize>, pattern: &[u8]) -> Result<Range<usize>, usize> {
    if I.is_empty() {
        return Err(0);
    }
    for (i, &chr) in pattern.iter().enumerate() {
        let c = ACGT_TO_0123[chr as usize] as usize;
        if c >= 4 {
            return Err(i + 1);
        }
        I = sbwt.lf_step(I.start, c)..sbwt.lf_step(I.end, c);
        if I.is_empty() {
            return Err(i + 1);
        }
    }
    Ok(I)
}
#[cfg(test)]
mod tests {
    use super::*;

    // streaming_search gives, for every k-mer of every read, the colex rank that SbwtIndex::search
    // gives: for more reads than are in flight at once, reads from the index with substitutions
    // (failed continuations and look-aheads), reads half from the index and half random (the
    // right-to-left searches and the gallop), random reads, reads with an N, short and empty reads;
    // on several index types and k.
    #[test]
    fn streaming_search_matches_search() {
        use rand::{Rng, SeedableRng};
        let seqs: Vec<Vec<u8>> = (0..6_u64).map(|i| crate::util::gen_random_dna_string(300 + 31 * i as usize, 55 + i)).collect();
        let mut rng = rand::rngs::StdRng::seed_from_u64(7);
        let mut reads: Vec<Vec<u8>> = vec![vec![], b"ACG".to_vec()];
        for i in 0..150 {
            let seq = &seqs[i % seqs.len()];
            let len = rng.gen_range(20, 150);
            let start = rng.gen_range(0, seq.len() - len);
            let mut read = seq[start..start + len].to_vec();
            match i % 5 {
                0 => {} // From the index
                1 | 2 => {
                    // Substitutions at a rate of 1-5%
                    let rate = [0.01, 0.05][i % 2];
                    for c in read.iter_mut() {
                        if rng.gen::<f64>() < rate {
                            *c = b"ACGT"[rng.gen_range(0, 4)];
                        }
                    }
                }
                3 => {
                    // Half from the index, half random, in either order
                    let random = crate::util::gen_random_dna_string(len / 2, 1000 + i as u64);
                    if i % 2 == 0 { read.truncate(len / 2); read.extend(random); } else { read = [random, read[len / 2..].to_vec()].concat(); }
                }
                _ => {
                    if i % 2 == 0 {
                        read = crate::util::gen_random_dna_string(len, 2000 + i as u64); // Random
                    } else {
                        read[len / 2] = b'N';
                    }
                }
            }
            reads.push(read);
        }
        let queries: Vec<&[u8]> = reads.iter().map(|r| r.as_slice()).collect();

        fn check<SS: SubsetSeq>(sbwt: &SbwtIndex<SS>, sufgroups: &Sufgroups, queries: &[&[u8]], name: &str) {
            let k = sbwt.k();
            let result = KmerLookupIndex::new(sbwt, sufgroups, false).streaming_search(queries);
            assert_eq!(result.len(), queries.len());
            for (read, ranks) in queries.iter().zip(result.iter()) {
                let expected: Vec<Option<(usize, Orientation)>> = if read.len() < k { vec![] } else {
                    read.windows(k).map(|kmer| sbwt.search(kmer).map(|interval| (interval.start, Orientation::Forward))).collect()
                };
                assert_eq!(*ranks, expected, "{}, k = {}, read {}", name, k, String::from_utf8_lossy(read));
            }
        }
        for k in [5, 21, 31, 32] {
            let (matrix, _, sufgroups) = crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true).run_with_sufgroups();
            check(&matrix, &sufgroups, &queries, "bit matrix");
            // Query batches of fewer reads than slots (32), fewer than a wave (16), and
            // just over 32
            for n_reads in [1, 2, 15, 16, 31, 32, 33, 50] {
                for start in [0, 2, 40] {
                    check(&matrix, &sufgroups, &queries[start..start + n_reads], &format!("bit matrix, {} reads from {}", n_reads, start));
                }
            }
            let interleaved = crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true)
                .subset_seq::<crate::SubsetInterleavedMatrix>().run().0;
            check(&interleaved, &sufgroups, &queries, "interleaved matrix");
            let correction_sets = crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true)
                .subset_seq::<crate::SubsetCorrectionSets>().run().0;
            check(&correction_sets, &sufgroups, &queries, "correction sets");
        }
    }

    // The forward search (restart_kmers_queued_fskip) on reads made to take its steps: runs of
    // k-mers of the index separated by stretches not in the index of many lengths (look-ahead
    // probes that land in a run and gallop left to its start, bisections, right-to-left passes),
    // and runs with substitutions. The results equal those of SbwtIndex::search, and every step was
    // taken but the rare gap in a run (a gallop that jumps over a short gap, found later by the
    // continuations), which these reads do not reach (job 3268698).
    #[test]
    fn fskip_takes_every_step() {
        use rand::{Rng, SeedableRng};
        use std::sync::atomic::Ordering;
        let mut rng = rand::rngs::StdRng::seed_from_u64(11);
        let seqs: Vec<Vec<u8>> = (0..4_u64).map(|i| crate::util::gen_random_dna_string(2000, 70 + i)).collect();
        let mut reads: Vec<Vec<u8>> = Vec::new();
        for i in 0..400 {
            let mut read = Vec::new();
            for _ in 0..rng.gen_range(2, 6) {
                // A stretch of the index ...
                let seq = &seqs[rng.gen_range(0, seqs.len())];
                let len = rng.gen_range(10, 200);
                let start = rng.gen_range(0, seq.len() - len);
                let mut piece = seq[start..start + len].to_vec();
                if i % 3 == 0 {
                    // ... with substitutions every 5 to 40 characters ...
                    let mut j = rng.gen_range(5, 40);
                    while j < piece.len() {
                        piece[j] = b"ACGT"[(b"ACGT".iter().position(|&c| c == piece[j]).unwrap() + 1) % 4];
                        j += rng.gen_range(5, 40);
                    }
                }
                read.extend(piece);
                // ... then a stretch not in the index, of 1 to 80 characters
                read.extend(crate::util::gen_random_dna_string(rng.gen_range(1, 80), 5000 + i as u64 * 10 + read.len() as u64));
            }
            reads.push(read);
        }
        let queries: Vec<&[u8]> = reads.iter().map(|r| r.as_slice()).collect();
        let before: Vec<usize> = FSKIP_STEPS.iter().map(|c| c.load(Ordering::Relaxed)).collect();
        for k in [15, 31] {
            let (sbwt, _, sufgroups) = crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true).run_with_sufgroups();
            let result = KmerLookupIndex::new(&sbwt, &sufgroups, false).streaming_search(&queries);
            for (read, ranks) in queries.iter().zip(result.iter()) {
                let expected: Vec<Option<(usize, Orientation)>> = read.windows(k).map(|kmer| sbwt.search(kmer).map(|interval| (interval.start, Orientation::Forward))).collect();
                assert_eq!(*ranks, expected, "k = {}, read {}", k, String::from_utf8_lossy(read));
            }
        }
        let names = ["Run", "Probe", "Back (not found)", "BackGallop", "BackBisect", "BackCont", "Back (found)"];
        for (i, name) in names.iter().enumerate() {
            assert!(FSKIP_STEPS[i].load(Ordering::Relaxed) > before[i], "the step {} was never taken", name);
        }
    }

    // streaming_search in both orientations (KmerLookupIndex::new with both_orientations):
    // exactly the windows whose k-mer or its reverse complement is in the index, with the colex
    // rank of one of them and its orientation. Reads are mosaics of pieces of the indexed sequences in either
    // orientation (orientation switches inside a read, reverse runs in the middle and at the end),
    // with substitutions, random pieces and an N; indexes with one orientation, with reverse
    // complements, and with some sequences in both orientations; several index types, k, and
    // prefix lookup table lengths.
    #[test]
    fn streaming_search_both_orientations() {
        use rand::{Rng, SeedableRng};
        let rc_of = |s: &[u8]| { let mut r = s.to_vec(); crate::util::reverse_complement_in_place(&mut r); r };
        let seqs: Vec<Vec<u8>> = (0..6_u64).map(|i| crate::util::gen_random_dna_string(300 + 31 * i as usize, 155 + i)).collect();
        let mut rng = rand::rngs::StdRng::seed_from_u64(17);
        let mut reads: Vec<Vec<u8>> = vec![vec![], b"ACG".to_vec()];
        for i in 0..200 {
            let mut read = Vec::new();
            for _ in 0..rng.gen_range(1, 5) {
                let seq = &seqs[rng.gen_range(0, seqs.len())];
                let len = rng.gen_range(10, 120);
                let start = rng.gen_range(0, seq.len() - len);
                let piece = seq[start..start + len].to_vec();
                match rng.gen_range(0, 6) {
                    0 | 1 => read.extend(piece),
                    2 | 3 => read.extend(rc_of(&piece)),
                    4 => read.extend(crate::util::gen_random_dna_string(len, 3000 + i as u64)),
                    _ => {
                        let mut piece = if rng.gen::<bool>() { piece } else { rc_of(&piece) };
                        for c in piece.iter_mut() {
                            if rng.gen::<f64>() < 0.03 {
                                *c = b"ACGT"[rng.gen_range(0, 4)];
                            }
                        }
                        read.extend(piece);
                    }
                }
            }
            if i % 17 == 0 && read.len() > 2 {
                let j = read.len() / 2;
                read[j] = b'N';
            }
            reads.push(read);
        }
        let queries: Vec<&[u8]> = reads.iter().map(|r| r.as_slice()).collect();

        fn check<SS: SubsetSeq>(lookup: KmerLookupIndex<SS>, queries: &[&[u8]], name: &str) {
            assert!(lookup.canonical);
            let (sbwt, k) = (lookup.sbwt, lookup.k);
            let result = lookup.streaming_search(queries);
            assert_eq!(result.len(), queries.len());
            for (read, ranks) in queries.iter().zip(result.iter()) {
                assert_eq!(ranks.len(), (read.len() + 1).saturating_sub(k));
                for (w, rank) in ranks.iter().enumerate() {
                    let kmer = &read[w..w + k];
                    let mut rc = kmer.to_vec();
                    crate::util::reverse_complement_in_place(&mut rc);
                    let (f, b) = (sbwt.search(kmer).map(|I| I.start), sbwt.search(&rc).map(|I| I.start));
                    match rank {
                        None => assert!(f.is_none() && b.is_none(), "{}, k = {}, window {} of {}", name, k, w, String::from_utf8_lossy(read)),
                        Some((x, orientation)) => assert!(if *orientation == Orientation::Reverse { b } else { f } == Some(*x), "{}, k = {}, window {} of {}", name, k, w, String::from_utf8_lossy(read)),
                    }
                }
            }
        }
        // Some sequences in both orientations
        let mut redundant = seqs.clone();
        redundant.push(rc_of(&seqs[0]));
        redundant.push(rc_of(&seqs[3][50..200]));
        for k in [5, 21, 31, 32] {
            let one_seqs = crate::sbwt::one_orientation_pieces(&seqs, k); // One orientation of the k-mers of seqs
            for p in [0, 4, 8].into_iter().filter(|&p| p <= k) { // The method needs p <= k
                let (mut one, _, one_sufgroups) = crate::BitPackedKmerSortingMem::new_from_vecs(&one_seqs, k).one_orientation(true).run_with_sufgroups();
                one.set_lookup_table(crate::PrefixLookupTable::new(&one, p));
                let name = format!("one orientation, p = {}", p);
                check(KmerLookupIndex::new(&one, &one_sufgroups, true), &queries, &name);
                // Query batches of fewer reads than slots (32), fewer than a wave (16), and
                // just over 32
                for n_reads in [1, 2, 15, 16, 31, 32, 33, 50] {
                    for start in [0, 2, 40] {
                        check(KmerLookupIndex::new(&one, &one_sufgroups, true), &queries[start..start + n_reads], &format!("{}, {} reads from {}", name, n_reads, start));
                    }
                }
                let (mut full, _, full_sufgroups) = crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true).run_with_sufgroups();
                full.set_lookup_table(crate::PrefixLookupTable::new(&full, p));
                check(KmerLookupIndex::new(&full, &full_sufgroups, true), &queries, &format!("reverse complements, p = {}", p));
                // A one-orientation build refuses this input, so it is built plain and searched in
                // both orientations
                let (mut red, _, red_sufgroups) = crate::BitPackedKmerSortingMem::new_from_vecs(&redundant, k).run_with_sufgroups();
                red.set_lookup_table(crate::PrefixLookupTable::new(&red, p));
                check(KmerLookupIndex::new(&red, &red_sufgroups, true), &queries, &format!("some in both orientations, p = {}", p));
            }
            let interleaved = crate::BitPackedKmerSortingMem::new_from_vecs(&one_seqs, k).one_orientation(true)
                .subset_seq::<crate::SubsetInterleavedMatrix>().run_with_sufgroups();
            check(KmerLookupIndex::new(&interleaved.0, &interleaved.2, true), &queries, "interleaved matrix");
            let correction_sets = crate::BitPackedKmerSortingMem::new_from_vecs(&one_seqs, k).one_orientation(true)
                .subset_seq::<crate::SubsetCorrectionSets>().run_with_sufgroups();
            check(KmerLookupIndex::new(&correction_sets.0, &correction_sets.2, true), &queries, "correction sets");
        }
    }

    // SbwtIndex::lookup_kmers gives for every k-mer the colex rank that SbwtIndex::search gives
    // (with both_orientations: that of the k-mer, else that of its reverse complement): mosaic
    // reads of pieces in either orientation, random pieces, substitutions and an N; indexes with
    // reverse complements, with one orientation and with some sequences in both; several index
    // types, k (also above 64), prefix lookup table lengths (also longer than k), and numbers of
    // reads (fewer than a wave, for the padded waves and the single searches).
    #[test]
    fn lookup_kmers_matches_search() {
        use rand::{Rng, SeedableRng};
        let rc_of = |s: &[u8]| { let mut r = s.to_vec(); crate::util::reverse_complement_in_place(&mut r); r };
        let seqs: Vec<Vec<u8>> = (0..6_u64).map(|i| crate::util::gen_random_dna_string(300 + 31 * i as usize, 255 + i)).collect();
        let mut rng = rand::rngs::StdRng::seed_from_u64(27);
        let mut reads: Vec<Vec<u8>> = vec![vec![], b"ACG".to_vec()];
        for i in 0..150 {
            let mut read = Vec::new();
            for _ in 0..rng.gen_range(1, 5) {
                let seq = &seqs[rng.gen_range(0, seqs.len())];
                let len = rng.gen_range(10, 150);
                let start = rng.gen_range(0, seq.len() - len);
                let piece = seq[start..start + len].to_vec();
                match rng.gen_range(0, 6) {
                    0 | 1 => read.extend(piece),
                    2 | 3 => read.extend(rc_of(&piece)),
                    4 => read.extend(crate::util::gen_random_dna_string(len, 4000 + i as u64)),
                    _ => read.extend(piece.iter().map(|&c| if rng.gen::<f64>() < 0.03 { b"ACGT"[rng.gen_range(0, 4)] } else { c })),
                }
            }
            if i % 13 == 0 && read.len() > 2 {
                let j = read.len() / 2;
                read[j] = b'N';
            }
            reads.push(read);
        }
        let queries: Vec<&[u8]> = reads.iter().map(|r| r.as_slice()).collect();

        fn check<SS: SubsetSeq>(sbwt: &SbwtIndex<SS>, queries: &[&[u8]], name: &str) {
            let k = sbwt.k();
            for both in [false, true] {
                let result = sbwt.lookup_kmers(queries, both);
                assert_eq!(result.len(), queries.len());
                for (read, ranks) in queries.iter().zip(result.iter()) {
                    let expected: Vec<Option<(usize, Orientation)>> = if read.len() < k { vec![] } else {
                        read.windows(k).map(|kmer| {
                            let mut rc = kmer.to_vec();
                            crate::util::reverse_complement_in_place(&mut rc);
                            let f = sbwt.search(kmer).map(|I| (I.start, Orientation::Forward));
                            if both { f.or_else(|| sbwt.search(&rc).map(|I| (I.start, Orientation::Reverse))) } else { f }
                        }).collect()
                    };
                    assert_eq!(*ranks, expected, "{}, k = {}, both = {}, read {}", name, k, both, String::from_utf8_lossy(read));
                }
            }
        }
        let mut redundant = seqs.clone();
        redundant.push(rc_of(&seqs[1]));
        for k in [5, 21, 31, 32, 63, 70] {
            let one_seqs = crate::sbwt::one_orientation_pieces(&seqs, k); // One orientation of the k-mers of seqs
            for p in [0, 4, 8] {
                let set_p = |mut sbwt: SbwtIndex<crate::SubsetMatrix>| { sbwt.set_lookup_table(crate::PrefixLookupTable::new(&sbwt, p)); sbwt };
                let full = set_p(crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true).run().0);
                check(&full, &queries, &format!("reverse complements, p = {}", p));
                let one = set_p(crate::BitPackedKmerSortingMem::new_from_vecs(&one_seqs, k).one_orientation(true).run().0);
                check(&one, &queries, &format!("one orientation, p = {}", p));
                for n_reads in [1, 2, 15, 16, 17, 33] {
                    check(&one, &queries[2..2 + n_reads], &format!("one orientation, p = {}, {} reads", p, n_reads));
                }
                let red = set_p(crate::BitPackedKmerSortingMem::new_from_vecs(&redundant, k).run().0); // A one-orientation build refuses this input
                check(&red, &queries, &format!("some in both orientations, p = {}", p));
            }
            let interleaved = crate::BitPackedKmerSortingMem::new_from_vecs(&one_seqs, k).one_orientation(true)
                .subset_seq::<crate::SubsetInterleavedMatrix>().run().0;
            check(&interleaved, &queries, "interleaved matrix");
            let correction_sets = crate::BitPackedKmerSortingMem::new_from_vecs(&one_seqs, k).one_orientation(true)
                .subset_seq::<crate::SubsetCorrectionSets>().run().0;
            check(&correction_sets, &queries, "correction sets");
        }
    }

    // Sufgroups::from_lcs, Sufgroups::from_lcs_reader and Sufgroups::from_sbwt (with and without
    // low_ram) give the suffix group marks the builders give.
    #[test]
    fn sufgroups_from_lcs_and_sbwt() {
        let seqs: Vec<Vec<u8>> = (0..6_u64).map(|i| crate::util::gen_random_dna_string(200 + 31 * i as usize, 31 + i)).collect();
        for k in [3, 5, 31] {
            for add_rev_comp in [false, true] {
                let (sbwt, lcs, sufgroups) = crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k)
                    .add_rev_comp(add_rev_comp).build_lcs(true).run_with_sufgroups();
                let lcs = lcs.unwrap();
                assert_eq!(Sufgroups::from_lcs(&lcs, k), sufgroups, "k = {}", k);
                let mut file = vec![];
                lcs.serialize(&mut file).unwrap();
                assert_eq!(Sufgroups::from_lcs_reader(&mut file.as_slice(), k).unwrap(), sufgroups, "k = {}, from the file", k);
                assert_eq!(Sufgroups::from_sbwt(&sbwt, 2, false), sufgroups, "k = {}", k);
                assert_eq!(Sufgroups::from_sbwt(&sbwt, 2, true), sufgroups, "k = {}, low ram", k);
            }
        }
    }

    // The file of Sufgroups is that of the suffix group marks of Themisto 2: the number of bits as a
    // little-endian u64, then the bits in 64-bit words, little-endian (bit i in bit i % 64 of word
    // i / 64); and it loads back to the same suffix group marks.
    #[test]
    fn sufgroups_file_format() {
        for len in [0_usize, 1, 63, 64, 65, 130] {
            let marks: bitvec::vec::BitVec = (0..len).map(|i| i % 3 == 0 || i % 7 == 1).collect();
            let sufgroups = Sufgroups::new(marks.clone());
            let mut expected = (len as u64).to_le_bytes().to_vec();
            for w in 0..len.div_ceil(64) {
                let word = (w * 64..std::cmp::min(len, (w + 1) * 64)).filter(|&i| marks[i]).fold(0_u64, |word, i| word | 1 << (i % 64));
                expected.extend(word.to_le_bytes());
            }
            let mut buf = vec![];
            assert_eq!(sufgroups.serialize(&mut buf).unwrap(), buf.len());
            assert_eq!(buf, expected, "len {}", len);
            let loaded = Sufgroups::load(&mut buf.as_slice()).unwrap();
            assert_eq!(loaded, sufgroups);
            assert_eq!(loaded.len(), len);
            assert_eq!(loaded.size_in_bytes(), 8 * len.div_ceil(64));
        }
    }

    // Sufgroups::group gives the range from the last suffix group mark at or before x to the next one after
    // x, for suffix group marks across word boundaries, dense and sparse, and with bits set past the end in the
    // last word (as a loaded file may have).
    #[test]
    fn sufgroups_group() {
        for len in [1_usize, 2, 63, 64, 65, 127, 128, 129, 300, 1000] {
            for density in [1, 3, 70, 500] {
                let mut marks: bitvec::vec::BitVec = (0..len).map(|i| i == 0 || (i * 7919) % density == 0).collect();
                let sufgroups = Sufgroups::new(marks.clone());
                for x in 0..len {
                    let start = (0..=x).rev().find(|&i| marks[i]).unwrap();
                    let end = (x + 1..len).find(|&i| marks[i]).unwrap_or(len);
                    assert_eq!(sufgroups.group(x), start..end, "len {}, density {}, x {}", len, density, x);
                    sufgroups.prefetch(x);
                }
                // Bits past the end of the suffix group marks in the last word do not count
                let words = len.div_ceil(64);
                marks.resize(words * 64, true);
                marks.truncate(len);
                let sufgroups = Sufgroups::new(marks.clone());
                let last = len - 1;
                let start = (0..=last).rev().find(|&i| marks[i]).unwrap();
                assert_eq!(sufgroups.group(last), start..len);
            }
        }
    }
}
