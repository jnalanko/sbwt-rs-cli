//! From an index that is [Closed](crate::RevCompProperty::Closed) under reverse complements to a
//! one-orientation index ([Disjoint](crate::RevCompProperty::Disjoint)), without exporting unitigs
//! or sorting k-mers.
//!
//! In a Closed index, the reverse complement of a unitig is also a unitig: its twin. Keeping one
//! twin of every pair keeps one orientation of every k-mer. A unitig without a predecessor costs up
//! to k - 1 dummy nodes, so the twins are chosen with the BFS of
//! [optimize_unitig_orientation](crate::optimize_unitig_orientation), which makes the kept unitigs
//! link up. The edges are those of the index, so no (k-1)-mers need to be stored or sorted.

use std::collections::VecDeque;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering::Relaxed};
use std::sync::Arc;

use bitvec::prelude::*;
use rayon::prelude::*;

use crate::atomic_bitmap::AtomicBitmap;
use crate::interleaved_rank::InterleavedRank;
use crate::kmer_lookup_index::{search_wave, Sufgroups};
use crate::sbwt::{complement, RevCompProperty, SbwtIndex};
use crate::sbwt_index_variant::{SbwtIndexType, SbwtIndexVariant};
use crate::subsetseq::SubsetSeq;
use crate::util::{reverse_complement_in_place, to_u64_words, DNA_ALPHABET};

/// Why an index could not be filtered to one orientation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RevCompFilterError {
    /// The index has no [select support](SbwtIndex::build_select).
    MissingSelectSupport,
    /// The index is not marked [Closed](RevCompProperty::Closed), but has this property.
    NotMarkedClosed(RevCompProperty),
    /// The index is marked [Closed](RevCompProperty::Closed), but the reverse complement of some
    /// k-mer is not in it.
    NotClosed,
}

impl std::fmt::Display for RevCompFilterError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::MissingSelectSupport => write!(f, "the index has no select support"),
            Self::NotMarkedClosed(property) => write!(f, "the index must be marked Closed under reverse complements, but it is marked {:?}", property),
            Self::NotClosed => write!(f, "the index is marked Closed under reverse complements, but some k-mer does not have its reverse complement in it"),
        }
    }
}

impl std::error::Error for RevCompFilterError {}

/// The index with one k-mer of every pair of a k-mer and its reverse complement in `index`, marked
/// [Disjoint](RevCompProperty::Disjoint), in the same subset sequence type. The index must be marked
/// [Closed](RevCompProperty::Closed) and have select support. For an index marked
/// [Unknown](RevCompProperty::Unknown), find the property first with
/// [SbwtIndex::find_rev_comp_property]: a wrong mark is not always detected here. With several
/// threads, the orientations that are kept can vary between runs.
pub fn filter_to_one_orientation(
    index: SbwtIndexVariant,
    sufgroups: Sufgroups,
    new_prefix_lookup_table_length: usize,
    n_threads: usize,
) -> Result<SbwtIndexVariant, RevCompFilterError> {
    if index.rev_comp != RevCompProperty::Closed {
        return Err(RevCompFilterError::NotMarkedClosed(index.rev_comp));
    }
    let p = new_prefix_lookup_table_length;
    let filtered = match index.index {
        SbwtIndexType::SubsetMatrix(sbwt) => SbwtIndexType::SubsetMatrix(filter_closed(sbwt, sufgroups, p, n_threads)?),
        SbwtIndexType::SubsetCorrectionSets(sbwt) => SbwtIndexType::SubsetCorrectionSets(filter_closed(sbwt, sufgroups, p, n_threads)?),
        SbwtIndexType::SubsetInterleavedMatrix(sbwt) => SbwtIndexType::SubsetInterleavedMatrix(filter_closed(sbwt, sufgroups, p, n_threads)?),
    };
    Ok(SbwtIndexVariant::new(filtered, RevCompProperty::Disjoint))
}

// filter_to_one_orientation for an index that is known to be marked Closed
fn filter_closed<SS: SubsetSeq + Send + Sync + Clone>(sbwt: SbwtIndex<SS>, sufgroups: Sufgroups, new_prefix_lookup_table_length: usize, n_threads: usize) -> Result<SbwtIndex<SS>, RevCompFilterError> {
    let keep = mark_one_orientation(&sbwt, &sufgroups, n_threads)?;
    let group_starts = to_u64_words(sufgroups.into_marks());
    crate::filter(Arc::new(sbwt), keep, Some(group_starts), new_prefix_lookup_table_length, false, n_threads)
        .map_err(|_| RevCompFilterError::MissingSelectSupport)
}

/// Marks one k-mer of every pair of a k-mer and its reverse complement in a Closed index: one bit
/// per node of `sbwt`, for [filter](crate::filter). The bits of the dummy nodes have no meaning.
///
/// Takes 16 bytes per unitig (each twin counted) and about 2 bits per node of working space.
pub fn mark_one_orientation<SS: SubsetSeq + Sync>(sbwt: &SbwtIndex<SS>, sufgroups: &Sufgroups, n_threads: usize) -> Result<BitVec<u64, Lsb0>, RevCompFilterError> {
    assert_eq!(sufgroups.len(), sbwt.n_sets(), "the suffix-group bit vector does not belong to the index");
    if !sbwt.sbwt().has_select_support() {
        return Err(RevCompFilterError::MissingSelectSupport);
    }
    let thread_pool = rayon::ThreadPoolBuilder::new().num_threads(n_threads).build().unwrap();
    thread_pool.install(|| {
        log::info!("Marking the first k-mers of the unitigs");
        let dummies = sbwt.compute_dummy_node_marks();
        let n_dummies = dummies.count_ones();
        let unitigs = Unitigs::new(sbwt, sufgroups.marks(), &dummies);

        // The dummy nodes are covered from the start, so that only the cyclic unitigs are left
        // uncovered by find_twins
        let covered = into_atomic(dummies);

        log::info!("Finding the reverse complements of {} unitigs", unitigs.n_unitigs);
        let twins = unitigs.find_twins(&covered)?;

        log::info!("Choosing the orientations");
        let keep = unitigs.choose_orientations(&twins);
        let Twins { ends, twin } = twins;
        drop(ends);

        let dropped_cycle_parts = unitigs.cover_cycles(&covered)?;

        log::info!("Unmarking the k-mers that are not kept");
        unitigs.uncover_dropped(&twin, &keep, &covered);
        for (start, len) in dropped_cycle_parts {
            unitigs.uncover(start, len, &covered);
        }

        // Only a k-mer of even length can be its own reverse complement
        let kept = covered.into_bitvec_u64();
        let n_kept = kept.count_ones() - n_dummies;
        log::info!("Keeping {} of {} k-mers", n_kept, sbwt.n_kmers());
        if 2 * n_kept < sbwt.n_kmers() || (sbwt.k() % 2 == 1 && 2 * n_kept != sbwt.n_kmers()) {
            return Err(RevCompFilterError::NotClosed);
        }
        Ok(kept)
    })
}

fn into_atomic(bits: bitvec::vec::BitVec) -> AtomicBitmap {
    let len = bits.len();
    AtomicBitmap { data: bits.into_vec().into_iter().map(|w| AtomicU64::new(w as u64)).collect(), len }
}

// Marks a unitig whose twin has not been found yet
const NONE: u64 = u64::MAX;

// Nodes per parallel task
const CHUNK: usize = 1 << 16;

// The last node of each acyclic unitig, and the unitig that is its reverse complement
struct Twins {
    ends: Vec<AtomicU64>,
    twin: Vec<AtomicU64>,
}

// The unitigs of an index. An acyclic unitig is identified by the rank of its first node among the
// first nodes of all acyclic unitigs.
struct Unitigs<'a, SS: SubsetSeq> {
    sbwt: &'a SbwtIndex<SS>,
    group_starts: &'a bitvec::vec::BitVec,
    is_start: InterleavedRank,
    n_unitigs: usize,
}

impl<'a, SS: SubsetSeq + Sync> Unitigs<'a, SS> {

    // The nodes of a (k-1)-suffix group have the same out-neighbors, and the in-neighbors of those
    // are exactly the group. So an out-neighbor starts a unitig unless the group has exactly one
    // k-mer and one out-edge. Going by groups avoids a select per node.
    fn new(sbwt: &'a SbwtIndex<SS>, group_starts: &'a bitvec::vec::BitVec, dummies: &bitvec::vec::BitVec) -> Self {
        let n = sbwt.n_sets();
        let is_start = AtomicBitmap::new(n);
        (0..n.div_ceil(CHUNK)).into_par_iter().for_each(|chunk| {
            let range = chunk * CHUNK..((chunk + 1) * CHUNK).min(n);
            let mut out_chars = Vec::<u8>::new();
            for s in group_starts[range.clone()].iter_ones().map(|i| range.start + i) {
                out_chars.clear();
                sbwt.sbwt().append_set_to_buf(s, &mut out_chars);
                let mut end = s + 1;
                while end < n && !group_starts[end] {
                    end += 1;
                }
                let n_kmers = end - s - dummies[s] as usize; // Only the first node can be a dummy
                if n_kmers == 1 && out_chars.len() == 1 {
                    continue;
                }
                for &c in &out_chars {
                    let v = sbwt.lf_step(s, c as usize);
                    if !dummies[v] {
                        is_start.set(v, true);
                    }
                }
            }
        });
        let words: Vec<u64> = is_start.data.into_iter().map(|w| w.into_inner()).collect();
        let is_start = InterleavedRank::new(&words, n);
        let n_unitigs = is_start.rank(n);
        Self { sbwt, group_starts, is_start, n_unitigs }
    }

    // The out-edges of a node are stored at the first node of its group
    fn group_start(&self, mut v: usize) -> usize {
        while !self.group_starts[v] {
            v -= 1;
        }
        v
    }

    // The out-neighbor of v with the smallest edge character, and the character
    fn step(&self, v: usize) -> Option<(usize, usize)> {
        let s = self.group_start(v);
        let c = (0..DNA_ALPHABET.len()).find(|&c| self.sbwt.sbwt().set_contains(s, c as u8))?;
        Some((self.sbwt.lf_step(s, c), c))
    }

    // The next node of the unitig of v. All out-neighbors of the last node start unitigs, so it is
    // enough to look at one.
    fn next_in_unitig(&self, v: usize) -> Option<(usize, usize)> {
        self.step(v).filter(|&(u, _)| !self.is_start.get(u))
    }

    // Calls f(state, unitig, first node) for all acyclic unitigs in parallel, each task with its
    // own state, and `finish` on the state in the end.
    fn for_each_acyclic<T>(&self, init: impl Fn() -> T + Sync, f: impl Fn(&mut T, usize, usize) + Sync, finish: impl Fn(&mut T) + Sync) {
        let n = self.sbwt.n_sets();
        (0..n.div_ceil(CHUNK)).into_par_iter().for_each(|chunk| {
            let range = chunk * CHUNK..((chunk + 1) * CHUNK).min(n);
            let mut id = self.is_start.rank(range.start);
            let mut state = init();
            self.is_start.for_each_one(range, |v| {
                f(&mut state, id, v);
                id += 1;
            });
            finish(&mut state);
        });
    }

    // Finds the end and the twin of each acyclic unitig, and covers the nodes of the unitigs. The
    // twin starts with the reverse complement of the last k-mer.
    fn find_twins(&self, covered: &AtomicBitmap) -> Result<Twins, RevCompFilterError> {
        // The searches of a task that have not been run yet
        struct Pending { rc_kmers: Vec<u8>, ids: Vec<usize>, labels: Vec<u8> }
        const MAX_PENDING: usize = 1024;

        let k = self.sbwt.k();
        let new_array = || (0..self.n_unitigs).into_par_iter().map(|_| AtomicU64::new(NONE)).collect::<Vec<_>>();
        let twins = Twins { ends: new_array(), twin: new_array() };
        let not_closed = AtomicBool::new(false);

        let run_searches = |p: &mut Pending| {
            self.search_all(&p.rc_kmers, |i, found| {
                match found.filter(|&v| self.is_start.get(v)) {
                    Some(v) => {
                        let (id, other) = (p.ids[i], self.is_start.rank(v));
                        twins.twin[id].store(other as u64, Relaxed);
                        twins.twin[other].store(id as u64, Relaxed);
                    },
                    None => not_closed.store(true, Relaxed),
                }
            });
            p.rc_kmers.clear();
            p.ids.clear();
        };

        self.for_each_acyclic(
            || Pending { rc_kmers: Vec::new(), ids: Vec::new(), labels: Vec::new() },
            |p, id, start| {
                if not_closed.load(Relaxed) {
                    return;
                }
                // Walk to the end, with at least the last k labels (or all) in p.labels
                p.labels.clear();
                let mut end = start;
                covered.set(start, true);
                while let Some((u, c)) = self.next_in_unitig(end) {
                    covered.set(u, true);
                    end = u;
                    if p.labels.len() == 2 * k {
                        p.labels.copy_within(k.., 0);
                        p.labels.truncate(k);
                    }
                    p.labels.push(DNA_ALPHABET[c]);
                }
                twins.ends[id].store(end as u64, Relaxed);

                // If the twin has been processed already, it has stored this unitig as its twin.
                // This saves about half of the searches.
                if twins.twin[id].load(Relaxed) != NONE {
                    return;
                }

                // The characters of the last k-mer from last to first: first the labels, then the
                // rest from the end of the first k-mer, with as few inverse steps as possible
                let from_labels = p.labels.len().min(k);
                let kmer_begin = p.rc_kmers.len();
                p.rc_kmers.extend(p.labels.iter().rev().take(k).map(|&c| complement(c)));
                let mut v = start;
                for i in from_labels..k {
                    p.rc_kmers.push(complement(self.sbwt.inlabel(v).unwrap()));
                    if i + 1 < k {
                        v = self.sbwt.inverse_lf_step(v).unwrap();
                    }
                }
                debug_assert_eq!(p.rc_kmers.len(), kmer_begin + k);
                p.ids.push(id);
                if p.ids.len() == MAX_PENDING {
                    run_searches(p);
                }
            },
            run_searches,
        );

        if not_closed.into_inner() { Err(RevCompFilterError::NotClosed) } else { Ok(twins) }
    }

    // Searches the k-mers concatenated in `kmers`, and calls f(i, node of the i-th k-mer if found)
    fn search_all(&self, kmers: &[u8], mut f: impl FnMut(usize, Option<usize>)) {
        const WAVE: usize = 16;
        let k = self.sbwt.k();
        let table = self.sbwt.get_lookup_table();
        let skip = if k >= table.prefix_length { table.prefix_length } else { 0 };
        for (w, wave) in kmers.chunks(WAVE * k).enumerate() {
            let count = wave.len() / k;
            // A last wave of fewer k-mers is padded with repeats of its first k-mer
            let slots: [usize; WAVE] = std::array::from_fn(|i| if i < count { i } else { 0 });
            let found = search_wave(self.sbwt, &slots, |i| {
                let kmer = &wave[i * k..(i + 1) * k];
                let start = if skip > 0 { table.lookup(&kmer[..skip]) } else { 0..self.sbwt.n_sets() };
                (start, &kmer[skip..])
            });
            for (i, result) in found.iter().take(count).enumerate() {
                f(w * WAVE + i, result.as_ref().ok().map(|interval| interval.start));
            }
        }
    }

    // One bit per acyclic unitig: whether it is kept. For a unitig that is its own twin, whether
    // its first half is kept and not its second half.
    //
    // From every unitig not visited yet, a BFS goes forward and another one backward, without
    // switching direction. Going backward from a unitig is going forward from its twin, and then
    // keeping the twins of the unitigs visited.
    //
    // Every thread runs its own searches, and a pair of twins belongs to the search that visits it
    // first. So also with many threads, a unitig that is visited going forward has a predecessor
    // that is kept. Only where searches meet can the orientations disagree. A single search is too
    // narrow in a genome graph to be worth splitting between threads.
    fn choose_orientations(&self, twins: &Twins) -> BitVec {
        const ROOTS_PER_BLOCK: usize = 256;
        let twin = |id: usize| twins.twin[id].load(Relaxed) as usize;
        let keep = AtomicBitmap::new(self.n_unitigs);
        let visited = AtomicBitmap::new(self.n_unitigs); // Only the smaller id of each pair is marked
        // Whether this call was the first to visit the pair. The read avoids most of the writes to
        // memory shared by the threads.
        let visit = |id: usize, twin: usize| {
            let pair = id.min(twin);
            !visited.get(pair) && !visited.test_and_set(pair)
        };
        let search = |root: usize, forward: bool, queue: &mut VecDeque<usize>| {
            queue.push_back(root);
            while let Some(id) = queue.pop_front() {
                let s = self.group_start(twins.ends[id].load(Relaxed) as usize);
                for c in (0..DNA_ALPHABET.len()).filter(|&c| self.sbwt.sbwt().set_contains(s, c as u8)) {
                    let next = self.is_start.rank(self.sbwt.lf_step(s, c));
                    let next_twin = twin(next);
                    if !visit(next, next_twin) {
                        continue;
                    }
                    if forward {
                        keep.set(next, true);
                    } else if next_twin != next {
                        keep.set(next_twin, true);
                    }
                    if next_twin != next { // Else only the half that links to `id` is kept
                        queue.push_back(next);
                    }
                }
            }
        };
        let next_block = AtomicUsize::new(0);
        rayon::broadcast(|_| {
            let mut queue = VecDeque::<usize>::new();
            loop {
                let block_start = next_block.fetch_add(ROOTS_PER_BLOCK, Relaxed);
                if block_start >= self.n_unitigs {
                    break;
                }
                for root in block_start..(block_start + ROOTS_PER_BLOCK).min(self.n_unitigs) {
                    let root_twin = twin(root);
                    if !visit(root, root_twin) {
                        continue;
                    }
                    keep.set(root, true);
                    if root_twin != root { // Else the end of the root is not kept
                        search(root, true, &mut queue);
                    }
                    search(root_twin, false, &mut queue);
                }
            }
        });
        keep.into_bitvec()
    }

    // Covers the cyclic unitigs, which are the nodes not covered yet, and returns the parts of them
    // that are not kept, as first nodes and numbers of nodes. A cyclic unitig has no edges to other
    // unitigs, so it does not matter which twin is kept. Not parallel, as there are usually few.
    fn cover_cycles(&self, covered: &AtomicBitmap) -> Result<Vec<(usize, usize)>, RevCompFilterError> {
        let not_closed = RevCompFilterError::NotClosed;
        let mut dropped = Vec::<(usize, usize)>::new();
        let mut rc_kmer = Vec::<u8>::new();
        for w in 0..covered.data.len() {
            loop {
                let v = w * 64 + covered.data[w].load(Relaxed).trailing_ones() as usize;
                if v >= (w * 64 + 64).min(covered.len) {
                    break;
                }
                rc_kmer.clear();
                self.sbwt.push_kmer_to_vec(v, &mut rc_kmer);
                reverse_complement_in_place(&mut rc_kmer);
                let rc = self.sbwt.search(&rc_kmer).ok_or(not_closed)?.start;

                let (len, rc_pos) = self.cover_cycle(v, rc, covered);
                if let Some(j) = rc_pos {
                    // Its own twin: the reverse complement of node i is node j - i modulo len. So
                    // the nodes from j / 2 to (j + len) / 2 have one node of each pair.
                    let last_kept = (j + len) / 2;
                    let n_dropped = len - (last_kept - j.div_ceil(2) + 1);
                    if n_dropped > 0 {
                        let first_dropped = (0..(last_kept + 1) % len).fold(v, |u, _| self.step(u).unwrap().0);
                        dropped.push((first_dropped, n_dropped));
                    }
                } else {
                    if covered.get(rc) || self.cover_cycle(rc, v, covered) != (len, None) {
                        return Err(not_closed);
                    }
                    dropped.push((rc, len));
                }
            }
        }
        Ok(dropped)
    }

    // Covers the cyclic unitig of v. Returns its length, and the distance from v to `target` if
    // that is in it.
    fn cover_cycle(&self, v: usize, target: usize, covered: &AtomicBitmap) -> (usize, Option<usize>) {
        let (mut u, mut len, mut target_pos) = (v, 0, None);
        loop {
            covered.set(u, true);
            if u == target {
                target_pos = Some(len);
            }
            len += 1;
            u = self.step(u).unwrap().0; // Every node of a cycle has an out-neighbor
            if u == v {
                return (len, target_pos);
            }
        }
    }

    // Uncovers the parts of the acyclic unitigs that are not kept
    fn uncover_dropped(&self, twin: &[AtomicU64], keep: &BitVec, covered: &AtomicBitmap) {
        self.for_each_acyclic(|| (), |_, id, start| {
            if twin[id].load(Relaxed) != id as u64 {
                if !keep[id] {
                    self.uncover(start, usize::MAX, covered);
                }
                return;
            }
            // Its own twin: the reverse complement of node i is node len - 1 - i
            let len = 1 + std::iter::successors(self.next_in_unitig(start), |&(v, _)| self.next_in_unitig(v)).count();
            if keep[id] {
                let last_kept = (0..len.div_ceil(2) - 1).fold(start, |v, _| self.step(v).unwrap().0);
                if let Some((v, _)) = self.next_in_unitig(last_kept) {
                    self.uncover(v, usize::MAX, covered);
                }
            } else {
                self.uncover(start, len / 2, covered);
            }
        }, |_| ());
    }

    // Uncovers `len` nodes from v on, or up to the end of the unitig if that comes first
    fn uncover(&self, mut v: usize, len: usize, covered: &AtomicBitmap) {
        for i in 0..len {
            covered.set(v, false);
            if i + 1 == len {
                break;
            }
            match self.next_in_unitig(v) {
                Some((u, _)) => v = u,
                None => break,
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::util::gen_random_dna_string;
    use crate::BitPackedKmerSortingMem;
    use std::collections::HashSet;

    fn reverse_complement(s: &[u8]) -> Vec<u8> {
        let mut rc = s.to_vec();
        reverse_complement_in_place(&mut rc);
        rc
    }

    // Filters the Closed index of `seqs`, and checks that the result has exactly one k-mer of every
    // pair and is the index that is built from scratch from its k-mers. Returns the result.
    fn filter_and_check(seqs: &[Vec<u8>], k: usize, n_threads: usize, what: &str) -> SbwtIndex<crate::SubsetMatrix> {
        let (full, _, sufgroups) = BitPackedKmerSortingMem::new_from_vecs(seqs, k).add_rev_comp(true).build_select_support(true).run_with_sufgroups();
        let closed = SbwtIndexVariant::new(SbwtIndexType::SubsetMatrix(full.clone()), RevCompProperty::Closed);
        let result = filter_to_one_orientation(closed, sufgroups, full.get_lookup_table().prefix_length, n_threads).unwrap();
        assert_eq!(result.rev_comp, RevCompProperty::Disjoint);
        let SbwtIndexType::SubsetMatrix(result) = result.index else { panic!("the subset sequence type changed") };

        let mut kept = HashSet::<Vec<u8>>::new();
        result.visit_all_kmers(|x| { kept.insert(x.to_vec()); });
        let mut n_pairs = 0;
        full.visit_all_kmers(|x| {
            let rc = reverse_complement(x);
            n_pairs += (x <= rc.as_slice()) as usize;
            assert!(kept.contains(x) != kept.contains(&rc) || (x == rc && kept.contains(x)), "{}: {}", what, String::from_utf8_lossy(x));
        });
        assert_eq!(kept.len(), n_pairs, "{}", what);

        let kept: Vec<Vec<u8>> = kept.into_iter().collect();
        let (expected, _) = BitPackedKmerSortingMem::new_from_vecs(&kept, k).run();
        assert_eq!(result.sbwt().clone().into_bitvectors(), expected.sbwt().clone().into_bitvectors(), "{}", what);
        result
    }

    // Small k gives dense graphs with many branches, k-mers and unitigs that are their own reverse
    // complement, and self-loops.
    #[test]
    fn one_kmer_of_every_pair_is_kept() {
        for k in 3..=9 {
            for seed in 0..60 {
                let seqs: Vec<Vec<u8>> = (0..1 + seed % 3).map(|i| gen_random_dna_string(k + (7 * seed as usize) % 90, 1000 * seed + i)).collect();
                filter_and_check(&seqs, k, 3, &format!("k {}, seed {}", k, seed));
            }
        }
    }

    // Cyclic unitigs, also ones that are their own reverse complement
    #[test]
    fn cyclic_unitigs() {
        for k in [6, 7, 20, 21] {
            for len in [1, 2, 3, 10, 40, 41] {
                let s = gen_random_dna_string(len, 5 + len as u64);
                for cycle in [s.clone(), [s.clone(), reverse_complement(&s)].concat()] {
                    let circular: Vec<u8> = cycle.iter().cycle().take(cycle.len() + k - 1).copied().collect();
                    let linear = gen_random_dna_string(50, 99);
                    filter_and_check(std::slice::from_ref(&circular), k, 3, &format!("cycle, k {}, length {}", k, len));
                    filter_and_check(&[circular, linear], k, 3, &format!("cycle and line, k {}, length {}", k, len));
                }
            }
        }
    }

    // All unitigs of a genome with repeats are before or after each other in the genome, so
    // consistent orientations need only the dummy nodes of one source. With more threads, there can
    // be more sources where the searches meet.
    #[test]
    fn kept_unitigs_link_up() {
        let k = 21;
        let repeats: Vec<Vec<u8>> = (0..5).map(|i| gen_random_dna_string(50, i)).collect();
        let genome: Vec<u8> = (0..200).flat_map(|i| [gen_random_dna_string(30, 100 + i), repeats[i as usize % 5].clone()].concat()).collect();
        let result = filter_and_check(&[genome], k, 1, "genome with repeats");
        assert_eq!(result.n_sets() - result.n_kmers(), k);
    }

    // The searches one after another, as in unitig_flipper
    fn serial_bfs(unitigs: &Unitigs<crate::SubsetMatrix>, twins: &Twins) -> BitVec {
        let twin = |id: usize| twins.twin[id].load(Relaxed) as usize;
        let mut keep: BitVec = bitvec![0; unitigs.n_unitigs];
        let mut visited: BitVec = bitvec![0; unitigs.n_unitigs];
        let mut queue = VecDeque::<usize>::new();
        for root in 0..unitigs.n_unitigs {
            if visited[root] {
                continue;
            }
            visited.set(root, true);
            visited.set(twin(root), true);
            keep.set(root, true);
            for forward in [true, false] {
                if !forward {
                    queue.push_back(twin(root));
                } else if twin(root) != root { // Else the end of the root is not kept
                    queue.push_back(root);
                }
                while let Some(id) = queue.pop_front() {
                    let s = unitigs.group_start(twins.ends[id].load(Relaxed) as usize);
                    for c in (0..DNA_ALPHABET.len()).filter(|&c| unitigs.sbwt.sbwt().set_contains(s, c as u8)) {
                        let next = unitigs.is_start.rank(unitigs.sbwt.lf_step(s, c));
                        if visited[next] {
                            continue;
                        }
                        let next_twin = twin(next);
                        visited.set(next, true);
                        visited.set(next_twin, true);
                        if forward {
                            keep.set(next, true);
                        } else if next_twin != next {
                            keep.set(next_twin, true);
                        }
                        if next_twin != next { // Else only the half that links to `id` is kept
                            queue.push_back(next);
                        }
                    }
                }
            }
        }
        keep
    }

    #[test]
    fn one_thread_gives_the_serial_orientations() {
        for (k, len) in [(5, 200), (7, 3000), (9, 50_000), (21, 20_000)] {
            let genome = gen_random_dna_string(len, 3);
            let mut copy = genome.clone();
            for i in (0..len).step_by(97) {
                copy[i] = complement(copy[i]);
            }
            let (sbwt, _, sufgroups) = BitPackedKmerSortingMem::new_from_vecs(&[genome, copy], k).add_rev_comp(true).build_select_support(true).run_with_sufgroups();
            let dummies = sbwt.compute_dummy_node_marks();
            let unitigs = Unitigs::new(&sbwt, sufgroups.marks(), &dummies);
            let twins = unitigs.find_twins(&into_atomic(dummies)).unwrap();
            let one_thread = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
            assert_eq!(one_thread.install(|| unitigs.choose_orientations(&twins)), serial_bfs(&unitigs, &twins), "k = {}", k);
        }
    }

    #[test]
    fn unsuitable_indexes_are_refused() {
        let seqs = vec![gen_random_dna_string(500, 1)];
        // The error for an index with or without reverse complements and select support, and a mark
        let error = |add_rev_comp: bool, select: bool, mark: RevCompProperty| {
            let (sbwt, _, sufgroups) = BitPackedKmerSortingMem::new_from_vecs(&seqs, 21).add_rev_comp(add_rev_comp).build_select_support(select).run_with_sufgroups();
            let index = SbwtIndexVariant::new(SbwtIndexType::SubsetMatrix(sbwt), mark);
            filter_to_one_orientation(index, sufgroups, 8, 2).err()
        };
        assert_eq!(error(true, true, RevCompProperty::Closed), None);
        assert_eq!(error(true, true, RevCompProperty::Unknown), Some(RevCompFilterError::NotMarkedClosed(RevCompProperty::Unknown)));
        assert_eq!(error(false, true, RevCompProperty::Disjoint), Some(RevCompFilterError::NotMarkedClosed(RevCompProperty::Disjoint)));
        assert_eq!(error(false, true, RevCompProperty::Closed), Some(RevCompFilterError::NotClosed));
        assert_eq!(error(true, false, RevCompProperty::Closed), Some(RevCompFilterError::MissingSelectSupport));
    }
}
