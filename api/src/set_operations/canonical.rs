//! Set operations that compare k-mers in both orientations, for one-orientation indexes
//! ([crate::RevCompProperty::Disjoint]): a k-mer and its reverse complement count as the same
//! k-mer. The intersection and the difference keep a subset of the first index with [filter]; the
//! union adds to the larger index the k-mers of the smaller one that it does not have in either
//! orientation ([canonical_union_filter]), or merges the two indexes as they are and keeps one
//! orientation of every k-mer with [crate::RemoveRevComp] ([canonical_union_rebuild]).

use std::sync::Arc;

use bitvec::prelude::*;

use super::{filter, merge, merge_with_removed_positions, result_k_minus_1_marks, MergeInterleaving};
use super::intersect_difference::MissingSelectSupport;
use crate::{KmerLookupIndex, RevCompProperty, SbwtIndex, SubsetSeq, Sufgroups};

type BitVec = bitvec::vec::BitVec<u64, Lsb0>;

/// One bit per SBWT set of `index`, set for the k-mers of `index` that are in `other` in either
/// orientation (the k-mer or its reverse complement); the bits of the dummy sets are not set. Also
/// returns the number of bits set.
///
/// Walks the k-mers of `index` with `n_threads` threads ([SbwtIndex::visit_kmer_pieces_par]); each
/// thread looks up its pieces of the walk in `other` in batches ([SbwtIndex::lookup_kmers] in both
/// orientations).
///
/// With the suffix-group bit vector of `other` (`other_sufgroups`), the pieces are looked up with
/// [KmerLookupIndex::streaming_search] in both orientations instead, which finds the next k-mer of
/// a piece after a k-mer found with one extension: faster when most k-mers are found, where a
/// search without it is a full search per k-mer. Panics if `other_sufgroups` does not belong to
/// `other`.
pub fn found_in_either_orientation<SS1: SubsetSeq + Sync, SS2: SubsetSeq + Sync>(index: &SbwtIndex<SS1>, other: &SbwtIndex<SS2>, other_sufgroups: Option<&Sufgroups>, n_threads: usize) -> (BitVec, usize) {
    use std::sync::atomic::{AtomicU64, Ordering};
    assert_eq!(index.k(), other.k(), "the indexes have different k");
    let lookup = other_sufgroups.map(|sufgroups| KmerLookupIndex::new(other, sufgroups).both_orientations());
    const FLUSH_CHARS: usize = 1 << 20;
    let found: Vec<AtomicU64> = (0..index.n_sets().div_ceil(64)).map(|_| AtomicU64::new(0)).collect();
    // A thread's pieces, not looked up yet: their characters, the end of each, the set of each window
    #[derive(Default)]
    struct Pending { concat: Vec<u8>, ends: Vec<usize>, sets: Vec<usize> }
    let look_up = |p: &mut Pending| {
        let mut queries = Vec::<&[u8]>::with_capacity(p.ends.len());
        let mut begin = 0;
        for &end in &p.ends {
            queries.push(&p.concat[begin..end]);
            begin = end;
        }
        let results = match &lookup {
            Some(lookup) => lookup.streaming_search(&queries),
            None => other.lookup_kmers(&queries, true),
        };
        for (v, r) in p.sets.iter().zip(results.iter().flatten()) {
            if r.is_some() {
                found[v / 64].fetch_or(1 << (v % 64), Ordering::Relaxed);
            }
        }
        p.concat.clear();
        p.ends.clear();
        p.sets.clear();
    };
    let states = index.visit_kmer_pieces_par(n_threads, |p: &mut Pending, sets, seq| {
        p.concat.extend_from_slice(seq);
        p.ends.push(p.concat.len());
        p.sets.extend_from_slice(sets);
        if p.concat.len() >= FLUSH_CHARS {
            look_up(p);
        }
    });
    for mut p in states {
        look_up(&mut p);
    }
    let mut bits: BitVec = BitVec::from_vec(found.into_iter().map(|w| w.into_inner()).collect());
    bits.truncate(index.n_sets());
    let n_found = bits.count_ones();
    (bits, n_found)
}

/// The k-mers of `index1` that are in `index2` in either orientation, as an index: [filter] of
/// `index1`, so the result keeps the orientations of `index1` (Disjoint if `index1` is). `index1`
/// needs select support; `group_starts` as for [filter] (e.g. the suffix-group bit vector of
/// `index1`), computed if None. `index2_sufgroups`, the suffix-group bit vector of `index2`, speeds
/// up the lookups ([found_in_either_orientation]).
pub fn canonical_intersect<SS1: SubsetSeq + Send + Sync + Clone, SS2: SubsetSeq + Sync>(
    index1: Arc<SbwtIndex<SS1>>,
    index2: &SbwtIndex<SS2>,
    index2_sufgroups: Option<&Sufgroups>,
    group_starts: Option<BitVec>,
    new_prefix_lookup_table_length: usize,
    n_threads: usize,
) -> Result<SbwtIndex<SS1>, MissingSelectSupport> {
    let (found, _) = found_in_either_orientation(&index1, index2, index2_sufgroups, n_threads);
    filter(index1, found, group_starts, new_prefix_lookup_table_length, false, n_threads)
}

/// The k-mers of `index1` that are not in `index2` in either orientation, as an index: [filter] of
/// `index1`, as [canonical_intersect].
pub fn canonical_difference<SS1: SubsetSeq + Send + Sync + Clone, SS2: SubsetSeq + Sync>(
    index1: Arc<SbwtIndex<SS1>>,
    index2: &SbwtIndex<SS2>,
    index2_sufgroups: Option<&Sufgroups>,
    group_starts: Option<BitVec>,
    new_prefix_lookup_table_length: usize,
    n_threads: usize,
) -> Result<SbwtIndex<SS1>, MissingSelectSupport> {
    let (found, _) = found_in_either_orientation(&index1, index2, index2_sufgroups, n_threads);
    // The bits of the dummy sets are ignored by filter
    filter(index1, !found, group_starts, new_prefix_lookup_table_length, false, n_threads)
}

/// The union of two one-orientation indexes, a k-mer and its reverse complement counting as the same
/// k-mer: every k-mer of the larger index (more k-mers; `index1` if equal), and the k-mers of the
/// smaller one that are not in the larger one in either orientation, each in the orientation of
/// its index. The k-mers of the smaller index are looked up in the larger one
/// ([found_in_either_orientation]); those found are removed from it with [filter], and the rest
/// is merged with the larger index ([merge]). If all are found, the result is the larger index;
/// if none is, the smaller index is merged as it is, without [filter]. The result is Disjoint.
/// `sufgroups1` and `sufgroups2` are the suffix-group bit vectors of `index1` and `index2`, if
/// known: that of the larger index speeds up the lookups ([found_in_either_orientation]).
///
/// Panics if an input is not Disjoint. The smaller index needs select support (for [filter]),
/// unless all or none of its k-mers are found.
pub fn canonical_union_filter<SS: SubsetSeq + Send + Sync + Clone>(
    index1: Arc<SbwtIndex<SS>>,
    index2: Arc<SbwtIndex<SS>>,
    sufgroups1: Option<&Sufgroups>,
    sufgroups2: Option<&Sufgroups>,
    new_prefix_lookup_table_length: usize,
    n_threads: usize,
) -> Result<SbwtIndex<SS>, MissingSelectSupport> {
    assert!(index1.rev_comp_property() == RevCompProperty::Disjoint && index2.rev_comp_property() == RevCompProperty::Disjoint,
        "the union in both orientations needs one-orientation (Disjoint) indexes");
    let (larger, smaller, larger_sufgroups) = if index2.n_kmers() > index1.n_kmers() { (index2, index1, sufgroups2) } else { (index1, index2, sufgroups1) };
    let (found, n_found) = found_in_either_orientation(&smaller, &larger, larger_sufgroups, n_threads);
    if n_found == smaller.n_kmers() {
        drop(smaller);
        return Ok(Arc::try_unwrap(larger).unwrap_or_else(|arc| (*arc).clone()));
    }
    let rest = if n_found == 0 {
        drop(found);
        smaller
    } else {
        Arc::new(filter(smaller, !found, None, new_prefix_lookup_table_length, false, n_threads)?)
    };
    // No k-mer of rest is in larger in either orientation: the merge compares strings correctly
    let interleaving = Arc::new(MergeInterleaving::new_unchecked(&larger, &rest, false, n_threads));
    let mut union = merge(larger, rest, interleaving, new_prefix_lookup_table_length, n_threads);
    union.set_rev_comp_property(RevCompProperty::Disjoint);
    Ok(union)
}

/// The union of two one-orientation indexes, a k-mer and its reverse complement counting as the same
/// k-mer: the two indexes merged as they are ([merge]; a k-mer that one index has in one orientation
/// and the other in the other is then in both orientations), and then one orientation of every
/// k-mer kept with [crate::RemoveRevComp] (the unitigs of the merged index, one k-mer of every
/// pair, new orientations, a new index), with `n_threads`, `mem_gb` and `temp_dir` as there. The
/// result is Disjoint, in orientations chosen anew (not those of the inputs). The suffix-group
/// bit vector of the merged index, which RemoveRevComp needs, is taken from the merge
/// ([result_k_minus_1_marks]) instead of computed from the merged index.
///
/// Panics if an input is not Disjoint.
pub fn canonical_union_rebuild<SS: SubsetSeq + Send + Sync + 'static>(
    index1: Arc<SbwtIndex<SS>>,
    index2: Arc<SbwtIndex<SS>>,
    new_prefix_lookup_table_length: usize,
    n_threads: usize,
    mem_gb: usize,
    temp_dir: impl Into<std::path::PathBuf>,
) -> SbwtIndex<SS> {
    assert!(index1.rev_comp_property() == RevCompProperty::Disjoint && index2.rev_comp_property() == RevCompProperty::Disjoint,
        "the union in both orientations needs one-orientation (Disjoint) indexes");
    let interleaving = Arc::new(MergeInterleaving::new_unchecked(&index1, &index2, false, n_threads));
    let is_leader = interleaving.is_leader.clone(); // 1 bit per position; the merge frees the rest
    let (merged, removed) = merge_with_removed_positions(index1, index2, interleaving, new_prefix_lookup_table_length, n_threads);
    let sufgroups = Sufgroups::new(result_k_minus_1_marks(&is_leader, Some(&removed), n_threads));
    drop((is_leader, removed));
    crate::RemoveRevComp::new(merged).sufgroups(sufgroups).n_threads(n_threads).mem_gb(mem_gb).temp_dir(temp_dir).run().index
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BitPackedKmerSortingMem, RevCompProperty};
    use std::collections::HashSet;

    // The canonical form of a k-mer: the smaller of it and its reverse complement
    fn canonical(kmer: &[u8]) -> Vec<u8> {
        let mut rc = kmer.to_vec();
        crate::reverse_complement_in_place(&mut rc);
        rc.min(kmer.to_vec())
    }

    fn kmers_of<SS: SubsetSeq>(index: &SbwtIndex<SS>) -> Vec<Vec<u8>> {
        let mut kmers = Vec::new();
        index.visit_all_kmers(|x| kmers.push(x.to_vec()));
        kmers
    }

    // On one-orientation indexes that share k-mers in the same and in opposite orientations,
    // the canonical intersection and difference have the k-mers expected by brute force, are
    // Disjoint, and have the same SBWT as an index built from those k-mers.
    #[test]
    fn canonical_intersect_and_difference_match_brute_force() {
        let k = 21;
        let seqs: Vec<Vec<u8>> = (0..6_u64).map(|i| crate::util::gen_random_dna_string(300, 200 + i)).collect();
        // A: seqs 0..4; B: seqs 2..6, with seq 3 reverse-complemented (shared in opposite orientation)
        let a_seqs: Vec<Vec<u8>> = seqs[0..4].to_vec();
        let mut b_seqs: Vec<Vec<u8>> = seqs[2..6].to_vec();
        crate::reverse_complement_in_place(&mut b_seqs[1]);
        let build = |s: &[Vec<u8>]| {
            let (mut index, _) = BitPackedKmerSortingMem::new_from_vecs(s, k).build_select_support(true).run();
            index.set_rev_comp_property(RevCompProperty::Disjoint); // Random sequences: no pairs
            index
        };
        let (a, b) = (build(&a_seqs), build(&b_seqs));
        assert!(a.check_one_orientation(2).is_ok() && b.check_one_orientation(2).is_ok());
        let b_canonical: HashSet<Vec<u8>> = kmers_of(&b).iter().map(|x| canonical(x)).collect();
        let a_kmers = kmers_of(&a);
        let in_b: Vec<Vec<u8>> = a_kmers.iter().filter(|x| b_canonical.contains(&canonical(x))).cloned().collect();
        let not_in_b: Vec<Vec<u8>> = a_kmers.iter().filter(|x| !b_canonical.contains(&canonical(x))).cloned().collect();
        assert!(!in_b.is_empty() && !not_in_b.is_empty());
        let (found, n_found) = found_in_either_orientation(&a, &b, None, 2);
        assert_eq!(n_found, in_b.len());
        assert_eq!(found.count_ones(), in_b.len());
        // The same with the suffix-group bit vector of B
        let b_sufgroups = Sufgroups::from_sbwt(&b, 2, false);
        assert_eq!(found_in_either_orientation(&a, &b, Some(&b_sufgroups), 2), (found.clone(), n_found));

        for (result, expected) in [
            (canonical_intersect(Arc::new(a.clone()), &b, None, None, 4, 2).unwrap(), in_b.clone()),
            (canonical_difference(Arc::new(a.clone()), &b, None, None, 4, 2).unwrap(), not_in_b.clone()),
            (canonical_intersect(Arc::new(a.clone()), &b, Some(&b_sufgroups), None, 4, 2).unwrap(), in_b),
            (canonical_difference(Arc::new(a.clone()), &b, Some(&b_sufgroups), None, 4, 2).unwrap(), not_in_b),
        ] {
            assert_eq!(result.rev_comp_property(), RevCompProperty::Disjoint);
            let mut got = kmers_of(&result);
            let mut expected = expected;
            got.sort();
            expected.sort();
            assert_eq!(got, expected);
            // The same SBWT as built from scratch from those k-mers
            let (scratch, _) = BitPackedKmerSortingMem::new_from_vecs(&expected, k).run();
            assert_eq!(result.n_sets(), scratch.n_sets());
            assert_eq!(result.sbwt, scratch.sbwt);
        }
    }

    // The union in both orientations: every canonical k-mer of A and B exactly once, Disjoint, the
    // same SBWT as an index built from those k-mers; a subset of the other index gives the other
    // index.
    #[test]
    fn canonical_union_filter_matches_brute_force() {
        let k = 21;
        let seqs: Vec<Vec<u8>> = (0..6_u64).map(|i| crate::util::gen_random_dna_string(300, 300 + i)).collect();
        let build = |s: &[Vec<u8>]| {
            let (mut index, _) = BitPackedKmerSortingMem::new_from_vecs(s, k).build_select_support(true).run();
            index.set_rev_comp_property(RevCompProperty::Disjoint); // Random sequences: no pairs
            index
        };
        let a_seqs: Vec<Vec<u8>> = seqs[0..4].to_vec();
        let mut b_seqs: Vec<Vec<u8>> = seqs[2..5].to_vec(); // Smaller than A
        crate::reverse_complement_in_place(&mut b_seqs[1]);
        let (a, b) = (build(&a_seqs), build(&b_seqs));
        let a_canonical: HashSet<Vec<u8>> = kmers_of(&a).iter().map(|x| canonical(x)).collect();
        // Expected: all of A, and the k-mers of B whose canonical form is not in A
        let mut expected = kmers_of(&a);
        expected.extend(kmers_of(&b).into_iter().filter(|x| !a_canonical.contains(&canonical(x))));
        expected.sort();
        let (a_sufgroups, b_sufgroups) = (Sufgroups::from_sbwt(&a, 2, false), Sufgroups::from_sbwt(&b, 2, false));
        for (x, y, sx, sy) in [(&a, &b, None, None), (&b, &a, None, None), (&a, &b, Some(&a_sufgroups), Some(&b_sufgroups)), (&b, &a, Some(&b_sufgroups), Some(&a_sufgroups))] {
            let union = canonical_union_filter(Arc::new(x.clone()), Arc::new(y.clone()), sx, sy, 4, 2).unwrap();
            assert_eq!(union.rev_comp_property(), RevCompProperty::Disjoint);
            assert!(union.check_one_orientation(2).is_ok());
            let mut got = kmers_of(&union);
            got.sort();
            assert_eq!(got, expected);
            let (scratch, _) = BitPackedKmerSortingMem::new_from_vecs(&expected, k).run();
            assert_eq!(union.sbwt, scratch.sbwt);
        }
        // The other method: the same k-mers up to orientation, Disjoint
        let temp = std::env::temp_dir().join(format!("sbwt-canonical-union-test-{}", std::process::id()));
        std::fs::create_dir_all(&temp).unwrap();
        let rebuilt = canonical_union_rebuild(Arc::new(a.clone()), Arc::new(b.clone()), 4, 2, 1, &temp);
        assert_eq!(rebuilt.rev_comp_property(), RevCompProperty::Disjoint);
        assert!(rebuilt.check_one_orientation(2).is_ok());
        let mut got: Vec<Vec<u8>> = kmers_of(&rebuilt).iter().map(|x| canonical(x)).collect();
        got.sort();
        let mut expected_canonical: Vec<Vec<u8>> = expected.iter().map(|x| canonical(x)).collect();
        expected_canonical.sort();
        assert_eq!(got, expected_canonical);
        std::fs::remove_dir_all(&temp).unwrap();
        // B a subset of A, in the opposite orientation: the union is A
        let mut sub_seqs = vec![seqs[1][50..250].to_vec()];
        crate::reverse_complement_in_place(&mut sub_seqs[0]);
        let sub = build(&sub_seqs);
        let union = canonical_union_filter(Arc::new(a.clone()), Arc::new(sub), None, None, 4, 2).unwrap();
        assert_eq!(union.sbwt, a.sbwt);
        // B disjoint from A (no k-mer found): merged without the filter, the k-mers of both
        let other_seqs = vec![seqs[5].clone()];
        let other = build(&other_seqs);
        let mut expected = kmers_of(&a);
        expected.extend(kmers_of(&other));
        expected.sort();
        let union = canonical_union_filter(Arc::new(a.clone()), Arc::new(other), None, None, 4, 2).unwrap();
        assert_eq!(union.rev_comp_property(), RevCompProperty::Disjoint);
        let mut got = kmers_of(&union);
        got.sort();
        assert_eq!(got, expected);
        let (scratch, _) = BitPackedKmerSortingMem::new_from_vecs(&expected, k).run();
        assert_eq!(union.sbwt, scratch.sbwt);
    }
}
