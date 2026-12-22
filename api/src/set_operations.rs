pub mod interleaving;
mod common;
mod merge;
mod intersect_difference;
mod dummy_chains;
mod canonical;

pub use interleaving::{MergeInterleaving, ThreeWayInterleaving, result_k_minus_1_marks};
pub use merge::{merge, merge_without_cleanup, merge_with_removed_positions};
pub use intersect_difference::{intersect, intersect_with_removed_positions, difference, difference_with_removed_positions, filter, filter_with_removed_positions};
pub use canonical::{found_in_either_orientation, canonical_intersect, canonical_difference, canonical_union_filter, canonical_union_rebuild};

#[cfg(test)]
mod tests {

    use crate::{BitPackedKmerSortingDisk, BitPackedKmerSortingMem, SbwtIndex, SubsetMatrix, SubsetSeq};

    use super::*;
    use super::interleaving::split_to_pieces_par;
    use std::ops::Range;
    use std::sync::Arc;
    use bitvec::prelude::*;
    type BitSlice = bitvec::slice::BitSlice<u64, Lsb0>;

    #[test]
    fn split_to_pieces() {
        // 7 one-bits -> ceil(7/3) = 3 per piece
        //              e              e              e     e
        let s = bitvec![u64, Lsb0; 0, 1, 1, 0, 1, 0, 0, 1, 1, 1, 0, 1];
        let pieces = split_to_pieces_ref_implementation(&s, 3);
        assert_eq!(pieces.len(), 3);
        assert_eq!(pieces[0], (0, 0..5));
        assert_eq!(pieces[1], (2, 5..10));
        assert_eq!(pieces[2], (4, 10..12));
    }

    #[test]
    fn split_to_pieces_empty() {
        let s = bitvec![u64, Lsb0;];
        let pieces = split_to_pieces_ref_implementation(&s, 3);
        assert_eq!(pieces.len(), 3);
        assert_eq!(pieces[0], (0, 0..0));
        assert_eq!(pieces[1], (0, 0..0));
        assert_eq!(pieces[2], (0, 0..0));
    }

    #[test]
    fn split_to_pieces_run_out_of_pieces() {
        //              0  1  2  3  4  5  6  7  8  9  10 11
        let s = bitvec![u64, Lsb0; 0, 1, 1, 0, 1, 0, 0, 1, 1, 1, 0, 1];
        let pieces = split_to_pieces_ref_implementation(&s, 20);
        assert_eq!(pieces.len(), 20);
        assert_eq!(pieces[0], (0, 0..2));
        assert_eq!(pieces[1], (1, 2..3));
        assert_eq!(pieces[2], (1, 3..5));
        assert_eq!(pieces[3], (2, 5..8));
        assert_eq!(pieces[4], (4, 8..9));
        assert_eq!(pieces[5], (4, 9..10));
        assert_eq!(pieces[6], (4, 10..12));
        for i in 7..pieces.len(){
            assert_eq!(pieces[i], (5, 12..12));
        }
    }

    #[test]
    fn test_split_to_pieces_par() {
        // 7 one-bits -> ceil(7/3) = 3 per piece
        //              e              e              e     e
        let s = bitvec![u64, Lsb0; 0, 1, 1, 0, 1, 0, 0, 1, 1, 1, 0, 1];
        let pieces = split_to_pieces_ref_implementation(&s, 3);
        let pieces_par = split_to_pieces_par(&s, 3);
        assert_eq!(pieces, pieces_par);

        let s = bitvec![u64, Lsb0;];
        let pieces = split_to_pieces_ref_implementation(&s, 3);
        let pieces_par = split_to_pieces_par(&s, 3);
        assert_eq!(pieces, pieces_par);

        //              0  1  2  3  4  5  6  7  8  9  10 11
        let s = bitvec![u64, Lsb0; 0, 1, 1, 0, 1, 0, 0, 1, 1, 1, 0, 1];
        let pieces = split_to_pieces_ref_implementation(&s, 20);
        let pieces_par = split_to_pieces_par(&s, 20);
        assert_eq!(pieces, pieces_par);
    }

    // This is not a test. This is a single-threaded reference implementation.
    // Returns a segmentation s[l_1..r_1), s[l_2..r_2], ... such that
    // each segment ends in a 1-bit and has an approximately equal number of 1-bits.
    // Also returns the number of 0-bits before each segment.
    fn split_to_pieces_ref_implementation(s: &BitSlice, n_pieces: usize) -> Vec<(usize, Range<usize>)> {
        assert!(n_pieces > 0);
        if !s.is_empty() {
            // The last bit should always be 1
            assert!(s.last().unwrap() == true);
        }
        let s_popcount = s.count_ones();
        let ones_per_piece = s_popcount.div_ceil(n_pieces); // Last pieces may have fewer

        let mut s_ranges: Vec<Range<usize>> = vec![];
        let mut zeros_before: Vec<usize> = vec![];

        let mut cur_popcount = 0_usize;
        let mut n_zeros = 0_usize;
        for s_idx in s.iter_ones(){
            cur_popcount += 1;
            if cur_popcount == ones_per_piece || s_idx == s.len() - 1 {
                let prev_end = match s_ranges.last() {
                    Some(r) => r.end,
                    None => 0,
                };
                let new_end = s_idx + 1;
                s_ranges.push(prev_end..new_end);

                zeros_before.push(n_zeros);
                n_zeros += (new_end - prev_end) - cur_popcount;

                cur_popcount = 0;
            }
        }
        
        while s_ranges.len() < n_pieces {
            s_ranges.push(s.len()..s.len()); // Empty range
            zeros_before.push(n_zeros);
        }

        // Pair of vectors into vector of pairs
        zeros_before.into_iter().zip(s_ranges).collect()
        
    }

    /// The RevCompProperty of the result of a set operation (RevCompProperty::of_union and the
    /// functions after it): Closed when both inputs are Closed (of a filter: never); Disjoint for an
    /// intersection with a Disjoint index and for a difference or filter of one; otherwise Unknown.
    /// Each is what the check finds on the result, where it is not Unknown.
    #[test]
    fn rev_comp_property_of_results() {
        use crate::RevCompProperty::{self, *};
        let k = 21;
        let seq1 = crate::util::gen_random_dna_string(300, 41);
        let mut seq2 = seq1[100..].to_vec();
        seq2.extend(crate::util::gen_random_dna_string(200, 42));
        let build = |seq: &[u8], p: RevCompProperty| {
            let input = [seq];
            let b = BitPackedKmerSortingMem::new_from_slices(&input, k).build_select_support(true);
            let b = match p {
                Unknown => b,
                Closed => b.add_rev_comp(true),
                Disjoint => b.one_orientation(true),
            };
            assert_eq!(b.rev_comp_property(), p);
            b.run().0
        };
        // The property predicted, as the check finds it on the result unless Unknown
        let check = |result: &SbwtIndex<SubsetMatrix>, predicted: RevCompProperty, what: &str| {
            if predicted != Unknown {
                assert_eq!(result.find_rev_comp_property(2, None), predicted, "{}", what);
            }
        };
        let all = [Unknown, Closed, Disjoint];
        for p1 in all {
            for p2 in all {
                let (a, b) = (build(&seq1, p1), build(&seq2, p2));
                let plan = || Arc::new(MergeInterleaving::new(&a, &b, false, 2));
                let what = format!("{:?} {:?}", p1, p2);
                check(&merge(Arc::new(a.clone()), Arc::new(b.clone()), plan(), 4, 2), RevCompProperty::of_union(p1, p2), &what);
                check(&merge_without_cleanup(Arc::new(a.clone()), Arc::new(b.clone()), plan(), 4, 2), RevCompProperty::of_union(p1, p2), &what);
                check(&intersect(Arc::new(a.clone()), Arc::new(b.clone()), plan(), 4, false, 2).unwrap(), RevCompProperty::of_intersection(p1, p2), &what);
                check(&difference(Arc::new(a.clone()), Arc::new(b.clone()), plan(), 4, false, 2).unwrap(), RevCompProperty::of_difference(p1, p2), &what);
            }
            let a = build(&seq1, p1);
            let keep = bitvec::bitvec![u64, bitvec::order::Lsb0; 1; a.n_sets()];
            check(&filter(Arc::new(a.clone()), keep, None, 4, false, 2).unwrap(), RevCompProperty::of_filter(p1), &format!("filter {:?}", p1));
        }
        // The rules themselves
        assert_eq!(RevCompProperty::of_union(Closed, Closed), Closed);
        assert_eq!(RevCompProperty::of_union(Disjoint, Disjoint), Unknown);
        assert_eq!(RevCompProperty::of_union(Closed, Unknown), Unknown);
        assert_eq!(RevCompProperty::of_intersection(Unknown, Disjoint), Disjoint);
        assert_eq!(RevCompProperty::of_intersection(Closed, Closed), Closed);
        assert_eq!(RevCompProperty::of_intersection(Closed, Unknown), Unknown);
        assert_eq!(RevCompProperty::of_difference(Disjoint, Closed), Disjoint);
        assert_eq!(RevCompProperty::of_difference(Unknown, Disjoint), Unknown);
        assert_eq!(RevCompProperty::of_difference(Closed, Closed), Closed);
        assert_eq!(RevCompProperty::of_filter(Disjoint), Disjoint);
        assert_eq!(RevCompProperty::of_filter(Closed), Unknown);
    }

    // ── Merge helpers ──────────────────────────────────────────────────

// Returns the number of redundant dummy nodes removed by the merge
fn check_merge(seq1: &[u8], seq2: &[u8], k: usize, n_threads: usize) -> usize {
        // Original logic: Build individual indices
        let (sbwt1, _) = BitPackedKmerSortingMem::new_from_slices(&[seq1], k)
            .n_threads(n_threads)
            .run();
        let (sbwt2, _) = BitPackedKmerSortingMem::new_from_slices(&[seq2], k)
            .n_threads(n_threads)
            .run();

        // Original logic: Build ground truth index
        let (sbwt_both, _) = BitPackedKmerSortingDisk::new_from_slices(&vec![seq1, seq2], k)
            .run();


        // Verify interleaving consistency
        let inter_high_ram = MergeInterleaving::new(&sbwt1, &sbwt2, false, n_threads); 
        let inter_low_ram = MergeInterleaving::new(&sbwt1, &sbwt2, true, n_threads); 
        let inter_high_ram_1_thread = MergeInterleaving::new(&sbwt1, &sbwt2, false, 1);
        let inter_low_ram_1_thread = MergeInterleaving::new(&sbwt1, &sbwt2, true, 1);

        assert_eq!(inter_high_ram, inter_low_ram);
        assert_eq!(inter_high_ram, inter_high_ram_1_thread);
        assert_eq!(inter_high_ram, inter_low_ram_1_thread);

        // Perform merge
        let sbwt_merged = merge(Arc::new(sbwt1.clone()), Arc::new(sbwt2.clone()), Arc::new(inter_high_ram.clone()), 4, n_threads);

        // Compare spectra
        let spectrum_true = sbwt_both.reconstruct_padded_spectrum(n_threads);
        let spectrum_merged = sbwt_merged.reconstruct_padded_spectrum(n_threads);

        // Convert to chunks and sort to ensure deterministic comparison
        let mut true_kmers: Vec<Vec<u8>> = spectrum_true.chunks(k).map(|s| s.to_vec()).collect();
        let mut merged_kmers: Vec<Vec<u8>> = spectrum_merged.chunks(k).map(|s| s.to_vec()).collect();

        true_kmers.sort();
        merged_kmers.sort();

        assert_eq!(true_kmers, merged_kmers);

        check_merge_impl(&sbwt1, &sbwt2, &inter_high_ram, &sbwt_merged, n_threads)
    }

    // Checks both modes of merge_impl against the result of merge, and merge_without_cleanup.
    // Returns the number of removed positions.
    fn check_merge_impl(sbwt1: &SbwtIndex<SubsetMatrix>, sbwt2: &SbwtIndex<SubsetMatrix>, inter: &MergeInterleaving, sbwt_merged: &SbwtIndex<SubsetMatrix>, n_threads: usize) -> usize {
        let merged_length = inter.s1.len();

        // With stripping: same index as merge, and the removed marks describe the difference
        let (mut stripped, removed) = merge::merge_impl(Arc::new(sbwt1.clone()), Arc::new(sbwt2.clone()), Arc::new(inter.clone()), 4, true, n_threads);
        let removed = removed.unwrap();
        assert_eq!(&stripped, sbwt_merged);
        assert_eq!(removed.len(), merged_length);
        assert_eq!(stripped.n_sets(), merged_length - removed.count_ones());
        for p in removed.iter_ones() {
            assert!(inter.is_dummy[p], "non-dummy position {} was removed", p);
        }

        // Without stripping: colex positions are exactly the interleaving positions
        let (mut unstripped, none) = merge::merge_impl(Arc::new(sbwt1.clone()), Arc::new(sbwt2.clone()), Arc::new(inter.clone()), 4, false, n_threads);
        assert!(none.is_none());
        assert_eq!((stripped.clone(), removed.clone()), merge_with_removed_positions(Arc::new(sbwt1.clone()), Arc::new(sbwt2.clone()), Arc::new(inter.clone()), 4, n_threads));
        assert_eq!(unstripped, merge_without_cleanup(Arc::new(sbwt1.clone()), Arc::new(sbwt2.clone()), Arc::new(inter.clone()), 4, n_threads));
        assert_eq!(unstripped.n_sets(), merged_length);
        assert_eq!(unstripped.n_kmers(), stripped.n_kmers());
        assert_eq!(unstripped.compute_dummy_node_marks(), inter.is_dummy);
        // The groups of both results, from the groups of the merge plan
        assert_eq!(result_k_minus_1_marks(&inter.is_leader, Some(&removed), n_threads), stripped.mark_k_minus_1_mers(1));
        assert_eq!(result_k_minus_1_marks(&inter.is_leader, None, n_threads), unstripped.mark_k_minus_1_mers(1));

        // The j-th kept position of the unstripped index is position j of the stripped index
        stripped.build_select();
        unstripped.build_select();
        for (j, p) in removed.iter_zeros().enumerate() {
            assert_eq!(unstripped.access_kmer(p), stripped.access_kmer(j));
        }

        // Every real k-mer can be found in the unstripped index at the same place as in the interleaving
        for p in inter.is_dummy.iter_zeros() {
            let kmer = unstripped.access_kmer(p);
            assert_eq!(unstripped.search(&kmer), Some(p..p+1));
        }

        removed.count_ones()
    }

    #[test]
    fn test_merge_original_random() {
        let seq1 = crate::util::gen_random_dna_string(1000, 42);
        let seq2 = crate::util::gen_random_dna_string(1000, 5235);
        check_merge(seq1.as_slice(), seq2.as_slice(), 5, 3);
    }

    #[test]
    fn test_merge_small_overlap() {
        let seq1 = b"ATCGATCGATCGATCG";
        let seq2 = b"GGGGATCGGGGGATCG";
        check_merge(seq1, seq2, 4, 1);
    }

    #[test]
    fn test_merge_no_overlap() {
        let seq1 = b"AAAAAAAAAAAAAA";
        let seq2 = b"TTTTTTTTTTTTTT";
        check_merge(seq1, seq2, 5, 3);
    }

    #[test]
    fn test_merge_redundant_dummy() {
        let seq1 = b"ACTGA";
        let seq2 = b"CTGAC";
        assert!(check_merge(seq1, seq2, 5, 1) > 0);
    }

    #[test]
    fn test_merge_all_dummies_redundant_keeps_root() {
        // The 3-mers of the cyclic string AACGT, split so that every k-mer of the union has a
        // predecessor in the union. All dummy chains become redundant, but the root must stay.
        assert!(check_merge(b"AACGT", b"CGTAAC", 3, 1) > 0);
    }

    #[test]
    fn test_merge_redundant_dummy_long() {
        // Same redundant-dummy trigger as test_merge_redundant_dummy ("ACTGA" / "CTGAC"),
        // but both sequences are extended with long random tails so that the merged index
        // is large enough to exercise multi-threaded code paths.
        let tail1 = crate::util::gen_random_dna_string(2000, 101);
        let tail2 = crate::util::gen_random_dna_string(2000, 202);
        let seq1: Vec<u8> = b"ACTGA".iter().chain(tail1.iter()).copied().collect();
        let seq2: Vec<u8> = b"CTGAC".iter().chain(tail2.iter()).copied().collect();
        for n_threads in [1, 2, 4] {
            check_merge(&seq1, &seq2, 5, n_threads);
        }
    }

    #[test]
    fn test_merge_redundant_dummy_long_k21() {
        // Same redundant-dummy trigger as test_merge_redundant_dummy, but with k = 21. With k = 5,
        // the random tails of test_merge_redundant_dummy_long contain a k-mer ending in CTGA, so the
        // trigger dummy is never created and nothing is stripped. With k = 21 that is very unlikely,
        // so this test exercises the strip pass on multiple threads.
        let p = crate::util::gen_random_dna_string(20, 303); // (k-1)-mer shared by the two triggers
        let tail1 = crate::util::gen_random_dna_string(2000, 101);
        let tail2 = crate::util::gen_random_dna_string(2000, 202);
        let seq1: Vec<u8> = b"A".iter().chain(p.iter()).chain(tail1.iter()).copied().collect();
        let seq2: Vec<u8> = p.iter().chain(b"C".iter()).chain(tail2.iter()).copied().collect();
        for n_threads in [1, 2, 4] {
            assert!(check_merge(&seq1, &seq2, 21, n_threads) > 0);
        }
    }

    #[test]
    fn test_merge_interleaved_kmer_sets() {
        // The k-mers of random sequences, dealt out in alternating blocks to the two inputs. The
        // first k-mer of every block is a source in its own input but has its predecessor in the
        // other one, so the merge has many redundant dummy chains, of all lengths. The merge must
        // equal a from-scratch build of the union, dummies included.
        for k in [3, 4, 6, 10] {
            for seed in [1u64, 2, 3, 4, 5] {
                let seq = crate::util::gen_random_dna_string(300, seed);
                let kmers = kmers_of(&seq, k);
                let (mut s1, mut s2) = (vec![], vec![]);
                let mut start = 0;
                for block_idx in 0.. {
                    if start >= kmers.len() { break; }
                    let end = (start + block_idx % 4 + 1).min(kmers.len()); // Blocks of 1 to 4 k-mers
                    if block_idx % 2 == 0 { s1.extend_from_slice(&kmers[start..end]) } else { s2.extend_from_slice(&kmers[start..end]) }
                    start = end;
                }
                let union: Vec<Vec<u8>> = s1.iter().chain(s2.iter()).cloned().collect();
                let truth = index_fingerprint(&build_from_kmer_set(&kmers_of_set(&union), k, false));
                let a = build_from_kmer_set(&s1, k, false);
                let b = build_from_kmer_set(&s2, k, false);
                for n_threads in [1, 3] {
                    let il = Arc::new(MergeInterleaving::new(&a, &b, false, n_threads));
                    let (m, removed) = merge_with_removed_positions(Arc::new(a.clone()), Arc::new(b.clone()), il.clone(), 0, n_threads);
                    assert!(removed.any(), "nothing to strip: k={k} seed={seed}");
                    assert_eq!(truth, index_fingerprint(&m), "k={k} seed={seed} n_threads={n_threads}");
                    assert_eq!(result_k_minus_1_marks(&il.is_leader, Some(&removed), n_threads), m.mark_k_minus_1_mers(1), "k={k} seed={seed} n_threads={n_threads}");
                }
            }
        }
    }

    #[test]
    fn test_merge_input_with_redundant_dummies() {
        // An input made by merge_without_cleanup has redundant dummies of its own. Merging it with
        // another index removes those as well, so the result equals a from-scratch build.
        for k in [3, 4, 6, 10] {
            for seed in [1u64, 2, 3, 4, 5] {
                let seq = crate::util::gen_random_dna_string(300, seed);
                let kmers = kmers_of(&seq, k);
                // Deal the k-mers out in blocks of 1 to 3 to three sets
                let mut sets: [Vec<Vec<u8>>; 3] = Default::default();
                let mut start = 0;
                for block_idx in 0.. {
                    if start >= kmers.len() { break; }
                    let end = (start + block_idx % 3 + 1).min(kmers.len());
                    sets[block_idx % 3].extend_from_slice(&kmers[start..end]);
                    start = end;
                }
                let [a, b, c] = sets.map(|s| Arc::new(build_from_kmer_set(&s, k, false)));
                let il = MergeInterleaving::new(&a, &b, false, 1);
                let ab = Arc::new(merge_without_cleanup(a, b, Arc::new(il), 0, 1));
                let il = MergeInterleaving::new(&ab, &c, false, 1);
                let abc = merge(ab, c, Arc::new(il), 0, 1);

                let truth = index_fingerprint(&build_from_kmer_set(&kmers_of_set(&kmers), k, false));
                assert_eq!(truth, index_fingerprint(&abc), "k={k} seed={seed}");
            }
        }
    }

    /// `kmers` without repeats, in the order they first occur.
    fn kmers_of_set(kmers: &[Vec<u8>]) -> Vec<Vec<u8>> {
        let mut out: Vec<Vec<u8>> = Vec::new();
        for x in kmers { if !out.contains(x) { out.push(x.clone()); } }
        out
    }

    // ── Intersection helpers ──────────────────────────────────────────────────

/// All distinct k-mers found in `seq`.
    fn extract_kmers(seq: &[u8], k: usize) -> std::collections::BTreeSet<Vec<u8>> {
        if seq.len() < k { return std::collections::BTreeSet::new(); }
        seq.windows(k).map(|w| w.to_vec()).collect()
    }

    /// Core correctness check for `intersect`:
    ///   1. Build individual SBWTs for seq1 and seq2.
    ///   2. Compute the intersection SBWT via `intersect()`.
    ///   3. Manually intersect the k-mer sets and build a ground-truth SBWT.
    ///   4. Assert that both yield the same set of real k-mers AND dummy nodes.
    ///
    /// Tested for both optimize_peak_ram variants of the interleaving.
    fn check_intersect(seq1: &[u8], seq2: &[u8], k: usize, n_threads: usize) {
        // Ground truth: manual k-mer intersection.
        let kmers1 = extract_kmers(seq1, k);
        let kmers2 = extract_kmers(seq2, k);
        let mut isec_kmers: Vec<Vec<u8>> = kmers1.intersection(&kmers2).cloned().collect();
        
        // Ensure deterministic order for ground-truth SBWT construction
        isec_kmers.sort();

        let (sbwt_true, _) = BitPackedKmerSortingDisk::new_from_vecs(&isec_kmers, k)
            .n_threads(n_threads)
            .run();

        // Build the two individual SBWTs.
        let (sbwt1, _) = BitPackedKmerSortingMem::new_from_slices(&[seq1], k)
            .n_threads(n_threads)
            .build_select_support(true)
            .run();
        let (sbwt2, _) = BitPackedKmerSortingMem::new_from_slices(&[seq2], k)
            .n_threads(n_threads)
            .run();

        let spectrum_true_raw = sbwt_true.reconstruct_padded_spectrum(n_threads);
        let mut kmers_true: Vec<Vec<u8>> = spectrum_true_raw
            .chunks(k)
            .map(|c| c.to_vec())
            .collect();
        kmers_true.sort();

        // Test both high-RAM and low-RAM interleaving variants.
        for optimize_peak_ram in [false, true] {
            let interleaving = MergeInterleaving::new(&sbwt1, &sbwt2, optimize_peak_ram, n_threads);
            let sbwt_isec = intersect(
                Arc::new(sbwt1.clone()),
                Arc::new(sbwt2.clone()),
                Arc::new(interleaving),
                0,
                /* optimize_peak_ram */
                true,
                n_threads,
            ).unwrap();

            let spectrum_isec_raw = sbwt_isec.reconstruct_padded_spectrum(n_threads);
            let mut kmers_isec: Vec<Vec<u8>> = spectrum_isec_raw
                .chunks(k)
                .map(|c| c.to_vec())
                .collect();
            kmers_isec.sort();

            assert_eq!(
                kmers_true, kmers_isec,
                "k={k}, n_threads={n_threads}, optimize_peak_ram={optimize_peak_ram}: \n\
                 Intersection spectrum (including dummies) differs from ground truth.\n\
                 Expected (first 5): {:?}\n\
                 Found    (first 5): {:?}",
                 &kmers_true[..std::cmp::min(5, kmers_true.len())],
                 &kmers_isec[..std::cmp::min(5, kmers_isec.len())]
            );
        }
    }

    // ── Intersection tests ────────────────────────────────────────────────────

    #[test]
    fn test_intersect_no_dummy_repair() {
        // k=5.  Both sequences share the prefix "AAGTACGAAAAAAAAAAAA", so the shared k-mers
        // {AAGTA, AGTAC, GTACG, TACGA, ACGAA, CGAAA, GAAAA, AAAAA} are all in the intersection.
        // AAGTA was already a source node in both individual indexes (no "?AAGT" k-mer exists
        // in either), so the intersection inherits its dummy chain without introducing any new
        // source nodes — no dummy chain repair needed.
        let seq1 = b"AAGTACGAAAAAAAAAAACCCC";
        let seq2 = b"AAGTACGAAAAAAAAAAATTTT";
        for n_threads in [1, 3] {
            check_intersect(seq1, seq2, 5, n_threads);
        }
    }

    #[test]
    fn test_intersect_with_dummy_repair() {
        // k=5.  seq1 = "A" + shared, seq2 = "C" + shared.
        // Both contain {GTACG, TACGA, ACGAA, CGAAA, GAAAA, AAAAA, …} from the shared suffix.
        // GTACG's predecessor is AGTAC in seq1 and CGTAC in seq2; neither is in the
        // intersection, so GTACG becomes a NEW source node in the intersection.
        // The repair must supply the missing dummy predecessor chain.
        let shared = b"GTACGAAAAAAAAAAAAAAA" as &[u8];
        let seq1: Vec<u8> = b"A".iter().chain(shared).copied().collect();
        let seq2: Vec<u8> = b"C".iter().chain(shared).copied().collect();
        for n_threads in [1, 3] {
            check_intersect(&seq1, &seq2, 5, n_threads);
        }
    }

    #[test]
    fn test_intersect_random() {
        // Larger randomised pairs exercise the full algorithm across many k-mer overlap
        // patterns, including both direct and dummy-repair scenarios.
        let k = 5;
        for (seed1, seed2) in [(42, 1042), (1337, 2337), (9999, 10999)] {
            let seq1 = crate::util::gen_random_dna_string(1000, seed1);
            let seq2 = crate::util::gen_random_dna_string(1000, seed2);
            for n_threads in [1, 3] {
                check_intersect(&seq1, &seq2, k, n_threads);
            }
        }
    }

    #[test]
    fn test_intersect_with_dummy_repair_long() {
        // Same dummy-repair trigger as test_intersect_with_dummy_repair: seq1 = "A" + shared,
        // seq2 = "C" + shared, so the first shared k-mer (GTACG) becomes a new source
        // node in the intersection (its predecessors AGTAC / CGTAC are not shared).
        //
        // Both sequences have long but disjoint tails (all-A vs all-C) to make the
        // indices large and exercise multi-threaded behaviour without accidentally
        // introducing extra shared k-mers that would provide GTACG an incoming edge
        // and suppress dummy chain repair (random tails of length ≥ ~1000 saturate all 4^5
        // 5-mers, so both tails would share AGTAC and cancel the dummy-repair trigger).
        let shared = b"GTACGTTTTTTTTTTTTTT" as &[u8];
        let tail1 = vec![b'A'; 2000];
        let tail2 = vec![b'C'; 2000];
        let seq1: Vec<u8> = b"A".iter().chain(shared).chain(tail1.iter()).copied().collect();
        let seq2: Vec<u8> = b"C".iter().chain(shared).chain(tail2.iter()).copied().collect();
        for n_threads in [1, 2, 4] {
            check_intersect(&seq1, &seq2, 5, n_threads);
        }
    }

    #[test]
    fn test_intersect_no_overlap() {
        let seq1 = b"AAAAAAAAAA";
        let seq2 = b"CCCCCCCCCC";
        // Should result in an empty k-mer set, not a panic.
        check_intersect(seq1, seq2, 5, 1);
    }

    #[test]
    fn test_intersect_single_disjoint_kmers() {
        // index1 = {ACCTT}, index2 = {ATGCG}: each sequence is exactly one k-mer long
        // (k=5) and the two k-mers share nothing but the "A" prefix. The intersection
        // should be empty.
        let seq1 = b"ACCTT";
        let seq2 = b"ATGCG";
        check_intersect(seq1, seq2, 5, 1);
    }

    #[test]
    fn test_intersect_dead_end_dummy_chain() {
        // k=5.  Both sequences start with "ACCT" and diverge only at the 5th character, so
        // index1 and index2 share the whole padding chain $$$$A, $$$AC, $$ACC, $ACCT while
        // the real k-mer it was built for (ACCTT vs ACCTG) is not shared.  In the
        // intersection $ACCT loses its only outgoing edge, so the entire four-node chain
        // above it becomes purposeless and must be stripped (a BFS, not a single node).
        //
        // The tails share "GGTACGTTTT…", but GGTAC's predecessor differs (GGGTA vs AGGTA),
        // so GGTAC is also a new source node — dead-end stripping and dummy repair run
        // together in the same pass.
        let seq1 = b"ACCTTGGGTACGTTTTTTTTTTTT";
        let seq2 = b"ACCTGAGGTACGTTTTTTTTTTTT";
        for n_threads in [1, 2, 4] {
            check_intersect(seq1, seq2, 5, n_threads);
        }
    }

    #[test]
    fn test_intersect_dead_end_dummy_chain_long() {
        // Same dead-end chain trigger as test_intersect_dead_end_dummy_chain, but with long
        // disjoint tails so the indexes are big enough for the multi-threaded piece splitting
        // in the three-way pass and in the strip pass.  The tails are all-A / all-C rather
        // than random so they cannot accidentally supply the missing predecessors.
        let head1 = b"ACCTTGGGTACGTTTTTTTTTTTT" as &[u8];
        let head2 = b"ACCTGAGGTACGTTTTTTTTTTTT" as &[u8];
        let seq1: Vec<u8> = head1.iter().chain(vec![b'A'; 2000].iter()).copied().collect();
        let seq2: Vec<u8> = head2.iter().chain(vec![b'C'; 2000].iter()).copied().collect();
        for n_threads in [1, 2, 4] {
            check_intersect(&seq1, &seq2, 5, n_threads);
        }
    }

    #[test]
    fn test_intersect_orphaned_branch_dummy() {
        // k=4. index1 = {ACAA, ACGT}, index2 = {ACAC, ACGT} (two sequences each, all four
        // k-mers are sources in their own index). The shared dummy $ACA is a dead end
        // (continuations A vs C, nothing survives), so its ancestors $$AC and $$$A are
        // marked dead unconditionally. But $$AC also feeds the live $ACG chain of the
        // shared k-mer ACGT — killing it orphans $ACG. The orphan's incoming-edge bit is
        // cleared, it is collected as a source node, and the repair rebuilds the chain
        // $$$A, $$AC, $ACG, re-creating exactly the killed ancestors still needed.
        // Expected result: padded spectrum of {ACGT}.
        let k = 4;
        let mut isec_kmers: Vec<Vec<u8>> = vec![b"ACGT".to_vec()];
        isec_kmers.sort();
        let (sbwt_true, _) = BitPackedKmerSortingMem::new_from_vecs(&isec_kmers, k).run();
        let spectrum_true_raw = sbwt_true.reconstruct_padded_spectrum(1);
        let mut kmers_true: Vec<Vec<u8>> = spectrum_true_raw.chunks(k).map(|c| c.to_vec()).collect();
        kmers_true.sort();

        let (sbwt1, _) = BitPackedKmerSortingMem::new_from_slices(&[b"ACAA" as &[u8], b"ACGT"], k)
            .build_select_support(true)
            .run();
        let (sbwt2, _) = BitPackedKmerSortingMem::new_from_slices(&[b"ACAC" as &[u8], b"ACGT"], k).run();

        for n_threads in [1, 2] {
            for optimize_peak_ram in [false, true] {
                let interleaving = MergeInterleaving::new(&sbwt1, &sbwt2, optimize_peak_ram, n_threads);
                let sbwt_isec = intersect(
                    Arc::new(sbwt1.clone()), Arc::new(sbwt2.clone()),
                    Arc::new(interleaving), 0, true, n_threads,
                ).unwrap();
                let spectrum_isec_raw = sbwt_isec.reconstruct_padded_spectrum(n_threads);
                let mut kmers_isec: Vec<Vec<u8>> = spectrum_isec_raw.chunks(k).map(|c| c.to_vec()).collect();
                kmers_isec.sort();
                assert_eq!(kmers_true, kmers_isec,
                    "n_threads={n_threads}, optimize_peak_ram={optimize_peak_ram}: \
                     orphaned branch dummy not repaired correctly");
            }
        }
    }

    #[test]
    fn test_intersect_revived_dead_end_dummy() {
        // k=4. Intersection = {ACGT}, a new source (predecessors TACG / GACG not shared).
        // Both indexes contain dummy $$AC (via sources ACAA / ACCC) whose edges (A vs C)
        // AND to nothing -> pass 1 flags it dead. But ACGT's fresh chain $$$A,$$AC,$ACG
        // passes through $$AC, so the repair must revive it.
        let seq1 = b"ACAATACGT";
        let seq2 = b"ACCCGACGT";
        check_intersect(seq1, seq2, 4, 1);
    }

    #[test]
    fn test_difference_single_disjoint_kmers() {
        let seq1 = b"ACCTT";
        let seq2 = b"ATGCG";
        check_difference(seq1, seq2, 5, 1);
    }

    // ── Difference helpers and tests ──────────────────────────────────────────

    fn check_difference(seq1: &[u8], seq2: &[u8], k: usize, n_threads: usize) {
        // Ground truth: manual k-mer difference (kmers in seq1 but not in seq2).
        let kmers1 = extract_kmers(seq1, k);
        let kmers2 = extract_kmers(seq2, k);
        let mut diff_kmers: Vec<Vec<u8>> = kmers1.difference(&kmers2).cloned().collect();
        diff_kmers.sort();

        let (sbwt_true, _) = BitPackedKmerSortingMem::new_from_vecs(&diff_kmers, k)
            .n_threads(n_threads)
            .run();

        let (sbwt1, _) = BitPackedKmerSortingMem::new_from_slices(&[seq1], k)
            .build_select_support(true)
            .n_threads(n_threads)
            .run();
        let (sbwt2, _) = BitPackedKmerSortingMem::new_from_slices(&[seq2], k)
            .n_threads(n_threads)
            .run();

        let spectrum_true_raw = sbwt_true.reconstruct_padded_spectrum(n_threads);
        let mut kmers_true: Vec<Vec<u8>> = spectrum_true_raw.chunks(k).map(|c| c.to_vec()).collect();
        kmers_true.sort();

        for optimize_peak_ram in [false, true] {
            let interleaving = MergeInterleaving::new(&sbwt1, &sbwt2, optimize_peak_ram, n_threads);

            assert_eq!(
                interleaving.difference_size(),
                diff_kmers.len(),
                "difference_size() mismatch: k={k}, n_threads={n_threads}"
            );

            let sbwt_diff = difference(
                Arc::new(sbwt1.clone()),
                Arc::new(sbwt2.clone()),
                Arc::new(interleaving),
                0,
                true,
                n_threads,
            ).unwrap();

            assert_eq!(sbwt_diff.n_kmers(), diff_kmers.len(),
                "n_kmers mismatch: k={k}, n_threads={n_threads}, optimize_peak_ram={optimize_peak_ram}");

            // When the difference is empty the SBWT has no real k-mers; spectrum
            // reconstruction is meaningless for a 0-node index so skip it.
            if diff_kmers.is_empty() { continue; }

            let spectrum_diff_raw = sbwt_diff.reconstruct_padded_spectrum(n_threads);
            let mut kmers_diff: Vec<Vec<u8>> = spectrum_diff_raw.chunks(k).map(|c| c.to_vec()).collect();
            kmers_diff.sort();

            assert_eq!(
                kmers_true, kmers_diff,
                "k={k}, n_threads={n_threads}, optimize_peak_ram={optimize_peak_ram}: \n\
                 Difference spectrum differs from ground truth.\n\
                 Expected (first 5): {:?}\n\
                 Found    (first 5): {:?}",
                &kmers_true[..std::cmp::min(5, kmers_true.len())],
                &kmers_diff[..std::cmp::min(5, kmers_diff.len())]
            );
        }
    }

    #[test]
    fn test_difference_dead_dummy_chain() {
        // k=5, index1 = {ACCTT}, index2 = S_5(CACCTT) = {CACCT, ACCTT}.  The difference is
        // empty, so the only correct output is the padded spectrum of the empty set, {$$$$$}.
        //
        // But index1's dummy chain $$$$A, $$$AC, $$ACC, $ACCT is exclusive to index1 (index2
        // pads CACCT instead, giving $$$$C, $$$CA, $$CAC, $CACC), so the s1 && !s2 predicate
        // keeps all four rows even though the real k-mer they were introduced to support is
        // gone.  The result is a dangling dummy chain leading nowhere.
        let seq1 = b"ACCTT" as &[u8];
        let seq2 = b"CACCTT" as &[u8];
        let n_threads = 1;

        let (sbwt1, _) = BitPackedKmerSortingMem::new_from_slices(&[seq1], 5)
            .build_select_support(true)
            .n_threads(n_threads)
            .run();
        let (sbwt2, _) = BitPackedKmerSortingMem::new_from_slices(&[seq2], 5)
            .n_threads(n_threads)
            .run();

        for optimize_peak_ram in [false, true] {
            let interleaving = MergeInterleaving::new(&sbwt1, &sbwt2, optimize_peak_ram, n_threads);
            let sbwt_diff = difference(
                Arc::new(sbwt1.clone()),
                Arc::new(sbwt2.clone()),
                Arc::new(interleaving),
                0,
                true,
                n_threads,
            ).unwrap();

            assert_eq!(sbwt_diff.n_kmers(), 0,
                "optimize_peak_ram={optimize_peak_ram}");
            assert_eq!(
                sbwt_diff.n_sets(), 1,
                "optimize_peak_ram={optimize_peak_ram}: expected only the root row $$$$$, \
                 got {} rows (dangling dummy chain retained)",
                sbwt_diff.n_sets()
            );
        }
    }

    #[test]
    fn test_difference_with_dummy_repair() {
        // seq1 and seq2 share a common prefix; unique tails ensure seq1 has k-mers not in seq2.
        let seq1 = b"AAGTACGAAAAAAAAAAACCCC";
        let seq2 = b"AAGTACGAAAAAAAAAAATTTT";
        for n_threads in [1, 3] {
            check_difference(seq1, seq2, 5, n_threads);
        }
    }

    #[test]
    fn test_difference_no_dummy_repair() {
        // Same no-dummy-repair trigger as test_intersect_no_dummy_repair but for difference.
        // seq1 = "A" + shared, seq2 = "C" + shared.
        // The first k-mer of the shared block (GTACG) is in seq1 but NOT in seq2's unique part,
        // however its predecessor AGTAC is NOT in the difference — no dummy chain repair needed.
        let shared = b"GTACGAAAAAAAAAAAAAAA" as &[u8];
        let seq1: Vec<u8> = b"A".iter().chain(shared).copied().collect();
        let seq2: Vec<u8> = b"C".iter().chain(shared).copied().collect();
        for n_threads in [1, 3] {
            check_difference(&seq1, &seq2, 5, n_threads);
        }
    }

    #[test]
    fn test_difference_random() {
        let k = 5;
        for (seed1, seed2) in [(42, 1042), (1337, 2337), (9999, 10999)] {
            let seq1 = crate::util::gen_random_dna_string(1000, seed1);
            let seq2 = crate::util::gen_random_dna_string(1000, seed2);
            for n_threads in [1, 3] {
                check_difference(&seq1, &seq2, k, n_threads);
            }
        }
    }

    #[test]
    fn test_difference_no_overlap() {
        // When seq1 and seq2 are completely disjoint, difference == seq1's k-mers.
        let seq1 = b"AAAATTTTAA";
        let seq2 = b"CCCCGGGGCC";
        check_difference(seq1, seq2, 5, 1);
    }

    #[test]
    fn test_difference_full_overlap() {
        // When seq1 == seq2, the difference should be empty.
        let seq = b"AAGTACGAAAAAAAAAAACCCC";
        check_difference(seq, seq, 5, 1);
    }

    #[test]
    fn test_difference_random_wide_k() {
        // test_difference_random uses k=5 on 1000-base strings, which saturates all 4^5 5-mers
        // and so barely exercises dummy chains at all.  Larger k leaves the k-mer space sparse,
        // giving long dummy chains in both inputs, chains that index2 removes the real k-mers
        // from, and chains index1 has no counterpart for.
        for k in [3, 5, 8, 12, 20] {
            for (seed1, seed2) in [(1, 2), (31, 32)] {
                for (len1, len2) in [(60, 200), (500, 500)] {
                    let a = crate::util::gen_random_dna_string(len1, seed1);
                    let b = crate::util::gen_random_dna_string(len2, seed2);
                    // Partial overlap: b prefixed with the first half of a.
                    let shared: Vec<u8> = a[..len1 / 2].iter().chain(b.iter()).copied().collect();
                    for (x, y) in [(&a, &b), (&a, &shared), (&shared, &a)] {
                        check_difference(x, y, k, 1);
                    }
                }
            }
        }
    }

    #[test]
    fn test_difference_thread_and_low_ram_consistency() {
        // Thread count and low-RAM mode must not change the result.  Compared directly rather
        // than via check_difference, which reconstructs the ground-truth spectrum with
        // n_threads and panics when the difference is empty (a 1-row index cannot be split).
        for k in [5, 12] {
            let a = crate::util::gen_random_dna_string(2000, 1);
            let b = crate::util::gen_random_dna_string(2000, 2);
            let shared: Vec<u8> = a[..1000].iter().chain(b.iter()).copied().collect();
            for (x, y) in [(&a, &b), (&a, &shared), (&shared, &a)] {
                let (s1, _) = BitPackedKmerSortingMem::new_from_slices(&[x.as_slice()], k)
                    .build_select_support(true)
                    .n_threads(1).run();
                let (s2, _) = BitPackedKmerSortingMem::new_from_slices(&[y.as_slice()], k)
                    .n_threads(1).run();
                let mut reference = None;
                for n_threads in [1, 2, 4] {
                    for opt_ram in [false, true] {
                        let il = MergeInterleaving::new(&s1, &s2, opt_ram, n_threads);
                        let d = difference(Arc::new(s1.clone()), Arc::new(s2.clone()),
                            Arc::new(il), 0, opt_ram, n_threads).unwrap();
                        let rows: Vec<Vec<bool>> = (0..d.n_sets()).map(|i| {
                            (0..4).map(|c| d.sbwt().set_contains(i, c)).collect()
                        }).collect();
                        let got = (d.n_kmers(), d.n_sets(), rows);
                        match &reference {
                            None => reference = Some(got),
                            Some(r) => assert_eq!(*r, got,
                                "k={k} n_threads={n_threads} opt_ram={opt_ram}"),
                        }
                    }
                }
            }
        }
    }


    // ── Difference stress-test helpers ────────────────────────────────────────
    //
    // These build indexes from explicit k-mer *sets* rather than from sequences.  Every SBWT is
    // the padded spectrum of some k-mer set, so this reaches dummy-chain configurations that are
    // awkward or impossible to reach by picking input sequences, which is where the difference's
    // dummy handling has been wrong.

    fn build_from_kmer_set(kmers: &[Vec<u8>], k: usize, with_select: bool) -> SbwtIndex<SubsetMatrix> {
        let mut sorted = kmers.to_vec();
        sorted.sort();
        BitPackedKmerSortingMem::new_from_vecs(&sorted, k)
            .build_select_support(with_select)
            .n_threads(1).run().0
    }

    /// Full identifying content of an index: k-mer count, row count, and every subset.  Two
    /// indexes with equal fingerprints are equal, since the C array is derived from the rows.
    /// Stronger than comparing reconstructed spectra, and it works for empty results, where
    /// reconstruct_padded_spectrum cannot be used.
    fn index_fingerprint(d: &SbwtIndex<SubsetMatrix>) -> (usize, usize, Vec<Vec<bool>>) {
        let rows = (0..d.n_sets())
            .map(|i| (0..4).map(|c| d.sbwt().set_contains(i, c)).collect())
            .collect();
        (d.n_kmers(), d.n_sets(), rows)
    }

    /// Asserts `difference(build(kmers1), build(kmers2))` equals a from-scratch build of the set
    /// difference, in both the default and low-RAM modes.  `case` labels the failure.
    fn assert_difference_correct(kmers1: &[Vec<u8>], kmers2: &[Vec<u8>], k: usize, case: &str) {
        // These are k-mer sets: drop repeats so the expected count is a set difference.
        let dedup = |v: &[Vec<u8>]| {
            let mut out: Vec<Vec<u8>> = Vec::new();
            for x in v { if !out.contains(x) { out.push(x.clone()); } }
            out
        };
        let kmers1 = &dedup(kmers1);
        let kmers2 = &dedup(kmers2);
        let expected: Vec<Vec<u8>> =
            kmers1.iter().filter(|x| !kmers2.contains(x)).cloned().collect();
        let truth = index_fingerprint(&build_from_kmer_set(&expected, k, true));

        for optimize_peak_ram in [false, true] {
            let a = build_from_kmer_set(kmers1, k, true);
            let b = build_from_kmer_set(kmers2, k, false);
            let il = MergeInterleaving::new(&a, &b, optimize_peak_ram, 1);
            assert_eq!(il.difference_size(), expected.len(),
                "{case}: difference_size() mismatch (k={k}, optimize_peak_ram={optimize_peak_ram})");
            let d = difference(Arc::new(a), Arc::new(b), Arc::new(il), 0, optimize_peak_ram, 1).unwrap();
            assert_eq!(truth, index_fingerprint(&d),
                "{case}: differs from ground truth (k={k}, optimize_peak_ram={optimize_peak_ram})\n\
                 index1 = {kmers1:?}\nindex2 = {kmers2:?}\nexpected k-mers = {expected:?}");
        }
    }

    #[test]
    fn test_repair_without_sources_multithreaded() {
        // Dead-end-only set operations run the dummy repair with no source k-mers: it only
        // removes dead chains, and the root is the only needed dummy node. The merge plans are
        // tiny, so with several threads some pieces are empty, in intersect and difference.
        // Fingerprints are compared because an empty result cannot be spectrum-reconstructed
        // in parallel.
        let k = 5;
        // Difference: {ACCTT} \ {CACCT, ACCTT} = {} with index1's whole chain dangling.
        let a = build_from_kmer_set(&kmers_of(b"ACCTT", k), k, true);
        let b = build_from_kmer_set(&kmers_of(b"CACCTT", k), k, true);
        // Intersection: {ACCTT} and {ATGCG} share only the dummy $$$$A.
        let c = build_from_kmer_set(&kmers_of(b"ATGCG", k), k, true);
        let truth = index_fingerprint(&build_from_kmer_set(&[], k, true));

        for n_threads in [2, 4] {
            for opt_ram in [false, true] {
                let il = MergeInterleaving::new(&a, &b, opt_ram, n_threads);
                let d = difference(Arc::new(a.clone()), Arc::new(b.clone()),
                    Arc::new(il), 0, opt_ram, n_threads).unwrap();
                assert_eq!(truth, index_fingerprint(&d),
                    "difference: n_threads={n_threads} opt_ram={opt_ram}");

                let il = MergeInterleaving::new(&a, &c, opt_ram, n_threads);
                let i = intersect(Arc::new(a.clone()), Arc::new(c.clone()),
                    Arc::new(il), 0, opt_ram, n_threads).unwrap();
                assert_eq!(truth, index_fingerprint(&i),
                    "intersect: n_threads={n_threads} opt_ram={opt_ram}");
            }
        }
    }

    #[test]
    fn test_more_threads_than_positions() {
        // With more threads than positions, some thread pieces are empty, in the interleaving
        // and in all three set operations. The results must not depend on the thread count.
        let cases: [(&[u8], &[u8], usize); 4] = [
            (b"ACGTA", b"TTGCA", 4),
            (b"ACTGA", b"CTGAC", 5),  // Redundant dummy in the merge
            (b"AACGT", b"CGTAAC", 3), // All dummies redundant in the merge
            (b"ACCTT", b"CACCTT", 5), // Dummy repair in the difference
        ];
        for (seq1, seq2, k) in cases {
            let a = build_from_kmer_set(&kmers_of(seq1, k), k, true);
            let b = build_from_kmer_set(&kmers_of(seq2, k), k, true);
            let mut reference = None;
            for n_threads in [1, 3, 8, 64] {
                for opt_ram in [false, true] {
                    let il = Arc::new(MergeInterleaving::new(&a, &b, opt_ram, n_threads));
                    let (a_arc, b_arc) = (Arc::new(a.clone()), Arc::new(b.clone()));
                    let m = merge(a_arc.clone(), b_arc.clone(), il.clone(), 0, n_threads);
                    let i = intersect(a_arc.clone(), b_arc.clone(), il.clone(), 0, opt_ram, n_threads).unwrap();
                    let d = difference(a_arc, b_arc, il.clone(), 0, opt_ram, n_threads).unwrap();
                    let got = (Arc::try_unwrap(il).unwrap(),
                        index_fingerprint(&m), index_fingerprint(&i), index_fingerprint(&d));
                    match &reference {
                        None => reference = Some(got),
                        Some(r) => assert_eq!(*r, got,
                            "seq1={seq1:?} seq2={seq2:?} k={k} n_threads={n_threads} opt_ram={opt_ram}"),
                    }
                }
            }
        }
    }

    #[test]
    fn test_intersect_and_difference_with_removed_positions() {
        // Every node of the result is at an unremoved position of the returned interleaving, in
        // order, and the node at the position is the node of that input (or a new dummy node
        // of a repaired chain if it is in neither input).
        let k = 5;
        let shared = b"GTACGAAAAAAAAAAAAAAA" as &[u8];
        let repair1: Vec<u8> = b"A".iter().chain(shared).copied().collect();
        let repair2: Vec<u8> = b"C".iter().chain(shared).copied().collect();
        let random1 = crate::util::gen_random_dna_string(400, 21);
        let random2: Vec<u8> = random1[150..].iter().chain(crate::util::gen_random_dna_string(200, 22).iter()).copied().collect();
        let cases: Vec<(&str, Vec<u8>, Vec<u8>)> = vec![
            ("no repair", b"AAGTACGAAAAAAAAAAACCCC".to_vec(), b"AAGTACGAAAAAAAAAAATTTT".to_vec()),
            ("repair", repair1, repair2),
            ("dead chain and repair", b"ACCTTGGGTACGTTTTTTTTTTTT".to_vec(), b"ACCTGAGGTACGTTTTTTTTTTTT".to_vec()),
            ("empty intersection", b"ACCTT".to_vec(), b"GGGCA".to_vec()),
            ("random", random1, random2),
            // All cycles: the only kind of difference that needs no dummy chains beyond the root,
            // so the only one that takes the direct pass
            ("cycle", b"ACG".iter().cycle().take(k + 32).copied().collect(), b"TTTTTTTT".to_vec()),
        ];
        for is_difference in [false, true] {
            let (mut with_s3, mut without_s3, mut n_new_nodes) = (false, false, 0);
            for (case, seq1, seq2) in cases.iter() {
                let case = format!("{case}, difference = {is_difference}");
                for n_threads in [1, 3] {
                    let index1 = build_from_kmer_set(&kmers_of(seq1, k), k, true);
                    let index2 = build_from_kmer_set(&kmers_of(seq2, k), k, true);
                    let il = Arc::new(MergeInterleaving::new(&index1, &index2, false, n_threads));
                    let (plain, (mut result, three_way, removed)) = if is_difference {
                        (difference(Arc::new(index1.clone()), Arc::new(index2.clone()), il.clone(), 0, false, n_threads).unwrap(),
                         difference_with_removed_positions(Arc::new(index1.clone()), Arc::new(index2.clone()), il, 0, false, n_threads).unwrap())
                    } else {
                        (intersect(Arc::new(index1.clone()), Arc::new(index2.clone()), il.clone(), 0, false, n_threads).unwrap(),
                         intersect_with_removed_positions(Arc::new(index1.clone()), Arc::new(index2.clone()), il, 0, false, n_threads).unwrap())
                    };
                    assert_eq!(index_fingerprint(&result), index_fingerprint(&plain), "{case}");

                    result.build_select(); // The inputs already have select support
                    assert_eq!(removed.len(), three_way.s1.len(), "{case}");
                    assert_eq!(removed.count_zeros(), result.n_sets(), "{case}");
                    with_s3 |= three_way.s3.any();
                    without_s3 |= !three_way.s3.any();

                    let (mut c1, mut c2) = (0, 0);
                    let mut result_colex = 0;
                    let mut nodes = Vec::<Vec<u8>>::with_capacity(removed.len()); // The node at each position
                    for p in 0..removed.len() {
                        if !removed[p] {
                            let kmer = result.access_kmer(result_colex);
                            if three_way.s1[p] {
                                assert_eq!(kmer, index1.access_kmer(c1), "{case}: position {p}");
                            } else if three_way.s2[p] {
                                assert_eq!(kmer, index2.access_kmer(c2), "{case}: position {p}");
                            } else {
                                assert!(three_way.s3[p], "{case}: position {p} is in no input");
                                assert!(kmer.contains(&b'$'), "{case}: new node {} is not a dummy", String::from_utf8_lossy(&kmer));
                                n_new_nodes += 1;
                            }
                            nodes.push(kmer);
                            result_colex += 1;
                        } else if three_way.s1[p] {
                            nodes.push(index1.access_kmer(c1));
                        } else {
                            assert!(three_way.s2[p], "{case}: removed position {p} is in no input");
                            nodes.push(index2.access_kmer(c2));
                        }
                        c1 += three_way.s1[p] as usize;
                        c2 += three_way.s2[p] as usize;
                    }
                    // The groups of the merge plan: a position starts one iff its (k-1)-suffix differs
                    // from that of the previous position
                    for p in 0..nodes.len() {
                        let starts_group = p == 0 || nodes[p][1..] != nodes[p - 1][1..];
                        assert_eq!(three_way.is_leader[p], starts_group, "{case}: group start at position {p} ({})", String::from_utf8_lossy(&nodes[p]));
                    }
                    assert_eq!(result_k_minus_1_marks(&three_way.is_leader, Some(&removed), n_threads), result.mark_k_minus_1_mers(1), "{case}: groups of the result");
                }
            }
            assert!(with_s3 && without_s3, "both paths must be covered, difference = {is_difference}");
            assert!(n_new_nodes > 0, "new dummy nodes from the repair must be covered, difference = {is_difference}");
        }
    }

    /// All k-mers of `seq`, in the order they first occur.
    fn kmers_of(seq: &[u8], k: usize) -> Vec<Vec<u8>> {
        let mut out: Vec<Vec<u8>> = Vec::new();
        for w in seq.windows(k) {
            if !out.contains(&w.to_vec()) { out.push(w.to_vec()); }
        }
        out
    }

    #[test]
    fn test_difference_shared_dummy_prefix_sweep() {
        // The result may need a dummy that both inputs have.  A and B are single k-mers sharing
        // exactly a j-base prefix, so their dummy chains coincide for the first j+1 rows and
        // diverge after: $^k and $^(k-1)A... are shared, the rest are exclusive.  Sweeping j
        // walks the shared/exclusive boundary along the whole chain.  j=1, k=5 is the originally
        // reported failure (ACCTT vs ATGCG): $$$$A is shared, so differencing the dummies dropped
        // it and broke the chain to ACCTT.
        // k >= 3 is a requirement of the bitpacked k-mer sorting builder (BIN_PREFIX_LEN).
        for k in [3, 5, 8] {
            for j in 0..k {
                let shared_prefix: Vec<u8> = vec![b'A'; j];
                let a: Vec<u8> = shared_prefix.iter().copied()
                    .chain(std::iter::repeat(b'C').take(k - j)).collect();
                let b: Vec<u8> = shared_prefix.iter().copied()
                    .chain(std::iter::repeat(b'G').take(k - j)).collect();
                assert_difference_correct(&[a.clone()], &[b.clone()], k,
                    &format!("shared prefix of length {j}"));
                // And the reverse direction, which differs because only index1's dummies are
                // candidates for reuse.
                assert_difference_correct(&[b], &[a], k,
                    &format!("shared prefix of length {j}, reversed"));
            }
        }
    }

    #[test]
    fn test_difference_dead_dummy_chain_sweep() {
        // The mirror case: index1's chain is exclusive to index1, but the real k-mer it was
        // introduced to support is removed by index2, leaving the chain dangling.  index2 holds
        // that k-mer plus a predecessor for it, so index2 pads the predecessor instead and has no
        // chain in common with index1.  Sweeping the shared suffix length varies how much of
        // index1's chain is exclusive.
        for k in [3, 5, 8] {
            for tail in 1..k {
                // x = A^(k-tail) C^tail, and index2 additionally holds G + x[..k-1], a
                // predecessor of x, so x needs no chain in index2.
                let x: Vec<u8> = std::iter::repeat(b'A').take(k - tail)
                    .chain(std::iter::repeat(b'C').take(tail)).collect();
                let pred: Vec<u8> = std::iter::once(b'G').chain(x[..k - 1].iter().copied()).collect();
                assert_difference_correct(&[x.clone()], &[x.clone(), pred], k,
                    &format!("dead chain, tail={tail}"));
            }
        }
    }

    #[test]
    fn test_difference_chain_broken_at_each_position() {
        // A path of real k-mers Y1 -> Y2 -> ... -> Ym in index1, with index2 removing exactly one
        // of them.  Every k-mer after the removed one loses its predecessor and needs a fresh
        // dummy chain, while the ones before it keep index1's.  Sweeping the removed position
        // covers the boundary between reused and rebuilt chains at every point in the path.
        for k in [3, 5, 8] {
            let seq = b"ACGTACGGTTACAGGCATTGCA";
            let path = kmers_of(seq, k);
            for i in 0..path.len() {
                let removed = vec![path[i].clone()];
                assert_difference_correct(&path, &removed, k,
                    &format!("path k-mer {i} of {} removed", path.len()));
            }
            // And removing every other one, so many chains are rebuilt at once.
            let every_other: Vec<Vec<u8>> =
                path.iter().step_by(2).cloned().collect();
            assert_difference_correct(&path, &every_other, k, "every other path k-mer removed");
        }
    }

    #[test]
    fn test_difference_branching_suffix_groups() {
        // Suffix groups holding several real k-mers, with index2 removing some but not all.  The
        // outgoing edges of a group are stored once, at its first row, and are computed by OR-ing
        // over the group's rows, so a group that is partly removed exercises that per-group
        // reduction and the "does this group hold a real difference k-mer" test that selects
        // between the edge rule of the inputs and the edges of the repaired chains.
        for k in [3, 5] {
            // All four k-mers cA^(k-1) share the (k-1)-suffix A^(k-1), so they form one group.
            let group: Vec<Vec<u8>> = [b'A', b'C', b'G', b'T'].iter()
                .map(|&c| std::iter::once(c).chain(std::iter::repeat(b'A').take(k - 1)).collect())
                .collect();
            for keep_mask in 0..16u32 {
                let removed: Vec<Vec<u8>> = (0..4)
                    .filter(|i| (keep_mask >> i) & 1 == 1)
                    .map(|i| group[i].clone())
                    .collect();
                assert_difference_correct(&group, &removed, k,
                    &format!("branching group, removed mask {keep_mask:04b}"));
            }
        }
    }

    #[test]
    fn test_difference_phantom_edge_guard() {
        // Two chains leaving a common dummy prefix: index1 holds ACCTT and AGGGG, so its chains
        // $$$$A -> $$$AC -> ... and $$$$A -> $$$AG -> ... branch at $$$$A.  index2 removes AGGGG
        // and supplies a real predecessor for it (TAGGG), so index2 has no $$$AG chain of its own.
        //
        // The difference is {ACCTT}, whose chain must keep the C branch and drop the G branch.
        // Selecting edges by "in index1 but not index2" would set both, because index2 has
        // nothing in the $$$A group to cancel the G — a phantom edge into a row the result does
        // not contain.  The G branch must come from a repaired chain or not at all.
        let a = vec![b"ACCTT".to_vec(), b"AGGGG".to_vec()];
        let b = vec![b"AGGGG".to_vec(), b"TAGGG".to_vec()];
        assert_difference_correct(&a, &b, 5, "phantom edge, C branch survives");

        // Same shape with the surviving branch on the other side.
        let a2 = vec![b"ACCTT".to_vec(), b"AGGGG".to_vec()];
        let b2 = vec![b"ACCTT".to_vec(), b"TACCT".to_vec()];
        assert_difference_correct(&a2, &b2, 5, "phantom edge, G branch survives");
    }

    #[test]
    fn test_difference_cyclic_results() {
        // Results whose de Bruijn graph is all cycles need no dummy chains beyond the root, which
        // is the only case that still takes the direct pass.  A self-loop (A^k) and longer cycles
        // from repeated periodic sequences both land there.
        for k in [3, 5, 8] {
            let self_loop = vec![vec![b'A'; k]];
            assert_difference_correct(&self_loop, &[vec![b'C'; k]], k, "self-loop preserved");
            assert_difference_correct(&self_loop, &self_loop, k, "self-loop removed");

            // ACGACGACG... is periodic, so its k-mers form one cycle with no source node.
            let periodic: Vec<u8> = b"ACG".iter().cycle().take(k + 32).copied().collect();
            let cycle = kmers_of(&periodic, k);
            assert_difference_correct(&cycle, &[vec![b'T'; k]], k, "cycle preserved");
            assert_difference_correct(&cycle, &cycle, k, "cycle removed");
            // A cycle plus a tail hanging off it: the tail needs a chain, the cycle does not.
            let with_tail: Vec<u8> = periodic.iter().copied().chain(b"TTTT".iter().copied()).collect();
            assert_difference_correct(&kmers_of(&with_tail, k), &cycle, k, "tail off a cycle");
        }
    }

    #[test]
    fn test_difference_degenerate_set_relations() {
        // Empty inputs, and the four containment regimes, at several k.
        for k in [3, 5, 8] {
            let a = kmers_of(b"ACGTTGCAACGT", k);
            let subset: Vec<Vec<u8>> = a.iter().take(a.len() / 2).cloned().collect();
            let disjoint = kmers_of(b"GGGGGGGGGGGG", k);
            let empty: Vec<Vec<u8>> = vec![];

            assert_difference_correct(&a, &a, k, "identical");
            assert_difference_correct(&a, &subset, k, "superset minus subset");
            assert_difference_correct(&subset, &a, k, "subset minus superset");
            assert_difference_correct(&a, &disjoint, k, "disjoint");
            assert_difference_correct(&a, &empty, k, "minus empty");
            assert_difference_correct(&empty, &a, k, "empty minus");
            assert_difference_correct(&empty, &empty, k, "empty minus empty");
        }
    }

    #[test]
    fn test_difference_random_kmer_sets() {
        // Random k-mer sets rather than random sequences.  A sequence's k-mers form a path, so
        // its padded spectrum has few dummy chains; an arbitrary set is fragmented into many
        // short unitigs and so has many, which is what the dummy handling operates on.  The
        // density sweep moves between "mostly isolated k-mers, one chain each" and "mostly
        // connected, few chains".
        for k in [3, 5, 8, 12] {
            for seed in [1u64, 7, 99] {
                for density_num in [1usize, 2, 4, 8] {
                    // Draw a pool of random k-mers by chunking a random string, then split it
                    // between the two inputs with an overlapping middle section.
                    let pool_len = 64 * k;
                    let pool_seq = crate::util::gen_random_dna_string(pool_len, seed);
                    let pool: Vec<Vec<u8>> = pool_seq.chunks_exact(k)
                        .map(|c| c.to_vec())
                        .step_by(density_num.max(1))
                        .collect();
                    if pool.len() < 4 { continue; }

                    let cut1 = pool.len() / 3;
                    let cut2 = 2 * pool.len() / 3;
                    let s1: Vec<Vec<u8>> = pool[..cut2].to_vec();
                    let s2: Vec<Vec<u8>> = pool[cut1..].to_vec();
                    assert_difference_correct(&s1, &s2, k,
                        &format!("random sets, seed={seed}, step={density_num}"));
                    assert_difference_correct(&s2, &s1, k,
                        &format!("random sets reversed, seed={seed}, step={density_num}"));
                }
            }
        }
    }

    #[test]
    fn test_difference_multi_sequence_inputs() {
        // Indexes built from several sequences at once, so each input has many separate dummy
        // chains, and the two inputs share some sequences but not others.
        let seqs: Vec<Vec<u8>> = (0..6)
            .map(|i| crate::util::gen_random_dna_string(40 + 7 * i, 1000 + i as u64))
            .collect();
        for k in [3, 5, 8, 12] {
            let mut a: Vec<Vec<u8>> = Vec::new();
            for s in &seqs[..4] { for x in kmers_of(s, k) { if !a.contains(&x) { a.push(x); } } }
            let mut b: Vec<Vec<u8>> = Vec::new();
            for s in &seqs[2..] { for x in kmers_of(s, k) { if !b.contains(&x) { b.push(x); } } }
            assert_difference_correct(&a, &b, k, "multi-sequence inputs");
            assert_difference_correct(&b, &a, k, "multi-sequence inputs reversed");
        }
    }

    // ── Filter ──────────────────────────────────────────────────────────────

    /// Filters an index of `kmers` by `keep_kmer` and checks that the result is the same as an index
    /// built from scratch from the kept k-mers, with and without given group starts, and that every
    /// node of the result is at an unremoved position of the returned merge plan: a node of the
    /// input, or a new dummy node of the repair.
    fn check_filter(kmers: &[Vec<u8>], k: usize, keep_kmer: impl Fn(&[u8]) -> bool, case: &str) {
        let index = build_from_kmer_set(kmers, k, true);
        let keep: BitVec<u64, Lsb0> = (0..index.n_sets()).map(|i| {
            let kmer = index.access_kmer(i);
            !kmer.contains(&b'$') && keep_kmer(&kmer)
        }).collect();
        let expected: Vec<Vec<u8>> = kmers.iter().filter(|x| keep_kmer(x)).cloned().collect();
        let truth = index_fingerprint(&build_from_kmer_set(&expected, k, false));

        let group_starts = index.mark_k_minus_1_mers(1);
        let group_starts: BitVec<u64, Lsb0> = group_starts.iter().by_vals().collect();
        for (given_groups, n_threads, optimize_peak_ram) in [(false, 1, false), (true, 3, false), (false, 3, true)] {
            let case = format!("{case}, k = {k}, group starts given: {given_groups}, {n_threads} threads, low RAM: {optimize_peak_ram}");
            let groups = given_groups.then(|| group_starts.clone());
            let plain = filter(Arc::new(index.clone()), keep.clone(), groups.clone(), 0, optimize_peak_ram, n_threads).unwrap();
            assert_eq!(index_fingerprint(&plain), truth, "{case}");

            let (mut result, plan, removed) = filter_with_removed_positions(Arc::new(index.clone()), keep.clone(), groups, 0, optimize_peak_ram, n_threads).unwrap();
            assert_eq!(index_fingerprint(&result), truth, "{case}");
            result.build_select();
            assert_eq!(removed.len(), plan.s1.len(), "{case}");
            assert_eq!(removed.count_zeros(), result.n_sets(), "{case}");
            assert_eq!(result_k_minus_1_marks(&plan.is_leader, Some(&removed), n_threads), result.mark_k_minus_1_mers(1), "{case}: groups of the result");
            let mut c1 = 0;
            let mut result_colex = 0;
            for p in 0..removed.len() {
                if !removed[p] {
                    let kmer = result.access_kmer(result_colex);
                    if plan.s1[p] {
                        assert_eq!(kmer, index.access_kmer(c1), "{case}: position {p}");
                    } else {
                        assert!(plan.s3[p], "{case}: position {p} is in no input");
                        assert!(kmer.contains(&b'$'), "{case}: new node {} is not a dummy", String::from_utf8_lossy(&kmer));
                    }
                    result_colex += 1;
                }
                c1 += plan.s1[p] as usize;
            }
        }
    }

    /// A deterministic pseudo-random choice of about `percent` % of the k-mers.
    fn random_choice(kmer: &[u8], seed: u64, percent: u64) -> bool {
        let mut h: u64 = 0xcbf29ce484222325 ^ seed;
        for &b in kmer {
            h = (h ^ b as u64).wrapping_mul(0x100000001b3);
        }
        h % 100 < percent
    }

    #[test]
    fn test_filter_random() {
        for k in [3, 5, 8, 11] {
            let genome = crate::util::gen_random_dna_string(300, 300 + k as u64);
            let other = crate::util::gen_random_dna_string(150, 400 + k as u64);
            let kmers = kmers_of_set(&[kmers_of(&genome, k), kmers_of(&other, k)].concat());
            for percent in [0, 10, 50, 90, 100] {
                for seed in [1, 2] {
                    check_filter(&kmers, k, |x| random_choice(x, seed, percent), &format!("{percent} % random"));
                }
            }
        }
    }

    #[test]
    fn test_filter_substring() {
        // Keeping the k-mers of a part of a sequence, which cuts it at both ends
        let k = 7;
        let genome = crate::util::gen_random_dna_string(400, 77);
        let kmers = kmers_of(&genome, k);
        let part = kmers_of(&genome[100..250], k);
        check_filter(&kmers, k, |x| part.iter().any(|y| y == x), "middle part");
        check_filter(&kmers, k, |x| !part.iter().any(|y| y == x), "without the middle part");
    }

    #[test]
    fn test_filter_cycle() {
        // A cycle needs no dummy chains beyond the root, which takes the direct pass when all of
        // it is kept
        for k in [3, 5, 8] {
            let periodic: Vec<u8> = b"ACG".iter().cycle().take(k + 32).copied().collect();
            let kmers = kmers_of(&periodic, k);
            check_filter(&kmers, k, |_| true, "whole cycle");
            check_filter(&kmers, k, |_| false, "nothing of a cycle");
            check_filter(&kmers, k, |x| x[0] != b'A', "cycle cut");
        }
    }

    // ── Dummy chains of the repair ──────────────────────────────────────────

    /// Checks needed_dummies against the definition: the dummy chains of the sources as strings,
    /// each at its position among all nodes of the inputs in colex order (where `$` is the smallest
    /// character), or before the first larger node if it is new. Without kmers2, the merge plan is
    /// index1 with itself, as for a filter.
    fn check_needed_dummies(kmers1: &[Vec<u8>], kmers2: Option<&[Vec<u8>]>, k: usize, sources: &[Vec<u8>], case: &str) -> (usize, usize) {
        let index1 = build_from_kmer_set(kmers1, k, true);
        let index2 = kmers2.map(|kmers2| build_from_kmer_set(kmers2, k, true));
        let (s1, s2) = match &index2 {
            Some(index2) => {
                let plan = MergeInterleaving::new(&index1, index2, false, 1);
                (plan.s1, Some(plan.s2))
            },
            None => (bitvec![u64, Lsb0; 1; index1.n_sets()], None),
        };
        // The nodes of the inputs as strings, in the order of the merge plan
        let (mut c1, mut c2) = (0, 0);
        let nodes: Vec<Vec<u8>> = (0..s1.len()).map(|p| {
            let node = if s1[p] { index1.access_kmer(c1) } else { index2.as_ref().unwrap().access_kmer(c2) };
            c1 += s1[p] as usize;
            c2 += s2.as_ref().is_some_and(|s2| s2[p]) as usize;
            node
        }).collect();
        let colex_less = |a: &[u8], b: &[u8]| a.iter().rev().lt(b.iter().rev());
        assert!(nodes.windows(2).all(|w| colex_less(&w[0], &w[1])), "{case}: the merge plan is not in colex order");

        // Sources can be dummy nodes: some of them, as in a difference or a filter
        let mut sources = sources.to_vec();
        sources.extend((0..index1.n_sets()).map(|i| index1.access_kmer(i)).filter(|x| x.contains(&b'$') && x[k - 1] != b'$').step_by(3));
        // The expected dummy nodes, with the edges of all sources through them
        let mut expected_edges = std::collections::BTreeMap::<Vec<u8>, u8>::new();
        for source in &sources {
            let real: Vec<u8> = source.iter().copied().skip_while(|&c| c == b'$').collect();
            for m in 0..real.len() {
                let node: Vec<u8> = std::iter::repeat_n(b'$', k - m).chain(real[..m].iter().copied()).collect();
                *expected_edges.entry(node).or_insert(0) |= 1 << crate::util::ACGT_TO_0123[real[m] as usize];
            }
        }
        // New nodes with their position before the first larger node, existing ones by position
        let mut expected_new = Vec::<super::dummy_chains::NeededDummy>::new();
        let mut expected_existing = std::collections::BTreeMap::<usize, u8>::from([(0, 0)]); // The root is always needed
        for (node, edges) in expected_edges {
            match nodes.iter().position(|x| *x == node) {
                Some(pos) => *expected_existing.entry(pos).or_insert(0) |= edges,
                None => {
                    let n_dollars = node.iter().take_while(|&&c| c == b'$').count();
                    expected_new.push(super::dummy_chains::NeededDummy::new_node(nodes.iter().filter(|x| colex_less(x, &node)).count(), n_dollars, edges));
                },
            }
        }
        expected_new.sort_by_key(|d| (d.pos(), std::cmp::Reverse(d.n_dollars())));

        let colex_of: std::collections::HashMap<Vec<u8>, usize> = (0..index1.n_sets()).map(|i| (index1.access_kmer(i), i)).collect();
        let source_colexes: Vec<usize> = sources.iter().map(|source| colex_of[source]).collect();
        let needed = super::dummy_chains::needed_dummies(&index1, index2.as_ref(), &s1, s2.as_ref(), source_colexes, "[test]");
        assert_eq!(needed.new_nodes(), expected_new, "{case}");
        // Sorted by position, each node once, with the edges of all sources through it
        assert!(needed.existing_nodes().windows(2).all(|w| w[0].pos() < w[1].pos()), "{case}: existing nodes not sorted, or twice");
        let existing: std::collections::BTreeMap<usize, u8> = needed.existing_nodes().iter().map(|e| (e.pos(), e.edges())).collect();
        assert_eq!(existing, expected_existing, "{case}");
        (expected_new.len(), expected_existing.len())
    }

    #[test]
    fn test_needed_dummies() {
        use rand_chacha::rand_core::{RngCore, SeedableRng};
        let (mut n_new, mut n_existing) = (0, 0);
        let mut count = |(new, existing): (usize, usize)| { n_new += new; n_existing += existing; };
        // Around the values of k where a packed source gets one more word, and more words than fit
        // in an array
        for k in [3, 5, 8, 11, 31, 32, 33, 64, 140] {
            for seed in 0..4_u64 {
                let mut rng = rand_chacha::ChaCha20Rng::seed_from_u64(100 * k as u64 + seed);
                let genome = crate::util::gen_random_dna_string(200, 500 + 10 * k as u64 + seed);
                let mut piece = |len: usize| {
                    let start = rng.next_u64() as usize % (genome.len() - len);
                    genome[start..start + len].to_vec()
                };
                // Overlapping pieces of one genome, so that the chains of the sources share
                // prefixes, and some of their dummy nodes exist in one input or both
                let seqs1: Vec<Vec<u8>> = (0..6).map(|_| piece(k + 20)).collect();
                let seqs2: Vec<Vec<u8>> = (0..6).map(|_| piece(k + 20)).collect();
                let kmers1 = kmers_of_set(&seqs1.iter().flat_map(|s| kmers_of(s, k)).collect::<Vec<_>>());
                let kmers2 = kmers_of_set(&seqs2.iter().flat_map(|s| kmers_of(s, k)).collect::<Vec<_>>());
                let sources: Vec<Vec<u8>> = kmers1.iter().filter(|_| rng.next_u64() % 3 == 0).cloned().collect();
                let case = format!("k = {k}, seed {seed}");
                count(check_needed_dummies(&kmers1, Some(&kmers2), k, &sources, &format!("{case}, two inputs")));
                count(check_needed_dummies(&kmers1, None, k, &sources, &format!("{case}, one input")));
                count(check_needed_dummies(&kmers1, Some(&kmers2), k, &kmers1, &format!("{case}, all k-mers as sources")));
            }
        }
        eprintln!("needed dummies checked: {n_new} new, {n_existing} existing");
        assert!(n_new > 0 && n_existing > 0, "both new and existing dummy nodes must be covered");
    }
}
