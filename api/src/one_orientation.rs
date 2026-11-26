//! One orientation per k-mer pair from an existing index, without the original data: the
//! selection step of `sbwt remove-revcomp`.
//!
//! For the k-mer set S of an index, [select_one_orientation] writes sequences with exactly one
//! k-mer of every pair {x, rc(x)} with both x and rc(x) in S, and every k-mer of S whose reverse
//! complement is not in S. So the result has the k-mers of S up to orientation, and |S| minus the
//! number of pairs of them: exactly half for an index built with reverse complements (odd k), and
//! for any other index only the k-mers that occur in both orientations are reduced.
//!
//! It works on the unitigs of S (maximal non-branching paths of its de Bruijn graph, e.g. from
//! [Dbg::parallel_export_unitigs](crate::dbg::Dbg::parallel_export_unitigs)), so that the k-mers
//! along a kept unitig stay connected and the new index gets few dummy nodes:
//!
//! 1. For every unitig, the colex ranks of its k-mers and of their reverse complements (or "not in
//!    the index") are looked up with [KmerLookupIndex::streaming_search] on the unitig and on its
//!    reverse complement; the reverse complement of the k-mer at position i is the k-mer of the
//!    reverse complement at position n - 1 - i. This runs in parallel over chunks of unitigs.
//! 2. The unitigs are then processed in order with a bit vector over the colex ranks that marks
//!    the kept k-mers: a k-mer x is kept iff its reverse complement is not in the index, or has not
//!    been kept (yet); a kept k-mer is marked. The maximal runs of kept k-mers of a unitig are
//!    written as sequences.
//!
//! This keeps exactly one k-mer of every pair: whichever comes first in the order of the unitigs.
//! When the reverse complement of a unitig is again a unitig (always, for an index built with
//! reverse complements, up to where cyclic unitigs are cut open), the first of the two is kept
//! whole and all k-mers of the other are dropped. A unitig that reads the same as its reverse
//! complement keeps its first half. Unitigs are split only where the pairs of their k-mers are
//! spread over several other unitigs. The unitigs are exported by walking the graph, so this rule
//! keeps neighbouring unitigs in matching orientations (an order-independent rule that kept the
//! k-mer of the longer unitig gave more dummy nodes in the RECOMB prototype: 8.3% instead of 5.2%
//! of the k-mers on an E. coli index).
//!
//! The kept k-mers are in an arbitrary orientation. Reorient the sequences with
//! [crate::optimize_unitig_orientation] before building the new index, so that neighbouring
//! sequences link up.

use std::io::Write;

use rayon::prelude::*;

use crate::kmer_lookup_index::{KmerLookupIndex, Sufgroups};
use crate::sbwt::SbwtIndex;
use crate::subsetseq::SubsetSeq;
use crate::util::reverse_complement_in_place;
use crate::SeqStream;

/// Counts of [select_one_orientation].
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct OrientationSelectionStats {
    /// Unitigs read.
    pub n_unitigs: usize,
    /// K-mers in the unitigs read (each k-mer of the index once).
    pub n_kmers_in: usize,
    /// Of these, k-mers whose reverse complement is not in the index (all kept).
    pub n_unpaired: usize,
    /// Unitigs kept whole.
    pub n_unitigs_whole: usize,
    /// Unitigs dropped completely (the reverse complements of all their k-mers kept elsewhere).
    pub n_unitigs_dropped: usize,
    /// Unitigs kept in part (split into runs of kept k-mers).
    pub n_unitigs_split: usize,
    /// Sequences written.
    pub n_sequences_out: usize,
    /// K-mers in the sequences written.
    pub n_kmers_out: usize,
    /// Characters written.
    pub n_chars_out: usize,
}

/// Reads the unitigs of an index and writes, in FASTA, sequences with exactly one k-mer of every
/// pair {x, rc(x)} of k-mers of the index and every k-mer whose reverse complement is not in the
/// index (see the [module documentation](self)). `sufgroups` are the suffix group marks of `sbwt`;
/// the unitigs must be the unitigs of `sbwt` (panics if a k-mer of a unitig is not in it). The
/// ranks are looked up in parallel with `n_threads` threads, in chunks of about 64 MB of unitigs;
/// the decisions are made in the order of the unitigs, with one bit per SBWT set.
pub fn select_one_orientation<SS: SubsetSeq + Sync, S: SeqStream, W: Write>(
    sbwt: &SbwtIndex<SS>,
    sufgroups: &Sufgroups,
    mut unitigs: S,
    out: &mut W,
    n_threads: usize,
) -> std::io::Result<OrientationSelectionStats> {
    const CHUNK_CHARS: usize = 64 << 20;
    const UNITIGS_PER_TASK: usize = 4096;
    let k = sbwt.k();
    let mut lookup = KmerLookupIndex::new(sbwt, sufgroups);
    // Each orientation is looked up on its own, also in a one-orientation index
    lookup.canonical = false;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(n_threads).build().unwrap();
    let mut kept = bitvec::bitvec![0; sbwt.n_sets()]; // Bit r: the k-mer of colex rank r is kept
    let mut stats = OrientationSelectionStats::default();
    let mut chunk: Vec<Vec<u8>> = vec![];
    let mut chunk_chars = 0;
    let mut done = false;
    let mut keep = Vec::<bool>::new();
    while !done {
        match unitigs.stream_next() {
            Some(seq) => {
                assert!(seq.len() >= k, "a unitig is shorter than k");
                chunk_chars += seq.len();
                chunk.push(seq.to_vec());
                if chunk_chars < CHUNK_CHARS {
                    continue;
                }
            }
            None => done = true,
        }
        // The ranks of the k-mers of each unitig, and of their reverse complements by position
        let ranks: Vec<(Vec<usize>, Vec<Option<usize>>)> = pool.install(|| {
            chunk.par_chunks(UNITIGS_PER_TASK).flat_map_iter(|part| {
                let fw: Vec<&[u8]> = part.iter().map(|u| u.as_slice()).collect();
                let rcs: Vec<Vec<u8>> = part.iter().map(|u| { let mut rc = u.clone(); reverse_complement_in_place(&mut rc); rc }).collect();
                let rc: Vec<&[u8]> = rcs.iter().map(|u| u.as_slice()).collect();
                let fw_ranks = lookup.streaming_search(&fw);
                let rc_ranks = lookup.streaming_search(&rc);
                fw_ranks.into_iter().zip(rc_ranks).map(|(f, r)| {
                    let n = f.len();
                    let f: Vec<usize> = f.into_iter().map(|x| x.expect("a k-mer of a unitig is not in the index")).collect();
                    // The reverse complement of the k-mer starting at i is the k-mer of rc starting at n - 1 - i
                    let r: Vec<Option<usize>> = (0..n).map(|i| r[n - 1 - i]).collect();
                    (f, r)
                }).collect::<Vec<_>>()
            }).collect()
        });
        for (u, (fw, rc)) in chunk.iter().zip(ranks) {
            let n = fw.len();
            stats.n_unitigs += 1;
            stats.n_kmers_in += n;
            keep.clear();
            for i in 0..n {
                let keep_i = match rc[i] {
                    None => {
                        stats.n_unpaired += 1;
                        true
                    }
                    Some(r) => !kept[r],
                };
                if keep_i {
                    kept.set(fw[i], true);
                }
                keep.push(keep_i);
            }
            let n_keep = keep.iter().filter(|&&x| x).count();
            match n_keep {
                0 => stats.n_unitigs_dropped += 1,
                _ if n_keep == n => stats.n_unitigs_whole += 1,
                _ => stats.n_unitigs_split += 1,
            }
            // Maximal runs of kept k-mers
            let mut i = 0;
            while i < n {
                if !keep[i] {
                    i += 1;
                    continue;
                }
                let start = i;
                while i < n && keep[i] {
                    i += 1;
                }
                let piece = &u[start..i + k - 1];
                out.write_all(b">\n")?;
                out.write_all(piece)?;
                out.write_all(b"\n")?;
                stats.n_sequences_out += 1;
                stats.n_kmers_out += i - start;
                stats.n_chars_out += piece.len();
            }
        }
        chunk.clear();
        chunk_chars = 0;
    }
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    fn rc_of(s: &[u8]) -> Vec<u8> {
        let mut r = s.to_vec();
        reverse_complement_in_place(&mut r);
        r
    }

    // The k-mers of the index, from its unitigs.
    fn kmers_of_seqs(seqs: &[Vec<u8>], k: usize) -> Vec<Vec<u8>> {
        seqs.iter().flat_map(|s| s.windows(k).map(|w| w.to_vec()).collect::<Vec<_>>()).collect()
    }

    // The selection on the unitigs of an index built from `seqs`: the written k-mers are distinct,
    // have no pair, are k-mers of the index, and with their reverse complements cover the index;
    // the counts add up.
    fn check(seqs: &[Vec<u8>], k: usize, rc: bool, name: &str) {
        let (mut sbwt, _, sufgroups) = crate::BitPackedKmerSortingMem::new_from_vecs(seqs, k).add_rev_comp(rc).run_with_sufgroups();
        sbwt.build_select();
        let dbg = crate::dbg::Dbg::new(&sbwt, None, 2);
        let mut unitigs_fasta = Vec::<u8>::new();
        dbg.parallel_export_unitigs(&mut unitigs_fasta, 2);
        let unitigs: Vec<Vec<u8>> = unitigs_fasta.split(|&c| c == b'\n').filter(|l| !l.is_empty() && l[0] != b'>').map(|l| l.to_vec()).collect();
        let index_kmers: BTreeSet<Vec<u8>> = kmers_of_seqs(&unitigs, k).into_iter().collect();
        assert_eq!(index_kmers.len(), sbwt.n_kmers(), "{}", name);

        let mut out = Vec::<u8>::new();
        let stats = select_one_orientation(&sbwt, &sufgroups, crate::VecSeqStream::new(&unitigs), &mut out, 3).unwrap();
        let written: Vec<Vec<u8>> = out.split(|&c| c == b'\n').filter(|l| !l.is_empty() && l[0] != b'>').map(|l| l.to_vec()).collect();
        let kept = kmers_of_seqs(&written, k);
        let kept_set: BTreeSet<Vec<u8>> = kept.iter().cloned().collect();
        assert_eq!(kept.len(), kept_set.len(), "{}: a k-mer written twice", name);
        assert_eq!(stats.n_kmers_out, kept.len(), "{}", name);
        assert_eq!(stats.n_kmers_in, sbwt.n_kmers(), "{}", name);
        assert_eq!(stats.n_sequences_out, written.len(), "{}", name);
        assert_eq!(stats.n_unitigs, unitigs.len(), "{}", name);
        let mut n_unpaired = 0;
        for x in &index_kmers {
            let r = rc_of(x);
            if !index_kmers.contains(&r) {
                n_unpaired += 1;
                assert!(kept_set.contains(x), "{}: an unpaired k-mer was dropped", name);
            } else if r != *x {
                assert!(kept_set.contains(x) != kept_set.contains(&r), "{}: a pair kept twice or not at all", name);
            }
            assert!(kept_set.contains(x) || kept_set.contains(&r), "{}: a k-mer lost", name);
        }
        assert!(kept_set.iter().all(|x| index_kmers.contains(x)), "{}: a k-mer not of the index", name);
        assert_eq!(stats.n_unpaired, n_unpaired, "{}", name);
        if k % 2 == 1 {
            assert_eq!(2 * stats.n_kmers_out, stats.n_kmers_in + stats.n_unpaired, "{}", name);
        }
        if rc && k % 2 == 1 {
            assert_eq!(stats.n_unpaired, 0, "{}", name);
            assert_eq!(2 * stats.n_kmers_out, stats.n_kmers_in, "{}", name);
        }
    }

    #[test]
    fn select_one_orientation_keeps_one_of_each_pair() {
        let seqs: Vec<Vec<u8>> = (0..8_u64).map(|i| crate::util::gen_random_dna_string(80 + 13 * i as usize, 600 + i)).collect();
        // Some sequences also in the other orientation, and a sequence that is its own reverse complement
        let mut mixed = seqs.clone();
        mixed.push(rc_of(&seqs[2]));
        mixed.push(rc_of(&seqs[5][10..60]));
        let half = crate::util::gen_random_dna_string(40, 99);
        mixed.push([half.clone(), rc_of(&half)].concat());
        for k in [5, 6, 21, 31, 32, 33] {
            check(&seqs, k, true, &format!("reverse complements, k = {}", k));
            check(&seqs, k, false, &format!("forward only, k = {}", k));
            check(&mixed, k, false, &format!("some in both orientations, k = {}", k));
        }
    }
}
