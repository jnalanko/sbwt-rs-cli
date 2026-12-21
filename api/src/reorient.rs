//! Orientations of a set of sequences that leave few of them without a predecessor in the de
//! Bruijn graph of order k: the non-switching BFS of the crate `unitig_flipper`, with the same
//! results, in about 70 bytes per sequence at the peak instead of several hundred. The border
//! (k-1)-mers are packed into integers and sorted instead of hashed, the sequences themselves are
//! not kept in memory, and the edges are flat arrays instead of a vector per node.

use std::collections::VecDeque;

use rayon::prelude::*;

use crate::Orientation;

// Marks the last out-neighbour of a node in the target array.
const LAST: u64 = 1 << 63;
const NONE: u64 = u64::MAX;

// 2-bit code of an ASCII base; only ACGT (unitig_flipper compares bytes, so other characters
// would need byte keys).
fn code(c: u8) -> u64 {
    match c {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => panic!("reorientation: character {:?} is not one of ACGT", c as char),
    }
}

// A (k-1)-mer packed into an integer, 2 bits per character: u64 for k - 1 <= 32, u128 for
// k - 1 <= 64.
trait Packed: Copy + Ord + Send + Sync {
    const WIDTH: usize;
    // The first character in the highest bits.
    fn pack(s: &[u8]) -> Self;
    // The reverse complement of a packed string of length l <= WIDTH / 2 (complement: c -> 3 - c).
    fn rc(self, l: usize) -> Self;
}

macro_rules! impl_packed {
    ($t:ty) => {
        impl Packed for $t {
            const WIDTH: usize = <$t>::BITS as usize;
            fn pack(s: &[u8]) -> Self {
                s.iter().fold(0, |x, &c| (x << 2) | code(c) as $t)
            }
            fn rc(self, l: usize) -> Self {
                if l == 0 {
                    return 0;
                }
                let r = (!self).reverse_bits();
                // reverse_bits reversed the bits inside each 2-bit group too; swap them back.
                let m = <$t>::MAX / 3; // 0x5555...
                let r = ((r >> 1) & m) | ((r & m) << 1);
                r >> (Self::WIDTH - 2 * l)
            }
        }
    };
}
impl_packed!(u64);
impl_packed!(u128);

/// The orientation of each sequence of `input` (ACGT only, each at least k - 1 long), the same as
/// [unitig_flipper::optimize_unitig_orientation] gives with its non-switching BFS. Node v < n is
/// sequence v as it is and node v + n its reverse complement; there is an edge from v to w if the
/// last (k-1)-mer of v is the first (k-1)-mer of w. The out-neighbours of a node are visited in
/// increasing order, which is the order of unitig_flipper. The border (k-1)-mers are packed into
/// u64 for k <= 33 and into u128 for k <= 65 (twice the memory of the sort); for larger k it falls
/// back to unitig_flipper itself, which is single-threaded.
pub fn optimize_unitig_orientation<SS: crate::SeqStream>(input: SS, k: usize, n_threads: usize) -> Vec<Orientation> {
    assert!(k >= 2, "k must be at least 2");
    match k - 1 {
        0..=32 => orient::<u64, SS>(input, k, n_threads),
        33..=64 => orient::<u128, SS>(input, k, n_threads),
        _ => unitig_flipper::optimize_unitig_orientation(crate::UnitigFlipperSeqStreamWrapper { inner: input }, k),
    }
}

fn orient<K: Packed, SS: crate::SeqStream>(mut input: SS, k: usize, n_threads: usize) -> Vec<Orientation> {
    let l = k - 1;
    log::info!("Reading the border (k-1)-mers");
    let mut borders = Vec::<(K, K)>::new(); // (first, last) (k-1)-mer of each sequence, packed
    while let Some(seq) = input.stream_next() {
        assert!(seq.len() >= l, "reorientation: a sequence is shorter than k - 1");
        borders.push((K::pack(&seq[..l]), K::pack(&seq[seq.len() - l..])));
    }
    let n = borders.len();
    let (first_out, targets) = crate::util::big_stack_rayon_thread_pool(n_threads).install(|| {
        let start = |v: usize| if v < n { borders[v].0 } else { borders[v - n].1.rc(l) };
        let end = |v: usize| if v < n { borders[v].1 } else { borders[v - n].0.rc(l) };

        log::info!("Sorting the {} nodes by their first (k-1)-mer", 2 * n);
        let mut by_start: Vec<(K, u64)> = (0..2 * n).into_par_iter().map(|v| (start(v), v as u64)).collect();
        by_start.par_sort_unstable();

        // The out-neighbours of v are the nodes w with start(w) = end(v): a range of by_start, which
        // starts at first_out[v] and ends at the target marked LAST.
        log::info!("Building the edges");
        let first_out: Vec<u64> = (0..2 * n).into_par_iter().map(|v| {
            let key = end(v);
            let i = by_start.partition_point(|&(s, _)| s < key);
            if i < by_start.len() && by_start[i].0 == key { i as u64 } else { NONE }
        }).collect();
        drop(borders);
        let targets: Vec<u64> = (0..2 * n).into_par_iter().map(|j| {
            let last = j + 1 == by_start.len() || by_start[j + 1].0 != by_start[j].0;
            by_start[j].1 | if last { LAST } else { 0 }
        }).collect();
        drop(by_start);
        (first_out, targets)
    });

    log::info!("Choosing the orientations");
    let mut orientations = vec![Orientation::Forward; n];
    let mut visited = vec![false; n];
    let mut queue = VecDeque::<usize>::new();
    // BFS from root forward (or backward: forward from its reverse complement), without switching
    // direction; as unitig_flipper's bfs.
    let mut bfs = |root: usize, forward: bool, orientations: &mut [Orientation], visited: &mut [bool]| {
        queue.clear();
        queue.push_back(if forward { root } else { (root + n) % (2 * n) });
        while let Some(v) = queue.pop_front() {
            if visited[v % n] {
                continue;
            }
            visited[v % n] = true;
            orientations[v % n] = if forward == (v < n) { Orientation::Forward } else { Orientation::Reverse };
            let mut j = first_out[v];
            if j == NONE {
                continue;
            }
            loop {
                let t = targets[j as usize];
                queue.push_back((t & !LAST) as usize);
                if t & LAST != 0 {
                    break;
                }
                j += 1;
            }
        }
    };
    for v in 0..n {
        if !visited[v] {
            bfs(v, true, &mut orientations, &mut visited); // Visits v
            visited[v] = false;
            bfs(v, false, &mut orientations, &mut visited); // Visits v again
        }
    }
    orientations
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand::rngs::StdRng;

    fn old(seqs: &[Vec<u8>], k: usize) -> Vec<Orientation> {
        unitig_flipper::optimize_unitig_orientation(crate::UnitigFlipperSeqStreamWrapper { inner: crate::VecSeqStream::new(seqs) }, k)
    }

    fn new(seqs: &[Vec<u8>], k: usize) -> Vec<Orientation> {
        optimize_unitig_orientation(crate::VecSeqStream::new(seqs), k, 3)
    }

    #[test]
    fn rc_packed_matches_reverse_complement() {
        let mut rng = StdRng::seed_from_u64(1);
        for l in 0..=64 {
            for _ in 0..20 {
                let s: Vec<u8> = (0..l).map(|_| b"ACGT"[rng.gen_range(0, 4)]).collect();
                let mut r = s.clone();
                crate::reverse_complement_in_place(&mut r);
                if l <= 32 {
                    assert_eq!(u64::pack(&s).rc(l), u64::pack(&r), "{}", String::from_utf8_lossy(&s));
                }
                assert_eq!(u128::pack(&s).rc(l), u128::pack(&r), "{}", String::from_utf8_lossy(&s));
            }
        }
    }

    #[test]
    fn straight_line() {
        let seqs: Vec<Vec<u8>> = [b"TCG", b"ATC", b"ATG", b"ACC", b"CCG"].iter().map(|s| s.to_vec()).collect();
        assert_eq!(new(&seqs, 3), old(&seqs, 3));
    }

    // Pieces of a few random genomes, in random orientations, overlapping by k - 1 or not, with
    // random substitutions: many shared and branching borders, including palindromic ones for
    // small even k - 1.
    #[test]
    fn same_as_unitig_flipper() {
        let mut rng = StdRng::seed_from_u64(42);
        for &k in &[2, 3, 4, 5, 7, 12, 31, 33, 34, 35, 63, 65] {
            for round in 0..20 {
                let genome: Vec<u8> = (0..300 + 50 * round).map(|_| b"ACGT"[rng.gen_range(0, 4)]).collect();
                let mut seqs = Vec::<Vec<u8>>::new();
                let mut i = 0;
                while i + k <= genome.len() {
                    let len = rng.gen_range(k - 1, k + 20).min(genome.len() - i);
                    let mut s = genome[i..i + len].to_vec();
                    if rng.gen_bool(0.1) {
                        let p = rng.gen_range(0, s.len());
                        s[p] = b"ACGT"[rng.gen_range(0, 4)];
                    }
                    if rng.gen_bool(0.5) {
                        crate::reverse_complement_in_place(&mut s);
                    }
                    seqs.push(s);
                    i += (len + 1).saturating_sub(k).max(1) + if rng.gen_bool(0.2) { 3 } else { 0 };
                }
                assert_eq!(new(&seqs, k), old(&seqs, k), "k = {}, round {}", k, round);
            }
        }
        assert!(new(&[], 31).is_empty());
    }
}
