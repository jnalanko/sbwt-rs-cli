//! The dummy nodes that the result of an intersection, a difference or a filter needs for its
//! sources: the nodes of the result that lost all their in-neighbors. Such a source `s` needs the
//! dummy chain `$^{k-1} s[0]`, `$^{k-2} s[0..2]`, ..., `$ s[0..k-1]` from the root. A source can
//! be a dummy node `$^j β` itself, which needs the shorter dummy nodes of the chain of β.
//!
//! A dummy node `$^i α` (α a prefix of length k-i of a source) comes in colex order right before
//! the first node that ends with α: from the last character on, they are equal on α, and then `$`
//! is smaller than any character. The nodes that end with α are a colex range that `search(α)`
//! finds, and α ends a node of index1, which has the source with its in-neighbors (k-mers or its
//! own dummy nodes). So the position of each dummy node in a merge plan of the inputs comes from
//! searching the prefixes of the sources, and the dummy nodes that already exist (in index1 or
//! index2) are found by following the edges of the source from the root, as far as they exist.

use rayon::iter::{IntoParallelRefIterator, ParallelIterator};
use rayon::slice::ParallelSliceMut;

use crate::sbwt::SbwtIndex;
use crate::subsetseq::SubsetSeq;
use crate::util::ACGT_TO_0123;

type BitVec = bitvec::vec::BitVec<u64, bitvec::order::Lsb0>;

/// A dummy node that the sources need, packed into 64 bits because there can be billions of them.
/// From the highest bit: whether the node exists (1 bit), its position (48 bits), its number of
/// dollars, subtracted from the maximum (11 bits), and its edges (4 bits).
///
/// A new node (one that does not exist) is inserted before the node at position `pos` of the merge
/// plan; an existing node is at position `pos`, and its number of dollars is not stored. Bit c of
/// the edges is set if the node has an out-edge with character c that a source needs: to the next
/// node of the dummy chain of the source, or to the source itself.
///
/// The order of the integers puts the new nodes first, sorted by position, and for equal positions
/// by decreasing number of dollars (their colex order before the same node), and then the existing
/// nodes, sorted by position.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct NeededDummy(u64);

impl NeededDummy {
    // The widths of the fields, from the lowest bits up. With the bit of EXISTS they fill the 64 bits.
    const EDGE_BITS: u32 = 4; // One per character
    const DOLLAR_BITS: u32 = 11;
    const POS_BITS: u32 = 48;
    /// The largest number of dollars that fits, and so the largest k that the repair supports.
    const MAX_DOLLARS: usize = (1 << Self::DOLLAR_BITS) - 1;
    /// The highest bit, set for the existing nodes, so that they sort after all new nodes.
    const EXISTS: u64 = 1 << 63;

    /// A new node with `n_dollars` dollars, to insert before the node at position `pos`.
    pub(crate) fn new_node(pos: usize, n_dollars: usize, edges: u8) -> Self {
        // A value that is too large would change the fields above it. Only checked in debug builds,
        // because this runs for every node: needed_dummies checks k and the number of positions once.
        debug_assert!(pos < 1 << Self::POS_BITS && n_dollars <= Self::MAX_DOLLARS && edges < 1 << Self::EDGE_BITS);
        // The dollars are subtracted from the maximum, so that more dollars give a smaller integer
        Self((pos as u64) << (Self::DOLLAR_BITS + Self::EDGE_BITS) | ((Self::MAX_DOLLARS - n_dollars) as u64) << Self::EDGE_BITS | edges as u64)
    }

    /// The existing node at position `pos`.
    pub(crate) fn existing_node(pos: usize, edges: u8) -> Self {
        // With the maximum number of dollars, the bits of the dollars are zeros for every existing
        // node, so two entries for the same node differ only in their edges
        Self(Self::new_node(pos, Self::MAX_DOLLARS, edges).0 | Self::EXISTS)
    }

    fn exists(self) -> bool {
        self.0 & Self::EXISTS != 0
    }

    /// The position of an existing node, or of the node that a new node is inserted before.
    pub(crate) fn pos(self) -> usize {
        ((self.0 & !Self::EXISTS) >> (Self::DOLLAR_BITS + Self::EDGE_BITS)) as usize
    }

    /// The number of dollars of a new node.
    pub(crate) fn n_dollars(self) -> usize {
        debug_assert!(!self.exists());
        // The remainder removes the bits of the position, above those of the dollars
        Self::MAX_DOLLARS - (self.0 >> Self::EDGE_BITS) as usize % (1 << Self::DOLLAR_BITS)
    }

    /// One bit per character, set for the out-edges that the sources need.
    pub(crate) fn edges(self) -> u8 {
        (self.0 % (1 << Self::EDGE_BITS)) as u8
    }

    /// Whether the two are the same node, possibly with different edges.
    fn is_same_node(self, other: Self) -> bool {
        self.0 >> Self::EDGE_BITS == other.0 >> Self::EDGE_BITS
    }
}

/// The dummy nodes that the dummy chains of the sources consist of (see [needed_dummies]).
pub(crate) struct NeededDummies {
    nodes: Vec<NeededDummy>, // Sorted, each node once: first the new nodes, then the existing ones
    n_new: usize,
}

impl NeededDummies {
    /// From nodes in any order, of which some can be there several times with different edges.
    /// Works in place, in the current rayon thread pool.
    pub(crate) fn from_nodes(mut nodes: Vec<NeededDummy>) -> Self {
        nodes.par_sort_unstable();
        // Keep each node once, with the edges of all its entries, which are next to each other after
        // the sort. The first n_distinct entries are the nodes kept so far.
        let mut n_distinct = 0;
        for i in 0..nodes.len() {
            let node = nodes[i];
            if n_distinct > 0 && nodes[n_distinct - 1].is_same_node(node) {
                nodes[n_distinct - 1].0 |= node.0; // Only the bits of the edges differ
            } else {
                nodes[n_distinct] = node;
                n_distinct += 1;
            }
        }
        nodes.truncate(n_distinct);
        nodes.shrink_to_fit();
        // The new nodes come first in the order
        let n_new = nodes.partition_point(|d| !d.exists());
        Self { nodes, n_new }
    }

    /// The new nodes, sorted by position, and for equal positions by decreasing number of dollars
    /// (their colex order before the same node), each node once
    pub(crate) fn new_nodes(&self) -> &[NeededDummy] {
        &self.nodes[..self.n_new]
    }

    /// The needed nodes that exist, the root included, sorted by position, each node once
    pub(crate) fn existing_nodes(&self) -> &[NeededDummy] {
        &self.nodes[self.n_new..]
    }

    /// The memory of the list of nodes, for the log.
    pub(crate) fn size_in_bytes(&self) -> usize {
        self.nodes.capacity() * std::mem::size_of::<NeededDummy>()
    }
}

/// The characters of a source without its dollars, 2 bits per character from the highest bit of the
/// first word on, then a set bit that marks the end, and zeros. `W` holds the words: an array, or a
/// boxed slice for large k.
///
/// The end mark is there because a source that is a dummy node has fewer than k characters, and A
/// is 00, the same as the zeros after the end. For example, CA is 01 00 1 and then zeros.
struct PackedSource<W>(W);

impl<W: AsRef<[u64]>> PackedSource<W> {
    /// Packs `chars`, given as 0, 1, 2, 3 for A, C, G, T. `words` is a buffer with the number of words
    /// of a source, which `to_words` copies into a `W`.
    fn pack(chars: impl Iterator<Item = u8>, words: &mut [u64], to_words: impl Fn(&[u64]) -> W) -> Self {
        words.fill(0);
        let mut len = 0;
        for c in chars {
            // 32 characters per word, the first one in the two highest bits
            words[len / 32] |= (c as u64) << (62 - 2 * (len % 32));
            len += 1;
        }
        // The end mark, in the higher bit of the two where the next character would be
        words[len / 32] |= 1 << (63 - 2 * (len % 32));
        Self(to_words(words))
    }

    /// The number of characters, without the dollars.
    fn len(&self) -> usize {
        let words = self.0.as_ref();
        // The end mark is the last set bit. The bits before it are the characters, 2 bits each.
        let last = words.iter().rposition(|&w| w != 0).unwrap(); // Some because of the end mark
        32 * last + (63 - words[last].trailing_zeros() as usize) / 2
    }

    /// The i-th character, as 0, 1, 2, 3 for A, C, G, T.
    fn char(&self, i: usize) -> usize {
        (self.0.as_ref()[i / 32] >> (62 - 2 * (i % 32))) as usize & 3
    }
}

/// The dummy nodes that the dummy chains of the nodes `source_colexes` of index1 consist of, with
/// the edges of all sources through them, in the merge plan whose positions of index1 are `s1` and
/// of index2 are `s2`. Without index2, `s1` is all positions. The root is always needed: the
/// difference gets it only as a needed node. Index1 needs select support. Runs in the current rayon
/// thread pool.
///
/// The existing nodes are listed, not marked in bit vectors over the merge plan: a source needs at
/// most k of them, and there are few sources (a few thousand in a filter of 300 million k-mers),
/// while bit vectors would take 5 bits per position of the merge plan (one for the node, and one
/// per character for its edges), whatever the data.
pub(crate) fn needed_dummies<SS: SubsetSeq + Sync>(index1: &SbwtIndex<SS>, index2: Option<&SbwtIndex<SS>>, s1: &BitVec, s2: Option<&BitVec>, source_colexes: Vec<usize>, log_prefix: &str) -> NeededDummies {
    // The words of a source as an array of N words
    fn array<const N: usize>(words: &[u64]) -> [u64; N] { words.try_into().unwrap() }

    let n_words = index1.k() / 32 + 1; // 2k bits and the end mark
    // An array is stored in the list of sources itself, 8 bytes per source for k up to 31. Its length
    // has to be known at compile time, so there is one case per length, and for larger k the words of
    // each source are allocated separately.
    match n_words {
        1 => needed_dummies_packed(index1, index2, s1, s2, source_colexes, n_words, array::<1>, log_prefix),
        2 => needed_dummies_packed(index1, index2, s1, s2, source_colexes, n_words, array::<2>, log_prefix),
        3 => needed_dummies_packed(index1, index2, s1, s2, source_colexes, n_words, array::<3>, log_prefix),
        4 => needed_dummies_packed(index1, index2, s1, s2, source_colexes, n_words, array::<4>, log_prefix),
        _ => needed_dummies_packed(index1, index2, s1, s2, source_colexes, n_words, |words: &[u64]| Box::<[u64]>::from(words), log_prefix),
    }
}

/// Reads the source at `colex` in index1 via an inverse-LF walk, which ends at the root: after k
/// characters, or before the dollars of a source that is a dummy node. `reversed` is a buffer.
fn read_source<SS: SubsetSeq, W: AsRef<[u64]>>(index1: &SbwtIndex<SS>, colex: usize, reversed: &mut Vec<u8>, words: &mut [u64], to_words: impl Fn(&[u64]) -> W) -> PackedSource<W> {
    reversed.clear();
    let mut pos = colex;
    while reversed.len() < index1.k() {
        let Some(c) = index1.inlabel(pos) else { break };
        reversed.push(ACGT_TO_0123[c as usize]);
        pos = index1.inverse_lf_step(pos).unwrap(); // Some because the node has an in-label
    }
    assert!(!reversed.is_empty(), "the root is not a source");
    PackedSource::pack(reversed.iter().rev().copied(), words, to_words)
}

#[allow(clippy::too_many_arguments)]
fn needed_dummies_packed<SS: SubsetSeq + Sync, W: AsRef<[u64]> + Send + Sync>(
    index1: &SbwtIndex<SS>,
    index2: Option<&SbwtIndex<SS>>,
    s1: &BitVec,
    s2: Option<&BitVec>,
    source_colexes: Vec<usize>,
    n_words: usize,
    to_words: impl Fn(&[u64]) -> W + Sync,
    log_prefix: &str,
) -> NeededDummies {
    let k = index1.k();
    assert!(k <= NeededDummy::MAX_DOLLARS, "the repair of dummy chains supports k up to {}", NeededDummy::MAX_DOLLARS);
    assert!(s1.len() < 1 << NeededDummy::POS_BITS, "too many nodes for the repair of dummy chains");

    log::info!("{} Dummy repair: reconstructing {} source k-mer(s) via inverse-LF (parallel)", log_prefix, source_colexes.len());
    let sources: Vec<PackedSource<W>> = source_colexes.par_iter()
        .map_init(|| (Vec::with_capacity(k), vec![0; n_words]), |(reversed, words), &colex| read_source(index1, colex, reversed, words, &to_words))
        .collect();
    drop(source_colexes);

    log::info!("{} Dummy repair: finding the dummy chains of the sources in the merge plan", log_prefix);
    let select1 = Select::new(s1);
    let select2 = s2.map(Select::new);

    let mut nodes: Vec<NeededDummy> = sources.par_iter().flat_map_iter(|source| {
        let chars: Vec<usize> = (0..source.len()).map(|i| source.char(i)).collect();
        let mut chain = Vec::<NeededDummy>::new();
        // The root, with the edge to the first dummy node of the chain
        chain.push(NeededDummy::existing_node(0, 1 << chars[0]));
        let mut range1 = 0..index1.n_sets();
        let mut range2 = index2.map(|index2| 0..index2.n_sets());
        // The existing dummy nodes of the chain in each input, followed from the root
        let mut node1 = Some(0);
        let mut node2 = index2.map(|_| 0);
        for m in 1..chars.len() {
            // The dummy node with α = the first m characters, and k - m dollars
            let c = chars[m - 1];
            range1 = index1.lf_step(range1.start, c)..index1.lf_step(range1.end, c);
            // A source is a node of index1 (the result has only nodes of index1), and every node of
            // an SBWT but the root has an in-neighbor in it, so index1 has the whole chain of
            // in-neighbors of the source: nodes that end with each of its prefixes
            assert!(!range1.is_empty(), "a prefix of a source does not end a node of index1");
            if let (Some(index2), Some(range)) = (index2, range2.as_mut()) {
                *range = index2.lf_step(range.start, c)..index2.lf_step(range.end, c);
            }
            node1 = node1.filter(|&v| index1.sbwt.set_contains(v, c as u8)).map(|v| index1.lf_step(v, c));
            node2 = match (index2, node2) {
                (Some(index2), Some(v)) => index2.sbwt.set_contains(v, c as u8).then(|| index2.lf_step(v, c)),
                _ => None,
            };
            match (node1, node2) {
                (Some(v), _) => chain.push(NeededDummy::existing_node(select1.select(v), 1 << chars[m])),
                (None, Some(v)) => chain.push(NeededDummy::existing_node(select2.as_ref().unwrap().select(v), 1 << chars[m])),
                (None, None) => {
                    // Before the first node that ends with α, in index1 or in index2
                    let pos1 = select1.select(range1.start);
                    let pos2 = range2.as_ref().filter(|r| !r.is_empty()).map(|r| select2.as_ref().unwrap().select(r.start));
                    chain.push(NeededDummy::new_node(pos2.map_or(pos1, |pos2| pos1.min(pos2)), k - m, 1 << chars[m]));
                },
            }
        }
        chain
    }).collect();

    drop(sources);
    nodes.push(NeededDummy::existing_node(0, 0)); // The root is always needed
    NeededDummies::from_nodes(nodes)
}

/// Select on a bit vector: the position of the j-th set bit, from the word of every 1024-th set bit.
/// The select of simple-sds would need a copy of the bit vector (its conversion consumes it), and an
/// index; this keeps only the samples.
struct Select<'a> {
    bits: &'a BitVec,
    samples: Vec<(usize, usize)>, // For every 1024-th set bit: its word, and the number of set bits before that word
}

impl<'a> Select<'a> {
    const SAMPLE: usize = 1024;

    fn new(bits: &'a BitVec) -> Self {
        let mut samples = Vec::new();
        let mut ones_before = 0;
        for (w, &word) in bits.as_raw_slice().iter().enumerate() {
            let ones = Self::word(bits, w, word).count_ones() as usize;
            // The sampled set bits in this word
            while samples.len() * Self::SAMPLE < ones_before + ones {
                samples.push((w, ones_before));
            }
            ones_before += ones;
        }
        Self { bits, samples }
    }

    /// The word, without the bits after the end of the bit vector
    fn word(bits: &BitVec, w: usize, word: u64) -> u64 {
        let end = bits.len() - w * 64;
        if end >= 64 { word } else { word & ((1 << end) - 1) }
    }

    fn select(&self, j: usize) -> usize {
        let (mut w, mut ones_before) = self.samples[j / Self::SAMPLE];
        let words = self.bits.as_raw_slice();
        loop {
            let mut word = Self::word(self.bits, w, words[w]);
            let ones = word.count_ones() as usize;
            if ones_before + ones > j {
                for _ in 0..j - ones_before {
                    word &= word - 1; // Clear the lowest set bit
                }
                return w * 64 + word.trailing_zeros() as usize;
            }
            ones_before += ones;
            w += 1;
        }
    }
}
