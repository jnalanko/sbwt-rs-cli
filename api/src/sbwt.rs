//! The [SbwtIndex] data structure. Construct with [BitPackedKmerSortingMem](crate::BitPackedKmerSortingMem)
//! or [BitPackedKmerSortingDisk](crate::BitPackedKmerSortingDisk).

use std::io::Read;
use std::io::Write;
use byteorder::ReadBytesExt;

use byteorder::LittleEndian;
use num::traits::ToBytes;
use rayon::iter::IndexedParallelIterator;
use rayon::iter::IntoParallelIterator;
use rayon::iter::ParallelIterator;
use rayon::slice::ParallelSliceMut;
use bitvec::prelude::*;

use crate::compact_int_vector::CompactIntVector;
use crate::compact_int_vector::CompactIntVectorMutSlice;
use crate::sdsl_compatibility::load_known_width_sdsl_int_vector;
use crate::sdsl_compatibility::load_sdsl_bit_vector;
use crate::subsetseq::*;
use crate::util;
use crate::util::ACGT_TO_0123;
use crate::util::DNA_ALPHABET;
use crate::kmer_lookup_index::{KmerLookupIndex, Sufgroups};

pub const CARGO_API_VERSION: &str = env!("CARGO_PKG_VERSION");

/// The SBWT index data structure. Construct with [BitPackedKmerSortingMem](crate::BitPackedKmerSortingMem) or [BitPackedKmerSortingDisk](crate::BitPackedKmerSortingDisk). For the [SubsetSeq] trait implementation,  we recommend using the bit matrix implementation [SubsetMatrix].
///
/// # SBWT index 
/// 
/// The SBWT index is a compressed index for searching for k-mers in a set of k-mers. It can be seen a version of the
/// FM-index on sets of k-mers. Here we give a brief overview of the data structure and key concepts that are
/// helpful for understanding the API. For further details, see the [paper](https://doi.org/10.1137/1.9781611977714.20).
/// 
/// ## SBWT graph
/// 
/// To understand the SBWT index, it's helpful to first understand the SBWT graph.
/// The node-centric de Bruijn graph of a set of k-mers R (also called *a k-spectrum*) is a directed graph where the nodes are the k-mers in R,
/// and there is an edge from x to y if x[1..k) = y[0..k-1). The label of the edge is the last character of y.
/// The **SBWT graph** is a modified version of the node-centric de Bruijn graph. There are two modifications:
/// 1. We add a set R' of "dummy nodes". First, the **source set** R' ⊆ R is the subset of k-mers in R that 
///    do not have an incoming edge in the de Bruijn graph, that is x ∈ R' iff x[0..k-1) is not the suffix of 
///    any k-mer in R. The set of dummy nodes is the set of all proper prefixes of the k-mers in R'. We pad the 
///    dummy nodes with dollar symbols from the left so that all dummy nodes have length k. The set R ∪ R' is called 
///    the **padded k-spectrum**. We add all de Bruijn graph edges between overlaps of the padded k-spectrum, that is,
///    for every x ∈ R ∪ R' and y ∈ R ∪ R' such that x[1..k) = y[0..k-1), we add an edge from x to y in the SBWT graph.
///    As a special case, the empty string $^k is always included in R', and the incoming self-loop edge labeled with $ is not included.
/// 2. For every node in R ∪ R' that has more than one incoming edge, we delete all incoming edges except the 
///    one that comes from the colexicographically smallest k-mer. A k-mer x is colexicographically smaller than k-mer y iff the reverse of x is lexicographically smaller than the reverse of y.
/// 
/// 
/// For example, below is the SBWT graph of all 4-mers of strings ["TGTTTG", "TTGCTAT", "ACGTAGTATAT", "TGTAAA"].
/// The source node set is shown in blue, the dummy node set R' in orange, and the de Bruijn graph edges that 
/// have been removed are shown in red.
/// 
/// ![SBWT graph][sbwt_graph] 
/// 
/// ## SBWT definition
/// 
/// The SBWT is a sequence of subsets of {A,C,G,T} such that the i-th subset contains the edge labels of outgoing
/// edges from the i-th k-mer in the SBWT graph in colexicographic order of the k-mers. 
/// If we take the example from above and stack the nodes in colexicographic order, we get: 
///
/// ![SBWT graph][sbwt_sequence] 
/// 
/// The SBWT subset sequence in this example is the sequence of outgoing edge label sets read from top to bottom:
/// {A,T}, {C}, {}, {A}, {T}, {T}, {A,G,T}, {}, {}, {G}, {T}, {T}, {T}, {T}, {C}, {G}, {A}, {}, {}, {A}, {A}, {A}, {A,T}, {T}, {G}.
/// The key property that makes the SBWT index work is that the i-th outgoing edge with a given label on the right column
/// in the picture is the same edge as the i-th incoming edge with the same label on the left column.
/// Thanks to this property, once the subset sequnce has been constructed, the k-mers
/// and the graph can be discarded, with no loss of information. That is, the k-mers and the graph can be reconstructed from the
/// subset sequence alone.
/// 
/// Given the subset sequence, there is also an algorithm to search for a k-mer in O(k) time. The algorithm is essentially the same
/// as the search algorithm on the FM-index. Given a k-mer P[0..k], at iteration i, we have the range of rows in the picture whose
/// k-mers have P[0..i) as a suffix. When i = 0, we have the empty suffix P[0..0), which is a suffix of all k-mers.
/// To update the range for the next iteration, we follow the edges labeled with the next character of the pattern, using the key property
/// mentioned above, as shown in the figure below for query k-mer TATA. This update step can be implemented efficiently by preprocessing the SBWT set sequence for
/// *subset rank queries*. See [this paper](https://doi.org/10.1137/1.9781611977714.20) for more on how to implement these rank queries. We provide
/// an implementation based on a bit matrix at [SubsetMatrix]. Any struct implementing the [SubsetSeq] trait can be used to query the SBWT.
///  
/// ![SBWT graph][sbwt_search] 
/// 
/// 
#[embed_doc_image::embed_doc_image("sbwt_graph", "doc_images/sbwt_graph.svg")] 
#[embed_doc_image::embed_doc_image("sbwt_sequence", "doc_images/sbwt_figure.drawio.svg")] 
#[embed_doc_image::embed_doc_image("sbwt_search", "doc_images/sbwt_figure_with_search.drawio.png")] // This is as .png because there is a bug in vertical centering in the svg export of drawio.

#[derive(Clone, Eq, PartialEq, Debug)]
#[allow(non_snake_case)] // C-array is an established convention in BWT indexes
pub struct SbwtIndex<SS: SubsetSeq> {
    pub(crate) sbwt: SS, // pub(crate) for testing from submodules
    n_kmers: usize,
    k: usize,
    C: Vec<usize>, // Cumulative character counts (includes one ghost dollar)
    prefix_lookup_table: PrefixLookupTable,
    // Whether the reverse complements of the k-mers are in the index (see [SbwtIndex::rev_comp_property]).
    rev_comp: RevCompProperty,
}


/// Loads an index that was previously serialized either with the C++ API <https://github.com/algbio/SBWT>,
/// or the associated CLI. Supports only version v0.1.
#[allow(non_snake_case)] // For C-array
pub fn load_from_cpp_plain_matrix_format<R: std::io::Read>(input: &mut R) -> std::io::Result<SbwtIndex<SubsetMatrix>> {

    // The file format with the CLI is:
    // [type id len] [type id] [version string id] [version string] [data]

    // For example:
    // 00000000  0c 00 00 00 00 00 00 00  70 6c 61 69 6e 2d 6d 61  |........plain-ma|
    // 00000010  74 72 69 78 04 00 00 00  00 00 00 00 76 30 2e 31  |trix........v0.1|
    // 00000020  b6 09 2c 0f 00 00 00 00  ff ff ff 8b 48 44 2a 95  |..,.........HD*.|
    
    // We only support type-id "plain-matrix" and version v0.1.

    // The file format of the raw API is:
    // [version string id] [version string] [data]

    // We can tell which format we have by checking what the first encoded string is:
    // - If it's the version string, we check it and proceed to load the sbwt.
    // - If it's plain-matrix, we ignore it, then read the next string, and check that it's the correct version.
    // - If it's a string other than plain-matrix or a version string, we throw an error

    let SUPPORTED_CPP_SBWT_VARIANT = b"plain-matrix"; // If you change this, remember to update all the comments above.
    let SUPPORTED_CPP_FILE_FORMAT = b"v0.1"; // If you change this, remember to update all the comments above, including the doc comment.

    let mut string_length = input.read_u64::<LittleEndian>().unwrap();
    if string_length > 100 { // The first string is never this long
        return Err(std::io::ErrorKind::InvalidData.into());
    }
    let mut string_buf = vec![0u8; string_length as usize];
    input.read_exact(&mut string_buf).unwrap();

    if string_buf == SUPPORTED_CPP_SBWT_VARIANT { 
        // Ok. Ignore and read the next string.

        string_length = input.read_u64::<LittleEndian>().unwrap();
        if string_length > 100 { // The second string is never this long
            return Err(std::io::ErrorKind::InvalidData.into());
        }
        string_buf = vec![0u8; string_length as usize];
        input.read_exact(&mut string_buf).unwrap();
    }

    if string_buf == SUPPORTED_CPP_FILE_FORMAT { 
        // Ok. Proceed to deserialize. 

        log::info!("Reading bit vectors");
        let A_bits = load_sdsl_bit_vector(input)?;
        let C_bits = load_sdsl_bit_vector(input)?;
        let G_bits = load_sdsl_bit_vector(input)?;
        let T_bits = load_sdsl_bit_vector(input)?;

        let _A_rank_support = load_known_width_sdsl_int_vector(input, 64)?; // Ignore: we build our own
        let _C_rank_support = load_known_width_sdsl_int_vector(input, 64)?; // Ignore: we build our own
        let _G_rank_support = load_known_width_sdsl_int_vector(input, 64)?; // Ignore: we build our own
        let _T_rank_support = load_known_width_sdsl_int_vector(input, 64)?; // Ignore: we build our own 

        let _suffix_group_starts = load_sdsl_bit_vector(input); // Ignore: we don't use this

        log::info!("Reading the C-array");
        let C_array_byte_length = input.read_u64::<LittleEndian>()? as usize;
        assert!(C_array_byte_length % 8 == 0);
        let C_array_len = C_array_byte_length / 8;
        let mut C_array = Vec::<usize>::with_capacity(C_array_len);
        for _ in 0..C_array_len {
            C_array.push(input.read_u64::<LittleEndian>()? as usize);
        }

        log::info!("Reading the precalc table");
        let precalc_array_byte_length = input.read_u64::<LittleEndian>()?;
        assert!(precalc_array_byte_length % 16 == 0);
        let mut precalc_array_bytes = vec![0u8; precalc_array_byte_length as usize];
        input.read_exact(precalc_array_bytes.as_mut_slice())?;

        log::info!("Reading constants");
        let precalc_k = input.read_u64::<LittleEndian>()? as usize;
        let n_nodes = input.read_u64::<LittleEndian>()? as usize;
        let n_kmers = input.read_u64::<LittleEndian>()? as usize;
        let k = input.read_u64::<LittleEndian>()? as usize;

        log::info!("Permuting the precalc table");
        // For some stupid reason the lookup table in the Rust code stores the ranges in the
        // lexicographic order of the prefixes, not colexicographic like in the C++ code, which
        // also would make more sense since then the intervals are non-decreasing. We could change
        // to colex order in the Rust code, but that would break index compatibility. So we permute
        // the lookup table here to the lexicographic order.
        let n_ranges = (precalc_array_byte_length/16) as usize;
        let mut ranges = vec![0..0; n_ranges];
        let mut buf = [0_u8; 8];
        for i in 0..n_ranges {

            buf.copy_from_slice(&precalc_array_bytes[(2*i)*8..(2*i+1)*8]);
            let left = i64::from_le_bytes(buf);
            buf.copy_from_slice(&precalc_array_bytes[(2*i+1)*8..(2*i+2)*8]);
            let right = i64::from_le_bytes(buf);

            let mut lut_idx = 0; // Index in the new lookup table
            for j in 0..precalc_k {
                lut_idx = (lut_idx << 2) | ((i >> (2*j)) & 0x3); // Trust me
            }

            ranges[lut_idx] = if left == -1 {
                0..0
            } else {
                left as usize .. (right+1) as usize // +1 to make the end exclusive
            }
        }
        if precalc_k == 0 {
            ranges.push(0..n_nodes); // Special case: range of the empty string
        }
        drop(precalc_array_bytes); // Free some memory

        log::info!("Building rank structures");
        let mut subset_rank = SubsetMatrix::new_from_bit_vectors(vec![A_bits, C_bits, G_bits, T_bits]);
        subset_rank.build_rank();

        let prefix_lut = PrefixLookupTable{ranges, prefix_length: precalc_k};

        Ok(SbwtIndex::from_parts(subset_rank, n_kmers, k, C_array, prefix_lut))

    } else {
        Err(std::io::ErrorKind::InvalidData.into())
    }

}


// When non-compatible changes to the serialization format occur, update the version number here to the current version 
const SERIALIZATION_MAGIC_STRING: &[u8] = b"sbwtfile-v0.3.0"; 

impl<SS: SubsetSeq> SbwtIndex<SS> {

    /// Number of k-mers in the index, not counting dummy k-mers.
    pub fn n_kmers(&self) -> usize {
        self.n_kmers
    }

    /// Number of sets in the SBWT.
    pub fn n_sets(&self) -> usize {
        self.sbwt.len()
    }

    /// Length of the k-mers in the index.
    pub fn k(&self) -> usize {
        self.k
    }

    /// Maps A,C,G,T to 0,1,2,3.
    /// Panics if c is not a DNA character.
    pub fn char_idx(&self, c: u8) -> usize {
        let idx = ACGT_TO_0123[c as usize] as usize;
        if idx > DNA_ALPHABET.len() {
            panic!("Invalid character: {}", char::from(c));
        }
        idx
    }

    /// Returns the alphabet ACGT of the index in ascii.
    #[allow(unused)]
    pub fn alphabet(&self) -> &[u8] {
        &DNA_ALPHABET
    }

    pub fn interval_of_empty_string(&self) -> std::ops::Range<usize> {
        0..self.n_sets()
    }

    /// Returns the C-array of the index.
    /// The array is such that C\[i\] is 1 plus the number of sets in the SBWT that
    /// contain a character that is smaller than the i-th character in the alphabet.
    #[allow(non_snake_case)]
    #[allow(unused)]
    fn C(&self) -> &[usize] {
        self.C.as_slice()
    }

    /// Writes the index to the writer and retuns the number of bytes written.
    /// The array can later be loaded with [SbwtIndex::load].
    pub fn serialize<W: std::io::Write>(&self, out: &mut W) -> std::io::Result<usize> {
        let mut n_written = 0_usize;

        let magic_string_length = [SERIALIZATION_MAGIC_STRING.len() as u8];
        n_written += util::write_bytes(out, &magic_string_length)?;
        n_written += util::write_bytes(out, SERIALIZATION_MAGIC_STRING)?;

        n_written += self.sbwt.serialize(out)?;

        // We're not using serde because we want full control over the bytes
        // in order to guarantee compatibility across languages

        n_written += util::write_bytes(out, &self.n_kmers.to_le_bytes())?;
        n_written += util::write_bytes(out, &self.k.to_le_bytes())?;
        n_written += util::write_bytes(out, &self.C.len().to_le_bytes())?; // TODO: check at build time that usize = u64, crash otherwise
        n_written += util::write_bytes(
            out,
            &self
                .C
                .iter()
                .flat_map(|x| x.to_le_bytes())
                .collect::<Vec<u8>>(),
        )?;

        n_written += self.prefix_lookup_table.serialize(out)?; 

        Ok(n_written)
    }

    /// Loads an index that was previously serialized with [SbwtIndex::serialize].
    pub fn load<R: std::io::Read>(input: &mut R) -> std::io::Result<Self> {
        Self::load_with(input, |input| SS::load(input))
    }

    // SbwtIndex::load, with the subset sequence loaded by `load_subset_seq` (e.g. one of another
    // type in the file, converted while loading).
    #[allow(non_snake_case)] // For C-array
    pub(crate) fn load_with<R: std::io::Read>(input: &mut R, load_subset_seq: impl FnOnce(&mut R) -> std::io::Result<SS>) -> std::io::Result<Self> {

        let magic_string_length = input.read_u8().unwrap();
        let mut magic_string_buf = vec![0u8; magic_string_length as usize];
        input.read_exact(&mut magic_string_buf).unwrap();
        if magic_string_buf != SERIALIZATION_MAGIC_STRING {
            panic!("Error loading SBWT: incorrect version string: expected \"{}\", found \"{}\"", String::from_utf8(SERIALIZATION_MAGIC_STRING.to_vec()).unwrap(), String::from_utf8_lossy(&magic_string_buf));
        }

        let subset_rank = load_subset_seq(input)?;

        let n_kmers = byteorder::ReadBytesExt::read_u64::<LittleEndian>(input).unwrap() as usize;
        let k = byteorder::ReadBytesExt::read_u64::<LittleEndian>(input).unwrap() as usize;
        let C_len = byteorder::ReadBytesExt::read_u64::<LittleEndian>(input).unwrap() as usize;

        let mut C_bytes = vec![0_u8; C_len * 8];
        input.read_exact(&mut C_bytes)?;

        let C = C_bytes
            .chunks_exact(8)
            .map(|chunk| {
                let mut arr = [0_u8; 8];
                arr.copy_from_slice(chunk);
                u64::from_le_bytes(arr) as usize
            })
            .collect::<Vec<usize>>();

        let prefix_lookup_table = PrefixLookupTable::load(input)?;

        let index = Self {
            sbwt: subset_rank,
            n_kmers,
            k,
            C,
            prefix_lookup_table,
            rev_comp: RevCompProperty::Unknown,
        };

        Ok(index)

    }

    /// Returns the edge label on the incoming edge to the i-th node in colexicographic order 
    /// in the SBWT graph (not the same graph as the de Bruijn graph!), or None if the node has 
    /// no incoming edge. This is well-defined since every node in the SBWT graph has at most 1 incoming edge.
    pub fn inlabel(&self, i: usize) -> Option<u8> {
        if i == 0 {
            return None; // Source node
        }

        for c_idx in 0..DNA_ALPHABET.len() {
            if self.C[c_idx] > i {
                return Some(DNA_ALPHABET[c_idx-1]); // c_idx > 0 because of the source node
            }
        }
        Some(*DNA_ALPHABET.last().unwrap()) // Last character

        // For example, if
        // C = 1, 234, 654, 954
        //
        // Then:
        // [0..1) $
        // [1..234) A
        // [234..654) C
        // [654..954) G
        // [954..n) T
    }

    /// Build select support for the SBWT subset sequence. This is required for
    /// [SbwtIndex::inverse_lf_step] and [SbwtIndex::access_kmer].
    pub fn build_select(&mut self) {
        self.sbwt.build_select();
    }

    /// A low-level function returning `C[char_idx] + SBWT.rank(char_idx, i)`.
    pub fn lf_step(&self, i: usize, char_idx: usize) -> usize {
        self.C[char_idx] + self.sbwt.rank(char_idx as u8, i)
    }

    /// Hints the CPU to start loading the memory that [SbwtIndex::lf_step] needs for
    /// `i` and `char_idx`. Does not affect any results.
    pub fn prefetch_lf_step(&self, i: usize, char_idx: usize) {
        self.sbwt.prefetch_rank(char_idx as u8, i);
    }

    /// [SbwtIndex::lf_step] on both ends of `interval`, with one [SubsetSeq::rank_pair]
    /// query instead of two rank queries.
    #[inline]
    pub fn lf_step_interval(&self, interval: &std::ops::Range<usize>, char_idx: usize) -> std::ops::Range<usize> {
        let (start, end) = self.sbwt.rank_pair(char_idx as u8, interval.start, interval.end);
        self.C[char_idx] + start..self.C[char_idx] + end
    }

    /// Like [SbwtIndex::lf_step_interval], but with [SubsetSeq::rank_pair_shared].
    #[inline]
    pub fn lf_step_interval_shared(&self, interval: &std::ops::Range<usize>, char_idx: usize) -> std::ops::Range<usize> {
        let (start, end) = self.sbwt.rank_pair_shared(char_idx as u8, interval.start, interval.end);
        self.C[char_idx] + start..self.C[char_idx] + end
    }

    /// [SbwtIndex::prefetch_lf_step] on both ends of `interval`, with one
    /// [SubsetSeq::prefetch_rank_pair] call.
    #[inline]
    pub fn prefetch_lf_step_interval(&self, interval: &std::ops::Range<usize>, char_idx: usize) {
        self.sbwt.prefetch_rank_pair(char_idx as u8, interval.start, interval.end);
    }

    /// The inverse function of [`SbwtIndex::lf_step`].
    /// Requires that the [select support](SbwtIndex::build_select) has been built.
    /// Returns None if called on the source node of the SBWT graph.
    pub fn inverse_lf_step(&self, i: usize) -> Option<usize> {
        match self.inlabel(i){
            None => None, // Source node
            Some(c) => {
                let char_idx = self.char_idx(c);
                let rank_within_c = i - self.C[char_idx];
                Some(self.sbwt.select(char_idx as u8, rank_within_c).unwrap())
            }
        }
    }

    /// Requires that the [select support](SbwtIndex::build_select) has been built.
    /// Accesses the k-mer associated with the node with colexicographic rank
    /// `colex_rank`. Note that this k-mer may contain dollar symbols if it's
    /// a dummy node. The k-mer string is pushed to `buf`.
    pub fn push_kmer_to_vec(&self, mut colex_rank: usize, buf: &mut Vec<u8>){
        let buf_start = buf.len();
        for _ in 0..self.k {
            match self.inlabel(colex_rank) {
                Some(c) => {
                    buf.push(c);
                    colex_rank = self.inverse_lf_step(colex_rank).unwrap(); // Can unwrap because c != None
                },
                None => {
                    buf.push(b'$');
                },
            }
        }
        buf[buf_start..buf_start+self.k].reverse();
    } 

    /// Requires that the [select support](SbwtIndex::build_select) has been built.
    /// Accesses the k-mer associated with the node with colexicographic rank
    /// `colex_rank`. Note that this k-mer may contain dollar symbols if it's
    /// a dummy node. The k-mer is retuned as a `Vec<u8>`. To push to an existing
    /// buffer for better performance, see [SbwtIndex::push_kmer_to_vec].
    pub fn access_kmer(&self, colex_rank: usize) -> Vec<u8> {
        let mut buf = Vec::with_capacity(self.k);
        self.push_kmer_to_vec(colex_rank, &mut buf);
        buf
    }

    /// Returns the colexicographic interval of the pattern, if found.
    /// The pattern is given in ascii characters.
    pub fn search(&self, pattern: &[u8]) -> Option<std::ops::Range<usize>> {
        let l = self.prefix_lookup_table.prefix_length;
        match pattern.len() >= l {
            true => {
                // Initialize search from lookup table
                let I = self.prefix_lookup_table.lookup(&pattern[0..l]);
                self.search_from(I, &pattern[l..])
            },
            false => {
                // Search from scratch 
                self.search_from(0_usize..self.sbwt.len(), pattern)
            }
        }
    }

    /// Searches the pattern starting from the given colexicographic interval.
    /// Returns the colexicographic interval after searching the pattern, if found.
    /// The pattern is given in ascii characters.
    pub fn search_from(&self, interval: std::ops::Range<usize>, pattern: &[u8]) -> Option<std::ops::Range<usize>> {
        let mut left = interval.start;
        let mut right = interval.end;
        if left >= right {
            // The starting interval is empty, so the pattern is not found. This needs to be
            // checked separately because the loop below is not entered for an empty pattern.
            return None;
        }
        for chr in pattern.iter() {
            let c = ACGT_TO_0123[*chr as usize];
            if c as usize > DNA_ALPHABET.len() {
                return None; // Character does not exist in index
            }
            left = self.lf_step(left, c as usize);
            right = self.lf_step(right, c as usize);
            if left >= right {
                return None;
            }
        }
        Some(left..right)
    }

    // Like search_from, but searches a wave of WAVE patterns in lockstep, pattern q
    // starting from intervals[q], which lets the CPU overlap the memory accesses of the
    // independent searches: one pattern column at a time, one LF step for every pattern still
    // found, with the memory of each pattern's next step prefetched as soon as its current step is
    // taken. All patterns must have the same length. Requires WAVE <= 64. Returns the
    // interval of a pattern that is found, and for a pattern that is not found how many of its
    // characters were consumed, including the one whose step failed (0 if the starting interval
    // is empty): `Err(n)` means that `pattern[..n]` extends the starting interval to nothing.
    // Both ends of an interval are ranked with one rank_pair query and prefetched with one
    // prefetch_rank_pair call.
    pub(crate) fn search_wave_from_len<const WAVE: usize>(
        &self,
        mut intervals: [std::ops::Range<usize>; WAVE],
        patterns: &[&[u8]; WAVE],
    ) -> [Result<std::ops::Range<usize>, usize>; WAVE] {
        assert!(WAVE <= 64, "the wave is tracked with a 64-bit mask");
        let len = patterns[0].len();
        debug_assert!(patterns.iter().all(|p| p.len() == len));
        // Prefetches the memory of the step of `pattern` in column `col` from `interval`
        let prefetch = |pattern: &[u8], interval: &std::ops::Range<usize>, col: usize| {
            if let Some(&chr) = pattern.get(col) {
                let c = ACGT_TO_0123[chr as usize] as usize;
                if c < DNA_ALPHABET.len() {
                    self.prefetch_lf_step_interval(interval, c);
                }
            }
        };
        let mut consumed = [0_usize; WAVE];
        // Bit q is set iff the interval of pattern q is non-empty so far.
        let mut alive = 0_u64;
        for (q, interval) in intervals.iter().enumerate() {
            alive |= (!interval.is_empty() as u64) << q;
        }
        let mut to_visit = alive;
        while to_visit != 0 {
            let q = to_visit.trailing_zeros() as usize;
            to_visit &= to_visit - 1; // Clear the lowest set bit
            prefetch(patterns[q], &intervals[q], 0);
        }
        for col in 0..len {
            if alive == 0 {
                break;
            }
            let mut to_visit = alive;
            while to_visit != 0 {
                let q = to_visit.trailing_zeros() as usize;
                to_visit &= to_visit - 1;
                consumed[q] = col + 1;
                let c = ACGT_TO_0123[patterns[q][col] as usize] as usize;
                if c >= DNA_ALPHABET.len() {
                    alive &= !(1 << q); // Character does not exist in index
                    continue;
                }
                let interval = &mut intervals[q];
                *interval = self.lf_step_interval(interval, c);
                // Clear the bit without branching on the result of the rank queries, so that the
                // CPU can run ahead to the next pattern before the ranks are known.
                alive &= !(((interval.start >= interval.end) as u64) << q);
                prefetch(patterns[q], interval, col + 1);
            }
        }
        std::array::from_fn(|q| if (alive >> q) & 1 == 1 { Ok(intervals[q].clone()) } else { Err(consumed[q]) })
    }

    /// Reconstruct all k-mers in the [padded k-spectrum](#sbwt-graph) in the data structure.
    /// The reconstructed k-mers concatenated into a single ascii string in colexicographic order.
    /// The i-th k-mer starts at position i*k in the string.
    pub fn reconstruct_padded_spectrum(&self, n_threads: usize) -> Vec<u8> 
    where Self: Sync {
        let n_nodes = self.n_sets();
        let k = self.k;

        // Build the last column of the SBWT matrix
        log::info!("Building column {} of the SBWT matrix", k-1);
        let mut labels_in = self.build_last_column();
        let mut labels_out = labels_in.clone();

        // Iterate columns from right to left
        let mut kmers_concat = vec![0u8; n_nodes * k];
        for round in 0..k {
            if round > 0 {
                log::info!("Building column {} of the SBWT matrix", k-1-round);
                self.push_all_labels_forward(&labels_in, &mut labels_out, n_threads);
            }

            for i in 0..n_nodes {
                let pos = k - 1 - round;
                kmers_concat[i * k + pos] = labels_out[i];
            }

            (labels_in, labels_out) = (labels_out, labels_in);
        }

        kmers_concat
    }

    /// Set the prefix lookup table of the data structure.
    pub fn set_lookup_table(&mut self, prefix_lookup_table: PrefixLookupTable){
        self.prefix_lookup_table = prefix_lookup_table;
    }

    /// Get the prefix lookup table of the data structure.
    pub fn get_lookup_table(&self) -> &PrefixLookupTable {
        &self.prefix_lookup_table
    }

    /// Get the SBWT set sequence of the data structure.
    pub fn sbwt(&self) -> &SS {
        &self.sbwt
    }

    /// Whether the reverse complements of the k-mers are in the index too ([RevCompProperty]), as
    /// recorded by the builder, a check ([SbwtIndex::find_rev_comp_property]) or the file. The
    /// k-mers of a [RevCompProperty::Disjoint] index are searched in both orientations.
    pub fn rev_comp_property(&self) -> RevCompProperty {
        self.rev_comp
    }

    /// Records the [RevCompProperty] of the index, without checking it. It is saved in the type
    /// identifier of [crate::SbwtIndexVariant::serialize] and restored by
    /// [crate::SbwtIndexVariant::load]. It is not part of [SbwtIndex::into_parts]: a conversion
    /// through the parts has to set it again.
    pub fn set_rev_comp_property(&mut self, property: RevCompProperty) {
        self.rev_comp = property;
    }

    /// For each read of `queries`, the colex rank of each of its k-mers in order, or None if the
    /// k-mer is not in the index (including k-mers with characters other than ACGT). A read
    /// shorter than k has no k-mers. If `both_orientations`, a k-mer that is not in the index is
    /// looked up as its reverse complement too, and the colex rank is that of the orientation found
    /// (the k-mer's own if both are in the index).
    ///
    /// Every k-mer is searched from scratch, without suffix group marks or an LCS array (with the
    /// marks, [KmerLookupIndex::streaming_search](crate::KmerLookupIndex::streaming_search) is
    /// faster on reads that are in the index). Many reads are searched at once, batched and
    /// prefetched: give it many reads. A search that fails also decides the k-mers that contain
    /// the part of the k-mer searched so far, so that k-mers not in the index cost about one search
    /// per k - l + 1 of them, where l is the length at which a search fails.
    pub fn lookup_kmers(&self, queries: &[&[u8]], both_orientations: bool) -> Vec<Vec<Option<usize>>> {
        crate::kmer_lookup_index::lookup_kmers_queued::<SS, &[u8], 32, 16>(self, queries, both_orientations)
    }

    /// The colex interval of every k'-mer (every window of length `k_prime`) of every query, for
    /// k' <= k: `None` if the k'-mer is not in the index. Result `r` is that of `queries[r]`, with
    /// one value per k'-mer. With k' < k an interval can hold several SBWT sets (all those whose
    /// k-mer ends with the k'-mer); with k' = k it holds one ([SbwtIndex::lookup_ranks]).
    ///
    /// With `lcs`, the intervals come from the matching statistics of the queries
    /// ([MatchingStatisticsIndex::matching_statistics_batched](crate::MatchingStatisticsIndex::matching_statistics_batched)),
    /// shortened to k' with the LCS array where the match is at least k' long. Without, every
    /// k'-mer is searched from scratch, in waves of 16 searches with prefetching. The suffix-group
    /// bit vector cannot be used here: it only shortens a match from k to k - 1.
    ///
    /// Only the k'-mers as they are in the queries are searched, not their reverse complements.
    /// Panics if `k_prime` is 0 or larger than k.
    pub fn lookup_ranges(&self, queries: &[&[u8]], k_prime: usize, lcs: Option<&crate::LcsArray>) -> Vec<Vec<Option<std::ops::Range<usize>>>> {
        use crate::ContractLeft;
        assert!(k_prime > 0 && k_prime <= self.k, "k' = {} must be in 1..=k (k = {})", k_prime, self.k);
        if let Some(lcs) = lcs {
            assert_eq!(lcs.len(), self.n_sets(), "the LCS array does not belong to the index");
            let ms = crate::MatchingStatisticsIndex::new(self, lcs).matching_statistics_batched(queries);
            return ms.into_iter().map(|m| {
                m.into_iter().skip(k_prime - 1).map(|(d, interval)| if d >= k_prime { Some(lcs.contract_left(interval, k_prime)) } else { None }).collect()
            }).collect();
        }
        const WAVE: usize = 16;
        let l = self.prefix_lookup_table.prefix_length;
        let skip = if k_prime >= l { l } else { 0 }; // Characters taken from the prefix lookup table
        let mut results: Vec<Vec<Option<std::ops::Range<usize>>>> = queries.iter().map(|q| vec![None; (q.len() + 1).saturating_sub(k_prime)]).collect();
        let windows: Vec<(usize, usize)> = queries.iter().enumerate()
            .flat_map(|(r, q)| (0..(q.len() + 1).saturating_sub(k_prime)).map(move |j| (r, j))).collect();
        for wave in windows.chunks(WAVE) {
            // A last wave of fewer windows is padded with repeats of its first window
            let pick = |i: usize| *wave.get(i).unwrap_or(&wave[0]);
            let starts: [std::ops::Range<usize>; WAVE] = std::array::from_fn(|i| {
                let (r, j) = pick(i);
                if skip > 0 { self.prefix_lookup_table.lookup(&queries[r][j..j + skip]) } else { 0..self.n_sets() }
            });
            let patterns: [&[u8]; WAVE] = std::array::from_fn(|i| {
                let (r, j) = pick(i);
                &queries[r][j + skip..j + k_prime]
            });
            let found = self.search_wave_from_len(starts, &patterns);
            for (i, &(r, j)) in wave.iter().enumerate() {
                if let Ok(interval) = &found[i] {
                    results[r][j] = Some(interval.clone());
                }
            }
        }
        results
    }

    /// The colex rank of every k-mer of every query, `None` if the k-mer is not in the index:
    /// [SbwtIndex::lookup_ranges] with k' = k, where every interval found holds one SBWT set.
    /// With `lcs`, from the matching statistics; without, the same as
    /// [SbwtIndex::lookup_kmers] (forward only), which searches from scratch with skips.
    pub fn lookup_ranks(&self, queries: &[&[u8]], lcs: Option<&crate::LcsArray>) -> Vec<Vec<Option<usize>>> {
        match lcs {
            Some(_) => self.lookup_ranges(queries, self.k, lcs).into_iter().map(|read| {
                read.into_iter().map(|interval| interval.map(|interval| {
                    debug_assert_eq!(interval.len(), 1);
                    interval.start
                })).collect()
            }).collect(),
            None => self.lookup_kmers(queries, false),
        }
    }

    /// Calls `f` once on every k-mer of the index (not the dummy k-mers), in no particular order,
    /// without select support: walks the edges stored in the SBWT, where every node but the root
    /// has exactly one incoming edge, and knows each node's k-mer from the last k characters of the
    /// walk. The walk from the root reaches every node that has a dummy node among its ancestors.
    /// The other nodes form components that the root does not reach, each with a cycle (e.g. a
    /// circular sequence, whose k-mers all have a predecessor and get no dummy path): such a
    /// component is walked from any of its nodes, first without knowing the k-mers, and a node is
    /// visited once the walk has gone k steps, so that its k-mer is known. Every k-mer is visited
    /// exactly once; 1 bit per node marks the visited nodes. Memory also grows with the length of
    /// the longest walk (one byte per step, and the pending branches).
    pub fn visit_all_kmers<F: FnMut(&[u8])>(&self, mut f: F) {
        self.visit_all_kmers_with_sets(|_, kmer| f(kmer))
    }

    /// Like [SbwtIndex::visit_all_kmers], also giving the SBWT set (colex rank) of every k-mer:
    /// `f(set, kmer)`.
    pub fn visit_all_kmers_with_sets<F: FnMut(usize, &[u8])>(&self, mut f: F) {
        let n = self.n_sets();
        let k = self.k;
        let mut visited = bitvec::bitvec![0; n];
        let mut path = Vec::<u8>::new(); // The characters of the walk to the current node
        let mut stack = Vec::<(usize, usize, u8)>::new(); // (node, depth, character of the edge to it)
        let mut set = Vec::<u8>::new();
        // Walks from `start` (depth 0). A node at depth >= k has its k-mer at the end of the path and
        // is visited. A node at depth < k is a dummy node if `from_root` (and then marked visited,
        // but not given to f); otherwise its k-mer is not known yet and it stays unvisited.
        let mut walk = |start: usize, from_root: bool, visited: &mut bitvec::vec::BitVec, f: &mut F| {
            path.clear();
            stack.push((start, 0, 0));
            while let Some((v, depth, c)) = stack.pop() {
                if visited[v] {
                    continue;
                }
                if depth > 0 {
                    path.truncate(depth - 1);
                    path.push(c);
                }
                if depth >= k {
                    visited.set(v, true);
                    f(v, &path[depth - k..depth]);
                } else if from_root {
                    visited.set(v, true);
                }
                set.clear();
                self.sbwt.append_set_to_buf(v, &mut set);
                for &c in set.iter() {
                    let w = self.lf_step(v, c as usize);
                    if !visited[w] {
                        stack.push((w, depth + 1, DNA_ALPHABET[c as usize]));
                    }
                }
            }
        };
        walk(0, true, &mut visited, &mut f);
        // The components that the root does not reach. A walk from a node that hangs off the cycle
        // of its component visits only nodes below it; the walk from a node on the cycle goes
        // around it, so that every node of the component is reached at depth >= k at some point.
        for v in 0..n {
            if !visited[v] {
                walk(v, false, &mut visited, &mut f);
            }
        }
        debug_assert!(visited.all());
    }

    /// The k-mers of the index (not the dummy k-mers) in parallel, each exactly once, in pieces: a
    /// thread calls `f(state, sets, seq)` with its own `state` on a piece `seq` of a walk of the
    /// SBWT without branches, whose windows of length k are k-mers of the index, window `j` that of
    /// set `sets[j]`. Returns the states of the threads (`n_threads` of them, each from
    /// `T::default()`), for what is left in them. The walk is that of
    /// [SbwtIndex::find_rev_comp_property]: from the root, then from the nodes that the root does
    /// not reach; 1 bit per node marks the visited nodes. Needs only rank support.
    pub fn visit_kmer_pieces_par<T: Default + Send, F: Fn(&mut T, &[usize], &[u8]) + Sync>(&self, n_threads: usize, f: F) -> Vec<T> where SS: Sync {
        use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
        let n = self.n_sets();
        let n_threads = n_threads.max(1);
        let visited: Vec<AtomicU64> = (0..n.div_ceil(64)).map(|_| AtomicU64::new(0)).collect();
        let workers: Vec<std::sync::Mutex<WalkWorker<T>>> = (0..n_threads).map(|_| std::sync::Mutex::new(WalkWorker::default())).collect();
        let thread_pool = rayon::ThreadPoolBuilder::new().num_threads(n_threads).build().unwrap();
        let (visited, workers, f) = (&visited, &workers, &f);
        thread_pool.install(|| rayon::scope(|s| {
            s.spawn(move |s| self.walk_pieces_task(vec![(0, vec![])], true, s, visited, workers, f));
        }));
        // The components that the root does not reach, as in check_reverse_complements
        const SCAN_WORDS: usize = 1 << 14;
        loop {
            let found = AtomicBool::new(false);
            let found = &found;
            thread_pool.install(|| rayon::scope(|s| {
                for first_word in (0..visited.len()).step_by(SCAN_WORDS) {
                    s.spawn(move |s| {
                        for word in first_word..(first_word + SCAN_WORDS).min(visited.len()) {
                            let mut unvisited = !visited[word].load(Ordering::Relaxed);
                            while unvisited != 0 {
                                let v = word * 64 + unvisited.trailing_zeros() as usize;
                                unvisited &= unvisited - 1;
                                if v < n && visited[word].load(Ordering::Relaxed) >> (v % 64) & 1 == 0 {
                                    found.store(true, Ordering::Relaxed);
                                    self.walk_pieces_task(vec![(v, vec![])], false, s, visited, workers, f);
                                }
                            }
                        }
                    });
                }
            }));
            if !found.load(Ordering::Relaxed) {
                break;
            }
        }
        workers.iter().map(|w| std::mem::take(&mut w.lock().unwrap().state)).collect()
    }

    // The walk of visit_kmer_pieces_par, as check_walk_task: walks the subtrees of `items` on the
    // current thread's worker, and spawns tasks with half of the pending branches.
    #[allow(clippy::too_many_arguments)]
    fn walk_pieces_task<'s, T: Default + Send, F: Fn(&mut T, &[usize], &[u8]) + Sync>(&'s self, items: Vec<(usize, Vec<u8>)>, from_root: bool, s: &rayon::Scope<'s>,
            visited: &'s [std::sync::atomic::AtomicU64], workers: &'s [std::sync::Mutex<WalkWorker<T>>], f: &'s F) where SS: Sync {
        const SPLIT_AT: usize = 64;
        const SPLIT_EVERY: usize = 1 << 12;
        let k = self.k;
        let mut since_split = 0_usize;
        let mut w = workers[rayon::current_thread_index().unwrap_or(0)].lock().unwrap();
        for (v, ctx) in items {
            w.path.clear();
            w.stack.clear();
            w.path.extend_from_slice(&ctx);
            if w.visit(v, from_root, k, visited) {
                w.push_children(v, self);
            }
            while let Some((x, plen, c)) = w.stack.pop() {
                if matches!(w.piece, Some((_, e)) if e != plen) {
                    w.close_piece(f);
                }
                w.path.truncate(plen);
                w.path.push(c);
                if w.visit(x, from_root, k, visited) {
                    w.push_children(x, self);
                }
                since_split += 1;
                if w.stack.len() >= SPLIT_AT || (w.stack.len() >= 2 && since_split >= SPLIT_EVERY) {
                    since_split = 0;
                    let wr = &mut *w;
                    let half = wr.stack.len() / 2;
                    let handed: Vec<(usize, Vec<u8>)> = wr.stack.drain(..half).map(|(y, plen, c)| {
                        let mut ctx = wr.path[plen.saturating_sub(k - 1)..plen].to_vec();
                        ctx.push(c);
                        (y, ctx)
                    }).collect();
                    s.spawn(move |s| self.walk_pieces_task(handed, from_root, s, visited, workers, f));
                }
            }
            w.close_piece(f);
        }
    }

    /// Finds the [RevCompProperty] of the k-mers of the index by checking, for every k-mer, whether
    /// its reverse complement is in the index too: [RevCompProperty::Closed] if every k-mer's is,
    /// [RevCompProperty::Disjoint] if no k-mer's is (a k-mer that is its own reverse complement,
    /// possible for even k, counts for both; Closed if both hold, e.g. without k-mers), and
    /// [RevCompProperty::Unknown] otherwise. Stops as soon as the answer is Unknown. Does not change
    /// the property recorded in the index ([SbwtIndex::set_rev_comp_property]). Needs only rank
    /// support; the method is that of [SbwtIndex::count_reverse_complements], also with the
    /// suffix group marks `sufgroups`, if given.
    pub fn find_rev_comp_property(&self, n_threads: usize, sufgroups: Option<&Sufgroups>) -> RevCompProperty where SS: Sync {
        let (counts, stopped) = self.check_reverse_complements(n_threads, CheckStop::WhenUnknown, sufgroups);
        if stopped { RevCompProperty::Unknown } else { counts.property() }
    }

    /// Checks that no k-mer of the index has its reverse complement in the index too, except a
    /// k-mer that is its own reverse complement (possible for even k), i.e. that the index is
    /// [RevCompProperty::Disjoint]. Stops at the first k-mer found whose reverse complement is
    /// there, and returns an error naming it. Needs only rank support.
    pub fn check_one_orientation(&self, n_threads: usize) -> Result<(), String> where SS: Sync {
        let (counts, _) = self.check_reverse_complements(n_threads, CheckStop::AtFirstPresent, None);
        match counts.first_present {
            None => Ok(()),
            Some(kmer) => Err(format!("the index has both the k-mer {} and its reverse complement", String::from_utf8_lossy(&kmer))),
        }
    }

    /// Counts the k-mers of the index whose reverse complement is in the index too, with
    /// `n_threads` threads and rank support only (see [RevCompCounts]).
    ///
    /// The k-mers are visited by walking the edges stored in the SBWT, as [SbwtIndex::visit_all_kmers]
    /// does, but in parallel: every node but the root has exactly one stored incoming edge, so the
    /// nodes that the root reaches form a tree, and every subtree can be walked on its own once
    /// the last k characters of the path to it are known. A walk hands half of its pending
    /// branches to other threads when it has many, or after many nodes. The nodes that the root
    /// does not reach (components with a cycle) are then walked in parallel from every node not
    /// visited yet, first without knowing the k-mers: a node is claimed with an atomic bit once
    /// its k-mer is known, and a walk stops at a node claimed by another, so that every k-mer is
    /// visited once. A walk without a branch spells a string whose windows are consecutive k-mers
    /// of the index; the reverse complements of those strings are collected per thread and looked
    /// up with [SbwtIndex::lookup_kmers], so that a reverse complement that is not in the index
    /// costs about one search per k - l + 1 k-mers, l being the length at which the search fails.
    /// A reverse complement that is there is searched in full. Memory: 1 bit per node, and per
    /// thread the pending branches, the current path and about a megabyte of strings.
    ///
    /// With the suffix group marks of the index (`sufgroups`), the strings are looked up with
    /// [KmerLookupIndex::streaming_search](crate::KmerLookupIndex::streaming_search) instead,
    /// which finds the next window of a string after a window found with one extension and one
    /// contraction: faster when most reverse complements are in the index (e.g. a
    /// [RevCompProperty::Closed] index), where a search without the marks is a full search per
    /// window. Panics if `sufgroups` does not have one mark per node.
    pub fn count_reverse_complements(&self, n_threads: usize, sufgroups: Option<&Sufgroups>) -> RevCompCounts where SS: Sync {
        self.check_reverse_complements(n_threads, CheckStop::Never, sufgroups).0
    }

    // The counts, and whether the walk stopped early.
    fn check_reverse_complements(&self, n_threads: usize, stop: CheckStop, sufgroups: Option<&Sufgroups>) -> (RevCompCounts, bool) where SS: Sync {
        use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
        let n = self.n_sets();
        if let Some(sufgroups) = sufgroups {
            assert_eq!(sufgroups.len(), n, "the suffix group marks do not belong to the index");
        }
        let n_threads = n_threads.max(1);
        let words = || (0..n.div_ceil(64)).map(|_| AtomicU64::new(0)).collect::<Vec<AtomicU64>>();
        let shared = CheckShared {
            visited: words(),
            stop_at: stop,
            stop: AtomicBool::new(false),
            present_seen: AtomicBool::new(false),
            absent_seen: AtomicBool::new(false),
            sufgroups,
        };
        let workers: Vec<std::sync::Mutex<CheckWorker>> = (0..n_threads).map(|_| std::sync::Mutex::new(CheckWorker::default())).collect();
        let thread_pool = rayon::ThreadPoolBuilder::new().num_threads(n_threads).build().unwrap();
        let start = std::time::Instant::now();
        // The tree that the root reaches
        thread_pool.install(|| rayon::scope(|s| {
            s.spawn(|s| self.check_walk_task(vec![(0, vec![])], true, s, &shared, &workers));
        }));
        let tree_s = start.elapsed().as_secs_f64();
        let checked_in_tree: usize = workers.iter().map(|w| w.lock().unwrap().n_checked).sum();
        // The components that the root does not reach, walked from every node not visited yet, in
        // chunks of the visited bits. Every pass visits some node if any is left (the walks that
        // go around a cycle claim all nodes of their component that the others leave); the loop
        // ends when a pass finds no unvisited node.
        const SCAN_WORDS: usize = 1 << 14;
        let mut passes = 0;
        loop {
            let found = AtomicBool::new(false);
            let (shared, workers, found) = (&shared, &workers, &found);
            thread_pool.install(|| rayon::scope(|s| {
                for first_word in (0..shared.visited.len()).step_by(SCAN_WORDS) {
                    s.spawn(move |s| {
                        for word in first_word..(first_word + SCAN_WORDS).min(shared.visited.len()) {
                            let mut unvisited = !shared.visited[word].load(Ordering::Relaxed);
                            while unvisited != 0 && !shared.stop.load(Ordering::Relaxed) {
                                let v = word * 64 + unvisited.trailing_zeros() as usize;
                                unvisited &= unvisited - 1;
                                if v < n && shared.visited[word].load(Ordering::Relaxed) >> (v % 64) & 1 == 0 {
                                    found.store(true, Ordering::Relaxed);
                                    self.check_walk_task(vec![(v, vec![])], false, s, shared, workers);
                                }
                            }
                        }
                    });
                }
            }));
            passes += 1;
            if !found.load(Ordering::Relaxed) || shared.stop.load(Ordering::Relaxed) {
                break;
            }
            assert!(passes < 1000, "the walks of the components that the root does not reach do not finish");
        }
        let mut counts = RevCompCounts { n_kmers_checked: 0, n_rc_present: 0, n_palindromes: 0, first_present: None };
        let mut search_s = 0.0;
        for w in workers {
            let mut w = w.into_inner().unwrap();
            w.flush(self, &shared);
            counts.n_kmers_checked += w.n_checked;
            counts.n_rc_present += w.n_present;
            counts.n_palindromes += w.n_palindromes;
            search_s += w.search_s;
            if counts.first_present.is_none() {
                counts.first_present = w.first_present;
            }
        }
        let stopped = shared.stop.load(Ordering::Relaxed);
        log::info!("Checked {} k-mers in {:.1} s ({:.1} s for the {} that the root reaches, then {} passes over the rest; the searches {:.1} thread seconds){}: {} with their reverse complement in the index, {} palindromes",
            counts.n_kmers_checked, start.elapsed().as_secs_f64(), tree_s, checked_in_tree, passes, search_s,
            if stopped { ", stopped early" } else { "" }, counts.n_rc_present, counts.n_palindromes);
        if !stopped {
            debug_assert!(shared.visited.iter().enumerate().all(|(i, w)| { let x = w.load(Ordering::Relaxed); i * 64 + 64 > n && x | !((1_u64 << (n % 64)) - 1) == u64::MAX || x == u64::MAX }));
            debug_assert_eq!(counts.n_kmers_checked, self.n_kmers());
        }
        (counts, stopped)
    }

    // The check: walks the subtrees of `items` (a node and the last min(depth, k) characters of the
    // path to it, its own edge character last) on the current thread's worker, and spawns tasks
    // with half of the pending branches. `from_root`: the walk of the tree that the root reaches,
    // where the nodes less than k steps from the root are the dummy nodes; otherwise the walk of a
    // component that the root does not reach, where a node less than k steps from the start of
    // the walk is passed without claiming it, its k-mer not known yet.
    fn check_walk_task<'s>(&'s self, items: Vec<(usize, Vec<u8>)>, from_root: bool, s: &rayon::Scope<'s>,
                           shared: &'s CheckShared, workers: &'s [std::sync::Mutex<CheckWorker>]) where SS: Sync {
        // Half of the pending branches are handed to other threads when there are SPLIT_AT of
        // them, or at least two after SPLIT_EVERY nodes without a split (a long walk with few
        // branches).
        const SPLIT_AT: usize = 64;
        const SPLIT_EVERY: usize = 1 << 12;
        let k = self.k;
        let mut since_split = 0_usize;
        let mut w = workers[rayon::current_thread_index().unwrap_or(0)].lock().unwrap();
        for (v, ctx) in items {
            if shared.stop.load(std::sync::atomic::Ordering::Relaxed) {
                break;
            }
            w.path.clear();
            w.stack.clear();
            w.path.extend_from_slice(&ctx);
            if w.visit(v, from_root, k, shared) {
                w.push_children(v, self);
            }
            while let Some((x, plen, c)) = w.stack.pop() {
                if shared.stop.load(std::sync::atomic::Ordering::Relaxed) {
                    w.stack.clear();
                    break;
                }
                w.close_segment_unless_extended(plen, self, shared);
                w.path.truncate(plen);
                w.path.push(c);
                if w.visit(x, from_root, k, shared) {
                    w.push_children(x, self);
                }
                since_split += 1;
                if w.stack.len() >= SPLIT_AT || (w.stack.len() >= 2 && since_split >= SPLIT_EVERY) {
                    since_split = 0;
                    // The oldest branches (nearest the start, so probably the largest subtrees),
                    // each with the characters of the path to it. Their parents are on the current
                    // path, so the path holds their characters.
                    let wr = &mut *w;
                    let half = wr.stack.len() / 2;
                    let handed: Vec<(usize, Vec<u8>)> = wr.stack.drain(..half).map(|(y, plen, c)| {
                        let mut ctx = wr.path[plen.saturating_sub(k - 1)..plen].to_vec();
                        ctx.push(c);
                        (y, ctx)
                    }).collect();
                    #[cfg(test)]
                    CHECK_SPLITS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    s.spawn(move |s| self.check_walk_task(handed, from_root, s, shared, workers));
                }
            }
            w.close_segment(self, shared);
        }
    }

    /// Internal function: construct from parts.
    #[allow(non_snake_case)]
    pub fn from_parts(subset_rank: SS, n_kmers: usize, k: usize, C: Vec<usize>, prefix_lookup_table: PrefixLookupTable) -> Self {
        Self {sbwt: subset_rank, n_kmers, k, C, prefix_lookup_table, rev_comp: RevCompProperty::Unknown}
    }

    // Returns the subset rank structure, the number of k-mers, k, the C-array and the prefix lookup table
    pub fn into_parts(self) -> (SS, usize, usize, Vec<usize>, PrefixLookupTable) {
        (self.sbwt, self.n_kmers, self.k, self.C, self.prefix_lookup_table)
    }

    /// Construct from existing [`crate::subsetseq::SubsetSeq`].
    #[allow(non_snake_case)]
    pub fn from_subset_seq(mut subset_rank: SS, n_kmers: usize, k: usize, precalc_prefix_length: usize) -> Self {
        if !subset_rank.has_rank_support() {
            log::info!("Building rank support");
            subset_rank.build_rank();
        }
        let C = subset_rank.get_C_array();
        let n = subset_rank.len();
        let mut index = Self{sbwt: subset_rank, n_kmers, k, C, prefix_lookup_table: PrefixLookupTable::new_empty(n), rev_comp: RevCompProperty::Unknown};
        index.prefix_lookup_table = PrefixLookupTable::new(&index, precalc_prefix_length);

        index
    }

    /// Private helper function for label propagation.
    /// The output range must have length self.n_sets().
    fn split_output_range_by_char<'a>(&self, output_range: &'a mut[u8]) -> Vec::<&'a mut[u8]>{
        let mut remaining_output_range = &mut output_range[1..]; // Drop index 0 because it's the root of the graph
        let mut output_ranges = Vec::<&mut[u8]>::new();

        for i in 0..self.alphabet().len() {
            let range_length = if i + 1 < self.alphabet().len() {
                self.C[i+1] - self.C[i]
            } else {
                self.n_sets() - self.C[i]
            };

            let (head, tail) = remaining_output_range.split_at_mut(range_length); 
            output_ranges.push(head);
            remaining_output_range = tail;
        }
        assert!(remaining_output_range.is_empty());
        output_ranges
    }

    /// Push labels forward along the SBWT graph.
    /// The effect is this: if `labels_in` is a list of labels, one for each node in the SBWT in colex order, then the output
    /// is those labels pushed forward along the edges in the SBWT graph. Those nodes that do not have a predecessor
    /// (just the root of the graph) get a dollar.
    pub fn push_all_labels_forward(&self, labels_in: &[u8], labels_out: &mut [u8], n_threads: usize) 
    where Self: Sync {

        labels_out[0] = b'$'; // The root has no predecessor so it always gets a dollar.
        let mut remaining_char_output_ranges = self.split_output_range_by_char(labels_out);

        // Final pieces may be empty, e.g. if there are fewer sets than threads
        let input_pieces = crate::util::segment_range(0..self.n_sets(), n_threads);

        // Subdivide char output ranges for threads.
        // For each thread one input sbwt range and four (= |ACGT|) output ranges. 
        let mut thread_input_output_ranges = Vec::<(std::ops::Range<usize>, Vec::<&mut[u8]>)>::new();

        for input_subrange in input_pieces {

            let mut thread_output_subranges: Vec<&mut[u8]> = Vec::new();

            let mut range_tails = Vec::<&mut[u8]>::new();
            for (char_idx, output_range) in remaining_char_output_ranges.into_iter().enumerate() {

                // The length of the output range is equal to the number of occurrences of the current character in the input range
                let output_range_len = self.sbwt.rank(char_idx as u8, input_subrange.end) - self.sbwt.rank(char_idx as u8, input_subrange.start);
                let (output_subrange, tail) = output_range.split_at_mut(output_range_len); 
                range_tails.push(tail);

                thread_output_subranges.push(output_subrange);
            }
            remaining_char_output_ranges = range_tails;
            
            thread_input_output_ranges.push((input_subrange, thread_output_subranges));
        }

        let thread_pool = rayon::ThreadPoolBuilder::new().num_threads(n_threads).build().unwrap();
        thread_pool.install(||{
            thread_input_output_ranges.into_par_iter().for_each(|(input_subrange, output_subranges)| {
                self.push_labels_forward(&labels_in[input_subrange.clone()], input_subrange.clone(), output_subranges);
            });
        });
    }

    // Internal helper function. If the i-th outedge leaves from node with colex
    // rank r, and character c, return (r, j), where j is the index of c in the alphabet.
    // If i is equal to the number of outedges, returns (self.n_sets(), DNA_ALPHABET.len()-1)
    fn get_ith_edge(&self, i: usize) -> (usize, usize) {
        assert!(i <= self.n_sets() * DNA_ALPHABET.len());
        let j = crate::util::binary_search_leftmost_that_fulfills_pred(|j| j, |probe| {
            let (char_idx, node_colex) = if probe+1 == self.n_sets() * DNA_ALPHABET.len() {
                // This needs to be a special case because otherwise the binary search
                // will try rank on char |DNA_ALPHABET| at colex position 0, but that
                // character does not exist. Instead we rank one past the end of the
                // SBWT matrix row of the last character.
                (DNA_ALPHABET.len()-1, self.n_sets())
            } else {
                ((probe+1) / self.n_sets(), (probe+1) % self.n_sets())
            };
            self.C[char_idx] - 1 + self.sbwt.rank(char_idx as u8, node_colex) > i
            // -1 is for the dollar.
        }, self.n_sets()*DNA_ALPHABET.len());

        if j == self.n_sets() * DNA_ALPHABET.len() {
            (self.n_sets(), DNA_ALPHABET.len()-1) // Due to the same special case as in the search 
        } else {
            (j % self.n_sets(), j / self.n_sets())
        }
    }

    /// A version of [SbwtIndex::push_all_labels_forward] that stores the labels as
    /// compact integer vectors with elements {0,1, ..., 4}. The symbol 0 is the "dollar" and
    /// symbols 1,2,3,4 are A,C,G and T.
    /// (see the documentation of [SbwtIndex::push_all_labels_forward].
    pub fn push_all_labels_forward_compact(&self, labels_in: &CompactIntVector<3>, labels_out: &mut CompactIntVector<3>, n_threads: usize) 
    where Self: Sync {

        let output_char_ranges = labels_out.split_to_approx_even_mut_ranges(n_threads);
        // The first output range is special because labels_out[0] has to be written a '$'.

        // Tuples (start_colex_rank, start_char_idx, end_colex_rank, end_char_idx)
        // Exclusive ends
        let mut input_edge_ranges: Vec<(usize, usize, usize, usize)> = vec![];
        let mut edges_so_far = 0_usize;
        for (i, r) in output_char_ranges.iter().enumerate() {
            // Only the first range contains the root, which has no incoming edge. The first range
            // can have no edges at all (an index with only the root), so it is identified by its
            // position.
            let input_range_len = if i == 0 {
                assert!(r.len() > 0); // The root is always there
                r.len() - 1 // No incoming edge to the first node 
            } else {
                r.len()
            };
            let (r_s, c_s) = self.get_ith_edge(edges_so_far);
            let (r_e, c_e) = self.get_ith_edge(edges_so_far + input_range_len);
            edges_so_far += input_range_len;
            input_edge_ranges.push((r_s, c_s, r_e, c_e));
        } 

        assert_eq!(output_char_ranges.len(), input_edge_ranges.len());

        // In a pool of n_threads threads, as push_all_labels_forward, not in the pool of the caller
        let thread_pool = rayon::ThreadPoolBuilder::new().num_threads(n_threads).build().unwrap();
        thread_pool.install(|| {
            output_char_ranges.into_par_iter().enumerate().for_each(|(i, mut out)| {
                self.push_labels_forward_compact(input_edge_ranges[i], labels_in, &mut out, i == 0);
            })
        });
    }

    /// Internal function. A compact version of [push_labels_forward].
    pub(crate) fn push_labels_forward_compact(&self, input_edge_range: (usize, usize, usize, usize), input_chars: &CompactIntVector<3>, output_char_range: &mut CompactIntVectorMutSlice<3>, first_input_range: bool){

        // Tuple (start_colex_rank, start_char_idx, end_colex_rank, end_char_idx)
        let (r_s, c_s, r_e, c_e) = input_edge_range;
        if (r_s, c_s) == (r_e, c_e) {
            return; // Empty input range -> nothing to do
            // If we don't return here then one of the asserts below will fail.
        }

        let has_dollar = first_input_range; 
        if has_dollar {
            assert!(output_char_range.len() > 0);
            output_char_range.set(0,0); // The "dollar"
        }


        let mut n_pushed = has_dollar as usize; // Skip over dollar if we have it
        for c in c_s..=c_e {
            let mut colex = if c == c_s {
                assert!(self.sbwt.set_contains(r_s, c as u8));
                r_s
            } else {
                match self.sbwt.next_set_with_char(0, c as u8) {
                    Some(i) => i,
                    None => continue // No edges with this character; skip to the next one
                }
            };
            let colex_end = if c == c_e {
                r_e
            } else {
                self.n_sets()
            };

            while colex < colex_end {
                output_char_range.set(n_pushed, input_chars.get(colex));
                n_pushed += 1;
                colex = match self.sbwt.next_set_with_char(colex+1, c as u8) {
                    Some(i) => i,
                    None => break // End of row
                }
            }
        }

        assert_eq!(n_pushed, output_char_range.len());
    }


    /// Internal function. Takes an input range in the SBWT, and a vector of labels (one for each position in the input range).
    /// Output: writes the input labels to the output ranges. Read the code for details. 
    /// The length of output_ranges[j] must be equal to the number of occurrences of character j in the input range.
    pub(crate) fn push_labels_forward(&self, labels: &[u8], sbwt_input_range: std::ops::Range<usize>, output_ranges: Vec<&mut[u8]>){
        self.sbwt.push_labels_forward(labels, sbwt_input_range, output_ranges);
    }

    /// Build the last column of the SBWT matrix.
    pub fn build_last_column(&self) -> Vec<u8> {
        let mut last = Vec::<u8>::with_capacity(self.n_sets());
        last.push(b'$');
        for c_i in 0..self.alphabet().len(){
            let count = self.sbwt().rank(c_i as u8, self.n_sets());
            let c = self.alphabet()[c_i];
            for _ in 0..count {
                last.push(c);
            }
        }
        assert_eq!(last.len(), self.n_sets());
        last
    } 

    /// Build the last column of the SBWT matrix.
    pub fn build_last_column_compact(&self) -> CompactIntVector<3> {
        let mut last = CompactIntVector::<3>::new(self.n_sets());
        last.set(0, 0); // The "dollar"
        let mut cur_idx = 1_usize;
        for c_i in 0..self.alphabet().len(){
            let count = self.sbwt().rank(c_i as u8, self.n_sets());
            for _ in 0..count {
                last.set(cur_idx, c_i+1);
                cur_idx += 1;
            }
        }
        assert_eq!(cur_idx, self.n_sets());
        last
    } 

    // Internal function: marks the first k-mer of every (k-1)-suffix group, with the labels of the
    // column inversion in a byte per node.
    pub(crate) fn mark_k_minus_1_mers(&self, n_threads: usize) -> bitvec::vec::BitVec
    where Self: Sync {
        self.mark_k_minus_1_mers_with::<Vec<u8>>(n_threads)
    }

    // Like [SbwtIndex::mark_k_minus_1_mers], with the labels in 3 bits per node instead of a byte:
    // the two columns of labels are the peak memory of the column inversion, so it takes 6 instead
    // of 16 bits per node, but the columns take about twice as long to build.
    pub(crate) fn mark_k_minus_1_mers_low_memory(&self, n_threads: usize) -> bitvec::vec::BitVec
    where Self: Sync {
        self.mark_k_minus_1_mers_with::<CompactIntVector<3>>(n_threads)
    }

    // The column inversion of mark_k_minus_1_mers, with the labels in L.
    fn mark_k_minus_1_mers_with<L: ColumnLabels<SS>>(&self, n_threads: usize) -> bitvec::vec::BitVec
    where Self: Sync {
        let n_nodes = self.n_sets();
        let k = self.k();

        // Build the last column of the SBWT matrix
        log::info!("Building column {} of the SBWT matrix", k-1);
        let mut labels_in = L::last_column(self);
        let mut labels_out = labels_in.clone();

        let mut marks = bitvec::bitvec![0; self.n_sets()];
        marks.set(0, true);

        const CHUNK_WORDS: usize = 1024; // Words of marks per parallel task (65536 nodes)
        let thread_pool = rayon::ThreadPoolBuilder::new().num_threads(n_threads).build().unwrap();

        // Iterate columns from right to left
        for round in 0..k-1 {
            if round > 0 {
                log::info!("Building column {} of the SBWT matrix", k-1-round);

                L::push_forward(self, &labels_in, &mut labels_out, n_threads);
            }

            // Mark the nodes whose label differs from the label of the node before them
            let labels = &labels_out;
            thread_pool.install(|| {
                marks.as_raw_mut_slice().par_chunks_mut(CHUNK_WORDS).enumerate().for_each(|(chunk, words)| {
                    for (w, word) in words.iter_mut().enumerate() {
                        let first = (chunk * CHUNK_WORDS + w) * 64;
                        for (b, i) in (first.max(1)..(first + 64).min(n_nodes)).map(|i| (i - first, i)) {
                            *word |= ((labels.label(i) != labels.label(i-1)) as usize) << b;
                        }
                    }
                });
            });

            (labels_in, labels_out) = (labels_out, labels_in);
        }

        marks
    }

    /// Compute a bit vector marking the dummy nodes in the SBWT
    pub fn compute_dummy_node_marks(&self) -> bitvec::vec::BitVec {
        let mut dummy_marks = bitvec![0; self.n_sets()];
        let mut dfs_stack = Vec::<(usize, usize)>::new(); // Node, depth
        dfs_stack.push((0,0)); // Colex rank of $, depth of $
        let mut outlabels = Vec::<u8>::new();
        while let Some((v, depth)) = dfs_stack.pop() { 
            outlabels.clear();
            self.sbwt.append_set_to_buf(v, &mut outlabels);
            dummy_marks.set(v, true);

            if depth + 1 < self.k() {
                for &c_idx in outlabels.iter() {
                    let u = self.lf_step(v, c_idx as usize);
                    dfs_stack.push((u, depth + 1));
                }
            }
        }

        dummy_marks
    } 

}


/// A table storing the SBWT intervals of all 4^p possible p-mers.
#[derive(Clone, Eq, PartialEq, Debug)]
pub struct PrefixLookupTable {
    /// ranges\[i\] is the interval of the p-mer with colexicographic rank
    /// i in the sorted list of all possible p-mers.
    /// If the p-mer does not exist in the SBWT, the range is [0..0).
    pub ranges: Vec<std::ops::Range<usize>>,

    /// Prefix length p.
    pub prefix_length: usize, 
}

impl PrefixLookupTable {

    /// Create a new prefix lookup table containing only the interval of the
    /// empty string.
    #[allow(clippy::single_range_in_vec_init)] // Clippy false positive. It's actually intended like this
    pub fn new_empty(n_sets_in_sbwt: usize) -> PrefixLookupTable {
        Self{ranges: vec![0..n_sets_in_sbwt], prefix_length: 0}
    }

    /// Create a new prefix lookup table by searching all DNA strings of length `prefix_length`
    /// in the given sbwt.
    pub fn new<SS: SubsetSeq>(sbwt: &SbwtIndex<SS>, prefix_length: usize) -> PrefixLookupTable {
        let mut pmer = vec![0u8; prefix_length];
        let mut ranges = vec![0..0; num::pow(4_usize, prefix_length)];
        for x in 0..num::pow(4, prefix_length) as u64{
            pmer.clear();

            // Construct the p-mer string
            for i in 0..prefix_length {
                let char_idx = (x >> (2*(prefix_length - 1 - i))) & 0x3;
                let c = DNA_ALPHABET[char_idx as usize];
                pmer.push(c);
            }

            if let Some(range) = sbwt.search(&pmer) {
                ranges[x as usize] = range;
            } // Else left as 0..0
        }
        PrefixLookupTable{ranges, prefix_length}
    }

    /// Look up the colex interval of the prefix. 
    pub fn lookup(&self, prefix: &[u8]) -> std::ops::Range<usize> {
        assert!(prefix.len() == self.prefix_length);
        let mut table_idx = 0_usize;
        for (i, c) in prefix.iter().rev().enumerate() {
            let char_idx = ACGT_TO_0123[*c as usize];
            if char_idx == 255 {
                return 0..0; // Not a DNA character
            }
            table_idx |= ((char_idx as u64) << (2*i)) as usize;
        }
        self.ranges[table_idx].clone()
    }

    /// Write the lookup table to the given writer.
    /// The lookup table can be then later loaded with [PrefixLookupTable::load].
    /// Returns number of bytes written. 
    pub fn serialize<W: Write>(&self, out: &mut W) -> std::io::Result<usize> {
        let mut n_written = 0_usize;
        n_written += util::write_bytes(out, &(self.prefix_length as u64).to_le_bytes())?;
        n_written += util::write_bytes(out, &(self.ranges.len() as u64).to_le_bytes())?;
        for range in self.ranges.iter(){
            n_written += util::write_bytes(out, &(range.start as u64).to_le_bytes())?;
            n_written += util::write_bytes(out, &(range.end as u64).to_le_bytes())?;
        }
        Ok(n_written)
    }

    /// Loads a a prefix lookup table that was previosly serialized with [PrefixLookupTable::serialize].
    pub fn load<R: Read>(input: &mut R) -> std::io::Result<Self> {

        let prefix_length = byteorder::ReadBytesExt::read_u64::<LittleEndian>(input).unwrap() as usize;
        let ranges_len = byteorder::ReadBytesExt::read_u64::<LittleEndian>(input).unwrap() as usize;

        let mut ranges = vec![0..0; ranges_len];
        for range in ranges.iter_mut(){
            let start = byteorder::ReadBytesExt::read_u64::<LittleEndian>(input).unwrap() as usize; 
            let end = byteorder::ReadBytesExt::read_u64::<LittleEndian>(input).unwrap() as usize; 
            *range = start..end;
        }

        Ok(Self{ranges, prefix_length})
    }
}

/// The labels of one column of the SBWT matrix, one per node, as the column inversion of
/// [SbwtIndex::mark_k_minus_1_mers] stores them.
trait ColumnLabels<SS: SubsetSeq>: Clone + Send + Sync {
    fn last_column(sbwt: &SbwtIndex<SS>) -> Self;
    fn push_forward(sbwt: &SbwtIndex<SS>, labels_in: &Self, labels_out: &mut Self, n_threads: usize);
    fn label(&self, i: usize) -> usize;
}

/// A byte per node, the character itself.
impl<SS: SubsetSeq> ColumnLabels<SS> for Vec<u8> where SbwtIndex<SS>: Sync {
    fn last_column(sbwt: &SbwtIndex<SS>) -> Self { sbwt.build_last_column() }
    fn push_forward(sbwt: &SbwtIndex<SS>, labels_in: &Self, labels_out: &mut Self, n_threads: usize) {
        sbwt.push_all_labels_forward(labels_in, labels_out, n_threads)
    }
    fn label(&self, i: usize) -> usize { self[i] as usize }
}

/// 3 bits per node: 0 for the dollar, and 1 to 4 for A, C, G and T.
impl<SS: SubsetSeq> ColumnLabels<SS> for CompactIntVector<3> where SbwtIndex<SS>: Sync {
    fn last_column(sbwt: &SbwtIndex<SS>) -> Self { sbwt.build_last_column_compact() }
    fn push_forward(sbwt: &SbwtIndex<SS>, labels_in: &Self, labels_out: &mut Self, n_threads: usize) {
        sbwt.push_all_labels_forward_compact(labels_in, labels_out, n_threads)
    }
    fn label(&self, i: usize) -> usize { self.get(i) }
}

/// Whether the reverse complements of the k-mers of an index are in it too, as recorded in the
/// index ([SbwtIndex::rev_comp_property]) and saved in its file. Queries search the forward
/// orientation of each k-mer on a [RevCompProperty::Closed] or [RevCompProperty::Unknown] index,
/// and both orientations on a [RevCompProperty::Disjoint] one.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum RevCompProperty {
    /// Nothing is known: the k-mers are those of the input, in its orientation (e.g. an index built
    /// without reverse complements, or loaded from a file without a property).
    #[default]
    Unknown,
    /// The reverse complement of every k-mer of the index is in the index too (e.g. an index built
    /// with the reverse complements added).
    Closed,
    /// Exactly one k-mer of every pair of a k-mer and its reverse complement is in the index, in
    /// either orientation (a one-orientation index). A k-mer that is its own reverse complement
    /// (possible for even k) is there once.
    Disjoint,
}

/// The counts of [SbwtIndex::count_reverse_complements].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RevCompCounts {
    /// The k-mers of the index (dummy nodes not counted).
    pub n_kmers_checked: usize,
    /// The k-mers whose reverse complement is in the index too, a k-mer that is its own reverse
    /// complement not counted.
    pub n_rc_present: usize,
    /// The k-mers that are their own reverse complement (only for even k).
    pub n_palindromes: usize,
    /// One of the k-mers counted in `n_rc_present`, if any.
    pub first_present: Option<Vec<u8>>,
}

impl RevCompCounts {
    /// The property that the counts show: Closed if every k-mer's reverse complement is in the
    /// index, else Disjoint if none is (palindromes aside), else Unknown.
    pub fn property(&self) -> RevCompProperty {
        if self.n_rc_present + self.n_palindromes == self.n_kmers_checked {
            RevCompProperty::Closed
        } else if self.n_rc_present == 0 {
            RevCompProperty::Disjoint
        } else {
            RevCompProperty::Unknown
        }
    }
}

// When the check of SbwtIndex::check_reverse_complements may stop.
#[derive(Clone, Copy, PartialEq, Eq)]
enum CheckStop {
    Never,
    AtFirstPresent, // a k-mer whose reverse complement is in the index (not Disjoint)
    WhenUnknown,    // such a k-mer and one whose reverse complement is not (neither Closed nor Disjoint)
}

// The state that the threads of the check share: the visited (claimed) nodes, when to stop, and
// the suffix group marks for the lookups, if given.
struct CheckShared<'a> {
    visited: Vec<std::sync::atomic::AtomicU64>,
    stop_at: CheckStop,
    stop: std::sync::atomic::AtomicBool,
    present_seen: std::sync::atomic::AtomicBool,
    absent_seen: std::sync::atomic::AtomicBool,
    sufgroups: Option<&'a Sufgroups>,
}

// The number of times the check handed branches to other threads (for a test).
#[cfg(test)]
static CHECK_SPLITS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

// The state of one thread of the check: its walk (the path to the current node, the pending
// branches as (node, length of the path to its parent, edge character)), the current branch-free
// segment of the path whose windows are k-mers of the index, and the reverse complements of the
// finished segments, looked up when they reach FLUSH_CHARS.
#[derive(Default)]
struct CheckWorker {
    path: Vec<u8>,
    stack: Vec<(usize, usize, u8)>,
    set: Vec<u8>,
    segment: Option<(usize, usize)>, // [start, end) in path
    concat: Vec<u8>,
    ends: Vec<usize>,
    n_checked: usize,
    n_present: usize,
    n_palindromes: usize,
    first_present: Option<Vec<u8>>,
    search_s: f64,
}

impl CheckWorker {
    const FLUSH_CHARS: usize = 1 << 20;

    // Visits node v, with the path to it in self.path. A node whose k-mer is known (the path has
    // at least k characters), or any node of the tree that the root reaches, is claimed; it is not
    // visited if another walk has claimed it. A node whose k-mer is not known yet is passed
    // unless claimed. Returns whether the walk goes on to its children.
    fn visit(&mut self, v: usize, from_root: bool, k: usize, shared: &CheckShared) -> bool {
        use std::sync::atomic::Ordering;
        let bit = 1_u64 << (v % 64);
        let word = &shared.visited[v / 64];
        if self.path.len() >= k || from_root {
            if word.fetch_or(bit, Ordering::Relaxed) & bit != 0 {
                return false;
            }
            if self.path.len() >= k {
                self.extend_segment(k);
            }
            true
        } else {
            word.load(Ordering::Relaxed) & bit == 0
        }
    }

    // The k-mer at the end of the path is one of the index: extends the current segment by it,
    // or starts a segment with it.
    fn extend_segment(&mut self, k: usize) {
        let end = self.path.len();
        self.segment = match self.segment {
            Some((start, e)) if e + 1 == end => Some((start, end)),
            None => Some((end - k, end)),
            Some(_) => unreachable!("a segment not closed before the path changed"),
        };
    }

    // Before the path is cut to `plen` characters: the current segment ends unless the next node
    // continues it.
    fn close_segment_unless_extended<SS: SubsetSeq>(&mut self, plen: usize, sbwt: &SbwtIndex<SS>, shared: &CheckShared) {
        if matches!(self.segment, Some((_, e)) if e != plen) {
            self.close_segment(sbwt, shared);
        }
    }

    fn close_segment<SS: SubsetSeq>(&mut self, sbwt: &SbwtIndex<SS>, shared: &CheckShared) {
        if let Some((start, end)) = self.segment.take() {
            self.n_checked += end - start - sbwt.k() + 1;
            let from = self.concat.len();
            self.concat.extend_from_slice(&self.path[start..end]);
            crate::util::reverse_complement_in_place(&mut self.concat[from..]);
            self.ends.push(self.concat.len());
            if self.concat.len() >= Self::FLUSH_CHARS {
                self.flush(sbwt, shared);
            }
        }
    }

    fn push_children<SS: SubsetSeq>(&mut self, v: usize, sbwt: &SbwtIndex<SS>) {
        self.set.clear();
        sbwt.sbwt.append_set_to_buf(v, &mut self.set);
        for &c in self.set.iter() {
            let w = sbwt.lf_step(v, c as usize);
            sbwt.prefetch_lf_step(w, 0); // Its set is read when it is visited
            self.stack.push((w, self.path.len(), DNA_ALPHABET[c as usize]));
        }
    }

    // Looks up the collected reverse complements. A window found is the reverse complement of a
    // k-mer of the index that is in the index too (a palindrome if it equals that k-mer); a window
    // not found is that of a k-mer whose reverse complement is not in the index.
    fn flush<SS: SubsetSeq>(&mut self, sbwt: &SbwtIndex<SS>, shared: &CheckShared) {
        use std::sync::atomic::Ordering;
        if self.ends.is_empty() {
            return;
        }
        let k = sbwt.k();
        let mut queries = Vec::<&[u8]>::with_capacity(self.ends.len());
        let mut begin = 0;
        for &end in &self.ends {
            queries.push(&self.concat[begin..end]);
            begin = end;
        }
        let t = std::time::Instant::now();
        let results = match shared.sufgroups {
            // Forward only, whatever the recorded property (KmerLookupIndex::new would take it)
            Some(sufgroups) => KmerLookupIndex { sbwt, sufgroups, canonical: false, n: sbwt.n_sets(), k }.streaming_search(&queries),
            None => sbwt.lookup_kmers(&queries, false),
        };
        self.search_s += t.elapsed().as_secs_f64();
        let (mut present, mut absent) = (false, false);
        for (q, r) in queries.iter().zip(results.iter()) {
            for (j, found) in r.iter().enumerate() {
                let Some(_) = found else {
                    absent = true;
                    continue;
                };
                let window = &q[j..j + k];
                // The window is rc(x) for the k-mer x of the index; compared with x = rc(window)
                // from the outside in
                let mut order = std::cmp::Ordering::Equal;
                for i in 0..k {
                    let c = complement(window[k - 1 - i]);
                    if window[i] != c {
                        order = window[i].cmp(&c);
                        break;
                    }
                }
                if order == std::cmp::Ordering::Equal {
                    self.n_palindromes += 1;
                    continue;
                }
                self.n_present += 1;
                present = true;
                if self.first_present.is_none() {
                    let mut kmer = window.to_vec();
                    crate::util::reverse_complement_in_place(&mut kmer);
                    self.first_present = Some(kmer);
                }
            }
        }
        if present {
            shared.present_seen.store(true, Ordering::Relaxed);
        }
        if absent {
            shared.absent_seen.store(true, Ordering::Relaxed);
        }
        let stop = match shared.stop_at {
            CheckStop::Never => false,
            CheckStop::AtFirstPresent => shared.present_seen.load(Ordering::Relaxed),
            CheckStop::WhenUnknown => shared.present_seen.load(Ordering::Relaxed) && shared.absent_seen.load(Ordering::Relaxed),
        };
        if stop {
            shared.stop.store(true, Ordering::Relaxed);
        }
        self.concat.clear();
        self.ends.clear();
    }
}

// The state of one thread of SbwtIndex::visit_kmer_pieces_par: its walk (as CheckWorker), the
// current piece [start, end) of the path and the sets of its k-mers, and the caller's state.
#[derive(Default)]
struct WalkWorker<T> {
    path: Vec<u8>,
    stack: Vec<(usize, usize, u8)>,
    set: Vec<u8>,
    piece: Option<(usize, usize)>,
    piece_sets: Vec<usize>,
    state: T,
}

impl<T> WalkWorker<T> {
    // As CheckWorker::visit, with the visited bits given; a node whose k-mer is known extends the
    // current piece.
    fn visit(&mut self, v: usize, from_root: bool, k: usize, visited: &[std::sync::atomic::AtomicU64]) -> bool {
        use std::sync::atomic::Ordering;
        let bit = 1_u64 << (v % 64);
        let word = &visited[v / 64];
        if self.path.len() >= k || from_root {
            if word.fetch_or(bit, Ordering::Relaxed) & bit != 0 {
                return false;
            }
            if self.path.len() >= k {
                let end = self.path.len();
                self.piece = match self.piece {
                    Some((start, e)) if e + 1 == end => Some((start, end)),
                    None => Some((end - k, end)),
                    Some(_) => unreachable!("a piece not closed before the path changed"),
                };
                self.piece_sets.push(v);
            }
            true
        } else {
            word.load(Ordering::Relaxed) & bit == 0
        }
    }

    fn close_piece<F: Fn(&mut T, &[usize], &[u8])>(&mut self, f: &F) {
        if let Some((start, end)) = self.piece.take() {
            f(&mut self.state, &self.piece_sets, &self.path[start..end]);
            self.piece_sets.clear();
        }
    }

    fn push_children<SS: SubsetSeq>(&mut self, v: usize, sbwt: &SbwtIndex<SS>) {
        self.set.clear();
        sbwt.sbwt.append_set_to_buf(v, &mut self.set);
        for &c in self.set.iter() {
            let w = sbwt.lf_step(v, c as usize);
            sbwt.prefetch_lf_step(w, 0); // Its set is read when it is visited
            self.stack.push((w, self.path.len(), DNA_ALPHABET[c as usize]));
        }
    }
}

fn complement(c: u8) -> u8 {
    match c {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        c => c,
    }
}

/// For tests: the pieces of `seqs` whose k-mers are one orientation of the k-mers of `seqs`. A
/// window is cut out if it has other characters than ACGT, or if its reverse complement is another
/// k-mer of `seqs` and is smaller (in the order of ASCII strings) than it; each maximal run of the
/// other windows is one piece (brute force, with a set of all k-mers).
#[cfg(test)]
pub(crate) fn one_orientation_pieces(seqs: &[Vec<u8>], k: usize) -> Vec<Vec<u8>> {
    let acgt = |w: &[u8]| w.iter().all(|c| matches!(c, b'A' | b'C' | b'G' | b'T'));
    let all: std::collections::HashSet<&[u8]> = seqs.iter().flat_map(|s| s.windows(k)).filter(|w| acgt(w)).collect();
    let mut pieces = vec![];
    for seq in seqs {
        let mut run_start = None; // The first window of the current run
        for i in 0..=seq.len().saturating_sub(k) {
            let kept = i + k <= seq.len() && acgt(&seq[i..i + k]) && {
                let mut r = seq[i..i + k].to_vec();
                crate::util::reverse_complement_in_place(&mut r);
                !(all.contains(r.as_slice()) && r.as_slice() < &seq[i..i + k])
            };
            match (kept, run_start) {
                (true, None) => run_start = Some(i),
                (false, Some(s)) => { pieces.push(seq[s..i - 1 + k].to_vec()); run_start = None; }
                _ => {}
            }
        }
        if let Some(s) = run_start {
            pieces.push(seq[s..].to_vec());
        }
    }
    pieces
}

#[cfg(test)]
mod tests {

    

    use crate::builder::BitPackedKmerSortingMem;
    use super::*;

    // search_wave_from_len agrees with search_from, and the characters it consumes are where
    // the search fails.
    fn check_search_wave<SS: SubsetSeq + Send, const B: usize>(sbwt: &SbwtIndex<SS>, patterns: &[Vec<u8>]) {
        for chunk in patterns.chunks_exact(B) {
            let batch: [&[u8]; B] = std::array::from_fn(|q| chunk[q].as_slice());
            let full = std::array::from_fn(|_| 0..sbwt.n_sets());
            let with_len = sbwt.search_wave_from_len(full, &batch);
            for q in 0..B {
                let expected = sbwt.search_from(0..sbwt.n_sets(), batch[q]);
                match &with_len[q] {
                    Ok(interval) => assert_eq!(Some(interval.clone()), expected, "{}", String::from_utf8_lossy(batch[q])),
                    Err(n) => {
                        assert!(expected.is_none(), "{}", String::from_utf8_lossy(batch[q]));
                        assert!(*n >= 1);
                        // The first n characters are not found, the first n - 1 are
                        assert!(sbwt.search_from(0..sbwt.n_sets(), &batch[q][..*n]).is_none());
                        assert!(sbwt.search_from(0..sbwt.n_sets(), &batch[q][..*n - 1]).is_some());
                    }
                }
            }
        }
        // An empty starting interval consumes nothing
        let batch: [&[u8]; B] = std::array::from_fn(|q| patterns[q].as_slice());
        let empty = std::array::from_fn(|_| 0..0);
        assert!(sbwt.search_wave_from_len(empty, &batch).iter().all(|r| *r == Err(0)));
    }

    #[test]
    fn search_wave_from_len_matches_search_from() {
        use crate::{SubsetInterleavedMatrix, SubsetCorrectionSets};
        let seqs: Vec<Vec<u8>> = (0..6_u64).map(|i| crate::util::gen_random_dna_string(200 + 31 * i as usize, 77 + i)).collect();
        for len in [5, 9, 31] { // Shorter and longer than the lookup table (8)
            let k = 31;
            let (matrix, _) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true).run();
            // Patterns found (substrings of the input), random, and with an N
            let mut patterns: Vec<Vec<u8>> = vec![];
            for (i, seq) in seqs.iter().enumerate() {
                for start in (0..seq.len() - len).step_by(7) {
                    patterns.push(seq[start..start + len].to_vec());
                }
                patterns.push(crate::util::gen_random_dna_string(len, 1000 + i as u64));
                let mut with_n = seq[..len].to_vec();
                with_n[len / 2] = b'N';
                patterns.push(with_n);
            }
            while patterns.len() % 64 != 0 {
                patterns.push(crate::util::gen_random_dna_string(len, patterns.len() as u64));
            }
            let interleaved = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true)
                .subset_seq::<SubsetInterleavedMatrix>().run().0;
            let correction_sets = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true)
                .subset_seq::<SubsetCorrectionSets>().run().0;
            check_search_wave::<_, 1>(&matrix, &patterns);
            check_search_wave::<_, 16>(&matrix, &patterns); // The default wave (32 slots, waves of 16)
            check_search_wave::<_, 32>(&matrix, &patterns);
            check_search_wave::<_, 64>(&matrix, &patterns);
            check_search_wave::<_, 16>(&interleaved, &patterns);
            check_search_wave::<_, 16>(&correction_sets, &patterns);
        }
    }

    #[allow(non_snake_case)]
    fn ACGT_to_0123(c: u8) -> u8 {
        match c {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => panic!("Invalid DNA character {} ", c as char),
        }
    }

    fn encode(s: &str) -> Vec<u8> {
        s.as_bytes()
            .iter()
            .map(|c| ACGT_to_0123(*c))
            .collect::<Vec<u8>>()
    }
    
    #[test_log::test]
    #[allow(non_snake_case)]
    fn doc_example() {
        // The example used in the documentation page for SbwtIndex.
        let seqs: Vec<&[u8]> = vec![b"TGTTTG", b"TTGCTAT", b"ACGTAGTATAT", b"TGTAAA"]; 
        let (sbwt, _) = BitPackedKmerSortingMem::new_from_slices(&seqs, 4).run();
        let mut doc_sbwt = vec![vec![b'A',b'T'], vec![b'C'], vec![], vec![b'A'], vec![b'T'], vec![b'T'], vec![b'A',b'G',b'T'], vec![], vec![], vec![b'G'], vec![b'T'], vec![b'T'], vec![b'T'], vec![b'T'], vec![b'C'], vec![b'G'], vec![b'A'], vec![], vec![], vec![b'A'], vec![b'A'], vec![b'A'], vec![b'A',b'T'], vec![b'T'], vec![b'G']];

        // ACGT to 0123
        for set in doc_sbwt.iter_mut() {
            for c in set.iter_mut(){
                *c = sbwt.char_idx(*c) as u8;
            }
        }
        let computed_sbwt: Vec<Vec<u8>> = (0..sbwt.n_sets()).map(|i| sbwt.sbwt.access(i)).collect();
        assert_eq!(doc_sbwt, computed_sbwt);
    }

    #[test_log::test]
    #[allow(non_snake_case)]
    fn LCS_paper_example() {

        let seqs: Vec<&[u8]> = vec![b"AGGTAAA", b"ACAGGTAGGAAAGGAAAGT"];

        let (mut sbwt, _) = BitPackedKmerSortingMem::new_from_slices(&seqs, 4).run();

        assert_eq!(sbwt.sbwt.len(), 18);

        assert_eq!(sbwt.sbwt.access(0), encode("A")); //   $$$$
        assert_eq!(sbwt.sbwt.access(1), encode("C")); //   $$$A
        assert_eq!(sbwt.sbwt.access(2), encode("G")); //   GAAA
        assert_eq!(sbwt.sbwt.access(3), encode("")); //    TAAA
        assert_eq!(sbwt.sbwt.access(4), encode("A")); //   GGAA
        assert_eq!(sbwt.sbwt.access(5), encode("A")); //   GTAA
        assert_eq!(sbwt.sbwt.access(6), encode("G")); //   $ACA
        assert_eq!(sbwt.sbwt.access(7), encode("A")); //   AGGA
        assert_eq!(sbwt.sbwt.access(8), encode("AG")); //  GGTA
        assert_eq!(sbwt.sbwt.access(9), encode("A")); //   $$AC
        assert_eq!(sbwt.sbwt.access(10), encode("GT")); // AAAG
        assert_eq!(sbwt.sbwt.access(11), encode("G")); //  ACAG
        assert_eq!(sbwt.sbwt.access(12), encode("G")); //  GTAG
        assert_eq!(sbwt.sbwt.access(13), encode("AT")); // AAGG
        assert_eq!(sbwt.sbwt.access(14), encode("")); //   CAGG
        assert_eq!(sbwt.sbwt.access(15), encode("")); //   TAGG
        assert_eq!(sbwt.sbwt.access(16), encode("")); //   AAGT
        assert_eq!(sbwt.sbwt.access(17), encode("A")); //  AGGT

        let true_padded_spectrum: Vec<&[u8]> = vec![b"$$$$", b"$$$A", b"GAAA", b"TAAA", b"GGAA", b"GTAA", b"$ACA", b"AGGA", b"GGTA", b"$$AC", b"AAAG", b"ACAG", b"GTAG", b"AAGG", b"CAGG", b"TAGG", b"AAGT", b"AGGT"];

        let reconstructed_padded_spectrum = sbwt.reconstruct_padded_spectrum(3);
        sbwt.sbwt.build_select();
        #[allow(clippy::needless_range_loop)]
        for i in 0..18 {
            eprintln!("{} {}",i, String::from_utf8_lossy(&sbwt.access_kmer(i)));
            assert_eq!(sbwt.access_kmer(i), true_padded_spectrum[i]);
            assert_eq!(&reconstructed_padded_spectrum[i*sbwt.k..(i+1)*sbwt.k], true_padded_spectrum[i]);
        }


        assert_eq!(sbwt.search(b""), Some(0..18));
        assert_eq!(sbwt.search(b"AGG"), Some(13..16));
        assert_eq!(sbwt.search(b"AAGT"), Some(16..17));

        // Test prefix looup table
        let two_mers = [b"AA", b"AC", b"AG", b"AT", b"CA", b"CC", b"CG", b"CT", b"GA", b"GC", b"GG", b"GT", b"TA", b"TC", b"TG", b"TT"];
        let lut = PrefixLookupTable::new(&sbwt, 2);
        for two_mer in two_mers {
            let I1 = match sbwt.search(two_mer){
                Some(I) => I,
                None => 0..0
            };
            let I2 = lut.lookup(two_mer);
            assert_eq!(I1, I2);
        }
    }

    // lf_step_interval and lf_step_interval_shared give lf_step at both ends of the interval, for
    // every interval of the search of every k-mer of some sequences; prefetching first must not
    // change anything.
    #[test]
    fn lf_step_interval_matches_lf_step() {
        let seqs: &[&[u8]] = &[b"ACGTTGCAAGGCTTACGATCGATCGGATCCATGCATGCATTAGCAGTTGACCATGGCATTACGG", b"TTGACCATGGCATTACGGATACGATTAGCAAAACCCGGGTTT"];
        let (sbwt, _) = BitPackedKmerSortingMem::new_from_slices(seqs, 5).add_rev_comp(true).run();
        for seq in seqs {
            for start in 0..seq.len() {
                let mut interval = 0..sbwt.n_sets();
                for &ch in &seq[start..(start + 8).min(seq.len())] {
                    let c = sbwt.char_idx(ch);
                    sbwt.prefetch_lf_step(interval.start, c);
                    sbwt.prefetch_lf_step_interval(&interval, c);
                    let expected = sbwt.lf_step(interval.start, c)..sbwt.lf_step(interval.end, c);
                    assert_eq!(sbwt.lf_step_interval(&interval, c), expected);
                    assert_eq!(sbwt.lf_step_interval_shared(&interval, c), expected);
                    interval = expected;
                }
            }
        }
    }

    #[test]
    fn serialize_and_load() {
        let seqs: Vec<&[u8]> = vec![b"AGGTAAA", b"ACAGGTAGGAAAGGAAAGT"];

        let (sbwt, _) = BitPackedKmerSortingMem::new_from_slices(&seqs, 4).run();

        let mut buf = Vec::<u8>::new();
        sbwt.serialize(&mut buf).unwrap();
        let sbwt2 = SbwtIndex::<SubsetMatrix>::load(&mut buf.as_slice()).unwrap();

        assert_eq!(sbwt, sbwt2);
    }

    #[test]
    #[allow(non_snake_case)]
    fn non_ACGT(){
        let seqs: Vec<&[u8]> = vec![b"AGGTAAA", b"ACAGGTAGGANAAGGAAAGT"];           
        //..................................................^...................

        let (sbwt, _) = BitPackedKmerSortingMem::new_from_slices(&seqs, 4).run();

        let mut buf = Vec::<u8>::new();
        sbwt.serialize(&mut buf).unwrap();
        let sbwt2 = SbwtIndex::<SubsetMatrix>::load(&mut buf.as_slice()).unwrap();

        assert_eq!(sbwt, sbwt2);
    }

    #[test]
    fn from_subset_seq() {
        let seqs: Vec<&[u8]> = vec![b"AGGTAAA", b"ACAGGTAGGAAAGGAAAGT"];
        let (sbwt_index, _) = BitPackedKmerSortingMem::new_from_slices(&seqs, 4).run();
        let ss = sbwt_index.sbwt().clone();
        let sbwt_index2 = SbwtIndex::<SubsetMatrix>::from_subset_seq(ss, sbwt_index.n_sets(), sbwt_index.k(), sbwt_index.prefix_lookup_table.prefix_length);

        let kmers1 = sbwt_index.reconstruct_padded_spectrum(3);
        let kmers2 = sbwt_index2.reconstruct_padded_spectrum(3);
        assert_eq!(kmers1, kmers2);

    }

    // https://stackoverflow.com/questions/52987181/how-can-i-convert-a-hex-string-to-a-u8-slice
    pub fn decode_hex(s: &str) -> Result<Vec<u8>, std::num::ParseIntError> {
        (0..s.len())
            .step_by(3)
            .map(|i| u8::from_str_radix(&s[i..i + 2], 16))
            .collect()
    }


    #[test]
    fn from_cpp_plain_matrix() {

        // C++ SBWT of {ACACTG, GCACTAA}
        // Built with ./build/bin/sbwt build -i small.fna -k 3 -p 2 -o small.sbwt

        let data_hex = concat!(
        "0c 00 00 00 00 00 00 00 70 6c 61 69 6e 2d 6d 61 ",
        "74 72 69 78 04 00 00 00 00 00 00 00 76 30 2e 31 ",
        "0a 00 00 00 00 00 00 00 70 02 00 00 00 00 00 00 ",
        "0a 00 00 00 00 00 00 00 84 00 00 00 00 00 00 00 ",
        "0a 00 00 00 00 00 00 00 01 02 00 00 00 00 00 00 ",
        "0a 00 00 00 00 00 00 00 20 00 00 00 00 00 00 00 ",
        "80 00 00 00 00 00 00 00 00 00 00 00 00 00 00 00 ",
        "00 00 00 00 00 00 00 00 80 00 00 00 00 00 00 00 ",
        "00 00 00 00 00 00 00 00 00 00 00 00 00 00 00 00 ",
        "80 00 00 00 00 00 00 00 00 00 00 00 00 00 00 00 ",
        "00 00 00 00 00 00 00 00 80 00 00 00 00 00 00 00 ",
        "00 00 00 00 00 00 00 00 00 00 00 00 00 00 00 00 ",
        "0a 00 00 00 00 00 00 00 f7 03 00 00 00 00 00 00 ",
        "20 00 00 00 00 00 00 00 01 00 00 00 00 00 00 00 ",
        "05 00 00 00 00 00 00 00 07 00 00 00 00 00 00 00 ",
        "09 00 00 00 00 00 00 00 00 01 00 00 00 00 00 00 ",
        "01 00 00 00 00 00 00 00 01 00 00 00 00 00 00 00 ",
        "02 00 00 00 00 00 00 00 03 00 00 00 00 00 00 00 ",
        "ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ",
        "04 00 00 00 00 00 00 00 04 00 00 00 00 00 00 00 ",
        "05 00 00 00 00 00 00 00 05 00 00 00 00 00 00 00 ",
        "ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ",
        "06 00 00 00 00 00 00 00 06 00 00 00 00 00 00 00 ",
        "ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ",
        "ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ",
        "ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ",
        "ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ",
        "08 00 00 00 00 00 00 00 08 00 00 00 00 00 00 00 ",
        "ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ",
        "09 00 00 00 00 00 00 00 09 00 00 00 00 00 00 00 ",
        "ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ",
        "ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ff ",
        "02 00 00 00 00 00 00 00 0a 00 00 00 00 00 00 00 ",
        "07 00 00 00 00 00 00 00 03 00 00 00 00 00 00 00");

        let data = decode_hex(data_hex).unwrap();

        let cpp_sbwt = load_from_cpp_plain_matrix_format(&mut std::io::Cursor::new(&data)).unwrap();

        let (rust_sbwt, _lcs) = BitPackedKmerSortingMem::new_from_slices(&[b"ACACTG", b"GCACTAA"], 3).precalc_length(2).run();

        assert_eq!(cpp_sbwt, rust_sbwt);

        // Check also that the loading works when the plain-matrix type id is not present.

        let data_without_type_id = &data[20..]; // Skip 8 bytes of (u64 length of type id string) + 12 bytes of "plain-matrix"
        let cpp_sbwt2 = load_from_cpp_plain_matrix_format(&mut std::io::Cursor::new(data_without_type_id)).unwrap();

        assert_eq!(cpp_sbwt2, rust_sbwt);

    }

    #[test]
    fn test_push_all_labels_forward() {

        // We need a big enough input so that the work splitting in the compact version
        // of push_labels_forward has more than one independent piece.
        let input_seq = crate::util::gen_random_dna_string(2000, 1234);

        let (sbwt, _) = BitPackedKmerSortingMem::new_from_slices(&vec![input_seq.as_slice()].as_slice(), 5).run();

        let mut in_labels = crate::util::gen_random_dna_string(sbwt.n_sets(), 1234);
        in_labels[100] = b'$'; // Put in a dollar in the middle for fun

        let mut out_labels = vec![0_u8; sbwt.n_sets()];
        sbwt.push_all_labels_forward(&in_labels, out_labels.as_mut_slice(), 3);

        // Correct labels for the random strings with seeds 1234 (input_seq) and 1234 (in_labels)
        let correct_out_labels = b"$CGGACTATTGTGAATTCCGCGGTCT$CCGAGGTGGTGCATACGCTGTGCACTTAGAGTATTACTGGTCCGCCATACGCCAGGTGCCAATTGGTACGCGGTACTAATGCGGCCGGACGTGCTATCTAATACTACGATAACAAGGCAAATGGTTTAAACATTGTGGTATAATTATCAATTGGTTCCGAGGTTGGGTTTCGCCAACTGTCCTCGAGCTAACCGAGTGTTTCGCTATGCAATTCCCGTTC$CCGAGGGTGGTGCTATACGCTGTGCCACTTAAATGTATTCTTGGTCCGGCCATAGGAGGTGCAATTGTACGGGTGACTATGCGCGCGGACGTTGCTATGCTATATCTCTGACTTAACAGGCAAATGTAAACATTGTGGTATAATATATCAGTTGGTTCCGGAGGTTGGGTGTTTCGCCAACTGTCTCGAGCGTAAACCGATGTTTCGGACTATTGTGCAATCGTGTTCT$CCGAGGGTGGTGCAATACGCTGTGCCACAGAATGTATTCTTGTCCGGCCATACGCCGAGGTCAATTGGTAGCGGTGACAATGCGCGCCGGACGTGCTAGCTTATCTACTGACTTACAAGAGCAAATGGTTTACTTGGTAAATAATCAATTGGTCCGGAGGTGGGTTCGCCAACTTCCTGACAAACCGATGTTCGGCTTTGGCAATTCCGCGGTTCT$CGAGGGTGTGCATATCGCTGTCCCTTAGATGATACTTGGCCGGCTACGCCGAGGTGCCATGGTACCGGTGTAATGCGCGCGGAGTTCTATCTAATACTACTGACTAACAAGAGCAAATGGTTAAACATTGTGGTATAATATATCAAGTTGGTCGGAGGTTGGGTGTTCCCAACTGTCCTCGGCGTAAACCGAGTGTT".to_vec();

        assert_eq!(out_labels, correct_out_labels);

        let mut in_labels_compact = CompactIntVector::<3>::new(in_labels.len());
        for (i, c) in in_labels.iter().enumerate() {
            let c2 = match c {
                b'$' => 0,
                b'A' => 1,
                b'C' => 2,
                b'G' => 3,
                b'T' => 4,
                _ => panic!("Should be impossible")
            };
            in_labels_compact.set(i,c2);
        }

        let mut out_labels_compact = CompactIntVector::<3>::new(in_labels_compact.len());
        sbwt.push_all_labels_forward_compact(&in_labels_compact, &mut out_labels_compact, 3);

        for i in 0..out_labels_compact.len() {
            let c = match out_labels_compact.get(i) {
                0 => b'$',
                1 => b'A',
                2 => b'C',
                3 => b'G',
                4 => b'T',
                _ => panic!("Should be impossible")
            };
            assert_eq!(c, correct_out_labels[i]);
        }
    }

    // The distinct k-mers of `seqs` (windows of A, C, G, T only), with their reverse complements if
    // `rc`.
    fn input_kmers(seqs: &[Vec<u8>], k: usize, rc: bool) -> std::collections::BTreeSet<Vec<u8>> {
        let mut set = std::collections::BTreeSet::new();
        for seq in seqs {
            for w in seq.windows(k).filter(|w| w.iter().all(|c| b"ACGT".contains(c))) {
                set.insert(w.to_vec());
                if rc {
                    let mut r = w.to_vec();
                    crate::util::reverse_complement_in_place(&mut r);
                    set.insert(r);
                }
            }
        }
        set
    }

    // Linear and circular sequences (the end overlapping the start by k - 1, so that the root does
    // not reach their k-mers), short cycles (a homopolymer, a dinucleotide repeat), several
    // sequences, an N; and many related sequences (mutated copies of a few, some reverse
    // complemented pieces), whose walks branch often enough to be split between threads.
    fn visit_test_inputs(k: usize, seed: u64) -> Vec<(&'static str, Vec<Vec<u8>>)> {
        let circular = |mut s: Vec<u8>| { let head = s[..k - 1].to_vec(); s.extend(head); s };
        let random = |len: usize, seed: u64| crate::util::gen_random_dna_string(len, seed);
        let many = {
            use rand::{Rng, SeedableRng};
            let mut rng = rand::rngs::StdRng::seed_from_u64(seed);
            let bases: Vec<Vec<u8>> = (0..5).map(|i| random(300, seed + 10 + i)).collect();
            let mut seqs = vec![];
            for i in 0..400 {
                let mut s = bases[i % bases.len()].clone();
                for _ in 0..3 {
                    let p = rng.gen_range(0, s.len());
                    s[p] = b"ACGT"[rng.gen_range(0, 4)];
                }
                let a = rng.gen_range(0, s.len() - k);
                let b = rng.gen_range(a + k, s.len() + 1);
                let mut piece = s[a..b].to_vec();
                if i % 50 == 7 {
                    crate::util::reverse_complement_in_place(&mut piece);
                }
                seqs.push(piece);
            }
            seqs.push(circular(random(500, seed + 5)));
            seqs
        };
        vec![
            ("linear", vec![random(80, seed)]),
            ("circular", vec![circular(random(80, seed))]),
            ("circular and linear", vec![circular(random(70, seed + 1)), random(90, seed + 2), circular(random(40, seed + 3))]),
            ("homopolymer cycle", vec![vec![b'A'; k + 5]]),
            ("dinucleotide cycle", vec![b"AC".repeat(k + 3)]),
            ("with N", vec![{ let mut s = random(80, seed + 4); s[40] = b'N'; s }]),
            ("many related", many),
        ]
    }

    #[test]
    fn visit_all_kmers_visits_every_kmer_once() {
        use crate::SubsetInterleavedMatrix;
        for k in [3, 4, 5, 7, 21, 31, 33] {
            for rc in [false, true] {
                for (name, seqs) in visit_test_inputs(k, 100 + k as u64) {
                    let (sbwt, _) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(rc).run();
                    let mut visited = vec![];
                    sbwt.visit_all_kmers(|kmer| visited.push(kmer.to_vec()));
                    assert_eq!(visited.len(), sbwt.n_kmers(), "{}, k = {}, rc = {}", name, k, rc);
                    let visited_set: std::collections::BTreeSet<Vec<u8>> = visited.into_iter().collect();
                    assert_eq!(visited_set.len(), sbwt.n_kmers(), "a k-mer visited twice: {}, k = {}, rc = {}", name, k, rc);
                    assert_eq!(visited_set, input_kmers(&seqs, k, rc), "{}, k = {}, rc = {}", name, k, rc);
                    // The same on another subset sequence type
                    let interleaved = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(rc).subset_seq::<SubsetInterleavedMatrix>().run().0;
                    let mut n = 0;
                    interleaved.visit_all_kmers(|_| n += 1);
                    assert_eq!(n, interleaved.n_kmers());
                }
            }
        }
    }

    // count_reverse_complements, find_rev_comp_property and check_one_orientation against brute
    // force, on 1, 3 and 8 threads.
    #[test]
    fn count_reverse_complements_matches_brute_force() {
        use crate::SubsetInterleavedMatrix;
        for k in [3, 4, 5, 7, 21, 31, 32, 33] {
            for rc in [false, true] {
                for (name, seqs) in visit_test_inputs(k, 200 + k as u64) {
                    let (sbwt, _) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(rc).run();
                    let kmers = input_kmers(&seqs, k, rc);
                    let rc_of = |x: &Vec<u8>| { let mut r = x.clone(); crate::util::reverse_complement_in_place(&mut r); r };
                    // Brute force: the k-mers whose reverse complement is a different k-mer of the set, and the palindromes
                    let present: Vec<&Vec<u8>> = kmers.iter().filter(|x| { let r = rc_of(x); &&r != x && kmers.contains(&r) }).collect();
                    let palindromes = kmers.iter().filter(|x| rc_of(x) == **x).count();
                    let expected_property = if present.len() + palindromes == kmers.len() {
                        RevCompProperty::Closed
                    } else if present.is_empty() {
                        RevCompProperty::Disjoint
                    } else {
                        RevCompProperty::Unknown
                    };
                    if rc {
                        assert_eq!(expected_property, RevCompProperty::Closed);
                    }
                    let sufgroups = Sufgroups::from_sbwt(&sbwt, 2, false);
                    for n_threads in [1, 3, 8] {
                        let what = format!("{}, k = {}, rc = {}, {} threads", name, k, rc, n_threads);
                        let counts = sbwt.count_reverse_complements(n_threads, None);
                        // The same counts with the suffix group marks (first_present may be another k-mer)
                        let with_marks = sbwt.count_reverse_complements(n_threads, Some(&sufgroups));
                        assert_eq!(with_marks, RevCompCounts { first_present: with_marks.first_present.clone(), ..counts.clone() }, "{} (with the marks)", what);
                        assert_eq!(with_marks.first_present.is_some(), counts.first_present.is_some(), "{} (with the marks)", what);
                        assert_eq!(counts.n_kmers_checked, sbwt.n_kmers(), "{}", what);
                        assert_eq!(counts.n_rc_present, present.len(), "{}", what);
                        assert_eq!(counts.n_palindromes, palindromes, "{}", what);
                        assert_eq!(counts.property(), expected_property, "{}", what);
                        if let Some(x) = &counts.first_present {
                            assert!(present.contains(&x), "{}", what);
                        } else {
                            assert!(present.is_empty(), "{}", what);
                        }
                        assert_eq!(sbwt.find_rev_comp_property(n_threads, None), expected_property, "{}", what);
                        assert_eq!(sbwt.find_rev_comp_property(n_threads, Some(&sufgroups)), expected_property, "{} (with the marks)", what);
                        match sbwt.check_one_orientation(n_threads) {
                            Ok(()) => assert!(present.is_empty(), "{}", what),
                            Err(_) => assert!(!present.is_empty(), "{}", what),
                        }
                    }
                    if name == "many related" && k == 31 {
                        let before = CHECK_SPLITS.load(std::sync::atomic::Ordering::Relaxed);
                        sbwt.count_reverse_complements(8, None);
                        assert!(CHECK_SPLITS.load(std::sync::atomic::Ordering::Relaxed) > before, "the walk was never split, rc = {}", rc);
                    }
                    let interleaved = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(rc).subset_seq::<SubsetInterleavedMatrix>().run().0;
                    let counts = interleaved.count_reverse_complements(4, None);
                    assert_eq!((counts.n_kmers_checked, counts.n_rc_present, counts.n_palindromes), (interleaved.n_kmers(), present.len(), palindromes), "interleaved: {}, k = {}, rc = {}", name, k, rc);
                }
            }
        }
    }

    // lookup_ranges with and without the LCS array equals searching every k'-mer on its own, for
    // every k' from 1 to k (shorter and longer than the prefix lookup table); lookup_ranks equals
    // the k-mer lookups.
    #[test]
    fn lookup_ranges_match_search() {
        let seqs: Vec<Vec<u8>> = (0..5_u64).map(|i| crate::util::gen_random_dna_string(150 + 37 * i as usize, 91 + i)).collect();
        let mut queries: Vec<Vec<u8>> = seqs.iter().map(|s| s[10..120].to_vec()).collect();
        queries.push(crate::util::gen_random_dna_string(80, 5)); // Mostly not in the index
        let mut with_n = seqs[0][..60].to_vec();
        with_n[30] = b'N';
        queries.push(with_n);
        queries.push(b"ACG".to_vec());
        queries.push(Vec::new());
        let slices: Vec<&[u8]> = queries.iter().map(|q| q.as_slice()).collect();
        for k in [5, 12, 31] {
            for rc in [false, true] {
                let (sbwt, lcs) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(rc).build_lcs(true).run();
                let lcs = lcs.unwrap();
                for k_prime in 1..=k {
                    let expected: Vec<Vec<Option<std::ops::Range<usize>>>> = slices.iter().map(|q| q.windows(k_prime).map(|w| sbwt.search(w)).collect()).collect();
                    // windows() of a query shorter than k' gives nothing, as expected
                    assert_eq!(sbwt.lookup_ranges(&slices, k_prime, None), expected, "scratch k {} k' {} rc {}", k, k_prime, rc);
                    assert_eq!(sbwt.lookup_ranges(&slices, k_prime, Some(&lcs)), expected, "LCS k {} k' {} rc {}", k, k_prime, rc);
                }
                let ranks = sbwt.lookup_kmers(&slices, false);
                assert_eq!(sbwt.lookup_ranks(&slices, None), ranks);
                assert_eq!(sbwt.lookup_ranks(&slices, Some(&lcs)), ranks);
            }
        }
    }
    // visit_kmer_pieces_par gives every k-mer of the index exactly once, with its set: the same as
    // visit_all_kmers_with_sets, with and without reverse complements, with a circular sequence.
    #[test]
    fn visit_kmer_pieces_par_matches_serial_walk() {
        let k = 9;
        let mut seqs: Vec<Vec<u8>> = (0..20_u64).map(|i| crate::util::gen_random_dna_string(120 + 13 * i as usize, 900 + i)).collect();
        let circle = crate::util::gen_random_dna_string(40, 999);
        let mut circular = circle.clone();
        circular.extend_from_slice(&circle[..k]); // A circular sequence: every k-mer has a predecessor
        seqs.push(circular);
        for rc in [false, true] {
            let (sbwt, _) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(rc).run();
            let mut expected = Vec::new();
            sbwt.visit_all_kmers_with_sets(|v, x| expected.push((v, x.to_vec())));
            expected.sort();
            for n_threads in [1, 4] {
                let states: Vec<Vec<(usize, Vec<u8>)>> = sbwt.visit_kmer_pieces_par(n_threads, |state: &mut Vec<(usize, Vec<u8>)>, sets, seq| {
                    assert_eq!(seq.len() + 1, sets.len() + k);
                    for (j, &v) in sets.iter().enumerate() {
                        state.push((v, seq[j..j + k].to_vec()));
                    }
                });
                let mut got: Vec<(usize, Vec<u8>)> = states.into_iter().flatten().collect();
                got.sort();
                assert_eq!(got, expected, "rc {} threads {}", rc, n_threads);
            }
        }
    }
}
