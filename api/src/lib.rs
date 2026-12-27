//! # Introduction
//! 
//! This crate contains an implementation of the 
//! [SBWT data structure](`SbwtIndex<SubsetMatrix>`), as described in 
//! [Small Searchable k-Spectra via Subset Rank Queries on the Spectral Burrows-Wheeler Transform](https://epubs.siam.org/doi/abs/10.1137/1.9781611977714.20),
//! for the DNA alphabet ACGT. A CLI for the main features of the library can be found at [sbwt-rs-cli](https://github.com/jnalanko/sbwt-rs-cli).
//! The data structure uses a variant of the Burrows-Wheeler transform to compress a set of k-mers in way that allows fast lookup queries. 
//! If the input k-mers are consecutive k-mers from longer underlying sequences,
//! the default index takes typically around 5 bits per distinct k-mer, supporting k-mer lookup queries at a speed of around
//! 1 μs / k-mer on modern hardware.
//! 
//! Queries can be further sped up by using the [Longest common suffix array](LcsArray), (see [here](https://link.springer.com/chapter/10.1007/978-3-031-43980-3_1))
//! taking roughly log(k) bits of space per k-mer. The LCS array also enables the 
//! computation of [*k-bounded matching statistics*][streaming_index::MatchingStatisticsIndex::matching_statistics] 
//! and [*shortest frequency-bounded suffixes*][streaming_index::MatchingStatisticsIndex::shortest_freq_bound_suffixes]
//! (both described [here](https://www.biorxiv.org/content/10.1101/2024.02.19.580943v1)).
//! Two SBWTs can be combined with [set operations](#set-operations): the [union](merge), the
//! [intersection](intersect) and the [difference](difference)
//! (described [here](https://www.biorxiv.org/content/10.64898/2026.05.24.727514v1)).
//! Finally, the crate provides an [interface][dbg::Dbg] for traversing the node-centric de Bruijn graph
//! of the k-mers, and an interface for traversing the
//! [variable-order de Bruijn graph](#variable-order-de-bruijn-graphs).
//! 
//! # API Quick start 
//! 
//! ```
//! use sbwt::*;
//! use std::io::BufReader;
//! use std::io::BufWriter;
//! use std::fs::File;
//! use std::path::Path;
//! 
//! // Build the sbwt
//! let seqs: Vec<&[u8]> = vec![b"AACTGACTGATCGTCTTGACTCGTTTATCTACGGT", b"ACTGACAGCTCTGCGATGCGA"];
//! let seq_stream = sbwt::SliceSeqStream::new(seqs.as_slice());
//! let k = 6;
//! let (sbwt, lcs) = BitPackedKmerSortingDisk::new_from_slices(&seqs, k)
//!     .mem_gb(2)
//!     .dedup_batches(false)
//!     .temp_dir(Path::new("./temp"))
//!     .n_threads(4).build_lcs(true).add_rev_comp(true)
//!     .run();
//!
//! // Query a k-mer
//! let query_kmer = b"GACTCG";
//! if sbwt.search(query_kmer).is_some() {
//!     println!("{} is found", &String::from_utf8_lossy(query_kmer));
//! }
//!
//! // Query all k-mers of a longer query using k-bounded matching statistics
//! let lcs = lcs.unwrap(); // Ok because we used build_lcs(true)
//! let streaming_index = MatchingStatisticsIndex::new(&sbwt, &lcs);
//! let long_query = b"TGATACGTCTTAGTGACTCGTTT";
//! for (i, (len, range)) in streaming_index.matching_statistics_iter(long_query).enumerate() {
//!     // Kmer ending at long_query[i] exists iff len == k
//!     println!("Longest match ending at {} has length {} and colex range {:?}", i, len, range);
//! }
//!
//! // Write index to disk for later use
//! sbwt.serialize(&mut BufWriter::new(File::create("index.sbwt").unwrap())).unwrap();
//! lcs.serialize(&mut BufWriter::new(File::create("index.lcs").unwrap())).unwrap();
//! 
//! ```
//! 
//! # Reverse complements and input preprocessing
//! 
//! If your input is very large, you may want to preprocess it to remove duplicate k-mers reduce construction time, memory and disk space.
//! We recommend using a specialized tool such as
//! [GGCAT](https://github.com/algbio/ggcat/), 
//! [Cuttlefish](https://github.com/COMBINE-lab/cuttlefish) or 
//! [BCALM2](https://github.com/GATB/bcalm) for this purpose.
//! 
//! This crate considers a k-mer distinct from
//! its reverse complement. In the use case where a k-mer is considered equal to its reverse
//! complement, you need to either feed both directions to the index, or feed
//! just one direction but query each k-mer both ways. The former approach can be easily implemented by
//! [enabling reverse complements](builder::BitPackedKmerSortingMem::add_rev_comp) in the construction algorithm.
//! For the latter approach, we recommend using one of the unitig construction tools mentioned above 
//! to turn the data into canonical unitigs containing each k-mer in only one orientation. After this, it is
//! **very important** to [reorient the unitigs](optimize_unitig_orientation) to maintain a consistent orientation for neighboring k-mers
//! since as explained [here](#details-on-the-space-usage-of-the-index), each
//! k-mer without a direct predecessor increases the index size. Then build the index from the reoriented unitigs with
//! [one_orientation](builder::BitPackedKmerSortingMem::one_orientation) enabled: this checks that no k-mer is in the index in
//! both orientations. To reorient the sequences while they are streamed to the construction, wrap the stream in [SeqStreamWithOrientations].
//! On the command line, the same is done with `sbwt orient-unitigs` followed by `sbwt build --from-oriented-unitigs`.
//!
//! The payoff of this approach is up to two times smaller index size compared to indexing both orientations explicitly, with the drawback that now queries
//! need to be run in both orientations.
//! 
//! # De Bruijn graph operations
//! 
//! With the addition of two extra bitvectors, the data structure supports traversal on the node-centric de-Bruijn graph of the input k-mers. The set
//! of nodes is the set of distinct k-mers, and there is an edge from x to y iff x[1..k) = y[0..k-1).
//! The label of the edge is the last character of y. 
//! The graph is not aware of reverse complements, so if you want to traverse the bi-directed de Bruijn
//! graph that includes edges where one or both of the endpoints are reverse complemented, you need to take care of
//! that logic yourself. See [Dbg][`dbg::Dbg`] for the API.
//!
//! # Variable-order de Bruijn graphs
//!
//! An SBWT of order k also contains the de Bruijn graphs of all orders k' ≤ k. The
//! [VoDbg][`vodbg::VoDbg`] struct exposes them as a single *variable-order* de Bruijn graph, where the
//! order can be changed on the fly during a traversal in addition to the usual node-centric operations.
//! This requires the [LCS array](LcsArray), [select support](SbwtIndex::build_select), and a
//! previous/next smaller value structure. See the [vodbg] module for the API.
//!
//! # Set operations
//!
//! Two indexes of the same order k can be combined into an index of the [union](merge), the
//! [intersection](intersect) or the [difference](difference) of their k-mer sets, All three
//! start from a [MergeInterleaving], which can also be queried for
//! the sizes of the three sets without materializing the result index.
//! These operations are described in
//! [Fast Set Operations for Compact k-mer Sets](https://www.biorxiv.org/content/10.64898/2026.05.24.727514v1).
//!
//! # Construction algorithms
//!
//! The crate provides four construction algorithms:
//!
//! * [BitPackedKmerSortingDisk][`builder::BitPackedKmerSortingDisk`]: sorting of bit-packed k-mers
//!   using lots of temporary disk space. This is the lowest RAM option, but can be slow.
//! * [BitPackedKmerSortingMem][`builder::BitPackedKmerSortingMem`]: Sort all k-mers in memory.
//!   This is the fastest algorithm, but uses a lot of RAM.
//! * [BuildByBoundedSuffixSort][`builder::BuildByBoundedSuffixSort`]: Runs a k-bounded suffix sort with SIMD suffix comparison. Good for short and medium values of k (k < 1000).
//! * [BuildByLibsais][`builder::BuildByLibsais`]: builds from a suffix array of a concatenation of the input strings, computed with the libsais C-library. Only available
//!   when the optional `libsais` feature is enabled. The running time is O(n), independent of k. Good for very large values of k (k > 1000).
//!
//! The two bit-packed k-mer sorting algorithms stream the input and support k up to 256. The two
//! suffix-sorting algorithms instead hold the concatenation of the input sequences in memory, and have
//! no upper bound on k.
//!
//! # Index variants
//!
//! [SbwtIndex] is generic over any [SubsetSeq] implementation for the underlying SBWT subset sequece. Besides the default [SubsetMatrix], the crate also provides [SubsetCorrectionSets], described in a [recent preprint](https://www.biorxiv.org/content/10.64898/2026.03.16.712042v1), which takes roughly half the space of SubsetMatrix at the cost of being 4-5 times slower to query.
//!
//! # Details on the space usage of the index
//! 
//! The index exploits overlaps between k-mers to encode them in small space.
//! We say that a k-mer x is a *source k-mer* if it has no incoming edges in the
//! node-centric de Bruijn graph of the input k-mers S, that is, there does not
//! exist a k-mer y ∈ S such that y[1..k) = x[0..k-1).
//! The number of bits in [`SbwtIndex<SubsetMatrix>`] is 5(n + n') plus a small constant and [`SbwtIndex<SubsetCorrectionSets>`] is roughly 2.5(n + n') plus a small constant, 
//! where n is the number
//! of distinct k-mers in the dataset, and n' is the number of nodes in the trie
//! of all prefixes of length k-1 of all source k-mers (See [here](SbwtIndex#sbwt-graph) for more
//! details on the inner workings of the SBWT to understand what is going on). When the k-mers are from
//! biological sequences, and unitigs are [oriented consistently](optimize_unitig_orientation), the term n' is typically negligible, but if the k-mers
//! are for example a randomly sampled subset, then the benefit of overlaps is
//! lost, and the term n' dominates. In the worst case, n' can be up to n(k-1) + 1.
//! 
//! # Limitations
//! 
//! The implementation only supports the DNA alphabet ACGT. For best compression, the input k-mers
//! should originate from a longer underlying sequence so that sbwt is able to exploit the
//! overlaps for better compression. For non-overlapping k-mer sets, a simple hash table is likely
//! a better choice.
//!
//! # Citation
//!
//! If you use the SBWT in your research, please cite as follows:
//!
//! ```text
//! @inproceedings{alanko2023small,
//!   title={Small searchable k-spectra via subset rank queries on the spectral Burrows-Wheeler transform},
//!   author={Alanko, Jarno N and Puglisi, Simon J and Vuohtoniemi, Jaakko},
//!   booktitle={SIAM Conference on Applied and Computational Discrete Algorithms (ACDA23)},
//!   pages={225--236},
//!   year={2023},
//!   organization={SIAM}
//! }
//! ```
//!

// We're using standard upper-case names in string data structures, like SA and BWT
#![allow(non_snake_case)]

// String algorithms are often clearer with explicit indexing
#![allow(clippy::needless_range_loop)]

// Construction algorithms
mod bitpacked_kmer_sorting;
mod bitpacked_kmer_sorting_mem;
pub mod build_by_suffix_sorting;

mod tempfile;
mod util;
mod kmer;
mod compact_int_vector;

pub mod dbg;
pub mod vodbg;
pub mod benchmark;
pub mod sbwt_index_variant;

mod sdsl_compatibility;

mod sbwt;
pub use sbwt::*;

mod builder;
pub use builder::*;

mod streaming_index;
pub use streaming_index::{MatchingStatisticsIndex, LcsArray, MatchingStatisticsIterator, ContractLeft, ExtendRight};
#[allow(deprecated)]
pub use streaming_index::StreamingIndex;
mod kmer_lookup_index;
pub use kmer_lookup_index::{KmerLookupIndex, Sufgroups};
mod matching_statistics_bv;
pub use matching_statistics_bv::MatchingStatisticsBvIndex;
mod query_batch;
pub use query_batch::{QueryBatch, SeqRecordStream};
mod remove_revcomp;
pub use remove_revcomp::{RemoveRevComp, RemoveRevCompResult, RemoveRevCompStats};

mod revcomp_filter;
pub use revcomp_filter::{filter_to_one_orientation, RevCompFilterError};

mod subsetseq;
pub use subsetseq::*;

mod pred8_vs1;
mod pino;
mod quad_rank;
mod subset_correction_sets;
pub use subset_correction_sets::*;

mod interleaved_rank;
pub use interleaved_rank::SubsetInterleavedMatrix;

mod one_orientation;
pub use one_orientation::{select_one_orientation, OrientationSelectionStats};

mod set_operations;
pub use set_operations::{MergeInterleaving, ThreeWayInterleaving, result_k_minus_1_marks, merge, merge_without_cleanup, merge_with_removed_positions, intersect, intersect_with_removed_positions, difference, difference_with_removed_positions, filter, filter_with_removed_positions, found_in_either_orientation, canonical_intersect, canonical_difference, canonical_union_filter, canonical_union_rebuild};

mod atomic_bitmap;

pub use unitig_flipper::Orientation;
pub use util::reverse_complement_in_place;
pub use util::is_dna;
pub use util::VecSeqStream;
pub use util::SliceSeqStream;
pub use util::FastXReader;
pub use util::SeqStreamWithPossiblyRevComp;
pub use util::SeqStreamWithOrientations;

/// A stream of ASCII-encoded DNA-sequences. This is not necessarily a standard Rust iterator
/// because we want to support streaming sequences from disk, which is not possible
/// with a regular iterator due to lifetime constraints of the Iterator trait.
///
/// # Examples
/// Implementing SeqStream for a custom FastxStreamer class wrapping the FASTX parsers from
/// [needletail](https://docs.rs/needletail) and passing it to [BitPackedKmerSortingDisk::new]
/// using [BitPackedKmerSortingDisk::run]:
/// ```ignore
/// use needletail::Sequence;
/// use sbwt::BitPackedKmerSortingDisk;
///
/// struct FastxStreamer {
///     inner: Box<dyn needletail::parser::FastxReader>,
///     record: Vec<u8>
/// }
///
/// impl sbwt::SeqStream for FastxStreamer {
///     fn stream_next(&mut self) -> Option<&[u8]> {
///         let rec = self.inner.next();
///         match rec {
///             Some(Ok(seqrec)) => {
///                 // Remove newlines and non IUPAC characters
///                 let normalized = seqrec.normalize(true);
///                 self.record = normalized.as_ref().to_vec();
///                 Some(&self.record)
///             },
///             _ => None,
///         }
///    }
/// }
/// let infile = "sequence.fasta.gz";
/// let reader = FastxStreamer{inner: needletail::parse_fastx_file(infile).expect("valid path/file"), record: Vec::new()};
///
/// let (sbwt, lcs) = BitPackedKmerSortingDisk::new(reader, 31).n_threads(4).run();
/// ```
///
pub trait SeqStream{
    fn stream_next(&mut self) -> Option<&[u8]>;
}

// Convenience: Make Box<Seqstream> also be a SeqStream
impl<SS: SeqStream + ?Sized> SeqStream for Box<SS> {
    fn stream_next(&mut self) -> Option<&[u8]> {
        (**self).stream_next()
    }
}

pub(crate) struct UnitigFlipperSeqStreamWrapper<SS: SeqStream> {
    inner: SS,
}

impl<'a, SS: crate::SeqStream> unitig_flipper::SeqStream<'a> for UnitigFlipperSeqStreamWrapper<SS> {
    fn stream_next<'b>(&'b mut self) -> Option<&'b [u8]> where 'a : 'b {
        self.inner.stream_next() 
    }
}

pub(crate) struct JSeqIOSeqStreamWrapper {
    pub(crate) inner: jseqio::reader::DynamicFastXReader,
}

impl crate::SeqStream for JSeqIOSeqStreamWrapper {
    fn stream_next(&mut self) -> Option<&[u8]> {
        self.inner.read_next().unwrap().map(|rec| rec.seq)
    }
}


/// Given an iterator of canonical unitigs of the node-centric de Bruijn graph of order k, 
/// returns a vector of orientations, one for each sequence, aiming to
/// minimize the number of unitigs which do not have an incoming edge in the de Bruijn graph
/// of order k. Canonical unitigs means that each k-mer occur in only one orientation.
/// The input can be a [VecSeqStream], a [SliceSeqStream] or any struct implementing [SeqStream].
/// 
/// Usage example:
/// 
/// ```
/// let mut seqs: Vec<Vec<u8>> = vec![b"ACGTA".to_vec(), b"TAAGAT".to_vec(), b"CAGTC".to_vec()];
/// let mut stream = sbwt::VecSeqStream::new(&seqs);
/// let k = 4;
/// let orientations = sbwt::optimize_unitig_orientation(stream, k, 2); // 2 threads
/// for (i, &ori) in orientations.iter().enumerate(){
///     if ori == sbwt::Orientation::Reverse {
///         sbwt::reverse_complement_in_place(&mut seqs[i]);
///     }
/// }
/// ```
/// 
///
/// The sequences must consist of the characters ACGT only, and be at least k - 1 long: panics if a
/// sequence is too short, or if its first or last k - 1 characters have another character. Any
/// k >= 2 is supported.
///
/// The sequences are not kept in memory: the peak is about 70 bytes per sequence for k <= 33 and
/// about 110 for larger k, whatever the lengths of the sequences. This is a wrapper for
/// [unitig_flipper::optimize_unitig_orientation], also available on the command line as
/// `sbwt orient-unitigs`.
pub fn optimize_unitig_orientation<SS: crate::SeqStream>(input: SS, k: usize, n_threads: usize) -> Vec<Orientation> {
    unitig_flipper::optimize_unitig_orientation(UnitigFlipperSeqStreamWrapper { inner: input }, k, n_threads)
}
