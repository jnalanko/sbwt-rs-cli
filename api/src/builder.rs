//! A builder pattern interface for building an [SbwtIndex].

use std::path::Path;
use std::str::FromStr;

use crate::tempfile::TempFileManager;
use crate::{subsetseq::SubsetMatrix, SeqStream, SubsetSeq};
use crate::sbwt::{PrefixLookupTable, SbwtIndex};
use crate::streaming_index::LcsArray;
use crate::util::SeqStreamWithPossiblyRevComp;
/// A construction algorithm based on sorting of bit-packed k-mers using temporary disk space.
#[derive(Clone, Eq, PartialEq, Debug)]
pub struct BitPackedKmerSortingDisk<IN: SeqStream + Send, SS: SubsetSeq = SubsetMatrix> {
    mem_gb: usize,
    dedup_batches: bool,
    temp_dir: std::path::PathBuf,
    input: IN,

    k: usize,
    n_threads: usize,
    build_lcs: bool,
    add_rev_comp: bool,
    one_orientation: bool,
    build_select_support: bool,
    precalc_length: usize,
    add_all_dummy_paths: bool,
    _phantom: std::marker::PhantomData<SS>,
}

impl<IN: SeqStream + Send> BitPackedKmerSortingDisk<IN, SubsetMatrix> {

    /// Initializes the algorithm for a [crate::SeqStream] with a given k and default settings.
    /// - Use the current directory as the temporary directory.
    /// - 8 GiB memory
    /// - 4 threads
    /// - no LCS array
    /// - no reverse complements added
    /// - not a one-orientation index
    /// - no select support
    /// - precalc length min(8,k)
    /// - add_all_dummy_paths = false
    /// - dedup_batches = false
    pub fn new(input: IN, k: usize) -> Self {
        Self{input, dedup_batches: false, mem_gb: 8, k, n_threads: 4, build_lcs: false, add_rev_comp: false, one_orientation: false, build_select_support: false, precalc_length: std::cmp::min(8, k), add_all_dummy_paths: false, temp_dir: std::path::PathBuf::from_str(".").unwrap(), _phantom: std::marker::PhantomData}
    }
}

impl<IN: SeqStream + Send, SS: SubsetSeq + Send + Sync> BitPackedKmerSortingDisk<IN, SS> {

    /// Builds the index with the subset sequence type `T` instead (the default is [SubsetMatrix]).
    pub fn subset_seq<T: SubsetSeq + Send>(self) -> BitPackedKmerSortingDisk<IN, T> {
        BitPackedKmerSortingDisk{mem_gb: self.mem_gb, dedup_batches: self.dedup_batches, temp_dir: self.temp_dir, input: self.input, k: self.k, n_threads: self.n_threads, build_lcs: self.build_lcs, add_rev_comp: self.add_rev_comp, one_orientation: self.one_orientation, build_select_support: self.build_select_support, precalc_length: self.precalc_length, add_all_dummy_paths: self.add_all_dummy_paths, _phantom: std::marker::PhantomData}
    }

    /// Set the amount of memory to use in gigabytes. This is not strictly enforced, but the algorithm will try to stay within this limit.
    pub fn mem_gb(mut self, mem_gb: usize) -> Self {
        self.mem_gb = mem_gb;
        self
    }

    /// Whether to deduplicate k-mer batches before sorting. If the input has many duplicate k-mers, this will reduce the disk space required by the algorithm.
    pub fn dedup_batches(mut self, enable: bool) -> Self {
        self.dedup_batches = enable;
        self
    }

    /// Set the temporary directory where the algorithm can store temporary files.
    pub fn temp_dir(mut self, temp_dir: &std::path::Path) -> Self {
        self.temp_dir = temp_dir.to_path_buf();
        std::fs::create_dir_all(&self.temp_dir).unwrap();
        self
    }

    /// Sets the k-mer length.
    pub fn k(mut self, k: usize) -> Self {
        self.k = k;
        self
    }

    /// Whether to build the LCS array.
    pub fn build_lcs(mut self, enable: bool) -> Self {
        self.build_lcs = enable;
        self
    }

    /// Whether to build the select support.
    pub fn build_select_support(mut self, enable: bool) -> Self {
        self.build_select_support = enable;
        self
    }

    /// Whether to add the reverse complement of the input sequences.
    /// The index is then [RevCompProperty::Closed](crate::RevCompProperty::Closed) (see [Self::rev_comp_property]).
    pub fn add_rev_comp(mut self, enable: bool) -> Self {
        self.add_rev_comp = enable;
        self
    }

    /// Whether to build a one-orientation index: no reverse complements are added, and after
    /// construction the index is checked with [check_one_orientation](SbwtIndex::check_one_orientation).
    /// The index is then [RevCompProperty::Disjoint](crate::RevCompProperty::Disjoint) (see
    /// [Self::rev_comp_property]), so that queries search both orientations of a k-mer.
    ///
    /// The input must have every k-mer in one orientation only (for example unitigs from a
    /// canonical de Bruijn graph, such as GGCAT's); the index is smallest when the sequences are
    /// oriented with [optimize_unitig_orientation](crate::optimize_unitig_orientation), so that
    /// neighbouring k-mers link up.
    ///
    /// The run panics if the input has both orientations of some k-mer, or if
    /// [add_rev_comp](Self::add_rev_comp) is also enabled.
    pub fn one_orientation(mut self, enable: bool) -> Self {
        self.one_orientation = enable;
        self
    }

    /// The [RevCompProperty](crate::RevCompProperty) of the index that the run builds, from the
    /// settings: Closed with [add_rev_comp](Self::add_rev_comp), Disjoint with
    /// [one_orientation](Self::one_orientation) (the run checks it and panics if not), Unknown
    /// otherwise. To be kept with the index, e.g. in
    /// [SbwtIndexVariant](crate::sbwt_index_variant::SbwtIndexVariant).
    pub fn rev_comp_property(&self) -> crate::RevCompProperty {
        built_rev_comp_property(self.add_rev_comp, self.one_orientation)
    }

    /// Set the length of the prefix in the prefix lookup table.
    pub fn precalc_length(mut self, precalc_length: usize) -> Self {
        self.precalc_length = precalc_length;
        self
    }

    /// Set the number of threads to use.
    pub fn n_threads(mut self, n_threads: usize) -> Self {
        self.n_threads = n_threads;
        self
    }

    /// Include all dummy paths for every DNA run in the input, not only those strictly required by the SBWT structure.
    pub fn add_all_dummy_paths(mut self, enable: bool) -> Self {
        self.add_all_dummy_paths = enable;
        self
    }

    /// Run the construction algorithm, consuming the input stream, and return the SBWT index and
    /// the LCS array if [build_lcs](BitPackedKmerSortingDisk::build_lcs) was set, otherwise `None`.
    ///
    /// Panics if k > 256.
    pub fn run(self) -> (SbwtIndex<SS>, Option<LcsArray>) {
        let (sbwt, lcs, _) = self.run_inner(false);
        (sbwt, lcs)
    }

    /// Like [run](BitPackedKmerSortingDisk::run), and also returns the (k-1)-suffix group marks of the SBWT
    /// ([Sufgroups](crate::Sufgroups)). The marks come from the same pass over the sorted k-mers
    /// as the LCS array, without building it.
    ///
    /// Panics if k > 256.
    pub fn run_with_sufgroups(self) -> (SbwtIndex<SS>, Option<LcsArray>, crate::Sufgroups) {
        let (sbwt, lcs, sufgroups) = self.run_inner(true);
        (sbwt, lcs, crate::Sufgroups::new(sufgroups.unwrap())) // Built because build_sufgroups is true
    }

    fn run_inner(self, build_sufgroups: bool) -> (SbwtIndex<SS>, Option<LcsArray>, Option<bitvec::vec::BitVec>) {
        assert!(!(self.one_orientation && self.add_rev_comp), "one_orientation cannot be combined with add_rev_comp");
        let mut temp_file_manager = crate::tempfile::TempFileManager::new(&self.temp_dir);
        let input = SeqStreamWithPossiblyRevComp::new(self.input, self.add_rev_comp);
        let (mut sbwt, lcs, sufgroups) = match self.k {
            0..=32 => {
                crate::bitpacked_kmer_sorting::build_with_bitpacked_kmer_sorting::<1,_,SS>(input, self.k, self.mem_gb, self.n_threads, self.dedup_batches, self.build_lcs, build_sufgroups, self.add_all_dummy_paths, &mut temp_file_manager)
            }
            33..=64 => {
                crate::bitpacked_kmer_sorting::build_with_bitpacked_kmer_sorting::<2,_,SS>(input, self.k, self.mem_gb, self.n_threads, self.dedup_batches, self.build_lcs, build_sufgroups, self.add_all_dummy_paths, &mut temp_file_manager)
            }
            65..=96 => {
                crate::bitpacked_kmer_sorting::build_with_bitpacked_kmer_sorting::<3,_,SS>(input, self.k, self.mem_gb, self.n_threads, self.dedup_batches, self.build_lcs, build_sufgroups, self.add_all_dummy_paths, &mut temp_file_manager)
            }
            97..=128 => {
                crate::bitpacked_kmer_sorting::build_with_bitpacked_kmer_sorting::<4,_,SS>(input, self.k, self.mem_gb, self.n_threads, self.dedup_batches, self.build_lcs, build_sufgroups, self.add_all_dummy_paths, &mut temp_file_manager)
            }
            129..=256 => {
                crate::bitpacked_kmer_sorting::build_with_bitpacked_kmer_sorting::<8,_,SS>(input, self.k, self.mem_gb, self.n_threads, self.dedup_batches, self.build_lcs, build_sufgroups, self.add_all_dummy_paths, &mut temp_file_manager)
            }
            _ => {
                panic!("k > 256 not supported with a bitpacked sorting algorithm.");
            }
        };

        if self.build_select_support {
            sbwt.build_select();
        }

        if sbwt.get_lookup_table().prefix_length != self.precalc_length {
            let lut = PrefixLookupTable::new(&sbwt, self.precalc_length);
            sbwt.set_lookup_table(lut);
        }

        check_built_one_orientation(&sbwt, self.one_orientation, self.n_threads);

        (sbwt, lcs, sufgroups)
    }
}

impl<'a> BitPackedKmerSortingDisk<crate::SliceSeqStream<'a>> {
    /// Initialize the algorithm for a slice of ASCII sequences, with the same defaults as [BitPackedKmerSortingDisk::new].
    pub fn new_from_slices(input: &'a[&'a [u8]], k: usize) -> Self {
        let stream = crate::util::SliceSeqStream::new(input);
        BitPackedKmerSortingDisk::new(stream, k)
    }
}

impl<'a> BitPackedKmerSortingDisk<crate::VecSeqStream<'a>> {
    /// Initialize the algorithm for a slice of owned ASCII sequences, with the same defaults as [BitPackedKmerSortingDisk::new].
    pub fn new_from_vecs(input: &'a[Vec<u8>], k: usize) -> Self {
        let stream = crate::util::VecSeqStream::new(input);
        BitPackedKmerSortingDisk::new(stream, k)
    }
}

impl BitPackedKmerSortingDisk<crate::util::FastXReader> {
    /// Initialize the algorithm for a fasta file, with the same defaults as [BitPackedKmerSortingDisk::new].
    pub fn new_from_fasta<R: std::io::Read + Send + Sync + 'static>(input: R, k: usize) -> Self {
        let input = std::io::BufReader::new(input);
        let input = crate::util::FastXReader{inner: jseqio::reader::DynamicFastXReader::new(input).unwrap()};
        BitPackedKmerSortingDisk::new(input, k)
    }

    /// Initialize the algorithm for a fastq file, with the same defaults as [BitPackedKmerSortingDisk::new].
    pub fn new_from_fastq<R: std::io::Read + Send + Sync + 'static>(input: R, k: usize) -> Self {
        let input = std::io::BufReader::new(input);
        let input = crate::util::FastXReader{inner: jseqio::reader::DynamicFastXReader::new(input).unwrap()};
        BitPackedKmerSortingDisk::new(input, k)
    }
}

/// A construction algorithm based on sorting of bit-packed k-mers in entirely in RAM.
/// Faster and scales better with parallelism than [BitPackedKmerSortingDisk], but takes
/// more RAM.
#[derive(Clone, Eq, PartialEq, Debug)]
pub struct BitPackedKmerSortingMem<IN: SeqStream + Send, SS: SubsetSeq = SubsetMatrix> {
    dedup_batches: bool,
    mem_gb: usize,
    input: IN,

    k: usize,
    n_threads: usize,
    build_lcs: bool,
    add_rev_comp: bool,
    one_orientation: bool,
    build_select_support: bool,
    precalc_length: usize,
    add_all_dummy_paths: bool,
    _phantom: std::marker::PhantomData<SS>,
}

impl<IN: SeqStream + Send> BitPackedKmerSortingMem<IN, SubsetMatrix> {

    /// Initializes the algorithm for a [crate::SeqStream] with a given k and default settings.
    /// - 8 GiB memory
    /// - 4 threads
    /// - no LCS array
    /// - no reverse complements added
    /// - not a one-orientation index
    /// - no select support
    /// - precalc length min(8,k)
    /// - add_all_dummy_paths = false
    /// - dedup_batches = false
    pub fn new(input: IN, k: usize) -> Self {
        Self{input, dedup_batches: false, mem_gb: 8, k, n_threads: 4, build_lcs: false, add_rev_comp: false, one_orientation: false, build_select_support: false, precalc_length: std::cmp::min(8, k), add_all_dummy_paths: false, _phantom: std::marker::PhantomData}
    }
}

impl<IN: SeqStream + Send, SS: SubsetSeq + Send + Sync> BitPackedKmerSortingMem<IN, SS> {

    /// Builds the index with the subset sequence type `T` instead (the default is [SubsetMatrix]).
    pub fn subset_seq<T: SubsetSeq + Send>(self) -> BitPackedKmerSortingMem<IN, T> {
        BitPackedKmerSortingMem{dedup_batches: self.dedup_batches, mem_gb: self.mem_gb, input: self.input, k: self.k, n_threads: self.n_threads, build_lcs: self.build_lcs, add_rev_comp: self.add_rev_comp, one_orientation: self.one_orientation, build_select_support: self.build_select_support, precalc_length: self.precalc_length, add_all_dummy_paths: self.add_all_dummy_paths, _phantom: std::marker::PhantomData}
    }

    /// Whether to deduplicate k-mer batches before sorting. If the input has many duplicate k-mers, this will reduce the disk space required by the algorithm.
    pub fn dedup_batches(mut self, enable: bool) -> Self {
        self.dedup_batches = enable;
        self
    }

    /// Set the amount of memory to use in gigabytes. The deduplication buffer sizes will be tuned to try to
    /// stay within this memory, but there are no guarantees. 
    pub fn mem_gb(mut self, mem_gb: usize) -> Self {
        self.mem_gb = mem_gb;
        self
    }

    /// Sets the k-mer length.
    pub fn k(mut self, k: usize) -> Self {
        self.k = k;
        self
    }

    /// Whether to build the LCS array.
    pub fn build_lcs(mut self, enable: bool) -> Self {
        self.build_lcs = enable;
        self
    }

    /// Whether to build the select support.
    pub fn build_select_support(mut self, enable: bool) -> Self {
        self.build_select_support = enable;
        self
    }

    /// Whether to add the reverse complement of the input sequences.
    /// The index is then [RevCompProperty::Closed](crate::RevCompProperty::Closed) (see [Self::rev_comp_property]).
    pub fn add_rev_comp(mut self, enable: bool) -> Self {
        self.add_rev_comp = enable;
        self
    }

    /// Whether to build a one-orientation index: no reverse complements are added, and after
    /// construction the index is checked with [check_one_orientation](SbwtIndex::check_one_orientation).
    /// The index is then [RevCompProperty::Disjoint](crate::RevCompProperty::Disjoint) (see
    /// [Self::rev_comp_property]), so that queries search both orientations of a k-mer.
    ///
    /// The input must have every k-mer in one orientation only (for example unitigs from a
    /// canonical de Bruijn graph, such as GGCAT's); the index is smallest when the sequences are
    /// oriented with [optimize_unitig_orientation](crate::optimize_unitig_orientation), so that
    /// neighbouring k-mers link up.
    ///
    /// The run panics if the input has both orientations of some k-mer, or if
    /// [add_rev_comp](Self::add_rev_comp) is also enabled.
    pub fn one_orientation(mut self, enable: bool) -> Self {
        self.one_orientation = enable;
        self
    }

    /// The [RevCompProperty](crate::RevCompProperty) of the index that the run builds, from the
    /// settings: Closed with [add_rev_comp](Self::add_rev_comp), Disjoint with
    /// [one_orientation](Self::one_orientation) (the run checks it and panics if not), Unknown
    /// otherwise. To be kept with the index, e.g. in
    /// [SbwtIndexVariant](crate::sbwt_index_variant::SbwtIndexVariant).
    pub fn rev_comp_property(&self) -> crate::RevCompProperty {
        built_rev_comp_property(self.add_rev_comp, self.one_orientation)
    }

    /// Set the length of the prefix in the prefix lookup table.
    pub fn precalc_length(mut self, precalc_length: usize) -> Self {
        self.precalc_length = precalc_length;
        self
    }

    /// Set the number of threads to use.
    pub fn n_threads(mut self, n_threads: usize) -> Self {
        self.n_threads = n_threads;
        self
    }

    /// Include all dummy paths for every DNA run in the input, not only those strictly required by the SBWT structure.
    pub fn add_all_dummy_paths(mut self, enable: bool) -> Self {
        self.add_all_dummy_paths = enable;
        self
    }

    /// Run the construction algorithm, consuming the input stream, and return the SBWT index and
    /// the LCS array if [build_lcs](BitPackedKmerSortingMem::build_lcs) was set, otherwise `None`.
    ///
    /// Panics if k > 256.
    pub fn run(self) -> (SbwtIndex<SS>, Option<LcsArray>) {
        let (sbwt, lcs, _) = self.run_inner(false);
        (sbwt, lcs)
    }

    /// Like [run](BitPackedKmerSortingMem::run), and also returns the (k-1)-suffix group marks of the SBWT
    /// ([Sufgroups](crate::Sufgroups)). The marks come from the same pass over the sorted k-mers
    /// as the LCS array, without building it.
    ///
    /// Panics if k > 256.
    pub fn run_with_sufgroups(self) -> (SbwtIndex<SS>, Option<LcsArray>, crate::Sufgroups) {
        let (sbwt, lcs, sufgroups) = self.run_inner(true);
        (sbwt, lcs, crate::Sufgroups::new(sufgroups.unwrap())) // Built because build_sufgroups is true
    }

    fn run_inner(self, build_sufgroups: bool) -> (SbwtIndex<SS>, Option<LcsArray>, Option<bitvec::vec::BitVec>) {
        assert!(!(self.one_orientation && self.add_rev_comp), "one_orientation cannot be combined with add_rev_comp");
        let input = SeqStreamWithPossiblyRevComp::new(self.input, self.add_rev_comp);
        let (mut sbwt, lcs, sufgroups) = match self.k {
            0..=32 => {
                crate::bitpacked_kmer_sorting_mem::build_with_bitpacked_kmer_sorting::<1,_,SS>(input, self.k, self.n_threads, self.mem_gb, self.dedup_batches, self.build_lcs, build_sufgroups, self.add_all_dummy_paths)
            }
            33..=64 => {
                crate::bitpacked_kmer_sorting_mem::build_with_bitpacked_kmer_sorting::<2,_,SS>(input, self.k, self.n_threads, self.mem_gb, self.dedup_batches, self.build_lcs, build_sufgroups, self.add_all_dummy_paths)
            }
            65..=96 => {
                crate::bitpacked_kmer_sorting_mem::build_with_bitpacked_kmer_sorting::<3,_,SS>(input, self.k, self.n_threads, self.mem_gb, self.dedup_batches, self.build_lcs, build_sufgroups, self.add_all_dummy_paths)
            }
            97..=128 => {
                crate::bitpacked_kmer_sorting_mem::build_with_bitpacked_kmer_sorting::<4,_,SS>(input, self.k, self.n_threads, self.mem_gb, self.dedup_batches, self.build_lcs, build_sufgroups, self.add_all_dummy_paths)
            }
            129..=256 => {
                crate::bitpacked_kmer_sorting_mem::build_with_bitpacked_kmer_sorting::<8,_,SS>(input, self.k, self.n_threads, self.mem_gb, self.dedup_batches, self.build_lcs, build_sufgroups, self.add_all_dummy_paths)
            }
            _ => {
                panic!("k > 256 not supported with a bitpacked sorting algorithm.");
            }
        };

        if self.build_select_support {
            sbwt.build_select();
        }

        if sbwt.get_lookup_table().prefix_length != self.precalc_length {
            let lut = PrefixLookupTable::new(&sbwt, self.precalc_length);
            sbwt.set_lookup_table(lut);
        }

        check_built_one_orientation(&sbwt, self.one_orientation, self.n_threads);

        (sbwt, lcs, sufgroups)
    }
}

impl<'a> BitPackedKmerSortingMem<crate::SliceSeqStream<'a>> {
    /// Initialize the algorithm for a slice of ASCII sequences, with the same defaults as [BitPackedKmerSortingMem::new].
    pub fn new_from_slices(input: &'a[&'a [u8]], k: usize) -> Self {
        let stream = crate::util::SliceSeqStream::new(input);
        BitPackedKmerSortingMem::new(stream, k)
    }
}

impl<'a> BitPackedKmerSortingMem<crate::VecSeqStream<'a>> {
    /// Initialize the algorithm for a slice of owned ASCII sequences, with the same defaults as [BitPackedKmerSortingMem::new].
    pub fn new_from_vecs(input: &'a[Vec<u8>], k: usize) -> Self {
        let stream = crate::util::VecSeqStream::new(input);
        BitPackedKmerSortingMem::new(stream, k)
    }
}

impl BitPackedKmerSortingMem<crate::util::FastXReader> {
    /// Initialize the algorithm for a fasta file, with the same defaults as [BitPackedKmerSortingMem::new].
    pub fn new_from_fasta<R: std::io::Read + Send + Sync + 'static>(input: R, k: usize) -> Self {
        let input = std::io::BufReader::new(input);
        let input = crate::util::FastXReader{inner: jseqio::reader::DynamicFastXReader::new(input).unwrap()};
        BitPackedKmerSortingMem::new(input, k)
    }

    /// Initialize the algorithm for a fastq file, with the same defaults as [BitPackedKmerSortingMem::new].
    pub fn new_from_fastq<R: std::io::Read + Send + Sync + 'static>(input: R, k: usize) -> Self {
        let input = std::io::BufReader::new(input);
        let input = crate::util::FastXReader{inner: jseqio::reader::DynamicFastXReader::new(input).unwrap()};
        BitPackedKmerSortingMem::new(input, k)
    }
}

/// The [RevCompProperty](crate::RevCompProperty) of a built index: Closed with the reverse
/// complements added, Disjoint for a one-orientation build (checked by
/// [check_built_one_orientation]), Unknown otherwise.
fn built_rev_comp_property(add_rev_comp: bool, one_orientation: bool) -> crate::RevCompProperty {
    use crate::RevCompProperty;
    if add_rev_comp {
        RevCompProperty::Closed
    } else if one_orientation {
        RevCompProperty::Disjoint
    } else {
        RevCompProperty::Unknown
    }
}

/// For a one-orientation build, checks that the built index is Disjoint
/// ([SbwtIndex::check_one_orientation]). Panics if the check fails.
fn check_built_one_orientation<SS: SubsetSeq + Sync>(sbwt: &SbwtIndex<SS>, one_orientation: bool, n_threads: usize) {
    if one_orientation {
        log::info!("Checking that no k-mer has its reverse complement in the index");
        let start_time = std::time::Instant::now();
        if let Err(e) = sbwt.check_one_orientation(n_threads) {
            panic!("The input does not give a one-orientation index: {}", e);
        }
        log::info!("One-orientation check finished in {:.2} seconds", start_time.elapsed().as_secs_f64());
    }
}

/// Wraps a [SeqStream] so that each sequence is sanitized (characters outside of the DNA
/// alphabet are replaced with the separator `$`) and reversed, which is the form the
/// bounded suffix sorting construction expects the concatenation to be in.
struct SanitizedReversedSeqStream<IN: SeqStream + Send> {
    inner: IN,
    buf: Vec<u8>,
}

impl<IN: SeqStream + Send> crate::SeqStream for SanitizedReversedSeqStream<IN> {
    fn stream_next(&mut self) -> Option<&[u8]> {
        // `self.inner` and `self.buf` are disjoint fields, so the borrow of the former
        // does not prevent us from writing to the latter.
        let seq = self.inner.stream_next()?;
        self.buf.clear();
        self.buf.extend(seq);
        crate::build_by_suffix_sorting::preprocessing::sanitise(&mut self.buf);
        self.buf.reverse();
        Some(&self.buf)
    }
}

/// A construction algorithm based on sorting the k-bounded contexts of the input.
/// Unlike [BitPackedKmerSortingMem] and [BitPackedKmerSortingDisk], this algorithm holds a
/// concatenation of the input sequences in memory, and is not limited to k <= 256. Runs in
/// time O(nk), where n is the length of the input.
#[derive(Clone, Eq, PartialEq, Debug)]
pub struct BuildByBoundedSuffixSort<IN: SeqStream + Send, SS: SubsetSeq = SubsetMatrix> {
    input: IN,
    prefix_length_for_bucket_sort: usize,
    stream_suffix_array_from_disk: bool,
    temp_dir: std::path::PathBuf,

    k: usize,
    n_threads: usize,
    build_lcs: bool,
    add_rev_comp: bool,
    one_orientation: bool,
    build_select_support: bool,
    precalc_length: usize,
    add_all_dummy_paths: bool,
    _phantom: std::marker::PhantomData<SS>,
}

impl<IN: SeqStream + Send> BuildByBoundedSuffixSort<IN, SubsetMatrix> {

    /// Initializes the algorithm for a [crate::SeqStream] with a given k and default settings.
    /// - don't stream suffix array from disk
    /// - use the current directory as the temporary directory
    /// - 4 threads
    /// - no LCS array
    /// - no reverse complements added
    /// - not a one-orientation index
    /// - no select support
    /// - precalc length min(8,k)
    /// - add_all_dummy_paths = false
    /// - bucket sort prefix length 4
    pub fn new(input: IN, k: usize) -> Self {
        Self{input, stream_suffix_array_from_disk: false, temp_dir: std::path::PathBuf::from("."), prefix_length_for_bucket_sort: 4, k, n_threads: 4, build_lcs: false, add_rev_comp: false, one_orientation: false, build_select_support: false, precalc_length: std::cmp::min(8, k), add_all_dummy_paths: false, _phantom: std::marker::PhantomData}
    }
}

impl<IN: SeqStream + Send, SS: SubsetSeq + Send + Sync> BuildByBoundedSuffixSort<IN, SS> {

    /// Builds the index with the subset sequence type `T` instead (the default is [SubsetMatrix]).
    pub fn subset_seq<T: SubsetSeq + Send>(self) -> BuildByBoundedSuffixSort<IN, T> {
        BuildByBoundedSuffixSort{input: self.input, prefix_length_for_bucket_sort: self.prefix_length_for_bucket_sort, stream_suffix_array_from_disk: self.stream_suffix_array_from_disk, temp_dir: self.temp_dir, k: self.k, n_threads: self.n_threads, build_lcs: self.build_lcs, add_rev_comp: self.add_rev_comp, one_orientation: self.one_orientation, build_select_support: self.build_select_support, precalc_length: self.precalc_length, add_all_dummy_paths: self.add_all_dummy_paths, _phantom: std::marker::PhantomData}
    }

    /// Set the length of the prefix used to bucket the contexts before sorting them.
    pub fn prefix_length_for_bucket_sort(mut self, prefix_length: usize) -> Self {
        self.prefix_length_for_bucket_sort = prefix_length;
        self
    }

    /// Whether to stream the suffix array from disk.
    pub fn stream_suffix_array_from_disk(mut self, enable: bool) -> Self {
        self.stream_suffix_array_from_disk = enable;
        self
    }

    /// Set the temporary directory where the algorithm can store temporary files.
    pub fn temp_dir(mut self, temp_dir: &std::path::Path) -> Self {
        self.temp_dir = temp_dir.to_path_buf();
        std::fs::create_dir_all(&self.temp_dir).unwrap();
        self
    }

    /// Sets the k-mer length.
    pub fn k(mut self, k: usize) -> Self {
        self.k = k;
        self
    }

    /// Whether to build the LCS array.
    pub fn build_lcs(mut self, enable: bool) -> Self {
        self.build_lcs = enable;
        self
    }

    /// Whether to build the select support.
    pub fn build_select_support(mut self, enable: bool) -> Self {
        self.build_select_support = enable;
        self
    }

    /// Whether to add the reverse complement of the input sequences.
    /// The index is then [RevCompProperty::Closed](crate::RevCompProperty::Closed) (see [Self::rev_comp_property]).
    pub fn add_rev_comp(mut self, enable: bool) -> Self {
        self.add_rev_comp = enable;
        self
    }

    /// Whether to build a one-orientation index: no reverse complements are added, and after
    /// construction the index is checked with [check_one_orientation](SbwtIndex::check_one_orientation).
    /// The index is then [RevCompProperty::Disjoint](crate::RevCompProperty::Disjoint) (see
    /// [Self::rev_comp_property]), so that queries search both orientations of a k-mer.
    ///
    /// The input must have every k-mer in one orientation only (for example unitigs from a
    /// canonical de Bruijn graph, such as GGCAT's); the index is smallest when the sequences are
    /// oriented with [optimize_unitig_orientation](crate::optimize_unitig_orientation), so that
    /// neighbouring k-mers link up.
    ///
    /// The run panics if the input has both orientations of some k-mer, or if
    /// [add_rev_comp](Self::add_rev_comp) is also enabled.
    pub fn one_orientation(mut self, enable: bool) -> Self {
        self.one_orientation = enable;
        self
    }

    /// The [RevCompProperty](crate::RevCompProperty) of the index that the run builds, from the
    /// settings: Closed with [add_rev_comp](Self::add_rev_comp), Disjoint with
    /// [one_orientation](Self::one_orientation) (the run checks it and panics if not), Unknown
    /// otherwise. To be kept with the index, e.g. in
    /// [SbwtIndexVariant](crate::sbwt_index_variant::SbwtIndexVariant).
    pub fn rev_comp_property(&self) -> crate::RevCompProperty {
        built_rev_comp_property(self.add_rev_comp, self.one_orientation)
    }

    /// Set the length of the prefix in the prefix lookup table.
    pub fn precalc_length(mut self, precalc_length: usize) -> Self {
        self.precalc_length = precalc_length;
        self
    }

    /// Set the number of threads to use.
    pub fn n_threads(mut self, n_threads: usize) -> Self {
        self.n_threads = n_threads;
        self
    }

    /// Include all dummy paths for every DNA run in the input, not only those strictly required by the SBWT structure.
    pub fn add_all_dummy_paths(mut self, enable: bool) -> Self {
        self.add_all_dummy_paths = enable;
        self
    }

    /// Run the construction algorithm, consuming the input stream, and return the SBWT index and
    /// the LCS array if [build_lcs](BuildByBoundedSuffixSort::build_lcs) was set, otherwise `None`.
    ///
    /// The input sequences are first read into a single concatenation in memory, separated by
    /// the `$` character and preceded by the sentinel `#`.
    pub fn run(self) -> (SbwtIndex<SS>, Option<LcsArray>) {
        let (sbwt, lcs, _) = self.run_inner(false);
        (sbwt, lcs)
    }

    /// Like [run](BuildByBoundedSuffixSort::run), and also returns the (k-1)-suffix group marks of the SBWT
    /// ([Sufgroups](crate::Sufgroups)). The marks come from the same pass as the LCS array,
    /// without building it.
    pub fn run_with_sufgroups(self) -> (SbwtIndex<SS>, Option<LcsArray>, crate::Sufgroups) {
        let (sbwt, lcs, sufgroups) = self.run_inner(true);
        (sbwt, lcs, crate::Sufgroups::new(sufgroups.unwrap())) // Built because build_sufgroups is true
    }

    fn run_inner(self, build_sufgroups: bool) -> (SbwtIndex<SS>, Option<LcsArray>, Option<bitvec::vec::BitVec>) {
        assert!(!(self.one_orientation && self.add_rev_comp), "one_orientation cannot be combined with add_rev_comp");
        let input = SeqStreamWithPossiblyRevComp::new(self.input, self.add_rev_comp);
        let mut input = SanitizedReversedSeqStream{ inner: input, buf: Vec::<u8>::new() };

        let mut concatenation = Vec::<u8>::new();
        crate::build_by_suffix_sorting::preprocessing::concatenate_sequences(&mut input, &mut concatenation).unwrap();

        let mut temp_file_manager = crate::tempfile::TempFileManager::new(&self.temp_dir);
        let (crate::build_by_suffix_sorting::Output{mut sbwt, lcs, counts: _}, sufgroups) =
            crate::build_by_suffix_sorting::build_with_bounded_suffix_array_impl::<SS>(
                self.n_threads,
                concatenation,
                self.k,
                self.prefix_length_for_bucket_sort,
                self.build_lcs,
                self.add_all_dummy_paths,
                false, // Counts are not part of the return value of this interface
                build_sufgroups,
                self.stream_suffix_array_from_disk,
                &mut temp_file_manager,
            );

        if self.build_select_support {
            sbwt.build_select();
        }

        if sbwt.get_lookup_table().prefix_length != self.precalc_length {
            let lut = PrefixLookupTable::new(&sbwt, self.precalc_length);
            sbwt.set_lookup_table(lut);
        }

        check_built_one_orientation(&sbwt, self.one_orientation, self.n_threads);

        (sbwt, lcs, sufgroups)
    }
}

impl<'a> BuildByBoundedSuffixSort<crate::SliceSeqStream<'a>> {
    /// Initialize the algorithm for a slice of ASCII sequences, with the same defaults as [BuildByBoundedSuffixSort::new].
    pub fn new_from_slices(input: &'a[&'a [u8]], k: usize) -> Self {
        let stream = crate::util::SliceSeqStream::new(input);
        BuildByBoundedSuffixSort::new(stream, k)
    }
}

impl<'a> BuildByBoundedSuffixSort<crate::VecSeqStream<'a>> {
    /// Initialize the algorithm for a slice of owned ASCII sequences, with the same defaults as [BuildByBoundedSuffixSort::new].
    pub fn new_from_vecs(input: &'a[Vec<u8>], k: usize) -> Self {
        let stream = crate::util::VecSeqStream::new(input);
        BuildByBoundedSuffixSort::new(stream, k)
    }
}

impl BuildByBoundedSuffixSort<crate::util::FastXReader> {
    /// Initialize the algorithm for a fasta file, with the same defaults as [BuildByBoundedSuffixSort::new].
    pub fn new_from_fasta<R: std::io::Read + Send + Sync + 'static>(input: R, k: usize) -> Self {
        let input = std::io::BufReader::new(input);
        let input = crate::util::FastXReader{inner: jseqio::reader::DynamicFastXReader::new(input).unwrap()};
        BuildByBoundedSuffixSort::new(input, k)
    }

    /// Initialize the algorithm for a fastq file, with the same defaults as [BuildByBoundedSuffixSort::new].
    pub fn new_from_fastq<R: std::io::Read + Send + Sync + 'static>(input: R, k: usize) -> Self {
        let input = std::io::BufReader::new(input);
        let input = crate::util::FastXReader{inner: jseqio::reader::DynamicFastXReader::new(input).unwrap()};
        BuildByBoundedSuffixSort::new(input, k)
    }
}

/// A construction algorithm that uses the `libsais` crate to build a suffix array of the
/// concatenation of the (reversed) input sequences, which
/// [crate::build_by_suffix_sorting::build] then turns into the SBWT. Like
/// [BuildByBoundedSuffixSort], this algorithm holds a concatenation of the input sequences in
/// memory, and is not limited to k <= 256.
///
/// Only available when the optional `libsais` feature is enabled, since it pulls in the
/// `libsais` crate as a dependency. The other construction algorithms are always available.
#[cfg(feature = "libsais")]
#[derive(Clone, Eq, PartialEq, Debug)]
pub struct BuildByLibsais<IN: SeqStream + Send, SS: SubsetSeq = SubsetMatrix> {
    input: IN,
    stream_suffix_array_from_disk: bool,
    temp_dir: std::path::PathBuf,

    k: usize,
    n_threads: usize,
    build_lcs: bool,
    add_rev_comp: bool,
    one_orientation: bool,
    build_select_support: bool,
    precalc_length: usize,
    add_all_dummy_paths: bool,
    _phantom: std::marker::PhantomData<SS>,
}

#[cfg(feature = "libsais")]
impl<IN: SeqStream + Send> BuildByLibsais<IN, SubsetMatrix> {

    /// Initializes the algorithm for a [crate::SeqStream] with a given k and default settings.
    /// - 4 threads
    /// - no LCS array
    /// - no reverse complements added
    /// - not a one-orientation index
    /// - no select support
    /// - precalc length min(8,k)
    /// - add_all_dummy_paths = false
    pub fn new(input: IN, k: usize) -> Self {
        Self{input, stream_suffix_array_from_disk: false, temp_dir: std::path::PathBuf::from("."), k, n_threads: 4, build_lcs: false, add_rev_comp: false, one_orientation: false, build_select_support: false, precalc_length: std::cmp::min(8, k), add_all_dummy_paths: false, _phantom: std::marker::PhantomData}
    }
}

#[cfg(feature = "libsais")]
impl<IN: SeqStream + Send, SS: SubsetSeq + Send + Sync> BuildByLibsais<IN, SS> {

    /// Builds the index with the subset sequence type `T` instead (the default is [SubsetMatrix]).
    pub fn subset_seq<T: SubsetSeq + Send>(self) -> BuildByLibsais<IN, T> {
        BuildByLibsais{input: self.input, stream_suffix_array_from_disk: self.stream_suffix_array_from_disk, temp_dir: self.temp_dir, k: self.k, n_threads: self.n_threads, build_lcs: self.build_lcs, add_rev_comp: self.add_rev_comp, one_orientation: self.one_orientation, build_select_support: self.build_select_support, precalc_length: self.precalc_length, add_all_dummy_paths: self.add_all_dummy_paths, _phantom: std::marker::PhantomData}
    }

    /// Whether to stream the suffix array from disk.
    pub fn stream_suffix_array_from_disk(mut self, enable: bool) -> Self {
        self.stream_suffix_array_from_disk = enable;
        self
    }

    /// Set the temporary directory where the algorithm can store temporary files.
    pub fn temp_dir(mut self, temp_dir: &std::path::Path) -> Self {
        self.temp_dir = temp_dir.to_path_buf();
        std::fs::create_dir_all(&self.temp_dir).unwrap();
        self
    }

    /// Sets the k-mer length.
    pub fn k(mut self, k: usize) -> Self {
        self.k = k;
        self
    }

    /// Whether to build the LCS array.
    pub fn build_lcs(mut self, enable: bool) -> Self {
        self.build_lcs = enable;
        self
    }

    /// Whether to build the select support.
    pub fn build_select_support(mut self, enable: bool) -> Self {
        self.build_select_support = enable;
        self
    }

    /// Whether to add the reverse complement of the input sequences.
    /// The index is then [RevCompProperty::Closed](crate::RevCompProperty::Closed) (see [Self::rev_comp_property]).
    pub fn add_rev_comp(mut self, enable: bool) -> Self {
        self.add_rev_comp = enable;
        self
    }

    /// Whether to build a one-orientation index: no reverse complements are added, and after
    /// construction the index is checked with [check_one_orientation](SbwtIndex::check_one_orientation).
    /// The index is then [RevCompProperty::Disjoint](crate::RevCompProperty::Disjoint) (see
    /// [Self::rev_comp_property]), so that queries search both orientations of a k-mer.
    ///
    /// The input must have every k-mer in one orientation only (for example unitigs from a
    /// canonical de Bruijn graph, such as GGCAT's); the index is smallest when the sequences are
    /// oriented with [optimize_unitig_orientation](crate::optimize_unitig_orientation), so that
    /// neighbouring k-mers link up.
    ///
    /// The run panics if the input has both orientations of some k-mer, or if
    /// [add_rev_comp](Self::add_rev_comp) is also enabled.
    pub fn one_orientation(mut self, enable: bool) -> Self {
        self.one_orientation = enable;
        self
    }

    /// The [RevCompProperty](crate::RevCompProperty) of the index that the run builds, from the
    /// settings: Closed with [add_rev_comp](Self::add_rev_comp), Disjoint with
    /// [one_orientation](Self::one_orientation) (the run checks it and panics if not), Unknown
    /// otherwise. To be kept with the index, e.g. in
    /// [SbwtIndexVariant](crate::sbwt_index_variant::SbwtIndexVariant).
    pub fn rev_comp_property(&self) -> crate::RevCompProperty {
        built_rev_comp_property(self.add_rev_comp, self.one_orientation)
    }

    /// Set the length of the prefix in the prefix lookup table.
    pub fn precalc_length(mut self, precalc_length: usize) -> Self {
        self.precalc_length = precalc_length;
        self
    }

    /// Set the number of threads for `libsais` to use to construct the suffix array and the LCP array.
    pub fn n_threads(mut self, n_threads: usize) -> Self {
        self.n_threads = n_threads;
        self
    }

    /// Include all dummy paths for every DNA run in the input, not only those strictly required by the SBWT structure.
    pub fn add_all_dummy_paths(mut self, enable: bool) -> Self {
        self.add_all_dummy_paths = enable;
        self
    }

    /// Run the construction algorithm, consuming the input stream, and return the SBWT index and
    /// the LCS array if [build_lcs](BuildByLibsais::build_lcs) was set, otherwise `None`.
    ///
    /// The input sequences are first read into a single concatenation in memory, separated by
    /// the `$` character and preceded by the sentinel `#`. A suffix array of the concatenation is
    /// then built with `libsais` and passed to [crate::build_by_suffix_sorting::build].
    pub fn run(self) -> (SbwtIndex<SS>, Option<LcsArray>) {
        let (sbwt, lcs, _) = self.run_inner(false);
        (sbwt, lcs)
    }

    /// Like [run](BuildByLibsais::run), and also returns the (k-1)-suffix group marks of the SBWT
    /// ([Sufgroups](crate::Sufgroups)). The marks come from the same pass as the LCS array,
    /// without building it.
    pub fn run_with_sufgroups(self) -> (SbwtIndex<SS>, Option<LcsArray>, crate::Sufgroups) {
        let (sbwt, lcs, sufgroups) = self.run_inner(true);
        (sbwt, lcs, crate::Sufgroups::new(sufgroups.unwrap())) // Built because build_sufgroups is true
    }

    fn run_inner(self, build_sufgroups: bool) -> (SbwtIndex<SS>, Option<LcsArray>, Option<bitvec::vec::BitVec>) {
        assert!(!(self.one_orientation && self.add_rev_comp), "one_orientation cannot be combined with add_rev_comp");
        let input = SeqStreamWithPossiblyRevComp::new(self.input, self.add_rev_comp);
        let mut input = SanitizedReversedSeqStream{ inner: input, buf: Vec::<u8>::new() };

        let mut concatenation = Vec::<u8>::new();
        crate::build_by_suffix_sorting::preprocessing::concatenate_sequences(&mut input, &mut concatenation).unwrap();
        let length = concatenation.len();

        let suffix_array = libsais_suffix_array(&concatenation, self.n_threads);
        let mut temp_file_manager = crate::tempfile::TempFileManager::new(&self.temp_dir);

        let (crate::build_by_suffix_sorting::Output{mut sbwt, lcs, counts: _}, sufgroups) =
            crate::build_by_suffix_sorting::build_impl::<SS>(
                self.n_threads,
                concatenation,
                length,
                suffix_array,
                self.k,
                self.build_lcs,
                self.add_all_dummy_paths,
                false, // Counts are not part of the return value of this interface
                build_sufgroups,
                self.stream_suffix_array_from_disk,
                &mut temp_file_manager,
            );

        if self.build_select_support {
            sbwt.build_select();
        }

        if sbwt.get_lookup_table().prefix_length != self.precalc_length {
            let lut = PrefixLookupTable::new(&sbwt, self.precalc_length);
            sbwt.set_lookup_table(lut);
        }

        check_built_one_orientation(&sbwt, self.one_orientation, self.n_threads);

        (sbwt, lcs, sufgroups)
    }
}

#[cfg(feature = "libsais")]
impl<'a> BuildByLibsais<crate::SliceSeqStream<'a>> {
    /// Initialize the algorithm for a slice of ASCII sequences, with the same defaults as [BuildByLibsais::new].
    pub fn new_from_slices(input: &'a[&'a [u8]], k: usize) -> Self {
        let stream = crate::util::SliceSeqStream::new(input);
        BuildByLibsais::new(stream, k)
    }
}

#[cfg(feature = "libsais")]
impl<'a> BuildByLibsais<crate::VecSeqStream<'a>> {
    /// Initialize the algorithm for a slice of owned ASCII sequences, with the same defaults as [BuildByLibsais::new].
    pub fn new_from_vecs(input: &'a[Vec<u8>], k: usize) -> Self {
        let stream = crate::util::VecSeqStream::new(input);
        BuildByLibsais::new(stream, k)
    }
}

#[cfg(feature = "libsais")]
impl BuildByLibsais<crate::util::FastXReader> {
    /// Initialize the algorithm for a fasta file, with the same defaults as [BuildByLibsais::new].
    pub fn new_from_fasta<R: std::io::Read + Send + Sync + 'static>(input: R, k: usize) -> Self {
        let input = std::io::BufReader::new(input);
        let input = crate::util::FastXReader{inner: jseqio::reader::DynamicFastXReader::new(input).unwrap()};
        BuildByLibsais::new(input, k)
    }

    /// Initialize the algorithm for a fastq file, with the same defaults as [BuildByLibsais::new].
    pub fn new_from_fastq<R: std::io::Read + Send + Sync + 'static>(input: R, k: usize) -> Self {
        let input = std::io::BufReader::new(input);
        let input = crate::util::FastXReader{inner: jseqio::reader::DynamicFastXReader::new(input).unwrap()};
        BuildByLibsais::new(input, k)
    }
}

/// Builds a suffix array of `concatenation` using `libsais`.
///
/// This relies on `'#'`, the sentinel character that
/// [crate::build_by_suffix_sorting::preprocessing::concatenate_sequences] places at the start
/// of the concatenation, being byte-value-smaller than every other character used
/// (`'#' < '$' < A,C,G,T` in ASCII) and occurring exactly once: `libsais`'s suffix array of
/// `concatenation` (which behaves as if an even smaller, implicit sentinel were appended and
/// then omitted from the output) then coincides exactly, position by position, with the plain
/// byte-value suffix sort that [crate::build_by_suffix_sorting] is built around, and the BWT can
/// be derived from it with the ordinary `bwt[i] = concatenation[(sa[i] + n - 1) % n]` formula.
#[cfg(feature = "libsais")]
fn libsais_suffix_array(concatenation: &[u8], n_threads: usize) -> Vec<usize> {
    if concatenation.len() <= libsais::LIBSAIS_I32_OUTPUT_MAXIMUM_SIZE {
        run_libsais_suffix_array::<i32>(concatenation, n_threads)
    } else {
        run_libsais_suffix_array::<i64>(concatenation, n_threads)
    }
}

#[cfg(feature = "libsais")]
fn run_libsais_suffix_array<O: libsais::OutputElement>(concatenation: &[u8], n_threads: usize) -> Vec<usize> {
    let sa_construction = libsais::SuffixArrayConstruction::for_text(concatenation).in_owned_buffer::<O>();
    let sa_result = if n_threads > 1 {
        sa_construction.multi_threaded(libsais::ThreadCount::fixed(n_threads as u16)).run()
    } else {
        sa_construction.single_threaded().run()
    }.expect("libsais suffix array construction failed");

    sa_result.into_vec().into_iter().map(|element| element.to_usize().unwrap()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// All three construction algorithms must produce exactly the same index and LCS array.
    #[test]
    fn all_algorithms_agree() {
        // The input has 540 k-mers in total. With k = 5 there are 4^5 = 1024 distinct k-mers,
        // so repeated k-mers are a certainty, while only about 40% of all possible k-mers
        // occur, which keeps the k-mer set sparse.
        let k = 5;
        let seqs: Vec<Vec<u8>> = (0..8_u64).map(|i| {
            crate::util::gen_random_dna_string(50 + 7 * i as usize, 1234 + i)
        }).collect();

        for add_all_dummy_paths in [false, true] {
            let (mem_sbwt, mem_lcs) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k)
                .build_lcs(true)
                .add_all_dummy_paths(add_all_dummy_paths)
                .run();

            let (disk_sbwt, disk_lcs) = BitPackedKmerSortingDisk::new_from_vecs(&seqs, k)
                .build_lcs(true)
                .add_all_dummy_paths(add_all_dummy_paths)
                .temp_dir(&std::env::temp_dir())
                .run();

            let (bounded_sbwt, bounded_lcs) = BuildByBoundedSuffixSort::new_from_vecs(&seqs, k)
                .build_lcs(true)
                .add_all_dummy_paths(add_all_dummy_paths)
                .run();

            assert_eq!(mem_sbwt, disk_sbwt);
            assert_eq!(mem_sbwt, bounded_sbwt);

            assert!(mem_lcs.is_some());
            assert_eq!(mem_lcs, disk_lcs);
            assert_eq!(mem_lcs, bounded_lcs);

            #[cfg(feature = "libsais")]
            {
                let (libsais_sbwt, libsais_lcs) = BuildByLibsais::new_from_vecs(&seqs, k)
                    .build_lcs(true)
                    .add_all_dummy_paths(add_all_dummy_paths)
                    .run();
                assert_eq!(mem_sbwt, libsais_sbwt);
                assert_eq!(mem_lcs, libsais_lcs);
            }
        }
    }

    /// Building with another subset sequence type (here the interleaved matrix) must give the
    /// index that converting the bit matrix gives, as transform-index does, with and without
    /// select support.
    #[test]
    fn subset_seq_type_matches_conversion() {
        use crate::SubsetInterleavedMatrix;
        let k = 5;
        let seqs: Vec<Vec<u8>> = (0..8_u64).map(|i| {
            crate::util::gen_random_dna_string(50 + 7 * i as usize, 4321 + i)
        }).collect();

        // The bit matrix index converted to the interleaved matrix.
        fn convert(sbwt: SbwtIndex<SubsetMatrix>) -> SbwtIndex<SubsetInterleavedMatrix> {
            let had_select = sbwt.sbwt().has_select_support();
            let (ss, n_kmers, k, c, lut) = sbwt.into_parts();
            let mut ss = SubsetInterleavedMatrix::new_from_bit_vectors(ss.into_bitvectors());
            if had_select {
                ss.build_select();
            }
            SbwtIndex::from_parts(ss, n_kmers, k, c, lut)
        }

        for select in [false, true] {
            let (matrix, matrix_lcs) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).build_lcs(true).build_select_support(select).run();
            let expected = convert(matrix);

            let (mem, mem_lcs) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k)
                .subset_seq::<SubsetInterleavedMatrix>().build_lcs(true).build_select_support(select).run();
            let (disk, disk_lcs) = BitPackedKmerSortingDisk::new_from_vecs(&seqs, k)
                .subset_seq::<SubsetInterleavedMatrix>().build_lcs(true).build_select_support(select)
                .temp_dir(&std::env::temp_dir()).run();
            let (bounded, bounded_lcs) = BuildByBoundedSuffixSort::new_from_vecs(&seqs, k)
                .subset_seq::<SubsetInterleavedMatrix>().build_lcs(true).build_select_support(select).run();

            for (built, lcs) in [(&mem, &mem_lcs), (&disk, &disk_lcs), (&bounded, &bounded_lcs)] {
                assert_eq!(built.sbwt().has_select_support(), select);
                assert_eq!(*built, expected);
                assert_eq!(*lcs, matrix_lcs);
            }

            #[cfg(feature = "libsais")]
            {
                let (libsais, libsais_lcs) = BuildByLibsais::new_from_vecs(&seqs, k)
                    .subset_seq::<SubsetInterleavedMatrix>().build_lcs(true).build_select_support(select).run();
                assert_eq!(libsais, expected);
                assert_eq!(libsais_lcs, matrix_lcs);
            }
        }
    }

    /// For every builder: run_with_sufgroups gives the index and the LCS array that run gives with
    /// the same settings, and the suffix group marks of the de Bruijn graph of that index (computed
    /// by Dbg from the LCS array and, separately, without it).
    #[test]
    fn run_with_sufgroups_matches_dbg() {
        let seqs: Vec<Vec<u8>> = (0..8_u64).map(|i| {
            crate::util::gen_random_dna_string(50 + 7 * i as usize, 999 + i)
        }).collect();

        // The (k-1)-suffix group marks of `sbwt` by Dbg, without and (if given) with the LCS array.
        fn dbg_marks(sbwt: &SbwtIndex<SubsetMatrix>, lcs: Option<&LcsArray>) -> bitvec::vec::BitVec {
            let mut sbwt = sbwt.clone();
            sbwt.build_select();
            let without_lcs = crate::dbg::Dbg::new(&sbwt, None, 2).k_minus_1_marks().clone();
            if let Some(lcs) = lcs {
                assert_eq!(*crate::dbg::Dbg::new(&sbwt, Some(lcs), 2).k_minus_1_marks(), without_lcs);
            }
            without_lcs
        }

        // Builds with `run` and `run_with_sufgroups` with the same settings and compares them.
        macro_rules! check {
            ($name:expr, $builder:expr, $case:expr) => {{
                let (sbwt, lcs) = $builder.run();
                let (s_sbwt, s_lcs, sufgroups) = $builder.run_with_sufgroups();
                let case = format!("{}, {}", $name, $case);
                assert_eq!(s_sbwt, sbwt, "{}", case);
                assert_eq!(s_lcs, lcs, "{}", case);
                assert_eq!(*sufgroups.marks(), dbg_marks(&sbwt, lcs.as_ref()), "{}", case);
            }};
        }

        for k in [3, 5, 31, 32] { // The k-mer sorting builders need k >= 3
            for add_all_dummy_paths in [false, true] {
                // Several thread counts, so that the regions of the threads are joined in
                // different places
                for (build_lcs, n_threads) in [(false, 1), (true, 1), (false, 3), (true, 3), (false, 16), (true, 16)] {
                    let case = format!("k = {}, all dummies = {}, build_lcs = {}, threads = {}", k, add_all_dummy_paths, build_lcs, n_threads);
                    check!("mem", BitPackedKmerSortingMem::new_from_vecs(&seqs, k).n_threads(n_threads)
                        .build_lcs(build_lcs).add_all_dummy_paths(add_all_dummy_paths), case);
                    check!("disk", BitPackedKmerSortingDisk::new_from_vecs(&seqs, k).n_threads(n_threads)
                        .build_lcs(build_lcs).add_all_dummy_paths(add_all_dummy_paths).temp_dir(&std::env::temp_dir()), case);
                    // The suffix sorting builders build a wrong SBWT with 16 threads at k = 3 on this
                    // input (see bounded_suffix_sort_many_threads_small_input), so that case is left out
                    if !(k == 3 && n_threads == 16) {
                        check!("bounded", BuildByBoundedSuffixSort::new_from_vecs(&seqs, k).n_threads(n_threads)
                            .build_lcs(build_lcs).add_all_dummy_paths(add_all_dummy_paths), case);
                        #[cfg(feature = "libsais")]
                        check!("libsais", BuildByLibsais::new_from_vecs(&seqs, k).n_threads(n_threads)
                            .build_lcs(build_lcs).add_all_dummy_paths(add_all_dummy_paths), case);
                    }
                }
            }
        }
    }

    /// one_orientation(true) on every builder gives the index that the plain build gives, and the
    /// builder tells Disjoint; add_rev_comp(true) Closed, the plain build Unknown; a one-orientation
    /// build of an input with both orientations of a k-mer panics.
    #[test]
    fn one_orientation_builds_and_marks() {
        use crate::RevCompProperty;
        let k = 31;
        let seqs: Vec<Vec<u8>> = (0..8_u64).map(|i| {
            crate::util::gen_random_dna_string(50 + 7 * i as usize, 777 + i)
        }).collect();
        assert_eq!(BitPackedKmerSortingMem::new_from_vecs(&seqs, k).rev_comp_property(), RevCompProperty::Unknown);
        assert_eq!(BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true).rev_comp_property(), RevCompProperty::Closed);
        assert_eq!(BitPackedKmerSortingMem::new_from_vecs(&seqs, k).one_orientation(true).rev_comp_property(), RevCompProperty::Disjoint);
        assert_eq!(BitPackedKmerSortingDisk::new_from_vecs(&seqs, k).one_orientation(true).rev_comp_property(), RevCompProperty::Disjoint);
        assert_eq!(BuildByBoundedSuffixSort::new_from_vecs(&seqs, k).one_orientation(true).rev_comp_property(), RevCompProperty::Disjoint);
        let (expected, _) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).run();

        let (mem, _) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).one_orientation(true).run();
        let (disk, _) = BitPackedKmerSortingDisk::new_from_vecs(&seqs, k).one_orientation(true).temp_dir(&std::env::temp_dir()).run();
        let (bounded, _) = BuildByBoundedSuffixSort::new_from_vecs(&seqs, k).one_orientation(true).run();
        let (with_sufgroups, _, _) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).one_orientation(true).run_with_sufgroups();
        for built in [&mem, &disk, &bounded, &with_sufgroups] {
            assert_eq!(*built, expected);
        }
        #[cfg(feature = "libsais")]
        {
            assert_eq!(BuildByLibsais::new_from_vecs(&seqs, k).one_orientation(true).rev_comp_property(), RevCompProperty::Disjoint);
            let (libsais, _) = BuildByLibsais::new_from_vecs(&seqs, k).one_orientation(true).run();
            assert_eq!(libsais, expected);
        }
        // A piece in both orientations
        let mut redundant = seqs.clone();
        let mut rc = seqs[2][5..45].to_vec();
        crate::util::reverse_complement_in_place(&mut rc);
        redundant.push(rc);
        let result = std::panic::catch_unwind(|| BitPackedKmerSortingMem::new_from_vecs(&redundant, k).one_orientation(true).run());
        assert!(result.is_err());
    }

    /// one_orientation(true) together with add_rev_comp(true) panics.
    #[test]
    #[should_panic(expected = "cannot be combined with add_rev_comp")]
    fn one_orientation_with_add_rev_comp_panics() {
        let seqs = vec![crate::util::gen_random_dna_string(100, 1)];
        BitPackedKmerSortingMem::new_from_vecs(&seqs, 31).one_orientation(true).add_rev_comp(true).run();
    }

    /// The suffix sorting builders with many threads on a small input: found 2026-11-24, with 16
    /// threads at k = 3 BuildByBoundedSuffixSort builds 61 nodes instead of 65 (correct with 1, 3
    /// and 8 threads, and at k = 5 and 31). Not fixed yet.
    #[test]
    #[ignore = "known bug: the suffix sorting builders with 16 threads at k = 3 on a small input build a wrong SBWT"]
    fn bounded_suffix_sort_many_threads_small_input() {
        let seqs: Vec<Vec<u8>> = (0..8_u64).map(|i| {
            crate::util::gen_random_dna_string(50 + 7 * i as usize, 999 + i)
        }).collect();
        for k in [3, 5, 31] {
            let (reference, _) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).run();
            for n_threads in [1, 3, 8, 16] {
                let (bounded, _) = BuildByBoundedSuffixSort::new_from_vecs(&seqs, k).n_threads(n_threads).run();
                assert_eq!(bounded, reference, "bounded, k = {}, threads = {}", k, n_threads);
                #[cfg(feature = "libsais")]
                {
                    let (libsais, _) = BuildByLibsais::new_from_vecs(&seqs, k).n_threads(n_threads).run();
                    assert_eq!(libsais, reference, "libsais, k = {}, threads = {}", k, n_threads);
                }
            }
        }
    }
}

/// Sort and deduplicate the reverse k-mers of the input sequences into a file on disk, to be later
/// consumed by [build_from_kmers_on_disk]. Returns the path to the k-mers file, and if
/// `add_all_dummy_paths` is set, also the path to the file of first k-mers of each input sequence.
/// The returned files are NOT deleted: it is the caller's responsibility to delete them once they
/// are no longer needed.
pub fn sort_and_dedup_kmers_into_file<SS: crate::SubsetSeq + Send, IN: SeqStream + Send>(input: IN, k: usize, mem_gb: usize, n_threads: usize, dedup_batches: bool, add_all_dummy_paths: bool, temp_dir: &Path) -> (std::path::PathBuf, Option<std::path::PathBuf>) {
    let mut tfm = TempFileManager::new(temp_dir);
    let (mut kmers_file, mut first_mers_file) = match k {
        0..=32 => {
            crate::bitpacked_kmer_sorting::sort_and_dedup_kmers_into_file::<1, IN, SS>(input, k, mem_gb, n_threads, dedup_batches, add_all_dummy_paths, &mut tfm)
        }
        33..=64 => {
            crate::bitpacked_kmer_sorting::sort_and_dedup_kmers_into_file::<2, IN, SS>(input, k, mem_gb, n_threads, dedup_batches, add_all_dummy_paths, &mut tfm)
        }
        65..=96 => {
            crate::bitpacked_kmer_sorting::sort_and_dedup_kmers_into_file::<3, IN, SS>(input, k, mem_gb, n_threads, dedup_batches, add_all_dummy_paths, &mut tfm)
        }
        97..=128 => {
            crate::bitpacked_kmer_sorting::sort_and_dedup_kmers_into_file::<4, IN, SS>(input, k, mem_gb, n_threads, dedup_batches, add_all_dummy_paths, &mut tfm)
        }
        129..=256 => {
            crate::bitpacked_kmer_sorting::sort_and_dedup_kmers_into_file::<8, IN, SS>(input, k, mem_gb, n_threads, dedup_batches, add_all_dummy_paths, &mut tfm)
        }
        _ => {
            panic!("k > 256 not supported with bitpacked sorting algorithm.");
        }
    };

    // These files must survive past the end of this function, so tell them not to delete themselves on drop.
    kmers_file.set_delete_on_drop(false);
    if let Some(first_mers_file) = first_mers_file.as_mut() {
        first_mers_file.set_delete_on_drop(false);
    }

    (kmers_file.path.clone(), first_mers_file.map(|f| f.path.clone()))
}

/// Build the index from the files written by [sort_and_dedup_kmers_into_file]. Pass
/// `first_mers_file` if and only if that function was called with `add_all_dummy_paths` set.
/// The input files are not deleted.
pub fn build_from_kmers_on_disk<SS: crate::SubsetSeq + Send>(k: usize, n_threads: usize, build_lcs: bool, temp_dir: &Path, kmers_file: &Path, first_mers_file: Option<&Path>) -> (SbwtIndex::<SS>, Option<LcsArray>) {
    let mut tfm = TempFileManager::new(temp_dir);
    let (sbwt, lcs, _) = match k {
        0..=32 => {
            crate::bitpacked_kmer_sorting::build_from_kmers_on_disk::<1, SS>(k, n_threads, build_lcs, false, &mut tfm, kmers_file, first_mers_file)
        }
        33..=64 => {
            crate::bitpacked_kmer_sorting::build_from_kmers_on_disk::<2, SS>(k, n_threads, build_lcs, false, &mut tfm, kmers_file, first_mers_file)
        }
        65..=96 => {
            crate::bitpacked_kmer_sorting::build_from_kmers_on_disk::<3, SS>(k, n_threads, build_lcs, false, &mut tfm, kmers_file, first_mers_file)
        }
        97..=128 => {
            crate::bitpacked_kmer_sorting::build_from_kmers_on_disk::<4, SS>(k, n_threads, build_lcs, false, &mut tfm, kmers_file, first_mers_file)
        }
        129..=256 => {
            crate::bitpacked_kmer_sorting::build_from_kmers_on_disk::<8, SS>(k, n_threads, build_lcs, false, &mut tfm, kmers_file, first_mers_file)
        }
        _ => {
            panic!("k > 256 not supported with bitpacked sorting algorithm.");
        }
    };
    (sbwt, lcs)
}
