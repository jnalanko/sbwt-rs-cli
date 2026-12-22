//! A wrapper for [`SbwtIndex<SS>`] that can hold an index with any [SubsetSeq] implementation that is defined in the crate.

use std::io::Write;

use std::ops::Range;

use crate::{KmerLookupIndex, LcsArray, MatchingStatisticsBvIndex, MatchingStatisticsIterator, Orientation, PrefixLookupTable, RevCompProperty, SbwtIndex, MatchingStatisticsIndex, SubsetCorrectionSets, SubsetMatrix, SubsetInterleavedMatrix, SubsetSeq, Sufgroups, compact_int_vector::CompactIntVector, dbg::Dbg};

/// The four magic bytes at the start of a file written by [SbwtIndexVariant::serialize].
pub const SERIALIZATION_MAGIC: &[u8; 4] = b"SBWV";

/// The format version (u32, little-endian) after [SERIALIZATION_MAGIC].
pub const SERIALIZATION_VERSION: u32 = 1;

// The string of a property in the file.
fn rev_comp_string(property: RevCompProperty) -> &'static [u8] {
    match property {
        RevCompProperty::Unknown => b"unknown",
        RevCompProperty::Closed => b"closed",
        RevCompProperty::Disjoint => b"disjoint",
    }
}

// The property of its string in the file.
fn parse_rev_comp_string(s: &[u8]) -> Result<RevCompProperty, Box<dyn std::error::Error>> {
    match s {
        b"unknown" => Ok(RevCompProperty::Unknown),
        b"closed" => Ok(RevCompProperty::Closed),
        b"disjoint" => Ok(RevCompProperty::Disjoint),
        _ => Err(format!("Unknown reverse complement property in SBWT index file: \"{}\"", String::from_utf8_lossy(s)).into()),
    }
}

// Writes the u64 LE length and the bytes of `s`; returns the number of bytes written.
fn write_string(out: &mut impl std::io::Write, s: &[u8]) -> std::io::Result<usize> {
    out.write_all(&(s.len() as u64).to_le_bytes())?;
    out.write_all(s)?;
    Ok(8 + s.len())
}

// Reads a string written by write_string.
fn read_string(input: &mut impl std::io::Read) -> std::io::Result<Vec<u8>> {
    let mut len = [0_u8; 8];
    input.read_exact(&mut len)?;
    let mut s = vec![0_u8; u64::from_le_bytes(len) as usize];
    input.read_exact(&mut s)?;
    Ok(s)
}

// Reads the header of a file written by SbwtIndexVariant::serialize: the type identifier and
// the property. The input is then at the index. A file without the magic bytes is read as a
// file of the legacy format (see the module `legacy_format`).
fn read_header(input: &mut impl std::io::Read) -> Result<(Vec<u8>, RevCompProperty), Box<dyn std::error::Error>> {
    let mut magic = [0_u8; 4];
    input.read_exact(&mut magic)?;
    if &magic != SERIALIZATION_MAGIC {
        // LEGACY SUPPORT: the file predates the magic bytes.
        return legacy_format::read_header_after_first_4_bytes(magic, input);
    }
    let mut version = [0_u8; 4];
    input.read_exact(&mut version)?;
    let version = u32::from_le_bytes(version);
    if version != SERIALIZATION_VERSION {
        return Err(format!("Unsupported SBWT index file version {} (supported: {})", version, SERIALIZATION_VERSION).into());
    }
    let type_id = read_string(input)?;
    let rev_comp = parse_rev_comp_string(&read_string(input)?)?;
    Ok((type_id, rev_comp))
}

/// LEGACY SUPPORT ONLY: reading the header of index files written before
/// [SERIALIZATION_MAGIC] and [SERIALIZATION_VERSION] existed. Nothing in this crate writes this format any more.
///
/// The legacy header is the u64 LE length of the type identifier and the identifier. The
/// identifier is the type name (`SubsetMatrix`, ...), with the suffix of the [RevCompProperty]:
/// [legacy_format::REV_COMP_CLOSED_SUFFIX], [legacy_format::REV_COMP_DISJOINT_SUFFIX], or none for
/// [RevCompProperty::Unknown]. The index follows, as in the current format.
pub mod legacy_format {
    use crate::RevCompProperty;

    /// LEGACY: the suffix of the type identifier of a [RevCompProperty::Closed] index.
    pub const REV_COMP_CLOSED_SUFFIX: &[u8] = b"/rc-closed";

    /// LEGACY: the suffix of the type identifier of a [RevCompProperty::Disjoint] index.
    pub const REV_COMP_DISJOINT_SUFFIX: &[u8] = b"/rc-disjoint";

    // LEGACY: the rest of a legacy header whose first 4 bytes, `first`, the caller has already
    // read (looking for the magic bytes): those are the low half of the u64 LE length of the type
    // identifier. The legacy lengths are small (< 64), so they never equal the magic bytes.
    // Returns the type identifier without the suffix, and the property.
    pub(super) fn read_header_after_first_4_bytes(first: [u8; 4], input: &mut impl std::io::Read) -> Result<(Vec<u8>, RevCompProperty), Box<dyn std::error::Error>> {
        let mut len = [0_u8; 8];
        len[..4].copy_from_slice(&first);
        input.read_exact(&mut len[4..])?;
        let len = u64::from_le_bytes(len);
        if len > 1024 {
            return Err("Not an SBWT index file (no magic bytes and no legacy type identifier)".into());
        }
        let mut type_id = vec![0_u8; len as usize];
        input.read_exact(&mut type_id)?;
        let (base, rev_comp) = split_rev_comp(&type_id);
        Ok((base.to_vec(), rev_comp))
    }

    // LEGACY: the type identifier without the suffix of the property, and the property.
    fn split_rev_comp(type_id: &[u8]) -> (&[u8], RevCompProperty) {
        if let Some(base) = type_id.strip_suffix(REV_COMP_CLOSED_SUFFIX) {
            (base, RevCompProperty::Closed)
        } else if let Some(base) = type_id.strip_suffix(REV_COMP_DISJOINT_SUFFIX) {
            (base, RevCompProperty::Disjoint)
        } else {
            (type_id, RevCompProperty::Unknown)
        }
    }
}

/// An enum listing SbwtIndex types built on different subset rank implementations provided in this crate.
pub enum SbwtIndexType {
    SubsetMatrix(SbwtIndex<SubsetMatrix>),
    SubsetCorrectionSets(SbwtIndex<SubsetCorrectionSets>),
    SubsetInterleavedMatrix(SbwtIndex<SubsetInterleavedMatrix>),
}

/// An index of any of the types of [SbwtIndexType], with the [RevCompProperty] of its k-mers.
/// The property is saved with the index ([SbwtIndexVariant::serialize]) and decides in which
/// orientations its searches look up the queries when the caller does not choose (see
/// [SbwtIndexVariant::searches_both_orientations]); the [SbwtIndex] itself does not know it.
pub struct SbwtIndexVariant {
    pub index: SbwtIndexType,
    pub rev_comp: RevCompProperty,
}

/// A search that is not supported in the orientations that it was asked for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UnsupportedSearch {
    /// The search goes forward only, but the queries were to be searched in both orientations
    /// (asked for, or a [RevCompProperty::Disjoint] index without a choice): e.g. the
    /// constant-space matching statistics iterator. The batched searches support both orientations.
    BothOrientations,
}

impl std::fmt::Display for UnsupportedSearch {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            UnsupportedSearch::BothOrientations => write!(f, "this search goes forward only and does not support searching both orientations (a one-orientation index, or both orientations asked for); use the batched search"),
        }
    }
}

impl std::error::Error for UnsupportedSearch {}

/// Calls `sbwt.$method$args` on the [SbwtIndex] wrapped inside whichever variant `$self` is.
/// Used to forward [SbwtIndex] methods to [SbwtIndexVariant] without repeating the match arms
/// for every variant at every method.
/// With `mut`, the index is borrowed mutably.
macro_rules! forward {
    (mut $self:expr, $method:ident $args:tt) => {
        match &mut $self.index {
            SbwtIndexType::SubsetMatrix(sbwt) => sbwt.$method $args,
            SbwtIndexType::SubsetCorrectionSets(sbwt) => sbwt.$method $args,
            SbwtIndexType::SubsetInterleavedMatrix(sbwt) => sbwt.$method $args,
        }
    };
    ($self:expr, $method:ident $args:tt) => {
        match &$self.index {
            SbwtIndexType::SubsetMatrix(sbwt) => sbwt.$method $args,
            SbwtIndexType::SubsetCorrectionSets(sbwt) => sbwt.$method $args,
            SbwtIndexType::SubsetInterleavedMatrix(sbwt) => sbwt.$method $args,
        }
    };
}

/// Forwarding methods to the [SbwtIndex] wrapped inside the variant, so that callers that don't
/// care which [SubsetSeq] implementation is in use don't have to match on the enum themselves.
impl SbwtIndexVariant {

    /// See [SbwtIndex::n_kmers].
    pub fn n_kmers(&self) -> usize { forward!(self, n_kmers()) }

    /// See [SbwtIndex::n_sets].
    pub fn n_sets(&self) -> usize { forward!(self, n_sets()) }

    /// See [SbwtIndex::k].
    pub fn k(&self) -> usize { forward!(self, k()) }

    /// See [SbwtIndex::char_idx].
    pub fn char_idx(&self, c: u8) -> usize { forward!(self, char_idx(c)) }

    /// See [SbwtIndex::alphabet].
    pub fn alphabet(&self) -> &[u8] { forward!(self, alphabet()) }

    /// See [SbwtIndex::interval_of_empty_string].
    pub fn interval_of_empty_string(&self) -> std::ops::Range<usize> { forward!(self, interval_of_empty_string()) }

    /// See [SbwtIndex::inlabel].
    pub fn inlabel(&self, i: usize) -> Option<u8> { forward!(self, inlabel(i)) }

    /// See [SbwtIndex::build_select].
    pub fn build_select(&mut self) { forward!(mut self, build_select()) }

    /// See [SbwtIndex::lf_step].
    pub fn lf_step(&self, i: usize, char_idx: usize) -> usize { forward!(self, lf_step(i, char_idx)) }

    /// See [SbwtIndex::inverse_lf_step].
    pub fn inverse_lf_step(&self, i: usize) -> Option<usize> { forward!(self, inverse_lf_step(i)) }

    /// See [SbwtIndex::push_kmer_to_vec].
    pub fn push_kmer_to_vec(&self, colex_rank: usize, buf: &mut Vec<u8>) { forward!(self, push_kmer_to_vec(colex_rank, buf)) }

    /// See [SbwtIndex::access_kmer].
    pub fn access_kmer(&self, colex_rank: usize) -> Vec<u8> { forward!(self, access_kmer(colex_rank)) }

    /// See [SbwtIndex::search].
    pub fn search(&self, pattern: &[u8]) -> Option<std::ops::Range<usize>> { forward!(self, search(pattern)) }

    /// See [SbwtIndex::search_from].
    pub fn search_from(&self, interval: std::ops::Range<usize>, pattern: &[u8]) -> Option<std::ops::Range<usize>> { forward!(self, search_from(interval, pattern)) }

    /// See [SbwtIndex::reconstruct_padded_spectrum].
    pub fn reconstruct_padded_spectrum(&self, n_threads: usize) -> Vec<u8> { forward!(self, reconstruct_padded_spectrum(n_threads)) }

    /// See [SbwtIndex::set_lookup_table].
    pub fn set_lookup_table(&mut self, prefix_lookup_table: PrefixLookupTable) { forward!(mut self, set_lookup_table(prefix_lookup_table)) }

    /// See [SbwtIndex::get_lookup_table].
    pub fn get_lookup_table(&self) -> &PrefixLookupTable { forward!(self, get_lookup_table()) }

    /// Returns the number of sets in the range `[0, i)` that have character `c`. See [SubsetSeq::rank].
    pub fn rank(&self, c: u8, i: usize) -> usize {
        match &self.index {
            SbwtIndexType::SubsetMatrix(sbwt) => sbwt.sbwt().rank(c, i),
            SbwtIndexType::SubsetCorrectionSets(sbwt) => sbwt.sbwt().rank(c, i),
            SbwtIndexType::SubsetInterleavedMatrix(sbwt) => sbwt.sbwt().rank(c, i),
        }
    }

    /// See [SbwtIndex::push_all_labels_forward].
    pub fn push_all_labels_forward(&self, labels_in: &[u8], labels_out: &mut [u8], n_threads: usize) { forward!(self, push_all_labels_forward(labels_in, labels_out, n_threads)) }

    /// See [SbwtIndex::push_all_labels_forward_compact].
    pub fn push_all_labels_forward_compact(&self, labels_in: &CompactIntVector<3>, labels_out: &mut CompactIntVector<3>, n_threads: usize) { forward!(self, push_all_labels_forward_compact(labels_in, labels_out, n_threads)) }

    /// See [SbwtIndex::build_last_column].
    pub fn build_last_column(&self) -> Vec<u8> { forward!(self, build_last_column()) }

    /// See [SbwtIndex::build_last_column_compact].
    pub fn build_last_column_compact(&self) -> CompactIntVector<3> { forward!(self, build_last_column_compact()) }

    /// See [SbwtIndex::compute_dummy_node_marks].
    pub fn compute_dummy_node_marks(&self) -> bitvec::vec::BitVec { forward!(self, compute_dummy_node_marks()) }

    /// Builds the LCS array for this index. See [LcsArray::from_sbwt].
    pub fn build_lcs(&self, n_threads: usize, optimize_peak_ram: bool) -> LcsArray {
        match &self.index {
            SbwtIndexType::SubsetMatrix(sbwt) => LcsArray::from_sbwt(sbwt, n_threads, optimize_peak_ram),
            SbwtIndexType::SubsetCorrectionSets(sbwt) => LcsArray::from_sbwt(sbwt, n_threads, optimize_peak_ram),
            SbwtIndexType::SubsetInterleavedMatrix(sbwt) => LcsArray::from_sbwt(sbwt, n_threads, optimize_peak_ram),
        }
    }

    pub fn build_lookup_table(&self, prefix_len: usize) -> PrefixLookupTable {
        match &self.index {
            SbwtIndexType::SubsetMatrix(sbwt_index) => PrefixLookupTable::new(sbwt_index, prefix_len),
            SbwtIndexType::SubsetCorrectionSets(sbwt_index) => PrefixLookupTable::new(sbwt_index, prefix_len),
            SbwtIndexType::SubsetInterleavedMatrix(sbwt_index) => PrefixLookupTable::new(sbwt_index, prefix_len),
        }
    }

    /// Serializes an index that is wrapped in an enum describing the used subset rank structure type.
    /// The format includes a type identifier so the correct variant can later be loaded with [SbwtIndexVariant::load].
    ///
    /// The file starts with [SERIALIZATION_MAGIC], the format version [SERIALIZATION_VERSION]
    /// (u32 LE), the type identifier and the string of the [RevCompProperty] (`unknown`,
    /// `closed` or `disjoint`), each a u64 LE length and the bytes; the index follows.
    /// Returns the number of bytes written, the header included.
    pub fn serialize(&self, out: &mut impl std::io::Write) -> std::io::Result<usize> {
        let type_id: &[u8] = match &self.index {
            SbwtIndexType::SubsetMatrix(_) => b"SubsetMatrix",
            SbwtIndexType::SubsetCorrectionSets(_) => b"SubsetCorrectionSets",
            SbwtIndexType::SubsetInterleavedMatrix(_) => b"SubsetInterleavedMatrix",
        };
        out.write_all(SERIALIZATION_MAGIC)?;
        out.write_all(&SERIALIZATION_VERSION.to_le_bytes())?;
        let mut n_written = SERIALIZATION_MAGIC.len() + 4;
        n_written += write_string(out, type_id)?;
        n_written += write_string(out, rev_comp_string(self.rev_comp))?;
        n_written += forward!(self, serialize(out))?;
        Ok(n_written)
    }

    /// Loads an index that was stored with [SbwtIndexVariant::serialize]. This includes a type identifier
    /// to load the correct subset rank variant.
    ///
    /// The index gets the [RevCompProperty] saved with it.
    pub fn load(input: &mut impl std::io::Read) -> Result<Self, Box<dyn std::error::Error>> {
        let (type_id, rev_comp) = read_header(input)?;
        let index = Self::load_type(&type_id, input)?;
        Ok(Self::new(index, rev_comp))
    }

    /// Like [SbwtIndexVariant::load], but an index of the bit matrix ([SubsetMatrix], rank9) is
    /// loaded as the interleaved matrix ([SubsetInterleavedMatrix]), for faster and batched
    /// searches: each row is converted a chunk at a time while it is read, and the rank and select
    /// supports in the file are not kept, so the peak memory is about the interleaved matrix. No
    /// select support is built: call [SbwtIndex::build_select] if it is needed. Indexes of the
    /// other types are loaded as with [SbwtIndexVariant::load]. The file is not changed.
    pub fn load_optimized(input: &mut impl std::io::Read) -> Result<Self, Box<dyn std::error::Error>> {
        let (type_id, rev_comp) = read_header(input)?;
        let index = if type_id == b"SubsetMatrix" {
            SbwtIndexType::SubsetInterleavedMatrix(SbwtIndex::<SubsetInterleavedMatrix>::load_with(input, SubsetInterleavedMatrix::load_from_subset_matrix)?)
        } else {
            Self::load_type(&type_id, input)?
        };
        Ok(Self::new(index, rev_comp))
    }

    /// [SbwtIndex::find_rev_comp_property] of the wrapped index.
    pub fn find_rev_comp_property(&self, n_threads: usize, sufgroups: Option<&crate::Sufgroups>) -> RevCompProperty { forward!(self, find_rev_comp_property(n_threads, sufgroups)) }

    /// [SbwtIndex::check_one_orientation] of the wrapped index.
    pub fn check_one_orientation(&self, n_threads: usize) -> Result<(), String> { forward!(self, check_one_orientation(n_threads)) }

    /// [SbwtIndex::count_reverse_complements] of the wrapped index.
    pub fn count_reverse_complements(&self, n_threads: usize, sufgroups: Option<&crate::Sufgroups>) -> crate::RevCompCounts { forward!(self, count_reverse_complements(n_threads, sufgroups)) }

    // The index of type `type_id` (the start of the file, read by the caller) from `input`.
    fn load_type(type_id: &[u8], input: &mut impl std::io::Read) -> Result<SbwtIndexType, Box<dyn std::error::Error>> {
        if type_id == b"SubsetMatrix" {
            Ok(SbwtIndexType::SubsetMatrix(SbwtIndex::<SubsetMatrix>::load(input)?))
        } else if type_id == b"SubsetCorrectionSets" {
            Ok(SbwtIndexType::SubsetCorrectionSets(SbwtIndex::<SubsetCorrectionSets>::load(input)?))
        } else if type_id == b"SubsetInterleavedMatrix" {
            Ok(SbwtIndexType::SubsetInterleavedMatrix(SbwtIndex::<SubsetInterleavedMatrix>::load(input)?))
        } else {
            Err("Unknown SBWT index type".into())
        }
    }

    pub fn get_streaming_index<'a>(&'a self, lcs: &'a LcsArray) -> MatchingStatisticsIndex<'a, Self, LcsArray> {
        MatchingStatisticsIndex{support: lcs, extend_right: self, canonical: false, n: self.n_sets(), k: self.k()}
    }

    // &mut self because needs to build select support if it does not exist.
    pub fn parallel_export_unitigs<W: Write + Send + Sync>(&mut self, out: &mut W, lcs: Option<&LcsArray>, n_threads: usize) {
        match &mut self.index {
            SbwtIndexType::SubsetMatrix(sbwt) => {
                sbwt.build_select();
                Dbg::new(sbwt, lcs, n_threads).parallel_export_unitigs(out, n_threads);
            }
            SbwtIndexType::SubsetCorrectionSets(sbwt) => {
                sbwt.build_select();
                Dbg::new(sbwt, lcs, n_threads).parallel_export_unitigs(out, n_threads);
            }
            SbwtIndexType::SubsetInterleavedMatrix(sbwt) => {
                sbwt.build_select();
                Dbg::new(sbwt, lcs, n_threads).parallel_export_unitigs(out, n_threads);
            }
        }
    }
}

/// This implementation makes it possible to build a streaming index over the SbwtIndexVariant
/// without having to know the type of the underlying index. The downside is that there will be a
/// branch in every right extension call to resolve the type every time. It is a predictable branch,
/// but for best performance, use the inner index type directly as the right extension implementation.
impl crate::streaming_index::ExtendRight for SbwtIndexVariant {
    fn extend_right(&self, I: std::ops::Range<usize>, c: u8) -> std::ops::Range<usize> {
        forward!(self, extend_right(I, c)) // The match statement happens here
    }
}

/// Evaluates `$body` with `$sbwt` bound to the [SbwtIndex] inside `$self` (a [SbwtIndexVariant]),
/// whichever its type: one copy of `$body` per type, so the searches run on the index type itself.
macro_rules! with_index {
    ($self:expr, $sbwt:ident => $body:expr) => {
        match &$self.index {
            SbwtIndexType::SubsetMatrix($sbwt) => $body,
            SbwtIndexType::SubsetCorrectionSets($sbwt) => $body,
            SbwtIndexType::SubsetInterleavedMatrix($sbwt) => $body,
        }
    };
}

/// The searches of the index, in the orientations that the caller chooses or the index prefers.
/// Each takes `both_orientations`: `Some(true)` searches both orientations of the queries,
/// `Some(false)` the queries as they are (forward only), on any index, and `None` what the index
/// prefers ([SbwtIndexVariant::searches_both_orientations]). A search that goes forward only
/// returns [UnsupportedSearch] where both orientations would be searched.
impl SbwtIndexVariant {

    /// The index `index`, whose k-mers have the [RevCompProperty] `rev_comp`.
    pub fn new(index: SbwtIndexType, rev_comp: RevCompProperty) -> Self {
        SbwtIndexVariant { index, rev_comp }
    }

    /// Whether a search with `both_orientations` looks up the queries in both orientations: as
    /// given, or with `None`, as the index prefers: both orientations for a
    /// [RevCompProperty::Disjoint] index (one orientation of every k-mer, so a k-mer of a query may
    /// be in the index as its reverse complement only), forward only for a
    /// [RevCompProperty::Closed] index (every k-mer is there in both orientations) and a
    /// [RevCompProperty::Unknown] one.
    pub fn searches_both_orientations(&self, both_orientations: Option<bool>) -> bool {
        both_orientations.unwrap_or(self.rev_comp == RevCompProperty::Disjoint)
    }

    /// The colex rank of every k-mer of every query, `None` if the k-mer is not in the index: with
    /// the suffix-group bit vector, [KmerLookupIndex::streaming_search]; without,
    /// [SbwtIndex::lookup_kmers], every k-mer searched from scratch. In both orientations, a
    /// k-mer is found if it or its reverse complement is in the index (the rank of the k-mer if it
    /// is there, else that of its reverse complement).
    ///
    /// The result of a k-mer found is its colex rank and the orientation found:
    /// [Orientation::Reverse] if the colex rank is that of the reverse complement of the k-mer.
    pub fn lookup_kmers(&self, queries: &[&[u8]], sufgroups: Option<&Sufgroups>, both_orientations: Option<bool>) -> Vec<Vec<Option<(usize, Orientation)>>> {
        let both = self.searches_both_orientations(both_orientations);
        with_index!(self, sbwt => match sufgroups {
            Some(sufgroups) => KmerLookupIndex::new(sbwt, sufgroups, both).streaming_search(queries),
            None => sbwt.lookup_kmers(queries, both),
        })
    }

    /// [SbwtIndexVariant::lookup_kmers] with the LCS array, from the batched matching statistics:
    /// forward only with [SbwtIndex::lookup_ranks]; in both orientations from the matching
    /// statistics in both orientations, where a match of length k at the end of a k-mer is the
    /// k-mer (its interval) or, if only that is in the index, its reverse complement.
    pub fn lookup_kmers_with_lcs(&self, queries: &[&[u8]], lcs: &LcsArray, both_orientations: Option<bool>) -> Vec<Vec<Option<(usize, Orientation)>>> {
        let both = self.searches_both_orientations(both_orientations);
        with_index!(self, sbwt => lookup_kmers_with_lcs(sbwt, lcs, queries, both))
    }

    /// [SbwtIndex::lookup_ranges]: the colex range of every k'-mer of every query, forward only.
    /// Returns [UnsupportedSearch::BothOrientations] if both orientations would be searched.
    pub fn lookup_ranges(&self, queries: &[&[u8]], k_prime: usize, lcs: Option<&LcsArray>, both_orientations: Option<bool>) -> Result<Vec<Vec<Option<Range<usize>>>>, UnsupportedSearch> {
        if self.searches_both_orientations(both_orientations) {
            return Err(UnsupportedSearch::BothOrientations);
        }
        Ok(forward!(self, lookup_ranges(queries, k_prime, lcs)))
    }

    /// The matching statistics of every query with the LCS array, given to `on_result(query,
    /// position, match_len, interval)`: [MatchingStatisticsIndex::matching_statistics_batched_with],
    /// in both orientations as there.
    pub fn matching_statistics_batched_with(&self, queries: &[&[u8]], lcs: &LcsArray, both_orientations: Option<bool>, on_result: impl FnMut(usize, usize, usize, &Range<usize>)) {
        let canonical = self.searches_both_orientations(both_orientations);
        with_index!(self, sbwt => MatchingStatisticsIndex { canonical, ..MatchingStatisticsIndex::new(sbwt, lcs) }.matching_statistics_batched_with(queries, on_result))
    }

    /// [SbwtIndexVariant::matching_statistics_batched_with] with the orientation of each interval,
    /// given to `on_result(query, position, match_len, interval, orientation)`, with
    /// [Orientation::Reverse] if the interval is that of the reverse complement of the match:
    /// [MatchingStatisticsIndex::matching_statistics_batched_oriented_with].
    pub fn matching_statistics_batched_oriented_with(&self, queries: &[&[u8]], lcs: &LcsArray, both_orientations: Option<bool>, on_result: impl FnMut(usize, usize, usize, &Range<usize>, Orientation)) {
        let canonical = self.searches_both_orientations(both_orientations);
        with_index!(self, sbwt => MatchingStatisticsIndex { canonical, ..MatchingStatisticsIndex::new(sbwt, lcs) }.matching_statistics_batched_oriented_with(queries, on_result))
    }

    /// The matching statistics of every query with the suffix-group bit vector, given to
    /// `on_result(query, position, match_len, interval)`:
    /// [MatchingStatisticsBvIndex::matching_statistics_batched_with], in both orientations as there.
    pub fn matching_statistics_bv_batched_with(&self, queries: &[&[u8]], sufgroups: &Sufgroups, both_orientations: Option<bool>, on_result: impl FnMut(usize, usize, usize, &Range<usize>)) {
        let both = self.searches_both_orientations(both_orientations);
        with_index!(self, sbwt => MatchingStatisticsBvIndex::new(sbwt, sufgroups, both).matching_statistics_batched_with(queries, on_result))
    }

    /// [SbwtIndexVariant::matching_statistics_bv_batched_with] with the orientation of each
    /// interval, as in [SbwtIndexVariant::matching_statistics_batched_oriented_with]:
    /// [MatchingStatisticsBvIndex::matching_statistics_batched_oriented_with].
    pub fn matching_statistics_bv_batched_oriented_with(&self, queries: &[&[u8]], sufgroups: &Sufgroups, both_orientations: Option<bool>, on_result: impl FnMut(usize, usize, usize, &Range<usize>, Orientation)) {
        let both = self.searches_both_orientations(both_orientations);
        with_index!(self, sbwt => MatchingStatisticsBvIndex::new(sbwt, sufgroups, both).matching_statistics_batched_oriented_with(queries, on_result))
    }

    /// The matching statistics of `query` with the LCS array, one position at a time in constant
    /// space ([MatchingStatisticsIndex::matching_statistics_iter]). The iterator goes forward only:
    /// returns [UnsupportedSearch::BothOrientations] if both orientations would be searched (use
    /// [SbwtIndexVariant::matching_statistics_batched_with] there).
    pub fn matching_statistics_iter<'a, 'b>(&'a self, query: &'b [u8], lcs: &'a LcsArray, both_orientations: Option<bool>) -> Result<MatchingStatisticsVariantIterator<'a, 'b>, UnsupportedSearch> {
        self.bounded_matching_statistics_iter(query, lcs, usize::MAX, both_orientations)
    }

    /// [SbwtIndexVariant::matching_statistics_iter] with a length bound
    /// ([MatchingStatisticsIndex::bounded_matching_statistics_iter]).
    pub fn bounded_matching_statistics_iter<'a, 'b>(&'a self, query: &'b [u8], lcs: &'a LcsArray, length_bound: usize, both_orientations: Option<bool>) -> Result<MatchingStatisticsVariantIterator<'a, 'b>, UnsupportedSearch> {
        if self.searches_both_orientations(both_orientations) {
            return Err(UnsupportedSearch::BothOrientations);
        }
        Ok(match &self.index {
            SbwtIndexType::SubsetMatrix(sbwt) => MatchingStatisticsVariantIterator::SubsetMatrix(MatchingStatisticsIndex::new(sbwt, lcs).bounded_matching_statistics_iter(query, length_bound)),
            SbwtIndexType::SubsetCorrectionSets(sbwt) => MatchingStatisticsVariantIterator::SubsetCorrectionSets(MatchingStatisticsIndex::new(sbwt, lcs).bounded_matching_statistics_iter(query, length_bound)),
            SbwtIndexType::SubsetInterleavedMatrix(sbwt) => MatchingStatisticsVariantIterator::SubsetInterleavedMatrix(MatchingStatisticsIndex::new(sbwt, lcs).bounded_matching_statistics_iter(query, length_bound)),
        })
    }
}

/// The matching statistics iterator of [SbwtIndexVariant::matching_statistics_iter]: the
/// [MatchingStatisticsIterator] of the index type inside the variant.
pub enum MatchingStatisticsVariantIterator<'a, 'b> {
    SubsetMatrix(MatchingStatisticsIterator<'a, 'b, SbwtIndex<SubsetMatrix>, LcsArray>),
    SubsetCorrectionSets(MatchingStatisticsIterator<'a, 'b, SbwtIndex<SubsetCorrectionSets>, LcsArray>),
    SubsetInterleavedMatrix(MatchingStatisticsIterator<'a, 'b, SbwtIndex<SubsetInterleavedMatrix>, LcsArray>),
}

impl Iterator for MatchingStatisticsVariantIterator<'_, '_> {
    type Item = (usize, Range<usize>); // Match length, colex interval

    fn next(&mut self) -> Option<Self::Item> {
        match self {
            MatchingStatisticsVariantIterator::SubsetMatrix(iter) => iter.next(),
            MatchingStatisticsVariantIterator::SubsetCorrectionSets(iter) => iter.next(),
            MatchingStatisticsVariantIterator::SubsetInterleavedMatrix(iter) => iter.next(),
        }
    }
}

// The colex rank of every k-mer of every query with the LCS array, None if not found: forward only
// (SbwtIndex::lookup_ranks), or in both orientations from the matching statistics in both
// orientations: a match of length k at the end of a k-mer is the k-mer (its interval) or, if only
// that is in the index, its reverse complement (the interval of the reverse complement). Each rank
// is given with the orientation found, Reverse if it is that of the reverse complement.
fn lookup_kmers_with_lcs<SS: SubsetSeq>(sbwt: &SbwtIndex<SS>, lcs: &LcsArray, queries: &[&[u8]], both_orientations: bool) -> Vec<Vec<Option<(usize, Orientation)>>> {
    if !both_orientations {
        return sbwt.lookup_ranks(queries, Some(lcs)).into_iter().map(|read| {
            read.into_iter().map(|found| found.map(|colex| (colex, Orientation::Forward))).collect()
        }).collect();
    }
    let k = sbwt.k();
    let mut results: Vec<Vec<Option<(usize, Orientation)>>> = queries.iter().map(|q| vec![None; (q.len() + 1).saturating_sub(k)]).collect();
    MatchingStatisticsIndex { canonical: true, ..MatchingStatisticsIndex::new(sbwt, lcs) }.matching_statistics_batched_oriented_with(queries, |r, i, d, interval, orientation| {
        if d == k {
            debug_assert_eq!(interval.len(), 1);
            results[r][i + 1 - k] = Some((interval.start, orientation));
        }
    });
    results
}

#[cfg(test)]
mod tests {
    use super::*;

    // The header: the magic bytes, the version, the type identifier and the RevCompProperty as
    // their own strings; serialize counts the header bytes. load and load_optimized restore the
    // property.
    #[test]
    fn rev_comp_property_saved_and_loaded() {
        let seqs: Vec<Vec<u8>> = (0..4_u64).map(|i| crate::util::gen_random_dna_string(200 + 31 * i as usize, 5 + i)).collect();
        let k = 21;
        let matrix = crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).run().0;
        // The index of each type
        let index_of = |t: usize| match t {
            0 => SbwtIndexType::SubsetMatrix(matrix.clone()),
            1 => SbwtIndexType::SubsetCorrectionSets(crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).subset_seq::<SubsetCorrectionSets>().run().0),
            _ => SbwtIndexType::SubsetInterleavedMatrix(crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).subset_seq::<SubsetInterleavedMatrix>().run().0),
        };
        for t in 0..3 {
            for property in [RevCompProperty::Unknown, RevCompProperty::Closed, RevCompProperty::Disjoint] {
                let variant = SbwtIndexVariant::new(index_of(t), property);
                let mut file = vec![];
                let n_written = variant.serialize(&mut file).unwrap();
                let type_name: &[u8] = match t { 0 => b"SubsetMatrix", 1 => b"SubsetCorrectionSets", _ => b"SubsetInterleavedMatrix" };
                let rc_name: &[u8] = match property { RevCompProperty::Unknown => b"unknown", RevCompProperty::Closed => b"closed", RevCompProperty::Disjoint => b"disjoint" };
                // The expected file: the header, then the index
                let mut expected = vec![];
                expected.extend_from_slice(b"SBWV");
                expected.extend_from_slice(&1_u32.to_le_bytes());
                expected.extend_from_slice(&(type_name.len() as u64).to_le_bytes());
                expected.extend_from_slice(type_name);
                expected.extend_from_slice(&(rc_name.len() as u64).to_le_bytes());
                expected.extend_from_slice(rc_name);
                let header_len = expected.len();
                let mut index_bytes = vec![];
                let index_count = forward!(&variant, serialize(&mut index_bytes)).unwrap();
                expected.extend_from_slice(&index_bytes);
                assert_eq!(file, expected);
                // The count is the header bytes and the count of the index
                assert_eq!(n_written, header_len + index_count);

                let loaded = SbwtIndexVariant::load(&mut file.as_slice()).unwrap();
                assert_eq!(loaded.rev_comp, property);
                let optimized = SbwtIndexVariant::load_optimized(&mut file.as_slice()).unwrap();
                assert_eq!(optimized.rev_comp, property);
                match (&variant.index, &loaded.index) {
                    (SbwtIndexType::SubsetMatrix(a), SbwtIndexType::SubsetMatrix(b)) => assert_eq!(a, b),
                    (SbwtIndexType::SubsetCorrectionSets(a), SbwtIndexType::SubsetCorrectionSets(b)) => assert_eq!(a, b),
                    (SbwtIndexType::SubsetInterleavedMatrix(a), SbwtIndexType::SubsetInterleavedMatrix(b)) => assert_eq!(a, b),
                    _ => panic!("loaded a different index type"),
                }

                // LEGACY SUPPORT: the same index in the legacy format (the type name with the
                // suffix of the property, then the index) loads with the same property.
                let mut legacy_type_id = type_name.to_vec();
                legacy_type_id.extend_from_slice(match property {
                    RevCompProperty::Unknown => b"",
                    RevCompProperty::Closed => legacy_format::REV_COMP_CLOSED_SUFFIX,
                    RevCompProperty::Disjoint => legacy_format::REV_COMP_DISJOINT_SUFFIX,
                });
                let mut legacy_file = vec![];
                legacy_file.extend_from_slice(&(legacy_type_id.len() as u64).to_le_bytes());
                legacy_file.extend_from_slice(&legacy_type_id);
                legacy_file.extend_from_slice(&index_bytes);
                let legacy_loaded = SbwtIndexVariant::load(&mut legacy_file.as_slice()).unwrap();
                assert_eq!(legacy_loaded.rev_comp, property);
                assert_eq!(SbwtIndexVariant::load_optimized(&mut legacy_file.as_slice()).unwrap().rev_comp, property);
                match (&variant.index, &legacy_loaded.index) {
                    (SbwtIndexType::SubsetMatrix(a), SbwtIndexType::SubsetMatrix(b)) => assert_eq!(a, b),
                    (SbwtIndexType::SubsetCorrectionSets(a), SbwtIndexType::SubsetCorrectionSets(b)) => assert_eq!(a, b),
                    (SbwtIndexType::SubsetInterleavedMatrix(a), SbwtIndexType::SubsetInterleavedMatrix(b)) => assert_eq!(a, b),
                    _ => panic!("loaded a different index type"),
                }
            }
        }
    }

    // A file without the magic bytes, of an unknown version or with an unknown property string
    // is refused.
    #[test]
    fn unknown_version_or_property_refused() {
        let seqs: Vec<Vec<u8>> = vec![crate::util::gen_random_dna_string(200, 3)];
        let variant = SbwtIndexVariant::new(SbwtIndexType::SubsetMatrix(crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, 11).run().0), RevCompProperty::Closed);
        let mut file = vec![];
        variant.serialize(&mut file).unwrap();
        let mut bad_magic = file.clone();
        bad_magic[0] = b'X';
        assert!(SbwtIndexVariant::load(&mut bad_magic.as_slice()).is_err());
        let mut bad_version = file.clone();
        bad_version[4..8].copy_from_slice(&2_u32.to_le_bytes());
        assert!(SbwtIndexVariant::load(&mut bad_version.as_slice()).is_err());
        assert!(SbwtIndexVariant::load_optimized(&mut bad_version.as_slice()).is_err());
        // The property string "closed" starts after the magic, the version and "SubsetMatrix"
        let rc_start = 8 + 8 + b"SubsetMatrix".len() + 8;
        let mut bad_property = file.clone();
        bad_property[rc_start..rc_start + 6].copy_from_slice(b"closeX");
        assert!(SbwtIndexVariant::load(&mut bad_property.as_slice()).is_err());
    }

    // The orientations of the searches: Some(true) both, Some(false) forward only, None both on a
    // Disjoint index and forward only on the others. lookup_kmers_with_lcs gives the ranks of
    // lookup_kmers (with and without the suffix-group bit vector) in either orientation, on an index
    // built forward only and on a one-orientation index, for reads from the input in both
    // orientations, random reads and reads with an N. The forward-only searches (the matching
    // statistics iterator, lookup_ranges) refuse both orientations, and give the results of the
    // index type forward.
    #[test]
    fn searches_in_the_chosen_orientations() {
        let seqs: Vec<Vec<u8>> = (0..5_u64).map(|i| crate::util::gen_random_dna_string(300 + 40 * i as usize, 70 + i)).collect();
        let mut reads: Vec<Vec<u8>> = seqs.iter().map(|s| s[20..200].to_vec()).collect();
        for s in &seqs {
            let mut rc = s[50..250].to_vec();
            crate::reverse_complement_in_place(&mut rc);
            reads.push(rc);
        }
        reads.push(crate::util::gen_random_dna_string(150, 3));
        let mut with_n = seqs[0][..100].to_vec();
        with_n[40] = b'N';
        reads.push(with_n);
        reads.push(b"ACG".to_vec());
        let queries: Vec<&[u8]> = reads.iter().map(|r| r.as_slice()).collect();
        for k in [15, 31] {
            for one_orientation in [false, true] {
                let (sbwt, lcs, sufgroups) = crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).one_orientation(one_orientation).build_lcs(true).run_with_sufgroups();
                let lcs = lcs.unwrap();
                let rev_comp = if one_orientation { RevCompProperty::Disjoint } else { RevCompProperty::Unknown };
                let variant = SbwtIndexVariant::new(SbwtIndexType::SubsetMatrix(sbwt.clone()), rev_comp);
                assert_eq!(variant.searches_both_orientations(None), one_orientation);
                assert!(variant.searches_both_orientations(Some(true)));
                assert!(!variant.searches_both_orientations(Some(false)));
                for choice in [None, Some(false), Some(true)] {
                    let what = format!("k {} one-orientation {} choice {:?}", k, one_orientation, choice);
                    let both = variant.searches_both_orientations(choice);
                    let expected = sbwt.lookup_kmers(&queries, both);
                    assert_eq!(variant.lookup_kmers(&queries, None, choice), expected, "{}", what);
                    assert_eq!(variant.lookup_kmers(&queries, Some(&sufgroups), choice), expected, "{}, BV", what);
                    assert_eq!(variant.lookup_kmers_with_lcs(&queries, &lcs, choice), expected, "{}, LCS", what);
                    let forward = MatchingStatisticsIndex::new(&sbwt, &lcs);
                    match variant.matching_statistics_iter(queries[0], &lcs, choice) {
                        Ok(iter) => {
                            assert!(!both, "{}", what);
                            assert_eq!(iter.collect::<Vec<_>>(), forward.matching_statistics(queries[0]), "{}", what);
                        }
                        Err(e) => {
                            assert!(both, "{}", what);
                            assert_eq!(e, UnsupportedSearch::BothOrientations);
                        }
                    }
                    match variant.lookup_ranges(&queries, k - 2, Some(&lcs), choice) {
                        Ok(ranges) => {
                            assert!(!both, "{}", what);
                            assert_eq!(ranges, sbwt.lookup_ranges(&queries, k - 2, Some(&lcs)), "{}", what);
                        }
                        Err(e) => {
                            assert!(both, "{}", what);
                            assert_eq!(e, UnsupportedSearch::BothOrientations);
                        }
                    }
                    // The batched matching statistics, with the LCS array and the BV
                    let mut with_lcs: Vec<Vec<(usize, Range<usize>)>> = vec![vec![]; queries.len()];
                    variant.matching_statistics_batched_with(&queries, &lcs, choice, |r, _, d, interval| with_lcs[r].push((d, interval.clone())));
                    let engine = MatchingStatisticsIndex { canonical: both, ..forward };
                    let expected_ms: Vec<Vec<(usize, Range<usize>)>> = queries.iter().map(|q| engine.matching_statistics(q)).collect();
                    assert_eq!(with_lcs, expected_ms, "{}, matching statistics", what);
                    let mut with_bv: Vec<Vec<(usize, Range<usize>)>> = vec![vec![]; queries.len()];
                    variant.matching_statistics_bv_batched_with(&queries, &sufgroups, choice, |r, _, d, interval| with_bv[r].push((d, interval.clone())));
                    assert_eq!(with_bv, expected_ms, "{}, matching statistics with the BV", what);
                    // The same with the orientations
                    let expected_oriented: Vec<Vec<(usize, Range<usize>, Orientation)>> = queries.iter().map(|q| engine.matching_statistics_oriented(q)).collect();
                    assert_eq!(expected_oriented.iter().flatten().any(|x| x.2 == Orientation::Reverse), both, "{}", what);
                    let mut with_lcs: Vec<Vec<(usize, Range<usize>, Orientation)>> = vec![vec![]; queries.len()];
                    variant.matching_statistics_batched_oriented_with(&queries, &lcs, choice, |r, _, d, interval, orientation| with_lcs[r].push((d, interval.clone(), orientation)));
                    assert_eq!(with_lcs, expected_oriented, "{}, matching statistics with orientations", what);
                    let mut with_bv: Vec<Vec<(usize, Range<usize>, Orientation)>> = vec![vec![]; queries.len()];
                    variant.matching_statistics_bv_batched_oriented_with(&queries, &sufgroups, choice, |r, _, d, interval, orientation| with_bv[r].push((d, interval.clone(), orientation)));
                    assert_eq!(with_bv, expected_oriented, "{}, matching statistics with orientations and the BV", what);
                }
            }
        }
    }

    // load_optimized loads a bit matrix index as the interleaved matrix that converting it after
    // loading gives (with and without select support in the file, and builds none), and the other
    // index types as load does.
    #[test]
    fn load_optimized_converts_the_bit_matrix() {
        let seqs: Vec<Vec<u8>> = (0..6_u64).map(|i| crate::util::gen_random_dna_string(300 + 31 * i as usize, 21 + i)).collect();
        let serialized = |variant: &SbwtIndexVariant| {
            let mut buf = vec![];
            variant.serialize(&mut buf).unwrap();
            buf
        };
        for k in [5, 31] {
            for select in [false, true] {
                let (matrix, _) = crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true).build_select_support(select).run();
                let file = serialized(&SbwtIndexVariant::new(SbwtIndexType::SubsetMatrix(matrix.clone()), RevCompProperty::Closed));
                let expected = {
                    let (ss, n_kmers, k, c, lut) = matrix.into_parts();
                    SbwtIndex::from_parts(SubsetInterleavedMatrix::new_from_bit_vectors(ss.into_bitvectors()), n_kmers, k, c, lut)
                };
                let loaded = SbwtIndexVariant::load_optimized(&mut file.as_slice()).unwrap();
                assert_eq!(loaded.rev_comp, RevCompProperty::Closed);
                match loaded.index {
                    SbwtIndexType::SubsetInterleavedMatrix(loaded) => {
                        assert!(!loaded.sbwt().has_select_support());
                        assert_eq!(loaded, expected, "k = {}, select = {}", k, select);
                    }
                    _ => panic!("expected the interleaved matrix"),
                }
            }
            // The other types as with load
            let (interleaved, _) = crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true).subset_seq::<SubsetInterleavedMatrix>().run();
            let file = serialized(&SbwtIndexVariant::new(SbwtIndexType::SubsetInterleavedMatrix(interleaved.clone()), RevCompProperty::Closed));
            assert!(matches!(SbwtIndexVariant::load_optimized(&mut file.as_slice()).unwrap().index, SbwtIndexType::SubsetInterleavedMatrix(loaded) if loaded == interleaved));
            let (correction_sets, _) = crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true).subset_seq::<SubsetCorrectionSets>().run();
            let file = serialized(&SbwtIndexVariant::new(SbwtIndexType::SubsetCorrectionSets(correction_sets.clone()), RevCompProperty::Closed));
            assert!(matches!(SbwtIndexVariant::load_optimized(&mut file.as_slice()).unwrap().index, SbwtIndexType::SubsetCorrectionSets(loaded) if loaded == correction_sets));
        }
    }
}
