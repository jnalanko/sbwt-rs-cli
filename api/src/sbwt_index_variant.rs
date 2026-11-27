//! A wrapper for [`SbwtIndex<SS>`] that can hold an index with any [SubsetSeq] implementation that is defined in the crate.

use std::io::Write;

use crate::{LcsArray, PrefixLookupTable, RevCompProperty, SbwtIndex, MatchingStatisticsIndex, SubsetCorrectionSets, SubsetMatrix, SubsetInterleavedMatrix, SubsetSeq, compact_int_vector::CompactIntVector, dbg::Dbg};

/// The suffix of the type identifier in the file of a [RevCompProperty::Closed] index.
pub const REV_COMP_CLOSED_SUFFIX: &[u8] = b"/rc-closed";

/// The suffix of the type identifier in the file of a [RevCompProperty::Disjoint] index. A
/// [RevCompProperty::Unknown] index has no suffix, as every file written before the property
/// existed.
pub const REV_COMP_DISJOINT_SUFFIX: &[u8] = b"/rc-disjoint";

// The suffix of the files written by the integration before RevCompProperty, read as Disjoint
// (written only by the one-orientation build) and never written.
const LEGACY_ONE_ORIENTATION_SUFFIX: &[u8] = b"/one-orientation";

// The suffix of the type identifier for a property.
fn rev_comp_suffix(property: RevCompProperty) -> &'static [u8] {
    match property {
        RevCompProperty::Unknown => b"",
        RevCompProperty::Closed => REV_COMP_CLOSED_SUFFIX,
        RevCompProperty::Disjoint => REV_COMP_DISJOINT_SUFFIX,
    }
}

// The type identifier without the suffix of the property, and the property.
fn split_rev_comp(type_id: &[u8]) -> (&[u8], RevCompProperty) {
    if let Some(base) = type_id.strip_suffix(REV_COMP_CLOSED_SUFFIX) {
        (base, RevCompProperty::Closed)
    } else if let Some(base) = type_id.strip_suffix(REV_COMP_DISJOINT_SUFFIX) {
        (base, RevCompProperty::Disjoint)
    } else if let Some(base) = type_id.strip_suffix(LEGACY_ONE_ORIENTATION_SUFFIX) {
        (base, RevCompProperty::Disjoint)
    } else {
        (type_id, RevCompProperty::Unknown)
    }
}

/// An enum listing SbwtIndex types built on different subset rank implementations provided in this crate. 
pub enum SbwtIndexVariant {
    SubsetMatrix(SbwtIndex<SubsetMatrix>),
    SubsetCorrectionSets(SbwtIndex<SubsetCorrectionSets>),
    SubsetInterleavedMatrix(SbwtIndex<SubsetInterleavedMatrix>),
}

/// Calls `sbwt.$method$args` on the [SbwtIndex] wrapped inside whichever variant `$self` is.
/// Used to forward [SbwtIndex] methods to [SbwtIndexVariant] without repeating the match arms
/// for every variant at every method.
macro_rules! forward {
    ($self:expr, $method:ident $args:tt) => {
        match $self {
            SbwtIndexVariant::SubsetMatrix(sbwt) => sbwt.$method $args,
            SbwtIndexVariant::SubsetCorrectionSets(sbwt) => sbwt.$method $args,
            SbwtIndexVariant::SubsetInterleavedMatrix(sbwt) => sbwt.$method $args,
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
    pub fn build_select(&mut self) { forward!(self, build_select()) }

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
    pub fn set_lookup_table(&mut self, prefix_lookup_table: PrefixLookupTable) { forward!(self, set_lookup_table(prefix_lookup_table)) }

    /// See [SbwtIndex::get_lookup_table].
    pub fn get_lookup_table(&self) -> &PrefixLookupTable { forward!(self, get_lookup_table()) }

    /// Returns the number of sets in the range `[0, i)` that have character `c`. See [SubsetSeq::rank].
    pub fn rank(&self, c: u8, i: usize) -> usize {
        match self {
            SbwtIndexVariant::SubsetMatrix(sbwt) => sbwt.sbwt().rank(c, i),
            SbwtIndexVariant::SubsetCorrectionSets(sbwt) => sbwt.sbwt().rank(c, i),
            SbwtIndexVariant::SubsetInterleavedMatrix(sbwt) => sbwt.sbwt().rank(c, i),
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
        match self {
            SbwtIndexVariant::SubsetMatrix(sbwt) => LcsArray::from_sbwt(sbwt, n_threads, optimize_peak_ram),
            SbwtIndexVariant::SubsetCorrectionSets(sbwt) => LcsArray::from_sbwt(sbwt, n_threads, optimize_peak_ram),
            SbwtIndexVariant::SubsetInterleavedMatrix(sbwt) => LcsArray::from_sbwt(sbwt, n_threads, optimize_peak_ram),
        }
    }

    pub fn build_lookup_table(&self, prefix_len: usize) -> PrefixLookupTable {
        match self {
            SbwtIndexVariant::SubsetMatrix(sbwt_index) => PrefixLookupTable::new(sbwt_index, prefix_len),
            SbwtIndexVariant::SubsetCorrectionSets(sbwt_index) => PrefixLookupTable::new(sbwt_index, prefix_len),
            SbwtIndexVariant::SubsetInterleavedMatrix(sbwt_index) => PrefixLookupTable::new(sbwt_index, prefix_len),
        }
    }

    /// Serializes an index that is wrapped in an enum describing the used subset rank structure type.
    /// The format includes a type identifier so the correct variant can later be loaded with [SbwtIndexVariant::load].
    ///
    /// The type identifier gets the suffix of the [RevCompProperty] of the index
    /// ([REV_COMP_CLOSED_SUFFIX], [REV_COMP_DISJOINT_SUFFIX], none for Unknown), which
    /// [SbwtIndexVariant::load] removes again.
    pub fn serialize(&self, out: &mut impl std::io::Write) -> std::io::Result<usize> {
        let mut type_id = match self {
            SbwtIndexVariant::SubsetMatrix(_) => b"SubsetMatrix".to_vec(),
            SbwtIndexVariant::SubsetCorrectionSets(_) => b"SubsetCorrectionSets".to_vec(),
            SbwtIndexVariant::SubsetInterleavedMatrix(_) => b"SubsetInterleavedMatrix".to_vec(),
        };
        type_id.extend_from_slice(rev_comp_suffix(self.rev_comp_property()));
        out.write_all(&(type_id.len() as u64).to_le_bytes())?;
        out.write_all(&type_id)?;
        forward!(self, serialize(out))
    }

    /// Loads an index that was stored with [SbwtIndexVariant::serialize]. This includes a type identifier
    /// to load the correct subset rank variant.
    ///
    /// The index gets the [RevCompProperty] saved with it (Unknown for a file without one).
    pub fn load(input: &mut impl std::io::Read) -> Result<Self, Box<dyn std::error::Error>> {
        let type_id_len = byteorder::ReadBytesExt::read_u64::<byteorder::LittleEndian>(input).unwrap();
        let mut type_id = vec![0_u8; type_id_len as usize];
        input.read_exact(&mut type_id)?;
        let (type_id, property) = split_rev_comp(&type_id);
        let mut index = Self::load_type(type_id, input)?;
        index.set_rev_comp_property(property);
        Ok(index)
    }

    /// Like [SbwtIndexVariant::load], but an index of the bit matrix ([SubsetMatrix], rank9) is
    /// loaded as the interleaved matrix ([SubsetInterleavedMatrix]), for faster and batched
    /// searches: each row is converted a chunk at a time while it is read, and the rank and select
    /// supports in the file are not kept, so the peak memory is about the interleaved matrix. No
    /// select support is built: call [SbwtIndex::build_select] if it is needed. Indexes of the
    /// other types are loaded as with [SbwtIndexVariant::load]. The file is not changed.
    pub fn load_optimized(input: &mut impl std::io::Read) -> Result<Self, Box<dyn std::error::Error>> {
        let type_id_len = byteorder::ReadBytesExt::read_u64::<byteorder::LittleEndian>(input)?;
        let mut type_id = vec![0_u8; type_id_len as usize];
        input.read_exact(&mut type_id)?;
        let (type_id, property) = split_rev_comp(&type_id);
        let mut index = if type_id == b"SubsetMatrix" {
            SbwtIndexVariant::SubsetInterleavedMatrix(SbwtIndex::<SubsetInterleavedMatrix>::load_with(input, SubsetInterleavedMatrix::load_from_subset_matrix)?)
        } else {
            Self::load_type(type_id, input)?
        };
        index.set_rev_comp_property(property);
        Ok(index)
    }

    /// [SbwtIndex::rev_comp_property] of the wrapped index.
    pub fn rev_comp_property(&self) -> RevCompProperty { forward!(self, rev_comp_property()) }

    /// [SbwtIndex::set_rev_comp_property] on the wrapped index.
    pub fn set_rev_comp_property(&mut self, property: RevCompProperty) { forward!(self, set_rev_comp_property(property)) }

    /// [SbwtIndex::find_rev_comp_property] of the wrapped index.
    pub fn find_rev_comp_property(&self, n_threads: usize) -> RevCompProperty { forward!(self, find_rev_comp_property(n_threads)) }

    /// [SbwtIndex::count_reverse_complements] of the wrapped index.
    pub fn count_reverse_complements(&self, n_threads: usize) -> crate::RevCompCounts { forward!(self, count_reverse_complements(n_threads)) }

    // The index of type `type_id` (the start of the file, read by the caller) from `input`.
    fn load_type(type_id: &[u8], input: &mut impl std::io::Read) -> Result<Self, Box<dyn std::error::Error>> {
        if type_id == b"SubsetMatrix" {
            Ok(SbwtIndexVariant::SubsetMatrix(SbwtIndex::<SubsetMatrix>::load(input)?))
        } else if type_id == b"SubsetCorrectionSets" {
            Ok(SbwtIndexVariant::SubsetCorrectionSets(SbwtIndex::<SubsetCorrectionSets>::load(input)?))
        } else if type_id == b"SubsetInterleavedMatrix" {
            Ok(SbwtIndexVariant::SubsetInterleavedMatrix(SbwtIndex::<SubsetInterleavedMatrix>::load(input)?))
        } else {
            Err("Unknown SBWT index type".into())
        }
    }

    pub fn get_streaming_index<'a>(&'a self, lcs: &'a LcsArray) -> MatchingStatisticsIndex<'a, Self, LcsArray> {
        MatchingStatisticsIndex{support: lcs, extend_right: self, canonical: self.rev_comp_property() == RevCompProperty::Disjoint, n: self.n_sets(), k: self.k()}
    }

    // &mut self because needs to build select support if it does not exist.
    pub fn parallel_export_unitigs<W: Write + Send + Sync>(&mut self, out: &mut W, lcs: Option<&LcsArray>, n_threads: usize) {
        match self {
            SbwtIndexVariant::SubsetMatrix(sbwt) => {
                sbwt.build_select();
                Dbg::new(sbwt, lcs, n_threads).parallel_export_unitigs(out, n_threads);
            }
            SbwtIndexVariant::SubsetCorrectionSets(sbwt) => {
                sbwt.build_select();
                Dbg::new(sbwt, lcs, n_threads).parallel_export_unitigs(out, n_threads);
            }
            SbwtIndexVariant::SubsetInterleavedMatrix(sbwt) => {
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
        forward!(&self, extend_right(I, c)) // The match statement happens here
    }
}
#[cfg(test)]
mod tests {
    use super::*;

    // The RevCompProperty is saved in the type identifier and restored by load and load_optimized;
    // an Unknown index is saved exactly as before; the suffix of the earlier one-orientation files
    // is read as Disjoint.
    #[test]
    fn rev_comp_property_saved_and_loaded() {
        let seqs: Vec<Vec<u8>> = (0..4_u64).map(|i| crate::util::gen_random_dna_string(200 + 31 * i as usize, 5 + i)).collect();
        let k = 21;
        let matrix = crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).run().0;
        let variants = [
            SbwtIndexVariant::SubsetMatrix(matrix.clone()),
            SbwtIndexVariant::SubsetCorrectionSets(crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).subset_seq::<SubsetCorrectionSets>().run().0),
            SbwtIndexVariant::SubsetInterleavedMatrix(crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).subset_seq::<SubsetInterleavedMatrix>().run().0),
        ];
        for mut variant in variants {
            assert_eq!(variant.rev_comp_property(), RevCompProperty::Unknown);
            for property in [RevCompProperty::Unknown, RevCompProperty::Closed, RevCompProperty::Disjoint] {
                variant.set_rev_comp_property(property);
                let mut file = vec![];
                variant.serialize(&mut file).unwrap();
                // The type identifier: the type name, with the suffix of the property
                let type_id_len = u64::from_le_bytes(file[..8].try_into().unwrap()) as usize;
                let type_id = &file[8..8 + type_id_len];
                assert_eq!(type_id.ends_with(REV_COMP_CLOSED_SUFFIX), property == RevCompProperty::Closed);
                assert_eq!(type_id.ends_with(REV_COMP_DISJOINT_SUFFIX), property == RevCompProperty::Disjoint);
                if property == RevCompProperty::Unknown {
                    // The same bytes as before the mark existed: the type name, then the index
                    let mut expected = vec![];
                    expected.extend_from_slice(&(type_id_len as u64).to_le_bytes());
                    expected.extend_from_slice(type_id);
                    forward!(&variant, serialize(&mut expected)).unwrap();
                    assert_eq!(file, expected);
                    assert!([&b"SubsetMatrix"[..], b"SubsetCorrectionSets", b"SubsetInterleavedMatrix"].contains(&type_id));
                }
                let loaded = SbwtIndexVariant::load(&mut file.as_slice()).unwrap();
                assert_eq!(loaded.rev_comp_property(), property);
                let optimized = SbwtIndexVariant::load_optimized(&mut file.as_slice()).unwrap();
                assert_eq!(optimized.rev_comp_property(), property);
                if property == RevCompProperty::Disjoint {
                    // The same index with the earlier suffix
                    let base_len = type_id_len - REV_COMP_DISJOINT_SUFFIX.len();
                    let mut legacy = vec![];
                    legacy.extend_from_slice(&((base_len + LEGACY_ONE_ORIENTATION_SUFFIX.len()) as u64).to_le_bytes());
                    legacy.extend_from_slice(&type_id[..base_len]);
                    legacy.extend_from_slice(LEGACY_ONE_ORIENTATION_SUFFIX);
                    legacy.extend_from_slice(&file[8 + type_id_len..]);
                    assert_eq!(SbwtIndexVariant::load(&mut legacy.as_slice()).unwrap().rev_comp_property(), RevCompProperty::Disjoint);
                    assert_eq!(SbwtIndexVariant::load_optimized(&mut legacy.as_slice()).unwrap().rev_comp_property(), RevCompProperty::Disjoint);
                }
                match (&variant, &loaded) {
                    (SbwtIndexVariant::SubsetMatrix(a), SbwtIndexVariant::SubsetMatrix(b)) => assert_eq!(a, b),
                    (SbwtIndexVariant::SubsetCorrectionSets(a), SbwtIndexVariant::SubsetCorrectionSets(b)) => assert_eq!(a, b),
                    (SbwtIndexVariant::SubsetInterleavedMatrix(a), SbwtIndexVariant::SubsetInterleavedMatrix(b)) => assert_eq!(a, b),
                    _ => panic!("loaded a different index type"),
                }
            }
        }
        // The property is part of equality
        let mut marked = matrix.clone();
        marked.set_rev_comp_property(RevCompProperty::Disjoint);
        assert_ne!(marked, matrix);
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
                let file = serialized(&SbwtIndexVariant::SubsetMatrix(matrix.clone()));
                let expected = {
                    let rev_comp = matrix.rev_comp_property(); // Not part of the parts
                    let (ss, n_kmers, k, c, lut) = matrix.into_parts();
                    let mut expected = SbwtIndex::from_parts(SubsetInterleavedMatrix::new_from_bit_vectors(ss.into_bitvectors()), n_kmers, k, c, lut);
                    expected.set_rev_comp_property(rev_comp);
                    expected
                };
                match SbwtIndexVariant::load_optimized(&mut file.as_slice()).unwrap() {
                    SbwtIndexVariant::SubsetInterleavedMatrix(loaded) => {
                        assert!(!loaded.sbwt().has_select_support());
                        assert_eq!(loaded, expected, "k = {}, select = {}", k, select);
                    }
                    _ => panic!("expected the interleaved matrix"),
                }
            }
            // The other types as with load
            let (interleaved, _) = crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true).subset_seq::<SubsetInterleavedMatrix>().run();
            let file = serialized(&SbwtIndexVariant::SubsetInterleavedMatrix(interleaved.clone()));
            assert!(matches!(SbwtIndexVariant::load_optimized(&mut file.as_slice()).unwrap(), SbwtIndexVariant::SubsetInterleavedMatrix(loaded) if loaded == interleaved));
            let (correction_sets, _) = crate::BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true).subset_seq::<SubsetCorrectionSets>().run();
            let file = serialized(&SbwtIndexVariant::SubsetCorrectionSets(correction_sets.clone()));
            assert!(matches!(SbwtIndexVariant::load_optimized(&mut file.as_slice()).unwrap(), SbwtIndexVariant::SubsetCorrectionSets(loaded) if loaded == correction_sets));
        }
    }
}
