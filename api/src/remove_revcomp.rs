//! [RemoveRevComp]: a one-orientation index ([crate::RevCompProperty::Disjoint]) with one k-mer of
//! every pair of a k-mer and its reverse complement in an existing index, without the original
//! data.

use std::io::Write;
use std::path::PathBuf;

use crate::dbg::Dbg;
use crate::{BitPackedKmerSortingDisk, FastXReader, LcsArray, OrientationSelectionStats, RevCompProperty, SbwtIndex, SeqStreamWithOrientations, SubsetSeq, Sufgroups};

/// Builds a one-orientation index from an existing index: half the k-mers of an index built with
/// reverse complements; a k-mer whose reverse complement is not in the index is kept. Steps:
/// 1. the unitigs of the index, to a temporary file in `temp_dir` (with the suffix-group bit vector
///    of the index, given with [RemoveRevComp::sufgroups] or computed); the unitigs of
///    [Dbg::iter_unitigs_with_callback], their text built in parallel;
/// 2. one k-mer of every pair, in maximal runs per unitig, to a second temporary file
///    ([crate::select_one_orientation]);
/// 3. the orientations of the kept sequences, so that neighbouring ones link up
///    ([crate::optimize_unitig_orientation]), and the new index built from them in those
///    orientations ([BitPackedKmerSortingDisk] with `one_orientation`), of the same subset sequence
///    type, k and prefix lookup table length as the input.
///
/// The new index can be built in another subset sequence type with [RemoveRevComp::subset_seq],
/// without building it in the type of the input first.
///
/// If no k-mer of the index has its reverse complement in it, nothing is removed and nothing is
/// built: the result is the input index, marked Disjoint, with select support (the unitig export
/// needs it: built if the input had none, and kept). The temporary files are removed. With
/// another output type ([RemoveRevComp::subset_seq]), the input is converted to it from its rows
/// (with select support).
///
/// An input index already marked Disjoint is trusted and returned at once, as it is: nothing is
/// exported or checked, and the statistics are all zero ([RemoveRevCompStats::rebuilt] false).
///
/// ```ignore
/// let result = sbwt::RemoveRevComp::new(index).sufgroups(bv).n_threads(16).mem_gb(32).temp_dir("tmp").run();
/// ```
pub struct RemoveRevComp<SS: SubsetSeq, T: SubsetSeq = SS> {
    index: SbwtIndex<SS>,
    sufgroups: Option<Sufgroups>,
    n_threads: usize,
    mem_gb: usize,
    temp_dir: PathBuf,
    build_lcs: bool,
    build_sufgroups: bool,
    output_type: std::marker::PhantomData<T>,
}

/// What [RemoveRevComp::run] did, with the time of each step in seconds.
#[derive(Clone, Debug)]
pub struct RemoveRevCompStats {
    /// The unitigs read and the k-mers kept ([crate::select_one_orientation]).
    pub selection: OrientationSelectionStats,
    /// Whether a new index was built (false: nothing to remove).
    pub rebuilt: bool,
    /// Kept sequences reverse complemented by the orientation step.
    pub n_reversed: usize,
    pub t_export: f64,
    pub t_select: f64,
    pub t_reorient: f64,
    pub t_build: f64,
}

/// The result of [RemoveRevComp::run]: the one-orientation index, its LCS array and suffix-group bit
/// vector if they were asked for (not when nothing was rebuilt), and the statistics.
pub struct RemoveRevCompResult<SS: SubsetSeq> {
    pub index: SbwtIndex<SS>,
    pub lcs: Option<LcsArray>,
    pub sufgroups: Option<Sufgroups>,
    pub stats: RemoveRevCompStats,
}

// A temporary file, removed when dropped
struct TempPath(PathBuf);

impl Drop for TempPath {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

impl<SS: SubsetSeq + Send + Sync + 'static> RemoveRevComp<SS> {
    /// Settings as in [BitPackedKmerSortingDisk::new]: 4 threads, 8 GB for the construction,
    /// temporary files in the current directory; no LCS array or suffix-group bit vector built;
    /// the output in the subset sequence type of the input.
    pub fn new(index: SbwtIndex<SS>) -> Self {
        Self { index, sufgroups: None, n_threads: 4, mem_gb: 8, temp_dir: PathBuf::from("."), build_lcs: false, build_sufgroups: false, output_type: std::marker::PhantomData }
    }
}

impl<SS: SubsetSeq + Send + Sync + 'static, T: SubsetSeq + Send + Sync + 'static> RemoveRevComp<SS, T> {
    /// The subset sequence type `T2` of the output index, as [BitPackedKmerSortingDisk::subset_seq].
    pub fn subset_seq<T2: SubsetSeq + Send + Sync + 'static>(self) -> RemoveRevComp<SS, T2> {
        let Self { index, sufgroups, n_threads, mem_gb, temp_dir, build_lcs, build_sufgroups, output_type: _ } = self;
        RemoveRevComp { index, sufgroups, n_threads, mem_gb, temp_dir, build_lcs, build_sufgroups, output_type: std::marker::PhantomData }
    }

    /// The suffix-group bit vector of the input index (e.g. loaded from its `.sufgroups` file, or
    /// [Sufgroups::from_lcs]); computed from the index if not given.
    pub fn sufgroups(mut self, sufgroups: Sufgroups) -> Self {
        assert_eq!(sufgroups.len(), self.index.n_sets(), "the suffix-group bit vector does not belong to the index");
        self.sufgroups = Some(sufgroups);
        self
    }

    pub fn n_threads(mut self, n_threads: usize) -> Self {
        self.n_threads = n_threads;
        self
    }

    /// Memory for the construction of the new index, as [BitPackedKmerSortingDisk::mem_gb].
    pub fn mem_gb(mut self, mem_gb: usize) -> Self {
        self.mem_gb = mem_gb;
        self
    }

    /// The directory of the temporary files (the unitigs, the kept sequences, and those of the
    /// construction).
    pub fn temp_dir(mut self, temp_dir: impl Into<PathBuf>) -> Self {
        self.temp_dir = temp_dir.into();
        self
    }

    /// Also build the LCS array of the new index.
    pub fn build_lcs(mut self, enable: bool) -> Self {
        self.build_lcs = enable;
        self
    }

    /// Also build the suffix-group bit vector of the new index.
    pub fn build_sufgroups(mut self, enable: bool) -> Self {
        self.build_sufgroups = enable;
        self
    }

    pub fn run(self) -> RemoveRevCompResult<T> {
        let Self { mut index, sufgroups, n_threads, mem_gb, temp_dir, build_lcs, build_sufgroups, output_type: _ } = self;
        let (k, precalc_length, n_kmers_in) = (index.k(), index.get_lookup_table().prefix_length, index.n_kmers());
        let tag = format!("{}-{:p}", std::process::id(), &index as *const _);
        if index.rev_comp_property() == RevCompProperty::Disjoint {
            log::info!("The index is marked as a one-orientation index (Disjoint): nothing to remove");
            let stats = RemoveRevCompStats { selection: OrientationSelectionStats::default(), rebuilt: false, n_reversed: 0, t_export: 0.0, t_select: 0.0, t_reorient: 0.0, t_build: 0.0 };
            return RemoveRevCompResult { index: into_type(index), lcs: None, sufgroups: None, stats };
        }

        // 1. The unitigs, with the suffix-group bit vector of the index
        let t = std::time::Instant::now();
        if !index.sbwt().has_select_support() {
            log::info!("Building select support for the unitig export");
            index.build_select();
        }
        let unitigs_path = TempPath(temp_dir.join(format!("remove-revcomp-{}-unitigs.fna", tag)));
        let sufgroups = {
            let dbg = match sufgroups {
                Some(sufgroups) => Dbg::new_with_k_minus_1_marks(&index, sufgroups.into_marks()),
                None => {
                    log::info!("Computing the suffix-group bit vector from the index");
                    Dbg::new(&index, None, n_threads)
                }
            };
            log::info!("Exporting the unitigs to {}", unitigs_path.0.display());
            let mut out = std::io::BufWriter::new(std::fs::File::create(&unitigs_path.0).unwrap());
            export_unitigs(&dbg, &mut out, n_threads);
            out.flush().unwrap();
            Sufgroups::new(dbg.into_marks().0)
        };
        let t_export = t.elapsed().as_secs_f64();

        // 2. One orientation of every pair
        let t = std::time::Instant::now();
        let kept_path = TempPath(temp_dir.join(format!("remove-revcomp-{}-kept.fna", tag)));
        log::info!("Selecting one k-mer of every reverse complement pair into {}", kept_path.0.display());
        let selection = {
            let reader = FastXReader::new(&unitigs_path.0).unwrap();
            let mut out = std::io::BufWriter::new(std::fs::File::create(&kept_path.0).unwrap());
            let selection = crate::select_one_orientation(&index, &sufgroups, reader, &mut out, n_threads).unwrap();
            out.flush().unwrap();
            selection
        };
        drop(unitigs_path);
        drop(sufgroups);
        let t_select = t.elapsed().as_secs_f64();
        assert_eq!(selection.n_kmers_in, n_kmers_in, "the unitigs do not have the k-mers of the index exactly once");

        // Nothing to remove
        if selection.n_kmers_out == n_kmers_in {
            log::info!("No k-mer has its reverse complement in the index: nothing to remove");
            index.set_rev_comp_property(RevCompProperty::Disjoint);
            let stats = RemoveRevCompStats { selection, rebuilt: false, n_reversed: 0, t_export, t_select, t_reorient: 0.0, t_build: 0.0 };
            return RemoveRevCompResult { index: into_type(index), lcs: None, sufgroups: None, stats };
        }
        drop(index); // The input index is not needed any more

        // 3. The orientations, and the new index from the kept sequences in those orientations
        let t = std::time::Instant::now();
        log::info!("Choosing the orientations of the kept sequences");
        let orientations = crate::optimize_unitig_orientation(FastXReader::new(&kept_path.0).unwrap(), k);
        let n_reversed = orientations.iter().filter(|o| **o == crate::Orientation::Reverse).count();
        let t_reorient = t.elapsed().as_secs_f64();
        let t = std::time::Instant::now();
        log::info!("Building the one-orientation index ({} of {} sequences reverse complemented)", n_reversed, orientations.len());
        let reader = SeqStreamWithOrientations::new(FastXReader::new(&kept_path.0).unwrap(), orientations);
        let builder = BitPackedKmerSortingDisk::new(reader, k).subset_seq::<T>().mem_gb(mem_gb).temp_dir(&temp_dir)
            .n_threads(n_threads).one_orientation(true).build_lcs(build_lcs).precalc_length(precalc_length);
        let (index, lcs, sufgroups) = if build_sufgroups {
            let (index, lcs, sufgroups) = builder.run_with_sufgroups();
            (index, lcs, Some(sufgroups))
        } else {
            let (index, lcs) = builder.run();
            (index, lcs, None)
        };
        drop(kept_path);
        let t_build = t.elapsed().as_secs_f64();
        assert_eq!(selection.n_kmers_out, index.n_kmers(), "the new index does not have the selected k-mers");
        if k % 2 == 1 {
            // Every k-mer without a reverse complement is kept, and one of every pair
            assert_eq!(2 * index.n_kmers(), n_kmers_in + selection.n_unpaired, "the new index does not have one k-mer of every pair");
        }
        let stats = RemoveRevCompStats { selection, rebuilt: true, n_reversed, t_export, t_select, t_reorient, t_build };
        RemoveRevCompResult { index, lcs, sufgroups, stats }
    }
}

// The unitigs of `dbg` in FASTA (each sequence on one line, the header ">u"), in the order in which
// Dbg::iter_unitigs_with_callback finds them. As Dbg::parallel_export_unitigs, but every thread
// builds the text of its unitigs into its own buffer, and takes the lock of `out` only to write a
// full buffer (EXPORT_BUFFER bytes): Dbg::parallel_export_unitigs builds the text of each unitig
// while holding the lock, which reads its first k-mer with k inverse LF steps (selects), so that
// the export runs on one thread at a time.
fn export_unitigs<SS: SubsetSeq + Send + Sync, W: Write + Send>(dbg: &Dbg<SS>, out: &mut W, n_threads: usize) {
    use std::sync::Mutex;
    const EXPORT_BUFFER: usize = 1 << 20;
    let n_threads = n_threads.max(1);
    let out = Mutex::new(out);
    // One buffer per thread of the pool of iter_unitigs_with_callback (indexed by the thread's
    // index in that pool), each locked only by its own thread
    let buffers: Vec<Mutex<Vec<u8>>> = (0..n_threads).map(|_| Mutex::new(Vec::with_capacity(EXPORT_BUFFER + 4096))).collect();
    let flush = |buffer: &mut Vec<u8>| {
        out.lock().unwrap().write_all(buffer).unwrap();
        buffer.clear();
    };
    dbg.iter_unitigs_with_callback(|nodes| {
        let mut buffer = buffers[rayon::current_thread_index().unwrap_or(0) % n_threads].lock().unwrap();
        buffer.extend_from_slice(b">u\n");
        dbg.push_unitig_string(nodes, &mut buffer);
        buffer.push(b'\n');
        if buffer.len() >= EXPORT_BUFFER {
            flush(&mut buffer);
        }
    }, n_threads);
    for buffer in &buffers {
        flush(&mut buffer.lock().unwrap());
    }
}

// The index in the subset sequence type T: as it is if T is its type, otherwise converted from its
// rows, with the same C array, prefix lookup table and RevCompProperty, and select support if
// it had it.
fn into_type<SS: SubsetSeq + 'static, T: SubsetSeq + 'static>(index: SbwtIndex<SS>) -> SbwtIndex<T> {
    let index: Box<dyn std::any::Any> = Box::new(index);
    match index.downcast::<SbwtIndex<T>>() {
        Ok(same) => *same,
        Err(index) => {
            let index = *index.downcast::<SbwtIndex<SS>>().unwrap();
            let property = index.rev_comp_property();
            log::info!("Converting the index to the output type");
            let (ss, n_kmers, k, c_array, prefix_lookup_table) = index.into_parts();
            let had_select = ss.has_select_support();
            let mut converted = T::new_from_bit_vectors(ss.into_bitvectors());
            if had_select {
                converted.build_select();
            }
            let mut index = SbwtIndex::<T>::from_parts(converted, n_kmers, k, c_array, prefix_lookup_table);
            index.set_rev_comp_property(property);
            index
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::BitPackedKmerSortingMem;

    // From an index with reverse complements: one k-mer of every pair, Disjoint, the k-mers of
    // the input in one orientation; from a one-orientation index: the input, marked; from an
    // index marked Disjoint: the input as it is.
    #[test]
    fn remove_revcomp_keeps_one_orientation() {
        let k = 21;
        let seqs: Vec<Vec<u8>> = (0..5_u64).map(|i| crate::util::gen_random_dna_string(400, 500 + i)).collect();
        let temp = std::env::temp_dir().join(format!("sbwt-remove-revcomp-test-{}", std::process::id()));
        std::fs::create_dir_all(&temp).unwrap();
        let (full, _) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true).run();
        let n_full = full.n_kmers();
        let result = RemoveRevComp::new(full.clone()).n_threads(2).mem_gb(1).temp_dir(&temp).build_sufgroups(true).run();
        assert!(result.stats.rebuilt);
        assert_eq!(2 * result.index.n_kmers(), n_full);
        assert_eq!(result.index.rev_comp_property(), RevCompProperty::Disjoint);
        assert!(result.index.check_one_orientation(2).is_ok());
        assert_eq!(result.sufgroups.as_ref().unwrap().len(), result.index.n_sets());
        // Every k-mer of the full index is in the result in one orientation
        let mut kmers = Vec::new();
        full.visit_all_kmers(|x| kmers.push(x.to_vec()));
        let slices: Vec<&[u8]> = kmers.iter().map(|x| x.as_slice()).collect();
        assert!(result.index.lookup_kmers(&slices, true).iter().all(|r| r[0].is_some()));
        // Nothing to remove: the input, marked
        let mut unmarked = result.index.clone();
        unmarked.set_rev_comp_property(RevCompProperty::Unknown);
        let again = RemoveRevComp::new(unmarked).n_threads(2).mem_gb(1).temp_dir(&temp).run();
        assert!(!again.stats.rebuilt);
        assert_eq!(again.stats.selection.n_kmers_in, result.index.n_kmers());
        let mut expected = result.index.clone();
        expected.build_select(); // The input is returned with select support
        assert_eq!(again.index.sbwt, expected.sbwt);
        assert_eq!(again.index.rev_comp_property(), RevCompProperty::Disjoint);
        // Marked Disjoint: returned at once, as it is
        let marked = RemoveRevComp::new(result.index.clone()).n_threads(2).mem_gb(1).temp_dir(&temp).run();
        assert!(!marked.stats.rebuilt);
        assert_eq!(marked.stats.selection, OrientationSelectionStats::default());
        assert_eq!(marked.index.sbwt, result.index.sbwt);
        // Built directly in another subset sequence type (the unitigs come in any order, so the
        // orientations kept may differ from those of the first run): one k-mer of every pair
        let other = RemoveRevComp::new(full.clone()).subset_seq::<crate::SubsetInterleavedMatrix>().n_threads(2).mem_gb(1).temp_dir(&temp).run();
        assert!(other.stats.rebuilt);
        assert_eq!(other.index.rev_comp_property(), RevCompProperty::Disjoint);
        assert_eq!(2 * other.index.n_kmers(), n_full);
        assert!(other.index.check_one_orientation(2).is_ok());
        assert!(other.index.lookup_kmers(&slices, true).iter().all(|r| r[0].is_some()));
        let converted: SbwtIndex<crate::SubsetInterleavedMatrix> = into_type(result.index.clone());
        // Nothing to remove, another output type: the input converted, marked, with select support
        let mut unmarked = result.index.clone();
        unmarked.set_rev_comp_property(RevCompProperty::Unknown);
        let again = RemoveRevComp::new(unmarked).subset_seq::<crate::SubsetInterleavedMatrix>().n_threads(2).mem_gb(1).temp_dir(&temp).run();
        assert!(!again.stats.rebuilt);
        assert_eq!(again.index.rev_comp_property(), RevCompProperty::Disjoint);
        assert!(again.index.sbwt().has_select_support());
        assert_eq!(again.index.sbwt.clone().into_bitvectors(), converted.sbwt.clone().into_bitvectors());
        assert!(std::fs::read_dir(&temp).unwrap().next().is_none(), "temporary files left");
        std::fs::remove_dir_all(&temp).unwrap();
    }
}
