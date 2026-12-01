use std::cmp::max;
use std::fs::File;
use std::io;
use std::io::stdout;
use std::io::BufRead;
use std::io::BufWriter;
use std::io::Write;
use std::path::Path;
use std::path::PathBuf;
use bitvec::order::Lsb0;
use bitvec::vec::BitVec;
use jseqio::reader::DynamicFastXReader;
use sbwt::RevCompProperty;
use sbwt::dbg::Dbg;
use sbwt::sbwt_index_variant::SbwtIndexVariant;
use sbwt::*;
use sbwt::benchmark;
use std::sync::Arc;

mod check;

struct MySeqReader {
    inner: jseqio::reader::DynamicFastXReader,
}

impl sbwt::SeqStream for MySeqReader {
    fn stream_next(&mut self) -> Option<&[u8]> {
        self.inner.read_next().unwrap().map(|rec| rec.seq)
    }
}

struct MyMultiFileSeqReader {
    paths: Vec<PathBuf>,
    next_idx: usize,
    current: Option<jseqio::reader::DynamicFastXReader>,

    // Need to copy sequences to a local buffer because we can't return references
    // into the current reader because it may be freed while the caller still holds a reference.
    local_buf: Vec<u8>, 
}

impl MyMultiFileSeqReader {
    fn new(paths: Vec<PathBuf>) -> Self {
        Self {
            paths,
            next_idx: 0,
            current: None,
            local_buf: vec![]
        }
    }
}

impl sbwt::SeqStream for MyMultiFileSeqReader {
    fn stream_next(&mut self) -> Option<&[u8]> {
        loop {
            if let Some(current) = &mut self.current {
                if let Some(rec) = current.read_next().unwrap() {
                    self.local_buf.clear();
                    self.local_buf.extend_from_slice(rec.seq);
                    return Some(&self.local_buf);
                } else {
                    self.current = None; // Finished current file
                }
            }

            // Open next file if available
            if self.next_idx < self.paths.len() {
                let path = &self.paths[self.next_idx];
                self.next_idx += 1;
                self.current = Some(jseqio::reader::DynamicFastXReader::from_file(path).unwrap());
            } else {
                return None; // No more files
            }
        }
    }
}

/// Loads an SBWT index from `path`, either in the native Rust format, or, if `cpp_format` is
/// set, in the format used by the C++ API (which only supports the plain matrix representation).
fn load_index(path: &std::path::Path, cpp_format: bool) -> SbwtIndexVariant {
    let mut reader = std::io::BufReader::new(std::fs::File::open(path).unwrap());
    if cpp_format {
        SbwtIndexVariant::SubsetMatrix(load_from_cpp_plain_matrix_format(&mut reader).unwrap())
    } else {
        SbwtIndexVariant::load(&mut reader).unwrap()
    }
}

// Loads the index for queries: unless `no_convert`, an index of the bit matrix (rank9) is loaded
// as the interleaved matrix (SbwtIndexVariant::load_optimized). The C++ format is loaded as it is.
fn load_index_for_queries(path: &std::path::Path, cpp_format: bool, no_convert: bool) -> SbwtIndexVariant {
    if cpp_format || no_convert {
        return load_index(path, cpp_format);
    }
    let mut reader = std::io::BufReader::new(std::fs::File::open(path).unwrap());
    let index = SbwtIndexVariant::load_optimized(&mut reader).unwrap();
    if matches!(index, SbwtIndexVariant::SubsetInterleavedMatrix(_)) {
        log::info!("Searching on the interleaved matrix (an index of the bit matrix is converted while it is loaded; --no-convert to search the index as it is)");
    }
    index
}

/// The default `.lcs` path for the SBWT index file at `indexfile`
/// (same path with the extension replaced by `.lcs`).
fn default_lcs_path(indexfile: &std::path::Path) -> PathBuf {
    let mut p = indexfile.to_path_buf();
    p.set_extension("lcs");
    p
}

/// Loads the LCS array from `lcs_path`, if it exists. If it does not, `not_found_message`
/// is logged alongside the path to explain what happens without it.
fn load_lcs_if_exists(lcs_path: &std::path::Path, not_found_message: &str) -> Option<LcsArray> {
    match std::fs::File::open(lcs_path) {
        Ok(f) => {
            log::info!("Loading LCS array from file {}", lcs_path.display());
            let mut lcs_reader = std::io::BufReader::new(f);
            Some(LcsArray::load(&mut lcs_reader).unwrap())
        }
        Err(_) => {
            log::info!("No LCS array found at {} -> {}", lcs_path.display(), not_found_message);
            None
        }
    }
}

fn load_lcs_or_build_otherwise(lcs_path: &std::path::Path, sbwt: &SbwtIndexVariant, n_threads: usize, optimize_peak_ram: bool) -> LcsArray {
    match std::fs::File::open(lcs_path) {
        Ok(f) => {
            log::info!("Loading LCS array from file {}", lcs_path.display());
            let mut lcs_reader = std::io::BufReader::new(f);
            LcsArray::load(&mut lcs_reader).unwrap()
        }
        Err(_) => {
            log::info!("No LCS array found at {} -> building", lcs_path.display());
            sbwt.build_lcs(n_threads, optimize_peak_ram)
        }
    }
}

// sbwt is taken as mutable because we need to build select support if all_at_once is true
fn dump_kmers(sbwt: &mut SbwtIndexVariant, outfile: Option<&std::path::Path>, all_at_once: bool, include_dummies: bool, n_threads: usize) {
    let mut fileout = outfile.map(|f| BufWriter::new(File::create(f).unwrap()));
    let mut stdout = BufWriter::new(io::stdout());
    if all_at_once {
        log::info!("Reconstructing the k-mers");
        let concat = sbwt.reconstruct_padded_spectrum(n_threads);
        assert!(concat.len() % sbwt.k() == 0);

        log::info!("Writing k-mers to output");
        let n_padded_kmers = concat.len() / sbwt.k();
        for i in 0..n_padded_kmers {
            let kmer = &concat[i*sbwt.k()..(i+1)*sbwt.k()];
            if include_dummies || kmer.iter().all(|&c| c != b'$') {
                match fileout {
                    Some(ref mut fileout) => {
                        fileout.write_all(kmer).unwrap();
                        fileout.write_all(b"\n").unwrap();
                    },
                    None => {
                        stdout.write_all(kmer).unwrap();
                        stdout.write_all(b"\n").unwrap();
                    }
                }
            }
        }
    } else {
        log::info!("Building select support");
        sbwt.build_select();

        log::info!("Dumping k-mers");
        let mut buf = vec![0u8; sbwt.k() + 1];
        for i in 0..sbwt.n_sets() {
            buf.clear();
            sbwt.push_kmer_to_vec(i, &mut buf);
            buf.push(b'\n');
            if include_dummies || buf.iter().all(|&c| c != b'$') {
                match fileout {
                    Some(ref mut fileout) => {
                        fileout.write_all(&buf).unwrap();
                    },
                    None => {
                        stdout.write_all(&buf).unwrap();
                    }
                }
            }
        }
    }

}

fn dump_kmers_command(matches: &clap::ArgMatches){

    let n_threads = *matches.get_one::<usize>("threads").unwrap();
    let indexfile = matches.get_one::<std::path::PathBuf>("index").unwrap();
    let include_dummies = matches.get_flag("include-dummy-kmers");
    let all_at_once = matches.get_flag("all-at-once");
    let cpp_format = matches.get_flag("load-cpp-format");
    let outfile = matches.get_one::<std::path::PathBuf>("output");

    // Don't care if there is LCS support or not
    let mut index = load_index(indexfile, cpp_format);

    dump_kmers(&mut index, outfile.map(|f| &**f), all_at_once, include_dummies, n_threads);

}

enum InputMode {
    SingleFile(PathBuf),
    FileList(PathBuf),
}

fn read_lines(path: &PathBuf) -> Vec<PathBuf> {
    let file = File::open(path).unwrap();
    let reader = io::BufReader::new(file);
    let mut paths = Vec::<PathBuf>::new();
    for line in reader.lines() {
        let line = line.unwrap();
        paths.push(PathBuf::from(line));
    }
    paths
}

#[allow(non_snake_case)]
// Runs the construction algorithm chosen in the arguments of the build command, building
// subset sequence type SS, and the suffix group marks if --build-sufgroups is given.
fn run_builder<SS: SubsetSeq + Send + Sync>(matches: &clap::ArgMatches, reader: Box<dyn crate::SeqStream + Send>) -> (SbwtIndex<SS>, Option<LcsArray>, Option<Sufgroups>) {
    let build_lcs = matches.get_flag("build-lcs");
    let build_sufgroups = matches.get_flag("build-sufgroups");
    // run_with_sufgroups if the marks are wanted, run otherwise
    macro_rules! run {
        ($builder:expr) => {
            if build_sufgroups {
                let (sbwt, lcs, sufgroups) = $builder.run_with_sufgroups();
                (sbwt, lcs, Some(sufgroups))
            } else {
                let (sbwt, lcs) = $builder.run();
                (sbwt, lcs, None)
            }
        };
    }
    let k = *matches.get_one::<usize>("k").unwrap();
    let mem_gb = *matches.get_one::<usize>("mem-gb").unwrap();
    let n_threads = *matches.get_one::<usize>("threads").unwrap();
    let dedup_batches = matches.get_flag("dedup-batches");
    let in_memory = matches.get_flag("in-memory");
    let bounded_suffix_sort = matches.get_flag("bounded-suffix-sort");
    let bucket_sort_prefix_length = *matches.get_one::<usize>("bucket-sort-prefix-length").unwrap();
    let stream_suffix_array_from_disk = matches.get_flag("stream-sa-from-disk");
    #[cfg(feature = "libsais")]
    let via_libsais = matches.get_flag("via-libsais");
    #[cfg(not(feature = "libsais"))]
    let via_libsais = false;
    let add_revcomp = matches.get_flag("add-revcomp");
    let one_orientation = matches.get_flag("one-orientation");
    let add_all_dummy_paths = matches.get_flag("add-all-dummy-paths");
    let precalc_length = *matches.get_one::<usize>("prefix-precalc-length").unwrap();
    let temp_dir = matches.get_one::<std::path::PathBuf>("temp-dir").unwrap();

    if via_libsais {
        #[cfg(feature = "libsais")]
        {
            let builder = BuildByLibsais::new(reader, k).subset_seq::<SS>().stream_suffix_array_from_disk(stream_suffix_array_from_disk).temp_dir(temp_dir).n_threads(n_threads).add_rev_comp(add_revcomp).one_orientation(one_orientation).build_lcs(build_lcs).precalc_length(precalc_length).add_all_dummy_paths(add_all_dummy_paths);
            run!(builder)
        }
        #[cfg(not(feature = "libsais"))]
        {
            panic!("--via-libsais requires sbwt-cli to be built with `--features libsais`");
        }
    } else if bounded_suffix_sort {
        let builder = BuildByBoundedSuffixSort::new(reader, k).subset_seq::<SS>().prefix_length_for_bucket_sort(bucket_sort_prefix_length).stream_suffix_array_from_disk(stream_suffix_array_from_disk).temp_dir(temp_dir).n_threads(n_threads).add_rev_comp(add_revcomp).one_orientation(one_orientation).build_lcs(build_lcs).precalc_length(precalc_length).add_all_dummy_paths(add_all_dummy_paths);
        run!(builder)
    } else if in_memory {
        let builder = BitPackedKmerSortingMem::new(reader, k).subset_seq::<SS>().mem_gb(mem_gb).dedup_batches(dedup_batches).n_threads(n_threads).add_rev_comp(add_revcomp).one_orientation(one_orientation).build_lcs(build_lcs).precalc_length(precalc_length).add_all_dummy_paths(add_all_dummy_paths);
        run!(builder)
    } else {
        let builder = BitPackedKmerSortingDisk::new(reader, k).subset_seq::<SS>().mem_gb(mem_gb).dedup_batches(dedup_batches).temp_dir(temp_dir).n_threads(n_threads).add_rev_comp(add_revcomp).one_orientation(one_orientation).build_lcs(build_lcs).precalc_length(precalc_length).add_all_dummy_paths(add_all_dummy_paths);
        run!(builder)
    }
}

fn build_command(matches: &clap::ArgMatches){

    let infile = matches.get_one::<std::path::PathBuf>("input");
    let in_listfile = matches.get_one::<std::path::PathBuf>("input-list");

    let out_prefix = matches.get_one::<std::path::PathBuf>("output-prefix").unwrap();
    let index_type = matches.get_one::<String>("type").unwrap();

    let input_mode = if let Some(input) = infile {
        InputMode::SingleFile(input.clone())
    } else if let Some(input_list) = in_listfile {
        InputMode::FileList(input_list.clone())
    } else {
        panic!("Either --input or --input-list must be given");
    };

    // Using a dynamic dispatch for the reader here. Not sure if this might
    // have a measurable performance hit? It's probably alright if the input sequences
    // are long (100+ base pairs?), but I'm not sure about shorter sequences. We could switch 
    //to enum dispatch or even monomorphized IO.
    let open_reader = || -> Box<dyn crate::SeqStream + Send> { match &input_mode {
        InputMode::SingleFile(path_buf) => {
            let reader = MySeqReader{inner: jseqio::reader::DynamicFastXReader::from_file(path_buf).unwrap()};
            Box::new(reader)
        }
        InputMode::FileList(path_buf) => {
            let paths = read_lines(path_buf);
            let multi_reader = MyMultiFileSeqReader::new(paths);
            Box::new(multi_reader)
        }
    }};

    // A one-orientation index: the input is read twice, first to choose the orientation of each
    // sequence, then to build from the sequences in those orientations.
    let one_orientation = matches.get_flag("one-orientation");
    let reader: Box<dyn crate::SeqStream + Send> = if one_orientation {
        let k = *matches.get_one::<usize>("k").unwrap();
        log::info!("Choosing the orientations of the input sequences");
        let start_time = std::time::Instant::now();
        let orientations = sbwt::optimize_unitig_orientation(open_reader(), k);
        log::info!("Orientations chosen in {:.2} seconds", start_time.elapsed().as_secs_f64());
        Box::new(sbwt::SeqStreamWithOrientations::new(open_reader(), orientations))
    } else {
        open_reader()
    };

    let out_prefix = if one_orientation { one_orientation_prefix(out_prefix) } else { out_prefix.clone() };

    // Need to do this to be able to append .sbwt to the filename (PathBuf can only set extension, which replaces the existing one, meaning we can't stack extensions).
    let mut sbwt_outfile = out_prefix.clone().into_os_string().into_string().unwrap();

    sbwt_outfile.push_str(".sbwt");
    log::info!("Sbwt output file: {}", sbwt_outfile);
    let mut sbwt_out = std::io::BufWriter::new(std::fs::File::create(&sbwt_outfile).unwrap()); // Open already here to fail early if problems

    log::info!("Building SBWT");
    let start_time = std::time::Instant::now();
    // If the build panics (with --one-orientation, when the input has both orientations of a
    // k-mer), the empty output file opened above is removed before the panic continues.
    let built = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| match index_type.as_str() {
        "bit_matrix" => {
            let (sbwt, lcs, sufgroups) = run_builder::<SubsetMatrix>(matches, reader);
            (SbwtIndexVariant::SubsetMatrix(sbwt), lcs, sufgroups)
        },
        "correction_sets" => {
            let (sbwt, lcs, sufgroups) = run_builder::<SubsetCorrectionSets>(matches, reader);
            (SbwtIndexVariant::SubsetCorrectionSets(sbwt), lcs, sufgroups)
        },
        "interleaved_matrix" => {
            let (sbwt, lcs, sufgroups) = run_builder::<SubsetInterleavedMatrix>(matches, reader);
            (SbwtIndexVariant::SubsetInterleavedMatrix(sbwt), lcs, sufgroups)
        },
        t => unreachable!("Unknown index type {}", t),
    }));
    let (sbwt, lcs, sufgroups) = match built {
        Ok(built) => built,
        Err(panic) => {
            drop(sbwt_out);
            let _ = std::fs::remove_file(&sbwt_outfile);
            std::panic::resume_unwind(panic);
        }
    };
    let end_time = std::time::Instant::now();
    log::info!("Construction finished in {:.2} seconds", (end_time - start_time).as_secs_f64());

    log::info!("Serializing");

    let sbwt_kmers = sbwt.n_kmers();
    let sbwt_bytes = sbwt.serialize(&mut sbwt_out).unwrap();
    log::info!("Wrote sbwt index: {} bytes ({:.2} bits / k-mer)", sbwt_bytes, sbwt_bytes as f64 * 8.0 / sbwt_kmers as f64);

    if let Some(lcs) = lcs{
        let mut lcs_outfile = out_prefix.clone().into_os_string().into_string().unwrap(); // See comment on sbwt_outfile above
        lcs_outfile.push_str(".lcs");
        let mut lcs_out = std::io::BufWriter::new(std::fs::File::create(&lcs_outfile).unwrap());
        log::info!("Lcs output file: {}", lcs_outfile);

        let lcs_bytes = lcs.serialize(&mut lcs_out).unwrap();
        log::info!("Wrote lcs array: {} bytes ({:.2} bits / k-mer)", lcs_bytes, lcs_bytes as f64 * 8.0 / sbwt_kmers as f64);
    }

    if let Some(sufgroups) = sufgroups {
        let mut sufgroups_outfile = out_prefix.clone().into_os_string().into_string().unwrap(); // See comment on sbwt_outfile above
        sufgroups_outfile.push_str(".sufgroups");
        let mut sufgroups_out = std::io::BufWriter::new(std::fs::File::create(&sufgroups_outfile).unwrap());
        log::info!("Suffix group marks output file: {}", sufgroups_outfile);

        let sufgroups_bytes = sufgroups.serialize(&mut sufgroups_out).unwrap();
        log::info!("Wrote suffix group marks: {} bytes ({:.2} bits / k-mer)", sufgroups_bytes, sufgroups_bytes as f64 * 8.0 / sbwt_kmers as f64);
    }
}

// The output files of a one-orientation index get the suffix _one_orientation on the prefix,
// unless the prefix already ends with it.
fn one_orientation_prefix(prefix: &Path) -> PathBuf {
    if prefix.to_string_lossy().ends_with("_one_orientation") {
        return prefix.to_path_buf();
    }
    let mut s = prefix.as_os_str().to_os_string();
    s.push("_one_orientation");
    PathBuf::from(s)
}

// `prefix` followed by `ext` (PathBuf::set_extension would replace an extension in the prefix).
fn path_with(prefix: &Path, ext: &str) -> PathBuf {
    let mut s = prefix.as_os_str().to_os_string();
    s.push(ext);
    PathBuf::from(s)
}

fn build_list_kmers_on_disk_command(matches: &clap::ArgMatches){

    let infile = matches.get_one::<std::path::PathBuf>("input");
    let in_listfile = matches.get_one::<std::path::PathBuf>("input-list");

    let k = *matches.get_one::<usize>("k").unwrap();
    let mem_gb = *matches.get_one::<usize>("mem-gb").unwrap();
    let n_threads = *matches.get_one::<usize>("threads").unwrap();
    let dedup_batches = matches.get_flag("dedup-batches");
    let add_all_dummy_paths = matches.get_flag("add-all-dummy-paths");
    let temp_dir = matches.get_one::<std::path::PathBuf>("temp-dir").unwrap();

    let input_mode = if let Some(input) = infile {
        InputMode::SingleFile(input.clone())
    } else if let Some(input_list) = in_listfile {
        InputMode::FileList(input_list.clone())
    } else {
        panic!("Either --input or --input-list must be given");
    };

    log::info!("Sorting and deduplicating k-mers to disk");
    let start_time = std::time::Instant::now();

    let (kmers_file, first_mers_file) = match input_mode {
        InputMode::SingleFile(path_buf) => {
            let reader = MySeqReader{inner: jseqio::reader::DynamicFastXReader::from_file(&path_buf).unwrap()};
            sort_and_dedup_kmers_into_file::<SubsetMatrix, _>(reader, k, mem_gb, n_threads, dedup_batches, add_all_dummy_paths, temp_dir)
        }
        InputMode::FileList(path_buf) => {
            let paths = read_lines(&path_buf);
            let multi_reader = MyMultiFileSeqReader::new(paths);
            sort_and_dedup_kmers_into_file::<SubsetMatrix, _>(multi_reader, k, mem_gb, n_threads, dedup_batches, add_all_dummy_paths, temp_dir)
        }
    };

    let end_time = std::time::Instant::now();
    log::info!("Finished in {:.2} seconds", (end_time - start_time).as_secs_f64());

    log::info!("Wrote k-mers file: {}", kmers_file.display());
    println!("{}", kmers_file.display());
    if let Some(first_mers_file) = &first_mers_file {
        log::info!("Wrote first-mers file: {}", first_mers_file.display());
        println!("{}", first_mers_file.display());
    }
}

fn build_from_kmers_on_disk_command(matches: &clap::ArgMatches){

    let kmers_file = matches.get_one::<std::path::PathBuf>("kmers-file").unwrap();
    let first_mers_file = matches.get_one::<std::path::PathBuf>("first-mers-file");
    let out_prefix = matches.get_one::<std::path::PathBuf>("output-prefix").unwrap();
    let build_lcs = matches.get_flag("build-lcs");
    let k = *matches.get_one::<usize>("k").unwrap();
    let n_threads = *matches.get_one::<usize>("threads").unwrap();
    let temp_dir = matches.get_one::<std::path::PathBuf>("temp-dir").unwrap();

    // Need to do this to be able to append .sbwt to the filename (PathBuf can only set extension, which replaces the existing one, meaning we can't stack extensions).
    let mut sbwt_outfile = out_prefix.clone().into_os_string().into_string().unwrap();

    sbwt_outfile.push_str(".sbwt");
    log::info!("Sbwt output file: {}", sbwt_outfile);
    let mut sbwt_out = std::io::BufWriter::new(std::fs::File::create(sbwt_outfile).unwrap()); // Open already here to fail early if problems

    log::info!("Building SBWT from k-mers on disk");
    let start_time = std::time::Instant::now();

    let (sbwt, lcs) = build_from_kmers_on_disk::<SubsetMatrix>(k, n_threads, build_lcs, temp_dir, kmers_file, first_mers_file.map(|p| p.as_path()));

    let end_time = std::time::Instant::now();
    log::info!("Construction finished in {:.2} seconds", (end_time - start_time).as_secs_f64());

    log::info!("Serializing");

    let sbwt_kmers = sbwt.n_kmers();
    let sbwt_bytes = SbwtIndexVariant::SubsetMatrix(sbwt).serialize(&mut sbwt_out).unwrap();
    log::info!("Wrote sbwt index: {} bytes ({:.2} bits / k-mer)", sbwt_bytes, sbwt_bytes as f64 * 8.0 / sbwt_kmers as f64);

    if let Some(lcs) = lcs{
        let mut lcs_outfile = out_prefix.clone().into_os_string().into_string().unwrap(); // See comment on sbwt_outfile above
        lcs_outfile.push_str(".lcs");
        let mut lcs_out = std::io::BufWriter::new(std::fs::File::create(&lcs_outfile).unwrap());
        log::info!("Lcs output file: {}", lcs_outfile);

        let lcs_bytes = lcs.serialize(&mut lcs_out).unwrap();
        log::info!("Wrote lcs array: {} bytes ({:.2} bits / k-mer)", lcs_bytes, lcs_bytes as f64 * 8.0 / sbwt_kmers as f64);
    }
}

fn build_lcs_command(matches: &clap::ArgMatches) {
    let n_threads = *matches.get_one::<usize>("threads").unwrap();
    let indexfile = matches.get_one::<std::path::PathBuf>("index").unwrap();
    let cpp_format = matches.get_flag("load-cpp-format");
    let low_ram = matches.get_flag("low-ram");
    let outfile = matches.get_one::<std::path::PathBuf>("output");
    let outfile = match outfile {
        Some(out) => out.clone(),
        None => default_lcs_path(indexfile),
    };

    log::info!("The LCS array will be saved to {}", outfile.display());

    let mut out = BufWriter::new(File::create(&outfile).unwrap());

    // Read sbwt
    log::info!("Loading the SBWT from {}", indexfile.display());
    let index = load_index(indexfile, cpp_format);

    log::info!("Computing the LCS array");
    let lcs = index.build_lcs(n_threads, low_ram);

    log::info!("Writing to {}", outfile.display());
    let n_bytes = lcs.serialize(&mut out).unwrap();

    log::info!("{} bytes written", n_bytes);

}

fn build_sufgroups_command(matches: &clap::ArgMatches) {
    let n_threads = *matches.get_one::<usize>("threads").unwrap();
    let indexfile = matches.get_one::<std::path::PathBuf>("index").unwrap();
    let cpp_format = matches.get_flag("load-cpp-format");
    let low_ram = matches.get_flag("low-ram");
    let outfile = match matches.get_one::<std::path::PathBuf>("output") {
        Some(out) => out.clone(),
        None => {
            let mut p = indexfile.clone();
            p.set_extension("sufgroups");
            p
        }
    };

    log::info!("The suffix group marks will be saved to {}", outfile.display());

    let mut out = BufWriter::new(File::create(&outfile).unwrap());

    // Read sbwt
    log::info!("Loading the SBWT from {}", indexfile.display());
    let index = load_index(indexfile, cpp_format);

    let sufgroups = compute_sufgroups(&index, indexfile, n_threads, low_ram);

    log::info!("Writing to {}", outfile.display());
    let n_bytes = sufgroups.serialize(&mut out).unwrap();

    log::info!("{} bytes written", n_bytes);
}

// The suffix group marks of `index` (loaded from `indexfile`): from the LCS array next to the index
// if there is one, otherwise from the SBWT.
fn compute_sufgroups(index: &SbwtIndexVariant, indexfile: &std::path::Path, n_threads: usize, low_ram: bool) -> Sufgroups {
    let sufgroups = match load_lcs_if_exists(&default_lcs_path(indexfile), "computing the marks from the SBWT") {
        Some(lcs) => {
            log::info!("Computing the suffix group marks from the LCS array");
            Sufgroups::from_lcs(&lcs, index.k())
        }
        None => {
            log::info!("Computing the suffix group marks from the SBWT");
            match index {
                SbwtIndexVariant::SubsetMatrix(sbwt) => Sufgroups::from_sbwt(sbwt, n_threads, low_ram),
                SbwtIndexVariant::SubsetCorrectionSets(sbwt) => Sufgroups::from_sbwt(sbwt, n_threads, low_ram),
                SbwtIndexVariant::SubsetInterleavedMatrix(sbwt) => Sufgroups::from_sbwt(sbwt, n_threads, low_ram),
            }
        }
    };
    assert_eq!(sufgroups.len(), index.n_sets());
    sufgroups
}

// lookup_query with a batched search (KmerLookupIndex::streaming_search with the suffix group marks,
// or SbwtIndex::lookup_kmers without them): the reads are read and searched in batches of
// LOOKUP_BATCH_READS, with the same output.
// If both_orientations, a k-mer is looked up in both orientations.
fn lookup_query_batched<SS: SubsetSeq>(sbwt: &SbwtIndex<SS>, sufgroups: Option<&Sufgroups>, queryfile: &std::path::Path, outfile: Option<&std::path::Path>, membership_only: bool, both_orientations: bool) {
    const LOOKUP_BATCH_READS: usize = 10_000;
    log::info!("k = {}, precalc length = {}, # kmers = {}, # sbwt sets = {}", sbwt.k(), sbwt.get_lookup_table().prefix_length, sbwt.n_kmers(), sbwt.n_sets());
    match sufgroups {
        Some(_) => log::info!("Searching with the suffix group marks, in batches of {} reads", LOOKUP_BATCH_READS),
        None => log::info!("Searching each k-mer from scratch, in batches of {} reads", LOOKUP_BATCH_READS),
    }

    let index = sufgroups.map(|sufgroups| {
        let index = KmerLookupIndex::new(sbwt, sufgroups);
        if both_orientations { index.both_orientations() } else { index }
    });
    let mut query_reader = DynamicFastXReader::from_file(&queryfile).unwrap();
    let mut out = outfile.map(|f| std::io::BufWriter::new(std::fs::File::create(f).unwrap()));
    let mut stdout = stdout();

    let start_time = std::time::Instant::now();
    let mut n_query_kmers = 0_usize;
    let mut n_found = 0_usize;
    let mut batch = Vec::<Vec<u8>>::with_capacity(LOOKUP_BATCH_READS);
    let mut done = false;
    while !done {
        batch.clear();
        while batch.len() < LOOKUP_BATCH_READS {
            match query_reader.read_next().unwrap() {
                Some(rec) => batch.push(rec.seq.to_vec()),
                None => {
                    done = true;
                    break;
                }
            }
        }
        let queries: Vec<&[u8]> = batch.iter().map(|seq| seq.as_slice()).collect();
        let results = match &index {
            Some(index) => index.streaming_search(&queries),
            None => sbwt.lookup_kmers(&queries, both_orientations),
        };
        for colex_ranks in results {
            n_query_kmers += colex_ranks.len();
            n_found += colex_ranks.iter().fold(0_usize, |count, r| count + r.is_some() as usize);
            match out {
                Some(ref mut out) => report_lookup_results(out, &colex_ranks, membership_only),
                None => report_lookup_results(&mut stdout, &colex_ranks, membership_only)
            }
        }
    }
    let end_time = std::time::Instant::now();
    let elapsed = end_time - start_time;
    log::info!("Queried {} k-mers", n_query_kmers);
    log::info!("{:.2}% of queried k-mers found", n_found as f64 / n_query_kmers as f64 * 100.0);
    log::info!("Elapsed time: {:.2} seconds ({:.2} ns / k-mer)", elapsed.as_secs_f64(), elapsed.as_nanos() as f64 / n_query_kmers as f64);
}

fn report_lookup_results<W: Write>(out: &mut W, colex_ranks: &[Option<usize>], membership_only: bool){
    // Reporting
    if membership_only {
        let mut out_buf = Vec::<u8>::with_capacity(colex_ranks.len() + 1); // +1 for newline at the end
        for r in colex_ranks {
            if r.is_some() {
                out_buf.push(b'1');
            } else {
                out_buf.push(b'0');
            }
        }
        out_buf.push(b'\n');
        out.write_all(&out_buf).unwrap();
    } else {
        let mut number_ascii_buffer = [0u8; 32]; // Enough space for the ascii representation of a 64-bit integer
        for (i, r) in colex_ranks.iter().enumerate() {
            if i > 0 {
                out.write_all(b" ").unwrap();
            }
            let ascii_len = if let Some(r) = r {
                usize_to_ascii(*r, &mut number_ascii_buffer)
            } else {
                number_ascii_buffer[0] = b'-';
                number_ascii_buffer[1] = b'1';
                2
            };
            out.write_all(&number_ascii_buffer[0..ascii_len]).unwrap();
        }
        out.write_all(b"\n").unwrap();
    }
}

// Pushes results to output vector
#[allow(non_snake_case)]
fn non_streaming_search<SS: SubsetSeq>(sbwt: &SbwtIndex<SS>, query: &[u8], output: &mut Vec<Option<usize>>){
    for kmer in query.windows(sbwt.k()){
        let r = sbwt.search(kmer).map(|I| {
            assert!(I.len() == 1);
            I.start
        });
        output.push(r);
    }
}

// Pushes results to output vector
#[allow(non_snake_case)]
fn streaming_search<SS: SubsetSeq>(ss: &MatchingStatisticsIndex<SbwtIndex<SS>, LcsArray>, k: usize, query: &[u8], output: &mut Vec<Option<usize>>){
    // Query using matching statistics
    let ms = ss.matching_statistics(query);
    for (len, I) in ms.iter().skip(k-1) {
        if *len == k {
            assert!(I.len() == 1);
            output.push(Some(I.start));
        } else {
            output.push(None);
        }
    }
}

// Writes to stdout if the outfile is not given
// We take the index as a trait instead of the SbwtIndexVariant enum because
// the lookups call the index in a tight loop to do the right extension and
// we don't want a match statement in there to select the right index variant every time.
fn lookup_query<SS: SubsetSeq>(sbwt: &SbwtIndex<SS>, lcs: Option<LcsArray>, queryfile: &std::path::Path, outfile: Option<&std::path::Path>, membership_only: bool) {
    log::info!("k = {}, precalc length = {}, # kmers = {}, # sbwt sets = {}", sbwt.k(), sbwt.get_lookup_table().prefix_length, sbwt.n_kmers(), sbwt.n_sets());

    let mut query_reader = DynamicFastXReader::from_file(&queryfile).unwrap();
    let mut out = outfile.map(|f| std::io::BufWriter::new(std::fs::File::create(f).unwrap()));
    let mut stdout = stdout();

    let streaming_index = lcs.as_ref().map(|lcs| MatchingStatisticsIndex::new(sbwt, lcs)); 

    let start_time = std::time::Instant::now();
    let mut n_query_kmers = 0_usize;
    let mut n_found = 0_usize;
    let mut colex_ranks = Vec::<Option<usize>>::new();
    while let Some(rec) = query_reader.read_next().unwrap(){
        let seq = rec.seq;
        colex_ranks.clear();

        if let Some(streaming_index) = &streaming_index{
            streaming_search(streaming_index, sbwt.k(), seq, &mut colex_ranks);
        } else {
            non_streaming_search(sbwt, seq, &mut colex_ranks);
        };
        n_query_kmers += colex_ranks.len();
        n_found += colex_ranks.iter().fold(0_usize, |count, r| count + r.is_some() as usize);

        match out {
            Some(ref mut out) => report_lookup_results(out, &colex_ranks, membership_only),
            None => report_lookup_results(&mut stdout, &colex_ranks, membership_only)
        }

        colex_ranks.clear();

    }
    let end_time = std::time::Instant::now();
    let elapsed = end_time - start_time;
    log::info!("Queried {} k-mers", n_query_kmers);
    log::info!("{:.2}% of queried k-mers found", n_found as f64 / n_query_kmers as f64 * 100.0);
    log::info!("Elapsed time: {:.2} seconds ({:.2} ns / k-mer)", elapsed.as_secs_f64(), elapsed.as_nanos() as f64 / n_query_kmers as f64);

}

#[allow(non_snake_case)]
fn lookup_query_command(matches: &clap::ArgMatches){
    let indexfile = matches.get_one::<std::path::PathBuf>("index").unwrap();
    let outfile = matches.get_one::<std::path::PathBuf>("output");
    let queryfile = matches.get_one::<std::path::PathBuf>("query").unwrap();
    let lcs_filename = matches.get_one::<std::path::PathBuf>("lcs-file");
    let membership_only = matches.get_flag("membership-only");
    let cpp_format = matches.get_flag("load-cpp-format");
    let no_convert = matches.get_flag("no-convert");
    let sufgroups_filename = matches.get_one::<std::path::PathBuf>("sufgroups-file");

    // Read sbwt
    let index = load_index_for_queries(indexfile, cpp_format, no_convert);

    // A one-orientation index (RevCompProperty::Disjoint) is always searched in both orientations;
    // --both-orientations does this for any index.
    let disjoint = index.rev_comp_property() == RevCompProperty::Disjoint;
    let both_orientations = matches.get_flag("both-orientations") || disjoint;
    if both_orientations {
        log::info!("Searching both orientations of each k-mer ({})", if disjoint { "one-orientation index" } else { "--both-orientations" });
    }

    // Which search runs:
    // 1. --sufgroups-file given: the batched search with those suffix group marks (also if --lcs-file
    //    is given).
    // 2. --lcs-file given: the streaming search with that LCS array, one read at a time.
    // 3. Neither given: the batched search with the marks of index.sufgroups if it exists, else with
    //    marks converted from index.lcs if it exists, else each k-mer from scratch, batched.
    let sufgroups = if let Some(f) = sufgroups_filename {
        if let Some(lcs_f) = lcs_filename {
            log::warn!("Both --sufgroups-file and --lcs-file given -> the batched search with the suffix group marks; the LCS array {} is not used", lcs_f.display());
        }
        Some(load_sufgroups_for_lookup(f, &index))
    } else if let Some(f) = lcs_filename {
        if both_orientations {
            eprintln!("Error: the streaming search with the LCS array (--lcs-file) does not search both orientations yet; without --lcs-file, the batched search is used");
            std::process::exit(1);
        }
        log::info!("LCS array given with --lcs-file -> the streaming search with the LCS array, one read at a time");
        log::info!("Loading LCS array from file {}", f.display());
        let lcs = LcsArray::load(&mut std::io::BufReader::new(File::open(f).unwrap())).unwrap();
        // We upwrap the enum here already to avoid having to do this every time in a tight inner loop during lookup.
        match index {
            SbwtIndexVariant::SubsetMatrix(sbwt) => lookup_query(&sbwt, Some(lcs), queryfile, outfile.map(|v| &**v), membership_only),
            SbwtIndexVariant::SubsetCorrectionSets(sbwt) => lookup_query(&sbwt, Some(lcs), queryfile, outfile.map(|v| &**v), membership_only),
            SbwtIndexVariant::SubsetInterleavedMatrix(sbwt) => lookup_query(&sbwt, Some(lcs), queryfile, outfile.map(|v| &**v), membership_only),
        }
        return;
    } else {
        let sufgroups_path = indexfile.with_extension("sufgroups");
        let lcs_path = default_lcs_path(indexfile);
        if sufgroups_path.exists() {
            log::info!("Found the suffix group marks at {} (use --sufgroups-file to change)", sufgroups_path.display());
            Some(load_sufgroups_for_lookup(&sufgroups_path, &index))
        } else if lcs_path.exists() {
            log::info!("No suffix group marks at {}, but found the LCS array at {} -> converting it to suffix group marks for the batched search (use --lcs-file for the streaming search with the LCS array; sbwt build-sufgroups writes the marks to a file)", sufgroups_path.display(), lcs_path.display());
            let lcs = LcsArray::load(&mut std::io::BufReader::new(File::open(&lcs_path).unwrap())).unwrap();
            let sufgroups = Sufgroups::from_lcs(&lcs, index.k());
            drop(lcs);
            Some(sufgroups)
        } else {
            log::info!("No suffix group marks at {} and no LCS array at {} -> searching each k-mer from scratch (sbwt build-sufgroups writes the marks, for a faster search)", sufgroups_path.display(), lcs_path.display());
            None
        }
    };

    // We upwrap the enum here already to avoid having to do this every time in a tight inner loop during lookup.
    match index {
        SbwtIndexVariant::SubsetMatrix(sbwt) => lookup_query_batched(&sbwt, sufgroups.as_ref(), queryfile, outfile.map(|v| &**v), membership_only, both_orientations),
        SbwtIndexVariant::SubsetCorrectionSets(sbwt) => lookup_query_batched(&sbwt, sufgroups.as_ref(), queryfile, outfile.map(|v| &**v), membership_only, both_orientations),
        SbwtIndexVariant::SubsetInterleavedMatrix(sbwt) => lookup_query_batched(&sbwt, sufgroups.as_ref(), queryfile, outfile.map(|v| &**v), membership_only, both_orientations),
    }
}

// Loads the suffix group marks for lookup from `path`, stopping with an error if the file cannot be
// opened or does not match the index.
fn load_sufgroups_for_lookup(path: &std::path::Path, index: &SbwtIndexVariant) -> Sufgroups {
    let f = File::open(path).unwrap_or_else(|_| {
        eprintln!("Error: could not open the suffix group marks file {}", path.display());
        std::process::exit(1);
    });
    log::info!("Loading the suffix group marks from {}", path.display());
    let sufgroups = Sufgroups::load(&mut std::io::BufReader::new(f)).unwrap();
    if sufgroups.len() != index.n_sets() {
        eprintln!("Error: the suffix group marks in {} are for {} SBWT sets, but the index has {}", path.display(), sufgroups.len(), index.n_sets());
        std::process::exit(1);
    }
    sufgroups
}

// Return the number of bytes written
fn usize_to_ascii(mut x: usize, bytes: &mut[u8; 32]) -> usize {
    if x == 0 {
        bytes[0] = b'0';
        return 1;
    }

    let mut byte_idx = 0_usize;
    while x > 0 {
        bytes[byte_idx] = b'0' + (x % 10) as u8;
        byte_idx += 1;
        x /= 10;
    }
    bytes[0..byte_idx].reverse();
    byte_idx
}

// The structure that the matching statistics are computed with: the LCS array
// (MatchingStatisticsIndex) or the suffix group marks (MatchingStatisticsBvIndex).
enum MsSupport {
    Lcs(LcsArray),
    Sufgroups(Sufgroups),
}

// The reads are read and searched in batches of MS_BATCH_READS (the batched search of
// MatchingStatisticsIndex or MatchingStatisticsBvIndex), with the same output as one read at a time.
fn matching_statistics<SS: SubsetSeq>(sbwt: &SbwtIndex<SS>, support: &MsSupport, queryfile: &std::path::Path, outfile: Option<&std::path::Path>) {
    const MS_BATCH_READS: usize = 10_000;
    let mut query_reader = DynamicFastXReader::from_file(&queryfile).unwrap();
    let mut out = outfile.map(|f| std::io::BufWriter::new(std::fs::File::create(f).unwrap()));
    let mut stdout = stdout();

    let mut total_query_length = 0_usize;
    let mut out_buffer = Vec::<u8>::new();
    let mut number_ascii_buffer = [0u8; 32]; // Enough space for the ascii representation of a 64-bit integer
    let mut elapsed_without_io = std::time::Duration::from_nanos(0);
    let start_time = std::time::Instant::now();
    let mut reads = Vec::<Vec<u8>>::with_capacity(MS_BATCH_READS);
    loop {
        reads.clear();
        while reads.len() < MS_BATCH_READS {
            match query_reader.read_next().unwrap() {
                Some(rec) => reads.push(rec.seq.to_vec()),
                None => break,
            }
        }
        if reads.is_empty() {
            break;
        }
        let queries: Vec<&[u8]> = reads.iter().map(|r| r.as_slice()).collect();
        total_query_length += queries.iter().map(|q| q.len()).sum::<usize>();
        let ms_start_time = std::time::Instant::now();

        let batch_ms = match support {
            MsSupport::Lcs(lcs) => MatchingStatisticsIndex::new(sbwt, lcs).matching_statistics_batched(&queries),
            MsSupport::Sufgroups(sufgroups) => MatchingStatisticsBvIndex::new(sbwt, sufgroups).matching_statistics_batched(&queries),
        };

        let ms_end_time = std::time::Instant::now();
        elapsed_without_io += ms_end_time - ms_start_time;

        for ms in batch_ms.iter() {
        out_buffer.clear();
        for (i, (len, colex_range)) in ms.iter().enumerate(){
            if i > 0 {
                out_buffer.push(b',');
            }
            out_buffer.push(b'(');
            let ascii_length = usize_to_ascii(*len, &mut number_ascii_buffer);
            out_buffer.extend(&number_ascii_buffer[0..ascii_length]);
            out_buffer.push(b',');
            let ascii_colex_start_length = usize_to_ascii(colex_range.start, &mut number_ascii_buffer);
            out_buffer.extend(&number_ascii_buffer[0..ascii_colex_start_length]);
            out_buffer.push(b'.');
            out_buffer.push(b'.');
            let ascii_colex_end_length = usize_to_ascii(colex_range.end, &mut number_ascii_buffer);
            out_buffer.extend(&number_ascii_buffer[0..ascii_colex_end_length]);
            out_buffer.push(b')');
        }

        out_buffer.push(b'\n');

        match out {
            Some(ref mut out) => out.write_all(out_buffer.as_slice()).unwrap(),
            None => stdout.write_all(out_buffer.as_slice()).unwrap(),
        }
        }
    }

    let total_elapsed = std::time::Instant::now() - start_time;
    log::info!("Total query length: {} nucleotides", total_query_length);
    log::info!("Elapsed time: {:.2} seconds ({:.2} ns / nucleotide)", total_elapsed.as_secs_f64(), total_elapsed.as_nanos() as f64 / total_query_length as f64);
    log::info!("Elapsed time excluding I/O: {:.2} seconds ({:.2} ns / nucleotide)", elapsed_without_io.as_secs_f64(), elapsed_without_io.as_nanos() as f64 / total_query_length as f64);

}

fn matching_statistics_command(matches: &clap::ArgMatches){
    let indexfile = matches.get_one::<std::path::PathBuf>("index").unwrap();
    let lcs_filename = matches.get_one::<std::path::PathBuf>("lcs-file");
    let outfile = matches.get_one::<std::path::PathBuf>("output");
    let queryfile = matches.get_one::<std::path::PathBuf>("query").unwrap();
    let cpp_format = matches.get_flag("load-cpp-format");

    // Read sbwt
    log::info!("Loading sbwt index from file {}", indexfile.display());
    let no_convert = matches.get_flag("no-convert");
    let index = load_index_for_queries(indexfile, cpp_format, no_convert);

    // The structure for the search:
    // 1. --sufgroups-file given: the suffix group marks from that file (also if --lcs-file is given);
    // 2. --lcs-file given: the LCS array from that file;
    // 3. otherwise the LCS array next to the index (index.lcs) if it exists, else the suffix group
    //    marks next to it (index.sufgroups), else the marks computed from the index and saved there.
    // The suffix group marks do not support a one-orientation index yet (both orientations).
    let n_threads = *matches.get_one::<usize>("threads").unwrap();
    let sufgroups_filename = matches.get_one::<std::path::PathBuf>("sufgroups-file");
    let load_lcs = |f: &std::path::Path| -> Option<LcsArray> {
        match std::fs::File::open(f) {
            Ok(file) => Some(LcsArray::load(&mut std::io::BufReader::new(file)).unwrap()),
            Err(_) => None,
        }
    };
    // Checked before the marks are loaded or computed; a non-zero exit status.
    fn refuse_one_orientation() -> ! {
        log::error!("Matching statistics with the suffix group marks do not support a one-orientation index yet: give the LCS array (--lcs-file, or build-lcs)");
        std::process::exit(1);
    }
    let disjoint = index.rev_comp_property() == RevCompProperty::Disjoint;
    let support = if let Some(f) = sufgroups_filename {
        if disjoint { refuse_one_orientation(); }
        if let Some(lcs_f) = lcs_filename {
            log::warn!("Both --sufgroups-file and --lcs-file given -> the suffix group marks; the LCS array {} is not used", lcs_f.display());
        }
        MsSupport::Sufgroups(load_sufgroups_for_lookup(f, &index))
    } else if let Some(f) = lcs_filename {
        // Load the lcs array either from the given path, or by modifying the
        // file extension of the sbwt file.
        log::info!("Loading LCS array filename {}", f.display());
        match load_lcs(f) {
            Some(lcs) => MsSupport::Lcs(lcs),
            None => {
                log::error!("No LCS array found at {}", f.display());
                return
            }
        }
    } else {
        let lcs_path = default_lcs_path(indexfile);
        let sufgroups_path = indexfile.with_extension("sufgroups");
        if let Some(lcs) = load_lcs(&lcs_path) {
            log::info!("Loading LCS array from default filename {} (use --lcs-file to change, or --sufgroups-file for the suffix group marks)", lcs_path.display());
            MsSupport::Lcs(lcs)
        } else if disjoint {
            refuse_one_orientation();
        } else if sufgroups_path.exists() {
            log::info!("No LCS array at {} -> the suffix group marks at {} (use --sufgroups-file to change)", lcs_path.display(), sufgroups_path.display());
            MsSupport::Sufgroups(load_sufgroups_for_lookup(&sufgroups_path, &index))
        } else {
            log::info!("No LCS array at {} and no suffix group marks at {} -> computing the marks", lcs_path.display(), sufgroups_path.display());
            let sufgroups = compute_sufgroups(&index, indexfile, n_threads, false);
            log::info!("Saving the suffix group marks to {}", sufgroups_path.display());
            let mut out = BufWriter::new(File::create(&sufgroups_path).unwrap());
            let n_bytes = sufgroups.serialize(&mut out).unwrap();
            out.flush().unwrap();
            log::info!("{} bytes written", n_bytes);
            MsSupport::Sufgroups(sufgroups)
        }
    };
    // We unwrap the enum here already to avoid having to unwrap it in a tight loop
    match index {
        SbwtIndexVariant::SubsetMatrix(sbwt) => {
            matching_statistics(&sbwt, &support, queryfile, outfile.map(|v| v.as_path()))
        },
        SbwtIndexVariant::SubsetCorrectionSets(sbwt) => {
            matching_statistics(&sbwt, &support, queryfile, outfile.map(|v| v.as_path()))
        }
        SbwtIndexVariant::SubsetInterleavedMatrix(sbwt) => {
            matching_statistics(&sbwt, &support, queryfile, outfile.map(|v| v.as_path()))
        }
    };

}

fn benchmark<SS: SubsetSeq, W: Write>(sbwt: SbwtIndex<SS>, lcs: Option<LcsArray>, json_out: Option<&mut W>) {
    log::info!("benchmarking index with k = {}, precalc length = {}, # kmers = {}, # sbwt sets = {}", sbwt.k(), sbwt.get_lookup_table().prefix_length, sbwt.n_kmers(), sbwt.n_sets());
    let results = benchmark::benchmark_all(sbwt, lcs);

    // Write results in json if requested
    if let Some(out) = json_out {
        let json = serde_json::to_string(&results).unwrap();
        out.write_all(json.as_bytes()).unwrap();
        out.write_all(b"\n").unwrap();
    };
}

fn benchmark_command(matches: &clap::ArgMatches) {
    let indexfile = matches.get_one::<PathBuf>("index").unwrap();
    let precalc_length = matches.get_one::<usize>("prefix-precalc-length");
    let cpp_format = matches.get_flag("load-cpp-format");
    let json_outfile = matches.get_one::<PathBuf>("json-out");

    // Read sbwt
    let mut index = load_index(indexfile, cpp_format);

    // Load the lcs array, if available
    let lcs = load_lcs_if_exists(&default_lcs_path(indexfile), "running without LCS support");

    let mut json_out = json_outfile.map(|path| File::create(path).unwrap());

    if let Some(p) = precalc_length {
        log::info!("Rebuilding the precalc table with prefix length {}", p);
        let new_table = index.build_lookup_table(*p);
        index.set_lookup_table(new_table);
    }

    // We unwrap the enum here to avoid unwrapping in a tight inner loop.
    match index {
        SbwtIndexVariant::SubsetMatrix(sbwt) => {
            benchmark(sbwt, lcs, json_out.as_mut());
        },
        SbwtIndexVariant::SubsetCorrectionSets(sbwt) => {
            benchmark(sbwt, lcs, json_out.as_mut());
        }
        SbwtIndexVariant::SubsetInterleavedMatrix(sbwt) => {
            benchmark(sbwt, lcs, json_out.as_mut());
        }
    };
}

fn dump_unitigs<SS: SubsetSeq + Send + Sync>(sbwt: &mut SbwtIndex<SS>, outfile: Option<&std::path::Path>, lcs: &Option<LcsArray>, n_threads: usize) {
    let stdout = std::io::stdout();
    let stdout = std::io::BufWriter::new(stdout);
    let mut fileout = outfile.map(|f| BufWriter::new(File::create(f).unwrap()));

    log::info!("Preparing the de Bruijn graph");
    sbwt.build_select();

    let dbg = Dbg::new(sbwt, lcs.as_ref(), n_threads);

    log::info!("Dumping unitigs");
    match fileout {
        Some(ref mut fileout) => dbg.parallel_export_unitigs(fileout, n_threads),
        None => dbg.parallel_export_unitigs(stdout, n_threads),
    }
}

fn dump_unitigs_command(matches: &clap::ArgMatches) {

    let n_threads = *matches.get_one::<usize>("threads").unwrap();
    let indexfile = matches.get_one::<std::path::PathBuf>("index").unwrap();
    let cpp_format = matches.get_flag("load-cpp-format");
    let outfile = matches.get_one::<std::path::PathBuf>("output");

    // Read sbwt
    let index = load_index(indexfile, cpp_format);

    // Load the lcs array, if available
    let lcs = load_lcs_if_exists(&default_lcs_path(indexfile), "some extra computation needed to initialize the DBG");

    // We unwrap the enum here because Dbg<...> needs a concrete SubsetSeq type
    match index {
        SbwtIndexVariant::SubsetMatrix(mut sbwt) => {
            dump_unitigs(&mut sbwt, outfile.map(|f| &**f), &lcs, n_threads);
        },
        SbwtIndexVariant::SubsetCorrectionSets(mut sbwt) => {
            dump_unitigs(&mut sbwt, outfile.map(|f| &**f), &lcs, n_threads);
        }
        SbwtIndexVariant::SubsetInterleavedMatrix(mut sbwt) => {
            dump_unitigs(&mut sbwt, outfile.map(|f| &**f), &lcs, n_threads);
        }
    };

}

// Resolves the prefix lookup table length to use for the result of a set operation on
// index1 and index2, warning if the two inputs disagree.
fn resolve_lut_len<SS: SubsetSeq>(index1: &SbwtIndex<SS>, index2: &SbwtIndex<SS>) -> usize {
    let lut_len1 = index1.get_lookup_table().prefix_length;
    let lut_len2 = index2.get_lookup_table().prefix_length;
    let lut_len = max(lut_len1, lut_len2);

    if lut_len1 != lut_len2 {
        log::warn!("Different lookup table prefix lengths: {} {}", lut_len1, lut_len2);
        log::warn!("Using length {} for the resulting index", lut_len);
    }

    lut_len
}

fn run_merge<SS: SubsetSeq + Send + Sync>(index1: SbwtIndex<SS>, index2: SbwtIndex<SS>, low_ram: bool, keep_redundant_dummies: bool, n_threads: usize) -> SbwtIndex<SS> {
    let lut_len = resolve_lut_len(&index1, &index2);

    log::info!("Computing the merge interleaving (low-ram mode: {})", low_ram);
    let interl = MergeInterleaving::new(&index1, &index2, low_ram, n_threads);
    log::info!("Executing the merge");
    if keep_redundant_dummies {
        merge_without_cleanup(Arc::new(index1), Arc::new(index2), Arc::new(interl), lut_len, n_threads)
    } else {
        merge(Arc::new(index1), Arc::new(index2), Arc::new(interl), lut_len, n_threads)
    }
}

fn merge_command(matches: &clap::ArgMatches) {

    let n_threads = *matches.get_one::<usize>("threads").unwrap();
    let sbwt1_path = matches.get_one::<std::path::PathBuf>("sbwt1").unwrap();
    let sbwt2_path = matches.get_one::<std::path::PathBuf>("sbwt2").unwrap();
    let sbwt_outfile = matches.get_one::<std::path::PathBuf>("output").unwrap();
    let cpp_format = matches.get_flag("load-cpp-format");
    let low_ram = matches.get_flag("low-ram");
    let keep_redundant_dummies = matches.get_flag("keep-redundant-dummies");

    // Open output file (open early to fail early if there is a problem)
    let mut out = BufWriter::new(File::create(sbwt_outfile).unwrap());

    // Read sbwts
    let index1 = load_index(sbwt1_path, cpp_format);
    let index2 = load_index(sbwt2_path, cpp_format);

    // To avoid variants^2 match arms, we require that both indices have the same SubsetSeq implementation.
    match (index1, index2) {
        (SbwtIndexVariant::SubsetMatrix(sbwt1), SbwtIndexVariant::SubsetMatrix(sbwt2)) => {
            let merged = run_merge(sbwt1, sbwt2, low_ram, keep_redundant_dummies, n_threads);
            log::info!("Serializing to {}", sbwt_outfile.display());
            SbwtIndexVariant::SubsetMatrix(merged).serialize(&mut out).unwrap();
            log::info!("Finished");
        },
        (SbwtIndexVariant::SubsetCorrectionSets(sbwt1), SbwtIndexVariant::SubsetCorrectionSets(sbwt2)) => {
            let merged = run_merge(sbwt1, sbwt2, low_ram, keep_redundant_dummies, n_threads);
            log::info!("Serializing to {}", sbwt_outfile.display());
            SbwtIndexVariant::SubsetCorrectionSets(merged).serialize(&mut out).unwrap();
            log::info!("Finished");
        },
        (SbwtIndexVariant::SubsetInterleavedMatrix(sbwt1), SbwtIndexVariant::SubsetInterleavedMatrix(sbwt2)) => {
            let merged = run_merge(sbwt1, sbwt2, low_ram, keep_redundant_dummies, n_threads);
            log::info!("Serializing to {}", sbwt_outfile.display());
            SbwtIndexVariant::SubsetInterleavedMatrix(merged).serialize(&mut out).unwrap();
            log::info!("Finished");
        },
        _ => {
            panic!("SBWT merge requires that both indices have the same SubsetSeq implementation")
        }
    };
}

fn run_intersect<SS: SubsetSeq + Send + Sync + Clone>(index1: SbwtIndex<SS>, index2: SbwtIndex<SS>, low_ram: bool, n_threads: usize) -> SbwtIndex<SS> {
    let lut_len = resolve_lut_len(&index1, &index2);

    log::info!("Computing the merge interleaving (low-ram mode: {})", low_ram);
    let interl = MergeInterleaving::new(&index1, &index2, low_ram, n_threads);
    log::info!("Executing the intersection");
    intersect(Arc::new(index1), Arc::new(index2), Arc::new(interl), lut_len, low_ram, n_threads)
        .unwrap_or_else(|e| panic!("{e:?}"))
}

fn intersect_command(matches: &clap::ArgMatches) {

    let n_threads = *matches.get_one::<usize>("threads").unwrap();
    let sbwt1_path = matches.get_one::<std::path::PathBuf>("sbwt1").unwrap();
    let sbwt2_path = matches.get_one::<std::path::PathBuf>("sbwt2").unwrap();
    let sbwt_outfile = matches.get_one::<std::path::PathBuf>("output").unwrap();
    let cpp_format = matches.get_flag("load-cpp-format");
    let low_ram = matches.get_flag("low-ram");

    // Open output file early to fail fast if path is invalid
    let mut out = BufWriter::new(File::create(sbwt_outfile).unwrap());

    // Read both indexes
    let mut index1 = load_index(sbwt1_path, cpp_format);
    index1.build_select();
    let index2 = load_index(sbwt2_path, cpp_format);

    // To avoid variants^2 match arms, we require that both indices have the same SubsetSeq implementation.
    match (index1, index2) {
        (SbwtIndexVariant::SubsetMatrix(sbwt1), SbwtIndexVariant::SubsetMatrix(sbwt2)) => {
            let result = run_intersect(sbwt1, sbwt2, low_ram, n_threads);
            log::info!("Serializing to {}", sbwt_outfile.display());
            SbwtIndexVariant::SubsetMatrix(result).serialize(&mut out).unwrap();
            log::info!("Finished");
        },
        (SbwtIndexVariant::SubsetCorrectionSets(sbwt1), SbwtIndexVariant::SubsetCorrectionSets(sbwt2)) => {
            let result = run_intersect(sbwt1, sbwt2, low_ram, n_threads);
            log::info!("Serializing to {}", sbwt_outfile.display());
            SbwtIndexVariant::SubsetCorrectionSets(result).serialize(&mut out).unwrap();
            log::info!("Finished");
        },
        (SbwtIndexVariant::SubsetInterleavedMatrix(sbwt1), SbwtIndexVariant::SubsetInterleavedMatrix(sbwt2)) => {
            let result = run_intersect(sbwt1, sbwt2, low_ram, n_threads);
            log::info!("Serializing to {}", sbwt_outfile.display());
            SbwtIndexVariant::SubsetInterleavedMatrix(result).serialize(&mut out).unwrap();
            log::info!("Finished");
        },
        _ => {
            panic!("SBWT intersection requires that both indices have the same SubsetSeq implementation")
        }
    };
}

fn run_difference<SS: SubsetSeq + Send + Sync + Clone>(index1: SbwtIndex<SS>, index2: SbwtIndex<SS>, low_ram: bool, n_threads: usize) -> SbwtIndex<SS> {
    let lut_len = resolve_lut_len(&index1, &index2);

    log::info!("Computing the merge interleaving (low-ram mode: {})", low_ram);
    let interl = MergeInterleaving::new(&index1, &index2, low_ram, n_threads);
    log::info!("Executing the difference (index1 \\ index2)");
    difference(Arc::new(index1), Arc::new(index2), Arc::new(interl), lut_len, low_ram, n_threads)
        .unwrap_or_else(|e| panic!("{e:?}"))
}

fn difference_command(matches: &clap::ArgMatches) {

    let n_threads = *matches.get_one::<usize>("threads").unwrap();
    let sbwt1_path = matches.get_one::<std::path::PathBuf>("sbwt1").unwrap();
    let sbwt2_path = matches.get_one::<std::path::PathBuf>("sbwt2").unwrap();
    let sbwt_outfile = matches.get_one::<std::path::PathBuf>("output").unwrap();
    let cpp_format = matches.get_flag("load-cpp-format");
    let low_ram = matches.get_flag("low-ram");

    let mut out = BufWriter::new(File::create(sbwt_outfile).unwrap());

    let mut index1 = load_index(sbwt1_path, cpp_format);
    index1.build_select(); // Required for difference
    let index2 = load_index(sbwt2_path, cpp_format);

    // To avoid variants^2 match arms, we require that both indices have the same SubsetSeq implementation.
    match (index1, index2) {
        (SbwtIndexVariant::SubsetMatrix(sbwt1), SbwtIndexVariant::SubsetMatrix(sbwt2)) => {
            let result = run_difference(sbwt1, sbwt2, low_ram, n_threads);
            log::info!("Serializing to {}", sbwt_outfile.display());
            SbwtIndexVariant::SubsetMatrix(result).serialize(&mut out).unwrap();
            log::info!("Finished");
        },
        (SbwtIndexVariant::SubsetCorrectionSets(sbwt1), SbwtIndexVariant::SubsetCorrectionSets(sbwt2)) => {
            let result = run_difference(sbwt1, sbwt2, low_ram, n_threads);
            log::info!("Serializing to {}", sbwt_outfile.display());
            SbwtIndexVariant::SubsetCorrectionSets(result).serialize(&mut out).unwrap();
            log::info!("Finished");
        },
        (SbwtIndexVariant::SubsetInterleavedMatrix(sbwt1), SbwtIndexVariant::SubsetInterleavedMatrix(sbwt2)) => {
            let result = run_difference(sbwt1, sbwt2, low_ram, n_threads);
            log::info!("Serializing to {}", sbwt_outfile.display());
            SbwtIndexVariant::SubsetInterleavedMatrix(result).serialize(&mut out).unwrap();
            log::info!("Finished");
        },
        _ => {
            panic!("SBWT difference requires that both indices have the same SubsetSeq implementation")
        }
    };
}

fn run_jaccard<SS: SubsetSeq + Send + Sync>(index1: SbwtIndex<SS>, index2: SbwtIndex<SS>, low_ram: bool, n_threads: usize) {
    let interl = MergeInterleaving::new(&index1, &index2, low_ram, n_threads);

    let intersection = interl.intersection_size();
    let union = interl.union_size();
    let jaccard = intersection as f64 / union as f64;
    println!("Intersection size: {}", intersection);
    println!("Union size: {}", union);
    println!("Jaccard index: {}", jaccard);
}

fn jaccard_command(matches: &clap::ArgMatches) {

    let n_threads = *matches.get_one::<usize>("threads").unwrap();
    let sbwt1_path = matches.get_one::<std::path::PathBuf>("sbwt1").unwrap();
    let sbwt2_path = matches.get_one::<std::path::PathBuf>("sbwt2").unwrap();
    let cpp_format = matches.get_flag("load-cpp-format");
    let low_ram = matches.get_flag("low-ram");

    // Read sbwts
    let index1 = load_index(sbwt1_path, cpp_format);
    let index2 = load_index(sbwt2_path, cpp_format);

    // To avoid variants^2 match arms, we require that both indices have the same SubsetSeq implementation.
    match (index1, index2) {
        (SbwtIndexVariant::SubsetMatrix(sbwt1), SbwtIndexVariant::SubsetMatrix(sbwt2)) => {
            run_jaccard(sbwt1, sbwt2, low_ram, n_threads);
        },
        (SbwtIndexVariant::SubsetCorrectionSets(sbwt1), SbwtIndexVariant::SubsetCorrectionSets(sbwt2)) => {
            run_jaccard(sbwt1, sbwt2, low_ram, n_threads);
        },
        (SbwtIndexVariant::SubsetInterleavedMatrix(sbwt1), SbwtIndexVariant::SubsetInterleavedMatrix(sbwt2)) => {
            run_jaccard(sbwt1, sbwt2, low_ram, n_threads);
        },
        _ => {
            panic!("SBWT jaccard requires that both indices have the same SubsetSeq implementation")
        }
    };
}

fn kmer_at_rank_command(matches: &clap::ArgMatches) {
    let indexfile = matches.get_one::<std::path::PathBuf>("index").unwrap();
    let rank = *matches.get_one::<usize>("rank").unwrap();
    let cpp_format = matches.get_flag("load-cpp-format");

    let mut sbwt = load_index(indexfile, cpp_format);

    if rank >= sbwt.n_sets() {
        eprintln!("Error: rank {} is out of bounds (index has {} sets)", rank, sbwt.n_sets());
        std::process::exit(1);
    }
    log::info!("Building select support");
    sbwt.build_select();
    let mut buf = Vec::<u8>::with_capacity(sbwt.k() + 1);
    sbwt.push_kmer_to_vec(rank, &mut buf);
    buf.push(b'\n');
    std::io::stdout().write_all(&buf).unwrap();
}

fn check_command(matches: &clap::ArgMatches) {
    let index_path = matches.get_one::<std::path::PathBuf>("index").unwrap();
    let cpp_format = matches.get_flag("load-cpp-format");
    let invariant_check = matches.get_flag("invariant");
    let original_sequences = matches.get_one::<std::path::PathBuf>("original-sequences");
    let add_revcomp = matches.get_flag("add-revcomp");

    check::run_check(index_path, cpp_format, invariant_check, original_sequences, add_revcomp);
}
#[derive(Debug)]
pub struct TempFilePath {
    path: PathBuf,
    delete_on_drop: bool,
}

impl Drop for TempFilePath {
    fn drop(&mut self) {
        if self.delete_on_drop {
            log::trace!("Dropping temp file {}", self.path.display());
            std::fs::remove_file(&self.path).unwrap();
        } else {
            log::trace!("Keeping temp file {} on drop", self.path.display());
        }
    }
}

impl TempFilePath {

    // Does not check if the filename is taken
    fn pick_random_filename(dir: &Path, prefix: &str, random_infix_length: usize, suffix: &str) -> PathBuf {
        let mut random_part = String::new();
        for _ in 0..random_infix_length {
            let r = rand::random_range(0..26);
            let c = b'a' + r; // Random character from a..z
            random_part.push(c as char);
        }

        let mut fname = String::new();
        fname.push_str(prefix);
        fname.push_str(&random_part);
        fname.push_str(suffix);

        let mut path = dir.to_path_buf();
        path.push(fname);
        path
    }

    // Pick random filenames with the given parameters until it finds one that is free
    fn new(dir: &Path, prefix: &str, random_infix_length: usize, suffix: &str, delete_on_drop: bool) -> Self {
        let mut path = Self::pick_random_filename(dir, prefix, random_infix_length, suffix);
        let mut file = std::fs::File::create_new(&path);

        while let Err(e) = file {
            match e.kind() {
                std::io::ErrorKind::AlreadyExists => {
                    // Try again
                    log::warn!("Temporary filename collision {}, trying again...", path.display());
                    path = Self::pick_random_filename(dir, prefix, random_infix_length, suffix);
                    file = std::fs::File::create_new(&path);

                },
                _ => panic!("Error creating temp file: {} {}", path.display(), e),
            }
        }

        log::trace!("Creating temp file {}", path.display());
        Self{ path, delete_on_drop }

    }
}

fn unitigs_to_tempfile(index: &mut SbwtIndexVariant, lcs: &LcsArray, temp_dir: &Path, n_threads: usize, delete_on_drop: bool) -> TempFilePath {
    std::fs::create_dir_all(temp_dir).expect("failed to create --temp-dir");
    let unitigs_path = TempFilePath::new(temp_dir, "unitigs", 8, ".fna", delete_on_drop);
    log::info!("Exporting unitigs of to {}", unitigs_path.path.display());
    let mut unitigs_out = BufWriter::new(File::create(&unitigs_path.path).unwrap());
    index.parallel_export_unitigs(&mut unitigs_out, Some(lcs), n_threads);
    unitigs_path
}

fn check_set_operation_command(matches: &clap::ArgMatches) {
    let op = matches.get_one::<String>("op").unwrap().as_str();
    let seq1_path = matches.get_one::<std::path::PathBuf>("seq1").map(|p| p.as_path());
    let seq2_path = matches.get_one::<std::path::PathBuf>("seq2").map(|p| p.as_path());
    let sbwt1_path = matches.get_one::<std::path::PathBuf>("sbwt1").unwrap();
    let sbwt2_path = matches.get_one::<std::path::PathBuf>("sbwt2").unwrap();
    let result_path = matches.get_one::<std::path::PathBuf>("result").unwrap();
    let cpp_format = matches.get_flag("load-cpp-format");
    let temp_dir = matches.get_one::<std::path::PathBuf>("temp-dir").unwrap();
    let keep_unitigs = matches.get_flag("keep-unitigs");
    let n_threads = *matches.get_one::<usize>("threads").unwrap();

    std::fs::create_dir_all(temp_dir).expect("failed to create --temp-dir");

    let op = match op {
        "merge" => check::SetOperation::Union,
        "intersect" => check::SetOperation::Intersection,
        "difference" => check::SetOperation::Difference,
        _ => panic!("Unkown set operation {op}"),
    };

    log::info!("Loading sbwt1 from {}", sbwt1_path.display());
    let mut index1 = load_index(sbwt1_path, cpp_format);
    log::info!("Loading sbwt2 from {}", sbwt2_path.display());
    let mut index2 = load_index(sbwt2_path, cpp_format);
    log::info!("Loading result index from {}", result_path.display());
    let mut result_index = load_index(result_path, cpp_format);

    let lcs1 = load_lcs_or_build_otherwise(
        &default_lcs_path(sbwt1_path), &index1, n_threads, false // TODO: flag to optimize peak RAM
    );

    let lcs2 = load_lcs_or_build_otherwise(
        &default_lcs_path(sbwt2_path), &index2, n_threads, false // TODO: flag to optimize peak RAM
    );

    let seq1_source = match seq1_path {
        Some(p) => TempFilePath{path: p.to_path_buf(), delete_on_drop: false}, // Never delete existing seq file
        None => { unitigs_to_tempfile(&mut index1, &lcs1, temp_dir, n_threads, !keep_unitigs) }
    };

    let seq2_source = match seq2_path {
        Some(p) => TempFilePath{path: p.to_path_buf(), delete_on_drop: false}, // Never delete existing seq file
        None => { unitigs_to_tempfile(&mut index2, &lcs2, temp_dir, n_threads, !keep_unitigs) }
    };

    check::run_check_set_operation(op, 
        check::InputTriple{ source_seqs: seq1_source.path.to_path_buf(), index: &index1, lcs: &lcs1 }, 
        check::InputTriple{ source_seqs: seq2_source.path.to_path_buf(), index: &index2, lcs: &lcs2 }, 
        &mut result_index)
}

// check-rev-comp: the RevCompProperty of the k-mers of an index (see SbwtIndex::find_rev_comp_property
// and SbwtIndex::check_one_orientation), printed with the one recorded in the file; with
// --output, the index is written with the property found.
//
// The suffix group marks are used only when the index may be Closed: an index not recorded as
// Disjoint is first checked with SbwtIndex::check_one_orientation, which on a Disjoint index is
// the whole check and on an index with a k-mer and its reverse complement stops at the first one.
// Only then are the marks loaded from <index>.sufgroups, or computed (as build-sufgroups does) and
// saved there if that file does not exist, unless --no-sufgroups is given.
fn check_rev_comp_command(matches: &clap::ArgMatches) {
    let indexfile = matches.get_one::<std::path::PathBuf>("index").unwrap();
    let outfile = matches.get_one::<std::path::PathBuf>("output");
    let n_threads = *matches.get_one::<usize>("threads").unwrap();
    if let Some(outfile) = outfile {
        assert!(outfile != indexfile, "the output file may not be the input file");
    }
    // Open the output file early to fail fast if the path is invalid
    let mut out = outfile.map(|p| BufWriter::new(File::create(p).unwrap()));
    // Without --output, a bit matrix (rank9) index is checked as the interleaved matrix, which is
    // faster; with --output, the index is loaded as it is, so that it is written in its own type.
    let mut index = if outfile.is_some() { load_index(indexfile, false) } else { load_index_for_queries(indexfile, false, false) };
    let recorded = index.rev_comp_property();
    log::info!("Checking the reverse complements of {} k-mers (recorded property: {:?})", index.n_kmers(), recorded);
    let start = std::time::Instant::now();
    // Whether the index has a k-mer with its reverse complement (then it may be Closed)
    let has_pairs = recorded != RevCompProperty::Disjoint && match index.check_one_orientation(n_threads) {
        Ok(()) => false,
        Err(e) => {
            log::info!("Not one-orientation ({}) after {:.1} s", e, start.elapsed().as_secs_f64());
            true
        }
    };
    let mut sufgroups_s = 0.0;
    let sufgroups = if has_pairs && !matches.get_flag("no-sufgroups") {
        let t = std::time::Instant::now();
        let path = indexfile.with_extension("sufgroups");
        let loaded = path.exists();
        let sufgroups = if loaded {
            log::info!("Loading the suffix group marks from {}", path.display());
            let sufgroups = Sufgroups::load(&mut std::io::BufReader::new(File::open(&path).unwrap())).unwrap();
            assert_eq!(sufgroups.len(), index.n_sets(), "the suffix group marks in {} do not belong to the index", path.display());
            sufgroups
        } else {
            let sufgroups = compute_sufgroups(&index, indexfile, n_threads, false);
            log::info!("Saving the suffix group marks to {}", path.display());
            let mut out = BufWriter::new(File::create(&path).unwrap());
            let n_bytes = sufgroups.serialize(&mut out).unwrap();
            out.flush().unwrap();
            log::info!("{} bytes written", n_bytes);
            sufgroups
        };
        sufgroups_s = t.elapsed().as_secs_f64();
        println!("sufgroups: {} {} in {:.1} s", if loaded { "loaded from" } else { "computed and saved to" }, path.display(), sufgroups_s);
        Some(sufgroups)
    } else {
        None
    };
    let property = if !has_pairs && recorded != RevCompProperty::Disjoint {
        RevCompProperty::Disjoint // check_one_orientation passed
    } else {
        index.find_rev_comp_property(n_threads, sufgroups.as_ref())
    };
    println!("property: {:?}, recorded: {:?}, k-mers: {}, seconds: {:.1} (of which the suffix group marks {:.1})", property, recorded, index.n_kmers(), start.elapsed().as_secs_f64(), sufgroups_s);
    if recorded != RevCompProperty::Unknown && recorded != property {
        log::warn!("The index is recorded as {:?}, but its k-mers are {:?}", recorded, property);
    }
    if let (Some(out), Some(outfile)) = (out.as_mut(), outfile) {
        index.set_rev_comp_property(property);
        log::info!("Writing the index as {:?} to {}", property, outfile.display());
        let n_bytes = index.serialize(out).unwrap();
        out.flush().unwrap();
        log::info!("{} bytes written", n_bytes);
    }
}

fn transform_index_command(matches: &clap::ArgMatches) {
    let indexfile = matches.get_one::<std::path::PathBuf>("index").unwrap();
    let outfile = matches.get_one::<std::path::PathBuf>("output").unwrap();
    let target_type = matches.get_one::<String>("type").unwrap();
    let cpp_format = matches.get_flag("load-cpp-format");

    // Open output file early to fail fast if path is invalid
    let mut out = BufWriter::new(File::create(outfile).unwrap());

    let index = load_index(indexfile, cpp_format);
    // The conversions below rebuild the index from its parts, which do not include its RevCompProperty.
    let rev_comp = index.rev_comp_property();

    let mut transformed = transform_index(index, target_type);

    transformed.set_rev_comp_property(rev_comp);

    log::info!("Serializing to {}", outfile.display());
    let n_bytes = transformed.serialize(&mut out).unwrap();
    log::info!("{} bytes written", n_bytes);
}

// The index converted to the subset sequence type `target_type` (bit_matrix, correction_sets or
// interleaved_matrix). The RevCompProperty is not kept: the conversions rebuild the index
// from its parts.
fn transform_index(index: SbwtIndexVariant, target_type: &str) -> SbwtIndexVariant {
    // The target type strings are validated by clap, so no other combinations are possible.
    match (index, target_type) {
        (SbwtIndexVariant::SubsetMatrix(sbwt), "bit_matrix") => {
            log::warn!("The index is already a bit matrix index");
            SbwtIndexVariant::SubsetMatrix(sbwt)
        },
        (SbwtIndexVariant::SubsetCorrectionSets(sbwt), "correction_sets") => {
            log::warn!("The index is already a correction sets index");
            SbwtIndexVariant::SubsetCorrectionSets(sbwt)
        },
        (SbwtIndexVariant::SubsetCorrectionSets(sbwt), "bit_matrix") => {
            log::info!("Transform correction sets -> bit matrix");
            let (sbwt_subsetseq, n_kmers, k, _c_array, prefix_lookup_table) = sbwt.into_parts();
            let p = prefix_lookup_table.prefix_length;
            let rows: Vec<BitVec<u64, Lsb0>> = sbwt_subsetseq.into_bitvectors();
            let ss_new = SubsetMatrix::new_from_bit_vectors(rows);
            let index_new = SbwtIndex::<SubsetMatrix>::from_subset_seq(ss_new, n_kmers, k, p);
            SbwtIndexVariant::SubsetMatrix(index_new)
        },
        (SbwtIndexVariant::SubsetMatrix(sbwt), "correction_sets") => {
            log::info!("Transform bit matrix -> correction sets");
            let (sbwt_subsetseq, n_kmers, k, _c_array, prefix_lookup_table) = sbwt.into_parts();
            let p = prefix_lookup_table.prefix_length;
            let rows: Vec<BitVec<u64, Lsb0>> = sbwt_subsetseq.into_bitvectors();
            log::info!("Calling new from bit vectors");
            let ss_new = SubsetCorrectionSets::new_from_bit_vectors(rows);
            log::info!("Construction done for subset sequence of size {}, constructing SBWT index", ss_new.size_in_bytes());
            let index_new = SbwtIndex::<SubsetCorrectionSets>::from_subset_seq(ss_new, n_kmers, k, p);
            log::info!("SBWT construction done");
            SbwtIndexVariant::SubsetCorrectionSets(index_new)
        },
        (SbwtIndexVariant::SubsetInterleavedMatrix(sbwt), "interleaved_matrix") => {
            log::warn!("The index is already an interleaved matrix index");
            SbwtIndexVariant::SubsetInterleavedMatrix(sbwt)
        },
        (SbwtIndexVariant::SubsetMatrix(sbwt), "interleaved_matrix") => {
            log::info!("Transform bit matrix -> interleaved matrix");
            let (sbwt_subsetseq, n_kmers, k, c_array, prefix_lookup_table) = sbwt.into_parts();
            let had_select = sbwt_subsetseq.has_select_support();
            let mut ss_new = SubsetInterleavedMatrix::new_from_bit_vectors(sbwt_subsetseq.into_bitvectors());
            if had_select {
                // Keep the select support of the input, as the file of the input had it
                ss_new.build_select();
            }
            SbwtIndexVariant::SubsetInterleavedMatrix(SbwtIndex::<SubsetInterleavedMatrix>::from_parts(ss_new, n_kmers, k, c_array, prefix_lookup_table))
        },
        (SbwtIndexVariant::SubsetCorrectionSets(sbwt), "interleaved_matrix") => {
            log::info!("Transform correction sets -> interleaved matrix");
            let (sbwt_subsetseq, n_kmers, k, _c_array, prefix_lookup_table) = sbwt.into_parts();
            let p = prefix_lookup_table.prefix_length;
            let ss_new = SubsetInterleavedMatrix::new_from_bit_vectors(sbwt_subsetseq.into_bitvectors());
            SbwtIndexVariant::SubsetInterleavedMatrix(SbwtIndex::<SubsetInterleavedMatrix>::from_subset_seq(ss_new, n_kmers, k, p))
        },
        (SbwtIndexVariant::SubsetInterleavedMatrix(sbwt), "bit_matrix") => {
            log::info!("Transform interleaved matrix -> bit matrix");
            let (sbwt_subsetseq, n_kmers, k, _c_array, prefix_lookup_table) = sbwt.into_parts();
            let p = prefix_lookup_table.prefix_length;
            let ss_new = SubsetMatrix::new_from_bit_vectors(sbwt_subsetseq.into_bitvectors());
            SbwtIndexVariant::SubsetMatrix(SbwtIndex::<SubsetMatrix>::from_subset_seq(ss_new, n_kmers, k, p))
        },
        (SbwtIndexVariant::SubsetInterleavedMatrix(sbwt), "correction_sets") => {
            log::info!("Transform interleaved matrix -> correction sets");
            let (sbwt_subsetseq, n_kmers, k, _c_array, prefix_lookup_table) = sbwt.into_parts();
            let p = prefix_lookup_table.prefix_length;
            let ss_new = SubsetCorrectionSets::new_from_bit_vectors(sbwt_subsetseq.into_bitvectors());
            SbwtIndexVariant::SubsetCorrectionSets(SbwtIndex::<SubsetCorrectionSets>::from_subset_seq(ss_new, n_kmers, k, p))
        },
        (_, t) => unreachable!("Unknown target index type {}", t),
    }
}

// A temporary file of remove-revcomp, deleted when this is dropped (also when the command stops
// with a panic).
struct TempPath(PathBuf);

impl Drop for TempPath {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

// `sbwt remove-revcomp`: an index with one orientation of every k-mer pair, from an existing index,
// without the original data (exactly half the k-mers for an index built with reverse complements;
// k-mers whose reverse complement is not in the index are kept). Steps:
// 1. the unitigs of the index, to a temporary file (Dbg::parallel_export_unitigs; the suffix group
//    marks from index.sufgroups, else from index.lcs, else computed from the index);
// 2. one k-mer of every pair, in maximal runs per unitig, to a second temporary file
//    (sbwt::select_one_orientation, with the marks of step 1);
// 3. the orientations of the kept sequences, so that neighbouring ones link up
//    (sbwt::optimize_unitig_orientation), and the new index built from them in those orientations,
//    marked as a one-orientation index, with the same k and prefix lookup table length.
// If the index has no k-mer whose reverse complement is in it too, nothing is removed and nothing
// is built: an index that is not marked is written marked (in the type of --type); a marked one is
// left as it is.
fn remove_revcomp_command(matches: &clap::ArgMatches) {
    let indexfile = matches.get_one::<PathBuf>("index").unwrap();
    let out_prefix = one_orientation_prefix(matches.get_one::<PathBuf>("output-prefix").unwrap());
    let sbwt_path = path_with(&out_prefix, ".sbwt");
    let sbwt_out = BufWriter::new(File::create(&sbwt_path).unwrap()); // Open already here to fail early if problems
    let index = load_index(indexfile, false);
    // We unwrap the enum here because Dbg<...> needs a concrete SubsetSeq type
    let written = match index {
        SbwtIndexVariant::SubsetMatrix(sbwt) => remove_revcomp(sbwt, SbwtIndexVariant::SubsetMatrix, matches, indexfile, &out_prefix, sbwt_out),
        SbwtIndexVariant::SubsetCorrectionSets(sbwt) => remove_revcomp(sbwt, SbwtIndexVariant::SubsetCorrectionSets, matches, indexfile, &out_prefix, sbwt_out),
        SbwtIndexVariant::SubsetInterleavedMatrix(sbwt) => remove_revcomp(sbwt, SbwtIndexVariant::SubsetInterleavedMatrix, matches, indexfile, &out_prefix, sbwt_out),
    };
    if !written {
        let _ = std::fs::remove_file(&sbwt_path);
    }
}

// remove_revcomp_command on the index of type SS (`wrap` puts it back into the enum). Returns
// whether an index was written.
fn remove_revcomp<SS: SubsetSeq + Send + Sync>(mut sbwt: SbwtIndex<SS>, wrap: fn(SbwtIndex<SS>) -> SbwtIndexVariant, matches: &clap::ArgMatches,
        indexfile: &Path, out_prefix: &Path, mut sbwt_out: BufWriter<File>) -> bool {
    let n_threads = *matches.get_one::<usize>("threads").unwrap();
    let mem_gb = *matches.get_one::<usize>("mem-gb").unwrap();
    let temp_dir = matches.get_one::<PathBuf>("temp-dir").unwrap();
    let target_type = matches.get_one::<String>("type").unwrap().clone();
    let build_lcs = matches.get_flag("build-lcs");
    let build_sufgroups = matches.get_flag("build-sufgroups");
    let total_start = std::time::Instant::now();
    let (k, precalc_length, n_kmers_in, n_sets_in) = (sbwt.k(), sbwt.get_lookup_table().prefix_length, sbwt.n_kmers(), sbwt.n_sets());
    let marked = sbwt.rev_comp_property() == RevCompProperty::Disjoint;
    let dummy_share = |n_kmers: usize, n_sets: usize| 100.0 * (n_sets - n_kmers) as f64 / n_kmers.max(1) as f64;
    log::info!("Input index: k = {}, {} k-mers, {} dummy sets ({:.2}% of the k-mers), prefix lookup table length {}{}",
        k, n_kmers_in, n_sets_in - n_kmers_in, dummy_share(n_kmers_in, n_sets_in), precalc_length,
        if marked { ", a one-orientation index" } else { "" });

    // 1. The unitigs, with the suffix group marks of the index
    let t = std::time::Instant::now();
    if !sbwt.sbwt().has_select_support() {
        log::info!("Building select support for the unitig export");
        sbwt.build_select();
    }
    let unitigs_path = TempPath(temp_dir.join(format!("remove-revcomp-{}-unitigs.fna", std::process::id())));
    let sufgroups = {
        let sufgroups_path = indexfile.with_extension("sufgroups");
        let lcs_path = default_lcs_path(indexfile);
        let dbg = if sufgroups_path.exists() {
            log::info!("Using the suffix group marks at {}", sufgroups_path.display());
            let sufgroups = Sufgroups::load(&mut std::io::BufReader::new(File::open(&sufgroups_path).unwrap())).unwrap();
            assert_eq!(sufgroups.len(), sbwt.n_sets(), "the suffix group marks in {} do not belong to the index", sufgroups_path.display());
            Dbg::new_with_k_minus_1_marks(&sbwt, sufgroups.into_marks())
        } else if lcs_path.exists() {
            log::info!("Computing the suffix group marks from the LCS array at {}", lcs_path.display());
            let lcs = LcsArray::load(&mut std::io::BufReader::new(File::open(&lcs_path).unwrap())).unwrap();
            Dbg::new(&sbwt, Some(&lcs), n_threads)
        } else {
            log::info!("No suffix group marks or LCS array next to the index: computing the suffix group marks from the index");
            Dbg::new(&sbwt, None, n_threads)
        };
        log::info!("Exporting the unitigs to {}", unitigs_path.0.display());
        let mut out = BufWriter::new(File::create(&unitigs_path.0).unwrap());
        dbg.parallel_export_unitigs(&mut out, n_threads);
        out.flush().unwrap();
        Sufgroups::new(dbg.into_marks().0)
    };
    let t_export = t.elapsed().as_secs_f64();

    // 2. One orientation of every pair
    let t = std::time::Instant::now();
    let kept_path = TempPath(temp_dir.join(format!("remove-revcomp-{}-kept.fna", std::process::id())));
    log::info!("Selecting one k-mer of every reverse complement pair into {}", kept_path.0.display());
    let stats = {
        let reader = MySeqReader { inner: DynamicFastXReader::from_file(&unitigs_path.0).unwrap() };
        let mut out = BufWriter::new(File::create(&kept_path.0).unwrap());
        let stats = sbwt::select_one_orientation(&sbwt, &sufgroups, reader, &mut out, n_threads).unwrap();
        out.flush().unwrap();
        stats
    };
    drop(unitigs_path);
    drop(sufgroups);
    let t_select = t.elapsed().as_secs_f64();
    assert_eq!(stats.n_kmers_in, n_kmers_in, "the unitigs do not have the k-mers of the index exactly once");
    log::info!("Unitigs: {} (kept whole {}, dropped {}, split {}); k-mers without their reverse complement in the index: {} ({:.2}%), all kept; sequences written: {} ({} k-mers, {} characters)",
        stats.n_unitigs, stats.n_unitigs_whole, stats.n_unitigs_dropped, stats.n_unitigs_split, stats.n_unpaired,
        100.0 * stats.n_unpaired as f64 / n_kmers_in.max(1) as f64, stats.n_sequences_out, stats.n_kmers_out, stats.n_chars_out);

    // Nothing to remove: the index is marked, or already was
    if stats.n_kmers_out == n_kmers_in {
        drop(kept_path);
        if marked {
            log::info!("No k-mer has its reverse complement in the index, and the index is marked as a one-orientation index already: nothing to do, nothing written");
            return false;
        }
        log::info!("No k-mer has its reverse complement in the index: nothing to remove. Writing the index marked as a one-orientation index (searched in both orientations) to {}", path_with(out_prefix, ".sbwt").display());
        let mut index = transform_index(wrap(sbwt), &target_type);
        index.set_rev_comp_property(RevCompProperty::Disjoint);
        let n_bytes = index.serialize(&mut sbwt_out).unwrap();
        sbwt_out.flush().unwrap();
        log::info!("Wrote sbwt index: {} bytes", n_bytes);
        return true;
    }
    drop(sbwt); // The input index is not needed any more

    // 3. The orientations, and the new index from the kept sequences in those orientations
    let t = std::time::Instant::now();
    log::info!("Choosing the orientations of the kept sequences");
    let orientations = sbwt::optimize_unitig_orientation(MySeqReader { inner: DynamicFastXReader::from_file(&kept_path.0).unwrap() }, k);
    let n_reversed = orientations.iter().filter(|o| **o == sbwt::Orientation::Reverse).count();
    let t_reorient = t.elapsed().as_secs_f64();
    let t = std::time::Instant::now();
    log::info!("Building the one-orientation index ({} of {} sequences reverse complemented)", n_reversed, orientations.len());
    let reader = SeqStreamWithOrientations::new(MySeqReader { inner: DynamicFastXReader::from_file(&kept_path.0).unwrap() }, orientations);
    macro_rules! build {
        ($ss:ty, $variant:path) => {{
            let builder = BitPackedKmerSortingDisk::new(reader, k).subset_seq::<$ss>().mem_gb(mem_gb).temp_dir(temp_dir)
                .n_threads(n_threads).one_orientation(true).build_lcs(build_lcs).precalc_length(precalc_length);
            if build_sufgroups {
                let (sbwt, lcs, sufgroups) = builder.run_with_sufgroups();
                ($variant(sbwt), lcs, Some(sufgroups))
            } else {
                let (sbwt, lcs) = builder.run();
                ($variant(sbwt), lcs, None)
            }
        }};
    }
    let (index, lcs, sufgroups) = match target_type.as_str() {
        "bit_matrix" => build!(SubsetMatrix, SbwtIndexVariant::SubsetMatrix),
        "correction_sets" => build!(SubsetCorrectionSets, SbwtIndexVariant::SubsetCorrectionSets),
        "interleaved_matrix" => build!(SubsetInterleavedMatrix, SbwtIndexVariant::SubsetInterleavedMatrix),
        t => unreachable!("Unknown index type {}", t),
    };
    drop(kept_path);
    let t_build = t.elapsed().as_secs_f64();

    let (n_kmers_out, n_sets_out) = (index.n_kmers(), index.n_sets());
    let sbwt_bytes = index.serialize(&mut sbwt_out).unwrap();
    sbwt_out.flush().unwrap();
    log::info!("Wrote sbwt index to {}: {} bytes ({:.2} bits / k-mer)", path_with(out_prefix, ".sbwt").display(), sbwt_bytes, sbwt_bytes as f64 * 8.0 / n_kmers_out.max(1) as f64);
    if let Some(lcs) = lcs {
        let path = path_with(out_prefix, ".lcs");
        let n = lcs.serialize(&mut BufWriter::new(File::create(&path).unwrap())).unwrap();
        log::info!("Wrote lcs array to {}: {} bytes", path.display(), n);
    }
    if let Some(sufgroups) = sufgroups {
        let path = path_with(out_prefix, ".sufgroups");
        let n = sufgroups.serialize(&mut BufWriter::new(File::create(&path).unwrap())).unwrap();
        log::info!("Wrote suffix group marks to {}: {} bytes", path.display(), n);
    }

    // Report and checks
    let in_bytes = std::fs::metadata(indexfile).map(|m| m.len()).unwrap_or(0);
    log::info!("Output index: {} k-mers ({:.2}% of the input), {} SBWT sets, {} dummy sets ({:.2}% of the k-mers; input {:.2}%), {} bytes ({:.1}% of the input file)",
        n_kmers_out, 100.0 * n_kmers_out as f64 / n_kmers_in.max(1) as f64, n_sets_out, n_sets_out - n_kmers_out,
        dummy_share(n_kmers_out, n_sets_out), dummy_share(n_kmers_in, n_sets_in), sbwt_bytes, 100.0 * sbwt_bytes as f64 / in_bytes.max(1) as f64);
    log::info!("Time: unitigs {:.1} s, selection {:.1} s, orientations {:.1} s, build {:.1} s, total {:.1} s",
        t_export, t_select, t_reorient, t_build, total_start.elapsed().as_secs_f64());
    if dummy_share(n_kmers_out, n_sets_out) > 1.5 * dummy_share(n_kmers_in, n_sets_in) + 1.0 {
        log::warn!("The share of dummy sets grew from {:.2}% to {:.2}% of the k-mers", dummy_share(n_kmers_in, n_sets_in), dummy_share(n_kmers_out, n_sets_out));
    }
    assert_eq!(stats.n_kmers_out, n_kmers_out, "the new index does not have the selected k-mers");
    if k % 2 == 1 {
        // Every k-mer without a reverse complement is kept, and one of every pair
        assert_eq!(2 * n_kmers_out, n_kmers_in + stats.n_unpaired, "the new index does not have one k-mer of every pair");
    }
    true
}

fn stats_command(matches: &clap::ArgMatches) {
    let index_path = matches.get_one::<std::path::PathBuf>("index").unwrap();
    let cpp_format = matches.get_flag("load-cpp-format");

    let index = load_index(index_path, cpp_format);

    println!("Number of k-mers: {}", index.n_kmers());
    println!("Number of sbwt sets: {}", index.n_sets());
}

fn build_subcommand() -> clap::Command {
    #[allow(unused_mut)]
    let mut cmd = clap::Command::new("build")
        .about("Build the SBWT and possibly the LCS array")
        .arg_required_else_help(true)
        .arg(clap::Arg::new("input")
            .help("Input fasta or fastq sequence file")
            .short('i')
            .long("input")
            .required(true)
            .value_parser(clap::value_parser!(std::path::PathBuf))
        )
        .arg(clap::Arg::new("input-list")
            .help("A file containing a list of filenames of sequence lines, one per line")
            .long("input-list")
            .conflicts_with("input")
            .value_parser(clap::value_parser!(std::path::PathBuf))
        )
        .arg(clap::Arg::new("output-prefix")
            .help("Prefix for the output filenames. Writes to file [prefix].sbwt, and also [prefix].lcs if --build-lcs is given. Also [prefix].sufgroups if --build-sufgroups is given.")
            .short('o')
            .long("output-prefix")
            .required(true)
            .value_parser(clap::value_parser!(std::path::PathBuf))
        )
        .arg(clap::Arg::new("temp-dir")
            .help("Directory for temporary files created during construction.")
            .long("temp-dir")
            .default_value(".")
            .value_parser(clap::value_parser!(std::path::PathBuf))
        )
        .arg(clap::Arg::new("type")
            .help("Subset sequence representation of the built index")
            .long("type")
            .default_value("bit_matrix")
            .value_parser(["bit_matrix", "correction_sets", "interleaved_matrix"])
        )
        .arg(clap::Arg::new("in-memory")
            .help("Sort k-mers in memory. Faster, but requires a lot of memory.")
            .long("in-memory")
            .action(clap::ArgAction::SetTrue)
        )
        .arg(clap::Arg::new("bounded-suffix-sort")
            .help("Build by sorting the k-bounded contexts of the input instead of sorting k-mers. Holds the concatenation of the input sequences in memory. Not limited to k <= 256. Ignores --mem-gb, --dedup-batches and --temp-dir.")
            .long("bounded-suffix-sort")
            .conflicts_with("in-memory")
            .action(clap::ArgAction::SetTrue)
        )
        .arg(clap::Arg::new("bucket-sort-prefix-length")
            .help("Length of the prefix used to bucket the contexts before sorting them. Only used with --bounded-suffix-sort.")
            .long("bucket-sort-prefix-length")
            .default_value("4")
            .value_parser(clap::value_parser!(usize)))
        .arg(clap::Arg::new("stream-sa-from-disk")
            .help("Whether to stream the suffix array from disk after it is constructed. Only used with --bounded-suffix-sort or --via-libsais if this binary is built with the 'libsais' feature enabled.")
            .long("stream-sa-from-disk")
            .action(clap::ArgAction::SetTrue)
        )
        .arg(clap::Arg::new("build-lcs")
            .help("Also build the LCS array (costs about log(k) bits per SBWT node)")
            .short('l')
            .long("build-lcs")
            .action(clap::ArgAction::SetTrue)
        )
        .arg(clap::Arg::new("build-sufgroups")
            .help("Also build the (k-1)-suffix group marks (1 bit per SBWT node), in the format of the suffix group marks of Themisto 2")
            .long("build-sufgroups")
            .action(clap::ArgAction::SetTrue)
        )
        .arg(clap::Arg::new("k")
            .help("k-mer length")
            .short('k')
            .required(true)
            .value_parser(clap::value_parser!(usize))
        )
        .arg(clap::Arg::new("mem-gb")
            .help("An approximate memory budget for various buffers, in gigabytes. The total memory usage may be higher. The larger the budget, the more effective the deduplication is with --dedup-batches.")
            .short('m')
            .long("mem-gb")
            .required(false)
            .value_parser(clap::value_parser!(usize))
            .default_value("8")
        )
        .arg(clap::Arg::new("dedup-batches")
            .help("Slows down the construction, but reduces temporary disk space usage and memory if the data has many duplicate k-mers.")
            .long("dedup-batches")
            .short('d')
            .action(clap::ArgAction::SetTrue)
        )
        .arg(clap::Arg::new("add-revcomp")
            .help("Add reverse reverse complements of all k-mers to the index.")
            .long("add-revcomp")
            .short('r')
            .action(clap::ArgAction::SetTrue))
        .arg(clap::Arg::new("one-orientation")
            .help("Build a one-orientation index, without reverse complements, marked so that queries search both orientations of a k-mer. The input is read twice: the sequences are first oriented so that neighbouring k-mers link up. Smallest when every k-mer is in the input in one orientation only, as in the unitigs of a canonical de Bruijn graph (e.g. from GGCAT); a k-mer that is in the input in both orientations is in the index in both. Adds _one_orientation to the output prefix.")
            .long("one-orientation")
            .conflicts_with("add-revcomp")
            .action(clap::ArgAction::SetTrue))
        .arg(clap::Arg::new("add-all-dummy-paths")
            .help("Include all dummy paths for every DNA run in the input, not only those strictly required by the SBWT structure.")
            .long("add-all-dummy-paths")
            .action(clap::ArgAction::SetTrue))
        .arg(clap::Arg::new("prefix-precalc-length")
            .help("Prefix precalc lookup table prefix length p. Larger p speeds up queries, but the table takes 4^(p+2) bytes of space.")
            .long("prefix-precalc")
            .short('p')
            .default_value("8")
            .value_parser(clap::value_parser!(usize)));

    #[cfg(feature = "libsais")]
    {
        cmd = cmd.arg(clap::Arg::new("via-libsais")
            .help("Build by constructing a suffix array and LCP array of the concatenation of the input with the libsais library, and deriving the SBWT from those. Holds the concatenation of the input sequences in memory, and is not limited to k <= 256.")
            .long("via-libsais")
            .conflicts_with_all(["in-memory", "bounded-suffix-sort"])
            .action(clap::ArgAction::SetTrue)
        );
    }

    cmd
}

fn main() {

    let cli = clap::Command::new("sbwt")
        .about("Command line tools using for the sbwt library.")
        .arg_required_else_help(true)
        .arg(clap::Arg::new("threads")
            .help("Number of threads to use for parallelized operations")
            .long("threads")
            .short('t')
            .default_value("4")
            .global(true)
            .value_parser(clap::value_parser!(usize))
        )
        .arg(clap::Arg::new("verbose")
            .help("Print more information when running.")
            .short('v')
            .long("verbose")
            .global(true)
            .action(clap::ArgAction::SetTrue)
        )
        .subcommand(build_subcommand())
        .subcommand(clap::Command::new("build-lcs")
            .arg_required_else_help(true)
            .about("Build the LCS array given an existing SBWT. Note that it's also possible build the SBWT and the LCS at the same time with the build-command.")
            .arg(clap::Arg::new("index")
                .help("SBWT index file")
                .short('i')
                .long("index")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("load-cpp-format")
                .help("Load the index from the format used by the C++ API (only supports plain-matrix).")
                .long("load-cpp-format")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("output")
                .help("The output filename. By default if the input is at index.sbwt, the output will be at index.lcs.")
                .long("output")
                .short('o')
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("low-ram")
                .help("Enable optimizations to reduce peak RAM at the expense of slower running time.")
                .long("low-ram")
                .action(clap::ArgAction::SetTrue)
            )
        )
        .subcommand(clap::Command::new("build-sufgroups")
            .arg_required_else_help(true)
            .about("Build the (k-1)-suffix group marks given an existing SBWT, from the LCS array next to it (index.lcs) if there is one, otherwise from the SBWT. The marks are in the format of the suffix group marks of Themisto 2. Note that it's also possible to build the SBWT and the marks at the same time with the build-command.")
            .arg(clap::Arg::new("index")
                .help("SBWT index file")
                .short('i')
                .long("index")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("load-cpp-format")
                .help("Load the index from the format used by the C++ API (only supports plain-matrix).")
                .long("load-cpp-format")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("output")
                .help("The output filename. By default if the input is at index.sbwt, the output will be at index.sufgroups.")
                .long("output")
                .short('o')
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("low-ram")
                .help("When computing the suffix group marks from the SBWT: less peak RAM at the expense of slower running time.")
                .long("low-ram")
                .action(clap::ArgAction::SetTrue)
            )
        )
        .subcommand(clap::Command::new("benchmark")
            .about("Benchmark queries on the index")
            .arg_required_else_help(true)
            .arg(clap::Arg::new("index")
                .help("SBWT index file")
                .short('i')
                .long("index")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("load-cpp-format")
                .help("Load the index from the format used by the C++ API (only supports plain-matrix).")
                .long("load-cpp-format")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("prefix-precalc-length")
                .help("Disregard the precalc table that is stored in the index, and compute a new table with this prefix length." )
                .long("prefix-precalc")
                .short('p')
                .value_parser(clap::value_parser!(usize))
            )
            .arg(clap::Arg::new("json-out")
                .help("The results are written to this file in JSON format.")
                .short('j')
                .long("json-out")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
        )
        .subcommand(clap::Command::new("lookup")
            .about("Look up the colex ranks of all k-mers. Printed as space-separated ascii integers, one line per query sequence. If a k-mer does not exist in the index, the colex rank is -1.")
            .arg_required_else_help(true)
            .arg(clap::Arg::new("index")
                .help("SBWT index file")
                .short('i')
                .long("index")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("lcs-file")
                .help("LCS file (default: if index is at index.sbwt, looks at index.lcs). Given with this option, the k-mers are searched with the LCS array, one read at a time; found at the default path, the LCS array is converted to suffix group marks for the batched search.")
                .short('l')
                .long("lcs-file")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("query")
                .help("Query sequences in FASTA or FASTQ format, possibly gzipped")
                .short('q')
                .long("query")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("output")
                .help("Output text file. If not given, prints to stdout.")
                .short('o')
                .long("output")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("membership-only")
                .help("Instead of colex ranks, prints an ascii bitvector B for each query sequence, such that B[i] = 1 iff the i-th k-mer is present in the index.")
                .short('b')
                .long("membership-only")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("both-orientations")
                .help("Look up each k-mer in both orientations, for an index that has some k-mers in one orientation only (e.g. built without --add-revcomp). A one-orientation index (build --one-orientation) is always searched in both orientations. Not supported with --lcs-file yet.")
                .long("both-orientations")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("load-cpp-format")
                .help("Load the index from the format used by the C++ API (only supports plain-matrix).")
                .long("load-cpp-format")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("sufgroups-file")
                .help("Suffix group marks file (default: if index is at index.sbwt, looks at index.sufgroups). With the marks, the k-mers are searched in batches of reads, without the LCS array. If no marks are found but index.lcs exists, the marks are made from the LCS array.")
                .long("sufgroups-file")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("no-convert")
                .help("Search the index as it is stored. By default an index of the bit matrix is converted to the interleaved matrix while it is loaded, which is faster to search.")
                .long("no-convert")
                .action(clap::ArgAction::SetTrue)
            )
        )
        .subcommand(clap::Command::new("matching-statistics")
            .about("For each position of the query, compute the longest match ending there, with length up to k, against the index.")
            .arg_required_else_help(true)
            .arg(clap::Arg::new("index")
                .help("SBWT index file")
                .short('i')
                .long("index")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("lcs-file")
                .help("LCS file (default: if index is at index.sbwt, looks at index.lcs)")
                .short('l')
                .long("lcs-file")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("sufgroups-file")
                .help("Compute the matching statistics with the (k-1)-suffix group marks from this file (from sbwt build-sufgroups) instead of the LCS array. Without --lcs-file and --sufgroups-file: the LCS array at index.lcs if it exists, else the marks at index.sufgroups, else the marks are computed from the index and saved there. Not for a one-orientation index yet.")
                .long("sufgroups-file")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("query")
                .help("Query sequences in FASTA or FASTQ format, possibly gzipped")
                .short('q')
                .long("query")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("output")
                .help("Output text file. Prints to stdout if not given. The output format is: for each query sequence there is a comma-separated list of pairs (l_i, a_i..b_i), where l_i is the length of the longest match up to k ending at position i, and a_i..b_i is the colexicographic range of the longest match.")
                .short('o')
                .long("output")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("load-cpp-format")
                .help("Load the index from the format used by the C++ API (only supports plain-matrix).")
                .long("load-cpp-format")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("no-convert")
                .help("Search the index as it is stored. By default an index of the bit matrix is converted to the interleaved matrix while it is loaded, which is faster to search.")
                .long("no-convert")
                .action(clap::ArgAction::SetTrue)
            )
        )
        .subcommand(clap::Command::new("merge")
            .about("Merge two SBWT indexes")
            .arg_required_else_help(true)
            .arg(clap::Arg::new("sbwt1")
                .help("The first SBWT index")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("sbwt2")
                .help("The second SBWT index")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("output")
                .help("Output filename for the merged SBWT")
                .short('o')
                .long("output")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("low-ram")
                .help("Enable optimizations to reduce peak RAM at the expense of slower running time.")
                .long("low-ram")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("keep-redundant-dummies")
                .help("Do not remove the dummy nodes that become redundant in the merge. The result has the same k-mers, but may have more dummy nodes.")
                .long("keep-redundant-dummies")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("load-cpp-format")
                .help("Load the index from the format used by the C++ API (only supports plain-matrix).")
                .long("load-cpp-format")
                .action(clap::ArgAction::SetTrue)
            )
        )
        .subcommand(clap::Command::new("intersect")
            .about("Intersect two SBWT indexes (keep only k-mers present in both)")
            .arg_required_else_help(true)
            .arg(clap::Arg::new("sbwt1")
                .help("The first SBWT index file")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("sbwt2")
                .help("The second SBWT index file")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("output")
                .help("Output filename for the intersection SBWT")
                .short('o')
                .long("output")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("low-ram")
                .help("Enable optimizations to reduce peak RAM at the expense of slower running time.")
                .long("low-ram")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("load-cpp-format")
                .help("Load the index from the format used by the C++ API (only supports plain-matrix).")
                .long("load-cpp-format")
                .action(clap::ArgAction::SetTrue)
            )
        )
        .subcommand(clap::Command::new("difference")
            .about("Compute the set difference of two SBWT indexes (keep only k-mers in index1 but not in index2)")
            .arg_required_else_help(true)
            .arg(clap::Arg::new("sbwt1")
                .help("SBWT index to subtract from")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("sbwt2")
                .help("SBWT index whose k-mers are removed")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("output")
                .help("Output filename for the difference SBWT")
                .short('o')
                .long("output")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("low-ram")
                .help("Enable optimizations to reduce peak RAM at the expense of slower running time.")
                .long("low-ram")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("load-cpp-format")
                .help("Load the index from the format used by the C++ API (only supports plain-matrix).")
                .long("load-cpp-format")
                .action(clap::ArgAction::SetTrue)
            )
        )
        .subcommand(clap::Command::new("jaccard")
            .arg_required_else_help(true)
            .about("Compute the Jaccard index of the k-mer sets in two given sbwt index files.")
            .arg(clap::Arg::new("sbwt1")
                .help("The first SBWT index file")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("sbwt2")
                .help("The second SBWT index file")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("low-ram")
                .help("Enable optimizations to reduce peak RAM at the expense of slower running time.")
                .long("low-ram")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("load-cpp-format")
                .help("Load the index from the format used by the C++ API (only supports plain-matrix).")
                .long("load-cpp-format")
                .action(clap::ArgAction::SetTrue)
            )
        )
        .subcommand(clap::Command::new("dump-kmers")
            .about("Prints all k-mer strings in colex order, one per line.")
            .arg_required_else_help(true)
            .arg(clap::Arg::new("index")
                .short('i')
                .long("index")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("output")
                .help("Output text file. Prints to stdout if not given.")
                .short('o')
                .long("output")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("include-dummy-kmers")
                .help("Include the dollar-padded dummy k-mers required for the SBWT")
                .short('d')
                .long("include-dummy-kmers")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("all-at-once")
                .help("Runs a fast algorithm that that reconstructs everything into memory at once taking n*(k+2) bytes of space")
                .short('a')
                .long("all-at-once")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("load-cpp-format")
                .help("Load the index from the format used by the C++ API (only supports plain-matrix).")
                .long("load-cpp-format")
                .action(clap::ArgAction::SetTrue)
            )
        )
        .subcommand(clap::Command::new("dump-unitigs")
            .about("Print all unitigs in arbitrary order in FASTA format")
            .arg_required_else_help(true)
            .arg(clap::Arg::new("index")
                .short('i')
                .long("index")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("output")
                .help("Output text file. Prints to stdout if not given.")
                .short('o')
                .long("output")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("load-cpp-format")
                .help("Load the index from the format used by the C++ API (only supports plain-matrix).")
                .long("load-cpp-format")
                .action(clap::ArgAction::SetTrue)
            )
        )
        .subcommand(clap::Command::new("remove-revcomp")
            .about("Build an index with one orientation of every k-mer pair from an existing index, without the original data: of every k-mer x whose reverse complement is in the index too, one of the two is kept (half the k-mers for an index built with --add-revcomp); k-mers whose reverse complement is not in the index are kept. The result is a one-orientation index, searched in both orientations. Works on the unitigs of the index, which are oriented so that neighbouring ones link up. Uses the suffix group marks (index.sufgroups) or the LCS array (index.lcs) next to the index if there is one. If nothing can be removed, the index is written marked as a one-orientation index (or, if it is marked already, nothing is written).")
            .arg_required_else_help(true)
            .arg(clap::Arg::new("index")
                .help("SBWT index file")
                .short('i')
                .long("index")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("output-prefix")
                .help("Prefix for the output filenames, to which _one_orientation is added (unless it ends with it already). Writes to file [prefix].sbwt, and also [prefix].lcs if --build-lcs is given and [prefix].sufgroups if --build-sufgroups is given.")
                .short('o')
                .long("output-prefix")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("type")
                .help("Subset sequence representation of the new index")
                .long("type")
                .default_value("interleaved_matrix")
                .value_parser(["bit_matrix", "correction_sets", "interleaved_matrix"])
            )
            .arg(clap::Arg::new("temp-dir")
                .help("Directory for temporary files: the unitigs, the kept sequences, and those of the construction.")
                .long("temp-dir")
                .default_value(".")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("mem-gb")
                .help("An approximate memory budget for the construction of the new index, in gigabytes.")
                .short('m')
                .long("mem-gb")
                .default_value("8")
                .value_parser(clap::value_parser!(usize))
            )
            .arg(clap::Arg::new("build-lcs")
                .help("Also build the LCS array of the new index")
                .short('l')
                .long("build-lcs")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("build-sufgroups")
                .help("Also build the (k-1)-suffix group marks of the new index")
                .long("build-sufgroups")
                .action(clap::ArgAction::SetTrue)
            )
        )
        .subcommand(clap::Command::new("check-rev-comp")
            .about("Find whether the reverse complements of the k-mers of an index are in it too: Closed (all are), Disjoint (none is: a one-orientation index) or Unknown. Prints the property found and the one recorded in the file; with --output, writes the index with the property found, in its own type (without --output, a bit matrix index is checked as the interleaved matrix, which is faster)")
            .arg_required_else_help(true)
            .arg(clap::Arg::new("index")
                .help("SBWT index file")
                .short('i')
                .long("index")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("output")
                .help("Write the index with the property found to this file (it may not be the input file)")
                .short('o')
                .long("output")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("no-sufgroups")
                .help("Check without the suffix group marks. By default, an index that has a k-mer with its reverse complement is checked with the marks from <index>.sufgroups, which are computed and saved there if that file does not exist")
                .long("no-sufgroups")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("threads")
                .help("Number of threads")
                .short('t')
                .long("threads")
                .default_value("4")
                .value_parser(clap::value_parser!(usize))
            )
        )
        .subcommand(clap::Command::new("transform-index")
            .about("Transform an SBWT index into a different subset sequence representation")
            .arg_required_else_help(true)
            .arg(clap::Arg::new("index")
                .help("SBWT index file")
                .short('i')
                .long("index")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("output")
                .help("Output filename for the transformed SBWT")
                .short('o')
                .long("output")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("type")
                .help("Target subset sequence representation of the transformed index")
                .long("type")
                .required(true)
                .value_parser(["bit_matrix", "correction_sets", "interleaved_matrix"])
            )
            .arg(clap::Arg::new("load-cpp-format")
                .help("Load the index from the format used by the C++ API (only supports plain-matrix).")
                .long("load-cpp-format")
                .action(clap::ArgAction::SetTrue)
            )
        )
        .subcommand(clap::Command::new("stats")
            .about("Print statistics about the index")
            .arg_required_else_help(true)
            .arg(clap::Arg::new("index")
                .short('i')
                .long("index")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("load-cpp-format")
                .help("Load the index from the format used by the C++ API (only supports plain-matrix).")
                .long("load-cpp-format")
                .action(clap::ArgAction::SetTrue)
            )
        )
        .subcommand(clap::Command::new("kmer-at-colex")
            .about("Print the k-mer with a given colexicographic rank")
            .arg_required_else_help(true)
            .arg(clap::Arg::new("index")
                .help("SBWT index file")
                .short('i')
                .long("index")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("rank")
                .help("Colexicographic rank of the k-mer to retrieve")
                .short('r')
                .long("rank")
                .required(true)
                .value_parser(clap::value_parser!(usize))
            )
            .arg(clap::Arg::new("load-cpp-format")
                .help("Load the index from the format used by the C++ API (only supports plain-matrix).")
                .long("load-cpp-format")
                .action(clap::ArgAction::SetTrue)
            )
        )
        .subcommand(clap::Command::new("check")
            .about("Verify index correctness")
            .arg_required_else_help(true)
            .arg(clap::Arg::new("index")
                .short('i')
                .long("index")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("load-cpp-format")
                .help("Load the index from the format used by the C++ API (only supports plain-matrix).")
                .long("load-cpp-format")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("invariant")
                .help("Verify the SBWT structural invariant (sum_c rank(c, n_sets) + 1 == n_sets). Exits with code 1 if the index is corrupt.")
                .long("invariant")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("original-sequences")
                .help("Searches all sequences in the given fasta/fastq file and check that the index contains exactly those k-mers. Remember to pass --add-revcomp if the index was built with that option.")
                .long("original-sequences")
                .short('s')
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("add-revcomp")
                .help("Add reverse complements of the input sequences to the check.")
                .long("add-revcomp")
                .requires("original-sequences")
                .action(clap::ArgAction::SetTrue)
            )
            .group(clap::ArgGroup::new("at-least-one-of-these").required(true).multiple(true)
                .args(["invariant", "original-sequences"]))

        )
        .subcommand(clap::Command::new("check-set-operation")
            .about("Verify that `result` is exactly `sbwt1 <op> sbwt2`, computed from seq1/seq2 \
                    (the original sequences sbwt1/sbwt2 were built from) rather than by \
                    enumerating result's own k-mers, which may be far too many to dump as text. \
                    If seq1/seq2 aren't given, the unitigs of sbwt1/sbwt2 are exported to \
                    --temp-dir and used in their place.")
            .arg_required_else_help(true)
            .arg(clap::Arg::new("op")
                .help("Which set operation was used to produce `result`.")
                .long("op")
                .required(true)
                .value_parser(["merge", "intersect", "difference"])
            )
            .arg(clap::Arg::new("seq1")
                .help("Fasta/fastq file that sbwt1 was built from. If not given, the unitigs \
                       of sbwt1 are exported to --temp-dir and used instead.")
                .long("seq1")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("seq2")
                .help("Fasta/fastq file that sbwt2 was built from. Only used by --op merge; \
                       if not given (and needed), the unitigs of sbwt2 are exported to \
                       --temp-dir and used instead.")
                .long("seq2")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("temp-dir")
                .help("Directory to write generated unitig fasta files to, when --seq1/--seq2 \
                       are not given. Created if it doesn't exist.")
                .long("temp-dir")
                .default_value(".")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("keep-unitigs")
                .help("Do not delete generated unitig fasta files (see --temp-dir) when done.")
                .long("keep-unitigs")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("sbwt1")
                .help("SBWT index built from seq1.")
                .long("sbwt1")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("sbwt2")
                .help("SBWT index built from seq2.")
                .long("sbwt2")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("result")
                .help("SBWT index produced by running --op on sbwt1 and sbwt2.")
                .long("result")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("load-cpp-format")
                .help("Load sbwt1/sbwt2/result from the format used by the C++ API (only supports plain-matrix).")
                .long("load-cpp-format")
                .action(clap::ArgAction::SetTrue)
            )
        )
        .subcommand(clap::Command::new("sort-kmers-to-disk")
            .about("Sort and deduplicate the reverse k-mers of the input sequences into a file on disk. Prints the path to the resulting k-mers file (and, if --add-all-dummy-paths is given, the first-mers file) to stdout. The files are not deleted, and can be later given to build-from-kmers-on-disk.")
            .arg_required_else_help(true)
            .hide(true) // This is an advance command only for those who know what they are doing
            .arg(clap::Arg::new("input")
                .help("Input fasta or fastq sequence file")
                .short('i')
                .long("input")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("input-list")
                .help("A file containing a list of filenames of sequence lines, one per line")
                .long("input-list")
                .conflicts_with("input")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("temp-dir")
                .help("Directory for the resulting k-mers files, and other temporary files created during construction.")
                .long("temp-dir")
                .default_value(".")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("k")
                .help("k-mer length")
                .short('k')
                .required(true)
                .value_parser(clap::value_parser!(usize))
            )
            .arg(clap::Arg::new("mem-gb")
                .help("An approximate memory budget for various buffers, in gigabytes. The total memory usage may be higher. The larger the budget, the more effective the deduplication is with --dedup-batches.")
                .short('m')
                .long("mem-gb")
                .required(false)
                .value_parser(clap::value_parser!(usize))
                .default_value("8")
            )
            .arg(clap::Arg::new("dedup-batches")
                .help("Slows down the construction, but reduces temporary disk space usage and memory if the data has many duplicate k-mers.")
                .long("dedup-batches")
                .short('d')
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("add-all-dummy-paths")
                .help("Include all dummy paths for every DNA run in the input, not only those strictly required by the SBWT structure.")
                .long("add-all-dummy-paths")
                .action(clap::ArgAction::SetTrue))
        )
        .subcommand(clap::Command::new("build-from-kmers-on-disk")
            .about("Build the SBWT and possibly the LCS array from a file of sorted, deduplicated reverse k-mers on disk, as produced by the on-disk construction algorithm.")
            .arg_required_else_help(true)
            .hide(true) // This is an advance command only for those who know what they are doing
            .arg(clap::Arg::new("kmers-file")
                .help("A file containing the sorted, deduplicated, bit-packed reverse k-mers.")
                .long("kmers-file")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("first-mers-file")
                .help("An optional file containing the bit-packed reversed first k-mers of each input sequence, used to determine which additional dummy paths are required.")
                .long("first-mers-file")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("output-prefix")
                .help("Prefix for the output filenames. Writes to file [prefix].sbwt, and also [prefix].lcs if --build-lcs is given.")
                .short('o')
                .long("output-prefix")
                .required(true)
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("temp-dir")
                .help("Directory for temporary files created during construction.")
                .long("temp-dir")
                .default_value(".")
                .value_parser(clap::value_parser!(std::path::PathBuf))
            )
            .arg(clap::Arg::new("build-lcs")
                .help("Also build the LCS array (costs about log(k) bits per SBWT node)")
                .short('l')
                .long("build-lcs")
                .action(clap::ArgAction::SetTrue)
            )
            .arg(clap::Arg::new("k")
                .help("k-mer length")
                .short('k')
                .required(true)
                .value_parser(clap::value_parser!(usize))
            )
        )
        ;

    let matches = cli.get_matches();

    // Initialize logging 
    let mut builder = env_logger::builder();
    if matches.get_flag("verbose") {
        builder.filter_level(log::LevelFilter::Debug);
    } else {
        builder.filter_level(log::LevelFilter::Info);
    };

    // Renaming DEBUG level to INFO. We're using the DEBUG level as
    // a more verbose INFO level. Unfortunately the log crate interface does not support
    // multiple kinds of INFO-level messages, so we have this workaround.
    builder.format(|buf, record| {
        
        let style = match record.level() {
            log::Level::Debug => buf.default_level_style(log::Level::Info), // Use INFO level styling for DEBUG messages
            _ => buf.default_level_style(record.level()),
        };

        let level_string = match record.level() {
            log::Level::Debug => style.value("INFO"),
            _ => style.value(record.level().as_str()),
        };

        let module = match record.module_path() {
            None => "unknown",
            Some(x) => x,
        };

        let time = chrono::Local::now().format("%Y-%m-%d %H:%M:%S%.3f");

        writeln!(buf, "[{}] [{}] [{}]: {}", level_string, time, module, record.args())
    });
    builder.init();

    log::info!("sbwt-rs-cli version {}, api version {}", env!("CARGO_PKG_VERSION"), sbwt::CARGO_API_VERSION);

    match matches.subcommand(){
        Some(("build", sub_matches)) => build_command(sub_matches),
        Some(("build-list-kmers-on-disk", sub_matches)) => build_list_kmers_on_disk_command(sub_matches),
        Some(("build-from-kmers-on-disk", sub_matches)) => build_from_kmers_on_disk_command(sub_matches),
        Some(("build-lcs", sub_matches)) => build_lcs_command(sub_matches),
        Some(("build-sufgroups", sub_matches)) => build_sufgroups_command(sub_matches),
        Some(("lookup", sub_matches)) => lookup_query_command(sub_matches),
        Some(("matching-statistics", sub_matches)) => matching_statistics_command(sub_matches),
        Some(("jaccard", sub_matches)) => jaccard_command(sub_matches),
        Some(("merge", sub_matches)) => merge_command(sub_matches),
        Some(("intersect", sub_matches)) => intersect_command(sub_matches),
        Some(("difference", sub_matches)) => difference_command(sub_matches),
        Some(("benchmark", sub_matches)) => benchmark_command(sub_matches),
        Some(("dump-kmers", sub_matches)) => dump_kmers_command(sub_matches),
        Some(("dump-unitigs", sub_matches)) => dump_unitigs_command(sub_matches),
        Some(("remove-revcomp", sub_matches)) => remove_revcomp_command(sub_matches),
        Some(("stats", sub_matches)) => stats_command(sub_matches),
        Some(("transform-index", sub_matches)) => transform_index_command(sub_matches),
        Some(("check-rev-comp", sub_matches)) => check_rev_comp_command(sub_matches),
        Some(("kmer-at-colex", sub_matches)) => kmer_at_rank_command(sub_matches),
        Some(("check", sub_matches)) => check_command(sub_matches),
        Some(("check-set-operation", sub_matches)) => check_set_operation_command(sub_matches),
        _ => unreachable!(),
    }
    
}
