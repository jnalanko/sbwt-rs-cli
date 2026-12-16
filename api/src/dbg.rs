//! de Bruijn graph operations using [SbwtIndex].

use crate::{atomic_bitmap::AtomicBitmap, kmer_lookup_index::{suffix_group, Sufgroups}, sbwt::SbwtIndex};
use crate::subsetseq::SubsetSeq;
use std::sync::Arc;
use std::sync::atomic::AtomicUsize;
use std::sync::atomic::Ordering::{Acquire, Release};
use std::{io::Write, sync::Mutex};
use rayon::prelude::*;
use bitvec::bitvec;

/// A struct supporting de Bruijn graph operations on the spectrum of k-mers
/// encoded in an [SbwtIndex]. The graph is **node-centric**, meaning that the nodes
/// are the distinct k-mers in the index (not including the [dummy k-mers](crate::sbwt::SbwtIndex#sbwt-graph)) and there is an 
/// edge from x to y iff x[1..k) = y[0..k-1).
/// Edge (x,y) is labeled with the last character of y. Reverse complements are not modeled.
/// The struct takes 2n bits of extra space on top of the SBWT, where n is the number of sets in the SBWT.
///
/// # Example
///
/// ```
/// use sbwt::*;
/// use sbwt::dbg::Dbg;
///
/// let seqs: Vec<&[u8]> = vec![b"AACTGACTGATCGTCTTGACTCGTTTATCTACGGT"];
/// let k = 6;
/// let (sbwt, lcs) = BitPackedKmerSortingMem::new_from_slices(&seqs, k)
///     .build_lcs(true) // Optional, but speeds up Dbg::new considerably
///     .build_select_support(true) // Required by Dbg::new
///     .run();
///
/// let n_threads = 4;
/// let dbg = Dbg::new(&sbwt, lcs.as_ref(), n_threads);
///
/// // Look up the node of a k-mer and read its label back
/// let node = dbg.get_node(b"AACTGA").unwrap();
/// assert_eq!(dbg.get_kmer(node), b"AACTGA".to_vec());
///
/// // Follow the outgoing edge labeled with 'C': AACTGA -> ACTGAC
/// let next = dbg.follow_outedge(node, b'C').unwrap();
/// assert_eq!(dbg.get_kmer(next), b"ACTGAC".to_vec());
///
/// // Enumerate the out-neighbors of a node, with the label of the edge leading to each
/// let mut neighbors = Vec::<(dbg::Node, u8)>::new();
/// dbg.push_out_neighbors(next, &mut neighbors);
/// assert_eq!(neighbors.len(), dbg.outdegree(next));
/// for (v, c) in neighbors.iter() {
///     println!("Edge labeled {} to k-mer {}", *c as char,
///         String::from_utf8_lossy(&dbg.get_kmer(*v)));
/// }
///
/// // The nodes are the distinct k-mers of the index; the dummy k-mers are not nodes
/// assert_eq!(dbg.node_iterator().count(), sbwt.n_kmers());
///
/// // Write the unitigs of the graph in FASTA format
/// let mut fasta_out = Vec::<u8>::new();
/// dbg.parallel_export_unitigs(&mut fasta_out, n_threads);
/// ```
#[derive(Clone, Eq, PartialEq, Debug)]
pub struct Dbg<'a, SS: SubsetSeq + Send + Sync> {
    sbwt: &'a SbwtIndex<SS>,
    k_minus_1_marks: Sufgroups, // Owned here; lent out with Dbg::sufgroups
    dummy_marks: bitvec::vec::BitVec,
}

/// A node in the de Bruijn graph.
#[derive(Copy, Clone, Eq, PartialEq, Debug, Hash)]
pub struct Node {
    pub id: usize,
}

/// An iterator over the nodes of the de Bruijn graph.
#[derive(Clone, Eq, PartialEq, Debug)]
pub struct NodeIterator<'a> {
    colex: usize,
    dummy_marks: &'a bitvec::vec::BitVec,
}

impl Iterator for NodeIterator<'_> {
    type Item = Node;
    fn next(&mut self) -> Option<Self::Item> {
        while self.colex < self.dummy_marks.len() && self.dummy_marks[self.colex] {
            self.colex += 1;
        }
        let node = Node{id: self.colex};
        self.colex += 1; // Starting point for next iteration

        if node.id < self.dummy_marks.len(){
            Some(node)
        } else {
            None
        }
    }
}

impl<'a, SS: SubsetSeq + Send + Sync> Dbg<'a, SS> {

    /// Returns an iterator over all nodes of the de Bruijn graph.
    pub fn node_iterator(&'a self) -> NodeIterator<'a> {
        NodeIterator{colex: 0, dummy_marks: &self.dummy_marks}
    }

    /// An internal function for marking the dummy nodes in the SBWT.
    fn mark_dummies(sbwt: &SbwtIndex<SS>) -> bitvec::vec::BitVec {
        sbwt.compute_dummy_node_marks()
    } 

    /// An internal function marking for each (k-1)-mer the smallest k-mer that has that (k-1)-mer as a suffix.
    fn mark_k_minus_1_mers(lcs: &crate::streaming_index::LcsArray, k: usize) -> bitvec::vec::BitVec {
        let mut k_minus_1_marks = bitvec![0; lcs.len()];
        for i in 0..lcs.len(){
            let len = lcs.access(i);
            if len < k - 1 {
                k_minus_1_marks.set(i,true);
            }
        }
        k_minus_1_marks
    }

    /// Returns next 1-bit to the right of i, or bv.len() if does not exist
    fn next_1_bit(bv: &bitvec::vec::BitVec, mut i: usize) -> usize {
        while i < bv.len() && !bv[i] {
            i += 1;
        }
        i
    }

    /// Initializes supports for de Bruijn graph operation based on the given [SbwtIndex].
    /// If the Lcs array of the SBWT is available, it can be given to significantly speed up construction.
    /// IMPORTANT: [select support][SbwtIndex::build_select()] must be built before calling this function. 
    pub fn new(sbwt: &'a SbwtIndex<SS>, lcs: Option<&crate::streaming_index::LcsArray>, n_threads: usize) -> Self
    where SS: Sync {
        Self::new_with_all_options(sbwt, lcs, false, n_threads)
    }

    /// Like [Dbg::new], with less memory if no LCS array is given: the column inversion that then
    /// marks the (k-1)-suffix groups stores its labels in 3 bits per node instead of a byte (6
    /// instead of 16 bits per node at its peak), and takes about twice as long. With an LCS array,
    /// the same as [Dbg::new].
    pub fn new_low_memory(sbwt: &'a SbwtIndex<SS>, lcs: Option<&crate::streaming_index::LcsArray>, n_threads: usize) -> Self
    where SS: Sync {
        Self::new_with_all_options(sbwt, lcs, true, n_threads)
    }

    // A private function that the public interface calls
    fn new_with_all_options(sbwt: &'a SbwtIndex<SS>, lcs: Option<&crate::streaming_index::LcsArray>, compact_labels: bool, n_threads: usize) -> Self
    where SS: Sync {
        assert!(sbwt.sbwt.has_select_support());
        let k_minus_1_marks = match lcs {
            Some(lcs) => {
                log::info!("Building (k-1)-mer marks from LCS array");
                Self::mark_k_minus_1_mers(lcs, sbwt.k())
            }
            None if compact_labels => {
                log::info!("No LCS-array given. Building (k-1)-mer marks with column inversion, with 3-bit labels.");
                sbwt.mark_k_minus_1_mers_low_memory(n_threads)
            }
            None => {
                log::info!("No LCS-array given. Building (k-1)-mer marks with column inversion.");
                sbwt.mark_k_minus_1_mers(n_threads)
            }
        };

        Self::new_with_k_minus_1_marks(sbwt, k_minus_1_marks)
    }

    /// Like [Dbg::new], with the (k-1)-suffix groups of `sbwt` given: one bit per node, set for the
    /// first node of each group, e.g. from [result_k_minus_1_marks](crate::set_operations::interleaving::result_k_minus_1_marks)
    /// for the result of a set operation.
    /// IMPORTANT: [select support][SbwtIndex::build_select()] must be built before calling this function.
    pub fn new_with_k_minus_1_marks(sbwt: &'a SbwtIndex<SS>, k_minus_1_marks: bitvec::vec::BitVec) -> Self
    where SS: Sync {
        assert!(sbwt.sbwt.has_select_support());
        assert_eq!(k_minus_1_marks.len(), sbwt.n_sets());
        log::info!("Marking dummy nodes");
        let dummy_marks = Self::mark_dummies(sbwt);
        Self{sbwt, k_minus_1_marks: Sufgroups::new(k_minus_1_marks), dummy_marks}
    }

    /// Push the k-mer string of the node to the given buffer.
    pub fn push_node_kmer(&self, node: Node, buf: &mut Vec<u8>) {
        assert!(!self.dummy_marks[node.id]);
        self.sbwt.push_kmer_to_vec(node.id, buf);
    }

    /// Get the k-mer string label of a node. To avoid memory allocation, check
    /// [Dbg::push_node_kmer].
    pub fn get_kmer(&self, node: Node) -> Vec<u8> {
        assert!(!self.dummy_marks[node.id]);
        let mut buf = Vec::<u8>::with_capacity(self.sbwt.k());
        self.push_node_kmer(node, &mut buf);
        buf
    }

    /// Get a handle to the node corresponding to the given k-mer, if exists in the graph.
    pub fn get_node(&self, kmer: &[u8]) -> Option<Node> {
        assert!(kmer.len() == self.sbwt.k());
        self.sbwt.search(kmer).map(|range| Node{id: range.start})
    }

    /// Returns the number of outgoing edges from the given node.
    pub fn outdegree(&self, node: Node) -> usize {
        assert!(!self.dummy_marks[node.id]);
        group_outdegree(self.sbwt, self.get_suffix_group_start(node.id))
    }

    /// Returns the number of incoming edges to the given node.
    pub fn indegree(&self, node: Node) -> usize {
        assert!(!self.dummy_marks[node.id]);
        match self.follow_inedge(node, 0) {
            Some(v) => {
                let s = v.id; // This is the smallest non-dummy in-neighbor
                let e = Self::next_1_bit(self.k_minus_1_marks.marks(), s + 1);
                e - s
            },
            None => 0,
        }
    }
    
    // Returns the colex rank of the smallest k-mer (possibly dummy)
    // that has the same suffix of length (k-1) as the given colex position (possibly dummy)
    fn get_suffix_group_start(&self, mut colex: usize) -> usize {
        while !self.k_minus_1_marks.marks()[colex] { // index 0 is always marked so we're good
            colex -= 1;
        }
        colex
    }

    /// For each outgoing edge from the given node, pushes to the output vector a pair
    /// (v, c), where v is the target node and c is the edge label.
    pub fn push_out_neighbors(&self, node: Node, output: &mut Vec<(Node, u8)>){
        assert!(!self.dummy_marks[node.id]);
        push_group_out_neighbors(self.sbwt, self.get_suffix_group_start(node.id), output);
    }

    /// For each incoming edge to the given node, pushes to the output vector a pair
    /// (v, c), where v is the source node and c is the edge label. The edge label
    /// will be the same for all in-neighbors because it has to be equal to the
    /// last character of the destination k-mer.
    pub fn push_in_neighbors(&self, node: Node, output: &mut Vec<(Node, u8)>){
        assert!(!self.dummy_marks[node.id]);
        let inlabel = self.get_last_character(node);
        if let Some(v) = self.sbwt.inverse_lf_step(node.id) { // Predecessor
            let vrep = self.get_suffix_group_start(v);
            let end = Self::next_1_bit(self.k_minus_1_marks.marks(), vrep+1);
            (vrep..end).filter(|&i| !self.dummy_marks[i]).for_each(|i|{
                output.push((Node{id: i}, inlabel));
            });
        }
    }

    /// Gets the last character of the k-mer string of the given node.
    pub fn get_last_character(&self, node: Node) -> u8 {
        assert!(!self.dummy_marks[node.id]);
        self.sbwt.inlabel(node.id).unwrap() // Can unwrap because this is not a dummy node
    }

    /// Returns whether the given node has an outgoing edge labeled with `edge_label`.
    pub fn has_outlabel(&self, node: Node, edge_label: u8) -> bool {
        assert!(!self.dummy_marks[node.id]);
        group_has_outlabel(self.sbwt, self.get_suffix_group_start(node.id), edge_label)
    }

    /// Pushes the labels of all outgoing edges from the given node to the output vector.
    pub fn push_outlabels(&self, node: Node, output: &mut Vec<u8>) {
        assert!(!self.dummy_marks[node.id]);
        push_group_outlabels(self.sbwt, self.get_suffix_group_start(node.id), output);
    }

    /// Follows the outgoing edge labeled with edge_label from the given node.
    /// Returns None if the edge does not exist.
    pub fn follow_outedge(&self, node: Node, edge_label: u8) -> Option<Node>{
        assert!(!self.dummy_marks[node.id]);
        follow_group_outedge(self.sbwt, self.get_suffix_group_start(node.id), edge_label)
    }

    /// Follows backward the incoming edge that comes from the i-th smallest k-mer
    /// (i ∈ [0, indegree(node)) in colexicographic order that has an outgoing edge to `node`. 
    /// Returns None if i ≥ indegree(node). 
    pub fn follow_inedge(&self, node: Node, i: usize) -> Option<Node>{
        assert!(!self.dummy_marks[node.id]);
        let v = self.sbwt.inverse_lf_step(node.id)?;

        // Inverse lf step always takes us to a suffix group start
        let vrep = v;

        let end = Self::next_1_bit(self.k_minus_1_marks.marks(), vrep+1);
        let mut non_dummies = 0_usize;

        // Return the position of the 0-bit with rank in_edge_number in the range
        for j in vrep..end {
            if !self.dummy_marks[j] {
                if non_dummies == i {
                    return Some(Node{id: j});
                }
                non_dummies += 1; 
            }
        }

        None
    }

    /// Iterates unitigs in parallel. Calls the given callback for each unitig in arbitrary order.
    /// The starting points of cyclic unitigs may vary nondeterministically between calls because
    /// of parallelism. If you need separate callbacks for each thread with modifiable state (e.g. buffers),
    /// use [Dbg::iter_unitigs_with_callbacks] instead.
    pub fn iter_unitigs_with_callback<F: Fn(&[Node]) + Send + Sync>(&self, callback: F, n_threads: usize){
        let wrapped_callback = |nodes: Option<&[Node]>| if let Some(nodes) = nodes { callback(nodes) };
        let callbacks = vec![wrapped_callback; n_threads];
        self.iter_unitigs_with_callbacks(callbacks);
    }

    /// Iterates unitigs in parallel. There will be one thread per callback that is passed in.
    /// The callback is called with Some(&[Node]) when there is a unitig, and with None at the
    /// end to signal the callback that there will be no more unitigs (so it can e.g. flush its buffers).
    /// The starting points of cyclic unitigs may vary nondeterministically between calls because
    /// of parallelism.
    pub fn iter_unitigs_with_callbacks<F: FnMut(Option<&[Node]>) + Send + Sync>(&self, callbacks: Vec<F>){

        let n_threads = callbacks.len();
        assert!(n_threads > 0);
        let thread_pool = rayon::ThreadPoolBuilder::new().num_threads(n_threads).build().unwrap();

        thread_pool.install(|| {
            rayon::scope(|s| {
                s.spawn(|_| {
                    let start_time = std::time::Instant::now();

                    let n_unitigs = AtomicUsize::new(0);
                    let visited = AtomicBitmap::new(self.sbwt.n_sets());
                    let n = self.sbwt.n_sets();

                    log::info!("Iterating acyclic unitigs");
                    // Thread t works on all colex ranks that are t mod n_threads
                    let work_stripes = callbacks.into_iter().enumerate().map(|(t, cb)| (cb, (t..n).step_by(n_threads)));
                    let mut callbacks: Vec<F> = work_stripes.par_bridge().map(|(mut callback, stripe)| {
                        for colex in stripe {
                            if !self.dummy_marks[colex] && self.is_first_kmer_of_unitig(Node{id: colex}) {
                                let nodes = self.walk_unitig_from(Node{id: colex});
                                callback(Some(&nodes));

                                // Mark the nodes as visited
                                for u in nodes {
                                    assert!(!visited.get(u.id));
                                    visited.set(u.id, true);
                                }

                                n_unitigs.fetch_add(1, Release);
                            }
                        }
                        callback // Return back the ownership of the callback for the next phase
                    }).collect();

                    log::info!("Iterating cyclic unitigs");

                    let mut visited = visited.into_bitvec(); // Non-atomic

                    // Only disjoint cyclic unitigs remain. There are probably very few of these,
                    // so single-threaded iteration is ok.
                    let mut colex = 0_usize;
                    let mut n_cyclic = 0_usize;
                    while colex < self.sbwt.n_sets() {
                        match visited[colex..].first_zero() {
                            Some(off) => colex += off,
                            None => break,
                        }
                        if !self.dummy_marks[colex] {
                            let nodes = self.walk_unitig_from(Node{id: colex});
                            callbacks[n_cyclic % n_threads](Some(&nodes));
                            for u in nodes {
                                assert!(!visited[u.id]);
                                visited.set(u.id, true);
                            }
                            n_unitigs.fetch_add(1, Release);
                            n_cyclic += 1;
                        }
                        colex += 1;
                    }

                    for mut cb in callbacks { // Signal that there are no more unitigs coming
                        cb(None);
                    }

                    let end_time = std::time::Instant::now();
                    log::info!("Iterated all {} unitigs in {} seconds", n_unitigs.load(Acquire), (end_time - start_time).as_secs_f64());
                });
            });
        });
    }

    /// Writes the unitigs of the graph to the given writer in FASTA format.
    pub fn parallel_export_unitigs<W: Write + Send + Sync>(&self, fasta_out: W, n_threads: usize){
        let n_unitigs_written = 0_usize;
        let shared_data = Arc::new(Mutex::new((fasta_out, n_unitigs_written)));
        const BUFFER_FLUSH_THRSHOLD: usize = 10_000;

        let flush = |buf: &mut Vec<u8>| {
            // Buf is an ASCII string with one sequence per line.
            // Writes as FASTA, adding sequence headers 0,1,2,3....
            let (fasta_out, n_unitigs_written) = &mut *shared_data.lock().unwrap();
            for line in buf.split(|&b| b == b'\n') {
                if line.len() > 0 { // The split will always produce an empty line at the end
                    write!(fasta_out, ">{}\n", n_unitigs_written).unwrap();
                    fasta_out.write_all(line).unwrap();
                    fasta_out.write_all(b"\n").unwrap();
                    *n_unitigs_written += 1;
                }
            }
            buf.clear();
        };

        let callback_factory = || {
            // Create a callback with its own buffers captured from here
            let mut output_buf = Vec::<u8>::new();
            let mut unitig_string_buf = Vec::<u8>::new();
            move |nodes: Option<&[Node]>| {
                if let Some(nodes) = nodes {
                    // Get the unitig string
                    unitig_string_buf.clear();
                    self.push_unitig_string(nodes, &mut unitig_string_buf);

                    // Push a line to the local buffer
                    output_buf.extend(&unitig_string_buf);
                    output_buf.push(b'\n');

                    if output_buf.len() > BUFFER_FLUSH_THRSHOLD {
                        flush(&mut output_buf);
                    }
                } else { // End of iteration signal
                    flush(&mut output_buf);
                }
            }
        };

        let callbacks = (0..n_threads).map(|_| {
            callback_factory()
        }).collect();

        self.iter_unitigs_with_callbacks(callbacks);
    }

    pub fn is_first_kmer_of_unitig(&self, v: Node) -> bool {
        let predecessor = self.sbwt.inverse_lf_step(v.id).unwrap();
        // ^ Unwrap is okay because v is a Node, so it's not the root of the SBWT tree.

        let mut s = self.get_suffix_group_start(predecessor);
        let e = Self::next_1_bit(self.k_minus_1_marks.marks(), s+1);
        if self.dummy_marks[s] { 
            s += 1 
        } // Skip over dummy (if there is a dummy predecessor, there can be only one).

        let indegree = e-s;
        if indegree != 1 {
            true
        } else {
            self.outdegree(Node{id: s}) > 1
        }
    }

    /// Computes the unitig string for a unitig represented as a sequence of Nodes.
    /// You can get this sequence of nodes by calling [Dbg::walk_unitig_from] with
    /// a node for which [Dbg::is_first_kmer_of_unitig] is true. If the node sequence
    /// is not a unitig, then the computed string will be the first k-mer, plus the
    /// last character of every following k-mer.
    pub fn push_unitig_string(&self, unitig_nodes: &[Node] , out: &mut Vec<u8>) {
        if unitig_nodes.is_empty() { return }

        self.push_node_kmer(*unitig_nodes.first().unwrap(), out); 
        // ^ Unwrap is okay because we checked for empty unitig at the start

        for v in &unitig_nodes[1..] {
            let c = self.sbwt.inlabel(v.id).unwrap();
            out.push(c);
        }
    }

    /// Returns the nodes of the unitig that starts at `v`, in order. The walk continues as long as
    /// the current node has exactly one outgoing edge and the next node has exactly one incoming
    /// edge, and stops if it gets back to `v` (a cyclic unitig). If you also want the string label
    /// of the unitig, call [Dbg::push_unitig_string] with the returned nodes.
    ///
    /// `_out_labels_buf` is not used: the labels follow from the returned nodes.
    ///
    /// Panics if `v` is a dummy node.
    pub fn walk_unitig_from(&self, v: Node) -> Vec<Node> {
        // Each step looks at the (k-1)-suffix group of the current node v only once:
        // - the outgoing edges of v are those of the group start (the group's set in the SBWT),
        // - the next node u is lf_step(group start, c), and
        // - the incoming edges of u come exactly from the nodes of this group, so the in-degree of
        //   u is the size of the group minus the dummy node at its start, if any (a dummy node is
        //   always the first node of its group, and a group has at most one).
        // This avoids the select that indegree(u) would need to find this group again.
        assert!(!self.dummy_marks[v.id]);
        let sigma = self.sbwt.alphabet().len();
        let v0 = v;
        let mut v = v;
        // The first push allocates room for 4 nodes, where vec![v] would allocate room for 1 and
        // reallocate at the second push
        let mut nodes = Vec::<Node>::new();
        nodes.push(v);
        loop {
            let group_start = self.get_suffix_group_start(v.id);
            let mut out_char = 0;
            let mut outdegree = 0;
            for c in 0..sigma {
                if self.sbwt.sbwt.set_contains(group_start, c as u8) {
                    out_char = c;
                    outdegree += 1;
                }
            }
            if outdegree != 1 {
                break;
            }
            let group_end = Self::next_1_bit(self.k_minus_1_marks.marks(), group_start + 1);
            let u_indegree = group_end - group_start - self.dummy_marks[group_start] as usize;
            let u = Node{id: self.sbwt.lf_step(group_start, out_char)};
            if u != v0 && u_indegree == 1 {
                nodes.push(u);
                v = u;
            } else {
                break;
            }
        }
        nodes
    }

    pub fn is_dummy_colex_position(&self, pos: usize) -> bool {
        self.dummy_marks[pos]
    }

    /// One bit per node, set for the first node of each (k-1)-suffix group: the groups that
    /// [filter](crate::filter) takes as `group_starts`.
    pub fn k_minus_1_marks(&self) -> &bitvec::vec::BitVec {
        self.k_minus_1_marks.marks()
    }

    /// The same bits as [Dbg::k_minus_1_marks], as the suffix-group bit vector that
    /// [KmerLookupIndex](crate::KmerLookupIndex) and the other searches take: borrowed from the
    /// graph, so that a lookup index and the graph can exist at the same time without a copy.
    pub fn sufgroups(&self) -> &Sufgroups {
        &self.k_minus_1_marks
    }

    /// One bit per node, set for the dummy nodes.
    pub fn dummy_marks(&self) -> &bitvec::vec::BitVec {
        &self.dummy_marks
    }

    /// The forward operations of the graph, as a [ForwardDbg] that borrows the SBWT and the
    /// (k-1)-suffix group marks of this graph.
    pub fn as_forward_dbg(&self) -> ForwardDbg<'_, SS> {
        ForwardDbg::from_k_minus_1_marks(self.sbwt, self.k_minus_1_marks.marks())
    }

    /// The SBWT of the graph.
    pub fn sbwt(&self) -> &'a SbwtIndex<SS> {
        self.sbwt
    }

    /// Takes the graph apart into its [(k-1)-suffix group marks](Dbg::k_minus_1_marks) and
    /// [dummy marks](Dbg::dummy_marks), releasing the borrow of the SBWT. [Dbg::from_marks] puts
    /// it back together.
    pub fn into_marks(self) -> (bitvec::vec::BitVec, bitvec::vec::BitVec) {
        (self.k_minus_1_marks.into_marks(), self.dummy_marks)
    }

    /// Like [Dbg::new_with_k_minus_1_marks], with the dummy marks given too: both as
    /// [Dbg::k_minus_1_marks] and [Dbg::dummy_marks] return them for `sbwt`, e.g. stored from an
    /// earlier DBG of the same SBWT. Nothing is computed, so nothing checks that they are right.
    pub fn from_marks(sbwt: &'a SbwtIndex<SS>, k_minus_1_marks: bitvec::vec::BitVec, dummy_marks: bitvec::vec::BitVec) -> Self {
        assert_eq!(k_minus_1_marks.len(), sbwt.n_sets());
        assert_eq!(dummy_marks.len(), sbwt.n_sets());
        Self{sbwt, k_minus_1_marks: Sufgroups::new(k_minus_1_marks), dummy_marks}
    }

}

// The forward operations of a node, given the first node `group_start` of its (k-1)-suffix
// group: the out-edges of all nodes of a group are stored at its first node. Shared by [Dbg] and
// [ForwardDbg], which find the group start differently.

fn group_outdegree<SS: SubsetSeq>(sbwt: &SbwtIndex<SS>, group_start: usize) -> usize {
    sbwt.sbwt.subset_size(group_start)
}

fn push_group_out_neighbors<SS: SubsetSeq>(sbwt: &SbwtIndex<SS>, group_start: usize, output: &mut Vec<(Node, u8)>) {
    for (i, &c) in sbwt.alphabet().iter().enumerate() {
        if sbwt.sbwt.set_contains(group_start, i as u8) {
            output.push((Node{id: sbwt.lf_step(group_start, i)}, c));
        }
    }
}

fn group_has_outlabel<SS: SubsetSeq>(sbwt: &SbwtIndex<SS>, group_start: usize, edge_label: u8) -> bool {
    sbwt.sbwt.set_contains(group_start, sbwt.char_idx(edge_label) as u8)
}

fn push_group_outlabels<SS: SubsetSeq>(sbwt: &SbwtIndex<SS>, group_start: usize, output: &mut Vec<u8>) {
    let first = output.len(); // Map only the labels pushed here from 0123 to ACGT
    sbwt.sbwt.append_set_to_buf(group_start, output);
    for c in output[first..].iter_mut() {
        *c = sbwt.alphabet()[*c as usize];
    }
}

fn follow_group_outedge<SS: SubsetSeq>(sbwt: &SbwtIndex<SS>, group_start: usize, edge_label: u8) -> Option<Node> {
    let char_idx = sbwt.char_idx(edge_label);
    sbwt.sbwt.set_contains(group_start, char_idx as u8).then(|| Node{id: sbwt.lf_step(group_start, char_idx)})
}

/// The forward operations of the de Bruijn graph of an [SbwtIndex]: looking up the node of a
/// k-mer and following outgoing edges. Unlike [Dbg], it needs no dummy node marks and no
/// [select support](SbwtIndex::build_select), only the (k-1)-suffix group marks
/// ([Sufgroups], or [Dbg::k_minus_1_marks] through [Dbg::as_forward_dbg]), which it borrows. Node ids
/// are the same as in [Dbg].
///
/// Without dummy marks it can not tell dummy nodes from k-mers, so it has no backward operations,
/// in-degrees, node iteration or unitigs, and does not check its arguments: the nodes given to it
/// must be k-mers of the index, such as those from [ForwardDbg::get_node] and from following edges
/// out of them (an out-neighbor of a k-mer is always a k-mer). On a dummy node, the results are
/// unspecified.
///
/// # Example
///
/// ```
/// use sbwt::*;
/// use sbwt::dbg::ForwardDbg;
///
/// let seqs: Vec<&[u8]> = vec![b"AACTGACTGATCGTCTTGACTCGTTTATCTACGGT"];
/// let (sbwt, _, sufgroups) = BitPackedKmerSortingMem::new_from_slices(&seqs, 6).run_with_sufgroups();
/// let dbg = ForwardDbg::new(&sbwt, &sufgroups);
///
/// // Follow the outgoing edge labeled with 'C': AACTGA -> ACTGAC
/// let node = dbg.get_node(b"AACTGA").unwrap();
/// let next = dbg.follow_outedge(node, b'C').unwrap();
/// assert_eq!(dbg.get_node(b"ACTGAC"), Some(next));
/// assert_eq!(dbg.follow_outedge(node, b'G'), None);
///
/// let mut neighbors = Vec::<(dbg::Node, u8)>::new();
/// dbg.push_out_neighbors(next, &mut neighbors);
/// assert_eq!(neighbors.len(), dbg.outdegree(next));
/// ```
pub struct ForwardDbg<'a, SS: SubsetSeq> {
    sbwt: &'a SbwtIndex<SS>,
    k_minus_1_marks: &'a bitvec::vec::BitVec,
}

// Not derived: a derive would require SS: Clone/Copy, but only references are copied
impl<SS: SubsetSeq> Clone for ForwardDbg<'_, SS> {
    fn clone(&self) -> Self { *self }
}
impl<SS: SubsetSeq> Copy for ForwardDbg<'_, SS> {}

impl<'a, SS: SubsetSeq> ForwardDbg<'a, SS> {

    /// The forward de Bruijn graph of `sbwt`, whose (k-1)-suffix group marks are `sufgroups`.
    pub fn new(sbwt: &'a SbwtIndex<SS>, sufgroups: &'a Sufgroups) -> Self {
        Self::from_k_minus_1_marks(sbwt, sufgroups.marks())
    }

    /// Like [ForwardDbg::new], with the (k-1)-suffix group marks given as a bit vector: one bit
    /// per node, set for the first node of each group (as in [Dbg::k_minus_1_marks]).
    pub fn from_k_minus_1_marks(sbwt: &'a SbwtIndex<SS>, k_minus_1_marks: &'a bitvec::vec::BitVec) -> Self {
        assert_eq!(k_minus_1_marks.len(), sbwt.n_sets(), "the suffix group marks are not those of the SBWT");
        assert!(k_minus_1_marks.first().is_some_and(|b| *b), "node 0 must start a suffix group");
        Self{sbwt, k_minus_1_marks}
    }

    /// The SBWT of the graph.
    pub fn sbwt(&self) -> &'a SbwtIndex<SS> {
        self.sbwt
    }

    /// The (k-1)-suffix group marks of the SBWT: one bit per node, set for the first node of
    /// each group.
    pub fn k_minus_1_marks(&self) -> &'a bitvec::vec::BitVec {
        self.k_minus_1_marks
    }

    // The first node of the (k-1)-suffix group of `colex`, where the out-edges of the group are
    #[inline]
    fn group_start(&self, colex: usize) -> usize {
        suffix_group(self.k_minus_1_marks, colex).start
    }

    /// The node of `kmer`, if it is in the graph. `kmer` must have length k.
    pub fn get_node(&self, kmer: &[u8]) -> Option<Node> {
        assert!(kmer.len() == self.sbwt.k());
        self.sbwt.search(kmer).map(|range| Node{id: range.start})
    }

    /// Returns the number of outgoing edges from the given node.
    pub fn outdegree(&self, node: Node) -> usize {
        group_outdegree(self.sbwt, self.group_start(node.id))
    }

    /// For each outgoing edge from the given node, pushes to the output vector a pair
    /// (v, c), where v is the target node and c is the edge label.
    pub fn push_out_neighbors(&self, node: Node, output: &mut Vec<(Node, u8)>) {
        push_group_out_neighbors(self.sbwt, self.group_start(node.id), output);
    }

    /// Returns whether the given node has an outgoing edge labeled with `edge_label`.
    pub fn has_outlabel(&self, node: Node, edge_label: u8) -> bool {
        group_has_outlabel(self.sbwt, self.group_start(node.id), edge_label)
    }

    /// Pushes the labels of all outgoing edges from the given node to the output vector.
    pub fn push_outlabels(&self, node: Node, output: &mut Vec<u8>) {
        push_group_outlabels(self.sbwt, self.group_start(node.id), output);
    }

    /// Follows the outgoing edge labeled with `edge_label` from the given node.
    /// Returns None if the edge does not exist.
    pub fn follow_outedge(&self, node: Node, edge_label: u8) -> Option<Node> {
        follow_group_outedge(self.sbwt, self.group_start(node.id), edge_label)
    }

    /// Walks forward from the node `colex` until a node where `stop` is true, and returns that
    /// node and the number of edges walked (0 if `stop` is true at `colex`). At each node, follows
    /// the outgoing edge with the smallest label, so the walk is meant for paths where every node
    /// with more than one outgoing edge, or none, is a stop: such as a walk to the next sampled
    /// k-mer, when the branching k-mers and the sinks are sampled.
    ///
    /// Panics if the walk reaches a node with no outgoing edges where `stop` is false.
    pub fn walk_until(&self, mut colex: usize, mut stop: impl FnMut(usize) -> bool) -> (usize, usize) {
        let mut n_steps = 0;
        while !stop(colex) {
            let group_start = self.group_start(colex);
            let char_idx = (0..self.sbwt.alphabet().len())
                .find(|&c| self.sbwt.sbwt.set_contains(group_start, c as u8))
                .unwrap_or_else(|| panic!("walk_until reached node {} with no outgoing edges, where the walk does not stop", colex));
            colex = self.sbwt.lf_step(group_start, char_idx);
            n_steps += 1;
        }
        (colex, n_steps)
    }
}


#[cfg(test)]
mod tests {
    use std::io::BufRead;
    use std::sync::Arc;

    use crate::{BitPackedKmerSortingMem, LcsArray, MergeInterleaving, SbwtIndex, SubsetSeq, merge_without_cleanup, util};
    use bitvec::prelude::*;
    use rand_chacha::rand_core::RngCore;
    use super::*;

    /// A walk_unitig_from built from the public node operations, as a reference for the tests of
    /// walk_unitig_from.
    fn walk_unitig_from_reference<SS: SubsetSeq + Send + Sync>(dbg: &Dbg<SS>, mut v: Node) -> Vec<Node> {
        let v0 = v;
        let mut nodes = vec![v];
        let mut out_labels_buf = Vec::<u8>::new();
        while dbg.outdegree(v) == 1 {
            out_labels_buf.clear();
            dbg.push_outlabels(v, &mut out_labels_buf);
            let c = out_labels_buf[0];
            v = dbg.follow_outedge(v, c).unwrap();
            if v != v0 && dbg.indegree(v) == 1 {
                nodes.push(v);
            } else { break; }
        }
        nodes
    }

    /// Checks walk_unitig_from against the reference from every node of the graph (not only from
    /// unitig starts, so that walks into branches and around cycles are covered too).
    fn check_walk_unitig_from<SS: SubsetSeq + Send + Sync>(sbwt: &SbwtIndex<SS>, case: &str) {
        let lcs = LcsArray::from_sbwt(sbwt, 2, false);
        let dbg = Dbg::new(sbwt, Some(&lcs), 2);
        for v in dbg.node_iterator() {
            assert_eq!(dbg.walk_unitig_from(v), walk_unitig_from_reference(&dbg, v), "{case}: node {}", v.id);
        }
    }

    #[test]
    fn walk_unitig_from_matches_reference() {
        for k in [3, 5, 12, 31] {
            let long = util::gen_random_dna_string(1000, k as u64);
            let short: Vec<Vec<u8>> = (0..60).map(|i| util::gen_random_dna_string(k + 5, 2000 + i)).collect();
            let cycle: Vec<u8> = b"ACGTTGCATGCAAGCTTGCA".iter().cycle().take(200).copied().collect(); // A cyclic unitig
            let mut kmer_set: Vec<Vec<u8>> = long.windows(k).step_by(2).map(|w| w.to_vec()).collect();
            kmer_set.sort();
            kmer_set.dedup();
            let cases: Vec<(&str, Vec<&[u8]>)> = vec![
                ("long", vec![long.as_slice()]),
                ("short", short.iter().map(|s| s.as_slice()).collect()),
                ("cycle", vec![cycle.as_slice()]),
                ("long + cycle", vec![long.as_slice(), cycle.as_slice()]),
            ];
            for (name, seqs) in cases {
                let (mut sbwt, _) = BitPackedKmerSortingMem::new_from_slices(&seqs, k).run();
                sbwt.build_select();
                check_walk_unitig_from(&sbwt, &format!("{name}, k={k}"));
            }
            let (mut sbwt, _) = BitPackedKmerSortingMem::new_from_vecs(&kmer_set, k).run();
            sbwt.build_select();
            check_walk_unitig_from(&sbwt, &format!("k-mer set, k={k}"));

            // A merged index that keeps its redundant dummy nodes: groups with a dummy and real k-mers
            let (a, _) = BitPackedKmerSortingMem::new_from_slices(&[&long[..600]], k).run();
            let (b, _) = BitPackedKmerSortingMem::new_from_slices(&short.iter().map(|s| s.as_slice()).chain([&long[400..]]).collect::<Vec<_>>(), k).run();
            let il = MergeInterleaving::new(&a, &b, false, 2);
            let mut merged = merge_without_cleanup(Arc::new(a), Arc::new(b), Arc::new(il), 0, 2);
            merged.build_select();
            check_walk_unitig_from(&merged, &format!("merge with redundant dummies, k={k}"));
        }
    }

    // A KmerLookupIndex borrows the suffix-group bit vector of the graph (the same bits, not a
    // copy) while the graph is in use, and finds what SbwtIndex::search finds.
    #[test]
    fn lookup_index_borrows_the_sufgroups() {
        let k = 15;
        let seqs: Vec<Vec<u8>> = (0..4_u64).map(|i| util::gen_random_dna_string(300, 40 + i)).collect();
        let (mut sbwt, _) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).add_rev_comp(true).run();
        sbwt.build_select();
        let dbg = Dbg::new(&sbwt, None, 2);
        let lookup = crate::KmerLookupIndex::new(dbg.sbwt(), dbg.sufgroups(), false);
        assert!(std::ptr::eq(lookup.sufgroups.marks(), dbg.k_minus_1_marks()));
        let mut queries: Vec<Vec<u8>> = seqs.iter().map(|s| s[10..200].to_vec()).collect();
        queries.push(util::gen_random_dna_string(100, 9));
        let slices: Vec<&[u8]> = queries.iter().map(|q| q.as_slice()).collect();
        let result = lookup.streaming_search(&slices);
        for (query, ranks) in slices.iter().zip(result.iter()) {
            let expected: Vec<Option<(usize, crate::Orientation)>> = query.windows(k).map(|kmer| sbwt.search(kmer).map(|interval| (interval.start, crate::Orientation::Forward))).collect();
            assert_eq!(*ranks, expected);
        }
        // The graph is still usable next to the lookup index
        let mut fasta = Vec::new();
        dbg.parallel_export_unitigs(&mut fasta, 2);
        assert!(!fasta.is_empty());
        assert_eq!(dbg.sufgroups().len(), sbwt.n_sets());
    }

    #[test]
    fn k_minus_1_marks_with_and_without_lcs() {
        // Over 200 000 nodes: several parallel chunks of the column inversion
        let k = 31;
        let long = util::gen_random_dna_string(200_000, 7);
        let short: Vec<Vec<u8>> = (0..2000).map(|i| util::gen_random_dna_string(k + 10, 3000 + i)).collect();
        let seqs: Vec<&[u8]> = short.iter().map(|s| s.as_slice()).chain([long.as_slice()]).collect();
        let (mut sbwt, lcs) = BitPackedKmerSortingMem::new_from_slices(&seqs, k).build_lcs(true).run();
        sbwt.build_select();
        let with_lcs = Dbg::new(&sbwt, lcs.as_ref(), 2);
        for n_threads in [1, 3] {
            let without_lcs = Dbg::new(&sbwt, None, n_threads);
            assert_eq!(without_lcs.k_minus_1_marks(), with_lcs.k_minus_1_marks(), "{n_threads} thread(s)");
            let low_memory = Dbg::new_low_memory(&sbwt, None, n_threads);
            assert_eq!(low_memory.k_minus_1_marks(), with_lcs.k_minus_1_marks(), "{n_threads} thread(s), 3-bit labels");
        }
    }

    // ForwardDbg gives the same forward operations as Dbg on every k-mer, for short and long k and
    // with many suffix groups of more than one node, and needs no select support.
    #[test]
    fn forward_dbg_matches_dbg() {
        for (k, n_seqs) in [(3, 30), (6, 60), (31, 400)] {
            let owned: Vec<Vec<u8>> = (0..n_seqs).map(|i| util::gen_random_dna_string(k + 40, 1000 * k as u64 + i)).collect();
            let seqs: Vec<&[u8]> = owned.iter().map(|s| s.as_slice()).collect();
            let (sbwt, _, sufgroups) = BitPackedKmerSortingMem::new_from_slices(&seqs, k).run_with_sufgroups();
            assert!(!sbwt.sbwt().has_select_support());
            let mut sbwt_with_select = sbwt.clone();
            sbwt_with_select.build_select();
            let dbg = Dbg::new(&sbwt_with_select, None, 2);
            assert_eq!(sufgroups.marks(), dbg.k_minus_1_marks(), "k = {k}");
            let fwd = ForwardDbg::new(&sbwt, &sufgroups);

            let (mut out1, mut out2) = (Vec::new(), Vec::new());
            let (mut labels1, mut labels2) = (vec![b'x'], vec![b'x']); // Labels already in the buffer are kept
            for v in dbg.node_iterator() {
                assert_eq!(fwd.get_node(&dbg.get_kmer(v)), Some(v), "k = {k}");
                assert_eq!(fwd.outdegree(v), dbg.outdegree(v), "k = {k}, node {}", v.id);
                out1.clear(); out2.clear();
                fwd.push_out_neighbors(v, &mut out1);
                dbg.push_out_neighbors(v, &mut out2);
                assert_eq!(out1, out2, "k = {k}, node {}", v.id);
                labels1.truncate(1); labels2.truncate(1);
                fwd.push_outlabels(v, &mut labels1);
                dbg.push_outlabels(v, &mut labels2);
                assert_eq!(labels1, labels2, "k = {k}, node {}", v.id);
                for &c in b"ACGT" {
                    assert_eq!(fwd.has_outlabel(v, c), dbg.has_outlabel(v, c), "k = {k}, node {}", v.id);
                    assert_eq!(fwd.follow_outedge(v, c), dbg.follow_outedge(v, c), "k = {k}, node {}", v.id);
                }

                // A walk to the next stop, with stops at every 7th node and at the nodes that do
                // not have exactly one outgoing edge, against the same walk with Dbg
                let stop = |u: usize| u % 7 == 0 || dbg.outdegree(Node{id: u}) != 1;
                let (mut u, mut n_steps) = (v.id, 0);
                while !stop(u) {
                    out2.clear();
                    dbg.push_out_neighbors(Node{id: u}, &mut out2);
                    u = out2[0].0.id;
                    n_steps += 1;
                }
                assert_eq!(fwd.walk_until(v.id, stop), (u, n_steps), "k = {k}, node {}", v.id);
                assert_eq!(dbg.as_forward_dbg().walk_until(v.id, stop), (u, n_steps), "k = {k}, node {}", v.id);
            }
            assert_eq!(fwd.get_node(&vec![b'A'; k]), dbg.get_node(&vec![b'A'; k]));
        }
    }

    #[test]
    fn indegree_with_redundant_dummy_in_neighbor() {
        let k = 10;
        let s1: &[u8] =  b"TACGTACACA";
        let s2: &[u8] = b"ATACGTACACA";
        let seqs_1: &[&[u8]] = &[s1];
        let seqs_2: &[&[u8]] = &[s2];
        // We will merge SBWTs of these two sequences. The 10-mer TACGTACACA
        // requires a dummy path in seqs_1, but not in seqs_2. The merged SBWT
        // will have a dummy in-neighbor and a real in-neighbor. The dummy in-neighbor
        // should not be counted into the indegree.

        let (sbwt_1, _) = BitPackedKmerSortingMem::new_from_slices(seqs_1, k).build_lcs(true).run();
        let (sbwt_2, _) = BitPackedKmerSortingMem::new_from_slices(seqs_2, k).build_lcs(true).run();
        let merge_plan = crate::MergeInterleaving::new(&sbwt_1, &sbwt_2, true, 3);
        let mut sbwt_merged = crate::merge(Arc::new(sbwt_1), Arc::new(sbwt_2), Arc::new(merge_plan), 0, 3);
        sbwt_merged.build_select();

        let dbg = Dbg::new(&sbwt_merged, None, 3);
        let v = dbg.get_node(b"TACGTACACA".as_slice()).unwrap();
        assert_eq!(dbg.indegree(v), 1);
        assert_eq!(dbg.follow_inedge(v, 0).unwrap(), dbg.get_node(b"ATACGTACAC".as_slice()).unwrap());

        let mut buf = vec![];
        dbg.push_in_neighbors(v, &mut buf);
        assert_eq!(buf.len(), 1);
        assert_eq!(buf.first().unwrap().0, dbg.get_node(b"ATACGTACAC".as_slice()).unwrap());
        assert_eq!(buf.first().unwrap().1, b'A');
    } 

    #[test]
    fn finimizer_paper_example_unitig_export(){
        // Note: this test does not cover the cyclic unitig case
        let seqs: Vec<&[u8]> = vec![b"GTAAGTCT", b"AGGAAA", b"ACAGG", b"GTAGG", b"AGGTA"];
        let mut seqs_copy: Vec<Vec<u8>> = seqs.iter().map(|x| x.to_vec()).collect(); // For verification in the end

        let (mut sbwt, lcs) = BitPackedKmerSortingMem::new_from_slices(&seqs, 4).build_lcs(true).run();
        sbwt.build_select();
        let dbg = Dbg::new(&sbwt, lcs.as_ref(), 3);

        let mut output = Vec::<u8>::new();
        let out_cursor = std::io::Cursor::new(&mut output);
        dbg.parallel_export_unitigs(out_cursor, 3);

        let mut unitigs: Vec<Vec<u8>> = vec![];
        for line in output.lines(){
            let line = line.unwrap();
            if !line.starts_with('>'){
                unitigs.push(line.as_bytes().to_vec());
            }
        }
        unitigs.sort();
        seqs_copy.sort();

        assert_eq!(unitigs, seqs_copy);

    }

    
    #[test]
    fn finimizer_paper_example_dbg_operations(){
        let seqs: Vec<&[u8]> = vec![b"GTAAGTCT", b"AGGAAA", b"ACAGG", b"GTAGG", b"AGGTA"];
        let (mut sbwt, lcs) = BitPackedKmerSortingMem::new_from_slices(&seqs, 4).build_lcs(true).run();
        sbwt.build_select();

        let lcs = lcs.unwrap();
        let dbg = Dbg::new(&sbwt, Some(&lcs), 3);
        let dbg_without_lcs = Dbg::new(&sbwt, None, 3);

        let true_dummy_marks = bitvec![1,1,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0];
        assert_eq!(dbg.dummy_marks, true_dummy_marks);
        assert_eq!(dbg_without_lcs.dummy_marks, true_dummy_marks);

        let true_k_minus_1_marks = bitvec![1,1,1,1,1,1,1,1,1,1,1,1,1,1,0,1,1,1];
        assert_eq!(*dbg.k_minus_1_marks(), true_k_minus_1_marks);
        assert_eq!(*dbg_without_lcs.k_minus_1_marks(), true_k_minus_1_marks);

        // Get node 

        assert!(dbg.get_node(b"TTAT").is_none());
        let v = dbg.get_node(b"ACAG").unwrap();
        assert_eq!(v.id, 11);
        assert_eq!(dbg.outdegree(v), 1);

        // Push node kmer

        let mut buf = Vec::<u8>::new();
        dbg.push_node_kmer(v, &mut buf);
        assert_eq!(&buf, b"ACAG");

        // Has outlabel

        assert!(!dbg.has_outlabel(v , b'A'));
        assert!(!dbg.has_outlabel(v , b'C'));
        assert!(dbg.has_outlabel(v , b'G'));
        assert!(!dbg.has_outlabel(v , b'T'));

        // Follow outedge

        assert!(dbg.follow_outedge(v, b'A').is_none());
        let v = dbg.follow_outedge(v, b'G').unwrap();

        // Outdegree

        assert_eq!(dbg.outdegree(v), 2);

        // Out labels

        let mut outlabels = Vec::<u8>::new();
        dbg.push_outlabels(v, &mut outlabels);
        assert_eq!(outlabels, vec![b'A', b'T']);

        let v = dbg.get_node(b"TAGG").unwrap();
        let mut outlabels = Vec::<u8>::new();
        dbg.push_outlabels(v, &mut outlabels);
        assert_eq!(outlabels, vec![b'A', b'T']);

        // Out neighbors

        let v = dbg.get_node(b"CAGG").unwrap();
        let mut out_neighbors = Vec::<(Node, u8)>::new();
        dbg.push_out_neighbors(v, &mut out_neighbors);
        assert_eq!(out_neighbors, vec![(dbg.get_node(b"AGGA").unwrap(), b'A'), (dbg.get_node(b"AGGT").unwrap(), b'T')]);

        let mut out_neighbors = Vec::<(Node, u8)>::new();
        dbg.push_out_neighbors(dbg.get_node(b"GTCT").unwrap(), &mut out_neighbors);
        assert!(out_neighbors.is_empty());

        // Get inlabel

        assert_eq!(dbg.get_last_character(v), b'G');
        assert_eq!(dbg.get_last_character(Node{id:11}), b'G'); // ACAG

        // Indegree

        let v = dbg.get_node(b"AGGA").unwrap();
        assert_eq!(dbg.indegree(v), 2);

        let v = dbg.get_node(b"AGGT").unwrap();
        assert_eq!(dbg.indegree(v), 2);

        let v = dbg.get_node(b"TAGG").unwrap();
        assert_eq!(dbg.indegree(v), 1);

        assert_eq!(dbg.indegree(Node{id: 11}), 0); // ACAG

        // In neighbors 

        let v = dbg.get_node(b"AGGA").unwrap();
        let mut in_neighbors = Vec::<(Node, u8)>::new();
        dbg.push_in_neighbors(v, &mut in_neighbors);
        assert_eq!(in_neighbors, vec![(dbg.get_node(b"CAGG").unwrap(), b'A'), (dbg.get_node(b"TAGG").unwrap(), b'A')]);

        let v = dbg.get_node(b"AGGT").unwrap();
        let mut in_neighbors = Vec::<(Node, u8)>::new();
        dbg.push_in_neighbors(v, &mut in_neighbors);
        assert_eq!(in_neighbors, vec![(dbg.get_node(b"CAGG").unwrap(), b'T'), (dbg.get_node(b"TAGG").unwrap(), b'T')]);

        let mut in_neighbors = Vec::<(Node, u8)>::new();
        dbg.push_in_neighbors(Node{id: 11}, &mut in_neighbors); // ACAG
        assert!(in_neighbors.is_empty());

    }

    #[test]
    fn export_numbers_unitigs_in_file_order(){
        // More than one buffer of unitig strings (1 MiB) per thread with one thread, so that
        // buffers are written both during and after the iteration.
        let k = 31_usize;
        let seqs: Vec<Vec<u8>> = (0..25_u64).map(|i| util::gen_random_dna_string(100_000, 1000 + i)).collect();
        let (sbwt, lcs) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).build_lcs(true).build_select_support(true).run();
        let dbg = Dbg::new(&sbwt, lcs.as_ref(), 3);

        let mut unitig_sets = Vec::<Vec<Vec<u8>>>::new();
        for n_threads in [1, 3] {
            let mut output = Vec::<u8>::new();
            dbg.parallel_export_unitigs(std::io::Cursor::new(&mut output), n_threads);
            let lines: Vec<String> = output.lines().map(|line| line.unwrap()).collect();
            assert_eq!(lines.len() % 2, 0);
            let mut unitigs = Vec::<Vec<u8>>::new();
            for (i, pair) in lines.chunks(2).enumerate() {
                assert_eq!(pair[0], format!(">{}", i)); // Numbered 0, 1, 2, ... in file order
                unitigs.push(pair[1].as_bytes().to_vec());
            }
            let n_kmers: usize = unitigs.iter().map(|u| u.len() - k + 1).sum();
            assert_eq!(n_kmers, sbwt.n_kmers());
            unitigs.sort();
            unitig_sets.push(unitigs);
        }
        assert_eq!(unitig_sets[0], unitig_sets[1]);
    }

    #[test]
    fn cyclic_unitigs_in_export(){
        use rand_chacha::ChaCha20Rng;
        use rand_chacha::rand_core::SeedableRng;

        let k = 10_usize;
        let mut rng = ChaCha20Rng::from_seed([123; 32]);
        let mut seqs = Vec::<Vec<u8>>::new();
        for _ in 0..10 {
            let seq: Vec<u8> = (0..3*k).map(|_| match rng.next_u32() % 4 {
                0 => b'A',
                1 => b'C',
                2 => b'G',
                _ => b'T',
            }).collect();
            seqs.push(seq.clone());
        }

        let x0 = seqs[0][0..k].to_vec();
        seqs[0].extend(x0); // Make cyclic

        let x1 = seqs[1][0..k].to_vec();
        seqs[1].extend(x1); // Make cyclic

        let x2 = seqs[2][0..k].to_vec();
        seqs[2].extend(x2); // Make cyclic

        let (sbwt, lcs) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).build_lcs(true).build_select_support(true).run();
        let dbg = Dbg::new(&sbwt, lcs.as_ref(), 3);

        let mut unitig_ascii_out = Vec::<u8>::new();
        dbg.parallel_export_unitigs(std::io::Cursor::new(&mut unitig_ascii_out), 3);
        let unitigs: Vec<Vec<u8>> = unitig_ascii_out.lines().map(|s| s.unwrap().as_bytes().to_owned()).filter(|s| s[0] != b'>').collect();

        let mut n_kmers = 0_usize;
        for unitig in unitigs.iter(){
            let self_overlap: bool = unitig[0..k-1] == unitig[unitig.len()-k+1..];
            eprintln!("{}", String::from_utf8_lossy(unitig));
            eprintln!("self_overlap: {}", self_overlap);
            for (i, kmer) in unitig.windows(k).enumerate() {
                assert!(dbg.get_node(kmer).is_some());
                let node = dbg.get_node(kmer).unwrap();
                let indeg = dbg.indegree(node);
                let outdeg = dbg.outdegree(node);

                if i == 0 { // Check that the unitig is maximal to the left
                    if self_overlap {
                        assert_eq!(indeg, 1);
                    } else if indeg == 1 { // Indeg 0 or >= 2 are always ok.
                        let pred = dbg.follow_inedge(node, 0).unwrap();
                        assert!(dbg.outdegree(pred) >= 2);
                    }
                }
                if i + k == unitig.len() { // Check that the unitig is maximal to the right
                    if self_overlap {
                        assert_eq!(outdeg, 1);
                    } else if outdeg == 1 { // Outdeg 0 or >= 2 are always ok.
                        let mut outlabels = Vec::<u8>::new();
                        dbg.push_outlabels(node, &mut outlabels);
                        let succ = dbg.follow_outedge(node, *outlabels.first().unwrap()).unwrap();
                        assert!(dbg.indegree(succ) >= 2);
                    }
                }
                if i > 0 {
                    assert_eq!(indeg, 1);
                }
                if i + k != unitig.len() {
                    assert_eq!(outdeg, 1);
                }
                n_kmers += 1;
            }
        }
        assert_eq!(n_kmers, sbwt.n_kmers());
    }

    #[test]
    fn randomized_test(){
        use rand_chacha::ChaCha20Rng;
        use rand_chacha::rand_core::SeedableRng;

        // Generate 1000 random k-mers using a seeded rng.
        let k = 5_usize;
        let mut rng = ChaCha20Rng::from_seed([123; 32]);

        let mut seqs = Vec::<Vec<u8>>::new();
        let mut seqs_hashset = std::collections::HashSet::<Vec<u8>>::new();
        for _ in 0..1000 {
            let kmer: Vec<u8> = (0..k).map(|_| match rng.next_u32() % 4 {
                0 => b'A',
                1 => b'C',
                2 => b'G',
                _ => b'T',
            }).collect();
            seqs.push(kmer.clone());
            seqs_hashset.insert(kmer);
        }

        seqs.sort();
        seqs.dedup();

        let (sbwt, lcs) = BitPackedKmerSortingMem::new_from_vecs(&seqs, k).build_lcs(true).build_select_support(true).run();
        let dbg = Dbg::new(&sbwt, lcs.as_ref(), 3);

        { // Check that node iterator iterates all k-mers (tests node_iterator, get_kmer)
            let mut extracted_kmers: Vec<Vec<u8>> = dbg.node_iterator().map(|v| dbg.get_kmer(v)).collect();
            extracted_kmers.sort();
            eprintln!("{} {}", extracted_kmers.len(), seqs.len());
            assert_eq!(extracted_kmers, seqs);
        }

        { // Test get_node
            for kmer in seqs.iter() {
                assert_eq!(dbg.get_kmer(dbg.get_node(kmer).unwrap()), *kmer);
            }
            // Try to get a non-existent k-mer.
            assert!(dbg.get_node(b"XXXXX").is_none());
        }

        { // Test outdegree, has_outlabel, push_outlabels, follow_outedge, push_out_neighbors
            for v in dbg.node_iterator(){
                let kmer = dbg.get_kmer(v);
                eprintln!("Processing {} {}", v.id, String::from_utf8_lossy(&kmer));
                let mut true_outdegree = 0_usize;
                let mut true_outlabels = Vec::<u8>::new(); 
                let mut true_out_kmers = Vec::<Vec::<u8>>::new(); 
                for &c in util::DNA_ALPHABET.iter() {
                    let mut next = kmer[1..].to_vec();
                    next.push(c);
                    let has_c = seqs_hashset.contains(&next);
                    true_outdegree += has_c as usize;
                    assert_eq!(has_c, dbg.has_outlabel(v, c));
                    if has_c {
                        true_outlabels.push(c);
                        true_out_kmers.push(next.clone());
                        let next_node = dbg.follow_outedge(v, c).unwrap();
                        eprintln!("From {} to {}", v.id, next_node.id);
                        assert_eq!(dbg.get_kmer(next_node), next);
                    } else {
                        assert!(dbg.follow_outedge(v, c).is_none());
                    }
                }

                let mut outlabels = Vec::<u8>::new();
                dbg.push_outlabels(v, &mut outlabels);

                let mut outneighbors = Vec::<(Node, u8)>::new();
                dbg.push_out_neighbors(v, &mut outneighbors);

                assert_eq!(true_outdegree, dbg.outdegree(v));
                assert_eq!(outlabels, true_outlabels);

                assert_eq!(outneighbors.len(), true_outdegree);
                for i in 0..true_outdegree {
                    assert_eq!(dbg.get_kmer(outneighbors[i].0), true_out_kmers[i]);
                    assert_eq!(outneighbors[i].1, outlabels[i]);
                }

            }
        }

        { // Test indegree, get_last_character, follow_inedge, push_in_neighbors
            for v in dbg.node_iterator(){
                let kmer = dbg.get_kmer(v);
                eprintln!("Processing {} {}", v.id, String::from_utf8_lossy(&kmer));
                let mut true_indegree = 0_usize;
                let mut true_in_kmers = Vec::<Vec::<u8>>::new(); 
                let true_last_character = *kmer.last().unwrap();
                assert_eq!(true_last_character, dbg.get_last_character(v));
                for &c in util::DNA_ALPHABET.iter() {
                    let mut prev = vec![c];
                    prev.extend(&kmer[..k-1]);
                    let has_c = seqs_hashset.contains(&prev);
                    if has_c {
                        let prev_node = dbg.follow_inedge(v, true_indegree).unwrap();
                        assert_eq!(dbg.get_kmer(prev_node), prev);
                        true_in_kmers.push(prev);
                        true_indegree += 1;
                    }
                }
                assert!(dbg.follow_inedge(v, true_indegree).is_none()); // As specced in follow_inedge documentation comment
                assert_eq!(true_indegree, dbg.indegree(v));

                let mut in_neighbors = Vec::<(Node, u8)>::new();
                dbg.push_in_neighbors(v, &mut in_neighbors);

                for i in 0..true_indegree {
                    assert_eq!(dbg.get_kmer(in_neighbors[i].0), true_in_kmers[i]);
                    assert_eq!(in_neighbors[i].1, true_last_character);
                }
            }
        }
    }
}
