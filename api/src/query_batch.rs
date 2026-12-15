//! [QueryBatch]: the query reads loaded at once from a [SeqStream] or a [SeqRecordStream], with long
//! reads cut into overlapping pieces for the batched searches, and the results of the pieces joined
//! back per read.

use std::ops::Range;

use crate::SeqStream;

/// Like [SeqStream], but every sequence comes with its name (e.g. the header line of a FASTA or
/// FASTQ record without the leading `>` or `@`), for callers that report results by read name.
pub trait SeqRecordStream {
    /// The next sequence and its name, or None at the end of the stream.
    fn stream_next_record(&mut self) -> Option<(&[u8], &[u8])>;
}

impl<S: SeqRecordStream + ?Sized> SeqRecordStream for Box<S> {
    fn stream_next_record(&mut self) -> Option<(&[u8], &[u8])> {
        (**self).stream_next_record()
    }
}

impl SeqRecordStream for crate::FastXReader {
    fn stream_next_record(&mut self) -> Option<(&[u8], &[u8])> {
        self.inner.read_next().unwrap().map(|rec| (rec.seq, rec.head))
    }
}

/// The reads loaded at once from a [SeqStream] (or a [SeqRecordStream], with names), with long reads
/// cut into pieces for the batched searches.
///
/// [QueryBatch::fill] reads until the batch has at least `min_bases` bases and at least
/// `min_pieces` pieces (e.g. enough to fill the slots of the batched searches); a read is never
/// split between two batches. A read longer than `piece_len` is cut into pieces of `piece_len` characters
/// that overlap by k - 1, so that their k-mers are exactly those of the read, each in one piece; a
/// last piece shorter than `min_tail` characters is not made, the piece before it extends to the end
/// of the read instead. [QueryBatch::pieces] are the input to the batched searches (e.g.
/// [crate::KmerLookupIndex::streaming_search],
/// [crate::MatchingStatisticsIndex::matching_statistics_batched]), and
/// [QueryBatch::kmer_results_to_reads] and [QueryBatch::position_results_to_reads] join their
/// results back per read.
///
/// The reads are numbered from the first read of the stream on: a batch that is filled again
/// continues the numbering of its previous reads ([QueryBatch::first_read]); a new batch for the
/// same stream can continue it with [QueryBatch::starting_at] and [QueryBatch::next_first_read].
#[derive(Clone, Debug, Default)]
pub struct QueryBatch {
    buf: Vec<u8>,                 // The reads, concatenated
    read_starts: Vec<usize>,      // Start of read i in buf, and the end of the last read
    names: Vec<u8>,               // The names, concatenated (empty without names)
    name_starts: Vec<usize>,      // Start of name i in names, and the end of the last name
    pieces: Vec<Range<usize>>,    // The pieces, as ranges of buf
    piece_reads: Vec<usize>,      // The read (in this batch) of each piece
    first_read: usize,            // Number of the first read in the stream
    k: usize,                     // The k of the last fill
}

impl QueryBatch {
    /// An empty batch whose first read will be read 0 of the stream.
    pub fn new() -> Self {
        Self::default()
    }

    /// An empty batch whose first read will be read `first_read` of the stream.
    pub fn starting_at(first_read: usize) -> Self {
        Self { first_read, ..Self::default() }
    }

    /// Clears the batch and reads from `stream` until it has at least `min_bases` bases and at
    /// least `min_pieces` pieces, or the stream ends; see [QueryBatch]. Returns false if the stream had no read left (the batch is
    /// then empty).
    ///
    /// Panics if `piece_len < k` or `k == 0`.
    pub fn fill(&mut self, stream: &mut impl SeqStream, min_bases: usize, min_pieces: usize, piece_len: usize, min_tail: usize, k: usize) -> bool {
        self.fill_impl(Plain(stream), min_bases, min_pieces, piece_len, min_tail, k)
    }

    /// Like [QueryBatch::fill], and keeps the name of every read ([QueryBatch::name]).
    pub fn fill_with_names(&mut self, stream: &mut impl SeqRecordStream, min_bases: usize, min_pieces: usize, piece_len: usize, min_tail: usize, k: usize) -> bool {
        self.fill_impl(Named(stream), min_bases, min_pieces, piece_len, min_tail, k)
    }

    fn fill_impl(&mut self, mut source: impl NextRecord, min_bases: usize, min_pieces: usize, piece_len: usize, min_tail: usize, k: usize) -> bool {
        assert!(k > 0, "k must be positive");
        assert!(piece_len >= k, "the piece length {} is shorter than k = {}", piece_len, k);
        self.first_read = self.next_first_read();
        self.buf.clear();
        self.read_starts.clear();
        self.read_starts.push(0);
        self.names.clear();
        self.name_starts.clear();
        self.pieces.clear();
        self.piece_reads.clear();
        self.k = k;
        while self.buf.len() < min_bases.max(1) || self.pieces.len() < min_pieces {
            let Some((seq, name)) = source.next_record() else { break };
            let read = self.read_starts.len() - 1;
            let start = self.buf.len();
            self.buf.extend_from_slice(seq);
            self.read_starts.push(self.buf.len());
            if let Some(name) = name {
                if self.name_starts.is_empty() {
                    self.name_starts.push(0);
                }
                self.names.extend_from_slice(name);
                self.name_starts.push(self.names.len());
            }
            for piece in cut_into_pieces(seq.len(), piece_len, min_tail, k) {
                self.pieces.push(start + piece.start..start + piece.end);
                self.piece_reads.push(read);
            }
        }
        self.n_reads() > 0
    }

    /// Number of reads in the batch.
    pub fn n_reads(&self) -> usize {
        self.read_starts.len().saturating_sub(1)
    }

    /// Number of bases in the batch.
    pub fn n_bases(&self) -> usize {
        self.buf.len()
    }

    /// Number of read `i` of the batch in the stream is `first_read() + i`.
    pub fn first_read(&self) -> usize {
        self.first_read
    }

    /// The number in the stream of the read after the last one of the batch.
    pub fn next_first_read(&self) -> usize {
        self.first_read + self.n_reads()
    }

    /// Read `i` of the batch.
    pub fn read(&self, i: usize) -> &[u8] {
        &self.buf[self.read_starts[i]..self.read_starts[i + 1]]
    }

    /// The name of read `i`, if the batch was filled with [QueryBatch::fill_with_names].
    pub fn name(&self, i: usize) -> Option<&[u8]> {
        if self.name_starts.is_empty() {
            None
        } else {
            Some(&self.names[self.name_starts[i]..self.name_starts[i + 1]])
        }
    }

    /// The pieces of the reads, in order: the input to a batched search.
    pub fn pieces(&self) -> Vec<&[u8]> {
        self.pieces.iter().map(|p| &self.buf[p.clone()]).collect()
    }

    /// Joins results with one value per k-mer of each piece (e.g. the colex ranks of a k-mer lookup;
    /// result `p` is that of piece `p`) into one result per read, with one value per k-mer of the
    /// read. The pieces of a read share no k-mer, so nothing is dropped.
    pub fn kmer_results_to_reads<T>(&self, per_piece: Vec<Vec<T>>) -> Vec<Vec<T>> {
        self.join(per_piece, 0)
    }

    /// Joins results with one value per position of each piece (e.g. matching statistics, whose
    /// value at a position depends on at most the k characters ending there) into one result per
    /// read, with one value per position of the read: of every piece but the first of a read, the
    /// first k - 1 values (those of the overlap with the piece before) are dropped.
    pub fn position_results_to_reads<T>(&self, per_piece: Vec<Vec<T>>) -> Vec<Vec<T>> {
        self.join(per_piece, self.k - 1)
    }

    fn join<T>(&self, per_piece: Vec<Vec<T>>, overlap: usize) -> Vec<Vec<T>> {
        assert_eq!(per_piece.len(), self.pieces.len(), "one result per piece expected");
        let mut reads: Vec<Vec<T>> = (0..self.n_reads()).map(|_| Vec::new()).collect();
        let mut prev_read = usize::MAX;
        for (p, result) in per_piece.into_iter().enumerate() {
            let read = self.piece_reads[p];
            if read == prev_read {
                reads[read].extend(result.into_iter().skip(overlap));
            } else {
                reads[read] = result;
            }
            prev_read = read;
        }
        reads
    }
}

// The reads of a SeqStream (without names) or a SeqRecordStream (with names), for fill_impl.
trait NextRecord {
    fn next_record(&mut self) -> Option<(&[u8], Option<&[u8]>)>;
}

struct Plain<'a, S: ?Sized>(&'a mut S);

impl<S: SeqStream + ?Sized> NextRecord for Plain<'_, S> {
    fn next_record(&mut self) -> Option<(&[u8], Option<&[u8]>)> {
        self.0.stream_next().map(|seq| (seq, None))
    }
}

struct Named<'a, S: ?Sized>(&'a mut S);

impl<S: SeqRecordStream + ?Sized> NextRecord for Named<'_, S> {
    fn next_record(&mut self) -> Option<(&[u8], Option<&[u8]>)> {
        self.0.stream_next_record().map(|(seq, name)| (seq, Some(name)))
    }
}

// The pieces of a read of length n: of length piece_len, overlapping by k - 1; a last piece shorter
// than min_tail is joined to the one before it. A read of at most piece_len characters is one piece.
fn cut_into_pieces(n: usize, piece_len: usize, min_tail: usize, k: usize) -> Vec<Range<usize>> {
    let step = piece_len - (k - 1);
    let mut pieces = Vec::new();
    let mut s = 0;
    loop {
        let rest = n - s;
        if rest <= piece_len || rest - step < min_tail {
            pieces.push(s..n);
            return pieces;
        }
        pieces.push(s..s + piece_len);
        s += step;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BitPackedKmerSortingMem, KmerLookupIndex, MatchingStatisticsIndex, Sufgroups, VecSeqStream};

    struct NamedReads(Vec<(Vec<u8>, Vec<u8>)>, usize);
    impl SeqRecordStream for NamedReads {
        fn stream_next_record(&mut self) -> Option<(&[u8], &[u8])> {
            self.1 += 1;
            self.0.get(self.1 - 1).map(|(s, n)| (s.as_slice(), n.as_slice()))
        }
    }

    #[test]
    fn pieces_cover_the_kmers_once() {
        for k in [1, 3, 5, 31] {
            for piece_len in [k, k + 1, 2 * k, 50] {
                for min_tail in [0, 1, k, 20] {
                    for n in 0..120 {
                        let pieces = cut_into_pieces(n, piece_len, min_tail, k);
                        // The windows of the pieces are those of the read, each once, in order.
                        let windows: Vec<usize> = pieces.iter().flat_map(|p| p.start..(p.end + 1).saturating_sub(k).max(p.start)).collect();
                        let expected: Vec<usize> = (0..(n + 1).saturating_sub(k)).collect();
                        assert_eq!(windows, expected, "n {} piece_len {} min_tail {} k {}", n, piece_len, min_tail, k);
                        assert_eq!(pieces.last().unwrap().end, n);
                        for w in pieces.windows(2) {
                            assert_eq!(w[0].end - w[1].start, k - 1); // Overlap k - 1
                        }
                        // All but the last piece have piece_len characters; the last, if not the
                        // only one, has at least min_tail, or is longer than piece_len (a short
                        // tail joined to it).
                        for p in &pieces[..pieces.len() - 1] {
                            assert_eq!(p.len(), piece_len);
                        }
                        let last = pieces.last().unwrap();
                        if pieces.len() > 1 {
                            assert!(last.len() >= min_tail || last.len() > piece_len);
                        }
                        assert!(last.len() <= piece_len || last.len() - (piece_len - (k - 1)) < min_tail);
                    }
                }
            }
        }
    }

    #[test]
    fn fill_reads_up_to_min_bases_and_numbers_the_reads() {
        let seqs: Vec<Vec<u8>> = (0..10).map(|i| crate::util::gen_random_dna_string(10 + 7 * i, i as u64)).collect();
        let mut stream = VecSeqStream::new(&seqs);
        let mut batch = QueryBatch::new();
        let mut read = 0;
        let mut n_batches = 0;
        while batch.fill(&mut stream, 40, 0, 1000, 0, 5) {
            assert_eq!(batch.first_read(), read);
            assert!(batch.n_bases() >= 40 || batch.next_first_read() == seqs.len());
            // Without the last read, fewer than 40 bases: the batch ends with the read that brings it to 40
            assert!(batch.n_bases() - batch.read(batch.n_reads() - 1).len() < 40);
            for i in 0..batch.n_reads() {
                assert_eq!(batch.read(i), seqs[read + i].as_slice());
                assert_eq!(batch.name(i), None);
            }
            read += batch.n_reads();
            n_batches += 1;
        }
        assert_eq!(read, seqs.len());
        assert!(n_batches > 1);
        assert_eq!(batch.n_reads(), 0);

        let mut named = NamedReads(seqs.iter().enumerate().map(|(i, s)| (s.clone(), format!("read{}", i).into_bytes())).collect(), 0);
        let mut batch = QueryBatch::starting_at(0);
        assert!(batch.fill_with_names(&mut named, 1000, 0, 1000, 0, 5));
        assert_eq!(batch.n_reads(), seqs.len());
        assert_eq!(batch.name(3), Some(b"read3".as_slice()));
    }

    // A batch has at least min_bases bases and at least min_pieces pieces (but for the last one),
    // and ends with the read that reaches both.
    #[test]
    fn fill_reads_up_to_min_pieces() {
        let k = 5;
        // Short reads (one piece each) and long ones (several pieces of 50)
        let seqs: Vec<Vec<u8>> = (0..40).map(|i| crate::util::gen_random_dna_string(if i % 4 == 0 { 400 } else { 30 }, 100 + i as u64)).collect();
        for (min_bases, min_pieces) in [(10, 8), (1000, 3), (100, 20)] {
            let mut stream = VecSeqStream::new(&seqs);
            let mut batch = QueryBatch::new();
            let mut read = 0;
            while batch.fill(&mut stream, min_bases, min_pieces, 50, 0, k) {
                read += batch.n_reads();
                if read < seqs.len() {
                    assert!(batch.n_bases() >= min_bases && batch.pieces().len() >= min_pieces, "min_bases {} min_pieces {}", min_bases, min_pieces);
                    // Without its last read, the batch would miss one of the two
                    let last = batch.read(batch.n_reads() - 1).len();
                    let last_pieces = cut_into_pieces(last, 50, 0, k).len();
                    assert!(batch.n_bases() - last < min_bases || batch.pieces().len() - last_pieces < min_pieces);
                }
            }
            assert_eq!(read, seqs.len());
        }
    }

    // The searches on the pieces, joined back, equal the searches on the whole reads.
    #[test]
    fn results_of_pieces_equal_those_of_reads() {
        let k = 11;
        let genome = crate::util::gen_random_dna_string(3000, 7);
        let (sbwt, lcs) = BitPackedKmerSortingMem::new_from_slices(&[genome.as_slice()], k).add_rev_comp(true).build_lcs(true).run();
        let lcs = lcs.unwrap();
        let sufgroups = Sufgroups::from_sbwt(&sbwt, 1, false);
        let mut reads: Vec<Vec<u8>> = vec![genome[100..2900].to_vec(), b"ACG".to_vec(), Vec::new(), genome[10..60].to_vec()];
        reads.push(crate::util::gen_random_dna_string(500, 8)); // Mostly not in the index
        let mut mixed = genome[1000..1400].to_vec();
        mixed.extend(crate::util::gen_random_dna_string(300, 9));
        reads.push(mixed);
        let slices: Vec<&[u8]> = reads.iter().map(|r| r.as_slice()).collect();
        let lookup = KmerLookupIndex::new(&sbwt, &sufgroups, false);
        let ms = MatchingStatisticsIndex::new(&sbwt, &lcs);
        let expected_lookup = lookup.streaming_search(&slices);
        let expected_ms = ms.matching_statistics_batched(&slices);
        for (piece_len, min_tail) in [(k, 0), (k + 1, 0), (64, 0), (64, 20), (200, 100), (10_000, 0)] {
            let mut stream = VecSeqStream::new(&reads);
            let mut batch = QueryBatch::new();
            let (mut got_lookup, mut got_ms) = (Vec::new(), Vec::new());
            while batch.fill(&mut stream, 1000, 4, piece_len, min_tail, k) {
                let pieces = batch.pieces();
                got_lookup.extend(batch.kmer_results_to_reads(lookup.streaming_search(&pieces)));
                got_ms.extend(batch.position_results_to_reads(ms.matching_statistics_batched(&pieces)));
            }
            assert_eq!(got_lookup, expected_lookup, "lookup, piece_len {} min_tail {}", piece_len, min_tail);
            assert_eq!(got_ms, expected_ms, "matching statistics, piece_len {} min_tail {}", piece_len, min_tail);
        }
    }
}
