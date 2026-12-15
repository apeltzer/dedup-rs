//! The duplicate rules of DeDup 0.13.0, applied in one pass over coordinate-sorted reads.
//!
//! Only primary, mapped reads are deduplicated. Unmapped reads and secondary and supplementary
//! alignments are passed through.
//!
//! * The read type comes from the SAM flags, and for reads without flag 0x1 from an `M_`, `F_`
//!   or `R_` read name prefix if there is one; see [`Kind::of`].
//! * **Merged reads** (no 0x1 and no `F_`/`R_` prefix, or every read with `-m`) show both ends
//!   of their molecule. Merged reads with the same contig, start, end and mapped strand are one
//!   group.
//! * **Unmerged reads** (0x1 with 0x40 or `F_` = read 1, 0x1 with 0x80 or `R_` = read 2) show
//!   only the end of the molecule at their 5′ end: the alignment start when mapped forward,
//!   the alignment end when mapped reverse. An unmerged read is removed if a merged read on
//!   either strand *covers* it: for a forward read, a merged read with the same start that ends
//!   at or after the read's end; for a reverse read, a merged read with the same end that starts
//!   at or before the read's start.
//! * The other unmerged reads with the same contig, 5′ end and mapped strand are one group,
//!   whether read 1 or read 2.
//! * In each group the read with the highest quality score is kept: the sum of its base
//!   qualities plus 33 per base, as in the SAM text. Ties go to the smallest read name, then to
//!   the read that came first.
//!
//! A merged or forward read can be decided once every read with its start has arrived. A
//! reverse unmerged read waits until every read starting at or before its end has arrived. Kept
//! reads are held until no later decision can write a read that starts before them, so the output
//! is coordinate-sorted. Memory is bounded by the depth over one read length.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap};
use std::fmt;

/// The kind of a read: merged, or read 1 or read 2 of a pair that could not be merged.
///
/// [`Kind::of`] decides it from the SAM flags and, for reads the flags cannot tell apart, the
/// read name; see there for the rule.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Kind {
    /// A merged read pair or a single-end read (no 0x1 flag), or any read with `-m`.
    Merged,
    /// Read 1 of a pair that could not be merged (flags 0x1 and 0x40, or `F_` without 0x1).
    Forward,
    /// Read 2 of a pair that could not be merged (flags 0x1 and 0x80, or `R_` without 0x1).
    Reverse,
}

/// SAM flag 0x1: the read is one of a pair (mapped as a pair, so not merged).
pub const FLAG_PAIRED: u16 = 0x1;
/// SAM flag 0x40: the first read of the pair.
pub const FLAG_READ1: u16 = 0x40;
/// SAM flag 0x80: the second read of the pair.
pub const FLAG_READ2: u16 = 0x80;

impl Kind {
    /// The kind of a read with this name and these SAM flags:
    ///
    /// 1. With `-m` (`all_merged`), every read is merged.
    /// 2. A read with flag 0x1 was mapped as one read of a pair, so it is unmerged; the flags
    ///    give read 1 or read 2 ([`Kind::from_flags`]), whatever the name.
    /// 3. A read without 0x1 is merged, or single-end, or an unmerged read mapped on its own.
    ///    The flags cannot tell these apart, so an `M_`, `F_` or `R_` name prefix decides.
    ///    EAGER and nf-core/eager write these prefixes, and map merged and unmerged reads
    ///    together as single-end reads, without 0x1.
    /// 4. A read without 0x1 and without a prefix is merged.
    pub fn of(name: &[u8], flags: u16, all_merged: bool) -> Kind {
        if all_merged {
            Kind::Merged
        } else if flags & FLAG_PAIRED != 0 {
            Kind::from_flags(flags)
        } else {
            Kind::from_name(name, false).unwrap_or(Kind::Merged)
        }
    }

    /// The kind of a read with this name, or `None` if it has no `M_`, `F_` or `R_` prefix.
    pub fn from_name(name: &[u8], all_merged: bool) -> Option<Kind> {
        if all_merged {
            return Some(Kind::Merged);
        }
        match name.get(..2) {
            Some(b"M_") => Some(Kind::Merged),
            Some(b"F_") => Some(Kind::Forward),
            Some(b"R_") => Some(Kind::Reverse),
            _ => None,
        }
    }

    /// The kind of a read from its SAM flags. A read without flag 0x1 is merged: a merged pair,
    /// or a single-end read, which shows both ends of its molecule as far as dedup-rs can tell.
    /// A read with 0x1 is unmerged, also when its mate is unmapped: read 2 if it has 0x80 and
    /// not 0x40, otherwise read 1. Read 1 and read 2 follow the same rules; the kind only
    /// decides which count a removed read adds to.
    pub fn from_flags(flags: u16) -> Kind {
        if flags & FLAG_PAIRED == 0 {
            Kind::Merged
        } else if flags & (FLAG_READ1 | FLAG_READ2) == FLAG_READ2 {
            Kind::Reverse
        } else {
            Kind::Forward
        }
    }
}

/// Anything with a read name; the name breaks quality ties.
pub trait Named {
    fn name(&self) -> &[u8];
}

impl Named for rust_htslib::bam::Record {
    fn name(&self) -> &[u8] {
        self.qname()
    }
}

impl Named for String {
    fn name(&self) -> &[u8] {
        self.as_bytes()
    }
}

/// A primary, mapped read to deduplicate.
#[derive(Debug)]
pub struct Read<T> {
    /// 1-based leftmost reference position.
    pub start: i64,
    /// 1-based rightmost reference position (inclusive): `start + reference length - 1`.
    pub end: i64,
    /// Mapped to the reverse strand.
    pub reverse: bool,
    pub kind: Kind,
    /// Quality score; see [`quality_score`].
    pub score: i64,
    /// The record itself, written out if the read is kept.
    pub item: T,
}

/// DeDup's quality score: 33 times the read length plus the sum of the Phred base qualities,
/// that is the sum of the quality characters of the SAM text. A read without qualities
/// (`*`, stored as 0xFF in BAM) scores 42, the code of `*`.
pub fn quality_score(qual: &[u8]) -> i64 {
    if qual.is_empty() || qual[0] == 0xff {
        return i64::from(b'*');
    }
    qual.iter().map(|&q| i64::from(q) + 33).sum()
}

/// Number of removed reads by kind, and the sizes of the merged-read groups.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    pub removed_merged: u64,
    pub removed_forward: u64,
    pub removed_reverse: u64,
    /// Group size -> number of merged-read groups of that size.
    pub group_sizes: BTreeMap<usize, u64>,
}

impl Counts {
    pub fn removed(&self) -> u64 {
        self.removed_merged + self.removed_forward + self.removed_reverse
    }

    fn remove(&mut self, kind: Kind) {
        match kind {
            Kind::Merged => self.removed_merged += 1,
            Kind::Forward => self.removed_forward += 1,
            Kind::Reverse => self.removed_reverse += 1,
        }
    }
}

/// The input is not sorted by coordinate.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NotSorted(pub String);

impl fmt::Display for NotSorted {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "the input is not sorted by coordinate: {}", self.0)
    }
}

impl std::error::Error for NotSorted {}

struct Entry<T> {
    seq: u64,
    read: Read<T>,
}

/// Better reads first: higher score, then smaller name, then earlier in the input.
fn best_first<T: Named>(a: &Entry<T>, b: &Entry<T>) -> Ordering {
    b.read
        .score
        .cmp(&a.read.score)
        .then_with(|| a.read.item.name().cmp(b.read.item.name()))
        .then(a.seq.cmp(&b.seq))
}

/// A record waiting to be written, ordered so that `BinaryHeap` pops the smallest (pos, seq).
struct Held<T> {
    pos: i64,
    seq: u64,
    item: T,
}

impl<T> PartialEq for Held<T> {
    fn eq(&self, o: &Self) -> bool {
        (self.pos, self.seq) == (o.pos, o.seq)
    }
}
impl<T> Eq for Held<T> {}
impl<T> PartialOrd for Held<T> {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl<T> Ord for Held<T> {
    fn cmp(&self, o: &Self) -> Ordering {
        (o.pos, o.seq).cmp(&(self.pos, self.seq))
    }
}

/// Streaming deduplicator. Feed it the records of a coordinate-sorted file in order with
/// [`push`](Self::push), [`pass`](Self::pass) and [`unplaced`](Self::unplaced), call
/// [`finish`](Self::finish) at the end, and write out [`ready`](Self::ready) after each call.
pub struct Deduper<T: Named> {
    sorted_output: bool,
    track_cover: bool,
    seq: u64,
    tid: i32,
    in_unplaced: bool,
    cur_start: i64,
    /// Reads starting at `cur_start`.
    batch: Vec<Entry<T>>,
    /// Unmerged reverse reads by their 5′ end (alignment end), waiting for every read that
    /// could cover them.
    reverse_pending: BTreeMap<i64, Vec<Entry<T>>>,
    /// Starts of the reads in `reverse_pending` (a multiset): kept reads may still start there.
    pending_starts: BTreeMap<i64, u32>,
    /// End -> smallest start of a merged read with that end, for covering reverse reads.
    merged_ends: BTreeMap<i64, i64>,
    held: BinaryHeap<Held<T>>,
    /// Records to write, in output order. Drain it after every call.
    pub ready: Vec<T>,
    pub counts: Counts,
}

impl<T: Named> Deduper<T> {
    /// `sorted_output`: write records in coordinate order (otherwise in the order they are
    /// decided). `all_merged`: every read is merged (`-m`), so no read can be covered.
    pub fn new(sorted_output: bool, all_merged: bool) -> Self {
        Deduper {
            sorted_output,
            track_cover: !all_merged,
            seq: 0,
            tid: -1,
            in_unplaced: false,
            cur_start: i64::MIN,
            batch: Vec::new(),
            reverse_pending: BTreeMap::new(),
            pending_starts: BTreeMap::new(),
            merged_ends: BTreeMap::new(),
            held: BinaryHeap::new(),
            ready: Vec::new(),
            counts: Counts::default(),
        }
    }

    /// A primary, mapped read on contig `tid` (0-based), to deduplicate.
    pub fn push(&mut self, tid: i32, read: Read<T>) -> Result<(), NotSorted> {
        self.go_to(tid, read.start, read.item.name())?;
        self.seq += 1;
        self.batch.push(Entry {
            seq: self.seq,
            read,
        });
        Ok(())
    }

    /// A record with a position that is written as it is: an unmapped read placed next to its
    /// mate, or a secondary or supplementary alignment. `pos` is 1-based.
    pub fn pass(&mut self, tid: i32, pos: i64, item: T) -> Result<(), NotSorted> {
        self.go_to(tid, pos, item.name())?;
        self.seq += 1;
        let seq = self.seq;
        self.hold(pos, seq, item);
        Ok(())
    }

    /// A record without a contig. These come last in sorted input.
    pub fn unplaced(&mut self, item: T) {
        if !self.in_unplaced {
            self.finish_contig();
            self.in_unplaced = true;
        }
        self.seq += 1;
        self.ready.push(item);
    }

    /// Decide on every read still waiting; everything is in `ready` afterwards.
    pub fn finish(&mut self) {
        self.finish_contig();
    }

    /// Reads waiting for a decision or for their turn in the output.
    pub fn buffered(&self) -> usize {
        self.batch.len()
            + self.reverse_pending.values().map(Vec::len).sum::<usize>()
            + self.held.len()
    }

    fn go_to(&mut self, tid: i32, pos: i64, name: &[u8]) -> Result<(), NotSorted> {
        let name = || String::from_utf8_lossy(name).into_owned();
        if self.in_unplaced {
            return Err(NotSorted(format!(
                "read '{}' has a position but comes after reads without one",
                name()
            )));
        }
        if tid != self.tid {
            if tid < self.tid {
                return Err(NotSorted(format!(
                    "read '{}' is on an earlier contig than the read before it",
                    name()
                )));
            }
            self.finish_contig();
            self.tid = tid;
        } else if pos < self.cur_start {
            return Err(NotSorted(format!(
                "read '{}' starts at {} after a read that starts at {}",
                name(),
                pos,
                self.cur_start
            )));
        }
        if pos != self.cur_start {
            self.close_batch();
            self.advance(pos);
            self.cur_start = pos;
        }
        Ok(())
    }

    fn hold(&mut self, pos: i64, seq: u64, item: T) {
        if self.sorted_output {
            self.held.push(Held { pos, seq, item });
        } else {
            self.ready.push(item);
        }
    }

    fn keep(&mut self, e: Entry<T>) {
        self.hold(e.read.start, e.seq, e.read.item);
    }

    /// The better of the best read so far and `e`; the other one is removed.
    fn better(&mut self, best: Option<Entry<T>>, e: Entry<T>) -> Option<Entry<T>> {
        match best {
            None => Some(e),
            Some(b) => {
                if best_first(&e, &b) == Ordering::Less {
                    self.counts.remove(b.read.kind);
                    Some(e)
                } else {
                    self.counts.remove(e.read.kind);
                    Some(b)
                }
            }
        }
    }

    /// Every read starting at `cur_start` has arrived: decide on the merged and forward reads,
    /// and put the reverse unmerged reads aside until their end has been passed.
    fn close_batch(&mut self) {
        if self.batch.is_empty() {
            return;
        }
        let start = self.cur_start;
        let mut merged = Vec::new();
        let mut forward = Vec::new();
        for e in std::mem::take(&mut self.batch) {
            if e.read.kind == Kind::Merged {
                merged.push(e);
            } else if e.read.reverse {
                *self.pending_starts.entry(start).or_default() += 1;
                self.reverse_pending.entry(e.read.end).or_default().push(e);
            } else {
                forward.push(e);
            }
        }

        let mut longest_merged_end = i64::MIN;
        if !merged.is_empty() {
            merged.sort_unstable_by(|a, b| {
                (a.read.end, a.read.reverse)
                    .cmp(&(b.read.end, b.read.reverse))
                    .then_with(|| best_first(a, b))
            });
            if self.track_cover {
                for e in &merged {
                    longest_merged_end = longest_merged_end.max(e.read.end);
                    // earlier batches started further left: keep their start
                    self.merged_ends.entry(e.read.end).or_insert(start);
                }
            }
            let mut it = merged.into_iter().peekable();
            while let Some(best) = it.next() {
                let mut size = 1;
                while let Some(dup) = it
                    .next_if(|n| (n.read.end, n.read.reverse) == (best.read.end, best.read.reverse))
                {
                    size += 1;
                    self.counts.remove(dup.read.kind);
                }
                *self.counts.group_sizes.entry(size).or_default() += 1;
                self.keep(best);
            }
        }

        // Forward unmerged reads: all have their 5′ end at `start` and the same strand.
        let mut best = None;
        for e in forward {
            if longest_merged_end >= e.read.end {
                self.counts.remove(e.read.kind);
            } else {
                best = self.better(best, e);
            }
        }
        if let Some(b) = best {
            self.keep(b);
        }
    }

    /// Every read starting before `upto` has arrived (and its batch is closed): decide on the
    /// reverse unmerged reads that end before `upto`, then write what can no longer move.
    fn advance(&mut self, upto: i64) {
        while let Some(group) = self.reverse_pending.first_entry() {
            let end = *group.key();
            if end >= upto {
                break;
            }
            let reads = group.remove();
            let longest_start = self.merged_ends.get(&end).copied().unwrap_or(i64::MAX);
            let mut best = None;
            for e in reads {
                if let Some(n) = self.pending_starts.get_mut(&e.read.start) {
                    *n -= 1;
                    if *n == 0 {
                        self.pending_starts.remove(&e.read.start);
                    }
                }
                if longest_start <= e.read.start {
                    self.counts.remove(e.read.kind);
                } else {
                    best = self.better(best, e);
                }
            }
            if let Some(b) = best {
                self.keep(b);
            }
        }
        // later reverse reads end at or after `upto`: these merged reads cannot cover them
        while let Some(m) = self.merged_ends.first_entry() {
            if *m.key() >= upto {
                break;
            }
            m.remove();
        }
        let mut watermark = upto;
        if let Some((&s, _)) = self.pending_starts.first_key_value() {
            watermark = watermark.min(s);
        }
        self.release(watermark);
    }

    /// Write the held records that start before `watermark`.
    fn release(&mut self, watermark: i64) {
        while self.held.peek().is_some_and(|h| h.pos < watermark) {
            let h = self.held.pop().expect("peeked");
            self.ready.push(h.item);
        }
    }

    fn finish_contig(&mut self) {
        self.close_batch();
        self.advance(i64::MAX);
        self.release(i64::MAX);
        self.merged_ends.clear();
        self.cur_start = i64::MIN;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// (name, start, end, reverse, quality per base)
    type R = (&'static str, i64, i64, bool, i64);

    fn run(reads: &[R], all_merged: bool) -> (Vec<String>, Counts) {
        let mut d = Deduper::new(true, all_merged);
        let mut out = Vec::new();
        for &(name, start, end, reverse, q) in reads {
            let kind = Kind::from_name(name.as_bytes(), all_merged).unwrap();
            let score = (q + 33) * (end - start + 1);
            d.push(
                0,
                Read {
                    start,
                    end,
                    reverse,
                    kind,
                    score,
                    item: name.to_string(),
                },
            )
            .unwrap();
            out.append(&mut d.ready);
        }
        d.finish();
        out.append(&mut d.ready);
        (out, d.counts)
    }

    fn kept(reads: &[R], all_merged: bool) -> Vec<String> {
        let mut k = run(reads, all_merged).0;
        k.sort();
        k
    }

    #[test]
    fn merged_reads_on_opposite_strands_are_different_molecules() {
        // DeDup issue #18
        let reads = [
            ("M_fwd1", 100, 149, false, 30),
            ("M_fwd2", 100, 149, false, 20),
            ("M_rev1", 100, 149, true, 30),
        ];
        assert_eq!(kept(&reads, false), ["M_fwd1", "M_rev1"]);
        assert_eq!(kept(&reads, true), ["M_fwd1", "M_rev1"]);
    }

    #[test]
    fn an_unmerged_read_does_not_join_two_merged_groups() {
        // DeDup issue #19: F_read is covered by both merged reads, which differ in their end.
        let reads = [
            ("M_read1", 100, 160, false, 30),
            ("F_read", 100, 130, false, 40),
            ("M_read2", 100, 150, false, 30),
        ];
        assert_eq!(kept(&reads, false), ["M_read1", "M_read2"]);
    }

    #[test]
    fn forward_unmerged_read_is_covered_only_by_a_merged_read_at_least_as_long() {
        let reads = [
            ("M_short", 100, 120, true, 30),
            ("F_long", 100, 130, false, 30),
        ];
        assert_eq!(kept(&reads, false), ["F_long", "M_short"]);
        let reads = [
            ("M_long", 100, 130, true, 30),
            ("F_short", 100, 120, false, 40),
        ];
        assert_eq!(kept(&reads, false), ["M_long"]);
    }

    #[test]
    fn reverse_unmerged_read_is_covered_by_a_merged_read_with_its_end() {
        let reads = [
            ("M_long", 90, 150, false, 30),
            ("R_rev", 120, 150, true, 40),
            ("F_rev", 125, 150, true, 40),
        ];
        assert_eq!(kept(&reads, false), ["M_long"]);
        // the merged read starts after the unmerged read: not covered
        let reads = [
            ("R_rev", 120, 150, true, 40),
            ("M_short", 130, 150, false, 30),
        ];
        assert_eq!(kept(&reads, false), ["M_short", "R_rev"]);
    }

    #[test]
    fn unmerged_reads_group_by_five_prime_end_and_strand() {
        let reads = [
            ("F_a", 100, 140, false, 30),
            ("R_b", 100, 140, false, 31), // same 5′ end and strand as F_a, F_ or R_: better
            ("F_e", 100, 150, true, 30),  // 5′ end 150, reverse: longest, so best
            ("F_c", 101, 150, true, 30),
            ("R_d", 110, 150, true, 30),
        ];
        assert_eq!(kept(&reads, false), ["F_e", "R_b"]);
    }

    #[test]
    fn ties_go_to_the_smallest_name() {
        let reads = [
            ("M_b", 100, 120, false, 30),
            ("M_a", 100, 120, false, 30),
            ("M_c", 100, 120, false, 30),
        ];
        assert_eq!(kept(&reads, false), ["M_a"]);
        let reads = [
            ("R_z", 100, 120, true, 30),
            ("F_y", 101, 121, true, 30),
            ("F_x", 101, 121, true, 30),
        ];
        assert_eq!(kept(&reads, false), ["F_x", "R_z"]);
    }

    #[test]
    fn counts_and_group_sizes() {
        let reads = [
            ("M_1", 100, 120, false, 30),
            ("M_2", 100, 120, false, 30),
            ("M_3", 100, 120, false, 30),
            ("M_4", 100, 125, false, 30),
            ("F_5", 100, 110, false, 30),
            ("R_6", 105, 125, true, 30),
            ("R_7", 106, 140, true, 30),
            ("F_8", 107, 140, true, 30),
        ];
        let (_, c) = run(&reads, false);
        // M_2, M_3 duplicates; F_5 and R_6 covered by M_4; F_8 duplicate of R_7
        assert_eq!(
            (c.removed_merged, c.removed_forward, c.removed_reverse),
            (2, 2, 1)
        );
        assert_eq!(c.group_sizes, BTreeMap::from([(1, 1), (3, 1)]));
    }

    #[test]
    fn output_is_sorted_although_reverse_reads_are_decided_late() {
        let reads = [
            ("R_late", 100, 200, true, 30),
            ("M_a", 101, 120, false, 30),
            ("M_b", 150, 170, false, 30),
            ("M_c", 201, 230, false, 30),
        ];
        let (out, _) = run(&reads, false);
        assert_eq!(out, ["R_late", "M_a", "M_b", "M_c"]);
    }

    #[test]
    fn unsorted_input_is_refused() {
        let mut d = Deduper::new(true, false);
        let r = |start| Read {
            start,
            end: start + 10,
            reverse: false,
            kind: Kind::Merged,
            score: 1,
            item: "M_x".to_string(),
        };
        d.push(0, r(100)).unwrap();
        assert!(d.push(0, r(99)).is_err());
        let mut d = Deduper::new(true, false);
        d.push(1, r(100)).unwrap();
        assert!(d.push(0, r(200)).is_err());
        let mut d = Deduper::new(true, false);
        d.unplaced("M_u".to_string());
        assert!(d.push(0, r(1)).is_err());
    }

    #[test]
    fn read_type_from_flags() {
        // no 0x1: a merged read, or a single-end read, on either strand
        assert_eq!(Kind::from_flags(0), Kind::Merged);
        assert_eq!(Kind::from_flags(16), Kind::Merged);
        // 0x1 with 0x40 or 0x80: read 1 or read 2, whether or not the pair is proper
        assert_eq!(Kind::from_flags(1 | 0x40), Kind::Forward);
        assert_eq!(Kind::from_flags(1 | 2 | 32 | 0x40), Kind::Forward);
        assert_eq!(Kind::from_flags(1 | 2 | 16 | 0x80), Kind::Reverse);
        // mate unmapped (0x8): still an unmerged read
        assert_eq!(Kind::from_flags(1 | 8 | 0x40), Kind::Forward);
        assert_eq!(Kind::from_flags(1 | 8 | 16 | 0x80), Kind::Reverse);
        // 0x1 without a clear read 1 or read 2: unmerged, counted as read 1
        assert_eq!(Kind::from_flags(1), Kind::Forward);
        assert_eq!(Kind::from_flags(1 | 0x40 | 0x80), Kind::Forward);
        // 0x40 or 0x80 without 0x1 do not make a read unmerged
        assert_eq!(Kind::from_flags(0x40), Kind::Merged);
    }

    #[test]
    fn a_name_prefix_decides_only_without_flag_0x1() {
        // without 0x1 the flags cannot tell merged from unmerged: the prefix decides. EAGER maps
        // merged and unmerged reads together as single-end reads, without 0x1.
        assert_eq!(Kind::of(b"F_read", 0, false), Kind::Forward);
        assert_eq!(Kind::of(b"R_read", 16, false), Kind::Reverse);
        assert_eq!(Kind::of(b"M_read", 0, false), Kind::Merged);
        assert_eq!(Kind::of(b"read", 0, false), Kind::Merged);
        assert_eq!(Kind::of(b"read", 16, false), Kind::Merged);
        // only the first two characters count
        assert_eq!(Kind::of(b"FX_read", 0, false), Kind::Merged);
        assert_eq!(Kind::of(b"F", 0, false), Kind::Merged);
        // with 0x1 the flags decide, whatever the name
        assert_eq!(Kind::of(b"read", 1 | 0x40, false), Kind::Forward);
        assert_eq!(Kind::of(b"read", 1 | 0x80, false), Kind::Reverse);
        assert_eq!(Kind::of(b"F_read", 1 | 0x80, false), Kind::Reverse);
        assert_eq!(Kind::of(b"M_read", 1 | 0x40, false), Kind::Forward);
        // -m: every read is merged
        assert_eq!(Kind::of(b"F_read", 0, true), Kind::Merged);
        assert_eq!(Kind::of(b"read", 1 | 0x80, true), Kind::Merged);
    }

    #[test]
    fn unprefixed_reads_get_their_type_from_the_flags() {
        // (name, flags, start, end, quality per base); reverse strand from flag 0x10
        let reads: [(&str, u16, i64, i64, i64); 8] = [
            ("mol", 0, 100, 159, 30),
            ("frag", 1 | 0x40, 100, 139, 40), // read 1, covered by mol
            ("pairA/1", 1 | 2 | 32 | 0x40, 300, 339, 40),
            ("pairB/1", 1 | 2 | 32 | 0x40, 300, 339, 20), // same 5' end as pairA/1
            ("pairA/2", 1 | 2 | 16 | 0x80, 340, 379, 40),
            ("pairB/2", 1 | 2 | 16 | 0x80, 345, 379, 40), // same 5' end (379) as pairA/2
            ("se1", 16, 700, 739, 40),                    // single-end: merged
            ("se2", 16, 700, 739, 20),
        ];
        let mut d = Deduper::new(true, false);
        let mut out = Vec::new();
        for &(name, flags, start, end, q) in &reads {
            let read = Read {
                start,
                end,
                reverse: flags & 16 != 0,
                kind: Kind::of(name.as_bytes(), flags, false),
                score: (q + 33) * (end - start + 1),
                item: name.to_string(),
            };
            d.push(0, read).unwrap();
            out.append(&mut d.ready);
        }
        d.finish();
        out.append(&mut d.ready);
        out.sort();
        assert_eq!(out, ["mol", "pairA/1", "pairA/2", "se1"]);
        let c = d.counts;
        assert_eq!(
            (c.removed_merged, c.removed_forward, c.removed_reverse),
            (1, 2, 1)
        );
    }

    #[test]
    fn quality_scores() {
        assert_eq!(quality_score(&[30, 30]), 126);
        assert_eq!(quality_score(&[]), 42);
        assert_eq!(quality_score(&[0xff, 0xff]), 42);
    }
}
