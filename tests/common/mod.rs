//! A brute-force model of the duplicate rules and a generator of small random inputs with
//! dense collisions, ported from DeDup's ReferenceModelTest.
#![allow(dead_code)]

use std::collections::HashMap;

/// splitmix64: small, deterministic, good enough for test inputs.
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed)
    }
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    pub fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    pub fn pick<T: Copy>(&mut self, items: &[T]) -> T {
        items[self.below(items.len() as u64) as usize]
    }
}

#[derive(Clone, Debug)]
pub struct TestRead {
    pub name: String,
    /// -1: no contig (unplaced unmapped read)
    pub contig: i32,
    pub start: i64,
    pub length: i64,
    pub flag: u16,
    /// the same Phred quality on every base
    pub quality: i64,
}

impl TestRead {
    pub fn end(&self) -> i64 {
        self.start + self.length - 1
    }
    pub fn reverse(&self) -> bool {
        self.flag & 16 != 0
    }
    pub fn merged(&self, all_merged: bool) -> bool {
        all_merged || self.name.starts_with("M_")
    }
    /// Primary and mapped: deduplicated. Everything else is passed through.
    pub fn deduplicated(&self) -> bool {
        self.contig >= 0 && self.flag & (4 | 256 | 2048) == 0
    }
    pub fn score(&self) -> i64 {
        (self.quality + 33) * self.length
    }
    pub fn sam(&self) -> String {
        if self.contig < 0 {
            return format!("{}\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII", self.name);
        }
        let q = char::from((self.quality + 33) as u8).to_string();
        let (mapq, cigar) = if self.flag & 4 != 0 {
            ("0".to_string(), "*".to_string())
        } else {
            ("37".to_string(), format!("{}M", self.length))
        };
        format!(
            "{}\t{}\tc{}\t{}\t{}\t{}\t*\t0\t0\t{}\t{}",
            self.name,
            self.flag,
            self.contig,
            self.start,
            mapq,
            cigar,
            "A".repeat(self.length as usize),
            q.repeat(self.length as usize)
        )
    }
}

pub const SAM_HEADER: &str =
    "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c0\tLN:1000\n@SQ\tSN:c1\tLN:1000\n";

pub fn sam(reads: &[TestRead]) -> String {
    let mut s = SAM_HEADER.to_string();
    for r in reads {
        s.push_str(&r.sam());
        s.push('\n');
    }
    s
}

fn keep_best(groups: HashMap<(i32, i64, i64, bool), Vec<&TestRead>>, kept: &mut Vec<String>) {
    for mut g in groups.into_values() {
        g.sort_by(|a, b| b.score().cmp(&a.score()).then_with(|| a.name.cmp(&b.name)));
        kept.push(g[0].name.clone());
    }
}

/// The names that should be kept, sorted, by brute force over all pairs.
pub fn model(reads: &[TestRead], all_merged: bool) -> Vec<String> {
    let mut kept = Vec::new();
    let mut merged = Vec::new();
    let mut unmerged = Vec::new();
    for r in reads {
        if !r.deduplicated() {
            kept.push(r.name.clone());
        } else if r.merged(all_merged) {
            merged.push(r);
        } else {
            unmerged.push(r);
        }
    }
    let mut groups: HashMap<_, Vec<&TestRead>> = HashMap::new();
    for m in &merged {
        groups
            .entry((m.contig, m.start, m.end(), m.reverse()))
            .or_default()
            .push(m);
    }
    keep_best(groups, &mut kept);
    let mut groups: HashMap<_, Vec<&TestRead>> = HashMap::new();
    for u in &unmerged {
        let covered = merged.iter().any(|m| {
            m.contig == u.contig
                && if u.reverse() {
                    m.end() == u.end() && m.start <= u.start
                } else {
                    m.start == u.start && m.end() >= u.end()
                }
        });
        if !covered {
            let five_prime = if u.reverse() { u.end() } else { u.start };
            groups
                .entry((u.contig, five_prime, 0, u.reverse()))
                .or_default()
                .push(u);
        }
    }
    keep_best(groups, &mut kept);
    kept.sort();
    kept
}

/// Shape of the random inputs.
#[derive(Clone, Copy)]
pub struct Shape {
    /// starts are drawn from 100 .. 100 + span
    pub span: u64,
    pub lengths: &'static [i64],
    pub max_reads_per_contig: u64,
}

/// DeDup's ReferenceModelTest: few positions, lengths and qualities, so every rule and tie occurs.
pub const DENSE: Shape = Shape {
    span: 13,
    lengths: &[4, 5, 6, 8, 10],
    max_reads_per_contig: 40,
};
/// Longer reads over more positions: reverse reads wait over many other reads.
pub const SPREAD: Shape = Shape {
    span: 80,
    lengths: &[4, 10, 25, 40, 41, 60],
    max_reads_per_contig: 80,
};

pub fn random_case(rng: &mut Rng, all_merged: bool, shape: Shape) -> Vec<TestRead> {
    let mut reads = Vec::new();
    let mut id = 0;
    let contigs = 1 + rng.below(2) as i32;
    for contig in 0..contigs {
        let mut on_contig = Vec::new();
        let n = 1 + rng.below(shape.max_reads_per_contig);
        for _ in 0..n {
            let mut flag = if rng.below(2) == 0 { 16 } else { 0 };
            if rng.below(20) == 0 {
                flag |= rng.pick(&[4u16, 256, 512, 2048]);
            }
            let prefix = if all_merged {
                "read".to_string()
            } else {
                format!("{}_", rng.pick(&['M', 'M', 'M', 'F', 'R']))
            };
            on_contig.push(TestRead {
                name: format!("{prefix}{id}"),
                contig,
                start: 100 + rng.below(shape.span) as i64,
                length: rng.pick(shape.lengths),
                flag,
                quality: rng.pick(&[30, 31, 35, 40]),
            });
            id += 1;
        }
        on_contig.sort_by_key(|r| r.start);
        reads.extend(on_contig);
    }
    if rng.below(5) == 0 {
        reads.push(TestRead {
            name: format!("{}unmapped{id}", if all_merged { "read" } else { "M_" }),
            contig: -1,
            start: 0,
            length: 4,
            flag: 4,
            quality: 40,
        });
    }
    reads
}

/// Checks that the output order is coordinate order, unplaced reads last; returns the names, sorted.
pub fn check_sorted(out: &[(String, i32, i64)]) -> Vec<String> {
    let mut last = (0i32, i64::MIN);
    let mut unplaced = false;
    for (name, contig, pos) in out {
        if *contig < 0 {
            unplaced = true;
            continue;
        }
        assert!(!unplaced, "{name} is placed but comes after unplaced reads");
        assert!((*contig, *pos) >= last, "output is not sorted at {name}");
        last = (*contig, *pos);
    }
    let mut names: Vec<String> = out.iter().map(|o| o.0.clone()).collect();
    names.sort();
    names
}
