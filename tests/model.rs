//! The streaming deduplicator against the brute-force model, on many random inputs.

mod common;

use common::{check_sorted, model, random_case, Rng, Shape, DENSE, SPREAD};
use dedup_rs::dedup::{Deduper, Kind, Read};

fn dedup(reads: &[common::TestRead], all_merged: bool) -> Vec<(String, i32, i64)> {
    let mut d = Deduper::new(true, all_merged);
    let mut out = Vec::new();
    let pos: std::collections::HashMap<&str, (i32, i64)> = reads
        .iter()
        .map(|r| (r.name.as_str(), (r.contig, r.start)))
        .collect();
    let mut drain = |d: &mut Deduper<String>| {
        for name in d.ready.drain(..) {
            let (c, p) = pos[name.as_str()];
            out.push((name, c, p));
        }
    };
    for r in reads {
        if r.contig < 0 {
            d.unplaced(r.name.clone());
        } else if !r.deduplicated() {
            d.pass(r.contig, r.start, r.name.clone()).unwrap();
        } else {
            let read = Read {
                start: r.start,
                end: r.end(),
                reverse: r.reverse(),
                kind: Kind::from_name(r.name.as_bytes(), all_merged).unwrap(),
                score: r.score(),
                item: r.name.clone(),
            };
            d.push(r.contig, read).unwrap();
        }
        drain(&mut d);
    }
    d.finish();
    drain(&mut d);
    assert_eq!(d.buffered(), 0);
    out
}

fn compare(all_merged: bool, shape: Shape, seed: u64, cases: usize) {
    let mut rng = Rng::new(seed);
    for i in 0..cases {
        let reads = random_case(&mut rng, all_merged, shape);
        let expected = model(&reads, all_merged);
        let actual = check_sorted(&dedup(&reads, all_merged));
        if expected != actual {
            let input: Vec<String> = reads.iter().map(|r| r.sam()).collect();
            panic!(
                "case {i} (-m: {all_merged}): expected {expected:?}, got {actual:?}; input:\n{}",
                input.join("\n")
            );
        }
    }
}

#[test]
fn prefixed_reads_match_the_model() {
    compare(false, DENSE, 19, 20_000);
}

#[test]
fn all_reads_as_merged_match_the_model() {
    compare(true, DENSE, 18, 20_000);
}

#[test]
fn prefixed_reads_spread_out_match_the_model() {
    compare(false, SPREAD, 7, 10_000);
}

#[test]
fn all_reads_as_merged_spread_out_match_the_model() {
    compare(true, SPREAD, 8, 10_000);
}
