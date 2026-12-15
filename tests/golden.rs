//! dedup-rs against DeDup 0.13.0 (Java): the same kept records, log, histogram and JSON metrics
//! on every test input, with and without -m. The golden outputs come from tests/golden/make.sh.
//!
//! Where dedup-rs differs from DeDup on purpose, tests/expected/<base>/<mode> holds the expected
//! output instead, in the same layout. DeDup refuses reads without a M_/F_/R_ prefix; dedup-rs
//! takes their type from the SAM flags.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use rust_htslib::bam::{self, Read};

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn find_input(base: &str) -> PathBuf {
    let candidates = [
        format!("tests/data/java/{base}.bam"),
        format!("tests/cases/{base}.sam"),
        format!("tests/data/cram/{base}.bam"),
        format!("tests/data/cram/{base}.cram"),
    ];
    candidates
        .iter()
        .map(|c| root().join(c))
        .find(|p| p.exists())
        .unwrap_or_else(|| panic!("no input for golden output {base}"))
}

/// name, flag, contig, position, MAPQ and CIGAR of each record, sorted as `LC_ALL=C sort` does.
fn kept_records(path: &Path, reference: &Path) -> String {
    let mut reader = bam::Reader::from_path(path).unwrap();
    if path.extension().is_some_and(|e| e == "cram") {
        reader.set_reference(reference).unwrap();
    }
    let header = reader.header().clone();
    let mut lines: Vec<String> = reader
        .records()
        .map(|r| {
            let r = r.unwrap();
            let contig = if r.tid() < 0 {
                "*".to_string()
            } else {
                String::from_utf8_lossy(header.tid2name(r.tid() as u32)).into_owned()
            };
            let cigar = r.cigar().to_string();
            format!(
                "{}\t{}\t{}\t{}\t{}\t{}\n",
                String::from_utf8_lossy(r.qname()),
                r.flags(),
                contig,
                r.pos() + 1,
                r.mapq(),
                if cigar.is_empty() {
                    "*".to_string()
                } else {
                    cigar
                }
            )
        })
        .collect();
    lines.sort();
    lines.concat()
}

fn json(path: &Path) -> serde_json::Value {
    serde_json::from_str(&fs::read_to_string(path).unwrap()).unwrap()
}

fn check(base: &str, mode: &str) -> Result<(), String> {
    let expected = root().join("tests/expected").join(base).join(mode);
    let golden = if expected.is_dir() {
        expected
    } else {
        root().join("tests/golden").join(base).join(mode)
    };
    let input = find_input(base);
    let reference = root().join("tests/data/cram/ref.fa");
    let out = std::env::temp_dir().join(format!(
        "dedup-rs-golden-{}-{base}-{mode}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&out);
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_dedup-rs"));
    cmd.arg("-i").arg(&input).arg("-o").arg(&out);
    if mode == "merged" {
        cmd.arg("-m");
    }
    if input.extension().is_some_and(|e| e == "cram") {
        cmd.arg("-r").arg(&reference);
    }
    let result = cmd.output().unwrap();
    let r = (|| {
        if golden.join("error").exists() {
            return if result.status.success() {
                Err("DeDup fails on this input, dedup-rs does not".to_string())
            } else {
                Ok(())
            };
        }
        if !result.status.success() {
            return Err(format!(
                "failed: {}",
                String::from_utf8_lossy(&result.stderr)
            ));
        }
        let ext = if input.extension().is_some_and(|e| e == "cram") {
            "cram"
        } else {
            "bam"
        };
        let kept = kept_records(&out.join(format!("{base}_rmdup.{ext}")), &reference);
        let expected = fs::read_to_string(golden.join("kept.tsv")).unwrap();
        if kept != expected {
            return Err(format!(
                "kept records differ\nDeDup:\n{expected}dedup-rs:\n{kept}"
            ));
        }
        for ext in ["log", "hist"] {
            let a = fs::read_to_string(out.join(format!("{base}.{ext}"))).unwrap();
            let e = fs::read_to_string(golden.join(format!("{base}.{ext}"))).unwrap();
            if a != e {
                return Err(format!(".{ext} differs\nDeDup:\n{e}\ndedup-rs:\n{a}"));
            }
        }
        let a = json(&out.join(format!("{base}.dedup.json")));
        let e = json(&golden.join(format!("{base}.dedup.json")));
        if a["metrics"] != e["metrics"]
            || a["metadata"]["sample_name"] != e["metadata"]["sample_name"]
        {
            return Err(format!(
                ".dedup.json differs\nDeDup:\n{e:#}\ndedup-rs:\n{a:#}"
            ));
        }
        Ok(())
    })();
    let _ = fs::remove_dir_all(&out);
    r
}

#[test]
fn same_results_as_dedup_0_13_0() {
    let mut cases = 0;
    let mut failures = Vec::new();
    let mut bases: Vec<_> = ["tests/golden", "tests/expected"]
        .iter()
        .flat_map(|d| fs::read_dir(root().join(d)).unwrap())
        .filter_map(|e| e.ok())
        .filter(|e| e.path().is_dir())
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .collect();
    bases.sort();
    bases.dedup();
    for base in &bases {
        for mode in ["prefix", "merged"] {
            cases += 1;
            if let Err(e) = check(base, mode) {
                failures.push(format!("== {base} ({mode}): {e}"));
            }
        }
    }
    assert!(cases >= 50, "only {cases} golden cases found");
    assert!(
        failures.is_empty(),
        "{} of {cases} cases differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
