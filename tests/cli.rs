//! The command line: piped mode, output files, headers and errors.

mod common;

use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Output, Stdio};

use common::{check_sorted, model, random_case, Rng, DENSE, SPREAD};

fn bin() -> Command {
    Command::new(env!("CARGO_BIN_EXE_dedup-rs"))
}

fn data(p: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(p)
}

fn temp_dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("dedup-rs-cli-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    d
}

fn piped(sam: &str, args: &[&str]) -> Output {
    let mut child = bin()
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(sam.as_bytes())
        .unwrap();
    child.wait_with_output().unwrap()
}

/// (name, contig index or -1, position) of each record of SAM text.
fn records(sam: &str) -> Vec<(String, i32, i64)> {
    sam.lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let contig = match f[2] {
                "*" => -1,
                c => c.trim_start_matches(['c', 'h', 'r']).parse().unwrap(),
            };
            (f[0].to_string(), contig, f[3].parse().unwrap())
        })
        .collect()
}

#[test]
fn piped_mode_matches_the_model() {
    for (all_merged, shape, seed) in [(false, DENSE, 1), (true, DENSE, 2), (false, SPREAD, 3)] {
        let mut rng = Rng::new(seed);
        for i in 0..150 {
            let reads = random_case(&mut rng, all_merged, shape);
            let out = piped(&common::sam(&reads), if all_merged { &["-m"] } else { &[] });
            assert!(
                out.status.success(),
                "{}",
                String::from_utf8_lossy(&out.stderr)
            );
            let kept = check_sorted(&records(&String::from_utf8(out.stdout).unwrap()));
            assert_eq!(
                kept,
                model(&reads, all_merged),
                "case {i} (-m: {all_merged})"
            );
        }
    }
}

#[test]
fn piped_mode_writes_sam_with_a_header_and_the_summary_to_stderr() {
    let sam = fs::read_to_string(data("tests/cases/issue18_opposite_strand_merged.sam")).unwrap();
    let out = piped(&sam, &[]);
    assert!(out.status.success());
    let stdout = String::from_utf8(out.stdout).unwrap();
    assert!(
        stdout.starts_with("@HD\tVN:1.6\tSO:coordinate\n"),
        "{stdout}"
    );
    assert!(
        stdout.contains("@PG\tID:dedup-rs\tPN:dedup-rs\t"),
        "{stdout}"
    );
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(stderr.contains("Total removed: 1\n"), "{stderr}");

    let out = piped(&sam, &["-u"]);
    assert!(String::from_utf8(out.stdout)
        .unwrap()
        .starts_with("@HD\tVN:1.6\tSO:unsorted\n"));
}

#[test]
fn an_existing_pg_id_is_not_reused() {
    let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c0\tLN:100\n@PG\tID:dedup-rs\tPN:dedup-rs\n";
    let out = String::from_utf8(piped(sam, &[]).stdout).unwrap();
    assert!(
        out.contains("@PG\tID:dedup-rs.1\tPN:dedup-rs\tPP:dedup-rs\t"),
        "{out}"
    );
}

#[test]
fn output_files_are_named_after_the_input() {
    let dir = temp_dir("names");
    let input = dir.join("in");
    fs::create_dir_all(&input).unwrap();
    fs::copy(
        data("tests/data/java/stack_test.bam"),
        input.join("sample.sorted.bam"),
    )
    .unwrap();
    let out_dir = dir.join("new/out"); // created with its parent
    let out = bin()
        .arg("-i")
        .arg(input.join("sample.sorted.bam"))
        .arg("-o")
        .arg(&out_dir)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let mut names: Vec<String> = fs::read_dir(&out_dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    assert_eq!(
        names,
        [
            "sample.sorted.dedup.json",
            "sample.sorted.hist",
            "sample.sorted.log",
            "sample.sorted_rmdup.bam"
        ]
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cram_input_gives_cram_output() {
    for v in ["reads_v30", "reads_v31"] {
        let dir = temp_dir(v);
        let out = bin()
            .arg("-i")
            .arg(data(&format!("tests/data/cram/{v}.cram")))
            .arg("-o")
            .arg(&dir)
            .arg("-r")
            .arg(data("tests/data/cram/ref.fa"))
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let written = fs::read(dir.join(format!("{v}_rmdup.cram"))).unwrap();
        assert_eq!(&written[..4], b"CRAM");
        let _ = fs::remove_dir_all(&dir);
    }
}

fn assert_fails(out: Output, message: &str) {
    assert_eq!(out.status.code(), Some(1));
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(stderr.starts_with("dedup-rs: error: "), "{stderr}");
    assert!(stderr.contains(message), "{stderr}");
}

#[test]
fn cram_without_a_reference_is_refused() {
    let dir = temp_dir("noref");
    let out = bin()
        .arg("-i")
        .arg(data("tests/data/cram/reads_v31.cram"))
        .arg("-o")
        .arg(&dir)
        .output()
        .unwrap();
    assert_fails(
        out,
        "CRAM needs the reference FASTA it was written against: give it with -r/--reference",
    );
    let cram = fs::read(data("tests/data/cram/reads_v31.cram")).unwrap();
    let mut child = bin()
        .stdin(Stdio::piped())
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(&cram).unwrap();
    assert_fails(
        child.wait_with_output().unwrap(),
        "CRAM needs the reference",
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn reads_without_a_prefix_get_their_type_from_the_flags() {
    let sam = fs::read_to_string(data("tests/cases/flags_give_read_type.sam")).unwrap();
    let out = piped(&sam, &[]);
    assert!(out.status.success());
    let kept: Vec<String> = records(&String::from_utf8(out.stdout).unwrap())
        .into_iter()
        .map(|r| r.0)
        .collect();
    assert_eq!(kept, ["mol", "pairA", "pairA", "lone", "mol2", "se1"]);
    let summary = String::from_utf8(out.stderr).unwrap();
    assert!(summary.contains("Merged removed: 1\nForward removed: 3\nReverse removed: 1\n"));
}

#[test]
fn unsorted_input_is_refused() {
    let sam = "@SQ\tSN:c0\tLN:1000\nM_a\t0\tc0\t200\t37\t4M\t*\t0\t0\tAAAA\tIIII\nM_b\t0\tc0\t100\t37\t4M\t*\t0\t0\tAAAA\tIIII\n";
    assert_fails(
        piped(sam, &[]),
        "the input is not sorted by coordinate: read 'M_b' starts at 100",
    );
}

#[test]
fn input_without_output_folder_is_refused() {
    let out = bin()
        .arg("-i")
        .arg(data("tests/data/java/stack_test.bam"))
        .output()
        .unwrap();
    assert_fails(out, "the output folder has to be given with -o/--output");
}

#[test]
fn missing_input_is_reported() {
    let dir = temp_dir("missing");
    let out = bin()
        .arg("-i")
        .arg(dir.join("nope.bam"))
        .arg("-o")
        .arg(&dir)
        .output()
        .unwrap();
    assert_fails(out, "cannot open the input");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn version() {
    let out = bin().arg("-v").output().unwrap();
    assert!(out.status.success());
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        format!("dedup-rs {}\n", env!("CARGO_PKG_VERSION"))
    );
}
