//! dedup-rs: merged-read aware PCR duplicate removal for ancient DNA.
//!
//! The command line follows DeDup 0.13.0: `-i` input, `-o` output folder, `-m`, `-u`, `-r`.
//! Without `-i`, SAM, BAM or CRAM is read from stdin and SAM is written to stdout.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{ArgAction, Parser};
use rust_htslib::bam::{self, Read as _, Record};
use rust_htslib::htslib;
use rust_htslib::tpool::ThreadPool;

use dedup_rs::dedup::{quality_score, Deduper, Kind, Read};
use dedup_rs::report::Summary;

const NAME: &str = "dedup-rs";
const VERSION: &str = env!("CARGO_PKG_VERSION");

#[derive(Parser, Debug)]
#[command(
    name = NAME,
    version,
    disable_version_flag = true,
    about = "Merged-read aware PCR duplicate removal for ancient DNA (a Rust port of DeDup)",
    after_help = "Without --input, SAM, BAM or CRAM is read from stdin and SAM is written to stdout; \
                  the summary goes to stderr.\n\
                  With --input, the output folder gets <name>_rmdup.bam (or .cram for CRAM input), \
                  <name>.log, <name>.hist and <name>.dedup.json, where <name> is the input file name \
                  without its extension."
)]
struct Args {
    /// Coordinate-sorted SAM, BAM or CRAM file [default: stdin]
    #[arg(short, long, value_name = "FILE")]
    input: Option<PathBuf>,

    /// Output folder; created if needed. Required with --input
    #[arg(short, long, value_name = "DIR")]
    output: Option<PathBuf>,

    /// Every read is merged: read names are not checked for M_/F_/R_ prefixes, and reads with
    /// the same start, end and strand are duplicates
    #[arg(short, long)]
    merged: bool,

    /// Do not sort the output: reads are written in the order they are decided
    #[arg(short, long)]
    unsorted: bool,

    /// Reference FASTA (with a .fai index) for CRAM input. CRAM input gives CRAM output
    #[arg(short, long, value_name = "FASTA")]
    reference: Option<PathBuf>,

    /// Threads for BAM/CRAM compression and decompression, beside the main thread
    #[arg(short = '@', long, value_name = "N", default_value_t = 1)]
    threads: u32,

    /// Print the version
    #[arg(short = 'v', long, action = ArgAction::Version)]
    version: Option<bool>,
}

/// 1-based inclusive end, as htsjdk computes it: start + reference length - 1. A mapped read
/// without CIGAR operations that consume the reference ends one before its start.
fn alignment_end(rec: &Record) -> i64 {
    let ref_len: i64 = rec
        .raw_cigar()
        .iter()
        .filter(|&&c| matches!(c & 0xf, 0 | 2 | 3 | 7 | 8)) // M D N = X
        .map(|&c| i64::from(c >> 4))
        .sum();
    rec.pos() + ref_len
}

fn is_cram(reader: &bam::Reader) -> bool {
    // SAFETY: the htsFile pointer is valid while the reader lives.
    unsafe { (*reader.htsfile()).format.format == htslib::htsExactFormat_cram }
}

const NEEDS_REFERENCE: &str =
    "CRAM needs the reference FASTA it was written against: give it with -r/--reference";

/// The input header with the sort order set and a @PG line added.
fn output_header(input: &bam::HeaderView, sorted: bool) -> bam::Header {
    let text = String::from_utf8_lossy(input.as_bytes());
    let mut lines: Vec<String> = text
        .lines()
        .filter(|l| !l.is_empty())
        .map(String::from)
        .collect();
    let so = if sorted {
        "SO:coordinate"
    } else {
        "SO:unsorted"
    };
    match lines.first_mut() {
        Some(hd) if hd.starts_with("@HD") => {
            let mut fields: Vec<&str> = hd.split('\t').filter(|f| !f.starts_with("SO:")).collect();
            fields.insert(fields.len().min(2), so);
            *hd = fields.join("\t");
        }
        _ => lines.insert(0, format!("@HD\tVN:1.6\t{so}")),
    }
    let pg_ids: Vec<String> = lines
        .iter()
        .filter(|l| l.starts_with("@PG"))
        .filter_map(|l| {
            l.split('\t')
                .find_map(|f| f.strip_prefix("ID:"))
                .map(String::from)
        })
        .collect();
    let mut id = NAME.to_string();
    let mut n = 1;
    while pg_ids.contains(&id) {
        id = format!("{NAME}.{n}");
        n += 1;
    }
    let mut pg = format!("@PG\tID:{id}\tPN:{NAME}");
    if let Some(pp) = pg_ids.last() {
        pg.push_str(&format!("\tPP:{pp}"));
    }
    let cl: Vec<String> = std::env::args().collect();
    pg.push_str(&format!(
        "\tVN:{VERSION}\tCL:{}",
        cl.join(" ").replace(['\t', '\n'], " ")
    ));
    lines.push(pg);
    let text = lines.join("\n") + "\n";
    bam::Header::from_template(&bam::HeaderView::from_bytes(text.as_bytes()))
}

fn run_dedup(
    reader: &mut bam::Reader,
    writer: &mut bam::Writer,
    all_merged: bool,
    sorted: bool,
) -> Result<Summary, String> {
    let mut d: Deduper<Record> = Deduper::new(sorted, all_merged);
    let mut s = Summary::default();
    let mut rec = Record::new();
    let write_ready = |d: &mut Deduper<Record>, writer: &mut bam::Writer| -> Result<(), String> {
        for r in d.ready.drain(..) {
            writer
                .write(&r)
                .map_err(|e| format!("cannot write the output: {e}"))?;
        }
        Ok(())
    };
    while let Some(res) = reader.read(&mut rec) {
        res.map_err(|e| format!("cannot read the input: {e}"))?;
        let rec = std::mem::replace(&mut rec, Record::new());
        s.total += 1;
        let tid = rec.tid();
        let unmapped = rec.is_unmapped();
        let other_alignment = rec.is_secondary() || rec.is_supplementary();
        if tid < 0 {
            if !unmapped && !other_alignment {
                s.mapped += 1;
            }
            d.unplaced(rec);
        } else if unmapped || other_alignment {
            d.pass(tid, rec.pos() + 1, rec).map_err(|e| e.to_string())?;
        } else {
            s.mapped += 1;
            let Some(kind) = Kind::from_name(rec.qname(), all_merged) else {
                return Err(format!(
                    "read '{}' has no M_/F_/R_ prefix; use -m/--merged if all reads are merged",
                    String::from_utf8_lossy(rec.qname())
                ));
            };
            let read = Read {
                start: rec.pos() + 1,
                end: alignment_end(&rec),
                reverse: rec.is_reverse(),
                kind,
                score: quality_score(rec.qual()),
                item: rec,
            };
            d.push(tid, read).map_err(|e| e.to_string())?;
        }
        write_ready(&mut d, writer)?;
    }
    d.finish();
    write_ready(&mut d, writer)?;
    s.counts = std::mem::take(&mut d.counts);
    Ok(s)
}

fn open_input(args: &Args, pool: Option<&ThreadPool>) -> Result<bam::Reader, String> {
    let mut reader = match &args.input {
        Some(p) => bam::Reader::from_path(p)
            .map_err(|e| format!("cannot open the input {}: {e}", p.display()))?,
        None => bam::Reader::from_stdin().map_err(|e| format!("cannot read stdin: {e}"))?,
    };
    if is_cram(&reader) {
        let reference = args.reference.as_ref().ok_or(NEEDS_REFERENCE)?;
        reader
            .set_reference(reference)
            .map_err(|e| format!("cannot use the reference {}: {e}", reference.display()))?;
    }
    if let Some(pool) = pool {
        reader.set_thread_pool(pool).map_err(|e| e.to_string())?;
    }
    Ok(reader)
}

fn piped(args: &Args, pool: Option<&ThreadPool>) -> Result<(), String> {
    let mut reader = open_input(args, pool)?;
    let header = output_header(reader.header(), !args.unsorted);
    let mut writer = bam::Writer::from_stdout(&header, bam::Format::Sam)
        .map_err(|e| format!("cannot write to stdout: {e}"))?;
    let s = run_dedup(&mut reader, &mut writer, args.merged, !args.unsorted)?;
    drop(writer);
    eprint!("{}", s.text());
    Ok(())
}

/// "sample.sorted.bam" -> "sample.sorted", as DeDup names its outputs.
fn base_name(input: &Path) -> String {
    let name = input
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    match name.rfind('.') {
        Some(i) => name[..i].to_string(),
        None => name,
    }
}

fn to_folder(args: &Args, input: &Path, pool: Option<&ThreadPool>) -> Result<(), String> {
    let out_dir = args
        .output
        .as_ref()
        .ok_or("the output folder has to be given with -o/--output")?;
    fs::create_dir_all(out_dir).map_err(|e| {
        if out_dir.exists() {
            format!(
                "the output path {} exists and is not a folder",
                out_dir.display()
            )
        } else {
            format!("cannot create the output folder {}: {e}", out_dir.display())
        }
    })?;
    let mut reader = open_input(args, pool)?;
    let cram = is_cram(&reader);
    let base = base_name(input);
    let bam_path = out_dir.join(format!(
        "{base}_rmdup.{}",
        if cram { "cram" } else { "bam" }
    ));
    let header = output_header(reader.header(), !args.unsorted);
    let format = if cram {
        bam::Format::Cram
    } else {
        bam::Format::Bam
    };
    let mut writer = bam::Writer::from_path(&bam_path, &header, format)
        .map_err(|e| format!("cannot create {}: {e}", bam_path.display()))?;
    if cram {
        let reference = args.reference.as_ref().ok_or(NEEDS_REFERENCE)?;
        writer.set_reference(reference).map_err(|e| e.to_string())?;
    }
    if let Some(pool) = pool {
        writer.set_thread_pool(pool).map_err(|e| e.to_string())?;
    }
    let s = run_dedup(&mut reader, &mut writer, args.merged, !args.unsorted)?;
    drop(writer);

    let file_name = input
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let write = |ext: &str, text: String| {
        let p = out_dir.join(format!("{base}{ext}"));
        fs::write(&p, text).map_err(|e| format!("cannot write {}: {e}", p.display()))
    };
    write(".log", s.log(&file_name))?;
    write(".hist", s.histogram())?;
    write(".dedup.json", s.json(&file_name))?;
    print!("{}", s.text());
    Ok(())
}

fn run(args: &Args) -> Result<(), String> {
    let pool = if args.threads > 0 {
        Some(ThreadPool::new(args.threads).map_err(|e| format!("cannot start threads: {e}"))?)
    } else {
        None
    };
    match &args.input {
        Some(input) => to_folder(args, input, pool.as_ref()),
        None => piped(args, pool.as_ref()),
    }
}

fn main() -> ExitCode {
    let args = Args::parse();
    match run(&args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("{NAME}: error: {e}");
            ExitCode::FAILURE
        }
    }
}
