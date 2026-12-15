<p align="center">
  <img src="docs/logo/logo-wordmark.png" alt="dedup-rs: PCR duplicate removal for ancient DNA" width="640">
</p>

<p align="center">
  <a href="https://github.com/apeltzer/dedup-rs/actions/workflows/ci.yml"><img src="https://github.com/apeltzer/dedup-rs/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-GPL--3.0--or--later-blue" alt="License: GPL-3.0-or-later"></a>
</p>

dedup-rs removes PCR duplicates from ancient DNA sequencing data. It knows about merged read
pairs, which show both ends of their molecule. It is a Rust port of
[DeDup](https://github.com/apeltzer/DeDup) 0.13.0 and gives the same results:

- **Same results.** It keeps the same reads and writes the same `.log`, `.hist` and
  `.dedup.json` counts. This is checked against DeDup on every test input and on seven
  simulated datasets of up to 10 million reads.
- **Same command line.** `-i`, `-o`, `-m`, `-u` and `-r` work as in DeDup, so it can replace
  DeDup in a pipeline.
- **Faster, in a few MB of memory.** With 4 threads it is 4 to 6 times faster than DeDup: 0.3 s
  for 1 million reads and 2.3 s for 10 million, where DeDup takes 1.2 s and 9 s. With 1 thread it
  is 1.6 to 3.6 times faster. It needs 4 to 12 MB of memory instead of about 400 MB. See
  [Performance](#performance).
- **SAM, BAM and CRAM.** CRAM input gives CRAM output.

## Install

Download the binary for your system from the
[latest release](https://github.com/apeltzer/dedup-rs/releases/latest): Linux (x86_64 or arm64)
or macOS (Apple Silicon or Intel). For example, on Linux x86_64:

```bash
curl -sL https://github.com/apeltzer/dedup-rs/releases/download/1.0.0/dedup-rs-1.0.0-x86_64-unknown-linux-gnu.tar.gz | tar xz
dedup-rs-1.0.0-x86_64-unknown-linux-gnu/dedup-rs --version
```

The Linux binaries need glibc 2.28 or newer: RHEL or Rocky Linux 8, Debian 10, Ubuntu 20.04 and
later. The macOS binaries need macOS 11 or newer. A binary downloaded with a browser has to be
allowed first:
`xattr -d com.apple.quarantine dedup-rs`.

### From source

Build with [Rust](https://rustup.rs). The build also needs a C compiler and libclang,
because [rust-htslib](https://github.com/rust-bio/rust-htslib) compiles htslib.

```bash
cargo install --git https://github.com/apeltzer/dedup-rs
```

On Debian or Ubuntu, `apt-get install build-essential libclang-dev` gives you the C compiler
and libclang. On macOS, the Xcode command line tools are enough.

## Usage

```bash
# writes out/sample_rmdup.bam, out/sample.log, out/sample.hist and out/sample.dedup.json
dedup-rs -i sample.bam -o out

# every read is merged (read names and flags are not checked for the read type)
dedup-rs -i sample.bam -o out -m

# CRAM: give the reference it was written against; writes out/sample_rmdup.cram
dedup-rs -i sample.cram -o out -r reference.fa

# piped: SAM, BAM or CRAM on stdin, SAM on stdout, summary on stderr
samtools view -h sample.bam | dedup-rs -m > dedup.sam
```

| Option | |
|---|---|
| `-i, --input FILE` | Coordinate-sorted SAM, BAM or CRAM file. Without it, the input is read from stdin. |
| `-o, --output DIR` | Output folder, created if needed. Required with `--input`. |
| `-m, --merged` | Treat every read as merged: names and flags are not checked for the read type, and reads with the same start, end and strand are duplicates. |
| `-u, --unsorted` | Do not sort the output: reads are written in the order they are decided. |
| `-r, --reference FASTA` | Reference FASTA (with a `.fai` index) for CRAM input. |
| `-@, --threads N` | Threads for BAM and CRAM compression and decompression, besides the main thread (default 1). |
| `-v, --version` | Print the version. |

The input must be sorted by coordinate (`samtools sort`). Unsorted input is refused, with the read
where the order breaks.

## Which reads are duplicates

Each read is merged, or read 1 or read 2 of a pair that could not be merged. dedup-rs takes the
read type from the SAM flags that the mapper sets: map merged reads as single-end reads and the
pairs that could not be merged as pairs. This works whichever tool merged the reads
(AdapterRemoval 2 or 3, fastp or others), without
[AdapterRemovalFixPrefix](https://github.com/apeltzer/AdapterRemovalFixPrefix) or renaming reads.

A read with flag 0x1 was mapped as one read of a pair, so it is unmerged. A read without 0x1
can be a merged read, a single-end read, or an unmerged read mapped on its own; for these reads
only, an `M_`, `F_` or `R_` name prefix decides:

| SAM flags | Read name | Read type |
|---|---|---|
| 0x1 and 0x80, not 0x40 | any | unmerged read 2 |
| 0x1, otherwise | any | unmerged read 1 |
| no 0x1 | starts with `F_` | unmerged read 1 |
| no 0x1 | starts with `R_` | unmerged read 2 |
| no 0x1 | anything else (`M_` or no prefix) | merged |

The prefixes are a fallback for files written by [EAGER](https://github.com/apeltzer/EAGER-GUI)
and [nf-core/eager](https://nf-co.re/eager), which put merged and unmerged reads into one FASTQ file
and map them all as single-end reads, without 0x1; the flags alone would call the unmerged reads
merged. These files give the same results as before. If you map unmerged reads this way, keep the
prefixes: without them, dedup-rs takes every read as merged and cannot tell that this is wrong.

A read with 0x1 is unmerged also when its mate is unmapped (0x8). Single-end reads without 0x1 are
merged: they are compared on both ends. To compare single-end reads on the 5′ end only, give them
the `F_` prefix.

`-m` is no longer needed for reads without prefixes. It makes every read merged, whatever its
flags and name, so every read is compared on both ends, as with DeDup's `-m`.

- **Merged** reads cover the whole molecule. Merged reads with the same contig, start, end and
  strand are duplicates.
- **Unmerged** reads (read 1 and read 2 of a pair that could not be merged) show only
  the end of the molecule at their 5′ end. That is the alignment start for a read mapped forward
  and the alignment end for a read mapped reverse.
  - An unmerged read is removed if a merged read on either strand *covers* it. For a forward read,
    the merged read has the same start and ends at or after the read's end. For a reverse read,
    it has the same end and starts at or before the read's start.
  - The other unmerged reads are duplicates if they share contig, 5′ end and strand, whether
    they are read 1 or read 2. Each read of a pair is decided on its own; the mate fields of
    the kept reads are not changed.
- From each group of duplicates, the read with the highest quality score is kept: the sum of
  its base qualities (+33 per base). Ties go to the smallest read name.
- Unmapped reads, and secondary and supplementary alignments, are kept as they are and not
  counted as duplicates.

The duplication rate is removed reads / mapped reads. The cluster factor is mapped reads / kept
reads. The `.hist` file counts groups of merged reads by size.

[tests/cases](tests/cases) has a small example of each rule. The
[DeDup user guide](https://dedup.readthedocs.io/en/latest/) explains the background, including
how to deduplicate single-end data on the 5′ end only.

## Differences from DeDup

The results are the same with `-m`, and for files where every read has an `M_`, `F_` or `R_`
prefix and no flag 0x1, as EAGER and nf-core/eager write them. DeDup refuses reads without a
prefix unless `-m` is given, and takes the type of prefixed reads from the name only; dedup-rs
takes it from the SAM flags. A few details of the output differ:

- The output header gets a `@PG` line. `"tool_name"` in `.dedup.json` is `dedup-rs`.
- Reads that start at the same position keep their input order. DeDup orders them by strand and
  name.
- The summary on stdout (stderr in piped mode) is shorter.
- Usage errors, such as an unknown option, exit with status 2. Other errors exit with status 1,
  as in DeDup.

## Performance

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="bench/results-prefix-dark.svg">
  <img src="bench/results-prefix-light.svg" alt="Bar chart of wall time per dataset in prefix mode for DeDup 0.13.0, dedup-rs with 1 thread and dedup-rs with 4 threads. dedup-rs with 4 threads is 4 to 6 times faster than DeDup on every dataset." width="860">
</picture>

Seconds, the fastest of 3 runs on an Apple M3 Max (Docker, Linux arm64). Prefix mode; `-m` is
about as fast. Peak memory is in [bench/RESULTS.md](bench/RESULTS.md).

| Dataset | Reads | DeDup 0.13.0 | dedup-rs, 1 thread | dedup-rs, 4 threads |
|---|---:|---:|---:|---:|
| shotgun_1M | 1,019,143 | 1.17 | 0.59 | 0.26 |
| shotgun_10M | 10,200,584 | 8.95 | 5.69 | 2.25 |
| deep_2M | 1,999,155 | 2.36 | 1.12 | 0.56 |
| mito_1M | 999,375 | 1.93 | 0.54 | 0.31 |
| pileup_1M | 1,039,778 | 1.26 | 0.60 | 0.26 |
| pileup_lowdup_1M | 1,020,216 | 1.40 | 0.88 | 0.28 |
| unmerged_1M | 999,143 | 1.18 | 0.61 | 0.26 |

[bench/RESULTS.md](bench/RESULTS.md) describes the datasets and has all results. To run the
benchmark yourself (needs only Docker): `bench/run.sh data`, `bench/run.sh check DeDup.jar` and
`bench/run.sh time DeDup.jar`.

## Tests

`cargo test` runs:

- unit tests of the rules and the output formats;
- a randomized test against a brute-force model of the rules, over 60,000 small inputs;
- command line tests: piped mode, output files, headers, CRAM and errors;
- a golden test that compares the output with DeDup 0.13.0 on every DeDup test file and every
  behaviour case, with and without `-m`. [tests/golden/make.sh](tests/golden/make.sh) regenerates
  the expected outputs from a DeDup jar. Where dedup-rs differs on purpose (reads without a
  prefix), [tests/expected](tests/expected) holds the expected output instead.

## Citation

DeDup was published as part of EAGER. If you use dedup-rs, please cite:

> Peltzer, A., Jäger, G., Herbig, A. et al. EAGER: efficient ancient genome reconstruction.
> *Genome Biology* 17, 60 (2016). https://doi.org/10.1186/s13059-016-0918-z

## License

GPL-3.0-or-later, as DeDup. The crab in the logo is drawn after Ferris, the unofficial Rust
mascot, which is in the public domain. [docs/logo/make_logo.py](docs/logo/make_logo.py) draws the
logo.
