# Changelog

## Unreleased

- The read type comes from the SAM flags: a read with flag 0x1 is unmerged, read 2 if it has
  0x80 and not 0x40, otherwise read 1; a read without 0x1 is merged. Reads merged by
  AdapterRemoval 2 or 3, fastp or other tools no longer need AdapterRemovalFixPrefix or renaming,
  and reads without a prefix are no longer refused.
- An `M_`, `F_` or `R_` name prefix is now a fallback, used only for reads without 0x1. EAGER and
  nf-core/eager map merged and unmerged reads together as single-end reads, without 0x1, so the
  flags alone would call the unmerged reads merged. Their files give the same results as before,
  and the same as DeDup. Unmerged reads mapped this way still need their prefix.
- A paired read whose mate is unmapped is unmerged. Single-end reads without a prefix are
  merged. `-m` works as before (every read is merged) and is no longer needed for reads without
  prefixes.

## 1.0.0 (2026-12-11)

First release: a port of [DeDup](https://github.com/apeltzer/DeDup) 0.13.0 to Rust.

- The same duplicate rules as DeDup 0.13.0, with the same results: the same kept reads, and the
  same `.log`, `.hist` and `.dedup.json` counts. This is checked on every test input and on the
  simulated benchmark datasets.
- The same command line: `-i`, `-o`, `-m`, `-u`, `-r`, `-v`, and piped mode without `-i`.
- Reads SAM, BAM and CRAM; CRAM input gives CRAM output.
- `-@/--threads` for BAM and CRAM compression and decompression.
- Refuses input that is not sorted by coordinate, with the read where the order breaks.
- Adds a `@PG` line to the output header.
- Binaries for Linux (x86_64 and arm64, glibc 2.28 or newer) and macOS (Apple Silicon and Intel).
