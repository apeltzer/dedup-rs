# Changelog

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
