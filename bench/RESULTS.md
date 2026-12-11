# Benchmark results

dedup-rs 1.0.0 against DeDup 0.13.0 (Java), on simulated ancient DNA data. Measured on
2026-12-11 with `bench/run.sh`.

## Setup

- **Machine:** Apple M3 Max, in Docker Desktop (Linux arm64, 16 CPUs, 23.5 GB).
- **DeDup 0.13.0:** built from the `0.13.0` tag, run with OpenJDK 17.0.21 and `-Xmx8g`.
- **dedup-rs 1.0.0:** release build, Rust 1.100.1, run with `-@ 1` and `-@ 4`.
- **Measures:** wall time and peak memory (maximum resident set size), from GNU time. Each is
  the fastest of 3 runs, with that run's memory. DeDup's times include starting the JVM and JIT
  compilation.

## Datasets

`bench/scripts/simulate_bam.py` simulates the reads. Molecules are 25 to 150 bp long (median
50 bp), and each gets a number of PCR copies from a geometric distribution. Each copy becomes a
merged read (`M_`) or, at the given fraction, an unmerged `F_` or `R_` read.

| Dataset | What it stands for |
|---|---|
| shotgun_1M | shotgun library: 1 M reads on 4 contigs of 50 Mb, 10% unmerged, 20,000 unmapped |
| shotgun_10M | deeper shotgun library: 10 M reads on 8 contigs of 100 Mb |
| deep_2M | deep coverage of 1 Mb, as from capture: 2 M reads |
| mito_1M | 1 M reads on a 16.6 kb mitochondrial genome |
| pileup_1M | shotgun with 20,000 duplicates stacked on one locus |
| pileup_lowdup_1M | few duplicates, but 20,000 distinct molecules over one locus |
| unmerged_1M | half of the read pairs could not be merged |

## Same results

`bench/run.sh check` runs both tools on every dataset, with and without `-m`. It compares the
kept records (all 11 SAM fields, sorted) and the `.log` and `.hist` files.

| Dataset | Removed (prefix) | Removed (`-m`) | Same records | Same `.log` and `.hist` |
|---|---:|---:|---|---|
| shotgun_1M | 399,233 | 399,147 | yes | yes |
| shotgun_10M | 4,002,940 | 4,000,779 | yes | yes |
| deep_2M | 853,490 | 805,431 | yes | yes |
| mito_1M | 527,120 | 484,176 | yes | yes |
| pileup_1M | 414,018 | 413,929 | yes | yes |
| pileup_lowdup_1M | 20,467 | 20,246 | yes | yes |
| unmerged_1M | 399,482 | 399,147 | yes | yes |

## Time and memory

Times in seconds, memory in MB. The raw numbers are in [results.tsv](results.tsv).

### Prefix mode

| Dataset | Reads | Removed | DeDup s | DeDup MB | dedup-rs 1 thread s | MB | dedup-rs 4 threads s | MB | Speed-up, 4 threads |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| shotgun_1M | 1,019,143 | 399,233 | 1.17 | 403 | 0.59 | 4 | 0.26 | 9 | 4.5× |
| shotgun_10M | 10,200,584 | 4,002,940 | 8.95 | 395 | 5.69 | 4 | 2.25 | 8 | 4.0× |
| deep_2M | 1,999,155 | 853,490 | 2.36 | 377 | 1.12 | 4 | 0.56 | 8 | 4.2× |
| mito_1M | 999,375 | 527,120 | 1.93 | 386 | 0.54 | 7 | 0.31 | 12 | 6.2× |
| pileup_1M | 1,039,778 | 414,018 | 1.26 | 403 | 0.60 | 4 | 0.26 | 8 | 4.8× |
| pileup_lowdup_1M | 1,020,216 | 20,467 | 1.40 | 382 | 0.88 | 4 | 0.28 | 9 | 5.0× |
| unmerged_1M | 999,143 | 399,482 | 1.18 | 393 | 0.61 | 4 | 0.26 | 9 | 4.5× |

### All reads merged (`-m`)

| Dataset | Reads | Removed | DeDup s | DeDup MB | dedup-rs 1 thread s | MB | dedup-rs 4 threads s | MB | Speed-up, 4 threads |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| shotgun_1M | 1,019,143 | 399,147 | 1.13 | 390 | 0.59 | 4 | 0.24 | 8 | 4.7× |
| shotgun_10M | 10,200,584 | 4,000,779 | 8.64 | 501 | 5.69 | 4 | 2.25 | 9 | 3.8× |
| deep_2M | 1,999,155 | 805,431 | 2.21 | 384 | 1.13 | 4 | 0.48 | 8 | 4.6× |
| mito_1M | 999,375 | 484,176 | 1.47 | 386 | 0.50 | 4 | 0.26 | 8 | 5.7× |
| pileup_1M | 1,039,778 | 413,929 | 1.14 | 378 | 0.59 | 5 | 0.25 | 8 | 4.6× |
| pileup_lowdup_1M | 1,020,216 | 20,246 | 1.32 | 395 | 0.88 | 4 | 0.26 | 9 | 5.1× |
| unmerged_1M | 999,143 | 399,147 | 1.10 | 406 | 0.61 | 4 | 0.24 | 8 | 4.6× |

dedup-rs holds only the reads within one read length of the current position, so its memory
does not grow with the input: 4 MB for 1 million reads and for 10 million. More threads help
because BAM decompression and compression run in the thread pool.

## Run it yourself

Needs only Docker. The image is built from `dev/docker/Dockerfile`.

```bash
docker build -t dedup-rs-dev dev/docker
bench/run.sh data                       # simulate the datasets into bench/data
bench/run.sh check path/to/DeDup.jar    # same results?
bench/run.sh time path/to/DeDup.jar     # writes bench/results.tsv
python3 bench/scripts/plot_results.py   # draws bench/results-prefix-{light,dark}.svg
```
