# Build, test and benchmark environment for dedup-rs:
# Rust (with rustfmt and clippy), libclang (rust-htslib runs bindgen), Java 17 (DeDup), samtools, numpy (simulator) and GNU time.
FROM rust:1-bookworm
RUN apt-get update -qq \
 && apt-get install -y -qq --no-install-recommends \
      libclang-dev clang time openjdk-17-jre-headless python3-numpy samtools \
 && rm -rf /var/lib/apt/lists/*
RUN rustup component add rustfmt clippy
