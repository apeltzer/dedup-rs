#!/usr/bin/env bash
# Benchmarks dedup-rs against DeDup (Java) on simulated ancient DNA data. Needs only Docker.
#
#   bench/run.sh data                   simulate the datasets into bench/data (once, a few minutes)
#   bench/run.sh check path/DeDup.jar   check that both tools keep the same records and report the
#                                       same counts, on every dataset, with and without -m
#   bench/run.sh time path/DeDup.jar    time both tools; writes bench/results.tsv
#
# Everything runs in the image built from dev/docker/Dockerfile (IMG, default dedup-rs-dev).
# REPS (default 3) runs per measurement; the fastest is reported, with its peak memory.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
IMG=${IMG:-dedup-rs-dev}
REPS=${REPS:-3}
THREADS=${THREADS:-"1 4"}

# name | simulator arguments | what it stands for
DATASETS="
shotgun_1M|--reads 1000000 --unmerged-frac 0.1 --unmapped 20000|shotgun library, 4 x 50 Mb
shotgun_10M|--reads 10000000 --contigs 8 --contig-len 100000000 --unmerged-frac 0.1 --unmapped 200000|deeper shotgun library, 8 x 100 Mb
deep_2M|--reads 2000000 --contigs 1 --contig-len 1000000 --unmerged-frac 0.1|deep coverage of 1 Mb (capture)
mito_1M|--reads 1000000 --contigs 1 --contig-len 16569 --unmerged-frac 0.1|1M reads on a 16.6 kb mitochondrial genome
pileup_1M|--reads 1000000 --unmerged-frac 0.1 --pileup 20000 --unmapped 20000|shotgun with 20,000 duplicates stacked on one locus
pileup_lowdup_1M|--reads 1000000 --contigs 1 --contig-len 200000000 --dup-p 0.98 --unmerged-frac 0.1 --pileup 20000 --pileup-unique|few duplicates, 20,000 distinct molecules over one locus
unmerged_1M|--reads 1000000 --unmerged-frac 0.5|half of the pairs not merged
"

dk() { # run a command in the image, in the repository
  docker run --rm -v "$ROOT":/r -v dedup-rs-cargo:/usr/local/cargo/registry -w /r "$@"
}

names() { echo "$DATASETS" | awk -F'|' 'NF { print $1 }'; }

build() { dk "$IMG" cargo build --release --quiet; }

data() {
  mkdir -p "$ROOT/bench/data"
  echo "$DATASETS" | while IFS='|' read -r name args _; do
    [ -n "$name" ] || continue
    [ -s "$ROOT/bench/data/$name.bam" ] && continue
    echo "simulating $name" >&2
    dk "$IMG" bash -c "python3 bench/scripts/simulate_bam.py $args | samtools view -@4 -b -o bench/data/$name.bam -"
  done
}

jar_dir() { cd "$(dirname "$1")" && pwd; }

# run <tool> <threads> <dataset> <mode>: prints "wall_s max_rss_kb"; outputs in bench/runs/<tool>.<dataset>.<mode>
run() {
  local tool=$1 t=$2 ds=$3 mode=$4 m="" out
  [ "$mode" = merged ] && m=-m
  out=bench/runs/$tool.$ds.$mode
  rm -rf "${ROOT:?}/$out"
  mkdir -p "$ROOT/$out"
  if [ "$tool" = dedup ]; then
    dk -v "$JAR_DIR":/j "$IMG" /usr/bin/time -f '%e %M' -o "$out/time" \
      java -Xmx8g -jar "/j/$JAR" -i "bench/data/$ds.bam" -o "$out" $m >/dev/null 2>"$ROOT/$out/stderr"
  else
    dk "$IMG" /usr/bin/time -f '%e %M' -o "$out/time" \
      target/release/dedup-rs -i "bench/data/$ds.bam" -o "$out" -@ "$t" $m >/dev/null 2>"$ROOT/$out/stderr"
  fi
  cat "$ROOT/$out/time"
}

kept_md5() { # dataset mode tool
  dk "$IMG" bash -c "samtools view bench/runs/$3.$1.$2/$1_rmdup.bam | cut -f1-11 | LC_ALL=C sort | md5sum | cut -c1-16"
}

check() {
  build
  local status=0
  printf 'dataset\tmode\tremoved\tsame_records\tsame_log\tsame_hist\n'
  for ds in $(names); do
    for mode in prefix merged; do
      run dedup 0 "$ds" "$mode" >/dev/null
      run dedup-rs 1 "$ds" "$mode" >/dev/null
      local a b same_records same_log same_hist removed
      a=$(kept_md5 "$ds" "$mode" dedup)
      b=$(kept_md5 "$ds" "$mode" dedup-rs)
      same_records=no; [ "$a" = "$b" ] && same_records=yes
      same_log=no; cmp -s "$ROOT/bench/runs/dedup.$ds.$mode/$ds.log" "$ROOT/bench/runs/dedup-rs.$ds.$mode/$ds.log" && same_log=yes
      same_hist=no; cmp -s "$ROOT/bench/runs/dedup.$ds.$mode/$ds.hist" "$ROOT/bench/runs/dedup-rs.$ds.$mode/$ds.hist" && same_hist=yes
      removed=$(awk '/Total removed/ { print $3 }' "$ROOT/bench/runs/dedup-rs.$ds.$mode/$ds.log")
      printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$ds" "$mode" "$removed" "$same_records" "$same_log" "$same_hist"
      [ "$same_records$same_log$same_hist" = yesyesyes ] || status=1
    done
  done
  return $status
}

timing() {
  build
  local results=$ROOT/bench/results.tsv
  printf 'tool\tthreads\tdataset\tmode\treads\twall_s\tmax_rss_mb\tremoved\n' | tee "$results"
  for ds in $(names); do
    for mode in prefix merged; do
      for tool_t in "dedup 0" $(for t in $THREADS; do echo "dedup-rs:$t"; done); do
        local tool=${tool_t%%[: ]*} t=0 best="" rss="" w k
        [[ $tool_t == *:* ]] && t=${tool_t#*:}
        for _ in $(seq "$REPS"); do
          read -r w k < <(run "$tool" "$t" "$ds" "$mode")
          if [ -z "$best" ] || awk "BEGIN { exit !($w < $best) }"; then best=$w; rss=$((k / 1024)); fi
        done
        local log=$ROOT/bench/runs/$tool.$ds.$mode/$ds.log
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$tool" "$t" "$ds" "$mode" \
          "$(awk '/Total reads/ { print $3 }' "$log")" "$best" "$rss" \
          "$(awk '/Total removed/ { print $3 }' "$log")" | tee -a "$results"
      done
    done
  done
}

case ${1:-} in
  data) data ;;
  check | time)
    [ -n "${2:-}" ] || { echo "usage: $0 $1 path/to/DeDup.jar" >&2; exit 2; }
    JAR_DIR=$(jar_dir "$2"); JAR=$(basename "$2")
    data
    if [ "$1" = check ]; then check; else timing; fi
    ;;
  *) sed -n '2,11p' "$0" | sed 's/^# \{0,1\}//'; exit 2 ;;
esac
