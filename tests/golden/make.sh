#!/usr/bin/env bash
# Regenerates the golden outputs in this folder by running DeDup (Java) on every test input,
# with and without -m. tests/golden.rs checks that dedup-rs gives the same results.
#
#   tests/golden/make.sh /path/to/DeDup-0.13.0.jar
#
# Needs Docker. For each input <base> and mode (prefix, merged) it writes <base>/<mode>/:
#   kept.tsv          the kept records (name, flag, contig, position, MAPQ, CIGAR), sorted
#   <base>.log, <base>.hist, <base>.dedup.json   as DeDup writes them
#   error             instead of the above, if DeDup fails: its exit status
set -euo pipefail
JAR=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
JAVA_IMG=${JAVA_IMG:-eclipse-temurin:17-jre}
SAMTOOLS_IMG=${SAMTOOLS_IMG:-community.wave.seqera.io/library/htslib_samtools:1.25--3cc58632e102049e}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

cd "$ROOT"
for input in tests/data/java/*.bam tests/cases/*.sam tests/data/cram/reads.bam tests/data/cram/reads_v3*.cram; do
  name=$(basename "$input")
  base=${name%.*}
  ref=()
  [[ $name == *.cram ]] && ref=(-r /r/tests/data/cram/ref.fa)
  for mode in prefix merged; do
    m=()
    [ "$mode" = merged ] && m=(-m)
    dir=tests/golden/$base/$mode
    mkdir -p "$dir"
    out=$tmp/$base.$mode
    status=0
    docker run --rm -v "$ROOT":/r -v "$tmp":/t -v "$JAR":/j.jar -w /r "$JAVA_IMG" \
      java -jar /j.jar -i "/r/$input" -o "/t/$base.$mode" ${m[@]+"${m[@]}"} ${ref[@]+"${ref[@]}"} \
      >/dev/null 2>"$out.err" || status=$?
    if [ "$status" != 0 ]; then
      echo "$status" > "$dir/error"
      continue
    fi
    cp "$out/$base.log" "$out/$base.hist" "$out/$base.dedup.json" "$dir/"
    kept=$(ls "$out" | grep '_rmdup\.')
    docker run --rm -v "$ROOT":/r -v "$tmp":/t "$SAMTOOLS_IMG" \
      samtools view -T /r/tests/data/cram/ref.fa "/t/$base.$mode/$kept" |
      cut -f1-6 | LC_ALL=C sort > "$dir/kept.tsv"
  done
done
echo "golden outputs written to tests/golden"
