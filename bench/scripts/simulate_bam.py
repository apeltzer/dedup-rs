#!/usr/bin/env python3
"""Simulate a coordinate-sorted SAM stream of aDNA-like reads for DeDup benchmarking.

Molecules: start ~ uniform over contigs, length ~ lognormal (median ~50bp, clipped 25..150).
PCR copies per molecule ~ 1 + geometric(p) (tunable duplication rate).
Read types: M_ (merged, both ends known), F_/R_ (unmerged, one end) with --unmerged-frac.
Optional --pileup N injects N reads stacked over one locus early on contig 1
(emulates a satellite/high-copy region or chrM spike).

Writes SAM to stdout; pipe into `samtools view -b`.
"""
import argparse
import sys

import numpy as np

p = argparse.ArgumentParser()
p.add_argument("--reads", type=int, default=1_000_000, help="approx. total mapped reads")
p.add_argument("--contigs", type=int, default=4)
p.add_argument("--contig-len", type=int, default=50_000_000)
p.add_argument("--dup-p", type=float, default=0.6, help="geometric p for extra copies; lower = more dups")
p.add_argument("--unmerged-frac", type=float, default=0.0)
p.add_argument("--pileup", type=int, default=0)
p.add_argument("--pileup-pos", type=int, default=1_000_000)
p.add_argument("--pileup-unique", action="store_true", help="pileup of distinct molecules (no exact dups)")
p.add_argument("--unmapped", type=int, default=0)
p.add_argument("--seed", type=int, default=42)
a = p.parse_args()
rng = np.random.default_rng(a.seed)

out = sys.stdout
out.write("@HD\tVN:1.6\tSO:coordinate\n")
for c in range(a.contigs):
    out.write(f"@SQ\tSN:chr{c+1}\tLN:{a.contig_len}\n")
out.write("@PG\tID:simulate_bam\tPN:simulate_bam.py\n")

BASES = np.frombuffer(b"ACGT", dtype=np.uint8)
SEQ_POOL = BASES[rng.integers(0, 4, 1000)].tobytes().decode()
QUAL_POOL = (rng.integers(20, 41, 1000) + 33).astype(np.uint8).tobytes().decode()

mean_copies = 1 + (1 - a.dup_p) / a.dup_p
n_mol = int(a.reads / mean_copies)
per_contig = np.full(a.contigs, n_mol // a.contigs)
rid = 0

for c in range(a.contigs):
    n = per_contig[c]
    starts = rng.integers(1, a.contig_len - 200, n)
    lens = np.clip(rng.lognormal(np.log(50), 0.35, n).astype(int), 25, 150)
    copies = 1 + rng.geometric(a.dup_p, n) - 1
    strand = rng.integers(0, 2, n)
    if a.unmerged_frac > 0:
        kind = rng.choice(3, n, p=[1 - a.unmerged_frac, a.unmerged_frac / 2, a.unmerged_frac / 2])
    else:
        kind = np.zeros(n, dtype=int)
    # expand copies
    idx = np.repeat(np.arange(n), copies)
    if c == 0 and a.pileup:
        pn = a.pileup
        if a.pileup_unique:
            # pileup of *distinct* molecules: 20 lengths per start, spread over pn/20 bp
            i = np.arange(pn)
            ps = a.pileup_pos + i // 20
            pl = 30 + (i % 20) * 3
        else:
            # pileup: many distinct-ish molecules over one ~150bp locus (+ dups among them)
            ps = a.pileup_pos + rng.integers(0, 50, pn)
            pl = np.clip(rng.lognormal(np.log(50), 0.3, pn).astype(int), 25, 100)
        starts = np.concatenate([starts, ps])
        lens = np.concatenate([lens, pl])
        strand = np.concatenate([strand, rng.integers(0, 2, pn)])
        kind = np.concatenate([kind, np.zeros(pn, dtype=int)])
        idx = np.concatenate([idx, np.arange(n, n + pn)])
    s = starts[idx]
    order = np.argsort(s, kind="stable")
    idx = idx[order]
    s = s[order]
    q_off = rng.integers(0, 800, len(idx))
    q_bump = rng.integers(0, 3, len(idx))
    lines = []
    prefix = ("M_", "F_", "R_")
    chrom = f"chr{c+1}"
    for j in range(len(idx)):
        m = idx[j]
        L = int(lens[m])
        k = int(kind[m])
        flag = 16 if strand[m] else 0
        o = int(q_off[j])
        q = QUAL_POOL[o:o + L]
        if q_bump[j] == 2:  # make some copies slightly better so "best" is not always first
            q = "I" + q[1:]
        lines.append(f"{prefix[k]}r{rid}\t{flag}\t{chrom}\t{int(s[j])}\t37\t{L}M\t*\t0\t0\t{SEQ_POOL[o:o + L]}\t{q}\n")
        rid += 1
        if len(lines) >= 200_000:
            out.write("".join(lines)); lines.clear()
    out.write("".join(lines))

for u in range(a.unmapped):
    out.write(f"M_u{u}\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTACGTACGTACGTACGTACGT\tIIIIIIIIIIIIIIIIIIIIIIIIIIII\n")
print(f"simulated reads={rid} molecules={n_mol} pileup={a.pileup}", file=sys.stderr)
