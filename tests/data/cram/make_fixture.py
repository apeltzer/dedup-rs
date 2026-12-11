#!/usr/bin/env python3
"""Writes ref.fa and reads.sam: a small reference and reads on it that exercise every rule.
Make the CRAM files from them with samtools (see README.md in this folder)."""
import random

rng = random.Random(7)
contigs = {"chr1": 600, "chr2": 400}
seqs = {c: "".join(rng.choice("ACGT") for _ in range(n)) for c, n in contigs.items()}
with open("ref.fa", "w") as f:
    for c, s in seqs.items():
        f.write(f">{c}\n")
        for i in range(0, len(s), 60):
            f.write(s[i:i + 60] + "\n")

# name, flag, contig, start (1-based), length, base quality
reads = [
    ("M_a1", 0, "chr1", 100, 50, 30), ("M_a2", 0, "chr1", 100, 50, 35), ("M_a3", 16, "chr1", 100, 50, 30),
    ("F_cov", 0, "chr1", 100, 30, 40), ("F_long", 0, "chr1", 100, 60, 20),
    ("R_cov", 16, "chr1", 120, 30, 40), ("R_b1", 16, "chr1", 130, 41, 30), ("F_b2", 16, "chr1", 131, 40, 38),
    ("M_c1", 16, "chr1", 200, 45, 30), ("M_c2", 16, "chr1", 200, 45, 30), ("M_c1", 256, "chr1", 300, 45, 30),
    ("M_d1", 0, "chr2", 50, 70, 25), ("M_d2", 0, "chr2", 50, 70, 26), ("R_d3", 0, "chr2", 50, 20, 40),
    ("M_u1", 4, "*", 0, 0, 0),
]
reads.sort(key=lambda r: (list(contigs).index(r[2]) if r[2] in contigs else 99, r[3]))
with open("reads.sam", "w") as f:
    f.write("@HD\tVN:1.6\tSO:coordinate\n")
    for c, n in contigs.items():
        f.write(f"@SQ\tSN:{c}\tLN:{n}\n")
    for name, flag, contig, start, length, q in reads:
        if contig == "*":
            f.write(f"{name}\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGT\tIIIIIIII\n")
            continue
        seq = seqs[contig][start - 1:start - 1 + length]
        f.write(f"{name}\t{flag}\t{contig}\t{start}\t37\t{length}M\t*\t0\t0\t{seq}\t{chr(q + 33) * length}\n")
