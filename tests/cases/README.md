# Behaviour cases

Small, readable SAM files, each showing one rule. `tests/golden.rs` runs every case with and
without `-m` and compares the result with DeDup 0.13.0 (the golden outputs in `tests/golden`).
The issue numbers refer to [DeDup](https://github.com/apeltzer/DeDup/issues).

| Case | Kept (prefix mode) | Kept with `-m` | Rule |
|---|---|---|---|
| `issue18_opposite_strand_merged` | `M_fwd1`, `M_rev1` | same | merged reads on opposite strands are different molecules (#18) |
| `issue19_unmerged_bridges_merged` | `M_read1`, `M_read2` | all three | an unmerged read covered by two merged reads with different ends does not join them into one group (#19) |
| `issue20_cluster_factor` | `M_r0` | same | cluster factor = mapped reads / kept reads = 100 (#20) |
| `no_mapped_reads` | `M_u1` | same | without mapped reads the rates are 0, not NaN (#28) |
| `r2_shares_5prime_end_with_merged` | `M_mol` | both | a forward-mapped R_ read has its 5′ end at its start; a merged read covers it (#24) |
| `r2_shares_only_3prime_end_with_merged` | both | both | reads that share only the unmerged read's 3′ end are different molecules |
| `secondary_alignment_same_name` | both `M_a` primaries, the secondary `M_a` | same | secondary alignments are passed through and not counted (#25) |
| `two_contigs_merged` | `M_1`, `M_3` | same | groups never span contigs |
| `unprefixed_reads` | error: no `M_`/`F_`/`R_` prefix | `read1`, `read2` | prefix mode needs prefixed read names (#29) |
