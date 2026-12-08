# 07 Chromosomal inversions
| Order | Script | Purpose |
|---|---|---|
| 1 | `01_split_read_scan.sh` | Strand-switching split reads in 100 kb bin pairs → `tier1_candidates.bed` |
| 2 | `extract_inversion_reads.sh tier1_candidates.bed inv_reads` | Reads and depth around each candidate |
| 3 | `Rscript plot_inversion_reads.R inv_reads` | Read-level pictures, three animals stacked |
| 4 | `Rscript genotype_inversion_breakpoints.R inv_reads` | Straight-through vs strand-switching reads → genotype |
| 5 | `sbatch polarise_with_leopardcat.sh` | Ancestral or derived, from the leopard cat assembly |
| 6 | `breakpoint_positions.sh`, `breakpoint_flank_repeats.sh` | Exact breakpoints; repeats that may have caused the inversion |
| D1 | `d1_synteny_scan.sh` → `d1_linking_reads.sh` → `plot_d1_synteny.py` | The 5.9 Mb D1 inversion against the leopard cat, with wild-cat linking reads |

Results: `results/tables/inversions_summary.tsv`, `inversion_breakpoint_genotypes.tsv`, `inversion_polarisation_verdicts.tsv`.
