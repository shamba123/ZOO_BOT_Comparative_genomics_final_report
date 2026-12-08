# 03 Alignment QC
Run in order: `qualimap_bamqc.sbatch` → `coverage_and_sex.sh` → `callable_regions.sbatch`.
The last writes `shared_callable.bed` (5–25×, MAPQ ≥ 20 in all three animals; 1.864 Gb), the mask used for every per-animal statistic.
