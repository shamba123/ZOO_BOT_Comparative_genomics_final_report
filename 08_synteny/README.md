# 08 Whole-genome synteny (leopard cat ↔ Anna ↔ house cat)
Edit `synteny.config`, then:

| Order | Script | Purpose |
|---|---|---|
| 0 | `00_check_modules.sh` | Confirms minimap2, SyRI 1.5.4, plotsr 1.1.0 and Python load |
| 0 | `00_download_housecat.sh` | Optional: fetches OcraZ1 (GCA_051911995.1) with curl |
| 1 | `01_prepare_genomes.sbatch` | Chromosomes only, renamed A1…X (leopard cat E4 → F1); Anna strand-fixed |
| 2 | `02_leopardcat_vs_anna.sbatch` | minimap2 (SAM) → SyRI |
| 3 | `03_anna_vs_housecat.sbatch` | Same, Anna (oriented) vs house cat |
| 4 | `04_plotsr.sh` | plotsr plots, karyotype painting, Circos, table of large events |
| – | `large_events.sh <file.syri.out>` | Every rearrangement ≥ 100 kb, largest first |

`CHAIN=(Leopard_cat Fishing_cat Domestic_cat)` in `synteny.config` must match the SyRI file names (`<A>_vs_<B>.syri.out`).
