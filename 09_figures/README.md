# 09 Figures
| Script | Figure |
|---|---|
| `FCat_figures.py` | Poster panels A–F (**partial copy**; replace with the full script) |
| `render_fig_chrom_map.py`, `relabel_panel_d.py` | Chromosome-wide SV map in 5 Mb windows (`results/figures/sv_chromosome_map.png`) |
| `wildcat_circos.py` | Genome-wide Circos of the three wild cats; `--ref anna` or `--ref leopard_cat` |

```bash
python3 wildcat_circos.py --vcf FCat_SV_multi_alc.vcf.gz --chrmap Leopard_cat.chrmap.tsv --out wildcat_LC_circos --ref leopard_cat
```
