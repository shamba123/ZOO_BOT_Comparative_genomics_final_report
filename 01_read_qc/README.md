# 01 Read QC
| Script | What it gives |
|---|---|
| `nanoplot_and_repair.sh` | Repairs malformed ONT records (BBMap), NanoPlot report per sample |
| `read_length_stats.sh` | Reads, bases, mean/median/N50/max length, Q20/Q30 per animal |
| `long_read_fraction.sh` | How much sequence sits in reads > 10, 20, 50 kb |

Indian cats are measured from the BAMs: the delivered FASTQs hold only the early batches. Results: `results/tables/read_length_stats.tsv`.
