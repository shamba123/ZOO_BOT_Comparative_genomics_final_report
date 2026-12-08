# Software

All tools were run on UF HiPerGator (Slurm) from the system module tree unless noted.

| Step | Tool | Version used | Module |
|---|---|---|---|
| Read QC | SeqKit | 2.x | `seqkit` |
| Read QC | NanoPlot | 1.x | `nanoplot` |
| FASTQ repair | BBMap `repair.sh` | 39.x | `bbmap` |
| Alignment, HiFi | pbmm2 | 1.x | `pbmm2` |
| Alignment, ONT; whole-genome alignment | minimap2 | 2.28 | `minimap2` |
| BAM handling | SAMtools / BCFtools | 1.2x | `samtools`, `bcftools` |
| Alignment QC | Qualimap | 2.1.2 | `qualimap` |
| Depth / callable regions | mosdepth | 0.3.x | `mosdepth` |
| Small variants | DeepVariant | 1.10.0 | `deepvariant` |
| Joint genotyping | GLnexus | 1.4.1 | `glnexus` |
| Tandem repeats | Tandem Repeats Finder | 4.09 | `trf` |
| Structural variants | Sniffles2 | **2.0.6** | `sniffles2/2.0.6` (not the `sniffles/1.0.x` modules) |
| Synteny | SyRI | 1.5.4 | `syri/1.5.4` |
| Synteny plots | plotsr | **1.1.0** | `plotsr/1.1.0` (0.5.4 lacks options used here) |
| Plotting | Python 3 + matplotlib; R (base) | — | `python`, `R` |

Version numbers marked 2.x / 1.x were not recorded at run time; fill them in from
`module list` on the cluster before publishing.

## Lessons that cost time

- `sniffles` defaults to the 1.0.x line on HiPerGator. Load `sniffles2/2.0.6` explicitly.
- SyRI 1.5.4 reads SAM/BAM/MUMmer tables only, **not PAF** (`-F P` arrived in a later release).
- BAM cannot store an alignment with more than 65,535 CIGAR operations; whole-chromosome
  genome-to-genome alignments exceed that. Write SAM (`minimap2 -ax ... > out.sam`) for SyRI.
- plotsr 1.1.0 stops on unknown marker tags and warns on unknown config keys; keep to the
  1.1.0 key set (see `08_synteny/plotsr_felid.cfg`).
- Avoid `\` line continuations in pasted Slurm scripts: a lost `>` or a stray `\` turned an
  output path into an input file twice.
- GLnexus ran out of memory with 8 threads at 88 GB but finished with 4 threads at 48 GB.
