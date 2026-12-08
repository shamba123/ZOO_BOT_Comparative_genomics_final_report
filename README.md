# I. Introduction

The fishing cat (Prionailurus viverrinus), listed as “Vulnerable” by the IUCN, due to depletion of its wild prey, direct persecution by humans, and habitat loss (Chakraborty, Samrat, et al. 2024). Based on recent reports, the fishing cat’s (FC) current disjunct distribution stretches from the deltaic floodplains of the Indus River in the west to the Mekong delta in the east, and from Sri Lanka in the south to the Himalayan foothills of the Ganga-Brahmaputra basin into Nepal in the north (Mukherjee, S., et al.  2016). It is of substantial concern for conservation, as its populations are largely unstudied over most of its range, and it is uncertain as to the number of individuals remaining in the wild. In India, home of the best-characterized and most numerous populations, the species is completely protected under the Indian Wildlife (Protection) Act of 1972. 
Closest sister taxa to FC, leopard cat (Prionailurus bengalensis), LC, has a similar wide range, extending from South to Southeast Asia, spanning Afghanistan, India, Indonesia, China, the Russian Far East, the Korean Peninsula, and Japan (Wilson, Don E.  et al. 2009). This includes a broad spectrum of habitats such as forests, shrub lands, creeks, and streams 4, making it a generalist compared to FC 4. LC plays an important role in terrestrial ecosystem as a top predator, particularly in South Korea 5. Currently the LC also has a good quality long read reference genome in NCBI, along with long read genomes submitted from individuals spread across its distribution range, making it a useful resource for studying species introgression in the group 5. Together, FC, LC, comprise the monophyletic group the leopard cat group, Prionailurus, giving a unique opportunity to study a recently diverged lineage of the Felidae family 6.
Long read genome comparisons within members of Felidae group, a highly speciose and successful apex predator occupying diverse biomes, also provides a unique glimpse into the properties of large and complex gene families and crucial repetitive elements within the genome having different functionality, which previously was inaccessible 7. Less charismatic endemic taxa like the FC, which are under threat of habitat fragmentation and loss due to increasing human land use, have hardly been studied for similar questions. 
Genomic studies give us an insight into population fitness, whereby a reduction in fitness through increased inbreeding and the accumulation of deleterious mutations, affecting genetic load, impact overall population health and viability, making these cases even more important 8. Captive populations of endemic species are maintained as reservoirs of genetic diversity that can be used for restoration of wild populations and provide opportunities to do more in-depth studies involving genetics and behavior which are often not possible in the wild. In North American captive facilities, such studies have been conducted in the past on charismatic taxa like tigers, and various ungulate species like the sable antelope 8,9.  
Using whole-genome data, we propose to look at complex evolutionary relationships among the Prionailurus group with the help of previously submitted genomic data from NCBI available for comparison with newer genomic sequences generated through this project. For this purpose, having a comparative sampling data from across the range of the two cats is vital to generate accurate phylogenomic information. This would give us valuable insight into understanding of the evolution of Prionailurus which would be a first into looking at introgression between recently diverged, closely related species of small cats, using multiple tests like species-level monophyly, to capture focal species across their genomes as seen in past studies on more complex and charismatic large cats from the Panthera group 8 .
Closest sister taxa to FC, leopard cat (Prionailurus bengalensis), LC, has a similar wide range, extending from South to Southeast Asia, spanning Afghanistan, India, Indonesia, China, the Russian Far East, the Korean Peninsula, and Japan (Wilson, Don E.  et al. 2009). This includes a broad spectrum of habitats such as forests, shrub lands, creeks, and streams (Macdonald, D et al. 2010), making it a generalist compared to FC (Macdonald, D et al. 2010). LC plays an important role in terrestrial ecosystem as a top predator, particularly in South Korea (Ito, Hideyuki, et al. 2020). Currently the LC also has a good quality long read reference genome in NCBI, along with long read genomes submitted from individuals spread across its distribution range, making it a useful resource for studying species introgression in the group (Ito, Hideyuki, et al. 2020). Together, FC, LC, comprise the monophyletic group the leopard cat group, Prionailurus, giving a unique opportunity to study a recently diverged lineage of the Felidae family (Johnson, Warren E., et al. 2006).
Long read genome comparisons within members of Felidae group, a highly speciose and successful apex predator occupying diverse biomes, also provides a unique glimpse into the properties of large and complex gene families and crucial repetitive elements within the genome having different functionality, which previously was inaccessible (Santos, Sarah HD, et al. , 2025). Less charismatic endemic taxa like the FC, which are under threat of habitat fragmentation and loss due to increasing human land use, have hardly been studied for similar questions. 
Genomic studies give us an insight into population fitness, whereby a reduction in fitness through increased inbreeding and the accumulation of deleterious mutations, affecting genetic load, impact overall population health and viability, making these cases even more important (Armstrong, Ellie E., et al. 2021). Captive populations of endemic species are maintained as reservoirs of genetic diversity that can be used for restoration of wild populations and provide opportunities to do more in-depth studies involving genetics and behavior which are often not possible in the wild. In North American captive facilities, such studies have been conducted in the past on charismatic taxa like tigers, and various ungulate species like the sable antelope (Armstrong, Ellie E., et al. 2021; Li, Ran, et al. 2023).  
Using whole-genome data, this work attempts to look at complex evolutionary relationships within the Prionailurus group with the help of previously submitted genomic data from NCBI available (Carroll, Rachel A., et al. 2024) for comparison with newer genomic sequences generated through this project. For this purpose, having a comparative sampling data from across the range of the two cats is vital to generate accurate phylogenomic information. This would give us valuable insight into understanding of the evolution of Prionailurus which would be a first into looking at introgression between recently diverged, closely related species of small cats, using multiple tests like species-level monophyly, to capture focal species across their genomes as seen in past studies on more complex and charismatic large cats from the Panthera group (Armstrong, Ellie E., et al. 2021).


This project describes the **first long-read genomes of wild fishing cats**, three animals in total:

| Sample | Origin | Platform | Sex | Depth (autosomal) |
|---|---|---|---|---|
| FCat_HiFi | Thailand | PacBio HiFi | male | 9.7× |
| WBFC01 | India | ONT R10.4.1 | male | 8.9× |
| WBFC02 | India | ONT R10.4.1 | female | 10.2× |

The questions are:

1. How much genetic diversity do the Indian and Thai cats carry, and does the answer survive reference bias?
2. Which variant calls can be trusted, given that the two populations were sequenced on platforms with different error profiles?
3. Do the cats carry structural variants and chromosomal inversions that separate India from Thailand, and in which lineage did those inversions arise?

Two constraints shape every step. First, **depth is low (~9–10×)**, the bottom of the range long-read SV callers are designed for. Second, **population and platform are confounded**: both Indian cats are ONT and the only Thai cat is HiFi. Much of the pipeline exists to separate biology from those two problems, mainly by repeating key analyses on an outgroup reference (Asian leopard cat) and, for chromosome structure, a second outgroup (house cat).

---

# II. Methods

Each numbered folder holds the scripts for one step. Shared paths are in [`00_setup/config.sh`](00_setup/config.sh); software versions and HiPerGator-specific lessons are in [`00_setup/modules.md`](00_setup/modules.md). Scripts marked **RECONSTRUCTED** in their header were rebuilt from project notes rather than copied from the cluster; see [`docs/script_provenance.md`](docs/script_provenance.md).

## 1. Reference genomes

| Role | Assembly | Accession |
|---|---|---|
| Primary reference | Fishing cat "Anna", UM_Priviv_1.0 | GCF_022837055.1 |
| Outgroup 1: reference-bias control and polarisation | Asian leopard cat, Fcat_Pben_1.1 (paternal, trio-binned PacBio) | GCF_016509475.1 |
| Outgroup 2: chromosome structure | House cat T2T, F.catus_OcraZ1_mat1.0 (gapless, 19 sequences) | GCA_051911995.1 |

The leopard cat assembly was chosen over the ONT-hybrid assembly GCA_005406085.2, whose contig N50 is only 20 kb. The T2T house cat assembly was chosen over the RefSeq Fca126 assembly because it is gapless.

## 2. Read quality control — [`01_read_qc/`](01_read_qc)

Read-length and quality statistics came from SeqKit. For the Indian cats, statistics were taken **from the final BAMs, not the FASTQs**: the FASTQs in the delivery folder turned out to hold only the earlier sequencing batches (~59–61% of the data), while the BAMs include every batch.

```bash
seqkit stats -a -T FCat_m84298_pacbio_ext.fastq.gz
samtools fastq -F 0x900 -@ 4 WBFC01_NRun.rg.bam | seqkit stats -a -T
```

`-F 0x900` keeps one record per read (primary and unmapped), so split reads are not counted twice. Some ONT FASTQ records had mismatched sequence and quality lengths; BBMap `repair.sh` fixed them before alignment. NanoPlot was used for ONT read QC after LongQC proved unreliable across module versions.

## 3. Alignment — [`02_alignment/`](02_alignment)

HiFi reads were aligned with pbmm2 (CCS preset). ONT reads were aligned with minimap2 (`-ax map-ont -L -Y`): `-L` stores very long CIGARs in a tag, and `-Y` soft-clips supplementary alignments so split reads keep their full sequence. That matters later, because split reads are the evidence for inversions. Read groups (`SM:` tags) were added to every BAM (`*.rg.bam`) so every downstream tool sees the sample names; samples left as `UnnamedSample` had earlier needed re-headering.

```bash
pbmm2 align Anna.fna FCat_m84298_pacbio_ext.fastq.gz Fcat_t_aligned.rg.bam --preset CCS --sort -j 8
minimap2 -ax map-ont -L -Y -t 8 -R "@RG\tID:WBFC01\tSM:WBFC01" Anna.fna WBFC01_NRun.fastq.gz | samtools sort -o WBFC01_NRun.rg.bam
```

Duplicate marking was skipped: long-read libraries are not PCR-amplified.

## 4. Alignment QC, sex and callable regions — [`03_alignment_qc/`](03_alignment_qc)

Qualimap reported mapping quality and depth. `samtools coverage` gave per-chromosome depth and breadth, and sex: a male (one X) shows X depth about half the autosomal depth. Callable regions were defined per animal with mosdepth (5–25× at MAPQ ≥ 20), and the **intersection of all three animals** became the mask for every per-sample statistic, so depth differences between animals cannot drive a comparison.

```bash
samtools coverage WBFC01_NRun.rg.bam
mosdepth -t 4 --no-per-base --mapq 20 --quantize 0:5:25: WBFC01 WBFC01_NRun.rg.bam
```

The X chromosome (NC_062579.1) was excluded from comparative statistics because two of the three cats are male and cannot be heterozygous on X.

## 5. Small variants — [`04_small_variants/`](04_small_variants)

**Why DeepVariant rather than GATK.** GATK HaplotypeCaller was tried first. Its error model was built for Illumina reads, where mismatches dominate and indels are rare. ONT errors are the opposite, mostly indels in homopolymers, and on WBFC02 HaplotypeCaller crashed repeatedly at a site with more than 49 candidate alleles (NC_062566.1, ~132 Mb). DeepVariant has models trained for each platform (`ONT_R104`, `PACBIO`), and its genotype qualities are better calibrated on long reads.

**Why GLnexus.** At ~10× many heterozygous sites are seen from only one allele. GLnexus joint-genotypes the three gVCFs, using all animals at a site to settle uncertain genotypes.

```bash
run_deepvariant --model_type=ONT_R104 --ref=Anna.fna --reads=WBFC01_NRun.rg.bam \
  --output_vcf=WBFC01.vcf.gz --output_gvcf=WBFC01.g.vcf.gz --num_shards=8
glnexus_cli --config DeepVariant_unfiltered --threads 4 --mem-gbytes 48 *.g.vcf.gz > FCat_joint.bcf
```

Heterozygosity was computed as heterozygous SNPs per kb inside the shared callable mask, on autosomes only. Runs of homozygosity were assessed with heterozygosity in 1 Mb windows rather than `bcftools roh`: on a sparse, variant-only call set, `bcftools roh` gave wildly different answers depending on its allele-frequency prior.

## 6. Structural variants — [`05_structural_variants/`](05_structural_variants)

SVs were called with **Sniffles2 2.0.6** (Smolka et al. 2024): per-sample candidate files (`.snf`), then one multi-sample merge. The per-sample step is deliberately permissive. Weak evidence in one animal can be confirmed by another at the merge, which is what makes ~10× usable. A Tandem Repeats Finder annotation of Anna (707,927 intervals, 53 Mb) was passed with `--tandem-repeats`, so one SV inside a repeat is not split into several calls.

```bash
sniffles --input WBFC01_NRun.rg.bam --reference Anna.fna --tandem-repeats anna_tandem_repeats.bed --snf WBFC01.snf
sniffles --input FCat_HiFi.snf WBFC01.snf WBFC02.snf --vcf FCat_SV_multi.vcf.gz
```

**Can ONT indels be trusted?** Both Indian cats are ONT, so an ONT error that recurs in both looks exactly like an "India-shared" variant. Indel calls were therefore checked against **SNPs from the same reads**, which are accurate on both platforms ([`04_indel_platform_check.sh`](05_structural_variants/04_indel_platform_check.sh)). Two versions of the test were run, on complete-case sites (all three animals genotyped):

- **Segregating sites.** If an Indian cat's ONT indel calls were accurate, its heterozygous indels in each size class would scale with its heterozygous SNPs: expected = Thai (HiFi) het indels × (Indian het SNPs ÷ Thai het SNPs). The observed count's departure from that expectation is the ONT error. For 1 bp indels on Anna, for example: expected 66,797 for WBFC01, observed 75,557 (+13%).
- **Fixed differences.** At strictly homozygous sites, the ratio of India-shared (011) to Thai-only (100) SNPs reflects population history. Indels share that history, so their ratio should match; an excess means the same ONT error repeated in both Indian cats.

## 7. Reference-bias control: the Asian leopard cat — [`06_reference_bias_leopard_cat/`](06_reference_bias_leopard_cat)

All three cats were remapped to the leopard cat and the small-variant and SV calling repeated (DeepVariant/GLnexus in per-chromosome chunks; Sniffles2 2.0.6 as on Anna). The leopard cat is an outgroup roughly equidistant from all three wild cats, so **any result that holds on both references is not an artefact of Anna's ancestry**. The leopard cat also gives the direction of change: an arrangement shared by the outgroup is ancestral, and the other is derived.

## 8. Chromosomal inversions from reads — [`07_inversions/`](07_inversions)

Inversions are poorly called by any single tool at ~10×, so three independent lines of evidence were combined:

1. **Sniffles2 INV calls** on both references.
2. **A split-read scan** ([`01_split_read_scan.sh`](07_inversions/01_split_read_scan.sh)). A read crossing an inversion breakpoint aligns in two pieces on opposite strands. Reads whose pieces lie 1 kb–10 Mb apart were counted in 100 kb bin pairs. Tier 1 candidates: both Indian cats with ≥ 4 such reads, the Thai cat with none.
3. **Breakpoint genotyping** ([`genotype_inversion_breakpoints.R`](07_inversions/genotype_inversion_breakpoints.R)). At each breakpoint, each animal's reads either run **straight through** (reference arrangement) or **switch strand** (inverted). The fraction inverted gives the genotype: ~0, ~0.5 or ~1. The zeros are the most robust signal: a non-carrier with 8–16 straight reads and no switching reads.

For Mb-scale candidates no read spans the whole inversion, so **linking reads** were required: strand-switching reads whose two pieces land at the two opposite breakpoints, millions of bases apart.

**Polarisation** ([`polarise_with_leopardcat.sh`](07_inversions/polarise_with_leopardcat.sh)) mapped four pieces of Anna's sequence for each candidate (left flank, first and last 3 kb inside, right flank) to the leopard cat. If the inside pieces keep the flanks' orientation, Anna has the ancestral arrangement and the Indian form is derived. For B1, SNP heterozygosity inside versus outside the inversion was also compared: recombination is suppressed in heterozygous carriers, so an old inversion builds up a heterozygosity step at its edges and a young one does not (Kirkpatrick & Barton 2006).

## 9. Whole-genome synteny — [`08_synteny/`](08_synteny)

To compare the assemblies chromosome by chromosome, in the style of Fig. 2 of Gordon et al. (2020):

1. **Prepare:** keep the 19 chromosomes and rename them A1…X in every assembly. The leopard cat labels F1 as "E4" (NC_057360.1), so it was renamed.
2. **Strand check:** a quick minimap2 pass found that Anna's assembly stores C1, C2, D4 and E2 in the opposite orientation to both outgroups. Those were reverse-complemented before alignment. Otherwise SyRI would report each as a chromosome-long inversion.
3. **Align and classify:** minimap2 2.28 `-ax asm20 --eqx`, written as **SAM**, then **SyRI 1.5.4** (Goel et al. 2019), which labels every block as syntenic, inverted, translocated or duplicated.
4. **Chain:** leopard cat → Anna and Anna → house cat. Anna's oriented copy is the reference in the second pair, so her coordinates are identical in both and the outputs chain together.
5. **Plot:** plotsr 1.1.0 (Goel & Schneeberger 2022) for ribbon plots; [`synteny_figures.py`](08_synteny/synteny_figures.py) for karyotype painting, Circos plots and a table of large events.

```bash
minimap2 -ax asm20 --eqx -t 12 -I 4G Leopard_cat.fa Fishing_cat.oriented.fa > Leopard_cat_vs_Fishing_cat.sam
syri -c Leopard_cat_vs_Fishing_cat.sam -r Leopard_cat.fa -q Fishing_cat.oriented.fa -F S --nosnp --prefix Leopard_cat_vs_Fishing_cat.
```

**Why SAM.** A BAM record can hold at most 65,535 CIGAR operations, and one whole-chromosome alignment between two species exceeded that (67,769 operations on A1). SyRI 1.5.4 cannot read PAF.

## 10. Figures — [`09_figures/`](09_figures)

The poster panels ([`FCat_figures.py`](09_figures/FCat_figures.py)), the chromosome-wide SV map, the wild-cat genome-wide Circos ([`wildcat_circos.py`](09_figures/wildcat_circos.py)), and the D1 synteny figure ([`plot_d1_synteny.py`](07_inversions/plot_d1_synteny.py)).

---

# III. Results and Discussion

## Data

The Thai HiFi reads are long and uniform. The ONT reads are mostly short, with a long tail (Table 1). The HiFi read N50 is about 1.7× the ONT N50, and HiFi accuracy is much higher (Q30 for 95% of bases versus ~65–68%). All three genomes sit in a tight 9–11× depth band, so comparisons are on even footing for depth, though not for platform.

**Table 1.** Read statistics for the data analysed ([`read_length_stats.tsv`](results/tables/read_length_stats.tsv)).

| Sample | Reads | Bases | ≈ Depth | Mean | Median | **Read N50** | Max | Q30 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| FCat_HiFi (Thailand) | 1.73 M | 24.1 Gb | 10.0× | 13.9 kb | 13.8 kb | **14.2 kb** | 39.7 kb | 95% |
| WBFC01 (India) | 4.05 M | 21.7 Gb | 9.0× | 5.4 kb | 3.5 kb | **8.5 kb** | 177 kb | 68% |
| WBFC02 (India) | 5.13 M | 25.7 Gb | 10.6× | 5.0 kb | 3.2 kb | **8.1 kb** | 550 kb | 65% |

Breadth of coverage was 98–99.8% on every chromosome in all three animals. Sex inferred from X depth (0.55, 0.51 and 1.00 of autosomal depth) matched the field records and independently confirmed the sample labels ([`coverage_and_sex.tsv`](results/tables/coverage_and_sex.tsv)). The shared callable mask covers **1.864 Gb (75.8% of the genome)**. Joint genotyping produced 9,362,585 variant sites.

## Indian cats carry less diversity, and it is not reference bias

The two Indian cats carry **~18% less autosomal heterozygosity** than the Thai cat (Figure 1A). The India/Thai ratio is essentially the same on Anna (0.82–0.83) and on the leopard cat (0.81–0.82), so Anna's lack of Indian ancestry is not producing the difference.

**Table 2.** Heterozygous SNPs per kb, autosomes, shared callable mask ([`heterozygosity.tsv`](results/tables/heterozygosity.tsv)).

| Sample | Anna reference | Leopard cat reference |
|---|---:|---:|
| FCat_HiFi (Thailand) | 0.836 | 0.864 |
| WBFC01 (India) | 0.682 | 0.699 |
| WBFC02 (India) | 0.691 | 0.704 |

The heterozygosity values are not depth artefacts, because they are computed inside the shared mask. A platform effect on SNP calling cannot be fully excluded with one HiFi animal, but DeepVariant SNP calls are accurate on both platforms.

## ONT indels are reliable only at 2–20 bp

Against the SNP yardstick, ONT over-calls 1 bp indels and misses long ones (Figure 1B, D; Table 3). The pattern is the same on both references, so it is a **platform effect, not biology**. Only indels of about 2–20 bp were used in further indel analyses.

**Table 3.** Departure of ONT indel calls from the SNP-based expectation ([`ont_indel_vs_snp.tsv`](results/tables/ont_indel_vs_snp.tsv)): heterozygous counts at segregating sites, and the 011/100 ratio at homozygous sites. 0 means indels follow the SNPs; + means extra ONT calls; − means missed calls.

| Sites | Reference | 1 bp | 2–5 bp | 6–20 bp | > 20 bp |
|---|---|---:|---:|---:|---:|
| Segregating | Anna | +12% | −1% | −6% | −38% |
| Segregating | Leopard cat | +24% | +1% | −15% | −37% |
| Homozygous | Anna | +29% | +14% | −9% | −51% |
| Homozygous | Leopard cat | +69% | +23% | −10% | −60% |

## Structural variants are population-structured and depleted from genes

Homozygous SVs (≥ 50 bp, outside tandem repeats) are strongly structured between the two populations: India-shared SVs outnumber cross-population ones 18 to 1, close to the SNP pattern (28 to 1; Figure 1C). Among 23,789 homozygous SVs, density falls **about 8.6-fold** from intergenic DNA (10.9 per Mb) to coding sequence (1.3 per Mb; ratio from unrounded values) (Figure 1E–F). This is the signature of selection removing gene-disrupting SVs.

![Poster panels](results/figures/FCat_poster_panels.png)

**Figure 1.** (A) Autosomal heterozygosity on both references. (B, D) ONT indel calls against the SNP yardstick at segregating (B) and homozygous (D) sites. (C) India–Thailand sharing patterns for SNPs and SVs. (E) Homozygous SV types by genomic region. (F) SV density by region.

Along the chromosomes, homozygous SVs outside tandem repeats were counted in 5 Mb windows as India-shared (011), Thai-specific (100) and Anna-specific (shared by all three wild cats, 111) ([`sv_classes.png`](results/figures/sv_classes.png), [`sv_chromosome_map.png`](results/figures/sv_chromosome_map.png)). The India share of the population-specific SVs varies from window to window, but no single region dominates the genome-wide pattern.

On the leopard cat reference, each cat carries about the same number of SVs (152,563–155,420). Most are fishing cat versus leopard cat species differences shared by all three, which swamp regional and platform differences. Thai-only SVs (19,737) outnumber India-shared ones (14,382) on this reference, the opposite of what reference bias inflating India-shared calls on Anna would produce ([`sv_counts_leopard_cat.tsv`](results/tables/sv_counts_leopard_cat.tsv)).

![Wild-cat Circos, leopard cat reference](results/figures/wildcat_circos_leopard_cat.png)

**Figure 2.** SVs per 1 Mb window in each wild cat on the leopard cat reference. The inner ring shows India-shared (outward) against Thai-only (inward) SVs; confirmed inversions are boxed in the rings of the cats that differ from the reference.

## Chromosomal inversions

Read-based evidence supports four small India-derived inversions and one large one, and places the D1 inversion in the Anna/Thai lineage (Table 4).

**Table 4.** Inversions in the wild cats ([`inversions_summary.tsv`](results/tables/inversions_summary.tsv)). "Inverted" means the arrangement differs from both outgroups (derived).

| Inversion | Size | Thai | WBFC01 | WBFC02 | Derived in | Evidence |
|---|---|---|---|---|---|---|
| B3 (88.24 Mb) | 1.8 kb | ref | het | hom | India | Both references, identical genotypes; WBFC02 13 inverted / 0 straight reads |
| D3 (48.49 Mb) | 5.0 + 2.3 kb | ref | het | het | India | Both references, identical genotypes |
| A2 (138.13 Mb) | 6.6 kb | ref | het | hom | India | Both references; WBFC02 19–20 inverted / 0 straight reads |
| **B1** (154.04–162.18 Mb) | **8.1 Mb** | ref | inverted | inverted | India | Linking reads in both Indian cats (4–9 per breakpoint), none in the Thai cat; outgroup collinear with Anna |
| **D1** (105.23–111.16 Mb) | **5.9 Mb** | inverted (as Anna) | ancestral | ancestral | Anna/Thai lineage | Both outgroups share one order and Anna differs; 3 linking reads per Indian cat |

**The small inversions** (1.8–6.6 kb) are the best supported. They were called on both references with identical genotypes, and the Thai cat has 8–16 reads running straight through every breakpoint with none switching strand.

**B1 (8.1 Mb)** is the largest India-specific candidate. Both Indian cats have reads physically joining the two breakpoints, 8.1 Mb apart, and the Thai cat has none. Anna and the leopard cat are collinear here, so the Indian arrangement is derived. There is no heterozygosity step at its edges (inside/flank ratio 0.84–0.98), consistent with a **young** inversion. It contains 38 genes, among them *CLOCK*, *KDR*, *REST* and *IGFBP7*.

**D1 (5.9 Mb)** is the inversion Carroll et al. found between Anna and the leopard cat. Here it is confirmed at base-pair resolution, and the house cat shows the same arrangement as the leopard cat (Figure 3). With two outgroups agreeing, **Anna's arrangement is derived**. The Thai cat matches Anna, while both Indian cats carry the ancestral order. D1 is therefore probably **polymorphic within the species**, which is the additional evidence Carroll et al. asked for, although the Indian side rests on three linking reads per cat.

![D1 synteny](results/figures/D1_synteny.png)

**Figure 3.** D1 in Anna against the leopard cat. (A) Dot plot of 50 kb pieces; a 5.9 Mb block is reversed. (B) Linear synteny, with the wild-cat reads that link the two breakpoints.

**B4 (~1 Mb, 51.09–52.13 Mb)** remains unresolved. The Indian cats show about twice the normal depth there, and the leopard cat run gives only scattered breakends. That fits an **inverted duplication** better than a simple inversion. Twelve very large single-animal Sniffles calls (20–112 Mb) had no linking reads and were treated as artefacts.

The confirmed inversions range from 1.8 kb to 8.1 Mb. Nothing between ~10 kb and 1 Mb was confirmed, partly because of the small sample. Inversions larger than ~10 Mb could only have been found by Sniffles alone.

## Synteny between the reference genomes

The three assemblies are highly collinear: ~98% of Anna is syntenic with the leopard cat and ~96% with the house cat. There are **no large translocations between chromosomes** (Table 5), consistent with the conserved felid karyotype.

**Table 5.** SyRI summary ([`synteny_summary.tsv`](results/tables/synteny_summary.tsv), [`synteny_large_events.tsv`](results/tables/synteny_large_events.tsv)).

| Comparison | Syntenic | Inversions | Inverted + moved | Translocations | Duplications |
|---|---|---|---|---|---|
| Leopard cat vs Anna | 2,326 Mb, 176 blocks | 132 (9.4 Mb) | 18 (11.8 Mb) | 22 (0.8 Mb) | 79 + 79 |
| Anna vs house cat | 2,284 Mb, 402 blocks | 203 (8.5 Mb) | 132 (8.7 Mb) | 119 (5.8 Mb) | 1,765 + 661 |

The house cat comparison shows more small events, as expected for the more distant *Felis* lineage and for a T2T assembly that resolves repeats the other two leave as gaps. Three large events stand out:

- **D1:** a clean internal inversion with syntenic DNA on both sides, the same block in both comparisons.
- **The D4 chromosome end (~6.7 Mb):** reversed in Anna relative to both outgroups. The junction in Anna carries telomere-like sequence matching the very start of a house cat chromosome. This is a red flag for a scaffolding error in Anna's assembly rather than biology.
- **The E2 chromosome end (~4.9 Mb):** Anna places this segment at the opposite end of the chromosome from both outgroups. This is also likely an assembly placement difference.

![Circos, leopard cat vs Anna](results/figures/circos_leopard_cat_vs_anna.png)

**Figure 4.** Leopard cat against Anna. Ribbons join syntenic blocks; inversions are orange.

B1 shows no rearrangement between any of the three assemblies, so it is not a reference artefact. It is seen only in the Indian reads.

## Limitations

- **Three animals.** "India-specific" means present in these two Indian cats and absent from this Thai cat. No allele frequencies can be estimated.
- **Platform and population are confounded.** Indel and SNP-based checks separate them where possible (Table 3), but one HiFi animal cannot carry the whole Thai side.
- **Depth.** At ~10×, heterozygous SVs are under-called and the large inversions rest on few reads.
- **The leopard cat control uses the same reads.** It rules out reference artefacts, not sequencing artefacts.
- **Chromosome-end differences between assemblies** (D4, E2) may be scaffolding errors and need read evidence before being called biological.

## Next steps

1. Read checks across Anna's D4 and E2 junctions in all three wild cats (are they assembly errors?).
2. Linking reads for B1 and D1 on the leopard cat reference, to bring them to the level of the small inversions.
3. Depth and junction-type checks for B4.
4. Deeper sequencing of WBFC02 (strongest B1 signal), then PCR across the A2, B3, B1 and D1 junctions.

Details of each decision are in [`docs/decisions.md`](docs/decisions.md).

---

# Project directory

```
fishing-cat-wild-genomes/
├── README.md                          this document
├── docs/
│   ├── decisions.md                   why each choice was made, and what it changed
│   └── script_provenance.md           which scripts are as run, and which were reconstructed
├── 00_setup/                          config.sh (paths), modules.md (software, HiPerGator lessons)
├── 01_read_qc/                        SeqKit statistics, long-read fraction, NanoPlot, FASTQ repair
├── 02_alignment/                      pbmm2 (HiFi), minimap2 (ONT)
├── 03_alignment_qc/                   Qualimap, coverage and sex, callable regions
├── 04_small_variants/                 DeepVariant, GLnexus, heterozygosity
├── 05_structural_variants/            tandem repeats, Sniffles2, SV inventory, ONT indel check
├── 06_reference_bias_leopard_cat/     remapping and Sniffles2 on the leopard cat
├── 07_inversions/                     split-read scan, read pictures, breakpoint genotypes, polarisation, D1
├── 08_synteny/                        genome preparation, minimap2 + SyRI, plotsr, Circos
├── 09_figures/                        poster panels, SV map, wild-cat Circos
└── results/
    ├── tables/                        summary tables behind every number above
    └── figures/                       figures shown above
```

Large data (FASTQ, BAM, VCF, SyRI outputs) live on HiPerGator and are not part of this repository.
# References

1. Benson G. 1999. Tandem repeats finder: a program to analyze DNA sequences. *Nucleic Acids Research* 27:573–580.
2. Bredemeyer KR, et al. 2021. Ultracontinuous single haplotype genome assemblies for the domestic cat (*Felis catus*) and Asian leopard cat (*Prionailurus bengalensis*). *Journal of Heredity* 112:165–173.
3. Carroll RA, et al. 2024. A chromosome-scale fishing cat reference genome for the evaluation of potential germline risk variants. *Scientific Reports* 14:8073.
4. Danecek P, et al. 2021. Twelve years of SAMtools and BCFtools. *GigaScience* 10:giab008.
5. De Coster W, et al. 2018. NanoPack: visualizing and processing long-read sequencing data. *Bioinformatics* 34:2666–2669.
6. Goel M, Sun H, Jiao W-B, Schneeberger K. 2019. SyRI: finding genomic rearrangements and local sequence differences from whole-genome assemblies. *Genome Biology* 20:277.
7. Goel M, Schneeberger K. 2022. plotsr: visualizing structural similarities and rearrangements between multiple genomes. *Bioinformatics* 38:2922–2926.
8. Gordon SP, et al. 2020. Gradual polyploid genome evolution revealed by pan-genomic analysis of *Brachypodium hybridum* and its diploid progenitors. *Nature Communications* 11:3670.
9. Kirkpatrick M, Barton N. 2006. Chromosome inversions, local adaptation and speciation. *Genetics* 173:419–434.
10. Li H. 2018. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* 34:3094–3100.
1.	Chakraborty, Samrat, et al. "Cat out of the bag: Coastal and Gangetic plains outside protected areas require focus for fishing cat conservation in southern West Bengal, India." Journal for Nature Conservation 82 (2024);
2.	Mukherjee, S., et al. "Prionailurus viverrinus. The IUCN red list of threatened species 2016."
3.	Wilson, Don E. "Mammal species of the world: a taxonomic and geographic reference." (2009).
4.	Macdonald, David, and Andrew Loveridge, eds. The biology and conservation of wild felids. OUP Oxford, 2010.
5.	Ito, Hideyuki, et al. "Genetic diversity and genetic structure of the wild Tsushima leopard cat from genome-wide analysis." Animals 10.8 (2020): 1375.
6.	Johnson, Warren E., et al. "The late Miocene radiation of modern Felidae: a genetic assessment." Science 311.5757 (2006): 73-77.
7.	Santos, Sarah HD, et al. "Massive inter-species introgression overwhelms phylogenomic relationships among jaguar, lion, and leopard." Systematic Biology (2025): syaf021.
8.	Armstrong, Ellie E., et al. "Recent evolutionary history of tigers highlights contrasting roles of genetic drift and selection." Molecular Biology and Evolution 38.6 (2021):;
9.	Li, Ran, et al. "A sheep pangenome reveals the spectrum of structural variations and their effects on tail phenotypes." Genome Research 33.3 (2023): 463-477;
10.	Carroll, Rachel A., et al. "A chromosome-scale fishing cat reference genome for the evaluation of potential germline risk variants." Scientific reports 14.1 (2024): 8073;
11. Okonechnikov K, Conesa A, García-Alcalde F. 2016. Qualimap 2: advanced multi-sample quality control for high-throughput sequencing data. *Bioinformatics* 32:292–294.
12. Pedersen BS, Quinlan AR. 2018. Mosdepth: quick coverage calculation for genomes and exomes. *Bioinformatics* 34:867–868.
13. Poplin R, et al. 2018. A universal SNP and small-indel variant caller using deep neural networks. *Nature Biotechnology* 36:983–987.
