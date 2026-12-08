#!/bin/bash
# Shared paths for the pipeline. Source this from any step:  source ../00_setup/config.sh
# Edit the values below to your own system; everything else reads them.

PROJECT=/orange/baer/shambadeb/FCat_Long_Read

# Reference genomes (NCBI)
ANNA_FA=/orange/baer/shambadeb/ref_data/new_genome_fcat/ncbi_dataset/data/GCF_022837055.1/GCF_022837055.1_UM_Priviv_1.0_genomic.fna      # fishing cat "Anna", UM_Priviv_1.0
ALC_FA=/orange/baer/shambadeb/ref_data/GCF_016509475.1/GCF_016509475.1_Fcat_Pben_1.1_paternal_pri_genomic.fna                          # Asian leopard cat, Fcat_Pben_1.1
FELIS_FA=/orange/baer/shambadeb/ref_data/GCA_051911995.1/GCA_051911995.1_F.catus_OcraZ1_mat1.0_genomic.fna                              # house cat T2T, F.catus_OcraZ1_mat1.0

# Raw reads
HIFI_FQ=$PROJECT/FCat_m84298_pacbio_ext.fastq.gz         # Thai cat, PacBio HiFi
ONT_DIR=$PROJECT/FCat_WB_Data                            # WBFC01 / WBFC02, ONT R10.4.1 (see 01_read_qc: these FASTQs hold only the early batches)

# Alignments on Anna (final, read-grouped)
BAM_DIR=$PROJECT/Long_Read_Bam_Files/Clean_sorted
THAI_BAM=$BAM_DIR/Fcat_t_aligned.rg.bam
WBFC01_BAM=$BAM_DIR/WBFC01_NRun.rg.bam
WBFC02_BAM=$BAM_DIR/WBFC02_NRun.rg.bam

# Alignments on the leopard cat
ALC_BAM_DIR=$PROJECT/leop_cat_mapping

# Sample names used throughout (match the SM read-group tags)
SAMPLES=(FCat_HiFi WBFC01 WBFC02)

# Mitochondrion and X on Anna (excluded from autosomal comparisons)
ANNA_X=NC_062579.1
ANNA_MT=NC_028305.1
