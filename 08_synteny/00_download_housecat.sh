#!/bin/bash
# OPTIONAL: only for the three-genome chain (Domestic_cat Leopard_cat Fishing_cat).
# Downloads the gapless T2T domestic cat F.catus_OcraZ1_mat1.0 (GCA_051911995.1) with curl;
# no module needed. Run on a login node (needs internet):   bash 00_download_housecat.sh
set -eo pipefail
source "$(dirname "$0")/synteny.config"

ACC=GCA_051911995.1
d=$(dirname "$FELIS_FA"); mkdir -p "$d"; cd "$d"

# Route 1: NCBI FTP. Find the assembly folder name from the listing, then fetch the FASTA.
base=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/051/911/995
dir=$(curl -fsSL "$base/" | grep -o "${ACC}_[^/\"]*" | head -1 || true)
if [[ -n "$dir" ]]; then
    echo "FTP folder: $dir"
    curl -fSL -o "${ACC}.fna.gz"  "$base/$dir/${dir}_genomic.fna.gz"
    curl -fsSL -o md5checksums.txt "$base/$dir/md5checksums.txt"
    want=$(grep "${dir}_genomic.fna.gz" md5checksums.txt | awk '{print $1}')
    have=$(md5sum "${ACC}.fna.gz" | awk '{print $1}')
    [[ "$want" == "$have" ]] && echo "md5 OK" || { echo "md5 MISMATCH - download again"; exit 1; }
    gunzip -f "${ACC}.fna.gz"
    mv "${ACC}.fna" "$(basename "$FELIS_FA")"
else
    # Route 2: NCBI Datasets web API (same files, as a zip) - no datasets program needed
    echo "FTP listing not reachable; using the Datasets web API"
    curl -fSL -o felis.zip \
      "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/${ACC}/download?include_annotation_type=GENOME_FASTA"
    unzip -o -q felis.zip
    mv "$(find ncbi_dataset -name "${ACC}*_genomic.fna" | head -1)" "$(basename "$FELIS_FA")"
    rm -rf felis.zip ncbi_dataset README.md md5sum.txt
fi

f=$(basename "$FELIS_FA")
echo "sequences: $(grep -c '>' "$f")  (expect 19)"
grep '>' "$f" | head -20          # check the chromosome names (need A1, A2 ... X)
