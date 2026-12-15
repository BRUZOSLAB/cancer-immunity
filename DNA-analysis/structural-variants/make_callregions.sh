#!/usr/bin/env bash
# Build the --callRegions file for Manta: the 19 nuclear chromosomes of cockle_V1.2,
# leaving out OX401423.1 (14,943 bp, the mitochondrion), where paired-end SV calling
# has no meaning. Cheap enough to run on the login node; writes sv/callRegions.bed.gz.
set -euo pipefail
export PATH=/home/ahakimzadeh/miniforge3/envs/cancer/bin:$PATH   # bgzip, tabix (htslib 1.24)
REF_FAI=${REF_FAI:-/mnt/slurm-406/ahakimzadeh/ref/V1.2_gatk/cockle_V1.2.fa.fai}
OUTDIR=${OUTDIR:-sv}
mkdir -p "$OUTDIR"
awk -F'\t' '$1!="OX401423.1"{print $1"\t0\t"$2}' "$REF_FAI" > "$OUTDIR/callRegions.bed"
bgzip -f "$OUTDIR/callRegions.bed"
tabix -f -p bed "$OUTDIR/callRegions.bed.gz"
zcat "$OUTDIR/callRegions.bed.gz" | awk '{n++; t+=$3} END{print n" regions, "t" bp"}'
