#!/usr/bin/env bash
#SBATCH --job-name=vc_int64
#SBATCH --partition=slurm
#SBATCH --exclude=slurm-001,slurm-002,slurm-003,slurm-102,slurm-103,slurm-104,slurm-105,slurm-201,slurm-203,slurm-301,slurm-302,slurm-404
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/ahakimzadeh/variant_calling/logs/make_intervals64_%j.out
#SBATCH --chdir=/tmp
# 64 interval lists for the one very large sample (ENCE16_BNg14). Same rule as scatter16: cut only at
# runs of >= 50 N (acgt.interval_list from ScatterIntervalsByNs), never inside sequence.
set -euo pipefail
export PATH=/home/ahakimzadeh/miniforge3/envs/cancer/bin:$PATH
REF=/scratch/ahakimzadeh/ref/V1.2_gatk/cockle_V1.2.fa
I=/scratch/ahakimzadeh/variant_calling/intervals
rm -rf $I/scatter64
gatk SplitIntervals -R $REF -L $I/acgt.interval_list --scatter-count 64 \
     --subdivision-mode BALANCING_WITHOUT_INTERVAL_SUBDIVISION_WITH_OVERFLOW -O $I/scatter64
for f in $I/scatter64/*.interval_list; do printf "%s\t%s\n" "$(basename $f)" "$(grep -v '^@' $f | awk '{s+=$3-$2+1}END{print s}')"; done > $I/scatter64_sizes.tsv
echo "files: $(ls $I/scatter64 | wc -l)  total bp: $(awk '{s+=$2}END{print s}' $I/scatter64_sizes.tsv)  acgt bp: $(grep -v '^@' $I/acgt.interval_list | awk '{s+=$3-$2+1}END{print s}')"
sort -k2,2n $I/scatter64_sizes.tsv | sed -n '1p;$p'
hostname
