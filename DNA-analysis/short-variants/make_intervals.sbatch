#!/usr/bin/env bash
#SBATCH --job-name=vc_intervals
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/variant_calling/logs/make_intervals_%j.out
#SBATCH --chdir=/tmp
# 16 balanced interval lists for scattering HaplotypeCaller. Chunks are cut only at runs of N
# (ScatterIntervalsByNs), never inside sequence, so no variant is split between two chunks.
set -euo pipefail
export PATH=/home/ahakimzadeh/miniforge3/envs/cancer/bin:$PATH
REF=/scratch/ahakimzadeh/Alicia_nature_data/reference/V1.2_gatk/cockle_V1.2.fa
I=/scratch/ahakimzadeh/Alicia_nature_data/variant_calling/intervals
gatk ScatterIntervalsByNs -R $REF -OT ACGT -N 50 -O $I/acgt.interval_list
gatk SplitIntervals -R $REF -L $I/acgt.interval_list --scatter-count 16 \
     --subdivision-mode BALANCING_WITHOUT_INTERVAL_SUBDIVISION_WITH_OVERFLOW -O $I/scatter16
for f in $I/scatter16/*.interval_list; do printf "%s\t%s\n" "$(basename $f)" "$(grep -v '^@' $f | awk '{s+=$3-$2+1}END{print s}')"; done | tee $I/scatter16_sizes.tsv
grep -v '^@' $I/acgt.interval_list | awk '{s+=$3-$2+1;n++}END{print n" ACGT intervals, "s" bp"}'
gatk --version | head -3
