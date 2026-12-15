#!/usr/bin/env bash
#SBATCH --job-name=hcBigChunk
#SBATCH --partition=slurm
#SBATCH --exclude=slurm-001,slurm-002,slurm-003,slurm-102,slurm-103,slurm-104,slurm-105,slurm-201,slurm-203,slurm-301,slurm-302,slurm-404
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=48:00:00
#SBATCH --output=/scratch/ahakimzadeh/variant_calling/logs/%x_%A_%a.out
#SBATCH --chdir=/tmp
# -----------------------------------------------------------------------------
# Germline calling for ONE very large sample, split into 64 genome chunks (array 0-63, one chunk each).
# Same calling as hc_gvcf.sbatch (GATK 4.6.2.0 HaplotypeCaller -ERC GVCF, diploid, no BQSR); only the
# scatter is finer (scatter64, cut only at runs of >= 50 N), so each chunk fits in the 48 h limit.
# Each chunk GVCF is copied to $OUT/tmp_<sample>/ with an md5 read back; hc_bigsample_merge.sbatch
# then merges, validates and publishes it like every other sample.
#
# Env: S (sample), OUT (destination folder).
# -----------------------------------------------------------------------------
set -euo pipefail
export PATH=/home/ahakimzadeh/miniforge3/envs/cancer/bin:$PATH
V=/scratch/ahakimzadeh/variant_calling
S=${S:?set S}; OUT=${OUT:?set OUT}
REF=/scratch/ahakimzadeh/ref/V1.2_gatk/cockle_V1.2.fa
BAM=/marine-cancers/05_SEQUENCING-DATA/0502_alignments/20261126_cockle-BTN_Hakimzadeh/BAM/$S.bam
k=$(printf "%04d-scattered" "$SLURM_ARRAY_TASK_ID")
IL=$V/intervals/scatter64/$k.interval_list
T=$OUT/tmp_$S
echo "$(date '+%F %T') start $S chunk $k on $(hostname)"
[[ -s $IL ]] || { echo "missing $IL"; exit 1; }
if [[ -s $T/$S.$k.done ]]; then echo "chunk already done, skipping"; exit 0; fi

# the share dropped once (2026-12-08); wait up to 30 min for it before giving up
for try in $(seq 1 30); do [[ -s $BAM && -s $BAM.bai ]] && break; echo "$(date '+%F %T') BAM not visible, waiting ($try/30)"; sleep 60; done
[[ -s $BAM && -s $BAM.bai ]] || { echo "missing BAM or index for $S"; exit 1; }
samtools view -H "$BAM" | grep -q "SM:$S" || { echo "read group SM is not $S"; exit 1; }

W=$V/work/${S}_$k; rm -rf "$W"; mkdir -p "$W"
t0=$(date +%s)
gatk --java-options "-Xmx6g -XX:ParallelGCThreads=1 -Djava.io.tmpdir=$W" HaplotypeCaller \
   -R "$REF" -I "$BAM" -L "$IL" -ERC GVCF --native-pair-hmm-threads 1 \
   -O "$W/$S.$k.g.vcf.gz" > "$W/$S.$k.hc.log" 2>&1 || { echo "HC FAILED chunk $k"; tail -20 "$W/$S.$k.hc.log"; exit 1; }
t1=$(date +%s); echo "$(date '+%F %T') HaplotypeCaller done, $(( (t1-t0)/60 )) min"

mkdir -p "$T"
st=OK
for f in "$S.$k.g.vcf.gz" "$S.$k.g.vcf.gz.tbi" "$S.$k.hc.log"; do
  m=$(md5sum "$W/$f" | cut -d' ' -f1)
  rsync -t --chmod=F664 --whole-file "$W/$f" "$T/$f"
  g=$(dd if="$T/$f" bs=16M iflag=direct status=none | md5sum | cut -d' ' -f1)
  [[ "$m" == "$g" ]] || st=MD5_MISMATCH
  if [[ $f == *.g.vcf.gz ]]; then md5g=$m; fi
done
[[ $st == OK ]] || { echo "COPY MD5 MISMATCH; local copy kept in $W"; exit 1; }
printf "%s\t%s\t%s\t%s\t%s\n" "$k" "$(hostname)" "$(( (t1-t0)/60 ))" "$md5g" OK > "$T/$S.$k.done"
rm -rf "$W"
echo "$(date '+%F %T') done $S chunk $k"
