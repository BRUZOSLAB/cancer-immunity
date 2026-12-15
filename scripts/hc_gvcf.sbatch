#!/usr/bin/env bash
#SBATCH --job-name=hcGVCF
#SBATCH --partition=slurm
#SBATCH --exclude=slurm-001,slurm-002,slurm-003,slurm-102,slurm-103,slurm-104,slurm-105,slurm-201,slurm-203,slurm-301,slurm-302,slurm-404
#SBATCH --cpus-per-task=16
#SBATCH --mem=72G
#SBATCH --time=48:00:00
#SBATCH --output=/scratch/ahakimzadeh/variant_calling/logs/%x_%A_%a.out
#SBATCH --chdir=/tmp
# -----------------------------------------------------------------------------
# Germline calling, step 1: one GVCF per sample (row SLURM_ARRAY_TASK_ID of $SHEET).
#
#   GATK 4.6.2.0 HaplotypeCaller -ERC GVCF, diploid, defaults otherwise; 16 interval chunks in parallel
#   (cut only at N runs), then MergeVcfs, then ValidateVariants --validate-GVCF over the whole genome.
#   No BQSR: there is no known-sites resource for C. edule.
#   Input: the verified BAMs on the share (bwa-mem2, duplicates marked; HC skips duplicate-flagged reads).
#   The GVCF is copied to $OUT (temp name + rename), md5 read back with O_DIRECT; local work removed after.
#
# Env: SHEET (default healthy_samples.tsv), OUT (destination folder; required).
# Runs only on nodes with the staged reference (/scratch/ahakimzadeh/ref/V1.2_gatk) and the share.
# -----------------------------------------------------------------------------
set -euo pipefail
export PATH=/home/ahakimzadeh/miniforge3/envs/cancer/bin:$PATH
V=/scratch/ahakimzadeh/variant_calling
SHEET=${SHEET:-$V/healthy_samples.tsv}
OUT=${OUT:?set OUT}
REF=/scratch/ahakimzadeh/ref/V1.2_gatk/cockle_V1.2.fa
BAMDIR=/marine-cancers/05_SEQUENCING-DATA/0502_alignments/20261126_cockle-BTN_Hakimzadeh/BAM
IV=$V/intervals
T=${SLURM_CPUS_PER_TASK:-16}

IFS=$'\t' read -r IDX S GROUP PREP GB < <(awk -F'\t' -v i="$SLURM_ARRAY_TASK_ID" 'NR>1 && $1==i' "$SHEET")
[[ -n "${S:-}" ]] || { echo "no row $SLURM_ARRAY_TASK_ID"; exit 1; }
echo "$(date '+%F %T') start $S ($GROUP, $PREP, $GB GB fastq) on $(hostname), $T cpus"
if [[ -s "$OUT/QC/$S.hc.tsv" ]] && awk -F'\t' 'NR==2 && $NF=="OK"{f=1} END{exit !f}' "$OUT/QC/$S.hc.tsv"; then
    echo "already done and verified, skipping"; exit 0; fi

BAM=$BAMDIR/$S.bam
# the share (ceph via autofs) dropped once (2026-12-08 09:04) and every queued task then failed in 1 s;
# wait up to 30 min for it to come back before giving up
for try in $(seq 1 30); do [[ -s $BAM && -s $BAM.bai ]] && break; echo "$(date '+%F %T') BAM not visible, waiting ($try/30)"; sleep 60; done
[[ -s $BAM && -s $BAM.bai ]] || { echo "missing BAM or index for $S"; exit 1; }
samtools view -H "$BAM" | grep -q "SM:$S" || { echo "read group SM is not $S"; exit 1; }
W=/scratch/ahakimzadeh/variant_calling/work/$S; rm -rf "$W"; mkdir -p "$W"
export REF BAM W S

# 16 chunks in parallel, one thread each (pair-HMM 1 thread), 3 GB heap each
t0=$(date +%s)
ls $IV/scatter16/*.interval_list | xargs -P "$T" -I{} bash -c '
  k=$(basename {} .interval_list)
  gatk --java-options "-Xmx3g -XX:ParallelGCThreads=1 -Djava.io.tmpdir=$W" HaplotypeCaller \
     -R "$REF" -I "$BAM" -L {} -ERC GVCF --native-pair-hmm-threads 1 \
     -O "$W/$S.$k.g.vcf.gz" > "$W/$S.$k.hc.log" 2>&1 || { echo "HC FAILED chunk $k"; tail -20 "$W/$S.$k.hc.log"; exit 255; }'
t1=$(date +%s); echo "$(date '+%F %T') HaplotypeCaller done, $(( (t1-t0)/60 )) min"

ls "$W"/$S.*-scattered.g.vcf.gz | sed 's/^/-I /' | tr '\n' ' ' > "$W/inputs.args"
gatk --java-options "-Xmx4g" MergeVcfs --arguments_file "$W/inputs.args" -O "$W/$S.g.vcf.gz" > "$W/$S.merge.log" 2>&1
gatk --java-options "-Xmx4g" ValidateVariants -R "$REF" -V "$W/$S.g.vcf.gz" --validate-GVCF -L "$IV/acgt.interval_list" > "$W/$S.validate.log" 2>&1 \
  || { echo "VALIDATION FAILED"; tail -20 "$W/$S.validate.log"; exit 1; }
var=$(bcftools view -H -i 'ALT!="<NON_REF>"' "$W/$S.g.vcf.gz" | wc -l)
blocks=$(bcftools view -H "$W/$S.g.vcf.gz" | wc -l)
echo "$(date '+%F %T') merged + validated: $blocks records, $var with a non-reference allele"

md5g=$(md5sum "$W/$S.g.vcf.gz" | cut -d' ' -f1); md5t=$(md5sum "$W/$S.g.vcf.gz.tbi" | cut -d' ' -f1)
mkdir -p "$OUT/GVCF" "$OUT/QC"
for f in "$S.g.vcf.gz" "$S.g.vcf.gz.tbi"; do rsync -t --chmod=F664 --whole-file "$W/$f" "$OUT/GVCF/$f"; done
got=$(dd if="$OUT/GVCF/$S.g.vcf.gz" bs=16M iflag=direct status=none | md5sum | cut -d' ' -f1)
gott=$(dd if="$OUT/GVCF/$S.g.vcf.gz.tbi" bs=16M iflag=direct status=none | md5sum | cut -d' ' -f1)
status=OK; [[ "$got" == "$md5g" && "$gott" == "$md5t" ]] || status=MD5_MISMATCH
tar -czf "$W/$S.hc_logs.tar.gz" -C "$W" $(cd "$W" && ls *.log)
rsync -t --chmod=F664 "$W/$S.hc_logs.tar.gz" "$OUT/QC/"
printf "sample\tgroup\tdna_prep\tnode\thc_minutes\trecords\tnonref_records\tgvcf_bytes\tgvcf_md5\ttbi_md5\tstatus\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
  "$S" "$GROUP" "$PREP" "$(hostname)" "$(( (t1-t0)/60 ))" "$blocks" "$var" "$(stat -c %s "$W/$S.g.vcf.gz")" "$md5g" "$md5t" "$status" > "$W/$S.hc.tsv"
rsync -t --chmod=F664 "$W/$S.hc.tsv" "$OUT/QC/$S.hc.tsv"
[[ $status == OK ]] || { echo "COPY MD5 MISMATCH; local copy kept in $W"; exit 1; }
rm -rf "$W"
echo "$(date '+%F %T') done $S"
