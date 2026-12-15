#!/usr/bin/env bash
#SBATCH --job-name=hcBigMerge
#SBATCH --partition=slurm
#SBATCH --exclude=slurm-001,slurm-002,slurm-003,slurm-102,slurm-103,slurm-104,slurm-105,slurm-201,slurm-203,slurm-301,slurm-302,slurm-404
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/ahakimzadeh/variant_calling/logs/%x_%j.out
#SBATCH --chdir=/tmp
# -----------------------------------------------------------------------------
# Second step for the one very large sample: check all 64 chunk GVCFs from hc_bigsample_chunk.sbatch
# (md5 again), MergeVcfs, ValidateVariants --validate-GVCF over the whole genome, then publish to
# $OUT/GVCF and write the same QC row as hc_gvcf.sbatch (hc_minutes = slowest chunk; node = "64 chunks").
# The temporary chunk folder $OUT/tmp_<sample> is removed only after the final md5 check passes.
#
# Env: S (sample), OUT (destination folder), GROUP, PREP.
# -----------------------------------------------------------------------------
set -euo pipefail
export PATH=/home/ahakimzadeh/miniforge3/envs/cancer/bin:$PATH
V=/scratch/ahakimzadeh/variant_calling
S=${S:?set S}; OUT=${OUT:?set OUT}; GROUP=${GROUP:-healthy}; PREP=${PREP:-native}
REF=/scratch/ahakimzadeh/ref/V1.2_gatk/cockle_V1.2.fa
T=$OUT/tmp_$S
W=$V/work/${S}_merge; rm -rf "$W"; mkdir -p "$W"
echo "$(date '+%F %T') merge $S on $(hostname)"

n=$( (ls "$T"/$S.*-scattered.done 2>/dev/null || true) | wc -l)
[[ $n -eq 64 ]] || { echo "only $n of 64 chunks done"; exit 1; }
cat "$T"/$S.*-scattered.done | sort > "$W/chunks.tsv"
while IFS=$'\t' read -r k node min md5 st; do
  rsync -t --whole-file "$T/$S.$k.g.vcf.gz" "$T/$S.$k.g.vcf.gz.tbi" "$T/$S.$k.hc.log" "$W/"
  [[ $(md5sum "$W/$S.$k.g.vcf.gz" | cut -d' ' -f1) == "$md5" ]] || { echo "md5 mismatch chunk $k"; exit 1; }
done < "$W/chunks.tsv"
maxmin=$(cut -f3 "$W/chunks.tsv" | sort -n | tail -1)

ls "$W"/$S.*-scattered.g.vcf.gz | sort | sed 's/^/-I /' | tr '\n' ' ' > "$W/inputs.args"
gatk --java-options "-Xmx8g" MergeVcfs --arguments_file "$W/inputs.args" -O "$W/$S.g.vcf.gz" > "$W/$S.merge.log" 2>&1
gatk --java-options "-Xmx8g" ValidateVariants -R "$REF" -V "$W/$S.g.vcf.gz" --validate-GVCF -L "$V/intervals/acgt.interval_list" > "$W/$S.validate.log" 2>&1 \
  || { echo "VALIDATION FAILED"; tail -20 "$W/$S.validate.log"; exit 1; }
var=$(bcftools view -H -i 'ALT!="<NON_REF>"' "$W/$S.g.vcf.gz" | wc -l)
blocks=$(bcftools view -H "$W/$S.g.vcf.gz" | wc -l)
echo "$(date '+%F %T') merged + validated: $blocks records, $var with a non-reference allele; slowest chunk $maxmin min"

md5g=$(md5sum "$W/$S.g.vcf.gz" | cut -d' ' -f1); md5t=$(md5sum "$W/$S.g.vcf.gz.tbi" | cut -d' ' -f1)
mkdir -p "$OUT/GVCF" "$OUT/QC"
for f in "$S.g.vcf.gz" "$S.g.vcf.gz.tbi"; do rsync -t --chmod=F664 --whole-file "$W/$f" "$OUT/GVCF/$f"; done
got=$(dd if="$OUT/GVCF/$S.g.vcf.gz" bs=16M iflag=direct status=none | md5sum | cut -d' ' -f1)
gott=$(dd if="$OUT/GVCF/$S.g.vcf.gz.tbi" bs=16M iflag=direct status=none | md5sum | cut -d' ' -f1)
status=OK; [[ "$got" == "$md5g" && "$gott" == "$md5t" ]] || status=MD5_MISMATCH
cp "$W/chunks.tsv" "$W/$S.chunks.log"
tar -czf "$W/$S.hc_logs.tar.gz" -C "$W" $(cd "$W" && ls *.log)
rsync -t --chmod=F664 "$W/$S.hc_logs.tar.gz" "$OUT/QC/"
printf "sample\tgroup\tdna_prep\tnode\thc_minutes\trecords\tnonref_records\tgvcf_bytes\tgvcf_md5\ttbi_md5\tstatus\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
  "$S" "$GROUP" "$PREP" "64 chunks" "$maxmin" "$blocks" "$var" "$(stat -c %s "$W/$S.g.vcf.gz")" "$md5g" "$md5t" "$status" > "$W/$S.hc.tsv"
rsync -t --chmod=F664 "$W/$S.hc.tsv" "$OUT/QC/$S.hc.tsv"
[[ $status == OK ]] || { echo "COPY MD5 MISMATCH; local copy kept in $W, chunks kept in $T"; exit 1; }
rm -rf "$T" "$W"
echo "$(date '+%F %T') done $S"
