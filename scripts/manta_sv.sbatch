#!/usr/bin/env bash
#SBATCH --job-name=mantaSV
#SBATCH --partition=slurm
#SBATCH --exclude=slurm-001,slurm-002,slurm-003,slurm-102,slurm-103,slurm-104,slurm-105,slurm-201,slurm-203,slurm-301,slurm-302,slurm-404
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=48:00:00
#SBATCH --output=/scratch/ahakimzadeh/variant_calling/logs/%x_%A_%a.out
#SBATCH --chdir=/tmp
# -----------------------------------------------------------------------------
# Structural variants, one sample per array task (row SLURM_ARRAY_TASK_ID of $SHEET).
#
#   Manta 1.6.0 germline (diploid) workflow on the same verified BAMs as the GVCFs
#   (bwa-mem2, duplicates flagged; Manta ignores duplicate-flagged reads).
#   --callRegions restricts calling to the 19 chromosomes; the 14.9 kb contig
#   OX401423.1 (mitochondrion) is left out: paired-end SV calling is meaningless there.
#   Defaults otherwise, so Manta's high-depth filter (>3x chromosome median) stays on.
#   No joint/pedigree calling: one VCF per sample, merged into a cohort callset later.
#
#   Published per sample: diploidSV (the scored germline callset), candidateSV
#   (unscored breakend candidates, for sensitivity work) and the Manta stats files.
#   Copies are md5-verified by reading them back with O_DIRECT; local work removed after.
#
# Env: SHEET (default sv_samples.tsv), OUT (destination folder; required).
# Runs only on nodes with the staged reference (/scratch/ahakimzadeh/ref/V1.2_gatk) and the share.
# -----------------------------------------------------------------------------
set -euo pipefail
export PATH=/home/ahakimzadeh/miniforge3/envs/cancer/bin:$PATH   # samtools, bcftools, rsync
V=/scratch/ahakimzadeh/variant_calling
SHEET=${SHEET:-$V/sv_samples.tsv}
OUT=${OUT:?set OUT}
REF=/scratch/ahakimzadeh/ref/V1.2_gatk/cockle_V1.2.fa
BAMDIR=/marine-cancers/05_SEQUENCING-DATA/0502_alignments/20261126_cockle-BTN_Hakimzadeh/BAM
CALLREG=$V/sv/callRegions.bed.gz
T=${SLURM_CPUS_PER_TASK:-8}
MEMGB=$(( ${SLURM_MEM_PER_NODE:-24576} / 1024 ))
SVENV=/home/ahakimzadeh/miniforge3/envs/sv   # Manta 1.6.0 needs python 2.7: its own env

IFS=$'\t' read -r IDX S GROUP PREP GB < <(awk -F'\t' -v i="$SLURM_ARRAY_TASK_ID" 'NR>1 && $1==i' "$SHEET")
[[ -n "${S:-}" ]] || { echo "no row $SLURM_ARRAY_TASK_ID"; exit 1; }
echo "$(date '+%F %T') start $S ($GROUP, $PREP, $GB GB fastq) on $(hostname), $T cpus, ${MEMGB}G"
if [[ -s "$OUT/QC/$S.manta.tsv" ]] && awk -F'\t' 'NR==2 && $NF=="OK"{f=1} END{exit !f}' "$OUT/QC/$S.manta.tsv"; then
    echo "already done and verified, skipping"; exit 0; fi
[[ -x "$SVENV/bin/configManta.py" ]] || { echo "Manta not found in $SVENV"; exit 1; }
[[ -s $CALLREG && -s $CALLREG.tbi ]] || { echo "missing callRegions on this node"; exit 1; }

BAM=$BAMDIR/$S.bam
# the share (ceph via autofs) has dropped out before and every queued task then failed in 1 s;
# wait up to 30 min for it to come back before giving up
for try in $(seq 1 30); do [[ -s $BAM && -s $BAM.bai ]] && break; echo "$(date '+%F %T') BAM not visible, waiting ($try/30)"; sleep 60; done
[[ -s $BAM && -s $BAM.bai ]] || { echo "missing BAM or index for $S"; exit 1; }
samtools view -H "$BAM" | grep -q "SM:$S" || { echo "read group SM is not $S"; exit 1; }

W=$V/sv_work/$S; rm -rf "$W"; mkdir -p "$V/sv_work"

t0=$(date +%s)
PATH=$SVENV/bin:$PATH "$SVENV/bin/configManta.py" --bam "$BAM" --referenceFasta "$REF" --callRegions "$CALLREG" \
    --runDir "$W" > "$V/sv_work/$S.config.log" 2>&1 \
  || { echo "configManta failed"; cat "$V/sv_work/$S.config.log"; exit 1; }
mv "$V/sv_work/$S.config.log" "$W/config.log"
PATH=$SVENV/bin:$PATH "$W/runWorkflow.py" -m local -j "$T" -g "$MEMGB" > "$W/workflow.log" 2>&1 \
  || { echo "MANTA FAILED"; tail -40 "$W/workflow.log"; exit 1; }
t1=$(date +%s); echo "$(date '+%F %T') Manta done, $(( (t1-t0)/60 )) min"

R=$W/results/variants
D=$R/diploidSV.vcf.gz
[[ -s $D && -s $D.tbi ]] || { echo "no diploidSV output"; exit 1; }
bcftools index -s "$D" > /dev/null || { echo "diploidSV index unreadable"; exit 1; }

# one pass over the VCF: records per SV type, and how many passed Manta's own filters
read -r total pass del dup ins inv bnd < <(
  bcftools query -f '%FILTER\t%INFO/SVTYPE\n' "$D" |
  awk -F'\t' '{n++; if ($1=="PASS") p++; c[$2]++}
              END{printf "%d %d %d %d %d %d %d\n", n, p, c["DEL"], c["DUP"], c["INS"], c["INV"], c["BND"]}')
depth=NA
[[ -s "$W/workspace/chromDepth.txt" ]] && depth=$(awk 'NR==1{print $2}' "$W/workspace/chromDepth.txt")
echo "$(date '+%F %T') $total SV records ($pass PASS): DEL=$del DUP=$dup INS=$ins INV=$inv BND=$bnd, chrom depth $depth"

mkdir -p "$OUT/SV" "$OUT/QC"
# copy to the share and verify by reading the copy back with O_DIRECT; prints the md5, fails on mismatch
publish() {
    local src=$1 dst=$2 m got
    m=$(md5sum "$src" | cut -d' ' -f1)
    rsync -t --chmod=F664 --whole-file "$src" "$OUT/SV/$dst"
    got=$(dd if="$OUT/SV/$dst" bs=16M iflag=direct status=none | md5sum | cut -d' ' -f1)
    echo "$m"
    [[ "$got" == "$m" ]]
}
status=OK
md5d=$(publish "$D" "$S.diploidSV.vcf.gz")                  || status=MD5_MISMATCH
md5t=$(publish "$D.tbi" "$S.diploidSV.vcf.gz.tbi")          || status=MD5_MISMATCH
publish "$R/candidateSV.vcf.gz" "$S.candidateSV.vcf.gz" > /dev/null         || status=MD5_MISMATCH
publish "$R/candidateSV.vcf.gz.tbi" "$S.candidateSV.vcf.gz.tbi" > /dev/null || status=MD5_MISMATCH

logs=(results/stats config.log workflow.log)
[[ -s "$W/workspace/chromDepth.txt" ]] && logs+=(workspace/chromDepth.txt)
tar -czf "$W/$S.manta_logs.tar.gz" -C "$W" "${logs[@]}"
rsync -t --chmod=F664 "$W/$S.manta_logs.tar.gz" "$OUT/QC/"
printf "sample\tgroup\tdna_prep\tnode\tmanta_minutes\tsv_records\tpass_records\tDEL\tDUP\tINS\tINV\tBND\tchrom_depth\tvcf_bytes\tvcf_md5\ttbi_md5\tstatus\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
  "$S" "$GROUP" "$PREP" "$(hostname)" "$(( (t1-t0)/60 ))" "$total" "$pass" \
  "$del" "$dup" "$ins" "$inv" "$bnd" "$depth" "$(stat -c %s "$D")" "$md5d" "$md5t" "$status" > "$W/$S.manta.tsv"
rsync -t --chmod=F664 "$W/$S.manta.tsv" "$OUT/QC/$S.manta.tsv"
[[ $status == OK ]] || { echo "COPY MD5 MISMATCH; local copy kept in $W"; exit 1; }
rm -rf "$W"
echo "$(date '+%F %T') done $S"
