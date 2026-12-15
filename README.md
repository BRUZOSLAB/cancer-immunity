# cancer-immunity

Germline variant calling for the cockle (*Cerastoderma edule*) BTN cohort: SNVs and short
indels with GATK HaplotypeCaller, structural variants with Manta.

These are the Slurm job scripts as they ran on the lab cluster. Paths are site-specific
(`/scratch/<user>/...` for node-local work, `/marine-cancers/...` for the group share);
they are kept verbatim rather than parameterized so the record matches what produced the
results. To run elsewhere, edit the paths at the top of each script.

```
scripts/
  make_intervals.sbatch        16 HaplotypeCaller interval chunks, cut only at runs of N
  make_intervals64.sbatch      the same at 64 chunks, for the one outsized sample
  hc_gvcf.sbatch               HaplotypeCaller -ERC GVCF, one sample per array task
  hc_bigsample_chunk.sbatch    the same calling split into 64 one-CPU tasks
  hc_bigsample_merge.sbatch    merge, validate and publish those 64 chunks
  make_callregions.sh          Manta --callRegions: the 19 chromosomes
  manta_sv.sbatch              Manta germline SV, one sample per array task
```

## Cohort and inputs

563 whole-genome libraries: 462 healthy, 61 tumor (hemolymph), 38 matched host tissue,
2 unmatched host. Median 10.6 GB of gzipped FASTQ per library (range 2.1–117.8 GB);
both native and WGA (whole-genome-amplified) preparations.

Alignments are the project's verified BAMs: `bwa-mem2 -K 1e8 -Y` against the chromosome-level
assembly `cockle_V1.2` (19 chromosomes, 755,475,726 bp, plus the 14,943 bp mitochondrion
`OX401423.1`), then `samtools fixmate -m` → `sort` → `markdup -s`. Duplicates are **flagged,
not removed**; both callers skip duplicate-flagged reads by default.

## Short variants: HaplotypeCaller GVCF

One GVCF per sample, joint genotyping later. No BQSR — there is no known-sites resource for
this species, and bootstrapping one was judged riskier than leaving base qualities as the
sequencer reported them.

| script | what it does |
|---|---|
| `scripts/make_intervals.sbatch` | `ScatterIntervalsByNs -OT ACGT -N 50`, then `SplitIntervals --scatter-count 16` (`BALANCING_WITHOUT_INTERVAL_SUBDIVISION_WITH_OVERFLOW`). Chunks are cut only at runs of ≥50 N, never inside sequence, so no variant is split across chunks. |
| `scripts/make_intervals64.sbatch` | The same, at 64 chunks, for the one outsized sample. |
| `scripts/hc_gvcf.sbatch` | Array job, one sample per task: 16 `HaplotypeCaller -ERC GVCF` processes in parallel (one pair-HMM thread and a 3 GB heap each), then `MergeVcfs`, then `ValidateVariants --validate-GVCF` over the whole ACGT interval list. |
| `scripts/hc_bigsample_chunk.sbatch` | The same calling, but 64 independent one-CPU array tasks, for `ENCE16_BNg14` (117.8 GB of FASTQ, ~100 h at 16 CPUs as a single task). |
| `scripts/hc_bigsample_merge.sbatch` | Waits for all 64 chunks, re-checks each chunk's md5, merges, validates and publishes. |

Settings are GATK defaults apart from `-ERC GVCF`, diploid ploidy and
`--native-pair-hmm-threads 1`: mapping quality ≥ 20, base quality ≥ 10,
`NotDuplicateReadFilter` on.

## Structural variants: Manta

| script | what it does |
|---|---|
| `scripts/make_callregions.sh` | Builds the `--callRegions` BED from the reference index: the 19 chromosomes, leaving out the mitochondrion. |
| `scripts/manta_sv.sbatch` | Array job, one sample per task: Manta's germline (diploid) workflow at 8 CPUs, publishing `diploidSV` (the scored callset), `candidateSV` (unscored breakend candidates) and the Manta stats files. |

Manta defaults otherwise, so the high-depth filter (regions above 3× the chromosome median
depth are skipped) stays on. Manta is run per sample rather than jointly; the per-sample
callsets are merged into a cohort callset afterwards.

Two caveats carried forward to the SV analysis:

- **WGA libraries.** Multiple-displacement amplification produces chimeric molecules, which
  look like real breakpoint-spanning read pairs. SV calls from WGA libraries need separate
  treatment from the native ones; `dna_prep` is carried in every QC row for exactly this.
- **Depth.** At a median ~10.6 GB of gzipped FASTQ over a 755 Mbp genome, germline SV
  sensitivity is adequate but not uniform; the six smallest libraries are near the floor
  where Manta's paired-end evidence thins out. `chrom_depth` is recorded per sample.

## Output handling

Both pipelines write to node-local scratch, copy results to the group share, then read the
copy back with `dd iflag=direct` and compare md5s before deleting the local work. Each sample
gets a one-row QC TSV (runtime, record counts, file size, md5s, status) and a tarball of its
logs. A task whose QC row already reads `OK` exits immediately, so an array can be
resubmitted without redoing finished samples.

Both scripts also wait up to 30 minutes for the input BAM to appear. The share is Ceph over
autofs and has dropped out mid-run before, which failed every queued task within a second.

## Software

| tool | version |
|---|---|
| GATK | 4.6.2.0 (OpenJDK 17) |
| Manta | 1.6.0 (needs Python 2.7, so it lives in its own conda env) |
| samtools / bcftools / htslib | 1.24 |
| bwa-mem2 (alignment, upstream of this repo) | 2.2.1 |
| Slurm | 22.05.8 |

## Running it

Each array task reads one row of a tab-separated sample sheet (`idx`, `sample`, `group`,
`dna_prep`, `fastq_gb`) selected by `SLURM_ARRAY_TASK_ID`, and writes to the folder given in
`OUT`:

```bash
# one-time: interval lists (HaplotypeCaller) and call regions (Manta)
sbatch scripts/make_intervals.sbatch
bash   scripts/make_callregions.sh

# per-sample GVCFs, 16 tasks at a time; the largest sample is run separately (see above)
OUT=/path/to/results sbatch --array=2-462%16 scripts/hc_gvcf.sbatch

# per-sample structural variants
OUT=/path/to/results sbatch --array=1-563%8 scripts/manta_sv.sbatch
```

Results land in `OUT/GVCF` or `OUT/SV` and `OUT/QC`. Resubmitting the same array is safe:
finished samples are detected from their QC row and skipped.

## Status

Healthy-cohort GVCFs are in progress (462 samples; the 117.8 GB outlier is done), followed by
the tumor and host samples through the identical pipeline. Manta has run end to end on the
smallest library (about 4× depth, 8 minutes; output checksums verified), and a median-size
library is being tested before the full SV array. Expect noisy calls at that depth: the
smallest library gives 20,117 records, of which 5,064 pass Manta's filters, and most
genotypes are homozygous-alternate, which may partly reflect the reference being a
different individual and low-depth genotyping. Calls are germline throughout: no tumor mode and no
somatic caller.

## Not in this repo

The sample sheets, BAMs, GVCFs and SV calls stay on the group share; this repository holds
only the code. Joint genotyping of the GVCFs (`GenomicsDBImport` → `GenotypeGVCFs`) and the
cohort SV merge are the next steps and are not here yet.
