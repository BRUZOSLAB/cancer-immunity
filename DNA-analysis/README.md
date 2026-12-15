# DNA analysis

Germline variant calling for the cockle (*Cerastoderma edule*) BTN cohort: short variants
with GATK HaplotypeCaller and structural variants with Manta. Both run per sample on the same
alignments, and both are germline throughout: no tumor mode and no somatic caller.

```
DNA-analysis/
  short-variants/        GATK HaplotypeCaller GVCFs (SNVs and short indels)
  structural-variants/   Manta germline SV calls
```

Each subfolder has its own README with the scripts, settings and how to run them. This page
covers what the two share.

These are the Slurm job scripts as they ran on the lab cluster. Paths are site-specific
(`/scratch/<user>/...` for node-local work, `/marine-cancers/...` for the group share); they
are kept verbatim rather than parameterized so the record matches what produced the results.
To run elsewhere, edit the paths at the top of each script.

## Cohort and inputs

563 whole-genome libraries: 462 healthy, 61 tumor (hemolymph), 38 matched host tissue,
2 unmatched host. Median 10.6 GB of gzipped FASTQ per library (range 2.1–117.8 GB); both
native and WGA (whole-genome-amplified) preparations.

Alignments are the project's verified BAMs: `bwa-mem2 -K 1e8 -Y` against the chromosome-level
assembly `cockle_V1.2` (19 chromosomes, 755,475,726 bp, plus the 14,943 bp mitochondrion
`OX401423.1`), then `samtools fixmate -m` → `sort` → `markdup -s`. Duplicates are **flagged,
not removed**; both callers skip duplicate-flagged reads by default.

## How the jobs work

Each array task reads one row of a tab-separated sample sheet (`idx`, `sample`, `group`,
`dna_prep`, `fastq_gb`), selected by `SLURM_ARRAY_TASK_ID`, and writes to the folder given in
the `OUT` variable.

- Work happens on node-local scratch. Results are copied to the group share, read back with
  `dd iflag=direct` and compared by md5 before the local work is deleted.
- Each sample gets a one-row QC TSV (runtime, record counts, file size, md5s, status) and a
  tarball of its logs.
- A task whose QC row already reads `OK` exits immediately, so an array can be resubmitted
  without redoing finished samples.
- Each task waits up to 30 minutes for its input BAM. The share is Ceph over autofs and has
  dropped out mid-run before, which failed every queued task within a second.

## Software

| tool | version |
|---|---|
| GATK | 4.6.2.0 (OpenJDK 17) |
| Manta | 1.6.0 (needs Python 2.7, so it lives in its own conda env) |
| samtools / bcftools / htslib | 1.24 |
| bwa-mem2 (alignment, upstream of this repo) | 2.2.1 |
| Slurm | 22.05.8 |

## Status (2026-12-15)

Healthy-cohort GVCFs are in progress, followed by the tumor and host samples through the same
pipeline. Manta has been run on two pilot libraries; the full SV run follows. Joint genotyping
of the GVCFs (`GenomicsDBImport` → `GenotypeGVCFs`) and the cohort-level SV merge are the next
steps and are not in this repository yet.
