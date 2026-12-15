# Structural variants: Manta

Manta's germline (diploid) workflow, run per sample on the same BAMs as the GVCFs. Calls are
per sample; a cohort-level merge comes afterwards.

| script | what it does |
|---|---|
| `make_callregions.sh` | Builds the `--callRegions` BED from the reference index: the 19 chromosomes, leaving out the mitochondrion (14.9 kb, where paired-end SV calling has no meaning). |
| `manta_sv.sbatch` | Array job, one sample per task, 8 CPUs: publishes `diploidSV` (the scored callset), `candidateSV` (unscored breakend candidates) and the Manta stats files. |

Manta defaults otherwise, so its high-depth filter (regions above 3× the chromosome median
depth are skipped) stays on.

## Running it

```bash
# one time: the call regions
bash make_callregions.sh

# per-sample structural variants
OUT=/path/to/results sbatch --array=1-563%8 manta_sv.sbatch
```

Results land in `OUT/SV` and `OUT/QC`.

## Caveats for the analysis

- **WGA libraries.** Multiple-displacement amplification produces chimeric molecules, which
  look like real breakpoint-spanning read pairs. SV calls from WGA libraries need separate
  treatment from the native ones; `dna_prep` is carried in every QC row for that reason.
- **Depth.** At a median of 10.6 GB of gzipped FASTQ over a 755 Mbp genome, germline SV
  sensitivity is adequate but not uniform. The smallest library (about 4× depth) gave 20,117
  records, of which 5,064 pass Manta's filters, with most genotypes homozygous-alternate; that
  may partly reflect the reference being a different individual and low-depth genotyping.
  `chrom_depth` is recorded per sample, and very large PASS calls need a manual look.
