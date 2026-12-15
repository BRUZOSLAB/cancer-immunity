# Short variants: HaplotypeCaller GVCF

One GVCF per sample, joint genotyping later. No BQSR: there is no known-sites resource for this
species, and bootstrapping one was judged riskier than leaving base qualities as the sequencer
reported them.

| script | what it does |
|---|---|
| `make_intervals.sbatch` | `ScatterIntervalsByNs -OT ACGT -N 50`, then `SplitIntervals --scatter-count 16` (`BALANCING_WITHOUT_INTERVAL_SUBDIVISION_WITH_OVERFLOW`). Chunks are cut only at runs of ≥50 N, never inside sequence, so no variant is split across chunks. |
| `make_intervals64.sbatch` | The same at 64 chunks, for the one outsized sample. |
| `hc_gvcf.sbatch` | Array job, one sample per task: 16 `HaplotypeCaller -ERC GVCF` processes in parallel (one pair-HMM thread and a 3 GB heap each), then `MergeVcfs`, then `ValidateVariants --validate-GVCF` over the whole ACGT interval list. |
| `hc_bigsample_chunk.sbatch` | The same calling as 64 independent one-CPU array tasks, for `ENCE16_BNg14` (117.8 GB of FASTQ, about 100 h at 16 CPUs as a single task). |
| `hc_bigsample_merge.sbatch` | Waits for all 64 chunks, re-checks each chunk's md5, merges, validates and publishes. |

Settings are GATK defaults apart from `-ERC GVCF`, diploid ploidy and
`--native-pair-hmm-threads 1`: mapping quality ≥ 20, base quality ≥ 10, `NotDuplicateReadFilter`
on.

## Running it

```bash
# one time: the interval lists
sbatch make_intervals.sbatch

# per-sample GVCFs, 16 tasks at a time (the largest sample is run separately, below)
OUT=/path/to/results sbatch --array=2-462%16 hc_gvcf.sbatch

# the outsized sample: 64 chunks, then the merge once all are done
S=<sample> OUT=/path/to/results sbatch --array=0-63 hc_bigsample_chunk.sbatch
S=<sample> OUT=/path/to/results sbatch --dependency=afterok:<chunk job id> hc_bigsample_merge.sbatch
```

Results land in `OUT/GVCF` and `OUT/QC`.
