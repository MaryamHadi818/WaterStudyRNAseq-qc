# WaterStudyRNAseq-qc

Quality control pipeline for the WaterStudyRNAseq project. Covers FastQC, samtools flagstat/stats/idxstats, Picard MarkDuplicates + InsertSizeMetrics, featureCounts summary parsing, STAR log parsing, and MultiQC aggregation.

## Project context
72-sample water-stress RNA-seq experiment on *Metrosideros polymorpha* var. *incana*. Runs on cherry-creek HPC (NSCEE). Conda environments: `qctools` (FastQC, samtools, Picard), `myenv` (MultiQC, pandas).

## Repository structure

```
WaterStudyRNAseq-qc/
├── pbs/
│   ├── fastqc_commongarden.pbs        # FastQC on common-garden samples (separate project)
│   ├── run_qc_backfill_array.pbs      # PBS array: one job per sample → calls run_qc_backfill_one_sample.sh
│   └── run_qc_backfill_aggregate.pbs  # Aggregates per-sample metrics + runs MultiQC
└── scripts/
    ├── extendsamplesheet.sh           # Appends FASTQ paths to qc_master.tsv → samplesheet_with_fastq.tsv
    ├── run_qc_backfill_one_sample.sh  # Per-sample QC worker (FastQC, samtools, Picard)
    └── aggregate_qc_backfill.py       # Parses per-sample QC outputs → qc_all_metrics.tsv
```

## Workflow

```
qc_master.tsv  (sample_id | bam | star_log | fc_summary)
      │
      ▼
extendsamplesheet.sh
      │  adds fastq_r1 / fastq_r2 columns
      ▼
samplesheet_with_fastq.tsv
      │
      ▼  (PBS array job)
run_qc_backfill_array.pbs ──► run_qc_backfill_one_sample.sh  (× N samples)
      │                              ├── FastQC (R1 + R2)
      │                              ├── samtools flagstat / stats / idxstats
      │                              └── Picard AddRG → MarkDuplicates → InsertSizeMetrics
      ▼
run_qc_backfill_aggregate.pbs
      ├── aggregate_qc_backfill.py  → qc_all_metrics.tsv
      └── MultiQC                  → waterstudy_qc_multiqc.html
```

## Script details

### PBS jobs (`pbs/`)

| File | Queue directives | Description |
|------|-----------------|-------------|
| `fastqc_commongarden.pbs` | 1 node, 64 GB, 8 CPUs, 12 h | FastQC loop over all common-garden sample directories. |
| `run_qc_backfill_array.pbs` | 1 node, 48 GB, 12 CPUs, 12 h | PBS array dispatcher. Reads row `PBS_ARRAY_INDEX+1` from samplesheet and passes args to the worker script. Logs to `logs/{sample}.{jobid}.out/err`. |
| `run_qc_backfill_aggregate.pbs` | 1 node, 16 GB, 4 CPUs, 3 h | Runs `aggregate_qc_backfill.py` (pandas env) then MultiQC (qc env). |

### Shell scripts (`scripts/`)

| File | Description |
|------|-------------|
| `extendsamplesheet.sh` | Reads `qc_master.tsv`, looks up merged FASTQ paths under `merged_fastq_files/{sample}/`, writes `samplesheet_with_fastq.tsv`. |
| `run_qc_backfill_one_sample.sh` | Per-sample worker. Accepts `--sample-id`, `--bam`, `--star-log`, `--fc-summary`, `--fastq-r1`, `--fastq-r2`. Runs FastQC, samtools, Picard. Writes provenance log. |

### Python (`scripts/`)

| File | Description |
|------|-------------|
| `aggregate_qc_backfill.py` | Parses per-sample outputs (STAR log, featureCounts summary, flagstat TSV, idxstats) and left-joins new metrics onto `qc_master.tsv` → `qc_all_metrics.tsv`. |

## Usage

```bash
# Step 1 — build samplesheet
bash scripts/extendsamplesheet.sh          # requires qc_master.tsv in CWD

# Step 2 — run per-sample QC (N = number of data rows in samplesheet)
N=$(( $(wc -l < samplesheet_with_fastq.tsv) - 1 ))
qsub -J 1-${N} -v SAMPLESHEET=samplesheet_with_fastq.tsv pbs/run_qc_backfill_array.pbs

# Step 3 — aggregate + MultiQC (after array completes)
qsub -v SAMPLESHEET=samplesheet_with_fastq.tsv pbs/run_qc_backfill_aggregate.pbs
```

## Output directories

```
/storage/stacylab/WaterStudyRNAseq/qc_backfill_results/
├── per_sample/{sample_id}/
│   ├── fastqc/         ← FastQC .html + .zip
│   ├── star/           ← symlink to STAR Log.final.out
│   ├── featurecounts/  ← symlink to featureCounts .summary
│   ├── samtools/       ← flagstat.tsv, stats.txt, idxstats.txt
│   ├── picard/         ← markdup metrics, insert size metrics
│   └── provenance/     ← run_info.txt, {sample}.done
├── multiqc/
│   └── waterstudy_qc_multiqc.html
└── qc_all_metrics.tsv
```

## Dependencies

| Tool | Conda env |
|------|-----------|
| FastQC | `qctools` |
| samtools | `qctools` |
| Picard | `qctools` |
| MultiQC | `qc` |
| Python 3 / pandas | `myenv` |
