#!/usr/bin/env bash
set -Eeuo pipefail

SAMPLE_ID=""
BAM=""
STAR_LOG=""
FC_SUMMARY=""
FASTQ_R1=""
FASTQ_R2=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --sample-id) SAMPLE_ID="$2"; shift 2 ;;
    --bam) BAM="$2"; shift 2 ;;
    --star-log) STAR_LOG="$2"; shift 2 ;;
    --fc-summary) FC_SUMMARY="$2"; shift 2 ;;
    --fastq-r1) FASTQ_R1="$2"; shift 2 ;;
    --fastq-r2) FASTQ_R2="$2"; shift 2 ;;
    *) echo "Unknown argument: $1" >&2; exit 2 ;;
  esac
done

if [[ -z "${SAMPLE_ID}" ]]; then
  echo "ERROR: missing --sample-id" >&2
  exit 2
fi

RESULTS_DIR="/storage/stacylab/WaterStudyRNAseq/qc_backfill_results"
THREADS=12
FASTQC_THREADS=4

SAMPLE_DIR="${RESULTS_DIR}/per_sample/${SAMPLE_ID}"
mkdir -p "${SAMPLE_DIR}"/{fastqc,star,samtools,featurecounts,picard,provenance}

module load conda
source "$(conda info --base)/etc/profile.d/conda.sh"
export HOME=/storage/stacylab/WaterStudyRNAseq/conda_home
export CONDA_PKGS_DIRS=/storage/stacylab/WaterStudyRNAseq/conda_pkgs
conda activate /storage/stacylab/WaterStudyRNAseq/conda_envs/qctools

FASTQC_BIN="$(command -v fastqc)"
SAMTOOLS_BIN="$(command -v samtools)"
PICARD_BIN="$(command -v picard)"

{
  echo "sample_id=${SAMPLE_ID}"
  echo "bam=${BAM}"
  echo "star_log=${STAR_LOG}"
  echo "fc_summary=${FC_SUMMARY}"
  echo "fastq_r1=${FASTQ_R1}"
  echo "fastq_r2=${FASTQ_R2}"
  echo "pbs_jobid=${PBS_JOBID:-NA}"
  echo "date=$(date -Is)"
  echo "FASTQC_BIN=${FASTQC_BIN}"
  echo "SAMTOOLS_BIN=${SAMTOOLS_BIN}"
  echo "PICARD_BIN=${PICARD_BIN}"
} > "${SAMPLE_DIR}/provenance/run_info.txt"

# STAR
if [[ -n "${STAR_LOG}" && -f "${STAR_LOG}" ]]; then
  ln -sf "${STAR_LOG}" "${SAMPLE_DIR}/star/${SAMPLE_ID}.Log.final.out"
else
  echo "STAR log missing or blank" >> "${SAMPLE_DIR}/provenance/run_info.txt"
fi

# featureCounts
if [[ -n "${FC_SUMMARY}" && -f "${FC_SUMMARY}" ]]; then
  ln -sf "${FC_SUMMARY}" "${SAMPLE_DIR}/featurecounts/${SAMPLE_ID}.featureCounts.summary"
else
  echo "featureCounts summary missing or blank" >> "${SAMPLE_DIR}/provenance/run_info.txt"
fi

# FastQC
if [[ -n "${FASTQ_R1}" && -f "${FASTQ_R1}" ]]; then
  "${FASTQC_BIN}" -t "${FASTQC_THREADS}" -o "${SAMPLE_DIR}/fastqc" "${FASTQ_R1}"
else
  echo "FASTQ R1 missing or blank" >> "${SAMPLE_DIR}/provenance/run_info.txt"
fi

if [[ -n "${FASTQ_R2}" && -f "${FASTQ_R2}" ]]; then
  "${FASTQC_BIN}" -t "${FASTQC_THREADS}" -o "${SAMPLE_DIR}/fastqc" "${FASTQ_R2}"
else
  echo "FASTQ R2 missing or blank" >> "${SAMPLE_DIR}/provenance/run_info.txt"
fi

# Rename FastQC outputs to stable sample-based names if present
if [[ -n "${FASTQ_R1}" && -f "${FASTQ_R1}" ]]; then
  base1="$(basename "${FASTQ_R1}" .fastq.gz)"
  [[ -f "${SAMPLE_DIR}/fastqc/${base1}_fastqc.zip" ]] && mv -f "${SAMPLE_DIR}/fastqc/${base1}_fastqc.zip" "${SAMPLE_DIR}/fastqc/${SAMPLE_ID}_R1_fastqc.zip"
  [[ -f "${SAMPLE_DIR}/fastqc/${base1}_fastqc.html" ]] && mv -f "${SAMPLE_DIR}/fastqc/${base1}_fastqc.html" "${SAMPLE_DIR}/fastqc/${SAMPLE_ID}_R1_fastqc.html"
fi

if [[ -n "${FASTQ_R2}" && -f "${FASTQ_R2}" ]]; then
  base2="$(basename "${FASTQ_R2}" .fastq.gz)"
  [[ -f "${SAMPLE_DIR}/fastqc/${base2}_fastqc.zip" ]] && mv -f "${SAMPLE_DIR}/fastqc/${base2}_fastqc.zip" "${SAMPLE_DIR}/fastqc/${SAMPLE_ID}_R2_fastqc.zip"
  [[ -f "${SAMPLE_DIR}/fastqc/${base2}_fastqc.html" ]] && mv -f "${SAMPLE_DIR}/fastqc/${base2}_fastqc.html" "${SAMPLE_DIR}/fastqc/${SAMPLE_ID}_R2_fastqc.html"
fi

# samtools
if [[ -n "${BAM}" && -f "${BAM}" ]]; then
  if [[ ! -f "${BAM}.bai" && ! -f "${BAM%.bam}.bai" ]]; then
    "${SAMTOOLS_BIN}" index -@ "${THREADS}" "${BAM}"
  fi

  "${SAMTOOLS_BIN}" flagstat -O tsv -@ "${THREADS}" "${BAM}" > "${SAMPLE_DIR}/samtools/flagstat.tsv"
  "${SAMTOOLS_BIN}" stats -@ "${THREADS}" "${BAM}" > "${SAMPLE_DIR}/samtools/stats.txt"
  "${SAMTOOLS_BIN}" idxstats "${BAM}" > "${SAMPLE_DIR}/samtools/idxstats.txt"
else
  echo "BAM missing or blank" >> "${SAMPLE_DIR}/provenance/run_info.txt"
fi

# Picard
# Picard
if [[ -n "${BAM}" && -f "${BAM}" ]]; then
  RG_BAM="${SAMPLE_DIR}/picard/${SAMPLE_ID}.rg.bam"
  MARKDUP_BAM="${SAMPLE_DIR}/picard/${SAMPLE_ID}.markdup.bam"
  MARKDUP_MET="${SAMPLE_DIR}/picard/${SAMPLE_ID}.markdup.metrics.txt"
  INSERT_MET="${SAMPLE_DIR}/picard/${SAMPLE_ID}.insert_size_metrics.txt"
  INSERT_HIST="${SAMPLE_DIR}/picard/${SAMPLE_ID}.insert_size_hist.pdf"

  "${PICARD_BIN}" AddOrReplaceReadGroups \
    I="${BAM}" \
    O="${RG_BAM}" \
    RGID="${SAMPLE_ID}" \
    RGLB="${SAMPLE_ID}_lib1" \
    RGPL="ILLUMINA" \
    RGPU="${SAMPLE_ID}.unit1" \
    RGSM="${SAMPLE_ID}" \
    SORT_ORDER=coordinate \
    CREATE_INDEX=true \
    VALIDATION_STRINGENCY=SILENT

  "${PICARD_BIN}" MarkDuplicates \
    I="${RG_BAM}" \
    O="${MARKDUP_BAM}" \
    M="${MARKDUP_MET}" \
    CREATE_INDEX=true \
    READ_NAME_REGEX=null \
    VALIDATION_STRINGENCY=SILENT

  "${PICARD_BIN}" CollectInsertSizeMetrics \
    I="${MARKDUP_BAM}" \
    O="${INSERT_MET}" \
    H="${INSERT_HIST}" \
    M=0.5
fi



touch "${SAMPLE_DIR}/provenance/${SAMPLE_ID}.done"
echo "Finished ${SAMPLE_ID}"
