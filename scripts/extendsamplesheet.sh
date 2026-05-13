#!/usr/bin/env bash
set -euo pipefail

FASTQ_ROOT="/storage/stacylab/WaterStudyRNAseq/merged_fastq_files"

{
  IFS=$'\t' read -r h1 h2 h3 h4
  printf "sample_id\tbam\tstar_log\tfc_summary\tfastq_r1\tfastq_r2\n"

  while IFS=$'\t' read -r sample bam star_log fc_summary; do
    fqdir="${FASTQ_ROOT}/${sample}"
    r1=""
    r2=""

    [[ -f "${fqdir}/${sample}_merged_R1.fastq.gz" ]] && r1="${fqdir}/${sample}_merged_R1.fastq.gz"
    [[ -f "${fqdir}/${sample}_merged_R2.fastq.gz" ]] && r2="${fqdir}/${sample}_merged_R2.fastq.gz"

    printf "%s\t%s\t%s\t%s\t%s\t%s\n" \
      "$sample" "$bam" "$star_log" "$fc_summary" "$r1" "$r2"
  done
} < qc_master.tsv > samplesheet_with_fastq.tsv
