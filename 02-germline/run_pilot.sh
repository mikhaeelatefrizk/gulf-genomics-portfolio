#!/usr/bin/env bash
set -euo pipefail
: "${WORK:?absolute source directory from bootstrap.sh}"
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGION=${REGION:-chr21:13012000-13112000}; PROFILE=${PROFILE:-native}
BAM=${BAM:-"$WORK/raw/HG002_${REGION//:/_}.paired.bam"}; OUT=${OUT:-"$WORK/out-$PROFILE"}
mkdir -p "$OUT" "$WORK/stage-$PROFILE"; cd "$WORK/stage-$PROFILE"
nextflow run "$ROOT/main.nf" -profile "$PROFILE" -ansi-log false -with-trace "$OUT/trace.tsv" \
  --bam "$BAM" --bai "$BAM.bai" --reference "$WORK/ref/chr21.fa" \
  --truth_vcf "$WORK/raw/HG002_GRCh38_v5.0q_smvar.vcf.gz" \
  --truth_tbi "$WORK/raw/HG002_GRCh38_v5.0q_smvar.vcf.gz.tbi" \
  --truth_bed "$WORK/raw/HG002_GRCh38_v5.0q_smvar.benchmark.bed" \
  --rtg_jar "$WORK/tools/rtg-tools-3.13/RTG.jar" --region "$REGION" --outdir "$OUT"
