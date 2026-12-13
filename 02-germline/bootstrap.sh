#!/usr/bin/env bash
set -euo pipefail

# Keep large inputs outside the checkout. Override WORK, REGION, and URLs as needed.
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
WORK=${WORK:-"$ROOT/.work"}
REGION=${REGION:-"chr21:13012000-13112000"}
THREADS=${THREADS:-2}
BAM_URL=${BAM_URL:-"https://s3.amazonaws.com/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/novoalign_bams/HG002.GRCh38.2x250.bam"}
REF_URL=${REF_URL:-"https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr21.fa.gz"}
TRUTH_URL=${TRUTH_URL:-"https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz"}
TRUTH_TBI_URL=${TRUTH_TBI_URL:-"${TRUTH_URL}.tbi"}
BED_URL=${BED_URL:-"https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.benchmark.bed"}
RTG_URL=${RTG_URL:-"https://github.com/RealTimeGenomics/rtg-tools/releases/download/3.13/rtg-tools-3.13-nojre.zip"}

mkdir -p "$WORK"/{raw,ref,tools,results,logs}
fetch() {
  local url=$1 out=$2
  if [[ ! -s "$out" ]]; then
    echo "fetching $url -> $out" >&2
    curl --fail --location --retry 3 --retry-delay 2 --continue-at - "$url" -o "$out"
  fi
}

# The BAM is public and indexed; samtools performs HTTP range requests for a pilot.
fetch "${BAM_URL}.bai" "$WORK/raw/HG002.GRCh38.2x250.bam.bai"
fetch "$REF_URL" "$WORK/ref/chr21.fa.gz"
if [[ ! -s "$WORK/ref/chr21.fa" ]]; then gzip -dc "$WORK/ref/chr21.fa.gz" > "$WORK/ref/chr21.fa"; fi
samtools faidx "$WORK/ref/chr21.fa"
fetch "$TRUTH_URL" "$WORK/raw/HG002_GRCh38_v5.0q_smvar.vcf.gz"
fetch "$TRUTH_TBI_URL" "$WORK/raw/HG002_GRCh38_v5.0q_smvar.vcf.gz.tbi"
fetch "$BED_URL" "$WORK/raw/HG002_GRCh38_v5.0q_smvar.benchmark.bed"

# Validate binary payloads against the published v5.0q checksum file.
(cd "$WORK/raw"; printf '%s\n' \
 '3366858af85875cbb3c579412ffa4c56  HG002_GRCh38_v5.0q_smvar.benchmark.bed' \
 'c71acc71069bf7cd7f51eb8fb0c1a1ab  HG002_GRCh38_v5.0q_smvar.vcf.gz' \
 '58cab2a06e29b74a5bdc190ead079083  HG002_GRCh38_v5.0q_smvar.vcf.gz.tbi' | md5sum -c -)

# Extract a pair-complete BAM, retaining the selected region as a declared pilot boundary.
pilot="$WORK/raw/HG002_${REGION//:/_}.paired.bam"
samtools view -@ "$THREADS" -b -P -X -o "${pilot}.part.bam" \
  "$BAM_URL" "$WORK/raw/HG002.GRCh38.2x250.bam.bai" "$REGION"
samtools quickcheck "${pilot}.part.bam"
mv "${pilot}.part.bam" "$pilot"
samtools index -@ "$THREADS" "$pilot"

if [[ ! -x "$WORK/tools/rtg-tools-3.13/rtg" ]]; then
  fetch "$RTG_URL" "$WORK/tools/rtg-tools-3.13.zip"
  unzip -q -o "$WORK/tools/rtg-tools-3.13.zip" -d "$WORK/tools"
fi
RTG_JAR=${RTG_JAR:-"$WORK/tools/rtg-tools-3.13/RTG.jar"}

echo "Bootstrap complete. Run the native pilot with:"
echo "nextflow run $ROOT/main.nf -profile native --bam '$WORK/raw/HG002_${REGION//:/_}.paired.bam' --bai '$WORK/raw/HG002_${REGION//:/_}.paired.bam.bai' --reference '$WORK/ref/chr21.fa' --truth_vcf '$WORK/raw/HG002_GRCh38_v5.0q_smvar.vcf.gz' --truth_tbi '$WORK/raw/HG002_GRCh38_v5.0q_smvar.vcf.gz.tbi' --truth_bed '$WORK/raw/HG002_GRCh38_v5.0q_smvar.benchmark.bed' --rtg_jar '$RTG_JAR' --region '$REGION' --outdir '$WORK/results'"
