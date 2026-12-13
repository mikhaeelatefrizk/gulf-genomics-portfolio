#!/usr/bin/env bash
# Whole-chromosome companion to the selected-read BWA realignment pilot.
set -euo pipefail
: "${WORK:?external scratch directory}" "${GREF:?GRCh38 chr21 FASTA}" "${TRUTH:?GIAB v5.0q GRCh38 VCF.gz}" "${BED:?matching benchmark BED}" "${RTG:?RTG 3.13 JAR}"
mkdir -p "$WORK"; cd "$WORK"; export GREF; gref=$(realpath "$GREF"); export GREF="$gref"
base=https://s3.amazonaws.com/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/novoalign_bams/HG002.GRCh38.2x250.bam
if [[ ! -f hg002.chr21.bam.bai ]]; then
 curl -fsSL --retry 2 "$base.bai" -o source.bam.bai
 samtools view -@2 -b -X -o extracting.bam "$base" source.bam.bai chr21
 samtools quickcheck extracting.bam; mv extracting.bam hg002.chr21.bam; samtools index -@2 hg002.chr21.bam
fi
samtools idxstats hg002.chr21.bam | awk '$1=="chr21"' > chr21.idxstats.tsv
samtools flagstat -@2 hg002.chr21.bam > chr21.flagstat.txt
samtools faidx "$GREF"; awk 'BEGIN{OFS="\t"}$1=="chr21"{for(a=1;a<=$2;a+=2000000){b=a+1999999;if(b>$2)b=$2; print sprintf("%02d",++i),a,b}}' "$GREF.fai" > chunks.tsv
# Nonoverlapping POS windows. Use a padded pileup to avoid clipping indel context.
call_chunk(){ set -euo pipefail; id=$1; a=$2; b=$3; lo=$((a>500?a-500:1)); hi=$((b+500)); len=$(cut -f2 "$GREF.fai" | head -1); (( hi>len )) && hi=$len
 bcftools mpileup -f "$GREF" -r "chr21:$lo-$hi" -d 250 -q 20 -Q 20 -a FORMAT/AD,FORMAT/DP -Ou hg002.chr21.bam | bcftools call -m -v --ploidy 2 -a FORMAT/GQ -Ou | bcftools view -t "chr21:$a-$b" --targets-overlap 0 -i 'QUAL>=30 && FMT/DP>=10 && FMT/GQ>=20' -Oz -o "$id.vcf.gz"; bcftools index -ft "$id.vcf.gz"; echo "Called chr21:$a-$b"; }
export -f call_chunk; xargs -n3 -P "${JOBS:-4}" bash -c 'call_chunk "$@"' _ < chunks.tsv
awk '{print $1 ".vcf.gz"}' chunks.tsv > list.txt; bcftools concat -f list.txt -Oz -o joined.vcf.gz
printf 'HG002\n' > sample.name; test "$(bcftools query -l joined.vcf.gz | wc -l)" -eq 1
bcftools reheader -s sample.name -o chr21.calls.vcf.gz joined.vcf.gz; bcftools index -ft chr21.calls.vcf.gz
awk '$1=="chr21"' "$BED" > chr21.confident.bed; awk '{n+=$3-$2}END{print n}' chr21.confident.bed > chr21.confident_bases.txt
# Retain native multiallelic representation for haplotype-aware RTG; spanning-deletion handling differs from the split pilot, see README.
bcftools view -r chr21 "$TRUTH" -Oz -o chr21.truth.vcf.gz; bcftools index -ft chr21.truth.vcf.gz
if [[ ! -d sdf ]]; then java -Xmx2g -jar "$RTG" format -o sdf "$GREF" > rtg-format.log 2>&1; fi
test ! -d vcfeval || { echo 'Use a fresh output directory for an independent evaluation.' >&2; exit 2; }
java -Xmx3g -jar "$RTG" vcfeval --threads=3 --sample=HG002,HG002 --all-records -b chr21.truth.vcf.gz -c chr21.calls.vcf.gz -t sdf -e chr21.confident.bed -o vcfeval
bcftools index -n chr21.calls.vcf.gz > chr21.total_calls.txt; cat vcfeval/summary.txt
