#!/usr/bin/env bash
set -euo pipefail

# Reproduce the delivered real-data Phase 3 regional PCA, or use a supplied
# merged real common-SNP VCF for a genome-wide run. No synthetic genotypes are used.
WORK=${WORK:-"$HOME/gulf-inputs/giab"}
VCF=${VCF:-"$WORK/pca/phase3.chr22_20_21Mb.vcf.gz"}
PANEL=${PANEL:-"$WORK/pca/phase3.panel"}
OUT=${OUT:-"$WORK/pca/reproduced.region"}
REGION=${REGION:-"22:20000000-21000000"}

if [[ ! -s "$VCF" || ! -s "$PANEL" ]]; then
  echo "Missing VCF or panel. Set VCF and PANEL to public 1000 Genomes Phase 3 files." >&2
  exit 2
fi

# PLINK2 keeps only common, sufficiently complete sites before LD pruning.
plink2 --threads 2 --vcf "$VCF" --double-id --allow-extra-chr --set-all-var-ids '@:#:$r:$a' \
  --maf 0.05 --geno 0.10 --make-pgen --out "$OUT.qc"
plink2 --threads 2 --pfile "$OUT.qc" --indep-pairwise 200 50 0.2 --out "$OUT.qc"
plink2 --threads 2 --pfile "$OUT.qc" --extract "$OUT.qc.prune.in" --pca 3 \
  --out "$OUT.pca"

python3 - "$OUT.pca.eigenvec" "$PANEL" "$OUT.pca.with_labels.tsv" <<'PY'
import csv, sys
vec, panel, out = sys.argv[1:]
labels = {}
with open(panel, newline='') as f:
    for row in csv.DictReader(f, delimiter='\t'):
        sample = row.get('sample') or row.get('SAMPLE') or row.get('Sample')
        population = row.get('population') or row.get('pop') or row.get('Population') or ''
        super_population = row.get('super_population') or row.get('super_pop') or row.get('SuperPopulation') or ''
        if sample:
            labels[sample] = (population, super_population)
with open(vec) as fi, open(out, 'w', newline='') as fo:
    reader = csv.reader(fi, delimiter='\t')
    writer = csv.writer(fo, delimiter='\t', lineterminator='\n')
    header = next(reader)
    writer.writerow(header + ['population','super_population'])
    for row in reader:
        sample = row[1]
        writer.writerow(row + list(labels.get(sample, ('',''))))
PY

echo "Wrote $OUT.pca.eigenvec, $OUT.pca.eigenval, and $OUT.pca.with_labels.tsv"
