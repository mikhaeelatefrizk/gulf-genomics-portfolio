# HG002 chromosome 21: read alignment, small-variant benchmarking and population PCA

> **AI-assisted portfolio under review.** Manus generated the original code, ran the analyses and drafted the text. Independent reproduction by the owner and human scientific review remain unconfirmed. [Provenance and citation](../README.md#citing-a-work-sample)

Two experiments answer different questions. The first measures a caller on the **full chromosome** using the public whole-genome alignments. The second exercises the **read-to-annotation Nextflow workflow** on a deliberately small region. Their precision values must not be interchanged.

| Real-data experiment | Call set and comparison | Fixed-filter result |
|---|---|---|
| Whole chr21, original HG002 alignments | 76,581 calls across 46,709,983 bp; 33,195,627 bp in the GIAB v5.0q confident BED. RTG compares only eligible calls in the benchmark region. | **Precision 0.9702, sensitivity 0.8969, F1 0.9321**. TP baseline 56,305, TP calls 56,322, FP 1,729, FN 6,472. |
| Selected-read BWA realignment, `chr21:13012000-13112000` | 291 raw records, 274 PASS; 22 TP, 250 FP, 10 FN in the RTG evaluation. First 100 PASS records sent to VEP REST. | **Precision 0.0809, sensitivity 0.6875, F1 0.1447**. Poor precision is a finding, not evidence of a clinical-grade pipeline. |

**Evidence:** [full-chromosome RTG output](results/chr21/rtg_summary.txt), [exclusions](results/chr21/rtg_exclusions.txt), [original-alignment QC](results/chr21/chr21.flagstat.txt), [pilot RTG output](results/native-pilot/benchmark/rtg-vcfeval.summary.txt), [native Nextflow trace](results/native-pilot/nextflow-trace.tsv), [pilot VEP response](results/native-pilot/vep/vep.json). Read the RTG `None` row: it means **no extra score threshold** on top of the explicit caller filters. The maximum-F1 row is optimized on the benchmark and is not the headline. RTG may count baseline and call true positives differently when several records describe the same haplotype. It skipped 149 problematic baseline variants during loading and excluded five too-complex regions from the chromosome score. It is not a genome-wide, structural-variant or clinical validation.

## What changed between experiments?

The pilot name-collates a mate-aware regional BAM before paired-FASTQ extraction. FastQC, BWA-MEM, sorted/indexed BAM QC, bcftools, truth preparation, RTG `vcfeval`, and Ensembl VEP REST run through [Nextflow DSL2](main.nf). Read groups identify HG002; singleton/unpaired reads are discarded at conversion. A chr21-only reference cannot represent competing placements elsewhere in the genome. The helper used the difference between the two smallest PLs as a genotype-confidence proxy, not native posterior GQ. Filtering used QUAL ≥30, DP ≥10 and that proxy ≥20. Pilot truth processing split multiallelics and excluded standalone spanning-deletion ALT `*`. The native trace is from a resumed successful run (cached stages were not executed anew in the final invocation).

The [whole-chromosome script](scripts/score_chromosome.sh) retains original genome-context mapping qualities and positions; **it does not run BWA on all of chr21**. It uses 24 non-overlapping position windows with 500 bp padding for pileup, MQ/BQ ≥20, maximum per-file depth 250, diploid calling, native bcftools FORMAT/GQ, QUAL ≥30, DP ≥10 and GQ ≥20. It retains native multiallelic truth representation and uses the matching confident BED. Region, alignment, filtering and truth representation all differ. The improvement is not a controlled estimate of the effect of one change.

## Reproduce on Linux

Start inside `02-germline`. Host input preparation requires Bash, curl, unzip, samtools with HTTPS/range support, and space outside the checkout. For native execution install Nextflow 24.10.5, Java 21, BWA, samtools, bcftools, FastQC and Python 3. GIAB, UCSC, Ensembl, RTG and IGSR sources are in [SOURCES.tsv](SOURCES.tsv).

```bash
export WORK="$HOME/gulf-inputs/giab"
bash bootstrap.sh     # downloads BAI, reference, truth, BED and RTG; range-selects alignments
PROFILE=native bash run_pilot.sh
# For container execution, the host still needs Nextflow, Java and prepared inputs.
docker build -t gulf-giab:0.2.0 .
PROFILE=docker bash run_pilot.sh
```

All eight stages also completed in a fresh **Docker** run: [process trace](results/docker-pilot/trace.tsv), [image ID](results/docker-pilot/image.id), [RTG output](results/docker-pilot/rtg-vcfeval.summary.txt) and [VEP response summary](results/docker-pilot/vep_summary.json). The RTG summary matched the native run byte-for-byte. This sandbox lacked the kernel table needed for Docker bridge networking. On this disposable Linux host the recorded test used `docker build --network=host -t gulf-giab:0.2.0 .` and `GIAB_DOCKER_HOST_NETWORK=1 PROFILE=docker bash run_pilot.sh`. Default bridge networking is preferable where supported; the host-network setting is opt-in.

The executed regional input was recovered from the indexed NCBI GIAB BAM. A second mate-aware extraction from the S3 mirror verified the truth-file checksums but was stopped before a final BAM comparison because remote mate lookups were slow. The partial BAM was not used. To choose the original host for the bootstrap, set `BAM_URL` to `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/novoalign_bams/HG002.GRCh38.2x250.bam`. This does not affect the executed Docker trace or full-chromosome score.

The image base is pinned by digest; Ubuntu packages come from the distribution archive. The RTG JAR and both helper scripts are explicit Nextflow inputs. REST VEP is an online service, not a frozen local cache. Do not submit private variants to it. The container package versions are [recorded here](results/docker-pilot/tool-versions.tsv). Keep the [original source URL record](SOURCES.tsv) with any reanalysis.

Whole-chromosome reproduction is a separate native command; use a fresh scratch directory, a few GB of free disk, bcftools and Java. It range-fetches only chr21 from the GIAB BAM, not the whole alignment file.

```bash
P="$WORK"
WORK="$HOME/gulf-inputs/hg002-chr21-run" GREF="$P/ref/chr21.fa" \
 TRUTH="$P/raw/HG002_GRCh38_v5.0q_smvar.vcf.gz" \
 BED="$P/raw/HG002_GRCh38_v5.0q_smvar.benchmark.bed" \
 RTG="$P/tools/rtg-tools-3.13/RTG.jar" JOBS=4 bash scripts/score_chromosome.sh
```

## Population structure in 1000 Genomes

The completed [PCA](results/autosomal-pca/pca.png) includes **2,504 people**, 41,376 post-QC SNPs and **1,483 LD-pruned SNPs** from 44 windows across all 22 autosomes. The [window list](results/autosomal-pca/windows.tsv), [retained SNP IDs](results/autosomal-pca/pruned_snps.txt), [participant PC scores](results/autosomal-pca/scores.tsv) and [PLINK log](results/autosomal-pca/structure.log) allow inspection. These are dispersed windows, not a genome-wide LD-pruned panel.

The bounded Phase 3 design samples two 400-kb windows per autosome at one-third and two-thirds of its GRCh37 length. It uses biallelic SNPs, MAF ≥0.05, genotype missingness ≤0.02 and PLINK2 LD pruning (250 kb, step 1, r² 0.2). Population labels are joined **after** PCA. Use these as sampling labels, not individual ancestry calls or proxies for Emirati ancestry. An earlier [13-SNP regional chr22 plot](results/phase3.region.PC1_PC2.png) is retained for comparison, not recommended for ancestry inference.

```bash
# Requires bcftools, PLINK2, pandas, matplotlib, requests and network access.
mkdir -p "$HOME/gulf-inputs/pca"
python3 scripts/multiautosome_pca.py --work "$HOME/gulf-inputs/pca/wide" \
 --panel "$HOME/gulf-inputs/pca/phase3.panel" --out /tmp/gulf-pca-results
```
