nextflow.enable.dsl=2

params.sample = params.sample ?: 'HG002'
params.region = params.region ?: 'chr21:13012000-13112000'
params.reference = params.reference ?: ''
params.bam = params.bam ?: ''
params.bai = params.bai ?: ''
params.truth_vcf = params.truth_vcf ?: ''
params.truth_tbi = params.truth_tbi ?: ''
params.truth_bed = params.truth_bed ?: ''
params.rtg_jar = params.rtg_jar ?: ''
params.outdir = params.outdir ?: 'results'
params.vep_limit = params.vep_limit ?: 100
params.min_dp = params.min_dp ?: 10
params.min_gq = params.min_gq ?: 20
params.min_qual = params.min_qual ?: 30
params.threads = params.threads ?: 2

process EXTRACT_PAIRED_FASTQ {
    tag "${params.sample}:${params.region}"
    cpus params.threads
    publishDir "${params.outdir}/reads", mode: 'copy', overwrite: true
    input:
    path bam
    path bai
    output:
    tuple path("${params.sample}.R1.fastq.gz"), path("${params.sample}.R2.fastq.gz"), emit: reads
    path 'extract.fastq.log', emit: log
    script:
    """
    set -euo pipefail
    samtools collate -@ ${task.cpus} -u -O ${bam} | \
      samtools fastq -@ ${task.cpus} -1 ${params.sample}.R1.fastq.gz -2 ${params.sample}.R2.fastq.gz \
        -0 /dev/null -s /dev/null -n - 2> extract.fastq.log
    test -s ${params.sample}.R1.fastq.gz
    test -s ${params.sample}.R2.fastq.gz
    """
}

process FASTQC_READS {
    tag "${params.sample}:fastqc"
    cpus 1
    publishDir "${params.outdir}/qc", mode: 'copy', overwrite: true
    input:
    tuple path(read1), path(read2)
    output:
    path '*_fastqc.html'
    path '*_fastqc.zip'
    script:
    """
    set -euo pipefail
    fastqc --threads ${task.cpus} --outdir . ${read1} ${read2}
    """
}

process INDEX_REFERENCE {
    tag "reference"
    cpus params.threads
    input:
    path reference
    path rtg_jar
    output:
    tuple path('reference.fa'), path('reference.fa.*'), path('reference.sdf'), emit: reference_bundle
    script:
    """
    set -euo pipefail
    cp ${reference} reference.fa
    samtools faidx reference.fa
    bwa index reference.fa
    java -Xmx2g -jar ${rtg_jar} format -o reference.sdf reference.fa > rtg-format.log 2>&1
    """
}

process ALIGN_BWA {
    tag "${params.sample}:${params.region}"
    cpus params.threads
    publishDir "${params.outdir}/alignment", mode: 'copy', overwrite: true
    input:
    tuple path(read1), path(read2)
    tuple path(reference), path(reference_indexes), path(template_sdf)
    output:
    tuple path('aligned.bam'), path('aligned.bam.bai'), emit: alignment
    path 'alignment.flagstat.txt'
    path 'alignment.stats.txt'
    path 'alignment.header.txt'
    script:
    def rg = "@RG\\tID:${params.sample}.pilot\\tSM:${params.sample}\\tPL:ILLUMINA\\tLB:${params.sample}.lib\\tPU:${params.sample}.unit"
    """
    set -euo pipefail
    bwa mem -t ${task.cpus} -R '${rg}' ${reference} ${read1} ${read2} | \
      samtools sort -@ ${task.cpus} -o aligned.bam -
    samtools index -@ ${task.cpus} aligned.bam
    samtools flagstat aligned.bam > alignment.flagstat.txt
    samtools stats aligned.bam > alignment.stats.txt
    samtools view -H aligned.bam > alignment.header.txt
    """
}

process PREPARE_TRUTH {
    tag "${params.sample}:${params.region}:truth"
    cpus params.threads
    publishDir "${params.outdir}/truth", mode: 'copy', overwrite: true
    input:
    path truth_vcf
    path truth_tbi
    path truth_bed
    output:
    tuple path('truth.filtered.vcf.gz'), path('truth.filtered.vcf.gz.tbi'), emit: truth
    path 'truth.counts.tsv'
    script:
    """
    set -euo pipefail
    # Split multiallelic records first; then remove only the standalone star allele.
    # This preserves a non-star ALT from records such as REF=A, ALT=G,*.
    bcftools view -r '${params.region}' -Oz -o truth.region.vcf.gz ${truth_vcf}
    bcftools index -t -f truth.region.vcf.gz
    bcftools norm -m -any -Oz -o truth.split.vcf.gz truth.region.vcf.gz
    bcftools index -t -f truth.split.vcf.gz
    bcftools view -R ${truth_bed} -e 'ALT="*"' -Oz -o truth.filtered.vcf.gz truth.split.vcf.gz
    bcftools index -t -f truth.filtered.vcf.gz
    { \
      printf 'metric\\tvalue\\n'; \
      printf 'truth_records_after_region_bed_and_star_filter\\t%s\\n' "\$(bcftools view -H truth.filtered.vcf.gz | wc -l)"; \
      printf 'truth_sample\\t%s\\n' "\$(bcftools query -l truth.filtered.vcf.gz | paste -sd, -)"; \
      printf 'truth_star_alt_records\\t%s\\n' "\$(bcftools view -H truth.filtered.vcf.gz | awk -F'\\t' '\$5=="*"{n++} END{print n+0}')"; \
    } > truth.counts.tsv
    """
}

process CALL_SMALL_VARIANTS {
    tag "${params.sample}:${params.region}"
    cpus params.threads
    publishDir "${params.outdir}/calls", mode: 'copy', overwrite: true
    input:
    tuple path(bam), path(bai)
    path reference
    path gq_script
    output:
    tuple path('calls.raw.vcf.gz'), path('calls.raw.vcf.gz.tbi'), emit: raw
    tuple path('calls.filtered.vcf.gz'), path('calls.filtered.vcf.gz.tbi'), emit: filtered
    tuple path('calls.pass.vcf.gz'), path('calls.pass.vcf.gz.tbi'), emit: pass
    path 'calls.counts.tsv'
    script:
    """
    set -euo pipefail
    bcftools mpileup --threads ${task.cpus} --max-depth 100000 --min-MQ 20 --min-BQ 20 \
      --fasta-ref ${reference} --regions '${params.region}' \
      --annotate FORMAT/DP,FORMAT/AD -Ou ${bam} | \
      bcftools call --threads ${task.cpus} --multiallelic-caller --variants-only --ploidy 2 \
        -Oz -o calls.raw.pl.vcf.gz
    python3 ${gq_script} --input calls.raw.pl.vcf.gz --output calls.raw.withgq.vcf
    bcftools view --threads ${task.cpus} -Oz -o calls.raw.vcf.gz calls.raw.withgq.vcf
    rm -f calls.raw.pl.vcf.gz calls.raw.withgq.vcf
    bcftools index -t -f calls.raw.vcf.gz

    # Keep the raw callset, but make the scored set deliberately conservative and explicit.
    bcftools filter --threads ${task.cpus} -s LowQual \
      -e 'QUAL<${params.min_qual} || FORMAT/DP[0]<${params.min_dp} || FORMAT/GQ[0]<${params.min_gq}' \
      -Oz -o calls.filtered.vcf.gz calls.raw.vcf.gz
    bcftools index -t -f calls.filtered.vcf.gz
    bcftools view --threads ${task.cpus} -f PASS -Oz -o calls.pass.vcf.gz calls.filtered.vcf.gz
    bcftools index -t -f calls.pass.vcf.gz
    {
      printf 'metric\\tvalue\\n'
      printf 'sample\\t%s\\n' "\$(bcftools query -l calls.raw.vcf.gz | paste -sd, -)"
      printf 'raw_records\\t%s\\n' "\$(bcftools view -H calls.raw.vcf.gz | wc -l)"
      printf 'filtered_records\\t%s\\n' "\$(bcftools view -H calls.filtered.vcf.gz | wc -l)"
      printf 'pass_records\\t%s\\n' "\$(bcftools view -H calls.pass.vcf.gz | wc -l)"
      printf 'pass_records_scored_by_rtg\\t%s\\n' "\$(bcftools view -H calls.pass.vcf.gz | wc -l)"
      printf 'min_qual\\t${params.min_qual}\\n'
      printf 'min_dp\\t${params.min_dp}\\n'
      printf 'min_gq\\t${params.min_gq}\\n'
    } > calls.counts.tsv
    """
}

process RTG_VCFEVAL {
    tag "${params.sample}:${params.region}:rtg"
    cpus params.threads
    publishDir "${params.outdir}/benchmark", mode: 'copy', overwrite: true
    input:
    tuple path(calls), path(calls_tbi)
    tuple path(truth_vcf), path(truth_tbi)
    path truth_bed
    path template_sdf
    path rtg_jar
    output:
    path 'rtg-vcfeval', emit: evaluation
    path 'rtg-vcfeval.summary.txt', emit: summary
    script:
    """
    set -euo pipefail
    java -Xmx2g -jar ${rtg_jar} vcfeval --threads=${task.cpus} --sample=${params.sample},${params.sample} \
      --all-records -b ${truth_vcf} -c ${calls} -t ${template_sdf} \
      -e ${truth_bed} -o rtg-vcfeval
    cp rtg-vcfeval/summary.txt rtg-vcfeval.summary.txt
    """
}

process VEP_REST {
    tag "${params.sample}:${params.region}:vep"
    cpus 1
    publishDir "${params.outdir}/vep", mode: 'copy', overwrite: true
    input:
    tuple path(calls), path(calls_tbi)
    path vep_script
    output:
    path 'vep.input.txt'
    path 'vep.json'
    script:
    """
    set -euo pipefail
    bcftools query -f '%CHROM %POS %ID %REF %ALT %QUAL %FILTER %INFO\\n' ${calls} | \
      awk 'NR <= ${params.vep_limit}' > vep.input.txt
    python3 ${vep_script} --input vep.input.txt --output vep.json --assembly GRCh38
    """
}

workflow {
    if (!params.bam || !params.bai || !params.reference || !params.truth_vcf || !params.truth_tbi || !params.truth_bed || !params.rtg_jar) {
        error "Required: --bam, --bai, --reference, --truth_vcf, --truth_tbi, --truth_bed, and --rtg_jar"
    }
    def bam_ch = Channel.value(file(params.bam, checkIfExists: true))
    def bai_ch = Channel.value(file(params.bai, checkIfExists: true))
    def ref_ch = Channel.value(file(params.reference, checkIfExists: true))
    def rtg_jar_ch = Channel.value(file(params.rtg_jar, checkIfExists: true))
    def truth_vcf_ch = Channel.value(file(params.truth_vcf, checkIfExists: true))
    def truth_tbi_ch = Channel.value(file(params.truth_tbi, checkIfExists: true))
    def truth_bed_ch = Channel.value(file(params.truth_bed, checkIfExists: true))
    def vep_script_ch = Channel.value(file("${projectDir}/scripts/vep_rest.py", checkIfExists: true))
    def gq_script_ch = Channel.value(file("${projectDir}/scripts/add_gq.py", checkIfExists: true))

    extracted = EXTRACT_PAIRED_FASTQ(bam_ch, bai_ch)
    FASTQC_READS(extracted.reads)
    indexed = INDEX_REFERENCE(ref_ch, rtg_jar_ch)
    aligned = ALIGN_BWA(extracted.reads, indexed.reference_bundle)
    called = CALL_SMALL_VARIANTS(aligned.alignment, ref_ch, gq_script_ch)
    truth = PREPARE_TRUTH(truth_vcf_ch, truth_tbi_ch, truth_bed_ch)
    RTG_VCFEVAL(called.pass, truth.truth, truth_bed_ch, indexed.reference_bundle.map { it[2] }, rtg_jar_ch)
    VEP_REST(called.pass, vep_script_ch)
}
