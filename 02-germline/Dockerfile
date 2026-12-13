FROM ubuntu:24.04@sha256:168a88cc61bdd95c8f871e3903d4e0a525e340c2b28a70dadd6d1503ecc7c391
LABEL org.opencontainers.image.title="giab-germline-02" \
      org.opencontainers.image.version="0.2.0" \
      org.opencontainers.image.description="Two-thread HG002 germline pilot: FASTQ extraction, BWA, bcftools, RTG, VEP REST"

RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
    bash procps ca-certificates curl unzip python3 openjdk-21-jre-headless \
    samtools bcftools bwa fastqc tabix plink2 \
    && rm -rf /var/lib/apt/lists/*

# RTG 3.13 JAR, VEP REST helper and PL helper are staged by Nextflow (not baked into the image).
WORKDIR /work
