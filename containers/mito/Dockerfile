# What the mito step runs with: samtools to pull a CRAM's chrM reads (and those of two NUMT
# sinks) and pile them up, bwa-mem2 to realign them to chrM and to chrM shifted by 8 kb, GATK's
# Mutect2 in mitochondria mode and FilterMutectCalls, bcftools to merge and split the calls,
# HaploGrep 3 for the haplogroup, haplocheck for contamination, and python3, standard library
# only, for modules/mito/scripts/mito_tables. htslib 1.24, as in fcliquet/genomeqc.
#
#   docker build --platform linux/amd64 -t fcliquet/mito:1.0.0 containers/mito
#   docker push fcliquet/mito:1.0.0
#
# procps is there for Nextflow, which reads task metrics with ps.
FROM mambaorg/micromamba:2.0.5

RUN micromamba install -y -n base -c conda-forge -c bioconda \
        "samtools=1.24" \
        "htslib=1.24" \
        "bcftools=1.24" \
        "bwa-mem2=2.3" \
        "gatk4=4.6.2.0" \
        "haplogrep3=3.2.2" \
        "haplocheck=1.3.3" \
        "python>=3.12,<3.13" \
        procps-ng \
    && micromamba clean -a -y

# Apptainer does not run the micromamba entrypoint, so the environment must be on PATH as is
ENV PATH=/opt/conda/bin:${PATH}

# Fail the build rather than the first task if anything did not resolve. HaploGrep 3 ships its
# trees in the package, so `trees` lists the one the step names.
SHELL ["/bin/bash", "-o", "pipefail", "-c"]
RUN samtools --version | head -1 | grep -q 'samtools 1.24' && bcftools --version | head -1 \
    && bwa-mem2 version && gatk Mutect2 --version 2>&1 | grep -q '4.6.2.0' \
    && haplogrep3 trees | grep -q 'phylotree-rcrs@17.2' && haplocheck --help > /dev/null 2>&1; \
    python3 --version && ps --version && base64 --version | head -1 && awk 'BEGIN { exit 0 }'
