# What the alignment step runs with: samtools to re-extract read pairs from an old CRAM
# (collate | fastq, in place of bazam), to merge a sample's lanes and to sort and write the CRAM
# (in place of sambamba); bwa-mem2 or minibwa to align (params.aligner); samblaster to mark
# duplicates.
#
#   docker build --platform linux/amd64 -t fcliquet/align:1.0.0 containers/align
#   docker push fcliquet/align:1.0.0
#
# procps is there for Nextflow, which reads task metrics with ps.
FROM mambaorg/micromamba:2.0.5

RUN micromamba install -y -n base -c conda-forge -c bioconda \
        "samtools=1.25" \
        "htslib=1.25" \
        "bwa-mem2=2.3" \
        "minibwa=0.7" \
        "samblaster=0.1.26" \
        procps-ng \
    && micromamba clean -a -y

# Apptainer does not run the micromamba entrypoint, so the environment must be on PATH as is
ENV PATH=/opt/conda/bin:${PATH}

# Fail the build rather than the first task if anything did not resolve. bwa-mem2 2.3 still
# prints 2.2.1 as its version, so its package is what is checked.
SHELL ["/bin/bash", "-o", "pipefail", "-c"]
RUN samtools --version | head -1 | grep -q 'samtools 1.25' \
    && micromamba list -n base '^bwa-mem2$' | grep -q ' 2\.3 ' \
    && bwa-mem2 version > /dev/null 2>&1 \
    && minibwa version | grep -q '^0.7' \
    && samblaster --version 2>&1 | grep -q '0.1.26' \
    && ps --version
