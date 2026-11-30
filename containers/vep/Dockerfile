# The annotation step's VEP (VEP_ANNOTATION, VEP_MNV_ANNOTATION): Ensembl's release 115 image,
# plus samtools, which it lacks. The LOFTEE plugin (LoF.pm, grch38 branch) looks up the
# ancestral allele by running `samtools faidx` on human_ancestor_fa. Without samtools it logs
# `Can't exec "samtools"` and carries on, so the ANC_ALLELE filter never fired: 0 times in
# 4,004 LoF rows of 36 GHFC-GRCh38 families. VEP renames chr1 to 1 before the plugin sees the
# variant, so the ancestor FASTA's Ensembl names match; samtools was the only thing missing.
#
#   docker build --platform linux/amd64 -t fcliquet/ensembl-vep:release_115.0-samtools containers/vep
#   docker push fcliquet/ensembl-vep:release_115.0-samtools
#
# samtools 1.24 comes from bioconda, built in micromamba's /opt/conda and copied to the same path,
# appended to PATH so that VEP keeps the tabix and bgzip of its own htslib.
FROM mambaorg/micromamba:2.0.5 AS samtools
RUN micromamba install -y -n base -c conda-forge -c bioconda "samtools=1.24" "htslib=1.24" \
    && micromamba clean -a -y

FROM ensemblorg/ensembl-vep:release_115.0
COPY --from=samtools /opt/conda /opt/conda
ENV PATH=${PATH}:/opt/conda/bin

# Fail the build rather than the first task if anything did not resolve
SHELL ["/bin/bash", "-o", "pipefail", "-c"]
RUN samtools --version | head -1 | grep -q 'samtools 1.24' \
    && [ "$(command -v tabix)" = /usr/local/bin/tabix ] \
    && grep -q 'ENSEMBL VARIANT EFFECT PREDICTOR' <(vep --help) && ps --version
