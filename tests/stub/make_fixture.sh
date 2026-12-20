#!/usr/bin/env bash

# Builds a fake cohort for the stub runs, all empty files except where the pipeline reads
# content at planning time (the pedigree, the wombat configs). Writes, under <dir>:
#   data/      the cohort tree: a pedigree, FASTQs and old CRAMs
#   refs/      every reference and resource file a step checks for
#   base.yml   the parameters shared by every scenario, with absolute paths
#
# The cohort, STUB:
#   FAM01  BC001 (father, FASTQ, two lanes)  BC002 (mother, FASTQ)  BC003 (child, GRCh38 CRAM)
#   FAM02  BC004 (singleton, GRCh37 CRAM)
# so alignment runs from FASTQ with a multi-unit merge, and realigns from both old references.
# BC003's row is given twice, the second time with its sex written 1.0: a repeated row is
# ignored, and must not make a family look as if it had more members than it has.
#
#   tests/stub/make_fixture.sh <dir>

set -euo pipefail

dir=$(mkdir -p "$1" && cd "$1" && pwd)
data="${dir}/data"
refs="${dir}/refs"

mkdir -p "${data}/cohorts/STUB" "${data}/fastq" "${data}/old_cram_38" "${data}/old_cram_37" \
    "${refs}/bundle/roh" "${refs}/wombat" "${refs}/annotation/gencode" "${dir}/scratch" \
    "${refs}/megane"

printf 'FID\tbarcode\tfather\tmother\tsex\tphenotype\n' > "${data}/cohorts/STUB/STUB.pedigree.tsv"
printf '%s\t%s\t%s\t%s\t%s\t%s\n' \
    FAM01 BC001 0 0 1 1 \
    FAM01 BC002 0 0 2 1 \
    FAM01 BC003 BC001 BC002 1 2 \
    FAM02 BC004 0 0 2 2 \
    FAM01 BC003 BC001 BC002 1.0 2 \
    >> "${data}/cohorts/STUB/STUB.pedigree.tsv"

# <run>_<x>_<project>_<x>_<barcode>_<lane>_<flowcell>.<dual>.R{1,2}.fastq.gz, as main.nf parses it
for unit in BC001_L001 BC001_L002 BC002_L001; do
    for read in R1 R2; do
        touch "${data}/fastq/RUN_X_PRJ001_X_${unit}_FC01.dual.${read}.fastq.gz"
    done
done
touch "${data}/old_cram_38/BC003.cram" "${data}/old_cram_38/BC003.cram.crai"
touch "${data}/old_cram_37/BC004.cram" "${data}/old_cram_37/BC004.cram.crai"

for f in ref.fa ref.fa.fai old37.fa old38.fa vep.ini gnomad.vcf.gz gnomad.vcf.gz.tbi \
         wisecondorx.100000.npz eh_thresholds.tsv \
         ancestry_catalog.tsv bundle/roh/sites.tsv.gz extract_me.tsv hg19ToHg38.over.chain.gz \
         annotation/gencode/gencode.stub.symbol.genes.bed.gz annotation/gencode/gencode.stub.symbol.exons.bed.gz annotation/gencode/gencode.stub.annotation.gtf.gz \
         gnomad_sv.vcf.gz megane/ref.mk megane/ref.mi somalier_sites.vcf.gz; do
    touch "${refs}/${f}"
done
# fastVEP and loftee's files, for annotation_engine: fastvep (main.nf checks they exist)
mkdir -p "${refs}/fastvep/vep_cache" "${refs}/fastvep/loftee"
touch "${refs}/fastvep/basic.gff3.gz" "${refs}/fastvep/basic.cache" "${refs}/fastvep/genes.gtf.gz"
# A de novo mask bundle: main.nf checks for its manifest and union before the run
mkdir -p "${refs}/denovo_masks"
printf 'flag\tfile\nLCR\tlcr.bed.gz\n' > "${refs}/denovo_masks/MANIFEST.tsv"
touch "${refs}/denovo_masks/lcr.bed.gz" "${refs}/denovo_masks/lcr.bed.gz.tbi" \
      "${refs}/denovo_masks/union.bed.gz" "${refs}/denovo_masks/union.bed.gz.tbi"
# A mito annotation bundle: main.nf checks for its three files, and the mito stubs stage two
mkdir -p "${refs}/mito_annot"
printf 'file\tsha256\n' > "${refs}/mito_annot/MANIFEST.tsv"
printf 'pos\tref\talt\tgene\tconsequence\n' | gzip -n > "${refs}/mito_annot/snv.tsv.gz"
printf 'pos\tref\talt\tgene\tconsequence\n' | gzip -n > "${refs}/mito_annot/indel.tsv.gz"
# BC001's coverage, already measured and XY: its chrX and chrY are called haploid at its first
# call. The CNV_COVERAGE_SAMPLE stub writes XX for every sample it measures, so BC002 (female)
# is diploid by its karyotype and BC003 (male in the pedigree) by the disagreement.
mkdir -p "${data}/samples/1/0/BC001/coverage"
echo stub > "${data}/samples/1/0/BC001/coverage/BC001.cov_b250q1.bw"
printf '{"sample": "BC001", "tag": "cov_b250q1", "chrX_ratio": 0.5, "chrY_ratio": 0.5}\n' \
    > "${data}/samples/1/0/BC001/coverage/BC001.cov_b250q1.json"
# A reference that is not GRCh38, for the refusal of deepvariant_haploid on it
touch "${refs}/small.fa"
printf 'chr1\t1000\t6\t60\t61\nchrX\t5000\t1100\t60\t61\nchrY\t3000\t6200\t60\t61\n' > "${refs}/small.fa.fai"
# A CNV panel for the cohort fit: main.nf reads its panel.json before the run
mkdir -p "${refs}/cnv_panel/v0"
printf '{"panel_version": "0", "tag": "cov_b250q1"}\n' > "${refs}/cnv_panel/v0/panel.json"
echo stub > "${refs}/cnv_panel/v0/panel.cov_b250q1.autosomes.median.bw"
# SVengers: main.nf checks for the panel's zarr.json and a 1 kb reference track cache before the run
mkdir -p "${refs}/svengers/pon.zarr" "${refs}/svengers/cache"
printf '{"zarr_format": 3, "node_type": "group", "attributes": {}}\n' > "${refs}/svengers/pon.zarr/zarr.json"
touch "${refs}/svengers/ghfc.toml" "${refs}/svengers/cache/reftracks_0123456789abcdef_1000_01234567.npz"
# The expansionhunter workflow reads the catalog itself, for the loci of multi-variant entries
cat > "${refs}/eh_catalog.json" <<'JSON'
[
  {"LocusId": "HTT", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr4:3074876-3074933", "VariantType": "Repeat"},
  {"LocusId": "FXN", "LocusStructure": "(A)*(GAA)*", "ReferenceRegion": ["chr9:69037261-69037286", "chr9:69037286-69037304"],
   "VariantId": ["FXN_A", "FXN"], "VariantType": ["Repeat", "RareRepeat"]}
]
JSON
# An empty config runs the standard wombat path; this one adds the external MNV annotation
: > "${refs}/wombat/standard.yml"
printf 'mnv:\n  annotate: external\n' > "${refs}/wombat/mnv.yml"

cat > "${dir}/base.yml" <<YAML
data: "${data}"
scratch: "${dir}/scratch"
work_dir: "${dir}/work"
ref: "${refs}/ref.fa"
ref_name: "GRCh38_stub"
fastq_pattern: "*.R{1,2}.fastq.gz"
old_cram_38: "${data}/old_cram_38"
old_ref_38: "${refs}/old38.fa"
old_cram_37: "${data}/old_cram_37"
old_ref_37: "${refs}/old37.fa"
vep_config: "${refs}/vep.ini"
vep_config_name: "vep_stub"
gnomad_file: "${refs}/gnomad.vcf.gz"
gnomad_filter_field: "AF"
gnomad_filter_threshold: "0.01"
annotation_annotation_path: "${refs}/annotation"
annotation_gencode: "gencode.stub"
wombat_config_path: "${refs}/wombat"
wombat_config_list: ["standard.yml", "mnv.yml"]
wisecondorx_binsize: 100000
wisecondorx_reference: "${refs}/wisecondorx.{binsize}.npz"
extractor_tsvs_list: ["${refs}/extract_me.tsv"]
liftover_chain: "${refs}/hg19ToHg38.over.chain.gz"
ancestry_catalog: "${refs}/ancestry_catalog.tsv"
ancestry_panel_name: "apgs_stub"
expansionhunter_catalog: "${refs}/eh_catalog.json"
expansionhunter_thresholds: "${refs}/eh_thresholds.tsv"
mei_kmer: "${refs}/megane/ref.mk"
mei_gnomad_sv: "${refs}/gnomad_sv.vcf.gz"
somalier_sites: "${refs}/somalier_sites.vcf.gz"
svengers_config: "${refs}/svengers/ghfc.toml"
svengers_pon: "${refs}/svengers/pon.zarr"
svengers_resources: "${refs}/svengers/cache"
max_cpus: 2
max_memory: "2.GB"
max_time: "1.h"
YAML
