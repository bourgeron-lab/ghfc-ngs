#!/usr/bin/env bash

# One sample of the mito step, from its CRAM (MITO_SAMPLE runs it in fcliquet/mito):
#
#   mito_sample.sh <barcode> <cram> <ref> <label> <cpus> <java_mem_mb> <mito_tables>
#
# 1. chrM and two NUMT sinks cut out of the reference; normal.fa and shifted.fa (chrM rotated by
#    8 kb, so the control region lies in its middle), indexed for bwa-mem2, samtools and GATK.
# 2. Coverage from the CRAM at MAPQ >= 20, duplicates out: chrM, chr20:30-40 Mb (the nuclear
#    depth) and chrEBV when the header has it.
# 3. The reads of chrM and of the sinks, primary and not duplicate (the CRAM's own marking), with
#    their unmapped mates, back to FASTQ; a read whose mate maps elsewhere is dropped.
# 4. bwa-mem2 to each reference; Mutect2 in mitochondria mode on chrM:576-16024 of the normal
#    one and chrM:8025-9144 of the shifted one (the control region), lifted back, merged, filtered
#    by FilterMutectCalls (min allele fraction 0.01) and split to one allele per row: <prefix>.vcf.gz.
#    GATK 4.6 has no NuMT filter (gnomAD's --autosomal-coverage, GATK 4.1): the sinks and the
#    NUMT floor of mito_tables stand in for it.
# 5. HaploGrep 3 on the PASS calls, haplocheck on all of them.
# 6. Allele counts at every position (mpileup, MAPQ and base quality >= 20, no BAQ).
# 7. mito_tables sample: <prefix>.tsv and <prefix>.calls.tsv.

set -euo pipefail

barcode=$1
cram=$2
ref=$3
label=$4
cpus=$5
java_mem=$6
tables=$7

prefix="${barcode}.${label}"
sinks=(chr1:629084-634422 chr17:22521366-22521502)
tree=phylotree-fu-rcrs@1.2
mkdir -p tmp refs
export TMPDIR="${PWD}/tmp"
gatk_java="-Xmx${java_mem}m -Djava.io.tmpdir=${PWD}/tmp"

# 1. References
samtools faidx "${ref}" chrM > chrM.fa
samtools faidx "${ref}" "${sinks[@]}" > sinks.fa
python3 "${tables}" refs --chrm chrM.fa --sinks sinks.fa --out-dir refs
for r in normal shifted; do
    samtools faidx "refs/${r}.fa"
    bwa-mem2 index "refs/${r}.fa" > /dev/null 2>&1
    gatk --java-options "${gatk_java}" CreateSequenceDictionary -R "refs/${r}.fa" -O "refs/${r}.dict" --QUIET true \
        --VERBOSITY ERROR
done

# 2. Coverage: label, mean depth, reads
samtools view -H --reference "${ref}" "${cram}" > header.sam
coverage() {
    samtools coverage --min-MQ 20 --reference "${ref}" -r "$2" "${cram}" | awk -v l="$1" 'NR == 2 { print l, $7, $4 }'
}
{
    coverage chrM chrM
    coverage nuclear chr20:30000001-40000000
    if awk -F'\t' '$1 == "@SQ" && $2 == "SN:chrEBV" { found = 1 } END { exit !found }' header.sam; then
        coverage chrEBV chrEBV
    fi
} > coverage.txt

# 3. Reads
samtools view -u -F 0xF00 --reference "${ref}" "${cram}" chrM "${sinks[@]}" \
    | samtools collate -u -O - tmp/collate \
    | samtools fastq -n -1 r1.fq.gz -2 r2.fq.gz -0 /dev/null -s /dev/null -

# 4. Alignment and calls
rg="@RG\tID:${barcode}\tSM:${barcode}\tPL:ILLUMINA"
for r in normal shifted; do
    bwa-mem2 mem -t "${cpus}" -Y -K 100000000 -R "${rg}" "refs/${r}.fa" r1.fq.gz r2.fq.gz 2> "bwa.${r}.log" \
        | samtools sort -@ 2 -T "tmp/sort.${r}" -o "${r}.bam" -
    samtools index "${r}.bam"
done
mutect() {
    gatk --java-options "${gatk_java}" Mutect2 -R "refs/$1.fa" -I "$1.bam" -L "$2" --mitochondria-mode \
        --annotation StrandBiasBySample --max-reads-per-alignment-start 75 --max-mnp-distance 0 \
        -O "$1.vcf.gz" --verbosity ERROR
}
mutect normal chrM:576-16024
mutect shifted chrM:8025-9144
python3 "${tables}" lift --vcf shifted.vcf.gz --out lifted.vcf
{ bcftools view -h normal.vcf.gz; bcftools view -H normal.vcf.gz; grep -v '^#' lifted.vcf || true; } \
    | bcftools sort -T tmp -Oz -o raw.vcf.gz -
bcftools index -t raw.vcf.gz
gatk --java-options "${gatk_java}" MergeMutectStats --stats normal.vcf.gz.stats --stats shifted.vcf.gz.stats \
    -O raw.vcf.gz.stats --verbosity ERROR
gatk --java-options "${gatk_java}" FilterMutectCalls -V raw.vcf.gz -R refs/normal.fa --stats raw.vcf.gz.stats \
    --mitochondria-mode --max-alt-allele-count 4 --min-allele-fraction 0.01 -O filtered.vcf.gz --verbosity ERROR
bcftools norm -m -any filtered.vcf.gz -Oz -o "${prefix}.vcf.gz"
bcftools index -t "${prefix}.vcf.gz"

# 5. Haplogroup and contamination
bcftools view -f PASS "${prefix}.vcf.gz" -Ov -o pass.vcf
haplogrep3 classify --tree "${tree}" --input pass.vcf --output haplogrep.txt > haplogrep.log 2>&1 \
    || { cat haplogrep.log >&2; : > haplogrep.txt; }
bcftools view "${prefix}.vcf.gz" -Ov -o all.vcf
haplocheck --out haplocheck.txt all.vcf > haplocheck.log 2>&1 || { cat haplocheck.log >&2; : > haplocheck.txt; }

# 6. Counts
samtools mpileup -a -d 0 -q 20 -Q 20 -B -f refs/normal.fa -r chrM:576-16024 normal.bam 2> /dev/null > normal.pileup
samtools mpileup -a -d 0 -q 20 -Q 20 -B -f refs/shifted.fa -r chrM:8025-9144 shifted.bam 2> /dev/null > shifted.pileup
python3 "${tables}" counts --normal normal.pileup --shifted shifted.pileup --out "${prefix}.counts.tsv.gz"

# 7. Tables
python3 "${tables}" sample --sample "${barcode}" --vcf "${prefix}.vcf.gz" --counts "${prefix}.counts.tsv.gz" \
    --coverage coverage.txt --haplogrep haplogrep.txt --haplocheck haplocheck.txt --out-prefix "${prefix}"
