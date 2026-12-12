#!/usr/bin/env nextflow

/*
 * VCF normalization module for DeepVariant family workflow
 * Outputs BCF format instead of VCF
 */

nextflow.enable.dsl=2

process NORMALIZE {

    tag "$fid"

    publishDir {
        def (s1, s2) = Sharding.getShards(fid)
        "${params.data}/families/${s1}/${s2}/${fid}/vcfs"
    }, mode: 'copy'

    input:
    tuple val(fid), path(vcf), path(tbi), val(ploidy_record)

    output:
    tuple val(fid), path("${fid}.norm.bcf"), path("${fid}.norm.bcf.csi"), emit: normalized_bcf
    // Each member's haploid contigs as this joint call saw them (lib/Karyotype.groovy)
    tuple val(fid), path("${fid}.norm.ploidy.tsv"), emit: ploidy

    script:
    """
    # Normalize the VCF file and output as BCF
    zcat ${vcf} | \\
        sed -e 's/ID=AD,Number=\\./ID=AD,Number=R/' | \\
        bcftools norm -m - -w 1000 -c s -f ${params.ref} --threads ${task.ext.sized.threads} -Ob -o ${fid}.norm.bcf

    # Index the normalized BCF
    bcftools index ${fid}.norm.bcf

    ${InputsSnapshot.decodeCommand(ploidy_record, "${fid}.norm.ploidy.tsv")}
    """

    stub:
    """
    touch ${fid}.norm.bcf
    touch ${fid}.norm.bcf.csi
    ${InputsSnapshot.decodeCommand(ploidy_record, "${fid}.norm.ploidy.tsv")}
    """
}
