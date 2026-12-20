process PYWOMBAT_FILTER {
    tag "${fid}-${wombat_config_name}"

    input:
    tuple val(fid), path(annotated_parquet), val(pedigree), path(wombat_config), val(wombat_config_name), val(vep_config_name), path(norm_bcf), path(norm_csi)

    output:
    tuple val(fid), val(wombat_config_name), val(vep_config_name), path("${fid}.${SplitLabel.rare(params)}.${vep_config_name}.filtered.${wombat_config_name}.tsv"), path("${fid}.${SplitLabel.rare(params)}.${vep_config_name}.filtered.${wombat_config_name}.to_annotate.vcf")

    script:
    // The pedigree is the cohort's rows of the family, given as text by the plan (see PYWOMBAT)
    """
    ${InputsSnapshot.decodeCommand(pedigree, "${fid}.pedigree.tsv")}
    wombat filter ${annotated_parquet} -p ${fid}.pedigree.tsv -F ${wombat_config} \
        --bcf ${norm_bcf} --fasta ${params.ref}${params.wombat_acmg_ruleset ? " --acmg-ruleset ${params.wombat_acmg_ruleset}" : ''} \
        -o ${fid}.${SplitLabel.rare(params)}.${vep_config_name}.filtered.${wombat_config_name} -v
    """

    stub:
    """
    touch ${fid}.${SplitLabel.rare(params)}.${vep_config_name}.filtered.${wombat_config_name}.tsv
    touch ${fid}.${SplitLabel.rare(params)}.${vep_config_name}.filtered.${wombat_config_name}.to_annotate.vcf
    """
}
