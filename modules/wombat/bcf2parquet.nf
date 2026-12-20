process BCF2PARQUET {
    tag "${fid}"

    publishDir {
        def (s1, s2) = Sharding.getShards(fid)
        "${params.data}/families/${s1}/${s2}/${fid}/wombat"
    }, mode: 'copy'

    input:
    tuple val(fid), path(annotated_bcf), path(annotated_csi), val(vep_config_name)

    output:
    tuple val(fid), path("${fid}.${SplitLabel.rare(params)}.${vep_config_name}.annotated.parquet")

    script:
    """
    bcftools +split-vep -c - -p VEP_ -O b -o ${fid}.${SplitLabel.rare(params)}.${vep_config_name}.vep_splitted.bcf -d ${annotated_bcf}
    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%QUAL\\t%FILTER\\t%INFO[\\t%GT:%DP:%GQ:%AD]\\n' -HH ${fid}.${SplitLabel.rare(params)}.${vep_config_name}.vep_splitted.bcf | gzip -c > ${fid}.${SplitLabel.rare(params)}.${vep_config_name}.annotated.tsv.gz
    wombat prepare ${fid}.${SplitLabel.rare(params)}.${vep_config_name}.annotated.tsv.gz -o ${fid}.${SplitLabel.rare(params)}.${vep_config_name}.annotated.parquet
    """

    stub:
    """
    touch ${fid}.${SplitLabel.rare(params)}.${vep_config_name}.annotated.parquet
    """
}
