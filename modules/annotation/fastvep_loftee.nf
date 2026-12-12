#!/usr/bin/env nextflow

/*
 * Annotation: fastVEP, then loftee (the LOFTEE rules, reimplemented), on a family's rare variants.
 * The alternative to VEP_ANNOTATION when annotation_engine is 'fastvep'.
 */

nextflow.enable.dsl=2

process FASTVEP_LOFTEE {
  /*
  Annotate a family's rare VCF with fastVEP, then add LoF, LoF_filter, LoF_flags and LoF_info to
  each CSQ entry with loftee, as the LOFTEE plugin does in VEP. The output has the name and the
  place of VEP_ANNOTATION's, so BCFTOOLS_ANNOTATE and Wombat read it as they read VEP's.

  fastVEP has no --gencode_basic: fastvep_transcript_cache must be built from a GFF3 that holds
  only the GENCODE-basic transcripts (documentation/params.md), and readthrough and artifact
  transcripts are left out as VEP's cache leaves them out. fastvep_cache_dir is VEP's own cache
  directory, read only for the known variants (Existing_variation, AF, CLIN_SIG, PUBMED).

  Parameters
  ----------
  fid : str
    Family ID
  vcf : path
    Input VCF.gz file (e.g., FID.rare.vcf.gz)
  vcf_index : path
    VCF index file (.tbi)

  Returns
  -------
  Tuple of family ID, annotated VCF.gz (FID.rare.vep_config_name.vcf.gz) and its .tbi
  */

  tag "$fid"

  publishDir {
    def (s1, s2) = Sharding.getShards(fid)
    "${params.data}/families/${s1}/${s2}/${fid}/vcfs"
  },
    mode: 'copy',
    pattern: "*.${params.vep_config_name}.vcf.gz*"

  label 'vep'

  input:
  tuple val(fid), path(vcf), path(vcf_index)

  output:
  tuple val(fid), path("${output_vcf}"), path("${output_vcf}.tbi"), emit: annotated_vcfs

  script:
  base_name = vcf.baseName.replaceAll(/\.vcf$/, '')
  output_vcf = "${base_name}.${params.vep_config_name}.vcf.gz"
  loftee_args = params.loftee_args ?: ''

  """
  export RAYON_NUM_THREADS=${task.ext.sized.threads}

  fastvep annotate \\
      --input ${vcf} \\
      --output ${base_name}.fastvep.vcf \\
      --transcript-cache ${params.fastvep_transcript_cache} \\
      --fasta ${params.fastvep_fasta} \\
      --cache-dir ${params.fastvep_cache_dir} \\
      --exclude-readthrough --exclude-artifact \\
      --distance 5000 \\
      --symbol --numbers --biotype --total-length --canonical --show-ref-allele \\
      --hgvs --af --check-existing --pubmed \\
      --no-progress

  loftee annotate \\
      --gff3 ${params.fastvep_gff3} \\
      --gtf ${params.loftee_gtf} \\
      --resources ${params.loftee_resources} \\
      --fasta ${params.fastvep_fasta} \\
      ${loftee_args} \\
      --input ${base_name}.fastvep.vcf \\
      --output ${output_vcf}
  rm ${base_name}.fastvep.vcf

  tabix -p vcf ${output_vcf}
  """

  stub:
  base_name = vcf.baseName.replaceAll(/\.vcf$/, '')
  output_vcf = "${base_name}.${params.vep_config_name}.vcf.gz"
  """
  touch ${output_vcf}
  touch ${output_vcf}.tbi
  """
}
