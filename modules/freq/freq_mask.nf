#!/usr/bin/env nextflow

/*
 * Cohort frequencies: per-sample callable mask
 * The positions of a sample's gVCF whose genotype is known with confidence
 */

nextflow.enable.dsl=2

process FREQ_MASK {
  /*
  Make a sample's callable mask from its gVCF: reference blocks of GQ >= 20 and MIN_DP >= 10, and
  variant or RefCall records of GQ >= 20 and DP >= 10 with no missing allele, merged, on chr1-22
  and chrX (freq_tables mask). The mask is the sample's share of the cohort's AN array.

  Parameters
  ----------
  barcode : val
    Sample ID
  gvcf : path
    The sample's DeepVariant gVCF
  gvcf_tbi : path
    Its index
  tables_script : path
    freq_tables, staged in so it is reachable inside the container

  Returns
  -------
  Tuple of barcode, the mask and its tabix index
  */

  tag "${barcode}"

  publishDir {
    def (s1, s2) = Sharding.getShards(barcode)
    "${params.data}/samples/${s1}/${s2}/${barcode}/deepvariant"
  },
    mode: 'copy',
    pattern: "${barcode}.callable_gq20dp10.bed.gz*"

  label 'freq_mask'

  input:
  tuple val(barcode), path(gvcf), path(gvcf_tbi), path(tables_script)

  output:
  tuple val(barcode), path("${barcode}.callable_gq20dp10.bed.gz"), path("${barcode}.callable_gq20dp10.bed.gz.tbi"),
        emit: mask

  script:
  def mask = "${barcode}.callable_gq20dp10.bed.gz"
  """
  set -euo pipefail

  bcftools query -f '%CHROM\\t%POS\\t%END\\t%ALT\\t[%GT]\\t[%GQ]\\t[%DP]\\t[%MIN_DP]\\n' ${gvcf} \\
    | python3 ${tables_script} mask \\
    | bgzip -c > ${mask}
  tabix -p bed ${mask}
  """

  stub:
  def mask = "${barcode}.callable_gq20dp10.bed.gz"
  """
  printf 'chr1\\t0\\t1000\\n' | bgzip -c > ${mask}
  tabix -p bed ${mask}
  """
}
