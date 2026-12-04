#!/usr/bin/env nextflow

/*
 * Cohort frequencies: per-family share
 * The family's counts at its rare variants, and the masks its counted members bring to AN
 */

nextflow.enable.dsl=2

process FREQ_FAMILY {
  /*
  Count the family's rare split (freq_tables family): per record, the counted members' ALT
  alleles, heterozygotes, homozygotes and hemizygotes from genotypes of GQ >= 20 and DP >= 10, and
  an_fix, the alleles their masks give less those their genotypes give; the same for founders.
  The counts file is named after its checksum, so a rebuilt family's old share stays on disk for
  the cohort to subtract.

  Parameters
  ----------
  fid : val
    Family ID
  vcf : path
    The family's rare split and its index
  masks : path
    The counted members' masks and their indexes
  members : val
    The counted members, one TSV line each: sample, mask file, chrX ploidy outside and inside the
    PARs, founder (1/0)
  snapshot : val
    The family's inputs snapshot, as text
  label : val
    freq_label
  tables_script : path
    freq_tables

  Returns
  -------
  Tuple of family ID, its share.tsv, its counts file and its inputs snapshot
  */

  tag "${fid}"

  publishDir {
    def (s1, s2) = Sharding.getShards(fid)
    "${params.data}/families/${s1}/${s2}/${fid}/freq"
  },
    mode: 'copy',
    pattern: "${fid}.${label}.{share.tsv,inputs.tsv,counts.*.parquet}"

  label 'freq_family'

  input:
  tuple val(fid), path(vcf), path(masks), val(members), val(snapshot), val(label), path(tables_script)

  output:
  tuple val(fid), path("${fid}.${label}.share.tsv"), path("${fid}.${label}.counts.*.parquet"),
        path("${fid}.${label}.inputs.tsv"), emit: share

  script:
  def prefix = "${fid}.${label}"
  """
  set -euo pipefail

  ${InputsSnapshot.decodeCommand(snapshot, "${prefix}.inputs.tsv")}
  printf '%s' '${members.bytes.encodeBase64().toString()}' | base64 -d > members.tsv

  python3 ${tables_script} family --vcf ${vcf[0]} --members members.tsv --out-prefix ${prefix}
  """

  stub:
  def prefix = "${fid}.${label}"
  """
  ${InputsSnapshot.decodeCommand(snapshot, "${prefix}.inputs.tsv")}
  printf stub > ${prefix}.counts.0000000000000000.parquet
  printf '#share\\t${prefix}.counts.0000000000000000.parquet\\t0\\nsample\\tmask\\tmask_sha256\\tpx\\tppar\\tfounder\\tancestry\\tplatform\\n' > ${prefix}.share.tsv
  """
}
