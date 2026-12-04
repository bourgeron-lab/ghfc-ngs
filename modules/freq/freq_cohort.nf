#!/usr/bin/env nextflow

/*
 * Cohort frequencies: the cohort's accumulators
 * The next version of the counts and AN arrays, from the current one and what changed
 */

nextflow.enable.dsl=2

process FREQ_COHORT {
  /*
  Write the next version of the cohort's accumulators (freq_tables cohort): the counts summed over
  the families' shares, the AN arrays summed over their counted members' masks, in the total and
  in each stratum (ancestry and platform groups), the sites table readers join, and its sites-only
  BCF. Incremental on the current version: the shares and masks that left or
  changed are subtracted and the new ones added. From scratch with freq_rebuild, with no current
  version, or when a share or mask to subtract is gone or has changed.

  Parameters
  ----------
  cohort : val
    Cohort name
  version : val
    The version number written
  previous : path
    The current version's directory, or nothing
  shares : path
    The families' share.tsv and counts files, current and old
  masks : path
    The masks of every counted member, current and old, and their indexes
  share_tsvs : val
    The current share.tsv file names
  ref_fai : path
    The reference's index, for the chromosome lengths
  rebuild : val
    freq_rebuild
  label : val
    freq_label
  policy : val
    The exclusion policy: '#rule<TAB>name<TAB>description' lines, then family, sample and reason
    of every member not counted (the version's excluded.tsv; freq.json records the rules)
  tables_script : path
    freq_tables

  Returns
  -------
  Tuple of cohort name and the version directory
  */

  tag "${cohort}"

  publishDir "${params.data}/cohorts/${cohort}/freq/${label}",
    mode: 'copy',
    pattern: "v${version}"

  label 'freq_cohort'

  input:
  tuple val(cohort), val(version), path(previous, stageAs: 'previous/*'), path(shares, stageAs: 'shares/*'),
        path(masks, stageAs: 'masks/*'), val(share_tsvs), path(ref_fai), val(rebuild), val(label), val(policy), path(tables_script)

  output:
  tuple val(cohort), path("v${version}"), emit: version

  script:
  def prev = previous instanceof List ? previous : (previous ? [previous] : [])
  """
  set -euo pipefail

  cat > policy.tsv << 'GHFC_FREQ_POLICY'
${policy}GHFC_FREQ_POLICY

  python3 ${tables_script} cohort \\
      --label ${label} \\
      --cohort ${cohort} \\
      --version ${version} \\
      ${prev ? "--previous ${prev[0]}" : ''} \\
      --shares ${share_tsvs.collect { name -> "shares/${name}" }.join(' ')} \\
      --share-dirs shares \\
      --mask-dirs masks \\
      --fai ${ref_fai} \\
      ${rebuild ? '--rebuild' : ''} \\
      --policy policy.tsv \\
      --out v${version}
  """

  stub:
  """
  mkdir -p v${version}/an
  cat > policy.tsv << 'GHFC_FREQ_POLICY'
${policy}GHFC_FREQ_POLICY
  grep -v '^#' policy.tsv > v${version}/excluded.tsv
  printf 'family\\tshare\\tshare_sha256\\tsample\\tmask\\tmask_sha256\\tpx\\tppar\\tfounder\\tancestry\\tplatform\\n' > v${version}/manifest.tsv
  for name in ${share_tsvs.join(' ')}; do
    fid=\${name%.${label}.share.tsv}
    awk -F'\\t' -v fid="\${fid}" '\$1 == "#share" { print fid "\\t" \$2 "\\t" \$3 "\\t.\\t.\\t.\\t0\\t0\\t0\\t.\\t." }' "shares/\${name}" >> v${version}/manifest.tsv
  done
  printf stub > v${version}/counts.parquet
  printf stub > v${version}/sites.parquet
  printf stub > v${version}/sites.bcf
  touch v${version}/sites.bcf.csi
  printf '{"format": 2, "label": "${label}", "version": ${version}}\\n' > v${version}/freq.json
  """
}
