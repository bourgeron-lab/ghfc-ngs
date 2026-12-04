#!/usr/bin/env nextflow

/*
 * Cohort frequencies: a cohort Wombat table with the frequencies
 * The cohort table, annotated by pywombat (wombat freq) with the current version's accumulators
 */

nextflow.enable.dsl=2

process FREQ_WOMBAT {
  /*
  Write a copy of one cohort Wombat table with the frequencies of one version of the cohort's
  accumulators, through pywombat's wombat freq (the one implementation of the join, also behind
  wombat filter --freq): freq_ac, freq_an, freq_af, freq_n_families, the same for founders, and
  the ancestry group maximum, at the end of every row. A row with a site in sites.parquet gets its
  columns; a counted variant (chr1-22, chrX, biallelic) with no site gets AC 0 and its AN from the
  AN arrays (less the an_fix of counts.parquet); a variant the accumulators do not count gets
  nothing. The table's own columns are written back as they were read. A JSON beside it names the
  version joined, so the planner remakes the copy when the current version changes.

  Parameters
  ----------
  cohort : val
    Cohort name
  config : val
    Wombat config name
  table : path
    The cohort Wombat table (<cohort>.rare.<vep>.annotated.<config>.results.tsv)
  version_dir : path
    The version directory (v<N>: sites.parquet, an/, counts.parquet, freq.json), staged whole
  label : val
    freq_label

  Returns
  -------
  Tuple of the Wombat config name, the table with the frequencies and its JSON
  */

  tag "${cohort}-${config}"

  publishDir "${params.data}/cohorts/${cohort}/freq/${label}/wombat",
    mode: 'copy',
    pattern: "*.${label}.{tsv,json}"

  label 'freq_wombat'

  input:
  tuple val(cohort), val(config), path(table), path(version_dir), val(label)

  output:
  tuple val(config), path("*.${label}.tsv"), path("*.${label}.json"), emit: table

  script:
  def base = table.name.replaceAll(/\.tsv$/, '')
  """
  set -euo pipefail

  wombat freq ${table} \\
      --freq ${version_dir} \\
      -o ${base}.${label}.tsv \\
      --out-json ${base}.${label}.json \\
      -v
  """

  stub:
  def base = table.name.replaceAll(/\.tsv$/, '')
  """
  version=\$(sed -n 's/.*"version": *\\([0-9][0-9]*\\).*/\\1/p' ${version_dir}/freq.json | head -n 1)
  head -n 1 ${table} > ${base}.${label}.tsv
  printf '{"label": "${label}", "version": %s, "keys_from_an": 0}\\n' "\${version}" > ${base}.${label}.json
  """
}
