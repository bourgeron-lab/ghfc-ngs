#!/usr/bin/env nextflow

/*
 * Cohort frequencies: a cohort Wombat table with the frequencies
 * The cohort table, left-joined with the current version's sites table
 */

nextflow.enable.dsl=2

process FREQ_WOMBAT {
  /*
  Write a copy of one cohort Wombat table with the frequencies of one version of the cohort's
  accumulators (freq_tables wombat): freq_ac, freq_an, freq_af, freq_n_families, the same for
  founders, and the ancestry group maximum, at the end of every row. The table's own columns
  are written back as they were read. A JSON beside it names the version joined, so the planner
  remakes the copy when the current version changes.

  Parameters
  ----------
  cohort : val
    Cohort name
  config : val
    Wombat config name
  table : path
    The cohort Wombat table (<cohort>.rare.<vep>.annotated.<config>.results.tsv)
  sites : path
    The version's sites.parquet
  info : path
    The version's freq.json
  label : val
    freq_label
  tables_script : path
    freq_tables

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
  tuple val(cohort), val(config), path(table), path(sites, stageAs: 'freq/sites.parquet'),
        path(info, stageAs: 'freq/freq.json'), val(label), path(tables_script)

  output:
  tuple val(config), path("*.${label}.tsv"), path("*.${label}.json"), emit: table

  script:
  def base = table.name.replaceAll(/\.tsv$/, '')
  """
  set -euo pipefail

  python3 ${tables_script} wombat \\
      --table ${table} \\
      --sites freq/sites.parquet \\
      --info freq/freq.json \\
      --out ${base}.${label}.tsv \\
      --out-json ${base}.${label}.json
  """

  stub:
  def base = table.name.replaceAll(/\.tsv$/, '')
  """
  version=\$(sed -n 's/.*"version": *\\([0-9][0-9]*\\).*/\\1/p' freq/freq.json | head -n 1)
  head -n 1 ${table} > ${base}.${label}.tsv
  printf '{"label": "${label}", "version": %s}\\n' "\${version}" > ${base}.${label}.json
  """
}
