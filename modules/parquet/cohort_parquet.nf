#!/usr/bin/env nextflow

/*
 * Parquet copy of a cohort table
 * For the cohort tables whose merge runs in an image without polars
 */

nextflow.enable.dsl=2

process COHORT_PARQUET {
  /*
  Write the Parquet copy of one cohort table, beside it (modules/parquet/scripts/tsv_parquet)

  The ROH, ExpansionHunter and denovo cohort merges run in their tools' images, which have no
  polars, so their copy is a task of its own, in the default image, on the table the merge has
  just made in the same run. The Wombat and WisecondorX merges write theirs themselves. When
  this task fails, the table is published without its copy, and the next run merges it again.

  Parameters
  ----------
  subdir : val
    The table's directory under cohorts/<cohort>/, where the copy is published
  table : path
    The cohort TSV
  sort : val
    The columns to sort by, comma-separated (see tsv_parquet)
  tsv_parquet : path
    modules/parquet/scripts/tsv_parquet

  Returns
  -------
  The copy, <table name without .tsv>.parquet
  */

  tag "${table.name}"

  publishDir "${params.data}/cohorts/${params.cohort_name}/${subdir}",
    mode: 'copy',
    pattern: "*.parquet"

  label 'cohort_parquet'

  input:
  // Staged under its own name: the copy's name differs by its extension (a stageAs directory would
  // be part of table.name, and of the copy's path)
  tuple val(subdir), path(table), val(sort), path(tsv_parquet)

  output:
  path "${copy}", emit: parquet

  script:
  copy = table.name.replaceAll(/\.tsv$/, '.parquet')
  """
  set -euo pipefail
  python3 ${tsv_parquet} ${table} ${copy} --sort '${sort}'
  """

  stub:
  copy = table.name.replaceAll(/\.tsv$/, '.parquet')
  """
  touch ${copy}
  """
}
