#!/usr/bin/env nextflow

/*
 * Wombat cohort merge module
 * Merges all family Wombat TSV files into cohort-level TSV files, each with a Parquet copy
 */

nextflow.enable.dsl=2

process MERGE_WOMBAT {
  /*
  Merge all family Wombat TSV files into cohort-level TSV files

  Parameters
  ----------
  cohort_name : val
    Name of the cohort
  wombat_tsv_files : list
    List of Wombat TSV files from all families
  vep_config_name : val
    VEP configuration name for output file naming
  wombat_config_name : val
    Wombat configuration name for output file naming
  output_name : val
    Output file name (from impact section in wombat config)
  merge_wombat : path
    scripts/merge_wombat, which merges the tables by column name when their headers differ
  tsv_parquet : path
    modules/parquet/scripts/tsv_parquet, which writes the Parquet copy

  Returns
  -------
  Tuple of cohort name, wombat config name, output name, and merged TSV file; and the Parquet
  copy of the TSV (same name, .parquet): a family_id column first, from the family table each
  row came from, then the TSV's columns, typed, sorted by family_id then sample
  */

  tag "${cohort_name}-${wombat_config_name}-${output_name}"

  publishDir "${params.data}/cohorts/${cohort_name}/wombat",
    mode: 'copy',
    pattern: "${cohort_name}.*.{tsv,parquet}"

  // The default container: the Parquet copy needs python3 and polars
  label 'merge_wombat'

  input:
  val cohort_name
  path wombat_tsv_files
  val vep_config_name
  val wombat_config_name
  val output_name
  path merge_wombat
  path tsv_parquet

  output:
  tuple val(cohort_name), val(wombat_config_name), val(output_name), path("${output_tsv}"), emit: cohort_wombat_tsv
  path "${output_parquet}", emit: cohort_wombat_parquet

  script:
  // The .annotated. segment matches the path createAnalysisPlan checks for and the
  // per-family naming; without it the plan never finds this file and the cohort is
  // re-merged on every single run
  output_tsv = "${cohort_name}.${SplitLabel.rare(params)}.${vep_config_name}.annotated.${wombat_config_name}.${output_name}.tsv"
  output_parquet = output_tsv.replaceAll(/\.tsv$/, '.parquet')
  family_suffix = ".${SplitLabel.rare(params)}.${vep_config_name}.annotated.${wombat_config_name}.tsv"

  """
  set -euo pipefail

  # sort and mktemp use TMPDIR; the host value (e.g. /local/scratch/tmp) is not mounted in the container
  export TMPDIR=\$(pwd)

  # List all matching TSV files (sorted for consistency)
  # New pattern: {FID}.rare.{vep_config_name}.annotated.{wombat_config_name}.tsv
  # find, not ls: a large cohort expands the glob past the kernel argument limit
  find . -maxdepth 1 -name '*.annotated.${wombat_config_name}.tsv' -printf '%f\\n' | sort -u > file_list.txt

  # Refuse to publish an empty cohort file over an existing one
  if [ ! -s file_list.txt ]; then
    echo "ERROR: no family Wombat TSV files were staged for cohort ${cohort_name}" >&2
    exit 1
  fi

  # One header: it, then every table's rows. Different headers (tables built by other pywombat
  # versions, or with and without wombat_acmg_ruleset): merged by column name (scripts/merge_wombat)
  bash ${merge_wombat} file_list.txt ${output_tsv}

  # The Parquet copy. A Wombat table has no family column: each family's row count, in the
  # order merge_wombat appended them, gives it one (a table without columns adds no row)
  while IFS= read -r table; do
    if [ -n "\$(head -n 1 "\${table}")" ]; then rows=\$(tail -n +2 "\${table}" | wc -l); else rows=0; fi
    printf '%s\\t%s\\n' "\$(basename "\${table}" '${family_suffix}')" "\${rows}"
  done < file_list.txt > family_rows.tsv
  python3 ${tsv_parquet} ${output_tsv} ${output_parquet} --sort family_id,sample --family-rows family_rows.tsv
  """

  stub:
  output_tsv = "${cohort_name}.${SplitLabel.rare(params)}.${vep_config_name}.annotated.${wombat_config_name}.${output_name}.tsv"
  output_parquet = output_tsv.replaceAll(/\.tsv$/, '.parquet')
  """
  echo "header" > ${output_tsv}
  touch ${output_parquet}
  """
}
