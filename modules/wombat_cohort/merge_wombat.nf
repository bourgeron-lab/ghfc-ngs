#!/usr/bin/env nextflow

/*
 * Wombat cohort merge module
 * Merges all family Wombat TSV files into cohort-level TSV files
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

  Returns
  -------
  Tuple of cohort name, wombat config name, output name, and merged TSV file
  */

  tag "${cohort_name}-${wombat_config_name}-${output_name}"

  publishDir "${params.data}/cohorts/${cohort_name}/wombat",
    mode: 'copy',
    pattern: "${cohort_name}.*.tsv"

  container 'docker://ubuntu:22.04'
  
  label 'merge_wombat'

  input:
  val cohort_name
  path wombat_tsv_files
  val vep_config_name
  val wombat_config_name
  val output_name
  path merge_wombat

  output:
  tuple val(cohort_name), val(wombat_config_name), val(output_name), path("${output_tsv}"), emit: cohort_wombat_tsv

  script:
  // The .annotated. segment matches the path createAnalysisPlan checks for and the
  // per-family naming; without it the plan never finds this file and the cohort is
  // re-merged on every single run
  output_tsv = "${cohort_name}.rare.${vep_config_name}.annotated.${wombat_config_name}.${output_name}.tsv"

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
  """

  stub:
  output_tsv = "${cohort_name}.rare.${vep_config_name}.annotated.${wombat_config_name}.${output_name}.tsv"
  """
  echo "header" > ${output_tsv}
  """
}
