#!/usr/bin/env nextflow

/*
 * ROH: cohort table merge module
 * Concatenates the family ROH tables into cohort tables and counts cohort ROH islands
 */

nextflow.enable.dsl=2

process ROH_COHORT_MERGE {
  /*
  Concatenate the family ROH tables across the cohort, and count ROH islands

  One task for every table kind, unlike the ancestry merge, because two kinds are
  legitimately absent for some families (a singleton has no kinship table) and the
  window count needs the per-sample and segment tables together. See the script's
  docstring for the window table.

  Parameters
  ----------
  cohort_name : val
    Name of the cohort
  family_tables : list
    Every family table to merge, of any kind
  panel_name : val
    Label identifying this panel/threshold combination in output file names
  roh_cohort_merge : path
    The merge script, staged in so it is reachable inside the container
  tsv_parquet : path
    modules/parquet/scripts/tsv_parquet, which writes the Parquet copies of roh and roh_genes

  Returns
  -------
  Tuple of cohort name and the merged tables; and the Parquet copies of the two large ones,
  <cohort>.<panel>.{roh,roh_genes}.parquet (roh_genes when its TSV is written), typed, sorted by
  family_id then IID
  */

  tag "${cohort_name}"

  publishDir "${params.data}/cohorts/${cohort_name}/roh",
    mode: 'copy',
    pattern: "${cohort_name}.${panel_name}.{froh.tsv,roh.tsv,roh_genes.tsv,kinship.tsv,roh_windows.tsv,roh.parquet,roh_genes.parquet}"

  label 'roh_cohort_merge'

  input:
  tuple val(cohort_name), path(family_tables, stageAs: 'input_tables/*'), val(panel_name), path(roh_cohort_merge),
        path(tsv_parquet)

  output:
  tuple val(cohort_name), path("${cohort_name}.${panel_name}.*.tsv"), emit: cohort_tables
  path "${cohort_name}.${panel_name}.*.parquet", emit: parquet

  script:
  """
  set -euo pipefail

  python3 ${roh_cohort_merge} \\
      --input-dir input_tables \\
      --cohort ${cohort_name} \\
      --panel ${panel_name}

  # The Parquet copies of the two large tables; roh_genes is only written when gene BEDs are set
  for kind in roh roh_genes; do
    table=${cohort_name}.${panel_name}.\${kind}
    if [ -e "\${table}.tsv" ]; then
      python3 ${tsv_parquet} "\${table}.tsv" "\${table}.parquet" --sort family_id,IID
    fi
  done
  """

  stub:
  """
  # Like the script: a kind is written only when some family staged a table of it
  kinds="froh roh roh_windows"
  for kind in roh_genes kinship; do
    if ls input_tables/*.\${kind}.tsv >/dev/null 2>&1; then kinds="\${kinds} \${kind}"; fi
  done
  for kind in \${kinds}; do
    printf 'IID\\tfamily_id\\nS1\\tFAM1\\n' > ${cohort_name}.${panel_name}.\${kind}.tsv
    case \${kind} in roh|roh_genes) touch ${cohort_name}.${panel_name}.\${kind}.parquet ;; esac
  done
  """
}
