#!/usr/bin/env nextflow

/*
 * CNV coverage: cohort module
 * How well each sample of the cohort matches a control panel
 */

nextflow.enable.dsl=2

process CNV_COVERAGE_FIT {
  /*
  Fit every sample of the cohort against a control panel's autosomal median

  One row per (family_id, sample) of the pedigree that has a coverage file: its pedigree
  and coverage sex, its chrX and chrY ratios, and fit_mad, the MAD of
  log2(sample / panel median) over the autosomal bins where the panel median is at least 1.
  genetics-viz flags the samples that match the panel poorly from it. The file depends on
  every sample, so it is rebuilt whenever one is (re)computed.

  The snapshot, built by the plan from the pedigree (lib/InputsSnapshot.groovy), is written
  beside the table as .fit.inputs.tsv, so that the plan can tell an edit of a sample's family
  or sex.

  Parameters
  ----------
  cohort_name : val
    Name of the cohort
  files : path
    Every sample's bigWig and JSON
  pedigree : path
    The cohort pedigree
  snapshot : val
    The fit's inputs snapshot, as text
  panel_dir : path
    A panel version directory, as cnv_panel writes it
  tag : val
    cov_b<bin>q<mapq>, which the panel's must equal
  panel_version : val
    The panel's panel_version, part of the output file name
  script : path
    cnv_coverage, staged in so it is reachable inside the container

  Returns
  -------
  Tuple of cohort name, the fit table and the snapshot
  */

  tag "${cohort_name}"

  publishDir "${params.data}/cohorts/${cohort_name}/coverage",
    mode: 'copy',
    pattern: "${cohort_name}.${tag}.panel_v${panel_version}.fit{,.inputs}.tsv"

  label 'cnv_coverage_fit'

  input:
  // In their own directory, so that a sample named after the cohort cannot collide with an output
  tuple val(cohort_name), path(files, stageAs: 'inputs/*'), path(pedigree), val(snapshot), path(panel_dir), val(tag), val(panel_version), path(script)

  output:
  tuple val(cohort_name), path("${prefix}.tsv"), path("${prefix}.inputs.tsv"), emit: fit

  script:
  prefix = "${cohort_name}.${tag}.panel_v${panel_version}.fit"
  """
  set -euo pipefail

  python3 ${script} fit \\
      --pedigree ${pedigree} \\
      --input-dir inputs \\
      --tag ${tag} \\
      --panel-dir ${panel_dir} \\
      --threads ${task.ext.sized.threads} \\
      --out ${prefix}.tsv

  ${InputsSnapshot.decodeCommand(snapshot, "${prefix}.inputs.tsv")}
  """

  stub:
  prefix = "${cohort_name}.${tag}.panel_v${panel_version}.fit"
  """
  printf 'family_id\\tsample\\tpedigree_sex\\tcoverage_sex\\tfit_mad\\tchrX_ratio\\tchrY_ratio\\n' > ${prefix}.tsv
  ${InputsSnapshot.decodeCommand(snapshot, "${prefix}.inputs.tsv")}
  """
}
