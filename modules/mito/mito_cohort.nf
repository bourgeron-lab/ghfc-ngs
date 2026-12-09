#!/usr/bin/env nextflow

/*
 * Mitochondrial DNA: cohort module
 * Every sample's metrics and status, the cohort's chrM sites and the artefacts it shows
 */

nextflow.enable.dsl=2

process MITO_COHORT {
  /*
  Gather the cohort's sample, calls and lineage tables

  mito_tables cohort writes samples.tsv (metrics, status with HYPERMUTATED, family, founder,
  lineage checks), sites.tsv (per allele: homoplasmic and heteroplasmic counts and their
  denominators, among all samples and founders, the highest heteroplasmy, flags) and
  artefacts.tsv (alleles at low level in many samples, numt_like when their level follows
  1 / (1 + mtCN)).

  Parameters
  ----------
  cohort : val
    Cohort name
  samples : path
    The metrics tables
  calls : path
    The calls tables
  lineage : path
    The family lineage tables
  pedigree : path
    The cohort's pedigree, for families and founders
  snapshot : val
    The cohort's inputs snapshot, as text
  label : val
    mito_label
  annotation : path
    The annotation bundle's snv.tsv.gz and indel.tsv.gz, or nothing (mito_annotation empty)
  tables_script : path
    mito_tables

  Returns
  -------
  Tuple of cohort name, its samples, sites and artefacts tables, and the snapshot
  */

  tag "${cohort}"

  publishDir "${params.data}/cohorts/${cohort}/mito",
    mode: 'copy',
    pattern: "${cohort}.${label}.{samples,sites,artefacts,inputs}.tsv"

  label 'mito_cohort'

  input:
  tuple val(cohort), path(samples, stageAs: 'samples/*'), path(calls, stageAs: 'calls/*'),
        path(lineage, stageAs: 'lineage/*'), path(pedigree, stageAs: 'pedigree/*'), val(snapshot), val(label),
        path(annotation, stageAs: 'annotation/*'), path(tables_script)

  output:
  tuple val(cohort), path("${prefix}.samples.tsv"), path("${prefix}.sites.tsv"), path("${prefix}.artefacts.tsv"),
        path("${prefix}.inputs.tsv"), emit: tables

  script:
  prefix = "${cohort}.${label}"
  def annotate = annotation ? "--annotation annotation" : ""
  """
  set -euo pipefail

  ${InputsSnapshot.decodeCommand(snapshot, "${prefix}.inputs.tsv")}

  mkdir -p samples calls lineage
  # Directories rather than the paths themselves, which a large cohort would take past ARG_MAX
  python3 ${tables_script} cohort --pedigree ${pedigree} --samples samples --calls calls --lineage lineage \\
      --label ${label} --out-prefix ${prefix} ${annotate}
  """

  stub:
  prefix = "${cohort}.${label}"
  """
  ${InputsSnapshot.decodeCommand(snapshot, "${prefix}.inputs.tsv")}
  printf 'sample\\tfamily_id\\tstatus\\n' > ${prefix}.samples.tsv
  printf 'pos\\tref\\talt\\n' > ${prefix}.sites.tsv
  printf 'pos\\tref\\talt\\treason\\n' > ${prefix}.artefacts.tsv
  """
}
