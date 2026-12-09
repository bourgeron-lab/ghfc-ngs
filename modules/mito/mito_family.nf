#!/usr/bin/env nextflow

/*
 * Mitochondrial DNA: per-family module
 * The maternal lineage check and the transmission table
 */

nextflow.enable.dsl=2

process MITO_FAMILY {
  /*
  Compare a family's members: maternal lineage and transmission of every variant

  mito_tables family checks that each child shares its mother's homoplasmies, and children of one
  mother theirs (lineage.tsv), and writes, for every variant any member carries at 1% or more
  (tiers HOM, HET and LOW), one row per member with its level, read from its counts when it has no
  call, and for a child the mother's level, the shift and a class: inherited, de_novo, uncertain,
  lost, no_mother (transmission.tsv).

  The snapshot, built by the plan from the pedigree and the members with mito tables
  (lib/InputsSnapshot.groovy), is written as <prefix>.inputs.tsv; its rows are the pedigree rows
  the script reads.

  Parameters
  ----------
  fid : val
    Family ID
  samples : path
    The members' metrics tables
  calls : path
    The members' calls tables
  counts : path
    The members' counts tables
  snapshot : val
    The family's inputs snapshot, as text
  label : val
    mito_label
  annotation : path
    The annotation bundle's snv.tsv.gz and indel.tsv.gz, or nothing (mito_annotation empty)
  tables_script : path
    mito_tables

  Returns
  -------
  Tuple of family ID, its lineage and transmission tables, and the snapshot
  */

  tag "${fid}"

  publishDir {
    def (s1, s2) = Sharding.getShards(fid)
    "${params.data}/families/${s1}/${s2}/${fid}/mito"
  },
    mode: 'copy',
    pattern: "${fid}.${label}.{lineage,transmission,inputs}.tsv"

  label 'mito_family'

  input:
  // Staged into subdirectories, so a family named after one of its members cannot have an
  // input and an output under the same name
  tuple val(fid), path(samples, stageAs: 'samples/*'), path(calls, stageAs: 'calls/*'),
        path(counts, stageAs: 'counts/*'), val(snapshot), val(label), path(annotation, stageAs: 'annotation/*'),
        path(tables_script)

  output:
  tuple val(fid), path("${prefix}.lineage.tsv"), path("${prefix}.transmission.tsv"), path("${prefix}.inputs.tsv"),
        emit: tables

  script:
  prefix = "${fid}.${label}"
  def annotate = annotation ? "--annotation annotation" : ""
  """
  set -euo pipefail

  ${InputsSnapshot.decodeCommand(snapshot, "${prefix}.inputs.tsv")}

  python3 ${tables_script} family --family ${fid} --pedigree ${prefix}.inputs.tsv \\
      --samples samples --calls calls --counts counts --label ${label} --out-prefix ${prefix} ${annotate}
  """

  stub:
  prefix = "${fid}.${label}"
  """
  ${InputsSnapshot.decodeCommand(snapshot, "${prefix}.inputs.tsv")}
  printf 'family_id\\tsample\\tmaternal_check\\n' > ${prefix}.lineage.tsv
  printf 'family_id\\tpos\\tref\\talt\\tsample\\ttransmission\\n' > ${prefix}.transmission.tsv
  """
}
