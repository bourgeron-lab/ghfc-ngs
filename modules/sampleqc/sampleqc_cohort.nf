#!/usr/bin/env nextflow

/*
 * Sample QC: cohort module
 * The family tables in one, with the relatedness between families
 */

nextflow.enable.dsl=2

process SAMPLEQC_COHORT {
  /*
  Gather the families' QC tables, and find the relatives the pedigree puts in other families

  somalier relate of every extract of the cohort, with the whole pedigree; it compares all
  pairs, about a minute for 4,500 samples, and its HTML is kept for browsing them. Its
  pairs.tsv holds every pair the pedigree relates and every pair of relatedness above 0.05,
  plus, past 200,000 pairs, a random sample of the others, which sampleqc_classify cohort
  drops as unrelated. sampleqc_classify cohort then writes the family tables in one, the
  pairs of different families related at the third degree or closer added, with the flags
  only the cohort can raise: CRYPTIC_RELATED, DUPLICATE_OR_MZ across families,
  SAMPLE_SWAP_CANDIDATE and RELATEDNESS_UNRELIABLE. relate runs with sampleqc_hom_cutoff as
  its homozygous cutoff, as the families' does; the unrelated pairs of its pairs.tsv are the
  IBS0 yardstick a second-degree or closer pair across families is checked against.

  A cohort of more than sampleqc_relate_block_size samples is related in blocks instead
  (SAMPLEQC_RELATE_BLOCK): their kept pairs, concatenated, stand for relate's pairs.tsv, and
  the HTML only says so, since no browser opens the pairs of such a cohort.

  The snapshot is the cohort's, all its families' rows: an added, removed or edited family
  changes it, and the plan then rebuilds these tables.

  Parameters
  ----------
  cohort : val
    Cohort name
  extracts : path
    Every .somalier file of the cohort; none when it is related in blocks
  block_pairs : path
    The pairs each block pair kept, when it is related in blocks; none otherwise
  tables : path
    Every family's samples, pairs and flags tables
  snapshot : val
    The cohort's inputs snapshot, as text
  sites : path
    somalier's sites VCF
  label : val
    sampleqc_label, identifying the QC in output file names
  classify : path
    sampleqc_classify, staged in so it is reachable inside the container

  Returns
  -------
  Tuple of cohort name, its samples, pairs and flags tables, the HTML and the snapshot
  */

  tag "${cohort}"

  publishDir "${params.data}/cohorts/${cohort}/qc",
    mode: 'copy',
    pattern: "${cohort}.${label}.{samples.tsv,pairs.tsv,flags.tsv,inputs.tsv,html}"

  label 'sampleqc_cohort'

  input:
  tuple val(cohort), path(extracts, stageAs: 'extracts/*'), path(block_pairs, stageAs: 'blocks/*'),
        path(tables, stageAs: 'families/*'), val(snapshot), path(sites), val(label), path(classify)

  output:
  tuple val(cohort), path("${prefix}.samples.tsv"), path("${prefix}.pairs.tsv"), path("${prefix}.flags.tsv"),
        path("${prefix}.html"), path("${prefix}.inputs.tsv"), emit: tables

  script:
  prefix = "${cohort}.${label}"
  def n_blocks = block_pairs instanceof List ? block_pairs.size() : (block_pairs ? 1 : 0)

  """
  set -euo pipefail

  ${InputsSnapshot.decodeCommand(snapshot, "${prefix}.inputs.tsv")}

  if [ ${n_blocks} -gt 0 ]; then
    # Related in blocks: their kept pairs under one header
    find blocks -name '*.pairs.tsv' | sort > blocks.list
    if [ "\$(wc -l < blocks.list)" -ne ${n_blocks} ]; then
      echo "ERROR: ${n_blocks} block pair tables expected, \$(wc -l < blocks.list | tr -d ' ') staged" >&2
      exit 1
    fi
    head -n 1 "\$(head -n 1 blocks.list)" > relate.pairs.tsv
    while read -r block; do tail -n +2 "\${block}"; done < blocks.list >> relate.pairs.tsv
    n_samples=\$(awk -F'\\t' '!/^#/ && \$6 == "yes"' ${prefix}.inputs.tsv | wc -l | tr -d ' ')
    printf '<html><body><p>%s: %s samples related by somalier in %s block pairs, too many for its interactive view. The pairs between families are in %s.pairs.tsv, those within a family in its own sample QC tables.</p></body></html>\\n' \\
      "${cohort}" "\${n_samples}" "${n_blocks}" "${prefix}" > ${prefix}.html
  else
    awk -F'\\t' -v OFS='\\t' '!/^#/ && \$6 == "yes" { print \$1, \$2, \$3, \$4, \$5, -9 }' ${prefix}.inputs.tsv > cohort.ped
    # A list rather than the paths themselves, which a large cohort would take past ARG_MAX
    find extracts -name '*.somalier' | sort > extracts.list
    echo "${cohort}: somalier relate of \$(wc -l < extracts.list | tr -d ' ') extracts started at \$(date)"
    SOMALIER_AB_HOM_CUTOFF=${params.sampleqc_hom_cutoff} somalier relate --sites ${sites} --ped cohort.ped -o relate extracts.list
    mv relate.html ${prefix}.html
  fi

  python3 ${classify} cohort \\
      --cohort ${cohort} \\
      --snapshot ${prefix}.inputs.tsv \\
      --somalier-pairs relate.pairs.tsv \\
      --family-dir families \\
      --label ${label} \\
      --out-prefix ${prefix}
  """

  stub:
  prefix = "${cohort}.${label}"
  """
  ${InputsSnapshot.decodeCommand(snapshot, "${prefix}.inputs.tsv")}
  printf 'family_id\\tsample\\tflags\\n' > ${prefix}.samples.tsv
  printf 'family_id_a\\tsample_a\\tfamily_id_b\\tsample_b\\tstatus\\n' > ${prefix}.pairs.tsv
  printf 'level\\tfamily_id\\tsample_a\\tsample_b\\tflag\\tseverity\\tevidence\\n' > ${prefix}.flags.tsv
  echo '<html></html>' > ${prefix}.html
  """
}
