#!/usr/bin/env nextflow

/*
 * MEI: cohort module
 * The cohort frequency of every insertion locus, and every PASS insertion ranked
 */

nextflow.enable.dsl=2

process MEI_COHORT {
  /*
  Score every sample's PASS insertions against the cohort and gnomAD-SV

  The gnomAD-SV mobile element sites are read with bcftools, then mei_cohort_score
  chains every sample's PASS sites into cohort loci with their carrier frequency, gives
  every PASS insertion its consequence on the gencode transcripts and its child's
  transmission and any known pathogenic insertion at its locus, and ranks them by its composite score;
  it also counts each sample's private calls and flags a sample with far too many (a noisy
  library), on its rows and in the samples table; see the script's docstring. All three
  depend on the whole cohort, so the table is rebuilt whenever a sample is (re)called, and
  when a family is joint-called again, which can change its transmission.

  Parameters
  ----------
  cohort_name : val
    Name of the cohort
  vcfs : path
    Every sample's MEGAnE insertion VCF
  gnomad_sv : path
    gnomAD-SV sites VCF
  transmissions : path
    The families' transmission tables, none in a cohort without families
  snapshot : val
    The cohort files' inputs snapshot (lib/InputsSnapshot.groovy), naming the samples left out
    for their chimeric share; written as <prefix>.inputs.tsv, so that the plan can tell when
    that set changes
  gtf : path
    The gencode GTF
  mask : path
    BED of the regions where calls are unreliable
  known : path
    BED of ClinVar's pathogenic mobile element insertions
  longread : path
    The long-read MEI catalogs' insertions and their frequencies
  tails : path
    Where each consensus of MEGAnE's library starts its poly-A tail
  label : val
    mei_label, identifying the calls in input and output file names
  cohort_score : path
    The scoring script, staged in so it is reachable inside the container

  Returns
  -------
  Tuple of cohort name, the loci BED, the candidates table, the samples table and the inputs snapshot
  */

  tag "${cohort_name}"

  publishDir "${params.data}/cohorts/${cohort_name}/mei/megane",
    mode: 'copy',
    pattern: "${cohort_name}.${label}{.internal_af.bed,.candidates.tsv.gz,.samples.tsv,.inputs.tsv}"

  label 'mei_cohort'

  input:
  // In their own directory, so that a sample named after the cohort cannot collide with an output
  tuple val(cohort_name), path(vcfs, stageAs: 'input_vcfs/*'), path(transmissions, stageAs: 'transmission/*'), val(snapshot), path(gnomad_sv), path(gtf), path(mask), path(known), path(longread), path(tails), val(label), path(cohort_score)

  output:
  tuple val(cohort_name), path("${prefix}.internal_af.bed"), path("${prefix}.candidates.tsv.gz"), path("${prefix}.samples.tsv"), path("${prefix}.inputs.tsv"), emit: tables

  script:
  prefix = "${cohort_name}.${label}"

  """
  set -euo pipefail

  # Only the mobile element insertions; the scoring script reads them as written here
  bcftools view -i 'ALT ~ "INS:ME"' ${gnomad_sv} \\
    | bcftools query -f '%CHROM\\t%POS\\t%ALT\\t%INFO/AF\\t%INFO/GRPMAX_AF\\n' > gnomad_mei.tsv
  if [ ! -s gnomad_mei.tsv ]; then
    echo "ERROR: ${gnomad_sv} has no <INS:ME:*> site" >&2
    exit 1
  fi

  mkdir -p transmission
  python3 ${cohort_score} \\
      --input-dir input_vcfs \\
      --cohort ${cohort_name} \\
      --label ${label} \\
      --gtf ${gtf} \\
      --mask ${mask} \\
      --known ${known} \\
      --longread ${longread} \\
      --tails ${tails} \\
      --transmission-dir transmission \\
      --gnomad gnomad_mei.tsv
  ${InputsSnapshot.decodeCommand(snapshot, "${prefix}.inputs.tsv")}
  """

  stub:
  prefix = "${cohort_name}.${label}"
  """
  printf 'chr1\\t999\\t1000\\tALU\\t1\\t1\\t1\\n' > ${prefix}.internal_af.bed
  printf 'sample\\tchrom\\tpos\\n' | gzip > ${prefix}.candidates.tsv.gz
  printf 'sample\\tpass_calls\\tprivate_calls\\tprivate_excess\\n' > ${prefix}.samples.tsv
  ${InputsSnapshot.decodeCommand(snapshot, "${prefix}.inputs.tsv")}
  """
}
