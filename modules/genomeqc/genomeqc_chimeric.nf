#!/usr/bin/env nextflow

/*
 * Genome QC: per-sample chimeric pairs
 * How many of a sample's reads have their mate on another chromosome, from its chr20 stats
 */

nextflow.enable.dsl=2

process GENOMEQC_CHIMERIC {
  /*
  Read the chimeric pairs and supplementary alignments of a sample's chr20 samtools stats

  GENOMEQC_SAMPLE writes samtools stats of the reads on chr20 beside the sample's table; this
  reads it, never the CRAM: seconds. genomeqc_tables chimeric writes one row: the mapped reads,
  those whose mate maps to another chromosome and their share, and the supplementary alignments
  and their share. A chimeric library raises both, and slows down or breaks MEGAnE. A table of
  its own, so the samples measured before it existed get it from their stats on disk.

  Parameters
  ----------
  barcode : val
    Sample ID
  stats : path
    samtools stats of the sample's chr20 reads
  label : val
    genomeqc_label, identifying the QC in output file names
  tables_script : path
    genomeqc_tables, staged in so it is reachable inside the container

  Returns
  -------
  Tuple of barcode and its chimeric table
  */

  tag "${barcode}"

  publishDir {
    def (s1, s2) = Sharding.getShards(barcode)
    "${params.data}/samples/${s1}/${s2}/${barcode}/qc/genomeqc"
  },
    mode: 'copy',
    pattern: "${barcode}.${label}.chimeric.tsv"

  label 'genomeqc_chimeric'

  input:
  tuple val(barcode), path(stats, stageAs: 'chr20.stats.txt'), val(label), path(tables_script)

  output:
  tuple val(barcode), path("${barcode}.${label}.chimeric.tsv"), emit: chimeric

  script:
  def prefix = "${barcode}.${label}"
  """
  set -euo pipefail

  python3 ${tables_script} chimeric --barcode ${barcode} --stats ${stats} --out ${prefix}.chimeric.tsv
  """

  stub:
  def prefix = "${barcode}.${label}"
  """
  printf 'sample\\treads_mapped\\tdiff_chrom_reads\\tdiff_chrom_share\\tsupplementary\\tsupplementary_share\\n${barcode}\\t1000\\t16\\t0.016000\\t9\\t0.009000\\n' > ${prefix}.chimeric.tsv
  """
}
