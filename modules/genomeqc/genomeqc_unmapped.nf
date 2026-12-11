#!/usr/bin/env nextflow

/*
 * Genome QC: per-sample unmapped reads
 * How much of a sample's CRAM is reads placed nowhere on the reference, from its index
 */

nextflow.enable.dsl=2

process GENOMEQC_UNMAPPED {
  /*
  Measure the share of a CRAM's bytes in its unplaced reads, from the CRAM index alone

  The .crai lists every slice with its reference, -1 for the reads placed nowhere (both mates
  unmapped), and its size in bytes. genomeqc_tables unmapped sums them: one row with the slices,
  the bytes and the unplaced share of the bytes, which non-human DNA raises (the oral bacteria
  of a saliva sample). The CRAM itself is not read: milliseconds, where samtools idxstats read
  17 GB per 30x genome. A table of its own, so the samples measured before it existed get it
  without the rest of their metrics.

  Parameters
  ----------
  barcode : val
    Sample ID
  crai : path
    CRAM index file
  label : val
    genomeqc_label, identifying the QC in output file names
  tables_script : path
    genomeqc_tables, staged in so it is reachable inside the container

  Returns
  -------
  Tuple of barcode and its unmapped table
  */

  tag "${barcode}"

  publishDir {
    def (s1, s2) = Sharding.getShards(barcode)
    "${params.data}/samples/${s1}/${s2}/${barcode}/qc/genomeqc"
  },
    mode: 'copy',
    pattern: "${barcode}.${label}.unmapped.tsv"

  label 'genomeqc_unmapped'

  input:
  tuple val(barcode), path(crai), val(label), path(tables_script)

  output:
  tuple val(barcode), path("${barcode}.${label}.unmapped.tsv"), emit: unmapped

  script:
  def prefix = "${barcode}.${label}"
  """
  set -euo pipefail

  python3 ${tables_script} unmapped --barcode ${barcode} --crai ${crai} --out ${prefix}.unmapped.tsv
  """

  stub:
  def prefix = "${barcode}.${label}"
  """
  printf 'sample\\tslices\\tunplaced_slices\\tbytes\\tunplaced_bytes\\tunplaced_byte_share\\n${barcode}\\t100\\t1\\t1000\\t2\\t0.002000\\n' > ${prefix}.unmapped.tsv
  """
}
