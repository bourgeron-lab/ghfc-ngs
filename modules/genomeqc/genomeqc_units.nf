#!/usr/bin/env nextflow

/*
 * Genome QC: per-sample sequencing units
 * Which instruments, runs, flowcells and lanes a sample's reads come from, from its CRAM
 */

nextflow.enable.dsl=2

process GENOMEQC_UNITS {
  /*
  Read the names of a CRAM's reads in chr20:30-31 Mb and count them by sequencing unit

  The read names keep the instrument, run, flowcell and lane in every CRAM of the pipeline: the
  realigned ones carry only the barcode in @RG, but BWA, samtools collate/fastq and samblaster
  keep the names. Primary, non-duplicate reads, the names and sequences only decoded
  (required_fields: QNAME, FLAG, SEQ): about 200,000 reads at 30x, seconds. genomeqc_tables units
  writes one row per unit, with its reads and its longest read; the cohort pass gives each sample
  its platform from them. A contig the CRAM's header lacks gives one row of name_format none.

  Parameters
  ----------
  barcode : val
    Sample ID
  cram : path
    Sample CRAM file
  crai : path
    CRAM index file
  ref : path
    The reference the CRAM was aligned to
  ref_fai : path
    Its index, staged beside it
  label : val
    genomeqc_label, identifying the QC in output file names
  tables_script : path
    genomeqc_tables, staged in so it is reachable inside the container

  Returns
  -------
  Tuple of barcode and its units table
  */

  tag "${barcode}"

  publishDir {
    def (s1, s2) = Sharding.getShards(barcode)
    "${params.data}/samples/${s1}/${s2}/${barcode}/qc/genomeqc"
  },
    mode: 'copy',
    pattern: "${barcode}.${label}.units.tsv"

  label 'genomeqc_units'

  input:
  tuple val(barcode), path(cram), path(crai), path(ref), path(ref_fai), val(label), path(tables_script)

  output:
  tuple val(barcode), path("${barcode}.${label}.units.tsv"), emit: units

  script:
  def prefix = "${barcode}.${label}"
  """
  set -euo pipefail

  if samtools view -H --reference ${ref} ${cram} | awk -F'\\t' '\$1 == "@SQ" && \$2 == "SN:chr20" { found = 1 } END { exit !found }'; then
    samtools view -F 0xF04 --reference ${ref} --input-fmt-option required_fields=0x203 ${cram} chr20:30000000-31000000 \\
      > window.sam
  else
    : > window.sam
  fi

  python3 ${tables_script} units --barcode ${barcode} --sam window.sam --out ${prefix}.units.tsv
  """

  stub:
  def prefix = "${barcode}.${label}"
  """
  printf 'sample\\tname_format\\tinstrument\\trun\\tflowcell\\tlane\\treads\\tshare\\tread_length\\n${barcode}\\tillumina\\tLH00001\\t1\\tSTUBFCLT4\\t1\\t1000\\t1.0000\\t151\\n' > ${prefix}.units.tsv
  """
}
