#!/usr/bin/env nextflow

/*
 * Mitochondrial DNA: per-sample module
 * Variants and heteroplasmy, haplogroup, contamination and copy number, from the sample's CRAM
 */

nextflow.enable.dsl=2

process MITO_SAMPLE {
  /*
  Call one sample's mtDNA variants with their heteroplasmy level (scripts/mito_sample.sh)

  gnomAD's recipe (Laricchia 2022): the CRAM's chrM reads, with those of two NUMT sinks, are
  realigned to chrM and to chrM shifted by 8 kb, called by Mutect2 in mitochondria mode, the
  control region from the shifted alignment, then filtered by FilterMutectCalls. HaploGrep 3
  gives the haplogroup, haplocheck the mixture of two mtDNA haplotypes; mtCN is 2 x chrM depth /
  nuclear depth. mito_tables sample sets each allele's tier against the sample's NUMT floor and
  the sample's status (OK, CONTAMINATED, CELL_LINE, LOW_DEPTH, LOW_MTCN, HIGH_MTCN).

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
    mito_label, identifying the analysis in output file names
  tables_script : path
    mito_tables, staged in so it is reachable inside the container
  sample_script : path
    mito_sample.sh

  Returns
  -------
  Tuple of barcode, its metrics, calls and counts tables, and its VCF with index
  */

  tag "${barcode}"

  publishDir {
    def (s1, s2) = Sharding.getShards(barcode)
    "${params.data}/samples/${s1}/${s2}/${barcode}/mito"
  },
    mode: 'copy',
    pattern: "${barcode}.${label}.{tsv,calls.tsv,counts.tsv.gz,vcf.gz,vcf.gz.tbi}"

  label 'mito_sample'

  input:
  tuple val(barcode), path(cram), path(crai), path(ref), path(ref_fai), val(label), path(tables_script),
        path(sample_script)

  output:
  tuple val(barcode), path("${prefix}.tsv"), path("${prefix}.calls.tsv"), path("${prefix}.counts.tsv.gz"),
        path("${prefix}.vcf.gz"), path("${prefix}.vcf.gz.tbi"), emit: tables

  script:
  prefix = "${barcode}.${label}"
  // Java gets the task's memory less 512 MB for the JVM itself and the other tools
  def java_mb = Math.max(1024, (task.memory ? task.memory.toMega() : 4096) - 512)
  """
  bash ${sample_script} ${barcode} ${cram} ${ref} ${label} ${task.ext.sized.threads} ${java_mb} ${tables_script}
  """

  stub:
  prefix = "${barcode}.${label}"
  """
  printf 'sample\\tmtcn\\tstatus\\n${barcode}\\t150\\tOK\\n' > ${prefix}.tsv
  printf 'pos\\tref\\talt\\ttier\\n' > ${prefix}.calls.tsv
  printf 'pos\\tref\\tdepth\\n' | gzip -c > ${prefix}.counts.tsv.gz
  echo stub | gzip -c > ${prefix}.vcf.gz
  touch ${prefix}.vcf.gz.tbi
  """
}
