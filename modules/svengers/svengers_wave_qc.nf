#!/usr/bin/env nextflow

/*
 * SVengers: per-sample wave QC
 * A called sample's coverage-wave QC row and, with a panel that carries a wave basis, its
 * fitted 100 kb wave
 */

nextflow.enable.dsl=2

process SVENGERS_WAVE_QC {
  /*
  svengers wave-qc on a sample's evidence store: one row of wave scores before and after the
  wave correction, the 100 kb noise before and after, the wave's amplitude, its fit on regional
  GC and replication timing and a cause label; and, when svengers_pon carries a wave basis
  (svengers pon wave), the fitted wave as a 100 kb bedGraph, log2 of the factor. The corrected
  coverage of the cnv_coverage step divides it out. A store called with that basis keeps the
  coefficients its call fitted; any other is fitted here on svengers_pon's basis.

  The replication-timing table is the config's reference.replication_timing; without one the
  timing columns are NA and no wave is put down to timing.

  Parameters
  ----------
  barcode : val
    Sample ID
  store : path
    <ID>.<label>.evidence.zarr
  ref, ref_fai : path
    The alignment reference and its index (GC of the depth bins)
  config : path
    The site TOML
  pon : path
    svengers_pon, a zarr directory
  resources : val
    The reference track cache directory, read-only
  call_label : val
    svengers_label

  Returns
  -------
  Tuple of barcode and the track (absent without a basis); the QC row
  */

  tag "${barcode}"

  publishDir {
    def (s1, s2) = Sharding.getShards(barcode)
    "${params.data}/samples/${s1}/${s2}/${barcode}/svs/svengers"
  },
    mode: 'copy',
    pattern: "${barcode}.${call_label}.wave*"

  label 'svengers_wave_qc'

  input:
  tuple val(barcode), path(store), path(ref), path(ref_fai), path(config), path(pon), val(resources), val(call_label)

  output:
  tuple val(barcode), path("${prefix}.wave.bedgraph.gz"), optional: true, emit: track
  tuple val(barcode), path("${prefix}.wave_qc.tsv"), emit: qc

  script:
  prefix = "${barcode}.${call_label}"
  """
  set -euo pipefail
  svengers wave-qc ${store} \\
      --out ${prefix}.wave_qc.tsv \\
      --tracks-dir tracks \\
      --config ${config} \\
      --fasta ${ref} \\
      --resources ${resources} \\
      --pon ${pon}
  if [ -s tracks/${barcode}.wave.bedgraph.gz ]; then
      mv tracks/${barcode}.wave.bedgraph.gz ${prefix}.wave.bedgraph.gz
  fi
  """

  stub:
  prefix = "${barcode}.${call_label}"
  """
  printf '# sample=${barcode} wave basis k=10\\nchr1\\t0\\t100000\\t0.00000\\n' | gzip > ${prefix}.wave.bedgraph.gz
  printf 'sample\\tcause\\n${barcode}\\tnone\\n' > ${prefix}.wave_qc.tsv
  """
}
