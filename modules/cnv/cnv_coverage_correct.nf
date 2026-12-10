#!/usr/bin/env nextflow

/*
 * CNV coverage: per-sample corrected coverage
 * The sample's coverage with regional GC, and SVengers' coverage wave when there is one,
 * divided out, under the tag cov_b<bin>q<mapq>c
 */

nextflow.enable.dsl=2

process CNV_COVERAGE_CORRECT {
  /*
  cnv_coverage correct: from the sample's bigWig and JSON, its GC fraction per bin over a
  cnv_cov_gc_window bp window, and its SVengers wave track when it has one, the corrected
  bigWig <ID>.cov_b<bin>q<mapq>c.bw and its JSON. See the script's docstring for the values.
  Its tag ends in c, so genetics-viz divides it only by a panel built from corrected controls.

  Parameters
  ----------
  barcode : val
    Sample ID
  bw, json : path
    <ID>.cov_b<bin>q<mapq>.bw and .json
  wave : path
    <ID>.<svengers_label>.wave.bedgraph.gz, or an empty list for GC only
  ref, ref_fai : path
    The reference the coverage was computed on
  gc_window : val
    cnv_cov_gc_window, bp
  script : path
    cnv_coverage, staged in so it is reachable inside the container

  Returns
  -------
  Tuple of barcode, the corrected bigWig and its JSON
  */

  tag "${barcode}"

  publishDir {
    def (s1, s2) = Sharding.getShards(barcode)
    "${params.data}/samples/${s1}/${s2}/${barcode}/coverage"
  },
    mode: 'copy',
    pattern: "out/*",
    saveAs: { name -> file(name).name }

  label 'cnv_coverage_correct'

  input:
  tuple val(barcode), path(bw), path(json), path(wave), path(ref), path(ref_fai), val(gc_window), path(script)

  output:
  tuple val(barcode), path("out/*.bw"), path("out/*.json"), emit: coverage

  script:
  def wave_arg = wave ? "--wave ../${wave}" : ""
  """
  set -euo pipefail
  mkdir out && cd out
  python3 ../${script} correct \\
      --bigwig ../${bw} \\
      --fasta ../${ref} \\
      --fai ../${ref_fai} \\
      --gc-window ${gc_window} \\
      ${wave_arg}
  """

  stub:
  """
  mkdir out
  tag=\$(basename ${bw} .bw); tag=\${tag#${barcode}.}c
  echo stub > out/${barcode}.\${tag}.bw
  printf '{"sample": "${barcode}", "tag": "%s", "wave_source": ${wave ? "\"${wave}\"" : "null"}}\\n' "\${tag}" > out/${barcode}.\${tag}.json
  """
}
