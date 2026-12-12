#!/usr/bin/env nextflow

/*
 * SVengers: per-sample module
 * A sample's evidence store and raw CNV/SV calls, on SVengers' fast path
 */

nextflow.enable.dsl=2

process SVENGERS_CALL {
  /*
  svengers call on the fast path: the CRAM is scanned for junction evidence only (split
  reads, discordant pairs, CIGAR events, reference-allele reads); depth comes from the two
  1 kb mosdepth bedgraphs, the MAPQ 40 one for calling and the every-MAPQ one for the store's
  depth_allmq; B-allele fraction from the VAF bedgraph that vcf2bedgraph made from the
  DeepVariant VCF. The panel of normals normalises the depth (the config's pon_mode).

  --fasta overrides the config's [reference] fasta, so the CRAM is read with the reference it
  was aligned to; the config gives the other reference tracks (exclusion BED, segmental
  duplications, LCR, population coverage). The reference track cache (GC and N fraction per
  bin) is read from svengers_resources, built there once beforehand.

  SVengers names its outputs <ID>.svengers.vcf.gz and <ID>.evidence.zarr; they are renamed
  with the label, which is the only record of how a sample was called. The store's root
  attribute `complete` is what the planner reads to tell a finished store from a partial one.

  Parameters
  ----------
  barcode : val
    Sample ID, as in the CRAM's read group
  cram, crai : path
    The sample's CRAM and index
  depth, depth_tbi : path
    <ID>.by1000.bedgraph.gz: mosdepth -Q 40 -m, 1 kb (alignment)
  allmq, allmq_tbi : path
    <ID>.by1000.q0.bedgraph.gz: mosdepth -Q 0 -m, 1 kb (this step)
  vaf, vaf_tbi : path
    <ID>.vaf.bedgraph.gz (deepvariant_sample)
  ref, ref_fai : path
    The alignment reference and its index
  config : path
    The site TOML
  pon : path
    The panel of normals, a zarr directory
  resources : val
    The reference track cache directory, read-only
  call_label : val
    svengers_label

  Returns
  -------
  Tuple of barcode, the VCF, its index and the store
  */

  tag "${barcode}"

  publishDir {
    def (s1, s2) = Sharding.getShards(barcode)
    "${params.data}/samples/${s1}/${s2}/${barcode}/svs/svengers"
  },
    mode: 'copy',
    pattern: "${barcode}.${call_label}.*"

  label 'slow'

  input:
  tuple val(barcode), path(cram), path(crai), path(depth), path(depth_tbi), path(allmq), path(allmq_tbi),
        path(vaf), path(vaf_tbi), path(ref), path(ref_fai), path(config), path(pon), val(resources), val(call_label)

  output:
  tuple val(barcode), path("${prefix}.svengers.vcf.gz"), path("${prefix}.svengers.vcf.gz.tbi"),
        path("${prefix}.evidence.zarr"), emit: calls
  path("${prefix}.call.log"), emit: log

  script:
  prefix = "${barcode}.${call_label}"
  """
  set -o pipefail
  echo "${barcode}: svengers \$(svengers --version) call started at \$(date)"

  # svengers exits 137 when one of its workers is killed (in practice the memory limit), which
  # the retry rule in nextflow.config treats like any other kill
  svengers call \\
      --sample ${barcode} \\
      --out-dir . \\
      --config ${config} \\
      --resources ${resources} \\
      --fasta ${ref} \\
      --threads ${task.ext.sized.threads} \\
      --cram ${cram} \\
      --depth-bedgraph ${depth} \\
      --depth-allmq-bedgraph ${allmq} \\
      --vaf-bedgraph ${vaf} \\
      --pon ${pon} \\
      2>&1 | tee ${prefix}.call.log

  mv ${barcode}.svengers.vcf.gz ${prefix}.svengers.vcf.gz
  mv ${barcode}.svengers.vcf.gz.tbi ${prefix}.svengers.vcf.gz.tbi
  mv ${barcode}.evidence.zarr ${prefix}.evidence.zarr
  echo "${barcode}: svengers call done at \$(date), store \$(du -sk ${prefix}.evidence.zarr | cut -f1) kB"
  """

  stub:
  prefix = "${barcode}.${call_label}"
  """
  echo stub > ${prefix}.svengers.vcf.gz
  echo stub > ${prefix}.svengers.vcf.gz.tbi
  mkdir ${prefix}.evidence.zarr
  printf '{"zarr_format": 3, "node_type": "group", "attributes": {"sample": "${barcode}", "complete": true}}\\n' \\
      > ${prefix}.evidence.zarr/zarr.json
  echo stub > ${prefix}.call.log
  """
}
