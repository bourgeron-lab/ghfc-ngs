#!/usr/bin/env nextflow

/*
 * DeepVariant: chrX and chrY called again, spliced into the sample's files
 */

nextflow.enable.dsl=2

process DEEPVARIANT_SEX_SPLICE {
  /*
  The sample's gVCF and VCF as a whole call would give them now: the records it has for every
  other contig, and the new call of chrX and chrY

  sex_splice writes them in the task directory and checks them: the new call must be the old
  one made again (the same variant records, the same genotypes in the PARs, the same bases
  covered), no heterozygous genotype may be left outside the PARs on a haploid contig, and the
  files written must hold, contig by contig, exactly the records they were built from. Nothing
  is published: DEEPVARIANT_SEX_PROMOTE puts the files in place.

  Parameters
  ----------
  barcode : val
    Sample barcode
  new_files : path
    <barcode>.sexrecall.{vcf.gz,g.vcf.gz} and their indexes, from POSTPROCESS_VARIANTS_SEX
  old_files : path
    The sample's <barcode>.{vcf.gz,g.vcf.gz} and their indexes, as they are on disk
  decision : val
    The decision on chrX and chrY (lib/Karyotype.groovy); its haploid contigs are checked
  par_bed : path
    The PARs, as postprocess_variants was given them
  script : path
    sex_splice, staged in so it is reachable inside the container

  Returns
  -------
  Tuple of barcode, the spliced gVCF and VCF with their indexes, the old variant records of
  chrX and chrY with their index, and the report
  */

  tag "$barcode"

  label 'deepvariant_sex_splice'

  input:
  tuple val(barcode), path(new_files, stageAs: 'new/*'), path(old_files, stageAs: 'old/*'), val(decision)
  path par_bed
  path script

  output:
  tuple val(barcode),
        path("spliced/${barcode}.g.vcf.gz"), path("spliced/${barcode}.g.vcf.gz.tbi"),
        path("spliced/${barcode}.vcf.gz"), path("spliced/${barcode}.vcf.gz.tbi"),
        path("before/${barcode}.sexchr_before.vcf.gz"), path("before/${barcode}.sexchr_before.vcf.gz.tbi"),
        path("${barcode}.sexrecall.report.json"), emit: spliced

  script:
  """
  set -euo pipefail

  python3 ${script} \\
      --sample ${barcode} \\
      --old-gvcf old/${barcode}.g.vcf.gz \\
      --old-vcf old/${barcode}.vcf.gz \\
      --new-gvcf new/${barcode}.sexrecall.g.vcf.gz \\
      --new-vcf new/${barcode}.sexrecall.vcf.gz \\
      --contigs chrX,chrY \\
      --haploid "${Karyotype.contigsArg(decision)}" \\
      --par-bed ${par_bed} \\
      --out-dir spliced \\
      --before-dir before \\
      --report ${barcode}.sexrecall.report.json
  """

  stub:
  """
  mkdir -p spliced before
  touch spliced/${barcode}.g.vcf.gz spliced/${barcode}.g.vcf.gz.tbi spliced/${barcode}.vcf.gz spliced/${barcode}.vcf.gz.tbi
  touch before/${barcode}.sexchr_before.vcf.gz before/${barcode}.sexchr_before.vcf.gz.tbi
  echo '{}' > ${barcode}.sexrecall.report.json
  """
}
