#!/usr/bin/env nextflow

/*
 * DeepVariant: put a sample's spliced gVCF and VCF in the place of the ones it had
 */

nextflow.enable.dsl=2

process DEEPVARIANT_SEX_PROMOTE {
  /*
  Replace the sample's gVCF and VCF by the spliced ones, and write its ploidy record

  The one task of the pipeline that writes the data tree itself, and not through publishDir.
  publishDir deletes an existing file and then copies the new one, so that for the length of the
  copy the sample has no gVCF, or part of one - and these files took a hundred CPU hours to
  make, and another cohort's run may be reading them. Here every file is first copied beside
  the one it replaces, under a name of its own, checked against the spliced one, and only then
  renamed over it: a rename within a directory is atomic, so a reader has the old file or the
  new one, never a part.

  The order is what makes an interruption harmless. An index is removed before its file is
  replaced: a file without its index fails loudly, a new file with the old index reads wrong
  records in silence. The record is written last, so until the end the sample still reads as
  called diploid and the run that finds it does the same work again, to the same files.
  The old variant records of chrX and chrY are kept once: a second pass must not put the
  haploid ones in their place.

  Parameters
  ----------
  barcode : val
    Sample barcode
  gvcf, gvcf_tbi, vcf, vcf_tbi : path
    The spliced files, from DEEPVARIANT_SEX_SPLICE
  before, before_tbi : path
    The old variant records of chrX and chrY
  report : path
    The splice report
  decision : val
    The decision on chrX and chrY (lib/Karyotype.groovy), written as the record
  dest : val
    The sample's deepvariant directory

  Returns
  -------
  Tuple of barcode and the directory, once the files are in place
  */

  tag "$barcode"

  label 'deepvariant_sex_promote'

  input:
  tuple val(barcode), path(gvcf), path(gvcf_tbi), path(vcf), path(vcf_tbi), path(before), path(before_tbi),
        path(report), val(decision), val(dest)

  output:
  tuple val(barcode), val(dest), emit: promoted

  script:
  """
  set -euo pipefail

  dest='${dest}'
  if [[ ! -s "\${dest}/${barcode}.g.vcf.gz" ]]; then
      echo "ERROR: ${barcode} has no gVCF in \${dest} to replace" >&2
      exit 1
  fi
  # Names no other task uses, this sample's other attempts included
  tmp=".sexrecall.\$(hostname).\$\$.tmp"
  trap 'rm -f "\${dest}"/.*"\${tmp}"' EXIT

  ${InputsSnapshot.decodeCommand(Karyotype.record(barcode, decision, 'sex_recall'), "${barcode}.ploidy.json")}

  # 1. Beside the files they replace, and the same as the spliced ones
  for f in ${gvcf} ${gvcf_tbi} ${vcf} ${vcf_tbi} ${before} ${before_tbi} ${report} ${barcode}.ploidy.json; do
      name=\$(basename "\${f}")
      cp "\${f}" "\${dest}/.\${name}\${tmp}"
      if [[ "\$(md5sum < "\${f}")" != "\$(md5sum < "\${dest}/.\${name}\${tmp}")" ]]; then
          echo "ERROR: the copy of \${name} in \${dest} is not the spliced file" >&2
          exit 1
      fi
  done
  bgzip -t "\${dest}/.${barcode}.g.vcf.gz\${tmp}"
  bgzip -t "\${dest}/.${barcode}.vcf.gz\${tmp}"

  # 2. What the old call said on chrX and chrY, kept once
  if [[ ! -e "\${dest}/${barcode}.sexchr_before.vcf.gz" ]]; then
      mv "\${dest}/.${barcode}.sexchr_before.vcf.gz.tbi\${tmp}" "\${dest}/${barcode}.sexchr_before.vcf.gz.tbi"
      mv "\${dest}/.${barcode}.sexchr_before.vcf.gz\${tmp}" "\${dest}/${barcode}.sexchr_before.vcf.gz"
  fi

  # 3. The files: index away, file, index
  for kind in g.vcf.gz vcf.gz; do
      rm -f "\${dest}/${barcode}.\${kind}.tbi"
      mv -f "\${dest}/.${barcode}.\${kind}\${tmp}" "\${dest}/${barcode}.\${kind}"
      mv -f "\${dest}/.${barcode}.\${kind}.tbi\${tmp}" "\${dest}/${barcode}.\${kind}.tbi"
  done
  mv -f "\${dest}/.${barcode}.sexrecall.report.json\${tmp}" "\${dest}/${barcode}.sexrecall.report.json"

  # 4. The record, last
  mv -f "\${dest}/.${barcode}.ploidy.json\${tmp}" "\${dest}/${barcode}.ploidy.json"
  """

  stub:
  // Only the record: a stub's gVCF and VCF are empty files, and stay the ones the fixture has
  """
  dest='${dest}'
  ${InputsSnapshot.decodeCommand(Karyotype.record(barcode, decision, 'sex_recall', true), "${barcode}.ploidy.json")}
  cp ${barcode}.ploidy.json "\${dest}/.${barcode}.ploidy.json.stub.tmp"
  mv -f "\${dest}/.${barcode}.ploidy.json.stub.tmp" "\${dest}/${barcode}.ploidy.json"
  """
}
