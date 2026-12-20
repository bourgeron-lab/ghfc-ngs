#!/usr/bin/env nextflow

/*
 * Sample QC: one block pair of a cohort too large for one somalier relate
 */

nextflow.enable.dsl=2

process SAMPLEQC_RELATE_BLOCK {
  /*
  somalier relate of two blocks of the cohort's extracts, kept to the pairs the cohort needs

  somalier relate holds four n x n tables of 16-bit counts: about 160 GB for 142,000 samples,
  where two blocks of 10,000 need 3 GB, and its time grows with n squared. A cohort of more
  than sampleqc_relate_block_size samples is split into blocks, and each pair of blocks is
  related here, with the cohort's homozygous cutoff. sampleqc_classify relate-block reads the
  pairs.tsv as somalier writes it, through a FIFO, so the millions of pairs above somalier's
  0.05 relatedness never reach the disk, and keeps the pairs with one sample in each block
  (and those within a block, from the one task told to keep them) at the third degree or
  closer, with a random sample of unrelated pairs for the cohort's IBS0 yardstick. The HTML
  goes to /dev/null: no browser opens one of this size. SOMALIER_SEED and --seed make a rerun
  draw the same pairs.

  Parameters
  ----------
  cohort : val
    Cohort name
  block_id : val
    The two blocks' indices, e.g. 03_07
  extracts_a, extracts_b : path
    The .somalier files of each block, named <barcode>.<label>.somalier
  within_a, within_b : val
    Whether to keep the pairs within the first block, and within the second
  unrelated : val
    Unrelated pairs to sample
  seed : val
    Seed of somalier's and the sample's draws
  sites : path
    somalier's sites VCF
  label : val
    sampleqc_label, identifying the QC in output file names
  classify : path
    sampleqc_classify, staged in so it is reachable inside the container

  Returns
  -------
  Tuple of cohort name, block ID and the kept pairs, in somalier's pairs.tsv format
  */

  tag "${cohort} ${block_id}"

  label 'sampleqc_relate_block'

  input:
  tuple val(cohort), val(block_id), path(extracts_a, stageAs: 'a/*'), path(extracts_b, stageAs: 'b/*'),
        val(within_a), val(within_b), val(unrelated), val(seed), path(sites), val(label), path(classify)

  output:
  tuple val(cohort), val(block_id), path("${prefix}.pairs.tsv"), emit: pairs

  script:
  prefix = "${cohort}.${label}.relate_${block_id}"
  """
  set -euo pipefail

  # Each block's samples, from the extracts' names: SOMALIER_EXTRACT names both the file and
  # the sample in it after the barcode
  for block in a b; do
    find "\${block}" -name '*.somalier' | sort > "\${block}.list"
    awk -v suffix=".${label}.somalier" '{ n = split(\$0, p, "/"); print substr(p[n], 1, length(p[n]) - length(suffix)) }' \\
      "\${block}.list" > "block_\${block}.txt"
  done
  cat a.list b.list > extracts.list
  echo "${cohort} ${block_id}: somalier relate of \$(wc -l < a.list | tr -d ' ') + \$(wc -l < b.list | tr -d ' ') extracts started at \$(date)"

  mkfifo relate.pairs.tsv
  ln -s /dev/null relate.html
  python3 ${classify} relate-block --pairs relate.pairs.tsv --block-a block_a.txt --block-b block_b.txt \\
      ${within_a ? '--within-a' : ''} ${within_b ? '--within-b' : ''} --unrelated ${unrelated} --seed ${seed} \\
      --out ${prefix}.pairs.tsv &
  reader=\$!
  status=0
  SOMALIER_SEED=${seed} SOMALIER_AB_HOM_CUTOFF=${params.sampleqc_hom_cutoff} \\
    somalier relate --sites ${sites} -o relate extracts.list || status=\$?
  if [ "\${status}" -ne 0 ]; then
    # A relate that failed before opening the FIFO leaves the reader waiting on it
    kill "\${reader}" 2> /dev/null || true
    wait "\${reader}" || true
    exit "\${status}"
  fi
  wait "\${reader}"
  """

  stub:
  prefix = "${cohort}.${label}.relate_${block_id}"
  """
  printf '#sample_a\\tsample_b\\trelatedness\\tibs0\\tibs2\\tconcordance\\thets_a\\thets_b\\thets_ab\\tshared_hets\\thom_alts_a\\thom_alts_b\\tshared_hom_alts\\tn\\tx_ibs0\\tx_ibs2\\texpected_relatedness\\n' > ${prefix}.pairs.tsv
  """
}
