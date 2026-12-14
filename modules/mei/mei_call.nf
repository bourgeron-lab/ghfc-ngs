#!/usr/bin/env nextflow

/*
 * MEI: per-sample mobile element insertion calling module
 * Calls and genotypes mobile element insertions, and absent reference elements, in the
 * sample's CRAM with MEGAnE
 */

nextflow.enable.dsl=2

process MEI_CALL {
  /*
  Call one sample's mobile element insertions with MEGAnE (fcliquet/MEGAnE, v1.2.0)

  MEGAnE's call_genotype_38 calls and genotypes the insertions of Alu, L1, SVA and the
  other mobile elements of Dfam, and the reference elements the sample lacks (absent MEs).
  This fork rescues the SVAs MEGAnE misses (INFO/RESCUE) and makes repeated runs give the
  same calls. Its BLAST database and RepeatMasker annotation are those of the 1000 Genomes
  GRCh38 reference, built into the image; their main chromosomes are those of any GRCh38.
  The k-mer set (params.mei_kmer) is the reference's own, built once with build_kmerset.

  Published, beside the two VCFs: the three intermediate files MEGAnE's joint calling
  reads (MEI_FAMILY), about 60 MB a sample, and the SVA rescue's decisions.

  The CRAM's contigs must be the reference's. A CRAM aligned to another naming (1 rather
  than chr1) fails at once with exit status 64, which is never retried. MEGAnE reads CRAM
  3.1 (htslib 1.14).

  When a process MEGAnE runs is killed for memory (its genome-wide blastn, on a chimeric
  library), MEGAnE catches it and exits 1: the task then exits 137, as when it is killed
  itself, so that it is retried with more memory and more time (nextflow.config).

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
  kmer_mk, kmer_mi : path
    The reference's MEGAnE k-mer set (.mk) and its index (.mi)
  label : val
    mei_label, identifying the calls in output file names

  Returns
  -------
  Tuple of barcode and its published files: insertion and absent-ME VCFs with their
  indexes, the joint-calling inputs and the SVA rescue table
  */

  tag "${barcode}"

  publishDir {
    def (s1, s2) = Sharding.getShards(barcode)
    "${params.data}/samples/${s1}/${s2}/${barcode}/mei/megane"
  },
    mode: 'copy',
    pattern: "${barcode}.${label}.*"

  label 'mei_call'

  input:
  tuple val(barcode), path(cram), path(crai), path(ref), path(ref_fai), path(kmer_mk), path(kmer_mi), val(label)

  output:
  tuple val(barcode), path("${prefix}.*"), emit: calls

  script:
  prefix = "${barcode}.${label}"

  """
  set -euo pipefail

  # Every CRAM contig must be one of the reference's
  samtools view -H ${cram} | awk -F'\\t' '\$1 == "@SQ" { for (i = 2; i <= NF; i++) if (\$i ~ /^SN:/) print substr(\$i, 4) }' \\
    | sort -u > cram_contigs.txt
  cut -f1 ${ref_fai} | sort -u > ref_contigs.txt
  absent=\$(comm -23 cram_contigs.txt ref_contigs.txt | head -5 | paste -sd, -)
  if [ ! -s cram_contigs.txt ] || [ -n "\${absent}" ]; then
    echo "ERROR: ${barcode}'s CRAM is not aligned to ${ref}: contigs \${absent:-none} are not in it" >&2
    exit 64
  fi

  # pybedtools and BLAST write their temporary files under TMPDIR; the host value is not mounted
  export TMPDIR=\$(pwd)

  # MEGAnE catches the kill of a child that ran out of memory (its genome-wide blastn, mostly) and
  # exits 1, which would not be retried: such a failure exits 137, as the kill of the task itself
  # does, so that it is retried with more memory and time
  megane_status=0
  call_genotype_38 \\
      -i ${cram} \\
      -fa ${ref} \\
      -mk ${kmer_mk} \\
      -outdir megane \\
      -sample_name ${barcode} \\
      -p ${task.ext.sized.threads} 2> megane.err || megane_status=\$?
  cat megane.err >&2
  if [ "\${megane_status}" -ne 0 ]; then
    if grep -qE 'Non-zero return code (137|-9) from|MemoryError|std::bad_alloc' megane.err megane/for_debug.log 2> /dev/null; then
      echo "ERROR: MEGAnE ran out of memory (exit \${megane_status}, a process it ran was killed): exiting 137 to be retried with more" >&2
      exit 137
    fi
    exit "\${megane_status}"
  fi

  for f in MEI_final_gaussian_genotyped.vcf absent_MEs_genotyped.vcf breakpoint_pairs_pooled_all.txt.gz \\
           overhang_to_MEI_list.txt.gz absent.txt.gz sva_rescue.txt; do
    if [ ! -e "megane/\${f}" ]; then
      echo "ERROR: MEGAnE did not write \${f}" >&2
      exit 1
    fi
  done
  sample=\$(awk -F'\\t' '/^#CHROM/ { print \$10; exit }' megane/MEI_final_gaussian_genotyped.vcf)
  if [ "\${sample}" != "${barcode}" ]; then
    echo "ERROR: MEGAnE's VCF names its sample '\${sample}', not ${barcode}" >&2
    exit 1
  fi

  # MEGAnE writes CN 1.5 where its genotyper is undecided, under a FORMAT CN declared Integer, which
  # bcftools refuses: the VCFs are sorted as text, then compressed and indexed with bgzip and tabix
  sort_vcf() {
    { awk '/^#/' "\$1"; awk '!/^#/' "\$1" | LC_ALL=C sort -t "\$(printf '\\t')" -k1,1V -k2,2n; } | bgzip -c > "\$2"
    tabix -p vcf "\$2"
  }
  sort_vcf megane/MEI_final_gaussian_genotyped.vcf ${prefix}.mei.vcf.gz
  sort_vcf megane/absent_MEs_genotyped.vcf ${prefix}.absent.vcf.gz
  mv megane/breakpoint_pairs_pooled_all.txt.gz ${prefix}.breakpoint_pairs_pooled_all.txt.gz
  mv megane/overhang_to_MEI_list.txt.gz ${prefix}.overhang_to_MEI_list.txt.gz
  mv megane/absent.txt.gz ${prefix}.absent.txt.gz
  mv megane/sva_rescue.txt ${prefix}.sva_rescue.tsv

  for cls in SINE/Alu LINE/L1 Retroposon/SVA; do
    gzip -dc ${prefix}.mei.vcf.gz | awk -F'\\t' -v c="SVTYPE=\${cls}" -v s="${barcode}" '
      !/^#/ && index(";" \$8 ";", ";" c ";") { n++; if (\$7 == "PASS") p++ }
      END { sub(/^SVTYPE=/, "", c); printf "%s: %d %s insertions, %d PASS\\n", s, n, c, p }'
  done
  """

  stub:
  prefix = "${barcode}.${label}"
  """
  printf '##fileformat=VCFv4.1\\n##contig=<ID=chr1,length=248956422>\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\t${barcode}\\n' > mei.vcf
  printf 'chr1\\t1000\\t1\\tA\\t<INS:ME>\\t.\\tPASS\\tSVTYPE=SINE/Alu;MEPRED=PASS;HOMLEN=5;MEI_rpos=1000;MEI=AluYa5,281/281,+/+;CN_conf=H\\tCN\\t1\\n' >> mei.vcf
  gzip -c mei.vcf > ${prefix}.mei.vcf.gz
  touch ${prefix}.mei.vcf.gz.tbi
  printf '##fileformat=VCFv4.1\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\t${barcode}\\n' | gzip > ${prefix}.absent.vcf.gz
  touch ${prefix}.absent.vcf.gz.tbi
  for f in breakpoint_pairs_pooled_all.txt overhang_to_MEI_list.txt absent.txt; do echo | gzip > ${prefix}.\${f}.gz; done
  printf '#id\\trule\\n' > ${prefix}.sva_rescue.tsv
  """
}
