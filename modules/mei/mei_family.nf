#!/usr/bin/env nextflow

/*
 * MEI: per-family joint calling module
 * Joint-calls the members' MEGAnE insertions and absent reference elements into family VCFs
 * Tabulates each child's insertions against its parents' genotypes and calls
 */

nextflow.enable.dsl=2

process MEI_FAMILY {
  /*
  Joint-call a family's MEGAnE calls, and write its transmission table

  MEGAnE's joint calling (joint_calling_hs) merges the members' insertions into one site
  list and genotypes every member at every site from the evidence each member's run kept
  (MEI_CALL's joint-calling inputs), without reading the CRAMs again; the same for the
  absent reference elements. A member called absent at another's insertion is 0/0, not
  just missing, which is what tells an inherited insertion from a de novo one. Joint
  calling drops MEGAnE's INFO/RESCUE and CN_UNDECIDED; the members' own VCFs keep them.
  A family of one member is joint-called as well, which gives it the same files.

  The transmission table is written by mei_family_transmission from the joint VCF and the
  members' own VCFs: for every PASS Alu, L1 or SVA insertion of a child with a genotyped
  parent, each parent's joint genotype and nearest own call of any class within 100 bp,
  and whether the insertion is inherited, absent in both parents (a de novo candidate),
  uncertain, or cannot tell because a parent is not genotyped. Insertions in centromeres
  and the acrocentric short arms (resources/GRCh38.mei_mask.bed) are flagged.

  The snapshot, built by the plan from the pedigree (lib/InputsSnapshot.groovy), is written as
  <prefix>.inputs.tsv, so that the plan can tell an edit of a member's parents.

  Parameters
  ----------
  fid : val
    Family ID
  files : path
    The members' MEI_CALL outputs: VCFs and joint-calling inputs
  pedigree : path
    Cohort pedigree file; only the family's rows are read
  snapshot : val
    The family's inputs snapshot, as text
  ref : path
    The reference the members were called against
  ref_fai : path
    Its index
  mask : path
    BED of the regions whose insertions are flagged in the transmission table
  label : val
    mei_label, identifying the calls in file names
  transmission : path
    The transmission table script, staged in so it is reachable inside the container

  Returns
  -------
  Tuple of family ID, joint insertion VCF and its index, joint absent-ME VCF and its
  index; and the transmission table with the snapshot
  */

  tag "${fid}"

  publishDir {
    def (s1, s2) = Sharding.getShards(fid)
    "${params.data}/families/${s1}/${s2}/${fid}/mei/megane"
  },
    mode: 'copy',
    pattern: "${fid}.${label}{.mei.vcf.gz,.mei.vcf.gz.tbi,.absent.vcf.gz,.absent.vcf.gz.tbi,.transmission.tsv,.inputs.tsv}"

  label 'mei_family'

  input:
  // Staged into a subdirectory, so a family named after its only member cannot have its
  // input and its output under the same name
  tuple val(fid), path(files, stageAs: 'inputs/*'), path(pedigree), val(snapshot), path(ref), path(ref_fai), path(mask), val(label), path(transmission)

  output:
  tuple val(fid), path("${prefix}.mei.vcf.gz"), path("${prefix}.mei.vcf.gz.tbi"),
        path("${prefix}.absent.vcf.gz"), path("${prefix}.absent.vcf.gz.tbi"), emit: vcfs
  tuple val(fid), path("${prefix}.transmission.tsv"), path("${prefix}.inputs.tsv"), emit: transmission

  script:
  prefix = "${fid}.${label}"

  """
  set -euo pipefail

  # pybedtools writes under TMPDIR; the host value is not mounted
  export TMPDIR=\$(pwd)

  # MEGAnE's joint calling reads each member's run directory under MEGAnE's own file names
  find inputs -maxdepth 1 -name '*.${label}.mei.vcf.gz' | sort > member_vcfs.txt
  if [ ! -s member_vcfs.txt ]; then
    echo "ERROR: no MEGAnE VCFs were staged for family ${fid}" >&2
    exit 1
  fi
  : > mei_dirs.txt
  : > absent_dirs.txt
  while read -r vcf; do
    member=\$(basename "\${vcf}" .${label}.mei.vcf.gz)
    for f in absent.vcf.gz breakpoint_pairs_pooled_all.txt.gz overhang_to_MEI_list.txt.gz absent.txt.gz; do
      if [ ! -s "inputs/\${member}.${label}.\${f}" ]; then
        echo "ERROR: \${member} has no ${label} \${f}" >&2
        exit 1
      fi
    done
    d="runs/\${member}"
    mkdir -p "\${d}"
    gzip -dc "\${vcf}" > "\${d}/MEI_final_gaussian_genotyped.vcf"
    gzip -dc "inputs/\${member}.${label}.absent.vcf.gz" > "\${d}/absent_MEs_genotyped.vcf"
    for f in breakpoint_pairs_pooled_all.txt.gz overhang_to_MEI_list.txt.gz absent.txt.gz; do
      ln -s "\$(pwd)/inputs/\${member}.${label}.\${f}" "\${d}/\${f}"
    done
    echo "\$(pwd)/\${d}" >> mei_dirs.txt
    echo "\$(pwd)/\${d}" >> absent_dirs.txt
  done < member_vcfs.txt

  joint_calling_hs -merge_mei -f mei_dirs.txt -fa ${ref} -cohort_name fam -outdir joint_mei -p ${task.ext.sized.threads}
  joint_calling_hs -merge_absent_me -f absent_dirs.txt -fa ${ref} -cohort_name fam -outdir joint_absent -p ${task.ext.sized.threads}

  # Sorted as text, as in MEI_CALL: bcftools refuses MEGAnE's VCFs (CN 1.5 under an Integer CN).
  # Joint calling drops a member it cannot read, with a warning only, so the samples are counted.
  n_members=\$(wc -l < member_vcfs.txt | tr -d ' ')
  for kind in mei absent; do
    if [ "\${kind}" = mei ]; then joint=joint_mei/fam_MEI_jointcall.vcf.gz; else joint=joint_absent/fam_MEA_jointcall.vcf.gz; fi
    if [ ! -s "\${joint}" ]; then
      echo "ERROR: MEGAnE's joint calling did not write \${joint}" >&2
      exit 1
    fi
    gzip -dc "\${joint}" > joint.vcf
    { awk '/^#/' joint.vcf; awk '!/^#/' joint.vcf | LC_ALL=C sort -t "\$(printf '\\t')" -k1,1V -k2,2n; } | bgzip -c > ${prefix}.\${kind}.vcf.gz
    tabix -p vcf ${prefix}.\${kind}.vcf.gz
    n_samples=\$(awk -F'\\t' '/^#CHROM/ { print NF - 9; exit }' joint.vcf)
    if [ "\${n_samples}" -ne "\${n_members}" ]; then
      echo "ERROR: the joint \${kind} VCF has \${n_samples} samples, not the family's \${n_members}" >&2
      exit 1
    fi
    echo "Family ${fid}: \${n_samples} members -> \$(awk '!/^#/' joint.vcf | wc -l | tr -d ' ') joint \${kind} records"
    rm joint.vcf
  done

  python3 ${transmission} \\
      --family ${fid} \\
      --pedigree ${pedigree} \\
      --input-dir inputs \\
      --joint ${prefix}.mei.vcf.gz \\
      --mask ${mask} \\
      --label ${label} \\
      --out ${prefix}.transmission.tsv

  ${InputsSnapshot.decodeCommand(snapshot, "${prefix}.inputs.tsv")}
  """

  stub:
  prefix = "${fid}.${label}"
  """
  for kind in mei absent; do
    echo | gzip > ${prefix}.\${kind}.vcf.gz
    touch ${prefix}.\${kind}.vcf.gz.tbi
  done
  printf 'family_id\\tchild\\tfather\\tmother\\tmei_class\\tchrom\\tpos\\tmasked\\ttransmission\\n${fid}\\t${fid}_s1\\t${fid}_s2\\t${fid}_s3\\tALU\\tchr1\\t1000\\t0\\tinherited_father\\n' > ${prefix}.transmission.tsv
  ${InputsSnapshot.decodeCommand(snapshot, "${prefix}.inputs.tsv")}
  """
}
