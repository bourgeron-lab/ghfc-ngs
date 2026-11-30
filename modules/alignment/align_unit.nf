/*
 * Aligns one unit (a lane's FASTQ pair) with the aligner (params.aligner). The BAM is left as the
 * aligner wrote it, mates side by side, unsorted and without duplicates marked: MERGE_UNITS
 * concatenates a sample's units and marks duplicates across all of them before sorting.
 */
process ALIGN_UNIT {

    label 'slow'
    tag "$barcode:$unit"

    input:
    tuple val(barcode), val(unit), path(fastq1), path(fastq2), val(project), val(flowcell), val(dual), val(lane)
    val ref
    val aligner
    val aligner_exe
    val minibwa_index
    val samtools_path

    output:
    tuple val(barcode), val(unit), path("${unit}.bam"), emit: bam

    script:
    def read_group = "@RG\\tID:A${project}.DA.${barcode}.${flowcell}.${dual}.${lane}\\tDS:A${project}\\tSM:${barcode}\\tPL:ILLUMINA"
    def align = Aligner.command(name: aligner, exe: aligner_exe, ref: ref, index: minibwa_index,
        threads: Math.max(1, task.cpus - 4), read_group: read_group, reads: "${fastq1} ${fastq2}")

    """
    set -euo pipefail

    ${align} \\
        | ${samtools_path} view -@ 4 -1 -o ${unit}.bam -
    """

    stub:
    """
    touch ${unit}.bam
    """
}
