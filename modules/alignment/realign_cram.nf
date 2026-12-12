/*
 * Realigns a CRAM made against another reference: its read pairs, re-extracted with samtools,
 * go through the aligner (params.aligner), samblaster and samtools sort into the final CRAM.
 *
 * `collate -f` groups the mates of each pair while it streams the position-sorted CRAM (a pair
 * whose mates are far apart waits in a temporary file), keeping primary alignments only, and
 * `fastq` interleaves them. Reads whose mate is missing are dropped, as bazam did: samblaster's
 * --ignoreUnmated would otherwise see half pairs. Duplicates are marked across the whole sample.
 *
 * The aligner is given the library's insert size (-I), measured first on properly paired reads of
 * the old CRAM. Left to itself it estimates it batch by batch, which works on a shuffled FASTQ but
 * not on pairs arriving in genome order: collate -f holds back every pair whose mates were far
 * apart in the old alignment (on an ALT or decoy contig of hs38DH, say) and sends them last, in
 * batches with almost no normal pair. Aligned without an insert model, those lost their proper
 * pairing and MAPQ, and with them coverage at MAPQ >= 40 in pericentromeric regions.
 */
process REALIGN_CRAM {

    label 'slow'
    tag "$barcode"

    publishDir {
        def (s1, s2) = Sharding.getShards(barcode)
        "${data_dir}/samples/${s1}/${s2}/${barcode}/sequences"
    }, mode: 'copy'

    input:
    tuple val(barcode), path(input_cram), path(input_crai), val(oldref)
    path insert_size_script
    val ref
    val aligner
    val aligner_exe
    val minibwa_index
    val samblaster_path
    val samtools_path
    val data_dir
    val ref_name

    output:
    tuple val(barcode), path("${barcode}.${ref_name}.cram"), path("${barcode}.${ref_name}.cram.crai"), emit: cram

    script:
    def read_group = "@RG\\tID:${barcode}\\tSM:${barcode}\\tPL:ILLUMINA"
    // One aligner thread per core: Slurm pins the task to its cores, and on a 5% sample threads =
    // cores beat cores - 4 by 9-15% (extraction, samblaster and sort need ~2 cores on average and
    // fit in) while more threads than cores gained nothing. The sort holds sort_threads x 4G,
    // which with bwa-mem2's ~30 GB sets the memory in nextflow.config (2026-11-30 benchmark).
    def align_threads = task.ext.sized.threads
    def sort_threads = Math.min(12, task.ext.sized.threads)
    def align = Aligner.command(name: aligner, exe: aligner_exe, ref: ref, index: minibwa_index,
        threads: align_threads, read_group: read_group, reads: '-', options: '${insert_opt}')
    def cram = "${barcode}.${ref_name}.cram"

    """
    set -euo pipefail
    echo "Realigning ${barcode} with ${aligner} at \$(date)"

    # The insert size, from 5 Mb a quarter of the way along the first contig (chr1 or 1: clear of
    # its centromere)
    read -r chrom len < <(${samtools_path} view -H ${input_cram} \\
        | awk -F '\t' '\$1 == "@SQ" { for (i = 2; i <= NF; i++) { if (\$i ~ /^SN:/) n = substr(\$i, 4); if (\$i ~ /^LN:/) l = substr(\$i, 4) } print n, l; exit }')
    start=\$(( len / 4 ))
    insert=\$(${samtools_path} view --reference ${oldref} -f 0x42 -F 0xF0C -q 30 ${input_cram} "\${chrom}:\${start}-\$(( start + 5000000 ))" \\
        | cut -f 9 | ./${insert_size_script}) || insert=""
    if [ -n "\$insert" ]; then
        insert_opt="-I \$insert"
        echo "Insert size (mean,std,max,min): \$insert"
    else
        insert_opt=""
        echo "WARNING: too few proper pairs in \${chrom}:\${start} to measure the insert size; the aligner estimates it per batch" >&2
    fi

    ${samtools_path} collate -@ 4 -Ouf --reference ${oldref} ${input_cram} collate.tmp \\
        | ${samtools_path} fastq -@ 2 -n -0 /dev/null -s /dev/null - \\
        | ${align} \\
        | ${samblaster_path} --addMateTags --ignoreUnmated \\
        | ${samtools_path} sort -@ ${sort_threads} -m 4G -T sort.tmp --reference ${ref} \\
            -O cram --write-index -o ${cram}##idx##${cram}.crai -

    # A pipe that lost its reads still ends in a valid, empty CRAM
    reads=\$(${samtools_path} idxstats ${cram} | awk '{ n += \$3 + \$4 } END { print n + 0 }')
    if [ "\$reads" -eq 0 ]; then echo "ERROR: ${cram} holds no reads" >&2; exit 1; fi

    echo "${cram} written and indexed at \$(date)"
    """

    stub:
    """
    touch ${barcode}.${ref_name}.cram
    touch ${barcode}.${ref_name}.cram.crai
    """
}
