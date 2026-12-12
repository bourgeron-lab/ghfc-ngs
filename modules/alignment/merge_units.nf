/*
 * A sample's CRAM from its units: the unsorted BAMs of ALIGN_UNIT are concatenated, so that
 * samblaster marks duplicates across lanes (a library's duplicates are spread over all of its
 * lanes), then sorted and written as CRAM with its index. The header is the first unit's with
 * every unit's @RG line.
 */
process MERGE_UNITS {

    tag "$barcode"

    publishDir {
        def (s1, s2) = Sharding.getShards(barcode)
        "${data_dir}/samples/${s1}/${s2}/${barcode}/sequences"
    }, mode: 'copy'

    input:
    tuple val(barcode), path(bams)
    val ref
    val samblaster_path
    val samtools_path
    val data_dir
    val ref_name

    output:
    tuple val(barcode), path("${barcode}.${ref_name}.cram"), path("${barcode}.${ref_name}.cram.crai"), emit: cram

    script:
    def units = (bams instanceof List ? bams : [bams]).collect { it.toString() }.sort()
    def cram = "${barcode}.${ref_name}.cram"

    """
    set -euo pipefail

    # The first unit's header, with the @RG lines of all of them after its own @SQ/@RG lines
    { ${samtools_path} view -H --no-PG ${units[0]} | grep -v '^@PG'
      for b in ${units.drop(1).join(' ')}; do ${samtools_path} view -H --no-PG \$b | grep '^@RG' || true; done
      ${samtools_path} view -H --no-PG ${units[0]} | grep '^@PG' || true
    } > header.sam

    ${samtools_path} cat --no-PG -h header.sam ${units.join(' ')} \\
        | ${samtools_path} view --no-PG -h - \\
        | ${samblaster_path} --addMateTags \\
        | ${samtools_path} sort -@ ${task.ext.sized.threads} -m 2G -T sort.tmp --reference ${ref} \\
            -O cram --write-index -o ${cram}##idx##${cram}.crai -

    # A pipe that lost its reads still ends in a valid, empty CRAM
    reads=\$(${samtools_path} idxstats ${cram} | awk '{ n += \$3 + \$4 } END { print n + 0 }')
    if [ "\$reads" -eq 0 ]; then echo "ERROR: ${cram} holds no reads" >&2; exit 1; fi
    """

    stub:
    """
    touch ${barcode}.${ref_name}.cram
    touch ${barcode}.${ref_name}.cram.crai
    """
}
