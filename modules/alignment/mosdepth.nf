process MOSDEPTH {
    // The 1 kb median depth of a CRAM, as a bedgraph next to it: <barcode>.by<bin><suffix>.bedgraph.gz.
    // The alignment step makes the MAPQ 40 track (suffix ''), the one every consumer reads; the
    // svengers step makes the every-MAPQ track (mapq 0, suffix '.q0') with the same command, and
    // a missing MAPQ 40 track of a CRAM the alignment step does not handle in that run. mosdepth's
    // default flag filter (-F 1796: unmapped, secondary, QC-fail, duplicates) for both; -x fast
    // mode, -m median.

    label 'fast'
    tag "$barcode"

    publishDir {
        def (s1, s2) = Sharding.getShards(barcode)
        "${data_dir}/samples/${s1}/${s2}/${barcode}/sequences"
    }, mode: 'copy', pattern: "*.bedgraph.gz"

    input:
    tuple val(barcode), path(cram), path(crai), val(mapq), val(suffix)
    val ref
    val bin
    val data_dir

    output:
    tuple val(barcode), path("${barcode}.by${bin}${suffix}.bedgraph.gz"), emit: bedgraph

    script:
    def prefix = "${barcode}.by${bin}${suffix}"
    """
    echo "Starting mosdepth -Q ${mapq} for sample ${barcode} at \$(date)"

    mosdepth -t ${task.ext.sized.threads} -b ${bin} -n -f ${ref} -x -Q ${mapq} -m ${prefix} ${cram}

    echo "Mosdepth completed for sample ${barcode} at \$(date)"

    sleep 5

    echo "Renaming output file for sample ${barcode} at \$(date)"

    # Rename the output file to match expected naming
    mv ${prefix}.regions.bed.gz ${prefix}.bedgraph.gz

    echo "Renaming completed for sample ${barcode} at \$(date)"
    """

    stub:
    """
    touch ${barcode}.by${bin}${suffix}.bedgraph.gz
    """
}
