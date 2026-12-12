process NPZ_CONVERT {

    label 'slow'
    tag "${barcode}"
    
    publishDir {
        def (s1, s2) = Sharding.getShards(barcode)
        "${params.data}/samples/${s1}/${s2}/${barcode}/svs/wisecondorx"
    }, mode: 'copy'
    
    input:
    tuple val(barcode), path(cram), path(crai)
    
    output:
    tuple val(barcode), path("${barcode}.${params.wisecondorx_binsize}.npz")

    script:
    """
    wisecondorx convert ${cram} ${barcode}.${params.wisecondorx_binsize}.npz --binsize ${params.wisecondorx_binsize} --cpus ${task.ext.sized.threads}
    """

    stub:
    """
    touch ${barcode}.${params.wisecondorx_binsize}.npz
    """
}
