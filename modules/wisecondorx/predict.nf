process PREDICT {

    label 'slow'
    tag "${barcode}"
    
    publishDir {
        def (s1, s2) = Sharding.getShards(barcode)
        "${params.data}/samples/${s1}/${s2}/${barcode}/svs/wisecondorx"
    }, mode: 'copy'
    
    input:
    tuple val(barcode), path(npz), path(reference)
    
    output:
    tuple val(barcode),
          path("${barcode}_aberrations.bed"),
          path("${barcode}_statistics.txt"),
          path("${barcode}_segments.bed"),
          path("${barcode}_bins.bed")

    script:
    // --seed: CBS (DNAcopy) tests splits with random permutations, so without a
    // seed borderline segments move between two runs of the same .npz. It comes
    // before the cohort's arguments, which can override it.
    """
    wisecondorx predict ${npz} ${reference} ${barcode} --bed --seed 1 ${params.wisecondorx_predict_args}
    """

    stub:
    """
    touch ${barcode}_aberrations.bed ${barcode}_statistics.txt ${barcode}_segments.bed ${barcode}_bins.bed
    """
}
