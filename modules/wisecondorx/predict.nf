process PREDICT {
    /*
    wisecondorx predict on a sample's NPZ, against the reference wisecondorx_reference names.
    When the svengers step's wave QC puts the sample's coverage wave down to a cause in
    wisecondorx_wave_causes, and the step fitted the wave, wcx_wave first divides the wave out
    of the counts and predict reads that NPZ instead; the sample's own NPZ is left as it is.
    <ID>.wisecondorx.json records the reference, bin size, predict arguments and the wave
    divided out (or null), which the planner compares to know whether the calls are current.

    Parameters
    ----------
    barcode : val
      Sample ID
    npz : path
      <ID>.<binsize>.npz
    reference : path
      The reference NPZ
    wave : path
      <ID>.<svengers_label>.wave.bedgraph.gz, or an empty list
    qc : path
      <ID>.<svengers_label>.wave_qc.tsv, or an empty list
    script : path
      wcx_wave, staged in so it is reachable inside the container

    Returns
    -------
    Tuple of barcode, the aberrations, statistics, segments and bins files, and the JSON
    */

    label 'slow'
    tag "${barcode}"

    publishDir {
        def (s1, s2) = Sharding.getShards(barcode)
        "${params.data}/samples/${s1}/${s2}/${barcode}/svs/wisecondorx"
    }, mode: 'copy'

    input:
    tuple val(barcode), path(npz), path(reference), path(wave), path(qc), path(script)

    output:
    tuple val(barcode),
          path("${barcode}_aberrations.bed"),
          path("${barcode}_statistics.txt"),
          path("${barcode}_segments.bed"),
          path("${barcode}_bins.bed"),
          path("${barcode}.wisecondorx.json")

    script:
    def wave_arg = wave ? "--wave ${wave}" : ""
    def qc_arg = qc ? "--qc ${qc}" : ""
    def args = params.wisecondorx_predict_args ?: ''
    // --seed: CBS (DNAcopy) tests splits with random permutations, so without a
    // seed borderline segments move between two runs of the same .npz. It comes
    // before the cohort's arguments, which can override it.
    """
    set -euo pipefail
    python3 ${script} --npz ${npz} ${qc_arg} ${wave_arg} \\
        --causes '${params.wisecondorx_wave_causes ?: ''}' \\
        --reference ${reference} --binsize ${params.wisecondorx_binsize} \\
        --predict-args '${args}' \\
        --out ${barcode}.wave.npz --json ${barcode}.wisecondorx.json
    input=${npz}
    if [ -s ${barcode}.wave.npz ]; then input=${barcode}.wave.npz; fi
    wisecondorx predict \${input} ${reference} ${barcode} --bed --seed 1 ${args}
    rm -f ${barcode}.wave.npz
    """

    stub:
    // The stub wave QC's cause is none: nothing divided out
    def record = groovy.json.JsonOutput.toJson([
        reference: reference.name, binsize: params.wisecondorx_binsize as int,
        predict_args: params.wisecondorx_predict_args ?: '', wave: null])
    """
    touch ${barcode}_aberrations.bed ${barcode}_statistics.txt ${barcode}_segments.bed ${barcode}_bins.bed
    echo '${record}' > ${barcode}.wisecondorx.json
    """
}
