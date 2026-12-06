process CALL_VARIANTS {

    label 'slow'
    tag "$barcode"
    
    input:
    tuple val(barcode), path(example_files)
    // The same task's barcode, in the same order: MAKE_EXAMPLES emits both together
    tuple val(_info_barcode), path(example_info)
    val shards    // the number of make_examples shards the examples are in

    output:
    tuple val(barcode), path("call_variants_output-00000-of-00001.tfrecord.gz"), emit: called_variants
    
    script:
    num_threads = shards as int
    """
    /opt/deepvariant/bin/call_variants \\
        --outfile call_variants_output.tfrecord.gz \\
        --examples make_examples.tfrecord@${num_threads}.gz \\
        --checkpoint /opt/models/wgs
    """
    
    stub:
    """
    touch call_variants_output-00000-of-00001.tfrecord.gz
    """
}
