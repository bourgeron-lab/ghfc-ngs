process CALL_VARIANTS {

    label 'slow'
    tag "$barcode"
    
    input:
    tuple val(barcode), path(example_files)
    // The same task's barcode, in the same order: MAKE_EXAMPLES emits both together
    tuple val(_info_barcode), path(example_info)

    output:
    tuple val(barcode), path("call_variants_output-00000-of-00001.tfrecord.gz"), emit: called_variants
    
    script:
    // The number of shards MAKE_EXAMPLES wrote, from their names (make_examples.tfrecord-00000-of-00095.gz)
    num_threads = DeepVariantShards.count(example_files)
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
