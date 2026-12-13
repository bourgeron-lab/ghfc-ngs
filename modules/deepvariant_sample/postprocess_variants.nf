process POSTPROCESS_VARIANTS {
    /*
    The sample's VCF and gVCF from call_variants' output, and the record of how chrX and chrY
    were called.

    With haploid contigs (decision.haploid_contigs, lib/Karyotype.groovy), postprocess_variants
    genotypes them haploid outside the PARs of par_bed: a heterozygous call there becomes the
    more likely of 0/0 and 1/1. Only this stage takes the flags. On make_examples they would
    only change the gVCF's reference blocks, every one of which then reaches GQ 50 and merges
    with its neighbours into 1 kb blocks that keep the lowest depth: measured on three fathers,
    their chrX bases at GQ 20 and depth 10 fell from 84-89% to 27-45%, for the same variant calls.

    <barcode>.ploidy.json holds the decision, and is the only record of it: no file name and no
    header says how chrX and chrY were called.

    As POSTPROCESS_VARIANTS_SEX (workflows/deepvariant_sex_recall.nf) it writes chrX and chrY
    called again for a sample that has its gVCF: regions limits the output to them, and suffix
    names the files <barcode>.sexrecall.*, which no publishDir pattern below matches. They must
    not be published: under the sample's own names they would replace its whole-genome files
    with two contigs.
    */

    tag "$barcode"
    
    publishDir {
        def (s1, s2) = Sharding.getShards(barcode)
        "${params.data}/samples/${s1}/${s2}/${barcode}/deepvariant"
    }, pattern: "${barcode}.vcf.gz*", mode: 'copy'
    publishDir {
        def (s1, s2) = Sharding.getShards(barcode)
        "${params.data}/samples/${s1}/${s2}/${barcode}/deepvariant"
    }, pattern: "${barcode}.g.vcf.gz*", mode: 'copy'
    publishDir {
        def (s1, s2) = Sharding.getShards(barcode)
        "${params.data}/samples/${s1}/${s2}/${barcode}/deepvariant"
    }, pattern: "${barcode}.ploidy.json", mode: 'copy'

    input:
    tuple val(barcode), path(called_variants), path(gvcf_records), path(call_variant_outputs), val(decision)
    val ref
    path par_bed
    val regions   // '' for the whole genome, or the contigs called, as --regions takes them
    val suffix    // '' for the sample's own files, '.sexrecall' for a call of chrX and chrY alone

    output:
    tuple val(barcode), path("${prefix}.vcf.gz"), path("${prefix}.vcf.gz.tbi"), emit: vcf
    tuple val(barcode), path("${prefix}.g.vcf.gz"), path("${prefix}.g.vcf.gz.tbi"), emit: gvcf
    tuple val(barcode), path("${prefix}.ploidy.json"), emit: record

    script:
    // The number of shards MAKE_EXAMPLES wrote, from their names; --cpus is this task's threads
    shards = DeepVariantShards.count(gvcf_records)
    prefix = "${barcode}${suffix}"
    def haploid = Karyotype.contigsArg(decision)
    def haploid_args = haploid ? "--haploid_contigs \"${haploid}\" --par_regions_bed ${par_bed}" : ''
    def regions_arg = regions ? "--regions \"${regions}\"" : ''
    """
    ulimit -v unlimited

    echo "Listing files in current directory:"
    ls -al
    echo "============================="
    
    /opt/deepvariant/bin/postprocess_variants \\
        --ref ${ref} \\
        --infile call_variants_output@1.tfrecord.gz \\
        --outfile ${prefix}.vcf.gz \\
        --cpus "${task.ext.sized.threads}" \\
        --small_model_cvo_records make_examples_call_variant_outputs.tfrecord@${shards}.gz \\
        --gvcf_outfile ${prefix}.g.vcf.gz \\
        --nonvariant_site_tfrecord_path gvcf.tfrecord@${shards}.gz ${haploid_args} ${regions_arg}
    
    # Index the output files only if index doesn't exist
    if [[ ! -f ${prefix}.vcf.gz.tbi ]]; then
        tabix -p vcf ${prefix}.vcf.gz
    fi
    
    if [[ ! -f ${prefix}.g.vcf.gz.tbi ]]; then
        tabix -p vcf ${prefix}.g.vcf.gz
    fi

    ${InputsSnapshot.decodeCommand(Karyotype.record(barcode, decision, 'call'), "${prefix}.ploidy.json")}
    """
    
    stub:
    prefix = "${barcode}${suffix}"
    """
    touch ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    touch ${prefix}.g.vcf.gz
    touch ${prefix}.g.vcf.gz.tbi
    ${InputsSnapshot.decodeCommand(Karyotype.record(barcode, decision, 'call', true), "${prefix}.ploidy.json")}
    """
}