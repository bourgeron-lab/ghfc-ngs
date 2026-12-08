/*
 * DeepVariant sex chromosome re-call Workflow
 * For samples that have their gVCF, called before chrX and chrY were genotyped haploid:
 * calls those two contigs again (make_examples --regions), splices the new records into the
 * sample's gVCF and VCF, puts them in place, and makes the VAF bedgraph again
 *
 * The rest of the genome is not called again: a regional DeepVariant call gives, on its
 * contigs, the records of a whole-genome call, so the spliced files are the ones a whole call
 * would write. Only the samples the plan lists come here (main.nf, deepvariant_sex_recall).
 *
 * That holds for a gVCF called from the CRAM the sample has now. One that was not (a sample
 * aligned again after its call) shows in the new call, which is then not the old one made
 * again: the splice refuses it, the sample keeps its files, and the others go on.
 */

// Include modules
include { MAKE_EXAMPLES as MAKE_EXAMPLES_SEX } from '../modules/deepvariant_sample/make_examples'
include { CALL_VARIANTS as CALL_VARIANTS_SEX } from '../modules/deepvariant_sample/call_variants'
include { POSTPROCESS_VARIANTS as POSTPROCESS_VARIANTS_SEX } from '../modules/deepvariant_sample/postprocess_variants'
include { DEEPVARIANT_SEX_SPLICE } from '../modules/deepvariant_sample/sex_splice'
include { DEEPVARIANT_SEX_PROMOTE } from '../modules/deepvariant_sample/sex_promote'
include { VCF2BEDGRAPH_VAF as VCF2BEDGRAPH_VAF_SEX } from '../modules/deepvariant_sample/vcf2bedgraph_vaf'

workflow DEEPVARIANT_SEX_RECALL {

    take:
    cram_files      // channel: [barcode, cram_file, crai_file] - the samples to call again
    decisions       // map: [barcode: decision] - what each is called with (lib/Karyotype.groovy)

    main:

    def regions = 'chrX chrY'
    def shards = params.deepvariant_sex_recall_threads

    // Staged as process inputs rather than referenced through projectDir: the pipeline
    // directory is not mounted inside the task container.
    def par_bed = file("${projectDir}/modules/deepvariant_sample/resources/GRCh38.par.bed", checkIfExists: true)
    def splice_script = file("${projectDir}/modules/deepvariant_sample/scripts/sex_splice", checkIfExists: true)

    crams = cram_files
        .filter { barcode, _cram, _crai -> decisions.containsKey(barcode) }
        .unique { barcode, _cram, _crai -> barcode }

    // =====================================================================
    // Step 1: chrX and chrY, called as the sample's first call was
    // =====================================================================
    MAKE_EXAMPLES_SEX(crams, params.ref, regions, shards)
    CALL_VARIANTS_SEX(MAKE_EXAMPLES_SEX.out.examples, MAKE_EXAMPLES_SEX.out.examples_info, shards)

    // Under <barcode>.sexrecall.*, which is never published: the sample's own names would put
    // two contigs in the place of its whole-genome files
    POSTPROCESS_VARIANTS_SEX(
        CALL_VARIANTS_SEX.out.called_variants
            .join(MAKE_EXAMPLES_SEX.out.gvcf_records)
            .join(MAKE_EXAMPLES_SEX.out.call_variant_outputs)
            .map { barcode, called, gvcf_records, outputs -> tuple(barcode, called, gvcf_records, outputs, decisions[barcode]) },
        params.ref,
        par_bed,
        shards,
        regions,
        '.sexrecall'
    )

    // =====================================================================
    // Step 2: the sample's files, with the new chrX and chrY
    // =====================================================================
    splice_input = POSTPROCESS_VARIANTS_SEX.out.vcf
        .join(POSTPROCESS_VARIANTS_SEX.out.gvcf)
        .map { barcode, vcf, vcf_tbi, gvcf, gvcf_tbi ->
            // The files it has, read from their sharded path, never globbed
            def dir = "${Sharding.getSampleDir(params.data, barcode)}/deepvariant"
            def old = ['g.vcf.gz', 'g.vcf.gz.tbi', 'vcf.gz', 'vcf.gz.tbi'].collect { suffix -> file("${dir}/${barcode}.${suffix}") }
            tuple(barcode, [vcf, vcf_tbi, gvcf, gvcf_tbi], old, decisions[barcode])
        }
    DEEPVARIANT_SEX_SPLICE(splice_input, par_bed, splice_script)

    // A sample whose new call is not its old one made again is left as it is, with the reasons
    // beside its gVCF: said here, since its task ends well and nothing else follows from it
    DEEPVARIANT_SEX_SPLICE.out.refused.subscribe { barcode, record ->
        def reasons = Karyotype.refusal(record.toString())
        log.warn "chrX and chrY of ${barcode} are left as they are: the new call is not the old one made again (${reasons ?: 'see the record'}). " +
            "Its gVCF was not called from the CRAM it has now. ${barcode}.sexrecall.refused.json is beside its gVCF, and it is not called again while that file is there."
    }

    // =====================================================================
    // Step 3: in place, and the record
    // =====================================================================
    DEEPVARIANT_SEX_PROMOTE(
        DEEPVARIANT_SEX_SPLICE.out.spliced
            .map { barcode, gvcf, gvcf_tbi, vcf, vcf_tbi, before, before_tbi, report ->
                tuple(barcode, gvcf, gvcf_tbi, vcf, vcf_tbi, before, before_tbi, report, decisions[barcode],
                      "${Sharding.getSampleDir(params.data, barcode)}/deepvariant".toString())
            }
    )

    // The sample's files, once they are the new ones
    promoted = DEEPVARIANT_SEX_PROMOTE.out.promoted
    new_gvcfs = promoted.map { barcode, dir -> tuple(barcode, file("${dir}/${barcode}.g.vcf.gz"), file("${dir}/${barcode}.g.vcf.gz.tbi")) }
    new_vcfs = promoted.map { barcode, dir -> tuple(barcode, file("${dir}/${barcode}.vcf.gz"), file("${dir}/${barcode}.vcf.gz.tbi")) }

    // The VAF bedgraph follows the VCF. Published the usual way: it is made in seconds.
    def make_vaf_bedgraph = params.vaf_bedgraph == null ? true :
        !(params.vaf_bedgraph.toString().trim().toLowerCase() in ['', 'false', 'no', '0', 'null'])
    VCF2BEDGRAPH_VAF_SEX(make_vaf_bedgraph ? new_vcfs : channel.empty())

    emit:
    gvcf = new_gvcfs                                   // channel: [barcode, gvcf, tbi]
    vaf_bedgraph = VCF2BEDGRAPH_VAF_SEX.out.vaf_bedgraph
    ploidy = promoted.map { barcode, _dir -> tuple(barcode, Karyotype.contigsArg(decisions[barcode])) }
}
