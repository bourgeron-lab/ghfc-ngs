/*
 * DeepVariant Sample Variant Calling Workflow
 * Handles variant calling from CRAM files using DeepVariant and generates VAF bedgraphs
 * Skips processing if output files already exist
 *
 * chrX and chrY are genotyped haploid, outside the PARs, on the contigs each sample's coverage
 * sex gives (lib/Karyotype.groovy): the plan decides it from the coverage JSON on disk, and for
 * a sample whose JSON this run's cnv_coverage writes, here, when it arrives. Only
 * postprocess_variants takes the flags, so only the sample's last task waits for the coverage.
 * What was decided is published beside the gVCF as <barcode>.ploidy.json.
 */

// Include modules
include { MAKE_EXAMPLES } from '../modules/deepvariant_sample/make_examples'
include { CALL_VARIANTS } from '../modules/deepvariant_sample/call_variants'
include { POSTPROCESS_VARIANTS } from '../modules/deepvariant_sample/postprocess_variants'
include { VCF2BEDGRAPH_VAF } from '../modules/deepvariant_sample/vcf2bedgraph_vaf'

workflow DEEPVARIANT_SAMPLE {
    
    take:
    cram_files      // channel: [barcode, cram_file, crai_file]
    ploidy_plan     // map: [decided: [barcode: decision], from_run: [barcode: [sex, flags]], tag]
    new_coverage    // channel: [barcode, bw, json] - this run's cnv_coverage outputs

    main:

    // Staged as a process input rather than referenced through projectDir: the pipeline
    // directory is not mounted inside the task container.
    def par_bed = file("${projectDir}/modules/deepvariant_sample/resources/GRCh38.par.bed", checkIfExists: true)
    
    // Check which samples need full DeepVariant processing vs just VAF bedgraph
    cram_with_status = cram_files
        .map { barcode, cram, crai ->
            def smp_dir = Sharding.getSampleDir(params.data, barcode)
            def gvcf_path = file("${smp_dir}/deepvariant/${barcode}.g.vcf.gz")
            def gvcf_tbi_path = file("${smp_dir}/deepvariant/${barcode}.g.vcf.gz.tbi")
            def vcf_path = file("${smp_dir}/deepvariant/${barcode}.vcf.gz")
            def vcf_tbi_path = file("${smp_dir}/deepvariant/${barcode}.vcf.gz.tbi")
            def vaf_path = file("${smp_dir}/sequences/${barcode}.vaf.bedgraph.gz")
            def vaf_tbi_path = file("${smp_dir}/sequences/${barcode}.vaf.bedgraph.gz.tbi")
            
            def has_gvcf = gvcf_path.exists() && gvcf_tbi_path.exists()
            def has_vcf = vcf_path.exists() && vcf_tbi_path.exists()
            def has_vaf = vaf_path.exists() && vaf_tbi_path.exists()
            
            [barcode: barcode, cram: cram, crai: crai, 
             gvcf_path: gvcf_path, gvcf_tbi_path: gvcf_tbi_path,
             vcf_path: vcf_path, vcf_tbi_path: vcf_tbi_path,
             has_gvcf: has_gvcf, has_vcf: has_vcf, has_vaf: has_vaf]
        }
    
    // Samples needing full DeepVariant processing (no gVCF exists)
    crams_need_deepvariant = cram_with_status
        .filter { rec -> !rec.has_gvcf }
        .map { rec -> [rec.barcode, rec.cram, rec.crai] }
    
    // Samples with existing gVCF/VCF but missing VAF bedgraph
    samples_need_vaf_only = cram_with_status
        .filter { rec -> rec.has_gvcf && rec.has_vcf && !rec.has_vaf }
        .map { rec -> [rec.barcode, rec.vcf_path, file("${rec.vcf_path}.tbi")] }
    
    // Existing gVCFs that can be passed through
    existing_gvcfs = cram_with_status
        .filter { rec -> rec.has_gvcf }
        .map { rec -> [rec.barcode, rec.gvcf_path, rec.gvcf_tbi_path] }
    
    // Existing VCFs that can be passed through
    existing_vcfs = cram_with_status
        .filter { rec -> rec.has_vcf }
        .map { rec -> [rec.barcode, rec.vcf_path, file("${rec.vcf_path}.tbi")] }
    
    // Make examples from CRAM files (only for samples needing full processing)
    MAKE_EXAMPLES(
        crams_need_deepvariant,
        params.ref,
        '',
        params.deepvariant_threads
    )
    
    // Call variants using the examples
    CALL_VARIANTS(
        MAKE_EXAMPLES.out.examples,
        MAKE_EXAMPLES.out.examples_info,
        params.deepvariant_threads
    )
    
    // Each sample's decision on chrX and chrY: the plan's, or taken here from the coverage
    // JSON this run wrote. A sample whose coverage task failed gets none, and is not called in
    // this run rather than called diploid without a word.
    decided = channel.fromList(ploidy_plan.decided.collect { barcode, decision -> tuple(barcode, decision) })
    decided_from_run = new_coverage
        .filter { barcode, _bw, _json -> ploidy_plan.from_run.containsKey(barcode) }
        .map { barcode, _bw, json ->
            def known = ploidy_plan.from_run[barcode]
            tuple(barcode, Karyotype.decideFromJson(json.text, known.sex, known.flags, ploidy_plan.tag))
        }
    ploidy = decided.mix(decided_from_run)

    // Postprocess variants to create final VCF and gVCF files
    POSTPROCESS_VARIANTS(
        CALL_VARIANTS.out.called_variants
            .join(MAKE_EXAMPLES.out.gvcf_records)
            .join(MAKE_EXAMPLES.out.call_variant_outputs)
            .join(ploidy),
        params.ref,
        par_bed,
        params.deepvariant_threads,
        '',
        ''
    )
    
    // Generate VAF bedgraphs from VCF files (newly created + existing without VAF)
    // Not at all when vaf_bedgraph is off: the planner then no longer counts the bedgraph as an
    // output, so nothing would ever look for what this produced
    def make_vaf_bedgraph = params.vaf_bedgraph == null ? true :
        !(params.vaf_bedgraph.toString().trim().toLowerCase() in ['', 'false', 'no', '0', 'null'])
    vcfs_for_vaf = make_vaf_bedgraph
        ? POSTPROCESS_VARIANTS.out.vcf.mix(samples_need_vaf_only)
        : Channel.empty()
    VCF2BEDGRAPH_VAF(vcfs_for_vaf)
    
    // Combine newly created outputs with existing ones
    all_vcfs = POSTPROCESS_VARIANTS.out.vcf.mix(existing_vcfs)
    all_gvcfs = POSTPROCESS_VARIANTS.out.gvcf.mix(existing_gvcfs)

    // The haploid contigs of every gVCF emitted: this run's decision for a sample called here,
    // its record on disk for one that only lacked its VAF bedgraph
    new_ploidy = POSTPROCESS_VARIANTS.out.gvcf
        .join(ploidy)
        .map { barcode, _gvcf, _tbi, decision -> tuple(barcode, Karyotype.contigsArg(decision)) }
    existing_ploidy = cram_with_status
        .filter { rec -> rec.has_gvcf }
        .map { rec ->
            def recorded = Karyotype.recorded("${rec.gvcf_path.parent}/${rec.barcode}.ploidy.json".toString(), workflow.stubRun)
            tuple(rec.barcode, recorded == null ? '?' : recorded.join(','))
        }

    emit:
    vcf = all_vcfs
    gvcf = all_gvcfs
    vaf_bedgraph = VCF2BEDGRAPH_VAF.out.vaf_bedgraph
    ploidy = new_ploidy.mix(existing_ploidy)   // channel: [barcode, 'chrX,chrY' | '' | '?']
}
