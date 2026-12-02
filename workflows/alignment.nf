/*
 * GHFC WGS Alignment Workflow
 * Aligns FASTQ units and realigns CRAMs made against another reference, with the aligner
 * params.aligner names (bwa-mem2 or minibwa), then makes the coverage bedgraph of every final CRAM
 */

// Include modules
include { ALIGN_UNIT } from '../modules/alignment/align_unit'
include { MERGE_UNITS } from '../modules/alignment/merge_units'
include { REALIGN_CRAM as REALIGN_CRAM_37 } from '../modules/alignment/realign_cram'
include { REALIGN_CRAM as REALIGN_CRAM_38 } from '../modules/alignment/realign_cram'
include { MOSDEPTH } from '../modules/alignment/mosdepth'
include { TABIX_INDEX } from '../modules/alignment/tabix_index'

workflow ALIGNMENT {
    
    take:
    fastq_files          // channel: [barcode, unit, fastq1, fastq2, project, flowcell, dual, lane]
    cram_37_files        // channel: [barcode, cram, crai]
    cram_38_files        // channel: [barcode, cram, crai]
    bedgraph_only_crams  // channel: [barcode, cram, crai] - existing CRAMs needing only coverage

    main:

    def aligner_exe = params.aligner == 'minibwa' ? params.minibwa : params.bwa_mem2
    def minibwa_index = Aligner.minibwaIndex(params.minibwa_index, params.ref)
    def insert_size_script = file("${projectDir}/modules/alignment/scripts/insert_size", checkIfExists: true)
    
    // Each FASTQ unit aligned on its own, to an unsorted BAM
    ALIGN_UNIT(
        fastq_files,
        params.ref,
        params.aligner,
        aligner_exe,
        minibwa_index,
        params.samtools
    )
    
    // A sample's units together: duplicates are marked across them, then the CRAM is sorted
    MERGE_UNITS(
        ALIGN_UNIT.out.bam
            .map { barcode, unit, bam -> [barcode, bam] }
            .groupTuple(),
        params.ref,
        params.samblaster,
        params.samtools,
        params.data,
        params.ref_name
    )
    
    // Realignment from GRCh37 CRAM files
    REALIGN_CRAM_37(
        cram_37_files.map { barcode, cram, crai -> [barcode, cram, crai, params.old_ref_37] },
        insert_size_script,
        params.ref,
        params.aligner,
        aligner_exe,
        minibwa_index,
        params.samblaster,
        params.samtools,
        params.data,
        params.ref_name
    )
    
    // Realignment from GRCh38 CRAM files made against another GRCh38 (not the analysis set)
    REALIGN_CRAM_38(
        cram_38_files.map { barcode, cram, crai -> [barcode, cram, crai, params.old_ref_38] },
        insert_size_script,
        params.ref,
        params.aligner,
        aligner_exe,
        minibwa_index,
        params.samblaster,
        params.samtools,
        params.data,
        params.ref_name
    )
    
    // Combine all final CRAM outputs
    all_crams = MERGE_UNITS.out.cram
        .mix(REALIGN_CRAM_37.out.cram)
        .mix(REALIGN_CRAM_38.out.cram)

    // Generate bedgraphs from final CRAM files, plus any pre-existing CRAM whose bedgraph is
    // missing: the MAPQ 40 track, with no suffix
    MOSDEPTH(
        all_crams.mix(bedgraph_only_crams).map { barcode, cram, crai -> tuple(barcode, cram, crai, 40, '') },
        params.ref,
        params.bin,
        params.data
    )
    
    // Index bedgraph files with tabix
    TABIX_INDEX(
        MOSDEPTH.out.bedgraph,
        params.data
    )

    emit:
    crams = all_crams    // channel: [barcode, cram_file, crai_file]
    bedgraphs = TABIX_INDEX.out.indexed_bedgraph    // channel: [barcode, bedgraph, tbi]
}
