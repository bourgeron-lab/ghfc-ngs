/*
 * SVengers Workflow
 * Calls each sample with SVengers on its fast path: an evidence store and raw CNV/SV calls,
 * from the CRAM (junction evidence), the 1 kb mosdepth bedgraphs (depth) and the VAF bedgraph
 * (B-allele fraction). Per sample only; the family and cohort stages come later
 * (documentation/svengers_step_plan.md).
 *
 * Makes the depth tracks a sample lacks first: the every-MAPQ track, which only this step reads,
 * and a missing MAPQ 40 track when this run's alignment does not make it. Same MOSDEPTH process
 * as the alignment, so the MAPQ 40 track is the same file whichever step makes it.
 *
 * Then svengers wave-qc on every new call, and on the calls on disk that have no wave QC: a row of
 * wave scores and causes per sample, and the fitted coverage wave the corrected coverage reads.
 *
 * Skips processing if output files already exist - only runs necessary modules
 */

// Include modules
include { MOSDEPTH as SVENGERS_MOSDEPTH } from '../modules/alignment/mosdepth'
include { TABIX_INDEX as SVENGERS_TABIX_INDEX } from '../modules/alignment/tabix_index'
include { SVENGERS_CALL } from '../modules/svengers/svengers_call'
include { SVENGERS_WAVE_QC } from '../modules/svengers/svengers_wave_qc'

workflow SVENGERS {

    take:
    cram_files            // channel: [barcode, cram, crai] - existing and newly aligned CRAMs
    new_depth_tracks      // channel: [barcode, bedgraph, tbi] - this run's alignment MAPQ 40 tracks
    new_vaf_tracks        // channel: [barcode, bedgraph, tbi] - this run's deepvariant_sample VAF tracks
    need_call             // collection: samples to call
    need_allmq            // collection: samples whose every-MAPQ track is made here
    need_depth            // collection: samples whose MAPQ 40 track is made here
    depth_from_alignment  // collection: samples whose MAPQ 40 track this run's alignment makes
    vaf_from_deepvariant  // collection: samples whose VAF track this run's deepvariant_sample makes
    need_wave             // collection: samples called before whose wave QC is missing

    main:

    def label = params.svengers_label
    def ref = file(params.ref)
    def ref_fai = file("${params.ref}.fai")
    def config = file(params.svengers_config)
    def pon = file(params.svengers_pon)

    crams = cram_files
        .filter { barcode, _cram, _crai -> barcode in need_call }
        .unique { barcode, _cram, _crai -> barcode }

    // =====================================================================
    // Step 1: The depth tracks a sample lacks
    // =====================================================================
    SVENGERS_MOSDEPTH(
        crams.flatMap { barcode, cram, crai ->
            def rows = []
            if (barcode in need_allmq) rows << tuple(barcode, cram, crai, 0, Svengers.ALLMQ_SUFFIX)
            if (barcode in need_depth) rows << tuple(barcode, cram, crai, 40, '')
            rows
        },
        params.ref,
        params.bin,
        params.data
    )
    SVENGERS_TABIX_INDEX(SVENGERS_MOSDEPTH.out.bedgraph, params.data)

    made = SVENGERS_TABIX_INDEX.out.indexed_bedgraph
        .branch { _barcode, bedgraph, _tbi ->
            allmq: bedgraph.name.endsWith("${Svengers.ALLMQ_SUFFIX}.bedgraph.gz")
            depth: true
        }

    // =====================================================================
    // Step 2: Every input of a sample, from this run or from disk
    // =====================================================================
    // Each track comes from exactly one place, as the plan decided: the disk when it is there and
    // nothing in this run remakes it, else the step that makes it in this run
    disk_depth = channel.fromList(need_call
        .findAll { barcode -> !(barcode in need_depth) && !(barcode in depth_from_alignment) }
        .collect { barcode ->
            def t = Svengers.depthTracks(Sharding.getSampleDir(params.data, barcode), barcode, params.bin)
            tuple(barcode, file(t.q40), file(t.q40_tbi))
        })
    disk_allmq = channel.fromList(need_call
        .findAll { barcode -> !(barcode in need_allmq) }
        .collect { barcode ->
            def t = Svengers.depthTracks(Sharding.getSampleDir(params.data, barcode), barcode, params.bin)
            tuple(barcode, file(t.q0), file(t.q0_tbi))
        })
    disk_vaf = channel.fromList(need_call
        .findAll { barcode -> !(barcode in vaf_from_deepvariant) }
        .collect { barcode ->
            def t = Svengers.vafTrack(Sharding.getSampleDir(params.data, barcode), barcode)
            tuple(barcode, file(t.vaf), file(t.vaf_tbi))
        })

    depth = disk_depth
        .mix(made.depth)
        .mix(new_depth_tracks.filter { barcode, _bg, _tbi -> barcode in need_call && barcode in depth_from_alignment })
    allmq = disk_allmq.mix(made.allmq)
    vaf = disk_vaf
        .mix(new_vaf_tracks.filter { barcode, _bg, _tbi -> barcode in need_call && barcode in vaf_from_deepvariant })

    // =====================================================================
    // Step 3: svengers call
    // =====================================================================
    // A sample whose track failed to be made has nothing to join and is not called; the next
    // run plans it again
    SVENGERS_CALL(
        crams
            .join(depth)
            .join(allmq)
            .join(vaf)
            .map { barcode, cram, crai, depth_bg, depth_tbi, allmq_bg, allmq_tbi, vaf_bg, vaf_tbi ->
                tuple(barcode, cram, crai, depth_bg, depth_tbi, allmq_bg, allmq_tbi, vaf_bg, vaf_tbi,
                      ref, ref_fai, config, pon, params.svengers_resources, label)
            }
    )

    // =====================================================================
    // Step 4: wave QC, of every new call and of the calls on disk without one
    // =====================================================================
    // The QC row, and with a wave basis in svengers_pon the fitted wave the corrected coverage
    // of cnv_coverage divides out
    disk_stores = channel.fromList(need_wave.collect { barcode ->
        tuple(barcode, file(Svengers.outputs(Sharding.getSampleDir(params.data, barcode), barcode, label).store))
    })
    SVENGERS_WAVE_QC(
        SVENGERS_CALL.out.calls
            .map { barcode, _vcf, _tbi, store -> tuple(barcode, store) }
            .mix(disk_stores)
            .map { barcode, store ->
                tuple(barcode, store, ref, ref_fai, config, pon, params.svengers_resources, label)
            }
    )

    emit:
    calls = SVENGERS_CALL.out.calls
    waves = SVENGERS_WAVE_QC.out.track   // channel: [barcode, track]
    wave_qc = SVENGERS_WAVE_QC.out.qc    // channel: [barcode, wave_qc.tsv]
}
