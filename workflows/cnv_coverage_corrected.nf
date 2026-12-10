/*
 * CNV corrected coverage Workflow
 * Each sample's coverage with regional GC, and SVengers' coverage wave when it has one, divided
 * out: <ID>.cov_b<bin>q<mapq>c.{bw,json} beside the raw files, for genetics-viz to divide by a
 * panel built from corrected controls
 *
 * After the svengers step, whose wave tracks it reads when that step makes them in this run
 */

include { CNV_COVERAGE_CORRECT } from '../modules/cnv/cnv_coverage_correct'

workflow CNV_COVERAGE_CORRECTED {

    take:
    new_coverage    // channel: [barcode, bw, json] - raw coverage computed in this run
    new_waves       // channel: [barcode, track] - wave tracks the svengers step makes in this run
    need_correct    // collection: samples to correct
    raw_from_run    // collection: those of them whose raw coverage this run computes
    wave_on_disk    // map: sample -> its wave track on disk, for those that correct with one
    wave_from_run   // collection: samples to correct with the wave track this run makes

    main:

    def tag = "cov_b${params.cnv_cov_bin}q${params.cnv_cov_mapq}"
    def ref = file(params.ref)
    def ref_fai = file("${params.ref}.fai")
    def script = file("${projectDir}/modules/cnv/scripts/cnv_coverage", checkIfExists: true)

    // Each input from exactly one place, as the plan decided
    raw = channel.fromList(need_correct
            .findAll { barcode -> !(barcode in raw_from_run) }
            .collect { barcode ->
                def prefix = "${Sharding.getSampleDir(params.data, barcode)}/coverage/${barcode}.${tag}"
                tuple(barcode, file("${prefix}.bw"), file("${prefix}.json"))
            })
        .mix(new_coverage.filter { barcode, _bw, _json -> barcode in need_correct && barcode in raw_from_run })

    // A sample waiting for this run's wave whose track is not made (a panel without a wave
    // basis, a failed call) has nothing to join and is left for the next run, which corrects it
    // for GC alone or with the track it finds then
    waves = channel.fromList(need_correct
            .findAll { barcode -> !(barcode in wave_from_run) }
            .collect { barcode -> tuple(barcode, wave_on_disk[barcode] ? file(wave_on_disk[barcode]) : []) })
        .mix(new_waves.filter { barcode, _track -> barcode in need_correct && barcode in wave_from_run })

    CNV_COVERAGE_CORRECT(
        raw.join(waves)
            .map { barcode, bw, json, wave ->
                tuple(barcode, bw, json, wave, ref, ref_fai, params.cnv_cov_gc_window, script)
            }
    )

    emit:
    coverage = CNV_COVERAGE_CORRECT.out.coverage   // channel: [barcode, bw, json]
}
