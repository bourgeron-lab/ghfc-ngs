/*
 * Genome QC Workflow
 * Measures what kind of DNA and library each sample is, from its CRAM: EBV and mtDNA copies per
 * cell, read length, duplicates, mismatches, insert size and indels in the alignments
 * Reads which sequencing units (instrument, run, flowcell, lane) its reads come from
 * Measures the share of its CRAM in unplaced reads, which non-human DNA raises
 * Reads its chimeric pairs (mates on two chromosomes) from its chr20 stats
 * Profiles each family member's SNVs and indels from the family BCF
 * Gathers them for the cohort, gives each sample its seq_class (read length, PCR) and platform,
 * and flags the cell lines and the outliers of their class, and the samples whose WisecondorX
 * calls are too noisy or fragmented to trust (from this run's predictions, or those on disk)
 *
 * A sample is measured once, when its table is missing, and its units read once, when their
 * table is missing, so the samples measured before the units existed get them alone; the same
 * for the unmapped reads. Rebuilds a family when its inputs
 * snapshot - its pedigree rows and the TR BED - is not the one on disk, or when its BCF is
 * called in this run or is newer than its table, and the cohort when any sample or family is
 * redone or its snapshot changes
 */

// Include modules
include { GENOMEQC_SAMPLE } from '../modules/genomeqc/genomeqc_sample'
include { GENOMEQC_UNITS } from '../modules/genomeqc/genomeqc_units'
include { GENOMEQC_UNMAPPED } from '../modules/genomeqc/genomeqc_unmapped'
include { GENOMEQC_CHIMERIC } from '../modules/genomeqc/genomeqc_chimeric'
include { GENOMEQC_FAMILY } from '../modules/genomeqc/genomeqc_family'
include { GENOMEQC_COHORT } from '../modules/genomeqc/genomeqc_cohort'

workflow GENOMEQC {

    take:
    cram_files        // channel: [barcode, cram, crai] - existing and newly aligned CRAMs
    norm_bcfs         // channel: [fid, bcf, csi] - existing and newly called family BCFs
    wcx_predicts      // channel: [barcode, aberrations, statistics] - this run's WisecondorX predictions
    gq                // map: the plan's genomeqc entry; see createAnalysisPlan

    main:

    def label = params.genomeqc_label
    def ref = file(params.ref)
    def ref_fai = file("${params.ref}.fai")
    // Staged as a process input rather than referenced through projectDir: the pipeline
    // directory is not mounted inside the task container.
    def tables_script = file("${projectDir}/modules/genomeqc/scripts/genomeqc_tables", checkIfExists: true)
    def tr_bed = params.genomeqc_tr_bed ? [file(params.genomeqc_tr_bed.toString(), checkIfExists: true)] : []
    def sample_info = params.genomeqc_sample_info ? [file(params.genomeqc_sample_info.toString(), checkIfExists: true)] : []

    // =====================================================================
    // Step 1: Each sample
    // =====================================================================
    GENOMEQC_SAMPLE(
        cram_files
            .filter { barcode, _cram, _crai -> barcode in gq.needed }
            .unique { barcode, _cram, _crai -> barcode }
            .map { barcode, cram, crai -> tuple(barcode, cram, crai, ref, ref_fai, label, tables_script) }
    )
    new_samples = GENOMEQC_SAMPLE.out.metrics

    GENOMEQC_UNITS(
        cram_files
            .filter { barcode, _cram, _crai -> barcode in gq.units_needed }
            .unique { barcode, _cram, _crai -> barcode }
            .map { barcode, cram, crai -> tuple(barcode, cram, crai, ref, ref_fai, label, tables_script) }
    )
    new_units = GENOMEQC_UNITS.out.units

    GENOMEQC_UNMAPPED(
        cram_files
            .filter { barcode, _cram, _crai -> barcode in gq.unmapped_needed }
            .unique { barcode, _cram, _crai -> barcode }
            .map { barcode, _cram, crai -> tuple(barcode, crai, label, tables_script) }
    )
    new_unmapped = GENOMEQC_UNMAPPED.out.unmapped

    // From this run's chr20 stats for a sample measured now, from those on disk otherwise
    GENOMEQC_CHIMERIC(
        new_samples
            .filter { barcode, _metrics, _stats -> barcode in gq.chimeric_needed }
            .map { barcode, _metrics, stats -> tuple(barcode, stats, label, tables_script) }
            .concat(channel.fromList((gq.chimeric_needed - gq.needed).collect { barcode ->
                tuple(barcode, genomeqcStatsFile(barcode), label, tables_script) }))
    )
    new_chimeric = GENOMEQC_CHIMERIC.out.chimeric

    // =====================================================================
    // Step 2: Each family with a BCF
    // =====================================================================
    if (gq.need_family) {
        GENOMEQC_FAMILY(
            norm_bcfs
                .filter { fid, _bcf, _csi -> fid in gq.need_family }
                .unique { fid, _bcf, _csi -> fid }
                .map { fid, bcf, csi -> tuple(fid, [bcf, csi], tr_bed, gq.snapshots[fid], label, tables_script) }
        )
        new_family_tables = GENOMEQC_FAMILY.out.tables
    } else {
        new_family_tables = channel.empty()
    }

    // =====================================================================
    // Step 3: The cohort
    // =====================================================================
    if (gq.need_cohort) {
        def all_samples = (gq.existing + gq.needed) as Set
        // Units for the samples with a table or a CRAM; one measured before the units existed and
        // whose CRAM is gone has none, and is gathered without them
        def all_units = ((gq.units_existing + gq.units_needed) as Set).intersect(all_samples)
        def all_unmapped = ((gq.unmapped_existing + gq.unmapped_needed) as Set).intersect(all_samples)
        def all_chimeric = ((gq.chimeric_existing + gq.chimeric_needed) as Set).intersect(all_samples)
        // WisecondorX's files for the samples that have them: this run's, else those on disk
        def all_wcx = ((gq.wcx_existing + gq.wcx_from_run) as Set).intersect(all_samples)
        def all_families = gq.snapshots.keySet()
        def pedigree = file(RunContext.state.pedigree_file.toString())

        // Concat, then a single collect, so the cohort waits for this run's own samples and
        // families. Never publish cohort tables built from part of the cohort.
        cohort_input = new_samples
            .map { barcode, metrics, _stats -> tuple('sample', barcode, [metrics]) }
            .concat(channel.fromList((all_samples - gq.needed).collect { barcode ->
                tuple('sample', barcode, [genomeqcSampleTable(barcode)]) }))
            .concat(new_units
                .filter { barcode, _units -> barcode in all_samples }
                .map { barcode, units -> tuple('units', barcode, [units]) })
            .concat(channel.fromList((all_units - gq.units_needed).collect { barcode ->
                tuple('units', barcode, [genomeqcUnitsTable(barcode)]) }))
            .concat(new_unmapped
                .filter { barcode, _unmapped -> barcode in all_samples }
                .map { barcode, unmapped -> tuple('unmapped', barcode, [unmapped]) })
            .concat(channel.fromList((all_unmapped - gq.unmapped_needed).collect { barcode ->
                tuple('unmapped', barcode, [genomeqcUnmappedTable(barcode)]) }))
            .concat(new_chimeric
                .filter { barcode, _chimeric -> barcode in all_samples }
                .map { barcode, chimeric -> tuple('chimeric', barcode, [chimeric]) })
            .concat(channel.fromList((all_chimeric - gq.chimeric_needed).collect { barcode ->
                tuple('chimeric', barcode, [genomeqcChimericTable(barcode)]) }))
            .concat(wcx_predicts
                .filter { barcode, _aberrations, _statistics -> barcode in all_wcx }
                .map { barcode, aberrations, statistics -> tuple('wisecondorx', barcode, [aberrations, statistics]) })
            .concat(channel.fromList((all_wcx - gq.wcx_from_run).collect { barcode ->
                tuple('wisecondorx', barcode, genomeqcWisecondorxFiles(barcode)) }))
            .concat(new_family_tables
                .map { fid, variants, _inputs -> tuple('family', fid, [variants]) })
            .concat(channel.fromList((all_families - gq.need_family).collect { fid ->
                tuple('family', fid, [genomeqcFamilyTable(fid)]) }))
            .toList()
            .filter { rows ->
                def missing = (all_samples - genomeqcIdsOf(rows, 'sample')) + (all_families - genomeqcIdsOf(rows, 'family')) +
                    (all_units - genomeqcIdsOf(rows, 'units')).collect { barcode -> "${barcode} (units)".toString() } +
                    (all_unmapped - genomeqcIdsOf(rows, 'unmapped')).collect { barcode -> "${barcode} (unmapped)".toString() } +
                    (all_chimeric - genomeqcIdsOf(rows, 'chimeric')).collect { barcode -> "${barcode} (chimeric)".toString() } +
                    (all_wcx - genomeqcIdsOf(rows, 'wisecondorx')).collect { barcode -> "${barcode} (wisecondorx)".toString() }
                if (missing) {
                    log.warn "Skipping the cohort's genome QC: nothing for ${missing.sort().take(20).join(', ')}${missing.size() > 20 ? ' and others' : ''}"
                    return false
                }
                return !rows.isEmpty()
            }
            .map { rows ->
                tuple(params.cohort_name,
                      rows.findAll { row -> row[0] == 'sample' }.collectMany { row -> row[2] },
                      rows.findAll { row -> row[0] == 'family' }.collectMany { row -> row[2] },
                      rows.findAll { row -> row[0] == 'units' }.collectMany { row -> row[2] },
                      rows.findAll { row -> row[0] == 'unmapped' }.collectMany { row -> row[2] },
                      rows.findAll { row -> row[0] == 'chimeric' }.collectMany { row -> row[2] },
                      rows.findAll { row -> row[0] == 'wisecondorx' }.collectMany { row -> row[2] },
                      pedigree, sample_info, gq.cohort_snapshot, label, tables_script)
            }

        GENOMEQC_COHORT(cohort_input)
        cohort_tables_output = GENOMEQC_COHORT.out.tables
    } else {
        cohort_tables_output = channel.empty()
    }

    emit:
    sample_tables = new_samples
    units_tables = new_units
    unmapped_tables = new_unmapped
    chimeric_tables = new_chimeric
    family_tables = new_family_tables
    cohort_tables = cohort_tables_output
}

// Read from their sharded paths, never globbed
def genomeqcSampleTable(barcode) {
    return file("${Sharding.getSampleDir(params.data, barcode)}/qc/genomeqc/${barcode}.${params.genomeqc_label}.tsv")
}

def genomeqcUnitsTable(barcode) {
    return file("${Sharding.getSampleDir(params.data, barcode)}/qc/genomeqc/${barcode}.${params.genomeqc_label}.units.tsv")
}

def genomeqcUnmappedTable(barcode) {
    return file("${Sharding.getSampleDir(params.data, barcode)}/qc/genomeqc/${barcode}.${params.genomeqc_label}.unmapped.tsv")
}

def genomeqcChimericTable(barcode) {
    return file("${Sharding.getSampleDir(params.data, barcode)}/qc/genomeqc/${barcode}.${params.genomeqc_label}.chimeric.tsv")
}

def genomeqcStatsFile(barcode) {
    return file("${Sharding.getSampleDir(params.data, barcode)}/qc/genomeqc/${barcode}.${params.genomeqc_label}.stats.txt")
}

// The aberrations and statistics the wisecondorx step writes for a sample
def genomeqcWisecondorxFiles(barcode) {
    def dir = "${Sharding.getSampleDir(params.data, barcode)}/svs/wisecondorx"
    return [file("${dir}/${barcode}_aberrations.bed"), file("${dir}/${barcode}_statistics.txt")]
}

def genomeqcFamilyTable(fid) {
    return file("${Sharding.getFamilyDir(params.data, fid)}/qc/${fid}.${params.genomeqc_label}.variants.tsv")
}

// The IDs of one kind among the cohort's [kind, id, files] rows
def genomeqcIdsOf(rows, kind) {
    return rows.findAll { row -> row[0] == kind }.collect { row -> row[1] } as Set
}
