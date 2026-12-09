/*
 * Mitochondrial DNA Workflow
 * Calls each sample's mtDNA variants with their heteroplasmy level, its haplogroup, the mixture
 * of two mtDNA haplotypes and its mtDNA copy number, from its CRAM (gnomAD's recipe)
 * Checks each family's maternal lineage and follows each variant from mother to child
 * Gathers the cohort's samples, sites and the artefacts it shows
 *
 * A sample is called once, when one of its tables is missing. Rebuilds a family when its inputs
 * snapshot - its pedigree rows, its members with mito tables, the rules of mito_tables and the
 * annotation bundle's checksum when mito_annotation is set - is
 * not the one on disk, or when a member is called in this run or its tables are newer than the
 * family's, and the cohort when any sample or family is redone or its snapshot changes
 */

// Include modules
include { MITO_SAMPLE } from '../modules/mito/mito_sample'
include { MITO_FAMILY } from '../modules/mito/mito_family'
include { MITO_COHORT } from '../modules/mito/mito_cohort'

workflow MITO {

    take:
    cram_files        // channel: [barcode, cram, crai] - existing and newly aligned CRAMs
    mt                // map: the plan's mito entry; see createAnalysisPlan

    main:

    def label = params.mito_label
    def ref = file(params.ref)
    def ref_fai = file("${params.ref}.fai")
    // Staged as process inputs rather than referenced through projectDir: the pipeline
    // directory is not mounted inside the task container.
    def tables_script = file("${projectDir}/modules/mito/scripts/mito_tables", checkIfExists: true)
    def sample_script = file("${projectDir}/modules/mito/scripts/mito_sample.sh", checkIfExists: true)
    // The annotation bundle's two tables, or none: an empty list stages nothing
    def annotation = params.mito_annotation ?
        ['snv.tsv.gz', 'indel.tsv.gz'].collect { name -> file("${params.mito_annotation}/${name}", checkIfExists: true) } : []

    // =====================================================================
    // Step 1: Each sample
    // =====================================================================
    MITO_SAMPLE(
        cram_files
            .filter { barcode, _cram, _crai -> barcode in mt.needed }
            .unique { barcode, _cram, _crai -> barcode }
            .map { barcode, cram, crai -> tuple(barcode, cram, crai, ref, ref_fai, label, tables_script, sample_script) }
    )
    new_samples = MITO_SAMPLE.out.tables

    // A sample's [barcode, metrics, calls, counts]: this run's, then those on disk
    def all_samples = (mt.existing + mt.needed) as Set
    sample_tables = new_samples
        .map { barcode, metrics, calls, counts, _vcf, _tbi -> tuple(barcode, metrics, calls, counts) }
        .concat(channel.fromList((all_samples - mt.needed).collect { barcode ->
            tuple(barcode, mitoSampleFile(barcode, 'tsv'), mitoSampleFile(barcode, 'calls.tsv'),
                  mitoSampleFile(barcode, 'counts.tsv.gz')) }))

    // =====================================================================
    // Step 2: Each family with a member called
    // =====================================================================
    if (mt.need_family) {
        // A family waits for all of its members (a single collect), and is skipped, with a
        // warning, when one of them has nothing
        family_input = sample_tables
            .toList()
            .flatMap { rows ->
                def by_sample = rows.collectEntries { row -> [(row[0]): row] }
                (mt.need_family as List).sort(false).findResults { fid ->
                    def members = (mt.members[fid] as List).sort(false)
                    def missing = members.findAll { barcode -> !by_sample.containsKey(barcode) }
                    if (missing) {
                        log.warn "Skipping family ${fid}'s mito tables: nothing for ${missing.join(', ')}"
                        return null
                    }
                    def tables = members.collect { barcode -> by_sample[barcode] }
                    return tuple(fid, tables.collect { row -> row[1] }, tables.collect { row -> row[2] },
                                 tables.collect { row -> row[3] }, mt.snapshots[fid], label, annotation, tables_script)
                }
            }
        MITO_FAMILY(family_input)
        new_family_tables = MITO_FAMILY.out.tables
    } else {
        new_family_tables = channel.empty()
    }

    // =====================================================================
    // Step 3: The cohort
    // =====================================================================
    if (mt.need_cohort) {
        def all_families = mt.snapshots.keySet()
        def pedigree = file(RunContext.state.pedigree_file.toString())

        // Concat, then a single collect, so the cohort waits for this run's own samples and
        // families. Never publish cohort tables built from part of the cohort.
        cohort_input = sample_tables
            .map { barcode, metrics, calls, _counts -> tuple('sample', barcode, [metrics, calls]) }
            .concat(new_family_tables
                .map { fid, lineage, _transmission, _inputs -> tuple('family', fid, [lineage]) })
            .concat(channel.fromList((all_families - mt.need_family).collect { fid ->
                tuple('family', fid, [mitoFamilyFile(fid, 'lineage.tsv')]) }))
            .toList()
            .filter { rows ->
                def missing = (all_samples - mitoIdsOf(rows, 'sample')) + (all_families - mitoIdsOf(rows, 'family'))
                if (missing) {
                    log.warn "Skipping the cohort's mito tables: nothing for ${missing.sort().take(20).join(', ')}${missing.size() > 20 ? ' and others' : ''}"
                    return false
                }
                return !rows.isEmpty()
            }
            .map { rows ->
                def samples = rows.findAll { row -> row[0] == 'sample' }
                tuple(params.cohort_name,
                      samples.collect { row -> row[2][0] },
                      samples.collect { row -> row[2][1] },
                      rows.findAll { row -> row[0] == 'family' }.collectMany { row -> row[2] },
                      pedigree, mt.cohort_snapshot, label, annotation, tables_script)
            }

        MITO_COHORT(cohort_input)
        cohort_tables_output = MITO_COHORT.out.tables
    } else {
        cohort_tables_output = channel.empty()
    }

    emit:
    sample_tables = new_samples
    family_tables = new_family_tables
    cohort_tables = cohort_tables_output
}

// Read from their sharded paths, never globbed
def mitoSampleFile(barcode, suffix) {
    return file("${Sharding.getSampleDir(params.data, barcode)}/mito/${barcode}.${params.mito_label}.${suffix}")
}

def mitoFamilyFile(fid, suffix) {
    return file("${Sharding.getFamilyDir(params.data, fid)}/mito/${fid}.${params.mito_label}.${suffix}")
}

// The IDs of one kind among the cohort's [kind, id, files] rows
def mitoIdsOf(rows, kind) {
    return rows.findAll { row -> row[0] == kind }.collect { row -> row[1] } as Set
}
