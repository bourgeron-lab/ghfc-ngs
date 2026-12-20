/*
 * Sample QC Workflow
 * Extracts each sample's allele counts at somalier's sites from its CRAM
 * Checks each family's relatedness against its pedigree, and every member's sex and
 * karyotype, with the cnv_coverage JSONs when there are and the family BCF's Mendelian counts
 * Gathers the family tables for the cohort, with the relatedness between families; a cohort of
 * more than sampleqc_relate_block_size samples is related in blocks, each pair of blocks a task
 *
 * Rebuilds a family when its inputs snapshot - its pedigree rows and the evidence used - is not
 * the one on disk, and the cohort when any family is rebuilt or its snapshot changes
 */

// Include modules
include { SOMALIER_EXTRACT } from '../modules/sampleqc/somalier_extract'
include { SAMPLEQC_FAMILY } from '../modules/sampleqc/sampleqc_family'
include { SAMPLEQC_COHORT } from '../modules/sampleqc/sampleqc_cohort'
include { SAMPLEQC_RELATE_BLOCK } from '../modules/sampleqc/sampleqc_relate_block'

workflow SAMPLEQC {

    take:
    cram_files        // channel: [barcode, cram, crai] - existing and newly aligned CRAMs
    new_coverage      // channel: [barcode, bw, json] - coverage the cnv_coverage step makes in this run
    norm_bcfs         // channel: [fid, bcf, csi] - existing and newly called family BCFs
    family_members    // map: [barcode: fid]
    qc                // map: the plan's sampleqc entry; see createAnalysisPlan

    main:

    def label = params.sampleqc_label
    def ref = file(params.ref)
    def ref_fai = file("${params.ref}.fai")
    def sites = file(params.somalier_sites)

    // Staged as a process input rather than referenced through projectDir: the pipeline
    // directory is not mounted inside the task container.
    def classify = file("${projectDir}/modules/sampleqc/scripts/sampleqc_classify", checkIfExists: true)

    // =====================================================================
    // Step 1: Extract each sample
    // =====================================================================
    SOMALIER_EXTRACT(
        cram_files
            .filter { barcode, _cram, _crai -> barcode in qc.needed }
            .unique { barcode, _cram, _crai -> barcode }
            .map { barcode, cram, crai -> tuple(barcode, cram, crai, ref, ref_fai, sites, label) }
    )
    new_extracts = SOMALIER_EXTRACT.out.extract

    // =====================================================================
    // Step 2: Check each family
    // =====================================================================
    if (qc.need_family) {
        // Every input of a family, tagged with its kind: one extract and one coverage JSON per
        // member the snapshot says has them, and the family BCF when it says so
        def expected = [:]
        qc.need_family.each { fid ->
            expected[fid] = qc.extract_members[fid].size() + qc.coverage_members[fid].size() +
                (fid in qc.mendelian ? 1 : 0)
        }
        def from_disk = []
        qc.need_family.each { fid ->
            qc.extract_members[fid].findAll { barcode -> !(barcode in qc.needed) }.each { barcode ->
                from_disk << tuple(fid, 'extract', sampleqcExtractFile(barcode))
            }
            qc.coverage_members[fid].findAll { barcode -> !(barcode in qc.coverage_from_run) }.each { barcode ->
                from_disk << tuple(fid, 'coverage', sampleqcCoverageFile(barcode))
            }
        }

        family_items = channel.fromList(from_disk)
            .mix(new_extracts
                .filter { barcode, _extract -> family_members[barcode] in qc.need_family }
                .map { barcode, extract -> tuple(family_members[barcode], 'extract', extract) })
            .mix(new_coverage
                .filter { barcode, _bw, _json -> barcode in qc.coverage_from_run &&
                          family_members[barcode] in qc.need_family }
                .map { barcode, _bw, json -> tuple(family_members[barcode], 'coverage', json) })
            .mix(norm_bcfs
                .filter { fid, _bcf, _csi -> fid in qc.need_family && fid in qc.mendelian }
                .unique { fid, _bcf, _csi -> fid }
                .map { fid, bcf, csi -> tuple(fid, 'norm', [bcf, csi]) })

        // Keyed with the family's expected count, so a family starts as soon as its last input
        // is made. remainder keeps one that never fills up, so that the check below names it.
        family_inputs = family_items
            .map { fid, kind, payload -> tuple(groupKey(fid, expected[fid]), kind, payload) }
            .groupTuple(by: 0, remainder: true)
            .filter { fid, kinds, _payloads ->
                // Never check a family on part of its evidence: its snapshot would say otherwise
                def key = fid.toString()
                if (kinds.size() != expected[key]) {
                    log.warn "Skipping sample QC of ${key}: ${kinds.size()} of its ${expected[key]} inputs were made"
                    return false
                }
                return true
            }
            .map { fid, kinds, payloads ->
                def key = fid.toString()
                tuple(key, sampleqcFilesOf(kinds, payloads, 'extract'), sampleqcFilesOf(kinds, payloads, 'coverage'),
                      sampleqcFilesOf(kinds, payloads, 'norm'), qc.snapshots[key], sites, label, classify)
            }

        SAMPLEQC_FAMILY(family_inputs)
        new_family_tables = SAMPLEQC_FAMILY.out.tables
    } else {
        new_family_tables = channel.empty()
    }

    // =====================================================================
    // Step 3: The cohort
    // =====================================================================
    if (qc.need_cohort) {
        def all_samples = qc.extract_members.values().flatten() as Set
        def all_families = qc.extract_members.keySet()

        // Over sampleqc_relate_block_size samples, one somalier relate would not fit in memory:
        // the samples, sorted, in blocks of near-equal size, and each pair of blocks a task
        def blocks = sampleqcBlocks(all_samples, params.sampleqc_relate_block_size as int)
        def block_pairs = sampleqcBlockPairs(blocks.size())

        // Concat, then a single collect, so the cohort waits for this run's own extracts and
        // families. Never publish cohort tables built from part of the cohort.
        cohort_rows = new_extracts
            .map { barcode, extract -> tuple('extract', barcode, [extract]) }
            .concat(channel.fromList((all_samples - qc.needed).collect { barcode ->
                tuple('extract', barcode, [sampleqcExtractFile(barcode)]) }))
            .concat(new_family_tables
                .map { fid, samples, pairs, flags, _inputs -> tuple('family', fid, [samples, pairs, flags]) })
            .concat(channel.fromList((all_families - qc.need_family).collect { fid ->
                tuple('family', fid, sampleqcFamilyTables(fid)) }))
            .toList()
            .filter { rows ->
                def missing = (all_samples - sampleqcIdsOf(rows, 'extract')) + (all_families - sampleqcIdsOf(rows, 'family'))
                if (missing) {
                    log.warn "Skipping the cohort's sample QC: nothing for ${missing.sort().take(20).join(', ')}${missing.size() > 20 ? ' and others' : ''}"
                    return false
                }
                return !rows.isEmpty()
            }

        if (block_pairs) {
            log.info "Sample QC: the cohort's ${all_samples.size()} samples are related in ${blocks.size()} blocks of up to ${blocks*.size().max()}, ${block_pairs.size()} block pairs"
            // Unrelated pairs for the IBS0 yardstick, about as many in all as one relate writes
            // (200,000 past that many pairs)
            def unrelated = Math.ceil(200000 / block_pairs.size()) as int
            relate_inputs = cohort_rows
                .flatMap { rows ->
                    def extract_of = rows.findAll { row -> row[0] == 'extract' }
                        .collectEntries { row -> [(row[1]): row[2][0]] }
                    block_pairs.collect { bp ->
                        tuple(params.cohort_name, bp.id, blocks[bp.a].collect { barcode -> extract_of[barcode] },
                              blocks[bp.b].collect { barcode -> extract_of[barcode] },
                              bp.within_a, bp.within_b, unrelated, bp.seed, sites, label, classify)
                    }
                }
            SAMPLEQC_RELATE_BLOCK(relate_inputs)

            // Every block pair, or no cohort tables: a failed one would lose its pairs silently.
            // Wrapped in maps, which combine does not spread as it does lists.
            block_tables = SAMPLEQC_RELATE_BLOCK.out.pairs
                .map { _cohort, _id, pairs -> pairs }
                .toList()
                .map { tables -> [tables: tables] }
            cohort_input = cohort_rows
                .map { rows -> [rows: rows] }
                .combine(block_tables)
                .filter { _rows, tables ->
                    if (tables.tables.size() != block_pairs.size()) {
                        log.warn "Skipping the cohort's sample QC: ${tables.tables.size()} of its ${block_pairs.size()} block pairs were related"
                        return false
                    }
                    return true
                }
                .map { rows, tables ->
                    tuple(params.cohort_name, [], tables.tables,
                          rows.rows.findAll { row -> row[0] == 'family' }.collectMany { row -> row[2] },
                          qc.cohort_snapshot, sites, label, classify)
                }
        } else {
            cohort_input = cohort_rows
                .map { rows ->
                    tuple(params.cohort_name,
                          rows.findAll { row -> row[0] == 'extract' }.collectMany { row -> row[2] }, [],
                          rows.findAll { row -> row[0] == 'family' }.collectMany { row -> row[2] },
                          qc.cohort_snapshot, sites, label, classify)
                }
        }

        SAMPLEQC_COHORT(cohort_input)
        cohort_tables_output = SAMPLEQC_COHORT.out.tables
    } else {
        cohort_tables_output = channel.empty()
    }

    emit:
    extracts = new_extracts
    family_tables = new_family_tables
    cohort_tables = cohort_tables_output
}

// The samples, sorted, in the fewest blocks of at most size, of near-equal sizes; one block
// when they fit in one relate
def sampleqcBlocks(samples, size) {
    def sorted = (samples as List).sort()
    def n = Math.max(1, Math.ceil(sorted.size() / size) as int)
    def per = Math.ceil(sorted.size() / n) as int
    return n == 1 ? [sorted] : sorted.collate(per)
}

// The task of each pair of blocks, a before b: none for one block. The pairs within block k are
// kept by the task (k, k + 1), and those within the last block by the task (n - 2, n - 1), so
// that every pair of the cohort is kept once without a task per block
def sampleqcBlockPairs(n) {
    if (n < 2) {
        return []
    }
    return (0..<n).collectMany { a ->
        ((a + 1)..<n).collect { b ->
            [id: String.format('%03d_%03d', a, b), a: a, b: b, within_a: b == a + 1,
             within_b: a == n - 2 && b == n - 1, seed: a * n + b + 1]
        }
    }
}

// Read from their sharded paths, never globbed
def sampleqcExtractFile(barcode) {
    return file("${Sharding.getSampleDir(params.data, barcode)}/qc/somalier/${barcode}.${params.sampleqc_label}.somalier")
}

def sampleqcCoverageFile(barcode) {
    return file("${Sharding.getSampleDir(params.data, barcode)}/coverage/${barcode}.cov_b${params.cnv_cov_bin}q${params.cnv_cov_mapq}.json")
}

def sampleqcFamilyTables(fid) {
    def prefix = "${Sharding.getFamilyDir(params.data, fid)}/qc/${fid}.${params.sampleqc_label}"
    return ['samples', 'pairs', 'flags'].collect { kind -> file("${prefix}.${kind}.tsv") }
}

// A grouped family's files of one kind, from the kinds and payloads groupTuple collected; the
// family BCF's payload is the pair of the BCF and its index
def sampleqcFilesOf(kinds, payloads, kind) {
    return [kinds, payloads].transpose()
        .findAll { pair -> pair[0] == kind }
        .collectMany { pair -> pair[1] instanceof List ? pair[1] : [pair[1]] }
}

// The IDs of one kind among the cohort's [kind, id, files] rows
def sampleqcIdsOf(rows, kind) {
    return rows.findAll { row -> row[0] == kind }.collect { row -> row[1] } as Set
}
