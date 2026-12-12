/*
 * MEI Workflow
 * Calls mobile element insertions, and absent reference elements, in each sample's CRAM with MEGAnE
 * Joint-calls each family's members, and tabulates each child's insertions against its parents
 * Chains the cohort's Alu, L1 and SVA insertions into loci with their carrier frequency, and ranks
 * every PASS insertion against the cohort, gnomAD-SV and the gencode transcripts, with its child's
 * transmission (what a gene is worth is left to genetics-viz)
 * Joint-calls a family again when its inputs snapshot - who its members' parents are - is not
 * the one beside its transmission table
 * Leaves out a sample whose library is too chimeric (mei_max_diff_chrom_share): the plan does
 * not count it among the calls, so neither its family nor the cohort waits for it
 *
 * Skips processing if output files already exist - only runs necessary modules
 */

// Include modules
include { MEI_CALL } from '../modules/mei/mei_call'
include { MEI_FAMILY } from '../modules/mei/mei_family'
include { MEI_COHORT } from '../modules/mei/mei_cohort'

workflow MEI {

    take:
    cram_files         // channel: [barcode, cram, crai] - existing and newly aligned CRAMs
    family_members     // map: [barcode: fid]
    pedigree_file      // string: path to the cohort pedigree
    need_call          // collection: samples that need a MEGAnE call
    existing_calls     // collection: samples whose call is already on disk
    need_family        // collection: families whose VCF must be (re)built
    existing_families  // collection: families whose VCF and transmission table are already on disk
    family_snapshots   // map: [fid: text] - each family's inputs snapshot
    need_cohort_merge  // boolean: whether the cohort files must be (re)built
    cohort_snapshot    // string: the cohort files' inputs snapshot, naming the samples left out
    gtf                // string: the gencode GTF

    main:

    def label = params.mei_label
    def ref = file(params.ref)
    def ref_fai = file("${params.ref}.fai")
    def kmer_mk = file(params.mei_kmer)
    def kmer_mi = file(Mei.kmerIndex(params.mei_kmer.toString()))

    // Staged as process inputs rather than referenced through projectDir: the pipeline
    // directory is not mounted inside the task container.
    def cohort_score = file("${projectDir}/modules/mei/scripts/mei_cohort_score", checkIfExists: true)
    def transmission_script = file("${projectDir}/modules/mei/scripts/mei_family_transmission", checkIfExists: true)
    def mask = file("${projectDir}/modules/mei/resources/GRCh38.mei_mask.bed", checkIfExists: true)
    def known = file("${projectDir}/modules/mei/resources/GRCh38.clinvar_pathogenic_mei.bed", checkIfExists: true)
    def longread = file("${projectDir}/modules/mei/resources/GRCh38.longread_mei.tsv", checkIfExists: true)
    def tails = file("${projectDir}/modules/mei/resources/megane_dfam32_polya_tails.tsv", checkIfExists: true)

    // A family's VCF holds every member that has, or gets in this run, a call; a member with
    // neither a call nor a CRAM is left out of it, as the plan already warned
    def expected_members = [:]
    family_members.each { barcode, fid ->
        if (fid in need_family && (barcode in need_call || barcode in existing_calls)) {
            expected_members.get(fid, []) << barcode
        }
    }

    // The cohort files hold every sample that has a call
    def expected_samples = [] as Set
    expected_samples.addAll(need_call)
    expected_samples.addAll(existing_calls)

    // ... and the transmission table of every family that has, or gets in this run, one. Built
    // as expected_samples is: Nextflow 24 refuses need_family in a def's initialiser further down.
    def expected_families = [] as Set
    existing_families.each { fid -> expected_families.add(fid.toString()) }
    need_family.each { fid -> expected_families.add(fid.toString()) }

    // =====================================================================
    // Step 1: Call each sample
    // =====================================================================
    MEI_CALL(
        cram_files
            .filter { barcode, _cram, _crai -> barcode in need_call }
            .unique { barcode, _cram, _crai -> barcode }
            .map { barcode, cram, crai -> tuple(barcode, cram, crai, ref, ref_fai, kmer_mk, kmer_mi, label) }
    )
    // A sample's MEI_CALL files that the family and cohort steps read, in Mei.CALL_SUFFIXES order
    new_calls = MEI_CALL.out.calls
        .map { barcode, files -> tuple(barcode, meiOrderFiles(barcode, label, files)) }

    // =====================================================================
    // Step 2: Joint-call each family
    // =====================================================================
    if (need_family) {
        // Members called in an earlier run
        existing_member_vcfs = channel.fromList(
            expected_members.collectMany { _fid, barcodes ->
                barcodes.findAll { barcode -> barcode in existing_calls }.collect { barcode ->
                    tuple(barcode, meiPublishedFiles(barcode, label))
                }
            })

        // Keyed with the family's expected size, so a family starts as soon as its last member
        // is called rather than when every sample of the cohort is. remainder keeps a family
        // that never fills up, so that the check below can name it instead of it vanishing.
        family_inputs = new_calls
            .mix(existing_member_vcfs)
            .filter { barcode, _files -> family_members[barcode] in need_family }
            .map { barcode, files ->
                def fid = family_members[barcode]
                tuple(groupKey(fid, expected_members[fid].size()), barcode, files)
            }
            .groupTuple(by: 0, remainder: true)
            .filter { fid, barcodes, _files ->
                // Never publish a family VCF built from part of the family
                def missing = expected_members[fid.toString()] - barcodes
                if (missing) {
                    log.warn "Skipping MEI family joint calling of ${fid}: no call for ${missing.join(', ')}"
                    return false
                }
                return true
            }
            .map { fid, _barcodes, files ->
                tuple(fid.toString(), files.flatten(), file(pedigree_file), family_snapshots[fid.toString()],
                      ref, ref_fai, mask, label, transmission_script)
            }

        MEI_FAMILY(family_inputs)
        new_family_vcfs = MEI_FAMILY.out.vcfs
        new_family_transmission = MEI_FAMILY.out.transmission
    } else {
        new_family_vcfs = channel.empty()
        new_family_transmission = channel.empty()
    }

    // =====================================================================
    // Step 3: Score the cohort
    // =====================================================================
    if (need_cohort_merge) {
        // Samples not called in this run contribute the calls they already have
        existing_sample_vcfs = channel.fromList(
            existing_calls.collect { barcode -> tuple(barcode, meiPublishedFiles(barcode, label)) })

        // Concat, then a single collect, so the scoring waits for this run's own calls. Never
        // publish cohort files built from part of the cohort: a sample whose call failed
        // blocks the cohort rather than dropping out of its frequencies unnoticed.
        cohort_calls = new_calls
            .concat(existing_sample_vcfs)
            .unique { barcode, _files -> barcode }
            .toList()
            .filter { rows ->
                def missing = expected_samples - (rows.collect { barcode, _files -> barcode } as Set)
                if (missing) {
                    log.warn "Skipping MEI cohort scoring: no call for ${missing.sort().take(20).join(', ')}${missing.size() > 20 ? ' and others' : ''}"
                    return false
                }
                return !rows.isEmpty()
            }

        // The families' transmission tables, joined onto their children's insertions: this
        // run's, and those of the families not joint-called again. A family whose table is
        // missing blocks the cohort as a missing call does.
        existing_transmission = channel.fromList(
            existing_families.findAll { fid -> !(fid in need_family) }.collect { fid ->
                tuple(fid.toString(), file(meiFamilyTransmission(fid, label)))
            })
        cohort_transmission = new_family_transmission
            .map { fid, table, _inputs -> tuple(fid.toString(), table) }
            .concat(existing_transmission)
            .unique { fid, _table -> fid }
            .toList()
            .filter { rows ->
                def missing = expected_families - (rows.collect { fid, _table -> fid } as Set)
                if (missing) {
                    log.warn "Skipping MEI cohort scoring: no transmission table for ${missing.sort().take(20).join(', ')}${missing.size() > 20 ? ' and others' : ''}"
                    return false
                }
                return true
            }

        // Each list wrapped, so that combine pairs the two lists rather than flattening them
        cohort_input = cohort_calls
            .map { rows -> [rows] }
            .combine(cohort_transmission.map { rows -> [rows] })
            .map { rows, tables ->
                // The scoring reads the insertion VCFs only: the first of a sample's files
                tuple(params.cohort_name,
                      rows.collect { _barcode, files -> files[0] },
                      tables.collect { _fid, table -> table },
                      cohort_snapshot,
                      file(params.mei_gnomad_sv),
                      file(gtf),
                      mask, known, longread, tails,
                      label, cohort_score)
            }

        MEI_COHORT(cohort_input)
        cohort_tables_output = MEI_COHORT.out.tables
    } else {
        cohort_tables_output = channel.empty()
    }

    emit:
    sample_calls = MEI_CALL.out.calls
    family_vcfs = new_family_vcfs
    family_transmission = new_family_transmission
    cohort_tables = cohort_tables_output
}

// A sample's published files, read from its sharded path, never globbed. Functions rather
// than closures in the workflow, which the strict syntax parser does not let be called by name.
def meiPublishedFiles(barcode, label) {
    def prefix = "${Sharding.getSampleDir(params.data, barcode)}/mei/megane/${barcode}.${label}"
    return Mei.CALL_SUFFIXES.collect { suffix -> file("${prefix}.${suffix}") }
}

// A family's published transmission table
def meiFamilyTransmission(fid, label) {
    return "${Sharding.getFamilyDir(params.data, fid)}/mei/megane/${fid}.${label}.transmission.tsv".toString()
}

// The same files from this run's MEI_CALL outputs, in the same order
def meiOrderFiles(barcode, label, files) {
    def by_name = files.collectEntries { f -> [f.name, f] }
    return Mei.CALL_SUFFIXES.collect { suffix -> by_name["${barcode}.${label}.${suffix}".toString()] }
}

