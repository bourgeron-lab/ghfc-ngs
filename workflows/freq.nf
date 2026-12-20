/*
 * Cohort frequency Workflow
 * Makes each sample's callable mask from its gVCF, each family's share - its counts at its rare
 * variants and the masks its counted members bring - and the next version of the cohort's
 * accumulators: counts and AN arrays, updated from the current version by what changed
 * (documentation/freq_step_plan.md).
 *
 * A mask is made when it is missing, older than its gVCF, or the gVCF is made in this run. A
 * family's share is rebuilt when its inputs snapshot - its pedigree rows, who is counted and why,
 * each member's ploidy and founder status, the rare split's name - is not the one on disk, or when
 * its rare split or a counted member's mask is made in this run or is newer than the share. The
 * cohort's accumulators get a new version when a share changes, a family comes or goes, there is
 * no current version, or freq_rebuild is set. Each cohort Wombat table gets a copy with the
 * frequencies of the current version, remade when either changes.
 */

// Include modules
include { FREQ_MASK } from '../modules/freq/freq_mask'
include { FREQ_FAMILY } from '../modules/freq/freq_family'
include { FREQ_COHORT } from '../modules/freq/freq_cohort'
include { FREQ_WOMBAT } from '../modules/freq/freq_wombat'

workflow FREQ {

    take:
    gvcfs             // channel: [barcode, gvcf, tbi] - existing and newly called gVCFs
    new_rare          // channel: [fid, vcf, tbi] - rare splits made in this run
    new_wombat        // channel: [cohort, wombat config, output name, tsv] - cohort Wombat tables made in this run
    fq                // map: the plan's freq entry; see createAnalysisPlan

    main:

    def label = params.freq_label
    // Staged as a process input rather than referenced through projectDir: the pipeline
    // directory is not mounted inside the task container.
    def tables_script = file("${projectDir}/modules/freq/scripts/freq_tables", checkIfExists: true)

    // =====================================================================
    // Step 1: Each sample's mask
    // =====================================================================
    FREQ_MASK(
        gvcfs
            .filter { barcode, _gvcf, _tbi -> barcode in fq.mask_needed }
            .unique { barcode, _gvcf, _tbi -> barcode }
            .map { barcode, gvcf, tbi -> tuple(barcode, gvcf, tbi, tables_script) }
    )
    new_masks = FREQ_MASK.out.mask

    // =====================================================================
    // Step 2: Each family's share
    // =====================================================================
    if (fq.need_family) {
        // The rare split and one mask per counted member, each on disk or made in this run
        def expected = [:]
        def from_disk = []
        fq.need_family.each { fid ->
            def counted = fq.counted[fid]
            expected[fid] = 1 + counted.size()
            if (!(fid in fq.rare_from_run)) {
                from_disk << tuple(fid, 'vcf', freqRareVcf(fid))
            }
            counted.findAll { member -> !(member.sample in fq.mask_needed) }.each { member ->
                from_disk << tuple(fid, 'mask', freqMask(member.sample))
            }
        }

        family_items = channel.fromList(from_disk)
            .mix(new_rare
                .filter { fid, _vcf, _tbi -> fid in fq.need_family && fid in fq.rare_from_run }
                .unique { fid, _vcf, _tbi -> fid }
                .map { fid, vcf, tbi -> tuple(fid, 'vcf', [vcf, tbi]) })
            .mix(new_masks
                .flatMap { barcode, bed, tbi ->
                    (fq.mask_families[barcode] ?: []).findAll { fid -> fid in fq.need_family }
                        .collect { fid -> tuple(fid, 'mask', [bed, tbi]) }
                })

        // Keyed with the family's expected count, so a family starts as soon as its last input
        // is made. remainder keeps one that never fills up, so that the check below names it.
        family_input = family_items
            .map { fid, kind, payload -> tuple(groupKey(fid, expected[fid]), kind, payload) }
            .groupTuple(by: 0, remainder: true)
            .filter { fid, kinds, _payloads ->
                def key = fid.toString()
                if (kinds.size() != expected[key]) {
                    log.warn "Skipping the frequency share of ${key}: ${kinds.size()} of its ${expected[key]} inputs were made"
                    return false
                }
                return true
            }
            .map { fid, kinds, payloads ->
                def key = fid.toString()
                tuple(key, freqFilesOf(kinds, payloads, 'vcf'), freqFilesOf(kinds, payloads, 'mask'),
                      freqMembersTsv(fq.counted[key]), fq.snapshots[key], label, tables_script)
            }
        FREQ_FAMILY(family_input)
        new_shares = FREQ_FAMILY.out.share
    } else {
        new_shares = channel.empty()
    }

    // =====================================================================
    // Step 3: The cohort's accumulators
    // =====================================================================
    if (fq.need_cohort) {
        def current = fq.share_families as Set
        def share_tsvs = current.collect { fid -> "${fid}.${label}.share.tsv".toString() }.sort()
        def previous = fq.previous ? [file(fq.previous)] : []
        def ref_fai = file("${params.ref}.fai")
        // Masks: every current counted member's and every member of the current version's, on
        // disk or made in this run; staged once each
        def disk_masks = fq.cohort_masks.findAll { barcode -> !(barcode in fq.mask_needed) }
            .collectMany { barcode -> freqMask(barcode) }

        // Concat, then a single collect, so the accumulators wait for this run's own shares and
        // masks. Never publish a version built from part of the cohort.
        cohort_input = new_shares
            .map { fid, share_tsv, counts, _inputs -> tuple('share', fid, [share_tsv] + (counts instanceof List ? counts : [counts])) }
            .concat(channel.fromList((current - fq.need_family).collect { fid ->
                tuple('share', fid, fq.share_files[fid].collect { path -> file(path) }) }))
            .concat(new_masks
                .filter { barcode, _bed, _tbi -> barcode in fq.cohort_masks }
                .map { barcode, bed, tbi -> tuple('mask', barcode, [bed, tbi]) })
            .toList()
            .filter { rows ->
                def shares = rows.findAll { row -> row[0] == 'share' }.collect { row -> row[1] } as Set
                def missing = current - shares
                if (missing) {
                    log.warn "Skipping the cohort's frequency accumulators: no share for ${missing.sort().take(20).join(', ')}${missing.size() > 20 ? ' and others' : ''}"
                    return false
                }
                return true
            }
            .map { rows ->
                def files = rows.findAll { row -> row[0] == 'share' }.collectMany { row -> row[2] } +
                    fq.old_share_files.collect { path -> file(path) }
                def masks = rows.findAll { row -> row[0] == 'mask' }.collectMany { row -> row[2] } + disk_masks
                tuple(params.cohort_name, fq.next_version, previous, files.unique { f -> f.name },
                      masks.unique { f -> f.name }, share_tsvs, ref_fai, params.freq_rebuild ? true : false,
                      label, fq.policy, tables_script)
            }

        FREQ_COHORT(cohort_input)
        cohort_output = FREQ_COHORT.out.version
    } else {
        cohort_output = channel.empty()
    }

    // =====================================================================
    // Step 4: The cohort Wombat tables with the frequencies
    // =====================================================================
    if (fq.wombat_needed) {
        // Each table from disk, or from this run's cohort merge
        def from_disk = fq.wombat_needed.findAll { config -> fq.wombat_tables[config] }
            .collect { config -> tuple(config, file(fq.wombat_tables[config])) }
        wombat_tables = channel.fromList(from_disk)
            .mix(new_wombat
                .filter { _cohort, config, output_name, _tsv -> config in fq.wombat_needed && !fq.wombat_tables[config] && output_name == 'results' }
                .map { _cohort, config, _output_name, tsv -> tuple(config, tsv) })
        // The version: this run's, or the current one on disk
        // The version directory, staged whole: wombat freq reads sites.parquet, an/, counts.parquet
        // and freq.json
        if (fq.need_cohort) {
            wombat_version = cohort_output.map { _cohort, dir -> dir }
        } else {
            wombat_version = channel.value(file(fq.previous))
        }
        FREQ_WOMBAT(wombat_tables
            .combine(wombat_version)
            .map { config, table, version_dir -> tuple(params.cohort_name, config, table, version_dir, label) })
        wombat_output = FREQ_WOMBAT.out.table
    } else {
        wombat_output = channel.empty()
    }

    emit:
    masks = new_masks
    shares = new_shares
    cohort = cohort_output
    wombat = wombat_output
}

// Read from their sharded paths, never globbed
def freqRareVcf(fid) {
    def vcf = file("${Sharding.getFamilyDir(params.data, fid)}/vcfs/${fid}.${SplitLabel.rare(params)}.vcf.gz")
    return [vcf, file("${vcf}.tbi")]
}

def freqMask(barcode) {
    def mask = file("${Sharding.getSampleDir(params.data, barcode)}/deepvariant/${barcode}.callable_gq20dp10.bed.gz")
    return [mask, file("${mask}.tbi")]
}

// A grouped family's files of one kind; every payload is a pair of files
def freqFilesOf(kinds, payloads, kind) {
    return [kinds, payloads].transpose()
        .findAll { pair -> pair[0] == kind }
        .collectMany { pair -> pair[1] instanceof List ? pair[1] : [pair[1]] }
}

// The members table freq_tables family reads: sample, mask file, chrX ploidy outside and inside
// the PARs, founder, and the raw ancestry and platform labels that give the strata
def freqMembersTsv(counted) {
    return (['sample\tmask\tpx\tppar\tfounder\tancestry\tplatform'] + counted.collect { member ->
        "${member.sample}\t${member.sample}.callable_gq20dp10.bed.gz\t${member.px}\t${member.ppar}\t${member.founder ? 1 : 0}\t${member.ancestry}\t${member.platform}".toString()
    }).join('\n') + '\n'
}
