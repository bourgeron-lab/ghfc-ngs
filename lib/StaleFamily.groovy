/**
 * The rules behind --clean_stale_families: which files a family's joint call owns, and whether
 * a drifted family can actually be re-called from what is on disk and from the steps requested.
 *
 * Deliberately free of any Nextflow dependency - no `log`, no `params`, no `file()` - so that
 * every rule in here can be exercised with a plain `groovy -cp lib` script. That matters more
 * for this class than for any other in the repo: it is the only code in the pipeline that
 * decides what to destroy, and the caller in main.nf does the destroying.
 *
 * See the STALE FAMILY OUTPUTS handling in main.nf for how these lists are used.
 */
class StaleFamily {

    /**
     * Every published file a family owns that is derived from its joint call, in the order a
     * human wants to read them.
     *
     * Enumerated rather than globbed, on purpose: a glob over the family directory would also
     * catch files this pipeline never wrote, and the whole safety argument for deleting
     * anything is that we only remove what we know how to rebuild.
     *
     * Eight groups are deliberately absent:
     *
     *  - `ancestry/` - it self-heals. A member with no gVCF has no panel BCF either, so it is
     *    already in the plan's ancestry `need_extract`, which forces `need_family_merge` and
     *    `need_family_score` for the family; and ANCESTRY refuses to publish a family panel
     *    built from part of a family. Deleting these would be pure loss.
     *  - `roh/` - it self-heals the same way: the plan re-calls ROH for every family whose
     *    ancestry panel or labels are rebuilt, and ROH is only ever called on a whole-family
     *    panel.
     *  - `str/expansionhunter/` - it does not come from the joint call. Its family files are
     *    rebuilt whenever a member is called, and a member missing from them is one with no
     *    CRAM, which gets called, and its family rebuilt, as soon as it has one.
     *  - `mei/megane/` - the same holds for the MEI files: the family joint call is MEGAnE's,
     *    from the members' own MEGAnE calls, not the variant joint call.
     *  - `qc/` - the sample QC tables. They do not come from the joint call either, and they
     *    are redone whenever the family's inputs snapshot changes (InputsSnapshot), which a
     *    member added or removed always does. The genome QC variants table beside them comes
     *    from the joint call, but the plan redoes it whenever the family's BCF is called in the
     *    run or is newer than it, and whenever its snapshot changes.
     *  - `upd/` - the UPD tables. They do come from the joint call, but the plan redoes them
     *    whenever the family's BCF is called in the run, and whenever their inputs snapshot,
     *    which lists the members the BCF holds, changes.
     *  - `denovo/` - the de novo tables. As for `upd/`, the plan redoes them whenever the
     *    family's BCF or Wombat table is made in the run or is newer than them, and whenever
     *    their inputs snapshot, which lists the family's members, changes.
     *  - `*.dnm.*` - left by DNM_EXTRACTION, since removed, so nothing would regenerate
     *    them. A file left stale is recoverable; a file deleted that nothing rebuilds is not.
     *  - `extractor/` - the plan does no completeness check for it, so deleting would not
     *    cause a rebuild either.
     *
     * The annotation group is listed in full rather than just its final BCF because ANNOTATION
     * re-checks each of its stages independently: leaving `rare.vcf.gz` in place would have VEP
     * rebuilt from the stale call set, which is the exact bug this is meant to fix.
     */
    static List<String> familyOutputs(String data, String fid, String vepConfigName,
                                      List<String> wombatConfigNames, boolean includeWisecondorx,
                                      String splitLabel = '') {
        def fam_dir = Sharding.getFamilyDir(data, fid)
        def rare = SplitLabel.rareStem(splitLabel)
        def common = SplitLabel.commonStem(splitLabel)
        def common_gt = SplitLabel.commonGtStem(splitLabel)
        def vcfs = "${fam_dir}/vcfs"
        def paths = []

        // deepvariant_family - the three files whose presence reads as "this family is called"
        paths << "${vcfs}/${fid}.norm.bcf".toString()
        paths << "${vcfs}/${fid}.norm.bcf.csi".toString()
        paths << "${fam_dir}/${fid}.pedigree.tsv".toString()

        // annotation - all ten gate files, plus the gnomAD intermediate if it was left behind
        paths << "${vcfs}/${fid}.${rare}.vcf.gz".toString()
        paths << "${vcfs}/${fid}.${rare}.vcf.gz.tbi".toString()
        paths << "${vcfs}/${fid}.${common}.bcf".toString()
        paths << "${vcfs}/${fid}.${common}.bcf.csi".toString()
        paths << "${vcfs}/${fid}.${common_gt}.bcf".toString()
        paths << "${vcfs}/${fid}.${common_gt}.bcf.csi".toString()
        paths << "${vcfs}/${fid}.${rare}.${vepConfigName}.vcf.gz".toString()
        paths << "${vcfs}/${fid}.${rare}.${vepConfigName}.vcf.gz.tbi".toString()
        paths << "${vcfs}/${fid}.${rare}.${vepConfigName}.annotated.bcf".toString()
        paths << "${vcfs}/${fid}.${rare}.${vepConfigName}.annotated.bcf.csi".toString()
        paths << "${vcfs}/${fid}.gnomad.bcf".toString()
        paths << "${vcfs}/${fid}.gnomad.bcf.csi".toString()

        // wombat - the parquet, and one results TSV per configured wombat config
        paths << "${fam_dir}/wombat/${fid}.${rare}.${vepConfigName}.annotated.parquet".toString()
        configNames(wombatConfigNames).each { cfg ->
            paths << "${fam_dir}/wombat/${fid}.${rare}.${vepConfigName}.annotated.${cfg}.tsv".toString()
            paths << "${fam_dir}/wombat/inputs/${fid}.${rare}.${vepConfigName}.annotated.${cfg}.inputs.tsv".toString()
        }

        // wisecondorx - membership-dependent like the rest, but only when the step is in play
        if (includeWisecondorx) {
            paths << "${fam_dir}/svs/wisecondorx/${fid}_aberrations.bed".toString()
            paths << "${fam_dir}/svs/wisecondorx/${fid}_aberrations.annotated.bed".toString()
        }

        return paths
    }

    /**
     * The cohort-level merges that a family clean makes stale.
     *
     * The plan merges each of them again whenever a family feeding it is rebuilt in the same
     * run, so a clean whose run goes through needs no help. They are deleted anyway because
     * that is the only signal the plan reads: a run that stops between rebuilding the family
     * and the merge - or that rebuilds the family without the merge's step - would leave the
     * old merge in place, looking current, and no later run would see a reason to redo it.
     * A missing merge is always redone.
     *
     * Grouped by the steps a run needs to rebuild them, as [steps: [...], paths: [...]]: a group
     * is only safe to delete when every one of its steps is requested.
     *
     * The cohort *ancestry*, *roh*, *expansionhunter* and *mei* files are not here, as their family
     * files are not in familyOutputs: those rebuild themselves without a clean, and the run
     * that rebuilds them merges the cohort again.
     */
    static List<Map> cohortOutputs(String data, String cohortName, String vepConfigName,
                                   List<String> wombatConfigNames, boolean includeWisecondorx,
                                   String splitLabel = '') {
        def cohort_dir = "${data}/cohorts/${cohortName}"

        def common = []
        common << "${cohort_dir}/vcfs/${cohortName}.${SplitLabel.commonGtStem(splitLabel)}.bcf".toString()
        common << "${cohort_dir}/vcfs/${cohortName}.${SplitLabel.commonGtStem(splitLabel)}.bcf.csi".toString()

        // Each cohort table with its Parquet copy, so a clean never leaves a copy of a deleted table
        def wombat = configNames(wombatConfigNames).collectMany { cfg ->
            def base = "${cohort_dir}/wombat/${cohortName}.${SplitLabel.rareStem(splitLabel)}.${vepConfigName}.annotated.${cfg}.results"
            ["${base}.tsv".toString(), "${base}.parquet".toString()]
        }

        def groups = [[steps: ['annotation', 'snvs_cohort'], paths: common]]
        if (wombat) groups << [steps: ['annotation', 'wombat', 'wombat_cohort'], paths: wombat]
        // Rebuilt from the family BEDs familyOutputs deletes, by the wisecondorx step alone
        if (includeWisecondorx) {
            groups << [steps: ['wisecondorx'],
                       paths: ["${cohort_dir}/svs/wisecondorx/${cohortName}_aberrations.bed".toString(),
                               "${cohort_dir}/svs/wisecondorx/${cohortName}_aberrations.parquet".toString()]]
        }
        return groups
    }

    /**
     * How a called family's joint call differs from its pedigree, or null when it does not.
     *
     * inBcf is the samples the family's norm.bcf holds (BcfHeader), or null when its header could
     * not be read. Then the call's members are inferred, as they were before the header was read,
     * from which members have a gVCF: that sees a member added with no gVCF, and nothing else.
     *
     *  - missing: the members the call lacks, sorted;
     *  - without_gvcf: those of them that have no gVCF, so need calling before the family can be;
     *  - extra: the samples the call holds that the pedigree no longer puts in this family -
     *    removed from it, moved to another, or replaced by another sample.
     *
     * A dummy member is never in a call, and is not among the members given here.
     */
    static Map drift(Collection members, Collection inBcf, Closure<Boolean> hasGvcf) {
        def member_list = (members ?: []) as List
        def missing = inBcf == null
            ? member_list.findAll { barcode -> !hasGvcf(barcode) }
            : member_list.findAll { barcode -> !(barcode in inBcf) }
        def member_set = member_list as Set
        def extra = inBcf == null ? [] : inBcf.findAll { sample -> !(sample in member_set) }
        if (!missing && !extra) {
            return null
        }
        missing = missing.sort()
        return [members     : member_list.size(),
                missing     : missing,
                without_gvcf: missing.findAll { barcode -> !hasGvcf(barcode) },
                extra       : extra.sort()]
    }

    /** One line saying how a family's call differs from its pedigree, for the run's summary. */
    static String describe(Map drift) {
        def parts = []
        def without_gvcf = drift.without_gvcf ?: []
        def with_gvcf = (drift.missing ?: []).findAll { barcode -> !(barcode in without_gvcf) }
        if (without_gvcf) {
            parts << "${without_gvcf.size()} of ${drift.members} members have no gVCF (${without_gvcf.join(', ')})".toString()
        }
        if (with_gvcf) {
            parts << "the call lacks ${with_gvcf.join(', ')}, which ${with_gvcf.size() == 1 ? 'has' : 'have'} a gVCF".toString()
        }
        if (drift.extra) {
            parts << "the call holds ${drift.extra.join(', ')}, no longer in this family in the pedigree".toString()
        }
        return parts.join('; ')
    }

    /**
     * Can this family's missing members actually be re-called?
     *
     * Deleting a family's outputs when the answer is no leaves the cohort strictly worse off
     * than the warning it replaces: the call set is gone, nothing schedules the missing member,
     * and the run aborts in validateStepsAvailability having already destroyed the evidence.
     *
     * Two independent halves. The data half asks whether each missing member can reach a gVCF:
     * one that already has a CRAM only needs variant calling, one without needs an alignment
     * input to resolve. The steps half asks whether this run was even asked to do that work -
     * a family the requested steps cannot rebuild is a guaranteed own-goal.
     *
     * missing is the members with no gVCF (drift's without_gvcf). A member the call lacks that
     * has a gVCF, and a sample the call should not hold, need only the family re-called.
     *
     * Returns [recoverable: boolean, reasons: List<String>, needs_alignment: List<String>].
     */
    static Map recovery(Collection missing, Set haveCram, Set resolvable, Map indexMissing,
                        Collection steps) {
        def reasons = []
        def needs_alignment = []

        (missing ?: []).each { barcode ->
            if (haveCram?.contains(barcode)) {
                // A CRAM but no gVCF: variant calling alone gets this member back
                return
            }
            needs_alignment << barcode
            if (resolvable?.contains(barcode)) {
                return
            }
            // The data is there but unusable is a different problem with a different fix, so
            // it gets its own sentence rather than being folded into "no input data"
            def unindexed = indexMissing?.get(barcode)
            reasons << (unindexed
                ? "input CRAM present but unindexed for ${barcode}: ${unindexed.path} - run 'samtools index' on it".toString()
                : "no input data on disk for ${barcode}".toString())
        }

        def requested = (steps ?: []) as Set
        if (!requested.contains('deepvariant_family')) {
            reasons << "the deepvariant_family step was not requested, so the family could not be re-called".toString()
        }
        if (missing && !requested.contains('deepvariant_sample')) {
            reasons << "the deepvariant_sample step was not requested, so the missing members could not be called".toString()
        }
        if (needs_alignment && !requested.contains('alignment')) {
            reasons << "the alignment step was not requested, but ${needs_alignment.join(', ')} would need aligning".toString()
        }

        return [recoverable: reasons.isEmpty(), reasons: reasons, needs_alignment: needs_alignment]
    }

    /** Wombat config file names minus their YAML suffix, the same way the plan derives them. */
    static List<String> configNames(List<String> wombatConfigNames) {
        if (!wombatConfigNames) return []
        return wombatConfigNames.collect { it?.toString()?.replaceAll(/\.ya?ml$/, '') }.findAll { it }
    }

    /**
     * The state record's stale_families block: the families with stale outputs once any clean
     * has run, so a tool can tell before the next run whether --clean_stale_families or
     * --clean_ploidy_stale_families has anything to do.
     *
     *  - pedigree: the plan's pedigree_drift (STALE FAMILY OUTPUTS);
     *  - ploidy: its ploidy_stale (PLOIDY-STALE FAMILY OUTPUTS), null when the run did not look,
     *    which it does only with deepvariant_family in steps.
     *
     * Each is [count, families: the first `cap` by ID, truncated: true only when capped]: nearly
     * every family of a cohort can be ploidy-stale.
     */
    static Map stateRecord(Map pedigreeDrift, Map ploidyStale, int cap = 50) {
        def entry = { Map stale ->
            def ids = ((stale ?: [:]).keySet().collect { it.toString() }).sort()
            def out = [count: ids.size(), families: ids.take(cap)]
            if (ids.size() > cap) out.truncated = true
            return out
        }
        return [pedigree: entry(pedigreeDrift), ploidy: ploidyStale == null ? null : entry(ploidyStale)]
    }
}
