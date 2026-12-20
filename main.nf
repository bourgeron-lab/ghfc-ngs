#!/usr/bin/env nextflow

/*
========================================================================================
    GHFC WGS Family-based Variant Calling Pipeline
========================================================================================
    Github : https://github.com/your-repo/ghfc-ngs
----------------------------------------------------------------------------------------
*/

nextflow.enable.dsl = 2

// Include workflows
include { ALIGNMENT } from './workflows/alignment'
include { DEEPVARIANT_SAMPLE } from './workflows/deepvariant_sample'
include { DEEPVARIANT_SEX_RECALL } from './workflows/deepvariant_sex_recall'
include { DEEPVARIANT_FAMILY } from './workflows/deepvariant_family'
include { ANNOTATION } from './workflows/annotation'
include { SNVS_COHORT } from './workflows/snvs_cohort'
include { WOMBAT_COHORT } from './workflows/wombat_cohort'
include { WISECONDORX } from './workflows/wisecondorx'
include { WOMBAT } from './workflows/wombat'
include { EXTRACTOR } from './workflows/extractor'
include { ANCESTRY } from './workflows/ancestry'
include { ROH } from './workflows/roh'
include { EXPANSIONHUNTER } from './workflows/expansionhunter'
include { MEI } from './workflows/mei'
include { CNV_COVERAGE } from './workflows/cnv_coverage'
include { CNV_COVERAGE_CORRECTED } from './workflows/cnv_coverage_corrected'
include { CNV_PANEL } from './workflows/cnv_panel'
include { CNV_PANEL as CNV_PANEL_CORRECTED } from './workflows/cnv_panel'
include { SVENGERS } from './workflows/svengers'
include { FREQ } from './workflows/freq'
include { SAMPLEQC } from './workflows/sampleqc'
include { UPD } from './workflows/upd'
include { DENOVO } from './workflows/denovo'
include { GENOMEQC } from './workflows/genomeqc'
include { MITO } from './workflows/mito'

/*
========================================================================================
    COHORT RUN STATE
========================================================================================
    Everything that writes .ghfc-ngs.state.json, the per-cohort record of when this cohort
    was last run, whether it finished, which pedigree and parameters produced its outputs,
    and how complete each step is. See COHORT_STATE.md for the schema.

    The mechanics (checksums, atomic write, history, the per-step record) live in
    lib/CohortState.groovy, which has no Nextflow dependency and is unit testable on its own.
    What a "step" is, and all logging, stays here.
*/

// What the run has learnt so far is kept in RunContext.state (lib/RunContext.groovy), where
// the workflow, these functions and the completion handler all see the same one.

// The cohort directory holds this cohort's params file, its pedigree and its outputs, so it
// is also where its state file belongs. Null when we cannot know it - params.cohort_name has
// no default in nextflow.config, and writing to .../cohorts/null/ would be worse than nothing.
def cohortStateDir() {
    if (!params.data || !params.cohort_name) return null
    return java.nio.file.Paths.get("${params.data}/cohorts/${params.cohort_name}")
}

// The -params-file path is not exposed on the workflow object in any Nextflow version, so the
// command line is the only place it can be recovered from.
def resolveParamsFilePath() {
    def matcher = (workflow.commandLine =~ /-params-file\s+(?:'([^']+)'|"([^"]+)"|(\S+))/)
    return matcher.find() ? (matcher.group(1) ?: matcher.group(2) ?: matcher.group(3)) : null
}

// workflow.start is an OffsetDateTime on Nextflow >= 22.04 and a java.util.Date before it.
// Both are written as ISO-8601 so a consumer never has to care which one produced the file.
def isoTimestamp(value) {
    if (value == null) return null
    if (value instanceof Date) return value.format("yyyy-MM-dd'T'HH:mm:ssXXX")
    return value.toString()
}

// A params file checksum cannot see --steps or --data given on the command line, which change
// the results without changing the file. Hashing the resolved map catches those too.
def effectiveParamsSha() {
    try {
        return CohortState.sha256OfString(groovy.json.JsonOutput.toJson(new TreeMap(params)))
    }
    catch (Exception e) {
        return null
    }
}

// Per-step completion, measured against the pedigree and never against the plan: `existing`
// and `needed` are not a partition of the cohort, because `needed` is gated on upstream
// prerequisites, so their sum understates the denominator.
//
// A null step is one that was not measured. That is not the same as one that is 0% done, and
// conflating the two would be the easiest way for this file to mislead someone.
def buildCompletionBlock(plan, Integer n_families, Integer n_individuals) {
    if (!plan) return null
    return [
        alignment:          CohortState.progress(plan.alignment.existing.size(), n_individuals),
        deepvariant_sample: CohortState.progress(plan.deepvariant_sample.existing.size(), n_individuals),
        deepvariant_family: CohortState.progress(plan.deepvariant_family.existing.size(), n_families),
        annotation:         CohortState.progress(plan.annotation.existing.size(), n_families),
        wombat:             CohortState.progress(plan.wombat.existing.size(), n_families),
        // Like ancestry below, planned only when requested - empty lists mean "unmeasured"
        wisecondorx:        ('wisecondorx' in RunContext.steps)
                                ? CohortState.progress(plan.wisecondorx.existing.size(), n_individuals)
                                : null,
        // The whole ancestry block of the plan is skipped when the step is not requested, so
        // its empty lists mean "unmeasured", not "nothing done"
        ancestry:           ('ancestry' in RunContext.steps)
                                ? CohortState.progress(plan.ancestry.existing.size(), n_families)
                                : null,
        // Same rule: planned only when requested
        roh:                ('roh' in RunContext.steps)
                                ? CohortState.progress(plan.roh.existing.size(), n_families)
                                : null,
        // Samples called, as for wisecondorx; the family and cohort files follow from them
        expansionhunter:    ('expansionhunter' in RunContext.steps)
                                ? CohortState.progress(plan.expansionhunter.existing.size(), n_individuals)
                                : null,
        // Same: samples called
        mei:                ('mei' in RunContext.steps)
                                ? CohortState.progress(plan.mei.existing.size(), n_individuals)
                                : null,
        // Samples with their coverage files; the cohort fit follows from them
        cnv_coverage:       ('cnv_coverage' in RunContext.steps)
                                ? CohortState.progress(plan.cnv_coverage.existing.size(), n_individuals)
                                : null,
        // Samples called: their evidence store and raw calls
        svengers:           ('svengers' in RunContext.steps)
                                ? CohortState.progress(plan.svengers.existing.size(), n_individuals)
                                : null,
        // Samples extracted; the family and cohort tables follow from them and the pedigree
        sampleqc:           ('sampleqc' in RunContext.steps)
                                ? CohortState.progress(plan.sampleqc.existing.size(), n_individuals)
                                : null,
        // Samples measured; the family and cohort tables follow from them and the family BCFs
        genomeqc:           ('genomeqc' in RunContext.steps)
                                ? CohortState.progress(plan.genomeqc.existing.size(), n_individuals)
                                : null,
        // Samples called; the family and cohort tables follow from them and the pedigree
        mito:               ('mito' in RunContext.steps)
                                ? CohortState.progress(plan.mito.existing.size(), n_individuals)
                                : null,
        // Families with their tables built from the current snapshot
        upd:                ('upd' in RunContext.steps)
                                ? CohortState.progress(plan.upd.family_existing.size(), n_families)
                                : null,
        // Families with their tables built from the current snapshot, of the pedigree's families
        // with a child whose parents are both in it
        denovo:             ('denovo' in RunContext.steps)
                                ? CohortState.progress(plan.denovo.family_existing.size(), plan.denovo.eligible.size())
                                : null,
        // Families with their share built from the current snapshot, of the families with a rare
        // split and a member to count
        freq:               ('freq' in RunContext.steps)
                                ? CohortState.progress(plan.freq.family_existing.size(), plan.freq.share_families.size())
                                : null,
        // One sentinel entry: the panel version directory, complete or not
        cnv_panel:          ('cnv_panel' in RunContext.steps)
                                ? CohortState.progress(plan.cnv_panel.existing.contains('cohort') ? 1 : 0, 1)
                                : null,
        // One sentinel entry for the whole cohort, not a per-entity count
        snvs_cohort:        CohortState.progress(plan.snvs_cohort.existing.contains('cohort') ? 1 : 0, 1),
        wombat_cohort:      CohortState.progress(plan.wombat_cohort.existing.contains('cohort') ? 1 : 0, 1),
        // The plan does no existence check for extractor at all, so there is no honest number
        extractor:          null
    ]
}

// Which individuals have no CRAM, and whether anything on disk could align them.
//
// This is the question the run log could only ever half-answer: the plan's three CRAM-less
// buckets went to log.info/log.warn, and the input scan used to skip the stuck ones entirely.
// Every fact here was already gathered by createAnalysisPlan and resolveAlignmentInputs, so
// this does no filesystem work of its own and the completion handler can rebuild it against
// the re-scanned plan for free.
//
// Null when the scan never ran - unmeasured, not "none" - exactly as a null step in
// `completion` means unmeasured rather than 0%. A count of 0 means everyone has a CRAM.
def buildSamplesWithoutCramBlock(plan, scan, Map family_members, int limit = 200) {
    if (!plan || scan == null) return null

    def no_cram = plan.alignment.no_cram ?: []
    def with_gvcf = (plan.alignment.no_cram_with_gvcf ?: []) as Set
    def needed = (plan.alignment.needed ?: []) as Set

    def rows = no_cram.collect { barcode ->
        def source = scan.by_barcode?.get(barcode)
        def needs_alignment = barcode in needed
        [
            barcode        : barcode,
            family_id      : family_members?.get(barcode),
            has_gvcf       : barcode in with_gvcf,
            // Null rather than 'none' when the scan has no opinion at all, which happens when
            // no input source is configured - "we did not look" is not "we looked and found nothing"
            input_source   : source ? source.source : (scan.searched ? 'none' : null),
            input_path     : source?.path,
            // Whether this run schedules it, which is a different question from whether
            // anything could: a stuck member of an already-called family is scheduled for
            // nothing precisely because the stale family outputs make it look unnecessary
            needs_alignment: needs_alignment,
            // The one field worth grepping for: no gVCF, no CRAM, and nothing on disk that
            // could produce either. Deliberately not gated on needs_alignment - the samples
            // behind a stale family are scheduled for nothing at all, and they are exactly
            // the ones an operator has to go and find data for.
            blocked        : !(barcode in with_gvcf) && !(source?.usable)
        ]
    }

    def counts = [
        gvcf_only : rows.count { it.has_gvcf },
        will_align: rows.count { !it.has_gvcf && !it.blocked },
        no_input  : rows.count { it.blocked }
    ]

    // Actionable first, so the entries that matter are the ones that survive the cap. A
    // never-aligned cohort puts every individual in here, and at ~12 records per file that
    // is megabytes of JSON rewritten atomically on every run, for rows that are all alike.
    def sorted = rows.sort(false) { row ->
        [row.blocked ? 0 : (row.has_gvcf ? 2 : 1), row.barcode]
    }

    def block = [
        count    : rows.size(),
        blocked  : counts.no_input,
        by_status: counts,
        searched : scan.searched ?: []
    ]
    if (sorted.size() > limit) {
        block.truncated = true
        block.samples = sorted[0..<limit]
    } else {
        block.samples = sorted
    }
    return block
}

// Where this run was launched, and from which Slurm job if any. The job ID is what gives a
// 'running' record the liveness check it otherwise lacks: `squeue -j` either knows it or not.
def launchInfo() {
    def host = null
    try { host = java.net.InetAddress.localHost.hostName } catch (Exception ignored) { }
    return [
        dir:          workflow.launchDir?.toString(),
        slurm_job_id: System.getenv('SLURM_JOB_ID'),
        host:         host
    ]
}

// Start .ghfc-ngs.progress.json: Nextflow's per-process counters every 30 s, and the step
// completion re-measured against the pedigree every 10 min. See RunProgress and COHORT_STATE.md.
// Like the state file, never for a rehearsal, and never allowed to take the run down.
def startRunProgress(plan) {
    try {
        if (isRehearsalRun()) return
        def dir = cohortStateDir()
        if (!dir) return
        def pedigree_data = RunContext.state.pedigree_data
        def n_families    = pedigree_data?.families?.size()
        def n_individuals = pedigree_data?.individuals?.size()
        def launch = launchInfo()
        RunContext.state.progress = new RunProgress(
            dir: dir,
            header: [
                run_id:       workflow.sessionId?.toString(),
                run_name:     workflow.runName,
                cohort_name:  params.cohort_name,
                started_at:   isoTimestamp(workflow.start),
                launch_dir:   launch.dir,
                slurm_job_id: launch.slurm_job_id,
                host:         launch.host,
                exclude_nodes: ExcludeNodes.parse(params.exclude_nodes)
            ],
            // The pedigree the run started with, not a re-read one: an edit made mid-run must
            // not move the denominator under a run that is still working to the old one
            rescan: {
                def p = createAnalysisPlan(pedigree_data.families, pedigree_data.individuals,
                                           pedigree_data.family_members, true)
                buildCompletionBlock(p, n_families, n_individuals)
            },
            warn: { String msg -> log.warn msg }
        ).start(buildCompletionBlock(plan, n_families, n_individuals))
    }
    catch (Throwable t) {
        log.warn "Could not start ${RunProgress.FILE_NAME}: ${t}"
    }
}

def buildStateRecord(Map opts) {
    // Fall back to whatever the run stashed, so most call sites only have to say what happened
    def pedigree_file = opts.containsKey('pedigree_file') ? opts.pedigree_file : RunContext.state.pedigree_file
    def pedigree_data = opts.containsKey('pedigree_data') ? opts.pedigree_data : RunContext.state.pedigree_data
    def plan          = opts.containsKey('plan')          ? opts.plan          : RunContext.state.plan
    def scan          = opts.containsKey('alignment_scan') ? opts.alignment_scan : RunContext.state.alignment_scan

    def n_families    = pedigree_data?.families?.size()
    def n_individuals = pedigree_data?.individuals?.size()
    def params_file   = resolveParamsFilePath()

    def record = [
        run_id:      workflow.sessionId?.toString(),
        status:      opts.status,
        started_at:  isoTimestamp(workflow.start),
        finished_at: opts.status == 'running' ? null : isoTimestamp(new Date()),
        cohort_name: params.cohort_name,
        pipeline: [
            version:    workflow.manifest?.version,
            revision:   workflow.revision,
            commit_id:  workflow.commitId,
            repository: workflow.repository
        ],
        pedigree: [
            path:        pedigree_file,
            sha256:      CohortState.sha256(pedigree_file as String),
            families:    n_families,
            individuals: n_individuals
        ],
        params_file: params_file ? [path: params_file, sha256: CohortState.sha256(params_file)] : null,
        // The project file and the cohort file the effective file above was written from, null
        // for a run on one parameters file
        params_sources: paramsSourcesRecord(),
        // Where the run lives, so a tool can go from a cohort to its log and its Slurm job
        launch: launchInfo(),
        params_effective_sha256: effectiveParamsSha(),
        steps_requested: RunContext.steps,
        wombat_acmg_ruleset: params.wombat_acmg_ruleset ?: null,
        // The Slurm nodes its tasks were kept off, [] for none
        exclude_nodes: ExcludeNodes.parse(params.exclude_nodes),
        completion_measured: opts.measured,
        outputs_may_be_incomplete: opts.incomplete ? true : false,
        completion: buildCompletionBlock(plan, n_families, n_individuals),
        samples_without_cram: buildSamplesWithoutCramBlock(plan, scan, pedigree_data?.family_members),
        // Null when no clean was asked for, or when the run died before it could run - the
        // same "this was not measured" convention the blocks above use
        stale_family_clean: RunContext.state.stale_family_clean,
        // The rare/common split the annotation step used: label (null for none), field,
        // threshold and gnomad_file. Null when the run had no annotation step
        gnomad_split: RunContext.state.gnomad_split,
        // The families whose outputs are stale once any clean has run: what the next run's
        // --clean_stale_families and --clean_ploidy_stale_families would have to do. Null when
        // no plan was built; its ploidy half null when the run did not look (no deepvariant_family)
        stale_families: plan == null ? null : StaleFamily.stateRecord(plan.pedigree_drift,
            'deepvariant_family' in (RunContext.steps ?: []) ? plan.ploidy_stale : null)
    ]
    // The families held because another cohort lists them with other rows (checkPedigreeConflicts),
    // [] for none. Absent before the check has run, and under pedigree_conflicts: overwrite, which
    // holds nothing; under fail, the families that stopped the run.
    if (RunContext.state.pedigree_conflicts != null && params.pedigree_conflicts?.toString() != 'overwrite') {
        record.pedigree_conflicts = RunContext.state.pedigree_conflicts
    }
    if (opts.reason) record.reason = opts.reason
    return record
}

// A rehearsal run: -stub-run fabricates real files with fake content, -preview builds the DAG
// without executing anything. Both still run the whole `workflow {}` body, so anything with a
// side effect out in the data tree - writing the state file, deleting stale outputs - has to
// ask. Assigned at script level so both the workflow and the completion handler can see it.
def isRehearsalRun() {
    if (workflow.stubRun) return true
    return workflow.hasProperty('preview')
        ? workflow.preview
        : (workflow.commandLine =~ /(^|\s)-preview(\s|\$)/).find()
}

def recordRunState(Map opts) {
    try {
        // A state file reporting a stub run's fabricated outputs as complete would be worse
        // than no file at all, and a preview did not do the work it would be describing.
        if (isRehearsalRun()) return

        if (opts.status != 'running') {
            // More than one exit path can reach here; the first terminal record is the true one
            if (RunContext.state.terminal_written) return
            RunContext.state.terminal_written = true
        }

        def dir = cohortStateDir()
        if (!dir) {
            // Once per run: this is called from the running marker, from every exit site and
            // from the completion handler, and repeating it would just be noise
            if (!RunContext.state.warned_no_cohort) {
                RunContext.state.warned_no_cohort = true
                log.warn "cohort_name is not set - skipping ${CohortState.FILE_NAME}"
            }
            return
        }

        CohortState.write(dir, CohortState.merge(CohortState.read(dir), buildStateRecord(opts), CohortState.HISTORY_LIMIT))
    }
    catch (Throwable t) {
        // Provenance bookkeeping must never take down a run that may have been going for days
        log.warn "Could not write ${CohortState.FILE_NAME}: ${t}"
    }
}

// Record a failure that is about to exit. workflow.onComplete never fires for these: Nextflow's
// `exit` is a System.exit with no shutdown hook, so this is the only chance to leave a trace.
def recordFailedRun(String reason) {
    recordRunState(status: 'failed', measured: 'before', reason: reason)
}

/*
========================================================================================
    VALIDATE INPUTS
========================================================================================
*/

// def summary_params = NfcoreSchema.paramsSummaryMap(workflow, params)

// Nextflow types params.steps from wherever it came: a YAML list arrives as a List, while
// --steps "a,b" on the command line arrives as a String. Every use below tests membership or
// joins, and `'alignment' in "alignment,wombat"` is quietly false rather than an error, so
// both forms are reconciled into one list here and nothing downstream reads params.steps.
// Kept in RunContext.steps, so the completion handler and the functions it calls see it too.
def normaliseSteps(value) {
    if (value == null) return []
    def items
    if (value instanceof CharSequence) {
        items = value.toString().split(',') as List
    } else if (value instanceof Collection) {
        items = value as List
    } else {
        items = [value]
    }
    return items.collect { it?.toString()?.trim() }.findAll { it }
}

// Groovy truth makes the non-empty string "false" true, and `--flag false` on the command line
// arrives as exactly that string - measured on 26.04, for both `--flag false` and `--flag=false`.
// Only a YAML params file yields a real Boolean. So a bare truth test on a flag reads the
// operator's "off" as "on", which for a flag that deletes call sets is not survivable.
// The chrX and chrY part of the DEEPVARIANT_SAMPLE summary line (lib/Karyotype.groovy): of the
// samples to call, how many are haploid there, and of those called, how many are diploid where
// their coverage says haploid, or kept diploid by a doubt. Empty when the step is not requested.
def ploidySummary(plan) {
    if (!('deepvariant_sample' in RunContext.steps)) return ''
    def dv = plan.deepvariant_sample
    def parts = []
    if (dv.needed) {
        def haploid = dv.ploidy.decided.count { _barcode, decision -> decision.haploid_contigs }
        parts << "chrX/chrY of those to do: ${haploid} haploid, ${dv.ploidy.decided.size() - haploid} diploid, ${dv.ploidy.from_run.size()} decided on this run's coverage"
    }
    def report = dv.haploid_report
    if (report.checked) {
        def vetoed = report.vetoed.collect { why, n -> "${n} ${why}" }.sort().join(', ')
        parts << "of the ${report.checked} done: ${report.upgradable.size()} diploid where the coverage says haploid, ${report.vetoed.values().sum() ?: 0} kept diploid by a doubt${vetoed ? " (${vetoed})" : ''}, ${report.no_coverage} with no coverage"
    }
    if (dv.sex_recall || dv.sex_recall_blocked || dv.sex_recall_waiting) {
        def blocked = dv.sex_recall_blocked.collect { why, n -> "${n} ${why}" }.sort().join(', ')
        parts << "chrX and chrY called again for ${dv.sex_recall.size()}${dv.sex_recall_waiting ? ", ${dv.sex_recall_waiting} left for a later run by deepvariant_sex_recall_limit" : ''}${blocked ? ", not for ${blocked}" : ''}"
    }
    return parts ? " (${parts.join('; ')})" : ''
}

// A TSV with a header line as a list of rows, each a map of column -> value; [] with no file
// or no line. Blank lines are skipped.
def readTsvRows(String path) {
    def f = new File(path)
    if (!f.isFile()) return []
    def lines = f.readLines().findAll { line -> line.trim() }
    if (!lines) return []
    def header = lines[0].split('\t', -1) as List
    return lines.drop(1).collect { line -> [header, line.split('\t', -1) as List].transpose().collectEntries() }
}

def asBoolean(value) {
    if (value == null) return false
    if (value instanceof Boolean) return value
    return !(value.toString().trim().toLowerCase() in ['', 'false', 'no', '0', 'null'])
}

// Every check that needs only the parameters, before the pedigree is even read. Called first
// thing in the entry workflow: the strict syntax parser refuses statements at script level.
def validateParams() {
    // First, so that a refusal's state record already lists the steps asked for
    RunContext.steps = normaliseSteps(params.steps)

    if (!params.data) {
        exit 1, "ERROR: --data parameter is required"
    }

    // Every cohort-level output path, the default pedigree location and the state file itself are
    // built from cohort_name. Without it the run writes .../cohorts/null/null.* and records nothing
    // about itself. Checked here rather than at first use, and with a bare exit like data above,
    // because recordFailedRun has nowhere to write a state file until both of them are known.
    if (!params.cohort_name) {
        exit 1, "ERROR: cohort_name parameter is required"
    }

    // A cohort file that sets what is the project's to say would build the shared families its
    // own way: refused before anything is planned
    refuseProjectKeysInCohortFile()

    if (RunContext.steps.isEmpty()) {
        recordFailedRun("no steps requested")
        exit 1, "ERROR: --steps parameter is required. Available steps: alignment, deepvariant_sample, deepvariant_family, annotation, wombat, wombat_cohort, snvs_cohort, wisecondorx, extractor, ancestry, roh, expansionhunter, mei, cnv_coverage, cnv_panel, svengers, sampleqc, genomeqc, mito, upd, denovo, freq"
    }

    // Validate steps
    def valid_steps = ['alignment', 'deepvariant_sample', 'deepvariant_family', 'annotation', 'wombat', 'wombat_cohort', 'snvs_cohort', 'wisecondorx', 'extractor', 'ancestry', 'roh', 'expansionhunter', 'mei', 'cnv_coverage', 'cnv_panel', 'svengers', 'sampleqc', 'genomeqc', 'mito', 'upd', 'denovo', 'freq']
    // MEGAnE replaced MELT: the calls, family and cohort files of MELT stay where they are
    if ('melt' in RunContext.steps) {
        recordFailedRun("the melt step is now mei")
        exit 1, "ERROR: the 'melt' step was replaced by the 'mei' step (MEGAnE), with its own parameters (mei_*): see 'Mobile element insertions' in the parameters documentation"
    }
    def invalid_steps = RunContext.steps - valid_steps
    if (invalid_steps) {
        recordFailedRun("invalid steps requested: ${invalid_steps.join(', ')}")
        exit 1, "ERROR: Invalid steps specified: ${invalid_steps.join(', ')}. Valid steps are: ${valid_steps.join(', ')}"
    }

    def aligner_error = Aligner.check(params.aligner)
    if (aligner_error) {
        recordFailedRun("invalid aligner")
        exit 1, "ERROR: ${aligner_error}"
    }

    def conflict_modes = ['hold', 'fail', 'overwrite']
    if (!(params.pedigree_conflicts?.toString() in conflict_modes)) {
        recordFailedRun("invalid pedigree_conflicts")
        exit 1, "ERROR: pedigree_conflicts is '${params.pedigree_conflicts}': it must be one of ${conflict_modes.join(', ')}"
    }

    // Read by every task's clusterOptions (process.ext.slurm_options in nextflow.config), where a
    // malformed value would only surface as sbatch refusing the first task
    def exclude_nodes_error = ExcludeNodes.check(params.exclude_nodes)
    if (exclude_nodes_error) {
        recordFailedRun("invalid exclude_nodes: ${exclude_nodes_error}")
        exit 1, "ERROR: invalid exclude_nodes: ${exclude_nodes_error}"
    }

    // snvs_cohort used to merge the wombat tables too. A parameters file written then still lists
    // only snvs_cohort, and would stop refreshing its cohort wombat tables without a word.
    if ('snvs_cohort' in RunContext.steps && !('wombat_cohort' in RunContext.steps) && params.wombat_config_list) {
        log.warn "snvs_cohort no longer merges the wombat tables into cohort tables: add wombat_cohort to steps for that"
    }

    // The ancestry step reads its panel and weights from paths that have no sensible
    // default, and every one of its processes would fail on an empty string.
    if ('ancestry' in RunContext.steps) {
        def missing_ancestry_params = ['ancestry_reference', 'ancestry_catalog', 'ancestry_panel_name']
            .findAll { key -> !params[key] }
        if (missing_ancestry_params) {
            recordFailedRun("ancestry step is missing ${missing_ancestry_params.join(', ')}")
            exit 1, "ERROR: the 'ancestry' step requires ${missing_ancestry_params.join(', ')} to be set"
        }
    }

    // roh reads the ancestry step's family panel and labels, named by the panel label, and calls
    // against the same bundle - which must carry the roh/ tier. The PGS catalog is not needed.
    if ('roh' in RunContext.steps) {
        def missing_roh_params = ['ancestry_reference', 'ancestry_panel_name']
            .findAll { key -> !params[key] }
        if (missing_roh_params) {
            recordFailedRun("roh step is missing ${missing_roh_params.join(', ')}")
            exit 1, "ERROR: the 'roh' step requires ${missing_roh_params.join(', ')} to be set"
        }
        // Otherwise every family's ROH_CALL would fail on it, one task at a time
        def roh_sites = "${params.ancestry_reference}/roh/sites.tsv.gz"
        if (!new File(roh_sites).exists()) {
            recordFailedRun("ancestry_reference has no roh/ tier")
            exit 1, "ERROR: the 'roh' step needs the reference bundle's roh/ tier, and ${roh_sites} does not exist. Add it with ancestry-pgs bundle/add_roh_tier.py (bundle >= 1.1.0)"
        }
    }

    // ExpansionHunter genotypes against a catalog named by its label, and reads the CRAMs with the
    // alignment reference. Checked here, or every sample's task would fail on it one at a time.
    if ('expansionhunter' in RunContext.steps) {
        def missing_eh_params = ['expansionhunter_catalog', 'expansionhunter_catalog_name', 'ref']
            .findAll { key -> !params[key] }
        if (missing_eh_params) {
            recordFailedRun("expansionhunter step is missing ${missing_eh_params.join(', ')}")
            exit 1, "ERROR: the 'expansionhunter' step requires ${missing_eh_params.join(', ')} to be set"
        }
        // It becomes part of file names, so no separators and no spaces
        if (!(params.expansionhunter_catalog_name.toString() ==~ /[A-Za-z0-9_.-]+/)) {
            recordFailedRun("invalid expansionhunter_catalog_name")
            exit 1, "ERROR: expansionhunter_catalog_name '${params.expansionhunter_catalog_name}' may only hold letters, digits, '.', '_' and '-': it is part of every ExpansionHunter file name"
        }
        def eh_files = [expansionhunter_catalog: params.expansionhunter_catalog, 'ref index': "${params.ref}.fai"]
        if (params.expansionhunter_thresholds) {
            eh_files.expansionhunter_thresholds = params.expansionhunter_thresholds
        }
        def absent = eh_files.findAll { _key, path -> !new File(path.toString()).exists() }
        if (absent) {
            recordFailedRun("expansionhunter inputs not found: ${absent.keySet().join(', ')}")
            exit 1, "ERROR: the 'expansionhunter' step cannot find ${absent.collect { key, path -> "${key} (${path})" }.join(', ')}"
        }
    }

    // MEGAnE calls with the alignment reference and its k-mer set, and labels its calls; the
    // cohort scoring reads gnomAD-SV and the annotation's gencode GTF.
    if ('mei' in RunContext.steps) {
        def missing_mei_params = ['mei_kmer', 'mei_label', 'mei_gnomad_sv', 'ref']
            .findAll { key -> !params[key] }
        if (!rohGeneBeds()[0]) {
            missing_mei_params += ['annotation_annotation_path and annotation_gencode']
        }
        if (missing_mei_params) {
            recordFailedRun("mei step is missing ${missing_mei_params.join(', ')}")
            exit 1, "ERROR: the 'mei' step requires ${missing_mei_params.join(', ')} to be set"
        }
        // It becomes part of file names, so no separators and no spaces
        if (!(params.mei_label.toString() ==~ /[A-Za-z0-9_.-]+/)) {
            recordFailedRun("invalid mei_label")
            exit 1, "ERROR: mei_label '${params.mei_label}' may only hold letters, digits, '.', '_' and '-': it is part of every MEI file name"
        }
        if (!params.mei_kmer.toString().endsWith('.mk')) {
            recordFailedRun("invalid mei_kmer")
            exit 1, "ERROR: mei_kmer '${params.mei_kmer}' is not a MEGAnE k-mer set (.mk)"
        }
        def mei_files = [mei_kmer: params.mei_kmer, 'mei_kmer index': Mei.kmerIndex(params.mei_kmer.toString()),
                         mei_gnomad_sv: params.mei_gnomad_sv,
                         'ref index': "${params.ref}.fai", 'gencode GTF': meiGtf()]
        def absent = mei_files.findAll { _key, path -> !new File(path.toString()).exists() }
        if (absent) {
            recordFailedRun("mei inputs not found: ${absent.keySet().join(', ')}")
            exit 1, "ERROR: the 'mei' step cannot find ${absent.collect { key, path -> "${key} (${path})" }.join(', ')}"
        }
        // The chimeric share is read from the genome QC's files, which genomeqc_label names
        def share_error = Mei.checkMaxDiffChromShare(params.mei_max_diff_chrom_share)
        if (!share_error && Mei.maxDiffChromShare(params.mei_max_diff_chrom_share) != null && !params.genomeqc_label) {
            share_error = "mei_max_diff_chrom_share needs genomeqc_label, which names the genome QC files the share is read from"
        }
        if (share_error) {
            recordFailedRun("invalid mei_max_diff_chrom_share")
            exit 1, "ERROR: ${share_error}"
        }
    }

    // The svengers step reads the 1 kb depth bedgraphs and the VAF bedgraph, a panel of normals and
    // a prebuilt reference track cache, and names every file after svengers_label
    if ('svengers' in RunContext.steps) {
        def svengers_failures = Svengers.check(params)
        if (svengers_failures) {
            recordFailedRun("invalid svengers parameters: ${svengers_failures.join('; ')}")
            exit 1, "ERROR: ${svengers_failures.join('\nERROR: ')}"
        }
    }

    // Both CNV steps bin the CRAMs on the grid of cnv_cov_bin and the reference's .fai, and name every
    // file after cov_b<bin>q<mapq>. Checked here, or every sample's task would fail on it one at a time.
    if ('cnv_coverage' in RunContext.steps || 'cnv_panel' in RunContext.steps) {
        def cnv_failures = []
        if (!(params.cnv_cov_bin.toString() ==~ /[1-9][0-9]*/)) {
            cnv_failures << "cnv_cov_bin '${params.cnv_cov_bin}' must be a whole number of bp above 0"
        }
        if (!(params.cnv_cov_mapq.toString() ==~ /[0-9]+/)) {
            cnv_failures << "cnv_cov_mapq '${params.cnv_cov_mapq}' must be a whole number"
        }
        if (!(params.cnv_cov_round.toString().isBigDecimal() && params.cnv_cov_round.toString().toBigDecimal() > 0)) {
            cnv_failures << "cnv_cov_round '${params.cnv_cov_round}' must be a number above 0"
        }
        if (!(params.cnv_cov_correct instanceof Boolean)) {
            cnv_failures << "cnv_cov_correct '${params.cnv_cov_correct}' must be true or false"
        } else if (params.cnv_cov_correct && !(params.cnv_cov_gc_window.toString() ==~ /[1-9][0-9]*/)) {
            cnv_failures << "cnv_cov_gc_window '${params.cnv_cov_gc_window}' must be a whole number of bp above 0"
        }
        if (!params.ref) {
            cnv_failures << "ref must be set"
        } else if (!new File(params.ref.toString()).exists() || !new File("${params.ref}.fai").exists()) {
            cnv_failures << "the reference ${params.ref} or its .fai does not exist"
        }
        if ('cnv_panel' in RunContext.steps) {
            // It becomes the directory name v<version>, so no separators and no spaces
            if (!params.cnv_panel_version) {
                cnv_failures << "the 'cnv_panel' step requires cnv_panel_version to be set"
            } else if (!(params.cnv_panel_version.toString() ==~ /[A-Za-z0-9_.-]+/)) {
                cnv_failures << "cnv_panel_version '${params.cnv_panel_version}' may only hold letters, digits, '.', '_' and '-': it is the directory name v<version>"
            } else if (params.cnv_panel_version.toString() ==~ /[vV][0-9].*/) {
                cnv_failures << "cnv_panel_version '${params.cnv_panel_version}' is written without its v: the directory is v<version>"
            } else if (params.cnv_cov_correct == true && params.cnv_panel_version.toString().endsWith('c')) {
                cnv_failures << "cnv_panel_version '${params.cnv_panel_version}' ends in c, which marks the corrected panel v<version>c that cnv_cov_correct builds beside the raw one"
            }
            if (!params.cnv_panel_max_fit_mad.toString().isBigDecimal()) {
                cnv_failures << "cnv_panel_max_fit_mad '${params.cnv_panel_max_fit_mad}' must be a number"
            }
        }
        if (cnv_failures) {
            recordFailedRun("invalid CNV coverage parameters: ${cnv_failures.join('; ')}")
            exit 1, "ERROR: ${cnv_failures.join('\nERROR: ')}"
        }
        // A panel version is written once and never overwritten. A complete one is simply done; a
        // partial one - a build that died while publishing, or a hand edit - is not something to
        // finish or to rebuild over in silence.
        (params.cnv_cov_correct == true ? [false, true] : [false]).each { corrected ->
            if ('cnv_panel' in RunContext.steps && new File(cnvPanelVersionDir(corrected)).exists() && !cnvPanelComplete(corrected)) {
                def absent = cnvPanelFiles(corrected).findAll { name -> new File("${cnvPanelVersionDir(corrected)}/${name}").length() == 0 }
                def name = "v${params.cnv_panel_version}${corrected ? 'c' : ''}"
                recordFailedRun("CNV panel ${name} is incomplete")
                exit 1, "ERROR: the CNV panel directory ${cnvPanelVersionDir(corrected)} exists but is incomplete (${absent.join(', ')} missing or empty), and a panel version is never overwritten: remove it, or set another cnv_panel_version"
            }
        }
        // The panel to fit the cohort against. One of another tag is not an error, only a fit that
        // cannot be made; the plan skips it, with a warning.
        if ('cnv_coverage' in RunContext.steps && params.cnv_panel_dir) {
            def panel = readCnvPanel()
            if (panel.error) {
                recordFailedRun("cnv_panel_dir: ${panel.error}")
                exit 1, "ERROR: cnv_panel_dir: ${panel.error}"
            }
            if (panel.tag != cnvTag()) {
                log.warn "Skipping the CNV coverage fit: the panel in ${panel.dir} is ${panel.tag}, and this cohort's coverage ${cnvTag()} - genetics-viz will not divide one by the other either"
            }
        }
    }

    // The sample QC extracts every CRAM at somalier's sites, read against the alignment reference, and
    // names every file after sampleqc_label
    if ('sampleqc' in RunContext.steps) {
        def missing_sampleqc_params = ['somalier_sites', 'sampleqc_label', 'ref'].findAll { key -> !params[key] }
        if (missing_sampleqc_params) {
            recordFailedRun("sampleqc step is missing ${missing_sampleqc_params.join(', ')}")
            exit 1, "ERROR: the 'sampleqc' step requires ${missing_sampleqc_params.join(', ')} to be set"
        }
        if (!(params.sampleqc_label.toString() ==~ /[A-Za-z0-9_.-]+/)) {
            recordFailedRun("invalid sampleqc_label")
            exit 1, "ERROR: sampleqc_label '${params.sampleqc_label}' may only hold letters, digits, '.', '_' and '-': it is part of every sample QC file name"
        }
        def hom_cutoff = params.sampleqc_hom_cutoff.toString()
        if (!(hom_cutoff.isBigDecimal() && hom_cutoff.toBigDecimal() > 0 && hom_cutoff.toBigDecimal() < 0.3)) {
            recordFailedRun("invalid sampleqc_hom_cutoff")
            exit 1, "ERROR: sampleqc_hom_cutoff '${params.sampleqc_hom_cutoff}' must be a number above 0 and below 0.3, where somalier's heterozygous sites start"
        }
        if (!(params.sampleqc_relate_block_size.toString() ==~ /[0-9]+/ && params.sampleqc_relate_block_size.toString().toInteger() >= 2)) {
            recordFailedRun("invalid sampleqc_relate_block_size")
            exit 1, "ERROR: sampleqc_relate_block_size '${params.sampleqc_relate_block_size}' must be a whole number of 2 or more"
        }
        def sampleqc_files = [somalier_sites: params.somalier_sites, ref: params.ref, 'ref .fai': "${params.ref}.fai"]
        def absent = sampleqc_files.findAll { _key, path -> !new File(path.toString()).exists() }
        if (absent) {
            recordFailedRun("sampleqc inputs not found: ${absent.keySet().join(', ')}")
            exit 1, "ERROR: the 'sampleqc' step cannot find ${absent.collect { key, path -> "${key} (${path})" }.join(', ')}"
        }
    }

    // The genome QC reads each CRAM and family BCF, and names every file after genomeqc_label. Its
    // sample, family and cohort tables sit beside sampleqc's, in the same qc directories, so the
    // two labels must differ
    if ('genomeqc' in RunContext.steps) {
        def missing_genomeqc_params = ['genomeqc_label', 'ref'].findAll { key -> !params[key] }
        if (missing_genomeqc_params) {
            recordFailedRun("genomeqc step is missing ${missing_genomeqc_params.join(', ')}")
            exit 1, "ERROR: the 'genomeqc' step requires ${missing_genomeqc_params.join(', ')} to be set"
        }
        if (!(params.genomeqc_label.toString() ==~ /[A-Za-z0-9_.-]+/)) {
            recordFailedRun("invalid genomeqc_label")
            exit 1, "ERROR: genomeqc_label '${params.genomeqc_label}' may only hold letters, digits, '.', '_' and '-': it is part of every genome QC file name"
        }
        if (params.sampleqc_label && params.genomeqc_label.toString() == params.sampleqc_label.toString()) {
            recordFailedRun("genomeqc_label equals sampleqc_label")
            exit 1, "ERROR: genomeqc_label and sampleqc_label are both '${params.genomeqc_label}': their tables share the qc directories, so they must differ"
        }
        def genomeqc_files = [ref: params.ref, 'ref .fai': "${params.ref}.fai"]
        if (params.genomeqc_tr_bed) {
            genomeqc_files.genomeqc_tr_bed = params.genomeqc_tr_bed
        }
        if (params.genomeqc_sample_info) {
            genomeqc_files.genomeqc_sample_info = params.genomeqc_sample_info
        }
        def absent = genomeqc_files.findAll { _key, path -> !new File(path.toString()).exists() }
        if (absent) {
            recordFailedRun("genomeqc inputs not found: ${absent.keySet().join(', ')}")
            exit 1, "ERROR: the 'genomeqc' step cannot find ${absent.collect { key, path -> "${key} (${path})" }.join(', ')}"
        }
    }
    // The mito step reads each CRAM against the reference, and names every file after mito_label
    if ('mito' in RunContext.steps) {
        def missing_mito_params = ['mito_label', 'ref'].findAll { key -> !params[key] }
        if (missing_mito_params) {
            recordFailedRun("mito step is missing ${missing_mito_params.join(', ')}")
            exit 1, "ERROR: the 'mito' step requires ${missing_mito_params.join(', ')} to be set"
        }
        if (!(params.mito_label.toString() ==~ /[A-Za-z0-9_.-]+/)) {
            recordFailedRun("invalid mito_label")
            exit 1, "ERROR: mito_label '${params.mito_label}' may only hold letters, digits, '.', '_' and '-': it is part of every mito file name"
        }
        def mito_files = [ref: params.ref, 'ref .fai': "${params.ref}.fai"]
        def mito_absent = mito_files.findAll { _key, path -> !new File(path.toString()).exists() }
        if (mito_absent) {
            recordFailedRun("mito inputs not found: ${mito_absent.keySet().join(', ')}")
            exit 1, "ERROR: the 'mito' step cannot find ${mito_absent.collect { key, path -> "${key} (${path})" }.join(', ')}"
        }
        if (params.mito_annotation) {
            def bundle = params.mito_annotation.toString()
            def unreadable = ['MANIFEST.tsv', 'snv.tsv.gz', 'indel.tsv.gz'].findAll { name -> !new File(bundle, name).isFile() }
            if (unreadable) {
                recordFailedRun("mito_annotation is not an annotation bundle")
                exit 1, "ERROR: mito_annotation ${bundle} is not an annotation bundle (scripts/mito/build_annotation_bundle): it lacks ${unreadable.join(', ')}"
            }
        }
    }

    // The UPD analysis reads each family's norm.bcf with the gnomAD frequencies of upd_af_field, and
    // names every file after upd_label
    if ('upd' in RunContext.steps) {
        def missing_upd_params = ['upd_label', 'upd_af_field', 'gnomad_file'].findAll { key -> !params[key] }
        if (missing_upd_params) {
            recordFailedRun("upd step is missing ${missing_upd_params.join(', ')}")
            exit 1, "ERROR: the 'upd' step requires ${missing_upd_params.join(', ')} to be set"
        }
        if (!(params.upd_label.toString() ==~ /[A-Za-z0-9_.-]+/)) {
            recordFailedRun("invalid upd_label")
            exit 1, "ERROR: upd_label '${params.upd_label}' may only hold letters, digits, '.', '_' and '-': it is part of every UPD file name"
        }
        if (!(params.upd_af_field.toString() ==~ /[A-Za-z0-9_]+/)) {
            recordFailedRun("invalid upd_af_field")
            exit 1, "ERROR: upd_af_field '${params.upd_af_field}' is not an INFO field name"
        }
        def gnomad = params.gnomad_file.toString()
        if (!new File(gnomad).exists() || !(new File("${gnomad}.csi").exists() || new File("${gnomad}.tbi").exists())) {
            recordFailedRun("upd gnomad_file or its index not found")
            exit 1, "ERROR: the 'upd' step cannot find gnomad_file ${gnomad} with a .csi or .tbi index"
        }
    }

    // The de novo step reads the Wombat de novo table of denovo_wombat_config with the mask bundle
    // of denovo_masks, and names every file after denovo_label
    if ('denovo' in RunContext.steps) {
        def missing_denovo_params = ['denovo_label', 'denovo_masks', 'denovo_wombat_config', 'vep_config_name', 'ref'].findAll { key -> !params[key] }
        if (missing_denovo_params) {
            recordFailedRun("denovo step is missing ${missing_denovo_params.join(', ')}")
            exit 1, "ERROR: the 'denovo' step requires ${missing_denovo_params.join(', ')} to be set"
        }
        if (!(params.denovo_label.toString() ==~ /[A-Za-z0-9_.-]+/)) {
            recordFailedRun("invalid denovo_label")
            exit 1, "ERROR: denovo_label '${params.denovo_label}' may only hold letters, digits, '.', '_' and '-': it is part of every de novo file name"
        }
        def masks = params.denovo_masks.toString()
        def unreadable = ['MANIFEST.tsv', 'union.bed.gz', 'union.bed.gz.tbi'].findAll { name -> !new File(masks, name).isFile() }
        if (unreadable) {
            recordFailedRun("denovo_masks is not a mask bundle")
            exit 1, "ERROR: denovo_masks ${masks} is not a mask bundle (scripts/denovo/build_mask_bundle): it lacks ${unreadable.join(', ')}"
        }
        def configs = (params.wombat_config_list ?: []).collect { config_file -> config_file.toString().replaceAll(/\.ya?ml$/, '') }
        if (!(params.denovo_wombat_config.toString() in configs)) {
            // Not an error: the tables on disk are read as they are, but nothing will refresh them
            log.warn "denovo_wombat_config '${params.denovo_wombat_config}' is not in wombat_config_list: the de novo step reads the Wombat tables on disk, and none is made again"
        }
    }

    // The annotation step's rare/common split. Its label is part of every file from the split
    // down (lib/SplitLabel.groovy); the split it stands for is bound to it in
    // families/annotation_splits.tsv the first time it is used, and a run asking that label
    // for another field or threshold is refused: the families already split would keep the
    // old split without notice.
    if ('annotation' in RunContext.steps) {
        def label_problem = SplitLabel.problem(params.gnomad_split_label)
        if (label_problem) {
            recordFailedRun("invalid gnomad_split_label")
            exit 1, "ERROR: ${label_problem}"
        }
        def missing_split_params = ['gnomad_file', 'gnomad_filter_field', 'gnomad_filter_threshold'].findAll { key -> !params[key] }
        if (missing_split_params) {
            recordFailedRun("annotation step is missing ${missing_split_params.join(', ')}")
            exit 1, "ERROR: the 'annotation' step requires ${missing_split_params.join(', ')} to be set"
        }
        def split_label = (params.gnomad_split_label ?: '').toString()
        def split_record = new File("${params.data}/families/${SplitLabel.RECORD_NAME}")
        def recorded = SplitLabel.find(SplitLabel.readRecord(split_record), split_label)
        def split_conflict = SplitLabel.conflict(recorded, params.gnomad_filter_field, params.gnomad_filter_threshold)
        if (split_conflict) {
            recordFailedRun("the rare/common split differs from the one recorded for its label")
            exit 1, "ERROR: ${split_conflict} (${split_record})"
        }
        if (recorded == null && !isRehearsalRun()) {
            if (!split_record.exists()) {
                split_record.parentFile.mkdirs()
                split_record.text = SplitLabel.recordHeader() + '\n'
            }
            split_record << SplitLabel.recordLine(split_label, params.gnomad_filter_field, params.gnomad_filter_threshold,
                                                  params.gnomad_file, isoTimestamp(new Date()), params.cohort_name) + '\n'
            log.info "Recorded the rare/common split ${split_label ?: '(unlabelled)'} = ${params.gnomad_filter_field} < ${params.gnomad_filter_threshold} in ${split_record}"
        }
        RunContext.state.gnomad_split = [label: split_label ?: null, field: params.gnomad_filter_field.toString(),
                                         threshold: params.gnomad_filter_threshold.toString(),
                                         gnomad_file: params.gnomad_file.toString()]
    }

    // deepvariant_sample calls chrX and chrY haploid outside GRCh38's PARs (a BED of the
    // repository), on contigs of those names. Checked on the reference's index when there is
    // one: a stub run's is empty, and DeepVariant itself stops on a missing one.
    if ('deepvariant_sample' in RunContext.steps && params.ref &&
            (params.deepvariant_haploid == null || asBoolean(params.deepvariant_haploid))) {
        def fai = new File("${params.ref}.fai")
        if (fai.length() > 0) {
            def lengths = fai.readLines().collectEntries { line ->
                def cols = line.split('\t')
                [cols[0], cols.size() > 1 ? cols[1] : '']
            }
            if (lengths.chrX != '156040895' || lengths.chrY != '57227415') {
                recordFailedRun("deepvariant_haploid needs GRCh38")
                exit 1, "ERROR: deepvariant_haploid calls chrX and chrY haploid outside GRCh38's PARs, and ${params.ref} is not GRCh38 (chrX ${lengths.chrX ?: 'absent'}, chrY ${lengths.chrY ?: 'absent'}) - set deepvariant_haploid: false for this reference"
            }
        }
    }

    // The cohort frequency step names every file after freq_label, and reads the reference's
    // index for the chromosome lengths of the AN arrays
    if ('freq' in RunContext.steps) {
        def missing_freq_params = ['freq_label', 'ref'].findAll { key -> !params[key] }
        if (missing_freq_params) {
            recordFailedRun("freq step is missing ${missing_freq_params.join(', ')}")
            exit 1, "ERROR: the 'freq' step requires ${missing_freq_params.join(', ')} to be set"
        }
        if (!(params.freq_label.toString() ==~ /[A-Za-z0-9_.-]+/)) {
            recordFailedRun("invalid freq_label")
            exit 1, "ERROR: freq_label '${params.freq_label}' may only hold letters, digits, '.', '_' and '-': it is part of every frequency file name"
        }
        if (params.freq_snapshot) {
            if (!(params.freq_snapshot.toString() ==~ /[A-Za-z0-9_.-]+/)) {
                recordFailedRun("invalid freq_snapshot")
                exit 1, "ERROR: freq_snapshot '${params.freq_snapshot}' may only hold letters, digits, '.', '_' and '-': it names a directory"
            }
            def snapshot_dir = new File("${params.data}/cohorts/${params.cohort_name}/freq/${params.freq_label}/snapshots/${params.freq_snapshot}")
            if (snapshot_dir.exists()) {
                recordFailedRun("freq_snapshot exists")
                exit 1, "ERROR: freq_snapshot '${params.freq_snapshot}' exists (${snapshot_dir}): a snapshot is never replaced; choose another name, or delete it first"
            }
        }
        if (params.freq_exclude) {
            def problem = freqReadExclude(params.freq_exclude.toString())[1]
            if (problem) {
                recordFailedRun("invalid freq_exclude")
                exit 1, "ERROR: freq_exclude ${params.freq_exclude}: ${problem}"
            }
        }
        if (!new File("${params.ref}.fai").isFile()) {
            recordFailedRun("freq reference index not found")
            exit 1, "ERROR: the 'freq' step cannot find the reference index ${params.ref}.fai"
        }
    }

    // The annotation step's engine: VEP with its LOFTEE plugin, or fastVEP then loftee (FASTVEP_LOFTEE),
    // which reads a compiled transcript cache, the GFF3 and GTF it came from, VEP's cache directory
    // for the known variants, and LOFTEE's data files
    if ('annotation' in RunContext.steps) {
        if (!(params.annotation_engine in ['vep', 'fastvep'])) {
            recordFailedRun("invalid annotation_engine")
            exit 1, "ERROR: annotation_engine is '${params.annotation_engine}': it must be 'vep' or 'fastvep'"
        }
        if (params.annotation_engine == 'fastvep') {
            def fastvep_files = ['fastvep_gff3', 'fastvep_transcript_cache', 'fastvep_fasta', 'fastvep_cache_dir', 'loftee_gtf', 'loftee_resources']
            def missing_fastvep_params = fastvep_files.findAll { key -> !params[key] }
            if (missing_fastvep_params) {
                recordFailedRun("annotation_engine fastvep is missing ${missing_fastvep_params.join(', ')}")
                exit 1, "ERROR: annotation_engine 'fastvep' requires ${missing_fastvep_params.join(', ')} to be set"
            }
            def absent_fastvep_files = fastvep_files.findAll { key -> !new File(params[key].toString()).exists() }
            if (absent_fastvep_files) {
                recordFailedRun("annotation_engine fastvep cannot find ${absent_fastvep_files.join(', ')}")
                exit 1, "ERROR: annotation_engine 'fastvep' cannot find ${absent_fastvep_files.collect { key -> "${key} ${params[key]}" }.join(', ')}"
            }
        }
    }

    // The cohort's `resources:` overrides are only read by sized() in nextflow.config, task by task,
    // so a typo there would surface hours into the run, or - for a key that matches nothing - never.
    // project_resources is the project file's resources: block, applied first (run_pipeline.sh
    // renames it when it writes the effective parameters file)
    def process_names = ResourceOverrides.processNames(projectDir.toFile())
    // containsKey first: reading an unset params key, even with get(), logs a warning every run.
    def ceilings = [memory: params.max_memory, cpus: params.max_cpus, time: params.max_time]
    def resource_check = ResourceOverrides.check(params.containsKey('resources') ? params.resources : null, process_names, ceilings)
    def project_check = ResourceOverrides.check(params.containsKey('project_resources') ? params.project_resources : null, process_names, ceilings)
    // What both report is about the ceilings, which each check looks at: said once
    def in_project = { String text -> "in the project parameters file, ${text}".toString() }
    (resource_check.warnings + project_check.warnings.findAll { !(it in resource_check.warnings) }.collect(in_project)).each { log.warn(it) }
    def resource_errors = resource_check.errors + project_check.errors.findAll { !(it in resource_check.errors) }.collect(in_project)
    if (resource_errors) {
        recordFailedRun("invalid resources: ${resource_errors.join('; ')}")
        exit 1, "ERROR: invalid resources in the parameters file:\n  ${resource_errors.join('\n  ')}"
    }
}

/*
========================================================================================
    MAIN WORKFLOW
========================================================================================
*/

workflow {

    validateParams()

    // Registered once the parameters are known to be sound, as the script-level handler it
    // replaces was. The run's metadata is held in a variable: inside the handler, `workflow`
    // is null by then. See recordRunCompletion.
    def run = workflow
    run.onComplete { recordRunCompletion(run.success) }

    // Read and validate pedigree file. The pedigree lives in the cohort directory, next to the
    // parameters file and the cohort's outputs, so that convention is the default and only a
    // pedigree kept somewhere else needs the parameter set at all.
    def pedigree_file = params.pedigree ?: "${params.data}/cohorts/${params.cohort_name}/${params.cohort_name}.pedigree.tsv"
    // Stashed before the existence check so a failure record can still name the path it wanted
    RunContext.state.pedigree_file = pedigree_file

    if (!new File(pedigree_file).exists()) {
        recordFailedRun("pedigree file not found: ${pedigree_file}")
        // Which of the two it is changes what the operator has to fix, so say so
        def hint = params.pedigree
            ? " (from the pedigree parameter)"
            : " (default location for cohort '${params.cohort_name}' - set pedigree: to read it from elsewhere)"
        exit 1, "ERROR: Pedigree file not found: ${pedigree_file}${hint}"
    }
    
    log.info """
    ========================================================================================
                            GHFC WGS Family-based Pipeline
    ========================================================================================
    Pedigree file    : ${pedigree_file}
    Data directory   : ${params.data}
    Steps to run     : ${RunContext.steps.join(', ')}
    Reference        : ${params.ref_name}
    Aligner          : ${params.aligner}
    Work directory   : ${workflow.workDir}
    VEP Config Name  : ${params.vep_config_name} (${params.annotation_engine == 'fastvep' ? 'fastVEP + loftee' : params.vep_config})
    ========================================================================================
    """
    
    // Parse pedigree file
    def pedigree_data = parsePedigreeFile(pedigree_file)
    def families = pedigree_data.families
    def individuals = pedigree_data.individuals
    def family_members = pedigree_data.family_members
    RunContext.state.pedigree_data = pedigree_data

    log.info "Found ${families.size()} families with ${individuals.size()} individuals total"

    // Families another cohort of the data directory lists with other rows: held, or the run
    // stopped, before anything is planned for them
    checkPedigreeConflicts(pedigree_file)
    
    // --clean-stale-families reaches Nextflow as clean_stale_families; cleanStaleFamilies is
    // the camelCase spelling Nextflow produces when the hyphenated flag bypasses the wrapper
    def clean_requested = asBoolean(params.clean_stale_families) || asBoolean(params.cleanStaleFamilies)

    // Check existing files and determine what needs to be done.
    // Quiet on this pass when a clean is coming: its per-sample messages describe a tree that
    // is about to change, and the rebuild below re-emits them against the one the run uses.
    def analysis_plan = createAnalysisPlan(families, individuals, family_members, clean_requested)

    // Resolve the input files behind every individual with no CRAM, once. The guard below and
    // the channels built afterwards need it, the run-state report is built from it, and the
    // clean cannot judge a drifted family without it.
    //
    // Before the clean, and reused after it. That is sound only because the CRAM-less set
    // this scan is keyed on cannot change when family VCFs are deleted - so the verdicts stay
    // valid for the rebuilt plan, and the directory globs happen once.
    def resolved_inputs = resolveAlignmentInputs(analysis_plan)
    RunContext.state.alignment_scan = resolved_inputs

    if (clean_requested) {
        if (!params.vep_config_name) {
            // Every annotation and wombat path is named after it. Unset, they would all be
            // built as '...rare.null...', deleteIfExists would quietly match nothing, and the
            // clean would report success having removed only the deepvariant_family files.
            recordFailedRun("clean_stale_families requires vep_config_name")
            exit 1, "ERROR: clean_stale_families needs vep_config_name to know which annotation and wombat outputs belong to a family - set it in the parameters file"
        }
        if (analysis_plan.pedigree_drift) {
            RunContext.state.stale_family_clean = cleanStaleFamilies(analysis_plan, resolved_inputs, family_members)
            // A rehearsal deleted nothing, so re-planning would have the run proceed as
            // though the outputs were gone when every one of them is still there
            if (RunContext.state.stale_family_clean.families_cleaned &&
                !RunContext.state.stale_family_clean.rehearsal) {
                analysis_plan = createAnalysisPlan(families, individuals, family_members)
            }
        } else {
            log.info "clean_stale_families is set, but no family has stale outputs - nothing to clean"
        }
    }
    // clean_ploidy_stale_families: the same clean, for the families whose joint call was built
    // before a member's chrX and chrY were called again. A flag of its own: nearly every family
    // has a male, so this is most of a cohort, and repairing a drifted pedigree must not start it.
    if (asBoolean(params.clean_ploidy_stale_families)) {
        if (!params.vep_config_name) {
            recordFailedRun("clean_ploidy_stale_families requires vep_config_name")
            exit 1, "ERROR: clean_ploidy_stale_families needs vep_config_name to know which annotation and wombat outputs belong to a family - set it in the parameters file"
        }
        if (analysis_plan.ploidy_stale) {
            def ploidy_clean = cleanStaleFamilies(analysis_plan, resolved_inputs, family_members, analysis_plan.ploidy_stale)
            if (ploidy_clean.families_cleaned && !ploidy_clean.rehearsal) {
                analysis_plan = createAnalysisPlan(families, individuals, family_members)
            }
        } else {
            log.info "clean_ploidy_stale_families is set, but no family's joint call is behind its members' chrX and chrY - nothing to clean"
        }
    }
    RunContext.state.plan = analysis_plan

    // Display analysis summary. After a clean this describes the tree the run will actually
    // work on, and any family still listed as drifted is one the clean refused.
    displayAnalysisSummary(analysis_plan, resolved_inputs, RunContext.state.stale_family_clean)

    // Stale family outputs are wrong results rather than missing ones, so the run can be
    // stopped on them. Warning is the default deliberately: a cohort whose pedigree has
    // drifted should not silently become unrunnable without the operator asking for that.
    // Evaluated after the clean, so the two together mean "fix what you can, stop on the rest".
    if (asBoolean(params.pedigree_strict) && analysis_plan.pedigree_drift) {
        def n = analysis_plan.pedigree_drift.size()
        recordFailedRun("${n} ${n == 1 ? 'family has' : 'families have'} stale outputs and pedigree_strict is set")
        exit 1, "ERROR: ${n} ${n == 1 ? 'family has' : 'families have'} stale outputs and pedigree_strict is set - see the STALE FAMILY OUTPUTS summary above"
    }

    // Validate that required steps are available
    validateStepsAvailability(analysis_plan, resolved_inputs, family_members)

    // Validation passed and real work is about to start. Nothing fires on a SLURM walltime
    // kill or a Ctrl-C, so this marker is what makes such a death visible afterwards: the
    // record stays 'running' forever, and the next run turns it into 'interrupted'.
    recordRunState(status: 'running', measured: 'before')
    startRunProgress(analysis_plan)
    
    // Create channels for different steps
    def channels = createChannels(analysis_plan, resolved_inputs)
    
    // Run alignment if needed and allowed
    // Also entered when CRAMs exist but their coverage bedgraphs are missing, in which case only
    // MOSDEPTH/TABIX_INDEX run - no realignment is triggered.
    if ((analysis_plan.alignment.needed.size() > 0 || analysis_plan.alignment.need_bedgraph.size() > 0) && 'alignment' in RunContext.steps) {
        if (analysis_plan.alignment.needed.size() > 0) {
            log.info "Running alignment for ${analysis_plan.alignment.needed.size()} individuals..."
        }
        if (analysis_plan.alignment.need_bedgraph.size() > 0) {
            log.info "Generating coverage bedgraphs for ${analysis_plan.alignment.need_bedgraph.size()} existing CRAMs..."
        }

        ALIGNMENT(
            channels.fastq_files,
            channels.cram_37_files,
            channels.cram_38_files,
            channels.bedgraph_only_crams
        )

        aligned_crams = ALIGNMENT.out.crams
        aligned_bedgraphs = ALIGNMENT.out.bedgraphs
    } else {
        aligned_crams = Channel.empty()
        aligned_bedgraphs = Channel.empty()
    }
    
    // Collect all available CRAM files (existing + newly aligned)
    all_available_crams = channels.existing_crams.mix(aligned_crams ?: Channel.empty())
    
    // Run the CNV coverage if needed and allowed. Like mei it reads the CRAMs, existing and newly
    // aligned; a sample with no CRAM is left out rather than sent to alignment. Before
    // DeepVariant: a sample's coverage sex decides which of chrX and chrY are called haploid.
    cnv_new_coverage = Channel.empty()
    if ((analysis_plan.cnv_coverage.needed.size() > 0 || analysis_plan.cnv_coverage.need_fit) &&
        'cnv_coverage' in RunContext.steps) {

        def cnv_tasks = []
        if (analysis_plan.cnv_coverage.needed.size() > 0) {
            cnv_tasks.add("coverage for ${analysis_plan.cnv_coverage.needed.size()} individuals")
        }
        if (analysis_plan.cnv_coverage.need_fit) {
            cnv_tasks.add("cohort fit")
        }
        log.info "Running CNV coverage: ${cnv_tasks.join(', ')}..."

        def cnv_panel_ref = analysis_plan.cnv_coverage.need_fit ? readCnvPanel() : null
        CNV_COVERAGE(
            all_available_crams,
            pedigree_file,
            analysis_plan.cnv_coverage.needed,
            analysis_plan.cnv_coverage.existing,
            analysis_plan.cnv_coverage.need_fit,
            analysis_plan.cnv_coverage.fit_snapshot,
            cnv_panel_ref ? [dir: cnv_panel_ref.dir, version: cnv_panel_ref.version] : null
        )
        cnv_new_coverage = CNV_COVERAGE.out.coverage
    }

    // Run DeepVariant sample workflow if needed and allowed
    if (analysis_plan.deepvariant_sample.needed.size() > 0 && 'deepvariant_sample' in RunContext.steps) {
        log.info "Running DeepVariant sample workflow for ${analysis_plan.deepvariant_sample.needed.size()} individuals..."
        
        // Filter CRAM files for individuals that need DeepVariant
        deepvariant_crams = all_available_crams
            .filter { barcode, cram, crai -> 
                barcode in analysis_plan.deepvariant_sample.needed 
            }
        
        DEEPVARIANT_SAMPLE(deepvariant_crams, analysis_plan.deepvariant_sample.ploidy, cnv_new_coverage)
        
        deepvariant_gvcfs = DEEPVARIANT_SAMPLE.out.gvcf
        deepvariant_vafs = DEEPVARIANT_SAMPLE.out.vaf_bedgraph
        deepvariant_ploidy = DEEPVARIANT_SAMPLE.out.ploidy
    } else {
        deepvariant_gvcfs = Channel.empty()
        deepvariant_vafs = Channel.empty()
        deepvariant_ploidy = Channel.empty()
    }
    
    // chrX and chrY of samples called before they were genotyped haploid, called again and
    // spliced into the files they have (deepvariant_sex_recall). Their gVCFs reach the steps
    // below from this workflow, once they are the new ones.
    def sex_recalled = analysis_plan.deepvariant_sample.sex_recall
    if (sex_recalled && 'deepvariant_sample' in RunContext.steps) {
        log.info "Calling chrX and chrY again for ${sex_recalled.size()} individuals..."
        DEEPVARIANT_SEX_RECALL(all_available_crams, analysis_plan.deepvariant_sample.ploidy.recall)
        deepvariant_gvcfs = deepvariant_gvcfs.mix(DEEPVARIANT_SEX_RECALL.out.gvcf)
        deepvariant_ploidy = deepvariant_ploidy.mix(DEEPVARIANT_SEX_RECALL.out.ploidy)
    }

    // Collect all available gVCF files (existing + newly created)
    all_available_gvcfs = channels.existing_gvcfs
        .filter { barcode, _gvcf, _tbi -> !(barcode in sex_recalled) }
        .mix(deepvariant_gvcfs ?: Channel.empty())
    
    // Run family calling, normalization, and pedigree extraction if needed and allowed
    family_vcfs_output = Channel.empty()
    normalized_bcfs_output = Channel.empty()
    family_pedigrees_output = Channel.empty()
    // Families whose pedigree file is out of date and are not called again in this run: only their
    // pedigree file is written again
    def outdated_pedigrees = analysis_plan.family_pedigree.outdated.keySet() as List
    def pedigree_rewrites = outdated_pedigrees.findAll { !(it in analysis_plan.deepvariant_family.needed) }
    if ((analysis_plan.deepvariant_family.needed.size() > 0 || pedigree_rewrites) && 'deepvariant_family' in RunContext.steps) {
        log.info "Running family calling, normalization, and pedigree extraction for ${analysis_plan.deepvariant_family.needed.size()} families, and rewriting ${pedigree_rewrites.size()} out-of-date family pedigrees..."
        
        // Each member's haploid contigs, as its gVCF was called (its record on disk) or is
        // called in this run: written beside the joint call, as what it was built from
        gvcf_ploidy = Channel.fromList(
                analysis_plan.deepvariant_sample.recorded.collect { barcode, contigs -> tuple(barcode, contigs) })
            .mix(deepvariant_ploidy)
            .unique { barcode, _contigs -> barcode }

        // Group gVCF files by family
        family_gvcfs = all_available_gvcfs
            .filter { barcode, _gvcf, _tbi ->
                family_members[barcode] in analysis_plan.deepvariant_family.needed
            }
            .join(gvcf_ploidy)
            .map { barcode, gvcf, tbi, contigs ->
                [family_members[barcode], barcode, gvcf, tbi, contigs]
            }
            .groupTuple(by: 0)
        
        DEEPVARIANT_FAMILY(family_gvcfs, pedigree_file, outdated_pedigrees, pedigree_rewrites)
        family_vcfs_output = DEEPVARIANT_FAMILY.out.family_vcfs
        normalized_bcfs_output = DEEPVARIANT_FAMILY.out.normalized_bcfs
        family_pedigrees_output = DEEPVARIANT_FAMILY.out.family_pedigrees
    }
    
    // Run annotation (gnomAD annotation, filtering, VEP) if needed and allowed
    annotation_common_bcfs_output = Channel.empty()
    annotation_rare_vcfs_output = Channel.empty()
    if (analysis_plan.annotation.needed.size() > 0 && 'annotation' in RunContext.steps) {
        log.info "Running annotation for ${analysis_plan.annotation.needed.size()} families..."
        
        // Get all available normalized family BCFs (existing + newly created)
        all_available_normalized_bcfs = channels.existing_normalized_bcfs.mix(normalized_bcfs_output ?: Channel.empty())
        
        // Filter for families that need annotation
        annotation_bcfs = all_available_normalized_bcfs
            .filter { fid, bcf, csi -> 
                fid in analysis_plan.annotation.needed 
            }
        
        // Get all available family pedigrees (existing + newly created)
        all_available_family_pedigrees = channels.existing_family_pedigrees.mix(family_pedigrees_output ?: Channel.empty())
        
        // Filter for families that need annotation
        annotation_pedigrees = all_available_family_pedigrees
            .filter { fid, pedigree -> 
                fid in analysis_plan.annotation.needed 
            }
        
        ANNOTATION(annotation_bcfs, annotation_pedigrees)
        annotation_common_bcfs_output = ANNOTATION.out.filtered_common_bcfs
        annotation_annotated_bcfs_output = ANNOTATION.out.fully_annotated_bcfs
        annotation_rare_vcfs_output = ANNOTATION.out.rare_vcfs
    } else {
        annotation_annotated_bcfs_output = Channel.empty()
    }
    
    // Run Wombat analysis if needed and allowed
    wombat_output = Channel.empty()
    if (analysis_plan.wombat.needed.size() > 0 && 'wombat' in RunContext.steps) {
        log.info "Running Wombat analysis for ${analysis_plan.wombat.needed.size()} families..."
        
        // Get all available annotated BCFs (existing + newly created)
        all_available_annotated_bcfs = channels.existing_annotated_bcfs.mix(annotation_annotated_bcfs_output ?: Channel.empty())
        
        // Filter for families that need Wombat
        wombat_bcfs = all_available_annotated_bcfs
            .filter { fid, bcf, csi -> 
                fid in analysis_plan.wombat.needed 
            }
        
        // Get all available normalized BCFs (existing + newly created)
        all_available_normalized_bcfs_wombat = channels.existing_normalized_bcfs.mix(normalized_bcfs_output ?: Channel.empty())

        // Filter for families that need Wombat
        wombat_normalized_bcfs = all_available_normalized_bcfs_wombat
            .filter { fid, bcf, csi ->
                fid in analysis_plan.wombat.needed
            }

        // Each family's pedigree comes from the plan, not from its {FID}.pedigree.tsv: the cohort's
        // rows of the family, and the snapshot that records them beside each table
        WOMBAT(wombat_bcfs, analysis_plan.wombat.inputs, wombat_normalized_bcfs, analysis_plan.wombat.need_bcf2parquet)
        wombat_output = WOMBAT.out.wombat_outputs
    }
    
    // Run cohort common variants merge if needed and allowed
    if (analysis_plan.snvs_cohort.needed.size() > 0 && 'snvs_cohort' in RunContext.steps) {
        log.info "Running cohort: common variants BCF merge..."
        
        // Get all available common filtered BCFs (existing + newly created)
        if (analysis_plan.annotation.needed.size() > 0 && 'annotation' in RunContext.steps) {
            // Mix existing BCFs with newly created ones
            all_available_common_bcfs = channels.existing_common_filtered_bcfs.mix(annotation_common_bcfs_output)
        } else {
            // Use only existing BCFs if no new ones were created
            all_available_common_bcfs = channels.existing_common_filtered_bcfs
        }
        
        SNVS_COHORT(all_available_common_bcfs,
                    analysis_plan.snvs_cohort.need_bcf_merge,
                    families,
                    analysis_plan.annotation.needed)
    }
    
    // Run the cohort wombat merges if needed and allowed
    wombat_cohort_output = channel.empty()
    if (analysis_plan.wombat_cohort.needed.size() > 0 && 'wombat_cohort' in RunContext.steps) {
        def wombat_merge_count = analysis_plan.wombat_cohort.need_merges.count { k, v -> v == true }
        log.info "Running cohort: wombat merge (${wombat_merge_count} configs)..."
        
        // Get all available Wombat files (existing + newly created)
        all_available_wombat_files = channels.existing_wombat_files.mix(wombat_output ?: Channel.empty())
        
        WOMBAT_COHORT(all_available_wombat_files,
                      analysis_plan.wombat_cohort.need_merges,
                      families,
                      analysis_plan.wombat.needed)
        wombat_cohort_output = WOMBAT_COHORT.out.cohort_wombat_tsv
    }
    
    // Run ExpansionHunter if needed and allowed. Like wisecondorx it reads the CRAMs, existing
    // and newly aligned; a sample with no CRAM is left out rather than sent to alignment.
    if ((analysis_plan.expansionhunter.needed.size() > 0 ||
         analysis_plan.expansionhunter.need_family.size() > 0 ||
         analysis_plan.expansionhunter.need_cohort_merge ||
         analysis_plan.expansionhunter.need_reviewer.size() > 0) && 'expansionhunter' in RunContext.steps) {

        def eh_tasks = []
        if (analysis_plan.expansionhunter.needed.size() > 0) {
            eh_tasks.add("calls for ${analysis_plan.expansionhunter.needed.size()} individuals")
        }
        if (analysis_plan.expansionhunter.need_family.size() > 0) {
            eh_tasks.add("family merge for ${analysis_plan.expansionhunter.need_family.size()} families")
        }
        if (analysis_plan.expansionhunter.need_cohort_merge) {
            eh_tasks.add("cohort merge")
        }
        if (analysis_plan.expansionhunter.need_reviewer.size() > 0) {
            eh_tasks.add("REViewer pileups for ${analysis_plan.expansionhunter.need_reviewer.size()} individuals")
        }
        log.info "Running ExpansionHunter: ${eh_tasks.join(', ')}..."

        EXPANSIONHUNTER(
            all_available_crams,
            pedigree_data.sex,
            pedigree_data.family_members,
            pedigree_file,
            analysis_plan.expansionhunter.needed,
            analysis_plan.expansionhunter.existing,
            analysis_plan.expansionhunter.need_family,
            analysis_plan.expansionhunter.family_existing,
            analysis_plan.expansionhunter.need_cohort_merge,
            analysis_plan.expansionhunter.need_reviewer,
            analysis_plan.expansionhunter.snapshots
        )
    }

    // Run MEGAnE if needed and allowed. Like expansionhunter it reads the CRAMs, existing and
    // newly aligned; a sample with no CRAM is left out rather than sent to alignment.
    if ((analysis_plan.mei.needed.size() > 0 ||
         analysis_plan.mei.need_family.size() > 0 ||
         analysis_plan.mei.need_cohort_merge) && 'mei' in RunContext.steps) {

        def mei_tasks = []
        if (analysis_plan.mei.needed.size() > 0) {
            mei_tasks.add("calls for ${analysis_plan.mei.needed.size()} individuals")
        }
        if (analysis_plan.mei.need_family.size() > 0) {
            mei_tasks.add("joint calling of ${analysis_plan.mei.need_family.size()} families")
        }
        if (analysis_plan.mei.need_cohort_merge) {
            mei_tasks.add("cohort scoring")
        }
        log.info "Running MEI (MEGAnE): ${mei_tasks.join(', ')}..."

        MEI(
            all_available_crams,
            pedigree_data.family_members,
            pedigree_file,
            analysis_plan.mei.needed,
            analysis_plan.mei.existing,
            analysis_plan.mei.need_family,
            analysis_plan.mei.family_existing,
            analysis_plan.mei.snapshots,
            analysis_plan.mei.need_cohort_merge,
            analysis_plan.mei.cohort_snapshot,
            meiGtf()
        )
    }

    // Build the CNV control panel if needed and allowed, from every sample's coverage, this run's
    // and the existing ones
    if (analysis_plan.cnv_panel.needed && 'cnv_panel' in RunContext.steps) {
        log.info "Building CNV panel v${params.cnv_panel_version} from ${analysis_plan.cnv_coverage.existing.size() + analysis_plan.cnv_coverage.needed.size()} samples..."
        CNV_PANEL(
            cnv_new_coverage,
            pedigree_file,
            analysis_plan.cnv_coverage.needed,
            analysis_plan.cnv_coverage.existing,
            false
        )
    }

    // Run SVengers if needed and allowed. Like cnv_coverage it reads the CRAMs, existing and newly
    // aligned, and also this run's alignment depth tracks and deepvariant_sample VAF tracks.
    svengers_waves = Channel.empty()
    svengers_wave_qc = channel.empty()
    if ((analysis_plan.svengers.needed.size() > 0 || analysis_plan.svengers.need_wave.size() > 0) &&
        'svengers' in RunContext.steps) {
        def svengers_tasks = ["calls for ${analysis_plan.svengers.needed.size()} individuals"]
        if (analysis_plan.svengers.need_wave.size() > 0) {
            svengers_tasks.add("wave QC for ${analysis_plan.svengers.need_wave.size()} called before")
        }
        if (analysis_plan.svengers.need_allmq.size() > 0) {
            svengers_tasks.add("every-MAPQ depth tracks for ${analysis_plan.svengers.need_allmq.size()}")
        }
        if (analysis_plan.svengers.need_depth.size() > 0) {
            svengers_tasks.add("MAPQ 40 depth tracks for ${analysis_plan.svengers.need_depth.size()}")
        }
        log.info "Running SVengers: ${svengers_tasks.join(', ')}..."

        SVENGERS(
            all_available_crams,
            aligned_bedgraphs,
            deepvariant_vafs,
            analysis_plan.svengers.needed,
            analysis_plan.svengers.need_allmq,
            analysis_plan.svengers.need_depth,
            analysis_plan.svengers.depth_from_alignment,
            analysis_plan.svengers.vaf_from_deepvariant,
            analysis_plan.svengers.need_wave
        )
        svengers_waves = SVENGERS.out.waves
        svengers_wave_qc = SVENGERS.out.wave_qc
    }

    // Run WisecondorX predict if needed and allowed. After the svengers step, whose wave QC and
    // wave tracks it reads for the samples whose coverage wave it divides out. Its predictions
    // go to the genome QC too, for CNV_NOISY and CNV_FRAGMENTED.
    wisecondorx_predicts = channel.empty()
    if ((analysis_plan.wisecondorx.needed.size() > 0 || 
         analysis_plan.wisecondorx.need_family_merge.any { k, v -> v == true } || 
         analysis_plan.wisecondorx.need_family_annotate.any { k, v -> v == true } || 
         analysis_plan.wisecondorx.need_cohort_merge) && 'wisecondorx' in RunContext.steps) {
        
        def tasks = []
        if (analysis_plan.wisecondorx.needed.size() > 0) {
            tasks.add("predict for ${analysis_plan.wisecondorx.needed.size()} individuals")
        }
        def family_merge_count = analysis_plan.wisecondorx.need_family_merge.count { k, v -> v == true } ?: 0
        if (family_merge_count > 0) {
            tasks.add("family merge for ${family_merge_count} families")
        }
        def family_annotate_count = analysis_plan.wisecondorx.need_family_annotate.count { k, v -> v == true } ?: 0
        if (family_annotate_count > 0) {
            tasks.add("family annotation for ${family_annotate_count} families")
        }
        if (analysis_plan.wisecondorx.need_cohort_merge) {
            tasks.add("cohort merge")
        }
        log.info "Running WisecondorX: ${tasks.join(', ')}..."
        if (analysis_plan.wisecondorx.needed.size() > 0) {
            log.info "  - NPZ conversion needed for ${analysis_plan.wisecondorx.need_npz.size()} individuals"
            log.info "  - Predict needed for ${analysis_plan.wisecondorx.need_predict.size()} individuals " +
                "(${analysis_plan.wisecondorx.wave_on_disk.count { _b, w -> w.wave } + analysis_plan.wisecondorx.wave_from_run.size()} with a coverage wave they may divide out)"
        }
        
        // Filter CRAM files for individuals that need NPZ conversion
        wisecondorx_crams = all_available_crams
            .filter { barcode, cram, crai -> 
                barcode in analysis_plan.wisecondorx.need_npz
            }
        
        // Run WisecondorX workflow with existing NPZ files and CRAMs that need conversion
        WISECONDORX(
            wisecondorx_crams,
            channels.existing_npz_files,
            analysis_plan.wisecondorx.need_predict,
            svengers_wave_qc,
            svengers_waves,
            analysis_plan.wisecondorx.wave_on_disk,
            analysis_plan.wisecondorx.wave_from_run,
            pedigree_data.family_members,
            analysis_plan.wisecondorx.need_family_merge,
            analysis_plan.wisecondorx.need_family_annotate,
            analysis_plan.wisecondorx.need_cohort_merge,
            pedigree_data.families
        )
        wisecondorx_predicts = WISECONDORX.out.predict_results
            .map { barcode, aberrations, statistics, _segments, _bins, _json -> tuple(barcode, aberrations, statistics) }
    }

    // The corrected coverage, after the svengers step whose wave tracks it may read, and the
    // corrected panel from it
    cnv_new_corrected = Channel.empty()
    if (analysis_plan.cnv_coverage.need_correct.size() > 0 && 'cnv_coverage' in RunContext.steps) {
        log.info "Running CNV corrected coverage for ${analysis_plan.cnv_coverage.need_correct.size()} individuals " +
            "(${analysis_plan.cnv_coverage.wave_on_disk.size() + analysis_plan.cnv_coverage.wave_from_run.size()} with a coverage wave)..."
        CNV_COVERAGE_CORRECTED(
            cnv_new_coverage,
            svengers_waves,
            analysis_plan.cnv_coverage.need_correct,
            analysis_plan.cnv_coverage.needed,
            analysis_plan.cnv_coverage.wave_on_disk,
            analysis_plan.cnv_coverage.wave_from_run
        )
        cnv_new_corrected = CNV_COVERAGE_CORRECTED.out.coverage
    }
    if (analysis_plan.cnv_panel.corrected_needed && 'cnv_panel' in RunContext.steps) {
        log.info "Building CNV panel v${params.cnv_panel_version}c from ${analysis_plan.cnv_coverage.corrected_existing.size() + analysis_plan.cnv_coverage.need_correct.size()} corrected samples..."
        CNV_PANEL_CORRECTED(
            cnv_new_corrected,
            pedigree_file,
            analysis_plan.cnv_coverage.need_correct,
            analysis_plan.cnv_coverage.corrected_existing,
            true
        )
    }

    sampleqc_cohort_flags = Channel.empty()
    // Run the sample QC if needed and allowed. Like mei it reads the CRAMs, existing and newly
    // aligned, and the sex check reads the coverage JSONs this run's cnv_coverage makes
    if ((analysis_plan.sampleqc.needed.size() > 0 ||
         analysis_plan.sampleqc.need_family.size() > 0 ||
         analysis_plan.sampleqc.need_cohort) && 'sampleqc' in RunContext.steps) {

        def qc_tasks = []
        if (analysis_plan.sampleqc.needed.size() > 0) {
            qc_tasks.add("extracts for ${analysis_plan.sampleqc.needed.size()} individuals")
        }
        if (analysis_plan.sampleqc.need_family.size() > 0) {
            qc_tasks.add("checks of ${analysis_plan.sampleqc.need_family.size()} families")
        }
        if (analysis_plan.sampleqc.need_cohort) {
            qc_tasks.add("cohort tables")
        }
        log.info "Running sample QC: ${qc_tasks.join(', ')}..."

        SAMPLEQC(
            all_available_crams,
            cnv_new_coverage,
            channels.existing_normalized_bcfs.mix(normalized_bcfs_output),
            pedigree_data.family_members,
            analysis_plan.sampleqc
        )
        sampleqc_cohort_flags = SAMPLEQC.out.cohort_tables
            .map { _cohort, _samples, _pairs, flags, _html, _inputs -> flags }
    }

    genomeqc_cohort_samples = Channel.empty()
    // Run the genome QC if needed and allowed. It reads the CRAMs, existing and newly aligned,
    // and the family BCFs, existing and newly called
    if ((analysis_plan.genomeqc.needed.size() > 0 ||
         analysis_plan.genomeqc.units_needed.size() > 0 ||
         analysis_plan.genomeqc.unmapped_needed.size() > 0 ||
         analysis_plan.genomeqc.chimeric_needed.size() > 0 ||
         analysis_plan.genomeqc.need_family.size() > 0 ||
         analysis_plan.genomeqc.need_cohort) && 'genomeqc' in RunContext.steps) {

        def gq_tasks = []
        if (analysis_plan.genomeqc.needed.size() > 0) {
            gq_tasks.add("metrics of ${analysis_plan.genomeqc.needed.size()} individuals")
        }
        if (analysis_plan.genomeqc.units_needed.size() > 0) {
            gq_tasks.add("sequencing units of ${analysis_plan.genomeqc.units_needed.size()} individuals")
        }
        if (analysis_plan.genomeqc.unmapped_needed.size() > 0) {
            gq_tasks.add("unmapped reads of ${analysis_plan.genomeqc.unmapped_needed.size()} individuals")
        }
        if (analysis_plan.genomeqc.chimeric_needed.size() > 0) {
            gq_tasks.add("chimeric pairs of ${analysis_plan.genomeqc.chimeric_needed.size()} individuals")
        }
        if (analysis_plan.genomeqc.need_family.size() > 0) {
            gq_tasks.add("variant profiles of ${analysis_plan.genomeqc.need_family.size()} families")
        }
        if (analysis_plan.genomeqc.need_cohort) {
            gq_tasks.add("cohort tables")
        }
        log.info "Running genome QC: ${gq_tasks.join(', ')}..."

        GENOMEQC(
            all_available_crams,
            channels.existing_normalized_bcfs.mix(normalized_bcfs_output),
            wisecondorx_predicts,
            analysis_plan.genomeqc
        )
        genomeqc_cohort_samples = GENOMEQC.out.cohort_tables
            .map { _cohort, samples, _flags, _inputs -> samples }
    }

    // Run the mito step if needed and allowed. It reads the CRAMs, existing and newly aligned
    if ((analysis_plan.mito.needed.size() > 0 ||
         analysis_plan.mito.need_family.size() > 0 ||
         analysis_plan.mito.need_cohort) && 'mito' in RunContext.steps) {

        def mt_tasks = []
        if (analysis_plan.mito.needed.size() > 0) {
            mt_tasks.add("calls of ${analysis_plan.mito.needed.size()} individuals")
        }
        if (analysis_plan.mito.need_family.size() > 0) {
            mt_tasks.add("lineage and transmission of ${analysis_plan.mito.need_family.size()} families")
        }
        if (analysis_plan.mito.need_cohort) {
            mt_tasks.add("cohort tables")
        }
        log.info "Running mito: ${mt_tasks.join(', ')}..."

        MITO(
            all_available_crams,
            analysis_plan.mito
        )
    }
    
    // Run Extractor if TSV files are provided and step is allowed
    if (analysis_plan.extractor.tsv_count > 0 && 'extractor' in RunContext.steps) {
        log.info "Running Extractor for ${analysis_plan.extractor.tsv_count} TSV files on ${analysis_plan.extractor.families.size()} families / ${analysis_plan.extractor.samples.size()} samples..."
        
        // Create channel from TSV list
        extractor_tsvs = Channel.fromList(params.extractor_tsvs_list)
            .map { tsv_path ->
                def original_filename = file(tsv_path).baseName.replaceAll(/\.(?i)(tsv|txt|csv)$/, '')
                tuple(original_filename, tsv_path)
            }
        
        // Create channel for normalized BCFs (for PROCESS_FAM_BCF)
        norm_bcfs_for_extractor = channels.existing_normalized_bcfs
            .map { fid, bcf, csi ->
                tuple(fid, bcf, csi)
            }
        
        // Create channel for wombat bcf2parquet outputs (for PROCESS_FAM_TSV). The planner
        // records, for every family in the pedigree, whether this file is missing.
        wombat_parquets_for_extractor = Channel.fromList(analysis_plan.wombat.need_bcf2parquet
            .findAll { _fid, missing -> missing == false }
            .collect { fid, _missing ->
                tuple(fid, file("${Sharding.getFamilyDir(params.data, fid)}/wombat/${fid}.${SplitLabel.rare(params)}.${params.vep_config_name}.annotated.parquet"))
            })
        
        // Create channel for gVCFs (for PROCESS_IND_GVCF)
        gvcfs_for_extractor = channels.existing_gvcfs
            .map { barcode, gvcf, tbi ->
                tuple(barcode, gvcf, tbi)
            }
        
        EXTRACTOR(
            extractor_tsvs,
            pedigree_file,
            params.liftover_chain,
            norm_bcfs_for_extractor,
            wombat_parquets_for_extractor,
            gvcfs_for_extractor
        )
    }

    // Run ancestry and PGS if needed and allowed.
    //
    // This reads gVCFs directly rather than any merged call set: the panel sites are
    // genotyped per sample from the gVCF's reference blocks, so a site with coverage
    // and no variant is 0/0 rather than absent. A family's own common_gt.bcf carries
    // only its variant sites - around 57% of the panel for a trio - which is below
    // what admixture accepts and enough to distort the projected PCs.
    ancestry_family_panels = Channel.empty()
    ancestry_family_labels = Channel.empty()
    if ((analysis_plan.ancestry.needed.size() > 0 ||
         analysis_plan.ancestry.need_cohort_merge) && 'ancestry' in RunContext.steps) {

        def ancestry_tasks = []
        if (analysis_plan.ancestry.need_extract.size() > 0) {
            ancestry_tasks.add("panel extraction for ${analysis_plan.ancestry.need_extract.size()} samples")
        }
        def ancestry_merge_count = analysis_plan.ancestry.need_family_merge.count { _fid, needed -> needed == true } ?: 0
        if (ancestry_merge_count > 0) {
            ancestry_tasks.add("family panel merge for ${ancestry_merge_count} families")
        }
        def ancestry_score_count = analysis_plan.ancestry.need_family_score.count { _fid, needed -> needed == true } ?: 0
        if (ancestry_score_count > 0) {
            ancestry_tasks.add("scoring for ${ancestry_score_count} families")
        }
        if (analysis_plan.ancestry.need_cohort_merge) {
            ancestry_tasks.add("cohort table merge")
        }
        log.info "Running ancestry/PGS: ${ancestry_tasks.join(', ')}..."

        ANCESTRY(
            all_available_gvcfs,
            pedigree_data.family_members,
            pedigree_data.families,
            analysis_plan.ancestry.need_extract,
            analysis_plan.ancestry.need_family_merge,
            analysis_plan.ancestry.need_family_score,
            analysis_plan.ancestry.need_cohort_merge
        )
        ancestry_family_panels = ANCESTRY.out.family_panel_gt
        ancestry_family_labels = ANCESTRY.out.family_ancestry
    }

    // Run ROH / inbreeding if needed and allowed.
    //
    // Calls on the ancestry step's family panel, for the same reason ancestry reads gVCFs: ROH
    // calling reads homozygosity from hom-ref sites, which common_gt.bcf does not carry. A
    // family the ancestry step rebuilds in this run takes that run's panel and label; every
    // other family reads its own from disk. The family tables it makes feed the UPD analysis.
    roh_new_tables = Channel.empty()
    if ((analysis_plan.roh.needed.size() > 0 ||
         analysis_plan.roh.need_cohort_merge) && 'roh' in RunContext.steps) {

        def roh_tasks = []
        if (analysis_plan.roh.needed.size() > 0) {
            roh_tasks.add("calling for ${analysis_plan.roh.needed.size()} families")
        }
        if (analysis_plan.roh.need_cohort_merge) {
            roh_tasks.add("cohort table merge")
        }
        log.info "Running ROH/inbreeding: ${roh_tasks.join(', ')}..."

        def roh_panel_name = params.ancestry_panel_name
        def roh_from_ancestry = analysis_plan.roh.from_ancestry
        roh_disk_inputs = Channel.fromList(
            analysis_plan.roh.needed
                .findAll { fid -> !(fid in roh_from_ancestry) }
                .collect { fid ->
                    def dir = "${Sharding.getFamilyDir(params.data, fid)}/ancestry"
                    def bcf = file("${dir}/${fid}.panel_gt.${roh_panel_name}.bcf")
                    tuple(fid, bcf, file("${bcf}.csi"), file("${dir}/${fid}.${roh_panel_name}.ancestry.tsv"))
                })
        roh_ancestry_inputs = ancestry_family_panels
            .filter { fid, _bcf, _csi -> fid in roh_from_ancestry }
            .join(ancestry_family_labels)

        ROH(
            roh_disk_inputs.mix(roh_ancestry_inputs),
            pedigree_file,
            pedigree_data.families,
            analysis_plan.roh.needed,
            analysis_plan.roh.snapshots,
            analysis_plan.roh.need_cohort_merge,
            rohGeneBeds()
        )
        roh_new_tables = ROH.out.family_roh.join(ROH.out.family_froh)
    }

    // Run the UPD analysis if needed and allowed. It reads the family BCFs, existing and newly
    // called, the coverage JSONs this run's cnv_coverage makes for the karyotype, and the ROH
    // tables this run's roh step makes for the members with no parent in the BCF
    if ((analysis_plan.upd.need_family.size() > 0 || analysis_plan.upd.need_cohort) && 'upd' in RunContext.steps) {
        def upd_tasks = []
        if (analysis_plan.upd.need_family.size() > 0) {
            upd_tasks.add("segments of ${analysis_plan.upd.need_family.size()} families")
        }
        if (analysis_plan.upd.need_cohort) {
            upd_tasks.add("cohort tables")
        }
        log.info "Running UPD: ${upd_tasks.join(', ')}..."

        UPD(
            channels.existing_normalized_bcfs.mix(normalized_bcfs_output),
            cnv_new_coverage,
            roh_new_tables,
            pedigree_data.family_members,
            analysis_plan.upd
        )
    }

    // Run the de novo step if needed and allowed. It reads the family BCFs, the Wombat de novo
    // tables, the CRAMs and the coverage bedgraphs, each on disk or made in this run
    if ((analysis_plan.denovo.need_family.size() > 0 || analysis_plan.denovo.need_cohort) && 'denovo' in RunContext.steps) {
        def denovo_tasks = []
        if (analysis_plan.denovo.need_family.size() > 0) {
            denovo_tasks.add("evidence for ${analysis_plan.denovo.need_family.size()} families")
        }
        if (analysis_plan.denovo.need_cohort) {
            denovo_tasks.add("cohort tables")
        }
        log.info "Running de novo: ${denovo_tasks.join(', ')}..."

        DENOVO(
            channels.existing_normalized_bcfs.mix(normalized_bcfs_output),
            wombat_output,
            aligned_crams,
            aligned_bedgraphs,
            sampleqc_cohort_flags,
            genomeqc_cohort_samples,
            pedigree_data.family_members,
            analysis_plan.denovo
        )
    }

    // Run the cohort frequency step if needed and allowed. It reads the gVCFs, existing and newly
    // called, and the families' rare splits, on disk or made by this run's annotation
    def fq_plan = analysis_plan.freq
    if ((fq_plan.mask_needed.size() > 0 || fq_plan.need_family.size() > 0 || fq_plan.need_cohort ||
         fq_plan.wombat_needed.size() > 0) && 'freq' in RunContext.steps) {
        def fq_tasks = []
        if (fq_plan.mask_needed.size() > 0) {
            fq_tasks.add("callable masks of ${fq_plan.mask_needed.size()} individuals")
        }
        if (fq_plan.need_family.size() > 0) {
            fq_tasks.add("shares of ${fq_plan.need_family.size()} families")
        }
        if (fq_plan.need_cohort) {
            fq_tasks.add("accumulators v${fq_plan.next_version}")
        }
        if (fq_plan.wombat_needed.size() > 0) {
            fq_tasks.add("${fq_plan.wombat_needed.size()} cohort Wombat tables with the frequencies")
        }
        log.info "Running cohort frequencies: ${fq_tasks.join(', ')}..."

        FREQ(
            all_available_gvcfs,
            annotation_rare_vcfs_output,
            wombat_cohort_output,
            fq_plan
        )
    }
}

/*
========================================================================================
    FUNCTIONS
========================================================================================
*/

// `quiet` suppresses the operator-facing messages only. The completion handler re-runs this
// against the finished output tree, and every one of those lines has already been printed once
// at the start of the run.
def parsePedigreeFile(pedigree_file, quiet = false) {
    def families = [] as Set
    def individuals = [] as Set
    def family_members = [:]
    // barcode -> 'male', 'female' or '' when the pedigree does not say (0, -9, ...). Some
    // pedigrees write sex as a decimal, 2.0.
    def sex = [:]
    // barcode -> its row, as InputsSnapshot normalises it, to tell a repeated row from a
    // conflicting one. A repeat is dropped; two different rows for one member stop the run,
    // as there is no telling which family, parents or sex is right.
    def rows = [:]
    def repeated = [] as LinkedHashSet
    // Dummy members (lib/DummyMember.groovy): rows of the pedigree, never samples, so they are
    // kept out of individuals, family_members and sex - and of every step and report built
    // from them. named_parents is every father and mother any row names, to tell a dummy that
    // links no one.
    def dummies = [] as LinkedHashSet
    def named_parents = [] as Set

    file(pedigree_file).readLines().eachWithIndex { line, index ->
        // Skip comments and empty lines
        if (line.startsWith('#') || line.trim().isEmpty()) return
        
        def cols = line.split('\t')
        
        // Skip header row if first column is "FID"
        if (index == 0 && cols[0] == 'FID') {
            if (!quiet) log.info "Skipping pedigree header row"
            return
        }
        
        if (cols.size() < 6) {
            recordFailedRun("pedigree row with ${cols.size()} columns instead of 6")
            exit 1, "ERROR: Pedigree file must have 6 columns (FID, barcode, father, mother, sex, phenotype). Found ${cols.size()} columns in line: ${line}"
        }
        
        def fid = cols[0]
        def barcode = cols[1]

        def row = InputsSnapshot.pedigreeRow(cols as List)
        def earlier = rows[barcode]
        if (earlier != null) {
            if (earlier != row) {
                recordFailedRun("pedigree with two different rows for ${barcode}")
                exit 1, "ERROR: Pedigree file has two different rows for ${barcode}: '${earlier.join(' ')}' and '${row.join(' ')}'. Keep only the right one."
            }
            repeated.add(barcode)
            return
        }
        rows[barcode] = row
        named_parents.addAll(row[2..3].findAll { parent -> parent != '0' })

        if (DummyMember.isDummy(barcode)) {
            dummies.add(barcode)
            return
        }

        families.add(fid)
        individuals.add(barcode)
        family_members[barcode] = fid
        sex[barcode] = ['1': 'male', '2': 'female'][cols[4].trim().replaceAll(/\.0+$/, '')] ?: ''
    }

    if (repeated && !quiet) {
        log.warn "Pedigree lists ${repeated.size()} individual(s) more than once, with the same row; the repeats are ignored: ${repeated.join(', ')}"
    }
    if (dummies && !quiet) {
        log.info "Pedigree has ${dummies.size()} dummy member(s) (${DummyMember.PREFIX}...): pedigree links only, never processed as samples"
        def unlinked = dummies.findAll { dummy -> !(dummy in named_parents) }
        if (unlinked) {
            log.warn "Pedigree has ${unlinked.size()} dummy member(s) that no row names as a father or mother, so they link no one: ${unlinked.join(', ')}"
        }
    }

    return [
        families: families,
        individuals: individuals,
        family_members: family_members,
        sex: sex,
        dummies: dummies
    ]
}

// family ID -> its members' barcodes, in pedigree order. Built once, because asking
// family_members "who is in this family?" once per family is a scan of every individual per
// family - invisible on a few hundred families, hours of planning on a cohort the size of SPARK.
def membersByFamily(family_members) {
    def members_by_family = [:]
    family_members.each { barcode, fid ->
        def members = members_by_family[fid]
        if (members == null) {
            members = []
            members_by_family[fid] = members
        }
        members.add(barcode)
    }
    return members_by_family
}

// An ordered set rather than a list for every bucket of the plan. Each bucket is asked
// "is this ID in you?" once per individual or family, both here and in the channel filters,
// and a list answers that by scanning itself. Insertion order is kept, so every log line and
// report that joins a bucket reads exactly as it did when these were lists.
def planBucket() {
    return new LinkedHashSet()
}

// The gene BEDs the ROH step intersects with, from the annotation's gencode settings, as
// [symbol BED, ID BED]; the mei step scores against the symbol one. Both empty when gencode is not configured, and then no gene table is
// written or expected. containsKey first: reading an unset params key logs a warning.
def rohGeneBeds() {
    def gencode = params.containsKey('annotation_gencode') ? params.annotation_gencode : null
    def path = params.containsKey('annotation_annotation_path') ? params.annotation_annotation_path : null
    if (!gencode || !path) return ['', '']
    return ["${path}/gencode/${gencode}.symbol.genes.bed.gz".toString(),
            "${path}/gencode/${gencode}.ensg.genes.bed.gz".toString()]
}

// The gencode GTF beside the gene BEDs, which the mei step's cohort scoring reads its
// transcripts from; empty when gencode is not configured
def meiGtf() {
    def genes = rohGeneBeds()[0]
    return genes ? genes.replaceAll(/\.symbol\.genes\.bed\.gz$/, '.annotation.gtf.gz') : ''
}

// The tag of every CNV coverage file, which genetics-viz matches a sample to a panel by
def cnvTag() {
    return "cov_b${params.cnv_cov_bin}q${params.cnv_cov_mapq}".toString()
}

// The panel version directory the cnv_panel step writes, and the files that make it complete
// corrected: the corrected panel, v<version>c, of the corrected coverage's tag
def cnvPanelVersionDir(boolean corrected = false) {
    return "${params.data}/cohorts/${params.cohort_name}/cnv_panel/v${params.cnv_panel_version}${corrected ? 'c' : ''}".toString()
}

def cnvPanelFiles(boolean corrected = false) {
    def bigwigs = ['autosomes', 'XX', 'XY'].collectMany { group ->
        ['median', 'mad'].collect { stat -> "panel.${cnvTag()}${corrected ? 'c' : ''}.${group}.${stat}.bw".toString() }
    }
    return bigwigs + ['panel.json', 'controls.tsv']
}

def cnvPanelComplete(boolean corrected = false) {
    return cnvPanelFiles(corrected).every { name -> new File("${cnvPanelVersionDir(corrected)}/${name}").length() > 0 }
}

// The reference NPZ wisecondorx_reference names, with {binsize} filled in
def wisecondorxReference() {
    return params.wisecondorx_reference.toString().replace('{binsize}', params.wisecondorx_binsize.toString())
}

// wisecondorx_wave_causes as a set: the svengers wave-qc causes whose wave is divided out
def wisecondorxWaveCauses() {
    def v = params.wisecondorx_wave_causes
    def items = (v instanceof Collection) ? v : (v ? v.toString().split(',') : [])
    return items.collect { c -> c.toString().trim() }.findAll { c -> c } as Set
}

// The cause column of a svengers wave-qc table's one row, or null
def wisecondorxWaveCause(String tsv) {
    try {
        def lines = new File(tsv).readLines()
        def header = lines[0].split('\t', -1) as List
        def row = lines[1].split('\t', -1) as List
        def i = header.indexOf('cause')
        def cause = (i >= 0 && row.size() == header.size()) ? row[i] : null
        return (cause && cause != 'NA') ? cause : null
    } catch (Exception ignored) {
        return null
    }
}

// How a sample's WisecondorX calls were made, from its <ID>.wisecondorx.json: [reference,
// binsize, predict_args, wave], or null when there is none or it cannot be read
def wisecondorxRun(String json) {
    try {
        def f = new File(json)
        if (f.length() == 0) {
            return null
        }
        def parsed = new groovy.json.JsonSlurper().parse(f, 'UTF-8')
        if (!(parsed instanceof Map)) {
            return null
        }
        return [reference: parsed.reference, binsize: parsed.binsize as Integer,
                predict_args: parsed.predict_args, wave: parsed.wave]
    } catch (Exception ignored) {
        return null
    }
}

// The wave track a corrected coverage JSON was made with (its file name): null for GC alone,
// '(unreadable)' for a JSON that cannot be read, which matches no track and is made again
def cnvCorrectedWave(String json) {
    try {
        def parsed = new groovy.json.JsonSlurper().parse(new File(json), 'UTF-8')
        return parsed instanceof Map ? parsed.wave_source : null
    } catch (Exception ignored) {
        return '(unreadable)'
    }
}

// The panel cnv_panel_dir points to, as [dir, version, tag] from its panel.json, or [error] when
// it cannot be used. Null when no panel is set.
def readCnvPanel() {
    def dir = params.cnv_panel_dir ? params.cnv_panel_dir.toString().replaceAll('/+$', '') : ''
    if (!dir) return null
    def json = new File("${dir}/panel.json")
    if (!json.exists()) return [error: "${json} does not exist - cnv_panel_dir must be a panel version directory, .../cnv_panel/v<version>"]
    def panel
    try {
        panel = new groovy.json.JsonSlurper().parse(json)
    }
    catch (Exception e) {
        return [error: "${json} cannot be read: ${e.message}"]
    }
    def version = panel.panel_version?.toString()
    if (!version || !(version ==~ /[A-Za-z0-9_.-]+/) || !panel.tag) {
        return [error: "${json} has no usable panel_version and tag"]
    }
    if (!new File("${dir}/panel.${panel.tag}.autosomes.median.bw").exists()) {
        return [error: "${dir} has no panel.${panel.tag}.autosomes.median.bw"]
    }
    return [dir: dir, version: version, tag: panel.tag.toString()]
}

// The per-family ROH tables whose presence means a family is done. The kinship table is left
// out: a singleton has none.
def rohFamilyTableKinds() {
    return ['froh', 'roh'] + (rohGeneBeds()[0] ? ['roh_genes'] : [])
}

// Whether a sample's gVCF exists, asked once per plan: `known` holds the answers so far
def hasGvcf(Map known, barcode) {
    if (known[barcode] == null) {
        known[barcode] = new File("${Sharding.getSampleDir(params.data, barcode)}/deepvariant/${barcode}.g.vcf.gz").exists()
    }
    return known[barcode]
}

// The cohorts of a data directory share one families/ tree, but each has its own pedigree. A
// family this cohort lists that another cohort lists with other rows - parents, sex, members or
// dummies, not the phenotype - would have its {FID}.pedigree.tsv and every family-level output
// written by each cohort's run in turn, from its own rows (lib/FamilyPedigree.groovy).
// pedigree_conflicts says what to do with one: 'hold' it (RunContext.state.held_families, which
// createAnalysisPlan schedules no family-level work for), 'fail' the run here, or 'overwrite' it.
// Samples another cohort lists under another family ID are reported: their family-level work is
// done twice, which is wasteful but not wrong.
def checkPedigreeConflicts(pedigree_file) {
    def mode = params.pedigree_conflicts.toString()
    def mine = FamilyPedigree.rowsByFamily(new File(pedigree_file.toString()).readLines())
    def others = FamilyPedigree.otherCohorts(params.data.toString(), params.cohort_name.toString(), pedigree_file.toString())
    others.unreadable.each { cohort, why ->
        log.warn "The pedigree of cohort ${cohort} cannot be read, so its families are not compared with this cohort's: ${why}"
    }
    def conflicts = FamilyPedigree.conflicts(mine, others.rows)
    RunContext.state.pedigree_conflicts = conflicts
    RunContext.state.pedigree_aliases = FamilyPedigree.aliases(mine, others.rows)
    RunContext.state.held_families = mode == 'hold' ? (conflicts.collect { it.family } as Set) : ([] as Set)
    warnParamsOfSharedCohorts(mine, others.rows)

    if (mode == 'fail' && conflicts) {
        def lines = conflicts.collectMany { FamilyPedigree.describeConflict(it) }
        log.error "PEDIGREE CONFLICTS: ${conflicts.size()} ${conflicts.size() == 1 ? 'family' : 'families'} of ${params.cohort_name} another cohort lists with other rows:\n    ${lines.take(50).join('\n    ')}${lines.size() > 50 ? '\n    and others' : ''}"
        recordFailedRun("${conflicts.size()} ${conflicts.size() == 1 ? 'family' : 'families'} another cohort lists with other rows, and pedigree_conflicts is fail")
        exit 1, "ERROR: ${conflicts.size()} ${conflicts.size() == 1 ? 'family' : 'families'} another cohort lists with other rows, and pedigree_conflicts is fail - see PEDIGREE CONFLICTS above. Make the cohorts' pedigrees agree, or set pedigree_conflicts to hold or overwrite"
    }
}

// params_sources of the run record: {project: {path, sha256}, cohort: {path, sha256}}, or null
def paramsSourcesRecord() {
    def sources = paramsSources()
    if (!sources) return null
    return sources.collectEntries { kind, path -> [(kind): [path: path, sha256: CohortState.sha256(path)]] }
}

// The project file and the cohort file this run's parameters were put together from, when
// run_pipeline.sh wrote the effective file it reads: [project: path, cohort: path]. Null for a
// run on one parameters file (lib/ParamScope.groovy).
def paramsSources() {
    def path = resolveParamsFilePath()
    if (!path || !new File(path.toString()).isFile()) return null
    return ParamScope.sources(new File(path.toString()).getText('UTF-8'))
}

// The top-level keys of a parameters file, or null when it cannot be read or is not a mapping.
// A function, not a closure held in a variable: the strict syntax parser does not call those by name.
def readParamsYaml(String path) {
    try {
        // Fully qualified: the strict syntax parser refuses Groovy imports
        def loaded = new org.yaml.snakeyaml.Yaml().load(new File(path).getText('UTF-8'))
        return loaded instanceof Map ? loaded : null
    } catch (Exception e) {
        log.warn "The parameters file ${path} cannot be read, so it is not compared: ${e.message}"
        return null
    }
}

// With a project parameters file, a parameter that shapes a file under samples/ or families/
// (scope 'project' in documentation/params.md) is said there, once, for every cohort of the
// project. The effective file takes a key both files set from the cohort file, so a cohort file
// that sets one would have its run build the shared families its own way: the run stops before
// planning anything. A run on one parameters file has nothing to compare, and goes on.
def refuseProjectKeysInCohortFile() {
    def sources = paramsSources()
    if (!sources) return
    def project_params = readParamsYaml(sources.project)
    def cohort_params = readParamsYaml(sources.cohort)
    if (project_params == null || cohort_params == null) return
    def keys = ParamScope.misplaced(project_params, cohort_params).in_cohort
    if (!keys) return
    def one = keys.size() == 1
    recordFailedRun("project parameters in the cohort file: ${keys.join(', ')}")
    exit 1, "ERROR: ${new File(sources.cohort).name} sets ${keys.join(', ')}, which ${one ? 'is' : 'are'} the project's to say: ${one ? 'it shapes' : 'they shape'} files under samples/ or families/, which the cohorts of ${new File(sources.project).name} share. Set ${one ? 'it' : 'them'} in ${sources.project} and remove ${one ? 'it' : 'them'} from ${sources.cohort}; scripts/params_matrix lists what each cohort file says"
}

// The cohorts of a data directory share samples/ and families/, and each has its own parameters
// file. A parameter that shapes a file there (scope 'project' in documentation/params.md) should
// have one value across the cohorts that list the same families: otherwise each cohort's run
// builds those families its own way, in turn. This compares this run's parameters file with the
// file of every cohort it shares families with (cohorts/<NAME>/<NAME>.params.yml) and warns; it
// stops nothing. It also warns about a run flag left in the file: what one run may do belongs
// on the command line (lib/ParamScope.groovy).
def warnParamsOfSharedCohorts(Map mine, Map others) {
    def my_path = resolveParamsFilePath()
    if (!my_path || !new File(my_path.toString()).isFile()) return
    def my_params = readParamsYaml(my_path.toString())
    if (my_params == null) return

    // With a project parameters file, the run reads the effective file run_pipeline.sh wrote
    // from it and the cohort file: its header names the two, and each is read for what it says
    def sources = paramsSources()
    def project_params = sources ? readParamsYaml(sources.project) : null
    def cohort_params = sources ? readParamsYaml(sources.cohort) : null
    if (sources && project_params != null && cohort_params != null) {
        // A project key in the cohort file was refused at startup (refuseProjectKeysInCohortFile)
        def misplaced = ParamScope.misplaced(project_params, cohort_params)
        if (misplaced.in_project) {
            log.warn "PARAMETERS: ${new File(sources.project).name} sets ${misplaced.in_project.join(', ')}, which ${misplaced.in_project.size() == 1 ? 'is' : 'are'} a cohort's own: ${misplaced.in_project.size() == 1 ? 'it applies' : 'they apply'} to every cohort of the project that does not set ${misplaced.in_project.size() == 1 ? 'it' : 'them'}"
        }
    }

    def flagged = sources ? [(sources.project): project_params, (sources.cohort): cohort_params] : [(my_path.toString()): my_params]
    flagged.each { path, file_params ->
        def flags = ParamScope.runFlags(file_params)
        if (flags) {
            log.warn "PARAMETERS: ${new File(path.toString()).name} sets ${flags.join(', ')}. ${flags.size() == 1 ? 'It says' : 'They say'} what one run may do, and ${flags.size() == 1 ? 'applies' : 'apply'} to every run while in the file: give ${flags.size() == 1 ? 'it' : 'them'} on the command line instead"
        }
    }

    def my_families = mine.keySet()
    others.each { cohort, families ->
        def common = my_families.intersect(families.keySet())
        if (!common) return
        // The file name in parts: params_doc.py reads "params." followed by a word as a key
        def their_path = "${params.data}/cohorts/${cohort}/${[cohort, 'params', 'yml'].join('.')}".toString()
        if (!new File(their_path).isFile()) return
        def their_params = readParamsYaml(their_path)
        if (their_params == null) return
        // Another cohort of the project runs on the same project file, with its own over it
        if (project_params != null) their_params = ParamScope.effective(project_params, their_params)
        def found = ParamScope.disagreements(my_params, their_params)
        if (found) {
            log.warn "PARAMETERS: ${params.cohort_name} shares ${common.size()} ${common.size() == 1 ? 'family' : 'families'} with ${cohort}, and their parameters files differ on ${found.size()} project-level ${found.size() == 1 ? 'key' : 'keys'}: ${found.collect { ParamScope.describe(it) }.join('; ')}. Each cohort's run builds the shared families its own way: give the two files one value (scripts/params_matrix compares them)"
        }
    }
}

def createAnalysisPlan(families, individuals, family_members, quiet = false) {
    def plan = [
        // no_cram is every individual with no usable CRAM, whatever the reason and whether or
        // not anything will be scheduled for it. It is the set the input scan probes, which is
        // what lets the run report on samples that nothing would otherwise look at.
        alignment: [needed: planBucket(), existing: planBucket(), need_bedgraph: planBucket(), no_cram: planBucket(), no_cram_with_gvcf: planBucket()],
        // ploidy: how the samples to call get their chrX and chrY (lib/Karyotype.groovy). decided:
        // barcode -> the decision, taken from a coverage JSON on disk, or diploid with none;
        // from_run: barcode -> [sex, flags] of those whose coverage JSON this run writes, decided
        // when it arrives. recorded: barcode -> the haploid contigs of the called members of the
        // families to joint-call, as their records say. haploid_report: of the called samples.
        // sex_recall: the called samples whose chrX and chrY are called again in this run
        // (deepvariant_sex_recall), with their decisions in ploidy.recall; sex_recall_blocked:
        // why -> how many of those diploid where the coverage says haploid cannot be;
        // sex_recall_refused: those an earlier run refused, their new call not being the old
        // one made again (<barcode>.sexrecall.refused.json), with the reasons;
        // sex_recall_waiting: how many the limit leaves for a later run.
        deepvariant_sample: [needed: planBucket(), existing: planBucket(),
                             ploidy: [decided: [:], from_run: [:], recall: [:], tag: null], recorded: [:],
                             haploid_report: [checked: 0, upgradable: planBucket(), vetoed: [:], no_coverage: 0, unreadable: planBucket()],
                             sex_recall: planBucket(), sex_recall_blocked: [:], sex_recall_refused: [:], sex_recall_waiting: 0],
        // Families whose joint call was built before a member's chrX and chrY were called
        // again: fid -> [members, missing, extra, without_gvcf, ploidy], shaped as a
        // pedigree_drift entry so that the same clean handles both. ploidy says what changed.
        ploidy_stale: [:],
        // bcf_samples: the samples each called family's norm.bcf holds, read from its header.
        // unreadable: the called families whose header could not be read.
        deepvariant_family: [needed: planBucket(), existing: planBucket(), bcf_samples: [:], unreadable: planBucket()],
        annotation: [needed: planBucket(), existing: planBucket()],
        snvs_cohort: [needed: planBucket(), existing: planBucket(), need_bcf_merge: false],
        wombat_cohort: [needed: planBucket(), existing: planBucket(), need_merges: [:]],
        wisecondorx: [needed: planBucket(), existing: planBucket(), need_npz: planBucket(), need_predict: planBucket(), need_family_merge: [:], need_family_annotate: [:], need_cohort_merge: false,
                      // where the wave QC of each to predict comes from - wave_on_disk maps it to its QC
                      // and track, wave_from_run lists those whose QC the svengers step makes in this run
                      wave_on_disk: [:], wave_from_run: planBucket()],
        // inputs: family -> [pedigree: the pedigree pywombat is given, snapshot: the inputs snapshot
        // written beside each table] (lib/FamilyPedigree.groovy). edited: families whose tables
        // all exist but were built from other pedigree rows or another ACMG ruleset, so are built again.
        wombat: [needed: planBucket(), existing: planBucket(), need_bcf2parquet: [:], inputs: [:], edited: planBucket()],
        extractor: [tsv_count: 0, families: [] as Set, samples: [] as Set],
        ancestry: [needed: planBucket(), existing: planBucket(), need_extract: planBucket(), need_family_merge: [:], need_family_score: [:], need_cohort_merge: false],
        // from_ancestry: families whose panel or labels the ancestry step rebuilds in this run, so
        // their ROH inputs come from that run rather than disk. blocked: families with no ancestry
        // outputs on disk and no ancestry step to make them. snapshots: fid -> the inputs snapshot
        // of each family with tables to build or check; edited: families whose tables exist and
        // were built from other parents, or for mei have no snapshot to say.
        roh: [needed: planBucket(), existing: planBucket(), from_ancestry: planBucket(), blocked: planBucket(), need_cohort_merge: false,
              snapshots: [:], edited: planBucket()],
        // needed/existing/no_cram/need_reviewer/reviewer_no_bam are samples, need_family and
        // family_existing families. no_cram: no call on disk and no CRAM to make one. A family
        // none of whose members can have a call is in neither family bucket, and out of the
        // cohort files. reviewer_no_bam: a call on disk to review, without its realigned reads.
        // snapshots: fid -> the inputs snapshot of each family with a table to build or check.
        expansionhunter: [needed: planBucket(), existing: planBucket(), no_cram: planBucket(), need_family: planBucket(), family_existing: planBucket(), need_cohort_merge: false, need_reviewer: planBucket(), reviewer_no_bam: planBucket(), snapshots: [:]],
        // As for expansionhunter: needed/existing/no_cram are samples, need_family and
        // family_existing families; snapshots and edited as for roh
        // chimeric: sample -> its chimeric share, for those above mei_max_diff_chrom_share, left
        // out of every MEI file; cohort_snapshot: the cohort files' inputs snapshot, naming them
        mei: [needed: planBucket(), existing: planBucket(), no_cram: planBucket(), need_family: planBucket(), family_existing: planBucket(), need_cohort_merge: false,
              snapshots: [:], edited: planBucket(), chimeric: [:], cohort_snapshot: null],
        // needed/existing/no_cram are samples. fit_path is the cohort fit table, null with no
        // usable panel; fit_skip says why a panel was set and cannot be used. fit_snapshot: the
        // fit's inputs snapshot; fit_edited: whether the table on disk was built from another.
        cnv_coverage: [needed: planBucket(), existing: planBucket(), no_cram: planBucket(), need_fit: false, fit_path: null, fit_skip: null,
                       fit_snapshot: null, fit_edited: false,
                       // the corrected coverage (cnv_cov_correct): samples done and to do, and where
                       // the wave of each to do comes from - wave_on_disk maps it to its track,
                       // wave_from_run lists those whose track the svengers step makes in this run
                       corrected_existing: planBucket(), need_correct: planBucket(), wave_on_disk: [:],
                       wave_from_run: planBucket(), with_wave: 0],
        // One sentinel entry, 'cohort'. stale_controls: samples with coverage that a complete
        // panel was built without.
        cnv_panel: [needed: planBucket(), existing: planBucket(), stale_controls: [],
                    // the corrected panel v<version>c, from the corrected coverage
                    corrected_needed: planBucket(), corrected_existing: planBucket()],
        // needed/existing/no_cram/no_vaf are samples. The depth and VAF tracks of a sample to call
        // each come from one place: need_allmq and need_depth are made by the step itself,
        // depth_from_alignment and vaf_from_deepvariant by this run's alignment and deepvariant_sample,
        // and the rest are read from disk.
        svengers: [needed: planBucket(), existing: planBucket(), no_cram: planBucket(), no_vaf: planBucket(),
                   need_allmq: planBucket(), need_depth: planBucket(), depth_from_alignment: planBucket(),
                   vaf_from_deepvariant: planBucket(), need_wave: planBucket()],
        // needed/existing/no_cram are samples, by their extract; need_family, family_existing and
        // edited families, edited being those whose tables exist and were built from another
        // snapshot. extract_members and coverage_members: family -> its members with an extract
        // (or one made in this run) and with a coverage JSON; coverage_from_run: members whose
        // JSON the cnv_coverage step makes in this run; mendelian: families whose norm.bcf is read.
        // snapshots: family -> its inputs snapshot (lib/InputsSnapshot.groovy).
        sampleqc: [needed: planBucket(), existing: planBucket(), no_cram: planBucket(), need_family: planBucket(),
                   family_existing: planBucket(), edited: planBucket(), need_cohort: false, cohort_edited: false,
                   extract_members: [:], coverage_members: [:], coverage_from_run: planBucket(),
                   mendelian: planBucket(), snapshots: [:], cohort_snapshot: null],
        // needed/existing/no_cram are samples, by their metrics table; units_needed/units_existing
        // the samples by their units table, units_needed only those with a CRAM, and the same for
        // unmapped_needed/unmapped_existing by their unmapped table; chimeric_needed/chimeric_existing
        // by their chimeric table, chimeric_needed those whose chr20 stats are on disk or made in
        // this run; need_family,
        // family_existing and edited are families with a BCF, as for sampleqc. snapshots: family ->
        // its inputs snapshot (lib/InputsSnapshot.groovy).
        genomeqc: [needed: planBucket(), existing: planBucket(), no_cram: planBucket(), need_family: planBucket(),
                   units_needed: planBucket(), units_existing: planBucket(),
                   unmapped_needed: planBucket(), unmapped_existing: planBucket(),
                   chimeric_needed: planBucket(), chimeric_existing: planBucket(),
                   wcx_existing: planBucket(), wcx_from_run: planBucket(),
                   family_existing: planBucket(), edited: planBucket(), need_cohort: false, cohort_edited: false,
                   snapshots: [:], cohort_snapshot: null],
        // needed/existing/no_cram are samples, by their three tables; need_family, family_existing and
        // edited are families with a member that has them. members: family -> its members with
        // tables, snapshots: family -> its inputs snapshot (lib/InputsSnapshot.groovy).
        mito: [needed: planBucket(), existing: planBucket(), no_cram: planBucket(), need_family: planBucket(),
               family_existing: planBucket(), edited: planBucket(), need_cohort: false, cohort_edited: false,
               members: [:], snapshots: [:], cohort_snapshot: null],
        // need_family, family_existing and edited are families, as for sampleqc. coverage_members:
        // family -> its members in the BCF with a coverage JSON; coverage_from_run: members whose
        // JSON the cnv_coverage step makes in this run; roh_families: families whose roh tables are
        // read, roh_from_run: those the roh step makes in this run. snapshots: family -> its inputs
        // snapshot (lib/InputsSnapshot.groovy).
        // mask: the roh panel's sites file the analysis drops sites outside of, null without one.
        upd: [need_family: planBucket(), family_existing: planBucket(), edited: planBucket(), need_cohort: false,
              cohort_edited: false, coverage_members: [:], coverage_from_run: planBucket(),
              roh_families: planBucket(), roh_from_run: planBucket(), snapshots: [:], cohort_snapshot: null,
              mask: null, stale_skipped: planBucket()],
        // eligible: the families with a child whose two parents are in the pedigree, the only ones
        // that can have a de novo call. need_family, family_existing and edited are families, as
        // for upd; waiting: families whose
        // Wombat table is not current and is not made in this run. wombat_from_run: families whose
        // Wombat de novo table this run makes. crams, bedgraphs: family -> its members with one,
        // on disk or made in this run; crams_from_run, bedgraphs_from_run: the members whose
        // file this run makes. snapshots: family -> its inputs snapshot.
        // sampleqc_flags: the cohort's sampleqc flags table on disk, null without one;
        // sampleqc_from_run: whether this run's sampleqc step writes it. genomeqc_samples and
        // genomeqc_from_run: the same for the genome QC samples table (seq_class, CELL_LINE).
        // mask_needed/mask_existing/no_gvcf are samples, by their callable mask; need_family,
        // family_existing and edited are families with a share, as for denovo; no_rare: families
        // with no rare split on disk or made in this run, no_counted: those with no member to
        // count. counted: family -> its counted members ([sample, px, ppar, founder]);
        // mask_families: sample -> the families counting it; share_families: the families the next
        // version holds; share_files: family -> its share.tsv and counts file on disk;
        // old_share_files: the counts files the current version's manifest names, on disk;
        // cohort_masks: every sample whose mask the cohort pass may read; previous: the current
        // version's directory, null for none; excluded: sample -> why the QC tables leave it out;
        // manual: [family, sample, reason] left out by freq_exclude; policy: the rules and every
        // member not counted, with why, for the version's excluded.tsv and freq.json.
        freq: [mask_needed: planBucket(), mask_existing: planBucket(), no_gvcf: planBucket(),
               need_family: planBucket(), family_existing: planBucket(), edited: planBucket(), no_rare: planBucket(),
               no_counted: planBucket(), rare_from_run: planBucket(), counted: [:], mask_families: [:], snapshots: [:],
               share_families: planBucket(), share_files: [:], old_share_files: planBucket(), cohort_masks: planBucket(),
               previous: null, current_version: null, next_version: 1, need_cohort: false, excluded: [:],
               manual: [], policy: '', wombat_needed: planBucket(), wombat_existing: planBucket(), wombat_tables: [:]],
        denovo: [eligible: planBucket(), need_family: planBucket(), family_existing: planBucket(), edited: planBucket(), waiting: planBucket(),
                 need_cohort: false, cohort_edited: false, wombat_from_run: planBucket(), crams: [:], bedgraphs: [:],
                 crams_from_run: planBucket(), bedgraphs_from_run: planBucket(),
                 snapshots: [:], cohort_snapshot: null, sampleqc_flags: null, sampleqc_from_run: false,
                 genomeqc_samples: null, genomeqc_from_run: false],
        pedigree_drift: [:],
        // The families' own {FID}.pedigree.tsv (lib/FamilyPedigree.groovy). on_disk: family -> the
        // rows its file holds, null when it cannot be read. outdated: family -> what differs from
        // the cohort pedigree, for every family whose file exists and does not hold its rows;
        // the deepvariant_family step writes those files again.
        family_pedigree: [on_disk: [:], outdated: [:]],
        // families: the families another cohort lists with other rows, held under
        // pedigree_conflicts: hold (checkPedigreeConflicts). Nothing family-level is scheduled for
        // them: an output on disk counts as existing, as it is, and a missing one is not made.
        // Their samples' own steps still run. uncalled: those of them with no joint call, whose
        // members still get their gVCFs.
        pedigree_hold: [families: (RunContext.state.held_families ?: []) as Set, uncalled: planBucket()]
    ]
    def held = plan.pedigree_hold.families

    def members_by_family = membersByFamily(family_members)

    // Every family's rows in the cohort pedigree, normalised and sorted (lib/FamilyPedigree.groovy):
    // what each family's own pedigree file and the wombat step's inputs are held against
    def cohort_family_rows = FamilyPedigree.rowsByFamily(new File(RunContext.state.pedigree_file.toString()).readLines())

    // The drift check, the deepvariant_sample check and the CRAM-less check below each ask
    // whether a sample's gVCF exists. On network storage every one of those is a round trip,
    // and at a cohort of 10^5 samples asking three times is two passes of pure waste - so the
    // first answer is kept for the rest of this plan, by hasGvcf.
    def gvcf_exists = [:]

    // Unset means the default, not "off": asBoolean reads a missing value as false
    def require_vaf_bedgraph = params.vaf_bedgraph == null ? true : asBoolean(params.vaf_bedgraph)
    
    // Check extractor TSV list
    if (params.extractor_tsvs_list && !params.extractor_tsvs_list.isEmpty()) {
        plan.extractor.tsv_count = params.extractor_tsvs_list.size()
        // All families and individuals with data will be processed
        plan.extractor.families = families
        plan.extractor.samples = individuals
    }
    
    // Check existing family outputs (normalized BCF and pedigree - all part of deepvariant_family)
    // Note: {FID}.vcf.gz is intermediate (GLnexus output) and not published
    families.each { fid ->
        def fam_dir = Sharding.getFamilyDir(params.data, fid)
        def norm_bcf_path = "${fam_dir}/vcfs/${fid}.norm.bcf"
        def norm_csi_path = "${fam_dir}/vcfs/${fid}.norm.bcf.csi"
        def pedigree_path = "${fam_dir}/${fid}.pedigree.tsv"

        // length() > 0 covers both "missing" and "present but empty": a 0-byte pedigree must not
        // count as done, otherwise FAMILIAL_PEDIGREE is skipped forever and it never self-heals
        def pedigree_ok = new File(pedigree_path).length() > 0
        if (new File(pedigree_path).exists() && !pedigree_ok && !quiet) {
            log.warn "Family ${fid} has an empty pedigree at ${pedigree_path} - it will be regenerated"
        }

        // The file is only written when it is missing, so it keeps the rows it was first written
        // with: an edit of the cohort pedigree since, or another cohort listing the family with
        // other rows, leaves it out of date. Such a file is written again (DEEPVARIANT_FAMILY).
        // A held family's file is left as the other cohort wrote it
        if (pedigree_ok && !(fid in held)) {
            def on_disk = FamilyPedigree.onDisk(pedigree_path, fid)
            plan.family_pedigree.on_disk[fid] = on_disk
            def expected = cohort_family_rows[fid] ?: []
            if (on_disk != expected) {
                plan.family_pedigree.outdated[fid] = on_disk == null
                    ? ['the file cannot be read as this family\'s pedigree']
                    : FamilyPedigree.describe(on_disk, expected)
            }
        }

        if (new File(norm_bcf_path).exists() && new File(norm_csi_path).exists() && pedigree_ok) {
            plan.deepvariant_family.existing.add(fid)

            // The family has been called, but the pedigree may have changed since: a member
            // added, removed, moved to another family or replaced by another sample. Any of
            // them leaves the family's outputs stale - and nothing will fix that on its own,
            // because the very existence of norm.bcf is what stops the family being re-called.
            //
            // The call's samples are read from the BCF's header, in Groovy, since bcftools is
            // not on the launching node's PATH. The family's own {FID}.pedigree.tsv is no help:
            // it is rewritten from the current pedigree whenever it is missing. A header that
            // cannot be read falls back to inferring the members from which have a gVCF, which
            // only sees a member added with no gVCF, and is reported in the summary.
            def members = members_by_family[fid] ?: []
            def in_bcf = BcfHeader.samples(norm_bcf_path)
            if (in_bcf == null) {
                plan.deepvariant_family.unreadable.add(fid)
            } else {
                plan.deepvariant_family.bcf_samples[fid] = in_bcf
            }
            // A held family's call was made from another cohort's members: not stale for this one
            // to report, nor for --clean-stale-families to delete
            def drift = fid in held ? null : StaleFamily.drift(members, in_bcf, { barcode -> hasGvcf(gvcf_exists, barcode) })
            if (drift) {
                plan.pedigree_drift[fid] = drift
            }
        } else if (fid in held) {
            plan.pedigree_hold.uncalled.add(fid)
        } else {
            plan.deepvariant_family.needed.add(fid)
        }
    }
    
    // Check existing annotation outputs (rare/common VCF.gz/BCFs, common_gt BCF, VEP VCF.gz, and final annotated BCF - all part of annotation)
    // Note: {FID}.gnomad.bcf is intermediate and not published
    families.each { fid ->
        def fam_dir = Sharding.getFamilyDir(params.data, fid)
        def rare_vcf_path = "${fam_dir}/vcfs/${fid}.${SplitLabel.rare(params)}.vcf.gz"
        def rare_tbi_path = "${fam_dir}/vcfs/${fid}.${SplitLabel.rare(params)}.vcf.gz.tbi"
        def common_bcf_path = "${fam_dir}/vcfs/${fid}.${SplitLabel.common(params)}.bcf"
        def common_csi_path = "${fam_dir}/vcfs/${fid}.${SplitLabel.common(params)}.bcf.csi"
        def common_gt_bcf_path = "${fam_dir}/vcfs/${fid}.${SplitLabel.commonGt(params)}.bcf"
        def common_gt_csi_path = "${fam_dir}/vcfs/${fid}.${SplitLabel.commonGt(params)}.bcf.csi"
        def vep_vcf_path = "${fam_dir}/vcfs/${fid}.${SplitLabel.rare(params)}.${params.vep_config_name}.vcf.gz"
        def vep_tbi_path = "${fam_dir}/vcfs/${fid}.${SplitLabel.rare(params)}.${params.vep_config_name}.vcf.gz.tbi"
        def annotated_bcf_path = "${fam_dir}/vcfs/${fid}.${SplitLabel.rare(params)}.${params.vep_config_name}.annotated.bcf"
        def annotated_csi_path = "${fam_dir}/vcfs/${fid}.${SplitLabel.rare(params)}.${params.vep_config_name}.annotated.bcf.csi"
        
        if (new File(rare_vcf_path).exists() && new File(rare_tbi_path).exists() &&
            new File(common_bcf_path).exists() && new File(common_csi_path).exists() &&
            new File(common_gt_bcf_path).exists() && new File(common_gt_csi_path).exists() &&
            new File(vep_vcf_path).exists() && new File(vep_tbi_path).exists() &&
            new File(annotated_bcf_path).exists() && new File(annotated_csi_path).exists()) {
            plan.annotation.existing.add(fid)
        } else if (!(fid in held)) {
            // Need annotation if normalized BCFs exist or will be created
            if (fid in plan.deepvariant_family.existing || fid in plan.deepvariant_family.needed) {
                plan.annotation.needed.add(fid)
            }
        }
    }

    // Check the existing cohort common BCF. Like the ancestry, roh and expansionhunter cohort
    // tables, it is merged again whenever a family's common BCF is (re)built in this run: one
    // that exists would otherwise go on lacking every family added or re-called since.
    def cohort_bcf_path = "${params.data}/cohorts/${params.cohort_name}/vcfs/${params.cohort_name}.${SplitLabel.commonGt(params)}.bcf"
    def cohort_csi_path = "${params.data}/cohorts/${params.cohort_name}/vcfs/${params.cohort_name}.${SplitLabel.commonGt(params)}.bcf.csi"

    def cohort_bcf_exists = new File(cohort_bcf_path).exists() && new File(cohort_csi_path).exists()
    def families_with_common_bcfs = plan.annotation.existing.size() + plan.annotation.needed.size()

    if (cohort_bcf_exists && plan.annotation.needed.isEmpty()) {
        plan.snvs_cohort.existing.add('cohort')  // Single cohort entry
    } else if (families_with_common_bcfs > 0) {
        plan.snvs_cohort.needed.add('cohort')  // Single cohort entry
        plan.snvs_cohort.need_bcf_merge = true
    }
    
    // Check existing ancestry outputs (per-sample panel genotypes, family panel
    // genotypes, family tables, cohort tables - all part of ancestry)
    //
    // The panel label is part of every file name on purpose: the depth/quality
    // thresholds and the reference bundle are not recorded anywhere this check can
    // see, so bumping ancestry_panel_name is what invalidates the old extractions.
    if ('ancestry' in RunContext.steps) {
        def panel_name = params.ancestry_panel_name
        def table_kinds = ['pcs', 'ancestry', 'Q', 'pgs_raw', 'pgs_adjusted', 'pgs_zscore']

        individuals.each { barcode ->
            def smp_dir = Sharding.getSampleDir(params.data, barcode)
            def panel_bcf_path = "${smp_dir}/ancestry/${barcode}.panel_gt.${panel_name}.bcf"
            def panel_csi_path = "${panel_bcf_path}.csi"

            if (!(new File(panel_bcf_path).exists() && new File(panel_csi_path).exists())) {
                plan.ancestry.need_extract.add(barcode)
            }
        }

        families.each { fid ->
            def fam_dir = Sharding.getFamilyDir(params.data, fid)
            def fam_bcf_path = "${fam_dir}/ancestry/${fid}.panel_gt.${panel_name}.bcf"
            def fam_csi_path = "${fam_bcf_path}.csi"
            def fam_panel_exists = new File(fam_bcf_path).exists() && new File(fam_csi_path).exists()

            // A family whose panel BCF predates one of its samples' extractions must
            // be rebuilt, or it would keep a sample that is no longer current
            def members = members_by_family[fid] ?: []
            def member_needs_extract = members.any { barcode -> barcode in plan.ancestry.need_extract }

            plan.ancestry.need_family_merge[fid] = !fam_panel_exists || member_needs_extract

            def tables_exist = table_kinds.every { kind ->
                new File("${fam_dir}/ancestry/${fid}.${panel_name}.${kind}.tsv").exists()
            }
            if (fid in held) {
                // Its members' panel extractions still run; its family panel and tables stay as they are
                plan.ancestry.need_family_merge[fid] = false
                plan.ancestry.need_family_score[fid] = false
                if (fam_panel_exists && tables_exist) plan.ancestry.existing.add(fid)
                return
            }
            plan.ancestry.need_family_score[fid] = !tables_exist || plan.ancestry.need_family_merge[fid]

            if (plan.ancestry.need_family_merge[fid] || plan.ancestry.need_family_score[fid]) {
                plan.ancestry.needed.add(fid)
            } else {
                plan.ancestry.existing.add(fid)
            }
        }

        def cohort_tables_exist = table_kinds.every { kind ->
            new File("${params.data}/cohorts/${params.cohort_name}/ancestry/${params.cohort_name}.${panel_name}.${kind}.tsv").exists()
        }
        plan.ancestry.need_cohort_merge = !cohort_tables_exist ||
            plan.ancestry.need_family_score.any { _fid, needed -> needed == true }
    }

    // Check existing ROH outputs. They are computed from the ancestry step's family panel and
    // labels, so a family the ancestry step rebuilds in this run is re-called too: its old ROH
    // tables describe a panel or an ancestry label that is about to change. Named by the
    // ancestry panel label for the same reason, which also pins the bundle and its roh/ tier.
    // The tables give each member's parents, their kinship and the inbreeding it predicts, so a
    // family is re-called too when its inputs snapshot - who its members' parents are - is not
    // the one beside its tables. Tables from before the snapshots have none: they name the
    // parents they were built from, and are done when those are the pedigree's
    // (FamilyPedigree.frohBuiltFrom).
    if ('roh' in RunContext.steps) {
        def panel_name = params.ancestry_panel_name
        def kinds = rohFamilyTableKinds()

        families.each { fid ->
            def fam_dir = Sharding.getFamilyDir(params.data, fid)
            def ancestry_redo = plan.ancestry.need_family_merge[fid] == true ||
                                plan.ancestry.need_family_score[fid] == true
            def outputs_exist = kinds.every { kind ->
                new File("${fam_dir}/roh/${fid}.${panel_name}.${kind}.tsv").exists()
            }
            def parentage = FamilyPedigree.parentage(cohort_family_rows[fid] ?: [])
            def snapshot = InputsSnapshot.render([step: 'roh', panel: panel_name.toString(), family: fid.toString()], parentage)
            plan.roh.snapshots[fid] = snapshot
            if (fid in held) {
                if (outputs_exist) plan.roh.existing.add(fid)
                return
            }
            def inputs_path = "${fam_dir}/roh/${fid}.${panel_name}.inputs.tsv"
            def same_inputs = !outputs_exist ? false : new File(inputs_path).exists() ?
                InputsSnapshot.matches(inputs_path, snapshot) :
                FamilyPedigree.frohBuiltFrom(new File("${fam_dir}/roh/${fid}.${panel_name}.froh.tsv").readLines(), parentage)
            if (outputs_exist && same_inputs && !ancestry_redo) {
                plan.roh.existing.add(fid)
                return
            }
            plan.roh.needed.add(fid)
            if (outputs_exist && !same_inputs) {
                plan.roh.edited.add(fid)
            }
            if (ancestry_redo) {
                plan.roh.from_ancestry.add(fid)
                return
            }
            def panel_bcf = "${fam_dir}/ancestry/${fid}.panel_gt.${panel_name}.bcf"
            def inputs_exist = new File(panel_bcf).exists() && new File("${panel_bcf}.csi").exists() &&
                new File("${fam_dir}/ancestry/${fid}.${panel_name}.ancestry.tsv").exists()
            if (!inputs_exist) {
                plan.roh.blocked.add(fid)
            }
        }

        // With the Parquet copies of roh and roh_genes: tables merged before the copies get them
        def cohort_tables_exist = (kinds + ['roh_windows']).every { kind ->
            new File("${params.data}/cohorts/${params.cohort_name}/roh/${params.cohort_name}.${panel_name}.${kind}.tsv").exists()
        } && kinds.findAll { kind -> kind in ['roh', 'roh_genes'] }.every { kind ->
            new File("${params.data}/cohorts/${params.cohort_name}/roh/${params.cohort_name}.${panel_name}.${kind}.parquet").exists()
        }
        plan.roh.need_cohort_merge = !cohort_tables_exist || plan.roh.needed.size() > 0
    }

    // Check existing individual gVCF files and VAF bedgraphs (both outputs of deepvariant_sample)
    individuals.each { barcode ->
        def smp_dir = Sharding.getSampleDir(params.data, barcode)
        def gvcf_tbi_path = "${smp_dir}/deepvariant/${barcode}.g.vcf.gz.tbi"
        def vaf_bedgraph_path = "${smp_dir}/sequences/${barcode}.vaf.bedgraph.gz"
        def vaf_bedgraph_tbi_path = "${smp_dir}/sequences/${barcode}.vaf.bedgraph.gz.tbi"
        
        // Without vaf_bedgraph, the gVCF alone is the sample's output: a cohort imported as gVCFs
        // has no VCF to build a bedgraph from, so requiring one would send it back to alignment
        def has_vaf_bedgraph = !require_vaf_bedgraph ||
            (new File(vaf_bedgraph_path).exists() && new File(vaf_bedgraph_tbi_path).exists())

        if (hasGvcf(gvcf_exists, barcode) && new File(gvcf_tbi_path).exists() && has_vaf_bedgraph) {
            plan.deepvariant_sample.existing.add(barcode)
        } else {
            // Only need DeepVariant if the individual's family needs deepvariant_family, or would
            // were it not held: a sample's own gVCF is the same for every cohort
            def fid = family_members[barcode]
            if (fid in plan.deepvariant_family.needed || fid in plan.pedigree_hold.uncalled) {
                plan.deepvariant_sample.needed.add(barcode)
            }
        }
    }
    
    // Check existing CRAM and bedgraph files (both produced by alignment workflow)
    // CRAM availability and bedgraph availability are tracked separately: a sample with a usable
    // CRAM but no coverage bedgraph only needs MOSDEPTH/TABIX_INDEX, never a full realignment.
    //
    // With no alignment input configured at all, a CRAM-less sample with a gVCF is the cohort's
    // normal state rather than something to look into - an imported gVCF cohort is nothing
    // but - so those are counted into one line instead of one per sample.
    def expects_crams = params.fastq_pattern || params.old_cram_37 || params.old_cram_38
    def gvcf_only_count = 0
    individuals.each { barcode ->
        def smp_dir = Sharding.getSampleDir(params.data, barcode)
        def cram_path = "${smp_dir}/sequences/${barcode}.${params.ref_name}.cram"
        def crai_path = "${smp_dir}/sequences/${barcode}.${params.ref_name}.cram.crai"
        def bedgraph_path = "${smp_dir}/sequences/${barcode}.by${params.bin}.bedgraph.gz"
        def bedgraph_tbi_path = "${smp_dir}/sequences/${barcode}.by${params.bin}.bedgraph.gz.tbi"

        def has_cram = new File(cram_path).exists() && new File(crai_path).exists()
        def has_bedgraph = new File(bedgraph_path).exists() && new File(bedgraph_tbi_path).exists()

        if (has_cram) {
            // The CRAM is usable, so every downstream step can consume it
            plan.alignment.existing.add(barcode)
            if (!has_bedgraph) {
                plan.alignment.need_bedgraph.add(barcode)
            }
        } else {
            plan.alignment.no_cram.add(barcode)
            // Hoisted out of the two branches below, which each needed it anyway, so the
            // three CRAM-less buckets can be told apart later without a second stat
            def has_gvcf = hasGvcf(gvcf_exists, barcode)
            if (has_gvcf) {
                plan.alignment.no_cram_with_gvcf.add(barcode)
            }

            // Only need alignment if the individual needs DeepVariant
            if (barcode in plan.deepvariant_sample.needed) {
                plan.alignment.needed.add(barcode)
            } else if (has_gvcf) {
                // Benign: nothing downstream reads the CRAM. Family calling consumes the
                // gVCF and the ancestry panel extraction reads it directly, so a missing
                // CRAM here costs nothing but the ability to regenerate coverage bedgraphs.
                def bedgraph_note = has_bedgraph ? "" : " (its coverage bedgraph is also absent and cannot be regenerated without the CRAM)"
                if (!expects_crams) {
                    gvcf_only_count += 1
                } else if (!quiet) {
                    log.info "Individual ${barcode} has no ${params.ref_name} CRAM, but its gVCF is present, so nothing downstream needs it${bedgraph_note}"
                }
            } else {
                // Genuinely stuck: no CRAM, no gVCF, and the family is already called, so
                // the plan will never schedule anything for this individual and the family's
                // outputs cannot contain it. See the STALE FAMILY OUTPUTS summary.
                if (!quiet) log.warn "Individual ${barcode} has neither a ${params.ref_name} CRAM nor a gVCF, and family ${family_members[barcode]} is already called - nothing will be scheduled for it and the family's outputs cannot include it. Provide input data for it, or remove it from the pedigree"
            }
        }
    }
    if (gvcf_only_count && !quiet) {
        log.info "${gvcf_only_count} individuals have a gVCF and no ${params.ref_name} CRAM, and no alignment input is configured - nothing downstream needs their CRAMs, but their coverage bedgraphs cannot be generated"
    }
    
    // Check existing ExpansionHunter outputs. Only when the step is requested, like wisecondorx.
    //
    // The catalog label is part of every file name, as the ancestry panel label is: nothing on
    // disk records which catalog a call was made with, so a new label is what makes a new
    // catalog recompute rather than reuse calls made with the old one.
    if ('expansionhunter' in RunContext.steps) {
        def label = params.expansionhunter_catalog_name

        individuals.each { barcode ->
            def prefix = "${Sharding.getSampleDir(params.data, barcode)}/str/expansionhunter/${barcode}.${label}"
            // length() > 0 rather than exists(): ExpansionHunter never writes either one empty
            def called = new File("${prefix}.vcf").length() > 0 && new File("${prefix}.json").length() > 0
            if (called) {
                plan.expansionhunter.existing.add(barcode)
            } else if (barcode in plan.alignment.existing || barcode in plan.alignment.needed) {
                plan.expansionhunter.needed.add(barcode)
            } else {
                // A gVCF-only sample, or one stuck with no input at all: nothing to call it from
                plan.expansionhunter.no_cram.add(barcode)
            }
        }

        // A family is rebuilt when its files are missing, one of its members is (re)called, or
        // its inputs snapshot differs from the one beside its table: its pedigree rows, and the
        // checksums of the thresholds table and of eh_family_table, so that an edited threshold
        // or a new classification reaches every family. It is built from the members that have
        // a call, so one with no CRAM is left out of it.
        def eh_thresholds = params.expansionhunter_thresholds ?
            (CohortState.sha256(params.expansionhunter_thresholds.toString()) ?: 'missing') : 'none'
        def eh_table_script = CohortState.sha256("${projectDir}/modules/expansionhunter/scripts/eh_family_table".toString())
        // A dummy's row is left out: the table never reads it, so editing one redoes nothing
        def eh_rows = [:]
        InputsSnapshot.pedigreeRows(new File(RunContext.state.pedigree_file.toString()).readLines()).each { row ->
            if (!DummyMember.isDummy(row[1])) {
                eh_rows.get(row[0], []) << row
            }
        }
        families.each { fid ->
            def members = members_by_family[fid] ?: []
            def callable = members.findAll { barcode ->
                barcode in plan.expansionhunter.existing || barcode in plan.expansionhunter.needed
            }
            if (!callable) {
                return
            }
            def prefix = "${Sharding.getFamilyDir(params.data, fid)}/str/expansionhunter/${fid}.${label}"
            def outputs_exist = ['vcf.gz', 'vcf.gz.tbi', 'genotypes.tsv'].every { ext ->
                new File("${prefix}.${ext}").exists()
            }
            def snapshot = InputsSnapshot.render([step: 'expansionhunter', label: label.toString(), family: fid.toString(),
                                                  thresholds: eh_thresholds, table_script: eh_table_script],
                                                 eh_rows[fid] ?: [])
            plan.expansionhunter.snapshots[fid] = snapshot
            if (fid in held) {
                if (outputs_exist) plan.expansionhunter.family_existing.add(fid)
                return
            }
            if (outputs_exist && InputsSnapshot.matches("${prefix}.inputs.tsv", snapshot) &&
                    !callable.any { barcode -> barcode in plan.expansionhunter.needed }) {
                plan.expansionhunter.family_existing.add(fid)
            } else {
                plan.expansionhunter.need_family.add(fid)
            }
        }

        def cohort_prefix = "${params.data}/cohorts/${params.cohort_name}/str/expansionhunter/${params.cohort_name}.${label}"
        // With the genotype table's Parquet copy: files merged before the copies get one
        def cohort_exist = ['vcf.gz', 'vcf.gz.tbi', 'genotypes.tsv', 'genotypes.parquet', 'loci.tsv', 'flags.tsv'].every { ext ->
            new File("${cohort_prefix}.${ext}").exists()
        }
        def any_family = plan.expansionhunter.need_family || plan.expansionhunter.family_existing
        plan.expansionhunter.need_cohort_merge = any_family &&
            (!cohort_exist || plan.expansionhunter.need_family.size() > 0)

        // REViewer pileups of the flagged genotypes, which only a thresholds table can flag. A
        // member is drawn again when it is called, or its family table rebuilt, in this run:
        // what is flagged may have changed. Otherwise when its metrics table, written even when
        // nothing is flagged, is missing.
        if (params.expansionhunter_reviewer && params.expansionhunter_thresholds) {
            individuals.each { barcode ->
                def fid = family_members[barcode]
                def has_table = fid in plan.expansionhunter.need_family || fid in plan.expansionhunter.family_existing
                // What is flagged comes from the family table, which a held family's is not
                if (!has_table || fid in held || !(barcode in plan.expansionhunter.existing || barcode in plan.expansionhunter.needed)) {
                    return
                }
                if (barcode in plan.expansionhunter.needed) {
                    plan.expansionhunter.need_reviewer.add(barcode)
                    return
                }
                def sample_dir = "${Sharding.getSampleDir(params.data, barcode)}/str/expansionhunter"
                def reviewed = new File("${sample_dir}/reviewer/${barcode}.${label}.metrics.tsv").length() > 0
                if (reviewed && !(fid in plan.expansionhunter.need_family)) {
                    return
                }
                def prefix = "${sample_dir}/${barcode}.${label}"
                if (new File("${prefix}_realigned.bam").length() > 0 && new File("${prefix}_realigned.bam.bai").length() > 0) {
                    plan.expansionhunter.need_reviewer.add(barcode)
                } else {
                    plan.expansionhunter.reviewer_no_bam.add(barcode)
                }
            }
        }
    }

    // Check existing MEGAnE outputs, as for ExpansionHunter: only when the step is requested, and
    // with mei_label in every file name as the only record of how a call was made.
    if ('mei' in RunContext.steps) {
        def label = params.mei_label
        def max_share = Mei.maxDiffChromShare(params.mei_max_diff_chrom_share)

        individuals.each { barcode ->
            // A library whose chr20 reads are this chimeric (mates on another chromosome, as
            // genomeqc measures it) makes MEGAnE run for days and call mostly noise: the sample is
            // left out, as one with no CRAM is, call or not. One not yet measured is called.
            if (max_share != null) {
                def qc = "${Sharding.getSampleDir(params.data, barcode)}/qc/genomeqc/${barcode}.${params.genomeqc_label}"
                def share = Mei.diffChromShare(new File("${qc}.chimeric.tsv"), new File("${qc}.stats.txt"))
                if (share != null && share > max_share) {
                    plan.mei.chimeric[barcode] = share
                    return
                }
            }
            def prefix = "${Sharding.getSampleDir(params.data, barcode)}/mei/megane/${barcode}.${label}"
            // A call is complete with every file the family and cohort steps read; bgzip writes
            // a header even with no record, so none is ever empty
            def called = Mei.CALL_SUFFIXES.every { suffix -> new File("${prefix}.${suffix}").length() > 0 }
            if (called) {
                plan.mei.existing.add(barcode)
            } else if (barcode in plan.alignment.existing || barcode in plan.alignment.needed) {
                plan.mei.needed.add(barcode)
            } else {
                plan.mei.no_cram.add(barcode)
            }
        }

        // A family is rebuilt when its VCF or transmission table is missing, one of its members is
        // (re)called, or its inputs snapshot - who its members' parents are, which the
        // transmission table is read against - is not the one beside its table. It is built from
        // the members that have a call, so one with no CRAM is left out of it. A member left out
        // for its chimeric share is named in the snapshot, so that leaving it out, or taking it
        // back, rebuilds the family; a family with none keeps the snapshot it always had.
        families.each { fid ->
            def members = members_by_family[fid] ?: []
            def callable = members.findAll { barcode ->
                barcode in plan.mei.existing || barcode in plan.mei.needed
            }
            if (!callable) {
                return
            }
            def prefix = "${Sharding.getFamilyDir(params.data, fid)}/mei/megane/${fid}.${label}"
            def outputs_exist = Mei.FAMILY_SUFFIXES.every { ext -> new File("${prefix}.${ext}").exists() }
            def header = [step: 'mei', label: label.toString(), family: fid.toString()]
            def chimeric = members.findAll { barcode -> plan.mei.chimeric.containsKey(barcode) }.sort()
            if (chimeric) {
                header.chimeric_excluded = chimeric.join(',')
            }
            def snapshot = InputsSnapshot.render(header, FamilyPedigree.parentage(cohort_family_rows[fid] ?: []))
            plan.mei.snapshots[fid] = snapshot
            if (fid in held) {
                if (outputs_exist) plan.mei.family_existing.add(fid)
                return
            }
            def same_inputs = InputsSnapshot.matches("${prefix}.inputs.tsv", snapshot)
            def recalled = callable.any { barcode -> barcode in plan.mei.needed }
            if (outputs_exist && same_inputs && !recalled) {
                plan.mei.family_existing.add(fid)
            } else {
                plan.mei.need_family.add(fid)
                if (outputs_exist && !same_inputs && !recalled) {
                    plan.mei.edited.add(fid)
                }
            }
        }

        // The cohort files are built from every sample's calls: a new call anywhere changes
        // every insertion's cohort frequency, and so its score. They also carry each child's
        // transmission, so a family joint-called again rebuilds them too.
        def cohort_prefix = "${params.data}/cohorts/${params.cohort_name}/mei/megane/${params.cohort_name}.${label}"
        // (samples.tsv since the private-call flag: a cohort without it is scored again once)
        def cohort_exist = ['internal_af.bed', 'candidates.tsv.gz', 'samples.tsv'].every { ext ->
            new File("${cohort_prefix}.${ext}").exists()
        }
        // ... and they name the samples left out for their chimeric share, so that a change of
        // that set (a new threshold, a sample measured since) rebuilds them. Files from before
        // that record are taken to leave none out.
        plan.mei.cohort_snapshot = InputsSnapshot.render(
            [step: 'mei', label: label.toString(), cohort: params.cohort_name.toString()],
            plan.mei.chimeric.keySet().sort().collect { barcode -> [barcode] })
        def cohort_record = new File("${cohort_prefix}.inputs.tsv")
        def cohort_changed = cohort_record.isFile() ?
            !InputsSnapshot.matches(cohort_record.path, plan.mei.cohort_snapshot) : !plan.mei.chimeric.isEmpty()
        def any_call = plan.mei.existing || plan.mei.needed
        plan.mei.need_cohort_merge = any_call && (!cohort_exist || cohort_changed || plan.mei.needed.size() > 0 || plan.mei.need_family.size() > 0)
    }

    // Check existing CNV coverage, when either step is requested: the panel is built from it. The
    // tag is in every file name, as mei_label is: a new bin or MAPQ is a new set of files.
    if ('cnv_coverage' in RunContext.steps || 'cnv_panel' in RunContext.steps) {
        def tag = cnvTag()
        individuals.each { barcode ->
            def prefix = "${Sharding.getSampleDir(params.data, barcode)}/coverage/${barcode}.${tag}"
            if (new File("${prefix}.bw").length() > 0 && new File("${prefix}.json").length() > 0) {
                plan.cnv_coverage.existing.add(barcode)
            } else if (barcode in plan.alignment.existing || barcode in plan.alignment.needed) {
                plan.cnv_coverage.needed.add(barcode)
            } else {
                plan.cnv_coverage.no_cram.add(barcode)
            }
        }
        def any_coverage = plan.cnv_coverage.existing || plan.cnv_coverage.needed

        // The fit depends on every sample, as the MEI cohort files do, so it is rebuilt whenever
        // one is (re)computed. A new panel version is a new file name. It holds each sample's
        // coverage sex against its pedigree sex, so it is rebuilt too when its inputs snapshot -
        // the family and the pedigree sex of every sample with coverage - is not the one beside it.
        def panel = ('cnv_coverage' in RunContext.steps) ? readCnvPanel() : null
        if (panel && !panel.error) {
            if (panel.tag != tag) {
                plan.cnv_coverage.fit_skip = "the panel in ${panel.dir} is ${panel.tag}, and this cohort's coverage ${tag}".toString()
            } else {
                plan.cnv_coverage.fit_path = "${params.data}/cohorts/${params.cohort_name}/coverage/${params.cohort_name}.${tag}.panel_v${panel.version}.fit.tsv".toString()
                // Sorted by family, then sample: a pedigree whose rows are only reordered is the same
                def fit_rows = (cohort_family_rows.keySet() as List).sort()
                    .collectMany { fid -> cohort_family_rows[fid] }
                    .findAll { row -> row[1] in plan.cnv_coverage.existing || row[1] in plan.cnv_coverage.needed }
                    .collect { row -> [row[0], row[1], row[4]] }
                plan.cnv_coverage.fit_snapshot = InputsSnapshot.render(
                    [step: 'cnv_coverage_fit', cohort: params.cohort_name.toString(), tag: tag.toString(), panel: "v${panel.version}".toString()],
                    fit_rows)
                def fit_exists = new File(plan.cnv_coverage.fit_path).exists()
                def fit_same = InputsSnapshot.matches(plan.cnv_coverage.fit_path.replaceAll(/\.tsv$/, '.inputs.tsv'), plan.cnv_coverage.fit_snapshot)
                plan.cnv_coverage.fit_edited = fit_exists && !fit_same && plan.cnv_coverage.needed.size() == 0
                plan.cnv_coverage.need_fit = any_coverage &&
                    (!fit_exists || !fit_same || plan.cnv_coverage.needed.size() > 0)
            }
        }

        // A complete panel version is done for good. Samples that gained coverage since it was
        // built are only reported: rebuilding it is a new cnv_panel_version.
        if ('cnv_panel' in RunContext.steps) {
            if (cnvPanelComplete()) {
                plan.cnv_panel.existing.add('cohort')
                def built_from = [] as Set
                def lines = new File("${cnvPanelVersionDir()}/controls.tsv").readLines()
                def header = lines ? lines[0].split('\t', -1) as List : []
                def sample_col = header.indexOf('sample')
                def reason_col = header.indexOf('exclusion_reason')
                if (sample_col >= 0) {
                    lines.drop(1).each { line ->
                        def cols = line.split('\t', -1)
                        def reason = reason_col >= 0 && reason_col < cols.size() ? cols[reason_col] : ''
                        if (sample_col < cols.size() && !reason.startsWith('no coverage')) {
                            built_from.add(cols[sample_col])
                        }
                    }
                }
                plan.cnv_panel.stale_controls = (plan.cnv_coverage.existing + plan.cnv_coverage.needed)
                    .findAll { barcode -> !(barcode in built_from) }
            } else if (any_coverage) {
                plan.cnv_panel.needed.add('cohort')
            }
        }
    }

    // How chrX and chrY are called (lib/Karyotype.groovy). A sample to call is haploid on the
    // contigs its coverage sex gives, read from its coverage JSON: on disk, or written by this
    // run's cnv_coverage, in which case the decision waits for it. A pedigree sex that disagrees,
    // an ambiguous coverage and a sample QC flag on the sex chromosomes all keep it diploid, and
    // so does having no coverage at all. Planned after the CNV coverage for that reason.
    //
    // A called sample keeps what its record says (no record: diploid, a call from before them).
    // The members' recorded contigs go beside each family's joint call, and the summary counts
    // the called samples that are diploid where their coverage now says haploid.
    if ('deepvariant_sample' in RunContext.steps || 'deepvariant_family' in RunContext.steps) {
        def dv = plan.deepvariant_sample
        def haploid_calling = params.deepvariant_haploid == null ? true : asBoolean(params.deepvariant_haploid)
        def cov_tag = cnvTag()
        def pedigree_sex = RunContext.state.pedigree_data?.sex ?: [:]
        def stub_run = workflow.stubRun
        dv.ploidy.tag = cov_tag

        def coverage_json = { barcode ->
            def f = new File("${Sharding.getSampleDir(params.data, barcode)}/coverage/${barcode}.${cov_tag}.json")
            if (f.length() == 0) return null
            try {
                def parsed = new groovy.json.JsonSlurper().parse(f)
                return parsed instanceof Map ? parsed : null
            } catch (Exception ignored) {
                return null
            }
        }
        // A family's sample QC rows, from its table on disk, read once: barcode -> [flags, karyotype]
        def family_qc = [:]
        def qc_row = { barcode ->
            if (!params.sampleqc_label) return null
            def fid = family_members[barcode]
            if (!family_qc.containsKey(fid)) {
                def rows = readTsvRows("${Sharding.getFamilyDir(params.data, fid)}/qc/${fid}.${params.sampleqc_label}.samples.tsv".toString())
                family_qc[fid] = rows.collectEntries { r ->
                    [r.sample, [flags: (r.flags ?: '.') == '.' ? [] : r.flags.split(',') as List, karyotype: r.karyotype]]
                }
            }
            return family_qc[fid][barcode]
        }
        def qc_flags = { barcode -> qc_row.call(barcode)?.flags ?: [] }
        def record_path = { barcode -> "${Sharding.getSampleDir(params.data, barcode)}/deepvariant/${barcode}.ploidy.json".toString() }

        if ('deepvariant_sample' in RunContext.steps) {
            dv.needed.each { barcode ->
                def sex = (pedigree_sex[barcode] ?: '').toString()
                if (!haploid_calling) {
                    dv.ploidy.decided[barcode] = Karyotype.decide(null, sex, [], cov_tag) + [reason: 'deepvariant_haploid is off']
                    return
                }
                def coverage = coverage_json.call(barcode)
                if (coverage != null) {
                    dv.ploidy.decided[barcode] = Karyotype.decide(coverage, sex, qc_flags.call(barcode), cov_tag)
                } else if ('cnv_coverage' in RunContext.steps && barcode in plan.cnv_coverage.needed) {
                    dv.ploidy.from_run[barcode] = [sex: sex, flags: qc_flags.call(barcode)]
                } else {
                    dv.ploidy.decided[barcode] = Karyotype.decide(null, sex, [], cov_tag)
                }
            }
        }

        // A called sample's record is read once here, for three things: the family record of a
        // joint call to make, the families whose joint call it is no longer what was built
        // from, and the report. With deepvariant_sex_recall, those the report finds diploid
        // where their coverage says haploid are called again on chrX and chrY - when they can
        // be: a CRAM, a regular file for a gVCF (an imported one is a link to someone else's
        // file), and a sample QC row that reads the same karyotype off its own evidence. And
        // not those an earlier run refused, its new call not being the old one made again:
        // the same reads give the same answer, so they wait for whoever removes the record.
        def joint_calling = 'deepvariant_family' in RunContext.steps
        def reporting = haploid_calling && 'deepvariant_sample' in RunContext.steps
        def sex_recall = reporting && asBoolean(params.deepvariant_sex_recall)
        def recorded_now = [:]
        def recall_candidates = [:]
        dv.existing.each { barcode ->
            def recorded = Karyotype.recorded(record_path.call(barcode), stub_run)
            recorded_now[barcode] = recorded
            if (joint_calling && family_members[barcode] in plan.deepvariant_family.needed) {
                dv.recorded[barcode] = recorded == null ? '?' : recorded.join(',')
            }
            if (!reporting) return
            dv.haploid_report.checked += 1
            if (recorded == null) {
                dv.haploid_report.unreadable.add(barcode)
                return
            }
            def coverage = coverage_json.call(barcode)
            if (coverage == null) {
                dv.haploid_report.no_coverage += 1
                return
            }
            def decision = Karyotype.decide(coverage, (pedigree_sex[barcode] ?: '').toString(), qc_flags.call(barcode), cov_tag)
            if (decision.haploid_contigs && !recorded) {
                dv.haploid_report.upgradable.add(barcode)
                if (sex_recall) {
                    def qc = qc_row.call(barcode)
                    def gvcf = new File("${Sharding.getSampleDir(params.data, barcode)}/deepvariant/${barcode}.g.vcf.gz")
                    def blocked = !(barcode in plan.alignment.existing) ? 'no CRAM' :
                        qc == null ? 'no sample QC row' :
                        qc.karyotype != decision.karyotype ? 'sample QC reads another karyotype' :
                        java.nio.file.Files.isSymbolicLink(gvcf.toPath()) ? 'the gVCF is a link' : null
                    def refused = blocked ? null :
                        Karyotype.refusal("${Sharding.getSampleDir(params.data, barcode)}/deepvariant/${barcode}.sexrecall.refused.json".toString())
                    if (refused != null) {
                        blocked = 'refused by an earlier re-call'
                        dv.sex_recall_refused[barcode] = refused
                    }
                    if (blocked) {
                        dv.sex_recall_blocked[blocked] = (dv.sex_recall_blocked[blocked] ?: 0) + 1
                    } else {
                        recall_candidates[barcode] = decision
                    }
                }
            } else if (!decision.haploid_contigs && decision.reason != 'karyotype') {
                // Diploid for a doubt, not for its karyotype: a coverage that is not close to whole
                // copy numbers (a partial loss of Y reads so), a pedigree sex that disagrees, a
                // sample QC flag. Counted by reason, so that none stays diploid unseen.
                def why = decision.reason.startsWith('pedigree') ? 'pedigree sex disagrees' : decision.reason
                dv.haploid_report.vetoed[why] = (dv.haploid_report.vetoed[why] ?: 0) + 1
            }
        }

        // The samples to call again: all of them, or the first of them with a limit, for a pilot
        def limit = (params.deepvariant_sex_recall_limit ?: 0) as int
        def chosen = (recall_candidates.keySet() as List).sort()
        if (limit > 0 && chosen.size() > limit) {
            dv.sex_recall_waiting = chosen.size() - limit
            chosen = chosen.take(limit)
        }
        chosen.each { barcode ->
            dv.sex_recall.add(barcode)
            dv.ploidy.recall[barcode] = recall_candidates[barcode]
            // Its family record, if its family is joint-called in this run, is this run's
            dv.recorded.remove(barcode)
        }

        // A family's joint call is stale on chrX and chrY when a member's record no longer says
        // what <FID>.norm.ploidy.tsv says the call was built from (no file: everyone diploid,
        // a call from before the records). Reported, and rebuilt only on request
        // (clean_ploidy_stale_families): the calls are noisier than they could be, not wrong.
        if (joint_calling) {
            plan.deepvariant_family.existing.each { fid ->
                if (fid in held) return
                def built = readTsvRows("${Sharding.getFamilyDir(params.data, fid)}/vcfs/${fid}.norm.ploidy.tsv".toString())
                    .collectEntries { r -> [r.sample, r.haploid_contigs == '-' ? '' : r.haploid_contigs] }
                def changed = (members_by_family[fid] ?: []).findAll { barcode -> recorded_now[barcode] != null }
                    .collect { barcode -> [barcode, built[barcode] ?: '', recorded_now[barcode].join(',')] }
                    .findAll { _barcode, before, now -> before != '?' && before != now }
                if (changed) {
                    plan.ploidy_stale[fid] = [
                        members: members_by_family[fid] ?: [], missing: [], extra: [], without_gvcf: [],
                        ploidy : changed.collect { barcode, before, now -> "${barcode}: ${before ?: 'diploid'} -> ${now ?: 'diploid'}" }.join(', ').toString()
                    ]
                }
            }
        }
    }

    // Check existing SVengers calls, only when the step is requested, with svengers_label in every
    // file name as the only record of how a sample was called. A sample is called when its VCF,
    // index and a store marked complete are there. One to call needs a CRAM and a VAF track, on
    // disk or made in this run; its depth tracks are made by the step when nothing else makes them.
    if ('svengers' in RunContext.steps) {
        def label = params.svengers_label.toString()
        def aligning = 'alignment' in RunContext.steps
        def calling_snvs = 'deepvariant_sample' in RunContext.steps && params.vaf_bedgraph
        individuals.each { barcode ->
            def smp_dir = Sharding.getSampleDir(params.data, barcode)
            if (Svengers.called(smp_dir, barcode, label)) {
                plan.svengers.existing.add(barcode)
                // A call made before the step ran wave-qc
                if (new File(Svengers.outputs(smp_dir, barcode, label).wave_qc).length() == 0) {
                    plan.svengers.need_wave.add(barcode)
                }
                return
            }
            // A CRAM to align only counts when this run aligns it
            def realigned = aligning && barcode in plan.alignment.needed
            if (!(barcode in plan.alignment.existing || realigned)) {
                plan.svengers.no_cram.add(barcode)
                return
            }
            def vaf = Svengers.vafTrack(smp_dir, barcode)
            def vaf_from_deepvariant = calling_snvs && barcode in plan.deepvariant_sample.needed
            if (!vaf_from_deepvariant && !Svengers.present(vaf.vaf, vaf.vaf_tbi)) {
                plan.svengers.no_vaf.add(barcode)
                return
            }
            plan.svengers.needed.add(barcode)
            if (vaf_from_deepvariant) {
                plan.svengers.vaf_from_deepvariant.add(barcode)
            }
            def tracks = Svengers.depthTracks(smp_dir, barcode, params.bin)
            if (realigned || (aligning && barcode in plan.alignment.need_bedgraph)) {
                plan.svengers.depth_from_alignment.add(barcode)
            } else if (!Svengers.present(tracks.q40, tracks.q40_tbi)) {
                plan.svengers.need_depth.add(barcode)
            }
            // A track of a CRAM aligned again in this run is of the old CRAM
            if (realigned || !Svengers.present(tracks.q0, tracks.q0_tbi)) {
                plan.svengers.need_allmq.add(barcode)
            }
        }
    }

    // Only when the step is requested, like ancestry, and after svengers, whose wave QC it reads.
    // The checks per individual and per family are a large share of a planning pass that nothing
    // reads otherwise: every consumer of plan.wisecondorx - the WISECONDORX call, the summary and
    // the completion block - is itself gated on the step.
    if ('wisecondorx' in RunContext.steps) {
        // A sample's calls are current when its aberrations, chr-prefixed copy and JSON are there
        // and the JSON names this reference, bin size and predict arguments, and the wave this
        // run would divide out: the svengers wave QC's track when the QC's cause is one of
        // wisecondorx_wave_causes, else none. A sample whose wave QC this run's svengers step
        // makes is predicted again, after it. Calls made before the JSON existed are redone.
        def wcx = plan.wisecondorx
        def wcx_expect = [reference: new File(wisecondorxReference()).name,
                          binsize: params.wisecondorx_binsize as int,
                          predict_args: (params.wisecondorx_predict_args ?: '').toString()]
        def wcx_causes = wisecondorxWaveCauses()
        def wcx_label = params.svengers_label ? params.svengers_label.toString() : ''
        def wcx_making_qc = wcx_label && wcx_causes && 'svengers' in RunContext.steps
        individuals.each { barcode ->
            def smp_dir = Sharding.getSampleDir(params.data, barcode)
            def npz_path = "${smp_dir}/svs/wisecondorx/${barcode}.${params.wisecondorx_binsize}.npz"
            def predict_bed_path = "${smp_dir}/svs/wisecondorx/${barcode}_aberrations.bed"
            def chr_bed_path = "${smp_dir}/svs/wisecondorx/${barcode}_aberrations.chr.bed"
            def json_path = "${smp_dir}/svs/wisecondorx/${barcode}.wisecondorx.json"

            def npz_exists = new File(npz_path).exists()
            def qc_now = wcx_making_qc && (barcode in plan.svengers.needed || barcode in plan.svengers.need_wave)
            def out = (wcx_label && wcx_causes) ? Svengers.outputs(smp_dir, barcode, wcx_label) : null
            def qc_disk = out && !qc_now && new File(out.wave_qc).length() > 0
            def track_disk = qc_disk && new File(out.wave).length() > 0
            def wave = (track_disk && wisecondorxWaveCause(out.wave_qc) in wcx_causes) ? new File(out.wave).name : null
            def done = new File(predict_bed_path).exists() && new File(chr_bed_path).exists()

            if (done && !qc_now && wisecondorxRun(json_path) == wcx_expect + [wave: wave]) {
                wcx.existing.add(barcode)
            } else if (npz_exists || barcode in plan.alignment.existing || barcode in plan.alignment.needed) {
                // Predicted from its NPZ, or from its CRAM when it has none yet
                wcx.needed.add(barcode)
                wcx.need_predict.add(barcode)
                if (!npz_exists) {
                    wcx.need_npz.add(barcode)
                }
                if (qc_now) {
                    wcx.wave_from_run.add(barcode)
                } else if (qc_disk) {
                    wcx.wave_on_disk[barcode] = [qc: out.wave_qc, wave: track_disk ? out.wave : null]
                }
            }
        }

        // Check existing WisecondorX family aberrations files
        families.each { fid ->
            def family_aberrations_path = "${Sharding.getFamilyDir(params.data, fid)}/svs/wisecondorx/${fid}_aberrations.bed"
            def family_aberrations_exists = new File(family_aberrations_path).exists()

            // Merged again when a member is predicted again in this run
            def member_predicted = (members_by_family[fid] ?: []).any { barcode -> barcode in plan.wisecondorx.needed }
            if ((!family_aberrations_exists || member_predicted) && !(fid in held)) {
                // Check if any family members have or will have individual aberrations
                def family_has_aberrations = (members_by_family[fid] ?: []).any { barcode ->
                    barcode in plan.wisecondorx.existing || barcode in plan.wisecondorx.needed
                }

                if (family_has_aberrations) {
                    plan.wisecondorx.need_family_merge[fid] = true
                }
            }
        }

        // Check existing WisecondorX annotated family aberrations files
        families.each { fid ->
            def fam_dir = Sharding.getFamilyDir(params.data, fid)
            def annotated_aberrations_path = "${fam_dir}/svs/wisecondorx/${fid}_aberrations.annotated.bed"
            def annotated_aberrations_exists = new File(annotated_aberrations_path).exists()

            if ((!annotated_aberrations_exists || plan.wisecondorx.need_family_merge[fid] == true) && !(fid in held)) {
                // Check if family has or will have merged aberrations
                def family_aberrations_path = "${fam_dir}/svs/wisecondorx/${fid}_aberrations.bed"
                def has_family_aberrations = new File(family_aberrations_path).exists() || plan.wisecondorx.need_family_merge[fid] == true

                if (has_family_aberrations) {
                    plan.wisecondorx.need_family_annotate[fid] = true
                }
            }
        }

        // Check existing WisecondorX cohort aberrations file. Merged again whenever a family's
        // annotated aberrations are (re)built in this run, as the cohort BCF is.
        def cohort_aberrations_path = "${params.data}/cohorts/${params.cohort_name}/svs/wisecondorx/${params.cohort_name}_aberrations.bed"
        // With its Parquet copy: a cohort file merged before the copies were written gets one
        def cohort_aberrations_exists = new File(cohort_aberrations_path).exists() &&
            new File(cohort_aberrations_path.replaceAll(/\.bed$/, '.parquet')).exists()
        def family_annotated = plan.wisecondorx.need_family_annotate.any { _fid, needed -> needed == true }

        if (family_annotated) {
            plan.wisecondorx.need_cohort_merge = true
        } else if (!cohort_aberrations_exists) {
            // Check if any families have annotated family aberrations
            plan.wisecondorx.need_cohort_merge = families.any { fid ->
                def annotated_family_aberrations_path = "${Sharding.getFamilyDir(params.data, fid)}/svs/wisecondorx/${fid}_aberrations.annotated.bed"
                new File(annotated_family_aberrations_path).exists()
            }
        }
    }

    // The corrected coverage (cnv_cov_correct), after both: GC divided out of every sample with
    // coverage and, when svengers_label names a call whose wave-qc fitted one, its coverage wave.
    // A sample is corrected again when its raw coverage is, when this run's svengers step makes
    // its wave, or when the wave its corrected JSON names is not the one there is now (a track
    // that appeared, or a new label). The corrected panel v<version>c is built once, like the raw.
    if (params.cnv_cov_correct && ('cnv_coverage' in RunContext.steps || 'cnv_panel' in RunContext.steps)) {
        def ctag = "${cnvTag()}c"
        def label = params.svengers_label ? params.svengers_label.toString() : ''
        def making_waves = label && 'svengers' in RunContext.steps
        (plan.cnv_coverage.existing + plan.cnv_coverage.needed).each { barcode ->
            def smp_dir = Sharding.getSampleDir(params.data, barcode)
            def prefix = "${smp_dir}/coverage/${barcode}.${ctag}"
            def track = label ? Svengers.outputs(smp_dir, barcode, label).wave : null
            def wave_now = making_waves && (barcode in plan.svengers.needed || barcode in plan.svengers.need_wave)
            def wave_disk = track && !wave_now && new File(track).length() > 0
            def expected = (wave_now || wave_disk) ? new File(track).name : null
            def done = new File("${prefix}.bw").length() > 0 && new File("${prefix}.json").length() > 0
            if (done && !wave_now && !(barcode in plan.cnv_coverage.needed) && cnvCorrectedWave("${prefix}.json") == expected) {
                plan.cnv_coverage.corrected_existing.add(barcode)
            } else if ('cnv_coverage' in RunContext.steps) {
                plan.cnv_coverage.need_correct.add(barcode)
                if (wave_now) {
                    plan.cnv_coverage.wave_from_run.add(barcode)
                } else if (wave_disk) {
                    plan.cnv_coverage.wave_on_disk[barcode] = track
                }
            }
            if (expected) {
                plan.cnv_coverage.with_wave += 1
            }
        }
        if ('cnv_panel' in RunContext.steps) {
            if (cnvPanelComplete(true)) {
                plan.cnv_panel.corrected_existing.add('cohort')
            } else if (plan.cnv_coverage.corrected_existing || plan.cnv_coverage.need_correct) {
                plan.cnv_panel.corrected_needed.add('cohort')
            }
        }
    }

    // Check existing sample QC, as for mei: only when the step is requested, with sampleqc_label
    // in every file name. The family and cohort tables are also checked against the inputs
    // snapshot they were built from - the pedigree rows, which members have an extract and a
    // coverage JSON, whether the family BCF is read - so that a pedigree edit, which leaves every
    // file in place, still redoes the family and the cohort. Planned after the CNV coverage,
    // whose JSONs the sex check reads.
    if ('sampleqc' in RunContext.steps) {
        def qc = plan.sampleqc
        def label = params.sampleqc_label
        def cov_tag = cnvTag()
        // In every snapshot, so that a new cutoff redoes every family and the cohort
        def hom_cutoff = params.sampleqc_hom_cutoff.toString().toBigDecimal().stripTrailingZeros().toPlainString()

        individuals.each { barcode ->
            def extract = "${Sharding.getSampleDir(params.data, barcode)}/qc/somalier/${barcode}.${label}.somalier"
            if (new File(extract).length() > 0) {
                qc.existing.add(barcode)
            } else if (barcode in plan.alignment.existing || barcode in plan.alignment.needed) {
                qc.needed.add(barcode)
            } else {
                qc.no_cram.add(barcode)
            }
        }

        def rows_by_family = [:]
        InputsSnapshot.pedigreeRows(new File(RunContext.state.pedigree_file.toString()).readLines()).each { row ->
            rows_by_family.get(row[0], []) << row
        }
        def cohort_rows = []
        families.each { fid ->
            def rows = rows_by_family[fid] ?: []
            def with_extract = rows.collect { row -> row[1] }.findAll { barcode ->
                barcode in qc.existing || barcode in qc.needed
            } as LinkedHashSet
            if (!with_extract) {
                return
            }
            // A JSON on disk, or one this run's cnv_coverage makes
            def with_coverage = with_extract.findAll { barcode ->
                if (new File("${Sharding.getSampleDir(params.data, barcode)}/coverage/${barcode}.${cov_tag}.json").length() > 0) {
                    return true
                }
                if ('cnv_coverage' in RunContext.steps && barcode in plan.cnv_coverage.needed) {
                    qc.coverage_from_run.add(barcode)
                    return true
                }
                return false
            } as LinkedHashSet
            // The norm.bcf, on disk or called in this run, when the family has a parent and child.
            // A dummy parent has no genotypes to count errors against. Its row stays in the
            // snapshot all the same: the expected kinships go through it.
            def members = rows.collect { row -> row[1] }.findAll { barcode -> !DummyMember.isDummy(barcode) } as Set
            def has_parent_child = rows.any { row -> row[2] in members || row[3] in members }
            def has_bcf = fid in plan.deepvariant_family.existing ||
                ('deepvariant_family' in RunContext.steps && fid in plan.deepvariant_family.needed)
            if (has_parent_child && has_bcf) {
                qc.mendelian.add(fid)
            }

            def snapshot_rows = rows.collect { row ->
                row + [row[1] in with_extract ? 'yes' : 'no', row[1] in with_coverage ? cov_tag : '-']
            }
            cohort_rows.addAll(snapshot_rows)
            def snapshot = InputsSnapshot.render([step: 'sampleqc', label: label, hom_cutoff: hom_cutoff, family: fid,
                                                  mendelian: fid in qc.mendelian ? "${fid}.norm.bcf".toString() : 'none'],
                                                 snapshot_rows)
            qc.snapshots[fid] = snapshot
            qc.extract_members[fid] = with_extract as List
            qc.coverage_members[fid] = with_coverage as List

            def prefix = "${Sharding.getFamilyDir(params.data, fid)}/qc/${fid}.${label}"
            def tables_exist = ['samples', 'pairs', 'flags'].every { kind -> new File("${prefix}.${kind}.tsv").length() > 0 }
            if (fid in held) {
                if (tables_exist) qc.family_existing.add(fid)
                return
            }
            def same_inputs = InputsSnapshot.matches("${prefix}.inputs.tsv", snapshot)
            if (tables_exist && same_inputs && !with_extract.any { barcode -> barcode in qc.needed }) {
                qc.family_existing.add(fid)
            } else {
                qc.need_family.add(fid)
                if (tables_exist && new File("${prefix}.inputs.tsv").exists() && !same_inputs) {
                    qc.edited.add(fid)
                }
            }
        }

        if (qc.extract_members) {
            qc.cohort_snapshot = InputsSnapshot.render([step: 'sampleqc', label: label, hom_cutoff: hom_cutoff,
                                                        cohort: params.cohort_name.toString()],
                                                       cohort_rows)
            def cohort_prefix = "${params.data}/cohorts/${params.cohort_name}/qc/${params.cohort_name}.${label}"
            def cohort_exist = ['samples.tsv', 'pairs.tsv', 'flags.tsv', 'html'].every { ext ->
                new File("${cohort_prefix}.${ext}").length() > 0
            }
            def cohort_same = InputsSnapshot.matches("${cohort_prefix}.inputs.tsv", qc.cohort_snapshot)
            qc.cohort_edited = cohort_exist && new File("${cohort_prefix}.inputs.tsv").exists() && !cohort_same
            qc.need_cohort = !cohort_exist || !cohort_same || qc.need_family.size() > 0
        }
    }

    // Check existing genome QC, as for sampleqc: only when the step is requested, with
    // genomeqc_label in every file name. A sample is measured once, from its CRAM on disk or
    // aligned in this run. A family with a BCF, on disk or called in this run, is redone when its
    // inputs snapshot - its pedigree rows and the TR BED - differs from the one on disk, or when
    // its BCF is called in this run or is newer than its table. The cohort's snapshot names its
    // samples and families, the sample information table and genomeqc_tables by checksum, so an
    // edited table or new flag rules regather it, which is cheap. It reads each sample's
    // WisecondorX statistics and calls too (CNV_NOISY, CNV_FRAGMENTED): this run's for a sample
    // the wisecondorx step predicts again, those on disk otherwise, and is regathered when one is
    // predicted in this run or one on disk is newer than its flags table.
    if ('genomeqc' in RunContext.steps) {
        def gq = plan.genomeqc
        def label = params.genomeqc_label.toString()
        def tr_name = params.genomeqc_tr_bed ? new File(params.genomeqc_tr_bed.toString()).name : 'none'
        def aligning = 'alignment' in RunContext.steps

        individuals.each { barcode ->
            def table = "${Sharding.getSampleDir(params.data, barcode)}/qc/genomeqc/${barcode}.${label}.tsv"
            def has_cram = barcode in plan.alignment.existing || (aligning && barcode in plan.alignment.needed)
            if (new File(table).length() > 0) {
                gq.existing.add(barcode)
            } else if (has_cram) {
                gq.needed.add(barcode)
            } else {
                gq.no_cram.add(barcode)
            }
            // The sequencing units, a table of their own: the samples measured before it existed
            // get it from their CRAM without measuring the rest again
            def units = "${Sharding.getSampleDir(params.data, barcode)}/qc/genomeqc/${barcode}.${label}.units.tsv"
            if (new File(units).length() > 0) {
                gq.units_existing.add(barcode)
            } else if (has_cram) {
                gq.units_needed.add(barcode)
            }
            // The unmapped reads, a table of their own for the same reason
            def unmapped = "${Sharding.getSampleDir(params.data, barcode)}/qc/genomeqc/${barcode}.${label}.unmapped.tsv"
            if (new File(unmapped).length() > 0) {
                gq.unmapped_existing.add(barcode)
            } else if (has_cram) {
                gq.unmapped_needed.add(barcode)
            }
            // The chimeric pairs, from the chr20 stats GENOMEQC_SAMPLE writes: those on disk for a
            // sample measured before the table existed, this run's for a sample measured now
            def sample_dir = "${Sharding.getSampleDir(params.data, barcode)}/qc/genomeqc"
            if (new File("${sample_dir}/${barcode}.${label}.chimeric.tsv").length() > 0) {
                gq.chimeric_existing.add(barcode)
            } else if (barcode in gq.needed || new File("${sample_dir}/${barcode}.${label}.stats.txt").length() > 0) {
                gq.chimeric_needed.add(barcode)
            }
        }

        def rows_by_family = [:]
        InputsSnapshot.pedigreeRows(new File(RunContext.state.pedigree_file.toString()).readLines()).each { row ->
            rows_by_family.get(row[0], []) << row
        }
        families.each { fid ->
            def bcf_from_run = 'deepvariant_family' in RunContext.steps && fid in plan.deepvariant_family.needed
            if (!(fid in plan.deepvariant_family.existing) && !bcf_from_run) {
                return
            }
            // columns: the version of the family table's columns, so that a table written before
            // het_low_gq_share (v2) or low_vaf_het_excess (v3) is redone (seconds per family) rather
            // than read without it
            def snapshot = InputsSnapshot.render([step: 'genomeqc', label: label, family: fid.toString(), tr_bed: tr_name,
                                                  columns: 'v3'],
                                                 rows_by_family[fid] ?: [])
            gq.snapshots[fid] = snapshot
            def fam_dir = Sharding.getFamilyDir(params.data, fid)
            def prefix = "${fam_dir}/qc/${fid}.${label}"
            def table = new File("${prefix}.variants.tsv")
            def same_inputs = InputsSnapshot.matches("${prefix}.inputs.tsv", snapshot)
            def newer = table.length() > 0 && new File("${fam_dir}/vcfs/${fid}.norm.bcf").lastModified() > table.lastModified()
            if (fid in held) {
                if (table.length() > 0) gq.family_existing.add(fid)
                return
            }
            if (table.length() > 0 && same_inputs && !bcf_from_run && !newer) {
                gq.family_existing.add(fid)
            } else {
                gq.need_family.add(fid)
                if (table.length() > 0 && new File("${prefix}.inputs.tsv").exists() && !same_inputs) {
                    gq.edited.add(fid)
                }
            }
        }

        def all_samples = (gq.existing + gq.needed) as List
        if (all_samples || gq.snapshots) {
            def info_key = params.genomeqc_sample_info ?
                (CohortState.sha256(params.genomeqc_sample_info.toString()) ?: 'missing').take(16) : 'none'
            def rules_key = CohortState.sha256("${projectDir}/modules/genomeqc/scripts/genomeqc_tables".toString()).take(16)
            def cohort_prefix = "${params.data}/cohorts/${params.cohort_name}/qc/${params.cohort_name}.${label}"
            def flags_time = new File("${cohort_prefix}.flags.tsv").lastModified()
            def wcx_run = 'wisecondorx' in RunContext.steps ? (plan.wisecondorx.need_predict as Set) : ([] as Set)
            def wcx_newer = false
            all_samples.each { barcode ->
                if (barcode in wcx_run) {
                    gq.wcx_from_run.add(barcode)
                    return
                }
                def wcx_dir = "${Sharding.getSampleDir(params.data, barcode)}/svs/wisecondorx"
                def stats = new File("${wcx_dir}/${barcode}_statistics.txt")
                // Present, as the run's own are: a WisecondorX file is never empty, a stub's is
                if (stats.exists() && new File("${wcx_dir}/${barcode}_aberrations.bed").exists()) {
                    gq.wcx_existing.add(barcode)
                    wcx_newer = wcx_newer || stats.lastModified() > flags_time
                }
            }
            def cohort_rows = all_samples.collect { barcode -> ['sample', barcode.toString()] }.sort() +
                ((gq.wcx_existing + gq.wcx_from_run) as List).collect { barcode -> ['wisecondorx', barcode.toString()] }.sort() +
                (gq.snapshots.keySet() as List).collect { fid -> ['family', fid.toString()] }.sort()
            gq.cohort_snapshot = InputsSnapshot.render([step: 'genomeqc', label: label, cohort: params.cohort_name.toString(),
                                                        tr_bed: tr_name, sample_info: info_key, rules: rules_key],
                                                       cohort_rows)
            def cohort_exist = ['samples', 'flags'].every { kind -> new File("${cohort_prefix}.${kind}.tsv").length() > 0 }
            def cohort_same = InputsSnapshot.matches("${cohort_prefix}.inputs.tsv", gq.cohort_snapshot)
            gq.cohort_edited = cohort_exist && new File("${cohort_prefix}.inputs.tsv").exists() && !cohort_same
            gq.need_cohort = !cohort_exist || !cohort_same || gq.needed.size() > 0 || gq.need_family.size() > 0 ||
                gq.units_needed.size() > 0 || gq.unmapped_needed.size() > 0 || gq.chimeric_needed.size() > 0 ||
                gq.wcx_from_run.size() > 0 || wcx_newer
        }
    }

    // Check existing mito tables, as for genomeqc: only when the step is requested, with mito_label
    // in every file name. A sample is called once, from its CRAM on disk or aligned in this run. A
    // family with a member that has tables is redone when its inputs snapshot - its pedigree rows,
    // its members with tables and the checksum of mito_tables - differs from the one on disk, or
    // when a member is called in this run or its tables are newer than the family's. The cohort's
    // snapshot names its samples and families and the checksum of mito_tables.
    if ('mito' in RunContext.steps) {
        def mt = plan.mito
        def label = params.mito_label.toString()
        def aligning = 'alignment' in RunContext.steps
        def rules_key = CohortState.sha256("${projectDir}/modules/mito/scripts/mito_tables".toString()).take(16)
        // The annotation bundle's MANIFEST checksum, in the family and cohort snapshots when a
        // bundle is set: a new bundle redoes those tables, and no sample. Without one, the
        // snapshots are what they were before the bundle existed.
        def annotation_key = params.mito_annotation ?
            [annotation: CohortState.sha256("${params.mito_annotation}/MANIFEST.tsv".toString()).take(16)] : [:]
        def sample_prefix = { barcode -> "${Sharding.getSampleDir(params.data, barcode)}/mito/${barcode}.${label}" }

        individuals.each { barcode ->
            def prefix = sample_prefix.call(barcode)
            def has_cram = barcode in plan.alignment.existing || (aligning && barcode in plan.alignment.needed)
            if (['tsv', 'calls.tsv', 'counts.tsv.gz'].every { suffix -> new File("${prefix}.${suffix}").length() > 0 }) {
                mt.existing.add(barcode)
            } else if (has_cram) {
                mt.needed.add(barcode)
            } else {
                mt.no_cram.add(barcode)
            }
        }

        def with_tables = (mt.existing + mt.needed) as Set
        def rows_by_family = [:]
        InputsSnapshot.pedigreeRows(new File(RunContext.state.pedigree_file.toString()).readLines()).each { row ->
            rows_by_family.get(row[0], []) << row
        }
        families.each { fid ->
            def rows = rows_by_family[fid] ?: []
            def members = rows.collect { row -> row[1].toString() }.findAll { barcode -> barcode in with_tables }.unique().sort()
            if (!members) {
                return
            }
            mt.members[fid] = members
            def snapshot = InputsSnapshot.render([step: 'mito', label: label, family: fid.toString(),
                                                  members: members.join(','), rules: rules_key] + annotation_key,
                                                 rows)
            mt.snapshots[fid] = snapshot
            def prefix = "${Sharding.getFamilyDir(params.data, fid)}/mito/${fid}.${label}"
            def table = new File("${prefix}.transmission.tsv")
            def done = table.length() > 0 && new File("${prefix}.lineage.tsv").length() > 0
            def same_inputs = InputsSnapshot.matches("${prefix}.inputs.tsv", snapshot)
            def from_run = members.any { barcode -> barcode in mt.needed }
            def newer = done && members.any { barcode -> new File("${sample_prefix.call(barcode)}.calls.tsv").lastModified() > table.lastModified() }
            if (fid in held) {
                if (done) mt.family_existing.add(fid)
                return
            }
            if (done && same_inputs && !from_run && !newer) {
                mt.family_existing.add(fid)
            } else {
                mt.need_family.add(fid)
                if (done && new File("${prefix}.inputs.tsv").exists() && !same_inputs) {
                    mt.edited.add(fid)
                }
            }
        }

        if (with_tables) {
            def cohort_rows = (with_tables as List).collect { barcode -> ['sample', barcode.toString()] }.sort() +
                (mt.snapshots.keySet() as List).collect { fid -> ['family', fid.toString()] }.sort()
            mt.cohort_snapshot = InputsSnapshot.render([step: 'mito', label: label, cohort: params.cohort_name.toString(),
                                                        rules: rules_key] + annotation_key,
                                                       cohort_rows)
            def cohort_prefix = "${params.data}/cohorts/${params.cohort_name}/mito/${params.cohort_name}.${label}"
            def cohort_exist = ['samples', 'sites', 'artefacts'].every { kind -> new File("${cohort_prefix}.${kind}.tsv").exists() } &&
                new File("${cohort_prefix}.samples.tsv").length() > 0
            def cohort_same = InputsSnapshot.matches("${cohort_prefix}.inputs.tsv", mt.cohort_snapshot)
            mt.cohort_edited = cohort_exist && new File("${cohort_prefix}.inputs.tsv").exists() && !cohort_same
            mt.need_cohort = !cohort_exist || !cohort_same || mt.needed.size() > 0 || mt.need_family.size() > 0
        }
    }

    // Check existing UPD tables, as for sampleqc: only when the step is requested, with upd_label in
    // every file name, and against the inputs snapshot they were built from - the pedigree rows,
    // which members are in the family BCF and have a coverage JSON, which ROH tables are read, the
    // gnomAD file and field - so that a pedigree edit still redoes the family and the cohort. A
    // family whose BCF or ROH tables are remade in this run is redone too: the snapshot names its
    // inputs, not their content. Planned after the CNV coverage and the ROH.
    if ('upd' in RunContext.steps) {
        def upd = plan.upd
        def label = params.upd_label
        def cov_tag = cnvTag()
        def roh_panel = params.ancestry_panel_name ?: ''
        // The roh panel's covered segments, when the bundle has its roh/ tier: centromeres, the
        // MHC and segmental duplications, where mismapped reads read as short UPDs, are left out
        def mask = params.ancestry_reference ? "${params.ancestry_reference}/roh/sites.tsv.gz".toString() : null
        upd.mask = mask && new File(mask).exists() ? mask : null
        def settings = [step: 'upd', label: label, af_field: params.upd_af_field.toString(),
                        gnomad: new File(params.gnomad_file.toString()).name, mask: upd.mask ?: 'none']

        def rows_by_family = [:]
        InputsSnapshot.pedigreeRows(new File(RunContext.state.pedigree_file.toString()).readLines()).each { row ->
            rows_by_family.get(row[0], []) << row
        }
        def cohort_rows = []
        families.each { fid ->
            def bcf_from_run = 'deepvariant_family' in RunContext.steps && fid in plan.deepvariant_family.needed
            if (!(fid in plan.deepvariant_family.existing) && !bcf_from_run) {
                // validateStepsAvailability stops the run on it: upd is a consumer of the BCF
                return
            }
            def rows = rows_by_family[fid] ?: []
            // The members the BCF holds: those its header names when it is on disk and not
            // remade in this run, else a member only with a gVCF, on disk or made in this run.
            // A dummy never.
            def header_samples = bcf_from_run ? null : plan.deepvariant_family.bcf_samples[fid] as Set
            // A held family's call may hold another cohort's members: it is not stale, and is held below
            if (header_samples != null && !(fid in held)) {
                def listed = rows.collect { row -> row[1] } as Set
                if (header_samples.any { sample -> !(sample in listed) }) {
                    // A call holding a sample the pedigree no longer puts in the family is stale
                    // (STALE FAMILY OUTPUTS), and UPD_FAMILY refuses a BCF sample its snapshot
                    // does not list: left out until the family is re-called
                    upd.stale_skipped.add(fid)
                    return
                }
            }
            def in_bcf = rows.collect { row -> row[1] }.findAll { barcode ->
                !DummyMember.isDummy(barcode) && (header_samples != null
                    ? barcode in header_samples
                    : (hasGvcf(gvcf_exists, barcode) || barcode in plan.deepvariant_sample.needed))
            } as LinkedHashSet
            if (!in_bcf) {
                return
            }
            def with_coverage = in_bcf.findAll { barcode ->
                if (new File("${Sharding.getSampleDir(params.data, barcode)}/coverage/${barcode}.${cov_tag}.json").length() > 0) {
                    return true
                }
                if ('cnv_coverage' in RunContext.steps && barcode in plan.cnv_coverage.needed) {
                    upd.coverage_from_run.add(barcode)
                    return true
                }
                return false
            } as LinkedHashSet
            // The roh step's tables, on disk or made in this run, for the members with no parent
            def roh_prefix = "${Sharding.getFamilyDir(params.data, fid)}/roh/${fid}.${roh_panel}"
            def roh_from_run = roh_panel && 'roh' in RunContext.steps && fid in plan.roh.needed
            def roh_on_disk = roh_panel && ['roh', 'froh'].every { kind -> new File("${roh_prefix}.${kind}.tsv").length() > 0 }
            if (roh_from_run || roh_on_disk) {
                upd.roh_families.add(fid)
                if (roh_from_run) {
                    upd.roh_from_run.add(fid)
                }
            }

            def snapshot_rows = rows.collect { row ->
                row + [row[1] in in_bcf ? 'yes' : 'no', row[1] in with_coverage ? cov_tag : '-']
            }
            cohort_rows.addAll(snapshot_rows)
            def snapshot = InputsSnapshot.render(settings + [family: fid, bcf: "${fid}.norm.bcf".toString(),
                                                             roh: fid in upd.roh_families ? "${fid}.${roh_panel}.roh.tsv".toString() : 'none'],
                                                 snapshot_rows)
            upd.snapshots[fid] = snapshot
            upd.coverage_members[fid] = with_coverage as List

            def prefix = "${Sharding.getFamilyDir(params.data, fid)}/upd/${fid}.${label}"
            def tables_exist = ['segments', 'events', 'members', 'windows'].every { kind -> new File("${prefix}.${kind}.tsv").length() > 0 }
            def same_inputs = InputsSnapshot.matches("${prefix}.inputs.tsv", snapshot)
            def remade = bcf_from_run || roh_from_run || with_coverage.any { barcode -> barcode in upd.coverage_from_run }
            if (fid in held) {
                if (tables_exist) upd.family_existing.add(fid)
                return
            }
            if (tables_exist && same_inputs && !remade) {
                upd.family_existing.add(fid)
            } else {
                upd.need_family.add(fid)
                if (tables_exist && new File("${prefix}.inputs.tsv").exists() && !same_inputs) {
                    upd.edited.add(fid)
                }
            }
        }

        if (upd.snapshots) {
            upd.cohort_snapshot = InputsSnapshot.render(settings + [cohort: params.cohort_name.toString()], cohort_rows)
            def cohort_prefix = "${params.data}/cohorts/${params.cohort_name}/upd/${params.cohort_name}.${label}"
            def cohort_exist = ['segments', 'events', 'members'].every { kind ->
                new File("${cohort_prefix}.${kind}.tsv").length() > 0
            }
            def cohort_same = InputsSnapshot.matches("${cohort_prefix}.inputs.tsv", upd.cohort_snapshot)
            upd.cohort_edited = cohort_exist && new File("${cohort_prefix}.inputs.tsv").exists() && !cohort_same
            upd.need_cohort = !cohort_exist || !cohort_same || upd.need_family.size() > 0
        }
    }

    // Check existing Wombat files. A table is done when it exists and was built from the family's
    // rows in this cohort's pedigree and with this run's ACMG ruleset, as its inputs snapshot
    // (wombat/inputs/<table>.inputs.tsv) records: an edit of a parent or a sex that keeps every
    // member rebuilds it, and so does setting, changing or removing wombat_acmg_ruleset. A table from
    // before the snapshots has none; it is taken as built from the family's pedigree file, which
    // is what wombat read then, so it is done when that file holds the cohort's rows and the run
    // sets no ACMG ruleset: such a table was built without one.
    families.each { fid ->
        def fam_dir = Sharding.getFamilyDir(params.data, fid)
        // Check if BCF2PARQUET output exists
        def bcf2parquet_output_path = "${fam_dir}/wombat/${fid}.${SplitLabel.rare(params)}.${params.vep_config_name}.annotated.parquet"
        def bcf2parquet_exists = new File(bcf2parquet_output_path).exists()

        def rows = cohort_family_rows[fid] ?: []
        def snapshot = FamilyPedigree.wombatSnapshot(fid.toString(), rows, params.wombat_acmg_ruleset?.toString())
        plan.wombat.inputs[fid] = [pedigree: FamilyPedigree.wombatPedigree(rows), snapshot: snapshot]
        def on_disk = plan.family_pedigree.on_disk[fid]
        def legacy_same = on_disk != null && FamilyPedigree.withoutPhenotype(on_disk) == FamilyPedigree.withoutPhenotype(rows)

        // Check if PYWOMBAT outputs exist (need to check for all configs if defined)
        def pywombat_exist = false
        def pywombat_complete = false
        if (params.wombat_config_list && !params.wombat_config_list.isEmpty() && bcf2parquet_exists) {
            def tables = params.wombat_config_list.collect { config_file ->
                def config_name = config_file.replaceAll(/\.ya?ml$/, '')
                def prefix = "${fid}.${SplitLabel.rare(params)}.${params.vep_config_name}.annotated.${config_name}"
                def inputs_path = "${fam_dir}/wombat/inputs/${prefix}.inputs.tsv"
                [exists: new File("${fam_dir}/wombat/${prefix}.tsv").exists(),
                 same: FamilyPedigree.wombatTableCurrent(new File(inputs_path).exists(), InputsSnapshot.matches(inputs_path, snapshot),
                                                         legacy_same, params.wombat_acmg_ruleset?.toString())]
            }
            pywombat_exist = tables.every { it.exists }
            pywombat_complete = tables.every { it.exists && it.same }
        }

        // Track BCF2PARQUET status
        plan.wombat.need_bcf2parquet[fid] = !bcf2parquet_exists

        // Determine if family needs Wombat processing. A held family's tables are taken as they are.
        if (fid in held) {
            if (pywombat_exist) plan.wombat.existing.add(fid)
        } else if (fid in plan.annotation.existing || fid in plan.annotation.needed) {
            if (pywombat_complete) {
                plan.wombat.existing.add(fid)
            } else {
                plan.wombat.needed.add(fid)
                if (pywombat_exist && !(fid in plan.annotation.needed)) plan.wombat.edited.add(fid)
            }
        }
    }

    // Check the existing cohort wombat tables, one per config. Like the cohort BCF, every table
    // is merged again whenever a family's wombat tables are (re)built in this run, and when its
    // Parquet copy is missing: a table merged before the copies were written gets one.
    (params.wombat_config_list ?: []).each { config_file ->
        def config_name = config_file.replaceAll(/\.ya?ml$/, '')
        def cohort_wombat_path = "${params.data}/cohorts/${params.cohort_name}/wombat/${params.cohort_name}.${SplitLabel.rare(params)}.${params.vep_config_name}.annotated.${config_name}.results.tsv"
        def cohort_wombat_parquet = cohort_wombat_path.replaceAll(/\.tsv$/, '.parquet')
        plan.wombat_cohort.need_merges[config_name] = !new File(cohort_wombat_path).exists() ||
            !new File(cohort_wombat_parquet).exists() ||
            plan.wombat.needed.size() > 0
    }
    if (plan.wombat_cohort.need_merges) {
        if (!plan.wombat_cohort.need_merges.any { k, v -> v == true }) {
            plan.wombat_cohort.existing.add('cohort')  // Single cohort entry
        } else if (plan.wombat.existing || plan.wombat.needed) {
            plan.wombat_cohort.needed.add('cohort')  // Single cohort entry
        }
    }

    // Check existing de novo tables, as for upd: only when the step is requested, with
    // denovo_label in every file name, and against the inputs snapshot they were built from - the
    // pedigree rows, which members have a CRAM and a coverage bedgraph, the Wombat table and the
    // mask bundle - so that a pedigree edit or a new CRAM redoes the family. A family whose Wombat
    // table or BCF is remade in this run, or newer on disk than its tables, is redone too. A
    // family waits, untouched, while its Wombat table is due and the wombat step is not
    // requested. CRAMs and bedgraphs made in this run are used. Planned after Wombat.
    if ('denovo' in RunContext.steps) {
        def denovo = plan.denovo
        def label = params.denovo_label
        def config_name = params.denovo_wombat_config.toString()
        def configs = (params.wombat_config_list ?: []).collect { config_file -> config_file.toString().replaceAll(/\.ya?ml$/, '') }
        def settings = [step: 'denovo', label: label, wombat_config: config_name,
                        masks: new File(params.denovo_masks.toString()).name, ref_name: params.ref_name.toString(),
                        bin: params.bin.toString()]

        def rows_by_family = [:]
        InputsSnapshot.pedigreeRows(new File(RunContext.state.pedigree_file.toString()).readLines()).each { row ->
            rows_by_family.get(row[0], []) << row
        }
        def real = { barcode -> barcode && barcode != '0' && !DummyMember.isDummy(barcode) }
        def cohort_rows = []
        families.each { fid ->
            def rows = rows_by_family[fid] ?: []
            def in_family = rows.collect { row -> row[1] } as Set
            // Only families with a child whose two parents are in it can have a de novo call
            if (!rows.any { row -> real.call(row[2]) && real.call(row[3]) && row[2] in in_family && row[3] in in_family }) {
                return
            }
            denovo.eligible.add(fid)
            def bcf_from_run = 'deepvariant_family' in RunContext.steps && fid in plan.deepvariant_family.needed
            if (!(fid in plan.deepvariant_family.existing) && !bcf_from_run) {
                // validateStepsAvailability stops the run on it: denovo is a consumer of the BCF
                return
            }
            def fam_dir = Sharding.getFamilyDir(params.data, fid)
            def table = new File("${fam_dir}/wombat/${fid}.${SplitLabel.rare(params)}.${params.vep_config_name}.annotated.${config_name}.tsv")
            def wombat_due = fid in plan.wombat.needed || !table.exists()
            def wombat_from_run = wombat_due && 'wombat' in RunContext.steps && config_name in configs &&
                (fid in plan.wombat.needed)
            if (wombat_due && !wombat_from_run && !(fid in held)) {
                denovo.waiting.add(fid)
                return
            }
            // A member's CRAM and bedgraph, on disk or made in this run
            def aligning = 'alignment' in RunContext.steps
            def members = rows.collect { row -> row[1] }.findAll { barcode -> real.call(barcode) }
            def with_cram = members.findAll { barcode ->
                if (aligning && barcode in plan.alignment.needed) {
                    denovo.crams_from_run.add(barcode)
                    return true
                }
                return barcode in plan.alignment.existing
            }
            def with_bedgraph = members.findAll { barcode ->
                if (aligning && (barcode in plan.alignment.needed || barcode in plan.alignment.need_bedgraph)) {
                    denovo.bedgraphs_from_run.add(barcode)
                    return true
                }
                // As the alignment step's own check: the bedgraph and its index
                def bedgraph = "${Sharding.getSampleDir(params.data, barcode)}/sequences/${barcode}.by${params.bin}.bedgraph.gz"
                return new File(bedgraph).exists() && new File("${bedgraph}.tbi").exists()
            }
            def snapshot_rows = rows.collect { row ->
                row + [row[1] in with_cram ? 'yes' : 'no', row[1] in with_bedgraph ? 'yes' : 'no']
            }
            cohort_rows.addAll(snapshot_rows)
            def snapshot = InputsSnapshot.render(settings + [family: fid.toString(), wombat_table: table.name], snapshot_rows)
            denovo.snapshots[fid] = snapshot
            denovo.crams[fid] = with_cram
            denovo.bedgraphs[fid] = with_bedgraph
            if (wombat_from_run) {
                denovo.wombat_from_run.add(fid)
            }

            def prefix = "${fam_dir}/denovo/${fid}.${label}"
            def dnm = new File("${prefix}.dnm.tsv")
            def tables_exist = ['dnm', 'qc'].every { kind -> new File("${prefix}.${kind}.tsv").length() > 0 }
            def same_inputs = InputsSnapshot.matches("${prefix}.inputs.tsv", snapshot)
            def bcf = new File("${fam_dir}/vcfs/${fid}.norm.bcf")
            def newer = tables_exist && (table.lastModified() > dnm.lastModified() || bcf.lastModified() > dnm.lastModified())
            def remade = bcf_from_run || wombat_from_run || newer ||
                with_cram.any { barcode -> barcode in denovo.crams_from_run }
            if (fid in held) {
                if (tables_exist) denovo.family_existing.add(fid)
                return
            }
            if (tables_exist && same_inputs && !remade) {
                denovo.family_existing.add(fid)
            } else {
                denovo.need_family.add(fid)
                if (tables_exist && new File("${prefix}.inputs.tsv").exists() && !same_inputs) {
                    denovo.edited.add(fid)
                }
            }
        }

        if (denovo.snapshots) {
            // The cohort's sampleqc flags table: the one this run's sampleqc step writes, else the
            // one on disk. The snapshot names it by the inputs snapshot it was built from, which
            // the plan knows before the run, so new sample QC tables regather the cohort's de novo
            // tables, which is cheap, and the same ones do not
            def qc_prefix = params.sampleqc_label ?
                "${params.data}/cohorts/${params.cohort_name}/qc/${params.cohort_name}.${params.sampleqc_label}" : null
            def qc_inputs = null
            if (qc_prefix && 'sampleqc' in RunContext.steps && plan.sampleqc.need_cohort && plan.sampleqc.cohort_snapshot) {
                denovo.sampleqc_from_run = true
                qc_inputs = plan.sampleqc.cohort_snapshot
            } else if (qc_prefix && new File("${qc_prefix}.flags.tsv").exists()) {
                denovo.sampleqc_flags = "${qc_prefix}.flags.tsv".toString()
                def stored = new File("${qc_prefix}.inputs.tsv")
                qc_inputs = stored.isFile() ? stored.getText('UTF-8') : "mtime ${new File(denovo.sampleqc_flags).lastModified()}".toString()
            }
            def qc_key = qc_inputs == null ? 'none' :
                "${params.sampleqc_label}@${java.security.MessageDigest.getInstance('SHA-256').digest(qc_inputs.getBytes('UTF-8')).encodeHex().toString().take(16)}".toString()
            // The genome QC samples table, the same way: each child's seq_class, which sets its
            // reference, and its CELL_LINE flag, which leaves it out of the reference
            def gq_prefix = params.genomeqc_label ?
                "${params.data}/cohorts/${params.cohort_name}/qc/${params.cohort_name}.${params.genomeqc_label}" : null
            def gq_inputs = null
            if (gq_prefix && 'genomeqc' in RunContext.steps && plan.genomeqc.need_cohort && plan.genomeqc.cohort_snapshot) {
                denovo.genomeqc_from_run = true
                gq_inputs = plan.genomeqc.cohort_snapshot
            } else if (gq_prefix && new File("${gq_prefix}.samples.tsv").exists()) {
                denovo.genomeqc_samples = "${gq_prefix}.samples.tsv".toString()
                def stored = new File("${gq_prefix}.inputs.tsv")
                gq_inputs = stored.isFile() ? stored.getText('UTF-8') : "mtime ${new File(denovo.genomeqc_samples).lastModified()}".toString()
            }
            def gq_key = gq_inputs == null ? 'none' :
                "${params.genomeqc_label}@${java.security.MessageDigest.getInstance('SHA-256').digest(gq_inputs.getBytes('UTF-8')).encodeHex().toString().take(16)}".toString()
            // cohort_qc: the version of the cohort pass's per-child QC, so that new columns or
            // rules regather tables built before them (v3: NOT_PARENT children out of the reference)
            def cohort_settings = settings + [cohort: params.cohort_name.toString(), sampleqc_flags: qc_key,
                                              genomeqc_samples: gq_key, cohort_qc: 'v3']
            denovo.cohort_snapshot = InputsSnapshot.render(cohort_settings, cohort_rows)
            def cohort_prefix = "${params.data}/cohorts/${params.cohort_name}/denovo/${params.cohort_name}.${label}"
            // The dnm table's Parquet copy too: tables gathered before the copies were written get one
            def cohort_exist = ['dnm', 'qc'].every { kind -> new File("${cohort_prefix}.${kind}.tsv").length() > 0 } &&
                new File("${cohort_prefix}.dnm.parquet").exists()
            def cohort_same = InputsSnapshot.matches("${cohort_prefix}.inputs.tsv", denovo.cohort_snapshot)
            denovo.cohort_edited = cohort_exist && new File("${cohort_prefix}.inputs.tsv").exists() && !cohort_same
            denovo.need_cohort = !cohort_exist || !cohort_same || denovo.need_family.size() > 0
        }
    }


    // The cohort frequency step (documentation/freq_step_plan.md): each sample's callable mask
    // from its gVCF, each family's share of its rare split, and the cohort's accumulators. A mask
    // is made when missing, older than its gVCF or its gVCF is called in this run. A family is
    // counted when its rare split exists or is made in this run; a member when it has a gVCF and
    // is not left out by freq_exclude (a sample, or every member of a family) or by the cohort's QC
    // tables on disk (CELL_LINE; POSSIBLE_CONTAMINATION high; of a DUPLICATE_OR_MZ or
    // MZ_TWIN_CANDIDATE pair, the ID that sorts last). Left out of the counts only: the member
    // stays in the cohort and in every other step. Ploidy on chrX
    // from the family's sample QC karyotype, else the pedigree sex. Founders: counted members
    // with no counted parent. Planned after the annotation and the QC steps.
    if ('freq' in RunContext.steps) {
        def fq = plan.freq
        def label = params.freq_label.toString()
        def mask_name = 'callable_gq20dp10'
        def calling = 'deepvariant_sample' in RunContext.steps
        individuals.each { barcode ->
            def smp_dir = Sharding.getSampleDir(params.data, barcode)
            def gvcf = new File("${smp_dir}/deepvariant/${barcode}.g.vcf.gz")
            def mask = new File("${smp_dir}/deepvariant/${barcode}.${mask_name}.bed.gz")
            if (calling && barcode in plan.deepvariant_sample.needed) {
                fq.mask_needed.add(barcode)
            } else if (gvcf.exists() && new File("${gvcf}.tbi").exists()) {
                if (mask.length() > 0 && new File("${mask}.tbi").exists() && mask.lastModified() >= gvcf.lastModified()) {
                    fq.mask_existing.add(barcode)
                } else {
                    fq.mask_needed.add(barcode)
                }
            } else {
                fq.no_gvcf.add(barcode)
            }
        }

        // Exclusions, from the cohort's QC tables on disk
        def cohort_qc = "${params.data}/cohorts/${params.cohort_name}/qc/${params.cohort_name}"
        def excluded = [:]
        // Strata labels (raw): the platform from the genome QC table, the ancestry region from
        // each family's ancestry table below
        def platforms = [:]
        def read_tsv = { String path -> readTsvRows(path) }
        if (params.genomeqc_label) {
            read_tsv.call("${cohort_qc}.${params.genomeqc_label}.samples.tsv").each { row ->
                if ((row.flags ?: '').split(',').contains('CELL_LINE')) excluded[row.sample] = 'cell_line'
                if (row.platform) platforms[row.sample] = row.platform
            }
        }
        if (params.sampleqc_label) {
            read_tsv.call("${cohort_qc}.${params.sampleqc_label}.flags.tsv").each { row ->
                if (row.flag == 'POSSIBLE_CONTAMINATION' && row.severity == 'high') {
                    excluded[row.sample_a] = excluded[row.sample_a] ?: 'contamination'
                } else if (row.flag in ['DUPLICATE_OR_MZ', 'MZ_TWIN_CANDIDATE'] && row.sample_b && row.sample_b != '.') {
                    def later = [row.sample_a, row.sample_b].max()
                    excluded[later] = excluded[later] ?: 'duplicate_or_mz'
                }
            }
        }
        fq.excluded = excluded
        // Left out by hand (freq_exclude): a sample, or every member of a family
        def manual_samples = [:]
        def manual_families = [:]
        if (params.freq_exclude) {
            freqReadExclude(params.freq_exclude.toString())[0].each { r ->
                if (r.sample) manual_samples[r.sample] = r.reason
                else manual_families[r.family] = r.reason
            }
        }
        def not_counted = []

        def rows_by_family = [:]
        InputsSnapshot.pedigreeRows(new File(RunContext.state.pedigree_file.toString()).readLines()).each { row ->
            rows_by_family.get(row[0], []) << row
        }
        def real = { barcode -> barcode && barcode != '0' && !DummyMember.isDummy(barcode) }
        def annotating = 'annotation' in RunContext.steps
        families.each { fid ->
            def fam_dir = Sharding.getFamilyDir(params.data, fid)
            def rare = new File("${fam_dir}/vcfs/${fid}.${SplitLabel.rare(params)}.vcf.gz")
            def rare_from_run = annotating && fid in plan.annotation.needed
            if (!rare_from_run && !(rare.exists() && new File("${rare}.tbi").exists())) {
                fq.no_rare.add(fid)
                return
            }
            def rows = rows_by_family[fid] ?: []
            // Ploidy on chrX from the family's sample QC karyotype, else the pedigree sex
            def karyotypes = [:]
            if (params.sampleqc_label) {
                read_tsv.call("${fam_dir}/qc/${fid}.${params.sampleqc_label}.samples.tsv").each { r -> karyotypes[r.sample] = r.karyotype }
            }
            def ploidy = { row ->
                def k = (karyotypes[row[1]] ?: '').toUpperCase()
                if (k ==~ /X+Y*|X0/) {
                    def nx = k == 'X0' ? 1 : k.count('X')
                    def ny = k.count('Y')
                    return [Math.min(nx, 2), Math.min(nx + ny, 2), "karyotype ${k}"]
                }
                if (row[4] == '1') return [1, 2, 'pedigree male']
                if (row[4] == '2') return [2, 2, 'pedigree female']
                return [0, 0, 'unknown sex']
            }
            def reason = { barcode ->
                if (!(barcode in fq.mask_needed || barcode in fq.mask_existing)) return 'no_gvcf'
                def manual = manual_samples[barcode] ?: manual_families[fid]
                if (manual) return "manual: ${manual}".toString()
                return excluded[barcode]
            }
            def regions = [:]
            if (params.ancestry_panel_name) {
                read_tsv.call("${fam_dir}/ancestry/${fid}.${params.ancestry_panel_name}.ancestry.tsv").each { r ->
                    if (r.IID && r.region) regions[r.IID] = r.region
                }
            }
            def counted_ids = rows.collect { row -> row[1] }.findAll { barcode -> real.call(barcode) && !reason.call(barcode) } as Set
            def counted = []
            def snapshot_rows = rows.findAll { row -> real.call(row[1]) }.collect { row ->
                def why = reason.call(row[1])
                def sex = ploidy.call(row)
                def px = sex[0]
                def ppar = sex[1]
                def source = sex[2]
                def founder = !(row[2] in counted_ids) && !(row[3] in counted_ids)
                def ancestry = (regions[row[1]] ?: '.').toString()
                def platform = (platforms[row[1]] ?: '.').toString()
                if (!why) counted << [sample: row[1], px: px, ppar: ppar, founder: founder, ancestry: ancestry, platform: platform]
                else not_counted << [fid.toString(), row[1].toString(), why.toString()]
                // The phenotype (row[5]) is left out: it does not change what is counted
                row.take(5) + [why ? 'no' : 'yes', why ?: '.', px.toString(), ppar.toString(), source, founder ? 'yes' : 'no',
                               ancestry, platform]
            }
            if (!counted) {
                fq.no_counted.add(fid)
                return
            }
            // format: freq_tables' share format; a share of another one is rebuilt
            def snapshot = InputsSnapshot.render([step: 'freq', label: label, family: fid.toString(), mask: mask_name,
                                                  rare: rare.name, format: '2'], snapshot_rows)
            fq.snapshots[fid] = snapshot
            fq.counted[fid] = counted
            fq.share_families.add(fid)
            counted.each { member -> fq.mask_families.get(member.sample, []) << fid }
            if (rare_from_run) fq.rare_from_run.add(fid)

            def prefix = "${fam_dir}/freq/${fid}.${label}"
            def share_tsv = new File("${prefix}.share.tsv")
            def counts_name = share_tsv.isFile() ? (share_tsv.readLines().find { line -> line.startsWith('#share\t') }?.split('\t')?.getAt(1)) : null
            def counts = counts_name ? new File("${fam_dir}/freq/${counts_name}") : null
            def share_exists = counts != null && counts.length() > 0
            def same_inputs = InputsSnapshot.matches("${prefix}.inputs.tsv", snapshot)
            def newer = share_exists && (rare.lastModified() > share_tsv.lastModified() ||
                counted.any { member -> new File("${Sharding.getSampleDir(params.data, member.sample)}/deepvariant/${member.sample}.${mask_name}.bed.gz").lastModified() > share_tsv.lastModified() })
            def remade = rare_from_run || newer || counted.any { member -> member.sample in fq.mask_needed }
            if (fid in held) {
                if (share_exists) {
                    fq.family_existing.add(fid)
                    fq.share_files[fid] = [share_tsv.path, counts.path]
                } else {
                    fq.share_families.remove(fid)
                }
                return
            }
            if (share_exists && same_inputs && !remade) {
                fq.family_existing.add(fid)
                fq.share_files[fid] = [share_tsv.path, counts.path]
            } else {
                fq.need_family.add(fid)
                if (share_exists && new File("${prefix}.inputs.tsv").exists() && !same_inputs) {
                    fq.edited.add(fid)
                }
            }
        }
        fq.manual = not_counted.findAll { r -> r[2].startsWith('manual: ') }
        // The policy the next version is built under: the rules in force and every member of a
        // family with a rare split that is not counted, with why
        def rules = []
        if (params.freq_exclude) {
            rules << ['manual', "freq_exclude ${params.freq_exclude} (sha256 ${freqSha256(new File(params.freq_exclude.toString()))})"]
        }
        if (params.genomeqc_label) rules << ['cell_line', "genome QC flag CELL_LINE (${params.genomeqc_label})"]
        if (params.sampleqc_label) {
            rules << ['contamination', "sample QC flag POSSIBLE_CONTAMINATION of severity high (${params.sampleqc_label})"]
            rules << ['duplicate_or_mz', "sample QC flag DUPLICATE_OR_MZ or MZ_TWIN_CANDIDATE: the sample ID that sorts last (${params.sampleqc_label})"]
        }
        rules << ['no_gvcf', 'no gVCF']
        fq.policy = (rules.collect { r -> "#rule\t${r[0]}\t${r[1]}" } + ['family\tsample\treason'] +
                     not_counted.sort().collect { r -> r.join('\t') }).join('\n') + '\n'

        // The current version: the one the `current` pointer names (written when a run ends,
        // after publishing), else the highest v<N> with a freq.json. A new version is numbered
        // after the highest directory, never written over one a killed run left
        def versions_dir = new File("${params.data}/cohorts/${params.cohort_name}/freq/${label}")
        def version_dirs = (versions_dir.listFiles() ?: []).findAll { f -> f.isDirectory() && f.name ==~ /v\d+/ }
            .collect { f -> f.name.substring(1) as int }
        def complete = version_dirs.findAll { n -> new File(versions_dir, "v${n}/freq.json").isFile() }.sort()
        def pointer = new File(versions_dir, 'current')
        def named = pointer.isFile() ? pointer.text.trim() : ''
        fq.current_version = (named ==~ /v\d+/ && ((named.substring(1) as int) in complete)) ? (named.substring(1) as int)
            : (complete ? complete.last() : null)
        fq.next_version = (version_dirs ? version_dirs.max() : 0) + 1
        def previous_manifest = [:]
        if (fq.current_version != null) {
            def current_dir = new File(versions_dir, "v${fq.current_version}")
            fq.previous = current_dir.path
            read_tsv.call(new File(current_dir, 'manifest.tsv').path).each { row ->
                def entry = previous_manifest.get(row.family, [share: row.share, sha256: row.share_sha256, samples: []])
                if (real.call(row.sample) && row.sample != '.') entry.samples << row.sample
            }
        }
        // Old shares and masks, for what the update subtracts
        previous_manifest.each { fid, entry ->
            def counts = new File("${Sharding.getFamilyDir(params.data, fid)}/freq/${entry.share}")
            if (counts.isFile()) fq.old_share_files.add(counts.path)
            entry.samples.each { barcode -> fq.cohort_masks.add(barcode) }
        }
        fq.share_families.each { fid ->
            if (fid in fq.need_family) {
                fq.counted[fid].each { member -> fq.cohort_masks.add(member.sample) }
            } else {
                // share.tsv's first line is the #share line; its table starts on the second
                new File(fq.share_files[fid][0]).readLines().drop(2).each { line ->
                    def sample = line.split('\t')[0]
                    if (sample) fq.cohort_masks.add(sample)
                }
            }
        }
        // Masks that are neither on disk nor made in this run cannot be staged
        fq.cohort_masks = (fq.cohort_masks.findAll { barcode ->
            barcode in fq.mask_needed || new File("${Sharding.getSampleDir(params.data, barcode)}/deepvariant/${barcode}.${mask_name}.bed.gz").isFile()
        }) as Set

        def same_set = (previous_manifest.keySet() as Set) == (fq.share_families as Set)
        def same_shares = fq.family_existing.every { fid ->
            def line = new File(fq.share_files[fid][0]).readLines().find { l -> l.startsWith('#share\t') }
            previous_manifest[fid]?.sha256 == line?.split('\t')?.getAt(2)
        }
        fq.need_cohort = fq.share_families.size() > 0 &&
            (fq.current_version == null || params.freq_rebuild || fq.need_family.size() > 0 || !same_set || !same_shares)

        // The cohort Wombat tables with the frequencies, one per Wombat config: remade when
        // missing, joined with another version than the current one, older than the cohort
        // table, joined by freq_tables wombat (its JSON has no keys_from_an: no AN on counted
        // variants without a site; pywombat's wombat freq fills it), or when the cohort table or
        // the accumulators are made in this run
        def merging = 'wombat_cohort' in RunContext.steps && plan.wombat_cohort.needed
        (params.wombat_config_list ?: []).each { config_file ->
            def config_name = config_file.replaceAll(/\.ya?ml$/, '')
            def base = "${params.cohort_name}.${SplitLabel.rare(params)}.${params.vep_config_name}.annotated.${config_name}.results"
            def table = new File("${params.data}/cohorts/${params.cohort_name}/wombat/${base}.tsv")
            def table_from_run = merging && plan.wombat_cohort.need_merges[config_name]
            if (!table_from_run && !table.isFile()) return
            if (!fq.need_cohort && fq.current_version == null) return
            def joined = new File(versions_dir, "wombat/${base}.${label}.tsv")
            def meta = new File(versions_dir, "wombat/${base}.${label}.json")
            def joined_meta = meta.isFile() ? new groovy.json.JsonSlurper().parse(meta) : null
            def stale = !joined.isFile() || joined_meta?.version != fq.current_version ||
                joined_meta?.keys_from_an == null ||
                (table.isFile() && table.lastModified() > joined.lastModified())
            if (table_from_run || fq.need_cohort || stale) {
                fq.wombat_needed.add(config_name)
                if (!table_from_run) fq.wombat_tables[config_name] = table.path
            } else {
                fq.wombat_existing.add(config_name)
            }
        }
    }

    return plan
}

def displayAnalysisSummary(analysis_plan, resolved_inputs = null, clean_report = null) {
    // Every CRAM-less individual, split the way an operator has to act on them: the ones with
    // a gVCF need nothing, and the rest are only fine if an input actually resolves for them
    def no_cram = analysis_plan.alignment.no_cram ?: []
    def no_cram_gvcf = (analysis_plan.alignment.no_cram_with_gvcf ?: []).size()
    def no_cram_blocked = resolved_inputs == null ? null : no_cram.count { barcode ->
        !(barcode in analysis_plan.alignment.no_cram_with_gvcf) &&
        !(resolved_inputs.by_barcode?.get(barcode)?.usable)
    }

    log.info """
    ========================================================================================
                                    ANALYSIS SUMMARY
    ========================================================================================
    ALIGNMENT: ${analysis_plan.alignment.existing.size()} individuals done, ${analysis_plan.alignment.needed.size()} to align, ${analysis_plan.alignment.need_bedgraph.size()} needing bedgraph only
    SAMPLES WITHOUT CRAM: ${no_cram.size()}${no_cram ? " (${no_cram_gvcf} with a gVCF so nothing needs one, ${no_cram_blocked == null ? 'inputs not scanned' : "${no_cram_blocked} with no usable input"})" : ''}
    == SNVs/INDELs Calling ==
    DEEPVARIANT_SAMPLE: ${analysis_plan.deepvariant_sample.existing.size()} individuals done and ${analysis_plan.deepvariant_sample.needed.size()} to do${ploidySummary(analysis_plan)}
    DEEPVARIANT_FAMILY: ${analysis_plan.deepvariant_family.existing.size()} families done and ${analysis_plan.deepvariant_family.needed.size()} to do
    ANNOTATION: ${analysis_plan.annotation.existing.size()} families done and ${analysis_plan.annotation.needed.size()} to do
    WOMBAT: ${analysis_plan.wombat.existing.size()} families done and ${analysis_plan.wombat.needed.size()} to do (${analysis_plan.wombat.edited.size()} for an edited pedigree or ACMG ruleset)
    WOMBAT_COHORT: ${'wombat_cohort' in RunContext.steps ? "cohort wombat merges due: ${analysis_plan.wombat_cohort.need_merges.count { _k, v -> v == true }}" : 'Skipped (step not requested)'}
    == Common Variants ==
    SNVS_COHORT: ${'snvs_cohort' in RunContext.steps ? "common variants cohort bcf merge: ${analysis_plan.snvs_cohort.need_bcf_merge ? 'Yes' : 'No'}" : 'Skipped (step not requested)'}
    == SVs Calling ==
    WISECONDORX PREDICT: ${'wisecondorx' in RunContext.steps ? "${analysis_plan.wisecondorx.existing.size()} individuals done and ${analysis_plan.wisecondorx.needed.size()} to do" : 'Skipped (step not requested)'}
    == Short Tandem Repeats ==
    EXPANSIONHUNTER: ${'expansionhunter' in RunContext.steps ? "${analysis_plan.expansionhunter.existing.size()} individuals done and ${analysis_plan.expansionhunter.needed.size()} to do (${analysis_plan.expansionhunter.no_cram.size()} with no CRAM), ${analysis_plan.expansionhunter.need_family.size()} families to merge, cohort merge: ${analysis_plan.expansionhunter.need_cohort_merge ? 'Yes' : 'No'}, ${analysis_plan.expansionhunter.need_reviewer.size()} individuals to draw with REViewer" : 'Skipped (step not requested)'}
    == Mobile Element Insertions ==
    MEI (MEGAnE): ${'mei' in RunContext.steps ? "${analysis_plan.mei.existing.size()} individuals done and ${analysis_plan.mei.needed.size()} to do (${analysis_plan.mei.no_cram.size()} with no CRAM, ${analysis_plan.mei.chimeric.size()} left out for a chimeric library), ${analysis_plan.mei.need_family.size()} families to joint-call (${analysis_plan.mei.edited.size()} with changed inputs), cohort scoring: ${analysis_plan.mei.need_cohort_merge ? 'Yes' : 'No'}" : 'Skipped (step not requested)'}
    == Coverage for CNV/SV ==
    CNV_COVERAGE: ${'cnv_coverage' in RunContext.steps ? "${analysis_plan.cnv_coverage.existing.size()} individuals done and ${analysis_plan.cnv_coverage.needed.size()} to do (${analysis_plan.cnv_coverage.no_cram.size()} with no CRAM), cohort fit: ${analysis_plan.cnv_coverage.need_fit ? (analysis_plan.cnv_coverage.fit_edited ? 'Yes (changed inputs)' : 'Yes') : (analysis_plan.cnv_coverage.fit_skip ? 'Skipped (panel of another tag)' : 'No')}${params.cnv_cov_correct == true ? ", corrected: ${analysis_plan.cnv_coverage.corrected_existing.size()} done and ${analysis_plan.cnv_coverage.need_correct.size()} to do (${analysis_plan.cnv_coverage.with_wave} with a coverage wave)" : ''}" : 'Skipped (step not requested)'}
    == SVengers ==
    SVENGERS: ${'svengers' in RunContext.steps ? "${analysis_plan.svengers.existing.size()} individuals called and ${analysis_plan.svengers.needed.size()} to do (${analysis_plan.svengers.no_cram.size()} with no CRAM, ${analysis_plan.svengers.no_vaf.size()} with no VAF track), depth tracks to make: ${analysis_plan.svengers.need_allmq.size()} every-MAPQ, ${analysis_plan.svengers.need_depth.size()} MAPQ 40, wave QC of calls made before: ${analysis_plan.svengers.need_wave.size()}" : 'Skipped (step not requested)'}
    CNV_PANEL: ${'cnv_panel' in RunContext.steps ? "v${params.cnv_panel_version}: ${analysis_plan.cnv_panel.existing ? 'done' : (analysis_plan.cnv_panel.needed ? 'to build' : 'nothing to build it from')}${params.cnv_cov_correct == true ? ", v${params.cnv_panel_version}c: ${analysis_plan.cnv_panel.corrected_existing ? 'done' : (analysis_plan.cnv_panel.corrected_needed ? 'to build' : 'nothing to build it from')}" : ''}" : 'Skipped (step not requested)'}
    == Sample QC ==
    SAMPLEQC: ${'sampleqc' in RunContext.steps ? "${analysis_plan.sampleqc.existing.size()} individuals extracted and ${analysis_plan.sampleqc.needed.size()} to do (${analysis_plan.sampleqc.no_cram.size()} with no CRAM), ${analysis_plan.sampleqc.need_family.size()} families to check (${analysis_plan.sampleqc.edited.size()} with changed inputs), cohort tables: ${analysis_plan.sampleqc.need_cohort ? 'Yes' : 'No'}" : 'Skipped (step not requested)'}
    GENOMEQC: ${'genomeqc' in RunContext.steps ? "${analysis_plan.genomeqc.existing.size()} individuals measured and ${analysis_plan.genomeqc.needed.size()} to do (${analysis_plan.genomeqc.no_cram.size()} with no CRAM), units of ${analysis_plan.genomeqc.units_needed.size()} to read, unmapped reads of ${analysis_plan.genomeqc.unmapped_needed.size()} to count, chimeric pairs of ${analysis_plan.genomeqc.chimeric_needed.size()} to read, ${analysis_plan.genomeqc.need_family.size()} families to profile (${analysis_plan.genomeqc.edited.size()} with changed inputs), cohort tables: ${analysis_plan.genomeqc.need_cohort ? 'Yes' : 'No'}" : 'Skipped (step not requested)'}
    MITO: ${'mito' in RunContext.steps ? "${analysis_plan.mito.existing.size()} individuals called and ${analysis_plan.mito.needed.size()} to do (${analysis_plan.mito.no_cram.size()} with no CRAM), ${analysis_plan.mito.need_family.size()} families to compare (${analysis_plan.mito.edited.size()} with changed inputs), cohort tables: ${analysis_plan.mito.need_cohort ? 'Yes' : 'No'}" : 'Skipped (step not requested)'}
    UPD: ${'upd' in RunContext.steps ? "${analysis_plan.upd.family_existing.size()} families done and ${analysis_plan.upd.need_family.size()} to do (${analysis_plan.upd.edited.size()} with changed inputs, ${analysis_plan.upd.roh_families.size()} with ROH tables for their members without a parent), cohort tables: ${analysis_plan.upd.need_cohort ? 'Yes' : 'No'}" : 'Skipped (step not requested)'}
    == De novo ==
    DENOVO: ${'denovo' in RunContext.steps ? "${analysis_plan.denovo.family_existing.size()} families done and ${analysis_plan.denovo.need_family.size()} to do (${analysis_plan.denovo.edited.size()} with changed inputs, ${analysis_plan.denovo.waiting.size()} waiting for their Wombat table), cohort tables: ${analysis_plan.denovo.need_cohort ? 'Yes' : 'No'}" : 'Skipped (step not requested)'}
    == Cohort frequencies ==
    FREQ: ${'freq' in RunContext.steps ? "${analysis_plan.freq.mask_existing.size()} masks done and ${analysis_plan.freq.mask_needed.size()} to make (${analysis_plan.freq.no_gvcf.size()} with no gVCF), ${analysis_plan.freq.family_existing.size()} family shares done and ${analysis_plan.freq.need_family.size()} to do (${analysis_plan.freq.edited.size()} with changed inputs, ${analysis_plan.freq.no_rare.size()} families with no rare split, ${analysis_plan.freq.excluded.size()} samples left out by QC), accumulators: ${analysis_plan.freq.need_cohort ? "v${analysis_plan.freq.next_version}${params.freq_rebuild ? ' from scratch' : ''}" : (analysis_plan.freq.current_version != null ? "v${analysis_plan.freq.current_version} current" : 'none')}, cohort Wombat tables with the frequencies: ${analysis_plan.freq.wombat_existing.size()} done and ${analysis_plan.freq.wombat_needed.size()} to do" : 'Skipped (step not requested)'}
    == Ancestry / PGS ==
    ANCESTRY: ${'ancestry' in RunContext.steps ? "${analysis_plan.ancestry.existing.size()} families done and ${analysis_plan.ancestry.needed.size()} to do (${analysis_plan.ancestry.need_extract.size()} samples needing panel extraction)" : 'Skipped (step not requested)'}
    ROH: ${'roh' in RunContext.steps ? "${analysis_plan.roh.existing.size()} families done and ${analysis_plan.roh.needed.size()} to do (${analysis_plan.roh.from_ancestry.size()} waiting on this run's ancestry, ${analysis_plan.roh.edited.size()} for an edited pedigree)" : 'Skipped (step not requested)'}
    == Other ==
    EXTRACTOR: ${analysis_plan.extractor.tsv_count > 0 ? "${analysis_plan.extractor.tsv_count} TSV files to process on ${analysis_plan.extractor.families.size()} families / ${analysis_plan.extractor.samples.size()} samples" : 'Skipped (no TSV files provided)'}
    ========================================================================================
    """
    
    if (analysis_plan.alignment.needed) {
        log.info "Individuals needing alignment: ${analysis_plan.alignment.needed.join(', ')}"
    }
    if (analysis_plan.alignment.need_bedgraph) {
        log.info "Individuals needing coverage bedgraph only: ${analysis_plan.alignment.need_bedgraph.join(', ')}"
    }
    if (analysis_plan.deepvariant_sample.needed) {
        log.info "Individuals needing variant calling: ${analysis_plan.deepvariant_sample.needed.join(', ')}"
    }
    if ('deepvariant_sample' in RunContext.steps) {
        // Why a sample to call stays diploid on chrX and chrY when it is not its karyotype's doing
        def kept_diploid = analysis_plan.deepvariant_sample.ploidy.decided
            .findAll { _barcode, decision -> !(decision.reason in ['karyotype', 'deepvariant_haploid is off']) }
        if (kept_diploid) {
            def shown = kept_diploid.take(50).collect { barcode, decision -> "${barcode} (${decision.reason})" }
            log.warn "${kept_diploid.size()} individuals are called diploid on chrX and chrY for want of a clear sex: ${shown.join(', ')}${kept_diploid.size() > 50 ? ' and others' : ''}"
        }
        def report = analysis_plan.deepvariant_sample.haploid_report
        if (report.upgradable) {
            log.info "Called individuals that are diploid on chrX and chrY where their coverage now says haploid: ${report.upgradable.take(50).join(', ')}${report.upgradable.size() > 50 ? ' and others' : ''}"
        }
        if (analysis_plan.deepvariant_sample.sex_recall) {
            log.info "Individuals whose chrX and chrY are called again: ${analysis_plan.deepvariant_sample.sex_recall.take(50).join(', ')}${analysis_plan.deepvariant_sample.sex_recall.size() > 50 ? ' and others' : ''}"
        }
        def refused = analysis_plan.deepvariant_sample.sex_recall_refused
        if (refused) {
            log.warn "${refused.size()} individuals are not called again on chrX and chrY: an earlier run refused them, the new call not being the old one made again " +
                "(a gVCF that was not called from the CRAM the sample has now). The reasons are in {barcode}.sexrecall.refused.json beside each gVCF; " +
                "remove that file to have one tried again. ${refused.keySet().take(50).join(', ')}${refused.size() > 50 ? ' and others' : ''}"
        }
        if (report.unreadable) {
            log.warn "${report.unreadable.size()} individuals have a ploidy record that cannot be read, and are left as they are: ${report.unreadable.take(50).join(', ')}${report.unreadable.size() > 50 ? ' and others' : ''}"
        }
    }
    if (analysis_plan.ploidy_stale) {
        def stale = analysis_plan.ploidy_stale
        def noun = stale.size() == 1 ? 'family has' : 'families have'
        log.warn """PLOIDY-STALE FAMILY OUTPUTS: ${stale.size()} ${noun} a joint call built before a member's chrX and chrY were called again.
    Their norm.bcf, annotation and Wombat tables still hold that member's old genotypes on chrX and chrY:
    heterozygous calls outside the PARs that the sample's own files no longer have. They are not
    rebuilt by themselves. To rebuild them, run with --clean_ploidy_stale_families and with
    deepvariant_family, annotation and wombat in steps (-preview first shows what would go).
      ${stale.take(50).collect { fid, entry -> "${fid}: ${entry.ploidy}" }.join('\n      ')}${stale.size() > 50 ? '\n      and others' : ''}"""
    }
    if (analysis_plan.deepvariant_family.needed) {
        log.info "Families needing family calling, normalization, and pedigree: ${analysis_plan.deepvariant_family.needed.join(', ')}"
    }
    if (analysis_plan.annotation.needed) {
        log.info "Families needing annotation (gnomAD annotation, filtering, and VEP): ${analysis_plan.annotation.needed.join(', ')}"
    }
    if (analysis_plan.snvs_cohort.need_bcf_merge && 'snvs_cohort' in RunContext.steps) {
        log.info "Cohort needing common variant merge: Yes"
    }
    def due_wombat_merges = analysis_plan.wombat_cohort.need_merges.findAll { _k, v -> v == true }.keySet()
    if (due_wombat_merges && 'wombat_cohort' in RunContext.steps) {
        log.info "Cohort wombat merges needed for: ${due_wombat_merges.join(', ')}"
    }
    if (analysis_plan.ancestry.needed) {
        log.info "Families needing ancestry/PGS: ${analysis_plan.ancestry.needed.join(', ')}"
    }
    if (analysis_plan.roh.needed) {
        log.info "Families needing ROH/inbreeding: ${analysis_plan.roh.needed.join(', ')}"
    }
    if (analysis_plan.roh.edited) {
        log.info "Families whose ROH tables are redone for an edited pedigree: ${analysis_plan.roh.edited.take(50).join(', ')}${analysis_plan.roh.edited.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.expansionhunter.needed) {
        log.info "Individuals needing ExpansionHunter: ${analysis_plan.expansionhunter.needed.join(', ')}"
    }
    if (analysis_plan.expansionhunter.reviewer_no_bam) {
        log.warn "${analysis_plan.expansionhunter.reviewer_no_bam.size()} individuals have an ExpansionHunter call but not its realigned reads, and get no REViewer pileups: ${analysis_plan.expansionhunter.reviewer_no_bam.take(50).join(', ')}${analysis_plan.expansionhunter.reviewer_no_bam.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.expansionhunter.no_cram) {
        // Not an error, as for wisecondorx: a gVCF-only sample has nothing to genotype repeats from
        log.warn "${analysis_plan.expansionhunter.no_cram.size()} individuals have no ${params.ref_name} CRAM and no ExpansionHunter call, and are left out of their families' ExpansionHunter files: ${analysis_plan.expansionhunter.no_cram.take(50).join(', ')}${analysis_plan.expansionhunter.no_cram.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.mei.needed) {
        log.info "Individuals needing MEI calls: ${analysis_plan.mei.needed.join(', ')}"
    }
    if (analysis_plan.mei.edited) {
        log.info "Families whose MEI joint call and transmission table are redone for an edited pedigree, or have no record of theirs: ${analysis_plan.mei.edited.take(50).join(', ')}${analysis_plan.mei.edited.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.mei.chimeric) {
        def shown = analysis_plan.mei.chimeric.sort { a, b -> b.value <=> a.value }.take(50)
            .collect { barcode, share -> "${barcode} (${String.format('%.3f', share)})" }
        log.warn "${analysis_plan.mei.chimeric.size()} individuals have a chimeric share above mei_max_diff_chrom_share ${params.mei_max_diff_chrom_share} and are left out of every MEI file, call or not: ${shown.join(', ')}${analysis_plan.mei.chimeric.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.mei.no_cram) {
        // Not an error, as for expansionhunter: a gVCF-only sample has nothing to call insertions from
        log.warn "${analysis_plan.mei.no_cram.size()} individuals have no ${params.ref_name} CRAM and no MEI call, and are left out of their families' and the cohort's MEI files: ${analysis_plan.mei.no_cram.take(50).join(', ')}${analysis_plan.mei.no_cram.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.cnv_coverage.needed) {
        log.info "Individuals needing CNV coverage: ${analysis_plan.cnv_coverage.needed.join(', ')}"
    }
    if (analysis_plan.cnv_coverage.no_cram) {
        // Not an error, as for mei: a gVCF-only sample has nothing to measure coverage from
        log.warn "${analysis_plan.cnv_coverage.no_cram.size()} individuals have no ${params.ref_name} CRAM and no CNV coverage, and are left out of the cohort's fit and panel: ${analysis_plan.cnv_coverage.no_cram.take(50).join(', ')}${analysis_plan.cnv_coverage.no_cram.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.freq.no_rare) {
        // Not an error: the accumulators hold the families with a rare split, and freq.json says how many
        log.warn "${analysis_plan.freq.no_rare.size()} families have no rare split (the annotation step makes it) and are left out of the cohort frequencies: ${analysis_plan.freq.no_rare.take(50).join(', ')}${analysis_plan.freq.no_rare.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.freq.manual) {
        def manual = analysis_plan.freq.manual
        log.info "Left out of the cohort frequencies by freq_exclude: ${manual.size()} samples of ${manual.collect { r -> r[0] }.unique().size()} families: ${manual.collect { r -> r[1] }.take(50).join(', ')}${manual.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.freq.excluded) {
        log.info "Samples left out of the cohort frequencies by the QC tables: ${analysis_plan.freq.excluded.collect { barcode, why -> "${barcode} (${why})" }.take(50).join(', ')}${analysis_plan.freq.excluded.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.svengers.needed) {
        log.info "Individuals needing SVengers: ${analysis_plan.svengers.needed.join(', ')}"
    }
    if (analysis_plan.svengers.no_cram) {
        // Not an error, as for mei: the store needs the CRAM's junction evidence
        log.warn "${analysis_plan.svengers.no_cram.size()} individuals have no ${params.ref_name} CRAM and no SVengers call: ${analysis_plan.svengers.no_cram.take(50).join(', ')}${analysis_plan.svengers.no_cram.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.svengers.no_vaf) {
        // Called without B-allele fraction, a store would have to be redone once the track exists
        log.warn "${analysis_plan.svengers.no_vaf.size()} individuals have no VAF bedgraph, and none is made in this run (deepvariant_sample makes it), so they get no SVengers call: ${analysis_plan.svengers.no_vaf.take(50).join(', ')}${analysis_plan.svengers.no_vaf.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.sampleqc.needed) {
        log.info "Individuals needing a somalier extract: ${analysis_plan.sampleqc.needed.join(', ')}"
    }
    if (analysis_plan.sampleqc.edited) {
        log.info "Families whose sample QC is redone for an edited pedigree, new evidence or new settings: ${analysis_plan.sampleqc.edited.take(50).join(', ')}${analysis_plan.sampleqc.edited.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.wombat.edited) {
        log.info "Families whose wombat tables are redone for an edited pedigree or another ACMG ruleset: ${analysis_plan.wombat.edited.take(50).join(', ')}${analysis_plan.wombat.edited.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.family_pedigree.outdated) {
        // The family's own pedigree file holds other rows than the cohort pedigree. Rewritten by
        // the deepvariant_family step; wombat no longer reads it, so its tables are right either way.
        def outdated = analysis_plan.family_pedigree.outdated
        def rewritten = 'deepvariant_family' in RunContext.steps
        def shown = outdated.take(50).collect { fid, changes -> "    ${fid}: ${changes.take(6).join('; ')}${changes.size() > 6 ? '; ...' : ''}" }
        def message = "${outdated.size()} ${outdated.size() == 1 ? 'family has a pedigree file' : 'families have a pedigree file'} ({FID}.pedigree.tsv) that ${outdated.size() == 1 ? 'does' : 'do'} not hold ${outdated.size() == 1 ? 'its' : 'their'} rows in ${params.cohort_name}'s pedigree (an edit since it was written, or another cohort listing the family with other rows)" +
            (rewritten ? ", and ${outdated.size() == 1 ? 'it is' : 'they are'} written again:" : ". The deepvariant_family step is not requested, so ${outdated.size() == 1 ? 'it is' : 'they are'} left as ${outdated.size() == 1 ? 'it is' : 'they are'}:") +
            "\n${shown.join('\n')}${outdated.size() > 50 ? '\n    and others' : ''}"
        if (rewritten) log.info message else log.warn message
    }
    def conflicts = RunContext.state.pedigree_conflicts ?: []
    if (conflicts) {
        // Families another cohort of the data directory lists with other rows (checkPedigreeConflicts)
        def n = conflicts.size()
        def lines = conflicts.collectMany { conflict -> FamilyPedigree.describeConflict(conflict) }
        def what = params.pedigree_conflicts.toString() == 'hold'
            ? "${n == 1 ? 'It is' : 'They are'} held: ${n == 1 ? 'its' : 'their'} {FID}.pedigree.tsv and family-level outputs are left as they are and none of ${n == 1 ? 'its' : 'their'} family-level steps is run; ${n == 1 ? 'its' : 'their'} samples' own steps are. Make the cohorts' pedigrees agree, or set pedigree_conflicts: overwrite to redo ${n == 1 ? 'it' : 'them'} from ${params.cohort_name}'s rows"
            : "pedigree_conflicts is overwrite, so ${n == 1 ? 'its' : 'their'} {FID}.pedigree.tsv and family-level outputs are redone from ${params.cohort_name}'s rows, for the other ${n == 1 ? 'cohort' : 'cohorts'} to redo again"
        log.warn "PEDIGREE CONFLICTS: ${n} ${n == 1 ? 'family' : 'families'} of ${params.cohort_name} another cohort of the data directory lists with other rows (each change reads ${params.cohort_name}'s value -> the other cohort's). ${what}:\n    ${lines.take(50).join('\n    ')}${lines.size() > 50 ? '\n    and others' : ''}"
    }
    def aliases = RunContext.state.pedigree_aliases ?: []
    if (aliases) {
        def lines = aliases.collect { alias -> "${alias.family} is ${alias.as} in ${alias.cohort} (${alias.samples.join(', ')})" }
        def n = (aliases.collect { alias -> alias.family } as Set).size()
        log.warn "${n} ${n == 1 ? 'family' : 'families'} of ${params.cohort_name} ${n == 1 ? 'shares' : 'share'} samples with a family another cohort lists under another family ID: the same people twice, so their family-level work is done twice:\n    ${lines.take(50).join('\n    ')}${lines.size() > 50 ? '\n    and others' : ''}"
    }
    if (analysis_plan.upd.edited) {
        log.info "Families whose UPD analysis is redone for an edited pedigree, new evidence or new settings: ${analysis_plan.upd.edited.take(50).join(', ')}${analysis_plan.upd.edited.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.denovo.edited) {
        log.info "Families whose de novo tables are redone for an edited pedigree, a new CRAM or bedgraph, or new settings: ${analysis_plan.denovo.edited.take(50).join(', ')}${analysis_plan.denovo.edited.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.denovo.waiting) {
        def waiting = analysis_plan.denovo.waiting
        log.warn "The de novo step waits for ${waiting.size()} ${waiting.size() == 1 ? 'family' : 'families'} whose ${params.denovo_wombat_config} Wombat table is due without the wombat step in this run: ${waiting.take(50).join(', ')}${waiting.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.upd.stale_skipped) {
        def skipped = analysis_plan.upd.stale_skipped
        log.warn "UPD leaves out ${skipped.size()} ${skipped.size() == 1 ? 'family whose joint call holds' : 'families whose joint calls hold'} samples the pedigree no longer puts in ${skipped.size() == 1 ? 'it' : 'them'}, until ${skipped.size() == 1 ? 'it is' : 'they are'} re-called - see STALE FAMILY OUTPUTS: ${skipped.take(50).join(', ')}${skipped.size() > 50 ? ' and others' : ''}"
    }
    if ('upd' in RunContext.steps && analysis_plan.upd.snapshots && !params.ancestry_panel_name) {
        // Not an error: trios and duos need no ROH, and solo members are reported as skipped
        log.warn "ancestry_panel_name is not set, so the UPD analysis reads no roh tables: members with no parent in their family's BCF get no isodisomy calls"
    }
    if ('upd' in RunContext.steps && analysis_plan.upd.snapshots && !analysis_plan.upd.mask) {
        log.warn "ancestry_reference has no roh/ tier, so the UPD analysis runs without the roh panel's mask: its centromeres, MHC and segmental duplications give false short UPDs"
    }
    if (analysis_plan.sampleqc.no_cram) {
        // Not an error, as for mei: a gVCF-only sample has nothing to extract from
        log.warn "${analysis_plan.sampleqc.no_cram.size()} individuals have no ${params.ref_name} CRAM and no somalier extract, and are left out of their families' and the cohort's sample QC: ${analysis_plan.sampleqc.no_cram.take(50).join(', ')}${analysis_plan.sampleqc.no_cram.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.mito.no_cram) {
        // Not an error, as for sampleqc: a gVCF-only sample has no reads to call chrM from
        log.warn "${analysis_plan.mito.no_cram.size()} individuals have no ${params.ref_name} CRAM and no mito tables, and are left out of their families' and the cohort's mito tables: ${analysis_plan.mito.no_cram.take(50).join(', ')}${analysis_plan.mito.no_cram.size() > 50 ? ' and others' : ''}"
    }
    if (analysis_plan.cnv_panel.stale_controls) {
        def stale = analysis_plan.cnv_panel.stale_controls
        log.warn "CNV panel v${params.cnv_panel_version} is complete and is not rebuilt, but ${stale.size()} samples with coverage are not among its controls: ${stale.take(50).join(', ')}${stale.size() > 50 ? ' and others' : ''}. Set a new cnv_panel_version to build a panel with them"
    }
    // A stub run's BCFs are empty files, so they never have a header to read
    if (analysis_plan.deepvariant_family.unreadable && !workflow.stubRun) {
        def unreadable = analysis_plan.deepvariant_family.unreadable
        log.warn "The norm.bcf of ${unreadable.size()} called ${unreadable.size() == 1 ? 'family has' : 'families have'} no readable BCF header, so which samples ${unreadable.size() == 1 ? 'its call holds was' : 'their calls hold was'} only inferred from the members' gVCFs: ${unreadable.take(50).join(', ')}${unreadable.size() > 50 ? ' and others' : ''}. Check them with bcftools query -l"
    }
    if (analysis_plan.pedigree_drift) {
        def n_drift = analysis_plan.pedigree_drift.size()
        def drift_noun = n_drift == 1 ? "FAMILY" : "FAMILIES"
        // After a real clean, every family still listed here is one the clean refused, so
        // say why rather than repeating advice the operator has already acted on. After a
        // rehearsal nothing was deleted, so the cleanable ones are still listed too and have
        // to be told apart from the refusals.
        def skip_reasons = [:]
        (clean_report?.families_skipped ?: []).each { entry -> skip_reasons[entry.family_id] = entry.reason }
        def would_clean = (clean_report?.rehearsal ? clean_report.families_cleaned : []).collect { it.family_id } as Set

        def drift_lines = analysis_plan.pedigree_drift.collect { fid, drift ->
            def line = "${fid}: ${StaleFamily.describe(drift)}"
            if (skip_reasons[fid]) return "${line}\n        not cleaned: ${skip_reasons[fid]}"
            if (fid in would_clean) return "${line}\n        would be cleaned by this flag"
            return line
        }

        def remedy = clean_report?.rehearsal
            ? """This was a rehearsal: nothing was deleted. The families marked above would be cleaned;
    run the same command without --dry-run to do it. The rest were refused for the reason
    given above them - supply the input data, index the CRAM, or add the missing step to
    steps: - or remove the members that have no data from the pedigree."""
            : clean_report != null
            ? """Each of these was left alone for the reason given above it. Fix that - supply the input
    data, index the CRAM, add the missing step to steps: - and run again with the same flag;
    or remove the members that have no data from the pedigree, if they were never sequenced."""
            : """Then either
      - run again with --clean-stale-families, which deletes each family's norm.bcf and the
        annotation and wombat outputs built from it so the family is re-called in full, from
        the members the pedigree lists now. It only touches families whose members can
        actually be called from data on disk and from the steps you asked for, and reports
        the rest. Add --dry-run first to see exactly what it would remove; or
      - remove the members that have no data from the pedigree, if they were never sequenced.

    Ancestry outputs need no action: they are built from each member's gVCF rather than from
    the joint call, and a member with no gVCF has its family's ancestry re-scheduled already."""

        log.warn "STALE FAMILY OUTPUTS: ${n_drift} ${drift_noun.toLowerCase()} whose joint call does not hold the members the pedigree lists - details below"
        log.info """
    ========================================================================================
                    STALE FAMILY OUTPUTS: ${n_drift} ${drift_noun}
    ========================================================================================
    These families have already been called, but their joint call does not hold the members
    the pedigree lists now: it lacks some, or holds samples the pedigree has since removed
    from the family or replaced. Every output built from it is stale. This does not
    self-heal: the presence of the family's norm.bcf is exactly what stops the family from
    being re-called, and its missing members from being scheduled for alignment or calling.

    ${drift_lines.join('\n    ')}

    Confirm which samples a family actually contains with:
      bcftools query -l <data>/families/{S1}/{S2}/<FID>/vcfs/<FID>.norm.bcf

    ${remedy}

    Set pedigree_strict: true to stop the run on this instead of warning.
    ========================================================================================
    """
    }
}

/*
========================================================================================
    STALE FAMILY CLEAN
========================================================================================
*/

// Delete one file, but only from inside the data tree.
//
// The containment check is not defensive programming for its own sake: every path handed here
// is built by string interpolation from params.data, and this is the only code in the pipeline
// that unlinks anything. A malformed data value must fail loudly rather than quietly become an
// unlink somewhere else on shared project storage.
//
// Records into `deleted` / `failed` rather than throwing, so one bad path cannot abandon a
// family half-cleaned.
def deleteWithinData(String path, String data_root, boolean rehearsal, List deleted, Map failed) {
    try {
        def target = new File(path)
        def canonical = target.canonicalPath
        if (canonical != data_root && !canonical.startsWith(data_root + File.separator)) {
            failed[path] = 'refusing to delete a path outside the data directory'
            return false
        }
        if (rehearsal) {
            if (target.exists()) {
                log.info "  would delete: ${path}"
                deleted.add(path)
            }
            return true
        }
        if (java.nio.file.Files.deleteIfExists(java.nio.file.Paths.get(path))) {
            log.info "  deleted: ${path}"
            deleted.add(path)
        }
        return true
    }
    catch (Exception e) {
        failed[path] = e.toString()
        return false
    }
}

// Delete the derived outputs of families whose pedigree has drifted, so the next plan
// re-schedules them. This is the only code in the pipeline that destroys data, so the whole
// function is built around one rule: never delete what this run cannot rebuild.
//
// A family that loses its norm.bcf and then cannot be re-called is strictly worse off than
// the warning this replaces - the call set is gone, nothing schedules the missing member, and
// the run aborts in validateStepsAvailability having already destroyed the evidence. So every
// family is gated on both halves of "can we rebuild it": the data on disk, and the steps this
// run was actually asked to perform. Families that fail are reported, with the reason, and
// left completely untouched.
//
// Returns a JSON-safe report for the run-state file. Never throws.
def cleanStaleFamilies(analysis_plan, resolved_inputs, family_members, stale_families = null) {
    // The families to clean: those whose joint call no longer matches the pedigree, or the
    // ones given - those built before a member's chrX and chrY were called again
    // (clean_ploidy_stale_families), entries of the same shape with what changed in `ploidy`
    def to_clean = stale_families != null ? stale_families : analysis_plan.pedigree_drift
    def rehearsal = isRehearsalRun()
    def report = [
        // On a rehearsal these say what *would* happen. The flag is what stops the caller
        // re-planning as though the files were gone, and what lets the summary say so.
        rehearsal             : rehearsal,
        families_cleaned      : [],
        families_skipped      : [],
        cohort_outputs_deleted: [],
        cohort_outputs_stale  : [],
        errors                : []
    ]

    def verb = rehearsal ? 'would delete' : 'deleted'

    def wombat_configs = (params.wombat_config_list ?: []) as List
    def with_wisecondorx = 'wisecondorx' in RunContext.steps

    if (!wombat_configs) {
        log.info "No wombat_config_list is set, so no wombat result TSVs will be removed"
    }
    if (!with_wisecondorx) {
        log.info "The wisecondorx step was not requested, so its family aberration BEDs are left in place"
    }

    // Every path below is built by interpolation from params.data, which is user-supplied
    def data_root = new File(params.data as String).canonicalPath

    to_clean.each { fid, drift ->
        def verdict = StaleFamily.recovery(drift.without_gvcf,
                                           analysis_plan.alignment.existing as Set,
                                           resolved_inputs.resolvable as Set,
                                           resolved_inputs.index_missing ?: [:],
                                           RunContext.steps)
        if (!verdict.recoverable) {
            report.families_skipped.add([family_id: fid, members: drift.members,
                                         missing: drift.missing, extra: drift.extra,
                                         reason: verdict.reasons.join('; ')])
            return
        }

        def paths = StaleFamily.familyOutputs(params.data as String, fid,
                                              params.vep_config_name as String,
                                              wombat_configs, with_wisecondorx,
                                              (params.gnomad_split_label ?: '') as String)
        def deleted = []
        def failed = [:]
        log.info(drift.ploidy ?
            "Family ${fid}: ${verb} the outputs of a joint call made before chrX and chrY were called again: ${drift.ploidy}" :
            "Family ${fid}: ${verb} the outputs of a joint call that no longer matches the pedigree: ${StaleFamily.describe(drift)}")
        paths.each { path -> deleteWithinData(path, data_root, rehearsal, deleted, failed) }

        // The norm.bcf is what makes the family look done. If it survived, the family was not
        // cleaned however many other files went, and calling it a success would be a lie the
        // next run pays for - it would find the family "existing" with half its outputs gone.
        def norm_bcf = "${Sharding.getFamilyDir(params.data as String, fid)}/vcfs/${fid}.norm.bcf".toString()
        if (failed[norm_bcf] || (!rehearsal && new File(norm_bcf).exists())) {
            def why = failed[norm_bcf] ?: 'it is still present after the delete'
            log.warn "Family ${fid} was NOT cleaned: its norm.bcf could not be removed (${why}) - the family still looks complete and the other files removed from it are now missing"
            report.errors.add("${fid}: norm.bcf could not be removed (${why})".toString())
            report.families_skipped.add([family_id: fid, members: drift.members,
                                         missing: drift.missing, extra: drift.extra,
                                         reason: "norm.bcf could not be removed: ${why}".toString()])
            return
        }

        failed.each { path, why ->
            log.warn "Could not delete ${path}: ${why}"
            report.errors.add("${fid}: ${path}: ${why}".toString())
        }
        report.families_cleaned.add([family_id: fid, members: drift.members,
                                     missing: drift.missing, extra: drift.extra,
                                     files_deleted: deleted.size()])
    }

    // The cohort merges keep data from call sets that no longer exist. The plan merges them
    // again in the run that rebuilds these families, but only that run: one that stops before
    // the merge, or rebuilds a family without the merge's step, leaves the old merge looking
    // current to every later run. So they are deleted, which always gets them redone. But
    // deleting one when this run cannot re-merge it is worse than leaving it: the merge would
    // rebuild from whatever families happen to be done right now and write a *new* wrong file
    // with a fresh timestamp, which looks current and is not. Each merge is rebuilt by its own
    // steps.
    if (report.families_cleaned) {
        def deleted = []
        def stale = []
        StaleFamily.cohortOutputs(params.data as String, params.cohort_name as String,
                                  params.vep_config_name as String,
                                  wombat_configs, with_wisecondorx,
                                  (params.gnomad_split_label ?: '') as String).each { group ->
            if (group.steps.every { step -> step in RunContext.steps }) {
                def failed = [:]
                log.info "Cohort ${params.cohort_name}: ${verb} the cohort merges rebuilt by ${group.steps.join(', ')}, which contain data from the call sets just removed"
                group.paths.each { path -> deleteWithinData(path, data_root, rehearsal, deleted, failed) }
                failed.each { path, why ->
                    log.warn "Could not delete ${path}: ${why}"
                    report.errors.add("cohort: ${path}: ${why}".toString())
                }
            } else {
                def present = group.paths.findAll { new File(it).exists() }
                stale.addAll(present)
                if (present) {
                    log.warn """The cohort merges below still contain data from the call sets just removed, and were
    left in place because this run cannot rebuild them - ${group.steps.collect { "'${it}'" }.join(', ')} must
    all be in steps. Add them and run again, or delete these by hand once the families are
    re-annotated:
      ${present.join('\n      ')}"""
                }
            }
        }
        report.cohort_outputs_deleted = deleted.collect { new File(it).name }
        report.cohort_outputs_stale = stale.collect { new File(it).name }
    }

    def n_clean = report.families_cleaned.size()
    def n_skip = report.families_skipped.size()
    def n_files = report.families_cleaned.sum { it.files_deleted } ?: 0
    def to_align = report.families_cleaned.collectMany { entry ->
        entry.missing.findAll { barcode -> !(barcode in analysis_plan.alignment.existing) }
    }.unique()

    log.info """
    ========================================================================================
                    ${rehearsal ? 'STALE FAMILY CLEAN (rehearsal - nothing was deleted)' : 'CLEANED STALE FAMILY OUTPUTS'}
    ========================================================================================
    ${n_clean} ${n_clean == 1 ? 'family' : 'families'} ${rehearsal ? 'would be cleaned' : 'cleaned'} (${n_files} ${rehearsal ? 'files would be removed' : 'files removed'}), ${n_skip} left alone.
    ${report.cohort_outputs_deleted ? "Cohort merges ${rehearsal ? 'that would be removed' : 'removed'}: ${report.cohort_outputs_deleted.join(', ')}" : "No cohort merges ${rehearsal ? 'would be removed' : 'removed'}."}
    ${!n_clean ? 'Nothing was cleaned, so nothing new needs aligning.' : to_align ? "${to_align.size()} sample(s) must be aligned from scratch before their families can be re-called: ${to_align.join(', ')}" : 'Every missing member already has a CRAM; only variant calling is needed.'}
    ${report.families_skipped ? "\n    Left alone:\n      " + report.families_skipped.collect { "${it.family_id}: ${it.reason}" }.join('\n      ') : ''}
    ${rehearsal ? '\n    This was a rehearsal run (-preview or -stub-run). Nothing on disk was changed.' : ''}
    ========================================================================================
    """

    return report
}

def validateStepsAvailability(analysis_plan, resolved_inputs, family_members) {
    def errors = []
    
    // Check if alignment is needed but not available
    if (analysis_plan.alignment.needed.size() > 0 && !('alignment' in RunContext.steps)) {
        errors.add("Alignment step is required for ${analysis_plan.alignment.needed.size()} individuals but not included in steps parameter")
    }

    // Check that individuals needing alignment actually have an input to align from, otherwise the
    // ALIGNMENT workflow receives empty channels and the run silently does nothing
    if (analysis_plan.alignment.needed.size() > 0 && !params.fastq_pattern && !params.old_cram_37 && !params.old_cram_38) {
        errors.add("Alignment is required for ${analysis_plan.alignment.needed.size()} individuals (${analysis_plan.alignment.needed.join(', ')}) but no input source is configured - set one of fastq_pattern, old_cram_37 or old_cram_38")
    } else {
        // Configured is not the same as present: check that each individual resolves to a file
        errors.addAll(reconcilePlanWithInputs(analysis_plan, resolved_inputs, family_members))
    }

    // minibwa reads its own index, which nothing else needs: without it every alignment task fails
    if (analysis_plan.alignment.needed.size() > 0 && params.aligner == 'minibwa') {
        def missing_index = Aligner.missingMinibwaIndex(Aligner.minibwaIndex(params.minibwa_index, params.ref))
        if (missing_index) {
            errors.add("aligner is minibwa but its index is missing (${missing_index.join(', ')}): build it with `minibwa index ${params.ref}`, or point minibwa_index at its prefix")
        }
    }

    // Check if deepvariant_sample is needed but not available  
    if (analysis_plan.deepvariant_sample.needed.size() > 0 && !('deepvariant_sample' in RunContext.steps)) {
        errors.add("DeepVariant sample step is required for ${analysis_plan.deepvariant_sample.needed.size()} individuals but not included in steps parameter")
    }
    
    // A missing prerequisite is only an error when something in this run would
    // consume it. The ancestry step reads gVCFs straight from deepvariant_sample and
    // never touches the normalized or annotated call sets, so `steps: ["ancestry"]`
    // must not be blocked by families that have no norm.bcf yet. Every steps list
    // that includes one of the consumers below behaves exactly as before.
    def family_consumers = ['deepvariant_family', 'annotation', 'wombat', 'wombat_cohort', 'snvs_cohort', 'extractor', 'upd', 'denovo']
    def annotation_consumers = ['annotation', 'wombat', 'wombat_cohort', 'snvs_cohort']

    // Check if deepvariant_family is needed but not available
    if (analysis_plan.deepvariant_family.needed.size() > 0 && !('deepvariant_family' in RunContext.steps) &&
        family_consumers.any { step -> step in RunContext.steps }) {
        errors.add("DeepVariant family step is required for ${analysis_plan.deepvariant_family.needed.size()} families but not included in steps parameter")
    }
    
    // Check if annotation is needed but not available
    if (analysis_plan.annotation.needed.size() > 0 && !('annotation' in RunContext.steps) &&
        annotation_consumers.any { step -> step in RunContext.steps }) {
        errors.add("Annotation step is required for ${analysis_plan.annotation.needed.size()} families but not included in steps parameter")
    }

    // roh reads the ancestry step's outputs and nothing else, so it is blocked exactly when they
    // are absent and this run will not make them
    if (analysis_plan.roh.blocked.size() > 0 && 'roh' in RunContext.steps) {
        errors.add("Ancestry step is required for ${analysis_plan.roh.blocked.size()} families before ROH can be called (no family panel or ancestry table under the label ${params.ancestry_panel_name}) but not included in steps parameter")
    }

    // A cohort wombat table is only merged from every family's table, so without the wombat
    // step a family that has none would only make the merge skip itself with a warning
    if (analysis_plan.wombat.needed.size() > 0 && !('wombat' in RunContext.steps) && 'wombat_cohort' in RunContext.steps &&
        analysis_plan.wombat_cohort.needed) {
        errors.add("Wombat step is required for ${analysis_plan.wombat.needed.size()} families but not included in steps parameter")
    }
    
    // The panel is built from every sample's coverage, so without the cnv_coverage step a sample
    // that has none would only make the build skip itself with a warning
    if ('cnv_panel' in RunContext.steps && analysis_plan.cnv_panel.needed && analysis_plan.cnv_coverage.needed.size() > 0 &&
        !('cnv_coverage' in RunContext.steps)) {
        errors.add("CNV coverage step is required for ${analysis_plan.cnv_coverage.needed.size()} individuals before the CNV panel can be built but not included in steps parameter")
    }

    if (errors) {
        log.error """
        ========================================================================================
                                        ERRORS DETECTED
        ========================================================================================
        ${errors.join('\n        ')}
        
        Please add the required steps to your parameters or ensure all required files exist.
        Available steps: alignment, deepvariant_sample, deepvariant_family, annotation, wombat, wombat_cohort, snvs_cohort, wisecondorx, extractor, ancestry, roh, expansionhunter, mei, cnv_coverage, cnv_panel, svengers, sampleqc, genomeqc, mito, upd, denovo, freq
        ========================================================================================
        """
        recordFailedRun("${errors.size()} unmet step requirement${errors.size() == 1 ? '' : 's'}")
        exit 1, "Pipeline stopped due to missing required steps"
    }
}

// Barcode derivation lives in one place so the input scan and the channels can never
// disagree about which file belongs to which individual. That drift is the whole bug:
// createAnalysisPlan asks whether an OUTPUT cram is absent, the channels glob INPUT
// directories, and nothing used to compare the two.
def barcodeFromCramName(cram_name) {
    return cram_name.tokenize('.')[0]
}

def barcodeFromFastqName(fastq_name) {
    return fastq_name.tokenize('_')[4]
}

def unitFromFastqName(fastq_name) {
    def parts = fastq_name.tokenize('_')
    def flowcell = fastq_name.tokenize('.')[0].tokenize('_')[-1]
    return "${parts[4]}_${flowcell}_${parts[5]}"
}

// Record which source a barcode's alignment input came from, for the run-state report.
//
// A barcode can sit in more than one source, and the sources are scanned in a fixed order
// that has nothing to do with which one is usable. An unindexed CRAM found first must not be
// the answer for a barcode that also has a good FASTQ pair, or the report would call a
// perfectly alignable sample blocked - so a usable source always wins, whenever it turns up.
def noteAlignmentSource(resolved, String barcode, String source, String path, boolean usable) {
    def existing = resolved.by_barcode[barcode]
    if (existing && (existing.usable || !usable)) return
    resolved.by_barcode[barcode] = [source: source, path: path, usable: usable]
}

// Resolve the actual input files behind every individual that has no CRAM.
//
// alignment.needed means "the output CRAM is missing and something downstream wants it" -
// it says nothing about an input existing. Resolving inputs here, eagerly and once, gives
// validateStepsAvailability something real to check and gives createChannels its rows, so
// the plan and the channels describe the same set of work.
//
// The probe set is deliberately wider than alignment.needed: it is every CRAM-less individual.
// Two things need that. The run-state report answers "can this sample be aligned?" for samples
// nothing is scheduled for, and --clean_stale_families cannot decide whether a drifted family
// is recoverable without it - the missing member of an already-called family is precisely the
// case that never reaches alignment.needed, which is usually empty exactly when it matters.
// The globs are whole-directory scans either way, so the wider set costs only in-memory work.
//
// Rows in cram_37/cram_38 therefore cover barcodes that must NOT be realigned; createChannels
// filters them down to alignment.needed.
def resolveAlignmentInputs(analysis_plan) {
    def resolved = [
        cram_37       : [],
        cram_38       : [],
        resolvable    : [] as Set,
        fastq_barcodes: [] as Set,
        index_missing : [:],
        unpaired_fastq: [:],
        searched      : [],
        // barcode -> [source: String, path: String|null, usable: boolean], the JSON-safe
        // verdict the state file records. One answer per barcode, even when several sources
        // hold it.
        by_barcode    : [:]
    ]

    if (analysis_plan.alignment.no_cram.size() == 0) {
        return resolved
    }

    def needed = analysis_plan.alignment.no_cram as Set

    // Old CRAMs: flat directories, one file per individual
    [['cram_37', params.old_cram_37], ['cram_38', params.old_cram_38]].each { key, dir ->
        if (!dir) {
            return
        }
        def pattern = "${dir}/*.cram"
        resolved.searched.add(pattern)
        def matches = file(pattern)
        if (!(matches instanceof List)) {
            matches = matches ? [matches] : []
        }
        matches.each { cram ->
            def barcode = barcodeFromCramName(cram.name)
            if (!(barcode in needed)) {
                return
            }
            def crai_path = "${cram}.crai"
            def source = key == 'cram_37' ? 'old_cram_37' : 'old_cram_38'
            if (new File(crai_path).exists()) {
                resolved[key].add([barcode, cram, file(crai_path)])
                resolved.resolvable.add(barcode)
                noteAlignmentSource(resolved, barcode, source, cram.toString(), true)
            } else {
                // Recorded rather than dropped: the data is there, only the index is not,
                // and that needs a different fix than missing input
                resolved.index_missing[barcode] = [source: source, path: cram.toString()]
                noteAlignmentSource(resolved, barcode, "${source}_unindexed".toString(), cram.toString(), false)
            }
        }
    }

    // FASTQ: the channel still uses fromFilePairs for the pairing itself, so this scan
    // mirrors it - a barcode is resolvable once some unit of it has both mates on disk,
    // which is the condition for fromFilePairs(size: 2) to emit that unit. createChannels
    // re-checks what was actually emitted, so an approximation here cannot go unnoticed.
    if (params.fastq_pattern) {
        def pattern = "${params.data}/fastq/${params.fastq_pattern}"
        resolved.searched.add(pattern)
        def matches = file(pattern)
        if (!(matches instanceof List)) {
            matches = matches ? [matches] : []
        }
        def unit_count = [:]
        def unit_barcode = [:]
        matches.each { fq ->
            def barcode
            def unit
            try {
                barcode = barcodeFromFastqName(fq.name)
                unit = unitFromFastqName(fq.name)
            } catch (Exception _e) {
                log.warn "Ignoring FASTQ ${fq.name}: its name does not follow the expected underscore-separated layout, so no barcode could be read from it"
                return
            }
            if (!(barcode in needed)) {
                return
            }
            unit_count[unit] = (unit_count[unit] ?: 0) + 1
            unit_barcode[unit] = barcode
        }
        unit_count.each { unit, n ->
            def barcode = unit_barcode[unit]
            if (n == 2) {
                resolved.resolvable.add(barcode)
                resolved.fastq_barcodes.add(barcode)
                noteAlignmentSource(resolved, barcode, 'fastq', null, true)
            } else {
                resolved.unpaired_fastq[unit] = n
                noteAlignmentSource(resolved, barcode, 'fastq_unpaired', null, false)
            }
        }
        // Recorded for every probed barcode above, but only worth saying out loud for the ones
        // this run would actually align - a migrated cohort would otherwise bury the log
        resolved.unpaired_fastq.each { unit, n ->
            if (unit_barcode[unit] in analysis_plan.alignment.needed) {
                log.warn "FASTQ unit ${unit} has ${n} read file(s) instead of 2 and will be ignored by fromFilePairs"
            }
        }
    }

    return resolved
}

// Walk the plan the way the channels will, so an individual with no usable input is named
// instead of vanishing. Nothing downstream can rescue it: an individual that needs
// alignment is by construction absent from alignment.existing, so it never enters
// all_available_crams and every later stage collapses with it, silently and with exit 0.
def reconcilePlanWithInputs(analysis_plan, resolved_inputs, family_members) {
    def errors = []

    if (analysis_plan.alignment.needed.size() == 0) {
        return errors
    }

    def unresolved = analysis_plan.alignment.needed.findAll { barcode -> !(barcode in resolved_inputs.resolvable) }
    if (!unresolved) {
        return errors
    }

    def searched = resolved_inputs.searched ?: ['nothing - no input source is configured']
    // Only hint at the naming rule of the sources actually searched
    def hints = []
    if (params.old_cram_37 || params.old_cram_38) {
        hints.add("A CRAM is matched to an individual by the part of its name before the first '.', so C0XYVSO.cram matches but C0XYVSO_hs38DH.cram does not, and its index must be <file>.cram.crai.")
    }
    if (params.fastq_pattern) {
        hints.add("A FASTQ is matched to an individual by the 5th underscore-separated field of its name, and both mates of a unit must be present.")
    }
    errors.add("No input data found for ${unresolved.size()} of the ${analysis_plan.alignment.needed.size()} individuals that need alignment: ${unresolved.join(', ')}\n" +
               "        Searched: ${searched.join(', ')}" +
               (hints ? "\n        " + hints.join("\n        ") : ""))

    // A CRAM that is present but unindexed is a different problem with a different fix
    def index_missing = resolved_inputs.index_missing.findAll { barcode, _cram -> barcode in unresolved }
    if (index_missing) {
        errors.add("Input CRAM found but unusable for ${index_missing.size()} individual(s) - the index must exist and be named <file>.cram.crai, run 'samtools index' on each:\n        " +
                   index_missing.collect { barcode, info -> "${barcode}: ${info.path}" }.join("\n        "))
    }

    // Name the downstream work that cannot happen either, so this report covers everything
    // the ANALYSIS SUMMARY above promised
    def blocked = unresolved as Set

    def blocked_samples = analysis_plan.deepvariant_sample.needed.findAll { barcode -> barcode in blocked }
    if (blocked_samples) {
        errors.add("Blocked by the above - variant calling for ${blocked_samples.size()} individual(s): ${blocked_samples.join(', ')}")
    }

    def members_by_family = membersByFamily(family_members)

    def fully_blocked = []
    def partly_blocked = []
    analysis_plan.deepvariant_family.needed.each { fid ->
        def members = members_by_family[fid] ?: []
        def blocked_members = members.findAll { barcode -> barcode in blocked }
        if (!blocked_members) {
            return
        }
        if (blocked_members.size() == members.size()) {
            fully_blocked.add(fid)
        } else {
            partly_blocked.add("${fid} (no data for ${blocked_members.join(', ')} of ${members.size()} members)")
        }
    }
    if (fully_blocked) {
        errors.add("Blocked by the above - family calling, annotation and wombat for ${fully_blocked.size()} family/families with no usable member: ${fully_blocked.join(', ')}")
    }
    if (partly_blocked) {
        // Worth its own line: this is the set that would otherwise be joint-called from an
        // incomplete pedigree rather than not called at all
        errors.add("Blocked by the above - ${partly_blocked.size()} family/families would be joint-called from an incomplete set of members: ${partly_blocked.join('; ')}")
    }

    return errors
}

// A file under a sample's or a family's sharded directory, for createChannels
def sampleFile(String barcode, String rel) {
    return file("${Sharding.getSampleDir(params.data, barcode)}/${rel}")
}

def familyFile(String fid, String rel) {
    return file("${Sharding.getFamilyDir(params.data, fid)}/${rel}")
}

// A sample's [barcode, CRAM, index] row
def cramRow(String barcode) {
    def cram = sampleFile(barcode, "sequences/${barcode}.${params.ref_name}.cram")
    return [barcode, cram, file("${cram}.crai")]
}

def createChannels(analysis_plan, resolved_inputs) {
    def channels = [:]
    
    // Create FASTQ channel for alignment
    //
    // fromFilePairs owns the pairing, so this cannot be built from the eager scan the way
    // the CRAM channels are. Instead the scan's verdict is re-checked against what the
    // channel actually emitted: toList/flatMap keeps that to a single consumption and
    // still aborts before any alignment task is submitted.
    if (params.fastq_pattern && analysis_plan.alignment.needed.size() > 0) {
        // Narrowed to what this run will align: the scan probes every CRAM-less individual,
        // and the channel below filters to alignment.needed, so comparing against the raw
        // scan would report every unscheduled sample that happens to have FASTQ as "dropped"
        def fastq_expected = resolved_inputs.fastq_barcodes.findAll { barcode ->
            barcode in analysis_plan.alignment.needed
        }
        channels.fastq_files = Channel
            .fromFilePairs("${params.data}/fastq/${params.fastq_pattern}", size: 2)
            .map { sample_id, reads ->
                def parts = reads[0].name.tokenize('_')
                def barcode = barcodeFromFastqName(reads[0].name)
                def project = parts[2][-3..-1]
                def flowcell = reads[0].name.tokenize('.')[0].tokenize('_')[-1]
                def dual = reads[0].name.tokenize('.')[1]
                def lane = parts[5]
                def unit = unitFromFastqName(reads[0].name)
                
                [barcode, unit, reads[0], reads[1], project, flowcell, dual, lane]
            }
            .filter { barcode, unit, r1, r2, project, flowcell, dual, lane -> 
                barcode in analysis_plan.alignment.needed 
            }
            .toList()
            .flatMap { rows ->
                def emitted = rows.collect { row -> row[0] } as Set
                def dropped = fastq_expected.findAll { barcode -> !(barcode in emitted) }
                if (dropped) {
                    error "FASTQ pairing dropped ${dropped.size()} individual(s) that the input scan found data for: ${dropped.join(', ')} - check that every read file has its mate and that '${params.fastq_pattern}' pairs them"
                }
                rows
            }
    } else {
        channels.fastq_files = Channel.empty()
    }
    
    // Create CRAM channels for realignment, from the single resolution pass rather than a
    // second glob - re-globbing here is what let the channels and the plan drift apart.
    //
    // The scan resolves inputs for every CRAM-less individual, not just the ones being
    // aligned, so that the run can report on samples nothing is scheduled for. Those extra
    // rows must not reach ALIGNMENT: realigning a sample that already has what it needs is
    // days of compute for no change.
    channels.cram_37_files = Channel.fromList(resolved_inputs.cram_37)
        .filter { barcode, _cram, _crai -> barcode in analysis_plan.alignment.needed }
    channels.cram_38_files = Channel.fromList(resolved_inputs.cram_38)
        .filter { barcode, _cram, _crai -> barcode in analysis_plan.alignment.needed }
    
    // Every "existing" channel below is built from the plan's own ID buckets and the sharded
    // path each ID implies, never by globbing samples/ or families/. The planner has already
    // proved each of these files exists - that is what put the ID in the bucket - so a glob
    // could only re-discover the same set the slow way: each one was a walk of the whole tree,
    // a dozen of them a run, over every cohort sharing the data directory, before the first
    // task could start. Built this way a path is also the one the planner checked, rather
    // than any file under any directory whose name happens to match. See sampleFile above.

    // CRAMs on disk, and the subset that only needs a coverage bedgraph (no realignment).
    // alignment.existing requires the .crai, and need_bedgraph is a subset of it.
    channels.existing_crams = Channel.fromList(analysis_plan.alignment.existing.collect { cramRow(it) })
    channels.bedgraph_only_crams = Channel.fromList(analysis_plan.alignment.need_bedgraph.collect { cramRow(it) })

    // gVCFs: deepvariant_sample.existing requires both the gVCF and its .tbi
    channels.existing_gvcfs = Channel.fromList(analysis_plan.deepvariant_sample.existing.collect { barcode ->
        def gvcf = sampleFile(barcode, "deepvariant/${barcode}.g.vcf.gz")
        [barcode, gvcf, file("${gvcf}.tbi")]
    })

    // Normalized BCFs and family pedigrees: deepvariant_family.existing requires the norm.bcf,
    // its .csi and a non-empty {FID}.pedigree.tsv
    channels.existing_normalized_bcfs = Channel.fromList(analysis_plan.deepvariant_family.existing.collect { fid ->
        def bcf = familyFile(fid, "vcfs/${fid}.norm.bcf")
        [fid, bcf, file("${bcf}.csi")]
    })
    channels.existing_family_pedigrees = Channel.fromList(analysis_plan.deepvariant_family.existing.collect { fid ->
        [fid, familyFile(fid, "${fid}.pedigree.tsv")]
    })

    // Common filtered BCFs (used by snvs_cohort) and annotated BCFs (used by wombat):
    // annotation.existing requires every annotation output and its index
    channels.existing_common_filtered_bcfs = Channel.fromList(analysis_plan.annotation.existing.collect { fid ->
        def bcf = familyFile(fid, "vcfs/${fid}.${SplitLabel.commonGt(params)}.bcf")
        [fid, bcf, file("${bcf}.csi")]
    })
    channels.existing_annotated_bcfs = Channel.fromList(analysis_plan.annotation.existing.collect { fid ->
        def bcf = familyFile(fid, "vcfs/${fid}.${SplitLabel.rare(params)}.${params.vep_config_name}.annotated.bcf")
        [fid, bcf, file("${bcf}.csi")]
    })

    // Create channel for existing Wombat files (output from wombat, used by wombat_cohort)
    if (params.wombat_config_list && !params.wombat_config_list.isEmpty()) {
        channels.existing_wombat_files = Channel.fromList(params.wombat_config_list)
            .map { config_file ->
                def config_name = config_file.replaceAll(/\.ya?ml$/, '')
                // For each config, create entries for each family that has it
                analysis_plan.wombat.existing.collect { fid ->
                    def wombat_file = file("${Sharding.getFamilyDir(params.data, fid)}/wombat/${fid}.${SplitLabel.rare(params)}.${params.vep_config_name}.annotated.${config_name}.tsv")
                    if (wombat_file.exists()) {
                        tuple(fid, config_name, wombat_file)
                    } else {
                        null
                    }
                }.findAll { it != null }
            }
            .flatMap()
    } else {
        channels.existing_wombat_files = Channel.empty()
    }
    
    // NPZ files that exist but still need predict: need_predict minus need_npz is exactly the
    // samples whose NPZ the planner found
    channels.existing_npz_files = Channel.fromList(analysis_plan.wisecondorx.need_predict
        .findAll { barcode -> !(barcode in analysis_plan.wisecondorx.need_npz) }
        .collect { barcode -> [barcode, sampleFile(barcode, "svs/wisecondorx/${barcode}.${params.wisecondorx_binsize}.npz")] })
    
    return channels
}

/*
========================================================================================
    COMPLETION HANDLER
========================================================================================
*/

// The cohort frequency versions, once a run has succeeded and its publishing has finished: the
// `current` pointer names the version this run made, else the one it named, else the highest
// complete one; every version but the current one and the highest complete one below it is
// deleted, and so is any incomplete one (a copy a killed run left). documentation/freq_step_plan.md
def freqSettleVersions() {
    if (!('freq' in RunContext.steps) || !params.freq_label) return
    def dir = new File("${params.data}/cohorts/${params.cohort_name}/freq/${params.freq_label}")
    if (!dir.isDirectory()) return
    def fq = RunContext.state.plan?.freq
    def version_dirs = (dir.listFiles() ?: []).findAll { f -> f.isDirectory() && f.name ==~ /v\d+/ }
    def complete = version_dirs.findAll { f -> new File(f, 'freq.json').isFile() }.collect { f -> f.name.substring(1) as int }.sort()
    if (!complete) return
    def pointer = new File(dir, 'current')
    def named = pointer.isFile() ? pointer.text.trim() : ''
    def current = null
    if (fq?.need_cohort && ((fq.next_version as int) in complete)) {
        current = fq.next_version as int
    } else if (named ==~ /v\d+/ && ((named.substring(1) as int) in complete)) {
        current = named.substring(1) as int
    } else if (fq?.current_version != null && ((fq.current_version as int) in complete)) {
        current = fq.current_version as int
    } else {
        current = complete.last()
    }
    def tmp = new File(dir, '.current.tmp')
    tmp.text = "v${current}\n"
    java.nio.file.Files.move(tmp.toPath(), pointer.toPath(), java.nio.file.StandardCopyOption.REPLACE_EXISTING,
                             java.nio.file.StandardCopyOption.ATOMIC_MOVE)
    // A snapshot: the current version under a name, with the cohort Wombat tables joined with it
    if (params.freq_snapshot) {
        freqWriteSnapshot(dir, params.freq_snapshot.toString(), current)
    }
    def below = complete.findAll { n -> n < current }
    def keep = [current] + (below ? [below.max()] : []) + freqSnapshotVersions(dir)
    def gone = version_dirs.findAll { f -> !((f.name.substring(1) as int) in keep) }
    gone.each { f -> f.deleteDir() }
    if (gone) log.info "Cohort frequencies: current v${current}; deleted ${gone.collect { f -> f.name }.sort().join(', ')}"
}

// The versions named by the snapshots under a label's directory: never pruned
def freqSnapshotVersions(File dir) {
    def snapshots = new File(dir, 'snapshots')
    if (!snapshots.isDirectory()) return []
    return (snapshots.listFiles() ?: []).collect { s -> new File(s, 'version') }.findAll { f -> f.isFile() }
        .collect { f -> f.text.trim() }.findAll { v -> v ==~ /v\d+/ }.collect { v -> v.substring(1) as int }
}

// snapshots/<name>/: `version` (v<N>, which pruning keeps), `snapshot.json`, and a copy of each cohort
// Wombat table with the frequencies that was joined with that version. Written once: a name that
// exists is left as it is.
def freqWriteSnapshot(File dir, String name, int version) {
    def snap = new File(dir, "snapshots/${name}")
    if (snap.exists()) {
        log.warn "Cohort frequencies: snapshot ${name} exists, left as it is"
        return
    }
    def tmp = new File(dir, "snapshots/.${name}.tmp")
    if (tmp.exists()) tmp.deleteDir()
    new File(tmp, 'wombat').mkdirs()
    def copied = []
    def slurper = new groovy.json.JsonSlurper()
    def wombat = new File(dir, 'wombat')
    (wombat.listFiles() ?: []).findAll { f -> f.name.endsWith('.json') }.sort { f -> f.name }.each { meta ->
        def table = new File(wombat, meta.name.replaceAll(/\.json$/, '.tsv'))
        def joined = null
        try { joined = slurper.parse(meta) } catch (Exception ignored) { return }
        if (table.isFile() && joined?.version == version) {
            [meta, table].each { f ->
                java.nio.file.Files.copy(f.toPath(), new File(tmp, "wombat/${f.name}").toPath())
            }
            copied << table.name
        }
    }
    new File(tmp, 'version').text = "v${version}\n"
    new File(tmp, 'snapshot.json').text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson([
        name: name, label: params.freq_label.toString(), cohort: params.cohort_name.toString(), version: version,
        created: new Date().format("yyyy-MM-dd'T'HH:mm:ssXXX"), pipeline_commit: workflow.commitId ?: null,
        wombat_tables: copied])) + '\n'
    java.nio.file.Files.move(tmp.toPath(), snap.toPath(), java.nio.file.StandardCopyOption.ATOMIC_MOVE)
    log.info "Cohort frequencies: snapshot ${name} = v${version}, with ${copied.size()} cohort Wombat tables"
}

// freq_exclude: a TSV with the columns family, sample and reason (others ignored; # lines are
// comments). A row with a sample leaves that sample out of the cohort frequencies; a row whose
// sample is empty or '.' leaves out every member of the family. Returns [rows, problem]: rows of
// [family, sample, reason] (sample null for a family), problem null when the file is sound.
def freqReadExclude(String path) {
    def f = new File(path)
    if (!f.isFile()) return [[], 'not found']
    def lines = f.readLines().findAll { line -> line.trim() && !line.startsWith('#') }
    if (!lines) return [[], 'no header line (family, sample, reason)']
    def header = lines[0].split('\t', -1).collect { c -> c.trim() }
    def missing = ['family', 'sample', 'reason'].findAll { c -> !(c in header) }
    if (missing) return [[], "no ${missing.join(', ')} column (the header is: ${header.join(', ')})"]
    def rows = []
    def problems = []
    lines.drop(1).eachWithIndex { line, i ->
        def cells = line.split('\t', -1)
        def at = { name ->
            def j = header.indexOf(name)
            def value = j < cells.size() ? cells[j].trim() : ''
            return value == '.' ? '' : value
        }
        def family = at.call('family')
        def sample = at.call('sample')
        def reason = at.call('reason')
        if (!family && !sample) problems << "line ${i + 2}: neither a family nor a sample"
        else if (!reason) problems << "line ${i + 2}: no reason"
        else rows << [family: family ?: null, sample: sample ?: null, reason: reason]
    }
    return [rows, problems ? problems.take(5).join('; ') : null]
}

// A small file's SHA-256, read whole
def freqSha256(File f) {
    return java.security.MessageDigest.getInstance('SHA-256').digest(f.bytes).collect { b -> String.format('%02x', b) }.join()
}

// The body of the workflow.onComplete handler, which the entry workflow registers. A function
// rather than the handler's own body: in a handler registered inside `workflow {}`, even
// `workflow` and `params` read back as null by the time it runs - and, because its delegate
// is a Map, those misses return null silently instead of raising. A function reads them from
// the script, as a handler registered at script level did; the strict syntax parser refuses
// that registration. `success` is passed in, read from the run's metadata the workflow kept.
//
// This fires on success and on task failure. It does NOT fire for `exit 1`, Ctrl-C or a
// SLURM kill; those are covered by recordFailedRun and by the 'running' marker.
def recordRunCompletion(boolean success) {
    def pedigree_file = RunContext.state.pedigree_file
    def pedigree_data = RunContext.state.pedigree_data
    def plan = RunContext.state.plan
    def scan = RunContext.state.alignment_scan
    def measured = 'before'

    try {
        if (pedigree_file) {
            // Re-scan now that publishing has finished. This is the only honest answer to
            // "how complete is this cohort?" - the plan built at the start of the run
            // describes the tree as it was before this run published anything.
            pedigree_data = parsePedigreeFile(pedigree_file, true)
            plan = createAnalysisPlan(pedigree_data.families, pedigree_data.individuals,
                                      pedigree_data.family_members, true)
            // And re-resolve inputs against it, so a sample this run aligned drops out of the
            // CRAM-less report instead of being carried over from the start of the run
            scan = resolveAlignmentInputs(plan)
            measured = 'after'
        }
    }
    catch (Throwable t) {
        log.warn "Could not re-scan outputs for ${CohortState.FILE_NAME} (${t}) - recording the counts from the start of the run instead"
        pedigree_data = RunContext.state.pedigree_data
        plan = RunContext.state.plan
        scan = RunContext.state.alignment_scan
        measured = 'before'
    }

    try {
        // Last word of the live file, with the same re-scan the state file gets below
        RunContext.state.progress?.stop(success ? 'success' : 'failed',
            measured == 'after'
                ? buildCompletionBlock(plan, pedigree_data?.families?.size(), pedigree_data?.individuals?.size())
                : null)
    }
    catch (Throwable t) {
        log.warn "Could not finish ${RunProgress.FILE_NAME}: ${t}"
    }

    if (success) {
        try {
            freqSettleVersions()
        }
        catch (Throwable t) {
            log.warn "Could not settle the cohort frequency versions: ${t}"
        }
    }

    recordRunState(
        status: success ? 'success' : 'failed',
        plan: plan,
        pedigree_data: pedigree_data,
        pedigree_file: pedigree_file,
        alignment_scan: scan,
        measured: measured,
        // On a failed run Nextflow cancels in-flight publishDir copies, so outputs this run
        // produced may not have landed yet and the counts above can under-report.
        incomplete: !success
    )
}
