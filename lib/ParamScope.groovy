/**
 * Whose decision a parameter is, and what follows when two cohorts decide it differently.
 *
 * The cohorts of a data directory share one samples/ and one families/ tree, and each has its
 * own parameters file. A parameter that shapes a file there (ParamIndex.SCOPE 'project') is
 * written once per cohort, so two cohorts that list the same family can disagree on it: each
 * cohort's run then builds the family its own way, in turn. disagreements() finds those keys
 * between this cohort's file and the files of the cohorts it shares families with; main.nf
 * warns about them at startup.
 *
 * It compares what the files say, not what the runs would use: a key one file leaves unset
 * runs on the default, which the other may or may not have written. So "only one sets it" is
 * reported too. Neither is reported for a key that only matters to steps the two cohorts do
 * not both list (ParamIndex.STEPS): a cohort that never runs mei has no say on mei_label.
 *
 * A project can also say those parameters once, in a file of its own beside cohorts/
 * (<PROJECT>/<PROJECT>.params.yml). run_pipeline.sh then writes the run's effective parameters
 * file, the project's keys then the cohort's, with two header lines naming the files:
 * sources() reads them back, effective() rebuilds what another cohort of the project would run
 * on, and misplaced() finds the keys that are in the wrong file.
 *
 * Free of any Nextflow dependency, so that it is tested with plain Groovy.
 */
class ParamScope {

    /** The header lines of an effective parameters file that name its two sources */
    static final String PROJECT_MARK = '#ghfc-ngs:project-params '
    static final String COHORT_MARK = '#ghfc-ngs:cohort-params '

    /**
     * The files an effective parameters file was written from, as its header says:
     * [project: path, cohort: path], or null for any other parameters file (both lines are
     * needed, before the first key).
     */
    static Map<String, String> sources(String text) {
        def found = [:]
        for (String line : (text ?: '').readLines()) {
            if (line.startsWith(PROJECT_MARK)) found.project = line.substring(PROJECT_MARK.length()).trim()
            else if (line.startsWith(COHORT_MARK)) found.cohort = line.substring(COHORT_MARK.length()).trim()
            else if (line && !line.startsWith('#')) break
        }
        return (found.project && found.cohort) ? found : null
    }

    /**
     * What a cohort of the project runs on: the project's keys, then the cohort's over them,
     * as run_pipeline.sh writes the effective file. The project's resources stay apart, as
     * project_resources, since the two blocks are applied one over the other, entry by entry.
     */
    static Map effective(Map project, Map cohort) {
        def merged = [:]
        (project ?: [:]).each { key, value -> merged[key.toString() == 'resources' ? 'project_resources' : key.toString()] = value }
        (cohort ?: [:]).each { key, value -> merged[key.toString()] = value }
        return merged
    }

    /**
     * The keys that are in the wrong file of a project and a cohort:
     *
     *   [in_cohort: ['gnomad_filter_threshold'],   // the project's to say: shapes samples/ or families/
     *    in_project: ['steps']]                    // the cohort's own
     *
     * Each sorted. A key of scope 'both' or 'run', or one the index does not know, is in neither
     * list: resources belongs in both files, a run key in none (runFlags).
     */
    static Map<String, List<String>> misplaced(Map project, Map cohort, Map<String, String> scope = ParamIndex.SCOPE) {
        def keysOf = { Map params, String wanted ->
            (params ?: [:]).keySet().collect { it.toString() }.findAll { scope[it] == wanted }.sort()
        }
        return [in_cohort: keysOf(cohort, 'project'), in_project: keysOf(project, 'cohort')]
    }

    /** One spelling for a value: null, '' and [] are unset (null); a list by its items; else its text. */
    static String normalise(Object value) {
        if (value == null) return null
        if (value instanceof Collection) {
            def items = value.collect { normalise(it) ?: '' }
            return items ? "[${items.join(', ')}]".toString() : null
        }
        if (value instanceof Map) {
            def entries = (value as Map).collect { k, v -> "${k}: ${normalise(v) ?: ''}".toString() }.sort()
            return entries ? "{${entries.join(', ')}}".toString() : null
        }
        def text = value.toString().trim()
        return text ? text : null
    }

    /** The steps a parameters file lists: a YAML list, or a comma-separated string. */
    static List<String> steps(Object value) {
        if (value instanceof Collection) return value.collect { it.toString().trim() }.findAll { it }
        return value == null ? [] : value.toString().split(',')*.trim().findAll { it }
    }

    /**
     * The project-scope keys on which this cohort's parameters file (mine) and another's
     * (theirs) differ, sorted by key:
     *
     *   [key: 'gnomad_filter_threshold', mine: '0.01', theirs: '0.001']
     *   [key: 'wombat_acmg_ruleset', mine: 'acmg-svi-2024.1', theirs: null]     // only this one sets it
     *
     * A key read by given steps counts only when both cohorts list one of them.
     */
    static List<Map> disagreements(Map mine, Map theirs,
                                   Map<String, String> scope = ParamIndex.SCOPE,
                                   Map<String, List<String>> readBy = ParamIndex.STEPS) {
        def mySteps = steps(mine?.steps) as Set
        def theirSteps = steps(theirs?.steps) as Set
        def found = []
        scope.findAll { key, value -> value == 'project' }.keySet().sort().each { String key ->
            def a = normalise(mine?.get(key))
            def b = normalise(theirs?.get(key))
            if (a == b) return
            def readers = (readBy[key] ?: []) as Set
            if (readers && !(readers.intersect(mySteps) && readers.intersect(theirSteps))) return
            found << [key: key, mine: a, theirs: b]
        }
        return found
    }

    /** The run-scope keys a parameters file sets: what one run may do belongs on the command line. */
    static List<String> runFlags(Map fileParams, Map<String, String> scope = ParamIndex.SCOPE) {
        return scope.findAll { key, value -> value == 'run' }.keySet().sort()
            .findAll { String key -> fileParams?.containsKey(key) && normalise(fileParams[key]) != null }
    }

    /** How the run words one disagreement: "gnomad_filter_threshold (here 0.01, there 0.001)" */
    static String describe(Map disagreement) {
        def here = disagreement.mine == null ? 'not set here' : "here ${disagreement.mine}"
        def there = disagreement.theirs == null ? 'not set there' : "there ${disagreement.theirs}"
        return "${disagreement.key} (${here}, ${there})".toString()
    }
}
