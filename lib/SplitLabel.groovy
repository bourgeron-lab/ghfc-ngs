/**
 * The label of the annotation step's rare/common split (gnomad_split_label).
 *
 * The split decides which records reach VEP, the score files, Wombat and freq, so every file
 * from <fid>.rare.vcf.gz and <fid>.common.bcf downwards carries the label in its name:
 * <fid>.rare.<label>.vcf.gz, <fid>.common.<label>.bcf, <fid>.common_gt.<label>.bcf,
 * <fid>.rare.<label>.<vep_config_name>.annotated.bcf and so on, cohort merges included.
 * A second split (another field or threshold) then sits beside the first one under its own
 * names instead of being skipped because the unlabelled files exist. An empty label gives
 * today's names, so the files of a cohort that never sets it do not move.
 *
 * The label is a single name part: letters, digits, '_' and '-', no dot, so a file name still
 * splits into its parts unambiguously.
 */
class SplitLabel {

    /** "rare" or "rare.<label>" for the run's params */
    static String rare(p) { rareStem(labelOf(p)) }
    /** "common" or "common.<label>" */
    static String common(p) { commonStem(labelOf(p)) }
    /** "common_gt" or "common_gt.<label>" */
    static String commonGt(p) { commonGtStem(labelOf(p)) }

    static String rareStem(Object label) { stem('rare', label) }
    static String commonStem(Object label) { stem('common', label) }
    static String commonGtStem(Object label) { stem('common_gt', label) }

    /** Why a label is refused, or null when it is usable (empty included) */
    static String problem(Object label) {
        def s = label == null ? '' : label.toString()
        if (s == '' || s ==~ /[A-Za-z0-9_-]+/) return null
        return "gnomad_split_label '${s}' may hold only letters, digits, '_' and '-' (it becomes one part of every rare/common file name)".toString()
    }

    private static String labelOf(p) {
        def v = p?.gnomad_split_label
        return v == null || v == false ? '' : v.toString()
    }

    private static String stem(String base, Object label) {
        def s = label == null ? '' : label.toString()
        return s ? "${base}.${s}".toString() : base
    }

    // ---- The record of what each label was split on ----------------------------------------
    //
    // The annotation step skips a family whose split files exist, and the file names carry the
    // label, not the field or threshold. So a changed gnomad_filter_field or
    // gnomad_filter_threshold under an unchanged label would leave every existing family on the
    // old split while the run record claims the new one. families/annotation_splits.tsv binds
    // each label to the split it was first made with, for every cohort of the data directory,
    // and a run asking the same label for another split is refused.

    static final String RECORD_NAME = 'annotation_splits.tsv'
    static final List<String> RECORD_COLUMNS = ['label', 'field', 'threshold', 'gnomad_file', 'recorded', 'cohort']

    /** The rows of a record file, [] when it does not exist. The empty label is stored as '.' */
    static List<Map> readRecord(File f) {
        if (f == null || !f.isFile()) return []
        def lines = f.readLines().findAll { line -> line.trim() && !line.startsWith('#') }
        if (!lines) return []
        def header = lines[0].split('\t', -1) as List
        return lines.drop(1).collect { line ->
            def cols = line.split('\t', -1) as List
            def row = [:]
            header.eachWithIndex { name, i -> row[name] = i < cols.size() ? cols[i] : '' }
            if (row.label == '.') row.label = ''
            row
        }
    }

    /** The first row recorded for a label (the empty label included), or null */
    static Map find(List<Map> rows, Object label) {
        def s = label == null ? '' : label.toString()
        return rows.find { row -> row.label == s }
    }

    /** Null when the run may go on (nothing recorded, or the same split), else why it may not */
    static String conflict(Map row, Object field, Object threshold) {
        if (row == null) return null
        def sameField = row.field == field?.toString()
        def sameThreshold = sameNumber(row.threshold, threshold?.toString())
        if (sameField && sameThreshold) return null
        def name = row.label ? "gnomad_split_label '${row.label}'" : 'the unlabelled split (no gnomad_split_label)'
        return ("${name} was made with ${row.field} < ${row.threshold} (recorded ${row.recorded ?: '?'} by cohort " +
                "${row.cohort ?: '?'}), and this run asks for ${field} < ${threshold}. Existing families would keep " +
                "the old split without notice. Give the new split its own gnomad_split_label").toString()
    }

    /** The header line of a new record file */
    static String recordHeader() { RECORD_COLUMNS.join('\t') }

    /** One row of the record */
    static String recordLine(Object label, Object field, Object threshold, Object gnomadFile, String recorded, Object cohort) {
        def l = label ? label.toString() : '.'
        return [l, field, threshold, gnomadFile ?: '.', recorded, cohort ?: '.'].collect { v -> v.toString() }.join('\t')
    }

    private static boolean sameNumber(String a, String b) {
        if (a == b) return true
        try {
            return new BigDecimal(a.trim()).compareTo(new BigDecimal(b.trim())) == 0
        } catch (Exception ignored) {
            return false
        }
    }
}
