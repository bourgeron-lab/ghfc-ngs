import groovy.json.JsonOutput
import groovy.json.JsonSlurper

/**
 * A sample's sex chromosomes as its coverage shows them, and what that means for calling: which
 * of chrX and chrY DeepVariant genotypes as haploid (postprocess_variants --haploid_contigs).
 *
 * The karyotype is cnv_coverage's coverage sex, from the two ratios of the sample's coverage
 * JSON: fromRatios is a port of coverage_sex in modules/cnv/scripts/cnv_coverage, which
 * sampleqc_classify and upd_segments copy too. tests/lib/fixtures/karyotype_cases.tsv is read
 * by this class's test and by cnv_coverage_test, so that the copies cannot drift.
 *
 * A contig is called haploid only when nothing says otherwise. Calling a diploid region haploid
 * turns its real heterozygotes into 0/0 or 1/1 with no trace; calling a haploid region diploid
 * only leaves the false heterozygotes there are today. So an ambiguous coverage, a pedigree sex
 * that disagrees with it, or a sample QC flag on the sex chromosomes all keep the diploid call,
 * and the sample can be called again once the doubt is settled.
 *
 * What was decided is written beside the sample's gVCF as <barcode>.ploidy.json: no file name
 * and no header says how chrX and chrY were called. A gVCF with no such file is a call from
 * before this, diploid everywhere.
 *
 * Free of any Nextflow dependency, as InputsSnapshot is, so that it is tested with plain Groovy.
 */
class Karyotype {

    /** cnv_coverage's SEX_TOLERANCE: how far a copy number may be from a whole number */
    static final double TOLERANCE = 0.25

    /** The sample QC flags that keep chrX and chrY diploid; both are measured on the CRAM */
    static final List<String> VETO_FLAGS = ['SEX_AMBIGUOUS', 'X_HET_INCONSISTENT']

    static final int RECORD_FORMAT = 1

    /**
     * cnv_coverage's coverage_sex: 'unknown' without both ratios; 'ambiguous' when a copy number
     * (twice its ratio) is further than TOLERANCE from a whole number, or there is no X; else
     * X0, XX, XY, XXY, XYY...
     */
    static String fromRatios(Number chrxRatio, Number chryRatio) {
        if (chrxRatio == null || chryRatio == null) return 'unknown'
        double x = 2 * chrxRatio.doubleValue()
        double y = 2 * chryRatio.doubleValue()
        // Python's round, which cnv_coverage uses: halves go to the even number. A half is
        // 0.5 from a whole number, beyond TOLERANCE, so the two can only differ on 'ambiguous'
        int nx = (int) Math.rint(x)
        int ny = (int) Math.rint(y)
        if (Math.abs(x - nx) > TOLERANCE || Math.abs(y - ny) > TOLERANCE || nx == 0) return 'ambiguous'
        if (nx == 1 && ny == 0) return 'X0'
        return 'X' * nx + 'Y' * ny
    }

    /** [X copies, Y copies] of a karyotype as fromRatios spells it, or null for 'unknown' and 'ambiguous' */
    static List<Integer> copies(String karyotype) {
        if (karyotype == 'X0') return [1, 0]
        if (!(karyotype ==~ /X+Y*/)) return null
        return [karyotype.count('X'), karyotype.count('Y')]
    }

    /**
     * The contigs to call haploid for a karyotype alone: chrX with one X and at least one Y,
     * chrY with at least one Y. So XY and XYY give both, XXY chrY only, and XX, X0, 'ambiguous'
     * and 'unknown' none. X0 stays diploid: a single X with no Y is often a mosaic.
     */
    static List<String> haploidContigs(String karyotype) {
        def n = copies(karyotype)
        if (n == null || n[1] < 1) return []
        return (n[0] == 1 ? ['chrX'] : []) + ['chrY']
    }

    /**
     * What to call haploid for one sample, and why.
     *
     * coverage: the sample's coverage JSON as a map (chrX_ratio, chrY_ratio), or null with none.
     * pedigreeSex: 'male', 'female' or '' as main.nf's parsePedigreeFile gives it.
     * qcFlags: the sample's flags in its family's sample QC table, empty with none.
     * tag: the coverage tag (cov_b250q1), recorded as the evidence.
     *
     * Returns [haploid_contigs, karyotype, chrX_ratio, chrY_ratio, pedigree_sex, qc_flags,
     * evidence, reason], the body of the record. haploid_contigs is empty whenever reason is
     * not 'karyotype'.
     */
    static Map decide(Map coverage, String pedigreeSex, Collection<String> qcFlags, String tag) {
        def x = coverage?.chrX_ratio instanceof Number ? coverage.chrX_ratio : null
        def y = coverage?.chrY_ratio instanceof Number ? coverage.chrY_ratio : null
        def karyotype = coverage == null ? 'unknown' : fromRatios((Number) x, (Number) y)
        def flags = (qcFlags ?: []).findAll { it in VETO_FLAGS }.sort()
        def contigs = haploidContigs(karyotype)
        def n = copies(karyotype)
        def inferred = n == null ? '' : (n[1] > 0 ? 'male' : 'female')
        String reason
        if (coverage == null) {
            reason = 'no coverage'
        } else if (n == null) {
            reason = "coverage ${karyotype}"
        } else if (pedigreeSex && pedigreeSex != inferred) {
            reason = "pedigree ${pedigreeSex}, coverage ${karyotype}"
        } else if (flags) {
            reason = "sample QC ${flags.join(',')}"
        } else {
            reason = 'karyotype'
        }
        return [haploid_contigs: reason == 'karyotype' ? contigs : [],
                karyotype      : karyotype,
                chrX_ratio     : x,
                chrY_ratio     : y,
                pedigree_sex   : pedigreeSex ?: 'unknown',
                qc_flags       : flags,
                evidence       : coverage == null ? 'none' : "coverage ${tag}".toString(),
                reason         : reason]
    }

    /** decide, on the text of a coverage JSON */
    static Map decideFromJson(String json, String pedigreeSex, Collection<String> qcFlags, String tag) {
        return decide((Map) new JsonSlurper().parseText(json), pedigreeSex, qcFlags, tag)
    }

    /** The haploid contigs as a task and a table write them: 'chrX,chrY', or '' for none */
    static String contigsArg(Map decision) {
        return (decision.haploid_contigs ?: []).join(',')
    }

    /**
     * The text of <barcode>.ploidy.json: the decision, the sample, and how the file was made
     * ('call' for a whole call). stub marks a record written by a stub run, which describes
     * empty files.
     */
    static String record(String sample, Map decision, String madeBy, boolean stub = false) {
        def body = [format: RECORD_FORMAT, sample: sample] + decision + [made_by: madeBy]
        if (stub) body.stub = true
        return JsonOutput.prettyPrint(JsonOutput.toJson(body)) + '\n'
    }

    /**
     * The haploid contigs a sample's record says its gVCF was called with: [] with no file (a
     * call from before the records) and for a stub's record outside a stub run; null when the
     * file cannot be read as a record, which is no ground for calling anything again.
     */
    static List<String> recorded(String path, boolean stubRun) {
        def file = new File(path)
        if (!file.isFile()) return []
        try {
            def body = new JsonSlurper().parse(file)
            if (!(body instanceof Map) || !(body.haploid_contigs instanceof List)) return null
            if (body.stub == true && !stubRun) return []
            return body.haploid_contigs.collect { it.toString() }
        } catch (Exception ignored) {
            return null
        }
    }

    /**
     * Why a sample's chrX and chrY re-call was refused, from its <barcode>.sexrecall.refused.json
     * (modules/deepvariant_sample/scripts/sex_splice): the reasons joined, '' when the file
     * gives none or cannot be read, null with no file. The file alone keeps the sample from
     * being called again; what it says is for the reader.
     */
    static String refusal(String path) {
        def file = new File(path)
        if (!file.isFile()) return null
        try {
            def body = new JsonSlurper().parse(file)
            def reasons = body instanceof Map ? body.refused : null
            return reasons instanceof List ? reasons.collect { it.toString() }.join('; ') : ''
        } catch (Exception ignored) {
            return ''
        }
    }

    /**
     * A family's <FID>.norm.ploidy.tsv: each member's haploid contigs as its joint call saw
     * them, '-' for none, sorted by sample. members: barcode -> 'chrX,chrY', '' or null.
     */
    static String familyRecord(Map<String, String> members) {
        def text = new StringBuilder('sample\thaploid_contigs\n')
        members.keySet().sort().each { barcode -> text << "${barcode}\t${members[barcode] ?: '-'}\n" }
        return text.toString()
    }
}
