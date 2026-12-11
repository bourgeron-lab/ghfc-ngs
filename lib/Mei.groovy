/**
 * The mei step: mobile element insertions called with MEGAnE (fcliquet/MEGAnE).
 *
 * Each sample gets, under samples/{S1}/{S2}/<ID>/mei/megane/:
 *   <ID>.<label>.mei.vcf.gz(.tbi)                    insertions, with MEGAnE's copy number
 *   <ID>.<label>.absent.vcf.gz(.tbi)                 reference elements the sample lacks
 *   <ID>.<label>.breakpoint_pairs_pooled_all.txt.gz  \
 *   <ID>.<label>.overhang_to_MEI_list.txt.gz          > what MEGAnE's joint calling reads
 *   <ID>.<label>.absent.txt.gz                       /
 *   <ID>.<label>.sva_rescue.tsv                      the SVA rescue's decisions
 * each family, under families/{S1}/{S2}/<FID>/mei/megane/, its joint-called
 * <FID>.<label>.{mei,absent}.vcf.gz(.tbi) and <FID>.<label>.transmission.tsv, and the cohort,
 * under cohorts/<cohort>/mei/megane/, <cohort>.<label>.internal_af.bed and .candidates.tsv.gz.
 */
class Mei {

    /** The suffixes of a sample's files that the family and cohort steps read, the insertion VCF first */
    static final List<String> CALL_SUFFIXES = ['mei.vcf.gz', 'absent.vcf.gz', 'breakpoint_pairs_pooled_all.txt.gz',
                                               'overhang_to_MEI_list.txt.gz', 'absent.txt.gz']

    /** The suffixes of a family's files */
    static final List<String> FAMILY_SUFFIXES = ['mei.vcf.gz', 'mei.vcf.gz.tbi', 'absent.vcf.gz', 'absent.vcf.gz.tbi',
                                                 'transmission.tsv']

    /** The index build_kmerset writes beside a k-mer set: X.mk has X.mi */
    static String kmerIndex(String mk) {
        return mk.replaceAll(/\.mk$/, '') + '.mi'
    }

    /**
     * mei_max_diff_chrom_share as a number, or null when it is not set (empty, null or false):
     * then no sample is left out for its chimeric share. checkMaxDiffChromShare says whether
     * the value is one; this one is only called on a value that passed.
     */
    static Double maxDiffChromShare(Object value) {
        if (value == null || value == false || value.toString().trim().isEmpty()) return null
        return value.toString().trim() as Double
    }

    /** Why mei_max_diff_chrom_share is refused, or null: a share above 0, at most 1 */
    static String checkMaxDiffChromShare(Object value) {
        if (value == null || value == false || value.toString().trim().isEmpty()) return null
        def text = value.toString().trim()
        if (value == true || !(text ==~ /[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?/)) {
            return "mei_max_diff_chrom_share '${text}' is not a number: give a share such as 0.05, or leave it empty"
        }
        def share = text as Double
        if (share <= 0 || share > 1) {
            return "mei_max_diff_chrom_share ${text} must be above 0 and at most 1: it is a share of reads, not a percentage"
        }
        return null
    }

    /**
     * The share of a sample's chr20 reads whose mate maps to another chromosome, as genomeqc
     * reads it (modules/genomeqc/scripts/genomeqc_tables, chimeric_row): from its chimeric
     * table, or, for a sample measured before that table existed, from the samtools stats it is
     * read from (twice the pairs on different chromosomes, over the reads mapped). Null with
     * neither file, or with one that does not hold the numbers: such a sample is called.
     */
    static Double diffChromShare(File chimeric, File stats) {
        if (chimeric?.isFile()) {
            def lines = chimeric.readLines('UTF-8').findAll { !it.trim().isEmpty() }
            if (lines.size() >= 2) {
                def header = lines[0].split('\t', -1) as List
                def values = lines[1].split('\t', -1) as List
                def i = header.indexOf('diff_chrom_share')
                def share = i >= 0 && i < values.size() ? number(values[i]) : null
                if (share != null) return share
            }
        }
        if (stats?.isFile()) {
            Double mapped = null
            Double pairs = null
            // The SN block comes first: the rest of the file (histograms) is never read
            stats.withReader('UTF-8') { reader ->
                String line
                boolean seen = false
                while ((line = reader.readLine()) != null) {
                    if (line.startsWith('SN\t')) {
                        seen = true
                        def cols = line.split('\t', -1)
                        if (cols.size() >= 3) {
                            if (cols[1] == 'reads mapped:') mapped = number(cols[2])
                            if (cols[1] == 'pairs on different chromosomes:') pairs = number(cols[2])
                        }
                    } else if (seen && !line.startsWith('#')) {
                        break
                    }
                }
            }
            if (mapped && pairs != null) {
                return 2 * pairs / mapped
            }
        }
        return null
    }

    /** A text as a number, or null when it is not one (., NA, empty) */
    private static Double number(String text) {
        try {
            return text.trim() as Double
        } catch (NumberFormatException ignored) {
            return null
        }
    }
}
