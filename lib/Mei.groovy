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
}
