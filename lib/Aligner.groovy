/**
 * The aligner a run uses (params.aligner), and its command line.
 *
 * Both aligners read the same input and write the same SAM to stdout, so every alignment process
 * builds its pipe around command() and nothing else in it depends on the choice: duplicate marking
 * (samblaster) and sorting (samtools) follow unchanged.
 *
 *   bwa-mem2  the default; every CRAM of the cohorts so far. Uses the bwa-mem2 index of ref.
 *   minibwa   Heng Li's successor to bwa-mem (about twice as fast as bwa-mem2). Its own index
 *             (<prefix>.mbw, <prefix>.l2b), built with `minibwa index`. It does not handle ALT
 *             contigs: only for a reference without them, such as the GIAB analysis set.
 */
class Aligner {

    static final List<String> NAMES = ['bwa-mem2', 'minibwa']

    /** The files `minibwa map <prefix>` reads */
    static final List<String> MINIBWA_INDEX_SUFFIXES = ['.mbw', '.l2b']

    /** Why `name` cannot be used, or null */
    static String check(Object name) {
        return (name?.toString() in NAMES) ? null :
            "aligner is '${name}': it must be one of ${NAMES.join(', ')}"
    }

    /** The minibwa index prefix: minibwa_index, or the reference itself as `minibwa index ref.fa` names it */
    static String minibwaIndex(Object index, Object ref) {
        return index ? index.toString() : ref.toString()
    }

    /** The index files missing for minibwa, as paths */
    static List<String> missingMinibwaIndex(String prefix) {
        return MINIBWA_INDEX_SUFFIXES.collect { prefix + it }.findAll { !new File(it).exists() }
    }

    /**
     * The aligner's command line, writing SAM to stdout.
     *
     *   name        bwa-mem2 or minibwa
     *   exe         its executable
     *   ref         the FASTA, whose bwa-mem2 index sits beside it
     *   index       the minibwa index prefix
     *   threads     aligner threads
     *   read_group  the @RG line, with \t written as a backslash and a t (both aligners expand it)
     *   reads       '-' for interleaved pairs on stdin, or the two FASTQs separated by a space
     *   options     optional, put before the index: e.g. a shell variable holding `-I <insert size>`
     *
     * bwa-mem2 gets -K 100000000 so that its output does not depend on the thread count (it
     * estimates the insert size per batch, and the batch otherwise grows with -t). minibwa's
     * batch is fixed by default, and it detects interleaved pairs itself.
     */
    static String command(Map a) {
        def rg = "-R \"${a.read_group}\"" + (a.options ? " ${a.options}" : '')
        switch (a.name?.toString()) {
            case 'bwa-mem2':
                def interleaved = a.reads == '-' ? ' -p' : ''
                return "${a.exe} mem -Y -K 100000000 -t ${a.threads}${interleaved} ${rg} ${a.ref} ${a.reads}"
            case 'minibwa':
                return "${a.exe} map -Y -t ${a.threads} ${rg} ${a.index} ${a.reads}"
            default:
                throw new IllegalArgumentException(check(a.name))
        }
    }
}
