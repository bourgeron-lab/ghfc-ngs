/**
 * The number of shards a MAKE_EXAMPLES task wrote, read back from its files' names.
 *
 * MAKE_EXAMPLES runs one make_examples process per thread of its task (task.ext.sized.threads,
 * which a params file's resources: may set for a sample), each writing its shard of every file:
 * make_examples.tfrecord-00003-of-00095.gz. CALL_VARIANTS and POSTPROCESS_VARIANTS open them as
 * make_examples.tfrecord@95.gz, so they need that count, and their own threads may differ. It
 * travels with the files: no parameter has to say it again, and none can disagree with it.
 */
class DeepVariantShards {

    /**
     * files: one staged path or a list of them (Nextflow passes a single file as a path), all
     * of one sharded set. Every name must say "-of-N" with the same N, and there must be N.
     */
    static int count(def files) {
        def names = [files].flatten().findAll { it != null }.collect { f ->
            f instanceof java.nio.file.Path ? f.fileName.toString() : new File(f.toString()).name
        }
        if (!names) throw new IllegalArgumentException('no sharded files')
        def totals = names.collect { name ->
            def m = name =~ /-\d{5}-of-(\d{5})(\.|$)/
            if (!m.find()) throw new IllegalArgumentException("not a sharded file name: ${name}")
            m.group(1) as int
        }.unique()
        if (totals.size() != 1) throw new IllegalArgumentException("shards of different sets: ${totals.sort().join(', ')}")
        def total = totals[0]
        if (names.size() != total) throw new IllegalArgumentException("${names.size()} files of ${total} shards")
        return total
    }
}
