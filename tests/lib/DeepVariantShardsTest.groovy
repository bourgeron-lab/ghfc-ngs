// CALL_VARIANTS and POSTPROCESS_VARIANTS open MAKE_EXAMPLES's files as <name>@N: a wrong N reads
// part of a sample's examples, or fails on files that are not there.

def shards = { int n, String stem = 'gvcf.tfrecord' ->
    (0..<n).collect { i -> java.nio.file.Paths.get("/w/${stem}-${String.format('%05d', i)}-of-${String.format('%05d', n)}.gz") }
}

Check.that('the count is the -of-N of the names') {
    assert DeepVariantShards.count(shards(95)) == 95
    assert DeepVariantShards.count(shards(8, 'make_examples.tfrecord')) == 8
}
Check.that('a single file, as Nextflow stages one, is a set of one') {
    assert DeepVariantShards.count(shards(1)[0]) == 1
}
Check.that('missing shards, mixed sets and other names are refused') {
    def refused = { files ->
        try { DeepVariantShards.count(files); return false } catch (IllegalArgumentException e) { return true }
    }
    assert refused(shards(4).take(3))
    assert refused(shards(2) + shards(3))
    assert refused([java.nio.file.Paths.get('/w/sample.g.vcf.gz')])
    assert refused([])
}

Check.done()
