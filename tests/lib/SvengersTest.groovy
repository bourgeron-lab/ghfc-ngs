// Svengers decides which samples the svengers step calls again, and refuses parameters that would
// make every task fail: a store wrongly read as complete is never redone, one wrongly read as
// incomplete is recomputed for nothing (about 1 CPU-h a genome).

def withDir = { Closure body ->
    def dir = File.createTempDir()
    try {
        body(dir)
    } finally {
        dir.deleteDir()
    }
}

Check.that('output and track paths follow the sample directory, the label and the bin') {
    def out = Svengers.outputs('/d/samples/1/0/S01', 'S01', 'lab')
    assert out.vcf == '/d/samples/1/0/S01/svs/svengers/S01.lab.svengers.vcf.gz'
    assert out.tbi == '/d/samples/1/0/S01/svs/svengers/S01.lab.svengers.vcf.gz.tbi'
    assert out.store == '/d/samples/1/0/S01/svs/svengers/S01.lab.evidence.zarr'
    assert out.wave_qc == '/d/samples/1/0/S01/svs/svengers/S01.lab.wave_qc.tsv'
    assert out.wave == '/d/samples/1/0/S01/svs/svengers/S01.lab.wave.bedgraph.gz'
    def tracks = Svengers.depthTracks('/d/samples/1/0/S01', 'S01', 1000)
    assert tracks.q40 == '/d/samples/1/0/S01/sequences/S01.by1000.bedgraph.gz'
    assert tracks.q0 == '/d/samples/1/0/S01/sequences/S01.by1000.q0.bedgraph.gz'
    assert tracks.q0_tbi == '/d/samples/1/0/S01/sequences/S01.by1000.q0.bedgraph.gz.tbi'
    assert Svengers.vafTrack('/d/s', 'S01').vaf_tbi == '/d/s/sequences/S01.vaf.bedgraph.gz.tbi'
}

Check.that('a store is complete only when its root attributes say so') {
    withDir { File dir ->
        def store = new File(dir, 'S.evidence.zarr')
        assert !Svengers.storeComplete(store.path)                       // absent
        store.mkdirs()
        assert !Svengers.storeComplete(store.path)                       // no zarr.json
        new File(store, 'zarr.json').text = ''
        assert !Svengers.storeComplete(store.path)                       // empty
        new File(store, 'zarr.json').text = '{"zarr_format": 3, "node_type": "group", "attributes": {"complete": false}}'
        assert !Svengers.storeComplete(store.path)
        new File(store, 'zarr.json').text = '{"zarr_format": 3, "attributes": {"sample": "S"}}'
        assert !Svengers.storeComplete(store.path)                       // a 0.7 store: no marker
        new File(store, 'zarr.json').text = '{"zarr_format": 3, "attributes": {"complete": "true"}}'
        assert !Svengers.storeComplete(store.path)                       // a string is not the marker
        new File(store, 'zarr.json').text = '{"zarr_format": 3, "attributes": {'
        assert !Svengers.storeComplete(store.path)                       // truncated
        new File(store, 'zarr.json').text = '{"zarr_format": 3, "node_type": "group", "attributes": {"complete": true}}'
        assert Svengers.storeComplete(store.path)
    }
}

Check.that('a sample is called with a non-empty VCF and index and a complete store') {
    withDir { File dir ->
        def out = Svengers.outputs(dir.path, 'S', 'lab')
        new File(out.store).mkdirs()
        new File(out.store, 'zarr.json').text = '{"attributes": {"complete": true}}'
        assert !Svengers.called(dir.path, 'S', 'lab')
        new File(out.vcf).text = 'x'
        new File(out.tbi).text = ''
        assert !Svengers.called(dir.path, 'S', 'lab')
        new File(out.tbi).text = 'x'
        assert Svengers.called(dir.path, 'S', 'lab')
        assert !Svengers.called(dir.path, 'S', 'other')                  // another label
        new File(out.store, 'zarr.json').text = '{"attributes": {"complete": false}}'
        assert !Svengers.called(dir.path, 'S', 'lab')
    }
}

Check.that('a track is present when it and its index exist, even empty') {
    withDir { File dir ->
        def bg = new File(dir, 'a.bedgraph.gz')
        def tbi = new File(dir, 'a.bedgraph.gz.tbi')
        assert !Svengers.present(bg.path, tbi.path)
        bg.text = ''
        assert !Svengers.present(bg.path, tbi.path)
        tbi.text = ''
        assert Svengers.present(bg.path, tbi.path)
    }
}

Check.that('valid parameters are accepted') {
    withDir { File dir ->
        def ref = new File(dir, 'ref.fa'); ref.text = ''
        new File(dir, 'ref.fa.fai').text = ''
        def config = new File(dir, 'ghfc.toml'); config.text = ''
        def pon = new File(dir, 'pon.zarr'); pon.mkdirs(); new File(pon, 'zarr.json').text = '{}'
        def cache = new File(dir, 'cache'); cache.mkdirs()
        new File(cache, 'reftracks_0123456789abcdef_1000_deadbeef.npz').text = ''
        def p = [svengers_label: 'sv3dev_s08p03', svengers_config: config.path, svengers_pon: pon.path,
                 svengers_resources: cache.path, ref: ref.path, bin: 1000, vaf_bedgraph: true, glnexus_bed: '']
        assert Svengers.check(p) == []

        // Each mistake alone
        assert Svengers.check(p + [svengers_label: 'a/b'])[0] =~ /svengers_label 'a\/b' may only hold/
        assert Svengers.check(p + [bin: 500])[0] =~ /reads the 1000 bp depth bedgraphs, and bin is '500'/
        assert Svengers.check(p + [vaf_bedgraph: false])[0] =~ /vaf_bedgraph is off/
        assert Svengers.check(p + [vaf_bedgraph: 'false'])[0] =~ /vaf_bedgraph is off/
        assert Svengers.check(p + [glnexus_bed: '/x/targets.bed'])[0] =~ /exome cohort/
        assert Svengers.check(p + [svengers_config: "${dir}/none.toml"])[0] =~ /cannot find svengers_config/
        assert Svengers.check(p + [svengers_pon: dir.path])[0] =~ /is not a zarr panel of normals/
        assert Svengers.check(p + [svengers_resources: dir.path])[0] =~ /holds no 1000 bp reference track cache/
        new File(cache, 'reftracks_0123456789abcdef_1000_deadbeef.npz').delete()
        new File(cache, 'reftracks_0123456789abcdef_100_deadbeef.npz').text = ''
        assert Svengers.check(p)[0] =~ /holds no 1000 bp reference track cache/   // the CRAM path's bins
    }
}

Check.that('missing parameters are named together, without checking files') {
    def failures = Svengers.check([svengers_label: '', bin: 1000, vaf_bedgraph: true])
    assert failures == ["the 'svengers' step requires svengers_label, svengers_config, svengers_pon, svengers_resources, ref to be set"]
}

Check.done()
