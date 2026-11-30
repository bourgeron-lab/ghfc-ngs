// Aligner builds the command line of every alignment process: a wrong flag here realigns a
// whole delivery wrongly, so the exact command is pinned.

Check.that('only bwa-mem2 and minibwa are accepted') {
    assert Aligner.check('bwa-mem2') == null
    assert Aligner.check('minibwa') == null
    assert Aligner.check('bwa') =~ /must be one of bwa-mem2, minibwa/
    assert Aligner.check(null) =~ /must be one of/
}
Check.that('the minibwa index defaults to the reference as its prefix') {
    assert Aligner.minibwaIndex('', '/r/GRCh38.fasta') == '/r/GRCh38.fasta'
    assert Aligner.minibwaIndex(null, '/r/GRCh38.fasta') == '/r/GRCh38.fasta'
    assert Aligner.minibwaIndex('/i/GRCh38', '/r/GRCh38.fasta') == '/i/GRCh38'
}
Check.that('a missing minibwa index is named file by file') {
    def dir = File.createTempDir()
    try {
        def prefix = new File(dir, 'ref.fa').path
        assert Aligner.missingMinibwaIndex(prefix) == [prefix + '.mbw', prefix + '.l2b']
        new File(prefix + '.mbw').text = ''
        new File(prefix + '.l2b').text = ''
        assert Aligner.missingMinibwaIndex(prefix) == []
    } finally {
        dir.deleteDir()
    }
}
Check.that('bwa-mem2 reads interleaved pairs from stdin with -p, and a fixed batch size') {
    def rg = '@RG\\tID:S1\\tSM:S1'
    assert Aligner.command(name: 'bwa-mem2', exe: 'bwa-mem2', ref: '/r/ref.fa', index: '/r/ref.fa',
            threads: 43, read_group: rg, reads: '-') ==
        'bwa-mem2 mem -Y -K 100000000 -t 43 -p -R "@RG\\tID:S1\\tSM:S1" /r/ref.fa -'
}
Check.that('bwa-mem2 reads a FASTQ pair without -p') {
    assert Aligner.command(name: 'bwa-mem2', exe: 'bwa-mem2', ref: '/r/ref.fa', index: '/r/ref.fa',
            threads: 4, read_group: '@RG\\tID:U', reads: 'a_R1.fq.gz a_R2.fq.gz') ==
        'bwa-mem2 mem -Y -K 100000000 -t 4 -R "@RG\\tID:U" /r/ref.fa a_R1.fq.gz a_R2.fq.gz'
}
Check.that('minibwa maps against its index prefix, not the FASTA') {
    assert Aligner.command(name: 'minibwa', exe: 'minibwa', ref: '/r/ref.fa', index: '/i/ref',
            threads: 43, read_group: '@RG\\tID:S1', reads: '-') ==
        'minibwa map -Y -t 43 -R "@RG\\tID:S1" /i/ref -'
}
Check.that('options go before the index, for both aligners') {
    assert Aligner.command(name: 'bwa-mem2', exe: 'bwa-mem2', ref: '/r/ref.fa', index: '/r/ref.fa',
            threads: 4, read_group: '@RG\\tID:S', reads: '-', options: '${insert_opt}') ==
        'bwa-mem2 mem -Y -K 100000000 -t 4 -p -R "@RG\\tID:S" ${insert_opt} /r/ref.fa -'
    assert Aligner.command(name: 'minibwa', exe: 'minibwa', ref: '/r/ref.fa', index: '/i/ref',
            threads: 4, read_group: '@RG\\tID:S', reads: '-', options: '-I 450,100,900,1') ==
        'minibwa map -Y -t 4 -R "@RG\\tID:S" -I 450,100,900,1 /i/ref -'
}
Check.that('an unknown aligner is refused rather than given a command') {
    try {
        Aligner.command(name: 'bwa', exe: 'bwa', ref: 'r', index: 'r', threads: 1, read_group: 'x', reads: '-')
        assert false
    } catch (IllegalArgumentException e) {
        assert e.message =~ /must be one of/
    }
}

Check.done()
