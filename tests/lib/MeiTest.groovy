// Mei.diffChromShare and mei_max_diff_chrom_share: which samples the mei step leaves out for a
// chimeric library. The share must be genomeqc's (genomeqc_tables chimeric_row), read either from
// its chimeric table or from the samtools stats behind it.

def tmp = File.createTempDir()
def write = { String name, String text -> def f = new File(tmp, name); f.setText(text, 'UTF-8'); f }

Check.that('the threshold: empty, null or false is off; a share is a number') {
    [null, '', '  ', false].each { assert Mei.maxDiffChromShare(it) == null && Mei.checkMaxDiffChromShare(it) == null }
    assert Mei.maxDiffChromShare(0.05) == 0.05d
    assert Mei.maxDiffChromShare('0.05') == 0.05d
    assert Mei.maxDiffChromShare(1) == 1d
    [0.05, '0.05', 1, '1', '5e-2'].each { assert Mei.checkMaxDiffChromShare(it) == null }
}
Check.that('a threshold that is not a share is refused, by its value') {
    assert Mei.checkMaxDiffChromShare('five').contains("'five' is not a number")
    assert Mei.checkMaxDiffChromShare(true).contains('is not a number')
    assert Mei.checkMaxDiffChromShare('-0.1').contains('is not a number')
    assert Mei.checkMaxDiffChromShare(0).contains('must be above 0')
    assert Mei.checkMaxDiffChromShare(5).contains('not a percentage')
}
Check.that('the share comes from the chimeric table when there is one') {
    def t = write('a.chimeric.tsv',
        'sample\treads_mapped\tdiff_chrom_reads\tdiff_chrom_share\tsupplementary\tsupplementary_share\nA\t1000\t84\t0.084000\t32\t0.032000\n')
    assert Mei.diffChromShare(t, new File(tmp, 'none')) == 0.084d
}
Check.that('else from the samtools stats, as genomeqc computes it: twice the pairs over the reads mapped') {
    def s = write('b.stats.txt', '# comment\nCHK\tx\nSN\traw total sequences:\t2000\nSN\treads mapped:\t1000\n' +
        'SN\tpairs on different chromosomes:\t21\nSN\tsupplementary alignments:\t9\n# after\nFFQ\t1\t2\n')
    assert Mei.diffChromShare(new File(tmp, 'none'), s) == 0.042d
    // a table without the column falls back to the stats too
    def t = write('c.chimeric.tsv', 'sample\treads_mapped\nB\t1000\n')
    assert Mei.diffChromShare(t, s) == 0.042d
}
Check.that('no file, or no numbers in it: no share, so the sample is called') {
    assert Mei.diffChromShare(null, null) == null
    assert Mei.diffChromShare(new File(tmp, 'x'), new File(tmp, 'y')) == null
    def s = write('d.stats.txt', 'SN\treads mapped:\t0\nSN\tpairs on different chromosomes:\t5\n')
    assert Mei.diffChromShare(null, s) == null
    def e = write('e.chimeric.tsv', 'sample\tdiff_chrom_share\nE\t.\n')
    assert Mei.diffChromShare(e, null) == null
}
