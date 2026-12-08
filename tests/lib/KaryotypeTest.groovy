// Karyotype decides which of chrX and chrY a sample is genotyped haploid on. Haploid where the
// sample is diploid, its real heterozygotes become 0/0 or 1/1 with no trace; so every doubt
// must come out diploid. And the rule must stay cnv_coverage's: a karyotype read differently
// here than in the sample QC would call a sample one way and flag it another.

def here = new File(getClass().protectionDomain.codeSource.location.toURI()).parentFile
def repo = here.parentFile.parentFile
def num = { String s -> s == '.' ? null : new BigDecimal(s) }
def cases = new File(here, 'fixtures/karyotype_cases.tsv').readLines()
    .findAll { it && !it.startsWith('#') }.drop(1).collect { it.split('\t') as List }

Check.that('the shared cases: fromRatios is cnv_coverage\'s coverage_sex') {
    assert cases.size() >= 20
    cases.each { c -> assert Karyotype.fromRatios(num(c[0]), num(c[1])) == c[2] : c }
}
Check.that('a copy number just inside the tolerance is read, just outside is ambiguous') {
    assert Karyotype.fromRatios(0.625, 0.5) == 'XY'      // X = 1.25
    assert Karyotype.fromRatios(0.6251, 0.5) == 'ambiguous'
    assert Karyotype.fromRatios(0.5, 0.125) == 'X0'      // Y = 0.25
    assert Karyotype.fromRatios(0.5, 0.1251) == 'ambiguous'
}
Check.that('haploid contigs follow the copies: chrX with one X and a Y, chrY with a Y') {
    assert Karyotype.haploidContigs('XY') == ['chrX', 'chrY']
    assert Karyotype.haploidContigs('XYY') == ['chrX', 'chrY']
    assert Karyotype.haploidContigs('XXY') == ['chrY']
    assert Karyotype.haploidContigs('XXYY') == ['chrY']
    ['XX', 'XXX', 'X0', 'ambiguous', 'unknown', '', 'YY', 'male'].each { k -> assert Karyotype.haploidContigs(k) == [] : k }
}

def xy = [chrX_ratio: 0.5, chrY_ratio: 0.5]
def xx = [chrX_ratio: 1.0, chrY_ratio: 0.0]

Check.that('an XY sample the pedigree calls male, or does not know, is haploid on both') {
    ['male', ''].each { sex ->
        def d = Karyotype.decide(xy, sex, [], 'cov_b250q1')
        assert d.haploid_contigs == ['chrX', 'chrY'] && d.reason == 'karyotype' && d.karyotype == 'XY'
        assert d.evidence == 'coverage cov_b250q1'
    }
    assert Karyotype.decide(xy, '', [], 't').pedigree_sex == 'unknown'
}
Check.that('an XX sample is diploid, and that is the karyotype\'s doing') {
    def d = Karyotype.decide(xx, 'female', [], 't')
    assert d.haploid_contigs == [] && d.reason == 'karyotype'
}
Check.that('a pedigree sex that disagrees with the coverage keeps the call diploid, either way') {
    def d = Karyotype.decide(xy, 'female', [], 't')
    assert d.haploid_contigs == [] && d.reason == 'pedigree female, coverage XY'
    d = Karyotype.decide(xx, 'male', [], 't')
    assert d.haploid_contigs == [] && d.reason == 'pedigree male, coverage XX'
    // XXY is male: no disagreement, and only chrY is haploid
    assert Karyotype.decide([chrX_ratio: 1.0, chrY_ratio: 0.5], 'male', [], 't').haploid_contigs == ['chrY']
}
Check.that('no coverage, an ambiguous one and one with a ratio missing are all diploid') {
    assert Karyotype.decide(null, 'male', [], 't') .with { haploid_contigs == [] && reason == 'no coverage' && evidence == 'none' }
    assert Karyotype.decide([chrX_ratio: 0.5, chrY_ratio: 0.3], 'male', [], 't').with { haploid_contigs == [] && reason == 'coverage ambiguous' }
    assert Karyotype.decide([chrX_ratio: 0.5, chrY_ratio: null], 'male', [], 't').with { haploid_contigs == [] && reason == 'coverage unknown' }
    assert Karyotype.decide([chrX_ratio: 0.5], 'male', [], 't').reason == 'coverage unknown'
}
Check.that('a sample QC flag on the sex chromosomes keeps the call diploid; other flags do not') {
    def d = Karyotype.decide(xy, 'male', ['NOT_PARENT', 'X_HET_INCONSISTENT'], 't')
    assert d.haploid_contigs == [] && d.reason == 'sample QC X_HET_INCONSISTENT' && d.qc_flags == ['X_HET_INCONSISTENT']
    assert Karyotype.decide(xy, 'male', ['SEX_AMBIGUOUS'], 't').haploid_contigs == []
    assert Karyotype.decide(xy, 'male', ['NOT_PARENT', 'KARYOTYPE_XYY'], 't').haploid_contigs == ['chrX', 'chrY']
    assert Karyotype.decide(xy, 'male', null, 't').haploid_contigs == ['chrX', 'chrY']
}
Check.that('the decision is the same from the JSON text of a coverage file') {
    def json = '{"sample": "S1", "chrX_ratio": 0.4987, "chrY_ratio": 0.5012, "par": {"build": "GRCh38"}}'
    assert Karyotype.decideFromJson(json, 'male', [], 't').haploid_contigs == ['chrX', 'chrY']
    assert Karyotype.decideFromJson('{"chrX_ratio": null, "chrY_ratio": 0.5}', 'male', [], 't').reason == 'coverage unknown'
}

def dir = File.createTempDir('karyotype', 'test')
def write = { String name, String text -> def f = new File(dir, name); f.text = text; f.path }

Check.that('a record is read back as the contigs it holds') {
    def d = Karyotype.decide(xy, 'male', [], 't')
    assert Karyotype.contigsArg(d) == 'chrX,chrY'
    assert Karyotype.contigsArg(Karyotype.decide(xx, 'female', [], 't')) == ''
    def text = Karyotype.record('S1', d, 'call')
    assert text.endsWith('\n') && text.contains('"sample": "S1"') && text.contains('"made_by": "call"')
    assert Karyotype.recorded(write('s1.json', text), false) == ['chrX', 'chrY']
    assert Karyotype.recorded(write('s2.json', Karyotype.record('S2', Karyotype.decide(xx, 'female', [], 't'), 'call')), false) == []
}
Check.that('no record is a call from before the records: diploid') {
    assert Karyotype.recorded(new File(dir, 'absent.json').path, false) == []
}
Check.that('a stub\'s record only counts in a stub run') {
    def path = write('stub.json', Karyotype.record('S1', Karyotype.decide(xy, 'male', [], 't'), 'call', true))
    assert Karyotype.recorded(path, true) == ['chrX', 'chrY']
    assert Karyotype.recorded(path, false) == []
}
Check.that('a file that is not a record says nothing: null, not diploid') {
    assert Karyotype.recorded(write('bad.json', 'not json'), false) == null
    assert Karyotype.recorded(write('list.json', '[1, 2]'), false) == null
    assert Karyotype.recorded(write('nokey.json', '{"sample": "S1"}'), false) == null
    assert Karyotype.recorded(write('empty.json', ''), false) == null
}
Check.that('a refused re-call: the file alone counts, and what it says is shown when it can be read') {
    assert Karyotype.refusal(new File(dir, 'absent.refused.json').path) == null
    assert Karyotype.refusal(write('r1.json', '{"sample": "S1", "refused": ["2 records only in the old call", "chrX: 10 bases"]}')) ==
        '2 records only in the old call; chrX: 10 bases'
    assert Karyotype.refusal(write('r2.json', '{"sample": "S1"}')) == ''
    assert Karyotype.refusal(write('r3.json', 'not json')) == ''
    assert Karyotype.refusal(write('r4.json', '[1]')) == ''
}
Check.that('a family record lists every member, sorted, with - for none') {
    assert Karyotype.familyRecord([KID: 'chrX,chrY', DAD: 'chrX,chrY', MUM: '', AUNT: null]) ==
        'sample\thaploid_contigs\nAUNT\t-\nDAD\tchrX,chrY\nKID\tchrX,chrY\nMUM\t-\n'
}

// The PAR BED given to postprocess_variants must be cnv_coverage's PARs, which decide the
// ratios the karyotype is read from: 1-based inclusive there, 0-based half-open in a BED.
Check.that('the PAR BED holds cnv_coverage\'s GRCh38 PARs') {
    def bed = new File(repo, 'modules/deepvariant_sample/resources/GRCh38.par.bed').readLines()
        .collect { it.split('\t') as List }.collect { [it[0], it[1] as long, it[2] as long] }
    def source = new File(repo, 'modules/cnv/scripts/cnv_coverage').text
    def block = source.substring(source.indexOf('PAR_GRCH38 = {'), source.indexOf('}\n', source.indexOf('PAR_GRCH38 = {')))
    def expected = []
    (block =~ /"(chr[XY])": \{"PAR1": \[(\d+), (\d+)\], "PAR2": \[(\d+), (\d+)\]\}/).each { m ->
        expected << [m[1], (m[2] as long) - 1, m[3] as long] << [m[1], (m[4] as long) - 1, m[5] as long]
    }
    assert expected.size() == 4
    assert bed == expected
}

dir.deleteDir()
Check.done()
