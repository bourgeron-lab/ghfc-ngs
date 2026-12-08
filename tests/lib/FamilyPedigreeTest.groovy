// FamilyPedigree decides when a family's own pedigree file is out of date, and what pywombat is
// given: a difference it misses leaves a family analysed with the wrong parents for good; one it
// invents rewrites every family's file, and reruns every family's wombat tables, every run.

def cohort = [
    'FAM1\tKID\tDAD\tMUM\t1\t2',
    'FAM1\tDAD\t0\t0\t1\t1',
    'FAM1\tMUM\t0\t0\t2\t1',
    'FAM2\tSOLO\t0\t0\t2.0\t2',
]

Check.that('rows are grouped by family, normalised and sorted by sample') {
    def rows = FamilyPedigree.rowsByFamily(cohort)
    assert rows.keySet() == ['FAM1', 'FAM2'] as Set
    assert rows.FAM1 == [
        ['FAM1', 'DAD', '0', '0', '1', '1'],
        ['FAM1', 'KID', 'DAD', 'MUM', '1', '2'],
        ['FAM1', 'MUM', '0', '0', '2', '1'],
    ]
    assert rows.FAM2 == [['FAM2', 'SOLO', '0', '0', '2', '2']]
}
Check.that('a file whose rows are only reordered, or written differently, is the same pedigree') {
    def other = ['FID\tIID\tPAT\tMAT\tSEX\tPHENO', '# note', 'FAM1\tMUM\t-9\t.\t2.0\t1', '',
                 'FAM1\tKID\tDAD\tMUM\t1.00\t2 ', 'FAM1\tDAD\t\t0\t1\t1', 'FAM1\tDAD\t0\t0\t1\t1']
    assert FamilyPedigree.rowsByFamily(other).FAM1 == FamilyPedigree.rowsByFamily(cohort).FAM1
}
Check.that('an edit of a parent, a sex or a phenotype is a difference') {
    def base = FamilyPedigree.rowsByFamily(cohort).FAM1
    ['FAM1\tKID\tDAD\t0\t1\t2', 'FAM1\tKID\tDAD\tMUM\t2\t2', 'FAM1\tKID\tDAD\tMUM\t1\t1'].each { edit ->
        def edited = FamilyPedigree.rowsByFamily([edit] + cohort.drop(1)).FAM1
        assert edited != base
    }
}
Check.that('a short row, or a member with two different rows, is refused') {
    [['FAM1\tA\t0\t0\t1'], ['FAM1\tA\t0\t0\t1\t1', 'FAM1\tA\t0\t0\t2\t1']].each { lines ->
        try {
            FamilyPedigree.rowsByFamily(lines)
            assert false, "accepted ${lines}"
        } catch (IllegalArgumentException ignored) {
        }
    }
}

def dir = File.createTempDir()
def write = { String name, List<String> lines ->
    def f = new File(dir, name)
    f.text = lines.collect { it + '\n' }.join('')
    f.path
}

Check.that('a family file is read as its own family\'s rows, header or not') {
    assert FamilyPedigree.onDisk(write('a.tsv', cohort.take(3)), 'FAM1') == FamilyPedigree.rowsByFamily(cohort).FAM1
    assert FamilyPedigree.onDisk(write('b.tsv', ['FID\tIID\tPAT\tMAT\tSEX\tPHENO'] + cohort.take(3)), 'FAM1') ==
        FamilyPedigree.rowsByFamily(cohort).FAM1
}
Check.that('a family file that cannot be read as the family\'s pedigree is null') {
    assert FamilyPedigree.onDisk(new File(dir, 'absent.tsv').path, 'FAM1') == null
    assert FamilyPedigree.onDisk(write('empty.tsv', []), 'FAM1') == null
    assert FamilyPedigree.onDisk(write('short.tsv', ['FAM1\tKID\tDAD\tMUM\t1']), 'FAM1') == null
    assert FamilyPedigree.onDisk(write('other.tsv', cohort), 'FAM1') == null
    assert FamilyPedigree.onDisk(write('wrong.tsv', cohort.drop(3)), 'FAM1') == null
}
Check.that('describe says what each member gained, lost or changed') {
    def before = FamilyPedigree.rowsByFamily([
        'F\tA\t0\t0\t1\t1', 'F\tB\tX\tY\t2\t1', 'F\tGONE\t0\t0\t1\t1', 'F\tSAME\t0\t0\t2\t1']).F
    def after = FamilyPedigree.rowsByFamily([
        'F\tA\t0\t0\t1\t2', 'F\tB\tX\t0\t1\t1', 'F\tNEW\t0\t0\t1\t1', 'F\tSAME\t0\t0\t2\t1']).F
    assert FamilyPedigree.describe(before, after) == [
        'A: phenotype 1 -> 2',
        'B: mother Y -> 0, sex 2 -> 1',
        'GONE: removed',
        'NEW: added',
    ]
    assert FamilyPedigree.describe(after, after) == []
}
Check.that('pywombat gets a header it reads by name, then the rows without phenotype, sex as 1 or 2') {
    assert FamilyPedigree.wombatPedigree(FamilyPedigree.rowsByFamily(cohort).FAM2) ==
        'FID\tsample_id\tfather_id\tmother_id\tsex\nFAM2\tSOLO\t0\t0\t2\n'
    assert FamilyPedigree.wombatPedigree(FamilyPedigree.rowsByFamily(cohort).FAM1).readLines()[1] == 'FAM1\tDAD\t0\t0\t1'
}
Check.that('the wombat snapshot ignores the phenotype, so a phenotype edit rebuilds no table') {
    def rows = FamilyPedigree.rowsByFamily(cohort).FAM1
    def edited = FamilyPedigree.rowsByFamily(['FAM1\tKID\tDAD\tMUM\t1\t1'] + cohort.drop(1)).FAM1
    assert FamilyPedigree.withoutPhenotype(rows) == FamilyPedigree.withoutPhenotype(edited)
}
Check.that('the wombat snapshot without a ruleset is the one tables already have, so setting none rebuilds nothing') {
    def rows = FamilyPedigree.rowsByFamily(cohort).FAM1
    def before = InputsSnapshot.render([step: 'wombat', family: 'FAM1'], FamilyPedigree.withoutPhenotype(rows))
    assert FamilyPedigree.wombatSnapshot('FAM1', rows) == before
    assert FamilyPedigree.wombatSnapshot('FAM1', rows, null) == before
    assert FamilyPedigree.wombatSnapshot('FAM1', rows, '') == before
    assert FamilyPedigree.wombatSnapshot('FAM1', rows, '  ') == before
    assert before == '#inputs\tv1\n#step\twombat\n#family\tFAM1\nFAM1\tDAD\t0\t0\t1\nFAM1\tKID\tDAD\tMUM\t1\nFAM1\tMUM\t0\t0\t2\n'
}
Check.that('setting, changing or removing the ACMG ruleset makes another wombat snapshot, so the tables are rebuilt') {
    def rows = FamilyPedigree.rowsByFamily(cohort).FAM1
    def none = FamilyPedigree.wombatSnapshot('FAM1', rows)
    def set = FamilyPedigree.wombatSnapshot('FAM1', rows, 'acmg-svi-2024.1')
    assert set != none
    assert set.readLines()[0..3] == ['#inputs\tv1', '#step\twombat', '#family\tFAM1', '#acmg_ruleset\tacmg-svi-2024.1']
    assert set.readLines().drop(4) == none.readLines().drop(3)
    assert FamilyPedigree.wombatSnapshot('FAM1', rows, 'acmg-svi-2025.1') != set
    assert FamilyPedigree.wombatSnapshot('FAM1', rows, ' acmg-svi-2024.1 ') == set
}
Check.that('a table with a snapshot is current when the snapshot is this run\'s, whatever the family file says') {
    assert FamilyPedigree.wombatTableCurrent(true, true, false)
    assert FamilyPedigree.wombatTableCurrent(true, true, false, 'acmg-svi-2024.1')
    assert !FamilyPedigree.wombatTableCurrent(true, false, true)
    assert !FamilyPedigree.wombatTableCurrent(true, false, true, 'acmg-svi-2024.1')
}
Check.that('a table from before the snapshots is current by the family file, and never for a run that sets a ruleset') {
    assert FamilyPedigree.wombatTableCurrent(false, false, true)
    assert FamilyPedigree.wombatTableCurrent(false, false, true, '')
    assert FamilyPedigree.wombatTableCurrent(false, false, true, ' ')
    assert !FamilyPedigree.wombatTableCurrent(false, false, false)
    assert !FamilyPedigree.wombatTableCurrent(false, false, true, 'acmg-svi-2024.1')
}

// roh and mei only read who the parents are. A parent edit their snapshot misses leaves a kinship,
// an expected inbreeding or a transmission read against the wrong parents; a sex or phenotype
// edit it takes in redoes the family, and for roh its UPD analysis, for nothing.

Check.that('the parentage keeps the parents and drops the sex, the phenotype and the dummies\' own rows') {
    def rows = FamilyPedigree.rowsByFamily([
        'FAM4\tTWIN\tDUMMY_TWIN_F\tDUMMY_TWIN_M\t1\t2', 'FAM4\tDUMMY_TWIN_F\t0\t0\t1\t0', 'FAM4\tDUMMY_TWIN_M\t0\t0\t2\t0',
    ]).FAM4
    assert FamilyPedigree.parentage(rows) == [['FAM4', 'TWIN', 'DUMMY_TWIN_F', 'DUMMY_TWIN_M']]
}
Check.that('a sex or phenotype edit keeps the parentage, a parent edit does not') {
    def base = FamilyPedigree.parentage(FamilyPedigree.rowsByFamily(cohort).FAM1)
    ['FAM1\tKID\tDAD\tMUM\t2\t2', 'FAM1\tKID\tDAD\tMUM\t1\t1'].each { edit ->
        assert FamilyPedigree.parentage(FamilyPedigree.rowsByFamily([edit] + cohort.drop(1)).FAM1) == base
    }
    assert FamilyPedigree.parentage(FamilyPedigree.rowsByFamily(['FAM1\tKID\t0\tMUM\t1\t2'] + cohort.drop(1)).FAM1) != base
}

// A ROH table from before the snapshots names the parents it was built from. Read wrongly one
// way, an edited family keeps its old table; the other way, every family of every cohort is
// called again, and its UPD analysis with it.

def froh = { List<List<String>> members ->
    ['IID\tregion\tfroh_1.5mb\tupd_candidate_chrom\tfather\tmother\tparents_kinship\texpected_f'] +
        members.collect { m -> "${m[0]}\tEUR\t0.001\t.\t${m[1]}\t${m[2]}\t.\t.".toString() }
}
def fam1 = FamilyPedigree.parentage(FamilyPedigree.rowsByFamily(cohort).FAM1)

Check.that('a ROH table with the pedigree\'s parents was built from it, unknown parents written as . or 0') {
    assert FamilyPedigree.frohBuiltFrom(froh([['KID', 'DAD', 'MUM'], ['DAD', '.', '.'], ['MUM', '.', '.']]), fam1)
    assert FamilyPedigree.frohBuiltFrom(froh([['KID', 'DAD', 'MUM'], ['DAD', '0', 'NA'], ['MUM', '-9', '']]), fam1)
}
Check.that('a member with no panel genotypes is not in the table, and does not count') {
    assert FamilyPedigree.frohBuiltFrom(froh([['KID', 'DAD', 'MUM'], ['MUM', '.', '.']]), fam1)
}
Check.that('another parent, a parent gained or lost, or a sample that is no member is not the same') {
    assert !FamilyPedigree.frohBuiltFrom(froh([['KID', 'OTHER', 'MUM'], ['DAD', '.', '.'], ['MUM', '.', '.']]), fam1)
    assert !FamilyPedigree.frohBuiltFrom(froh([['KID', '.', 'MUM'], ['DAD', '.', '.'], ['MUM', '.', '.']]), fam1)
    assert !FamilyPedigree.frohBuiltFrom(froh([['KID', 'DAD', 'MUM'], ['DAD', 'GRANDPA', '.'], ['MUM', '.', '.']]), fam1)
    assert !FamilyPedigree.frohBuiltFrom(froh([['KID', 'DAD', 'MUM'], ['STRANGER', '.', '.']]), fam1)
}
Check.that('a table with no parent columns, no row or a short row says nothing, so the family is called again') {
    assert !FamilyPedigree.frohBuiltFrom([], fam1)
    assert !FamilyPedigree.frohBuiltFrom(['IID\tregion\tfroh_1.5mb', 'KID\tEUR\t0.001'], fam1)
    assert !FamilyPedigree.frohBuiltFrom(froh([]), fam1)
    assert !FamilyPedigree.frohBuiltFrom(froh([['KID', 'DAD', 'MUM']]) + ['DAD\tEUR'], fam1)
}

dir.deleteDir()

// The other cohorts of a data directory: a family this cohort lists that another lists with
// other rows is held rather than overwritten (main.nf, pedigree_conflicts). A difference missed
// lets two cohorts rewrite one family's outputs in turn; one invented holds a family for nothing.

def mine = FamilyPedigree.rowsByFamily([
    'FAM01\tKID\t0\tMUM\t1\t2', 'FAM01\tDAD\t0\t0\t1\t1', 'FAM01\tMUM\t0\t0\t2\t1',
    'FAM02\tSOLO\t0\t0\t2\t2',
    'FAM03\tALONE\t0\t0\t1\t2',
    'FAM04\tTWIN\tDUMMY_TWIN_F\tDUMMY_TWIN_M\t1\t2', 'FAM04\tDUMMY_TWIN_F\t0\t0\t1\t0', 'FAM04\tDUMMY_TWIN_M\t0\t0\t2\t0',
])

Check.that('a family another cohort lists with other parents, sex or members is a conflict, worded this cohort -> the other') {
    def others = [
        OTHER: FamilyPedigree.rowsByFamily([
            'FAM01\tKID\tDAD\tMUM\t1\t2', 'FAM01\tDAD\t0\t0\t1\t1', 'FAM01\tMUM\t0\t0\t2\t1',
            'FAM02\tSOLO\t0\t0\t1\t2']),
        ALSO: FamilyPedigree.rowsByFamily([
            'FAM01\tKID\t0\tMUM\t1\t2', 'FAM01\tMUM\t0\t0\t2\t1']),
    ]
    def found = FamilyPedigree.conflicts(mine, others)
    assert found == [
        [family: 'FAM01', cohorts: ['ALSO', 'OTHER'],
         changes: [ALSO: ['DAD: removed'], OTHER: ['KID: father 0 -> DAD']]],
        [family: 'FAM02', cohorts: ['OTHER'], changes: [OTHER: ['SOLO: sex 2 -> 1']]],
    ]
    assert FamilyPedigree.describeConflict(found[0]) == ['FAM01 differs from ALSO: DAD: removed',
                                                         'FAM01 differs from OTHER: KID: father 0 -> DAD']
}
Check.that('a phenotype, the row order or the way a row is written is not a conflict') {
    def others = [OTHER: FamilyPedigree.rowsByFamily([
        'FID\tIID\tPAT\tMAT\tSEX\tPHENO',
        'FAM01\tMUM\t-9\t.\t2.0\t2', 'FAM01\tKID\t0\tMUM\t1\t1', 'FAM01\tDAD\t\t0\t1\t1',
        'FAM03\tALONE\t0\t0\t1\t1'])]
    assert FamilyPedigree.conflicts(mine, others) == []
}
Check.that('dummies count: a family whose dummy parents another cohort lacks or names otherwise is a conflict') {
    def others = [
        BARE: FamilyPedigree.rowsByFamily(['FAM04\tTWIN\t0\t0\t1\t2']),
        RENAMED: FamilyPedigree.rowsByFamily([
            'FAM04\tTWIN\tDUMMY_TWIN_F\tDUMMY_TWIN_MOTHER\t1\t2', 'FAM04\tDUMMY_TWIN_F\t0\t0\t1\t0',
            'FAM04\tDUMMY_TWIN_MOTHER\t0\t0\t2\t0']),
    ]
    assert FamilyPedigree.conflicts(mine, others) == [
        [family: 'FAM04', cohorts: ['BARE', 'RENAMED'],
         changes: [BARE: ['DUMMY_TWIN_F: removed', 'DUMMY_TWIN_M: removed', 'TWIN: father DUMMY_TWIN_F -> 0, mother DUMMY_TWIN_M -> 0'],
                   RENAMED: ['DUMMY_TWIN_M: removed', 'DUMMY_TWIN_MOTHER: added', 'TWIN: mother DUMMY_TWIN_M -> DUMMY_TWIN_MOTHER']]],
    ]
}
Check.that('a family no other cohort lists, or no other cohort at all, is no conflict') {
    assert FamilyPedigree.conflicts(mine, [:]) == []
    assert FamilyPedigree.conflicts(mine, [OTHER: FamilyPedigree.rowsByFamily(['FAM99\tX\t0\t0\t1\t1'])]) == []
}

Check.that('a sample another cohort lists under another family ID is an alias; a shared dummy is not') {
    def others = [
        OTHER: FamilyPedigree.rowsByFamily([
            'FAM99\tKID\tDAD\tMUM\t1\t2', 'FAM99\tDAD\t0\t0\t1\t1', 'FAM99\tMUM\t0\t0\t2\t1',
            'FAM98\tSOLO\t0\t0\t2\t2',
            'FAM97\tOTHERTWIN\tDUMMY_TWIN_F\tDUMMY_TWIN_M\t1\t2', 'FAM97\tDUMMY_TWIN_F\t0\t0\t1\t0', 'FAM97\tDUMMY_TWIN_M\t0\t0\t2\t0',
            'FAM03\tALONE\t0\t0\t1\t2']),
        ALSO: FamilyPedigree.rowsByFamily(['FAM01\tKID\t0\tMUM\t1\t2', 'X\tMUM\t0\t0\t2\t1']),
    ]
    assert FamilyPedigree.aliases(mine, others) == [
        [family: 'FAM01', cohort: 'ALSO', as: 'X', samples: ['MUM']],
        [family: 'FAM01', cohort: 'OTHER', as: 'FAM99', samples: ['DAD', 'KID', 'MUM']],
        [family: 'FAM02', cohort: 'OTHER', as: 'FAM98', samples: ['SOLO']],
    ]
}

def data = File.createTempDir()
def cohortFile = { String name, List<String> lines ->
    def d = new File(data, "cohorts/${name}")
    d.mkdirs()
    def f = new File(d, "${name}.pedigree.tsv")
    f.text = lines.collect { it + '\n' }.join('')
    f.path
}

Check.that('the other cohorts are every cohorts/<NAME>/<NAME>.pedigree.tsv but this one and hidden ones; one that cannot be read is reported') {
    def own = cohortFile('MINE', ['FAM01\tKID\t0\t0\t1\t2'])
    cohortFile('OTHER', ['FAM01\tKID\tDAD\t0\t1\t2'])
    cohortFile('.hidden', ['FAM01\tKID\tX\t0\t1\t2'])
    cohortFile('BROKEN', ['FAM01\tKID\t0\t0\t1'])
    new File(data, 'cohorts/EMPTYDIR').mkdirs()
    new File(data, 'cohorts/WRONGNAME').mkdirs()
    new File(data, 'cohorts/WRONGNAME/other.pedigree.tsv').text = 'FAM01\tKID\tY\t0\t1\t2\n'
    def found = FamilyPedigree.otherCohorts(data.path, 'MINE', own)
    assert found.rows.keySet() as List == ['OTHER']
    assert found.rows.OTHER.FAM01 == [['FAM01', 'KID', 'DAD', '0', '1', '2']]
    assert found.unreadable.keySet() as List == ['BROKEN']
    assert found.unreadable.BROKEN.contains('5 columns instead of 6')
}
Check.that('a pedigree kept in another cohort\'s directory is not compared with itself') {
    def borrowed = new File(data, 'cohorts/OTHER/OTHER.pedigree.tsv').path
    assert !('OTHER' in FamilyPedigree.otherCohorts(data.path, 'ELSEWHERE', borrowed).rows.keySet())
    assert FamilyPedigree.otherCohorts(new File(data, 'absent').path, 'MINE').rows == [:]
}

data.deleteDir()

Check.done()
