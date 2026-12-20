// StaleFamily is the only code that decides what --clean_stale_families deletes.

def all_steps = ['alignment', 'deepvariant_sample', 'deepvariant_family']

Check.that('family outputs are the joint call, annotation and wombat files, under the family dir') {
    def paths = StaleFamily.familyOutputs('/d', 'FAM1', 'vep115', ['dnm.yaml', 'rare.yml'], false)
    assert paths.every { it.startsWith('/d/families/1/M/FAM1/') }
    assert '/d/families/1/M/FAM1/vcfs/FAM1.norm.bcf' in paths
    assert '/d/families/1/M/FAM1/FAM1.pedigree.tsv' in paths
    assert '/d/families/1/M/FAM1/wombat/inputs/FAM1.rare.vep115.annotated.dnm.inputs.tsv' in paths
    assert '/d/families/1/M/FAM1/vcfs/FAM1.rare.vep115.annotated.bcf' in paths
    assert '/d/families/1/M/FAM1/wombat/FAM1.rare.vep115.annotated.dnm.tsv' in paths
    assert '/d/families/1/M/FAM1/wombat/FAM1.rare.vep115.annotated.rare.tsv' in paths
    assert paths.size() == paths.toSet().size()
}
Check.that('family outputs never reach the groups that heal themselves') {
    def paths = StaleFamily.familyOutputs('/d', 'FAM1', 'vep115', ['rare.yaml'], true)
    assert !paths.any { it.contains('/ancestry/') || it.contains('/roh/') || it.contains('/str/') || it.contains('/extractor/') || it.contains('.dnm.') }
}
Check.that('wisecondorx files only when the step is in play') {
    assert !StaleFamily.familyOutputs('/d', 'FAM1', 'v', [], false).any { it.contains('wisecondorx') }
    assert StaleFamily.familyOutputs('/d', 'FAM1', 'v', [], true).count { it.contains('wisecondorx') } == 2
}
Check.that('cohort outputs are grouped by the steps that rebuild them') {
    def groups = StaleFamily.cohortOutputs('/d', 'C', 'v', ['dnm.yaml'], true)
    assert groups*.steps == [['annotation', 'snvs_cohort'], ['annotation', 'wombat', 'wombat_cohort'], ['wisecondorx']]
    assert groups[0].paths == ['/d/cohorts/C/vcfs/C.common_gt.bcf', '/d/cohorts/C/vcfs/C.common_gt.bcf.csi']
    assert groups[1].paths == ['/d/cohorts/C/wombat/C.rare.v.annotated.dnm.results.tsv',
                               '/d/cohorts/C/wombat/C.rare.v.annotated.dnm.results.parquet']
    assert groups[2].paths == ['/d/cohorts/C/svs/wisecondorx/C_aberrations.bed',
                               '/d/cohorts/C/svs/wisecondorx/C_aberrations.parquet']
    assert StaleFamily.cohortOutputs('/d', 'C', 'v', [], false)*.steps == [['annotation', 'snvs_cohort']]
}
Check.that('the wisecondorx cohort merge waits on its own step, not on snvs_cohort') {
    def groups = StaleFamily.cohortOutputs('/d', 'C', 'v', [], true)
    def owner = groups.find { g -> g.paths.any { it.contains('/svs/wisecondorx/') } }
    assert owner.steps == ['wisecondorx']
    assert !groups.find { g -> 'snvs_cohort' in g.steps }.paths.any { it.contains('wisecondorx') }
}
Check.that('the ancestry, roh and expansionhunter cohort files are never deleted') {
    def paths = StaleFamily.cohortOutputs('/d', 'C', 'v', ['dnm.yaml'], true).collectMany { it.paths }
    assert !paths.any { it.contains('/ancestry/') || it.contains('/roh/') || it.contains('/str/') }
}
Check.that('a member with a CRAM only needs calling') {
    def r = StaleFamily.recovery(['KID'], ['KID'] as Set, [] as Set, [:], all_steps - 'alignment')
    assert r.recoverable && r.needs_alignment == []
}
Check.that('a member with resolvable input needs alignment, and the step') {
    assert StaleFamily.recovery(['KID'], [] as Set, ['KID'] as Set, [:], all_steps).recoverable
    def r = StaleFamily.recovery(['KID'], [] as Set, ['KID'] as Set, [:], all_steps - 'alignment')
    assert !r.recoverable && r.needs_alignment == ['KID']
    assert r.reasons.any { it.contains('alignment step was not requested') }
}
Check.that('a member with no input data is never recoverable') {
    def r = StaleFamily.recovery(['KID'], [] as Set, [] as Set, [:], all_steps)
    assert !r.recoverable && r.reasons == ['no input data on disk for KID']
}
Check.that('an unindexed input CRAM is named as such') {
    def r = StaleFamily.recovery(['KID'], [] as Set, [] as Set, [KID: [path: '/in/KID.cram']], all_steps)
    assert !r.recoverable && r.reasons[0].contains("unindexed for KID: /in/KID.cram")
}
Check.that('a family cannot be re-called without both deepvariant steps') {
    ['deepvariant_family', 'deepvariant_sample'].each { step ->
        def r = StaleFamily.recovery(['KID'], ['KID'] as Set, [] as Set, [:], all_steps - step)
        assert !r.recoverable && r.reasons.any { it.contains(step) }
    }
    assert !StaleFamily.recovery([], [] as Set, [] as Set, [:], null).recoverable
}
Check.that('a family that needs no new gVCF needs only deepvariant_family') {
    // Its missing members all have a gVCF, or it only holds a sample it should not
    def r = StaleFamily.recovery([], [] as Set, [] as Set, [:], ['deepvariant_family'])
    assert r.recoverable && r.needs_alignment == []
    assert !StaleFamily.recovery([], [] as Set, [] as Set, [:], ['deepvariant_sample']).recoverable
}

def gvcfs = { Collection have -> { String barcode -> barcode in have } }

Check.that('a call that holds every member, and nothing else, has not drifted') {
    assert StaleFamily.drift(['KID', 'DAD', 'MUM'], ['MUM', 'KID', 'DAD'], gvcfs([])) == null
    assert StaleFamily.drift(['KID'], null, gvcfs(['KID'])) == null
    assert StaleFamily.drift([], [], gvcfs([])) == null
}
Check.that('a member added with no gVCF is missing, and needs calling') {
    def d = StaleFamily.drift(['KID', 'DAD', 'SIB'], ['KID', 'DAD'], gvcfs(['KID', 'DAD']))
    assert d == [members: 3, missing: ['SIB'], without_gvcf: ['SIB'], extra: []]
}
Check.that('a member added who already had a gVCF is missing, and needs no calling') {
    def d = StaleFamily.drift(['KID', 'DAD', 'SIB'], ['KID', 'DAD'], gvcfs(['KID', 'DAD', 'SIB']))
    assert d.missing == ['SIB'] && d.without_gvcf == [] && d.extra == []
}
Check.that('a member removed from the family is extra') {
    def d = StaleFamily.drift(['KID', 'DAD'], ['KID', 'DAD', 'OLD'], gvcfs(['KID', 'DAD', 'OLD']))
    assert d == [members: 2, missing: [], without_gvcf: [], extra: ['OLD']]
}
Check.that('a member replaced by another sample is both') {
    def d = StaleFamily.drift(['KID', 'NEW', 'MUM'], ['KID', 'OLD', 'MUM'], gvcfs(['KID', 'NEW', 'OLD', 'MUM']))
    assert d.missing == ['NEW'] && d.extra == ['OLD'] && d.without_gvcf == []
}
Check.that('a member in the call whose gVCF has gone since has not drifted') {
    assert StaleFamily.drift(['KID', 'DAD'], ['KID', 'DAD'], gvcfs(['KID'])) == null
}
Check.that('an unreadable header falls back to the members with no gVCF') {
    def d = StaleFamily.drift(['KID', 'SIB', 'DAD'], null, gvcfs(['KID']))
    assert d == [members: 3, missing: ['DAD', 'SIB'], without_gvcf: ['DAD', 'SIB'], extra: []]
}
Check.that('the summary line names each kind of drift') {
    assert StaleFamily.describe([members: 3, missing: ['SIB'], without_gvcf: ['SIB'], extra: []]) ==
        '1 of 3 members have no gVCF (SIB)'
    assert StaleFamily.describe([members: 3, missing: ['NEW'], without_gvcf: [], extra: ['OLD']]) ==
        'the call lacks NEW, which has a gVCF; the call holds OLD, no longer in this family in the pedigree'
    assert StaleFamily.describe([members: 4, missing: ['A', 'B'], without_gvcf: ['B'], extra: []]) ==
        '1 of 4 members have no gVCF (B); the call lacks A, which has a gVCF'
}
Check.that('config names drop their YAML suffix and empties') {
    assert StaleFamily.configNames(['a.yaml', 'b.yml', 'c', null, '']) == ['a', 'b', 'c']
    assert StaleFamily.configNames(null) == []
}

Check.that('the state record lists stale families by ID, capped, and null where the run did not look') {
    def drift = [FAM2: [members: 3], FAM1: [members: 2]]
    def r = StaleFamily.stateRecord(drift, null)
    assert r == [pedigree: [count: 2, families: ['FAM1', 'FAM2']], ploidy: null]
    def ploidy = (1..5).collectEntries { ["P${it}".toString(), [ploidy: 'x']] }
    def capped = StaleFamily.stateRecord([:], ploidy, 3)
    assert capped.pedigree == [count: 0, families: []]
    assert capped.ploidy == [count: 5, families: ['P1', 'P2', 'P3'], truncated: true]
    assert StaleFamily.stateRecord(null, [:]).ploidy == [count: 0, families: []]
}

Check.done()
Check.that('a split label reaches every rare and common file, and only those') {
    def plain = StaleFamily.familyOutputs('/d', 'FAM1', 'v', ['dnm.yaml'], false)
    def labelled = StaleFamily.familyOutputs('/d', 'FAM1', 'v', ['dnm.yaml'], false, 'jointAF05')
    assert labelled.size() == plain.size()
    assert '/d/families/1/M/FAM1/vcfs/FAM1.rare.jointAF05.vcf.gz' in labelled
    assert '/d/families/1/M/FAM1/vcfs/FAM1.common.jointAF05.bcf' in labelled
    assert '/d/families/1/M/FAM1/vcfs/FAM1.common_gt.jointAF05.bcf.csi' in labelled
    assert '/d/families/1/M/FAM1/vcfs/FAM1.rare.jointAF05.v.annotated.bcf' in labelled
    assert '/d/families/1/M/FAM1/wombat/FAM1.rare.jointAF05.v.annotated.dnm.tsv' in labelled
    assert '/d/families/1/M/FAM1/vcfs/FAM1.norm.bcf' in labelled
    assert !labelled.any { it.endsWith('/FAM1.rare.vcf.gz') || it.endsWith('/FAM1.common_gt.bcf') }
    def groups = StaleFamily.cohortOutputs('/d', 'C', 'v', ['dnm.yaml'], false, 'jointAF05')
    assert groups[0].paths == ['/d/cohorts/C/vcfs/C.common_gt.jointAF05.bcf', '/d/cohorts/C/vcfs/C.common_gt.jointAF05.bcf.csi']
    assert groups[1].paths[0] == '/d/cohorts/C/wombat/C.rare.jointAF05.v.annotated.dnm.results.tsv'
}
