// SplitLabel names every file of the rare/common split and guards a label against a changed split.

Check.that('an empty or absent label keeps the unlabelled names') {
    [[:], [gnomad_split_label: ''], [gnomad_split_label: null], [gnomad_split_label: false]].each { p ->
        assert SplitLabel.rare(p) == 'rare'
        assert SplitLabel.common(p) == 'common'
        assert SplitLabel.commonGt(p) == 'common_gt'
    }
    assert SplitLabel.rareStem('') == 'rare'
    assert SplitLabel.commonGtStem(null) == 'common_gt'
}
Check.that('a label becomes one name part after the stem') {
    def p = [gnomad_split_label: 'jointAF05']
    assert SplitLabel.rare(p) == 'rare.jointAF05'
    assert SplitLabel.common(p) == 'common.jointAF05'
    assert SplitLabel.commonGt(p) == 'common_gt.jointAF05'
}
Check.that('a label with a dot, a slash or a space is refused') {
    assert SplitLabel.problem('') == null
    assert SplitLabel.problem(null) == null
    assert SplitLabel.problem('jointAF05') == null
    assert SplitLabel.problem('joint_AF-05') == null
    ['joint.05', 'a/b', 'a b', '0.05'].each { bad -> assert SplitLabel.problem(bad)?.contains(bad) }
}
Check.that('nothing recorded, or the same split, lets the run go on') {
    assert SplitLabel.conflict(null, 'AF_joint', '0.05') == null
    def row = [label: 'jointAF05', field: 'AF_joint', threshold: '0.05']
    assert SplitLabel.conflict(row, 'AF_joint', '0.05') == null
    assert SplitLabel.conflict(row, 'AF_joint', '0.050') == null
    assert SplitLabel.conflict(row, 'AF_joint', '5e-2') == null
}
Check.that('another field or threshold under a recorded label is refused, saying which') {
    def row = [label: '', field: 'AF_genomes', threshold: '0.01', recorded: '2026-12-20', cohort: 'C1']
    def why = SplitLabel.conflict(row, 'AF_genomes', '0.05')
    assert why.contains('the unlabelled split') && why.contains('AF_genomes < 0.01') && why.contains('AF_genomes < 0.05')
    assert why.contains('C1') && why.contains('gnomad_split_label')
    assert SplitLabel.conflict(row, 'AF_joint', '0.01')
    assert SplitLabel.conflict([label: 'x', field: 'AF', threshold: 'abc'], 'AF', 'abd')
}
Check.that('the record round-trips, the empty label as a dot') {
    def f = File.createTempFile('splits', '.tsv')
    f.deleteOnExit()
    f.text = SplitLabel.recordHeader() + '\n' +
        SplitLabel.recordLine('', 'AF_genomes', '0.01', '/r/g.bcf', '2026-12-20T10:00:00Z', 'C1') + '\n' +
        SplitLabel.recordLine('jointAF05', 'AF_joint', '0.05', '/r/g2.bcf', '2026-12-21T10:00:00Z', 'C2') + '\n'
    def rows = SplitLabel.readRecord(f)
    assert rows.size() == 2
    assert f.readLines()[1].startsWith('.\tAF_genomes')
    assert SplitLabel.find(rows, '').field == 'AF_genomes'
    assert SplitLabel.find(rows, null).cohort == 'C1'
    assert SplitLabel.find(rows, 'jointAF05').threshold == '0.05'
    assert SplitLabel.find(rows, 'other') == null
    assert SplitLabel.readRecord(new File('/nonexistent/annotation_splits.tsv')) == []
}
