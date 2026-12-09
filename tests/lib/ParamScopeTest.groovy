// ParamScope decides which parameter differences between two cohorts' files are worth a
// warning: one it misses leaves a shared family built two ways in turn; one it invents is a
// warning at every run that people learn to ignore.

def scope = [ref: 'project', gnomad_filter_threshold: 'project', wombat_acmg_ruleset: 'project', mei_label: 'project',
             wombat_config_list: 'project', cohort_name: 'cohort', steps: 'cohort', resources: 'both',
             clean_stale_families: 'run', freq_rebuild: 'run']
def readBy = [ref: [], gnomad_filter_threshold: ['annotation'], wombat_acmg_ruleset: ['wombat'], mei_label: ['mei'],
              wombat_config_list: ['wombat', 'denovo']]
def base = [cohort_name: 'A', steps: ['annotation', 'wombat'], ref: '/ref.fa', gnomad_filter_threshold: '0.01',
            wombat_config_list: ['a.yml', 'b.yml']]
def diff = { Map mine, Map theirs -> ParamScope.disagreements(mine, theirs, scope, readBy) }

Check.that('values are compared by their text, and unset, empty and [] are one') {
    assert ParamScope.normalise(null) == null
    assert ParamScope.normalise('') == null
    assert ParamScope.normalise('  ') == null
    assert ParamScope.normalise([]) == null
    assert ParamScope.normalise(0) == '0'
    assert ParamScope.normalise(0.01) == ParamScope.normalise('0.01')
    assert ParamScope.normalise(['a.yml', 'b.yml']) == '[a.yml, b.yml]'
    assert ParamScope.normalise([b: 1, a: [x: 2]]) == '{a: {x: 2}, b: 1}'
}
Check.that('steps are read from a list or a comma-separated string') {
    assert ParamScope.steps(['wombat', ' mei ']) == ['wombat', 'mei']
    assert ParamScope.steps('wombat, mei,') == ['wombat', 'mei']
    assert ParamScope.steps(null) == []
}
Check.that('two files that agree, or differ on cohort keys only, have no disagreement') {
    assert diff(base, base + [cohort_name: 'B', steps: ['wombat', 'annotation'], resources: [X: [cpus: 2]]]) == []
    assert diff(base, base + [gnomad_filter_threshold: 0.01]) == []
    assert diff(base + [wombat_acmg_ruleset: ''], base) == []
}
Check.that('a project key with two values is one, whichever way round') {
    assert diff(base, base + [gnomad_filter_threshold: '0.001']) ==
        [[key: 'gnomad_filter_threshold', mine: '0.01', theirs: '0.001']]
    assert diff(base, base + [wombat_config_list: ['a.yml']]) ==
        [[key: 'wombat_config_list', mine: '[a.yml, b.yml]', theirs: '[a.yml]']]
    assert diff(base, base + [ref: '/other.fa'])*.key == ['ref']
}
Check.that('a key only one file sets is one: the other may not be on the default') {
    assert diff(base + [wombat_acmg_ruleset: 'acmg-svi-2024.1'], base) ==
        [[key: 'wombat_acmg_ruleset', mine: 'acmg-svi-2024.1', theirs: null]]
    assert diff(base, base + [wombat_acmg_ruleset: 'acmg-svi-2024.1']) ==
        [[key: 'wombat_acmg_ruleset', mine: null, theirs: 'acmg-svi-2024.1']]
}
Check.that('a key of a step the two cohorts do not both list is not one') {
    def withMei = base + [steps: ['annotation', 'wombat', 'mei'], mei_label: 'megane111']
    assert diff(withMei, base) == []
    assert diff(base, withMei) == []
    assert diff(withMei, withMei + [mei_label: 'other'])*.key == ['mei_label']
    // gnomad_filter_threshold is read by annotation: a cohort that never annotates has no say
    assert diff(base + [steps: ['wombat']], base + [gnomad_filter_threshold: '0.5']) == []
    // a key read whatever the steps always counts
    assert diff(base + [steps: ['freq']], base + [ref: '/other.fa', steps: ['wombat']])*.key == ['ref']
}
Check.that('several disagreements come sorted by key') {
    assert diff(base, base + [ref: '/other.fa', gnomad_filter_threshold: '1'])*.key == ['gnomad_filter_threshold', 'ref']
}
Check.that('the run flags a file sets are found, an empty one is not set') {
    assert ParamScope.runFlags(base, scope) == []
    assert ParamScope.runFlags(base + [freq_rebuild: true, clean_stale_families: false], scope) ==
        ['clean_stale_families', 'freq_rebuild']
    assert ParamScope.runFlags(base + [freq_rebuild: ''], scope) == []
    assert ParamScope.runFlags(null, scope) == []
}
Check.that('a disagreement is worded with both sides') {
    assert ParamScope.describe([key: 'k', mine: '1', theirs: '2']) == 'k (here 1, there 2)'
    assert ParamScope.describe([key: 'k', mine: null, theirs: '2']) == 'k (not set here, there 2)'
    assert ParamScope.describe([key: 'k', mine: '1', theirs: null]) == 'k (here 1, not set there)'
}
Check.that('the generated index knows the scopes the checks rely on') {
    assert ParamIndex.SCOPE.wombat_acmg_ruleset == 'project'
    assert ParamIndex.SCOPE.steps == 'cohort'
    assert ParamIndex.SCOPE.resources == 'both'
    assert ParamIndex.SCOPE.clean_stale_families == 'run'
    assert ParamIndex.STEPS.wombat_acmg_ruleset == ['wombat']
    assert ParamIndex.STEPS.ref_name == []
    assert ParamIndex.SCOPE.keySet() == ParamIndex.STEPS.keySet()
}
