// The startup check of a cohort's resources: block. A mistake it lets through surfaces hours
// into a run, or never.

def root = new File(getClass().protectionDomain.codeSource.location.path).parentFile.parentFile.parentFile
def known = ResourceOverrides.processNames(root)
def ceilings = [memory: '500.GB', cpus: 96, time: '48.h']
def check = { Map resources -> ResourceOverrides.check(resources, known, ceilings) }

Check.that('processNames finds the modules and the include aliases') {
    assert known.names.PYWOMBAT == 'PYWOMBAT'
    assert known.names.ROH_CALL == 'ROH_CALL'
    assert known.aliases.values().every { it in known.names.keySet() }
}
Check.that('threads: a whole number, only for a process whose tool takes task.ext.sized.threads') {
    assert 'GLNEXUS_FAMILY' in known.threaded
    assert !('PYWOMBAT' in known.threaded)
    assert check([GLNEXUS_FAMILY: [cpus: 2, threads: 4]]) == [errors: [], warnings: []]
    assert check([GLNEXUS_FAMILY: [families: ['FAM*': [threads: 8]]]]).errors == []
    assert check([GLNEXUS_FAMILY: [threads: 1.5]]).errors[0].contains('.threads: expected a whole number of threads')
    assert check([PYWOMBAT: [threads: 8]]).errors[0].contains('threads changes nothing for PYWOMBAT')
    assert check(['ANCESTRY_.*': [threads: 2]]).errors == []
}
Check.that('DeepVariant: threads set the make_examples shards and postprocess --cpus; call_variants takes none') {
    assert 'MAKE_EXAMPLES' in known.threaded && 'POSTPROCESS_VARIANTS' in known.threaded
    assert !('CALL_VARIANTS' in known.threaded)
    assert check([MAKE_EXAMPLES: [cpus: 95, threads: 96, samples: ['IP*': [threads: 48]]]]).errors == []
    assert check([MAKE_EXAMPLES_SEX: [threads: 4]]).errors == []
    assert check([CALL_VARIANTS: [threads: 8]]).errors[0].contains('threads changes nothing for CALL_VARIANTS')
}
Check.that('every module takes its thread count from task.ext.sized.threads, never task.cpus') {
    def direct = []
    new File(root, 'modules').eachFileRecurse { f -> if (f.name.endsWith('.nf') && f.text.contains('task.cpus')) direct << f.name }
    assert direct == []
}
Check.that('nothing to check is fine') {
    assert check(null) == [errors: [], warnings: []]
    assert ResourceOverrides.check('', known, ceilings).errors == []
}
Check.that('a valid block passes') {
    def r = check([PYWOMBAT: [memory: '64.GB', cpus: 4, time: '2.h', families: ['FAM*': [memory: '128.GB']]]])
    assert r == [errors: [], warnings: []]
}
Check.that('an unknown process, and a regex matching none, are errors') {
    assert check([PYWOMBATT: [cpus: 2]]).errors[0].contains('no process is called PYWOMBATT')
    assert check(['PY.*': [cpus: 2]]).errors == []
    assert check(['[': [cpus: 2]]).errors[0].contains('not a valid regex')
}
Check.that('a process that runs only under aliases must be named as it runs') {
    assert 'REALIGN_CRAM' in known.aliases.values() && !('REALIGN_CRAM' in known.direct)
    assert check([REALIGN_CRAM: [cpus: 2]]).errors[0].contains('runs as')
    assert check([REALIGN_CRAM_38: [cpus: 2]]).errors == []
}
Check.that('a process included under its own name as well as an alias may be named') {
    assert 'MAKE_EXAMPLES' in known.direct && known.aliases.MAKE_EXAMPLES_SEX == 'MAKE_EXAMPLES'
    assert check([MAKE_EXAMPLES: [cpus: 48]]).errors == []
}
Check.that('bad values are errors: unitless memory, bad duration, fractional cpus, unknown field') {
    def errors = check([PYWOMBAT: [memory: 64, time: 'soon', cpus: 1.5, ram: '1.GB']]).errors
    assert errors.size() == 4
    assert errors.any { it.contains('.memory: expected a memory with its unit') }
    assert errors.any { it.contains('.time: expected a duration') }
    assert check([MEI_CALL: [time_step: '12.h']]).errors == []
    assert check([MEI_CALL: [time_step: 'later']]).errors.any { it.contains('.time_step: expected a duration') }
    // a time_step above max_time is only a step: no clamping warning
    assert check([MEI_CALL: [time_step: '72.h']]).warnings == []
    assert errors.any { it.contains('.cpus: expected a whole number') }
    assert errors.any { it.contains('.ram: unknown setting') }
}
Check.that('values above the ceilings are warnings, not errors') {
    def r = check([PYWOMBAT: [memory: '1.TB', cpus: 128, time: '72.h']])
    assert r.errors == [] && r.warnings.size() == 3
}
Check.that('a non-map block or entry is an error') {
    assert ResourceOverrides.check('PYWOMBAT', known, ceilings).errors[0].startsWith('resources must be a map')
    assert check([PYWOMBAT: '8.GB']).errors[0].contains('must be a map')
    assert check([PYWOMBAT: [families: ['F1': [families: [:]]]]]).errors[0].contains('belongs directly under a process')
}
Check.that('a ceiling that does not parse is an error, even with no resources') {
    def errors = ResourceOverrides.check(null, known, [memory: 'lots', cpus: 'many', time: 'soon']).errors
    assert errors.size() == 3
    assert errors.any { it.startsWith('max_memory: expected a memory') }
    assert errors.any { it.startsWith('max_cpus: expected a whole number') }
    assert errors.any { it.startsWith('max_time: expected a duration') }
    assert ResourceOverrides.check(null, known, [memory: '460.GB', cpus: '95', time: '240.h']).errors == []
}

Check.done()
