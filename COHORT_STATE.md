# Cohort run state: `.ghfc-ngs.state.json`

Every cohort directory gets a hidden JSON file recording what the pipeline last did to it:

```
${data}/cohorts/<COHORT_NAME>/.ghfc-ngs.state.json
```

By convention that is the same directory that already holds `<COHORT_NAME>.params.yml`,
`<COHORT_NAME>.pedigree.tsv` and the cohort's merged outputs, so the record sits with the thing
it describes. It answers, without reading a Nextflow log: when did this cohort last run, did it
finish, which pedigree and which parameters produced these outputs, and how far along is each
step.

The file is written by the pipeline. The mechanics live in
[`lib/CohortState.groovy`](lib/CohortState.groovy); what gets recorded is assembled in
[`main.nf`](main.nf) under `COHORT RUN STATE`.

## Guarantees, and what is deliberately not guaranteed

Read these before trusting a field.

- **Written only by the pipeline.** Nothing else should edit it. It is not in `.gitignore`'s way
  because it lives in the data tree, not the repo.
- **Writes are atomic.** A new version is written to a temporary file in the same directory and
  moved into place with `ATOMIC_MOVE`, so a reader sees either the whole previous version or the
  whole new one — never a half-written file, even mid-run.
- **Concurrent runs are last-writer-wins.** Two runs against one cohort will not corrupt the
  file, but the second to finish overwrites the first's `last_run`. There is no locking.
- **Not written by `-stub-run` or `-preview`.** A stub run fabricates real files with fake
  content; a state file reporting those steps as complete would be worse than no file at all.
- **Not written when `cohort_name` is unset.** `params.cohort_name` has no default in
  `nextflow.config`, and without it there is no path. The run logs a warning and continues.
- **Not written for a run that fails before `cohort_name` and `data` are known** — in practice,
  only a missing `--data`.
- **A missing file means "not run since this feature shipped"**, not "never run". Absence is not
  evidence.
- **`status: "running"` is not a liveness signal.** There is no heartbeat. See
  [Status lifecycle](#status-lifecycle).
- **Percentages from a failed run can under-report.** See `outputs_may_be_incomplete`.

## Top-level schema

| Field | Type | Meaning |
| --- | --- | --- |
| `schema_version` | int | Currently `1`. **Check this before parsing.** |
| `cohort_name` | string | The cohort this file describes. |
| `last_run` | record | The most recent run. May still be `running`. |
| `last_successful_run` | record \| absent | The most recent run that finished successfully. Only ever replaced by another success, so a later failure never erases it. |
| `last_run_by_step` | object \| absent | Per step, the last run that requested it and the last that did so successfully. **Read a step's completion and drift here**, not in `last_run`: a `--steps sampleqc,genomeqc` run becomes `last_run` and says nothing of the other steps. See [Per-step record](#per-step-record). |
| `history` | array of records | Up to 10 **terminal** records, newest first. A `running` record is never in here; it is added once it reaches a terminal status. |

`last_run` is usually also `history[0]`. The exception is while a run is in flight, when
`last_run` is `running` and not yet in `history`.

## A record

Records are self-contained — they repeat `cohort_name` — so that a tool can collect records
across many cohorts into one list without losing track of which is which.

```json
{
  "run_id": "6f1a2b3c-4d5e-6f70-8192-a3b4c5d6e7f8",
  "status": "success",
  "started_at": "2026-09-21T09:52:03+02:00",
  "finished_at": "2026-09-21T18:43:59+02:00",
  "cohort_name": "EAGER",
  "pipeline": {
    "version": "1.0.0",
    "revision": "main",
    "commit_id": "8f94f13a2c9d4e6b1f0a7c3d5e2b8a4f6c1d9e0b",
    "repository": "https://github.com/bourgeron-lab/ghfc-ngs"
  },
  "pedigree": {
    "path": "/pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38/cohorts/EAGER/EAGER.pedigree.tsv",
    "sha256": "7a4ebfacdd6b9891e739e94b746799a3787cb12740ac46ccfac114859fa0b869",
    "families": 314,
    "individuals": 941
  },
  "params_file": {
    "path": "/pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38/cohorts/EAGER/EAGER.params.yml",
    "sha256": "fb6d11d8c0335d176533755eb7d926635d6d013aae7fb2463d2481613d4a248c"
  },
  "params_sources": null,
  "params_effective_sha256": "4f50615493b5f007beb00925c53982225215ffc7a6b5f214256ff3c83f7557b2",
  "launch": {
    "dir": "/pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38/runs/EAGER",
    "slurm_job_id": "23790693",
    "host": "maestro-1128"
  },
  "steps_requested": [
    "alignment", "deepvariant_sample", "deepvariant_family",
    "annotation", "snvs_cohort", "wisecondorx", "wombat", "wombat_cohort"
  ],
  "exclude_nodes": ["maestro-1096", "maestro-1082"],
  "completion_measured": "after",
  "outputs_may_be_incomplete": false,
  "completion": {
    "alignment":          { "done": 900, "total": 941, "pct": 95.64 },
    "deepvariant_sample": { "done": 880, "total": 941, "pct": 93.52 },
    "deepvariant_family": { "done": 300, "total": 314, "pct": 95.54 },
    "annotation":         { "done": 298, "total": 314, "pct": 94.9 },
    "wombat":             { "done": 290, "total": 314, "pct": 92.36 },
    "wisecondorx":        { "done": 850, "total": 941, "pct": 90.33 },
    "ancestry":           null,
    "roh":                null,
    "expansionhunter":    null,
    "mei":                null,
    "cnv_coverage":       null,
    "cnv_panel":          null,
    "svengers":           null,
    "sampleqc":           null,
    "genomeqc":           null,
    "upd":                null,
    "denovo":             null,
    "freq":               null,
    "snvs_cohort":        { "done": 1, "total": 1, "pct": 100.0 },
    "wombat_cohort":      { "done": 1, "total": 1, "pct": 100.0 },
    "extractor":          null
  },
  "samples_without_cram": {
    "count": 41,
    "blocked": 2,
    "by_status": { "gvcf_only": 27, "will_align": 12, "no_input": 2 },
    "searched": ["/pasteur/.../legacy/cram38/*.cram", "/pasteur/.../fastq/*_R{1,2}*.fastq.gz"],
    "samples": [
      { "barcode": "C0KLMNO", "family_id": "FID007", "has_gvcf": false,
        "input_source": "old_cram_38_unindexed", "input_path": "/pasteur/.../C0KLMNO.cram",
        "needs_alignment": false, "blocked": true }
    ]
  },
  "stale_family_clean": null,
  "stale_families": {
    "pedigree": { "count": 1, "families": ["FID004"] },
    "ploidy": { "count": 0, "families": [] }
  },
  "pedigree_conflicts": []
}
```

### Fields

| Field | Type | Null when | Meaning |
| --- | --- | --- | --- |
| `run_id` | string | — | Nextflow's session UUID. Use it to match a `running` record to its terminal record, and as the key that de-duplicates `history`. It is also what `nextflow run -resume <run_id>` takes. |
| `status` | string | — | `running`, `success`, `failed` or `interrupted`. See below. |
| `started_at` | string | — | ISO-8601 with offset. Nextflow's `workflow.start`. |
| `finished_at` | string | **while `running`** | ISO-8601 with offset. Wall-clock duration is `finished_at - started_at`; it is not stored separately. |
| `cohort_name` | string | — | Repeated from the top level so the record stands alone. |
| `pipeline.version` | string | — | `manifest.version` from `nextflow.config`. |
| `pipeline.revision` | string | — | Branch or tag, e.g. `main`. |
| `pipeline.commit_id` | string | **local runs** | Full SHA of the commit that ran. Null when launched as `nextflow run main.nf` from a working copy rather than as a remote project. **This is the only field that identifies the code that actually ran**, which matters because `run_pipeline.sh` launches with `-latest`. |
| `pipeline.repository` | string | **local runs** | Git remote URL. |
| `pedigree.path` | string | — | The pedigree `main.nf` read (`params.pedigree`, else `${data}/cohorts/${cohort_name}/${cohort_name}.pedigree.tsv`). |
| `pedigree.sha256` | string | **file absent** | See [Checksums](#checksums). |
| `pedigree.families` | int | no pedigree parsed | Distinct FIDs. The denominator for family-level steps. |
| `pedigree.individuals` | int | no pedigree parsed | Distinct barcodes. The denominator for sample-level steps. |
| `params_file` | object | **no `-params-file` given** | `{path, sha256}` of the YAML. Recovered from the command line, since Nextflow does not expose it. |
| `params_sources` | object | **the run read one parameters file** | Only when the project has a parameters file of its own: `{project: {path, sha256}, cohort: {path, sha256}}`, the two files the launcher wrote `params_file` from. `params_file` is then the effective file in the launch directory (`<COHORT>.effective.params.yml`), rewritten at every launch: to know whether the parameters were edited since the run, compare these two checksums, not `params_file.sha256`. See documentation/params.md, "A project file and a cohort file". |
| `params_effective_sha256` | string | rarely, if params will not serialise | SHA-256 of the resolved parameter map. See [Checksums](#checksums). |
| `launch.dir` | string | — | Nextflow's `launchDir`: where `.nextflow.log`, `reports/` and the session cache of this run are. `$GHFC_NGS_RUNS/<COHORT>` for a run started by cohort name. |
| `launch.slurm_job_id` | string | **not run inside Slurm** | The job running Nextflow itself, for `--submit` runs. `squeue -j` on it is the liveness check a `running` record otherwise lacks. |
| `launch.host` | string | rarely | The machine Nextflow ran on. |
| `steps_requested` | array | — | `params.steps` for this run. **Needed to interpret `completion`** — a step that was not requested was not measured. |
| `exclude_nodes` | array of strings | — | The Slurm nodes this run's tasks were kept off (`--exclude-nodes`, `params.exclude_nodes`), in the order given; `[]` when none were. **Absent from records written before it existed**: read a missing key as "not recorded", not as `[]`. On a record refused for an invalid value (`reason` starting `invalid exclude_nodes`) it holds the value as given, invalid names included. |
| `completion_measured` | string | — | `after` = the tree was re-scanned once the run finished. `before` = the numbers are from the start of the run (every `failed`-at-validation record, and every `running` record). |
| `outputs_may_be_incomplete` | bool | — | `true` on a failed run. Nextflow cancels in-flight `publishDir` copies when a run aborts, so outputs this run produced may not have landed before the counts were taken. |
| `completion` | object | **no plan was built** | Per-step progress. See below. |
| `samples_without_cram` | object | **the input scan did not run** | Which individuals have no CRAM, and whether anything on disk could align them. See below. |
| `stale_family_clean` | object | **no clean was requested** | What `--clean-stale-families` removed and refused. See below. |
| `stale_families` | object | **no plan was built** | The families whose outputs are stale, once any clean has run: what `--clean-stale-families` and `--clean_ploidy_stale_families` would find to do. **Absent** from records written before it existed. See [Stale families](#stale-families). |
| `pedigree_conflicts` | array | absent unless set | The families held because another cohort of the data directory lists them with other rows; `[]` when none. **Absent** from records written before it existed, from runs stopped before the pedigree was read, and under `pedigree_conflicts: overwrite`, which holds nothing. See [Pedigree conflicts](#pedigree-conflicts). |
| `reason` | string | absent unless set | Short human explanation, present on records written by a validation failure, e.g. `invalid steps requested: bogus`. |

### A failed record

A run stopped by a validation error carries the same fields, with these differences. Everything
not listed here (`run_id`, `started_at`, `finished_at`, `cohort_name`, `pipeline`, `pedigree`,
`params_file`, `params_effective_sha256`) is present and populated exactly as above.

```json
{
  "status": "failed",
  "steps_requested": ["alignment", "deepvariant_sample", "bogus"],
  "completion_measured": "before",
  "outputs_may_be_incomplete": false,
  "completion": null,
  "reason": "invalid steps requested: bogus"
}
```

Two things to handle when reading a failure:

- **`completion` is `null`** when the run stopped before a plan was built, which is the case for
  every validation error. A run that failed during execution *does* carry a `completion` block,
  with `outputs_may_be_incomplete` set.
- **`samples_without_cram`, `stale_family_clean` and `stale_families` are `null` too** on a validation failure
  that stopped the run before the input scan, for the same reason: not measured, not empty.
- **`reason` is only present on validation failures.** A run that failed because a task errored
  has no `reason` — the Nextflow log is the place to look for that. Treat `reason` as absent
  rather than null, and fall back to `status` alone.


## Status lifecycle

```
                    validation passed, work starts
                                 │
                                 ▼
  (no file)  ──────────────► running ──────────┬──► success
                                 │             └──► failed
                                 │
                       run is killed and never
                       reaches the handler
                                 │
                                 ▼
                   stays "running" until the NEXT
                   run rewrites it to "interrupted"
                   and files it in history
```

| Status | Written when |
| --- | --- |
| `running` | Validation has passed and real work is starting. Not in `history`. |
| `success` | The run finished and Nextflow reported success. Also becomes `last_successful_run`. |
| `failed` | A validation error, or a task failure. Carries `reason` for the former. |
| `interrupted` | Never written by the run it describes. A later run found a `running` record from a *different* `run_id` and closed it out. |

**A SIGTERM is recorded.** `scancel --signal=TERM --batch` on a `--submit` job, or `kill` on the
Nextflow process, makes Nextflow cancel its tasks and run `workflow.onComplete`, which records the
run as `failed` (checked on 25.10.4). What follows is about the deaths that give it no such chance.

**A `running` record does not mean a run is in progress.** Nextflow's `exit` is a `System.exit`
with no shutdown hook, so a SLURM walltime kill, a Ctrl-C, or a lost launch node leaves the
`running` record behind with nothing to close it. If `last_run.status` is `running` and
`started_at` is not recent, that run died. The next run against the cohort will move it to
`history` as `interrupted`.

## Reading `completion`

Each step is either `null` or `{done, total, pct}`, where `pct` is `done/total` as a percentage
rounded to two decimals.

**`null` means unmeasured, not 0%.** Twelve steps can be null:

- `ancestry`, `roh`, `wisecondorx`, `expansionhunter`, `mei`, `cnv_coverage`, `cnv_panel`, `svengers`, `sampleqc`, `genomeqc`, `upd`, `denovo` and `freq` — when the step is not in `steps_requested`. The pipeline skips
  that whole part of the planning pass, so there is nothing to report.
- `extractor` — always. The pipeline has no on-disk completeness check for it.

Other things worth knowing before you quote a number:

- **`total` comes from the pedigree**, not from the pipeline's own "done + to do" counts. Those
  two are not a partition of the cohort: work is only scheduled when its prerequisites are met,
  so an individual blocked upstream appears in neither, and their sum understates the cohort.
- **`alignment` counts CRAMs.** A sample whose CRAM exists but whose coverage bedgraph is missing
  still counts as done — only the bedgraph is regenerated, never the alignment.
- **`snvs_cohort` and `wombat_cohort` are cohort-level**: `done` is 0 or 1 out of 1, not a
  count of families. `snvs_cohort` is the common-variant BCF, and `wombat_cohort` is every
  wombat config's cohort table. Each is 1 only when its files exist *and* no family that feeds
  them is still to be annotated (`snvs_cohort`) or to have its wombat tables written
  (`wombat_cohort`): a cohort file that a newly added family is not yet in reads 0, because the
  next run will merge it again. A record written before `wombat_cohort` existed counted both
  under `snvs_cohort`.
- **`cnv_coverage` counts samples** with both coverage files; the cohort fit table is not
  counted. **`cnv_panel` is 1 of 1** once its version directory is complete, and stays 1 when
  samples are added since: a panel version is never rebuilt.
- **`svengers` counts samples** with a call under `svengers_label`: the VCF, its index and an
  evidence store marked complete. The every-MAPQ depth tracks are not counted.
- **`sampleqc` counts samples** with a somalier extract. The family and cohort tables are not
  counted: they are redone from the extracts whenever the pedigree changes.
- **`genomeqc` counts samples** with a metrics table. The family and cohort tables are not
  counted: they are redone from the BCFs and the sample tables.
- **`upd` counts families** whose tables exist and were built from the current snapshot, and
  whose BCF, roh tables and coverage are not remade in the run. A family with no BCF yet is not
  done.
- **`denovo` counts families** whose tables exist and were built from the current snapshot, out
  of the pedigree's families with a child whose two parents are in it: a family without such a
  child cannot have a de novo call. A family waiting for its Wombat table or a CRAM is not done.
- **`freq` counts families** whose share exists and was built from the current snapshot, out of
  the families with a rare split and a member to count. A family whose rare split or a counted
  member's mask is remade in the run is not done. The cohort's accumulators are not counted:
  their current version is the highest `cohorts/<cohort>/freq/<label>/v<N>/` with a `freq.json`.
- **`completion_measured: "before"` means the numbers predate the run.** A validation failure and
  a `running` record both report the tree as it was at launch.

| Step | Denominator |
| --- | --- |
| `alignment`, `deepvariant_sample`, `wisecondorx`, `expansionhunter`, `mei`, `cnv_coverage`, `svengers`, `sampleqc`, `genomeqc` | `pedigree.individuals` |
| `deepvariant_family`, `annotation`, `wombat`, `ancestry`, `roh`, `upd` | `pedigree.families` |
| `denovo` | families of `pedigree.families` with a child whose two parents are in it |
| `freq` | families of `pedigree.families` with a rare split and a member with a gVCF who is not left out |
| `snvs_cohort`, `wombat_cohort`, `cnv_panel` | 1 |

## Samples without a CRAM

`samples_without_cram` answers the question the run log could only half-answer: which
individuals have no CRAM, and whether the files needed to align them are actually there.

```json
{ "barcode": "C0KLMNO", "family_id": "FID007", "has_gvcf": false,
  "input_source": "old_cram_38_unindexed", "input_path": "/.../C0KLMNO.cram",
  "needs_alignment": false, "blocked": true }
```

| Field | Meaning |
| --- | --- |
| `count` | How many individuals have no CRAM. `0` means everyone has one; `null` for the whole block means the scan never ran. |
| `blocked` | How many of them can neither progress nor be fixed from what is on disk. **This is the number to watch.** |
| `by_status` | `gvcf_only` (has a gVCF, so nothing needs a CRAM) + `will_align` (an input resolves) + `no_input` (= `blocked`). |
| `searched` | The globs the input scan actually looked in. Empty when no input source is configured. |
| `truncated` | Present and `true` only when `samples` was capped. The counts above are always exact. |
| `samples[].has_gvcf` | Whether the individual already has a gVCF. If it does, the missing CRAM costs nothing but the ability to regenerate a coverage bedgraph. |
| `samples[].input_source` | `fastq`, `old_cram_38`, `old_cram_37`, `old_cram_38_unindexed`, `old_cram_37_unindexed`, `fastq_unpaired`, or `none`. `null` means the scan had no opinion, not that it found nothing. |
| `samples[].needs_alignment` | Whether **this run** schedules an alignment for it. |
| `samples[].blocked` | No gVCF, no CRAM, and nothing on disk that could produce either. |

Two things that are easy to get wrong:

- **`blocked` is not `needs_alignment && no input`.** An individual whose family has already
  been called is scheduled for nothing at all — precisely because the stale family outputs make
  it look unnecessary — so it has `needs_alignment: false` and is still stuck. Those are exactly
  the individuals behind a `STALE FAMILY OUTPUTS` warning, and they are marked `blocked`.
- **`input_source` is resolved by scanning the input directories**, so it describes the tree at
  the moment the block was built. On an `after` record the whole block is rebuilt, so an
  individual this run aligned drops out of it.

The list is sorted blocked first, then the rest, and capped so that a never-aligned cohort does
not put every individual into every record. The actionable entries are the ones that survive.

```bash
# Who is stuck, and what would unstick them?
jq -r '.last_run.samples_without_cram.samples[] | select(.blocked)
       | "\(.barcode)\t\(.family_id)\t\(.input_source)\t\(.input_path // "-")"' \
   .ghfc-ngs.state.json | column -t -s $'\t'
```

## Pedigree conflicts

`pedigree_conflicts` lists the families of this cohort that another cohort of the same data
directory lists with other rows — another father, mother or sex, a member or a dummy added,
removed or renamed; a phenotype alone does not count — and that the run therefore **held**: their
`{FID}.pedigree.tsv` and family-level outputs were left as they were, and none of their
family-level steps ran (`documentation/params.md`, `pedigree_conflicts`). Under
`pedigree_conflicts: fail` it lists the families that stopped the run, on a `failed` record.

```json
"pedigree_conflicts": [
  { "family": "FID001", "cohorts": ["OTHER_COHORT"],
    "changes": { "OTHER_COHORT": ["C0KID: father 0 -> C0DAD"] } },
  { "family": "FID002", "cohorts": ["COHORT_A", "COHORT_B"],
    "changes": { "COHORT_A": ["DUMMY_C0SIB_F: removed", "C0SIB: father DUMMY_C0SIB_F -> 0"],
                 "COHORT_B": ["C0NEW: removed"] } }
]
```

| Field | Type | Meaning |
| --- | --- | --- |
| `family` | string | The family ID, the same in both cohorts. Sorted by it. |
| `cohorts` | array of strings | The other cohorts whose rows differ, sorted. |
| `changes` | object | For each of `cohorts`, one clause per member that differs: `<member>: <field> <this cohort's value> -> <the other's>` for `father`, `mother` or `sex`, comma-separated when several; `<member>: added` for a member only the other cohort lists, `<member>: removed` for one only this cohort lists. The run summary prints the same clauses as `FID001 differs from OTHER_COHORT: C0KID: father 0 -> C0DAD`. |

It describes the pedigrees when the run started, not the family directories: a family is listed
again on every run until the cohorts' pedigrees agree, or a run with `overwrite` redoes it from
one cohort's rows (and the other cohort's next run holds it in turn).

Samples a family shares with a family another cohort lists under another family ID (aliases)
are only warned about in the run log, not recorded here.

## Stale families

`stale_families` says, before anyone runs a clean, whether one has anything to do. It is read from
the run's plan once its cleans are done, so a family the clean refused is still listed, and one it
deleted is not.

```json
"stale_families": {
  "pedigree": { "count": 2, "families": ["FID001", "FID003"] },
  "ploidy": { "count": 812, "families": ["FID001", "FID002", "..."], "truncated": true }
}
```

| Field | Meaning |
| --- | --- |
| `pedigree` | The families reported as `STALE FAMILY OUTPUTS`: their joint call does not hold the members the pedigree lists. `--clean-stale-families` is for them. A held family (pedigree conflict) is never one. |
| `ploidy` | The families reported as `PLOIDY-STALE FAMILY OUTPUTS`: their joint call was built before a member's chrX and chrY were called again. `--clean_ploidy_stale_families` is for them. **`null` when the run did not look**, which it does only with `deepvariant_family` in `steps`. |
| `count` | How many families, exact. |
| `families` | Their IDs, sorted, at most 50. |
| `truncated` | Present and `true` only when `families` was capped. |

It describes the tree when the run started. A pedigree edited since is not in it: compare
`pedigree.sha256` with the file before trusting a `count` of 0.

## Stale family cleans

`stale_family_clean` records what `--clean-stale-families` did. `null` means no clean was
requested, or the run died before it could run.

```json
{
  "rehearsal": false,
  "families_cleaned": [
    { "family_id": "FID001", "members": 4, "missing": ["C0ABC"], "extra": [], "files_deleted": 17 },
    { "family_id": "FID003", "members": 3, "missing": ["C0NEW"], "extra": ["C0OLD"], "files_deleted": 17 }
  ],
  "families_skipped": [
    { "family_id": "FID002", "members": 3, "missing": ["C0XYZ"], "extra": [],
      "reason": "no input data on disk for C0XYZ" }
  ],
  "cohort_outputs_deleted": ["EAGER.common_gt.bcf", "EAGER.common_gt.bcf.csi"],
  "cohort_outputs_stale": [],
  "errors": []
}
```

- **`missing` and `extra`** compare the family's joint call with the pedigree: `missing` is the
  members the call lacks, `extra` the samples it holds that the pedigree no longer puts in the
  family (removed, moved or replaced). Both are read from the `norm.bcf` header; if it cannot
  be read, `missing` is the members with no gVCF and `extra` is empty.
- **`families_skipped` is the interesting half.** Each entry carries the reason the clean
  refused: no input data, an unindexed CRAM, or a step missing from `steps`. Fix that and run
  again with the same flag.
- **`cohort_outputs_stale`** names cohort merges that are now wrong but were left in place
  because this run could not rebuild them. The common-variant BCF needs `annotation` and
  `snvs_cohort` in `steps`, the cohort wombat tables need `annotation`, `wombat` and
  `wombat_cohort`, and the cohort WisecondorX BED needs `wisecondorx`. They still contain data
  from call sets that no longer exist. A later run merges them again only if it rebuilds one of
  their families itself, so if this run rebuilds those families, delete these files by hand
  afterwards. The merges this run *can* rebuild are deleted
  (`cohort_outputs_deleted`) even though the run merges them again anyway, so that a run
  stopped before the merge cannot leave the old one looking current.
- **`rehearsal` is always `false` here.** A `-preview` or `-stub-run` deletes nothing and
  writes no state file at all, so a record describing a rehearsal cannot exist.
- **`errors`** is normally empty. An entry means a file could not be deleted; if it names a
  family's `norm.bcf`, that family also appears in `families_skipped`, because a family whose
  `norm.bcf` survived still looks complete to the next run.

## Per-step record

`last_run` and `last_successful_run` describe whole runs, and a run with a shorter `steps` list
replaces them all the same. After `ghfc-ngs EAGER --steps sampleqc,genomeqc`, `last_run`
measures two steps and leaves the rest `null`, and its `pedigree.sha256` is the edited
pedigree. Read through `last_run` alone, the cohort then looks unmeasured everywhere else and up
to date with its pedigree, while Wombat, UPD and de novo still hold the old one.
`last_run_by_step` keeps each step's own last runs:

```json
"last_run_by_step": {
  "sampleqc": {
    "last":         { "run_id": "9c0e…", "status": "success", "started_at": "2026-11-25T09:02:11+01:00",
                      "finished_at": "2026-11-25T09:40:57+01:00", "completion_measured": "after",
                      "outputs_may_be_incomplete": false, "pedigree_sha256": "51d2…",
                      "params_sha256": "fb6d…", "completion": { "done": 941, "total": 941, "pct": 100.0 } },
    "last_success": { "…": "the same entry, here the same run" }
  },
  "wombat": {
    "last":         { "run_id": "6f1a…", "status": "failed", "…": "…" },
    "last_success": { "run_id": "1b7d…", "status": "success", "…": "…" }
  }
}
```

- **Keys are step names, sorted.** A step that no recorded run requested is absent.
- **`last`**: the last run that finished (`success` or `failed`) having requested the step and
  built a plan. **`last_success`**: the last such run that succeeded; absent when none did.
- **An entry** is the run's `run_id`, `status`, `started_at`, `finished_at`,
  `completion_measured`, `outputs_may_be_incomplete`, `pedigree_sha256` (`pedigree.sha256`),
  `params_sha256` (`params_file.sha256`), and `completion`: that step's block alone, `null` for
  `extractor`, which is never measured. A run of a project with a parameters file of its own
  adds `params_sources_sha256`, `{project, cohort}`: the checksum of each file it read as one
  (`params_sources`). It is what to hold against the two files to know whether the step's
  parameters were edited since; `params_sha256` is then the effective file's. Absent for a
  run on one parameters file.
- **What does not count**:
  - a `running` record (the progress file is the live view);
  - an `interrupted` one;
  - a validation failure, which has no `completion` and did nothing;
  - a name in `steps_requested` that is not in `completion` (`bogus`).
- **Seeded on the first write after it shipped** from what the file already holds:
  `last_successful_run` when it is older than all of `history`, then `history` oldest first.
  A step last run more than ten runs ago, or before the record existed, is missing until it runs
  again.
- **Absent from files not written since**, and from a file whose runs all failed validation.
  A reader can do the same merge itself: `history`, newest first, for each step the first record
  that requested and planned it.

Which entry answers which question:

| question | read |
| --- | --- |
| how far along is step S? | `last_run_by_step.S.last.completion`, with its `completion_measured` and `outputs_may_be_incomplete` |
| was S's output made from the current pedigree? | `last_run_by_step.S.last_success.pedigree_sha256` against the file's hash |
| has S run since an edit made at time T? | `last_run_by_step.S.last.started_at` after T |

## Checksums

Two different questions, two different fields.

**`pedigree.sha256` and `params_file.sha256`** — "has this file been edited since the run?"
Plain SHA-256 of the file's bytes. Reproduce them with:

```bash
shasum -a 256 /pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38/cohorts/EAGER/EAGER.pedigree.tsv
```

`pedigree.sha256` covers the cohort pedigree that `main.nf` read. It does **not** cover the
per-family `{FID}.pedigree.tsv` files, which the pipeline regenerates from it.

**`params_effective_sha256`** — "was this run configured the same way?" SHA-256 of the resolved
parameter map, serialised as JSON with keys sorted. It catches what the file hash cannot:
`run_pipeline.sh` lets `--steps`, `--data`, `--pedigree`, `--ref` and `--ref-name` override the
YAML, and those change results without changing the file. It is opaque by design — it tells you
*that* something differs, never *what* — and it is **not comparable across pipeline versions**
that add, remove or rename a parameter, since a new default shifts the hash.

Neither checksum is verified on the next run. This file is a record, not a guard.

## Recipes

```bash
# Did the last run work, and when did this cohort last complete?
jq -r '.last_run.status' .ghfc-ngs.state.json
jq -r '.last_successful_run.finished_at // "never"' .ghfc-ngs.state.json
```

```bash
# Per-step progress as a table
jq -r '.last_run.completion | to_entries[]
       | "\(.key)\t\(if .value then "\(.value.done)/\(.value.total) (\(.value.pct)%)" else "not measured" end)"' \
   .ghfc-ngs.state.json | column -t -s $'\t'
```

```bash
# Fleet view: every cohort, its last status and its last success
find "$GHFC_NGS_COHORTS" -maxdepth 2 -name .ghfc-ngs.state.json -print0 \
  | xargs -0 jq -r '[.cohort_name, .last_run.status,
                     (.last_run.started_at // "-"),
                     (.last_successful_run.finished_at // "never")] | @tsv' \
  | sort | column -t -s $'\t'
```

```bash
# Has the pedigree been edited since the last successful run?
f=.ghfc-ngs.state.json
recorded=$(jq -r '.last_successful_run.pedigree.sha256' "$f")
current=$(shasum -a 256 "$(jq -r '.last_successful_run.pedigree.path' "$f")" | cut -d' ' -f1)
[ "$recorded" = "$current" ] && echo "pedigree unchanged" || echo "PEDIGREE CHANGED since last success"
```

```bash
# Each step's own last run, whatever later runs left out
jq -r '.last_run_by_step // {} | to_entries[]
       | [.key, .value.last.status, .value.last.started_at,
          (.value.last.completion | if . then "\(.done)/\(.total)" else "not measured" end)] | @tsv' \
   .ghfc-ngs.state.json | column -t -s $'\t'
```

```bash
# Steps whose last successful output predates the current pedigree
f=.ghfc-ngs.state.json
current=$(shasum -a 256 "$(jq -r '.last_run.pedigree.path' "$f")" | cut -d' ' -f1)
jq -r --arg h "$current" '.last_run_by_step // {} | to_entries[]
       | select(.value.last_success.pedigree_sha256 != $h) | .key' "$f"
```

```bash
# Runs that died without finishing (a stale 'running' is one of them)
jq -r 'select(.last_run.status == "running")
       | "\(.cohort_name) has an unfinished run started \(.last_run.started_at)"' .ghfc-ngs.state.json
```

## Live progress: `.ghfc-ngs.progress.json`

While a run is going, the cohort directory also holds `.ghfc-ngs.progress.json`. The state file
says what the last run did; this file says what the current one is doing. It is written by
[`lib/RunProgress.groovy`](lib/RunProgress.groovy), atomically like the state file, and
overwritten by each run. It is not written by `-preview` or `-stub-run`.

```json
{
  "schema_version": 1,
  "run_id": "4ae3b8a3-2715-49e3-a487-9081fb806833",
  "run_name": "tender_allen",
  "cohort_name": "EAGER",
  "started_at": "2026-10-01T14:43:31.2+02:00",
  "launch_dir": "/pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38/runs/EAGER",
  "slurm_job_id": "23792765",
  "host": "maestro-1116",
  "exclude_nodes": [],
  "status": "running",
  "updated_at": "2026-10-01T14:44:05+02:00",
  "totals": { "pending": 0, "submitted": 0, "running": 6, "succeeded": 40, "cached": 0,
              "failed": 0, "ignored": 0, "retries": 0, "total": 46, "completed": 40 },
  "processes": [
    { "name": "ALIGNMENT:ALIGN_UNIT", "pending": 0, "submitted": 0, "running": 6,
      "succeeded": 40, "cached": 0, "failed": 0, "ignored": 0, "retries": 0,
      "total": 46, "completed": 40, "terminated": false, "errored": false }
  ],
  "completion": {
    "alignment": { "done": 900, "total": 941, "pct": 95.64 }
  },
  "completion_measured_at": "2026-10-01T14:40:00+02:00",
  "completion_scan_seconds": 2.4,
  "completion_scan_started_at": null
}
```

It has two clocks, for two questions:

- **`processes`, every 30 s: what is Nextflow doing?** These are the counters behind the Nextflow
  console's `ALIGN | 40 of 46` line, read from the session's own statistics. `completed`
  (succeeded + ignored + cached) is the 40, and `total` is the 46. `pending` counts tasks Nextflow
  has created but not yet handed to Slurm, for instance beyond `executor.queueSize`. `submitted`
  counts tasks queued in Slurm, and `running` tasks that have started. `failed` includes the
  attempts that were retried, which `retries` counts.
- **`completion`, every 10 min: how far along is the cohort?** The same block as `completion` in a
  state file record, re-measured against the pedigree with the same existence checks, by a re-scan
  of the data tree (`completion_scan_seconds` says how long it took). The re-scan runs on its own
  thread, so it never holds up the process counters, and the next one waits at least three times
  as long as the last took: on SPARK-GRCh38, 142,357 individuals, one pass takes over half an hour.
  `completion_scan_started_at` is set while a pass is under way, and is `null` otherwise. It starts from the plan the run
  was launched with, and its last version is the completion handler's re-scan.

A process's `total` is **not** how many tasks the process will have in the end. Nextflow only counts
the tasks it has created so far, and a process's total grows as upstream processes emit. For a
percentage of the cohort, use `completion`.

`exclude_nodes` is the run's, as in a state file record: `[]` when no node was excluded, and absent
from files written before it existed.

`status` is `running` until the completion handler writes `success` or `failed`. A run killed
without that chance (SIGKILL, a lost node) leaves `running` behind, with an `updated_at` that stops
moving. A file older than a couple of minutes describes a dead run, and `slurm_job_id` settles it.

## Extending the schema

New fields are additive: a consumer must ignore keys it does not know. Bump `schema_version`
only when an existing field changes meaning or disappears.

To add a field, extend `buildStateRecord` in [`main.nf`](main.nf). To change how records are
folded into the file — the history rules, the `interrupted` promotion, the per-step record, the
atomic write — edit
[`lib/CohortState.groovy`](lib/CohortState.groovy), which has no Nextflow dependency and can be
exercised on its own.
