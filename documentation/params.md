# The parameters file (`params.yml`)

A cohort's parameters file is the only thing an operator writes to run this pipeline. It is
a flat YAML mapping — every key is a scalar or a list of scalars, with one exception,
[`resources`](#resources-per-cohort-cpus-memory-and-time) — and it is read by `nextflow run`
through `-params-file`.

This document is meant to be usable **next to a parameters file that has no comments**: it
lists every key the code actually reads, its default, when it is required, and what it
changes. It also lists the keys that appear in existing parameters files and do nothing, so
you can recognise them for what they are.

> **The pipeline does not validate key names or types** — except inside `resources`, which is
> checked in full when the run starts. There is no JSON schema. An unknown
> or misspelled key is accepted in silence, and the code falls back to the default in
> `nextflow.config` or to `null`. Nothing will tell you that `bin_size` is not `bin`. This is
> the single most important thing to know when reading a file someone else wrote.
>
> The corollary is the rule to read this document by: **if a key in your file is not listed
> in the [index](#every-key-a-to-z), it has no effect.** Several such keys are in circulation —
> they are listed in [Keys that look live but are inert](#keys-that-look-live-but-are-inert).

## Reading a parameters file you did not write

In this order:

1. **`steps`** — everything else is conditional on this. Keys belonging to a step that is not
   listed are inert for that run, whatever they say.
2. **`data` and `cohort_name`** — together they fix where every input is looked up and every
   output is written.
3. **`ref_name`, `vep_config_name`, `wisecondorx_binsize`, `bin`, `ancestry_panel_name`** —
   these are *baked into output filenames*. They tell you which existing results the run will
   find and reuse, and which it will ignore and recompute.
4. Then only the groups belonging to the steps in (1).

Anything left over is either a tuning knob with a sane default or, quite possibly, dead. Look
it up in the [index](#every-key-a-to-z): absent from it means it does nothing.

### Comparing the files of cohorts that share families

The cohorts of a data directory share one `samples/` and one `families/` tree, and each has its
own parameters file. A parameter that shapes a file there (the gnomAD threshold, the VEP
config, the Wombat configs, `wombat_acmg_ruleset`...) should have one value across them: two
cohorts that list the same family with different values each rebuild it in turn, or leave it
as whichever ran last. `scripts/params_matrix` reads every cohort's file and says where they
stand:

```bash
scripts/params_matrix /pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38
scripts/params_matrix /pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38 --strict   # exit 1 on a disagreement
```

It prints the parameters whose value differs between files, apart from those the
[index](#every-key-a-to-z) gives the scope cohort or both; those only some files set; the inert
keys of the [index](#every-key-a-to-z), the keys it does not list, and the run flags left in a
file; then each pair of cohorts with families in common, with the steps one lists and the
other does not and the parameters they disagree on. It writes nothing, needs only Python 3.6,
and reads top-level keys without a YAML library: a value written as a block list in one file
and a flow list in another is shown as different.

### Parameters two cohorts disagree on

The run makes the same comparison for itself. At startup it reads its parameters file and the
file of every cohort of the data directory that lists some of its families
(`cohorts/<NAME>/<NAME>.params.yml`), and warns for each such cohort:

```
WARN: PARAMETERS: COHORT_A shares 10 families with COHORT_B, and their parameters files differ
on 1 project-level key: wombat_acmg_ruleset (here acmg-svi-2024.1, not set there). ...
```

- Only keys of scope **project** in the [index](#every-key-a-to-z) are compared.
- The files are compared, not what the runs would use: a key one file leaves unset runs on the
  default, which the other may or may not have written, so "not set there" is reported too.
- A key read by given steps counts only when both cohorts list one of those steps: a cohort
  that never runs `mei` has no say on `mei_label`.
- A value given on the command line is not seen: only the files are.

With a [project file](#a-project-file-and-a-cohort-file), the other cohort is read as the run
itself is: the project's keys with its own over them. Two cohorts of one project can then only
differ on what a cohort file wrongly holds.

It also warns when the file sets a key of scope **run** (`clean_stale_families`,
`clean_ploidy_stale_families`, `deepvariant_sex_recall`, `deepvariant_sex_recall_limit`,
`pedigree_conflicts`, `pedigree_strict`, `freq_rebuild`, `freq_snapshot`): it then applies to
every run for as long as it stays in the file.

Both are warnings: the run goes on. The scopes live in the index's last column, from which
`lib/ParamIndex.groovy` is generated (`tests/checks/params_doc.py --update`); CI fails when the
two differ.

### What an empty string means

The example files are full of `""`, and it means three different things:

| Case | Meaning | Examples |
|---|---|---|
| A default meaning "use the tool's own default" | The flag is omitted from the command line | `ancestry_min_coverage`, `ancestry_model` |
| A default meaning "this input source is not in use" | The source is skipped | `fastq_pattern`, `old_cram_37`, `old_cram_38` |
| Unset, and nothing checks it | The run proceeds and fails later, or produces wrong paths | `ref`, `ref_name`, `data` (this one is checked) |

## Every key, A to Z

109 keys are read by the code; 24 more are in circulation and do nothing. Everything either
program can see is in this table. A key that is not here is not read by anything.

**Scope** says whose decision a key is. The cohorts of a data directory share one `samples/` and
one `families/` tree, so a key that shapes a file there is the **project**'s: it should have
one value across the cohorts. A **cohort** key names the cohort, says what it runs, or only
changes files under `cohorts/<cohort>/`. `resources` is **both**. A **run** key says what one
run may do (a repair, a rebuild, a re-call) and belongs on the command line, not in a file.
The run warns when it finds otherwise ([Parameters two cohorts disagree on](#parameters-two-cohorts-disagree-on)).

📄 marks a key whose value becomes part of output filenames — see
[Filename keys are the cache](#filename-keys-are-the-cache). ✗ marks an inert key.

| Key | Read when | Documented under | Scope |
|---|---|---|---|
| `aligner` | `alignment` | [Alignment tools and coverage](#alignment-tools-and-coverage) | project |
| `ancestry_catalog` | `ancestry` — **required** | [Ancestry and PGS](#ancestry-and-polygenic-scores) | project |
| `ancestry_min_coverage` | `ancestry` | [Ancestry and PGS](#ancestry-and-polygenic-scores) | project |
| `ancestry_min_dp` | `ancestry` | [Ancestry and PGS](#ancestry-and-polygenic-scores) | project |
| `ancestry_min_gq` | `ancestry` | [Ancestry and PGS](#ancestry-and-polygenic-scores) | project |
| `ancestry_model` | `ancestry` | [Ancestry and PGS](#ancestry-and-polygenic-scores) | project |
| `ancestry_panel_name` 📄 | `ancestry`, `roh` — **required**; `upd`, to find the roh tables | [Ancestry and PGS](#ancestry-and-polygenic-scores) | project |
| `ancestry_reference` | `ancestry`, `roh` — **required**; `upd`, for its mask | [Ancestry and PGS](#ancestry-and-polygenic-scores) | project |
| `annotation_annotation_list` | `annotation` | [Annotation](#annotation) | project |
| `annotation_annotation_path` | `annotation`, `wisecondorx`, `roh`, `mei` | [Annotation](#annotation) | project |
| `annotation_dnm_min_callrate` ✗ | never | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `annotation_dnm_min_DP` ✗ | never | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `annotation_dnm_min_GQ` ✗ | never | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `annotation_dnm_min_VAF` ✗ | never | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `annotation_engine` | `annotation` | [Annotation](#annotation) | project |
| `annotation_gencode` | `wisecondorx`, `roh`, `mei` | [Annotation](#annotation) | project |
| `apptainer_cache` | always, at config-parse time | [Containers and resources](#containers-and-resources) | project |
| `bazam` ✗ | never — realignment re-extracts with samtools | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `bin` 📄 | `alignment`; `svengers`, which needs `1000` | [Alignment tools and coverage](#alignment-tools-and-coverage) | project |
| `bin_size` ✗ | never — you want `bin` | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `bwa_mem2` | `alignment` | [Alignment tools and coverage](#alignment-tools-and-coverage) | project |
| `clean_ploidy_stale_families` | optional — a repair flag, not a run setting | [DeepVariant and GLnexus](#deepvariant-and-glnexus) | run |
| `clean_stale_families` | optional — a repair flag, not a run setting | [Core paths and identity](#core-paths-and-identity) | run |
| `cnv_cov_bin` 📄 | `cnv_coverage`, `cnv_panel`; `sampleqc`, `upd`, to find the coverage JSONs | [CNV coverage and control panel](#cnv-coverage-and-control-panel) | project |
| `cnv_cov_correct` | `cnv_coverage`, `cnv_panel` | [CNV coverage and control panel](#cnv-coverage-and-control-panel) | project |
| `cnv_cov_gc_window` | `cnv_coverage` | [CNV coverage and control panel](#cnv-coverage-and-control-panel) | project |
| `cnv_cov_mapq` 📄 | `cnv_coverage`, `cnv_panel`; `sampleqc`, `upd`, to find the coverage JSONs | [CNV coverage and control panel](#cnv-coverage-and-control-panel) | project |
| `cnv_cov_round` | `cnv_coverage`, `cnv_panel` | [CNV coverage and control panel](#cnv-coverage-and-control-panel) | project |
| `cnv_panel_dir` | `cnv_coverage` | [CNV coverage and control panel](#cnv-coverage-and-control-panel) | project |
| `cnv_panel_max_fit_mad` | `cnv_panel` | [CNV coverage and control panel](#cnv-coverage-and-control-panel) | cohort |
| `cnv_panel_version` 📄 | `cnv_panel` — **required** | [CNV coverage and control panel](#cnv-coverage-and-control-panel) | cohort |
| `cohort_name` 📄 | always — **required** | [Core paths and identity](#core-paths-and-identity) | cohort |
| `cram4realignment_pattern` ✗ | never | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `data` | always — **required** | [Core paths and identity](#core-paths-and-identity) | project |
| `deepvariant_haploid` | `deepvariant_sample` | [DeepVariant and GLnexus](#deepvariant-and-glnexus) | project |
| `deepvariant_sex_recall` | `deepvariant_sample` | [DeepVariant and GLnexus](#deepvariant-and-glnexus) | run |
| `deepvariant_sex_recall_limit` | `deepvariant_sample` | [DeepVariant and GLnexus](#deepvariant-and-glnexus) | run |
| `deepvariant_sex_recall_threads` ✗ | never — the threads of `MAKE_EXAMPLES_SEX` | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `deepvariant_threads` ✗ | never — the threads of `MAKE_EXAMPLES` | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `denovo_label` 📄 | `denovo` | [De novo](#de-novo) | project |
| `denovo_masks` | `denovo` — **required** | [De novo](#de-novo) | project |
| `denovo_wombat_config` | `denovo` | [De novo](#de-novo) | project |
| `enable_conda` ✗ | never | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `exclude_nodes` | always, by every task's Slurm options | [Containers and resources](#containers-and-resources) | cohort |
| `expansionhunter_catalog` | `expansionhunter` — **required** | [ExpansionHunter](#expansionhunter) | project |
| `expansionhunter_catalog_name` 📄 | `expansionhunter` — **required** | [ExpansionHunter](#expansionhunter) | project |
| `expansionhunter_reviewer` | `expansionhunter` | [ExpansionHunter](#expansionhunter) | project |
| `expansionhunter_thresholds` | `expansionhunter` | [ExpansionHunter](#expansionhunter) | project |
| `extractor_tsvs_list` | `extractor` | [Extractor](#extractor) | cohort |
| `fastq_pattern` | `alignment` | [Input discovery](#input-discovery) | project |
| `freq_exclude` | `freq` | [Cohort frequencies](#cohort-frequencies) | cohort |
| `freq_label` 📄 | `freq` — **required** | [Cohort frequencies](#cohort-frequencies) | cohort |
| `freq_rebuild` | `freq` | [Cohort frequencies](#cohort-frequencies) | run |
| `freq_snapshot` | `freq` | [Cohort frequencies](#cohort-frequencies) | run |
| `fastvep_cache_dir` | `annotation`, with `annotation_engine: fastvep` — **required** | [Annotation](#annotation) | project |
| `fastvep_fasta` | `annotation`, with `annotation_engine: fastvep` — **required** | [Annotation](#annotation) | project |
| `fastvep_gff3` | `annotation`, with `annotation_engine: fastvep` — **required** | [Annotation](#annotation) | project |
| `fastvep_transcript_cache` | `annotation`, with `annotation_engine: fastvep` — **required** | [Annotation](#annotation) | project |
| `genomeqc_label` 📄 | `genomeqc`; `denovo`, to find the cohort's genome QC table | [Genome QC](#genome-qc) | project |
| `genomeqc_sample_info` | `genomeqc` | [Genome QC](#genome-qc) | project |
| `genomeqc_tr_bed` | `genomeqc` | [Genome QC](#genome-qc) | project |
| `mito_annotation` | `mito` | [Mitochondrial DNA](#mitochondrial-dna) | project |
| `mito_label` 📄 | `mito` | [Mitochondrial DNA](#mitochondrial-dna) | project |
| `glnexus_bed` | `deepvariant_family`; `svengers`, which refuses an exome cohort | [DeepVariant and GLnexus](#deepvariant-and-glnexus) | project |
| `glnexus_config` | `deepvariant_family` | [DeepVariant and GLnexus](#deepvariant-and-glnexus) | project |
| `gnomad_file` | `annotation`; `upd` — **required** | [Annotation](#annotation) | project |
| `gnomad_filter_field` | `annotation` | [Annotation](#annotation) | project |
| `gnomad_filter_threshold` | `annotation` | [Annotation](#annotation) | project |
| `gnomad_split_label` | `annotation`, `snvs_cohort`, `wombat`, `wombat_cohort`, `denovo`, `freq` | [Annotation](#annotation) | project |
| `liftover_chain` | `extractor`, GRCh37 inputs | [Extractor](#extractor) | project |
| `loftee_args` | `annotation`, with `annotation_engine: fastvep` | [Annotation](#annotation) | project |
| `loftee_gtf` | `annotation`, with `annotation_engine: fastvep` — **required** | [Annotation](#annotation) | project |
| `loftee_resources` | `annotation`, with `annotation_engine: fastvep` — **required** | [Annotation](#annotation) | project |
| `max_cpus` | always, at config-parse time | [Containers and resources](#containers-and-resources) | project |
| `max_memory` | always, at config-parse time | [Containers and resources](#containers-and-resources) | project |
| `max_time` | always, at config-parse time | [Containers and resources](#containers-and-resources) | project |
| `mei_gnomad_sv` | `mei` — **required** | [Mobile element insertions](#mobile-element-insertions) | project |
| `mei_kmer` | `mei` — **required** | [Mobile element insertions](#mobile-element-insertions) | project |
| `mei_label` 📄 | `mei` — **required** | [Mobile element insertions](#mobile-element-insertions) | project |
| `mei_max_diff_chrom_share` | `mei` | [Mobile element insertions](#mobile-element-insertions) | project |
| `mei_ndd_columns` ✗ | never — gene sets are genetics-viz's | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `mei_ndd_genes` ✗ | never — gene sets are genetics-viz's | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `minibwa` | `alignment`, with `aligner: minibwa` | [Alignment tools and coverage](#alignment-tools-and-coverage) | project |
| `minibwa_index` | `alignment`, with `aligner: minibwa` | [Alignment tools and coverage](#alignment-tools-and-coverage) | project |
| `old_cram_37` | `alignment`, realignment only | [Reference genomes](#reference-genomes) | project |
| `old_cram_38` | `alignment`, realignment only | [Reference genomes](#reference-genomes) | project |
| `old_ref_37` | `alignment`, realignment only | [Reference genomes](#reference-genomes) | project |
| `old_ref_38` | `alignment`, realignment only | [Reference genomes](#reference-genomes) | project |
| `oldref` ✗ | never — you want `old_ref_38` | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `pedigree` | optional — defaults to the cohort's pedigree | [Core paths and identity](#core-paths-and-identity) | cohort |
| `pedigree_conflicts` | always | [Core paths and identity](#core-paths-and-identity) | run |
| `pedigree_strict` | always | [Core paths and identity](#core-paths-and-identity) | run |
| `project_resources` | always, checked at startup — written by the launcher, not by hand | [`resources`](#resources-per-cohort-cpus-memory-and-time) | both |
| `ref` | most steps | [Reference genomes](#reference-genomes) | project |
| `ref_name` 📄 | `alignment` and everything downstream | [Reference genomes](#reference-genomes) | project |
| `ref_par1_end` ✗ | never | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `ref_par1_start` ✗ | never | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `ref_par2_end` ✗ | never | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `ref_par2_start` ✗ | never | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `resources` | always, checked at startup | [`resources`](#resources-per-cohort-cpus-memory-and-time) | both |
| `roh_min_gene_roh_mb` | `roh` | [ROH and inbreeding](#roh-and-inbreeding) | project |
| `sambamba` ✗ | never — samtools sorts | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `samblaster` | `alignment` | [Alignment tools and coverage](#alignment-tools-and-coverage) | project |
| `sampleqc_hom_cutoff` | `sampleqc` | [Sample QC](#sample-qc) | project |
| `sampleqc_relate_block_size` | `sampleqc`, cohorts of more samples | [Sample QC](#sample-qc) | project |
| `sampleqc_label` 📄 | `sampleqc` — **required**; `denovo`, to find the cohort's flags; `genomeqc`, which refuses the same label | [Sample QC](#sample-qc) | project |
| `samtools` | `alignment` | [Alignment tools and coverage](#alignment-tools-and-coverage) | project |
| `scratch` ✗ | never — alignment keeps its temporaries in the task's work directory | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `singularity_cache` | always, at config-parse time | [Containers and resources](#containers-and-resources) | project |
| `singularity_pull_docker_container` ✗ | never | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `skip_alignment` ✗ | never — use `steps` | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `skip_deepvariant` ✗ | never — use `steps` | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `slurm_account` ✗ | never | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `slurm_partition` ✗ | never | [**Inert — does nothing**](#keys-that-look-live-but-are-inert) | – |
| `somalier_sites` | `sampleqc` — **required** | [Sample QC](#sample-qc) | project |
| `steps` | always — **required** | [`steps`](#steps-the-key-that-decides-everything-else) | cohort |
| `svengers_config` | `svengers` — **required** | [SVengers](#svengers) | project |
| `svengers_label` 📄 | `svengers` — **required**; `cnv_coverage`, to find the coverage waves | [SVengers](#svengers) | project |
| `svengers_pon` | `svengers` — **required** | [SVengers](#svengers) | project |
| `svengers_resources` | `svengers` — **required** | [SVengers](#svengers) | project |
| `upd_af_field` | `upd` | [UPD](#upd) | project |
| `upd_label` 📄 | `upd` | [UPD](#upd) | project |
| `vaf_bedgraph` | always — decides what counts as a called sample; `svengers` needs it on | [DeepVariant and GLnexus](#deepvariant-and-glnexus) | project |
| `vep_config` | `annotation` | [Annotation](#annotation) | project |
| `vep_config_name` 📄 | `annotation` and everything downstream | [Annotation](#annotation) | project |
| `wisecondorx_binsize` 📄 | `wisecondorx` | [WisecondorX](#wisecondorx) | project |
| `wisecondorx_predict_args` | `wisecondorx` | [WisecondorX](#wisecondorx) | project |
| `wisecondorx_reference` | `wisecondorx` | [WisecondorX](#wisecondorx) | project |
| `wisecondorx_wave_causes` | `wisecondorx`, with `svengers_label` | [WisecondorX](#wisecondorx) | project |
| `wombat_acmg_ruleset` | `wombat` | [Wombat](#wombat) | project |
| `wombat_config_list` 📄 | `wombat`; `denovo`, to check `denovo_wombat_config` is in it | [Wombat](#wombat) | project |
| `wombat_config_path` | `wombat` | [Wombat](#wombat) | project |
| `work_dir` | always, at config-parse time | [Core paths and identity](#core-paths-and-identity) | project |

## How a parameters file reaches the pipeline

A run is configured in two layers:

| Layer | Where | Notes |
|---|---|---|
| 1. Built-in defaults | the `params { }` block in [`nextflow.config`](../nextflow.config) | Covers 32 of the 50 keys. The other 18 are `null` unless you set them. |
| 2. The parameters file | `-params-file`, via a cohort name or `--params-file` | Where a cohort is configured. |

> **Configure everything in the parameters file.** Nextflow will also accept individual
> parameters on the command line, but do not use them. The parameters file is what gets
> committed, shared and checksummed, so a run configured entirely from it can be reproduced
> from it. A value passed on the command line leaves no trace in the file, and the cohort's
> state record will show a `params_effective_sha256` that does not match the file it names —
> which is exactly the situation that field exists to detect. If a setting needs to change,
> change it in the file.

### Giving the file by cohort name

```bash
ghfc-ngs CANDY_mpx
```

A bare **first** argument is a cohort name, and stands in for its parameters file. Two paths
are tried, in order:

1. `./cohorts/<NAME>/<NAME>.params.yml`, relative to the current directory;
2. `$GHFC_NGS_COHORTS/<NAME>/<NAME>.params.yml`, defaulting to
   `/pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38/cohorts`.

A local copy therefore wins over the shared one. If neither exists the runner stops before
launching Nextflow and prints both paths it tried.

### A project file and a cohort file

The cohorts of a data directory share one `samples/` and one `families/` tree. What shapes
the files there (the reference, the DeepVariant and annotation settings, the Wombat configs,
every label of a family-level step: the keys of scope **project** in the
[index](#every-key-a-to-z)) is one decision for the project, not one per cohort. A project can
say it once, in a parameters file of its own beside `cohorts/`, named after the directory
that holds it:

```
GHFC-GRCh38/
  GHFC-GRCh38.params.yml            the project: data, ref, gnomad_*, vep_*, wombat_*, labels...
  cohorts/
    CANDY_mpx/CANDY_mpx.params.yml  the cohort: cohort_name, steps, extractor_tsvs_list, freq_*...
```

When that file exists, a run started by cohort name reads the two as one. Nextflow takes a
single parameters file, and reads some keys before the pipeline starts, so the launcher
writes the **effective parameters** into the launch directory at every launch,
`runs/<COHORT>/<COHORT>.effective.params.yml`, and passes that:

- the project's keys, then the cohort's;
- a key of scope **project** belongs in the project file only: a cohort file that sets one
  is refused when the run starts, before anything is planned, since its run would build the
  families it shares with other cohorts its own way. Move the key to the project file;
- `resources` may be in both: the project's is applied first (it travels as
  `project_resources`), the cohort's over it, entry by entry, so a family that needs more
  memory is said once for every cohort that lists it;
- two header lines name the files it was written from, and the run records them
  (`params_sources` in the [state file](../COHORT_STATE.md)).

```bash
ghfc-ngs CANDY_mpx --effective-params    # write the file, print its path, stop
```

The run also warns when the project file sets a key of scope **cohort** (`steps`, say, would
then apply to every cohort that sets none), and when either file sets a key of scope **run**.

Without a project file nothing changes: the cohort file is read alone, as is any file given
with `--params-file`.

**Writing the project file of a project that has none.** `scripts/params_split` reads the
cohort files of a data directory and writes the project file and the cohort files they
become, into another directory (`--out`) or, once that has been looked at, in place
(`--in-place`, which keeps each original as `<COHORT>.params.yml.before-split`):

```bash
scripts/params_split /pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38 --out /scratch/split
```

A key of scope project moves to the project file when the cohort files agree on it: every
file that sets it gives one value, and every file that does not set it lists none of the
steps that read it. Otherwise it stays where it is and is listed, for someone to choose:
`--promote KEY` says the one value for every cohort, `--reference COHORT` takes that cohort's
value. Cohort, run and undocumented keys stay in their file; inert keys are dropped. Then
compare each cohort's plan (`ghfc-ngs <COHORT> --dry-run`) with the plan from before: it must
not change.

### Giving the file by path

```bash
ghfc-ngs --params-file my_params.yml
```

`--params-file` takes precedence over a cohort name given on the same command line, and the
cohort name is ignored with a warning.

### Keys read before the run starts

Most keys are read while the workflow executes. These are read earlier, while Nextflow parses
its configuration, and so cannot be changed by anything that happens during the run:

- `work_dir` — becomes Nextflow's `workDir`, falling back to `work`
- `apptainer_cache`, `singularity_cache` — the container cache directories
- `max_memory`, `max_cpus`, `max_time` — the ceilings applied to every process

## `steps`: the key that decides everything else

```yaml
steps: ["alignment", "deepvariant_sample", "deepvariant_family", "annotation", "wombat", "wombat_cohort", "snvs_cohort"]
```

Required, and must be non-empty. A list is the form to use; a comma-separated string
(`steps: "alignment,wombat"`) is accepted and split, which is also what makes `--steps` work on
the command line. Every entry must be one of these twenty:

| Step | Produces |
|---|---|
| `alignment` | CRAMs from FASTQ, or realigned from existing GRCh37/GRCh38 CRAMs, plus coverage bedgraphs |
| `deepvariant_sample` | Per-individual gVCF and VCF, plus VAF bedgraphs |
| `deepvariant_family` | Joint family calls via GLnexus, normalised, plus per-family pedigrees |
| `annotation` | gnomAD frequencies, the rare/common split, VEP, and extra bcftools annotations |
| `wombat` | PyWombat filtering of the annotated BCF, one TSV per config |
| `wombat_cohort` | Every family's wombat TSV concatenated into one cohort table per config |
| `snvs_cohort` | Cohort-level merge of every family's common variants into one BCF |
| `wisecondorx` | CNV/SV calling, per sample then merged per family and per cohort |
| `extractor` | Specific variants pulled out of family BCFs, wombat TSVs or gVCFs |
| `ancestry` | Ancestry components, admixture and polygenic scores, per family and per cohort |
| `roh` | Runs of homozygosity and inbreeding (F_ROH) per individual, genes in ROH, per family and per cohort |
| `expansionhunter` | Short tandem repeat genotypes per sample, merged and classed per family, merged and summarised per cohort |
| `mei` | Mobile element insertions (Alu, L1, SVA) per sample with MEGAnE, joint-called per family with a transmission table, with their cohort frequency and a ranking of every insertion per cohort |
| `cnv_coverage` | Normalised coverage per sample on a fixed bin grid, as a bigWig for genetics-viz, and with `cnv_panel_dir` the cohort's fit against a control panel |
| `cnv_panel` | A versioned control panel, per-bin median and MAD of the controls' normalised coverage, built once from a dedicated controls cohort |
| `svengers` | SVengers' evidence store and raw CNV/SV calls per sample, from the CRAM, the 1 kb depth bedgraphs and the VAF bedgraph, plus each sample's every-MAPQ depth bedgraph |
| `sampleqc` | Relatedness (IBS0, IBS2, KING kinship) against the pedigree within each family and between families, sex and sex-chromosome karyotype, and Mendelian errors, as per-family and cohort tables of flags |
| `genomeqc` | What kind of DNA and library each sample is: EBV genomes per cell (cell lines), read length and PCR (`seq_class`), the sequencing platform, runs and flowcells (from the read names), duplicates, mismatches, insert size and indels in the alignments, from each CRAM's chr20; the share of the CRAM in unplaced reads (non-human DNA), from its index; the chimeric pairs (mates on two chromosomes), from the chr20 stats; each member's SNV and indel profile from the family BCF; per sample, per family and per cohort with flags against each `seq_class`, and the samples whose WisecondorX calls are too noisy or fragmented to trust |
| `mito` | Mitochondrial DNA: each sample's chrM variants with their heteroplasmy level, haplogroup, mtDNA mixture and copy number from its CRAM (gnomAD's Mutect2 recipe), each family's maternal lineage and transmission of every variant from mother to child, and the cohort's samples, sites and artefacts |
| `denovo` | Evidence on every de novo candidate of the Wombat de novo table: region masks, clusters, a pileup of every family member (parental and sibling reads, mosaic child, strand, read quality), parent of origin with Unfazed, and a per-child count against the callable genome, per family and per cohort with recurrence |
| `freq` | Cohort allele frequencies with denominators: each sample's callable mask from its gVCF, each family's counts at its rare variants, and the cohort's accumulators (counts, a per-base AN array, a sites table), updated by what changed rather than rebuilt |
| `upd` | Uniparental disomy segments of every member, with coordinates, type (isodisomy, heterodisomy or mixed), parent of origin and a score, from the family BCF with both parents, one, or none (isodisomy only, from the `roh` tables), per family and per cohort |

### The rule that catches people out

The pipeline looks at what already exists on disk and only does the missing work. But it will
**not silently run a step you did not ask for**: if work is needed for a step that is not in
`steps`, the run stops.

There is one refinement worth knowing, because it is what makes partial runs possible: a
missing prerequisite is only an error when something in *this* run would consume it.

- `alignment` and `deepvariant_sample` are checked unconditionally — if any individual needs
  them and they are not listed, the run fails.
- `deepvariant_family` is only demanded when one of `deepvariant_family`, `annotation`,
  `wombat`, `wombat_cohort`, `snvs_cohort`, `extractor`, `upd` or `denovo` is listed.
- `annotation` is only demanded when one of `annotation`, `wombat`, `wombat_cohort` or
  `snvs_cohort` is listed.
- `wombat` is only demanded when `wombat_cohort` is listed and a cohort table is due, which it
  is whenever a family has no wombat tables yet. A cohort table is only ever merged from every
  family's table, never from part of the cohort.
- `ancestry` is demanded by `roh` for families with no family panel or ancestry table on disk
  under the current `ancestry_panel_name`.
- `expansionhunter` demands nothing. Like `wisecondorx`, it reads the CRAMs, and a sample with
  no CRAM is left out of its family's files, with a warning, rather than sent to alignment.
- `mei` demands nothing either, for the same reason.
- `cnv_coverage` demands nothing either, for the same reason. `cnv_panel` demands
  `cnv_coverage` when the panel is still to be built and a sample with a CRAM has no coverage
  file yet: a panel is only ever built from every sample of the cohort.
- `sampleqc` demands nothing either: it reads the CRAMs, and uses the cnv_coverage JSONs and
  the family `norm.bcf` when they exist or are made in the run, without them otherwise.
- `upd` demands `deepvariant_family`, as above. It uses the cnv_coverage JSONs and the `roh`
  tables when they exist or are made in the run, and does without them otherwise: a member
  with no parent in the family BCF is then reported as skipped, not an error.
- `denovo` demands `deepvariant_family`, as above. It reads the Wombat table of
  `denovo_wombat_config`, made in the run or on disk, and the CRAMs and coverage bedgraphs on
  disk. A family whose table is due while `wombat` is not listed, or with a member still to be
  aligned, waits, with a warning, and is done by a later run.

`snvs_cohort` used to merge the wombat tables too. A parameters file that lists `snvs_cohort`
and not `wombat_cohort` gets a warning at startup, because its cohort wombat tables are no
longer produced.

Every cohort-level file is merged again, from every family, whenever a family that feeds it is
built or rebuilt in the run: the common-variant BCF when a family is annotated, the cohort
wombat tables when a family's wombat tables are written, the cohort WisecondorX BED when a
family's aberrations are annotated, as the ancestry, roh and expansionhunter cohort files
already were. Adding a family to the pedigree is therefore enough to have it in every cohort
file. On a cohort the size of SPARK that means the common-variant merge is redone for each
batch of families added; leave `snvs_cohort` out of `steps` until the last batch to merge it
once. A merge that is skipped, because its step is not listed or the run stopped before it,
is not caught up by a later run that rebuilds no family: delete the cohort file to have it
merged again.

This is why `steps: ["ancestry"]` runs happily on a cohort whose annotation is incomplete:
ancestry reads gVCFs directly and never touches the normalised or annotated call sets. The same
holds for `steps: ["ancestry", "roh"]`, since `roh` reads only what `ancestry` writes.

### Failures you will see

| Message | Cause |
|---|---|
| `ERROR: --data parameter is required` | `data` unset or empty |
| `ERROR: cohort_name parameter is required` | `cohort_name` unset or empty |
| `ERROR: <COHORT>.params.yml sets ..., which is the project's to say` | with a [project parameters file](#a-project-file-and-a-cohort-file), the cohort file sets a key of scope **project**: set it in the project file and remove it from the cohort file |
| `ERROR: --steps parameter is required` | `steps` missing or `[]` |
| `ERROR: Invalid steps specified: ...` | a value outside the twenty above; the message names the offending entries |
| `ERROR: the 'ancestry' step requires ...` | `ancestry` listed without its three required keys |
| `ERROR: the 'roh' step requires ...` | `roh` listed without `ancestry_reference` and `ancestry_panel_name` |
| `ERROR: the 'expansionhunter' step requires ...` | `expansionhunter` listed without `expansionhunter_catalog`, `expansionhunter_catalog_name` or `ref` |
| `ERROR: the 'expansionhunter' step cannot find ...` | the catalog, the thresholds table or the reference's `.fai` does not exist |
| `ERROR: expansionhunter_catalog_name '...' may only hold ...` | a label with a character that cannot go in a file name |
| `ERROR: the 'mei' step requires ...` | `mei` listed without `mei_kmer`, `mei_label`, `mei_gnomad_sv`, `ref`, or the gencode settings `annotation_annotation_path` and `annotation_gencode` |
| `ERROR: the 'mei' step cannot find ...` | the k-mer set or its `.mi`, gnomAD-SV, the gencode GTF, or the reference's `.fai` does not exist |
| `ERROR: mei_label '...' may only hold ...` | as for `expansionhunter_catalog_name` |
| `ERROR: mei_kmer '...' is not a MEGAnE k-mer set (.mk)` | `mei_kmer` does not end in `.mk` |
| `ERROR: mei_max_diff_chrom_share '...' is not a number ...` / `... must be above 0 and at most 1 ...` | `mei_max_diff_chrom_share` is not a share (5% is `0.05`) |
| `ERROR: mei_max_diff_chrom_share needs genomeqc_label ...` | `mei_max_diff_chrom_share` set without `genomeqc_label`, which names the files the share is read from |
| `ERROR: the 'melt' step was replaced by the 'mei' step ...` | `melt` listed: MELT is no longer run; see [Mobile element insertions](#mobile-element-insertions) |
| `ERROR: cnv_cov_bin '...' must be ...`, and the same for `cnv_cov_mapq`, `cnv_cov_round` | `cnv_coverage` or `cnv_panel` listed with a bin, MAPQ or rounding that is not a number of the right kind |
| `ERROR: the reference ... or its .fai does not exist` | `cnv_coverage` or `cnv_panel` listed, and `ref` or its `.fai` is missing |
| `ERROR: the 'svengers' step requires ...` | `svengers` listed without `svengers_label`, `svengers_config`, `svengers_pon`, `svengers_resources` or `ref` |
| `ERROR: svengers_label '...' may only hold ...` | as for `expansionhunter_catalog_name` |
| `ERROR: the 'svengers' step reads the 1000 bp depth bedgraphs, and bin is ...` | `svengers` listed with a `bin` other than `1000`; also refused: `vaf_bedgraph: false`, and `glnexus_bed` set (an exome cohort) |
| `ERROR: the 'svengers' step cannot find ...`, `ERROR: svengers_pon ... is not a zarr panel of normals` | the config, the reference or its `.fai` is missing, or the panel directory has no `zarr.json` |
| `ERROR: svengers_resources ... holds no 1000 bp reference track cache` | the cache was not built beforehand; see [SVengers](#svengers) |
| `ERROR: the 'sampleqc' step requires ...` | `sampleqc` listed without `somalier_sites`, `sampleqc_label` or `ref` |
| `ERROR: the 'sampleqc' step cannot find ...` | the sites VCF, the reference or its `.fai` does not exist |
| `ERROR: sampleqc_label '...' may only hold ...` | as for `expansionhunter_catalog_name` |
| `ERROR: the 'genomeqc' step requires ...` | `genomeqc` listed without `genomeqc_label` or `ref` |
| `ERROR: the 'genomeqc' step cannot find ...` | the reference, its `.fai`, `genomeqc_tr_bed` or `genomeqc_sample_info` does not exist |
| `ERROR: genomeqc_label '...' may only hold ...` | as for `expansionhunter_catalog_name` |
| `ERROR: genomeqc_label and sampleqc_label are both '...'` | the two steps write to the same `qc/` directories, so their labels must differ |
| `ERROR: the 'mito' step requires ...` | `mito` listed without `mito_label` or `ref` |
| `ERROR: the 'mito' step cannot find ...` | the reference or its `.fai` does not exist |
| `ERROR: mito_label '...' may only hold ...` | as for `expansionhunter_catalog_name` |
| `ERROR: mito_annotation ... is not an annotation bundle` | `mito_annotation` set to a directory without `MANIFEST.tsv`, `snv.tsv.gz` or `indel.tsv.gz` |
| `ERROR: the 'upd' step requires ...` | `upd` listed without `upd_label`, `upd_af_field` or `gnomad_file` |
| `ERROR: upd_label '...' may only hold ...` | as for `expansionhunter_catalog_name` |
| `ERROR: the 'freq' step requires ...` | `freq` listed without `freq_label` or `ref` |
| `ERROR: freq_label '...' may only hold ...` | as for `expansionhunter_catalog_name` |
| `ERROR: the 'freq' step cannot find the reference index ...` | the reference's `.fai` does not exist |
| `ERROR: upd_af_field '...' is not an INFO field name` | a field name with a character other than letters, digits and `_` |
| `ERROR: the 'upd' step cannot find gnomad_file ...` | the gnomAD file, or its `.csi` or `.tbi` index, does not exist |
| `ERROR: ... has no INFO/<field> (upd_af_field)`, in a `UPD_FAMILY` task | `upd_af_field` names a field the gnomAD file does not have |
| `ERROR: the 'denovo' step requires ...` | `denovo` listed without `denovo_label`, `denovo_masks`, `denovo_wombat_config`, `vep_config_name` or `ref` |
| `ERROR: denovo_label '...' may only hold ...` | as for `expansionhunter_catalog_name` |
| `ERROR: denovo_masks ... is not a mask bundle` | the directory lacks `MANIFEST.tsv` or `union.bed.gz` and its index: build it with `scripts/denovo/build_mask_bundle` |
| `ERROR: the 'cnv_panel' step requires cnv_panel_version to be set` | `cnv_panel` listed without `cnv_panel_version` |
| `ERROR: cnv_panel_version '...' may only hold ...` / `... is written without its v` | a version that cannot be a directory name, or `v1` where `1` was meant |
| `ERROR: the CNV panel directory ... exists but is incomplete` | a partial `cnv_panel/v<version>/`, from a build that died or a hand edit: it is never overwritten |
| `ERROR: cnv_panel_dir: ...` | `cnv_panel_dir` set to a directory with no readable `panel.json` or no autosomal median bigWig |
| `ERROR: Pedigree file not found: ...` | `pedigree`, or the cohort's default pedigree path, does not exist |
| `... is required for N individuals but not included in steps parameter` | the rule above |

Two of those messages name `--data` and `--steps`. Both do exist as command-line flags, but the
keys they are telling you about are `data:` and `steps:` in the parameters file, which is where
they should be set.

## Key reference

76 keys are read by the code. In the tables below, **no default** means the key is `null` when
omitted — see [the `null` trap](#keys-with-no-default-become-the-string-null). A 📄 marks a key
whose value is **part of output filenames**.

### Core paths and identity

| Key | Type | Default | Needed by | Effect |
|---|---|---|---|---|
| `data` | path | `""` | **always** | Root of the cohort tree. Prefix of nearly every input lookup and every published output. |
| `cohort_name` 📄 | string | *no default* | **always** | Names `<data>/cohorts/<cohort_name>/`, every cohort-level file, and the default pedigree path. |
| `work_dir` | path | *no default* → `work` | — | Nextflow's work directory. Read at config-parse time. |
| `pedigree` | path | *no default* → the cohort's own pedigree | rarely | Only needed for a pedigree kept outside the cohort directory. See below. |
| `pedigree_strict` | boolean | `false` | — | Stop the run on stale family outputs instead of warning. |
| `pedigree_conflicts` | `hold`, `fail` or `overwrite` | `hold` | — | What to do with a family another cohort of the data directory lists with other rows. See below. |
| `clean_stale_families` | boolean | `false` | — | Delete stale family outputs so they are re-called, instead of only reporting them. See below. |
| `steps` | list of strings | `['alignment']` | **always** | See [above](#steps-the-key-that-decides-everything-else). |

`cohort_name` is **required**: the run aborts immediately without it. It names the cohort
directory, is baked into every cohort-level filename, is where the run-state file is written,
and supplies the default pedigree path — so a missing value would otherwise produce
`cohorts/null/null.*` outputs and record nothing about the run.

`pedigree` defaults to the cohort's own pedigree, by convention:

```
<data>/cohorts/<cohort_name>/<cohort_name>.pedigree.tsv
```

This is the same directory that holds the cohort's parameters file and its outputs, so for a
cohort laid out the usual way the key can be left out entirely. Set it only for a pedigree kept
somewhere else. Either way the file must exist, or the run aborts naming the path it tried and
saying which of the two it was.

The list of samples is **not** in the parameters file — it comes from the pedigree.

#### `pedigree_conflicts`: a family two cohorts list differently

The cohorts of a data directory share one `families/` tree, but each has its own pedigree. When
two cohorts list the same family ID with different rows, each cohort's run would write the
family's `{FID}.pedigree.tsv` and redo its family-level steps from its own rows, and the family's
outputs would belong to whichever cohort ran last. So every run reads the other cohorts'
pedigrees first — every `<data>/cohorts/<NAME>/<NAME>.pedigree.tsv` but its own, skipping hidden
directories; one that cannot be read is warned about and left out — and compares each of its
families with theirs.

A **conflict** is a family whose rows differ once the phenotype is dropped: another father,
mother or sex, a member or a dummy added, removed or renamed. A difference in the phenotype
alone is not one: two cohorts may study one family for two conditions. `pedigree_conflicts` says
what to do with a conflict:

| Value | What the run does |
|---|---|
| `hold` (default) | Schedules none of the family's family-level steps: joint call, annotation, Wombat, ancestry and ROH family tables, WisecondorX family merge, ExpansionHunter and MEI family files, sample QC, genome QC, UPD and de novo tables, and its `{FID}.pedigree.tsv`. They are left as they are, and those on disk are read by the cohort merges as they are. Its samples' own steps still run, the extractor too. |
| `fail` | Stops before any work, listing the conflicts. |
| `overwrite` | Writes the family's pedigree file and redoes its family-level steps from this cohort's rows, as before this check existed — for the other cohort to redo again on its next run. |

Each held family is listed in the run summary, under `PEDIGREE CONFLICTS`, one line per other
cohort, each change reading this cohort's value, then the other cohort's:

```
FAM01 differs from OTHER_COHORT: KID01: father 0 -> DAD01
```

and recorded in the cohort's state file as `last_run.pedigree_conflicts` (see
[COHORT_STATE.md](../COHORT_STATE.md)). To release a family, make the two pedigrees agree, or
run the cohort whose rows are right once with `pedigree_conflicts: overwrite`. A held family's
call is never reported as `STALE FAMILY OUTPUTS`, so `clean_stale_families` never deletes it.

The run also warns about **aliases**: samples of one of its families that another cohort lists
under another family ID (dummies aside). They are the same people twice, so their family-level
work is done twice. That costs time but is not wrong, so nothing is held for it.

#### `clean_stale_families`: repairing a drifted cohort

A family whose joint call no longer matches the pedigree has *stale* outputs, and the run reports
it as `STALE FAMILY OUTPUTS`. Each run reads the samples of every called family's `norm.bcf` from
its header and compares them with the family's members in the pedigree, so it sees every kind of
edit made after the call:

- a member added who was never called (no gVCF);
- a member added who already had a gVCF, called alone or in another family;
- a member removed from the family, moved to another, or replaced by another sample.

It does not fix itself — the presence of the family's `norm.bcf` is exactly what stops the
family being re-called. Until it is, the `upd` step leaves out a family whose call holds a sample
the pedigree no longer puts in it, rather than stop the run on it. A `norm.bcf` whose header
cannot be read is reported, and its family is checked only for members with no gVCF.

`clean_stale_families` deletes those families' derived outputs so they are re-called in full:
the `norm.bcf` and its index, the family pedigree, every annotation output, and the wombat
parquet and result TSVs — plus the cohort-level merges built from them. It leaves the
`ancestry/` outputs alone, because those already rebuild themselves, and it never touches
gVCFs, CRAMs or `extractor/` output.

It is a repair flag, not a run setting. Pass it on the command line for the one run that needs
it rather than putting it in a parameters file, where it would silently re-delete on every
future run:

```bash
ghfc-ngs MY_COHORT --clean-stale-families --dry-run   # print every path it would remove
ghfc-ngs MY_COHORT --clean-stale-families             # then actually do it
```

**It refuses families it cannot rebuild.** For each drifted family it checks that every missing
member with no gVCF can reach one — the member already has a CRAM, or an alignment input
resolves for it in `fastq_pattern` / `old_cram_37` / `old_cram_38` — *and* that `steps` contains
the steps that would do the work. A family whose missing members all have a gVCF, or that only
holds samples it should not, needs `deepvariant_family` alone. A family failing either check is left completely untouched and reported with
the reason. This is the point of the flag: deleting a call set that cannot be rebuilt would
leave the cohort worse off than the warning it replaces.

Two things to know about how it is spelled:

- **`--dry-run` is a real dry run.** It maps to Nextflow's `-preview`, and the clean prints
  every path it would remove without deleting anything. `-stub-run` is inert in the same way.
- **The hyphenated form only works through the `ghfc-ngs` wrapper.** Nextflow maps a
  command-line `--clean-stale-families` to `params.cleanStaleFamilies`, never to
  `params.clean_stale_families`; the wrapper translates it. Calling `nextflow run` directly,
  use `--clean_stale_families`. Either spelling is read, so neither silently does nothing.
- **Do not write `--clean-stale-families false`.** A value given to a flag on the command line
  arrives as the *string* `"false"`, which is true. The flag reads `false`, `no`, `0` and the
  empty string as off wherever it can, but the reliable way to not clean is to omit the flag.

### Reference genomes

| Key | Type | Default | Needed by | Effect |
|---|---|---|---|---|
| `ref` | path | `""` | alignment, both deepvariant steps, wombat | The GRCh38 FASTA. WisecondorX no longer reads it (2.2.0 decodes CRAMs without it). |
| `ref_name` 📄 | string | `""` | alignment, anything reading CRAMs | Infix in CRAM names: `<barcode>.<ref_name>.cram`. |
| `old_ref_38` | path | `""` | realignment from legacy GRCh38 CRAMs | Reference the old CRAMs were aligned to, for bazam re-extraction. |
| `old_cram_38` | dir | `""` | as above | Flat directory holding those CRAMs. |
| `old_ref_37` | path | `""` | realignment from GRCh37 CRAMs | As `old_ref_38`, for GRCh37. |
| `old_cram_37` | dir | `""` | as above | Flat directory holding those CRAMs. |

### Input discovery

| Key | Type | Default | Needed by | Effect |
|---|---|---|---|---|
| `fastq_pattern` | glob | `""` | alignment from FASTQ | Glob under `<data>/fastq/`, read as paired-end pairs. |

Alignment needs **at least one** of `fastq_pattern`, `old_cram_37`, `old_cram_38`. With none of
them set and work to do, the run stops rather than quietly aligning nothing. Individuals the
plan schedules but cannot find an input for are named, and the run fails.

Nothing, however, checks that a CRAM directory is paired with its reference: setting
`old_cram_37` without `old_ref_37` realigns against an empty reference path instead of being
rejected. Set the two together.

### Alignment tools and coverage

| Key | Type | Default | Effect |
|---|---|---|---|
| `aligner` | `bwa-mem2` or `minibwa` | `"bwa-mem2"` | The aligner of every alignment task, from FASTQ and for realignment. Anything else stops the run at startup. See below before changing it in a cohort. |
| `minibwa_index` | path | `""` | minibwa's index prefix: the run reads `<prefix>.mbw` and `<prefix>.l2b`. Empty is `ref` itself, which is how `minibwa index <ref>` names them. With `aligner: minibwa` and samples to align, a missing index stops the run before any work. |
| `bwa_mem2` | command | `"bwa-mem2"` | bwa-mem2 executable. |
| `minibwa` | command | `"minibwa"` | minibwa executable. |
| `samblaster` | command | `"samblaster"` | Duplicate marking. |
| `samtools` | command | `"samtools"` | samtools: re-extracting read pairs from old CRAMs, merging units, sorting, writing and indexing CRAMs. |
| `bin` 📄 | integer | `1000` | Coverage bin size, and part of the bedgraph name `<barcode>.by<bin>.bedgraph.gz`. The `svengers` step needs `1000`, SVengers' bin. |

**What each path runs.**

- *From FASTQ*: each unit (a lane's FASTQ pair) is aligned on its own (`ALIGN_UNIT`, an unsorted
  BAM), then `MERGE_UNITS` concatenates a sample's units, marks duplicates with samblaster across
  all of them, and sorts into the CRAM. Duplicates used to be marked lane by lane.
- *Realignment* (`old_cram_37`, `old_cram_38`): `REALIGN_CRAM` streams
  `samtools collate -f | samtools fastq` into the aligner, then samblaster and `samtools sort`,
  in one task. Only primary alignments with both mates are kept, as bazam did; on a test slice
  the two extract exactly the same reads. The aligner is given the library's insert size (`-I`),
  measured first on 5 Mb of the old CRAM, because the pairs arrive in genome order and the
  pairs whose mates were far apart in the old alignment all arrive last: left to estimate it
  batch by batch, bwa-mem2 lost proper pairing on ~1% of the reads, and MAPQ >= 40 coverage in
  pericentromeric regions with them.

**Changing `aligner` in a cohort that has CRAMs already.** Nothing in a file name records the
aligner (only the CRAM's `@PG` header does), so the planner treats every existing CRAM as done
and only new samples get the new aligner. Mixing aligners in one cohort is a batch effect for
anything that compares samples on coverage or mapping quality, above all the WisecondorX
reference and the CNV control panel, which were built from bwa-mem2 CRAMs. minibwa also does not
handle ALT contigs: use it only with a reference without them, such as the GIAB analysis set.

### DeepVariant and GLnexus

| Key | Type | Default | Effect |
|---|---|---|---|
| `deepvariant_haploid` | boolean | `true` | Call chrX and chrY haploid, outside the PARs, on the contigs each sample's coverage sex gives. `false` calls every sample diploid everywhere, as before. GRCh38 only: the run is refused on another reference. See below. |
| `deepvariant_sex_recall` | boolean | `false` | Call chrX and chrY again, haploid, for the samples already called that are diploid where their coverage says haploid, and splice them into their gVCF and VCF. See below. |
| `deepvariant_sex_recall_limit` | integer | `0` | At most this many samples called again in a run, the first by barcode; `0` for all. For a pilot. |
| `clean_ploidy_stale_families` | boolean | `false` | Delete the joint call, annotation and Wombat outputs of the families built before a member's chrX and chrY were called again, so that they are rebuilt. A choice for one run. See below. |
| `glnexus_config` | string | `"DeepVariant_unfiltered"` | GLnexus preset for joint calling. `DeepVariant` applies quality filters; `gatk` is for GATK gVCFs. |
| `glnexus_bed` | path | `""` | BED of the ranges to joint-call, passed to GLnexus as `--bed`. Empty calls the whole genome. For exome cohorts. |
| `vaf_bedgraph` | boolean | `true` | Whether a sample's VAF bedgraph is one of its `deepvariant_sample` outputs. Set `false` for a cohort that arrives as gVCFs only. |

**How many shards.** `MAKE_EXAMPLES` runs one `make_examples` process per thread of its task,
each writing its shard of every file (`--task <i>` on `@<n>` sharded files): its
[`threads`](#resources-per-cohort-cpus-memory-and-time), as many as its cpus (95) unless set.
`CALL_VARIANTS` and `POSTPROCESS_VARIANTS` read the shard count back from the file names, so
the three stages cannot disagree on it; `POSTPROCESS_VARIANTS --cpus` is its own threads. To
run more processes than cores, as DeepVariant's throughput on some hardware may call for, set
both: `MAKE_EXAMPLES: { cpus: 95, threads: 96 }`. Slurm confines the processes to the cores
asked for. The call of chrX and chrY again runs as `MAKE_EXAMPLES_SEX`, 8 cpus and so 8 shards.
`deepvariant_threads` and `deepvariant_sex_recall_threads`, which set the count before, are
[inert](#keys-that-look-live-but-are-inert).

#### The DeepVariant versions

`MAKE_EXAMPLES` runs `google/deepvariant:1.10.0-beta`; `CALL_VARIANTS` and `POSTPROCESS_VARIANTS`
run `1.9.0` (`nextflow.config`). Checked on 2026-12-06 on 1000 Genomes high-coverage genomes
(three father-mother-daughter trios on chr20, chrX and chrY, one whole genome, and NA12878 on chr20
against the GIAB v4.2.1 truth set):

- **The mix gives the calls of 1.9.0 for the three stages**: on four samples, not one genotype
  or GQ differs. Every gVCF of a data directory is therefore one homogeneous set, whichever side
  of the change of 2025-10-29 it was called on.
- **1.10.0 for the three stages is as accurate, and scores heterozygous indels higher.** Against
  GIAB, SNVs are identical (precision 0.99899, recall 0.99590) and indels marginally better (F1
  0.99475 against 0.99456). For the same calls, SNV GQs do not move; heterozygous indels go from a
  mean GQ of 17 to 21.5, and 58% of them reach GQ 20 against 39%. Those calls are right (precision
  above 0.999 in the GIAB regions), so 1.10.0 is the better calibrated; but a genome called with it
  shows about half again as many heterozygous indels above a GQ threshold as one called with 1.9.0.
  It also costs 17% more CPU per genome (`call_variants`).
- **So the version is not changed sample by sample.** A cohort that mixes the two has a batch
  effect on indel counts and on indel de novo candidates. Moving to 1.10.0 means re-calling every
  genome. Its flags differ too: `make_examples` and `postprocess_variants` take
  `--checkpoint_json /opt/models/wgs/model.example_info.json` in place of the small-model
  thresholds spelled out in `make_examples.nf`, as `run_deepvariant --dry_run` prints them.

A `make_examples` shard that fails, fails the task: the task waits for each shard and checks its
exit status.

#### chrX and chrY: `deepvariant_haploid`

DeepVariant is a diploid caller. On a male's chrX and chrY outside the pseudo-autosomal regions
it calls 2,300 to 3,000 heterozygous variants on chrX and about 2,000 on chrY that cannot be.
With `deepvariant_haploid`, `postprocess_variants` is given `--haploid_contigs` and
`--par_regions_bed` (GRCh38's PARs, `modules/deepvariant_sample/resources/GRCh38.par.bed`): a
heterozygous call there becomes the more likely of `0/0` and `1/1`. The genotype stays written as
a diploid one, so nothing that reads the calls changes.

- **Which contigs** (`lib/Karyotype.groovy`). From the sample's coverage sex, the karyotype
  `cnv_coverage` reads off its chrX and chrY ratios: chrX is haploid with one X and at least one
  Y, chrY with at least one Y. So XY and XYY give `chrX,chrY`, XXY gives `chrY`, and XX, X0 and
  every other karyotype none.
- **Any doubt keeps the call diploid**, since a heterozygote called haploid is lost without a
  trace while a diploid call only keeps today's false ones:
  - no coverage JSON, or one whose ratios are not close to whole copy numbers (`ambiguous`);
  - a pedigree sex that disagrees with the coverage;
  - `SEX_AMBIGUOUS` or `X_HET_INCONSISTENT` on the sample in its family's sample QC table, when
    there is one on disk.
- **The coverage comes first.** A sample to call takes its coverage JSON from disk, or from
  this run's `cnv_coverage` when the step is listed: its last DeepVariant task then waits for
  it. With neither, the sample is called diploid and the plan says so. List `cnv_coverage`
  with `deepvariant_sample`.
- **Only `postprocess_variants` takes the flags.** On `make_examples` they change nothing but
  the gVCF's reference blocks: each reaches GQ 50, merges with its neighbours into 1 kb blocks,
  and keeps the lowest depth of the block. Measured on three fathers, their chrX bases at GQ 20
  and depth 10 fell from 84-89% to 27-45%, for identical variant calls.
- **The record.** `<barcode>.ploidy.json`, beside the gVCF, holds the contigs called haploid,
  the karyotype, the two ratios, the pedigree sex and the reason. It is the only trace: no file
  name and no VCF header says how chrX and chrY were called. A gVCF with no record is a call
  from before this, diploid everywhere. Each family's joint call has
  `<FID>.norm.ploidy.tsv` beside it, with its members' haploid contigs as it saw them.
- **Samples already called are not called again.** The plan summary counts those that are
  diploid where their coverage now says haploid, and those a doubt keeps diploid, by reason:
  `coverage ambiguous` (a male with a partial loss of Y reads so), `pedigree sex disagrees`, a
  sample QC flag.

#### Samples already called: `deepvariant_sex_recall`

A sample called before `deepvariant_haploid` is not called again in full. With
`deepvariant_sex_recall`, the run calls its chrX and chrY alone (`make_examples --regions`, about
50 minutes on 8 cores, against a hundred CPU hours for a genome) and writes its gVCF and VCF
again from what it has: the old records of every other contig, the new ones of those two. A
regional DeepVariant call gives, on its contigs, the records of a whole-genome call byte for
byte, so the files are those a whole call would write.

- **Which samples.** Those the plan summary counts as diploid where their coverage says
  haploid, when they also have a CRAM, a gVCF that is a regular file (an imported one is a link
  to someone else's file), and a row in their family's sample QC table that reads the same
  karyotype. The others are counted with the reason. Only upgrades: a sample recorded haploid
  is never called again because its coverage or its pedigree row now says otherwise; that is
  reported, and settled by hand.
- **The checks** (`modules/deepvariant_sample/scripts/sex_splice`). No heterozygous genotype
  may be left outside the PARs on a haploid contig. The files written must hold, contig by
  contig, exactly the records they were built from. Any failure stops that sample, and its
  files are untouched.
- **A refused sample.** The new call must also be the old one made again, exactly: the same
  variant records on chrX and chrY, the same genotypes wherever both calls are diploid (the
  PARs, and the whole of a contig called again diploid), the same bases covered. DeepVariant
  gives the same records from the same reads, so one record of difference says the gVCF was
  not called from the CRAM the sample has now: a sample aligned again after its call, most
  often. Splicing would join two calls of different reads, so nothing is spliced. The sample
  keeps its files, the run goes on with the others and says so, and
  `<barcode>.sexrecall.refused.json` is written beside the gVCF with the reasons and the
  counts. The plan does not call a refused sample again (`not for 1 refused by an earlier
  re-call` in the summary, the barcodes in a warning): the same reads would give the same
  answer. Such a sample is consistent again after a whole call from its CRAM; to have the
  re-call tried once more, remove the file.
- **In place, safely** (`DEEPVARIANT_SEX_PROMOTE`). The new files are copied beside the old
  ones, checked, then renamed over them, index first removed: a reader has the old file or the
  new one, never a part, and an interrupted replacement is redone to the same result. This is
  the one task that writes the data tree without `publishDir`, which deletes a file before
  copying the new one.
- **What it leaves.** `<barcode>.ploidy.json` (`made_by: sex_recall`),
  `<barcode>.sexrecall.report.json` (counts and concordances), and
  `<barcode>.sexchr_before.vcf.gz`, the old variant records of chrX and chrY (a few MB; their
  gVCF records are not kept, a diploid call of the two contigs gives them again exactly, which
  is what the splice has just checked). The
  gVCF and VCF headers gain a `##ghfc_ngs_sex_recall=` line. The VAF bedgraph is made again.
- **What follows by itself:** the `freq` masks and shares, on the next run (a mask older than
  its gVCF is remade). **What does not:** the family's joint call, and existing SVengers calls.

#### Families built before: `clean_ploidy_stale_families`

A family's `norm.bcf`, annotation and Wombat tables are built from its members' gVCFs once, and
nothing rebuilds them when a member's chrX and chrY are called again: they keep that member's
old heterozygous calls there. Such a family is **ploidy-stale**: `<FID>.norm.ploidy.tsv` (or its
absence, for a call from before the records) no longer says what its members' records say. The
plan lists these families under `PLOIDY-STALE FAMILY OUTPUTS`, and does nothing else: their
calls are noisier than they could be, not wrong, and nearly every family has a male.

`clean_ploidy_stale_families` rebuilds them, by the deletion `clean_stale_families` does for a
drifted pedigree (the same files, the same refusal to delete what the run cannot rebuild, the
same rehearsal under `-preview`): list `deepvariant_family`, `annotation`, `wombat` and the cohort
merges with it. A family rebuilt through one cohort leaves the merged tables of the other cohorts
that list it behind: run their merges afterwards.

What it changes, measured on three 1000 Genomes fathers and their daughters (2026-12-06): no
heterozygous call is left outside the PARs; about half of the former ones become `1/1` and half
reference; the father has about 5% more confident hemizygous calls, and 99.7% of his confident
chrX `1/1` SNVs are carried by his daughter. Mendelian errors on chrX do not drop: a call that
was heterozygous fitted any daughter, and one forced to `0/0` or `1/1` can be wrong.

**Exome cohorts and `glnexus_bed`.** A DeepVariant gVCF covers the whole genome with reference
blocks, so without a BED every off-target call reaches annotation and wombat. Give the capture
targets padded by the distance you want to keep around them. GLnexus **rejects overlapping
ranges**, so the BED must be sorted and merged after padding, and if the cohort was captured
with several kits, use the union:

```bash
bedtools slop -i targets.bed -g ref.fasta.fai -b 100 | sort -k1,1 -k2,2n | bedtools merge > targets.pad100.bed
```

The BED is read in place rather than staged, so leaving it empty keeps every existing cohort's
GLnexus tasks exactly as they were. Changing it does not re-call families that already have a
`norm.bcf`: like every other setting, it only applies to what is still to be done.

**gVCF-only cohorts and `vaf_bedgraph`.** The VAF bedgraph is built from the per-sample VCF that
DeepVariant writes next to the gVCF. A cohort imported as gVCFs alone has neither that VCF nor a
CRAM, so with the default a sample can never count as called: the plan sends every one of them
back to alignment and the run stops with "Alignment step is required". With `vaf_bedgraph: false`
a gVCF and its `.tbi` are the whole of `deepvariant_sample`'s output, and a pedigree member with
no gVCF still fails the run, by name. See [`params_example/SPARK.params.yml`](../params_example/SPARK.params.yml).

### Annotation

| Key | Type | Default | Effect |
|---|---|---|---|
| `gnomad_file` | path | *no default* | gnomAD BCF used to add population frequencies. |
| `gnomad_filter_field` | string | *no default* | The INFO field to split on, e.g. `AF` or `AF_genomes`. |
| `gnomad_filter_threshold` | string | *no default* | Frequency cutoff for the rare/common split, e.g. `"0.01"`. |
| `gnomad_split_label` | string | `""` | Label of the rare/common split, part of every file name from the split down: `<fid>.rare.<label>.vcf.gz`, `<fid>.common.<label>.bcf`, `<fid>.common_gt.<label>.bcf`, `<fid>.rare.<label>.<vep_config_name>.annotated.bcf`, the Wombat tables, the cohort merges. Letters, digits, `_` and `-`. Empty keeps the unlabelled names. See [the rare/common split](#the-rarecommon-split). |
| `vep_config` | path | *no default* | The VEP `.ini` configuration file. |
| `vep_config_name` 📄 | string | *no default* | Infix in every VEP-derived filename. Appears in more than twenty path constructions. |
| `annotation_annotation_path` | dir | *no default* | Directory holding the extra annotation files. **Also used by the `wisecondorx`, `roh` and `mei` steps.** |
| `annotation_annotation_list` | list of filenames | *no default* | Files inside that directory, applied with `bcftools annotate`. Names only, not paths. A `.bcf` adds all its INFO fields by CHROM/POS/REF/ALT; a `.bed.gz` adds a flag named after the file; a `.tsv.gz` (tabix-indexed scores by position or interval, e.g. GERP, phyloP) needs `<file>.hdr` (its VCF header lines) and `<file>.cols` (its `bcftools annotate -C` columns, e.g. `CHROM`, `BEG`, `END`, `phyloP241<TAB>max`) beside it. |
| `annotation_gencode` | string | *no default* | Gencode basename used to annotate **WisecondorX** aberrations with genes and exons, the genes of runs of homozygosity, and the consequence of mobile element insertions (its `.annotation.gtf.gz`). |
| `annotation_engine` | `vep` or `fastvep` | `vep` | What annotates the rare variants: `vep` runs VEP with `vep_config` and its LOFTEE plugin; `fastvep` runs fastVEP, then loftee for the LoF fields (below). The output has the same name, `*.rare.<vep_config_name>.vcf.gz`, so give each engine its own `vep_config_name`. |
| `fastvep_transcript_cache` | path | *no default* | fastVEP's compiled transcript models (`fastvep cache`), from `fastvep_gff3`. |
| `fastvep_gff3` | path | *no default* | The Ensembl GFF3 the cache was compiled from: one of the transcript levels below (all, basic, canonical). loftee reads its transcript models from it. |
| `fastvep_fasta` | path | *no default* | Reference FASTA with its `.fai`, for fastVEP and loftee. |
| `fastvep_cache_dir` | dir | *no default* | VEP's cache directory (`homo_sapiens/112_GRCh38`), read for the known variants only: `Existing_variation`, `AF`, `CLIN_SIG`, `PUBMED`. |
| `loftee_gtf` | path | *no default* | The Ensembl GTF of the GFF3's release: the `cds_start_NF`/`cds_end_NF` tags the GFF3 leaves out. |
| `loftee_resources` | dir | *no default* | LOFTEE's data files under their usual names: `gerp_conservation_scores.homo_sapiens.GRCh38.bw`, `loftee.sql`, `human_ancestor.fa.gz` (+ `.fai`, `.gzi`). |
| `loftee_args` | string | `""` | Extra `loftee annotate` options, e.g. `--compat` for the plugin's exact behaviour. |

#### The rare/common split

`GNOMAD_FREQ_FILTER` sends the records with `gnomad_filter_field < gnomad_filter_threshold`, or
absent from `gnomad_file`, to `<fid>.rare.vcf.gz`, the file VEP, the score files, Wombat and `freq`
read; the rest go to `<fid>.common.bcf`, whose `common_gt` copy feeds `snvs_cohort`. A family whose
split files exist is not split again, and the names carry neither the field nor the threshold, so
changing either in place would leave every existing family on the old split.

A new split therefore gets a label, `gnomad_split_label`, which every file from the split down
carries: `<fid>.rare.<label>.vcf.gz`, `<fid>.common.<label>.bcf`, `<fid>.common_gt.<label>.bcf`,
`<fid>.rare.<label>.<vep_config_name>.{vcf.gz,annotated.bcf,annotated.parquet}`, the Wombat tables
and the cohort merges (`<cohort>.common_gt.<label>.bcf`, `<cohort>.rare.<label>.<vep>...results.tsv`).
The labelled files sit beside the unlabelled ones; nothing existing is read or changed. Empty (the
default) keeps the unlabelled names.

The first run with the annotation step binds the label (the empty one included) to its field and
threshold in `<data>/families/annotation_splits.tsv`. A later run asking the same label for another
field or threshold stops with `ERROR: ... Give the new split its own gnomad_split_label`. Change the
row only if you know every family's files were made with the new split. A clean of stale families
(`clean_stale_families`) removes the files of the run's label only, as it removes those of its
`vep_config_name` only.

The legacy migration (`migrate_legacy_formats.nf`) only knows the unlabelled names.

Despite its prefix, `annotation_gencode` belongs to the `wisecondorx`, `roh` and `mei` steps, not to `annotation`.
`annotation_annotation_path` is shared by both.

With `annotation_engine: fastvep`, `FASTVEP_LOFTEE` replaces `VEP_ANNOTATION`: [fastVEP](https://github.com/Huang-lab/fastVEP)
(v0.6.2, its official release binary) annotates the rare variants, then
[loftee](https://github.com/fcliquet/loftee), a reimplementation of the LOFTEE plugin, adds
`LoF`, `LoF_filter`, `LoF_flags` and `LoF_info` to each CSQ entry, with upstream's bugs fixed
(`loftee_args: "--compat"` gives the plugin's exact output). Both run from one image,
`fcliquet/fastvep-loftee:0.0.1`. Everything downstream reads the file as it reads VEP's. What differs:

- fastVEP follows VEP release 116 at start and stop codons, where production's VEP is 115: some
  frameshifts at a stop codon are `stop_lost` alone (not LoF), and a 1-bp insertion before the stop
  is a frameshift. On 36 families, 9 of 4,102 LoF calls go and 23 come, the latter on transcripts
  VEP's 112 cache lacks; where the two annotators agree on the consequence, the LoF fields are equal.
- The CSQ has fastVEP's fields: no `5UTR_annotation` (UTRAnnotator) or regulatory fields, `Feature`
  without its version. The Wombat filters read none of these.
- Wombat's MNV re-annotation (`VEP_MNV_ANNOTATION`) still runs VEP with `vep_config`.

fastVEP has no `--gencode_basic` or `--pick`: the transcripts it reports are the ones in the GFF3.
`/pasteur/appa/scratch/ghfc/scratch-cache/fastvep-loftee/` (mirrored in helix
`references/scratch-cache/`) holds three transcript sets, "levels", for Ensembl 112 (the release of
production's VEP cache, = GENCODE 46) and Ensembl 116 (the latest, = GENCODE 50), with their checksums
and a README:

| Level | `fastvep_gff3` | `fastvep_transcript_cache` | Transcripts 112 / 116 |
|---|---|---|---|
| all | `Homo_sapiens.GRCh38.<rel>.gff3.gz` | `Homo_sapiens.GRCh38.<rel>.all.fastvep.cache` | 254,129 / 646,577 |
| basic | `Homo_sapiens.GRCh38.<rel>.basic.gff3.gz` | `Homo_sapiens.GRCh38.<rel>.basic.fastvep.cache` | 118,684 / 347,669 |
| canonical | `Homo_sapiens.GRCh38.<rel>.canonical.gff3.gz` | `Homo_sapiens.GRCh38.<rel>.canonical.fastvep.cache` | 63,140 / 78,941 |

`loftee_gtf` is the release's own GTF, `Homo_sapiens.GRCh38.<rel>.gtf.gz`, for every level. Give each
level its own `vep_config_name`: the annotated files are named after it.

- **basic** is what production's VEP reports (`--gencode_basic`, release 112).
- **all** adds the transcripts outside GENCODE basic (retained intron, NMD, partial models).
- **canonical** keeps one transcript per gene (`Ensembl_canonical`, every biotype). Its CSQ entries
  are those of an all or basic run with `CANONICAL=YES`, in smaller files.
- **116** carries GENCODE 50's new transcripts: on one family, basic gives 851 LoF entries in 116
  against 217 in 112 (canonical: 74 in both). Its runs are not comparable with production's.
- Every level takes about a minute per family (one family, 8 cores: 112 basic 56 s, 116 all 111 s).

To build a level (with the image's fastVEP, `fcliquet/fastvep-loftee`):

1. Its GFF3: Ensembl's file for all; for basic and canonical, the transcripts with the tag, cut by
   `oracle/fastvep/gff3_basic.py` in loftee: `python3 gff3_basic.py --tag TAG <Ensembl GFF3> | bgzip`,
   with TAG `basic` (Ensembl 116 renamed it `gencode_basic`) or `Ensembl_canonical`.
2. Its cache, with VEP's contig synonyms:
   `fastvep cache --gff3 <gff3> --fasta <fasta> --synonyms <VEP cache>/chr_synonyms.txt -o <cache>`.
3. One `fastvep annotate --hgvs --transcript-cache <cache> ...` run on any small VCF. It adds the
   sequences HGVS needs and writes the cache back, once.

Skip step 3, or `--synonyms`, and every `FASTVEP_LOFTEE` task writes the whole cache back into the
reference directory: `fastvep annotate` saves the cache whenever a transcript in it lacks its
sequence, and without the synonyms the transcripts on unplaced contigs (UCSC names in the FASTA)
never get one. Rebuild the caches whenever the image's fastVEP version changes.

VEP runs in `fcliquet/ensembl-vep:release_115.0-samtools` (`containers/vep`): Ensembl's release 115
image plus samtools. The LOFTEE plugin needs samtools for `human_ancestor_fa`, the ancestral-allele
check behind the `ANC_ALLELE` filter; in Ensembl's own image that check fails silently, so files
annotated before this change never carry `ANC_ALLELE`.

### WisecondorX

| Key | Type | Default | Effect |
|---|---|---|---|
| `wisecondorx_reference` | path template | *no default* | Reference NPZ. The literal text `{binsize}` in it is replaced with `wisecondorx_binsize`. |
| `wisecondorx_binsize` 📄 | integer | *no default* | Bin size, passed to the NPZ conversion and substituted into the path above. |
| `wisecondorx_predict_args` | string | *no default* | Extra flags passed verbatim to `wisecondorx predict`, e.g. `"--zscore 5 --minrefbins 50"`. The pipeline always passes `--seed 1` before them, so two runs on the same `.npz` give the same calls; a `--seed` here overrides it. |
| `wisecondorx_wave_causes` | comma-separated list | `replication_timing,replication_timing_reversed,unexplained` | The causes, in the `svengers` step's wave QC (`svs/svengers/<ID>.<svengers_label>.wave_qc.tsv`), whose coverage wave is divided out of a sample's counts before `wisecondorx predict`, with the track that step fits (`<ID>.<svengers_label>.wave.bedgraph.gz`, made when `svengers_pon` has a wave basis). The sample's own NPZ is left as it is. Empty: never. |

`wisecondorx_reference` and `wisecondorx_binsize` are two halves of one setting:

```yaml
wisecondorx_reference: ".../reference_wisecondorX_hg38_{binsize}_refsize100.npz"
wisecondorx_binsize: 1000
```

resolves to `reference_wisecondorX_hg38_1000_refsize100.npz`. Change the bin size and you are
pointing at a different file, which must exist.

**What makes calls current.** Each predict writes `svs/wisecondorx/<ID>.wisecondorx.json`: the
reference file name, the bin size, the predict arguments, and the wave track divided out (or
null), with the cause it was read from. A sample is predicted again, and its family and the
cohort merged again, when that JSON is missing or names anything other than what this run would
use. Changing `wisecondorx_reference`, `wisecondorx_predict_args` or `wisecondorx_wave_causes`
therefore redoes every sample, and so does a wave QC that appears or changes; calls made before
the JSON existed are all redone once. The step runs after `svengers`, and a sample whose wave QC
that step makes in the same run waits for it.

**The GHFC reference and the wave.** At 1 kb, `reference_wisecondorX_hg38_1000_refsize100_wave504.npz`
is built from the 424 controls of `..._1000_refsize100.npz` plus 40 genomes with a
replication-timing or unexplained coverage wave and 40 with a GC wave (its control list is
beside it). Tested on 25 genomes (2026-12-11), against the reference without them: genomes
without a wave unchanged; GC-wave genomes from 125 to 74 Mb called (median), with their counts
as they are; replication-timing and unexplained waves from 888 Mb to 60 Mb and no chromosome
with |z| > 5, with the wave divided out (126 Mb dividing it out against the old reference).
Dividing the wave out of GC-wave genomes makes them worse with either reference, hence the
default causes.

### Wombat

| Key | Type | Default | Effect |
|---|---|---|---|
| `wombat_acmg_ruleset` | string | `""` | ACMG/AMP evidence ruleset passed to `wombat filter --acmg-ruleset`. When set, every wombat filter call adds 12 `acmg_*` evidence columns and an `acmg_ruleset` column (`<ruleset>/pywombat-<version>`) to the output TSV. The built-in default ruleset is `acmg-svi-2024.1`. Empty disables ACMG annotation. Recorded in the run record. Since pywombat 1.9.0 (the default image), `acmg_partners` (the sample's other variants of the gene, with their phase) is looked up in the family Parquet, so a partner need not be in the table: HIGH or MODERATE impact, SpliceAI of 0.2 or more, or ClinVar (likely) pathogenic, carried at DP ≥ 10 and GQ ≥ 19. A de novo variant and an inherited one have an `unknown` phase. Since 1.9.1, PP3 and BP4 are never given together, loss-of-function variants get no splice criterion, and `acmg_freq` reads the gnomAD allele number as `AN_genomes` + `AN_exomes`: `rare` when gnomAD counts the allele, `absent` with no gnomAD record or no allele among 20,000 or more, `absent_low_coverage` below that. **Setting, changing or removing the ruleset rebuilds every family's Wombat tables**: it is recorded in their inputs snapshot (`wombat/inputs/<table>.inputs.tsv`, a `#acmg_ruleset` line; none when unset, so tables built before are left alone). A table older than the snapshots has none and was built without a ruleset: it is rebuilt too when one is set. Give cohorts that share families the same value, or each cohort's run rebuilds those families in turn. The cohort tables are merged by column name when the family tables' headers differ, so a cohort table never holds rows of two layouts. |
| `wombat_config_path` | dir | *no default* | Directory of PyWombat YAML configs. |
| `wombat_config_list` 📄 | list of filenames | *no default* | One output TSV per entry. Basenames, resolved under `wombat_config_path`. Each **stem becomes part of its output filename**, so renaming a config orphans its previous results. |

### Extractor

| Key | Type | Default | Effect |
|---|---|---|---|
| `extractor_tsvs_list` | list of paths | *no default* | Variant TSVs to extract. Full paths, unlike the two lists above. An empty list leaves the step with nothing to do. |
| `liftover_chain` | path | *no default* | Chain file used when an input TSV is on GRCh37. |

### Ancestry and polygenic scores

| Key | Type | Default | Effect |
|---|---|---|---|
| `ancestry_reference` | dir | `""` | The ancestry-pgs reference bundle. **Required** when `ancestry` is in `steps`. |
| `ancestry_catalog` | path | `""` | PGS weight catalog, SbayesRC layout. **Required** when `ancestry` is in `steps`. |
| `ancestry_panel_name` 📄 | string | `""` | Label baked into every ancestry filename. **Required** when `ancestry` is in `steps`. |
| `ancestry_min_dp` | integer | `10` | Minimum DP (variant records) / MIN_DP (reference blocks) to call a panel site. |
| `ancestry_min_gq` | integer | `20` | Minimum GQ to call a panel site. |
| `ancestry_min_coverage` | string | `""` | Lowers admixture's 0.90 per-sample coverage floor. Empty omits the flag. |
| `ancestry_model` | dir | `""` | A fitted z-score model outside the bundle. Empty uses the bundle's own. |

These three are the only keys in the whole file with a **hard requirement check**: listing
`ancestry` in `steps` without `ancestry_reference`, `ancestry_catalog` and
`ancestry_panel_name` aborts the run before any work starts. Listing `roh` without
`ancestry_reference` and `ancestry_panel_name` does too.

### ROH and inbreeding

| Key | Type | Default | Effect |
|---|---|---|---|
| `roh_min_gene_roh_mb` | number | `1.0` | Only ROH at least this long are intersected with genes. |

`roh` has no keys of its own beyond this one:
- **Reference.** It calls against `ancestry_reference`, which must carry the roh/ tier (ancestry-pgs `bundle/add_roh_tier.py`; bundle ≥ 1.1.0).
- **Inputs.** It reads the ancestry step's family panel and ancestry table, named by `ancestry_panel_name`.
- **Output names.** Its outputs carry `ancestry_panel_name` too. Adding the roh/ tier changes no ancestry result, so it needs no new label. To recompute ROH alone, delete the families' `roh/` directories.
- **What reruns.** A family is also called again when its `inputs.tsv`, the snapshot of who its members' parents are, differs from the one the run builds: `froh.tsv` gives each member's parents, their kinship and the expected inbreeding. An edited sex or phenotype redoes nothing. Tables written before the snapshots are held against the parents their `froh.tsv` names.
- **Gene table.** It is written only when `annotation_gencode` and `annotation_annotation_path` are both set, from `<annotation_annotation_path>/gencode/<annotation_gencode>.{symbol,ensg}.genes.bed.gz`, the same files `wisecondorx` annotates with.

### ExpansionHunter

| Key | Type | Default | Effect |
|---|---|---|---|
| `expansionhunter_catalog` | file | `""` | ExpansionHunter variant catalog (JSON). **Required** by `expansionhunter`. |
| `expansionhunter_catalog_name` 📄 | string | `""` | Label for that catalog in every output file name. **Required** by `expansionhunter`. Letters, digits, `.`, `_` and `-` only. |
| `expansionhunter_thresholds` | file | `""` | Per-locus thresholds table, used to class each allele. Empty leaves the alleles unclassified. |
| `expansionhunter_reviewer` | boolean | `true` | Draw a REViewer read pileup of every genotype of severity high or medium. Needs `expansionhunter_thresholds`, without which nothing is flagged. |

- **The label is the cache.** Nothing on disk records which catalog a call was made with. A new catalog with an existing label reuses the old calls as if nothing had changed, and a new label recomputes every sample. The catalog of the cohort run, `references/GRCh38/expansionhunter/variant_catalog_custom_JMSA_offtargets.json`, goes with `jmsa50`.
- **Thresholds.** A TSV keyed on the catalog's VariantId, with the columns `locus`, `disease`, `inheritance`, `normal_max`, `intermediate_min` and `pathogenic_min` (`.` for none), and two optional ones: `premutation_min`, a class between intermediate and pathogenic (FMR1's 55-200, which causes FXTAS but not fragile X), and `report`, `flag` (the default) or `risk` for a common risk allele that is never more than `info` (TCF4's for Fuchs dystrophy, NIPA1's for ALS). `references/GRCh38/expansionhunter/str_thresholds.stripy.tsv` holds the STRipy values for the cohort catalog, and its README says how they were converted. It is in no file name, but its checksum is in each family's `inputs.tsv`: after changing it, the next run rebuilds every family and the cohort from the existing calls.
- **Severity.** Each genotype row is `high` (pathogenic status), `medium` (premutation) or `info` (intermediate, carrier, or a `risk` locus), one rank lower when an allele past normal is of low confidence: not spanned by 2 reads though short enough to be, longer with fewer than 3 in-repeat reads, at a degenerate motif (GCN) without 2 spanning reads, or at a locus whose reference allele the sample's reads cannot span and whose pathogenic range starts within two read lengths. Older genomes with 100 bp reads (the IP* samples of GHFC-GRCh38) are where most low-confidence calls come from. `flags.tsv` holds the `high` and `medium` rows; the others stay in `genotypes.tsv`. See the README's ExpansionHunter section for every column.
- **Reference and sex.** Each sample is genotyped against `ref`, which must be the reference its CRAM was aligned to and have a `.fai`. The sex comes from the pedigree; unknown sex is genotyped as female, which only matters at chrX loci.
- **REViewer pileups.** A genotype is flagged when its `severity` is `high` or `medium`: the rows of the cohort's `flags.tsv`. Each flagged locus gets `<ID>.<label>.<LocusId>.svg` in the sample's `str/expansionhunter/reviewer/`, beside `<ID>.<label>.metrics.tsv` (REViewer's allele depths) and `<ID>.<label>.phasing.tsv`. The metrics table is written even when nothing is flagged, and is what marks a sample done: a sample is drawn again when it is called or its family table rebuilt, so after a thresholds change the rebuilt tables redraw their members. SVGs of loci no longer flagged are left in place. Calls made before the step are drawn from the realigned reads beside them, which must be sorted and indexed; one without them is reported and skipped.
- **Calls made before the step.** `scripts/expansionhunter/eh_label_existing` gives unlabelled calls (`<ID>.vcf`, `<ID>.json`, `<ID>_realigned.bam`) the label, after checking that each VCF holds exactly the catalog's variants. Without `--apply` it only reports.

### Mobile element insertions

The `mei` step calls mobile element insertions with [MEGAnE](https://github.com/fcliquet/MEGAnE), the fork that calls SVAs (v1.2.0, image `fcliquet/megane:1.2.0`). It replaced the `melt` step: listing `melt` stops the run.

| Key | Type | Default | Effect |
|---|---|---|---|
| `mei_kmer` | file | `""` | The reference's MEGAnE k-mer set (`.mk`), with its index (`.mi`) beside it. **Required** by `mei`. |
| `mei_label` 📄 | string | `""` | Label for the calls in every output file name. **Required** by `mei`. Letters, digits, `.`, `_` and `-` only. |
| `mei_gnomad_sv` | file | `""` | gnomAD-SV sites VCF, for the population frequency of each insertion (`GRPMAX_AF`, else `AF`, within 50 bp). **Required** by `mei`. |
| `mei_max_diff_chrom_share` | number | `""` | Leaves out of the step every sample whose chr20 reads have a larger share with their mate on another chromosome (genomeqc's `diff_chrom_share`, e.g. `0.05`). Empty leaves none out. See *Chimeric libraries* below. |

- **The k-mer set** is built once per reference, from the reference itself (which needs its `.fai`), with the image's `build_kmerset` (about 15 minutes):
  ```bash
  apptainer exec docker://fcliquet/megane:1.2.0 build_kmerset -fa GRCh38.fasta -prefix GRCh38 -outdir megane_kmer
  ```
  It writes `GRCh38.mk` and `GRCh38.mi`; give `mei_kmer` the `.mk`. MEGAnE's BLAST database and RepeatMasker annotation are those of the 1000 Genomes GRCh38 reference, built into the image; their main chromosomes are those of any GRCh38.
- **The label is the cache**, as for ExpansionHunter. Give a new label to a new MEGAnE version or new settings: nothing on disk records which version made a call.
- **Reference.** Each sample is called against `ref`, which must be the reference its CRAM was aligned to. A CRAM whose contigs are not all in `ref` (aligned to `1` rather than `chr1`, say) fails at once and is not retried. CRAM 3.1 is read as it is.
- **Resources.** A 30-40x genome takes 1 to 4 hours on 4 CPUs and up to 8 GB of memory; it asks for 12 GB and 12 h, with 12 GB and 12 h more on each of two retries after running out of memory or time (so at most 36 GB and 36 h; then it is left out, with a warning). MEGAnE catches the kill of a process it runs out of memory (its genome-wide `blastn`) and exits 1: the task then exits 137 so that it is retried as well. A chimeric library is the usual cause of both; see *Chimeric libraries* below. Each sample publishes, beside its two VCFs, about 60 MB of the intermediate files the family joint calling reads.
- **Chimeric libraries.** A library with many chimeric reads makes MEGAnE run for a day or more, or run out of memory, and its calls are mostly noise: in CANDY_mpx the three genomes with 4.3-5.4% of their chr20 reads paired across chromosomes had 370-834 PASS calls no other genome has, against a median of 4. `mei_max_diff_chrom_share` leaves out every sample above it, as one with no CRAM is: it is not called, a call it already has is not used, its family is joint-called without it (a parent left out makes its child's insertions `parent_ungenotyped`, never `absent_in_parents`), and the cohort does not wait for it. The share is genomeqc's: read from `<ID>.<genomeqc_label>.chimeric.tsv`, or from the `.stats.txt` it is computed from for a sample measured before that table existed; a sample with neither is called. The platform medians are 1.1-2.1%, and `0.05` left out three genomes of CANDY_mpx; a lower value starts to leave out usable ones (at 4.3%, one with 614 private calls and one with 64). Shares just under it can still be noisy, and other causes too: compare a sample's private calls with the cohort's. The plan lists the samples left out, with their share; the families and the cohort files name them in their `inputs.tsv`, so changing the value, or a sample measured since, rebuilds those it changes, from the calls on disk.
- **Noisy libraries.** A library can pass the chimeric threshold and still give noise: the cohort scoring counts each sample's private calls (PASS insertions no other sample has within 50 bp, same class) in `<cohort>.<label>.samples.tsv`, and flags a sample above 10 times the cohort's median and above 200 (`private_excess`; its candidates rows carry `sample_flag` `private_excess`). In CANDY_mpx (518 genomes) the median was 4 and the 99th percentile 96. The flag caught four libraries, at 369 to 19,814, each with two to three times the usual old-subfamily calls: two the chimeric threshold already leaves out, one below it, and one with an ordinary chimeric share. The highest genome that looked normal had 134, a founder with no parent in the cohort, so 100 would have flagged it. The cut-offs are the script's defaults, not parameters. A cohort scored before this table existed is scored again on its next `mei` run.
- **Family joint calling.** MEGAnE's `joint_calling_hs` merges the members' insertions and genotypes every member at every site from those files, without reading the CRAMs again: a member is `0/0` at a site it was looked at and lacks, rather than simply missing. The transmission table checks each child's PASS Alu, L1 and SVA insertions against the parents' joint genotypes and their own calls of any class within 100 bp (an SVA is often called Alu or L1 in a parent), and flags those in centromeres and the acrocentric short arms (`modules/mei/resources/GRCh38.mei_mask.bed`, the UCSC acen, gvar and stalk bands with 50 kb on each side), where calls found in a child alone are artefacts.
- **Genes.** The cohort scoring reads its transcripts from `<annotation_annotation_path>/gencode/<annotation_gencode>.annotation.gtf.gz`, the GTF the `roh` and `wisecondorx` BEDs were made from, so `mei` needs those two keys set too. Each insertion gets, for each gene it falls in or lies within 1 kb upstream of, the consequence on the gene's MANE Select transcript when it falls in that one (an exon or an intron), else on the gene's most severe transcript (ties to Ensembl canonical); of the genes, the most severe. An exon of a minor transcript that lies in the MANE transcript's intron is thus `intron`, not `utr5` or `coding`; `worst_consequence` keeps the most severe consequence over every transcript. The consequences: `coding`, `splice_region` (in an intron, at most 50 bp from an exon: donor, acceptor, polypyrimidine tract and most branch points), `utr5`, `utr3`, `noncoding_exon`, `intron`, `upstream`, `intergenic`; with the transcript, the exon or intron number and, in an intron, the distance to the nearer exon.
- **Element.** `me_strand` is the inserted element's strand on the reference, from MEGAnE's `INFO/MEI` (or the element junction, or the poly-A side, of a one-sided call): `+` reads in the reference's direction, its poly-A tail on the right, which the poly-A side of the cohort's one-sided Alu calls confirmed in 99.8% of them. `orientation` is `sense` or `antisense` to the transcript: a sense insertion can add a polyadenylation signal, an antisense one cryptic splice sites. `element_span` and `element_length` are the consensus positions the insertion holds, 5' to 3', for a call with both junctions: a 5' end near 0 is a full-length element. `full_length` says it for L1 (`yes`, `no`, `.` for another class or nothing to tell): a call with both junctions whose 5' end is below 50, or a one-sided call (an element junction and a poly-A side) whose element junction is below 50 on `+` or below 150 on `-`, where MEGAnE reports the far end of the clipped reads rather than the junction; 3' fragment consensuses (`_3end`, `_orfN`) are skipped. Its 5' and 3' ends together mark an insertion as real and complete; a full-length L1 is also the one that can carry its own promoter and splice sites into a gene. `tsd_length` and `polya` are the two marks of an insertion by target-primed reverse transcription: `tsd_length` is MEGAnE's `HOMLEN`, the bases its two junctions overlap (a real insertion mostly has 5 to 24; 0 when they don't overlap); `polya` is `yes` for a one-sided call with its poly-A junction, or a call with both junctions whose element 3' end is within 5 bp of its consensus's A tail or past it (`modules/mei/resources/megane_dfam32_polya_tails.tsv`, built from MEGAnE's Dfam 3.2 library by `scripts/mei/build_megane_polya_tails`), `no` when that end stops short, `.` otherwise.
- **Subfamily age.** `subfamily_age` is `human_specific` (L1HS, AluYa5, AluYa8, AluYb8, AluYb9, SVA_E, SVA_F, SVA_F1), `young` (the other AluY subfamilies, SVA_D: older but still active) or `old` (AluS, AluJ, the Alu monomers FRAM, FLAM, FAM and BC200, L1PA2 and older L1, SVA_A to SVA_C: no longer active in humans), `.` for another or no name. Validated de novo insertions come from active subfamilies (Feusier et al. 2019), so an `absent_in_parents` call of an `old` subfamily is more likely a parent's missed call or a misassigned subfamily than a new insertion.
- **Transmission.** The candidates table carries each child's `transmission` from its family's table (`absent_in_parents` is a de novo candidate), and `masked` for every insertion in the mask BED. The cohort files are therefore also rebuilt when a family is joint-called again.
- **Long-read catalogs.** `longread_af` is the highest frequency, within 50 bp and of the same class, of the insertions of `modules/mei/resources/GRCh38.longread_mei.tsv` (0 when none). Long reads resolve many polymorphic insertions that short-read catalogs such as gnomAD-SV miss, so an insertion absent from gnomAD-SV but present there is a known polymorphism. The table holds two catalogs, one line per insertion and catalog (`source`): HGSVC3's 12,612 non-reference Alu, L1 and SVA insertions of 65 genomes assembled from long reads (Logsdon et al. 2025), with their frequency over the called haplotypes, and the 1000 Genomes ONT panel's 31,164 (Schloissnig et al. 2025): the SVAN-annotated solo, partnered and orphan Alu, L1 and SVA insertions, with their frequency over 967 genotyped genomes, lifted from T2T-CHM13 to GRCh38 with UCSC's chain (138 that do not lift are left out). HGSVC3 sees each genome more completely, the ONT panel sees rarer insertions. `scripts/mei/build_longread_mei_sites` builds it from HGSVC3's `MEI_Callset_GRCh38` table, the panel's `final-vcf.unphased.SVAN_1.3.vcf.gz` and `final-vcf.unphased.vcf.gz`, and `hs1ToHg38.over.chain.gz`. It is not in the score.
- **Known pathogenic insertions.** `known_pathogenic` lists the ClinVar IDs of the pathogenic or likely pathogenic mobile element insertions within 50 bp of the insertion, of the same class or of an element ClinVar names no class for (`.` for none). They are read from `modules/mei/resources/GRCh38.clinvar_pathogenic_mei.bed`, which `scripts/mei/build_clinvar_mei_bed` builds from ClinVar: a record is an insertion when its name carries a token (`insAlu`, `insL1`, `insSVA`...), the accession of an inserted sequence whose GenBank title names the element, or an inserted sequence that holds SVA hexamers or shares an 18-mer with the L1 3' end or the Alu consensus. It flags a known disease insertion at its exact locus; what a gene is worth is left to genetics-viz. Rebuild the BED and commit it to take in new ClinVar records; the cohort tables pick it up as they are rebuilt.
- **Scoring.** The cohort's candidates table ranks every PASS Alu, L1 and SVA insertion by `2(1 - gnomAD AF) + 2(1 - cohort AF) + impact (1 exonic: coding, UTR or non-coding exon; 0.5 genic: splice region or intron) + 0.5 (high-confidence genotype)`, the weights of the cohort's first MEI analysis, with MEGAnE's `CN_conf` in place of MELT's ASSESS and without its NDD gene term: gene sets are genetics-viz's, from GeneTrek, and change without the calls changing. `mei_ndd_genes` and `mei_ndd_columns` are no longer read ([inert](#keys-that-look-live-but-are-inert)). None of these settings is in a file name: the cohort files are rebuilt whenever a sample is called or a family joint-called, or after you delete them.
- **What reruns.** A family is also joint-called again when its `inputs.tsv`, the snapshot of who its members' parents are, differs from the one the run builds or is missing: the transmission table reads each child against its parents. An edited sex or phenotype redoes nothing.
- **MELT's calls** stay where they are (`mei/melt/`), untouched; the `mei` step writes under `mei/megane/`.

### CNV coverage and control panel

| Key | Type | Default | Effect |
|---|---|---|---|
| `cnv_cov_bin` 📄 | integer | `250` | Bin size in bp. Part of the tag `cov_b<bin>q<mapq>` in every file name. |
| `cnv_cov_mapq` 📄 | integer | `1` | Minimum mapping quality of the reads counted (mosdepth `-Q`). Part of the tag. |
| `cnv_cov_round` | number | `0.01` | Precision the normalised values are stored at. Coarser makes smaller bigWigs. Not in the tag. |
| `cnv_cov_correct` | boolean | `true` | Also write each sample's corrected coverage, tag `cov_b<bin>q<mapq>c`: GC and, when `svengers_label` names a call with a coverage wave, that wave divided out. With `cnv_panel`, also build the corrected panel `v<version>c/` from it. |
| `cnv_cov_gc_window` | integer | `1000` | bp of sequence, centred on a bin, its GC fraction is taken over for the corrected coverage. 1,000 left less 100 kb noise than 500 in GHFC genomes with a GC wave. |
| `cnv_panel_dir` | directory | `""` | A panel version directory, `.../cnv_panel/v<version>`, to fit the cohort against. Empty: no fit. |
| `cnv_panel_version` 📄 | string | `""` | The version `cnv_panel` builds, as `cohorts/<cohort_name>/cnv_panel/v<version>/`. **Required** by `cnv_panel`. Letters, digits, `.`, `_` and `-`, without a leading `v`. |
| `cnv_panel_max_fit_mad` | number | `0.3` | Controls whose fit MAD is above this are left out of the panel, which is then computed again. |

genetics-viz reads these files directly, so their names, keys and values are a contract with it.

- **Per sample** (`cnv_coverage`, any cohort): `samples/{S1}/{S2}/<ID>/coverage/<ID>.cov_b<bin>q<mapq>.bw` and `.json`. mosdepth bins the CRAM (`-n --fast-mode --by <bin> -Q <mapq>`, its default flag filter, so duplicates, secondary and QC-fail reads are out). Only chr1-22, chrX and chrY are kept, and every bin is written, zeros included, on mosdepth's grid: from 0, the last bin of each contig truncated. A bin holds `2 × depth / autosomal_median`, rounded to `cnv_cov_round`, where the autosomal median is that of the chr1-22 bins with depth above 0. So a normal autosome reads about 2, a heterozygous deletion about 1, a homozygous one 0. The JSON gives the median, `frac_autosomal_bins_zero`, and `chrX_ratio` and `chrY_ratio`, about 1/0 for XX and 0.5/0.5 for XY: the median normalised value over non-PAR chrX bins with coverage, and over the non-PAR chrY bins that are less than half N in the reference, each halved.
- **The panel** (`cnv_panel`, only in the controls cohort's file): `cohorts/<cohort_name>/cnv_panel/v<version>/` holds `panel.cov_b<bin>q<mapq>.<group>.<stat>.bw` for the groups `autosomes`, `XX` and `XY` and the stats `median` and `mad` (unscaled), with `panel.json` and `controls.tsv`. Each control is fitted against the median of the others (the MAD of the log2 ratio over the autosomes). Controls above `cnv_panel_max_fit_mad` are excluded, and the panel is computed once more without them. A control enters `XX` or `XY` only when its pedigree sex and its coverage sex agree; a mismatch, an aneuploidy or an unknown sex keeps it in `autosomes` only. `controls.tsv` says what happened to each one, and why.
- **A panel version is built once.** A complete `v<version>/` counts as done and is never rebuilt or overwritten, even if the cohort has gained samples since (the run warns about them): set a new `cnv_panel_version` for that. A partial one stops the run. The directory is self-contained, to be referenced as it is by other cohorts and genetics-viz.
- **The fit** (`cnv_coverage` with `cnv_panel_dir`): `cohorts/<cohort_name>/coverage/<cohort_name>.cov_b<bin>q<mapq>.panel_v<version>.fit.tsv`, one row per family and sample, with its fit MAD against the panel, sex and ratios. It is rebuilt whenever a sample's coverage is, and when its `fit.inputs.tsv`, the snapshot of the family and pedigree sex of every sample with coverage, differs from the one the run builds or is missing. A panel of another tag is skipped, with a warning.
- **Corrected coverage** (`cnv_cov_correct`, `cnv_coverage`): `<ID>.cov_b<bin>q<mapq>c.bw` and `.json` beside the raw files, made from them (`cnv_coverage correct`). Regional GC is divided out: each bin's GC fraction over `cnv_cov_gc_window` bp, the median value per 1 % GC stratum of the autosomal bins with coverage, interpolated, over the overall median. Then, when `svengers_label` names a call whose `svengers wave-qc` fitted a coverage wave (`svs/svengers/<ID>.<label>.wave.bedgraph.gz`, made by the `svengers` step when `svengers_pon` carries a wave basis), that wave is divided out too, interpolated between its 100 kb bins as SVengers applies it. The result is scaled back to an autosomal median of 2. The JSON says which wave was used (`wave_source`, null for GC alone) and gives the GC and wave amplitudes and the 100 kb noise raw, after GC and after both. A sample is corrected again when its raw coverage is, when the `svengers` step makes its wave in the same run, and when the wave its JSON names is not the one there is now; one waiting for a wave the run then does not make is left for the next run. The tag ends in `c` so that genetics-viz divides it only by the corrected panel: the raw panel's median carries the cohort's average GC bias.
- **Corrected panel** (`cnv_cov_correct`, `cnv_panel`): `cohorts/<cohort_name>/cnv_panel/v<version>c/`, the same panel built from the corrected coverage, with the tag `cov_b<bin>q<mapq>c`. Built once, like the raw one, and independently of it: a complete raw `v<version>/` does not stop the corrected one from being built. With `cnv_cov_correct`, `cnv_panel_version` may not end in `c`.
- **The tag is the cache.** Changing `cnv_cov_bin` or `cnv_cov_mapq` makes new files beside the old ones. `cnv_cov_round` is not in the tag, so changing it leaves the existing samples as they are: delete their `coverage/` files to have them written again.
- **Reference.** The coverage is measured against `ref`, which must be the reference the CRAMs were aligned to and have a `.fai`. The PAR coordinates are those of GRCh38.

### SVengers

| Key | Type | Default | Effect |
|---|---|---|---|
| `svengers_label` 📄 | string | `""` | Label in every output file name, the only record of how a sample was called: encode the image version, store schema and panel, e.g. `sv3dev_s08p03`. **Required** by `svengers`. Letters, digits, `.`, `_` and `-` only. A new label calls every sample again. |
| `svengers_config` | file | `""` | The site TOML of SVengers (its `configs/ghfc.toml`): the exclusion BED, segmental duplications, LCR and population-coverage tracks, and `[segment] pon_mode`. Its `[reference] fasta` is overridden by `ref`. **Required**. |
| `svengers_pon` | directory | `""` | The panel of normals, a zarr directory (schema 0.3), built from founders sequenced and aligned like the cohort. **Required**. |
| `svengers_resources` | directory | `""` | SVengers' reference track cache (GC and N fraction per 1 kb bin, `reftracks_<ref>_1000_<contigs>.npz`). Built once beforehand, by one `svengers call` with the directory writable, then read-only: the run refuses to start without it. **Required**. |

What runs, for each sample with a CRAM and no complete call under the label (`workflows/svengers.nf`):

- **Depth tracks.** SVengers reads two 1 kb median depth bedgraphs, made by the alignment's `MOSDEPTH` process with two MAPQ thresholds: `sequences/<ID>.by1000.bedgraph.gz` (`-Q 40`, the alignment's) and `sequences/<ID>.by1000.q0.bedgraph.gz` (`-Q 0`, every MAPQ, made by this step), each with a `.tbi`. The step makes the every-MAPQ track of each sample to call that lacks it, and the MAPQ 40 one when it is missing and the run's `alignment` does not make it. Same command otherwise: `mosdepth -b 1000 -n -x -m`, mosdepth's default flag filter.
- **B-allele fraction** from `sequences/<ID>.vaf.bedgraph.gz`, the VAF bedgraph `deepvariant_sample` writes from the DeepVariant VCF with vcf2bedgraph: PASS sites with QUAL ≥ 30 and DP ≥ 10, SNVs, indels and multiallelic sites alike. A sample without one, and none made in this run, is not called (a warning lists them): without BAF the store would have to be redone.
- **`svengers call`** on SVengers' fast path: the CRAM is scanned for junction evidence only, depth comes from the tracks, the panel normalises it. Outputs in `samples/{S1}/{S2}/<ID>/svs/svengers/`: `<ID>.<svengers_label>.evidence.zarr/` (the evidence store), `<ID>.<svengers_label>.svengers.vcf.gz` and `.tbi` (the raw calls), `<ID>.<svengers_label>.call.log`.
- **Done** means the VCF and its index are non-empty and the store's root attribute `complete` is true, which SVengers sets only once `call` has finished.
- **Wave QC** (`svengers wave-qc`, SVengers 3.0.0.dev2 on), on every new call and on every call on disk without one: `<ID>.<svengers_label>.wave_qc.tsv`, one row of coverage-wave scores before and after the wave correction, 100 kb noise before and after, the wave's amplitude, its fit on regional GC and replication timing (the config's `reference.replication_timing`) and a `cause` (`none`, `gc`, `replication_timing`, `replication_timing_reversed`, `unexplained`), for genetics-viz's sample QC. When `svengers_pon` carries a wave basis (`svengers pon wave`), also `<ID>.<svengers_label>.wave.bedgraph.gz`, the fitted wave per 100 kb (log2 of the factor), which the corrected coverage of `cnv_coverage` divides out. A store called with that basis keeps the coefficients its call fitted; any other is fitted on `svengers_pon`'s basis.
- **Samples without a CRAM** are left out, with a warning, as for `mei`. Whole-genome cohorts only: `bin` other than `1000`, `vaf_bedgraph: false` or `glnexus_bed` set stop the run.
- **Failures.** A task killed for memory or time is retried with 24 GB more (12, 36, 60 GB); any other failure is left as it is, so one genome does not stop a backfill, and the next run plans the sample again.

Per sample only for now: filtering, the family and cohort stages and the export genetics-viz reads come with SVengers 3.0, see `documentation/svengers_step_plan.md`.

### Sample QC

| Key | Type | Default | Effect |
|---|---|---|---|
| `somalier_sites` | file | `""` | somalier's sites VCF for `ref`: for GRCh38, `sites.hg38.vcf.gz` from somalier's README (17,384 autosomal SNPs, 365 on chrX, 17 on chrY). **Required** by `sampleqc`. |
| `sampleqc_label` 📄 | string | `""` | Label for the extracts and tables in every output file name. **Required** by `sampleqc`. Letters, digits, `.`, `_` and `-` only. One label per sites file, e.g. `somalier_hg38`. |
| `sampleqc_hom_cutoff` | number | `0.1` | `somalier relate` calls a site homozygous when its alternate allele fraction is below this, or above 1 minus it (somalier's `SOMALIER_AB_HOM_CUTOFF`, 0.01 by default). Above 0 and below 0.3, where hets start. Changing it redoes every family and the cohort. |
| `sampleqc_relate_block_size` | integer | `10000` | A cohort of more samples with an extract is related in blocks of at most this many, one task (`SAMPLEQC_RELATE_BLOCK`) per pair of blocks, instead of one `somalier relate` of every sample: that holds four n x n tables of counts, about 160 GB for 142,000 samples. 2 or more. No WGS cohort reaches it; changing it does not redo the cohort tables. |

The step is report-only: nothing downstream reads its flags. Read the `flags.tsv` tables, fix the
pedigree, and the next run redoes the families that changed.

- **Per sample:** `samples/{S1}/{S2}/<ID>/qc/somalier/<ID>.<label>.somalier`, somalier's counts at its sites, from the CRAM, independent of the variant calls. The sample name inside is the barcode, whatever the CRAM's read group says.
- **Per family:** `families/{S1}/{S2}/<FID>/qc/<FID>.<label>.{samples,pairs,flags,inputs}.tsv`.
  - `pairs.tsv` has one row per pair of members, with IBS0, IBS2, their ratio, the KING-robust kinship `(shared_hets - 2 ibs0) / hets_ab`, both samples' heterozygous sites at the sites both are called, somalier's relatedness, the expected kinship and relationship from the pedigree, the observed relationship, and, for a parent and child, the opposite-homozygote rate in the family BCF.
  - `samples.tsv` has one row per member, with the pedigree sex, the inferred sex and karyotype, the X and Y copy numbers (from the cnv_coverage JSON when there is one, from somalier's depth otherwise), the X heterozygosity, the depth, the het/hom-alt ratio, the CHARR contamination estimate with the sites it used and somalier's own, the trio's Mendelian error rate, and the flags it carries.
  - `flags.tsv` has one row per flag: `level, family_id, sample_a, sample_b, flag, severity, evidence`.
- **Per cohort:** `cohorts/<cohort_name>/qc/<cohort_name>.<label>.{samples,pairs,flags,inputs}.tsv` and `.html`. These are the family tables concatenated, plus the pairs of different families related at the third degree or closer (but those of a sample with CHARR of 0.05 or more) and the cohort-level flags. The HTML is somalier's interactive plot of every pair.
- **Cohorts of more than `sampleqc_relate_block_size` samples** (SPARK's exomes) are related in blocks: the samples, sorted, in near-equal blocks of at most that many, and each pair of blocks one `somalier relate`, with the same homozygous cutoff. Each task keeps, as somalier writes them, the pairs with one sample in each block (and those within a block, from the one task told to keep them, so every pair is kept once) at the third degree or closer, and a seeded random sample of clearly unrelated pairs, 200,000 over all tasks, for the IBS0 yardstick. The kinships are the same as one relate's; only the HTML is lost, replaced by a page that says so. The cohort tables wait for every block pair, and are not written if one fails. For 142,358 samples: 15 blocks of 9,491 at most, 105 tasks of about 19,000 samples each, given 16 GB.
- **Genotypes.** somalier relate calls a site at depth 7 or more: het when the alternate allele fraction is within 0.3-0.7, homozygous when it is below `sampleqc_hom_cutoff` or above 1 minus it, unknown otherwise. With somalier's own 0.01, a single stray read at 40x loses a homozygous site; the fewer a sample keeps, the fewer opposite homozygotes it shows and the higher its kinship with everyone, so noise and contamination read as relatedness. On a 2,672-sample cohort it made 142,000 cross-family pairs third-degree relatives; at 0.1, the unrelated pairs centre on 0, and the third degree is reached only by contaminated samples and by about 120 pairs of admixed ones.
- **Relationship classes** (KING): duplicate/MZ above 0.354; first degree 0.177-0.354, parent-offspring when IBS0/IBS2 is below 0.01 and full siblings otherwise; second degree 0.0884-0.177; third degree 0.0442-0.0884; unrelated below. A pair with fewer than 2,000 sites called in both is `low_confidence` and is never flagged.
- **Missing parents.** A parent written `0` is one not in the pedigree, not someone else: the expected kinship is the least the pair can have. A pair observed more distant than expected contradicts the pedigree; one observed closer is related beyond what it records (`RELATED_BEYOND_PEDIGREE`, `CONSANGUINITY`), unless they are first-degree relatives who both have both parents recorded. Siblings who share one recorded parent, the other missing for either, may be full or half siblings.
- **Dummy members.** A `DUMMY_` member of the pedigree (see the README's pedigree section) has no extract and no row in any table, but the expected kinships go through it: MZ twins given the same dummy parents are siblings, so `MZ_TWIN_CANDIDATE` rather than `DUPLICATE_OR_MZ`, and an aunt joined to a parent by dummy grandparents is expected at the second degree. A dummy parent is written `0` in somalier's own pedigree, and has no genotypes for the Mendelian counts.
- **Across families.** KING's estimator assumes one homogeneous population: two admixed samples of similar ancestry reach 0.08 unrelated, so a cross-family third degree is information. A pair at the second degree or closer is `high` only when its IBS0/IBS2 is at most 0.6 times the median of the cohort's clearly unrelated pairs (kinship below 0.0221): second-degree relatives share no allele IBD at about half of their sites, so they have about half the opposite homozygotes of unrelated pairs. With fewer than 100 such pairs there is no yardstick, and the check is skipped.
- **Contamination.** CHARR as Lu et al. (AJHG 2023) define it, computed from the extract: at autosomal sites of depth 20-100 that look homozygous (minor reads below 20%, other alleles at most 4%), whose absent allele has a frequency of 10-90% in the sites VCF, the minor reads over the depth divided by that frequency, averaged over at least 500 sites. It estimates the fraction of reads from another person: below 1% in clean WGS; the usual exclusion threshold is 5%. somalier's own `contamination_charr`, kept as `somalier_charr`, calls homozygous sites more loosely: it reads several times higher and mostly measures low depth. Contamination turns homozygous sites into hets and so drags CHARR down at high levels: read it with `het_hom_alt_ratio` and `p_middling_ab`.
- **Flags.**

  | Flag | Severity | Raised when |
  |---|---|---|
  | `NOT_PARENT` | high | a recorded parent and child are not parent-offspring; the evidence names which parent |
  | `HALF_SIB_NOT_FULL`, `FULL_SIB_NOT_HALF` | high | siblings are of the other kind. Full siblings each confirmed the child of both recorded parents (parent-offspring with each, no flag) are never `HALF_SIB_NOT_FULL`: a second-degree kinship is then chance inheritance, or the parents' consanguinity, whose runs of homozygosity in the children pull KING-robust down |
  | `EXPECTED_RELATED_UNRELATED` | high, medium past the second degree | recorded relatives are unrelated |
  | `UNEXPECTED_RELATED_IN_FAMILY` | high | first-degree relatives by their genotypes, though both have both parents recorded and the pedigree does not make them so |
  | `RELATED_BEYOND_PEDIGREE` | info | members closer than the pedigree says, which its missing parents allow: e.g. siblings whose parents are not in it |
  | `CONSANGUINITY` | info | the two parents of a member are related |
  | `RELATIONSHIP_MISMATCH` | high or medium | any other disagreement of degree |
  | `UPD_CANDIDATE` | high | a recorded parent and child whose opposite homozygotes, in the extracts, lie on one chromosome (at least 20, 80% of them): the child has no allele from that parent over their span, a whole chromosome or a segment. No het at the child's normal depth is uniparental isodisomy, three quarters of its depth or less a deletion of the parent's copy; the evidence gives the span. Replaces `NOT_PARENT` |
  | `MZ_TWIN_CANDIDATE` | info | siblings of the same sex are one genome: MZ twins, or one sample twice |
  | `DUPLICATE_OR_MZ` | high | any other two samples that are the same person or MZ twins, in a family or across families |
  | `SAMPLE_UNRELATED_TO_FAMILY` | high | a member is related to none of its relatives within the second degree |
  | `SAMPLE_SWAP_CANDIDATE` | high | such a member is related to someone of another family |
  | `CRYPTIC_RELATED` | high at the second degree or closer with the IBS0 of relatives; info at the third degree, or when the IBS0 is that of unrelated pairs | members of different families are related |
  | `RELATEDNESS_UNRELIABLE` | info | a sample with CHARR of 0.05 or more: its pairs with other families, but duplicates, are left out |
  | `MENDELIAN_INCONSISTENT` | medium | the CRAMs say parent and child, but the family BCF has too many opposite homozygotes: the CRAM and the gVCF may not be the same person |
  | `SEX_MISMATCH` | high | the inferred sex is not the pedigree's |
  | `KARYOTYPE_XXY`, `KARYOTYPE_X0`, `KARYOTYPE_XYY`, `KARYOTYPE_XXX`, ... | high | the copy numbers make a karyotype other than XX or XY |
  | `SEX_AMBIGUOUS` | medium | the copy numbers are not near whole numbers: mosaicism or a coverage artefact |
  | `X_HET_INCONSISTENT` | medium | the X heterozygosity disagrees with the number of X: two X and almost no heterozygous sites (X isodisomy, LOH), or one X and many |
  | `SEX_UNKNOWN_IN_PED` | info | the pedigree has no sex; the evidence gives the inferred one |
  | `LOW_INFORMATIVE_SITES` | medium | fewer than 5,000 somalier sites are called |
  | `POSSIBLE_CONTAMINATION` | medium from 0.02, high from 0.05 | CHARR, the estimated fraction of reads from another person |

- **Sex.** The copy numbers are `2 × chrX_ratio` and `2 × chrY_ratio` of the cnv_coverage JSON of the current `cnv_cov_bin` and `cnv_cov_mapq` when the sample has one, and somalier's X and Y depth over its autosomal depth otherwise. The karyotype is cnv_coverage's rule: each copy number rounded, `ambiguous` when either is more than 0.25 from a whole number. A karyotype with a Y is male.
- **Mendelian errors** are counted from the family's `norm.bcf` when it has a parent and child: biallelic autosomal SNVs, genotypes of GQ ≥ 20 and DP ≥ 10.
- **What reruns.** The label is the cache for the extracts. The family and cohort tables are also checked against `inputs.tsv`, the snapshot of what they were built from: the family's pedigree rows (without the phenotype), which members have an extract and a coverage JSON, and whether the BCF was read. A family is redone when its snapshot changes, so a corrected parent or sex reruns it even though every file is in place. The cohort is redone when any family is, or when a family is added or removed. A member with no CRAM is left out, with a warning.

### Genome QC

| Key | Type | Default | Effect |
|---|---|---|---|
| `genomeqc_label` 📄 | string | `"gqc_v1"` | Label for the tables in every output file name. Letters, digits, `.`, `_` and `-` only, and not `sampleqc_label`: both steps write to the same `qc/` directories. A new label measures every sample again. |
| `genomeqc_tr_bed` | file | `""` | Tandem repeats and homopolymers, a bgzipped BED (e.g. the mask bundle's `tr_homopolymer.bed.gz`), for the share of each member's indels in them. Empty leaves `indel_tr_share` empty. Its file name is in the family snapshot. |
| `genomeqc_sample_info` | file | `""` | A TSV with a `sample` column and any of `library` (`pcr`, `pcr_free`), `dna_source` (`blood`, `saliva`, `cell_line`, ...), `platform`, `centre` and `batch`; empty or `.` for unknown. `library` sets the `_pcr` of `seq_class`, which the data cannot tell (the duplicate shares of PCR and PCR-free 100 bp genomes overlap); a `dna_source` of `cell_line` is flagged `CELL_LINE` whatever the EBV count; a `platform` (`hiseq_x`, `novaseq_6000`, ...) replaces the one the read names give, for samples whose names say nothing; `centre` and `batch` are copied, for what the data cannot tell (a sequencing order, a kit lot). Its checksum is in the cohort snapshot, so an edit regathers the cohort tables. |

Also read: `ref` (**required**, the reference the CRAMs were aligned to, with its `.fai`). The
step is report-only. Every task runs in `fcliquet/genomeqc:1.0.0` (samtools, bcftools and
htslib 1.24, Python). It answers what kind of DNA and library a sample is, which `sampleqc`
does not: a genome from an EBV-transformed cell line has the person's genotypes, so every
relatedness, sex and Mendelian check passes, while its clonal somatic mutations come out as
hundreds of extra de novo calls, and culture can make CNVs and isodisomies of its own.

- **Per sample:** `samples/{S1}/{S2}/<ID>/qc/genomeqc/<ID>.<label>.tsv` and `.stats.txt`. From
  the CRAM: the reads of MAPQ 20 or more, primary and not duplicate, on chrEBV, chrM and chr20
  (index jumps), and `samtools stats` of the reads on chr20, about 2% of the genome. The table
  has the read length, the chr20 depth, `ebv_copies_per_cell` and `mt_copies_per_cell` (2 × the
  contig's reads per base over chr20's), the duplicate, MAPQ0 and properly paired shares, the
  mismatch rate, the mean base quality, the median insert size and its MAD, and the indels in
  the reads' alignments per kb mapped, which polymerase slippage in PCR libraries raises. The
  `.stats.txt` is samtools' own output, which MultiQC reads. A sample is measured once.
- **Per sample, its sequencing units:** `samples/{S1}/{S2}/<ID>/qc/genomeqc/<ID>.<label>.units.tsv`.
  The names of the primary, non-duplicate reads in chr20:30-31 Mb (names and sequences only
  decoded, seconds), counted by unit: one row per `instrument run flowcell lane`, with its
  `reads`, their `share` and its longest read (`read_length`), and the `name_format`:
  `illumina` (`instrument:run:flowcell:lane:tile:x:y`), `illumina_old` (`<flowcell>_<n>:lane:...`
  or `HS<model>-<serial>_<run>:lane:...`, HiSeq 2000/2500), `mgi` (DNBSEQ), `sra` or `none`. The
  read names keep the unit in every CRAM of the pipeline, realigned ones included, whose `@RG`
  carries only the barcode. Read once, apart from the metrics, so a sample measured before the
  units existed gets them alone.
- **Per sample, its unplaced reads:** `samples/{S1}/{S2}/<ID>/qc/genomeqc/<ID>.<label>.unmapped.tsv`.
  From the CRAM index alone, not the CRAM: the `.crai` lists every slice with its reference,
  `-1` for the reads placed nowhere (both mates unmapped), and its size in bytes. One row:
  `slices`, `unplaced_slices`, `bytes`, `unplaced_bytes` and `unplaced_byte_share`, which
  non-human DNA raises (the oral bacteria of a saliva sample). It is a share of bytes, not of
  reads: unplaced reads compress worse than aligned ones, so a genome with 12.9% of its reads
  unmapped had 31.8% of its bytes unplaced, and one with 0.17% had 0.29% (`samtools idxstats`,
  which reads the whole CRAM, 17 GB per 30x genome). It ranks genomes as the read share does,
  in milliseconds. Read once, like the units.
- **Per sample, its chimeric pairs:** `samples/{S1}/{S2}/<ID>/qc/genomeqc/<ID>.<label>.chimeric.tsv`.
  From the sample's chr20 `samtools stats` (`.stats.txt`), not the CRAM: seconds. One row:
  `reads_mapped`, `diff_chrom_reads` (reads whose mate maps to another chromosome; samtools
  counts the pairs), `diff_chrom_share`, `supplementary` and `supplementary_share`. A library that
  joins unrelated fragments raises both, and MEGAnE (`mei`) spends hours on its hybrid reads or
  runs out of memory. Read once, from the stats on disk for a sample measured before it existed.
- **Per family:** `families/{S1}/{S2}/<FID>/qc/<FID>.<label>.{variants,inputs}.tsv`, for a
  family with a BCF. One row per member, from its autosomal non-reference genotypes of GQ ≥ 20
  and DP ≥ 10: heterozygous and homozygous SNVs and their ratio, Ti/Tv, the SNVs private to the
  member in the family, the share of heterozygous SNVs under 0.3 of the reads, the share of
  heterozygous SNVs of DP ≥ 10 whose GQ is under 20 (before the GQ filter), the indels with
  their insertion/deletion ratio and the shares of 1 bp indels, of insertions over 10 bp and,
  with `genomeqc_tr_bed`, of indels in tandem repeats. `bcftools stats` gives indel sizes for
  the whole family only, hence a pass of the step's own.
- **Per cohort:** `cohorts/<cohort_name>/qc/<cohort_name>.<label>.{samples,flags,inputs}.tsv`:
  every sample's metrics and its members' row, its `family_id`, `library`, `dna_source`,
  `seq_class`, its platform columns (below), `unplaced_bytes` and `unplaced_byte_share`, `diff_chrom_share` and `supplementary_share`, `read_indels_per_kb_adj` (see `READ_INDEL_EXCESS`),
  `het_low_gq_share_adj` and `het_low_gq_share_expected` (see `LOW_GQ_HET_EXCESS`),
  `cnv_segment_variance`, `cnv_calls` and `cnv_called_mb` (see `CNV_NOISY`) and `flags`,
  and one row per flag (`sample, family_id, seq_class, flag, severity, evidence`).
- **Platform.** From the units: `platform`, the platform holding most reads, or `mixed` when a
  second holds 10% or more; `platforms`, each with its share; `name_format`; `n_runs`,
  `n_flowcells` and `instruments`; `short_read_share`, the share of reads in units whose longest
  read is under 125 bp; and `centre` and `batch` from `genomeqc_sample_info`. The flowcell ID's
  suffix names the platform, because sequencing centres rename their instruments (`V1`, `X2`):
  `CCXX`, `CCXY`, `CCX2`, `ALXX` `hiseq_x`; `DSX?`, `DRX?`, `DMX?` `novaseq_6000`; `LT3`, `LT4`
  `novaseq_x`; `ACXX`, `ADXX`, `BCXX`, `ABXX` `hiseq_2000_2500`; `BBXX`, `BBXY`
  `hiseq_3000_4000`. Without a flowcell, the instrument's prefix (`HS` `hiseq_2000_2500`, `LH`
  `novaseq_x`, `E`/`ST-E` `hiseq_x`, `K`/`J` `hiseq_3000_4000`, `A` `novaseq_6000`); `mgi_dnbseq`
  for DNBSEQ names; `unknown` otherwise. On the 4,167 GHFC-GRCh38 genomes (2026-12-02): 1,745
  HiSeq X, 1,325 NovaSeq 6000, 989 NovaSeq X, 103 HiSeq 2000/2500 (the `rl100` genomes), 3
  DNBSEQ, 2 unknown. `seq_class` itself is unchanged; the platform enters the `LOW_GQ_HET_EXCESS`
  fit.
- **`seq_class`** is the read length class, `rl100` under 125 bp and `rl150` above (150 and 151 bp alike), with `_pcr` for a PCR library. Every
  outlier test is made within the class, against its median and 1.4826 × its MAD, and only when
  it holds 20 samples or more: a 100 bp genome is compared with the other 100 bp genomes, never
  flagged for being one. A sample is flagged only 5 scaled MADs and 5% of the median away, so a
  very tight class does not turn small differences into flags. The `denovo` step holds each
  child to the children of its class.
- **Counts are reported, never tested.** The SNV and indel counts, the het/hom ratio and the
  private SNVs follow ancestry: African genomes carry about 22% more SNP sites and 14% more
  indels than European ones (1000 Genomes phase 3, Table 1), and a class's median is its majority
  ancestry's, so a count test would flag African-ancestry samples for their ancestry. They also
  follow consanguinity and depth. The tests are on shares and compositions instead: indel sizes
  and repeat context, low-GQ and low-fraction heterozygotes, Ti/Tv. The indels in the reads'
  alignments hold the genome's own indels, so they are tested once those are taken out
  (`READ_INDEL_EXCESS`).
- **Flags.**

  | Flag | Severity | Raised when |
  |---|---|---|
  | `CELL_LINE` | high | 1 EBV genome per cell or more, or a `dna_source` of `cell_line`: DNA from an EBV-transformed cell line. Its de novo calls, UPD isodisomies and CNVs need confirmation on primary DNA. Measured on one cohort: blood under 0.002, cell lines 10-150 |
  | `EBV_TRACE` | low | 0.01 to 1 EBV genome per cell: EBV in blood or saliva, or a trace of cell-line DNA |
  | `LOW_DEPTH` | medium | chr20 depth under 20, or 5 scaled MADs under the class |
  | `HIGH_DUPLICATES`, `HIGH_ERROR_RATE` | medium | duplicates, mismatch rate 5 scaled MADs over the class. No fixed duplicate ceiling: 151 bp genomes run 10-15% on chr20 |
  | `READ_INDEL_EXCESS` | medium | indels in the reads' alignments 5 scaled MADs over the class once the genome's own indels are accounted for: a PCR or damaged library. `read_indels_per_kb` counts the person's germline indels as well as polymerase slippage, so it follows ancestry: on 586 rl150 genomes the African ones sat +2.7 scaled MADs over the class at the median, and the only three flags were African genomes with a normal mismatch rate. The test is on `read_indels_per_kb_adj`: a robust (Huber) line of `read_indels_per_kb` on `n_indel` is fitted within the class, and each sample's value is moved along it to the class's median `n_indel`. The African median falls to +0.7, none flagged. A sample without a family table (no `n_indel`) is not tested |
  | `SHORT_INSERT` | medium | median insert size 5 scaled MADs under the class |
  | `TITV_OUTLIER` | medium | Ti/Tv 5 scaled MADs under the class |
  | `LOW_VAF_HET_EXCESS` | medium | the share of heterozygotes under 0.3 of the reads, less the share a true heterozygote gives at the same depths (binomial at each call's depth), 5 scaled MADs over the class: heavy contamination, mosaicism. The share alone follows depth, so it flagged the lowest-depth genomes, whose low-fraction heterozygotes were inherited. Contamination of a few percent is `sampleqc`'s CHARR: its alleles are too rare in the reads to be called heterozygous |
  | `LOW_GQ_HET_EXCESS` | medium | the share of heterozygous SNVs with GQ under 20 at least 1.25 times what the genome's heterozygotes, depth and platform give, and 5 scaled MADs over the class: heterozygous calls lost to the GQ filter, as in three 100 bp genomes of one family (het/hom 0.6-0.9 against about 1.5, their hets of mean GQ about 20 at 65x), or a contaminated genome. Three things move the share with sound calls (3,310 rl150 genomes of GHFC-GRCh38): the heterozygotes, since every genome has about as many low-GQ calls from paralogous and mismapped reads, so the share rises as the real heterozygotes get fewer (runs of homozygosity, ancestry); depth, in a U, lowest at 35-45x and up to 0.060-0.076 at 60-70x against about 0.050; and the platform, NovaSeq 6000 0.003 under HiSeq X and NovaSeq X. A robust (Huber) regression within the class fits the share on 1 / the heterozygotes of DP >= 10 whatever their GQ, depth over the class's median and its square, and one indicator per platform of 20 genomes or more, as many terms as the class has samples for (10 per term); a term of the wrong sign is dropped. `het_low_gq_share_expected` is the fit, and `het_low_gq_share_adj`, the tested value, the share times the class's median fit over the genome's. The class's spread is narrow (a scaled MAD of 0.0016 on 0.050), so 5 MADs alone is a 16% excess, which a 67x genome or a HiSeq X sub-batch reaches with sound calls; hence the 1.25. On a cohort of 2,672 genomes the flags came from 58 to 18, all flagged before, no other flag moving; over the six cohorts of GHFC-GRCh38, from 93 to 22; and the genome with 944 Mb in runs of homozygosity (issue #69) is no longer flagged. A sample without a family table is not tested |
  | `UNMAPPED_EXCESS` | medium | the share of the CRAM's bytes in unplaced reads 5 scaled MADs over the genomes of its class and platform, and at least 2 times their median: non-human DNA, such as the oral bacteria of a saliva sample. The share differs by sequencing batch with no contamination at all (CANDY_mpx medians: 0.0021 NovaSeq X, 0.0098 HiSeq X, 0.046 HiSeq 2000/2500; the CRAM's compression differs too), so a platform with 20 genomes or more in the class is its own reference, and a smaller one is compared with the whole class. On the 522 genomes of CANDY_mpx (2026-12-11): 32 NovaSeq X genomes at 2.6 to 285 times their median, 26 of them over 20 times, and 9 HiSeq X genomes at 4.3 to 8 times; no other flag moved. A sample without the table is not tested |
  | `CHIMERIC_EXCESS` | medium | the share of chr20 reads whose mate maps to another chromosome 5 scaled MADs over the genomes of its class and platform, and at least 1.5 times their median: a chimeric library, which slows down or breaks MEGAnE and gives the SV callers false breakpoints. Platforms as for `UNMAPPED_EXCESS` (CANDY_mpx medians: 0.0165 NovaSeq X, 0.0184 HiSeq X, 0.0113 HiSeq 2000/2500). On the 522 genomes of CANDY_mpx (2026-12-11): 9 flags, at 1.6 to 5.1 times the median, and no other flag moved. 6 come from one NovaSeq X flowcell, 4 of whose MEGAnE calls took 5 h or more or ran out of memory, and 3 are HiSeq X genomes among the slowest MEGAnE calls; the median call took 1.9 h. `supplementary_share` rises with it and is reported, not tested. A sample without the table is not tested |
  | `MIXED_PLATFORM` | low | reads from two platforms, the second holding 10% of them or more. None of 4,167 GHFC-GRCh38 genomes, 2026-12-02 |
  | `MIXED_READ_LENGTH` | low | 10% to 90% of the reads in units whose longest read is under 125 bp: a 100 bp genome topped up with 150 bp units, or the reverse, which `seq_class` (from the longest read) puts in `rl150` |
  | `CNV_NOISY` | medium | WisecondorX's median segment variance per bin (its own noise measure, `cnv_segment_variance`, from the sample's `_statistics.txt`) over 0.09: coverage too noisy for its CNV calls, which then cover hundreds of Mb that dividing out the coverage wave does not remove. A fixed limit, not a test within the class. On 3,901 GHFC-GRCh38 genomes against the `wave504` reference (2026-12-20): median 0.016, 99th percentile 0.025, three genomes of one sequencing batch at 0.11 to 0.20 with 1,060 to 1,420 Mb called, and the next at 0.069. A large real event (an aneuploidy) raises the Mb called, not this variance, so the Mb called is reported and not tested. A sample without WisecondorX calls is not tested |
  | `CNV_FRAGMENTED` | medium | more than 5,000 WisecondorX calls (`cnv_calls`): coverage broken into thousands of small segments, which the segment variance misses (0.03 to 0.04 in these genomes). On the same 3,901 genomes: median 18 calls, 99th percentile 109, three genomes at 25,700 to 36,700 calls (1,300 to 1,500 Mb), none other over 1,985 |
  | `INDEL_PROFILE_OUTLIER` | medium | the share of 1 bp indels, the share in tandem repeats and homopolymers, or the insertion/deletion ratio 5 scaled MADs away from the class, either side: a library or calling problem changes what the indels are, where ancestry mostly changes how many there are |

- **What reruns.** The label is the cache for the sample tables. A family is redone when its
  `inputs.tsv` (its pedigree rows, the TR BED's name and the version of the table's columns) changes, or when its BCF is called in
  the run or is newer than its table. The cohort is redone when any sample or family is, when
  one is added or removed, when a sample's units, unplaced reads or chimeric pairs are read, when a
  sample is predicted again by the `wisecondorx` step in the run or its WisecondorX statistics on
  disk are newer than the cohort's flags table, or when `genomeqc_sample_info` or the
  flag rules (the checksum of `genomeqc_tables`, which holds the platform rules) change. The
  WisecondorX files are this run's for a sample the `wisecondorx` step predicts again, those on
  disk otherwise; a sample without them has `.` in the three `cnv_` columns. A member
  with no CRAM has no sample table, no units, no unplaced reads table and no chimeric pairs table.

### Mitochondrial DNA

| Key | Type | Default | Effect |
|---|---|---|---|
| `mito_label` 📄 | string | `"mt_v1"` | Label for the tables in every output file name. Letters, digits, `.`, `_` and `-` only. A new label calls every sample again. |
| `mito_annotation` | path | `""` | The annotation bundle of `scripts/mito/build_annotation_bundle` (a directory with `MANIFEST.tsv`, `snv.tsv.gz`, `indel.tsv.gz`). Its columns are added after their own to each family's `transmission.tsv` and the cohort's `sites.tsv`. The checksum of its `MANIFEST.tsv` is in the family and cohort snapshots, so a new bundle redoes those tables and calls no sample. Empty: no annotation columns. |

Also read: `ref` (**required**, the reference the CRAMs were aligned to, with its `.fai`; its
chrM is rCRS, as in GRCh38). The step is report-only. Every task runs in `fcliquet/mito:1.0.0`
(samtools, bcftools and htslib 1.24, bwa-mem2 2.3, GATK 4.6.2.0, HaploGrep 3.2.2 with the
`phylotree-fu-rcrs@1.2` tree, haplocheck 1.3.3, Python). The rules are in
`modules/mito/scripts/mito_tables`, and their sources in the vault note `ghfc-ngs - mito - Design`.

- **Per sample:** `samples/{S1}/{S2}/<ID>/mito/<ID>.<label>.{tsv,calls.tsv,counts.tsv.gz,vcf.gz,vcf.gz.tbi}`.
  gnomAD's recipe: the CRAM's primary, non-duplicate reads on chrM and on two NUMTs
  (chr1:629084-634422, chr17:22521366-22521502, which take back the reads that fit them better)
  are realigned with bwa-mem2 to chrM and to chrM shifted by 8 kb, and called by Mutect2 in
  mitochondria mode, the control region (16024-576) from the shifted alignment; FilterMutectCalls
  with a 1% floor (GATK 4.6 has no NuMT filter: the sinks and the NUMT floor stand in for it). The `.vcf.gz` has one allele per
  row. The `.counts.tsv.gz` holds the allele counts at every position (MAPQ and base quality 20),
  which the family reads for members a call is missing from. mtCN is 2 × the chrM depth over
  chr20:30-40 Mb's.
- **Heteroplasmy tiers.** A heterozygous NUMT read mapped to chrM shows at about 1 / (1 + mtCN),
  so each sample has a NUMT floor of max(1%, 3 / (1 + mtCN)). An allele is `HOM` at 95% or more,
  `HET` at max(5%, floor) or more, `LOW` from the floor to 5%, `below_floor` under it. A call
  with under 10 alt reads, or a heteroplasmy at under 100 reads, is `below_floor` and flagged
  `low_support`: Mutect2 gives a level even to one read. `LOW` is written and used by nothing
  until it is calibrated on the cohort's trios.
- **Sample status**, the first that applies (all in `status_flags`): `CONTAMINATED` (haplocheck
  finds two mtDNA haplotypes mixed at more than 2%), `CELL_LINE` (1 EBV genome per cell or more),
  `LOW_DEPTH` (median chrM depth under 100), `LOW_MTCN` (under 50: NUMT reads reach 15%),
  `HIGH_MTCN` (over 500), `NO_MTCN`, else `OK`. Only `OK` samples have usable heteroplasmies;
  every sample but a `CONTAMINATED` one has usable homoplasmies.
- **Per family:** `families/{S1}/{S2}/<FID>/mito/<FID>.<label>.{lineage,transmission,inputs}.tsv`,
  for a family with a member that has tables. The lineage table checks that a child and its
  mother, and children of one mother, share their homoplasmies: `PASS`, `ONE_DIFFERENCE` (a
  germline shift is possible), `MISMATCH` (a swap, another mother, a contamination),
  `NO_MOTHER`, `NOT_TESTED`. The transmission table has a row per member for every allele any
  member carries at the `LOW` tier or more, with the member's level (from its counts when it has
  no call), and for a child the mother's level, the shift and a class: `inherited`, `de_novo`
  (5% or more, the mother under 1% at 100 reads or more), `uncertain`, `lost`, `no_mother`. A
  `de_novo` or `lost` is `uncertain` instead when its call is filtered by GATK or flagged
  (`doubtful_call`), or when the child or the mother is not `OK` (`sample_not_ok`,
  `mother_not_ok`: a cell line's heteroplasmies drift in culture), or when the mother's counts
  cannot give the allele's level (`mother_unreadable`). An MNV Mutect2 wrote for an SNV (`TC>CC`)
  is read from the counts base by base. A child-only heteroplasmy the
  father carries is flagged `father_carrier`.
- **Per cohort:** `cohorts/<cohort_name>/mito/<cohort_name>.<label>.{samples,sites,artefacts,inputs}.tsv`.
  Every sample's metrics with its family, founder status and lineage checks; `HYPERMUTATED` for
  an `OK` sample with more heteroplasmies than max(20, the median + 10 scaled MADs). Per allele,
  its homoplasmic and heteroplasmic counts and denominators, among all samples and among
  founders. Artefacts: the alleles under 5% in 1% of the usable samples or 5 of them, whichever
  is more (`recurrent_low`), and `numt_like` when their level rises with 1 / (1 + mtCN).
- **Annotation** (with `mito_annotation`): the bundle's columns after the table's own, in
  `transmission.tsv` and `sites.tsv`. They hold each source's own evidence, and none is a
  verdict: the consequence (vertebrate mitochondrial code), gnomAD v3.1 and HelixMTdb
  frequencies, MITOMAP and ClinVar status, APOGEE 2, MitoTIP, PON-mt-tRNA, MLC and `mlc_mod`,
  and the PhyloTree markers. The bundle's `README.md` and `sources.tsv` describe each column and
  its source. An indel or MNV the bundle lacks gets its consequence from its locus and length.
- **What reruns.** The label is the cache for the sample tables: a sample is called once. A
  family is redone when its `inputs.tsv` (its pedigree rows, its members with tables, the
  checksum of `mito_tables` and, when set, that of the annotation bundle) changes, or when a member is called in the run or its calls are
  newer than the family's tables. The cohort is redone when any sample or family is, or its
  snapshot (the samples, the families, the checksum of `mito_tables` and that of the bundle) changes. A member with
  no CRAM has no tables, and is left out of its family's and the cohort's.

### UPD

| Key | Type | Default | Effect |
|---|---|---|---|
| `upd_label` 📄 | string | `"upd_v5"` | Label for the tables in every output file name. Letters, digits, `.`, `_` and `-` only. A new label reruns every family, and is the only way a new version of the analysis reaches families already done: their snapshot does not change with the code. `upd_v1` was the first version (#50), `upd_v2` the second (#51), `upd_v3` the third (#53), `upd_v4` the fourth (#54), which also writes the windows table (#55), `upd_v5` the fifth: a trio leaves out the sites of a sibling's Mendelian error, scores `lod` against shared haplotypes, and calls no UPD where the parents share one (`informativeness`). |
| `upd_af_field` | string | `"AF_genomes"` | The INFO field of `gnomad_file` giving the frequency of the missing parent's allele, in a duo, and of the homozygosity score, in solo mode. The lab's `gnomad_v4.1_allChroms.bcf` has `AF_genomes` and no plain `AF`. A field the file lacks fails the family's task. Changing it redoes every family and the cohort. |

Also read: `gnomad_file` (**required**), `ancestry_reference` (the mask), `ancestry_panel_name`
(the roh tables), `cnv_cov_bin` and `cnv_cov_mapq` (the coverage JSONs). The step is report-only.
It runs in the sample QC image.

- **Per family:** `families/{S1}/{S2}/<FID>/upd/<FID>.<label>.{segments,events,members,windows,inputs}.tsv`.
  - `segments.tsv`: one row per segment of an event, a run of one UPD state, with the member, the mode and the parents used, `chrom`, `start`, `end`, `length_mb`, `state` (`iso` or `het`), `origin` (`maternal`, `paternal` or `unknown`), `source` (`hmm` or `roh`), the score columns below, `depth_ratio`, `roh_fraction` (the share of the segment in the member's ROH, when the roh tables are read), `informativeness` (trio, see Confidence), `interpretation` (`isodisomy` or `heterodisomy`), `confidence` and `event_id`.
  - `events.tsv`: one row per event, its segments collapsed: `composition` (`iso`, `het` or `mixed`), `extent` (`whole_chromosome` or `segmental`), `terminal`, the summed score and support fraction, `interpretation` (`UPD`), `imprinting` (the disorder the parent of origin implies at each imprinted region the event spans; for a solo event, at every imprinted region of its chromosome), `confidence`, `shared_with` (the siblings with an overlapping event) and `notes`.
  - `members.tsv`: one row per member in the BCF: its mode, the parents used, whether chrX was read, the sites, the error rate (sites normal inheritance does not explain, outside the segments), its `status`, its number of events, and in a trio `n_sibling_errors` (see Siblings).
  - `windows.tsv`: the evidence behind the calls, for genetics-viz to draw: one row per member in the BCF with sites (whatever its `status`), chromosome and 500 kb window, fixed from position 1 (`start` 1, 500001, …, `end` the window's last base), a window with no site left out. Its sites are those of the member's model, with the parents it used (`father_used`, `mother_used`): in a trio or duo the sites its HMM reads, in solo mode its called sites under its depth cap; the autosomes, and chrX outside the PARs for a member with two X. Columns `family_id`, `sample`, `mode`, `chrom`, `start`, `end`, `n_sites`, `n_het` and `n_hom_alt` (the member's calls), `n_mat` (father homozygous and the member het: its other allele is the mother's), `n_pat` (the same with the mother homozygous), `n_lacks_father` and `n_lacks_mother` (the member and that parent opposite homozygotes), and `depth_ratio` (the member's mean DP over the sites, over its genome-wide mean). A parent the model does not use is `.` in its two columns: a duo fills only the present parent's, solo mode none. Normal inheritance gives `n_mat` about `n_pat` and almost no opposite homozygote; a maternal isodisomy no het, no `n_mat` or `n_pat`, and many `n_lacks_father`; a maternal heterodisomy no `n_pat`; a deletion of the father's copy looks like a maternal isodisomy at a `depth_ratio` of about 0.5. On chrX the father is hemizygous, so every het of a daughter counts in `n_mat`.
- **Per cohort:** `cohorts/<cohort_name>/upd/<cohort_name>.<label>.{segments,events,members,inputs}.tsv`: the family tables concatenated; the windows stay per family. The events table adds `recurrent_families` and `recurrent`: an event overlapped, by at least half of both, by events of three other families or more is `recurrent`, most likely an artefact region.
- **Modes.** A parent counts only when it is in the family BCF: a parent written `0`, a `DUMMY_` parent or one without a gVCF is missing.
  - **trio**, both parents in the BCF: a hidden Markov model of the child's genotype given its parents', with the states N (one allele from each parent), `iso_mat`, `iso_pat` (two copies of one homolog of that parent), `het_mat`, `het_pat` (both homologs of that parent), and three of normal inheritance with a haplotype the parents share: `auto` (the child got the same haplotype from both: autozygosity), `ibd_mat` and `ibd_pat` (the haplotype the child got from one parent is the other parent's untransmitted one, so the child's genotype is that parent's). An isodisomy or heterodisomy is therefore called on the Mendelian errors it explains, not on a ROH or a run of genotypes identical to a parent's, which short haplotypes shared by unrelated parents give all over the genome.
  - **duo**, one parent in the BCF: the five UPDhmm states, the missing parent transmitting the ALT at its gnomAD frequency. A UPD of the missing parent rests on opposite homozygotes with the present one. A UPD of the present parent looks like autozygosity, related parents or a shared haplotype, so it is held to the extents of solo mode: `high` over a whole chromosome, `medium` for a terminal one of 5 Mb or more, `low` for an interstitial one of 15 Mb or more (10 Mb on a chromosome with an imprinted region), lengths of covered genome, and not written below them; it is `low` unless the member is isolated (below).
  - **solo**, no parent in the BCF, founders included: runs of the `roh` step's segments of 1.5 Mb or more, at most 5 Mb of covered genome apart. A run at 0.75 of the depth or less is a deletion, a lost copy reading as a ROH (a 15q11-q13 deletion as one of 4.8 Mb), and is set aside. The other runs are isodisomies of unknown origin, of a member whose rest of the genome is outbred (isolated): `whole_chromosome` when a run spans 90% of the chromosome (`high`); two runs or more of 5 Mb on one chromosome, made one event (`medium`): the isodisomic parts of a mixed UPD, which leaves heterodisomy between them; `terminal` from 5 Mb (`medium`); `interstitial` from 15 Mb (`low`), or from 10 Mb and `medium` on a chromosome with an imprinted region. Lengths, the run's and the chromosome's, are of covered genome: a stretch the mask left without sites, a centromere say, does not count. `medium` or `high` also needs a support fraction of 0.9: a real ROH holds almost no het call. On those chromosomes any of them marks a possible UPD of the whole chromosome, whose heterodisomic parts a ROH cannot show (a maternal UPD15 is mostly heterodisomy), so the event carries every imprinted region of its chromosome: an interstitial ROH on distal 15q reads `Prader-Willi if maternal or Angelman if paternal (15q11-q13, if the UPD reaches it)`. The roh step's `upd_candidate_chrom`, the chromosome holding most of the long ROH, is noted, not taken for a whole-chromosome isodisomy: one long interstitial ROH makes it. Heterodisomy cannot be seen without a parent. Without roh tables the member's status is `no_roh_tables`.
- **Sites.** Biallelic SNVs, genotypes of GQ ≥ 20 and DP ≥ 10 and at most 2.5 times the member's median DP; a position held by several records (a split multiallelic site) is dropped. When `ancestry_reference` has its roh/ tier, a site outside the roh panel's covered segments (runs of panel sites at most 300 kb apart) is dropped: the panel leaves out the centromeres, heterochromatin, the MHC, the acrocentric arms and segmental duplications, where mismapped reads give clusters of Mendelian errors that read as short UPDs. Without it the run warns. chrX, which the panel does not hold, is not masked. Autosomes, and chrX outside the PARs for a member with two X: karyotype XX from its coverage JSON, or with none, a female pedigree sex and an X heterozygosity of 0.1 or more. The father is hemizygous on X.
- **Score.** For each site, LR is the likelihood of the segment's state over normal inheritance. `lod` is the sum of log10 LR; in a trio, against whichever state of normal inheritance fits the segment best, the shared-haplotype ones (`auto`, `ibd_mat`, `ibd_pat`) included, so that a heterodisomy is scored on the sites that tell it from a haplotype the parents share, not on the thousands where the child's genotype is its parent's, which both predict. `n_supporting` and `n_contradicting` count the sites favouring the state or normal inheritance at least 2-fold, `n_strong` those favouring the state at least 10-fold, which normal inheritance explains only as an error: in a trio, the Mendelian errors the state explains. `support_fraction` is reported, not used.
- **Segments** are runs of one UPD state, cut wherever two of their sites are more than 300 kb apart: a segment never spans a region without sites, such as one the mask removed, so its length is covered genome.
- **Confidence.** `high`: `lod` ≥ 20, at least 2 Mb, a depth ratio of 0.8-1.25, and `n_strong` ≥ 20 (`n_supporting` ≥ 50 for a UPD of the present parent of a duo, whose sites are each weak). `medium`: `lod` ≥ 10, at least 0.5 Mb, and `n_strong` ≥ 10 (or `n_supporting` ≥ 20). Both also need a `support_fraction` of 0.9: a trio state, a duo's present-parent state, or an isodisomy of its missing parent, predicts the child's genotypes closely, so a real UPD is all but never contradicted (1.00 on the real events seen) where mapping artefacts are (0.11-0.85). A heterodisomy of a duo's missing parent, whose alleles come from the population, needs 0.5. In a trio both also need an `informativeness` of 0.25: the strong sites the state predicts per site of the segment, from the parents' genotypes alone, over the same across the child's autosomes, about 1 for a real UPD. A heterodisomy shows only where the parents are opposite homozygotes, an isodisomy where the other parent lacks the child's allele; where related parents share a haplotype, over tens of Mb in a consanguineous family, there are almost none, the UPD cannot be told from normal inheritance with that haplotype, and the few strong sites left are the parents' genotyping errors. `low` otherwise. A depth ratio of 0.75 or less is a deletion, one copy looking like an isodisomy of the other parent: it is set aside, never an event. This step calls UPD; CNVs, the 15q11-q13 deletions of Prader-Willi and Angelman among them, are left to WisecondorX.
- **Events.** Segments of one member, chromosome and parent of origin, each `medium` or `high` and at most 5 Mb of covered genome apart (a stretch without sites does not count, so the arms of a chromosome join across its centromere), make an event, whose confidence is its best segment's (capped for a duo as above). A `low` segment makes no event and is not written.
- **Siblings.** A site where another child of the same two parents has a Mendelian error is left out of a trio, autosomes only (`n_sibling_errors` in the members table): a UPD is sporadic, so an error two siblings share is the parents' calls (a deletion of a parent's, or reads mismapped alike), and would be a strong site of a UPD for the other. MZ twins do not count for each other, nor a child with Mendelian errors at more than 3% of its sites (a child of other parents has about 8%) for anyone. Then two children sharing a parent, with events on one chromosome overlapping by half of the shorter, share an artefact (a parental CNV, or reads mismapped alike), not a UPD, which is sporadic: both events are `low`, with `shared_with` and a note. MZ twins (genotypes discordant at 2% or less of the sites both are called at) keep the UPDs they share.
- **Imprinting** is by region: 6q24 (PLAGL1), 7p12 (GRB10), 7q21 (PEG10), 7q32 (MEST), 11p15.5 (H19/IGF2 to CDKN1C), 14q32 (DLK1-MEG3), 15q11-q13 (MKRN3 to UBE3A) and 20q13 (GNAS), GRCh38 windows around their genes. An event that spans one gets the disorder of its parent of origin there, e.g. `Prader-Willi (15q11-q13)`; a segmental event elsewhere on the chromosome gets none.
- **Isolated** means F_ROH, at segments of 1.5 Mb or more on the other autosomes, below 1%, and parents not related beyond the 4th degree (kinship ≤ 0.0221) when the roh step measured them: the roh step's own rule for `upd_candidate_chrom`.
- **Parentage.** A child and a parent with opposite homozygotes at more than 1% of the sites outside the child's segments are not parent and child (`sampleqc`'s `NOT_PARENT`): that parent is dropped and the child redone, with the reason in its `status`.
- **Gaps.** Mosaic UPD, which only shows as skewed allele fractions, is not seen. Small events and repeat-rich regions give false calls, which `recurrent`, the sibling rule and the thresholds are for; the immunoglobulin loci (IGH, IGK, IGL), where blood DNA rearranges somatically, are among them. Exome data are sparse for heterodisomies under 10 Mb.
- **What reruns.** The label is the cache. The family and cohort tables are also checked against `inputs.tsv`: the family's pedigree rows, which members are in the BCF and have a coverage JSON, which roh tables are read, and the gnomAD file and field. A family is also redone when its BCF, its roh tables or a member's coverage JSON is made in the run. The cohort is redone when any family is, or when a family is added or removed.

### De novo

| Key | Type | Default | Effect |
|---|---|---|---|
| `denovo_label` 📄 | string | `"dnm_v2"` | Label for the tables in every output file name. Letters, digits, `.`, `_` and `-` only. A new label reruns every family, and is the only way a new mask bundle or a new version of the analysis reaches families already done. `dnm_v1` was the first version (#62), with the mask bundle `denovo_masks_v1`; `dnm_v2`, with the same bundle, gives Unfazed BAM slices of the children's reads instead of their CRAMs, on which it ran out of memory or phased almost nothing. |
| `denovo_masks` | dir | `""` | The mask bundle, built with `scripts/denovo/build_mask_bundle`: one bgzipped, indexed BED per flag listed in its `MANIFEST.tsv`, and their `union.bed.gz`. Read in place. **Required.** |
| `denovo_wombat_config` | string | `"de_novo_mutations"` | The `wombat_config_list` entry, without `.yml`, whose Wombat table holds the candidates. Not in the list, the step warns and reads the tables on disk. |

Also read: `vep_config_name` and `ref` (**required**), `ref_name` and `bin` (the CRAMs and
bedgraphs), `sampleqc_label` (the cohort's sampleqc flags), `genomeqc_label` (the cohort's
genome QC samples table). The step is report-only: nothing is
filtered, every candidate is kept with flags saying why it may be an artefact. Its evidence,
family and cohort tasks run in the sample QC image; parent of origin in `fcliquet/unfazed:1.1.0`.

- **Candidates** are the rows of the family's Wombat de novo table, one per child and variant
  (Wombat writes one per consequence): pywombat stays the one definition of a candidate.
- **Per family:** `families/{S1}/{S2}/<FID>/denovo/<FID>.<label>.{dnm,qc,inputs}.tsv`.
  - `dnm.tsv`: one row per child and candidate: the pedigree, `var_type`, `inheritance_model`
    (heterozygous, homozygous or hemizygous), genes and consequences, Wombat's genotype columns,
    `cluster_n` and `nearby_calls`, the high-quality read counts of the child (with strands) and
    of each parent, the counts of reads of any quality (`*_alt_raw`), `child_vaf`,
    `child_binom_p` (against 0.5), `strand_p`, `sibs_called` and `sibs_with_alt`, `origin`
    (`paternal`, `maternal` or empty) with `origin_evidence` and `origin_status` (`phased`,
    `unphased`, `not_run` or `error`), `flags` and `strict`.
  - `qc.tsv`: one row per child whose two parents have a CRAM: candidates, strict ones (SNVs,
    indels, transition fraction, median VAF), candidates with parental reads, mosaic, sibling-
    shared, paternal and maternal ones, `callable_bp`, `callable_unmasked_bp` and `rate_per_gb`.
- **Per cohort:** `cohorts/<cohort_name>/denovo/<cohort_name>.<label>.{dnm,qc,inputs}.tsv`. The
  candidates add `recurrence_families`, the other families with the same candidate (the flag
  `RECURRENT`). The QC rows add the trio's sampleqc flags, from the cohort's sampleqc flags table
  when there is one, and `qc` (`ok`, `low`, `high` or `no_callable`) against `qc_low` and
  `qc_high`: median ± 4 scaled MADs of `rate_per_gb` with 20 children or more, a fixed 15-40 per
  Gb below.
  - With the cohort's genome QC samples table, each child gets its `seq_class` and
    `genomeqc_flags`, and is held to the children of its class (`qc_reference` `cohort:rl150`);
    a `CELL_LINE` child is left out of every reference.
  - What tells germline mutations from others, against the reference of the child's class:
    `paternal_share` of its phased strict SNVs (`n_phased_strict_snv`) with `paternal_p`, a
    two-sided binomial p against the reference's pooled share (about 0.77; a cell line's
    somatic calls phase half and half); the six-class spectrum of its strict SNVs (`snv_c_a`
    ... `snv_t_g`) and its `spectrum_cosine` to the reference's; the indel profile of all its
    candidates (`n_indel_candidates`, `indel_per_snv`, `indel_1bp_share`, `indel_ins_share`,
    `indel_tr_share`), which depends on read length; and `expected_germline_share`, the
    reference's median strict count over the child's, at most 1.
  - A child whose recorded father or mother is not its parent (the sampleqc flag `NOT_PARENT` on
    the pair) is left out of every reference too: the true parent's transmitted variants read as
    de novo, by the thousand. On one real child, 1,415 strict candidates per callable Gb against
    a class median of 28.
  - `qc_flags`: `CELL_LINE`; `NOT_PARENT`; `NOT_GERMLINE_LIKE`, a `high` child whose paternal share is below
    the reference's with p < 0.001 over 20 phased SNVs or more; `SPECTRUM_OFF`, a cosine under
    0.85 over 30 strict SNVs or more. On dataset_paper_20251010 the spectrum is a weak signal
    (the clean children's 1st percentile is 0.90; the most extreme cell line reads 0.88), the
    paternal share a strong one.
- **Flags.** One per mask of the bundle: `LCR`, `TR_HOMOPOLYMER`, `SEGDUP`, `SATELLITE`,
  `LOWMAP`, `BLACKLIST`, `CENTROMERE`. `CLUSTER`: another candidate of the child within 20 bp.
  `PARENT_ALT_POSSIBLE` (one alternate read) and `PARENT_ALT_LIKELY` (two or more) in an
  informative parent, at mapping and base quality 20: both parents on the autosomes and PARs, the
  mother for a son's chrX, the father for his chrY. `SIB_SHARED`: a full sibling has the same
  candidate or 2 high-quality alternate reads. `CHILD_MOSAIC_POSSIBLE`: a heterozygous call below
  0.5 VAF with a binomial p below 0.001. `STRAND_BIAS`: Fisher p below 0.001 against the
  reference reads, or 5 alternate reads or more all on one strand. `LOW_QUALITY_SUPPORT`: fewer
  than 3 high-quality alternate reads, or under half of those of any quality. `NO_CHILD_READS`,
  `NO_PARENT_READS`: no CRAM. `RECURRENT`, in the cohort table.
- **Strict** means no flag but `SIB_SHARED`, which is evidence of a parental germline mosaic,
  not of an artefact. The QC counts strict candidates on the autosomes.
- **Pileup.** `bcftools mpileup` of every member with a CRAM, 25 bp around each candidate, with
  per-strand allele depths and BAQ off, then `bcftools norm` against `ref`: an indel is matched
  to the candidate once both are left-aligned. Twice: reads of mapping and base quality 20, and
  every read, anomalous pairs included.
- **Callable genome**: the autosomal bins of the coverage bedgraphs where the child's mean depth
  is at least 15 and each parent's 10 (Zhou 2022), less the masks' union, since a masked
  candidate is never strict. Published counts are 60-90 de novo mutations per child genome-wide
  at 30-40x; the masks take a fifth of the genome away.
- **Parent of origin**: Unfazed's read-backed phasing (Belyeu 2021) of the candidates of the
  children with a CRAM and both parents in the family BCF, from the family's biallelic SNVs
  within 5 kb; a son's chrX and chrY are phased by his sex. It runs the
  [fcliquet/unfazed](https://github.com/fcliquet/unfazed) fork, 1.1.0: the calls of 1.0.2, on
  pysam 0.24, which reads CRAM 3.1 (the biocontainer's pysam 0.16 does not), in seconds per
  family instead of reopening the CRAM for every read's mate. A failure is written as
  `origin_status` `error`, never a failed task.
- **What reruns.** The label is the cache. The family tables are also checked against
  `inputs.tsv`: the family's pedigree rows, which members have a CRAM and a bedgraph, the Wombat
  table's name, the mask bundle's directory name, `ref_name` and `bin`. A family is also redone
  when its BCF or Wombat table is made in the run, or is newer on disk than its tables. The
  cohort is redone when any family is, when a family is added or removed, or when the cohort's
  sampleqc flags table or genome QC samples table changes.

### Cohort frequencies

| Key | Type | Default | Description |
|---|---|---|---|
| `freq_exclude` | file | `""` | A TSV with the columns `family`, `sample` and `reason` (`#` lines are comments): a row with a `sample` leaves that sample out of the cohort frequencies, a row whose `sample` is empty or `.` every member of the `family`. For decisions the QC tables do not make (a side project, a batch); the samples stay in the cohort and in every other step. The reason is recorded with each version; a row without one is refused. |
| `freq_label` 📄 | string | `"freq_v1"` | Label in the share and accumulator file names: `families/.../freq/<FID>.<label>.*` and `cohorts/<cohort>/freq/<label>/`. Letters, digits, `.`, `_` and `-` only. A new label starts the accumulators from scratch. |
| `freq_rebuild` | boolean | `false` | Build the next accumulator version from scratch rather than update the current one. |
| `freq_snapshot` | string | `""` | When the run ends successfully, name a snapshot of the current version: `cohorts/<cohort>/freq/<label>/snapshots/<name>/`, a version that pruning keeps, for numbers that must not move (a paper, a data freeze). A date is a good name. Letters, digits, `.`, `_` and `-` only; a name that exists is refused. |

Also read: `ref` (**required**, its `.fai` gives the chromosome lengths), `sampleqc_label` and
`genomeqc_label` (the cohort's QC tables, for who is left out and each sample's platform, and
each family's sample QC table, for the karyotype), `ancestry_panel_name` (each family's ancestry
table, for the ancestry region), and `wombat_config_list` and `vep_config_name` (the cohort
Wombat tables to join). The plan, measurements and limits are in
[freq_step_plan.md](freq_step_plan.md). Every task runs in the default (swissknife) image.

- **Per sample:** `samples/{S1}/{S2}/<ID>/deepvariant/<ID>.callable_gq20dp10.bed.gz` (and `.tbi`),
  the positions whose genotype the gVCF knows with confidence: reference blocks of GQ ≥ 20 and
  MIN_DP ≥ 10, and variant or RefCall records of GQ ≥ 20 and DP ≥ 10 with no missing allele, on
  chr1-22 and chrX. About 6% of the gVCF's size; a few minutes per genome. Made again when it is
  older than its gVCF.
- **Per family:** `families/{S1}/{S2}/<FID>/freq/<FID>.<label>.{share.tsv,inputs.tsv,counts.<key>.parquet}`,
  from the rare split `vcfs/<FID>.rare.vcf.gz`. One row per record where a counted member has
  the ALT, or where the members' masks and genotypes disagree: `ac n_het n_hom n_hemi an_fix
  carrier` and the same for founders (`f_*`), from genotypes of GQ ≥ 20 and DP ≥ 10. `an_fix` is
  the alleles the masks give less those the genotypes give, so AN at the family's own records
  agrees with its genotypes. `<key>` is the counts file's checksum, so a rebuilt family's old
  share stays on disk for the cohort to subtract; `share.tsv` names the current one and lists
  the counted members with their mask checksums, ploidies and founder status.
- **Who counts.** The rare split's members with a mask, less those `freq_exclude` lists (by
  sample or by family) and, from the cohort's tables on disk when the run is planned:
  `CELL_LINE` (genome QC), `POSSIBLE_CONTAMINATION` of severity high (sample QC), and of a
  `DUPLICATE_OR_MZ` or `MZ_TWIN_CANDIDATE` pair the ID that sorts last. Left out of the counts
  only: such a sample stays in the cohort, and a contaminated parent still serves its child's
  de novo calls. A family with no member left is left out of the accumulators.
  chrX ploidy from the family's sample QC karyotype, else the pedigree sex (XY and X0: 1 outside
  the PARs; unknown: not counted on chrX). chrY and chrM are not counted. **Founders**: counted
  members with no counted parent; filter on the founder AF and the carrier families, since the
  all-member AF counts a transmitted variant two or three times.
- **Strata.** Two partitions of fixed groups, each with its own counts and AN arrays for all
  members and founders. **Ancestry**, from the `region` of the family's
  `ancestry/<FID>.<ancestry_panel_name>.ancestry.tsv`: `anc_eur`, `anc_afr`, `anc_amr`,
  `anc_maghreb`, and `anc_other` for the other regions and outliers. **Platform**, from the
  `platform` of the cohort's genome QC samples table: `plat_hiseq_x`, `plat_novaseq_6000`,
  `plat_novaseq_x`, and `plat_other`. A member with no label counts in the total only. Labels
  are read when the run is planned; a new one rebuilds the family's share.
- **Per cohort:** `cohorts/<cohort>/freq/<label>/v<N>/`, one directory per version; `current`
  beside them names the current one:
  - `sites.parquet`: per variant with an ALT, sorted by chromosome and position in row groups of
    20,000 rows, `chrom pos ref alt ac an af n_het n_hom n_hemi n_families`, the same for
    founders (`f_*`), the group maximum over the four named ancestry groups (`grpmax grpmax_af
    f_grpmax f_grpmax_af`), and per stratum `<s>_ac <s>_an <s>_af <s>_n_hom <s>_n_hemi
    <s>_n_families` and the same for its founders (`<s>_f_*`). AN is the AN array at the
    variant's position less the families' summed `an_fix` (at the anchor base for an indel);
  - `sites.bcf` (and `.csi`): the same variants, sites only, for `bcftools annotate`: INFO `AC
    AN AF NHET NHOM NHEMI NFAM`, the same with `F_` for founders, and `GRPMAX GRPMAX_AF F_GRPMAX
    F_GRPMAX_AF`;
  - `counts.parquet`: the shares summed, the numerator accumulator;
  - `an/<chrom>.<set>.u16.zst` and `an/index.json`: alleles called at every base of chr1-22 and
    chrX (`all`, `founders`, and `<stratum>.all`, `<stratum>.founders`), as zstd frames of 1 Mb
    of `uint16`, so a reader decompresses only the megabase it needs;
  - `manifest.tsv` (one row per counted member of each family, with the share and mask
    checksums and its raw labels), `excluded.tsv` (`family sample reason` of every member of a
    counted family's pedigree who is not counted: `manual: <reason>` for `freq_exclude`,
    `cell_line`, `contamination`, `duplicate_or_mz`, `no_gvcf`) and `freq.json` (label, format,
    version, families, samples, founders, samples per stratum, sites, whether built from scratch
    and why, and `policy`: the rules in force, with the `freq_exclude` file's path and checksum,
    and how many members each reason left out), written last.
- **Versions.** `current` is written when a run ends, after publishing has finished; then every
  version but the current one and the one before it is deleted, as is a copy a killed run left
  incomplete. Readers follow `current`.
- **Snapshots.** With `freq_snapshot: <name>`, a successful run ends by writing
  `cohorts/<cohort>/freq/<label>/snapshots/<name>/`: `version` (`v<N>`, the current one),
  `snapshot.json` (name, label, cohort, version, date, pipeline commit) and `wombat/`, a copy of
  each cohort Wombat table with the frequencies joined with that version. The version named by
  any snapshot is never pruned. A snapshot is never replaced; delete its directory to release its
  version, which the next run then prunes.
- **A cohort of cohorts.** The accumulators of a cohort whose pedigree lists the families of
  several cohorts (for example a `GHFC-ALL` grown family by family once their QC passes) pool
  them: the families tree, masks and shares are shared, so such a cohort only adds its own
  accumulators, and a family listed in two cohorts counts once in it. Its exclusions and
  platforms come from its own QC tables (`cohorts/<cohort>/qc/`), so run `sampleqc` and
  `genomeqc` on it too: sample QC then finds duplicates across the cohorts it pools.
- **Cohort Wombat tables with the frequencies:**
  `cohorts/<cohort>/freq/<label>/wombat/<cohort>.rare.<vep>.annotated.<config>.results.<label>.tsv`,
  one per Wombat config: the cohort table with `freq_ac freq_an freq_af freq_n_families`, the same
  for founders (`freq_f_*`) and the group maximum (`freq_grpmax freq_grpmax_af freq_f_grpmax
  freq_f_grpmax_af`) added at the end of every row, its own columns unchanged. The counts include
  the row's own family. A counted variant (chr1-22 or chrX, biallelic) with no site gets AC 0 and
  its AN from the AN arrays. Joined by pywombat's `wombat freq`. A `.json` beside it names the
  version joined.
- **Updates.** A new version adds the shares and masks that are new and subtracts those that left
  or changed, without reading the other families; an AN array whose stratum has nobody coming or
  going is copied as it is. From scratch with `freq_rebuild`, with no current version, under a
  new label or a new format, and when a share or mask to subtract is gone or has another
  checksum (a re-called gVCF). Old shares are not deleted.
- **What reruns.** A mask when it is missing, older than its gVCF or its gVCF is called in the
  run. A family's share when its `inputs.tsv` changes (its pedigree rows, who is counted and why,
  ploidies and founders, the strata labels, the rare split's name, the share format), or when its
  rare split or a counted member's mask is made in the run or is newer than the share. The
  accumulators when a share is rebuilt, a family comes or goes, a share differs from the current
  version's manifest, or with `freq_rebuild`. A cohort Wombat table with the frequencies when it
  is missing, was joined with another version than the current one, is older than the cohort
  table, or the cohort table or the accumulators are made in the run. A family without a rare
  split is left out, with a warning.

### Containers and resources

| Key | Type | Default | Effect |
|---|---|---|---|
| `apptainer_cache` | dir | `""` | Apptainer image cache. |
| `singularity_cache` | dir | `""` | Singularity image cache. |
| `max_memory` | memory string | `'460.GB'` | Per-process memory ceiling. |
| `max_cpus` | integer | `95` | Per-process CPU ceiling. |
| `max_time` | duration string | `'240.h'` | Per-process wall-clock ceiling. |
| `exclude_nodes` | comma-separated string, or list | `''` | Slurm nodes no task may run on. Empty excludes none. See below. |

A task asking for more than a ceiling — by default, through `resources`, or after a retry has
added memory — is clamped down to it, not failed: the ceilings are every process's
`resourceLimits`. A `resources` value above a ceiling is also warned about when the run starts,
and a ceiling that does not parse stops it there.

#### `exclude_nodes`: keeping a run off bad nodes

Every task is submitted with `--exclude=<exclude_nodes>` when it is set, and with no `--exclude` at
all when it is empty, the default. It is a choice for one run, like `clean_stale_families`, so give
it on the command line rather than in a parameters file:

```bash
ghfc-ngs MY_COHORT --submit --exclude-nodes maestro-1096,maestro-1082
```

The wrapper also keeps a `--submit` head job off those nodes, and passes the list to Nextflow as
`--exclude_nodes` (the spelling `nextflow run` itself needs). A parameters file may give a string
or a YAML list. Node names may hold letters, digits, `.`, `_` and `-` only, and are separated by
commas without spaces; anything else, a Slurm hostlist such as `maestro-[1082,1096]` included,
stops the run before any task is submitted. The run's state record lists the nodes as
`exclude_nodes` (see [COHORT_STATE.md](../COHORT_STATE.md)). `-resume` does not carry them over:
give them again.

Until this key existed, four nodes (`maestro-1096,maestro-1082,maestro-1098,maestro-1090`) were
excluded from every run, written into `nextflow.config`. Now none are unless asked.

### `resources`: per-cohort cpus, memory and time

The cpus, memory and time of every process have defaults in `nextflow.config`, sized for a WGS
family. A cohort that needs something else — an exome cohort needs far less, a 40-member
family far more — says so here rather than in a config file of its own, so that it is part of
the file every run of the cohort is recorded against.

A [project parameters file](#a-project-file-and-a-cohort-file) may hold a `resources:` block
too, for what follows a process or a family in every cohort. It is applied first and the
cohort's block over it: for one task, the project's process entry, its glob, its exact family
or sample, then the same three of the cohort's, each setting only the fields it names. The
launcher passes the project's block as `project_resources`; do not write that key by hand.

```yaml
resources:
  PYWOMBAT:                    # a process, by name
    memory: 4.GB               # memory for the first attempt
    memory_step: 32.GB         # added for each retry
    time: 4.h
    families:                  # by fid: an exact id, or a glob with *
      FAM042: { memory: 200.GB }
  GLNEXUS_FAMILY:
    families:
      FAM042: { memory: 300.GB, cpus: 8 }
  MAKE_EXAMPLES:
    samples:                   # by barcode
      'IP*': { memory: 460.GB }
  'VEP_ANNOTATION|VEP_MNV_ANNOTATION':   # a regex, like withName
    cpus: 4
```

**Settings.** `cpus` and `threads` (whole numbers), `memory` and `memory_step` (with a unit: `8.GB`,
`500.MB`), `time` and `time_step` (with a unit: `4.h`, `30.m`). Any of them can be given for the process, for
a glob, or for an id. `families:` applies to the processes that run once per family, keyed by
`fid`, and `samples:` to those that run once per sample, keyed by `barcode`. A process that
runs once for the whole cohort (`SNVS_COHORT_MERGE`, `MERGE_WOMBAT`...) only takes the
process-level settings.

**What wins.** For each setting, the most specific value that is given: an exact id, then the
first glob that matches it (in the order of the file), then the process, then the default in
`nextflow.config`. A level that leaves a setting out keeps the one from the level below, so
`FAM042: { memory: 200.GB }` keeps the process's `cpus`, `time` and `memory_step`. Ids are
compared as text, so a numeric fid matches whether or not it is quoted.

**CPUs and threads.** `cpus` is what each task asks Slurm for. `threads` is the thread count
the process starts its tool with (`--threads`, `-@`, `--fork`...), read in its module as
`task.ext.sized.threads`: as many as its cpus (clamped to `max_cpus` like them) unless set. Set
both to ask for fewer cores without starting fewer threads, e.g. for a tool that waits on I/O:
`VEP_MNV_ANNOTATION: { cpus: 4, threads: 18 }` runs 18 VEP forks on 4 cores. Slurm confines the
threads to the cores asked for, so a tool with a parallel phase runs that phase slower. A
`threads` setting for a process whose tool takes no thread count from it (`PYWOMBAT`,
`CALL_VARIANTS`...) is refused at startup.

**Retries.** Memory on attempt *n* is `memory + (n - 1) × memory_step`, and time
`time + (n - 1) × time_step`. Every default keeps its memory step — `{ 8.GB * task.attempt }`
became `memory 8.GB, memory_step 8.GB` — so a cohort that overrides only `memory` still gets
more on each retry. `cpus` do not grow, and `time` only where a `time_step` is set (none by
default; `MEI_CALL` has 12 h, so 12, 24 then 36 h): elsewhere a task killed by its time limit
fails again on every retry, so leave a generous margin on `time`.

**Process names.** A process key is a name as the process runs, matched in full, or a regex
matched against the whole name. A process included under another name runs under that name:
`REALIGN_CRAM` runs only as `REALIGN_CRAM_37` and `_38`, so those (or
`'REALIGN_CRAM_.*'`) are what an entry has to say. A process that also runs under its own name
may be named by it, and the entry applies to that name only: `MAKE_EXAMPLES` is the whole-genome
call, `MAKE_EXAMPLES_SEX` the call of chrX and chrY again. This is the one place where an
entry differs from a `withName` block in a config file, which matches both.

**Checked before anything runs.** An unknown setting, a process name that matches nothing, a
setting under the wrong parent, or a value that does not parse stops the run at startup with
the full list. Nothing else in the parameters file is checked this way.

**Safe to change mid-cohort.** cpus, memory and time are not part of a task's cache key: a
`-resume` after changing `resources` keeps every task that already succeeded, and the new
values apply to the rest.

**DeepVariant.** `MAKE_EXAMPLES` shards its work over its threads: a sample given fewer cpus
there runs fewer shards, and the next two stages follow. See
[DeepVariant and GLnexus](#deepvariant-and-glnexus).

**Sizing it from the cohort's own runs.** Every run leaves a trace in
`runs/<COHORT>/reports/`. `scripts/resources_report` reads them all and shows, per process,
what was asked for against what was used, the tasks killed by a limit, and the families or
samples that used the most:

```bash
scripts/resources_report /pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38/runs/CANDY_mpx --suggest
```

`--suggest` prints a `resources:` block to review: each process sized to cover 99% of its
tasks with a 25% margin, and the families and samples above that listed by id. `cpus` is
suggested downwards from `%cpu`: the cores 95% of the tasks kept busy on average, with the
margin, when that is fewer than they asked for. A trace cannot show a task wanting more cores
than it had, so a process whose tasks kept nearly all of two or more busy is only said to be
CPU-bound. For a process whose tool runs one thread per CPU, fewer CPUs alone would start fewer
threads, and a tool that keeps a tenth of its threads busy likely keeps a tenth of the fewer
busy: each round would cut again. So a `threads` line keeps the thread count at the most CPUs
its tasks have had, and only the request goes down. `%cpu` is an average over the run: a tool
busy on every core for a short phase reads low, and runs longer with fewer, so treat a lower
`cpus` as a trial. The report then compares: when the tasks that ran with the CPUs asked now
all ran after those with more, and took more than 1.25 times as long (median), it suggests
going back, with both run times. Tasks with other CPUs that ran side by side are other families
or cohorts and are not compared. The block is printed, never written anywhere.

`--json` prints the same figures and suggestion, per process and per cohort, as one JSON
document. With `--cohorts DIR` (the project's `cohorts/`), the pedigrees give each family's
size and each cohort's: for a process run once per family, peak memory by number of members and
a size formula when the peak grows with it (to write in the process's `ext` in
`nextflow.config`, as below, since `resources` takes fixed values); for one run once per cohort,
an estimate for the cohorts it has not run for. GHFC Desk ships a copy of the script and pipes
it to `python3 -` with `--modules` pointing at a cohort's pipeline checkout, so keep the script
stdlib-only and Python 3.6 compatible.

**Sizing from the data.** A default in `nextflow.config`, a process's `ext`, can follow the
size of the task's inputs: `ext = [memory: { 8.GB + 2.GB * barcodes.size() }, memory_step: 8.GB]`
grows with the size of the family, and `memory: { nextflow.util.MemoryUnit.of(4 * annotated_parquet.size()) }`
with the size of a file. The settings in `resources` still override it.

**Beyond cpus, memory and time.** For anything else — a container, an `errorStrategy` — give
a config file with `--config FILE`. It is loaded on top of the pipeline's own configuration.
A `cpus`, `memory` or `time` set in such a file replaces the pipeline's, and `resources` then
no longer applies to that process — or to any process, if it is set for the whole `process`
scope rather than in a `withName` block. To change a default and keep `resources`, set the
process's `ext` instead: `withName: 'PYWOMBAT' { ext = [memory: 16.GB] }` changes its memory and
keeps the pipeline's other defaults for it.

## Gotchas

### Keys with no default become the string `null`

Eighteen keys have no default anywhere:

`cohort_name`, `pedigree`, `work_dir`, `gnomad_file`, `gnomad_filter_field`,
`gnomad_filter_threshold`, `vep_config`, `vep_config_name`, `annotation_annotation_path`,
`annotation_annotation_list`, `annotation_gencode`, `wisecondorx_reference`,
`wisecondorx_binsize`, `wisecondorx_predict_args`, `wombat_config_path`, `wombat_config_list`,
`extractor_tsvs_list`, `liftover_chain`.

`pedigree` and `work_dir` have sensible fallbacks in the code, and `cohort_name` is checked at
startup. The rest have neither: several are interpolated straight into paths, so omitting one
produces a file with `null` in its name rather than an error.

### Filename keys are the cache

The pipeline decides what to recompute by looking for files on disk. Any key marked 📄 above is
part of a filename, so changing it makes the pipeline stop finding the old results and produce
new ones alongside them. Changing anything *not* in a filename does the opposite: the old
results stay, and are reused, even though they were produced with different settings.

This matters most for **`ancestry_panel_name`**, which is the only thing that invalidates
ancestry results. Raising `ancestry_min_dp` or `ancestry_min_gq`, or swapping the reference
bundle, without bumping the label leaves every existing extraction in place — so families
processed before the change and families processed after it are scored differently, in the same
cohort, with nothing to indicate it. Encode the bundle version and the thresholds in the label:

```yaml
ancestry_panel_name: "apgs_b1.0.0_dp10gq20"
```

**`expansionhunter_catalog_name`** works the same way for the ExpansionHunter calls. Pointing
`expansionhunter_catalog` at another catalog without a new label reuses every existing call,
made with the old catalog, and mixes in new ones made with the new catalog. **`mei_label`**
does the same for the MEI calls. **`cnv_cov_bin`** and **`cnv_cov_mapq`** make the tag
`cov_b<bin>q<mapq>` of every CNV coverage file, and **`cnv_panel_version`** the directory of a
panel, which is built once and never rebuilt under the same version. **`sampleqc_label`** does
the same for the somalier extracts, **`genomeqc_label`** for the genome QC sample tables,
**`upd_label`** for the UPD tables, **`svengers_label`** for the SVengers stores and calls, and **`denovo_label`** for the de novo tables. The sample QC, UPD and de novo tables are the exception to the rule:
they are also rebuilt when the pedigree or the settings they were built from change, see
[Sample QC](#sample-qc), [UPD](#upd) and [De novo](#de-novo).

### Two different directories

| Key | Holds |
|---|---|
| `data` | The published cohort tree: samples, families, cohorts. The results. |
| `work_dir` | Nextflow's own work directory, needed for `-resume`. Alignment's intermediates (each unit's BAM, the sort and collate temporaries, together about the size of the sample's BAM) are here, so keep it on scratch. |

## Keys that look live but are inert

These **have no effect whatsoever** in the current code. Most were removed from the repository's
own parameters files, but they carried confident comments there, and cohort files copied from
those templates still have them. They are listed here so you can recognise them rather than tune
them.

| Key(s) | Why it does nothing |
|---|---|
| `annotation_dnm_min_callrate`, `annotation_dnm_min_DP`, `annotation_dnm_min_GQ`, `annotation_dnm_min_VAF` | Were read only by the `DNM_EXTRACTION` process, which no workflow ever invoked and which has been removed. The de novo thresholds in effect are whatever a wombat config specifies. |
| `ref_par1_start`, `ref_par1_end`, `ref_par2_start`, `ref_par2_end` | Same: the pseudo-autosomal coordinates were only consumed by the removed `DNM_EXTRACTION`. |
| `slurm_account`, `slurm_partition` | SLURM options are hardcoded in the `clusterOptions` strings in `nextflow.config`. Change them there. |
| `bin_size` | Was in two of the files in `params_example/`. The code reads `bin`, so a cohort file that still sets `bin_size` silently runs with `bin = 1000`. |
| `oldref`, `cram4realignment_pattern` | Superseded by `old_ref_37` / `old_ref_38`. `cram4realignment_pattern` is still defined in `nextflow.config`. |
| `enable_conda`, `singularity_pull_docker_container`, `skip_alignment`, `skip_deepvariant` | Defined in `nextflow.config` and never read. |
| `scratch` | Held each unit's CRAM and the sort temporaries of alignment, which now stay in the task's work directory. |
| `mei_ndd_genes`, `mei_ndd_columns` | Fed the NDD gene term of the MEI cohort scoring, which is gone: gene sets are genetics-viz's, from GeneTrek. The production project file still sets both. |
| `deepvariant_threads`, `deepvariant_sex_recall_threads` | The number of `make_examples` shards is the threads of `MAKE_EXAMPLES` (and `MAKE_EXAMPLES_SEX`), set under `resources:` like any other process's; the next stages read it from the file names. Cohort and project files from before 2026-12-13 set `deepvariant_threads: 96`. |
| `bazam`, `sambamba` | Realignment re-extracts read pairs with `samtools collate` and `samtools fastq` instead of bazam, and samtools sorts instead of sambamba. Every cohort file still sets both. |

## Examples

### Minimal: align a cohort and stop

```yaml
steps: ["alignment"]

data: "/pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38/"
scratch: "/pasteur/appa/scratch/ghfc"
# The pedigree is read from
# <data>/cohorts/MY_COHORT/MY_COHORT.pedigree.tsv
cohort_name: "MY_COHORT"

ref: "/pasteur/helix/projects/ghfc_wgs/references/GRCh38/chr/GRCh38.fasta"
ref_name: "GRCh38_GIABv3"

fastq_pattern: "*_R{1,2}.fastq.gz"
```

Everything else falls back to its default. No variant calling happens, and none of the
annotation keys are read.

### Typical: a full SNV cohort

This is the shape of the two files in [`params_example/`](../params_example/).

```yaml
steps: ["alignment", "deepvariant_sample", "deepvariant_family", "annotation", "wombat", "wombat_cohort", "snvs_cohort", "wisecondorx"]

data: "/pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38/"
scratch: "/pasteur/appa/scratch/ghfc"
work_dir: "/pasteur/appa/scratch/ghfc/work-ghfc-grch38"
cohort_name: "MY_COHORT"

ref: "/pasteur/helix/projects/ghfc_wgs/references/GRCh38/chr/GRCh38.fasta"
ref_name: "GRCh38_GIABv3"

# Realignment sources, in place of fastq_pattern
old_ref_38: "/pasteur/helix/projects/ghfc_wgs/references/GRCh38/chr/hs38DH.fa"
old_cram_38: "/pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38/old_cram_38/"
old_ref_37: "/pasteur/helix/projects/ghfc_wgs/references/GRCh37/chr/hs37d5.fa"
old_cram_37: "/pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38/old_cram_37/"
fastq_pattern: ""

glnexus_config: "DeepVariant_unfiltered"

gnomad_file: "/pasteur/appa/scratch/ghfc/scratch-cache/gnomad/gnomad_v4.1_allChroms.bcf"
gnomad_filter_field: "AF_genomes"
gnomad_filter_threshold: "0.01"

vep_config: "/pasteur/appa/scratch/ghfc/scratch-cache/GRCh38_112_standard.ini"
vep_config_name: "VEP_GRCh38_112_standard"

annotation_annotation_path: "/pasteur/appa/scratch/ghfc/scratch-cache/annotations"
annotation_annotation_list: ["AlphaMissense_hg38.bcf", "revel.grch38.bcf", "LCR.grch38.bed.gz"]
annotation_gencode: "gencode.v47.basic"

wombat_config_path: "/pasteur/appa/scratch/ghfc/scratch-cache/pywombat"
wombat_config_list: ["rare_high_impact.yml", "de_novo_mutations.yml"]

wisecondorx_reference: "/pasteur/helix/projects/ghfc_wgs/references/GRCh38/WisecondorX/reference_wisecondorX_hg38_{binsize}_refsize100.npz"
wisecondorx_binsize: 1000
wisecondorx_predict_args: "--zscore 5 --minrefbins 50 --resegment-all --fix-zero-bins"

apptainer_cache: "/pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38/container-cache/"
max_memory: "460.GB"
max_cpus: 95
max_time: "240.h"
```

### Annotation with fastVEP and loftee

The annotation and Wombat steps of an existing cohort with fastVEP and loftee, at one transcript
level (here Ensembl 112, basic; see [Annotation](#annotation) for the others):

```yaml
steps: ["annotation", "wombat"]

data: "/pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38/"
scratch: "/pasteur/appa/scratch/ghfc"
cohort_name: "MY_COHORT"

annotation_engine: "fastvep"
vep_config: "/pasteur/appa/scratch/ghfc/scratch-cache/GRCh38_112_standard.ini"  # still used by Wombat's MNV re-annotation
vep_config_name: "fastVEP_GRCh38_112_basic"
fastvep_gff3: "/pasteur/appa/scratch/ghfc/scratch-cache/fastvep-loftee/Homo_sapiens.GRCh38.112.basic.gff3.gz"
fastvep_transcript_cache: "/pasteur/appa/scratch/ghfc/scratch-cache/fastvep-loftee/Homo_sapiens.GRCh38.112.basic.fastvep.cache"
fastvep_fasta: "/pasteur/appa/scratch/ghfc/scratch-cache/fasta/GRCh38.fasta"
fastvep_cache_dir: "/pasteur/appa/scratch/ghfc/scratch-cache/ensembl-vep-cache/homo_sapiens/112_GRCh38"
loftee_gtf: "/pasteur/appa/scratch/ghfc/scratch-cache/fastvep-loftee/Homo_sapiens.GRCh38.112.gtf.gz"
loftee_resources: "/pasteur/appa/scratch/ghfc/scratch-cache/loftee"
```

The gnomAD, annotation and Wombat keys are those of the full cohort example above.

### Ancestry on an existing cohort

The ancestry step reads gVCFs only, so it can be run on its own, even where annotation is
incomplete. It needs `data`, `cohort_name` and its own three required keys:

```yaml
steps: ["ancestry"]

data: "/pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38/"
cohort_name: "MY_COHORT"
ref: "/pasteur/helix/projects/ghfc_wgs/references/GRCh38/chr/GRCh38.fasta"
ref_name: "GRCh38_GIABv3"

ancestry_reference: "/pasteur/helix/projects/ghfc_wgs/references/ancestry-pgs/b1.0.0"
ancestry_catalog: "/pasteur/helix/projects/ghfc_wgs/references/ancestry-pgs/catalog.tsv"
ancestry_panel_name: "apgs_b1.0.0_dp10gq20"
ancestry_min_dp: 10
ancestry_min_gq: 20
ancestry_min_coverage: ""
ancestry_model: ""
```

Add `deepvariant_sample` to `steps` if some individuals have no gVCF yet; otherwise the run
stops and names them.

## Where the results land

Output paths are built from `data`, `cohort_name`, and the filename keys marked 📄 above, under
a two-level shard derived from each sample or family ID. The full layout, and the exact list of
files the pipeline looks for when deciding what to skip, are in the README:
[Input Data Structure](../README.md#input-data-structure) and
[Smart File Detection](../README.md#smart-file-detection).

One correction to that list: the WisecondorX NPZ is
`<barcode>.<wisecondorx_binsize>.npz`, not `<barcode>.npz` — the bin size is part of the name,
which is why changing it recomputes every sample.

## See also

- [HOWTO.md](../HOWTO.md) — running the pipeline on the Institut Pasteur cluster
- [COHORT_STATE.md](../COHORT_STATE.md) — what each run records about the parameters it used,
  including the checksum of the resolved parameter map
- [README.md](../README.md) — pipeline stages, input layout and outputs
- [`params_example/`](../params_example/) — real cohort files, subject to the caveats in
  [Keys that look live but are inert](#keys-that-look-live-but-are-inert)
