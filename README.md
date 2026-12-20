# GHFC WGS Family-based Variant Calling Pipeline (Nextflow)

This is a Nextflow implementation of the GHFC WGS family-based variant calling pipeline. The pipeline supports alignment from FASTQ files, realignment from existing CRAM files, individual variant calling with DeepVariant, and family-based joint calling with GLnexus.

## Features

- **Family-aware pipeline** processing based on pedigree structure
- **Smart dependency resolution** - automatically determines what needs to be run
- **Alignment** from paired-end FASTQ files with BWA-MEM2 or minibwa (`aligner`), duplicates marked across a sample's lanes
- **Realignment** from existing CRAM files, re-extracted with samtools
- **DeepVariant variant calling** with 3-stage processing pipeline (individual and family-based)
- **GLnexus family calling** for joint variant calling per family
- **gnomAD frequency annotation** and rare/common variant filtering
- **VEP annotation** with custom configuration support
- **WisecondorX CNV/SV calling** with family and cohort-level analysis
- **PyWombat variant filtering** and prioritization with custom configurations
- **Cohort-level merging** for common variants and Wombat results
- **Variant extraction** from custom TSV lists with liftover support
- **Genetic ancestry and polygenic scores** per family and per cohort, projected onto a global reference panel
- **Runs of homozygosity and inbreeding** (F_ROH) per individual, scored against ancestry-matched reference genomes, with genes in ROH
- **Short tandem repeat genotyping** with ExpansionHunter per sample, merged per family and per cohort, each allele classed against published pathogenic thresholds, and REViewer pileups of the flagged genotypes
- **Cohort allele frequencies with denominators** for rare variants: AC from the families' calls, AN from every sample's gVCF callable mask, kept as sums a new family updates without redoing the cohort
- **Sample and family QC** with somalier: relatedness (IBS0, IBS2, KING kinship) checked against the pedigree within each family and between families, sex and sex-chromosome karyotype (XXY, X0, ...), and Mendelian errors, rerun whenever a family's pedigree changes
- **Unit merging** for samples with multiple sequencing runs
- **SLURM integration** with configurable resource allocation
- **Container support** via Apptainer/Singularity
- **Automatic file detection** - skips steps when outputs already exist
- **Comprehensive error checking** and validation

## Requirements

- Nextflow 24.10.5 or 25.10.4, the two versions CI tests (25.10.4 is the cluster's). A Nextflow older than 24.10 is refused when the run starts (`manifest.nextflowVersion`)
- SLURM workload manager (for cluster execution)
- Apptainer or Singularity (recommended for containerized execution)
- A pedigree file in TSV format

### Tool Dependencies (when not using containers)

- BWA-MEM2, or minibwa with `aligner: minibwa`
- SAMtools
- SAMblaster
- DeepVariant
- GLnexus
- BCFtools
- tabix (for VCF indexing)

## Pipeline Overview

This pipeline provides a comprehensive analysis framework for whole-genome sequencing data:

### Typical Usage Scenarios

**Complete SNV/INDEL Analysis:**
```bash
steps: ["alignment", "deepvariant_sample", "deepvariant_family", "annotation", "wombat", "wombat_cohort", "snvs_cohort"]
```

**CNV/SV Analysis Only:**
```bash
steps: ["alignment", "wisecondorx"]
```

**Full Analysis (SNVs + SVs):**
```bash
steps: ["alignment", "deepvariant_sample", "deepvariant_family", "annotation", "wombat", "wombat_cohort", "snvs_cohort", "wisecondorx"]
```

**Variant Extraction from Lists:**
```bash
steps: ["extractor"]  # Requires existing data and extractor_tsvs_list
```

**Cohort Received as gVCFs Only (e.g. exomes, no CRAM):**
```bash
steps: ["deepvariant_family", "annotation", "wombat"]
vaf_bedgraph: false        # the gVCF alone counts as a called sample
glnexus_bed: "targets.bed" # exomes: joint-call the capture targets only
```
Each gVCF must sit at `samples/{S1}/{S2}/<barcode>/deepvariant/<barcode>.g.vcf.gz` with its
`.tbi`, and the pedigree may only list individuals that have one. A member without one is sent
to alignment, and with no CRAM to align from, the run stops. For SPARK,
[`scripts/cohorts/spark/spark_import`](scripts/cohorts/spark/spark_import) builds both from the
download and `sample_metadata.tsv`; see [`params_example/SPARK.params.yml`](params_example/SPARK.params.yml).

**Incremental Analysis:**
- Start with `alignment` only, then add `deepvariant_sample` when ready
- Pipeline automatically detects existing files and resumes from where it left off
- Can run different workflow branches (SNVs vs SVs) independently

## Quick Start

### 1. Clone/Download the Pipeline

```bash
cd /path/to/your/workspace
# Pipeline files should be in the current directory
```

### 2. Migrating from Legacy Formats (Optional)

If you have existing data from an older version of the pipeline with VCF.gz files, you'll need to run the migration workflow once before running the main pipeline:

```bash
nextflow run migrate.nf -params-file params.yml
```

See [MIGRATION.md](MIGRATION.md) for detailed migration instructions.

### 3. Prepare Your Pedigree File

Create a TSV file with 6 columns (FID, barcode, father, mother, sex, phenotype), and save it in
the cohort's own directory, where the pipeline looks for it by default:

```
${data}/cohorts/<COHORT_NAME>/<COHORT_NAME>.pedigree.tsv
```

A pedigree kept anywhere else has to be named with the `pedigree` parameter.

The cohorts of a data directory share its `families/` tree. A family another cohort lists with
other parents, sex or members (the phenotype aside) is held by default: the run leaves its
family-level outputs as they are rather than redo them from its own rows, and says so - see
[`pedigree_conflicts`](documentation/params.md#pedigree_conflicts-a-family-two-cohorts-list-differently).

```tsv
FID barcode father mother sex phenotype
FAM001 C000F2W 0 0 1 2
FAM001 C000F2X 0 0 2 1
FAM001 C000F2Y C000F2W C000F2X 1 2
FAM002 C000F3A 0 0 1 1
FAM002 C000F3B 0 0 2 1
FAM002 C000F3C C000F3A C000F3B 2 2
```

- **FID**: Family ID
- **barcode**: Individual sample ID
- **father**: Father's barcode (0 if founder)
- **mother**: Mother's barcode (0 if founder)
- **sex**: 1=male, 2=female
- **phenotype**: 1=unaffected, 2=affected

One row per individual. A repeat of an individual's row - same family, parents and sex - is
ignored, with a warning; an individual given two rows that differ in any of them stops the run
before anything starts.

**Dummy members.** An individual who was never sequenced can be written in only to link real
members: the shared parents of MZ twins, or the grandparents that join an aunt to a parent. Its
ID starts with `DUMMY_`, then the barcode of a sequenced child it hangs from and the path up to
it: `F` father, `M` mother, `MF` the mother's father, `FM` the father's mother, and so on. It has
a row of its own, with its sex and phenotype `0`, and its parents may be dummies too:

```tsv
FAM003 C000G1A DUMMY_C000G1A_F DUMMY_C000G1A_M 1 2
FAM003 C000G1B DUMMY_C000G1A_F DUMMY_C000G1A_M 1 2
FAM003 DUMMY_C000G1A_F 0 0 1 0
FAM003 DUMMY_C000G1A_M 0 0 2 0
FAM004 C000G2C C000G2D DUMMY_C000G2C_M 2 2
FAM004 DUMMY_C000G2C_M DUMMY_C000G2C_MF DUMMY_C000G2C_MM 2 0
FAM004 DUMMY_C000G2C_MF 0 0 1 0
FAM004 DUMMY_C000G2C_MM 0 0 2 0
```

A dummy is never a sample: no step looks for its reads, calls or coverage, it is not counted as
a member of its family, and it is not reported as a sample without input. It stays in the
pedigree, so `sampleqc` works out the expected kinships through it - twins with the same dummy
parents are siblings, and identical twins are `MZ_TWIN_CANDIDATE` rather than
`DUPLICATE_OR_MZ` - and the family pedigree written for wombat and genetics-viz keeps its row. A
dummy parent has no genotypes, so a child's calls are never de novo against it. A dummy that no
row names as a father or mother links no one, and is warned about.

### 3. Configure Parameters

Copy and modify the example parameters file:

```bash
cp params.yml my_params.yml
# Edit my_params.yml with your specific paths and settings
```

### 4. Run the Pipeline

#### Cohort Shorthand

A cohort name given as the **first** argument stands in for its parameters file:

```bash
# Equivalent to --params-file cohorts/CANDY_mpx/CANDY_mpx.params.yml
./run_pipeline.sh CANDY_mpx

# Composes with any other option
./run_pipeline.sh CANDY_mpx --resume
```

The file is looked up under `./cohorts/` in the current directory first, then under
`$GHFC_NGS_COHORTS` (default `/pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38/cohorts`, the same
per-cohort directory described in [Input Data Structure](#input-data-structure)). If neither holds
`<NAME>.params.yml`, the runner reports both paths it tried and exits without launching Nextflow.

`--params-file` remains available for parameters files outside that layout, and takes precedence
over a cohort name on the same command line.

A run started by cohort name is launched from its own directory,
`$GHFC_NGS_RUNS/<NAME>`, whatever directory you are in. By default that is `runs/<NAME>` beside
the `cohorts/` directory the cohort was found in, e.g.
`/pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38/runs/<NAME>`, so each project keeps its own. Each cohort therefore has its own `.nextflow.log`, Nextflow history,
`reports/` and resume target, and a quick `--dry-run` of one cohort no longer rotates another's log
away. `--here` keeps the old behaviour of launching from the current directory. The work directory
is unaffected: it is `work_dir` from the parameters file, on scratch, shared by every cohort.

#### Running as a Slurm job

```bash
./run_pipeline.sh CANDY_mpx --submit
./run_pipeline.sh CANDY_mpx --submit --resume
./run_pipeline.sh CANDY_mpx --submit --clean-stale-families
```

`--submit` runs Nextflow itself as a Slurm job on ghfc instead of in your shell, then returns. The
job is named `ghfc-ngs.<PROJECT>.<NAME>`, where `PROJECT` is the last directory of the
parameters' `data:` (`GHFC-GRCh38`, `SPARK-GRCh38`), since cohort names repeat across projects. It
uses 2 CPUs and 16 GB (`GHFC_NGS_HEAD_CPUS`, `GHFC_NGS_HEAD_MEM`,
JVM heap `GHFC_NGS_HEAD_HEAP`, default `12g`), and has no time limit, since ghfc has none. Its
console output goes to `ghfc-ngs.<JOBID>.log` in the launch directory. This replaces running the
pipeline in tmux on the login node: it survives a disconnect or a login-node reboot, and it can be
found and stopped by name. Compute nodes can submit jobs, so Nextflow on a node submits its tasks
exactly as it would from the login node.

A compute node reaches GitHub only through the cluster proxy, and Nextflow cannot fetch a pipeline
through it. So `--submit` pulls the pipeline on the machine you submit from, into
`<launch dir>/.nextflow-assets`, and the job runs that checkout without fetching anything. The job
therefore runs the code of the moment you submitted, not of the moment it started.
`GHFC_NGS_REVISION=<branch|tag|commit>` runs something other than `main`, with or without `--submit`.

The runner refuses to start a cohort that already has a `ghfc-ngs.<PROJECT>.<NAME>` job queued or
running,
because two runs of the same cohort would race on every output they publish.

To stop a submitted run, send SIGTERM to Nextflow alone. It cancels its own tasks, records the run
as `failed` in the cohort state file, and exits:

```bash
scancel --signal=TERM --batch --name=ghfc-ngs.GHFC-GRCh38.CANDY_mpx
```

A plain `scancel` kills Nextflow without giving it that chance, and leaves its tasks running.

Its tasks are tagged `--comment=ghfc-ngs:<PROJECT>/<NAME>`, so `squeue -O Comment` tells apart the
tasks of two live runs.

A cohort of another project is run by pointing `GHFC_NGS_COHORTS` at that project's `cohorts/`:

```bash
GHFC_NGS_COHORTS=/pasteur/helix/projects/ghfc_wgs/WES/SPARK-GRCh38/cohorts ./run_pipeline.sh test --submit
```

While a run is live, the cohort directory holds `.ghfc-ngs.progress.json`. It has the same
per-process counters as the Nextflow console, plus per-step completion re-measured against the
pedigree every 10 minutes. See [COHORT_STATE.md](COHORT_STATE.md#live-progress-ghfc-ngsprogressjson).

#### Full Pipeline (Default)

```bash
# With Apptainer (runs all steps)
./run_pipeline.sh --profile slurm,apptainer --params-file my_params.yml

# With Singularity
./run_pipeline.sh --profile slurm,singularity --params-file my_params.yml
```

#### Step-by-Step Execution

```bash
# Run only alignment step
./run_pipeline.sh --profile slurm,apptainer --steps "alignment" --params-file my_params.yml

# Run alignment and individual variant calling
./run_pipeline.sh --profile slurm,apptainer --steps "alignment,deepvariant_sample" --params-file my_params.yml

# Run only individual variant calling (assumes CRAM files exist)
./run_pipeline.sh --profile slurm,apptainer --steps "deepvariant_sample" --params-file my_params.yml

# Run only family calling (assumes gVCF files exist)
./run_pipeline.sh --profile slurm,apptainer --steps "deepvariant_family" --params-file my_params.yml

# Run full SNV/INDEL pipeline with annotation
./run_pipeline.sh --profile slurm,apptainer --steps "alignment,deepvariant_sample,deepvariant_family,annotation" --params-file my_params.yml

# Run CNV/SV calling with WisecondorX
./run_pipeline.sh --profile slurm,apptainer --steps "alignment,wisecondorx" --params-file my_params.yml

# Full pipeline (alignment through annotation and Wombat)
./run_pipeline.sh --profile slurm,apptainer --steps "alignment,deepvariant_sample,deepvariant_family,annotation,wombat,wombat_cohort,snvs_cohort,wisecondorx" --params-file my_params.yml
```

#### Testing and Debugging

```bash
# Dry run (check configuration without execution)
./run_pipeline.sh --profile slurm,apptainer --dry-run --params-file my_params.yml

# Stub run (fast execution for testing workflow logic)
./run_pipeline.sh --profile test --stub-run --params-file my_params.yml
```

#### Resume Failed Runs

```bash
./run_pipeline.sh CANDY_mpx --resume
./run_pipeline.sh CANDY_mpx --resume 6f1a2b3c-4d5e-6f70-8192-a3b4c5d6e7f8
./run_pipeline.sh --profile slurm,apptainer --resume --params-file my_params.yml
```

With a cohort name and no session, `--resume` resumes that cohort's last run: the `run_id` of
`last_run` in its `.ghfc-ngs.state.json`. A bare Nextflow `-resume` would resume the last run of the
launch directory instead, whichever cohort that was. A session ID or a run name (`happy_goldberg`)
can also be given explicitly. A run from before per-cohort launch directories has its cache in the
old shared directory (`$GHFC_NGS_LEGACY_LAUNCH`, default `/pasteur/helix/projects/ghfc_wgs/WGS/GHFC-GRCh38`).
The runner copies that session's cache into the cohort's launch directory before resuming.
Otherwise Nextflow would open an empty cache without warning and run every task again.

## Configuration

### Pipeline Architecture

The pipeline operates at the **family level** and automatically determines what needs to be done:

1. **Reads pedigree file** to identify families and individuals
2. **Checks existing outputs** to determine what steps are needed
3. **Validates dependencies** - ensures required steps are available
4. **Runs only necessary processes** based on missing files

### Pipeline Steps

The pipeline supports twenty-one main steps that must be explicitly listed in the `steps` parameter:

**Available Steps:**

- **`alignment`**: BWA-MEM2 alignment from FASTQ files and realignment from CRAM files. Produces CRAM files and coverage bedgraph files.
- **`deepvariant_sample`**: Individual variant calling using Google DeepVariant (3-stage process). Produces gVCF and VCF files, plus VAF bedgraph files.
- **`deepvariant_family`**: Family-based joint calling using GLnexus, followed by normalization and pedigree extraction. Produces family VCF/BCF files and family-specific pedigree files.
- **`annotation`**: Multi-step annotation workflow including gnomAD frequency annotation, rare/common variant filtering, VEP annotation, and additional bcftools annotations. Produces separate rare and common variant files.
- **`wombat`**: PyWombat variant filtering and prioritization using custom YAML configurations. Converts BCF to TSV and runs user-defined filtering rules.
- **`wombat_cohort`**: Concatenates every family's Wombat results into one cohort table per configuration. Family tables whose headers differ (built by other pywombat versions, or with and without `wombat_acmg_ruleset`) are merged by column name, a table leaving empty the columns it lacks.
- **`snvs_cohort`**: Merges every family's common variants into one cohort-level BCF. It used to merge the Wombat results as well; list `wombat_cohort` for those.
- **`wisecondorx`**: CNV/SV calling using WisecondorX. Includes NPZ conversion, prediction, family/cohort merging, and gene annotation.
- **`extractor`**: Extract specific variants from TSV lists across family BCFs, Wombat outputs, or individual gVCFs. Supports GRCh37→GRCh38 liftover.
- **`ancestry`**: Genetic ancestry and polygenic scores using [ancestry-pgs](https://github.com/bourgeron-lab/ancestry-pgs). Genotypes the reference panel sites directly from each sample's gVCF, merges them per family, then projects each family onto the panel and scores the PGS catalog. Cohort tables are concatenations of the family tables.
- **`roh`**: Runs of homozygosity and inbreeding using `ancestry-pgs roh`. Calls ROH on the ancestry step's family panel, scores each individual's F_ROH and its population-vs-recent split against unrelated reference genomes of the same ancestry region, reports the parents' kinship, and lists the genes in ROH.
- **`expansionhunter`**: Short tandem repeat genotyping with ExpansionHunter v5.0.0 on each sample's CRAM, against a variant catalog. Merges each family's calls into one VCF and a genotype table that classes every allele against published thresholds, then merges the families into cohort files with each allele's place in the cohort's distribution. Draws a REViewer read pileup of every flagged genotype.
- **`mei`**: Mobile element insertion (Alu, L1, SVA) calling with [MEGAnE](https://github.com/fcliquet/MEGAnE) v1.2.0, the fork that calls SVAs, on each sample's CRAM. Joint-calls each family's members, which genotypes every member at every member's insertion, and tabulates each child's insertions against its parents' genotypes and calls of any class, then chains the cohort's insertions into loci with their carrier frequency and ranks every PASS insertion against gnomAD-SV, the cohort and the genes. Replaces the `melt` step.
- **`cnv_coverage`**: Normalised coverage of each sample's CRAM on a fixed bin grid, as a bigWig for [genetics-viz](https://github.com/bourgeron-lab/genetics-viz) to show CNVs and SVs, with a JSON of its autosomal depth and sex-chromosome ratios. With `cnv_panel_dir`, also fits every sample of the cohort against a control panel.
- **`svengers`**: Per-sample CNV/SV calling with [SVengers](https://github.com/bourgeron-lab/SVengers) on its fast path: the CRAM is scanned for junction evidence, depth comes from the 1 kb mosdepth bedgraphs and B-allele fraction from the VAF bedgraph, against a panel of normals. Writes each sample's evidence store and raw calls, and makes its every-MAPQ depth bedgraph. Family and cohort stages are planned for SVengers 3.0 (`documentation/svengers_step_plan.md`).
- **`cnv_panel`**: Builds a versioned control panel - per-bin median and MAD of the controls' normalised coverage, for the autosomes, XX and XY - from every sample of a dedicated controls cohort.
- **`sampleqc`**: Sample and family QC with [somalier](https://github.com/brentp/somalier). Extracts each sample's allele counts at somalier's sites from its CRAM, checks every pair of a family against the relationship its pedigree gives them, infers every member's sex and karyotype, counts the Mendelian errors of each trio, then relates every sample of the cohort to find relatives, duplicates and swaps across families. Report-only: it flags, and blocks nothing.
- **`genomeqc`**: What kind of DNA and library each sample is, which `sampleqc` cannot tell. From each CRAM: the EBV genomes per cell (a genome from an EBV-transformed cell line passes every relatedness and Mendelian check, but its clonal somatic mutations come out as hundreds of extra de novo calls), the mtDNA copies, and `samtools stats` of chr20 (read length, duplicates, mismatches, insert size, indels in the alignments). The read names of 1 Mb of chr20: the instruments, runs, flowcells and lanes, and so the platform (HiSeq X, NovaSeq 6000, NovaSeq X...). From each CRAM index: the share of the CRAM in reads placed nowhere, which non-human DNA such as a saliva sample's oral bacteria raises; and from the chr20 stats, the reads whose mate maps to another chromosome, which a chimeric library raises. From each family BCF: every member's SNV and indel profile. From each sample's WisecondorX statistics and calls, when it has them: whether its coverage is too noisy (`CNV_NOISY`) or its calls too fragmented (`CNV_FRAGMENTED`) for its CNV calls to be trusted. Each sample gets a `seq_class` (read length, PCR) and a platform, and is flagged only against its class. Report-only.
- **`mito`**: Mitochondrial DNA, with gnomAD's recipe: each sample's chrM reads realigned to chrM and to chrM shifted by 8 kb (for the control region), called by Mutect2 in mitochondria mode, with each variant's heteroplasmy level and a tier against the sample's NUMT floor, its haplogroup (HaploGrep 3), a mixture of two mtDNA haplotypes (haplocheck) and its mtDNA copy number. Each family's maternal lineage check and transmission table (inherited, de novo, lost, with the shift from mother to child). The cohort's samples with their status, sites with homoplasmic and heteroplasmic counts, and the artefacts it shows. Report-only.
- **`upd`**: Uniparental disomy segments of every member, with coordinates, type (isodisomy, heterodisomy or mixed), parent of origin and a likelihood score with its supporting sites, from the family `norm.bcf`: an HMM of the child's genotypes given both parents (trio), or one parent and the gnomAD frequency of the missing one's allele (duo), and for a member with no parent in the BCF, the `roh` step's ROH segments (isodisomy only). Report-only.
- **`freq`**: Cohort allele frequencies with denominators for the rare split. Each sample gets a callable mask from its gVCF, each family a share (its counts at its rare variants, and an AN correction where its genotypes and masks disagree), and the cohort a new version of its accumulators: the counts, per-base AN arrays and a sites table (and BCF) with AC, AN, AF and carrier families, for all members and founders, in total and per ancestry and platform group, with the ancestry group maximum. A run updates the current version by what changed, and each cohort Wombat table gets a copy with the frequencies; `freq_snapshot` names a version to keep for good (a paper, a data freeze). Plan and limits: `documentation/freq_step_plan.md`.
- **`denovo`**: Evidence on every de novo candidate of the Wombat de novo table: region masks (LCR, tandem repeats, segmental duplications, satellites, low mappability, ENCODE blacklist, centromeres), clusters, a pileup of every family member's CRAM (parental and sibling reads, mosaic child, strand, read quality), parent of origin with [Unfazed](https://github.com/jbelyeu/unfazed), and a per-child count against the callable genome. Report-only: every candidate is kept, with flags.

**Step Dependencies:**

- `annotation` requires normalized family BCF files (triggers `deepvariant_family` if missing)
- `deepvariant_family` requires gVCF files (triggers `deepvariant_sample` if missing)
- `deepvariant_sample` requires CRAM files (triggers `alignment` if missing)
- `wombat` requires annotated BCF files (triggers `annotation` if missing)
- `wombat_cohort` requires every family's Wombat outputs (triggers `wombat` if missing)
- `snvs_cohort` requires common filtered BCFs (triggers `annotation` if missing)
- `wisecondorx` requires CRAM files. A sample with no CRAM is not sent to alignment: it is called only if its CRAM exists or is aligned in the same run for `deepvariant_sample`, and is left out otherwise
- `extractor` requires normalized BCFs, Wombat outputs, or gVCFs depending on extraction mode
- `ancestry` requires gVCF files only (triggers `deepvariant_sample` if missing). It does **not** use the normalized, annotated or cohort-merged call sets, so it can be run on its own with `steps: ["ancestry"]` even on a cohort whose annotation is incomplete
- `roh` requires the ancestry step's family panel and ancestry table (needs `ancestry` in `steps` if they are missing). Like `ancestry` it never reads the call sets, so `steps: ["ancestry", "roh"]` runs on its own
- `expansionhunter` requires CRAM files. Like `wisecondorx`, a sample with no CRAM is not sent to alignment: it is left out of its family's ExpansionHunter files, with a warning
- `mei` requires CRAM files, and treats a sample with none as `expansionhunter` does
- `cnv_coverage` requires CRAM files, and treats a sample with none as `expansionhunter` does
- `cnv_panel` requires every sample's coverage files (needs `cnv_coverage` in `steps` if any is missing)
- `svengers` requires CRAM files, and treats a sample with none as `expansionhunter` does. It also needs each sample's VAF bedgraph, on disk or made by `deepvariant_sample` in the run: a sample without one is left out, with a warning. It makes the depth bedgraphs it lacks itself. Whole-genome cohorts only (`bin: 1000`, no `glnexus_bed`)
- `sampleqc` requires CRAM files, and treats a sample with none as `expansionhunter` does. It reads the `cnv_coverage` JSONs and the family `norm.bcf` when they exist or are made in the run, and does without them otherwise
- `genomeqc` requires CRAM files, and treats a sample with none as `expansionhunter` does. It profiles the families whose `norm.bcf` exists or is made in the run, and does without the others
- `mito` requires CRAM files, and treats a sample with none as `expansionhunter` does
- `upd` requires normalized family BCF files (needs `deepvariant_family` in `steps` if they are missing) and `gnomad_file`. It reads the `cnv_coverage` JSONs and the `roh` tables when they exist or are made in the run; without roh tables, a member with no parent in its family's BCF gets no isodisomy calls. Its mask is the roh panel of `ancestry_reference`, without which it warns
- `freq` requires each family's rare split (made by `annotation`; a family without one is left out, with a warning) and the gVCFs. It reads `freq_exclude` (samples or families left out by hand) and the cohort's sample QC and genome QC tables on disk for who is left out and each sample's platform, each family's ancestry table for its ancestry region, and the cohort Wombat tables, on disk or made in the run
- `denovo` requires normalized family BCF files (needs `deepvariant_family` in `steps` if they are missing), the Wombat table of `denovo_wombat_config` (a family whose table is due without `wombat` in `steps` waits, with a warning) and the mask bundle of `denovo_masks`. It reads the CRAMs and coverage bedgraphs, on disk or made in the run
- The pipeline will error if required steps are not listed in parameters

### Workflow Details

#### Alignment Workflow

Handles alignment from FASTQ files and realignment from existing CRAM files, with BWA-MEM2 (default) or minibwa (`aligner`). Supports:
- Alignment from paired-end FASTQ files with multiple sequencing units per sample, merged before duplicate marking so that duplicates are marked across units
- Realignment from GRCh37 or GRCh38 CRAM files, re-extracted with `samtools collate | samtools fastq`
- Sorting and CRAM writing with samtools
- Generation of coverage bedgraph files (binned by `bin` parameter)

**Outputs:** CRAM files, CRAM indices, coverage bedgraph files

#### DeepVariant Sample Workflow

Runs individual variant calling using Google DeepVariant's 3-stage pipeline:
1. `make_examples` - Extract candidate variant regions
2. `call_variants` - Call variants using deep learning model
3. `postprocess_variants` - Generate final VCF and gVCF files

Also generates VAF (Variant Allele Frequency) bedgraph files for visualization.

**chrX and chrY.** With `deepvariant_haploid` (the default), `postprocess_variants` genotypes chrX and chrY as haploid outside the PARs, on the contigs the sample's coverage sex gives: both for XY and XYY, chrY for XXY, none for XX. An ambiguous coverage, a pedigree sex that disagrees with it, a sample QC flag on the sex chromosomes or no coverage at all keep the call diploid. The coverage comes from `cnv_coverage`, on disk or from the same run, so list that step with this one. What was decided is written beside the gVCF as `<barcode>.ploidy.json`; a gVCF without one was called diploid. Samples already called are left as they are, and counted in the plan summary; `deepvariant_sex_recall` calls their chrX and chrY again and splices them into the files they have, and `clean_ploidy_stale_families` rebuilds the families built before. See [documentation/params.md](documentation/params.md#chrx-and-chry-deepvariant_haploid).

**Outputs:** VCF files, gVCF files, the ploidy record, VAF bedgraph files

#### DeepVariant Family Workflow

Performs family-based joint calling and post-processing:
1. Run GLnexus to jointly call variants across family members
2. Normalize variants with bcftools (left-align and normalize indels)
3. Extract family-specific pedigree from main pedigree file

**Outputs:** Normalized BCF files, family pedigree files

#### Annotation Workflow

Multi-step annotation and filtering pipeline:
1. **gnomAD annotation** - Add population frequency information
2. **Rare/Common filtering** - Split variants based on frequency threshold
3. **Common variant processing** - Keep only GT field for common variants
4. **VEP annotation** - Annotate rare variants with Ensembl VEP
5. **Additional annotations** - Add custom annotations with bcftools

**Outputs:** Rare VCF (pre-VEP), rare VCF (VEP annotated), rare BCF (fully annotated), common BCF, common BCF (GT only)

#### Wombat Workflow

PyWombat-based variant filtering and prioritization:
1. **BCF to TSV conversion** - Convert annotated BCF to TSV format
2. **PyWombat filtering** - Apply user-defined filtering rules from YAML configurations

Supports multiple configuration files for different filtering strategies (e.g., rare high-impact variants, de novo mutations, loss-of-function variants).

**The pedigree.** pywombat is given the family's rows in the cohort pedigree of the run, with a header, unknown parents as `0` and the sex as `1`, `2` or `0` (so a pedigree writing `1.0` reaches it as `1`). It does not read the family's `${FID}.pedigree.tsv`.

**What reruns.** Each table is written beside `wombat/inputs/<table>.inputs.tsv`, a snapshot of the family's pedigree rows, normalised and without the phenotype (`lib/FamilyPedigree.groovy`). A family whose snapshot for the run differs is redone, so correcting a father, a mother or a sex reruns its tables, though every file is in place, and the cohort tables are merged again. A table from before the snapshots has none; it is taken as built from the family's `${FID}.pedigree.tsv`, and redone if that file does not hold the cohort's rows. A family listed by two cohorts with different rows is redone by each cohort's run in turn.

**Outputs:** TSV.gz file (BCF converted), filtered TSV files (one per config), each with its inputs snapshot

#### Wombat Cohort Workflow

Concatenates the Wombat filtered results of every family into one table per configuration. A
table is only written once every family has its own, never from part of the cohort, and is
written again whenever a family's Wombat results are (re)built in the run.

**Outputs:** Cohort-level Wombat TSV files

#### SNVs Cohort Workflow

Merges the common variant BCFs of every family into one cohort-level BCF, again whenever a
family is (re)annotated in the run.

**Outputs:** Cohort-level common variant BCF

#### WisecondorX Workflow

CNV/SV calling using WisecondorX:
1. **NPZ conversion** - Convert CRAM to NPZ format for WisecondorX
2. **Predict** - Call CNVs using WisecondorX predict; after the `svengers` step, a sample whose wave QC gives a cause in `wisecondorx_wave_causes` has its coverage wave divided out of the counts first. `<ID>.wisecondorx.json` records the reference, arguments and wave, and a sample whose record differs from the run's is predicted again
3. **Chr reformat** - Reformat chromosome names
4. **Family merge** - Merge aberrations within families
5. **Annotation** - Annotate aberrations with gene and exon information
6. **Cohort merge** - Merge aberrations across all families, again whenever a family's annotated aberrations are (re)built in the run

**Outputs:** NPZ files, individual aberrations BED, family aberrations BED (annotated), cohort aberrations BED

#### Extractor Workflow

Extract specific variants from TSV lists across the cohort:
1. **Refactor TSV** - Parse and validate input TSV (supports GRCh37/38 with liftover)
2. **Extract from sources**:
   - Family BCFs (normalized joint calls)
   - Family TSVs (Wombat annotated variants)
   - Individual gVCFs (sample-specific calls)
3. **Aggregate** - Combine results per family and across cohort

Useful for validating specific variants, extracting variants of interest, or comparing calls across sources.

**Outputs:** Extracted variants TSV, per-family aggregated TSV, cohort-aggregated TSV

#### Ancestry / PGS Workflow

Genetic ancestry and polygenic scores per family, and a cohort-level aggregate:
1. **Panel sites** - Verify the reference bundle and build the union of the two site lists it carries (once per run)
2. **Panel extraction** - For each sample, genotype the panel sites straight from the DeepVariant gVCF
3. **Family merge** - Join the family's per-sample panel genotypes into one family BCF
4. **Scoring** - Per family: projected principal components with an ancestry label, admixture proportions, raw polygenic scores, then the ancestry-adjusted scores and z-scores
5. **Cohort merge** - Concatenate the family tables into cohort tables, with a `family_id` column

**Why the extraction reads gVCFs.** The two site lists are not nested: the LD-pruned
ancestry panel used for the components and admixture, and the PGS catalog list, overlap
only partially, so a single extraction covers their union. More importantly, a gVCF
carries reference blocks, so a panel site with coverage and no variant is reported as
`0/0` while a site with no coverage stays `./.`. A family's own `common_gt.bcf` holds
only the sites where the family carries an alt allele — roughly 57% of the panel for a
trio, less for a duo — which is well below the 90% per-sample coverage that the
admixture projection requires, and enough to distort the projected components. Reading
the gVCF recovers the rest.

Two consequences worth knowing:

- **Results do not depend on cohort composition.** Each sample is genotyped against the
  reference bundle alone, so adding a family never changes another family's components
  or scores.
- **Cohort tables are exact concatenations.** Every value is a per-sample projection
  against the bundle, so a sample's row is identical whether its family was scored alone
  or as part of a cohort-wide run — there is nothing to recompute at cohort level.

The `ancestry_panel_name` label is part of every output file name, and since the
pipeline decides what to recompute from what exists on disk, that label is the only
thing that invalidates earlier results. Bump it whenever the depth/quality thresholds
or the reference bundle change.

The extraction logic ships with a self-contained branch-coverage test that needs only
`bcftools` and `python3` — it builds a synthetic gVCF exercising every decision branch
and asserts the genotype expected at each panel site:

```bash
modules/ancestry/scripts/panel_genotype_test
```

**Outputs:** Per-sample panel genotype BCF and call-rate stats, family panel genotype BCF, per-family PCs / ancestry labels / admixture proportions / raw, adjusted and z-scored PGS with a QC JSON per command, and the cohort-level concatenation of each table

#### ROH / Inbreeding Workflow

Runs of homozygosity (ROH) and genomic inbreeding per individual, and a cohort-level aggregate:
1. **Calling and scoring** - Per family, with `ancestry-pgs roh` on the family panel the ancestry step built:
   - BCFtools/RoH at the 1.04 M catalog sites, with each member's ancestry-matched allele frequencies and a genetic map
   - F_ROH, split by segment length
   - the parents' kinship
   - genes in ROH
2. **Cohort merge** - Concatenate the family tables, and count ROH islands among the cohort's founders

**Why not `common_gt.bcf`.** ROH calling reads homozygosity from the genotypes it is
given. `common_gt.bcf` holds only sites where someone in the family carries an alt allele,
so most of the hom-ref evidence is absent, and how much is absent depends on family size:
about 43% of panel sites are missing for a trio and 72% for a singleton. F_ROH would then
differ between a singleton and a trio child with the same genome. The ancestry panel is
genotyped from gVCFs, where a covered site with no variant is a real `0/0`, so it has
none of this. The tool refuses a sample whose hom-ref calls fall far below what its allele
frequencies predict.

**Reading the results.** In `froh.tsv`:
- `froh_1.5mb` is the conventional F_ROH: the length of ROH ≥ 1.5 Mb over the autosomal length the panel covers (McQuillan et al. 2008).
- `f_short`, `f_intermediate` and `f_long` split it by segment length (< 1.5, 1.5–10 and ≥ 10 cM). A segment from a common ancestor *g* generations back averages about 100/(2*g*) cM. Short segments therefore reflect population history (LD, bottlenecks, endogamy), and long ones the parents' own relatedness (Pemberton et al. 2012; Ceballos et al. 2018).
- Each value comes with its percentile among unrelated 1kGP+HGDP reference individuals of the same ancestry region (`pct_*`).
- `homozygosity_pattern` summarises that comparison as `recent`, `population`, both or `typical`.
- `froh_category` applies the published thresholds of Yengo et al. (2019) and the ACMG standard (Gonzales et al. 2022): `first-cousin-like` > 0.03, `second-degree-like` > 0.10, `first-degree-like` > 0.17.
- `upd_candidate_chrom` flags an isolated block of long ROH on one chromosome, which suggests uniparental isodisomy rather than inbreeding.
- For a child whose parents are both sequenced, `parents_kinship` (KING-robust) is the expected F, a check independent of the child's own ROH.

Detecting a probable first-degree parental relationship can reveal incest. Handle these
findings under an explicit institutional policy (ACMG points to consider, Rehder et al. 2013).

**Genes and hotspots.** `roh_genes.tsv` lists every gene overlapping a ROH of at least
`roh_min_gene_roh_mb` (1 Mb), using the gencode BEDs of `annotation_gencode`. Each row
gives the fraction of the gene in the ROH and in the reference ROH hotspots of the
individual's region. Hotspots, or ROH islands, are 100 kb windows homozygous in many
outbred people, and are less informative for a recessive hypothesis. The cohort's own
islands are in `roh_windows.tsv`.

Results do not depend on cohort composition. Frequencies, reference distributions and
hotspots all come from the bundle, and each member is called on its own. The cohort
tables are exact concatenations, apart from the founders-only window count.

The cohort merge ships with a self-contained test that needs only `python3`:

```bash
modules/roh/scripts/roh_cohort_merge_test
```

**What reruns.** `froh.tsv` gives each member's parents, their kinship and the inbreeding it predicts, so a family's tables are written beside `inputs.tsv`, a snapshot of who its members' parents are (`lib/InputsSnapshot.groovy`). A family whose snapshot for the run differs is called again, and the cohort tables with it: an edited father or mother is enough, an edited sex or phenotype redoes nothing. Tables from before the snapshots have none; they name the parents they were built from, and are called again only when those are not the pedigree's.

**Outputs:** Per family: per-individual inbreeding table, ROH segments, genes in ROH, pairwise kinship (families of two or more), QC JSON and the inputs snapshot. Per cohort: their concatenations and the founders' ROH window counts.

#### ExpansionHunter Workflow

Short tandem repeat (STR) genotyping with [ExpansionHunter](https://github.com/Illumina/ExpansionHunter) v5.0.0, per sample, then merged per family and per cohort:
1. **Calling** - Per sample, every locus of `expansionhunter_catalog` is genotyped from the CRAM, with the sex from the pedigree. The realigned reads are kept, sorted and indexed, for IGV or REViewer
2. **Family merge** - The members' VCFs are merged into one, and a genotype table is written: one row per locus and member, with each allele's repeat count, confidence interval, read support, class against `expansionhunter_thresholds`, confidence given the member's read length, and the row's severity
3. **Cohort merge** - The family VCFs are merged. The family tables are concatenated, with each member's percentile among the cohort's founders. A per-locus summary and the genotypes to review (severity `high` or `medium`) are written alongside
4. **Pileups** - Per family, [REViewer](https://github.com/Illumina/REViewer) 0.2.7 draws the realigned reads of each member's genotypes of severity `high` or `medium` as an SVG, when `expansionhunter_reviewer` is on and thresholds are given

ExpansionHunter does not count the repeat in the alignment as it stands. It builds a graph of each locus (left flank, repeat, right flank), realigns the region's reads onto it, and estimates the length of both alleles. That is how it goes past the read length: a read lying wholly inside the repeat gives no exact length, but the number of such reads bounds the expansion from below.

**Sex.** ExpansionHunter genotypes chrX according to the sex it is given: one allele for a male, two for a female. It is read from the pedigree. A sample of unknown sex (0, -9) is genotyped as female, which only matters at the chrX loci (AR, ARX, FMR1, AFF2 and ZIC3 in the default catalog).

**CRAM 3.1.** The image's ExpansionHunter is the bioconda build linked against htslib 1.22, which reads CRAM 3.1 directly. Illumina's release binary cannot, and the cohort's first run had to transcode every CRAM 3.1 to 3.0 first, at up to an hour per sample.

**Reading the genotype tables.** In `genotypes.tsv`:
- `allele1` and `allele2` are the repeat counts of the two alleles, `allele1` being the shorter. A male's chrX locus has one allele, and `allele2` is `.`.
- `allele1_support` and `allele2_support` say what kind of reads support each allele, and matter most:
  - `SPANNING` - reads cover the whole repeat: the length is exact, and the allele short.
  - `FLANKING` - only the flanks are covered: the length is a lower bound.
  - `INREPEAT` - reads lie wholly inside the repeat: a frank expansion beyond the read length, the mode expected of a pathogenic expansion.
- A long allele supported by `FLANKING` reads alone, at a locus where the rest of the cohort is `SPANNING`, is a probable artefact. `allele*_ci` gives the confidence interval; a wide one on a long allele is the norm.
- `locus_coverage` is the local depth. ExpansionHunter's `filter` is `LowDepth` below 10x, or when fewer than 5 reads span a breakend.
- `allele1_class` and `allele2_class` compare each count with `expansionhunter_thresholds`, inclusive thresholds checked in this order: `pathogenic` (at least `pathogenic_min`), `premutation` (at least `premutation_min`, when the locus has one), `intermediate` (at least `intermediate_min`, when the locus has one), `normal` (at most `normal_max`, or anything lower when `normal_max` is empty), otherwise `above_normal`. A locus with no thresholds row is left `.`.
- `status` combines a member's alleles by inheritance. At AR loci, and XLR loci with two alleles, one pathogenic allele makes a `carrier` and two make `pathogenic`. Any other inheritance takes the highest allele class.
- `allele1_confidence` and `allele2_confidence` say whether an allele past `normal_max` can be trusted, from its reads and the member's `read_length` (from its ExpansionHunter JSON). It is `low` when the allele is short enough to be spanned (its length in bp at most the read length minus 20) but fewer than 2 reads span it; when it is longer but fewer than 3 reads lie inside the repeat; at a locus whose motif has an N (ARX's and PHOX2B's GCN), where GC-rich flanks pass for in-repeat reads, unless 2 reads span it; and when the reference allele itself cannot be spanned and the pathogenic range starts within two read lengths, so that normal alleles make as many in-repeat reads as pathogenic ones (TBP, ATXN1 and THAP11 with 100 bp reads). Otherwise `ok`.
- `severity` ranks the row: `high` for a pathogenic status, `medium` for a premutation, `info` for an intermediate allele, a carrier, or any status at a locus whose thresholds row says `report` `risk` (a common risk allele, as TCF4's for Fuchs dystrophy). A low-confidence allele drops the row one rank. Only `high` and `medium` rows are in `flags.tsv` and drawn by REViewer.
- `father` and `mother` are filled in only for parents genotyped in the family. `parents_max_allele` is the longest allele either of them carries. A child's allele well above it is an expansion on transmission, or an artefact.

**Comparing with the cohort.** An allele classed pathogenic in dozens of unrelated individuals says something about the locus, the catalog or the thresholds, not about the individuals. `loci.tsv` gives, per locus, the founders' longest-allele distribution and how many members reach each status and severity. In GHFC-GRCh38, about 200 samples carry an ARX_2 allele at or above its pathogenic threshold, nearly all of low confidence: 100 bp genomes, and calls no read spans. XYLT1's catalog region counts more units than the published normal range, so nearly every sample is `above_normal`. Founders are members with no genotyped parent in their family, so a family does not count an allele several times over. `cohort_percentile` places each member's longest allele among them.

**The catalog label.** Nothing on disk records which catalog a call was made with, so `expansionhunter_catalog_name` is part of every output file name. Give a new catalog a new label and it is recomputed in full; keep the label and the existing calls are reused as they are. The thresholds are not in any file name. Instead each family table has an `inputs.tsv` beside it: the family's pedigree rows and the checksums of the thresholds table and of `eh_family_table`. A family whose snapshot differs is rebuilt from the existing calls, so an edited threshold, a pipeline update that changes the classification or a corrected pedigree reaches every family on the next run.

The family and cohort table scripts ship with a self-contained test that needs only `python3`:

```bash
modules/expansionhunter/scripts/eh_tables_test
```

**Reading a pileup.** Each SVG shows the reads REViewer assigned to the two haplotypes it found most consistent with the genotype, repeat in the middle. A correct call spreads the reads evenly along each allele; a size that is over- or underestimated leaves part of an allele bare, or reads piled where they do not fit. Repeats longer than the fragment length are capped at it, so a large expansion is judged by its in-repeat reads, not its drawn length. `metrics.tsv` gives each allele's depth: one far below the locus' other allele is suspect. The SVGs open in any browser, scaled to the window.

**Outputs:** Per sample: VCF, JSON, realigned BAM, and the REViewer pileups of the flagged genotypes with their metrics. Per family: merged VCF and genotype table. Per cohort: merged VCF, concatenated genotype table with cohort percentiles, per-locus summary and flagged genotypes.

#### MEI Workflow

Mobile element insertion (MEI) calling with [MEGAnE](https://github.com/fcliquet/MEGAnE) v1.2.0 (image `fcliquet/megane:1.2.0`, which adds `ps` for Nextflow and reads CRAM 3.1), per sample, then joint-called per family and scored per cohort:
1. **Calling** - Per sample, MEGAnE's `call_genotype_38` calls and genotypes the insertions of Alu, L1, SVA and Dfam's other mobile elements in the CRAM, and the reference elements the sample lacks (absent MEs), against `ref` and its k-mer set (`mei_kmer`). The fork adds the SVAs MEGAnE misses (INFO/RESCUE, rules R1 to R5) and gives the same calls from run to run
2. **Family joint calling** - MEGAnE's `joint_calling_hs` merges the members' insertions into one site list and genotypes every member at every site from the evidence each member's call kept, without reading the CRAMs again; the same for the absent MEs. Each PASS Alu, L1 or SVA insertion of a child with a genotyped parent is then checked against each parent's joint genotype and its own nearest call of any class within 100 bp, and labelled inherited, absent in both parents (a de novo candidate), uncertain, or undecided for want of a genotyped parent
3. **Cohort scoring** - Every sample's PASS Alu, L1 and SVA sites are chained into cohort loci per class, a site joining a locus when it starts at most 50 bp after it ends, with the share of samples carrying each. Every PASS insertion is then ranked by `2(1 - gnomAD-SV AF) + 2(1 - cohort AF) + impact + 0.5 CN_conf`, impact being 1 exonic (coding, UTR, non-coding exon), 0.5 genic (splice region, intron), 0 intergenic (upstream, intergenic), and `CN_conf` 1 when MEGAnE's genotype is of high confidence

The scoring keeps the weights of the cohort's first MEI analysis (MELT 2.2.2), with MEGAnE's genotype confidence in place of MELT's breakpoint evidence (ASSESS) and the gencode exons in place of MELT's gene annotation.

**Why MEGAnE.** MELT's licence forbids changing it or passing its outputs on, and MEGAnE (MIT) missed most SVAs. On the nine 1000 Genomes high-coverage genomes held out from tuning, against the HGSVC3 long-read calls, the fork calls SVAs with precision 0.887 and recall 0.767 (MEGAnE v1.0.0.beta: 0.65 and 0.25), and genotypes 96% of the true ones right; Alu and L1 are MEGAnE's own. The benchmark is in the fork's `bench/`.

**The k-mer set.** MEGAnE needs a k-mer set of the reference, built once with the image's `build_kmerset` (about 15 minutes, see `documentation/params.md`); `mei_kmer` is its `.mk`, with the `.mi` beside it.

**Resources.** A sample takes 1 to 4 hours at 30-40x on 4 CPUs and up to 8 GB of memory; it asks for 12 GB, retried with 12 GB more after running out of memory (exit 137 or 140), twice. Any other failure is not retried and does not stop the run; it skips that sample's family and the cohort scoring, with a warning. A CRAM whose contigs are not the reference's (aligned to `1` rather than `chr1`) fails at once with status 64. CRAM 3.1 is read as it is.

**What a de novo candidate is.** MEGAnE calls each sample on its own, and a parent's call is often missed, placed a few bases off, or given another class (an SVA called Alu or L1). Joint calling recovers much of this: a parent genotyped `0/0` at the child's site was looked at and lacks it. The transmission table also takes a parent's own call of any class and FILTER within 100 bp as the insertion. An insertion `absent_in_parents` is still only a candidate de novo, to be checked in the parents' reads.

`transmission`:
- `inherited_both`, `inherited_father`, `inherited_mother` - the parents genotyped non-reference at the joint record of the same class nearest the insertion, within 100 bp, or with a call of their own within 100 bp, of any class or FILTER (the parent columns show which)
- `absent_in_parents` - both parents genotyped, both `0/0` in the joint VCF, neither with a call: a de novo candidate
- `parent_uncertain` - neither parent has it, but a joint genotype is missing (`.`) or there is no joint record of the class near the insertion
- `parent_ungenotyped` - no call in the genotyped parent, and the other one unknown in the pedigree or without MEGAnE calls

`masked` is 1 for an insertion in a centromere or an acrocentric short arm (`modules/mei/resources/GRCh38.mei_mask.bed`, UCSC's acen, gvar and stalk bands with 50 kb on each side): in the cohort's trios, the calls found there in a child alone were artefacts.

**The label.** `mei_label` is part of every output file name, as `expansionhunter_catalog_name` is. The cohort files are rebuilt whenever a sample is called, since every new call changes the cohort frequencies.

**What reruns.** The transmission table reads each child against its parents, so a family's files are written beside `inputs.tsv`, a snapshot of who its members' parents are, as for ROH. A family whose snapshot for the run differs, or that has none, is joint-called again; an edited sex or phenotype redoes nothing. The sample calls and the cohort files do not read the pedigree.

**MELT's calls.** The `melt` step is gone, and listing it stops the run. The calls it made stay under `mei/melt/`, untouched; the `mei` step writes under `mei/megane/`.

The transmission and scoring scripts each ship with a self-contained test that needs only `python3`:

```bash
modules/mei/scripts/mei_family_transmission_test
modules/mei/scripts/mei_cohort_score_test
```

**Outputs:** Per sample: the insertion and absent-ME VCFs, the joint-calling inputs and the SVA rescue table. Per family: the joint insertion and absent-ME VCFs, the transmission table and the inputs snapshot. Per cohort: the loci BED and the ranked candidates.

#### CNV Coverage and Control Panel Workflows

Normalised coverage for viewing CNVs and SVs in genetics-viz, which reads these files directly and divides a sample by a panel's median at view time: corrected copy number = expected ploidy × sample / panel median. The per-sample files therefore never depend on a panel.

1. **Sample coverage** (`cnv_coverage`) - mosdepth bins the CRAM (`-n --fast-mode --by <cnv_cov_bin> -Q <cnv_cov_mapq>`, its default flag filter). chr1-22, chrX and chrY are kept, on mosdepth's grid from 0 with the last bin of each contig truncated, and every bin is written, zeros included, so a homozygous deletion reads 0 rather than missing. Each bin holds `2 × depth / autosomal median`, the median of the chr1-22 bins with coverage, rounded to `cnv_cov_round`
2. **Control panel** (`cnv_panel`, in the controls cohort only) - per bin, the median and the unscaled MAD of the controls' values, for `autosomes` (chr1-22, every retained control), `XX` (chrX) and `XY` (chrX and chrY). Each control is fitted against the median of the others, as the MAD of the log2 ratio over the autosomal bins where that median is at least 1; controls above `cnv_panel_max_fit_mad` are excluded and the panel computed once more. Sex comes from the pedigree, and is checked against the coverage: a control whose two disagree, or that looks aneuploid, stays out of the sex groups but in `autosomes`
3. **Cohort fit** (`cnv_coverage` with `cnv_panel_dir`) - the same fit of every sample against the panel's autosomal median, so that genetics-viz can flag samples that match it poorly
4. **Corrected coverage** (`cnv_coverage`, `cnv_cov_correct`, on by default) - beside each sample's raw files, `<ID>.cov_b<bin>q<mapq>c.{bw,json}`: the raw coverage with regional GC divided out (the median per 1 % GC stratum of the bins' GC over `cnv_cov_gc_window` bp) and, when `svengers_label` names a SVengers call whose `wave-qc` fitted one, its megabase-scale coverage wave too. Made after the `svengers` step, whose wave tracks it reads, and again when a sample's raw coverage or wave changes
5. **Corrected panel** (`cnv_panel`, `cnv_cov_correct`) - `cnv_panel/v<version>c/`, the same panel from the corrected coverage, tag `cov_b<bin>q<mapq>c`. genetics-viz divides a corrected sample only by it: the raw panel's median carries the cohort's average GC bias

**Sex.** `chrX_ratio` is the median normalised value over the non-PAR chrX bins with coverage, halved; `chrY_ratio` the same over the non-PAR chrY bins less than half N in the reference, so that an XX sample reads about 0 rather than the level of its mismapped reads. XX reads about 1/0, XY 0.5/0.5. Twice each ratio estimates a copy number, which must be within 0.25 of a whole number, or the sample is `ambiguous`; otherwise it is spelled out: `XX`, `XY`, `X0`, `XXY`, ... The PARs are those of GRCh38; with the no-alt analysis set the chrY PARs are N-masked, so PAR reads land on chrX.

**A panel version is built once.** `cohorts/<cohort>/cnv_panel/v<cnv_panel_version>/` is self-contained, to be referenced as it is by other cohorts' `cnv_panel_dir` and by genetics-viz, and is never overwritten: a complete one is skipped, a partial one stops the run. Controls added since it was built are reported, and need a new version.

**The tag.** `cov_b<bin>q<mapq>` is in every file name. genetics-viz refuses to divide a sample by a panel of another tag, and so does the fit, which is skipped with a warning.

**What reruns.** The fit holds each sample's coverage sex against its pedigree sex, so it is written beside `fit.inputs.tsv`, a snapshot of the family and pedigree sex of every sample with coverage. It is built again when a sample's coverage is computed, and when the snapshot for the run differs or is missing: an edited sex, or a sample moved to another family. The samples' own files do not read the pedigree.

The script behind all three ships with a self-contained test, which needs `python3` with numpy, pandas and pyBigWig:

```bash
modules/cnv/scripts/cnv_coverage_test
```

**Why corrected.** Many genomes carry coverage waves of a few hundred kb to several Mb that follow regional GC or replication timing (library preparation, proliferating cell lines); they make false CNV-like steps in the viewer. On 25 GHFC genomes, each against the median of 80 panel controls processed alike, the SD of the 100 kb log2 ratio of 20 wavy genomes fell from 0.07-0.18 (raw) to 0.025-0.05 for 17 of them (GC and wave; 0.08-0.10 for the other 3), against 0.07-0.17 with GC alone; that of 5 genomes without a wave from 0.03-0.08 to 0.022. At 1 kb the noise is lower or unchanged in 19 of the 25, and 4-9 % higher in 6 with a GC or replication-timing wave.

**Outputs:** Per sample: the bigWig and its JSON, and the corrected ones. Per cohort: the fit table with its inputs snapshot, and in the controls cohort the panel version directory and its corrected twin.

#### SVengers Workflow

Per-sample CNV/SV calling with SVengers' `call`, on its fast path (`workflows/svengers.nf`; parameters and details in [documentation/params.md](documentation/params.md#svengers)):

1. **Depth tracks** - SVengers reads two 1 kb median depth bedgraphs beside the CRAM: `<ID>.by1000.bedgraph.gz`, MAPQ ≥ 40, the alignment step's, and `<ID>.by1000.q0.bedgraph.gz`, every MAPQ, made by this step. Both come from the same `MOSDEPTH` process (`mosdepth -b 1000 -n -x -m -Q <mapq>`), then `tabix`. The step makes a sample's every-MAPQ track when it is missing, and its MAPQ 40 track only when that is missing and the run's alignment does not make it
2. **Call** - `svengers call` scans the CRAM for junction evidence only; depth comes from the two tracks, B-allele fraction from the VAF bedgraph that `deepvariant_sample` derives from the DeepVariant VCF, and the panel of normals (`svengers_pon`) normalises the depth. The store and the VCF are renamed with `svengers_label`

**Backfill.** Nothing to migrate: `--steps svengers` on a cohort calls every sample without a complete call under the label, after making its missing depth tracks. Run it with `--dry-run` first to see the counts. A call takes 7-10 min on 8 CPUs and about 5 GB, up to ~31 GB for junction-dense genomes; by SVengers' measurements the store is roughly 0.9 GB per genome. SVengers stores from runs outside ghfc-ngs are not imported.

3. **Wave QC** - `svengers wave-qc` on every new call, and on calls on disk without one: `<ID>.<label>.wave_qc.tsv`, the sample's coverage-wave scores before and after correction and their likely cause (GC, replication timing), for the sample QC metrics; and, when `svengers_pon` carries a wave basis, `<ID>.<label>.wave.bedgraph.gz`, the fitted wave the corrected coverage of `cnv_coverage` divides out

**Outputs:** Per sample: the evidence store, the raw call VCF, the call log, the wave QC row and wave track; beside the CRAM, the every-MAPQ depth bedgraph.

#### Sample QC Workflow

Relatedness, pedigree and sex checks, per family and then per cohort, with [somalier](https://github.com/brentp/somalier) 0.3.5:
1. **Extraction** - Per sample, `somalier extract` counts the reads of each allele at somalier's sites (`somalier_sites`; for GRCh38 17,384 autosomal SNPs of allele frequency near 0.5, 365 on chrX, 17 on chrY) in the CRAM. The counts come from the reads, not from the variant calls, and the sample name stored is the barcode whatever the CRAM's read group says
2. **Family** - `somalier relate` of the members, with `sampleqc_hom_cutoff` (0.1) as its homozygous cutoff rather than somalier's 0.01, gives each pair its IBS0 (opposite homozygotes), IBS2 and shared heterozygotes. `sampleqc_classify` turns them into the KING-robust kinship, classes the pair (duplicate, parent-offspring, full siblings, second degree, third degree, unrelated) and compares it with the relationship the pedigree gives, by the kinship coefficient of the pedigree graph, so half-sibs, grandparents, uncles and cousins are covered. A parent written `0` is one not in the pedigree, so a pair closer than the pedigree says is information (siblings whose parents are missing, consanguineous spouses) and only one more distant contradicts it. From the extracts, it computes each member's contamination (CHARR) and finds a parent and child whose opposite homozygotes lie on one chromosome (UPD). With the family's `norm.bcf`, it also counts each trio's Mendelian errors and each parent-child pair's opposite homozygotes. Each member gets a sex and a karyotype from its X and Y copy numbers - those of its `cnv_coverage` JSON when there is one, somalier's depth otherwise - checked against its X heterozygosity
3. **Cohort** - `somalier relate` of every sample (past `sampleqc_relate_block_size`, 10,000, of each pair of blocks of the samples, one task each, keeping the pairs the cohort needs), then the family tables in one, with the pairs of different families related at the third degree or closer: cryptic relatives, duplicates across families, and a member unrelated to its own family but related to another (a likely swap). A cross-family pair at the second degree or closer must also have the IBS0 of relatives, about half that of the cohort's unrelated pairs, or it is shared ancestry; the third degree is information. A sample with CHARR of 0.05 or more relates to everyone, and its cross-family pairs are left out. somalier's interactive HTML of every pair is kept, but for a cohort related in blocks

**What reruns.** Each family's tables are written beside `inputs.tsv`, a snapshot of what they were built from: its pedigree rows, normalised and without the phenotype, which members have an extract and a coverage JSON, and whether its BCF was read (`lib/InputsSnapshot.groovy`). A family whose snapshot for the run differs is redone - so correcting a father or a sex reruns that family, though every file is in place - and the cohort is redone whenever a family is, or one is added or removed. This is the only step that looks at the pedigree a result was built from, rather than only at which files exist.

**Report-only.** Nothing downstream reads the flags: read `flags.tsv`, correct the pedigree or the samples, and run again. The flags, their severity and the thresholds are in [documentation/params.md](documentation/params.md#sample-qc).

The classifier ships with a self-contained test, which needs only `python3`:

```bash
modules/sampleqc/scripts/sampleqc_classify_test
```

**Outputs:** Per sample: the `.somalier` extract. Per family: the samples, pairs and flags tables and the inputs snapshot. Per cohort: the same tables, somalier's HTML and the snapshot.

#### Genome QC Workflow

What kind of DNA and library each sample is, beside `sampleqc`'s relatedness and sex, in `fcliquet/genomeqc:1.0.0` (samtools, bcftools and htslib 1.24):
1. **Sample** - From the CRAM, the reads of MAPQ 20 or more, primary and not duplicate, on chrEBV, chrM and chr20 (index jumps), and `samtools stats` of chr20, about 2% of the reads. chr20 stands for the genome: an EBV-transformed cell line carries tens of EBV genomes per cell, blood almost none. On one cohort's samples, blood read under 0.002 EBV genomes per cell and its cell lines 10-150
   The sequencing units, a table of their own: the read names of the primary, non-duplicate reads in chr20:30-31 Mb (names and sequences only, seconds), counted by instrument, run, flowcell and lane, with each unit's longest read. Read once, so the samples measured before give theirs alone
2. **Family** - From the `norm.bcf`, each member's autosomal SNVs (het/hom, Ti/Tv, private SNVs, low-fraction hets against the share their depths alone would give) and indels by size and type, at GQ 20 and DP 10. `bcftools stats` gives indel sizes for the whole family only
3. **Cohort** - The tables in one, with each sample's `seq_class` (read length, with `_pcr` from `genomeqc_sample_info`), its platform (from the flowcell IDs, which name the model when the centre renamed its instruments) and its flags: `CELL_LINE`, `EBV_TRACE`, and outliers of the class (5 scaled MADs and 5% of the median, with 20 samples or more in it), so a 100 bp genome is compared with the other 100 bp genomes. Only shares and compositions are tested: variant counts and the het/hom ratio follow ancestry, and are reported only. The `denovo` step reads it: each child is held to its class, and a cell-line child is left out of the reference

The script ships with a self-contained test, which needs `python3` and `bcftools`:

```bash
modules/genomeqc/scripts/genomeqc_tables_test
```

**Outputs:** Per sample: the metrics table and samtools' stats. Per family: the variants table and the inputs snapshot. Per cohort: the samples and flags tables and the snapshot.

#### Mitochondrial DNA Workflow

gnomAD's recipe (Laricchia 2022), in `fcliquet/mito:1.0.0` (samtools, bcftools and htslib 1.24, bwa-mem2, GATK 4.6.2.0, HaploGrep 3, haplocheck):
1. **Sample** - The CRAM's reads on chrM and on two NUMTs that take back the reads fitting them better, realigned to chrM and to chrM shifted by 8 kb; Mutect2 in mitochondria mode, the control region from the shifted alignment, lifted back and filtered at 1%. Each allele gets a tier against the sample's NUMT floor, max(1%, 3 / (1 + mtCN)): `HOM`, `HET`, `LOW` (kept, unused until calibrated) or `below_floor`; each sample its haplogroup, its mtDNA mixture and a status (`OK`, `CONTAMINATED`, `CELL_LINE`, `LOW_DEPTH`, `LOW_MTCN`, `HIGH_MTCN`)
2. **Family** - The maternal lineage check (a child and its mother share their homoplasmies) and the transmission table: every allele any member carries, with each member's level, read from its allele counts when it has no call, and for a child the mother's level, the shift and a class (`inherited`, `de_novo`, `uncertain`, `lost`, `no_mother`)
3. **Cohort** - Every sample's metrics with its family and lineage checks, `HYPERMUTATED` samples, every allele's homoplasmic and heteroplasmic counts with their denominators, and the alleles the cohort shows to be artefacts (at a low level in many samples, `numt_like` when it follows 1 / (1 + mtCN))

The script ships with a self-contained test, which needs `python3`:

```bash
modules/mito/scripts/mito_tables_test
```

**Annotation bundle.** With `mito_annotation` set, the family's `transmission.tsv` and the cohort's `sites.tsv` get the bundle's columns after their own; a new bundle redoes those tables and calls no sample. `scripts/mito/build_annotation_bundle` builds a directory with every possible chrM SNV of the rCRS (49,704) and the indels a source knows, with each source's own evidence: the consequence (computed with the vertebrate mitochondrial code and checked against MitImpact), gnomAD v3.1 and HelixMTdb frequencies, MITOMAP and ClinVar status, APOGEE 2, MitoTIP, PON-mt-tRNA, MLC and a modified MLC, and the PhyloTree markers. No column is a verdict. Some sources are non-commercial or state no data licence (its `sources.tsv` says which), so the bundle is built in-house and not redistributed. Build your own with:

```bash
scripts/mito/build_annotation_bundle fetch --raw <dir>                  # curl, and tabix for ClinVar's chrM records
scripts/mito/build_annotation_bundle build --raw <dir> --ref <GRCh38.fasta> --out <bundle>
scripts/mito/build_annotation_bundle_test
```

**Outputs:** Per sample: the metrics, calls and allele counts tables and the VCF. Per family: the lineage and transmission tables and the inputs snapshot. Per cohort: the samples, sites and artefacts tables and the snapshot.

#### UPD Workflow

Uniparental disomy segments, per family and then per cohort. sampleqc's `UPD_CANDIDATE` and roh's `upd_candidate_chrom` say that a parent and child, or a chromosome, look uniparental; this step gives the segments, their type, parent of origin and score:
1. **Family** - The family's biallelic SNVs (autosomes, and chrX for members with two X) get their gnomAD frequency, the `upd_af_field` of `gnomad_file`, and stream into `upd_segments family`, which drops those outside the roh panel's covered segments (`ancestry_reference`'s roh/ tier: no centromeres, MHC or segmental duplications, where mismapped reads read as short UPDs). Each member is analysed in the best mode its family allows: a parent counts only when it is in the BCF, so a parent written `0`, a `DUMMY_` parent or one without a gVCF is missing
   - **Trio**: a hidden Markov model of the child's genotype given its parents', with normal inheritance, the isodisomy and heterodisomy of each parent, and three states of normal inheritance where the parents share a haplotype: autozygosity, and the child's haplotype from one parent being the other parent's untransmitted one. So neither a ROH nor a run of genotypes identical to a parent's is called a UPD unless the Mendelian errors say so. No allele frequency is needed
   - **Duo**: UPDhmm's five states, the missing parent transmitting the ALT at its gnomAD frequency. A UPD of the missing parent rests on opposite homozygotes with the present one; one of the present parent looks like autozygosity or a shared haplotype, so it is written only over a whole chromosome (`high`), a terminal 5 Mb (`medium`) or an interstitial 15 Mb (`low`), and when the rest of the genome is outbred
   - **Solo** (no parent in the BCF, founders included): runs of the `roh` step's segments, scored at the member's SNVs. A run at half the depth is a deletion and is set aside. The others, in a member whose rest of the genome is outbred, are graded by their extent: a whole chromosome (`high`), several long runs on one chromosome, a mixed UPD's pattern (`medium`), terminal from 5 Mb (`medium`), interstitial from 15 Mb (`low`; from 10 Mb and `medium` on a chromosome with an imprinted region, where a ROH may be the isodisomic part of a whole-chromosome heterodisomy, and the event carries the chromosome's imprinting). Lengths are of covered genome, a masked centromere not counting, and `medium` or `high` needs a support fraction of 0.9. Isodisomy only, of unknown origin. roh's `upd_candidate_chrom` is noted: one long interstitial ROH makes it

   Each segment, cut where its sites are more than 300 kb apart, gets a LOD against normal inheritance and its supporting, contradicting and strong sites (in a trio, the Mendelian errors it explains), a depth ratio (a deletion of one copy looks like an isodisomy of the other parent: it is set aside, the CNV callers' business), and a confidence, which in a trio needs a support fraction of 0.9. A child whose opposite homozygotes with a parent exceed 1% outside its segments is not that parent's child: the parent is dropped and the child redone. Segments of medium confidence or more, of one member, chromosome and parent of origin and at most 5 Mb of covered genome apart, make an event: whole or segmental, iso, het or mixed, with the imprinting disorder of each imprinted region it spans (6q24, 7p12/q21/q32, 11p15.5, 14q32, 15q11-q13, 20q13). An event two siblings share is an artefact and is held `low`, unless they are MZ twins

   On real data, the trio of a son with a known paternal isodisomy 15 gives that one event, whole-chromosome and `high` (about 31,000 Mendelian errors), and so do both of its duos and the son alone; a normal quad gives no `high` event, and in a 10-family cohort the one `high` event is the UPD sampleqc flags
2. **Cohort** - The family tables in one, an event overlapped by events of three other families marked `recurrent`, most likely an artefact region

**What reruns.** As for the sample QC: each family's tables are written beside `inputs.tsv`, a snapshot of its pedigree rows, which members are in the BCF and have a coverage JSON, which roh tables are read, the gnomAD file and field, and the mask. A family is redone when its snapshot differs, or when its BCF, its roh tables or a member's coverage JSON is made in the run.

The script ships with a self-contained test on simulated families, which needs only `python3`:

```bash
modules/upd/scripts/upd_segments_test
```

**Outputs:** Per family: the segments, events and members tables and the inputs snapshot. Per cohort: the same tables and the snapshot.

#### Cohort frequency Workflow

Allele counts with true denominators for every rare variant of the cohort (`workflows/freq.nf`; details in [documentation/params.md](documentation/params.md#cohort-frequencies), plan and measurements in [documentation/freq_step_plan.md](documentation/freq_step_plan.md)). No cohort-wide VCF is built, and a new family does not redo the cohort:
1. **Masks** - from each gVCF, the positions whose genotype is known with confidence (GQ ≥ 20, depth ≥ 10), as a BED
2. **Family shares** - from the rare split, the counted members' AC, heterozygotes, homozygotes and hemizygotes, all members and founders, and `an_fix`, where the family's genotypes and masks disagree. Cell lines, contaminated samples and the second of a duplicate or MZ pair are left out
3. **Accumulators** - a new version under `cohorts/<cohort>/freq/<label>/v<N>/`: the shares summed, a `uint16` AN array per base summed over the counted members' masks, `sites.parquet` (AC, AN, AF, carrier families, the ancestry group maximum) and `sites.bcf` for `bcftools annotate`. All members and founders, in total and per stratum: ancestry (EUR, AFR, AMR, MAGHREB, other) and platform (HiSeq X, NovaSeq 6000, NovaSeq X, other). The current version is updated by the shares and masks that came, left or changed; from scratch when there is none, under a new label or format, with `freq_rebuild`, or when something to subtract has changed. When the run ends, `current` names it, and versions older than the one before are deleted
4. **Cohort Wombat tables** - each cohort Wombat table, with the current version's frequencies added at the end of every row by pywombat (`wombat freq`, the same join as `wombat filter --freq`), under `cohorts/<cohort>/freq/<label>/wombat/`. A counted variant with no ALT in the cohort gets AC 0 and its AN; a variant the accumulators do not count (chrY, chrM, multi-allelic) gets nothing

#### De novo Workflow

Evidence on the de novo SNVs and indels of each family, per family and then per cohort. The candidates are those of the Wombat de novo table (`denovo_wombat_config`): pywombat stays the one definition of a candidate. Nothing is filtered: every candidate is kept with flags saying why it may be an artefact, so that a real de novo mutation set aside later can still be found and the reason read.
1. **Evidence** - each candidate gets one flag per mask of the bundle it overlaps (`denovo_masks`, built by `scripts/denovo/build_mask_bundle`), `CLUSTER` when another candidate of the child is within 20 bp, and the child's other calls within 20 bp. A `bcftools mpileup` of every member with a CRAM at the candidates, at mapping and base quality 20 and with every read, counts the parents' alternate reads (`PARENT_ALT_POSSIBLE` at one, `PARENT_ALT_LIKELY` at two or more: a parental mosaic), the siblings' (`SIB_SHARED`: a parental germline mosaic), and the child's: a VAF below 0.5 by a binomial test (`CHILD_MOSAIC_POSSIBLE`), strand bias, low-quality support. Indels are matched once both sides are left-aligned. Each child's callable genome is the bins where it has 15x and each parent 10x, less the masks
2. **Origin** - Unfazed's read-backed phasing of the candidates from the family's informative SNVs within 5 kb, paternal or maternal for about a quarter of them; a failure is recorded, never a failed task
3. **Family tables** - one row per child and candidate, `strict` when it has no flag but `SIB_SHARED`, and one QC row per child: strict SNVs and indels, transition fraction, the rate per callable unmasked Gb
4. **Cohort** - the family tables in one, a candidate other families also carry flagged `RECURRENT`, each child's rate against the cohort (median ± 4 MADs, or a fixed range on a small cohort), with the trio's sampleqc flags. A child from a cell line (`CELL_LINE`) or whose recorded father or mother is not its parent (sampleqc's `NOT_PARENT`) is flagged and left out of the cohort's reference

**What reruns.** As for UPD: each family's tables are written beside `inputs.tsv`, a snapshot of its pedigree rows, which members have a CRAM and a bedgraph, the Wombat table and the mask bundle. A family is redone when its snapshot differs, or when its BCF or Wombat table is made in the run or is newer than its tables.

The script ships with a self-contained test on a simulated quad, which needs `python3`, `samtools`, `bcftools`, `tabix` and `bgzip`:

```bash
modules/denovo/scripts/denovo_tables_test
```

**Outputs:** Per family: the dnm and qc tables and the inputs snapshot. Per cohort: the same tables and the snapshot.

### Parameters File (params.yml)

Every parameter the workflow reads is documented in
**[documentation/params.md](documentation/params.md)** — what each key does, its default,
which step reads it, and which keys found in older parameters files no longer do anything.

The smallest file that runs:

```yaml
steps: ["alignment"]

data: "/path/to/your/data/"
# The pedigree defaults to
# <data>/cohorts/my_cohort/my_cohort.pedigree.tsv
cohort_name: "my_cohort"

ref: "/path/to/reference/genome.fa"
ref_name: "GRCh38_GIABv3"

# One input source is required: fastq_pattern, old_cram_38 or old_cram_37
fastq_pattern: "*_R{1,2}.fastq.gz"
```

Realistic, complete files live in [`params_example/`](params_example/). Configure a run from
this file alone — parameters passed on the command line leave no trace in it, which is what
the cohort's state record is checksumming against. One thing that catches people out:

- Several keys are baked into output filenames (`ref_name`, `bin`, `vep_config_name`,
  `wisecondorx_binsize`, `ancestry_panel_name`, `cohort_name`). Changing one makes the
  pipeline recompute; changing a setting that is *not* in a filename leaves existing results
  in place and reuses them.

### Smart File Detection

The pipeline automatically detects existing files and skips unnecessary work. All sample and family paths are resolved using the two-level shard scheme (`{S1}/{S2}` computed from the entity ID — see [Sharding scheme](#sharding-scheme)).

- **CRAM files**: `${data}/samples/{S1}/{S2}/${barcode}/sequences/${barcode}.${ref_name}.cram` (and `.crai`)
- **Coverage bedgraph files**: `${data}/samples/{S1}/{S2}/${barcode}/sequences/${barcode}.by${bin}.bedgraph.gz` (and `.tbi`)
- **Individual gVCF files**: `${data}/samples/{S1}/{S2}/${barcode}/deepvariant/${barcode}.g.vcf.gz` (and `.tbi`)
- **VAF bedgraph files**: `${data}/samples/{S1}/{S2}/${barcode}/sequences/${barcode}.vaf.bedgraph.gz` (and `.tbi`)
- **Normalized family BCF files**: `${data}/families/{S1}/{S2}/${FID}/vcfs/${FID}.norm.bcf` (and `.csi`)
- **Family pedigree files**: `${data}/families/{S1}/{S2}/${FID}/${FID}.pedigree.tsv`, holding the family's rows in the cohort pedigree. One that holds other rows - the pedigree was edited since, or another cohort lists the family with other rows - is written again by the `deepvariant_family` step, and the run summary lists it with what changed
- **Rare variant VCF files**: `${data}/families/{S1}/{S2}/${FID}/vcfs/${FID}.rare.vcf.gz` (and `.tbi`)
- **Common variant BCF files**: `${data}/families/{S1}/{S2}/${FID}/vcfs/${FID}.common.bcf` and `${FID}.common_gt.bcf` (with `.csi`)
- **VEP annotated VCF files**: `${data}/families/{S1}/{S2}/${FID}/vcfs/${FID}.rare.${vep_config_name}.vcf.gz` (and `.tbi`)
- **Fully annotated BCF files**: `${data}/families/{S1}/{S2}/${FID}/vcfs/${FID}.rare.${vep_config_name}.annotated.bcf` (and `.csi`)
- **Wombat TSV files**: `${data}/families/{S1}/{S2}/${FID}/wombat/${FID}.rare.${vep_config_name}.annotated.${config_name}.tsv`, and `wombat/inputs/${FID}.rare.${vep_config_name}.annotated.${config_name}.inputs.tsv` identical to the snapshot the run builds from the pedigree (or, with no snapshot, a `${FID}.pedigree.tsv` holding the family's rows)
- **WisecondorX NPZ files**: `${data}/samples/{S1}/{S2}/${barcode}/svs/wisecondorx/${barcode}.${wisecondorx_binsize}.npz`
- **WisecondorX aberrations**: `${data}/samples/{S1}/{S2}/${barcode}/svs/wisecondorx/${barcode}_aberrations.chr.bed`
- **WisecondorX run record**: `${data}/samples/{S1}/{S2}/${barcode}/svs/wisecondorx/${barcode}.wisecondorx.json`
- **Cohort BCF files**: `${data}/cohorts/${cohort_name}/vcfs/${cohort_name}.common_gt.bcf` (and `.csi`)
- **Cohort Wombat tables**: `${data}/cohorts/${cohort_name}/wombat/${cohort_name}.rare.${vep_config_name}.annotated.${config_name}.results.{tsv,parquet}`
- **Cohort WisecondorX aberrations**: `${data}/cohorts/${cohort_name}/svs/wisecondorx/${cohort_name}_aberrations.{bed,parquet}`
- **Panel genotype files (sample)**: `${data}/samples/{S1}/{S2}/${barcode}/ancestry/${barcode}.panel_gt.${ancestry_panel_name}.bcf` (and `.csi`)
- **Panel genotype files (family)**: `${data}/families/{S1}/{S2}/${FID}/ancestry/${FID}.panel_gt.${ancestry_panel_name}.bcf` (and `.csi`)
- **Ancestry/PGS tables (family)**: `${data}/families/{S1}/{S2}/${FID}/ancestry/${FID}.${ancestry_panel_name}.{pcs,ancestry,Q,pgs_raw,pgs_adjusted,pgs_zscore}.tsv`
- **Ancestry/PGS tables (cohort)**: `${data}/cohorts/${cohort_name}/ancestry/${cohort_name}.${ancestry_panel_name}.{pcs,ancestry,Q,pgs_raw,pgs_adjusted,pgs_zscore}.tsv`
- **ROH tables (family)**: `${data}/families/{S1}/{S2}/${FID}/roh/${FID}.${ancestry_panel_name}.{froh,roh}.tsv`, plus `roh_genes.tsv` when `annotation_gencode` is set, and `inputs.tsv` identical to the snapshot the run builds, or with none, `froh.tsv` naming the pedigree's parents
- **ROH tables (cohort)**: `${data}/cohorts/${cohort_name}/roh/${cohort_name}.${ancestry_panel_name}.{froh,roh,roh_windows}.tsv` and `roh.parquet`, plus `roh_genes.tsv` and `roh_genes.parquet` when `annotation_gencode` is set
- **ExpansionHunter calls (sample)**: `${data}/samples/{S1}/{S2}/${barcode}/str/expansionhunter/${barcode}.${expansionhunter_catalog_name}.{vcf,json}` (both non-empty)
- **ExpansionHunter files (family)**: `${data}/families/{S1}/{S2}/${FID}/str/expansionhunter/${FID}.${expansionhunter_catalog_name}.{vcf.gz,vcf.gz.tbi,genotypes.tsv}`, and `inputs.tsv` identical to the snapshot the run builds
- **ExpansionHunter files (cohort)**: `${data}/cohorts/${cohort_name}/str/expansionhunter/${cohort_name}.${expansionhunter_catalog_name}.{vcf.gz,vcf.gz.tbi,genotypes.tsv,genotypes.parquet,loci.tsv,flags.tsv}`
- **MEI calls (sample)**: `${data}/samples/{S1}/{S2}/${barcode}/mei/megane/${barcode}.${mei_label}.{mei.vcf.gz,absent.vcf.gz,breakpoint_pairs_pooled_all.txt.gz,overhang_to_MEI_list.txt.gz,absent.txt.gz}` (all non-empty)
- **MEI files (family)**: `${data}/families/{S1}/{S2}/${FID}/mei/megane/${FID}.${mei_label}.{mei.vcf.gz,mei.vcf.gz.tbi,absent.vcf.gz,absent.vcf.gz.tbi,transmission.tsv}`, and `inputs.tsv` identical to the snapshot the run builds
- **MEI files (cohort)**: `${data}/cohorts/${cohort_name}/mei/megane/${cohort_name}.${mei_label}.{internal_af.bed,candidates.tsv.gz,samples.tsv}`
- **CNV coverage (sample)**: `${data}/samples/{S1}/{S2}/${barcode}/coverage/${barcode}.cov_b${cnv_cov_bin}q${cnv_cov_mapq}.{bw,json}` (both non-empty)
- **CNV coverage fit (cohort)**: `${data}/cohorts/${cohort_name}/coverage/${cohort_name}.cov_b${cnv_cov_bin}q${cnv_cov_mapq}.panel_v${version}.fit.tsv`, `version` from the `panel.json` of `cnv_panel_dir`, and its `fit.inputs.tsv` identical to the snapshot the run builds
- **CNV panel (cohort)**: every file of `${data}/cohorts/${cohort_name}/cnv_panel/v${cnv_panel_version}/` (six bigWigs, `panel.json`, `controls.tsv`)
- **Sample QC extract (sample)**: `${data}/samples/{S1}/{S2}/${barcode}/qc/somalier/${barcode}.${sampleqc_label}.somalier` (non-empty)
- **Sample QC tables (family)**: `${data}/families/{S1}/{S2}/${FID}/qc/${FID}.${sampleqc_label}.{samples,pairs,flags}.tsv`, and `${FID}.${sampleqc_label}.inputs.tsv` identical to the snapshot the run builds from the pedigree
- **Sample QC tables (cohort)**: `${data}/cohorts/${cohort_name}/qc/${cohort_name}.${sampleqc_label}.{samples.tsv,pairs.tsv,flags.tsv,html}`, and its `inputs.tsv` identical to the cohort's snapshot
- **Genome QC metrics (sample)**: `${data}/samples/{S1}/{S2}/${barcode}/qc/genomeqc/${barcode}.${genomeqc_label}.tsv` (non-empty)
- **Genome QC units (sample)**: `${data}/samples/{S1}/{S2}/${barcode}/qc/genomeqc/${barcode}.${genomeqc_label}.units.tsv` (non-empty), read apart from the metrics
- **Genome QC variants (family)**: `${data}/families/{S1}/{S2}/${FID}/qc/${FID}.${genomeqc_label}.variants.tsv`, its `inputs.tsv` identical to the run's snapshot, and the family's `norm.bcf` neither called in the run nor newer
- **Genome QC tables (cohort)**: `${data}/cohorts/${cohort_name}/qc/${cohort_name}.${genomeqc_label}.{samples,flags}.tsv`, and its `inputs.tsv` identical to the cohort's snapshot
- **Mito tables (sample)**: `${data}/samples/{S1}/{S2}/${barcode}/mito/${barcode}.${mito_label}.{tsv,calls.tsv,counts.tsv.gz}` (non-empty)
- **Mito tables (family)**: `${data}/families/{S1}/{S2}/${FID}/mito/${FID}.${mito_label}.{lineage,transmission}.tsv` (non-empty), its `inputs.tsv` identical to the run's snapshot, no member called in the run and no member's calls newer
- **Mito tables (cohort)**: `${data}/cohorts/${cohort_name}/mito/${cohort_name}.${mito_label}.{samples,sites,artefacts}.tsv`, and its `inputs.tsv` identical to the cohort's snapshot
- **UPD tables (family)**: `${data}/families/{S1}/{S2}/${FID}/upd/${FID}.${upd_label}.{segments,events,members,windows}.tsv` (non-empty), and `${FID}.${upd_label}.inputs.tsv` identical to the snapshot the run builds; and the family's BCF, roh tables and coverage JSONs not made in the run
- **UPD tables (cohort)**: `${data}/cohorts/${cohort_name}/upd/${cohort_name}.${upd_label}.{segments,events,members}.tsv`, and its `inputs.tsv` identical to the cohort's snapshot
- **De novo tables (family)**: `${data}/families/{S1}/{S2}/${FID}/denovo/${FID}.${denovo_label}.{dnm,qc}.tsv` (non-empty), and `${FID}.${denovo_label}.inputs.tsv` identical to the snapshot the run builds; and the family's BCF and Wombat table neither made in the run nor newer than them
- **De novo tables (cohort)**: `${data}/cohorts/${cohort_name}/denovo/${cohort_name}.${denovo_label}.{dnm,qc}.tsv`, and its `inputs.tsv` identical to the cohort's snapshot

If these files exist with their indices (where applicable), the corresponding steps are skipped.

Cohort-level files are the exception: each is merged again, from every family, whenever a family
that feeds it is built or rebuilt in the run - the common-variant BCF when a family is annotated,
the Wombat tables when a family's Wombat results are written, the WisecondorX, ancestry, ROH
and ExpansionHunter cohort files when their family files are, and the MEI cohort files and the
CNV coverage fit when a sample is called, and the sample QC cohort tables when a family's are. The
CNV panel is the one exception: a version is built once and never rebuilt. Adding a family to the pedigree is
enough to have it in every cohort file. A cohort merge skipped in that run - its step not
listed, or the run stopped first - is not caught up later unless the cohort file is deleted.

These exact paths, derived from the pedigree's IDs, are the only places looked at: the
`samples/` and `families/` trees are never globbed. A file at any other location - a
misplaced copy, a differently named pedigree, another cohort's samples sharing the data
directory - is invisible to the run, and never passed to a task.

## Input Data Structure

The pipeline expects the following directory structure:

### Sharding scheme

`samples/` and `families/` use a **two-level sharding** scheme to avoid large flat directories. Given an entity ID:

1. Strip all `-`, `.`, and `_` characters.
2. **Shard 1** = last character of the stripped ID (uppercased).
3. **Shard 2** = second-to-last character (uppercased).

Examples: `C000EZJ` → `samples/J/Z/C000EZJ/`; `C0733-011-068` → `families/8/6/C0733-011-068/`

Cohort directories are **not** sharded.

```
data/
├── fastq/                         # FASTQ files for alignment (optional)
│   ├── A001_DA_SAMPLE1_L001_1_001.HG7T2.dual.fastq.gz
│   ├── A001_DA_SAMPLE1_L001_2_001.HG7T2.dual.fastq.gz
│   └── ...
├── cram4realignment/              # Existing CRAM files for realignment (optional)
│   ├── SAMPLE1.cram
│   ├── SAMPLE1.cram.crai
│   └── ...
├── samples/                       # Sample-specific output directories (sharded)
│   └── {S1}/                      # Shard level 1 (single character)
│       └── {S2}/                  # Shard level 2 (single character)
│           └── BC001/             # Sample barcode directory
│               ├── sequences/     # CRAM and bedgraph files
│               │   ├── BC001.GRCh38_GIABv3.cram
│               │   ├── BC001.GRCh38_GIABv3.cram.crai
│               │   ├── BC001.by1000.bedgraph.gz        # Coverage bedgraph
│               │   ├── BC001.by1000.bedgraph.gz.tbi
│               │   ├── BC001.vaf.bedgraph.gz           # VAF bedgraph
│               │   └── BC001.vaf.bedgraph.gz.tbi
│               ├── deepvariant/   # DeepVariant outputs
│               │   ├── BC001.g.vcf.gz
│               │   ├── BC001.g.vcf.gz.tbi
│               │   ├── BC001.ploidy.json                       # How chrX and chrY were called
│               │   ├── BC001.vcf.gz
│               │   └── BC001.vcf.gz.tbi
│               ├── svs/           # SV calling outputs
│               │   └── wisecondorx/
│               │       ├── BC001.npz
│               │       ├── BC001_aberrations.bed
│               │       └── BC001_aberrations.chr.bed
│               ├── ancestry/      # Panel genotypes for ancestry/PGS
│               │   ├── BC001.panel_gt.apgs_b1.0.0_dp10gq20.bcf
│               │   ├── BC001.panel_gt.apgs_b1.0.0_dp10gq20.bcf.csi
│               │   └── BC001.panel_gt.apgs_b1.0.0_dp10gq20.stats.tsv   # Per-sample call rate
│               └── str/
│                   └── expansionhunter/
│                       ├── BC001.jmsa50.vcf                   # Repeat genotypes
│                       ├── BC001.jmsa50.json
│                       ├── BC001.jmsa50_realigned.bam         # Reads realigned to the loci (IGV)
│                       └── BC001.jmsa50_realigned.bam.bai
│               └── mei/
│                   └── megane/
│                       ├── BC001.megane111.mei.vcf.gz         # Insertions, MEGAnE's genotypes
│                       ├── BC001.megane111.mei.vcf.gz.tbi
│                       ├── BC001.megane111.absent.vcf.gz      # Reference elements the sample lacks
│                       ├── BC001.megane111.absent.vcf.gz.tbi
│                       ├── BC001.megane111.breakpoint_pairs_pooled_all.txt.gz  # Joint-calling inputs
│                       ├── BC001.megane111.overhang_to_MEI_list.txt.gz
│                       ├── BC001.megane111.absent.txt.gz
│                       └── BC001.megane111.sva_rescue.tsv     # The SVA rescue's decisions
│               └── coverage/
│                   ├── BC001.cov_b250q1.bw                    # Normalised coverage, every 250 bp bin
│                   └── BC001.cov_b250q1.json                  # Autosomal depth, chrX/chrY ratios
│               └── qc/
│                   └── somalier/
│                       └── BC001.somalier_hg38.somalier       # Allele counts at somalier's sites
│               └── mito/
│                   ├── BC001.mt_v1.tsv                        # mtCN, haplogroup, mixture, status
│                   ├── BC001.mt_v1.calls.tsv                  # Each allele: level, tier, flags
│                   ├── BC001.mt_v1.counts.tsv.gz              # Allele counts at every chrM position
│                   ├── BC001.mt_v1.vcf.gz                     # Mutect2's calls, one allele per row
│                   └── BC001.mt_v1.vcf.gz.tbi
├── families/                      # Family-specific output directories (sharded)
│   └── {S1}/                      # Shard level 1 (single character)
│       └── {S2}/                  # Shard level 2 (single character)
│           └── FID001/            # Family directory
│               ├── FID001.pedigree.tsv    # Family-specific pedigree
│               ├── qc/
│               │   ├── FID001.somalier_hg38.samples.tsv     # Sex, karyotype, depth, Mendelian errors, flags
│               │   ├── FID001.somalier_hg38.pairs.tsv       # IBS0, IBS2, kinship: expected vs observed
│               │   ├── FID001.somalier_hg38.flags.tsv       # One row per flag, with its evidence
│               │   └── FID001.somalier_hg38.inputs.tsv      # The pedigree snapshot they were built from
│               ├── upd/
│               │   ├── FID001.upd_v5.segments.tsv           # UPD segments: coordinates, state, origin, score
│               │   ├── FID001.upd_v5.events.tsv             # Segments per member, chromosome and origin
│               │   ├── FID001.upd_v5.members.tsv            # Each member's mode (trio, duo, solo) and status
│               │   └── FID001.upd_v5.inputs.tsv             # The snapshot they were built from
│               ├── mito/
│               │   ├── FID001.mt_v1.lineage.tsv             # Maternal lineage check per member
│               │   ├── FID001.mt_v1.transmission.tsv        # Each allele x member, mother to child
│               │   └── FID001.mt_v1.inputs.tsv              # The snapshot they were built from
│               ├── denovo/
│               │   ├── FID001.dnm_v2.dnm.tsv                # Each child's candidates: evidence, flags, origin
│               │   ├── FID001.dnm_v2.qc.tsv                 # One row per child: strict counts, callable genome
│               │   └── FID001.dnm_v2.inputs.tsv             # The snapshot they were built from
│               ├── vcfs/
│               │   ├── FID001.norm.bcf                                      # Normalized family BCF
│               │   ├── FID001.norm.bcf.csi
│               │   ├── FID001.norm.ploidy.tsv                               # Its members' haploid contigs
│               │   ├── FID001.rare.vcf.gz                                   # Rare variants (pre-VEP)
│               │   ├── FID001.rare.vcf.gz.tbi
│               │   ├── FID001.common.bcf                                    # Common variants
│               │   ├── FID001.common.bcf.csi
│               │   ├── FID001.common_gt.bcf                                 # Common variants (GT only)
│               │   ├── FID001.common_gt.bcf.csi
│               │   ├── FID001.rare.ensembl_vep_115.vcf.gz                   # VEP annotated
│               │   ├── FID001.rare.ensembl_vep_115.vcf.gz.tbi
│               │   ├── FID001.rare.ensembl_vep_115.annotated.bcf            # Fully annotated
│               │   └── FID001.rare.ensembl_vep_115.annotated.bcf.csi
│               ├── wombat/
│               │   ├── FID001.rare.ensembl_vep_115.annotated.tsv.gz                        # BCF to TSV
│               │   ├── FID001.rare.ensembl_vep_115.annotated.de_novo_mutations.tsv         # Wombat filtered
│               │   ├── FID001.rare.ensembl_vep_115.annotated.rare_variants_high_impact.tsv
│               │   └── inputs/
│               │       └── FID001.rare.ensembl_vep_115.annotated.de_novo_mutations.inputs.tsv  # The pedigree snapshot it was built from
│               ├── svs/
│               │   └── wisecondorx/
│               │       ├── FID001_aberrations.bed           # Family merged
│               │       └── FID001_aberrations.annotated.bed # Gene annotated
│               └── ancestry/
│                   ├── FID001.panel_gt.apgs_b1.0.0_dp10gq20.bcf        # Family panel genotypes
│                   ├── FID001.panel_gt.apgs_b1.0.0_dp10gq20.bcf.csi
│                   ├── FID001.apgs_b1.0.0_dp10gq20.pcs.tsv             # Projected components
│                   ├── FID001.apgs_b1.0.0_dp10gq20.ancestry.tsv        # Region/population label
│                   ├── FID001.apgs_b1.0.0_dp10gq20.Q.tsv               # Admixture proportions
│                   ├── FID001.apgs_b1.0.0_dp10gq20.pgs_raw.tsv         # Raw scores
│                   ├── FID001.apgs_b1.0.0_dp10gq20.pgs_adjusted.tsv    # Ancestry-adjusted
│                   ├── FID001.apgs_b1.0.0_dp10gq20.pgs_zscore.tsv      # Z-scored
│                   └── FID001.apgs_b1.0.0_dp10gq20.*.qc.json           # One QC report per command
│               └── roh/
│                   ├── FID001.apgs_b1.0.0_dp10gq20.froh.tsv            # Inbreeding per individual
│                   ├── FID001.apgs_b1.0.0_dp10gq20.roh.tsv             # ROH segments
│                   ├── FID001.apgs_b1.0.0_dp10gq20.roh_genes.tsv       # Genes in ROH >= 1 Mb
│                   ├── FID001.apgs_b1.0.0_dp10gq20.kinship.tsv         # Pairwise KING kinship
│                   ├── FID001.apgs_b1.0.0_dp10gq20.roh.qc.json
│                   └── FID001.apgs_b1.0.0_dp10gq20.inputs.tsv          # The parents they were built from
│               └── str/
│                   └── expansionhunter/
│                       ├── FID001.jmsa50.vcf.gz               # Members' repeat genotypes merged
│                       ├── FID001.jmsa50.vcf.gz.tbi
│                       └── FID001.jmsa50.genotypes.tsv        # Locus x member, alleles classed
│               └── mei/
│                   └── megane/
│                       ├── FID001.megane111.mei.vcf.gz        # Members' insertions, joint-called
│                       ├── FID001.megane111.mei.vcf.gz.tbi
│                       ├── FID001.megane111.absent.vcf.gz     # Members' absent MEs, joint-called
│                       ├── FID001.megane111.absent.vcf.gz.tbi
│                       ├── FID001.megane111.transmission.tsv  # Children's insertions vs parents
│                       └── FID001.megane111.inputs.tsv        # The parents it was built from
├── cohorts/                       # Cohort-specific directories (not sharded)
│   └── COHORT_NAME/
│       ├── COHORT_NAME.pedigree.tsv                 # Family structure (required)
│       ├── COHORT_NAME.params.yml                   # This cohort's parameters
│       ├── vcfs/
│       │   ├── COHORT_NAME.common_gt.bcf            # Cohort common variants
│       │   └── COHORT_NAME.common_gt.bcf.csi
│       ├── wombat/
│       │   ├── COHORT_NAME.rare.ensembl_vep_115.annotated.de_novo_mutations.results.{tsv,parquet}
│       │   └── COHORT_NAME.rare.ensembl_vep_115.annotated.rare_variants_high_impact.results.{tsv,parquet}
│       ├── svs/
│       │   └── wisecondorx/
│       │       └── COHORT_NAME_aberrations.{bed,parquet}  # Cohort merged aberrations
│       └── ancestry/
│           ├── apgs_b1.0.0_dp10gq20.sites.tsv.gz    # Union panel site list
│           ├── apgs_b1.0.0_dp10gq20.regions.tsv.gz  # bcftools targets file
│           ├── apgs_b1.0.0_dp10gq20.bundle.json     # Reference bundle check
│           └── COHORT_NAME.apgs_b1.0.0_dp10gq20.{pcs,ancestry,Q,pgs_raw,pgs_adjusted,pgs_zscore}.tsv
│       └── roh/
│           ├── COHORT_NAME.apgs_b1.0.0_dp10gq20.{froh,roh,roh_genes,kinship,roh_windows}.tsv
│           └── COHORT_NAME.apgs_b1.0.0_dp10gq20.{roh,roh_genes}.parquet
│       └── str/
│           └── expansionhunter/
│               ├── COHORT_NAME.jmsa50.vcf.gz                  # Every family merged
│               ├── COHORT_NAME.jmsa50.genotypes.tsv           # Family tables + cohort percentile
│               ├── COHORT_NAME.jmsa50.genotypes.parquet       # ... its Parquet copy
│               ├── COHORT_NAME.jmsa50.loci.tsv                # Per-locus distribution and counts
│               └── COHORT_NAME.jmsa50.flags.tsv               # Pathogenic, carrier, intermediate
│       └── mei/
│           └── megane/
│               ├── COHORT_NAME.megane111.internal_af.bed      # Insertion loci, carrier frequency
│               ├── COHORT_NAME.megane111.candidates.tsv.gz    # Every PASS insertion, ranked
│               └── COHORT_NAME.megane111.samples.tsv          # Private calls per sample, noisy flag
│       └── coverage/
│           ├── COHORT_NAME.cov_b250q1.panel_v1.fit.tsv        # Each sample's fit to a CNV panel
│           └── COHORT_NAME.cov_b250q1.panel_v1.fit.inputs.tsv # The families and sexes it was built from
│       └── qc/
│           ├── COHORT_NAME.somalier_hg38.{samples,pairs,flags}.tsv   # Families + cross-family pairs
│           ├── COHORT_NAME.somalier_hg38.html                 # somalier's interactive relatedness plot
│           └── COHORT_NAME.somalier_hg38.inputs.tsv
│       └── mito/
│           ├── COHORT_NAME.mt_v1.samples.tsv                  # Metrics, status, family, lineage checks
│           ├── COHORT_NAME.mt_v1.sites.tsv                    # Each allele: hom/het counts, founders
│           ├── COHORT_NAME.mt_v1.artefacts.tsv                # Recurrent low-level and NUMT-like alleles
│           └── COHORT_NAME.mt_v1.inputs.tsv
│       └── upd/
│           ├── COHORT_NAME.upd_v5.{segments,members}.tsv      # The family tables in one
│           ├── COHORT_NAME.upd_v5.events.tsv                  # ... with the events other families share
│           └── COHORT_NAME.upd_v5.inputs.tsv
│       └── denovo/
│           ├── COHORT_NAME.dnm_v2.dnm.tsv                     # The family tables in one, with recurrence
│           ├── COHORT_NAME.dnm_v2.dnm.parquet                 # ... its Parquet copy
│           ├── COHORT_NAME.dnm_v2.qc.tsv                      # ... with the cohort's QC range and sampleqc flags
│           └── COHORT_NAME.dnm_v2.inputs.tsv
│       └── cnv_panel/                                         # Controls cohort only
│           └── v1/
│               ├── panel.cov_b250q1.{autosomes,XX,XY}.{median,mad}.bw
│               ├── panel.json
│               └── controls.tsv                               # Each control, and why it was left out
└── extractor/                     # Extractor outputs (if TSV lists provided)
    └── VARIANT_LIST/
        ├── VARIANT_LIST.extracted.tsv               # Extracted variants
        ├── VARIANT_LIST.aggregated.tsv              # Fully aggregated
        └── families/
            ├── FID001.extracted.tsv
            └── ...
```

### FASTQ File Naming Convention

`fastq_pattern` is a glob under `<data>/fastq/`. Its matches are paired into R1/R2 by Nextflow's
`fromFilePairs`, so the pattern must contain the read marker as `{1,2}`. Each name is then
read by position (`barcodeFromFastqName` and `unitFromFastqName` in `main.nf`):

```
{RUN}_{X}_A{PROJECT}_DA_{BARCODE}_{LANE}[_...]_{FLOWCELL}.{DUAL}[.anything].fastq.gz
```

| Part | Read from | Used for |
|---|---|---|
| `{BARCODE}` | the 5th `_`-separated field | the sample; must match the pedigree |
| `{LANE}` | the 6th `_`-separated field | the unit name and read group |
| `A{PROJECT}` | the 3rd `_`-separated field, of which the last three characters are kept | the read group |
| `{FLOWCELL}` | the last `_`-separated field before the first `.` | the unit name and read group |
| `{DUAL}` | the text between the first and the second `.` | the read group |

The first, second and fourth fields are not read, but must be present. Each R1/R2 pair is one
**unit**, `{BARCODE}_{FLOWCELL}_{LANE}`, aligned on its own and then merged per sample.

Put the read marker after the first `.` (`fastq_pattern: "*.R{1,2}.fastq.gz"`), or as a field
between `{LANE}` and `{FLOWCELL}` (`"*_R{1,2}_*"`). It must not be the last field before the
first `.`: it would be read as the flowcell, so R1 and R2 would land in different units and be
ignored as unpaired.

Example: `220301_NV01_A001_DA_BC001_L001_HG7T2.dual.R1.fastq.gz` and its `.R2.` mate, with
`fastq_pattern: "*.R{1,2}.fastq.gz"`. That gives barcode `BC001`, project `001`, lane `L001`,
flowcell `HG7T2`, dual `dual` and unit `BC001_HG7T2_L001`.

## Output

The pipeline generates:

All sample and family output paths include two shard levels (`{S1}/{S2}`) computed from the entity ID. See [Sharding scheme](#sharding-scheme).

### Parquet copies of the large cohort tables

The largest cohort tables have a Parquet copy beside them, at the same path with `.parquet` in place of `.tsv` (or `.bed`). Readers that want a few columns, or a few families, read it instead: over SMB a 144 MB cohort Wombat table is a 14 MB Parquet file, and one family's rows are a few row groups of it. The TSV is unchanged, for other tools and people. Both are written in the same run, by `modules/parquet/scripts/tsv_parquet`: the Wombat and WisecondorX merges write the copy themselves; the ROH, ExpansionHunter and denovo merges run in their tools' images, which have no polars, so `COHORT_PARQUET` writes their copy right after, in the default image, from the table just made. The plan merges a cohort table again when its copy is missing, so a copy that failed is made on the next run.

| Step | Parquet copy | Sorted by |
|---|---|---|
| `wombat_cohort` | `cohorts/${cohort_name}/wombat/${cohort_name}.rare.${vep_config_name}.annotated.${config_name}.results.parquet` | `family_id`, `sample` |
| `denovo` | `cohorts/${cohort_name}/denovo/${cohort_name}.${denovo_label}.dnm.parquet` | `family_id`, `child` |
| `roh` | `cohorts/${cohort_name}/roh/${cohort_name}.${ancestry_panel_name}.roh.parquet`, and `.roh_genes.parquet` when `roh_genes.tsv` is written | `family_id`, `IID` |
| `expansionhunter` | `cohorts/${cohort_name}/str/expansionhunter/${cohort_name}.${expansionhunter_catalog_name}.genotypes.parquet` | `family_id`, `sample` |
| `wisecondorx` | `cohorts/${cohort_name}/svs/wisecondorx/${cohort_name}_aberrations.parquet` | `family_id`, `barcode` (when the family BEDs have it) |

Each copy:

- has the TSV's columns, in its order and under its names. The Wombat copy adds a `family_id` column first, the family whose table each row came from: the TSV has only `sample`;
- types each column from all its values: `Int64` when every value is an integer that reads back as written, else `Float64` when every value is a number, else `String`. The ID columns are always `String`, as some family and sample IDs look numeric: `family_id FID fid sample sample_id IID IID1 IID2 child father mother barcode #CHROM CHROM chrom chr`. An empty cell and `.` are null;
- is sorted by the columns above, stably (a sample's rows keep the TSV's order), in row groups of about 20,000 rows with statistics, zstd-compressed: a reader filtering on one family (`pl.scan_parquet(path).filter(pl.col("family_id") == fid)`) skips the row groups of the others;
- is readable by polars 1.17 or newer.

A cohort Wombat table where no family had anything to report is a blank line; its copy has no columns and no rows.

### Alignment Outputs

- **Final CRAM files**: `${data}/samples/{S1}/{S2}/${barcode}/sequences/${barcode}.${ref_name}.cram`
- **CRAM indices**: `${data}/samples/{S1}/{S2}/${barcode}/sequences/${barcode}.${ref_name}.cram.crai`
- **Bedgraph files**: `${data}/samples/{S1}/{S2}/${barcode}/sequences/${barcode}.by${bin}.bedgraph.gz`
- **Bedgraph indices**: `${data}/samples/{S1}/{S2}/${barcode}/sequences/${barcode}.by${bin}.bedgraph.gz.tbi`

### DeepVariant Sample Outputs

- **Individual VCF files**: `${data}/samples/{S1}/{S2}/${barcode}/deepvariant/${barcode}.vcf.gz`
- **Individual gVCF files**: `${data}/samples/{S1}/{S2}/${barcode}/deepvariant/${barcode}.g.vcf.gz`
- **After a chrX and chrY re-call**: `${barcode}.sexrecall.report.json` and `${barcode}.sexchr_before.vcf.gz` (and `.tbi`) beside them, the splice's report and the old variant records of the two contigs
- **After a refused chrX and chrY re-call**: `${barcode}.sexrecall.refused.json` alone, the reasons and the counts; the gVCF and VCF are the ones from before, and the sample is not called again while the file is there
- **Ploidy record**: `${barcode}.ploidy.json` beside them - `haploid_contigs` (the contigs of chrX and chrY called haploid, empty for a diploid call), `karyotype`, `chrX_ratio`, `chrY_ratio`, `pedigree_sex`, `qc_flags`, `evidence`, `reason` and `made_by`
- **VCF indices**: `*.vcf.gz.tbi` and `*.g.vcf.gz.tbi`
- **VAF bedgraph files**: `${data}/samples/{S1}/{S2}/${barcode}/sequences/${barcode}.vaf.bedgraph.gz`
- **VAF bedgraph indices**: `${data}/samples/{S1}/{S2}/${barcode}/sequences/${barcode}.vaf.bedgraph.gz.tbi`

### DeepVariant Family Outputs

- **Normalized BCF files**: `${data}/families/{S1}/{S2}/${FID}/vcfs/${FID}.norm.bcf`
- **Joint call ploidy**: `${FID}.norm.ploidy.tsv` beside them - `sample haploid_contigs`, each member's haploid contigs as the joint call saw them (`-` for none)
- **Normalized BCF indices**: `${data}/families/{S1}/{S2}/${FID}/vcfs/${FID}.norm.bcf.csi`
- **Family pedigree files**: `${data}/families/{S1}/{S2}/${FID}/${FID}.pedigree.tsv`

### Annotation Outputs

- **Rare variant VCF files** (pre-VEP): `${data}/families/{S1}/{S2}/${FID}/vcfs/${FID}.rare.vcf.gz`
- **Common variant BCF files**: `${data}/families/{S1}/{S2}/${FID}/vcfs/${FID}.common.bcf`
- **Common variant BCF (GT only)**: `${data}/families/{S1}/{S2}/${FID}/vcfs/${FID}.common_gt.bcf`
- **VEP annotated rare VCF files**: `${data}/families/{S1}/{S2}/${FID}/vcfs/${FID}.rare.${vep_config_name}.vcf.gz`
- **Fully annotated BCF files**: `${data}/families/{S1}/{S2}/${FID}/vcfs/${FID}.rare.${vep_config_name}.annotated.bcf`
- **All indices**: `*.tbi` for VCF.gz and `*.csi` for BCF files

### Wombat Outputs

- **BCF to TSV conversion**: `${data}/families/{S1}/{S2}/${FID}/wombat/${FID}.rare.${vep_config_name}.annotated.tsv.gz`
- **PyWombat filtered results**: `${data}/families/{S1}/{S2}/${FID}/wombat/${FID}.rare.${vep_config_name}.annotated.${config_name}.tsv`
  - One file per configuration in `wombat_config_list`
- **PyWombat inputs snapshots**: `${data}/families/{S1}/{S2}/${FID}/wombat/inputs/${FID}.rare.${vep_config_name}.annotated.${config_name}.inputs.tsv`, the pedigree rows each table was built from

### Wombat Cohort Outputs

- **Cohort Wombat results**: `${data}/cohorts/${cohort_name}/wombat/${cohort_name}.rare.${vep_config_name}.annotated.${config_name}.results.tsv`
  - One file per configuration in `wombat_config_list`
  - Its Parquet copy, `....results.parquet`: `family_id` (the family whose table the row came from), then the TSV's columns, sorted by `family_id` then `sample`. See [Parquet copies](#parquet-copies-of-the-large-cohort-tables)

### SNVs Cohort Outputs

- **Cohort common variants BCF**: `${data}/cohorts/${cohort_name}/vcfs/${cohort_name}.common_gt.bcf`

### WisecondorX Outputs

- **Individual NPZ files**: `${data}/samples/{S1}/{S2}/${barcode}/svs/wisecondorx/${barcode}.npz`
- **Individual aberrations**: `${data}/samples/{S1}/{S2}/${barcode}/svs/wisecondorx/${barcode}_aberrations.bed`
- **Individual aberrations (chr format)**: `${data}/samples/{S1}/{S2}/${barcode}/svs/wisecondorx/${barcode}_aberrations.chr.bed`
- **Family merged aberrations**: `${data}/families/{S1}/{S2}/${FID}/svs/wisecondorx/${FID}_aberrations.bed`
- **Family annotated aberrations**: `${data}/families/{S1}/{S2}/${FID}/svs/wisecondorx/${FID}_aberrations.annotated.bed`
- **Cohort merged aberrations**: `${data}/cohorts/${cohort_name}/svs/wisecondorx/${cohort_name}_aberrations.bed`, the family BEDs with a `family_id` column, sorted by chromosome and start; a family BED without a header line (WisecondorX writes one) is refused
  - Its Parquet copy, `${cohort_name}_aberrations.parquet`, sorted by `family_id` then `barcode` (when the family BEDs have it). See [Parquet copies](#parquet-copies-of-the-large-cohort-tables)

### Extractor Outputs

- **Extracted variants**: `${data}/extractor/${original_filename}/${original_filename}.extracted.tsv`
- **Aggregated per family**: `${data}/extractor/${original_filename}/families/${FID}.extracted.tsv`
- **Fully aggregated**: `${data}/extractor/${original_filename}.aggregated.tsv`

### Ancestry / PGS Outputs

Paths use `${P}` as shorthand for `${ancestry_panel_name}`.

- **Panel site list**: `${data}/cohorts/${cohort_name}/ancestry/${P}.sites.tsv.gz` (plus `${P}.regions.tsv.gz` and the `${P}.bundle.json` bundle check)
- **Per-sample panel genotypes**: `${data}/samples/{S1}/{S2}/${barcode}/ancestry/${barcode}.panel_gt.${P}.bcf` (and `.csi`)
- **Per-sample call-rate stats**: `${data}/samples/{S1}/{S2}/${barcode}/ancestry/${barcode}.panel_gt.${P}.stats.tsv`
- **Family panel genotypes**: `${data}/families/{S1}/{S2}/${FID}/ancestry/${FID}.panel_gt.${P}.bcf` (and `.csi`)
- **Family tables**: `${data}/families/{S1}/{S2}/${FID}/ancestry/${FID}.${P}.{pcs,ancestry,Q,pgs_raw,pgs_adjusted,pgs_zscore}.tsv`
- **Family QC reports**: `${data}/families/{S1}/{S2}/${FID}/ancestry/${FID}.${P}.{pcs,admixture,pgs-raw,pgs-adjusted,pgs-zscore}.qc.json`
- **Cohort tables**: `${data}/cohorts/${cohort_name}/ancestry/${cohort_name}.${P}.{pcs,ancestry,Q,pgs_raw,pgs_adjusted,pgs_zscore}.tsv`
  - Concatenations of the family tables with a `family_id` column appended

**Per-sample panel coverage lives in `Q.tsv`.** Its `snp_coverage` column is the exact
per-sample fraction of the LD-pruned panel that was called — the same array `admixture`
thresholds on — so the missing fraction is `1 - snp_coverage`. That stays true when the
gate is disabled with `ancestry_min_coverage: 0`, which is what makes forcing the step
safe to do: every row still says how much data stood behind it, and
`coverage_threshold` in the QC JSON records the gate that was applied. Filter or flag on
`snp_coverage` rather than treating all rows alike.

**What to check in the QC reports.** These are the fields that catch a quietly degraded
result:

- `site_coverage` — the fraction of panel sites present; should be at or near 1.0, since the extraction emits a record for every site
- `min_per_sample_coverage` — the worst per-sample call rate; must clear 0.90 or `admixture` refuses, unless `ancestry_min_coverage` lowers or removes that gate
- `coverage_threshold` — what the gate was actually set to for this run, so a forced run stays auditable
- `n_outliers` — samples lying outside the reference panel's coverage in component space, labelled `outlier` rather than assigned a population
- `median_knn_distance_to_reference` — how much reference data supports these z-scores
- `distinct_allele_ct` — **expect this to exceed 1, with its warning.** Per-sample missingness genuinely differs between samples, so the raw score sums are not directly comparable between individuals; the adjusted and z-scored tables are what you compare. This is a consequence of recording real coverage instead of assuming every uncalled site is homozygous reference.
- `n_traits_constant` — catalog columns carrying no non-zero weight at any scored site, emitted as `nan` rather than a number

### ROH / Inbreeding Outputs

Paths use `${P}` as shorthand for `${ancestry_panel_name}`.

- **Family tables**: `${data}/families/{S1}/{S2}/${FID}/roh/${FID}.${P}.{froh,roh,roh_genes,kinship}.tsv`
  - `froh` - one row per individual: F_ROH at 0.5/1.5/5/10 Mb, F by length class, reference percentiles, `homozygosity_pattern`, `froh_category`, `upd_candidate_chrom`, parents and their kinship
  - `roh` - one row per segment ≥ 0.5 Mb: coordinates, Mb, cM, class, fraction in reference hotspots
  - `roh_genes` - genes overlapping ROH ≥ `roh_min_gene_roh_mb`; written only when `annotation_gencode` is set
  - `kinship` - KING-robust kinship for every pair; absent for a singleton
- **Family QC report**: `${data}/families/{S1}/{S2}/${FID}/roh/${FID}.${P}.roh.qc.json`
- **Inputs snapshot**: `${FID}.${P}.inputs.tsv` beside them - `#` header lines, then `family_id sample father mother` per member
- **Cohort tables**: `${data}/cohorts/${cohort_name}/roh/${cohort_name}.${P}.{froh,roh,roh_genes,kinship}.tsv`, the family tables with a `family_id` column, and `${cohort_name}.${P}.roh_windows.tsv`, the number of founders in ROH per 100 kb window, pooled and per region
  - `roh.parquet` and `roh_genes.parquet` (when `roh_genes.tsv` is written): Parquet copies of the two large tables, sorted by `family_id` then `IID`. See [Parquet copies](#parquet-copies-of-the-large-cohort-tables)

**What to check in the QC report:**
- `site_coverage` - should be 1.0 on a panel from the ancestry step
- `homref_observed_over_expected` - per sample, 1.00–1.11 on gVCF-genotyped data. The command refuses below 0.75 and warns below 0.90; a trio's `common_gt.bcf`-style input sits near 0.6.
- the `warnings` list - samples with a call rate under 0.90 are flagged `qc_pass=false` in `froh.tsv`. They are still scored: a missing site thins the evidence but does not bias it.

### ExpansionHunter Outputs

Paths use `${L}` as shorthand for `${expansionhunter_catalog_name}`.

- **Sample calls**: `${data}/samples/{S1}/{S2}/${barcode}/str/expansionhunter/${barcode}.${L}.{vcf,json}`, with the sample named by its bare barcode
- **Realigned reads**: `${data}/samples/{S1}/{S2}/${barcode}/str/expansionhunter/${barcode}.${L}_realigned.bam` (and `.bai`), sorted
- **Family VCF**: `${data}/families/{S1}/{S2}/${FID}/str/expansionhunter/${FID}.${L}.vcf.gz` (and `.tbi`), one record per locus
- **Family genotype table**: `${data}/families/{S1}/{S2}/${FID}/str/expansionhunter/${FID}.${L}.genotypes.tsv`, and `${FID}.${L}.inputs.tsv`, the snapshot it was built from
- **Cohort VCF**: `${data}/cohorts/${cohort_name}/str/expansionhunter/${cohort_name}.${L}.vcf.gz` (and `.tbi`)
- **Cohort tables**: `${data}/cohorts/${cohort_name}/str/expansionhunter/${cohort_name}.${L}.{genotypes,loci,flags}.tsv`
  - `genotypes` - the family tables concatenated, plus `cohort_percentile`; with a Parquet copy, `genotypes.parquet`, sorted by `family_id` then `sample` (see [Parquet copies](#parquet-copies-of-the-large-cohort-tables))
  - `loci` - per locus: thresholds, the founders' median, 95th, 99th and 99.9th percentile and maximum, and the number of members per status, per severity, and not passing ExpansionHunter's filter
  - `flags` - the genotypes of severity high or medium, high first, with the founders' median, 99.9th percentile and maximum

### MEI Outputs

Paths use `${L}` as shorthand for `${mei_label}`.

- **Sample insertions**: `${data}/samples/{S1}/{S2}/${barcode}/mei/megane/${barcode}.${L}.mei.vcf.gz` (and `.tbi`), MEGAnE's VCF sorted, the sample named by its bare barcode. `ALT` is `<INS:ME>`; `INFO/SVTYPE` the class (`SINE/Alu`, `LINE/L1`, `Retroposon/SVA`, and Dfam's DNA and LTR classes); `MEI` the best-matching subfamily, with the length matched and the strands; `CN_conf` the confidence of the genotype (`H`, `L`); `RESCUE` the SVA rescue rule that added or changed the record (R1 to R5). FORMAT `CN` is the copy number: 1 heterozygous, 2 homozygous. FILTERs other than PASS are MEGAnE's (LC low confidence, and the rest in the header)
- **Sample absent MEs**: `${data}/samples/{S1}/{S2}/${barcode}/mei/megane/${barcode}.${L}.absent.vcf.gz` (and `.tbi`), the reference mobile elements the sample lacks, on one or both copies
- **Joint-calling inputs**: `${barcode}.${L}.{breakpoint_pairs_pooled_all,overhang_to_MEI_list,absent}.txt.gz` beside them, about 60 MB a sample, the evidence family joint calling genotypes every member from; and `${barcode}.${L}.sva_rescue.tsv`, every SVA candidate the rescue considered and its decision
- **Family VCFs**: `${data}/families/{S1}/{S2}/${FID}/mei/megane/${FID}.${L}.{mei,absent}.vcf.gz` (and `.tbi`), MEGAnE's joint calls: one record per site, every member genotyped (`GT` `0/0`, `0/1`, `1/1`, or partly missing), FILTER `M` added for sites with too many missing genotypes. Joint calling drops `RESCUE`, which the members' own VCFs keep
- **Family transmission table**: `${data}/families/{S1}/{S2}/${FID}/mei/megane/${FID}.${L}.transmission.tsv` - one row per PASS Alu, L1 or SVA insertion of each child with a genotyped parent, by child, chromosome and position: `family_id child father mother mei_class chrom pos subfamily child_filter child_cn child_cn_conf child_rescue child_joint_gt father_joint_gt mother_joint_gt`, then `{father,mother}_call_{class,filter,distance}` of each parent's nearest own call within 100 bp, of any class and FILTER (`.` when none, or the parent is not genotyped), then `masked` and `transmission`. A family with no parent-child pair has a header only
- **Cohort loci**: `${data}/cohorts/${cohort_name}/mei/megane/${cohort_name}.${L}.internal_af.bed` - `chrom start end mei_class internal_af n_carriers n_total`, per class, from PASS Alu, L1 and SVA sites only
- **Cohort candidates**: `${data}/cohorts/${cohort_name}/mei/megane/${cohort_name}.${L}.candidates.tsv.gz` - every PASS Alu, L1 and SVA insertion of every sample, highest score first: `sample chrom pos mei_class subfamily subfamily_age gene transcript consequence location splice_distance worst_consequence me_strand orientation element_span element_length full_length tsd_length polya impact gnomad_af longread_af internal_af filter cn_conf rescue gt transmission masked known_pathogenic sample_flag composite_score`. `subfamily_age` is `human_specific` (L1HS, AluYa5/Ya8/Yb8/Yb9, SVA_E/F/F1), `young` (other AluY, SVA_D) or `old` (AluS, AluJ, older L1, SVA_A–C: inactive, so a de novo call of one is suspect); `gene`, `transcript` and `consequence` follow each gene's MANE Select transcript when the insertion falls in it, else the gene's most severe transcript, and of the genes the most severe: `coding`, `splice_region` (intron, ≤ 50 bp from an exon), `utr5`, `utr3`, `noncoding_exon`, `intron`, `upstream` (≤ 1 kb), `intergenic`; `location` is the exon or intron number (`exon 3/12`); `splice_distance` the bases between an intronic insertion and the nearer exon; `worst_consequence` the most severe consequence over every transcript, MANE or not (an exon of a minor transcript in the MANE transcript's intron reads `intron` then `utr5` or `coding`); `me_strand` the element's strand on the reference (`+`: its poly-A tail on the right) and `orientation` whether it is `sense` or `antisense` to the transcript; `element_span` the element's consensus positions, 5' to 3', and `element_length` their difference, for a call with both junctions (a 5' end near 0 is full-length); `full_length` `yes` or `no` for an L1 whose 5' end can be read (both junctions, or a one-sided call), `.` otherwise; `tsd_length` the target-site duplication, MEGAnE's `HOMLEN`; `polya` `yes` when the insertion holds its poly-A tail (a one-sided call's poly-A junction, or a two-sided call's element 3' end reaching the consensus's A tail of `modules/mei/resources/megane_dfam32_polya_tails.tsv`), `no` when it stops short, `.` when nothing can be told; `transmission` the child's row of its family's transmission table (`.` for a sample that is no child with a genotyped parent); `masked` 1 in centromeres and acrocentric short arms; `known_pathogenic` the ClinVar IDs of the pathogenic or likely pathogenic insertions of the same class (or of no named class) within 50 bp (`modules/mei/resources/GRCh38.clinvar_pathogenic_mei.bed`), `.` for none; `gnomad_af` is gnomAD-SV's highest `GRPMAX_AF` (else `AF`) for the class within 50 bp; `longread_af` the highest frequency of the same class within 50 bp in the long-read MEI catalog (`modules/mei/resources/GRCh38.longread_mei.tsv`: HGSVC3's 65 assembled genomes and the 1000 Genomes ONT panel's 967 genomes), 0 when none; `gt` is the copy number as a genotype
- **Cohort samples**: `${data}/cohorts/${cohort_name}/mei/megane/${cohort_name}.${L}.samples.tsv` - `sample pass_calls private_calls private_excess`: each sample's PASS Alu, L1 and SVA insertions, those no other sample of the cohort has within 50 bp (same class), and 1 when that is above 10 times the cohort's median and above 200. A flagged sample's calls are mostly noise (a chimeric or contaminated library): its candidates rows carry `sample_flag` `private_excess`, and its rare and de novo insertions are not to be trusted

### CNV Coverage Outputs

Paths use `${T}` as shorthand for the tag `cov_b${cnv_cov_bin}q${cnv_cov_mapq}`.

- **Sample bigWig**: `${data}/samples/{S1}/{S2}/${barcode}/coverage/${barcode}.${T}.bw` - chr1-22, chrX and chrY, every bin of the grid as float32 `2 × depth / autosomal_median`, rounded to `cnv_cov_round`, zeros included
- **Sample JSON**: `${data}/samples/{S1}/{S2}/${barcode}/coverage/${barcode}.${T}.json` - `sample tag bin mapq round autosomal_median_depth mosdepth_version reference frac_autosomal_bins_zero chrX_ratio chrY_ratio par`, `reference` the FASTA's basename and `par` the GRCh38 PAR1/PAR2 of chrX and chrY, 1-based inclusive
- **Panel bigWigs**: `${data}/cohorts/${cohort_name}/cnv_panel/v${version}/panel.${T}.{autosomes,XX,XY}.{median,mad}.bw` - per bin, on the same grid, float32 and unrounded, 0 where there is no data; `autosomes` holds chr1-22, `XX` chrX, `XY` chrX and chrY
- **panel.json**: `panel_version tag bin mapq reference created source_cohort n_controls mad_scale max_fit_mad par expected_ploidy`, `n_controls` per group, `mad_scale` 1.0 (unscaled MAD), and the expected ploidy: autosomes 2; XX chrX 2; XY chrX 1 outside the PARs and 2 in them, chrY 1 outside the PARs
- **controls.tsv**: one row per pedigree sample of the controls cohort: `family_id sample pedigree_sex coverage_sex in_autosomes in_sex_panel autosomal_median_depth chrX_ratio chrY_ratio fit_mad exclusion_reason`, `family_id` comma-separated for a sample in two families
- **Cohort fit**: `${data}/cohorts/${cohort_name}/coverage/${cohort_name}.${T}.panel_v${version}.fit.tsv` - one row per `(family_id, sample)` with coverage: `family_id sample pedigree_sex coverage_sex fit_mad chrX_ratio chrY_ratio`

### SVengers Outputs

Paths use `${L}` as shorthand for `svengers_label`.

- **Every-MAPQ depth**: `${data}/samples/{S1}/{S2}/${barcode}/sequences/${barcode}.by1000.q0.bedgraph.gz` (+ `.tbi`) - `mosdepth -b 1000 -n -x -m -Q 0`, the 1 kb median depth of the reads of every MAPQ, beside the alignment's MAPQ 40 track
- **Evidence store**: `${data}/samples/{S1}/{S2}/${barcode}/svs/svengers/${barcode}.${L}.evidence.zarr/` - SVengers' zarr 3 store (schema 0.8): depth, BAF and junction evidence per contig, read by its later stages; root attribute `complete` true once the call finished
- **Raw calls**: `${data}/samples/{S1}/{S2}/${barcode}/svs/svengers/${barcode}.${L}.svengers.vcf.gz` (+ `.tbi`) - the raw calls of `svengers call`, before its `filter`
- **Call log**: `${data}/samples/{S1}/{S2}/${barcode}/svs/svengers/${barcode}.${L}.call.log`

### Sample QC Outputs

Paths use `${L}` as shorthand for `${sampleqc_label}`. Missing values are `.`.

- **Sample extract**: `${data}/samples/{S1}/{S2}/${barcode}/qc/somalier/${barcode}.${L}.somalier` - somalier's binary counts, for any later `somalier relate`
- **Family samples**: `${data}/families/{S1}/{S2}/${FID}/qc/${FID}.${L}.samples.tsv` - one row per member with an extract: `family_id sample father mother pedigree_sex inferred_sex karyotype sex_evidence x_copies y_copies somalier_x_copies somalier_y_copies x_het_rate x_sites depth_mean n_sites_called het_hom_alt_ratio contamination_charr charr_sites somalier_charr p_middling_ab trio_informative_sites trio_mendelian_error_rate flags`. `sex_evidence` is `coverage` (the cnv_coverage JSON) or `somalier`; `contamination_charr` is CHARR as Lu et al. define it, from the extract, at `charr_sites` sites, and `somalier_charr` somalier's own estimate; `flags` lists the flags naming the sample
- **Family pairs**: `${data}/families/{S1}/{S2}/${FID}/qc/${FID}.${L}.pairs.tsv` - one row per pair: `family_id_a sample_a family_id_b sample_b n_sites ibs0 ibs2 ibs0_ibs2_ratio king_kinship somalier_relatedness hom_concordance x_ibs0 x_ibs2 expected_kinship expected_relationship observed_relationship po_informative_sites po_opposite_hom_rate status`, `status` one of `ok`, `mismatch`, `low_confidence`
- **Family flags**: `${data}/families/{S1}/{S2}/${FID}/qc/${FID}.${L}.flags.tsv` - `level family_id sample_a sample_b flag severity evidence`, `severity` one of `high`, `medium`, `info`
- **Inputs snapshot**: `${FID}.${L}.inputs.tsv` beside them - `#` header lines, then `family_id sample father mother sex has_extract coverage_tag` per member
- **Cohort tables**: `${data}/cohorts/${cohort_name}/qc/${cohort_name}.${L}.{samples,pairs,flags}.tsv` - the family tables concatenated, the pairs of different families related at the third degree or closer added to `pairs.tsv` (but those of a sample with CHARR of 0.05 or more), and the flags at `level` `cohort` (`CRYPTIC_RELATED`, `DUPLICATE_OR_MZ`, `SAMPLE_SWAP_CANDIDATE`, `RELATEDNESS_UNRELIABLE`) added to `flags.tsv` and to each sample's `flags`
- **Cohort HTML**: `${data}/cohorts/${cohort_name}/qc/${cohort_name}.${L}.html` - somalier's interactive plot of every pair; past 200,000 pairs, the unrelated ones are subsampled

### Genome QC Outputs

Paths use `${G}` as shorthand for `${genomeqc_label}`. Missing values are `.`. Flags and thresholds are in [documentation/params.md](documentation/params.md#genome-qc).

- **Sample metrics**: `${data}/samples/{S1}/{S2}/${barcode}/qc/genomeqc/${barcode}.${G}.tsv` - one row: `sample read_length mean_read_length chr20_reads chr20_depth ebv_reads ebv_copies_per_cell chrm_reads mt_copies_per_cell duplicate_share mapq0_share properly_paired_share error_rate mean_base_quality insert_median insert_mad read_indels_per_kb`, and `${barcode}.${G}.stats.txt`, `samtools stats` of chr20; `${barcode}.${G}.units.tsv` - one row per sequencing unit in chr20:30-31 Mb: `sample name_format instrument run flowcell lane reads share read_length`; `${barcode}.${G}.unmapped.tsv` - one row from the CRAM index: `sample slices unplaced_slices bytes unplaced_bytes unplaced_byte_share`, the share of the CRAM's bytes in reads placed nowhere (both mates unmapped), which non-human DNA raises; `${barcode}.${G}.chimeric.tsv` - one row from the chr20 stats: `sample reads_mapped diff_chrom_reads diff_chrom_share supplementary supplementary_share`, which a chimeric library raises
- **Family variants**: `${data}/families/{S1}/{S2}/${FID}/qc/${FID}.${G}.variants.tsv` - one row per member in the BCF: `family_id sample n_snv n_snv_het n_snv_hom het_hom_ratio ti_tv private_snvs low_vaf_het_share low_vaf_het_expected low_vaf_het_excess het_low_gq_share n_indel ins_del_ratio indel_1bp_share ins_over_10bp_share indel_tr_share`, and `${FID}.${G}.inputs.tsv` beside it
- **Cohort tables**: `${data}/cohorts/${cohort_name}/qc/${cohort_name}.${G}.samples.tsv` - one row per sample: `sample family_id seq_class library dna_source platform platforms centre batch name_format n_runs n_flowcells instruments short_read_share`, the sample metrics, `unplaced_bytes unplaced_byte_share` (which `UNMAPPED_EXCESS` tests against the genomes of the same class and platform), `diff_chrom_share supplementary_share` (`CHIMERIC_EXCESS`, the same way), the member's variants, `read_indels_per_kb_adj` (the reads' indels at the class's median `n_indel`, which `READ_INDEL_EXCESS` tests), `het_low_gq_share_adj` and `het_low_gq_share_expected` (the low-GQ share at the class's median heterozygotes, depth and platform, which `LOW_GQ_HET_EXCESS` tests, and its fit), `cnv_segment_variance cnv_calls cnv_called_mb` (from the sample's WisecondorX statistics and calls, which `CNV_NOISY` and `CNV_FRAGMENTED` test) and `flags`; `${cohort_name}.${G}.flags.tsv` - `sample family_id seq_class flag severity evidence`

### Mitochondrial DNA Outputs

Paths use `${M}` as shorthand for `${mito_label}`. Positions are rCRS (chrM of GRCh38, 16,569 bp). Missing values are `.`. Levels are allele fractions (0-1). Tiers, statuses and thresholds are in [documentation/params.md](documentation/params.md#mitochondrial-dna).

- **Sample metrics**: `${data}/samples/{S1}/{S2}/${barcode}/mito/${barcode}.${M}.tsv` - one row: `sample chrm_mean_depth chrm_median_depth nuclear_mean_depth mtcn ebv_copies_per_cell numt_floor haplogroup haplogroup_quality haplocheck_status contamination_level n_hom n_het n_low n_below_floor n_gatk_filtered status status_flags`
- **Sample calls**: `${data}/samples/{S1}/{S2}/${barcode}/mito/${barcode}.${M}.calls.tsv` - one row per allele at 1% or more, by position: `pos ref alt variant_type region gene locus_class level alt_reads depth tier gatk_filter flags`. `variant_type` is `snv`, `mnv`, `ins` or `del`; `region` `control` (16024-576) or `coding`; `gene` the Ensembl gene (`MT-ND1`...) or `.`; `locus_class` `protein`, `rRNA`, `tRNA` (two, comma-separated, where genes overlap), `control` or `noncoding`; `tier` `HOM`, `HET`, `LOW` or `below_floor`; `gatk_filter` FilterMutectCalls' FILTER (`PASS`, `weak_evidence`, `strand_bias`...); `flags` any of `artefact_site`, `homopolymer`, `length_heteroplasmy`, `low_support` (under 10 alt reads, or a heteroplasmy at under 100 reads: tier `below_floor`)
- **Sample counts**: `${data}/samples/{S1}/{S2}/${barcode}/mito/${barcode}.${M}.counts.tsv.gz` - one row per chrM position: `pos ref depth A C G T del ins`, at MAPQ and base quality 20; `del` and `ins` count the deletions and insertions starting after the base
- **Sample VCF**: `${data}/samples/{S1}/{S2}/${barcode}/mito/${barcode}.${M}.vcf.gz` (and `.tbi`) - Mutect2's filtered calls on chrM, one allele per row, FORMAT `AF` the level
- **Family lineage**: `${data}/families/{S1}/{S2}/${FID}/mito/${FID}.${M}.lineage.tsv` - one row per member with tables: `family_id sample father mother status haplogroup haplogroup_quality mother_haplogroup maternal_check maternal_compared maternal_mismatches siblings_compared sibling_mismatch`; `maternal_check` `PASS`, `ONE_DIFFERENCE`, `MISMATCH`, `NO_MOTHER` or `NOT_TESTED`, `maternal_mismatches` the positions, `sibling_mismatch` the maternal siblings whose homoplasmies differ at two positions or more
- **Family transmission**: `${data}/families/{S1}/{S2}/${FID}/mito/${FID}.${M}.transmission.tsv` - one row per allele and member with tables, for every allele of tier `HOM`, `HET` or `LOW` in any member: `family_id pos ref alt variant_type region gene locus_class sample father mother sample_status numt_floor called tier level alt_reads depth gatk_filter flags mother_level mother_alt_reads mother_depth shift transmission father_level transmission_flags`. `called` is `no` when the level comes from the member's counts, with `tier` `not_called`, or `not_callable` under 20 reads; `shift` the child's level less the mother's; `transmission` `inherited`, `de_novo`, `uncertain`, `lost`, `no_mother`, or `.` (a member that does not carry it, a founder's row); `transmission_flags` any of `doubtful_call`, `sample_not_ok`, `mother_not_ok`, `mother_unreadable` (why an allele is `uncertain` rather than `de_novo` or `lost`: a filtered or flagged call, a child or mother not `OK`, a mother whose counts cannot give the allele's level) and `father_carrier` (a child-only heteroplasmy the father carries)
- **Inputs snapshot**: `${FID}.${M}.inputs.tsv` beside them - `#` header lines (label, family, members with tables, checksum of `mito_tables`), then `family_id sample father mother sex` per member
- **Cohort samples**: `${data}/cohorts/${cohort_name}/mito/${cohort_name}.${M}.samples.tsv` - the sample metrics, with `family_id` and `founder` after `sample`, and `maternal_check` and `sibling_mismatch` at the end; `status` may be `HYPERMUTATED`
- **Cohort sites**: `${data}/cohorts/${cohort_name}/mito/${cohort_name}.${M}.sites.tsv` - one row per allele: `pos ref alt variant_type region gene locus_class n_samples hom_ac hom_an het_ac low_ac het_an max_het_level founders_hom_ac founders_hom_an founders_het_ac founders_het_an flags`. `hom_an` counts every sample but the `CONTAMINATED` ones; `het_an` the `OK` and `HYPERMUTATED` ones; `flags` the calls' flags, plus `recurrent_low` or `numt_like`
- **Cohort artefacts**: `${data}/cohorts/${cohort_name}/mito/${cohort_name}.${M}.artefacts.tsv` - `pos ref alt low_carriers usable_samples share numt_rho reason`, `reason` `recurrent_low` or `numt_like`

### UPD Outputs

Paths use `${U}` as shorthand for `${upd_label}`. Missing values are `.`. Columns, modes and thresholds are in [documentation/params.md](documentation/params.md#upd).

- **Family segments**: `${data}/families/{S1}/{S2}/${FID}/upd/${FID}.${U}.segments.tsv` - one row per segment of an event: `family_id sample mode father mother chrom start end length_mb state origin source n_sites n_informative n_supporting n_contradicting n_strong support_fraction lod depth_ratio roh_fraction interpretation confidence event_id`. `father` and `mother` are the parents used; `state` is `iso` or `het`, `origin` `maternal`, `paternal` or `unknown` (solo), `source` `hmm` or `roh`, `interpretation` `isodisomy` or `heterodisomy`, `confidence` `high`, `medium` or `low`
- **Family events**: `${data}/families/{S1}/{S2}/${FID}/upd/${FID}.${U}.events.tsv` - one row per event: `family_id sample mode event_id chrom start end length_mb origin composition extent terminal n_segments n_supporting n_strong support_fraction lod depth_ratio interpretation imprinting confidence shared_with notes`, `composition` `iso`, `het` or `mixed`, `extent` `whole_chromosome` or `segmental`, `interpretation` `UPD`, `shared_with` the siblings with an overlapping event
- **Family members**: `${data}/families/{S1}/{S2}/${FID}/upd/${FID}.${U}.members.tsv` - one row per member in the BCF: `family_id sample father mother mode father_used mother_used chrx n_sites error_rate status n_events n_events_high`, `status` `analysed`, or why not (`parentage: ...`, `no_roh_tables`, `not_in_roh_tables`, `not_isolated: ...`, `not_in_bcf`)
- **Family windows**: `${data}/families/{S1}/{S2}/${FID}/upd/${FID}.${U}.windows.tsv` - the evidence behind the calls, for genetics-viz: one row per member in the BCF, chromosome and 500 kb window with a site (`start` 1, 500001, ...): `family_id sample mode chrom start end n_sites n_het n_hom_alt n_mat n_pat n_lacks_father n_lacks_mother depth_ratio`, counted over the sites of the member's model with the parents it used; a parent not used is `.` in its two columns. Not gathered for the cohort
- **Inputs snapshot**: `${FID}.${U}.inputs.tsv` beside them - `#` header lines, then `family_id sample father mother sex in_bcf coverage_tag` per member
- **Cohort tables**: `${data}/cohorts/${cohort_name}/upd/${cohort_name}.${U}.{segments,events,members}.tsv` - the family tables concatenated; `events.tsv` adds `recurrent_families recurrent`

### Cohort frequency Outputs

Paths use `${F}` as shorthand for `${freq_label}`. Details in [documentation/params.md](documentation/params.md#cohort-frequencies).

- **Callable masks**: `${data}/samples/{S1}/{S2}/${barcode}/deepvariant/${barcode}.callable_gq20dp10.bed.gz` (+ `.tbi`)
- **Family shares**: `${data}/families/{S1}/{S2}/${FID}/freq/${FID}.${F}.counts.<key>.parquet` - `chrom pos ref alt ac n_het n_hom n_hemi an_fix carrier` and `f_*` for founders; `${FID}.${F}.share.tsv` - the current counts file and the counted members (mask checksum, chrX ploidy outside and inside the PARs, founder); `${FID}.${F}.inputs.tsv` - the snapshot
- **Accumulators**: `${data}/cohorts/${cohort_name}/freq/${F}/v<N>/` - `sites.parquet` (`chrom pos ref alt ac an af n_het n_hom n_hemi n_families`, `f_*` for founders, `grpmax grpmax_af f_grpmax f_grpmax_af`, and per stratum `<s>_*` and `<s>_f_*`), `sites.bcf` (+ `.csi`), `counts.parquet`, `an/<chrom>.<set>.u16.zst` with `an/index.json`, `manifest.tsv`, `freq.json`; `${data}/cohorts/${cohort_name}/freq/${F}/current` names the current version
- **Cohort Wombat tables with the frequencies**: `${data}/cohorts/${cohort_name}/freq/${F}/wombat/${cohort_name}.rare.${vep_config_name}.annotated.<config>.results.${F}.tsv` - the cohort table and `freq_ac freq_an freq_af freq_n_families`, `freq_f_*`, `freq_grpmax freq_grpmax_af freq_f_grpmax freq_f_grpmax_af`; a `.json` beside it names the version

### De novo Outputs

Paths use `${D}` as shorthand for `${denovo_label}`. Missing values are `.`. Flags and thresholds are in [documentation/params.md](documentation/params.md#de-novo).

- **Family candidates**: `${data}/families/{S1}/{S2}/${FID}/denovo/${FID}.${D}.dnm.tsv` - one row per child and candidate: `family_id child father mother child_sex chrom pos ref alt var_type inheritance_model genes consequences wombat_child_gt wombat_child_dp wombat_child_gq wombat_child_vaf cluster_n nearby_calls child_ref child_alt child_alt_fwd child_alt_rev child_ref_fwd child_ref_rev child_alt_raw child_vaf child_binom_p strand_p father_ref father_alt father_alt_raw mother_ref mother_alt mother_alt_raw sibs_called sibs_with_alt origin origin_evidence origin_status flags strict`. Read counts are at mapping and base quality 20, `*_raw` of every read; `origin` is `paternal` or `maternal` when phased, `origin_status` `phased`, `unphased`, `not_run` or `error`
- **Family QC**: `${data}/families/{S1}/{S2}/${FID}/denovo/${FID}.${D}.qc.tsv` - one row per child whose two parents have a CRAM: `family_id child father mother child_sex n_candidates n_strict n_strict_snv n_strict_indel ti_fraction median_vaf_strict n_parent_alt n_child_mosaic n_sib_shared n_paternal n_maternal callable_bp callable_unmasked_bp rate_per_gb callable_status`, the strict counts on the autosomes
- **Inputs snapshot**: `${FID}.${D}.inputs.tsv` beside them - `#` header lines, then `family_id sample father mother sex cram bedgraph` per member
- **Cohort Parquet copy**: `${data}/cohorts/${cohort_name}/denovo/${cohort_name}.${D}.dnm.parquet` - `dnm.tsv`, typed, sorted by `family_id` then `child`. See [Parquet copies](#parquet-copies-of-the-large-cohort-tables)
- **Cohort tables**: `${data}/cohorts/${cohort_name}/denovo/${cohort_name}.${D}.{dnm,qc}.tsv` - the family tables concatenated; `dnm.tsv` adds `recurrence_families` (and the flag `RECURRENT`), `qc.tsv` recomputes the strict counts with it and adds `sampleqc_flags seq_class genomeqc_flags qc_reference qc_low qc_high qc n_phased_strict_snv paternal_share paternal_p snv_c_a snv_c_g snv_c_t snv_t_a snv_t_c snv_t_g spectrum_cosine n_indel_candidates indel_per_snv indel_1bp_share indel_ins_share indel_tr_share expected_germline_share qc_flags`: with the cohort's genome QC table, each child is held to the children of its `seq_class`, a cell-line child (`CELL_LINE`) and one with a wrong recorded parent (`NOT_PARENT`) left out

### Pipeline Reports

- **Execution timeline**: `reports/timeline.html`
- **Execution report**: `reports/report.html`
- **Process trace**: `reports/trace.txt`
- **Workflow diagram**: `reports/dag.svg`

## Advanced Usage

### Pipeline Analysis Summary

Before running any processes, the pipeline displays:

```
========================================================================================
                                ANALYSIS SUMMARY
========================================================================================
ALIGNMENT: 2 individuals done, 1 to align, 0 needing bedgraph only
== SNVs/INDELs Calling ==
DEEPVARIANT_SAMPLE: 1 individuals done and 2 to do
DEEPVARIANT_FAMILY: 0 families done and 2 to do
ANNOTATION: 0 families done and 2 to do
WOMBAT: 0 families done and 2 to do
WOMBAT_COHORT: cohort wombat merges due: 1
== Common Variants ==
SNVS_COHORT: common variants cohort bcf merge: Yes
== SVs Calling ==
WISECONDORX PREDICT: 0 individuals done and 3 to do
== Short Tandem Repeats ==
EXPANSIONHUNTER: 0 individuals done and 3 to do (0 with no CRAM), 2 families to merge, cohort merge: Yes
== Ancestry / PGS ==
ANCESTRY: Skipped (step not requested)
== Other ==
EXTRACTOR: Skipped (no TSV files provided)
========================================================================================
```

This helps you understand what work will be performed.

### Cohort Run State

After every run, the pipeline writes a hidden record of what it did into the cohort directory:

```
${data}/cohorts/<COHORT_NAME>/.ghfc-ngs.state.json
```

It holds the last run and the last successful run, each with a timestamp, a completion status,
SHA-256 checksums of the pedigree and parameters file that produced the outputs, the pipeline
version and commit, and per-step completion percentages - plus a short history of earlier runs.

Two further blocks describe the cohort's inputs rather than its outputs.
`samples_without_cram` lists every individual with no CRAM, with its family, whether it already
has a gVCF, and which input source - if any - could align it; its `blocked` count is the number
that can neither progress nor be fixed from what is on disk. `stale_family_clean` records what
a `--clean-stale-families` run removed, and which families it refused and why.

```bash
# Did the last run finish, and how complete is the cohort?
jq -r '.last_run.status' "$data/cohorts/EAGER/.ghfc-ngs.state.json"
jq -r '.last_run.completion' "$data/cohorts/EAGER/.ghfc-ngs.state.json"

# Which samples are stuck, and what would unstick them?
jq -r '.last_run.samples_without_cram.samples[] | select(.blocked)
       | "\(.barcode)\t\(.family_id)\t\(.input_source)"' \
   "$data/cohorts/EAGER/.ghfc-ngs.state.json" | column -t -s $'\t'
```

Stub and preview runs deliberately write nothing, and the file is skipped when `cohort_name` is
not set. See [COHORT_STATE.md](COHORT_STATE.md) for the schema, the status lifecycle and more
recipes.

### Error Checking

The pipeline validates dependencies and will stop with clear error messages:

```bash
ERROR: DeepVariant sample step is required for 3 individuals but not included in steps parameter

Please add the required steps to your parameters or ensure all required files exist.
Available steps: alignment, deepvariant_sample, deepvariant_family, annotation, wombat, wombat_cohort, snvs_cohort, wisecondorx, extractor, ancestry, roh, expansionhunter, mei, cnv_coverage, cnv_panel, sampleqc, genomeqc, upd, denovo
```

### Custom Configuration

You can override any configuration parameter:

```bash
nextflow run main.nf \
    -profile slurm,apptainer \
    --data /my/data \
    --scratch /my/scratch \
    --ref /my/reference.fa \
    --ref_name "MyRef" \
    --cohort_name "my_cohort" \
    --steps "alignment,deepvariant_sample,deepvariant_family,annotation"
```

### Resume Functionality

Nextflow's resume feature works seamlessly with the family-aware logic:

```bash
./run_pipeline.sh --profile slurm,apptainer --resume --params-file my_params.yml
```

Only processes that haven't completed successfully will be re-run.

## Container Configuration

### Default Containers

The pipeline uses the following containers by default:

- **Alignment**: `fcliquet/align:1.0.0` (samtools 1.25, bwa-mem2 2.3, minibwa 0.7, samblaster 0.1.26; see `containers/align/Dockerfile`)
- **DeepVariant**: `google/deepvariant:1.10.0-beta` for `MAKE_EXAMPLES`, `google/deepvariant:1.9.0` for `CALL_VARIANTS` and `POSTPROCESS_VARIANTS`. The mix gives the calls of 1.9.0 for the three stages; see [the DeepVariant versions](documentation/params.md#the-deepvariant-versions) before changing one
- **GLnexus**: `cgrlab/glnexus:v1.4.1`
- **VEP**: `fcliquet/ensembl-vep:release_115.0-samtools` (Ensembl's release 115 image plus samtools 1.24, which LOFTEE's `ANC_ALLELE` check needs; see `containers/vep/Dockerfile`)
- **MEI**: `fcliquet/megane:1.2.0` (the [MEGAnE fork](https://github.com/fcliquet/MEGAnE), with samtools, bcftools, bedtools and python 3.7; its Dockerfile is in the fork)
- **Sample QC**: `fcliquet/sampleqc:1.0.0` (somalier 0.3.5, bcftools 1.24, python3; see `containers/sampleqc/Dockerfile`)
- **Genome QC**: `fcliquet/genomeqc:1.0.0` (samtools, bcftools and htslib 1.24, python3; see `containers/genomeqc/Dockerfile`)
- **UPD**: `fcliquet/sampleqc:1.0.0`, for its bcftools 1.24 and python3
- **Cohort frequencies**: the default swissknife image, for numpy, polars, pyarrow, zstandard, bcftools and pywombat (>= 1.8.0, `wombat freq`)
- **Parquet copies of the cohort tables** (`MERGE_WOMBAT`, `MERGE_COHORT_ABERRATIONS`, `COHORT_PARQUET`): the default swissknife image, for python3 and polars. The other images have no polars: a `container` set for one of these in a `withName` block breaks the copy

### Container Profiles

- **`apptainer`**: Use Apptainer containers
- **`singularity`**: Use Singularity containers (deprecated, use apptainer)
- **Native execution**: Use local tools (not recommended)

## Resource Configuration

### Default Resource Allocations

- **ALIGN_UNIT**: 32 CPUs, 48GB RAM (+16GB per retry), 240h
- **REALIGN_CRAM**: 32 CPUs, 128GB RAM (+24GB per retry), 240h
- **DV_MAKE_EXAMPLES**: 95 CPUs, 460GB RAM, 240h
- **DV_CALL_VARIANTS**: 95 CPUs, 460GB RAM, 240h
- **DV_POSTPROCESS_VARIANTS**: 95 CPUs, 460GB RAM, 240h
- **GLNEXUS_FAMILY**: 4 CPUs, 50GB RAM, 240h
- **MERGE_UNITS**: 16 CPUs, 64GB RAM (+32GB per retry), 240h

### Resource Tuning

Tune a cohort in its own parameters file rather than in `nextflow.config`: a `resources:`
block overrides the cpus, memory and time of any process, and within a process those of one
family or sample, or of every barcode matching a glob:

```yaml
resources:
  PYWOMBAT:
    memory: 4.GB
    families:
      FAM042: { memory: 200.GB }
  MAKE_EXAMPLES:
    samples:
      'IP*': { memory: 460.GB }
```

The block is checked when the run starts, and can be changed between `-resume`s without
re-running anything. `scripts/resources_report runs/<COHORT> --suggest` compares what a
cohort's past runs asked for with what they used, and proposes a block. See
[`resources` in documentation/params.md](documentation/params.md#resources-per-cohort-cpus-memory-and-time).

## SLURM Configuration

### Account and Partition Settings

SLURM account and partition are set in `nextflow.config`, not in the parameters file:

```groovy
process {
    clusterOptions = '-p ghfc --qos=ghfc --account=your_account'
}
```

> `slurm_account` and `slurm_partition` may still be in cohort parameters files copied from older
> templates, but are **not read by anything** — the `clusterOptions` strings above are the only
> place these are configured.
> See [documentation/params.md](documentation/params.md#keys-that-look-live-but-are-inert).

### Excluding nodes

Which nodes a run's tasks must avoid is chosen per run, with `--exclude-nodes` (comma-separated,
no spaces); none are excluded by default:

```bash
ghfc-ngs CANDY_mpx --submit --exclude-nodes maestro-1096,maestro-1082
```

Every task then gets `--exclude=maestro-1096,maestro-1082`, and so does the `--submit` head job.
Without the option no `--exclude` is passed at all. **This changed:** `nextflow.config` used to
exclude `maestro-1096,maestro-1082,maestro-1098,maestro-1090` from every run; give them explicitly
if they are still bad. Calling `nextflow run` directly, the parameter is `--exclude_nodes`. The
nodes a run excluded are recorded as `exclude_nodes` in its record of `.ghfc-ngs.state.json`. See
[`exclude_nodes` in documentation/params.md](documentation/params.md#exclude_nodes-keeping-a-run-off-bad-nodes).

### Queue Management

```groovy
executor {
    queueSize = 50          // Maximum jobs in queue
    submitRateLimit = '10 sec' // Job submission rate
}
```

## GLnexus Configuration

### Configuration Presets

GLnexus supports different configuration presets:

```yaml
glnexus_config: "DeepVariant_unfiltered"  # Default
# glnexus_config: "DeepVariant"            # With quality filters
# glnexus_config: "gatk"                   # For GATK gVCFs
```

### Family Size Considerations

- **Small families (2-4 individuals)**: Default resources usually sufficient
- **Large families (>10 individuals)**: May need increased memory and time
- **Very large families (>50 individuals)**: Consider splitting or specialized configuration

## Testing and CI

Every pull request to `main` runs the checks in [`.github/workflows/ci.yml`](.github/workflows/ci.yml),
and `main` only accepts a pull request once its `ci-ok` check is green. The same checks run
locally with:

```bash
tests/ci_local.sh
```

| Check | What it guards | Run alone |
|---|---|---|
| Lint | shellcheck and ruff on every script, found by its shebang; actionlint; hadolint | `tests/lint.sh` |
| Parameters doc | every key the code reads is in the A-Z table of [documentation/params.md](documentation/params.md), every key marked live there is read, and its counts are right | `tests/checks/params_doc.py` |
| Config references | no new unpinned container image, no `withName` that matches no process, the step lists of `main.nf` agree | `tests/checks/config_refs.py` |
| Repository hygiene | scripts keep their exec bit, no large files or run artefacts | `tests/checks/repo_hygiene.sh` |
| Script tests | every `*_test` next to a script; those under `scripts/` also on Python 3.6, the cluster's | `tests/run_script_tests.sh` |
| `lib/` tests | unit tests of `lib/*.groovy`, on Nextflow 24.10.5 and 25.10.4 | `tests/lib/run.sh` |
| Stub runs | on a fake cohort, on Nextflow 24.10.5 and 25.10.4: bad parameters are refused, all 18 steps run with `-stub-run`, a second run schedules nothing but the extractor, an added family redoes every cohort file, and an edited pedigree redoes that family's tables in the steps that read it (sample QC, UPD, Wombat, ROH, and the ExpansionHunter and MEI family tables) | `tests/stub/run.sh` |
| Docker build | each `containers/*/Dockerfile` still builds, when one changes; nothing is pushed | |

The stub runs compare the tasks they ran with
[`tests/stub/expected/`](tests/stub/expected). A change that means to alter which tasks run - a
new step or process, a new planner rule - regenerates those lists, and the diff is part of the
review:

```bash
tests/stub/run.sh --update
```

A new process therefore needs a `stub:` block that creates every declared output. A separate,
advisory workflow lints the pipeline with the newest Nextflow and its strict parser, to show how
far it is from the next upgrade; it never blocks a merge.

## Troubleshooting

### Common Issues

1. **Missing pedigree file**: Ensure pedigree.tsv exists and is properly formatted
2. **Step dependency errors**: Add required steps to the `steps` parameter using correct step names (`deepvariant_sample`, `deepvariant_family`, `annotation`, etc.)
3. **File not found errors**: Check file paths and ensure barcode names match between pedigree and data files
4. **Out of memory errors**: Increase memory allocation for memory-intensive processes (especially GLnexus, PyWombat, WisecondorX)
5. **GLnexus failures**: Often memory-related, try increasing memory allocation
6. **Wombat config not found**: Ensure `wombat_config_path` points to directory containing YAML files and filenames in `wombat_config_list` are correct
7. **WisecondorX reference missing**: Ensure `wisecondorx_reference` points to valid NPZ reference file
8. **gnomAD annotation failures**: Verify `gnomad_file` path exists and is properly indexed (.csi file)
9. **VEP failures**: Check `vep_config` INI file exists and VEP cache is properly configured
10. **Cohort merge failures**: Ensure `cohort_name` is set when running `snvs_cohort`, `wombat_cohort` or `wisecondorx` workflows

### Debug Information

```bash
# Run with detailed logging
nextflow run main.nf -profile slurm,apptainer --params-file params.yml -with-trace -with-timeline -with-dag dag.png
```

### Log Files

- `.nextflow.log`: Main Nextflow execution log
- `work/`: Individual task logs and intermediate files
- `reports/`: Execution reports and timeline

### File Naming Issues

Ensure that:

- Barcode names in pedigree file match those in FASTQ filenames
- Reference name (`ref_name`) is consistent across runs
- File patterns in parameters match your actual file structure

## Migration from Previous Versions

### From Individual-based Pipeline

The new family-based pipeline:

- **Requires a pedigree file** (wasn't needed before)
- **Processes families together** (not individual samples)
- **Automatically manages dependencies** (no manual step skipping)
- **Produces family VCF files** (new output type)

### Key Changes

1. **Add pedigree file**: Create TSV file with family structure
2. **Update step names**: Use new step names (`deepvariant_sample`, `deepvariant_family`, `annotation` instead of `deepvariant`, `family_calling`, `vep_annotation`)
3. **Update parameters**: Remove `skip_*` options, add all required steps to `steps` list. Add new required parameters like `cohort_name`, `gnomad_file`, `vep_config_name`, etc.
4. **Update paths**: Family VCFs now use BCF format in many cases, check output structure
5. **Review naming**: CRAM files now include `ref_name` in filename
6. **File format changes**: Many intermediate files now use BCF format instead of VCF.gz

## Performance Optimization

### For Large Cohorts

1. **Increase queue size**: Allow more parallel jobs
2. **Optimize GLnexus memory**: Scale based on largest family size
3. **Use fast storage**: Place scratch directory on fast filesystem
4. **Monitor resource usage**: Use execution reports to optimize allocations

### For Small Cohorts

1. **Reduce default resources**: Lower CPU/memory allocations
2. **Use test profile**: For development and small datasets
3. **Enable stub runs**: For rapid pipeline testing

## Support

For issues and questions:

1. Check the troubleshooting section above
2. Review execution reports in `reports/` directory
3. Check individual task logs in `work/` directory
4. Verify pedigree file format and content
5. Ensure all required steps are listed in parameters
6. Review Nextflow documentation: <https://www.nextflow.io/docs/latest/>

## Notes and Limitations

### De Novo Mutation Analysis

De novo mutations are now handled through the Wombat workflow using YAML configuration files (e.g., `de_novo_mutations.yml`). The legacy `dnm_report` script and `DNM_EXTRACTION` process have been removed in favour of this configuration-based approach, which allows custom filtering criteria.

### File Format Considerations

The pipeline uses BCF format for many intermediate and final files to improve performance and reduce disk space usage. BCF files can be converted to VCF with `bcftools view`:

```bash
bcftools view -O z -o output.vcf.gz input.bcf
```

### Cohort Name Requirement

When running `snvs_cohort`, `wombat_cohort` or generating cohort-level outputs, the `cohort_name` parameter is required to name the output directory and files.

## Citation

If you use this pipeline in your research, please cite:

- **Nextflow**: Di Tommaso, P., et al. (2017). Nextflow enables reproducible computational workflows. Nature Biotechnology, 35(4), 316-319.
- **BWA-MEM2**: Vasimuddin, M., et al. (2019). Efficient Architecture-Aware Acceleration of BWA-MEM for Multicore Systems. IEEE IPDPS.
- **DeepVariant**: Poplin, R., et al. (2018). A universal SNP and small-indel variant caller using deep neural networks. Nature Biotechnology, 36(10), 983-987.
- **GLnexus**: Yun, T., et al. (2021). Accurate, scalable cohort variant calls using DeepVariant and GLnexus. Bioinformatics, 37(5), 682-685.
- **VEP**: McLaren, W., et al. (2016). The Ensembl Variant Effect Predictor. Genome Biology, 17(1), 122.
- **WisecondorX**: Raman, L., et al. (2019). WisecondorX: improved copy number detection for routine shallow whole-genome sequencing. Nucleic Acids Research, 47(4), 1605-1614.
- **ExpansionHunter**: Dolzhenko, E., et al. (2019). ExpansionHunter: a sequence-graph-based tool to analyze variation in short tandem repeat regions. Bioinformatics, 35(22), 4754-4756.
- **STRipy** (repeat thresholds): Halman, A., Dolzhenko, E., Oshlack, A. (2022). STRipy: a graphical application for enhanced genotyping of pathogenic short tandem repeats in sequencing data. Human Mutation, 43(7), 859-868.
- **gnomAD**: Chen, S., et al. (2024). A genomic mutational constraint map using variation in 76,156 human genomes. Nature, 625, 92-100.
