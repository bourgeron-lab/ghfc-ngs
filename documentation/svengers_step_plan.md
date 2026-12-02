# Plan: a `svengers` step in ghfc-ngs

Status: **plan agreed; increment 1 implemented on branch `svengers-step`**, not yet run on
real data (the SVengers image tag does not exist yet). The five open questions were decided by
the user on 2026-12-02 (section 9). Written 2026-12-02 against ghfc-ngs `main`
(`9ee1afa`) and SVengers `dev/3.0` (`25811d0`, store schema 0.8, PoN schema 0.3, Cython
scan merged). Modelled on the `wisecondorx` step, with the newer conventions of `melt`,
`cnv_coverage` and `upd` (a label in every file name, required-parameter checks, a
`no_cram` bucket).

## Summary

- **A per-sample step, `svengers`**, that runs SVengers' *fast path*: the CRAM is scanned
  for junction evidence only, depth comes from 1 kb mosdepth bedgraphs, B-allele fraction
  from the VAF bedgraph that `deepvariant_sample` derives from the DeepVariant VCF with
  vcf2bedgraph. It writes the evidence store (`.evidence.zarr`) and the
  raw call VCF of each sample.
- **Two depth tracks, one mosdepth process.** The MAPQ 40 track SVengers needs is the one
  the alignment step already makes (`sequences/<ID>.by1000.bedgraph.gz`, same command as
  SVengers' README). The new all-MAPQ track (`<ID>.by1000.q0.bedgraph.gz`) is made inside
  the `svengers` step by the same `MOSDEPTH` process, made to take a MAPQ threshold. The
  step makes whichever of the two is missing, so `--steps svengers` alone backfills a
  cohort.
- **First increment: depth track + `svengers call`.** Per-sample filtering, mosaic scan,
  re-calls from the store, and the family/cohort stages (merge, genotype, cohort-filter,
  ped-annotate, bnd, report, export) come later, once SVengers 3.0 has settled them.
- **Container:** the SVengers image, pinned by an explicit version tag (never `latest`).
  For the pilot, a SVengers pre-release tag of a `dev/3.0` commit; the image needs two small
  fixes first (`PATH`, `procps`).
- **Resources:** 8 CPUs, 12 GB plus 24 GB per retry (12 → 36 → 60 GB), 4 h. Retry only on
  resource kills; any other error is ignored and listed, and the next run schedules the
  sample again.

## 1. What SVengers needs, and what ghfc-ngs already has

`svengers call` on the fast path (README "Fast path", `svengers call --help` on `dev/3.0`):

| Input | Flag | ghfc-ngs today |
|---|---|---|
| CRAM + `.crai` | `--cram` | `sequences/<ID>.<ref_name>.cram` (alignment) |
| Reference FASTA | `--fasta` / config `[reference] fasta` | `params.ref`. On maestro `GRCh38.fasta` is a symlink to the GIAB v3 FASTA that `configs/ghfc.toml` names, so they are the same file (checked 2026-12-02) |
| 1 kb depth, MAPQ ≥ 40, median | `--depth-bedgraph` | **already made**: alignment `MOSDEPTH`, `mosdepth -b 1000 -n -x -Q 40 -m` → `sequences/<ID>.by1000.bedgraph.gz` + `.tbi`. This is exactly the command in SVengers' README |
| 1 kb depth, every MAPQ, median (store 0.8 `depth_allmq`) | `--depth-allmq-bedgraph` | **missing**. Without it SVengers falls back to counting read starts during its scan (`depth_allmq_source = scan-fallback`): read starts, not median coverage like the main track |
| Per-site VAF | `--vaf-bedgraph` (or `--snv-vcf`) | **already made**, from the DeepVariant VCF: `deepvariant_sample` `VCF2BEDGRAPH_VAF` runs [vcf2bedgraph](https://github.com/fcliquet/vcf2bedgraph) 0.1.5 with its defaults on `deepvariant/<ID>.vcf.gz` → `sequences/<ID>.vaf.bedgraph.gz` + `.tbi`. See the note below the table for what it keeps |
| Panel of normals | `--pon` | not in ghfc-ngs |
| Site config (reference tracks, `[segment] pon_mode = "variance"`) | `--config` | not in ghfc-ngs |
| GC / N-fraction cache | `--resources` | not in ghfc-ngs |

**What the VAF bedgraph holds.** It is not a separate measurement: vcf2bedgraph streams
the DeepVariant VCF and writes one line per kept record, `chrom  POS-1  POS  VAF`. ghfc-ngs
calls it with its defaults (`vcf2bedgraph <vcf> --output <ID>.vaf.bedgraph`; checked in
the v0.1.5 source, `src/vcf2bedgraph/cli.py`). A record is kept when:

- FILTER is PASS or empty, so DeepVariant's `RefCall` records are dropped;
- QUAL ≥ 30 (`--filter-qual 30`);
- FORMAT/GQ ≥ 0 (`--filter-gq 0`: no GQ filter in practice, but a record without GQ is
  dropped);
- FORMAT/DP ≥ 10 (`--filter-dp 10`);
- it has a FORMAT/VAF, DeepVariant's own allele fraction. The value written is that of the
  first ALT allele, to four decimals.

It does **not** restrict to SNVs or to biallelic sites. Indels and multiallelic records go
in too, a multiallelic one with its first ALT's VAF. The depth is not kept, so SVengers
reads the track with DP 0 at every site (`read_vaf_bedgraph`). By contrast, `--snv-vcf`
reads only biallelic SNVs, PASS, with DP ≥ 8 and no QUAL threshold, and keeps the depth.
SVengers' README describes its production track as "PASS, QUAL ≥ 30, DP ≥ 10" without
mentioning that indels and multiallelic sites are in it. This matters for the BAF
comparison in section 9, decision 2.

The ClinSV tracks the config points to (`exclude_bed`, `segdup_bed`, `pop_cov_stdev_bw`)
and `selfchain-LCR.hg38.bed` already sit under `references/GRCh38/` on helix. The PoN, the
GC cache and the production environment live today under Alex's directory on helix. ghfc-ngs
must not depend on that directory or write into it: see section 5.

**Other mosdepth uses in ghfc-ngs.** There are two, and neither replaces the all-MAPQ track:

- alignment `MOSDEPTH` (above): the MAPQ 40 track, 1 kb, median;
- `cnv_coverage` `CNV_COVERAGE_SAMPLE`: `mosdepth -n --fast-mode --by 250 -Q 1`, a 250 bp
  *mean*, normalised into a bigWig for genetics-viz. Different bin, statistic and units:
  not usable by SVengers (the SVengers design note says the same).

## 2. Where the step sits in the DAG

```mermaid
flowchart LR
    ALN["alignment<br/>CRAM"] --> MD40["MOSDEPTH -Q 40<br/>by1000.bedgraph.gz<br/>(alignment, exists)"]
    ALN --> DV["deepvariant_sample<br/>VCF2BEDGRAPH_VAF<br/>vaf.bedgraph.gz (exists)"]
    ALN --> MD0["MOSDEPTH -Q 0<br/>by1000.q0.bedgraph.gz<br/>(svengers step, new)"]
    MD40 --> TBX["TABIX_INDEX"]
    MD0 --> TBX
    ALN --> CALL["SVENGERS_CALL<br/>evidence.zarr + VCF"]
    TBX --> CALL
    DV --> CALL
```

- **Per sample, independent of the pedigree** (like `cnv_coverage`, `melt`'s call, and
  `wisecondorx`'s `NPZ_CONVERT`/`PREDICT`). Nothing family- or cohort-level in the first
  increment, so no `StaleFamily` changes.
- **Consumes** `all_available_crams` (existing and newly aligned, as `melt` and
  `cnv_coverage` do), the MAPQ 40 bedgraph (on disk, or `ALIGNMENT.out.bedgraphs` in the
  same run), the VAF bedgraph (on disk, or `DEEPVARIANT_SAMPLE.out.vaf_bedgraph` in the
  same run), and the all-MAPQ bedgraph (on disk, or made by the step).
- **Samples without a CRAM** go to a `no_cram` bucket and are skipped, as in `melt`: the
  store needs the CRAM scan. (SVengers can call from the tracks alone, but without junction
  evidence; not worth a second mode.)
- **Samples whose VAF bedgraph is missing and not made in this run** go to a `no_vaf`
  bucket and are skipped with one summary line: without BAF, SVengers' HMM, genotyper,
  mosaic scan and karyotype lose their allelic evidence. Calling them anyway would leave
  stores that have to be redone.
- **WGS only.** The step refuses a run whose `params.bin` is not 1000 (SVengers' fast-path
  bin) or whose `vaf_bedgraph` is off. Exome cohorts (`glnexus_bed` set) are refused too.

## 3. Depth tracks: inside the step, one process

**Recommendation.** One `MOSDEPTH` process definition, given the MAPQ threshold and a
file-name suffix as inputs. Alignment keeps calling it for MAPQ 40 on each new CRAM, as
today. The `svengers` step calls the same process, aliased `SVENGERS_MOSDEPTH`, for
whichever of the two tracks a sample lacks: in practice the all-MAPQ one for every
existing genome. The MAPQ 40 one is made there only when a CRAM has lost its bedgraph,
which the alignment planner's `need_bedgraph` already handles when `alignment` is in the
steps.

Why not one task that writes both tracks:

- mosdepth takes one `-Q` per run, so a combined task still reads the CRAM twice. It only
  saves one SLURM submission and one CRAM staging.
- On the backfill (every existing genome), a combined task would recompute the MAPQ 40
  track that is already there, roughly doubling the mosdepth cost. SVengers' design note
  reached the same conclusion (decision D-B6, "separate process").
- The MAPQ 40 file has other readers (genetics-viz coverage, `manifest discover`). It
  should keep a single producer command, so that its bytes never depend on which step made
  it.

**Command** (the second line is the only new one):

```bash
# MAPQ 40, unchanged (alignment)
mosdepth -t ${task.cpus} -b ${bin} -n -f ${ref} -x -Q 40 -m ${barcode}.by${bin} ${cram}
mv ${barcode}.by${bin}.regions.bed.gz ${barcode}.by${bin}.bedgraph.gz

# every MAPQ (svengers step)
mosdepth -t ${task.cpus} -b ${bin} -n -f ${ref} -x -Q 0 -m ${barcode}.by${bin}.q0 ${cram}
mv ${barcode}.by${bin}.q0.regions.bed.gz ${barcode}.by${bin}.q0.bedgraph.gz
```

Then the existing `TABIX_INDEX` (`tabix -p bed`). Same container as today
(`quay.io/biocontainers/mosdepth:0.3.11--h0ec343a_1`), same flag filter (mosdepth's
default `-F 1796`: unmapped, secondary, QC-fail, duplicates), `-x` fast mode, `-m` median.
`-Q 0` is mosdepth's default; it is written out on purpose.

**Where it goes:** `samples/{S1}/{S2}/<ID>/sequences/<ID>.by1000.q0.bedgraph.gz` (+ `.tbi`),
beside the MAPQ 40 track. That is the name SVengers' `manifest discover --layout ghfc`
already looks for, so SVengers' own Nextflow wrapper finds the file too. About 18 MB per
genome (the MAPQ 40 files on the test cohort are 18 MB).

**Process changes.** `modules/alignment/mosdepth.nf` gains `val mapq` and `val suffix`
inputs; alignment passes `40, ''`, the svengers step passes `0, '.q0'` (and `40, ''` for a
missing MAPQ 40 track). The output becomes `${barcode}.by${bin}${suffix}.bedgraph.gz`; the
publish pattern `*.bedgraph.gz` already matches. Resources as today's `MOSDEPTH`: 4 CPUs,
5 GB, label `fast`. Time per track still to measure; `cnv_coverage`'s similar pass is
about 80 s on a 34× CRAM 3.1.

**Backfill.** Nothing to migrate: the planner sees the missing `.q0` file and schedules
the task. `--steps svengers` on each cohort backfills both the track and the call. For
roughly 3,000 genomes: one CRAM read each, about 3,000 × 4 CPU × 2–3 min ≈ 400–600 CPU-h,
and about 55 GB of bedgraphs.

## 4. The step in ghfc-ngs, file by file

Same layout as `wisecondorx`: a workflow, its modules, a plan bucket, a run block in
`main.nf`.

### Outputs

```
samples/{S1}/{S2}/<ID>/svs/svengers/<ID>.<svengers_label>.evidence.zarr/
samples/{S1}/{S2}/<ID>/svs/svengers/<ID>.<svengers_label>.svengers.vcf.gz (+ .tbi)
samples/{S1}/{S2}/<ID>/svs/svengers/<ID>.<svengers_label>.call.log
```

- `svs/svengers/` mirrors `svs/wisecondorx/`.
- `svengers_label` goes in every file name, as `melt_label`, `upd_label` and
  `denovo_label` do: it is the only record of how a sample was called (image version, store
  schema, PoN, config). A new label calls every sample again. Example: `sv3dev_s08p03`.
- The process renames SVengers' outputs (`<ID>.svengers.vcf.gz`, `<ID>.evidence.zarr`)
  after the call. The store carries its own sample name and schema version in its
  attributes, so the file name is free.
- A sample counts as done when the VCF and its `.tbi` are non-empty and the store's
  `zarr.json` has `complete: true` (store 0.8 writes it only once `call` has finished). The
  planner reads that attribute rather than trusting the directory, because Nextflow can
  publish a partial directory.

### Parameters (`nextflow.config`, `documentation/params.md`)

```groovy
// SVengers configuration. Per-sample CNV/SV evidence store and raw calls, on the fast
// path: the CRAM for junctions, the 1 kb mosdepth bedgraphs (MAPQ 40 from alignment,
// every MAPQ from this step) for depth, the DeepVariant VAF bedgraph for BAF.
svengers_label = ""        // label baked into output file names; a new one calls every sample again
svengers_config = ""       // site TOML: reference tracks, [segment] pon_mode
svengers_pon = ""          // panel of normals (.zarr), built from founders processed like this cohort
svengers_resources = ""    // prebuilt GC/N cache directory (read-only in tasks)
```

Startup checks, as for `melt` (`lib/Svengers.groovy`, `Svengers.check`): the four set, the
label matching `[A-Za-z0-9_.-]+`, `bin == 1000`, `vaf_bedgraph` true, no `glnexus_bed`, the
config and the reference with its `.fai` present, a `zarr.json` in the panel, and a 1 kb
`reftracks_*_1000_*.npz` in the cache directory. The config's own `[reference] fasta` is not
compared with `params.ref`: `call --fasta` overrides it.

### Code

| File | Change |
|---|---|
| `modules/alignment/mosdepth.nf` | `mapq` and `suffix` inputs (section 3) |
| `workflows/alignment.nf` | pass `40, ''` |
| `modules/svengers/svengers_call.nf` | new `SVENGERS_CALL` (below) |
| `workflows/svengers.nf` | new `SVENGERS` workflow: depth tracks for the samples that lack them, `TABIX_INDEX`, joins on the barcode, `SVENGERS_CALL` |
| `lib/Svengers.groovy`, `tests/lib/SvengersTest.groovy` | output and track paths, the "called" test (VCF, index, store marked complete), the parameter checks; their unit tests |
| `main.nf` | `include`; `'svengers'` in the three step lists (the error message, `valid_steps`, the help text); parameter checks; plan bucket `svengers: [needed, existing, no_cram, no_vaf, need_allmq, need_depth, depth_from_alignment, vaf_from_deepvariant]`; planning block after `cnv_coverage`; run block after `cnv_coverage`, given this run's alignment and VAF tracks; summary line; `CohortState.progress` entry. The tracks on disk are read by the workflow itself, not through `createChannels` |
| `nextflow.config` | parameters; `withName: 'SVENGERS_MOSDEPTH'` (as `MOSDEPTH`), `'SVENGERS_TABIX_INDEX'` (as `TABIX_INDEX`); `withName: 'SVENGERS_CALL'` (section 7) |
| `README.md`, `documentation/params.md`, `graph.md`, `COHORT_STATE.md` | step section and outputs; parameters; DAG; the step in the per-sample progress list and the "not requested" list |
| `tests/stub/make_fixture.sh`, `tests/stub/run.sh`, `tests/stub/expected/*.tasks.txt` | stub params (`svengers_label: "svengers_stub"`, dummy config/PoN/resources); `svengers` in the "all steps" run; refusals (bad label, `bin` ≠ 1000, no track cache); expected task lists regenerated with `--update` |
| `MIGRATION.md` | unchanged: nothing is converted. The backfill is a normal run (section 6), documented in the README step section |

`SVENGERS_CALL`, mirroring SVengers' own `workflows/nextflow/modules/svengers_call.nf`:

```bash
svengers call \
    --sample ${barcode} --out-dir . \
    --config ${config} --resources ${resources} --fasta ${ref} \
    --threads ${task.cpus} \
    --cram ${cram} \
    --depth-bedgraph ${barcode}.by1000.bedgraph.gz \
    --depth-allmq-bedgraph ${barcode}.by1000.q0.bedgraph.gz \
    --vaf-bedgraph ${barcode}.vaf.bedgraph.gz \
    --pon ${pon} \
    2>&1 | tee ${barcode}.${label}.call.log     # under set -o pipefail
mv ${barcode}.svengers.vcf.gz     ${barcode}.${label}.svengers.vcf.gz
mv ${barcode}.svengers.vcf.gz.tbi ${barcode}.${label}.svengers.vcf.gz.tbi
mv ${barcode}.evidence.zarr       ${barcode}.${label}.evidence.zarr
```

- Inputs as `path` (CRAM, `.crai`, the three bedgraphs with their `.tbi`, the FASTA and its
  `.fai`, config, PoN), so that `-resume` notices a change; the resources cache as `val`
  (read-only, on `/pasteur`, bound by `--bind /pasteur`). SVengers keys its cache by the
  `.fai`'s content, so the staged FASTA symlink still finds it.
- `stub:` touches the VCF and `.tbi` and creates the store directory with a `zarr.json`
  holding `complete: true`.
- `--pon` and `--resources` read the bundle, never Alex's directory (section 5).

## 5. Reference bundle

A versioned directory beside the other tool references, e.g.
`/pasteur/helix/projects/ghfc_wgs/references/GRCh38/svengers/<bundle>/` (as
`references/GRCh38/WisecondorX/` holds the WisecondorX references):

- `ghfc.toml`: a copy of SVengers' `configs/ghfc.toml`, which already names only lab
  references under `references/GRCh38/`;
- `pon/`: the production panel, **copied** rather than referenced. Today that is
  `dp_founders299.pon02.zarr` (schema 0.2, variance mode). Its schema 0.3 rebuild (same
  profile arrays bit for bit, plus founder het density) is validated but not yet placed
  in production. Use the 0.3 one, since 3.0 calls read it;
- `cache/`: the GC/N track cache, built once by one `svengers call` (or a short script
  calling `build_tracks`) with the directory writable, then made read-only. The cache file
  is keyed by FASTA, bin size and contig set. With the directory read-only and the file
  missing, every task would fail on `mkdir`/write, so the step checks for it at startup;
- `MD5SUMS` for all of it.

The filter model is not needed by `call`. It ships in the image (`/opt/svengers/models/v15`)
for the later `filter`.

**Caveat on the PoN.** The panel is 299 founders of one cohort, bwa-mem2 on this GRCh38.
Cohorts sequenced or aligned differently (older or PCR batches, read lengths other than
150 bp, `aligner: minibwa`) are not what it was built from. SVengers' report already
down-weights such genomes. Increment 1 calls them anyway; whether they need their own
panel is a question for the cohort increment.

## 6. Phasing

### Increment 1 (now): depth track + per-sample `call`

Why this is safe now: store schema 0.8 and PoN 0.3 are merged on `dev/3.0`. Every 3.0
item that needs a CRAM pass was bundled into M2 precisely so that genomes are scanned
**once**. Later milestones (M3–M5) change how calls are made *from* the store, not what
the scan writes.

Steps:

1. SVengers side: image fixes and a pinned pre-release tag (section 8). Confirm with the
   SVengers session that nothing CRAM-derived is still planned before 3.0 (see "Still
   moving" below). Until it confirms, only the pilot and new genomes are called (decision
   4).
2. ghfc-ngs: the code of section 4, stub tests, CI green.
3. Reference bundle (section 5).
4. Pilot on the `test` cohort, then an A/B on about 20 genomes against SVengers' own
   Nextflow `call` with the same image, PoN and inputs: VCF identical, store arrays
   identical. This also measures time and memory with `sacct` (section 7).
5. New genomes: add `svengers` to production runs.
6. Backfill, once step 1's confirmation is in, cohort by cohort, with `--dry-run` first
   to see the counts. For about 3,000
   genomes: roughly 3,000–4,000 CPU-h for `call` (7–10 min × 8 CPUs each) plus the
   mosdepth pass. Label `slow` (`--nice=1000`), so it yields to production.

Storage (decision 5: accepted for now, **to be revisited later**): SVengers' measurements
on real genomes put a 35× store 0.8 at roughly 0.9 GB (store 0.8 added 11 MB, which was
+1.2 %). The README still says 80–120 MB. The pilot gives the real figure; at 0.9 GB,
3,000 genomes take about 2.7 TB. A zarr 3 store is a directory of many small files (over
800 arrays), so the pilot should also record the files per store against helix's
file-count quota. If either becomes a problem, the options are a zipped store (ask
SVengers whether it can be read) or keeping the store only for the current label.

Existing SVengers stores from Alex's standalone runs (schema ≤ 0.7, other PoN, his
directory) are **not imported**: different schema, and ghfc-ngs does not read from that
directory.

### Increment 2 (after M2's re-call is frozen; cheap, store-only)

- `SVENGERS_FILTER` per sample (model `v15` from the image, SQ ≥ 5): ~minutes, 2 CPUs,
  8 GB. Hold it until there is a reader: genetics-viz reads family exports, not
  per-sample VCFs.
- `svengers mosaic` per sample (store only, 1 CPU, 4 GB, < 1 h).
- **Re-call from the store.** When `svengers_label` changes but the store schema has not,
  call with `--evidence-store <old store>` instead of `--cram`. That takes about 8 min,
  reads no CRAM, and writes a new store. Old-label files are deleted once the new ones are
  complete. This is what makes method updates (M3–M5) cheap for ghfc-ngs.
- BAF source: the VAF bedgraph stays (decision 2) unless the `v16` retrain (M5) moves to
  the VCF. Then the stores' BAF is rewritten with `svengers baf`, with no re-scan.

### Increment 3 (after M6/M7, i.e. SVengers 3.0.0): family and cohort stages

Pedigree and cohort stages, laid out like `wisecondorx`/`melt`
(`families/.../svs/svengers/`, `cohorts/<name>/svs/svengers/`), with `StaleFamily`
coverage: `merge` → `genotype` (per sample) → `cohort-filter` (with the pedigree) →
`ped-annotate` → `bnd` → `report`, plus the family export genetics-viz reads. A
`svengers_pon` step building a panel from a controls cohort, as `cnv_panel` does. This
increment is designed when 3.0 is released, not now.

### Still moving in SVengers 3.0 (as of 2026-12-02)

| Item | Milestone | Effect on ghfc-ngs |
|---|---|---|
| Per-locus cap on stored clips (1.2b) | M1/M2 leftover | **changes stored clips**, i.e. a CRAM-derived array. Confirm it lands before the backfill, or that it can be applied without a re-scan |
| Mappability resource (GenMap k100 E2) | 2.5 | a new file in the reference bundle; nothing per genome |
| Reference-aware genotyping, depth noise model, cohort EM (`NONREF_GT` retired), BAF terms | M3 (W3, W4) | calls and genotypes change → re-call from the store (increment 2) |
| Insertions, VNTR expansions, small deletions, inversions, BND | M4 (W5) | new record types in the VCF → re-call from the store |
| Filter retrain `v16`, new features, calibration | M5 (W6) | filtered calls and SQ change |
| Columnar cohort store, ped-annotate, per-sample bnd, merge on arrays | M6 (W7.4–7.6) | the cohort stages' shape: why increment 3 waits |
| Export schema 2 and the matching genetics-viz release | M6 (W8.4) | what the family outputs must be |
| Next PoN version with all-MAPQ statistics (D-B4) | after 0.3 | a new panel → a new label → re-call from the store |
| Packaging, container functional tests, release | M6/M7 (W8.2–8.3) | the image ghfc-ngs pins |

## 7. Resources and retries

From SVengers' measurements on `dev/3.0` with the Cython scan: `call` takes 7–10 min on a
35× genome using about 6 of 8 cores, ~5 GB RSS. Junction-dense genomes (normal depth, ~5×
the usual chimeric reads) need ~10 min and up to ~31 GB.

```groovy
// SVengers call, fast path, Cython scan (dev/3.0): 7-10 min on 8 CPUs and ~5 GB for a 35x
// genome; junction-dense genomes up to ~31 GB, hence the second attempt at 36 GB. Size
// from sacct MaxRSS, not the trace: peak_rss adds up the forked workers' shared pages.
withName: 'SVENGERS_CALL' {
    ext = [cpus: 8, memory: 12.GB, memory_step: 24.GB, time: 4.h]
    container = 'docker://ghcr.io/bourgeron-lab/svengers:<pinned version>'
    errorStrategy = { task.exitStatus in ((130..145) + 104 + 247) && task.attempt <= 3 ? 'retry' : 'ignore' }
    maxRetries = 3
}
withName: 'SVENGERS_MOSDEPTH' {
    ext = [cpus: 4, memory: 5.GB, memory_step: 5.GB]
    container = 'quay.io/biocontainers/mosdepth:0.3.11--h0ec343a_1'
}
```

- Memory 12 → 36 → 60 GB. 12 GB leaves room above the ~5 GB normal case. Most
  junction-dense genomes finish on the second attempt. Junction density is known before
  calling (genome QC's supplementary-alignment rate), so a per-sample `resources:`
  override in the cohort's params file can send known ones straight to 36 GB.
- Time is 4 h and fixed: ghfc-ngs does not grow time on retries, and the slowest genome is
  about 10 min.
- **Retry only resource kills** (104, 130–145, 247; SVengers exits 137 when one of its
  workers is killed), as SVengers' own wrapper does. A Python error is not retried with
  more memory; it is `ignore`d, as `VCF2BEDGRAPH_VAF` does, so one bad genome does not
  stop a 3,000-genome backfill. Its outputs stay missing, the completion summary names
  it, and the next run schedules it again.
- Label `slow` for the backfill; production runs of new genomes can use `normal`.

## 8. Container

- **Pin** `docker://ghcr.io/bourgeron-lab/svengers:<version>` (SVengers' `release.yml`
  publishes one per `v*` tag) by an explicit version, never `latest`, as ghfc-ngs pins
  `fcliquet/wisecondorx:2.4.1`. A digest pin as well is better while the version is a
  pre-release. Apptainer pulls it into `apptainer_cache` like every other image. The image
  is two-stage: the Cython extension is compiled against the lock's pysam in a build stage
  and checked at import (`import svengers.extract.cscan`).
- **For the pilot** (decision 3): `dev/3.0` has no tag, so SVengers tags a pre-release
  (e.g. `v3.0.0.dev1`). Its `release.yml` publishes it to ghcr and ghfc-ngs pins that tag.
  `release.yml` must first be changed so that a pre-release tag neither moves `:latest`
  nor marks the GitHub release "Latest"; today it does both. Not chosen: ghfc-ngs building
  the image from a `dev/3.0` commit and pushing its own `fcliquet/svengers:3.0.0-dev.<sha>`.
- **Two image fixes** needed first (SVengers side, small):
  1. `ENV PATH=/opt/conda/bin:$PATH` in `containers/Dockerfile`. Apptainer and Nextflow do
     not run the micromamba `ENTRYPOINT`, so `svengers` is not on `PATH` otherwise. The
     `.def` sets it in `%environment`, the Dockerfile does not. ghfc-ngs's
     `containers/cnv/Dockerfile` has the same line for the same reason.
  2. `procps-ng` in `containers/environment.yml` and the lock. Nextflow reads task metrics
     with `ps`; without it the trace has no CPU or memory figures, which are exactly what
     section 7 needs.
- Later, when 3.0.0 is released: bump the pin and the label together.

## 9. Decisions (user, 2026-12-02)

1. **Depth tracks: agreed.** Alignment keeps making the MAPQ 40 track. The `svengers` step
   adds the all-MAPQ track through the same `MOSDEPTH` process, now taking the MAPQ as an
   input, and makes whichever track a sample lacks (section 3). No task writes both, since
   that would recompute the MAPQ 40 track on every existing genome.
2. **BAF source: the VAF bedgraph (`--vaf-bedgraph`) for increment 1.** The bedgraph is
   itself derived from the DeepVariant VCF, by vcf2bedgraph 0.1.5 with its defaults. So
   the choice is between two filters of the same VCF, not two sources:
   - the bedgraph: PASS, QUAL ≥ 30, DP ≥ 10, a GQ present, DeepVariant's FORMAT/VAF of the
     first ALT; SNVs, indels and multiallelic records alike; no depth kept;
   - `--snv-vcf deepvariant/<ID>.vcf.gz`: biallelic SNVs only, PASS, DP ≥ 8, no QUAL
     threshold, VAF recomputed from AD, depth kept.

   The bedgraph is kept for parity with model `v15` and with production stores, both made
   from it. SVengers' README calls its QUAL ≥ 30 cut a mistake for BAF: on deep or old
   genomes most heterozygous sites fall below it. The choice is not locked in: `svengers
   baf` rewrites a store's BAF from the VCF in about a minute without the CRAM. Revisit it
   with the `v16` retrain (M5). The SVengers side should also know that the bedgraph holds
   indels and multiallelic sites, which its README does not say.
3. **Image: a SVengers pre-release tag on ghcr** (e.g. `v3.0.0.dev1`), pinned by ghfc-ngs.
   This needs the `release.yml` change and the two image fixes of section 8 first.
4. **Backfill timing: agreed.** The cohort-wide backfill starts only after SVengers
   confirms that no further CRAM-derived store change (e.g. the clip cap, 1.2b) is coming
   before 3.0. Until then, the pilot and new genomes only.
5. **Storage: acceptable for now, to be revisited later.** About 0.9 GB and several
   thousand files per genome on helix, to be measured on the pilot (section 6). A zipped
   store, or keeping only the current label's store, are the fallbacks if space or the
   file count becomes a problem.
