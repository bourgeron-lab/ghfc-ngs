# Plan: a `freq` step, cohort allele frequencies with denominators

Status: **increments 1 and 2 merged (#89, #90; pywombat's `wombat freq` in #91); increment 3
(section 11) on branch `freq-increment-3`**. Written 2026-12-03 against `main` at `36855a8` (#86).
The choices of sections 8, 10 and 11 were made by the user on 2026-12-03 and 2026-12-04.

## Summary

For every rare variant of a cohort, the step counts how many alleles carry it (AC) and how many
alleles were called with confidence at that position (AN), so the internal allele frequency has a
true denominator. Joint calling is per family, so a rare site called in one family is unknown, not
reference, in every other family; `snvs_cohort` turns missing into reference (`--missing-to-ref`).
This step reads the reference evidence from each sample's gVCF instead.

Two constraints shape it:

- **No cohort-wide VCF.** It would be huge and almost empty.
- **Adding a family must not redo the cohort.** The cost of an update follows the size of the
  change, not the size of the cohort.

AC and AN are sums over samples, so the step keeps sums. Each family has a **share**, computed
once per family build. The cohort keeps **accumulators**, the sum of its families' shares, which a
run updates by adding the new shares and subtracting the old ones. Nothing ever builds the
sample × variant matrix.

## 1. Measured on real data (one cohort of 46 genomes, 2026-12-02)

- **Callable masks** (GQ ≥ 20, depth ≥ 10, from the gVCF): 2.79-2.83 Gb callable per genome, but in
  3.7-17.5 M pieces (median 11.4 M): a small gap every 250 bp. 22-98 MB as bgzipped BED (about
  6% of the gVCF); 101-458 s to build on one core.
- **The summed AN track does not stay sparse.** The points where the sum of k masks changes value
  grow from 24 M (k = 1) to 349 M (k = 46), still 4.6 M per added genome. Long before 2,700
  genomes there is a change at almost every base, so a run-length AN track would be larger than a
  plain per-base array. **The AN accumulator is a dense `uint16` array per base**: 6.2 GB raw per
  value whatever the cohort size, 0.31 GB compressed at 46 genomes.
- **Adding a mask** to the array: 0.5 s to read it, the rest numpy (19.5 s per mask with a naive
  cumulative sum per mask; one cumulative sum per chromosome for all the masks of a run brings
  it down to the reading). Looking up AN at 500,000 positions: 0.04 s.
- **Rare variants per family** (3-6 members): 0.42-0.52 M sites in the rare split, out of
  6.7-6.9 M in `norm.bcf`.

**Increment 1 on the same cohort** (10 families, 46 genomes, 2026-12-03, on Maestro in the
swissknife image):

- `freq_tables mask`: 50-186 s per genome (median 112 s), under 0.1 GB of memory; 2.7 GB of masks
  in all.
- `freq_tables family`: 18 s for the 10 families, 12 at a time, 0.65 GB of memory for 5 members;
  0.18-0.20 M rows and about 1 MB per share.
- `freq_tables cohort`:

  | Version | What | Time | Peak memory | Size |
  |---|---|---|---|---|
  | v1 | from scratch, 10 families | 209 s | 7.5 GB | 554 MB |
  | v2 | v1 less one family (3 masks) | 51 s | 8.7 GB | 514 MB |
  | v2s | v2 from scratch | 191 s | 7.5 GB | 514 MB |
  | v3 | v2 plus the family again | 51 s | 8.7 GB | 554 MB |

  v2 and v2s, and v3 and v1, have the same counts (1.43 M and 1.56 M rows), sites (1.35 M and
  1.47 M) and AN arrays. An update costs about 40 s of reading and writing the arrays, plus the
  masks that come or go. Most of the peak is one chromosome's arrays, the same at any cohort size;
  the counts grow with the cohort.

## 2. Files

`S/` = `samples/{S1}/{S2}/<ID>/`, `F/` = `families/{S1}/{S2}/<FID>/`, `C/` = `cohorts/<cohort>/`,
`L` = `freq_label`.

| File | Written by | What |
|---|---|---|
| `S/deepvariant/<ID>.callable_gq20dp10.bed.gz` (+ `.tbi`) | `FREQ_MASK` | the sample's callable mask: reference blocks of GQ ≥ 20 and MIN_DP ≥ 10, and variant records (RefCall included) of GQ ≥ 20 and DP ≥ 10, merged, 0-based |
| `F/freq/<FID>.L.counts.<key>.parquet` | `FREQ_FAMILY` | the family's numerator share (columns below); `<key>` is the first 16 hex digits of its SHA-256, so an old share stays on disk when the family is rebuilt and can be subtracted |
| `F/freq/<FID>.L.share.tsv` | `FREQ_FAMILY` | the share's file name and checksum, and one row per counted member: mask file, mask checksum, chrX ploidy outside and inside the PARs, founder |
| `F/freq/<FID>.L.inputs.tsv` | `FREQ_FAMILY` | the inputs snapshot (the rerun rule of every family step) |
| `C/freq/L/v<N>/` | `FREQ_COHORT` | one version of the accumulators (below); a run writes `v<N+1>`, never changes `v<N>` |

**Share columns**, one row per record of the family's rare split (`F/vcfs/<FID>.rare.vcf.gz`) where
a counted member carries the ALT, or where the family's genotypes and masks disagree:
`chrom pos ref alt ac n_het n_hom n_hemi an_fix carrier`, and the same counted on founders only
(`f_ac f_n_het f_n_hom f_n_hemi f_an_fix f_carrier`).

- A member's genotype counts when it is called with GQ ≥ 20 and DP ≥ 10.
- `an_fix` = the alleles the members' masks give at the position, less the alleles the family's
  genotypes give there. The AN array counts the masks; subtracting `an_fix` makes AN at the
  family's own records agree with its genotypes (a no-call or a low-GQ genotype inside the mask,
  or a confident GLnexus genotype outside it).
- `carrier` is 1 when the family has an ALT allele there, for `n_families`.

**A version `C/freq/L/v<N>/`**:

| File | What |
|---|---|
| `counts.parquet` | the numerator accumulator: the shares' columns summed by `chrom pos ref alt` |
| `an/<chrom>.all.u16.zst`, `an/<chrom>.founders.u16.zst`, `an/index.json` | the AN accumulator: alleles called per base, chr1-22 and chrX, as zstd frames of 1 Mb of `uint16` each, so a reader decompresses only the megabase it needs; `index.json` gives each frame's offset |
| `sites.parquet` | what readers join: per variant with an ALT anywhere, `ac an af n_het n_hom n_hemi n_families` and the same for founders. AN is the array at the variant's position less the summed `an_fix` |
| `manifest.tsv` | one row per counted member of every family in the accumulator: family, share file and checksum, member, mask file and checksum, ploidies, founder |
| `freq.json` | label, version, date, families and samples counted, the thresholds, whether the version was built from scratch; written last, so a version without it is incomplete |

The current version is the highest `v<N>` with a `freq.json`.

## 3. Who counts

- **The members of the rare split** with a callable mask.
- **Left out**, by `freq_exclude` (section 11) or read from the cohort's tables on disk when the
  run is planned (a flag written in this run counts in the next one), each with its reason in the
  family's snapshot:
  - `CELL_LINE` in the genome QC samples table (`genomeqc_label`);
  - `POSSIBLE_CONTAMINATION` of severity high in the sample QC flags table (`sampleqc_label`);
  - of a pair flagged `DUPLICATE_OR_MZ` or `MZ_TWIN_CANDIDATE`, the sample whose ID sorts last, so
    a person or a pair of MZ twins counts once, in a family or across families.
- **Ploidy on chrX** from the karyotype in the family's sample QC table (`sampleqc_label`), else
  the pedigree sex, else unknown. XX: 2. XY: 1 outside the PARs, 2 in them. X0: 1. Unknown: the
  member is counted on the autosomes only. chrY and chrM are not counted in increment 1.
- **Founders**: counted members with no counted parent in the family. Family-based cohorts are
  full of relatives, so the founder AF and the number of carrier families are the ones to filter
  on; the all-member AF counts a transmitted variant two or three times.

## 4. Processes

All three in the swissknife image (numpy, polars, pyarrow, zstandard, bcftools 1.25), with one
script, `modules/freq/scripts/freq_tables` (subcommands `mask`, `family`, `cohort`, `lookup`).

- **`FREQ_MASK`**, per sample: `bcftools query` of the gVCF into `freq_tables mask`, `bgzip`,
  `tabix`. 1 CPU, about 2 min.
- **`FREQ_FAMILY`**, per family: `bcftools query` of the rare split for the counted members, and
  each member's mask on the record's chromosome (`tabix`), into `freq_tables family`. 1 CPU,
  under a minute.
- **`FREQ_COHORT`**, per run: `freq_tables cohort` reads the previous version, the current shares,
  the shares to subtract and the masks of the members that come and go, and writes the next
  version.
  - Counts: the previous accumulator, plus the new shares, less the old ones, summed by key.
  - AN, one chromosome at a time: every mask that comes or goes is added to a difference array
    (+ploidy at its interval starts, −ploidy at its ends), one cumulative sum per chromosome is
    added to the previous array. A member whose mask, ploidies and founder status are the same
    in the old and new share is neither subtracted nor added.
  - **From scratch** when there is no previous version, with `freq_rebuild: true`, or when a mask
    or share to subtract is gone or has changed (a re-called gVCF). Then every current mask is
    added to zero.
  - 1 CPU; 24 GB, 8 GB more on each retry: one stratum's int32 arrays of one chromosome at a
    time, the previous and the new, peaked at 8.7 GB at 46 genomes before the strata, and at
    17.5 GB from scratch at 1,199 families with them (section 11).

## 5. What reruns (the planner)

- **A mask** when it is missing, older than its gVCF, or the gVCF is made in this run.
- **A family's share** when its snapshot changes (its pedigree rows, each member's ploidy,
  founder status, inclusion and the reason, the rare split's file name), when its rare split is
  made in this run or is newer than the share, or when a counted member's mask is made in this
  run or is newer than the share.
- **The cohort's accumulators** when a share is rebuilt, when the set of families or their shares
  differ from the current version's manifest, when there is no current version, or with
  `freq_rebuild: true`.

## 6. Reading (increment 2 for the consumers)

- `sites.parquet` joins on `chrom pos ref alt` (Polars) for genetics-viz, pywombat and the cohort
  Wombat table. Family files never get the frequencies: every new family would change every other
  family's files.
- AN at a position nobody carries, and the callable share of a gene: the array, one 1 Mb frame
  (`freq_tables lookup`).
- A reader shows a family's numbers **outside the family** by subtracting its own share, which is
  on disk.

## 7. Limits of increment 1

- AN of an indel is read at its anchor base, not as the minimum over the deleted span.
- Exact-key matching on `chrom pos ref alt`: a complex variant written differently by two
  families' GLnexus calls is counted as two variants.
- chrY and chrM are not counted.
- Old shares are never deleted: the families tree is shared by the cohorts of a data directory,
  and another cohort's accumulator may still need one. About a few MB each.
- Exclusions are read from the tables on disk when the run is planned.
- One accumulator per cohort, no strata.

## 8. Decisions (user, 2026-12-03)

1. The numerator holds the **rare split** only (`F/vcfs/<FID>.rare.vcf.gz`).
2. **One accumulator per cohort first** (`C/freq/`). A pooled accumulator over a list of research
   cohorts comes later; cohorts outside the research pool stay out of it.
3. **No strata in increment 1**: all counted members and founders. Ancestry region and platform
   come in increment 2.
4. This plan and increment 1 in **one PR**.

## 9. Increments

1. **Done (#89)**: masks, family shares, per-cohort accumulators with incremental update,
   `lookup`.
2. **Pipeline side now** (section 10): strata (ancestry region from `ancestry`, platform from
   `genomeqc`, in fixed groups), a sites-only BCF for `bcftools annotate`, sites sorted for
   readers, a `current` pointer and pruned old versions, the cohort Wombat tables with the
   frequencies. Then, each in its own repository: the genetics-viz and pywombat readers.
3. **Section 11**: no pooled accumulator, a super-cohort `GHFC-ALL` instead, and the cohort build
   made to scale to it; named snapshots of a version; exclusions by hand and the policy recorded
   with each version. AN of indels over their span and chrY stay
   for later.

## 10. Increment 2: strata and readers, pipeline side

Decided by the user on 2026-12-03: the pipeline side in one PR (the genetics-viz and pywombat
readers later, in their repositories); two partitions, ancestry and platform; all members and
founders in each stratum; the current and the previous version kept, older ones deleted.

### Strata

Two partitions, each a set of **fixed groups**, so a stratum does not change as a cohort grows:

| Partition | Label read from | Groups |
|---|---|---|
| ancestry | `region` of the family's `F/ancestry/<FID>.<ancestry_panel_name>.ancestry.tsv` | `anc_eur`, `anc_afr`, `anc_amr`, `anc_maghreb`, `anc_other` (MID, CSA, EAS, OCE, outliers: about 180 of 3,900 genomes, too few each for an AF) |
| platform | `platform` of the cohort's `C/qc/<cohort>.<genomeqc_label>.samples.tsv` | `plat_hiseq_x`, `plat_novaseq_6000`, `plat_novaseq_x`, `plat_other` (HiSeq 2000/2500, DNBSEQ, mixed) |

- A member with no label (no table, `unknown`, `NA`) is in no group of that partition: it counts in
  the total only, so a partition's groups sum to its labelled members.
- Labels are read when the run is planned, like the exclusions; each member's two raw labels are
  in the family's snapshot, so a new label rebuilds the share, and the update subtracts the old
  share and adds the new one.
- The groups are constants of `freq_tables` (the accumulator format): changing them is a new
  format, so the next version is built from scratch.

**Counts.** Each stratum has the share's columns, for all its members and its founders:
`anc_eur_ac`, `anc_eur_f_ac`, ... `anc_eur_carrier` counts the families with an ALT in that
stratum. A share row is kept when any count set has an ALT or a non-zero `an_fix`.

**AN.** One array per stratum and count set: `an/<chrom>.<stratum>.all.u16.zst` and
`.founders.u16.zst`, 18 arrays more than increment 1. The update works one stratum at a time on
each chromosome (the total, then each group): it reads the masks of the stratum's members that
come or go, adds them to two difference arrays, and adds their cumulative sums to the previous
arrays. Memory stays that of increment 1 (one stratum's arrays at a time), plus the masks read on
the chromosome, kept for the strata that follow, up to 4 GB (int32 starts and ends, about 10 MB
per genome on chr1): an update reads each mask once; a build from scratch of more than a few
hundred genomes reads again the ones past 4 GB, up to three times (total, ancestry, platform).

- A count set nobody is in (a group with no member in this version) gets an empty file and an
  empty frame list in `an/index.json`: it reads as zeros, with no array to sum or compress.
- A count set with the same members as one already written on that chromosome (a cohort of one
  ancestry, a stratum where every member is a founder) gets a copy of that file.
- Without these two and the mask cache, the first real-data build took 1,220 s on a cohort of one
  ancestry and no platform labels: 20 arrays of cumulative sums and compression per chromosome,
  where 2 carry information, and each mask read twice.

**Sites.** Per stratum and count set: `<s>_ac <s>_an <s>_af <s>_n_hom <s>_n_hemi <s>_n_families`
(and `<s>_f_...`). And a **group maximum** over the four named ancestry groups (not `anc_other`),
as gnomAD's `grpmax`: `grpmax` (the group) and `grpmax_af`, and `f_grpmax`, `f_grpmax_af` on
founders. A variant at 1% in one group is not a candidate for a dominant disorder even when rare
overall. The platform groups are for the batch-artefact check (an AF far above the other
platforms'); the readers compute it, at the sites they show.

### Outputs for readers

- `sites.parquet` is sorted by chromosome (chr1-22, chrX) and position, in row groups of 20,000
  rows, so a reader that filters on `chrom` and `pos` reads only the row groups it needs.
- `sites.bcf` and `sites.bcf.csi`: a sites-only BCF of the same variants, for `bcftools annotate`
  and region lookups. INFO: `AC AN AF NHET NHOM NHEMI NFAM`, the same with `F_` for founders, and
  `GRPMAX GRPMAX_AF F_GRPMAX F_GRPMAX_AF`. The strata stay in `sites.parquet`.
- `C/freq/<label>/current`: one line, the name of the current version (`v<N>`). Written when the
  run ends, after publishing has finished, so it never names a version that is still being
  copied. Readers and the planner follow it; without it (a tree of increment 1), the highest
  `v<N>` with a `freq.json`.
- **Old versions.** When a run ends, every version but `current` and the highest complete one
  below it is deleted, and so is any incomplete one (a copy that a killed run left). A new
  version is numbered after the highest directory on disk, never over one.

### The cohort Wombat tables with the frequencies

A new process, `FREQ_WOMBAT`, per Wombat config: the cohort table
`C/wombat/<cohort>.rare.<vep>.annotated.<config>.results.tsv`, annotated with the current version
into `C/freq/<label>/wombat/<cohort>.rare.<vep>.annotated.<config>.results.<label>.tsv`. Added
columns, at the end: `freq_ac freq_an freq_af freq_n_families freq_f_ac freq_f_an freq_f_af
freq_f_n_families freq_grpmax freq_grpmax_af freq_f_grpmax freq_f_grpmax_af`. The counts include
the row's own family. A JSON beside it names the version it was joined with.

- **Made by pywombat** (`wombat freq <table> --freq <version dir>`, pywombat >= 1.8.0 in the
  swissknife image), the one implementation of the join, the same code as `wombat filter --freq`;
  the version directory is staged whole (`sites.parquet`, `an/`, `counts.parquet`, `freq.json`).
  Decided by the user on 2026-12-04; `freq_tables wombat`, which did the join until then, is gone.
- A row whose variant has a site gets the site's columns (left join on `#CHROM POS REF ALT`). A
  counted variant (chr1-22, chrX, biallelic) with no site gets AC 0, AN from the AN arrays at POS
  less the `an_fix` of `counts.parquet` at that exact key, AF 0 where AN > 0, no group maximum, and
  `grpmax_af` 0 where a named ancestry group has an AN: a true denominator where the cohort has no
  ALT. A variant the accumulators do not count (chrY, chrM, other contigs, multi-allelic) gets
  nothing. So empty means "not counted", 0 means "counted and absent".
- The JSON is pywombat's: `label`, `version`, `cohort`, `format`, `rows`, `rows_with_frequencies`
  (rows with AC > 0) and the variants found in the sites (`keys_with_site`), filled from the AN
  arrays (`keys_from_an`) and not counted (`keys_not_counted`).
- Kept out of `C/wombat/`, so the cohort Wombat tables and what reads them are unchanged.
- Remade when it is missing, when its JSON names another version than `current`, when its JSON
  has no `keys_from_an` (joined by `freq_tables wombat`, without the AN fill), when the cohort
  table is newer, or when the cohort table or the accumulators are made in this run.

### Format

The accumulators and shares go to format 2. A share of format 1 has no strata columns; the
format is in the family snapshot, so every share is rebuilt once, and the next version is built
from scratch (the previous version's format differs).

### Measured on real data (the cohort of section 1, 2026-12-04)

On Maestro in the swissknife image, one core. "Real labels": the cohort's own, one ancestry group
(EUR) and no platform (its genome QC table predates the `platform` column), so only the total's
arrays are computed. "Every group": synthetic labels, the families spread over the five ancestry
groups and the members over the four platform groups and unlabelled, so all 20 arrays are
computed; the worst case for a cohort of mixed labels.

| Labels | v1 (scratch) | v2 (update, -1 family) | v2s (scratch) | v3 (update, +1 family) | Peak memory | AN size |
|---|---|---|---|---|---|---|
| Real | 105 s | 39 s | 95 s | 39 s | 4.4 GB | 1.1 GB |
| Every group | 307 s | 129 s | 295 s | 133 s | 4.6 GB | 2.4 GB |

- In both, v2 and v2s, and v3 and v1, have the same counts, sites and all 460 AN arrays.
- Memory is below increment 1's 8.7 GB: the cumulative sums are taken in int32.
- The jobs ran on different nodes than increment 1's, so the times compare only roughly with
  section 1's; the 20 arrays cost about 3 times the total's alone.
- `freq_tables wombat` (since replaced by pywombat's `wombat freq`) on a cohort table of 391 rows:
  2 s, 1.1 GB; every row found its site, and the table's own columns came out unchanged.
- `sites.parquet` 20 MB, `sites.bcf` 15 MB, `counts.parquet` 12 MB at 1.47 M sites.

## 11. Increment 3: GHFC-ALL and snapshots

Decided by the user on 2026-12-04: no pooled accumulator over a list of cohorts. The pool is a
cohort of its own, `GHFC-ALL`, whose pedigree grows family by family as each one's QC is checked,
so only data that passed QC enters it. Its frequencies are that cohort's accumulators. Snapshots
come in this increment; AN of indels over their span and chrY do not.

### GHFC-ALL needs no new mechanism

The families tree, the masks and the shares are per family and shared by every cohort of a data
directory, so a cohort listing the families of several cohorts reuses them: its build only adds
its own accumulators, and a family listed in two cohorts is one family in it. What it does need:

- its own sample QC and genome QC tables (`cohorts/GHFC-ALL/qc/`), for the exclusions and
  platforms; sample QC then also finds duplicates across the cohorts it pools;
- a cohort build that fits in memory at its size, which increment 2's did not (below).

On Maestro, 2026-12-04: 2,128 families over the cohorts of the data directory, 485 of them in
more than one cohort.

### Snapshots

`freq_snapshot: <name>` makes a successful run end by writing `C/freq/<label>/snapshots/<name>/`
after `current` moves: `version` (`v<N>`), `snapshot.json` (name, label, cohort, version, date,
pipeline commit, the Wombat tables copied) and `wombat/`, a copy of each cohort Wombat table whose
JSON names that version. Written in a hidden directory and moved into place.

- The version a snapshot names is never pruned; deleting the snapshot's directory releases it, and
  the next run prunes it.
- A snapshot is never replaced: a name that exists, or one with characters other than letters,
  digits, `.`, `_` and `-`, is refused when the run is planned.
- The stub tests take one on the second version, check that later runs keep that version, and
  check both refusals.

### Exclusions by hand and the policy

QC flags leave samples out of the counts, not out of the cohort; some decisions are not QC's (a
side project, a batch the user decides to drop). Decided by the user on 2026-12-04: a list by
hand, `freq_exclude`, and the policy recorded with each version.

- `freq_exclude`: a TSV of `family`, `sample` and `reason`; a sample, or every member of a family
  when `sample` is empty or `.`. Read when the run is planned and checked when it starts (a
  missing file, column or reason is refused). The reason goes into the family's inputs snapshot
  as `manual: <reason>`, so an edit rebuilds that family's share and the next version subtracts
  or adds it; a family with no member left leaves the accumulators.
- Each version holds `excluded.tsv`, every member of a counted family's pedigree who is not
  counted and why, and `freq.json` a `policy`: the rules in force (with the list's path and
  checksum) and the count per reason. A snapshot keeps its version, so it keeps both.
- The QC rules stay as they were: `CELL_LINE` (1 EBV genome per cell or more), CHARR 0.05 or
  more, one of each duplicate or MZ pair. Kept in, by the user's decision: CHARR 0.02-0.05, EBV
  traces, low depth (the masks take a weak genome out of AN where it is weak), the 100 bp
  PCR-free genomes, and the 42 PCR genomes (150 bp), to be revisited if their private rare
  indels turn out in excess.
- The stub tests leave a family and a sample out by hand and check `excluded.tsv`, the manifest
  and that no other step reruns; the unit test checks `excluded.tsv` and `freq.json`.

### Scaling the cohort build

Measured on Maestro (2026-12-04, families of one cohort added in a fixed order, distinct
`chrom pos ref alt` keys over their rare splits, whole genome):

| Families | 10 | 25 | 50 | 100 | 200 |
|---|---|---|---|---|---|
| Distinct keys | 1.7 M | 4.9 M | 8.5 M | 15.4 M | 25.0 M |

Doubling from 100 to 200 families multiplied the keys by 1.6; if that keeps falling slowly, 2,000
families hold about 100 to 125 M keys, 8 to 10 M of them on chr1.

Increment 2 summed a chromosome's counts with one Polars group-by over every share: about 5 times
the result's size in memory. On 500 synthetic chr1 shares (4.56 M keys, a 2.27 GB result) that
peaked at 14.6 GB; summing 64 shares at a time into an int32 running total brought it to 12 GB;
at 8 to 10 M keys it would pass the step's 16 GB. Now:

- **Two passes.** The distinct keys first (64 parts at a time, keys only), sorted; then each
  part's columns added into one int32 array per column, at the rows its keys hold in the sorted
  keys, found by a 64-bit hash of `pos ref alt` (a seed under which two keys collide is
  replaced). Memory holds about the result and one part. A column all zero in a part is skipped.
- **A part read in pieces.** A million rows at a time, from the row groups whose `chrom`
  statistics may hold the chromosome; `counts.parquet` is written one chromosome at a time, so an
  update reads only that chromosome's rows of the previous version.
- **Written per chromosome.** `counts.parquet`, `sites.parquet` and `sites.bcf` are streamed
  chromosome by chromosome, never the whole genome in memory; the sites table is the counts table
  itself, not a copy, when every key has AC > 0.

On the same 500 synthetic shares: the same table as before, 5 s, a 2.89 GB peak. On random
multi-chromosome parts with indels, families taken out and a previous `counts.parquet` read
back, the two summings gave identical tables.

Expected for about 2,000 families: 6 to 7 GB for chr1's counts, plus the AN arrays of one
stratum and up to 4 GB of cached masks. A build from scratch computes about 6,000 masks' AN;
scaled from section 10's 46 genomes, 4 to 11 hours on one core within the 24 h limit. An update
adds or removes a few families and takes minutes.

Measured on the first build from scratch, 1,199 families and 2,613 counted genomes (2026-12-05):
the step's 16 GB at the time ran out on chr2, and the retry at 24 GB peaked at 17.5 GB. The AN
arrays weigh more than the counts: the 5 ancestry strata keep 10 chromosome-long int32 arrays at
once, about 10 GB on chr1, plus the cached masks. That depends on the chromosome length and the
strata, not on the number of families, so the step now asks 24 GB from the first try. Chromosomes
took 34 to 49 minutes each for chr1 to chr3, about 5.5 Mb of genome a minute: about 9 hours for
the genome.
