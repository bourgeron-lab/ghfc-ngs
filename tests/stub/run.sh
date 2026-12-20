#!/usr/bin/env bash

# Runs the whole pipeline on a fake cohort (make_fixture.sh), as CI does:
#
#   1. validation - parameter mistakes the run must refuse before doing anything, each with
#      its message (-preview, so nothing is written even if a check stops working);
#      then the Slurm options of a task under the slurm profile, with and without exclude_nodes,
#      read from what a fake sbatch is given;
#   2. fresh      - all 21 steps with -stub-run on the untouched cohort;
#                   Its ploidy records are read back: a sample whose coverage is on disk and XY
#                   is haploid on chrX and chrY, one decided on this run's coverage (XX) is
#                   diploid, and one whose pedigree sex disagrees with it is diploid for that;
#   3. rerun      - the same again, on the tree the fresh run published; then, planned only,
#                   with a sample's ploidy record taken away, which the summary must report;
#   3b. sexrecall - with deepvariant_sex_recall, after a called sample's coverage and sample QC
#                   row are made XY: its chrX and chrY alone are called again, spliced and put in
#                   place, and nothing else runs. A second sample, whose new call is not its old
#                   one made again, is refused: left as it is, recorded, not planned again, and
#                   the run goes on. Then, planned only: its family is reported as
#                   built before that, and clean_ploidy_stale_families rehearses its deletion;
#   4. addfamily  - the same again, after a new family (FAM03, a FASTQ singleton) is added to
#                   the pedigree;
#   5. editpedigree - the same again, after FAM01's child loses its recorded father: every file
#                   is in place, and only the steps that compare the pedigree they were built
#                   from (sampleqc, upd, mito, wombat, roh, and the tables of expansionhunter and mei)
#                   redo the family and the cohort, and the family's own pedigree file is written
#                   again. The CNV coverage fit, which reads the sex and not the parents, is not
#                   redone;
#   6. adddummy   - the same again, after FAM02's singleton gets dummy parents and its dummy mother
#                   dummy parents of her own (DUMMY_..., rows with no data): only FAM02's
#                   pedigree-reading tables and pedigree file, and the cohort's tables, are
#                   redone, and nothing is planned for a dummy.
#   7. editphenotype - the same again, after FAM02's phenotype is edited: only its own pedigree
#                   file is written again; no step reads the phenotype, so nothing else is redone.
#   7a. editsex   - planned only (-preview), after FAM03's sex is edited: the CNV coverage fit,
#                   which holds each sample's pedigree sex, is planned again; roh and mei are not.
#   7b. fastvep   - annotation and wombat again with annotation_engine: fastvep under a new
#                   vep_config_name: FASTVEP_LOFTEE takes VEP_ANNOTATION's place for every family,
#                   and Wombat reads its output.
#   7d. meichimeric - with mei_max_diff_chrom_share, after BC003's genome QC chimeric share is
#                   raised above it: only FAM01's MEI joint call (without BC003) and the MEI cohort
#                   files are redone, and both name BC003 in their inputs.tsv; then, without the
#                   threshold, the same two are redone with BC003 back.
#   7e. sampleqcblocks - sampleqc alone with sampleqc_relate_block_size: 2, after the cohort's
#                   tables are taken away: its 5 samples are related in 3 block pairs, then
#                   the cohort tables are made from their pairs.
#   8. conflict   - the same again, after another cohort, OTHER, lists FAM01 with BC003's father
#                   and has last written FAM01's pedigree file and joint call: FAM01 is held, so
#                   nothing family-level runs for it and its pedigree file is left as OTHER wrote
#                   it. OTHER also lists FAM03 with another phenotype, which is no conflict, and
#                   BC004 under FAM99, which is reported as FAM02's alias. Then a real run with
#                   nothing to do writes the state file, which must record FAM01 as held, and a
#                   run with pedigree_conflicts: fail is refused.
#   9. projectfile - a project parameters file beside cohorts/ and a cohort one: the launcher
#                   writes the effective file from the two. A cohort file that sets a key of the
#                   project's is refused; without it a real run reads the effective file, warns
#                   of a cohort key in the project file, and records the file and its two sources.
#
# A pass fails on any FAILED task, and when the tasks it ran - name and tag, sorted - differ from
# expected/<pass>.tasks.txt. The rerun is the planner's own test: anything it schedules is
# something it did not recognise as done. Only the extractor, which has no completeness check,
# is expected there. The addfamily pass checks the other half: the new family is processed,
# and every cohort merge is redone to take it in, even though each cohort file already exists.
# The editpedigree pass checks that a pedigree edit that keeps every member is seen at all.
#
# A change that means to alter which tasks run regenerates the lists; review their diff:
#
#   tests/stub/run.sh [--update] [validation|passes]
#
# With `validation`, part 1 alone; with `passes`, everything from part 2 on. CI runs the two as
# separate jobs. The fixture is prepared the same way for both, so each sees what a whole run does.
#
# Uses `nextflow` from PATH (NEXTFLOW to override) and honours NXF_VER through the launcher.
# Works in STUB_OUT, a fresh temporary directory by default, kept for inspection.
# The validation runs go STUB_JOBS at a time, one per processor by default.

set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "${here}/../.." && pwd)
nextflow=${NEXTFLOW:-nextflow}
update=0
part=all
for arg in "$@"; do
    case "${arg}" in
        --update) update=1 ;;
        validation|passes) part=${arg} ;;
        *) echo "usage: tests/stub/run.sh [--update] [validation|passes]" >&2; exit 2 ;;
    esac
done

out=${STUB_OUT:-$(mktemp -d "${TMPDIR:-/tmp}/ghfc-ngs-stub.XXXXXX")}
rm -rf "${out}"
mkdir -p "${out}"
echo "stub runs in ${out}"

"${here}/make_fixture.sh" "${out}/fixture"
base="${out}/fixture/base.yml"
fixture="${out}/fixture"

fail=0

finish() {
    if (( fail )); then
        echo "stub runs FAILED - logs in ${out}"
        exit 1
    fi
    echo "stub runs passed"
    exit 0
}

# Whether the runs of part 1 are started: not with `passes`, where what part 1 leaves in the
# fixture is still prepared. Set again after part 1, for the refusals the passes make.
launching=1
[[ "${part}" == passes ]] && launching=0

# A params file: the fixture's base plus the given YAML lines
params() {
    local name=$1; shift
    { cat "${base}"; printf '%s\n' "$@"; } > "${out}/${name}.yml"
    echo "${out}/${name}.yml"
}

valid_scenario=(
    'cohort_name: "STUB"'
    'steps: ["alignment", "deepvariant_sample", "deepvariant_family", "annotation", "wombat", "wombat_cohort", "snvs_cohort", "wisecondorx", "extractor", "ancestry", "roh", "expansionhunter", "mei", "cnv_coverage", "cnv_panel", "svengers", "sampleqc", "genomeqc", "mito", "upd", "denovo", "freq"]'
    "ancestry_reference: \"${fixture}/refs/bundle\""
    'expansionhunter_catalog_name: "eh_stub"'
    'mei_label: "mei_stub"'
    'cnv_panel_version: "stub1"'
    'svengers_label: "svengers_stub"'
    'sampleqc_label: "sqc_stub"'
    'genomeqc_label: "gqc_stub"'
    'mito_label: "mt_stub"'
    "mito_annotation: \"${fixture}/refs/mito_annot\""
    'upd_label: "upd_stub"'
    'denovo_label: "dnm_stub"'
    "denovo_masks: \"${fixture}/refs/denovo_masks\""
    'denovo_wombat_config: "standard"'
    'freq_label: "freq_stub"'
    "cnv_panel_dir: \"${fixture}/refs/cnv_panel/v0\""
)

# --- 1. validation ------------------------------------------------------------------------

# The refusals, and the cluster-options runs after them, are independent of one another and
# publish nothing: they are launched STUB_JOBS at a time (one per processor by default, 8 at
# most), each in a launch directory of its own, and reported in the order they were given once
# all have ended. Nextflow starts on one core and its optimising compiler only takes more, which
# a run this short never earns back: it is left to its first tier here, so the runs scale.
jobs_max=${STUB_JOBS:-$(getconf _NPROCESSORS_ONLN 2> /dev/null || echo 2)}
(( jobs_max > 8 )) && jobs_max=8
(( jobs_max < 1 )) && jobs_max=1
short_run_jvm="${NXF_JVM_ARGS:-} -XX:TieredStopAtLevel=1"

# Waits for a free slot among the background runs
slot() {
    while (( $(jobs -rp | wc -l) >= jobs_max )); do sleep 0.2; done
}

# name | expected message | params file: the run is started, its exit status left in a file
refusal_names=()
refusal_messages=()
start_refusal() {
    local name=$1 message=$2 file=$3
    (( launching )) || return 0
    local dir="${out}/validation/${name}" log="${out}/validation_${name}.out"
    mkdir -p "${dir}"
    slot
    (
        status=0
        cd "${dir}" && NXF_JVM_ARGS="${short_run_jvm}" "${nextflow}" run "${root}/main.nf" -preview \
            -params-file "${file}" -c "${here}/ci.config" > "${log}" 2>&1 || status=$?
        echo "${status}" > "${out}/validation_${name}.status"
    ) &
    refusal_names+=("${name}")
    refusal_messages+=("${message}")
}

# name | expected message | params lines (replacing the valid scenario's)
expect_refusal() {
    local name=$1 message=$2; shift 2
    start_refusal "${name}" "${message}" "$(params "validation_${name}" "$@")"
}

# Every refusal started since the last report: waited for, then checked
refusals_report() {
    local i name message log status
    wait
    for (( i = 0; i < ${#refusal_names[@]}; i++ )); do
        name=${refusal_names[i]}; message=${refusal_messages[i]}
        log="${out}/validation_${name}.out"
        status=$(cat "${out}/validation_${name}.status" 2> /dev/null || echo unknown)
        if [[ "${status}" == 0 ]]; then
            echo "  FAIL  validation ${name}: the run was accepted"; fail=1
        elif [[ "${status}" == unknown ]]; then
            echo "  FAIL  validation ${name}: the run left no exit status (see ${log})"; fail=1
        elif ! grep -qF -- "${message}" "${log}"; then
            echo "  FAIL  validation ${name}: refused, but without '${message}' (see ${log})"; fail=1
        else
            echo "  ok    validation ${name}"
        fi
    done
    refusal_names=()
    refusal_messages=()
}

(( launching )) && echo "=== validation (${jobs_max} at a time)"
v=("${valid_scenario[@]}")
expect_refusal no_cohort_name "cohort_name parameter is required" "${v[1]}" "${v[2]}" "${v[3]}"
expect_refusal invalid_step "Invalid steps specified: bogus" "${v[0]}" 'steps: ["alignment", "bogus"]' "${v[2]}" "${v[3]}"
expect_refusal roh_without_tier "needs the reference bundle's roh/ tier" "${v[0]}" 'steps: ["roh"]' \
    "ancestry_reference: \"${fixture}/refs\"" "${v[3]}"
expect_refusal eh_bad_catalog_name "may only hold letters" "${v[0]}" 'steps: ["expansionhunter"]' "${v[2]}" \
    'expansionhunter_catalog_name: "eh/stub"'
expect_refusal mei_bad_label "mei_label 'mei/stub' may only hold" "${v[0]}" 'steps: ["mei"]' 'mei_label: "mei/stub"'
expect_refusal melt_step "the 'melt' step was replaced by the 'mei' step" "${v[0]}" 'steps: ["melt"]'
expect_refusal cnv_no_version "requires cnv_panel_version to be set" "${v[0]}" 'steps: ["cnv_panel"]'
expect_refusal cnv_v_version "is written without its v" "${v[0]}" 'steps: ["cnv_panel"]' 'cnv_panel_version: "v1"'
expect_refusal cnv_c_version "ends in c, which marks the corrected panel" "${v[0]}" 'steps: ["cnv_panel"]' \
    'cnv_panel_version: "2c"'
expect_refusal cnv_bad_gc_window "cnv_cov_gc_window '0' must be a whole number" "${v[0]}" 'steps: ["cnv_coverage"]' \
    'cnv_cov_gc_window: 0'
expect_refusal cnv_bad_panel_dir "panel.json does not exist" "${v[0]}" 'steps: ["cnv_coverage"]' \
    "cnv_panel_dir: \"${fixture}/refs\""
mkdir -p "${fixture}/data/cohorts/STUB/cnv_panel/v9"
echo '{}' > "${fixture}/data/cohorts/STUB/cnv_panel/v9/panel.json"
expect_refusal cnv_partial_panel "exists but is incomplete" "${v[0]}" 'steps: ["cnv_panel"]' 'cnv_panel_version: "9"'
mkdir -p "${fixture}/data/cohorts/STUB/cnv_panel/v8c"
echo '{}' > "${fixture}/data/cohorts/STUB/cnv_panel/v8c/panel.json"
expect_refusal cnv_partial_corrected_panel "cnv_panel/v8c exists but is incomplete" "${v[0]}" 'steps: ["cnv_panel"]' \
    'cnv_panel_version: "8"'
expect_refusal svengers_bad_label "svengers_label 'sv/stub' may only hold" "${v[0]}" 'steps: ["svengers"]' \
    'svengers_label: "sv/stub"'
expect_refusal svengers_bin "reads the 1000 bp depth bedgraphs, and bin is '500'" "${v[0]}" 'steps: ["svengers"]' \
    'svengers_label: "svengers_stub"' 'bin: 500'
expect_refusal svengers_no_cache "holds no 1000 bp reference track cache" "${v[0]}" 'steps: ["svengers"]' \
    'svengers_label: "svengers_stub"' "svengers_resources: \"${fixture}/refs\""
expect_refusal sampleqc_bad_label "sampleqc_label 'sqc/stub' may only hold" "${v[0]}" 'steps: ["sampleqc"]' \
    'sampleqc_label: "sqc/stub"'
expect_refusal sampleqc_bad_block "sampleqc_relate_block_size '1' must be a whole number of 2 or more" "${v[0]}" \
    'steps: ["sampleqc"]' 'sampleqc_label: "sqc_stub"' 'sampleqc_relate_block_size: 1'
expect_refusal sampleqc_no_sites "the 'sampleqc' step cannot find somalier_sites" "${v[0]}" 'steps: ["sampleqc"]' \
    'sampleqc_label: "sqc_stub"' "somalier_sites: \"${fixture}/refs/absent.vcf.gz\""
expect_refusal upd_bad_label "upd_label 'upd/stub' may only hold" "${v[0]}" 'steps: ["upd"]' 'upd_label: "upd/stub"'
expect_refusal upd_no_gnomad_index "with a .csi or .tbi index" "${v[0]}" 'steps: ["upd"]' \
    "gnomad_file: \"${fixture}/refs/ref.fa\""
expect_refusal genomeqc_bad_label "genomeqc_label 'gqc/stub' may only hold" "${v[0]}" 'steps: ["genomeqc"]' \
    'genomeqc_label: "gqc/stub"'
expect_refusal genomeqc_same_label "genomeqc_label and sampleqc_label are both 'sqc_stub'" "${v[0]}" \
    'steps: ["genomeqc"]' 'sampleqc_label: "sqc_stub"' 'genomeqc_label: "sqc_stub"'
expect_refusal genomeqc_no_sample_info "the 'genomeqc' step cannot find genomeqc_sample_info" "${v[0]}" \
    'steps: ["genomeqc"]' 'genomeqc_label: "gqc_stub"' "genomeqc_sample_info: \"${fixture}/refs/none.tsv\""
expect_refusal mito_bad_label "mito_label 'mt/stub' may only hold" "${v[0]}" 'steps: ["mito"]' \
    'mito_label: "mt/stub"'
expect_refusal mito_not_a_bundle "is not an annotation bundle" "${v[0]}" 'steps: ["mito"]' \
    'mito_label: "mt_stub"' "mito_annotation: \"${fixture}/refs/bundle\""
expect_refusal denovo_bad_label "denovo_label 'dnm/stub' may only hold" "${v[0]}" 'steps: ["denovo"]' \
    'denovo_label: "dnm/stub"' "denovo_masks: \"${fixture}/refs/denovo_masks\""
expect_refusal denovo_not_a_bundle "is not a mask bundle" "${v[0]}" 'steps: ["denovo"]' \
    'denovo_label: "dnm_stub"' "denovo_masks: \"${fixture}/refs/bundle\""
expect_refusal freq_bad_label "freq_label 'freq/stub' may only hold" "${v[0]}" 'steps: ["freq"]' \
    'freq_label: "freq/stub"'
expect_refusal freq_bad_snapshot "freq_snapshot 'a b' may only hold" "${v[0]}" 'steps: ["freq"]' \
    'freq_label: "freq_stub"' 'freq_snapshot: "a b"'
expect_refusal freq_exclude_missing "freq_exclude ${fixture}/refs/none.tsv: not found" "${v[0]}" 'steps: ["freq"]' \
    'freq_label: "freq_stub"' "freq_exclude: \"${fixture}/refs/none.tsv\""
printf 'family\tsample\treason\nFAM03\t.\t\n' > "${out}/freq_exclude_bad.tsv"
expect_refusal freq_exclude_no_reason "line 2: no reason" "${v[0]}" 'steps: ["freq"]' \
    'freq_label: "freq_stub"' "freq_exclude: \"${out}/freq_exclude_bad.tsv\""
expect_refusal annotation_bad_engine "annotation_engine is 'fast': it must be 'vep' or 'fastvep'" "${v[0]}" \
    'steps: ["annotation"]' 'annotation_engine: "fast"'
expect_refusal annotation_fastvep_missing "annotation_engine 'fastvep' requires fastvep_gff3" "${v[0]}" \
    'steps: ["annotation"]' 'annotation_engine: "fastvep"'
expect_refusal annotation_fastvep_absent "annotation_engine 'fastvep' cannot find fastvep_gff3" "${v[0]}" \
    'steps: ["annotation"]' 'annotation_engine: "fastvep"' \
    "fastvep_gff3: \"${fixture}/refs/fastvep/absent.gff3.gz\"" \
    "fastvep_transcript_cache: \"${fixture}/refs/fastvep/basic.cache\"" \
    "fastvep_fasta: \"${fixture}/refs/ref.fa\"" "fastvep_cache_dir: \"${fixture}/refs/fastvep/vep_cache\"" \
    "loftee_gtf: \"${fixture}/refs/fastvep/genes.gtf.gz\"" "loftee_resources: \"${fixture}/refs/fastvep/loftee\""
{ cat "${fixture}/data/cohorts/STUB/STUB.pedigree.tsv"; printf 'FAM02\tBC003\t0\t0\t1\t2\n'; } \
    > "${fixture}/conflict.pedigree.tsv"
expect_refusal pedigree_conflict "Pedigree file has two different rows for BC003" "${v[@]}" \
    "pedigree: \"${fixture}/conflict.pedigree.tsv\""
expect_refusal pedigree_conflicts_value "pedigree_conflicts is 'maybe': it must be one of hold, fail, overwrite" \
    "${v[@]}" 'pedigree_conflicts: "maybe"'
expect_refusal resources_typo "no process is called PYWOMBATT" "${v[@]}" 'resources: {PYWOMBATT: {cpus: 2}}'
expect_refusal exclude_nodes_space "invalid exclude_nodes: 'bad node' is not a node name" "${v[@]}" \
    'exclude_nodes: "maestro-1096,bad node"'
expect_refusal exclude_nodes_bare "invalid exclude_nodes: it was given with no value" "${v[@]}" 'exclude_nodes: true'
expect_refusal aligner_unknown "aligner is 'bwa': it must be one of bwa-mem2, minibwa" "${v[@]}" 'aligner: "bwa"'
# The fresh cohort has samples to align, and the stub refs hold no minibwa index
expect_refusal minibwa_no_index "aligner is minibwa but its index is missing" "${v[@]}" 'aligner: "minibwa"'

# deepvariant_haploid on a reference that is not GRCh38. The reference is one of the base keys,
# so this scenario's file has that line replaced rather than a second one added.
haploid_file=$(params validation_haploid_reference "${v[@]}")
sed "s#^ref: .*#ref: \"${fixture}/refs/small.fa\"#" "${haploid_file}" > "${haploid_file}.tmp" && mv "${haploid_file}.tmp" "${haploid_file}"
start_refusal haploid_reference "is not GRCh38 (chrX 5000, chrY 3000)" "${haploid_file}"

# --- cluster options ------------------------------------------------------------------------

# The clusterOptions every task is submitted with, under the slurm profile: a fake sbatch records
# the #SBATCH lines of the first task and refuses it, which ends the run there. Nothing is
# published, so the fixture is still untouched for the stub runs below.
mkdir -p "${out}/bin"
cat > "${out}/bin/sbatch" << 'SBATCH'
#!/usr/bin/env bash
for a in "$@"; do [[ -f "${a}" ]] && grep '^#SBATCH' "${a}" >> "${SBATCH_LOG:?}"; done
echo "sbatch: refused by the test" >&2
exit 1
SBATCH
chmod +x "${out}/bin/sbatch"

# name | the --exclude= expected, empty for none | params lines | nextflow arguments...
cluster_names=()
cluster_excludes=()
expect_cluster_options() {
    local name=$1 exclude=$2 line=$3; shift 3
    local file log="${out}/cluster_${name}.out" sbatch="${out}/cluster_${name}.sbatch"
    (( launching )) || return 0
    file=$(params "cluster_${name}" "${valid_scenario[@]}" "${line}")
    mkdir -p "${out}/cluster/${name}"
    slot
    (cd "${out}/cluster/${name}" && PATH="${out}/bin:${PATH}" SBATCH_LOG="${sbatch}" NXF_JVM_ARGS="${short_run_jvm}" \
        "${nextflow}" run "${root}/main.nf" -stub-run -profile slurm -params-file "${file}" \
        -c "${here}/slurm.config" "$@" > "${log}" 2>&1 || true) &
    cluster_names+=("${name}")
    cluster_excludes+=("${exclude}")
}

cluster_options_report() {
    local i name exclude log sbatch options
    wait
    for (( i = 0; i < ${#cluster_names[@]}; i++ )); do
        name=${cluster_names[i]}; exclude=${cluster_excludes[i]}
        log="${out}/cluster_${name}.out"; sbatch="${out}/cluster_${name}.sbatch"
        options=$(grep -h '^#SBATCH -p ' "${sbatch}" 2>/dev/null || true)
        if [[ -z "${options}" ]]; then
            echo "  FAIL  cluster options ${name}: no task reached sbatch (see ${log})"; fail=1
        elif [[ "${options}" != *" --comment=ghfc-ngs:data/STUB "* ]]; then
            echo "  FAIL  cluster options ${name}: no --comment=ghfc-ngs:data/STUB in: ${options}"; fail=1
        elif [[ -z "${exclude}" && "${options}" == *--exclude* ]]; then
            echo "  FAIL  cluster options ${name}: an --exclude with none asked for: ${options}"; fail=1
        elif [[ -n "${exclude}" && "${options}" != *" --exclude=${exclude} "* ]]; then
            echo "  FAIL  cluster options ${name}: no --exclude=${exclude} in: ${options}"; fail=1
        else
            echo "  ok    cluster options ${name}: ${options#\#SBATCH }"
        fi
    done
}

expect_cluster_options none "" ''
expect_cluster_options command_line "maestro-1096,maestro-1082" '' --exclude_nodes maestro-1096,maestro-1082
expect_cluster_options yaml_list "maestro-1096,maestro-1082" 'exclude_nodes: ["maestro-1096", "maestro-1082"]'

refusals_report
(( launching )) && echo "=== cluster options"
cluster_options_report
[[ "${part}" == validation ]] && finish
launching=1

# --- 2. and 3. stub runs ------------------------------------------------------------------

file=$(params stub "${valid_scenario[@]}")
mkdir -p "${out}/launch"

stub_pass() {
    local pass=$1 status=0
    local log="${out}/${pass}.out" trace="${out}/${pass}.trace.txt" tasks="${out}/${pass}.tasks.txt"
    echo "=== ${pass}"
    (cd "${out}/launch" && "${nextflow}" run "${root}/main.nf" -stub-run -params-file "${file}" \
        -c "${here}/ci.config" -with-trace "${trace}" > "${log}" 2>&1) || status=$?
    if (( status != 0 )); then
        echo "  FAIL  ${pass}: nextflow exited ${status}"; tail -n 30 "${log}" | sed 's/^/        /'
        fail=1; return
    fi
    # The trace's name column: PROCESS (tag), with the workflow prefix
    if [[ -f "${trace}" ]]; then
        awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
            { print $col["name"] "\t" $col["status"] }' "${trace}" | LC_ALL=C sort > "${out}/${pass}.status.txt"
    else
        : > "${out}/${pass}.status.txt"
    fi
    cut -f1 "${out}/${pass}.status.txt" > "${tasks}"
    if grep -qv $'\tCOMPLETED$' "${out}/${pass}.status.txt"; then
        echo "  FAIL  ${pass}: tasks did not complete:"
        grep -v $'\tCOMPLETED$' "${out}/${pass}.status.txt" | sed 's/^/        /'
        fail=1
    fi
    local expected="${here}/expected/${pass}.tasks.txt"
    if (( update )); then
        cp "${tasks}" "${expected}"
        echo "  updated ${expected#"${root}"/} ($(wc -l < "${tasks}" | tr -d ' ') tasks)"
    elif ! diff -u "${expected}" "${tasks}" > "${out}/${pass}.diff"; then
        echo "  FAIL  ${pass}: the tasks run differ from ${expected#"${root}"/}:"
        sed 's/^/        /' "${out}/${pass}.diff"
        echo "        If that is intended, run tests/stub/run.sh --update and commit the lists."
        fail=1
    else
        echo "  ok    ${pass}: $(wc -l < "${tasks}" | tr -d ' ') tasks, as expected"
    fi
}

stub_pass fresh

# chrX and chrY (lib/Karyotype.groovy): BC001's coverage is on disk and XY, so its record says
# haploid on both; BC002 and BC003 are decided on the coverage this run wrote, XX for both, which
# BC003's pedigree sex disagrees with. FAM01's joint call records what it was built from.
smp() { echo "${fixture}/data/samples/$1/0/BC00$1/deepvariant/BC00$1.ploidy.json"; }
if ! grep -q '"chrX"' "$(smp 1)" || ! grep -q '"chrY"' "$(smp 1)" || ! grep -q '"reason": "karyotype"' "$(smp 1)" ||
   ! grep -q '"stub": true' "$(smp 1)"; then
    echo "  FAIL  fresh: BC001's ploidy record is not haploid chrX, chrY by its karyotype (see $(smp 1))"; fail=1
elif grep -q '"chrX"' "$(smp 2)" || ! grep -q '"karyotype": "XX"' "$(smp 2)" || ! grep -q '"reason": "karyotype"' "$(smp 2)"; then
    echo "  FAIL  fresh: BC002's ploidy record is not diploid by its XX karyotype (see $(smp 2))"; fail=1
elif grep -q '"chrX"' "$(smp 3)" || ! grep -q '"reason": "pedigree male, coverage XX"' "$(smp 3)"; then
    echo "  FAIL  fresh: BC003's ploidy record is not diploid for its pedigree sex (see $(smp 3))"; fail=1
elif [[ "$(cat "${fixture}/data/families/1/0/FAM01/vcfs/FAM01.norm.ploidy.tsv" 2> /dev/null)" != \
        $'sample\thaploid_contigs\nBC001\tchrX,chrY\nBC002\t-\nBC003\t-' ]]; then
    echo "  FAIL  fresh: FAM01.norm.ploidy.tsv does not hold its members' haploid contigs"; fail=1
else
    echo "  ok    fresh: ploidy records of BC001 (haploid), BC002 and BC003 (diploid), and of FAM01's joint call"
fi

stub_pass rerun

# The called samples are held against their coverage: none is diploid where it says haploid,
# until BC001's record is taken away, which makes it a call from before the records. Planned only.
if ! grep -qF 'of the 4 done: 0 diploid where the coverage says haploid, 1 kept diploid by a doubt (1 pedigree sex disagrees), 0 with no coverage' "${out}/rerun.out"; then
    echo "  FAIL  rerun: the summary does not report the called samples' chrX and chrY (see ${out}/rerun.out)"; fail=1
fi
mv "$(smp 1)" "${out}/BC001.ploidy.json.kept"
(cd "${out}/launch" && "${nextflow}" run "${root}/main.nf" -preview -stub-run -params-file "${file}" \
    -c "${here}/ci.config" > "${out}/ploidyreport.out" 2>&1) || true
mv "${out}/BC001.ploidy.json.kept" "$(smp 1)"
if ! grep -qF 'of the 4 done: 1 diploid where the coverage says haploid' "${out}/ploidyreport.out" ||
   ! grep -qF 'diploid on chrX and chrY where their coverage now says haploid: BC001' "${out}/ploidyreport.out"; then
    echo "  FAIL  ploidyreport: BC001 without its record is not reported as diploid where its coverage says haploid (see ${out}/ploidyreport.out)"; fail=1
else
    echo "  ok    ploidyreport: a call with no record is reported where its coverage says haploid"
fi

# --- 3b. chrX and chrY called again for a sample that has its gVCF ---------------------------

# BC003 was called diploid: male in the pedigree, XX by the coverage the stub measured. Its
# coverage and its sample QC row now say XY, so it is diploid where its coverage says haploid,
# and with deepvariant_sex_recall its chrX and chrY are called again and spliced in. Only for
# it; its own files are not published over (a stub's are empty, and stay the same files).
# Run with the two DeepVariant steps alone, and the sample QC table put back afterwards: freq
# reads its karyotypes too, and would rebuild FAM01's share here and again when the table returns.
#
# BC001 goes with it as a call from before the records (its record put aside), with a gVCF that
# stands for one called from other reads than its CRAM holds: the splice refuses it, so it is
# called again as far as the splice and no further, keeps its files, and gets the refusal's
# record. The gVCF keeps its date: a newer one would have its freq mask made again later.
bc1="${fixture}/data/samples/1/0/BC001"
mv "$(smp 1)" "${out}/BC001.ploidy.json.kept"
cp -p "${bc1}/deepvariant/BC001.g.vcf.gz" "${out}/BC001.g.vcf.gz.kept"
printf 'STUB_REFUSE\n' > "${bc1}/deepvariant/BC001.g.vcf.gz"
touch -r "${out}/BC001.g.vcf.gz.kept" "${bc1}/deepvariant/BC001.g.vcf.gz"
bc3="${fixture}/data/samples/3/0/BC003"
qc_table="${fixture}/data/families/1/0/FAM01/qc/FAM01.sqc_stub.samples.tsv"
printf '{"sample": "BC003", "tag": "cov_b250q1", "chrX_ratio": 0.5, "chrY_ratio": 0.5}\n' > "${bc3}/coverage/BC003.cov_b250q1.json"
cp -p "${qc_table}" "${out}/kept.samples.tsv"
printf 'family_id\tsample\tkaryotype\tflags\nFAM01\tBC001\tXY\t.\nFAM01\tBC002\tXX\t.\nFAM01\tBC003\tXY\t.\n' > "${qc_table}"
gvcf_before=$(ls -i "${bc3}/deepvariant/BC003.g.vcf.gz" | awk '{ print $1 }')
stub_file=${file}
file=$(params stub_sexrecall "${valid_scenario[0]}" 'steps: ["deepvariant_sample", "deepvariant_family"]' \
    "${valid_scenario[@]:2}" 'deepvariant_sex_recall: true')
stub_pass sexrecall
for task in 'DEEPVARIANT_SEX_RECALL:MAKE_EXAMPLES_SEX (BC003)' 'DEEPVARIANT_SEX_RECALL:CALL_VARIANTS_SEX (BC003)' \
            'DEEPVARIANT_SEX_RECALL:POSTPROCESS_VARIANTS_SEX (BC003)' 'DEEPVARIANT_SEX_RECALL:DEEPVARIANT_SEX_SPLICE (BC003)' \
            'DEEPVARIANT_SEX_RECALL:DEEPVARIANT_SEX_PROMOTE (BC003)' 'DEEPVARIANT_SEX_RECALL:VCF2BEDGRAPH_VAF_SEX (BC003)'; do
    if ! grep -qxF -- "${task}" "${out}/sexrecall.tasks.txt"; then
        echo "  FAIL  sexrecall: ${task} was not run"; fail=1
    fi
done
if grep -E '_SEX \(BC00[245]\)|DEEPVARIANT_SAMPLE:|GLNEXUS|VEP_ANNOTATION|PYWOMBAT' "${out}/sexrecall.tasks.txt"; then
    echo "  FAIL  sexrecall: another sample was called again, or a whole call, a joint call or an annotation ran"; fail=1
fi
# BC001, refused: called as far as the splice, nothing put in place, the others not held back
if ! grep -qxF 'DEEPVARIANT_SEX_RECALL:DEEPVARIANT_SEX_SPLICE (BC001)' "${out}/sexrecall.tasks.txt" ||
   grep -E 'DEEPVARIANT_SEX_PROMOTE \(BC001\)|VCF2BEDGRAPH_VAF_SEX \(BC001\)' "${out}/sexrecall.tasks.txt"; then
    echo "  FAIL  sexrecall: BC001's refused re-call was not spliced, or was put in place"; fail=1
elif ! grep -q '"refused"' "${bc1}/deepvariant/BC001.sexrecall.refused.json" 2> /dev/null || [[ -e "$(smp 1)" ]] ||
     ! grep -q STUB_REFUSE "${bc1}/deepvariant/BC001.g.vcf.gz"; then
    echo "  FAIL  sexrecall: BC001 has no refusal record, or a ploidy record, or another gVCF"; fail=1
elif ! grep -qF 'chrX and chrY of BC001 are left as they are: the new call is not the old one made again' "${out}/sexrecall.out"; then
    echo "  FAIL  sexrecall: the run does not say BC001 was refused (see ${out}/sexrecall.out)"; fail=1
else
    echo "  ok    sexrecall: BC001, whose new call is not its old one, is left as it is with a record, and the run goes on"
fi
if ! grep -q '"chrX"' "${bc3}/deepvariant/BC003.ploidy.json" || ! grep -q '"made_by": "sex_recall"' "${bc3}/deepvariant/BC003.ploidy.json"; then
    echo "  FAIL  sexrecall: BC003's record does not say haploid by a sex re-call"; fail=1
elif [[ "$(ls -i "${bc3}/deepvariant/BC003.g.vcf.gz" | awk '{ print $1 }')" != "${gvcf_before}" ]] ||
     compgen -G "${bc3}/deepvariant/*.sexrecall.*vcf.gz*" > /dev/null; then
    echo "  FAIL  sexrecall: the regional call was published over, or beside, BC003's own files"; fail=1
else
    echo "  ok    sexrecall: BC003's chrX and chrY called again, its record written, its own files not published over"
fi

# Planned again with BC001 as the refusal left it: it is not called a second time, and counted
# as refused. Then BC001 is put back as it was, record and gVCF.
(cd "${out}/launch" && "${nextflow}" run "${root}/main.nf" -preview -stub-run -params-file "${file}" \
    -c "${here}/ci.config" > "${out}/sexrefused.out" 2>&1) || true
if grep -qF 'Calling chrX and chrY again' "${out}/sexrefused.out" ||
   ! grep -qF 'not for 1 refused by an earlier re-call' "${out}/sexrefused.out" ||
   ! grep -qE '1 individuals are not called again on chrX and chrY: an earlier run refused them.* BC001' "${out}/sexrefused.out"; then
    echo "  FAIL  sexrefused: a refused sample is planned again, or not reported (see ${out}/sexrefused.out)"; fail=1
else
    echo "  ok    sexrefused: a refused sample is not called again, and is reported"
fi
rm -f "${bc1}/deepvariant/BC001.sexrecall.refused.json"
cp -p "${out}/BC001.g.vcf.gz.kept" "${bc1}/deepvariant/BC001.g.vcf.gz"
mv "${out}/BC001.ploidy.json.kept" "$(smp 1)"

# Planned again: nothing more to call, and FAM01's joint call is reported as built before
# BC003's re-call. With the clean flag, FAM01 is what would be deleted (a rehearsal deletes nothing).
(cd "${out}/launch" && "${nextflow}" run "${root}/main.nf" -preview -stub-run -params-file "${file}" \
    -c "${here}/ci.config" > "${out}/ploidystale.out" 2>&1) || true
clean_file=$(params stub_ploidyclean "${valid_scenario[0]}" 'steps: ["deepvariant_sample", "deepvariant_family", "annotation", "wombat"]' \
    "${valid_scenario[@]:2}" 'deepvariant_sex_recall: true' 'clean_ploidy_stale_families: true')
(cd "${out}/launch" && "${nextflow}" run "${root}/main.nf" -preview -stub-run -params-file "${clean_file}" \
    -c "${here}/ci.config" > "${out}/ploidyclean.out" 2>&1) || true
file=${stub_file}
cp -p "${out}/kept.samples.tsv" "${qc_table}"
if grep -qF 'chrX and chrY called again for' "${out}/ploidystale.out"; then
    echo "  FAIL  ploidystale: BC003 is planned to be called again a second time (see ${out}/ploidystale.out)"; fail=1
elif ! grep -qF 'PLOIDY-STALE FAMILY OUTPUTS: 1 family has' "${out}/ploidystale.out" ||
     ! grep -qF 'FAM01: BC003: diploid -> chrX,chrY' "${out}/ploidystale.out"; then
    echo "  FAIL  ploidystale: FAM01 is not reported as built before BC003's re-call (see ${out}/ploidystale.out)"; fail=1
elif ! grep -qF 'Family FAM01: would delete the outputs of a joint call made before chrX and chrY were called again' "${out}/ploidyclean.out" ||
     ! [[ -e "${fixture}/data/families/1/0/FAM01/vcfs/FAM01.norm.bcf" ]]; then
    echo "  FAIL  ploidyclean: the clean does not rehearse FAM01's deletion, or deleted it (see ${out}/ploidyclean.out)"; fail=1
else
    echo "  ok    ploidystale: FAM01 reported, nothing called twice, and the clean rehearsed for it alone"
fi

# --- 4. a family added to a cohort that is done -------------------------------------------

data="${fixture}/data"
printf '%s\t%s\t%s\t%s\t%s\t%s\n' FAM03 BC005 0 0 2 1 >> "${data}/cohorts/STUB/STUB.pedigree.tsv"
touch "${data}/fastq/RUN_X_PRJ001_X_BC005_L001_FC01.dual.R1.fastq.gz" \
      "${data}/fastq/RUN_X_PRJ001_X_BC005_L001_FC01.dual.R2.fastq.gz"
# This pass also takes a snapshot of the version it ends on (v2), which pruning then keeps
stub_file=${file}
file=$(params stub_snapshot "${valid_scenario[@]}" 'freq_snapshot: "snap1"')
stub_pass addfamily
file=${stub_file}
snap="${data}/cohorts/STUB/freq/freq_stub/snapshots/snap1"
if [[ "$(cat "${snap}/version" 2> /dev/null)" != "v2" ]] || ! grep -q '"version": 2' "${snap}/snapshot.json" 2> /dev/null \
        || [[ $(find "${snap}/wombat" -name '*.tsv' 2> /dev/null | wc -l) -ne 2 ]]; then
    echo "  FAIL  addfamily: snapshot snap1 is not v2 with its two Wombat tables"; fail=1
else
    echo "  ok    addfamily: snapshot snap1 of v2, with its two Wombat tables"
fi
expect_refusal freq_snapshot_exists "freq_snapshot 'snap1' exists" "${valid_scenario[@]}" 'freq_snapshot: "snap1"'
refusals_report

# The golden list holds these too, but it is regenerated by --update: this is the behaviour the
# pass is for, so a list regenerated without it still fails
for merge in 'SNVS_COHORT:SNVS_COHORT_MERGE (STUB)' \
             'WOMBAT_COHORT:MERGE_WOMBAT (STUB-standard-results)' \
             'WOMBAT_COHORT:MERGE_WOMBAT (STUB-mnv-results)' \
             'WISECONDORX:MERGE_COHORT_ABERRATIONS (STUB)' \
             'ANCESTRY:ANCESTRY_COHORT_MERGE (STUB-pcs)' \
             'ROH:ROH_COHORT_MERGE (STUB)' \
             'EXPANSIONHUNTER:EXPANSIONHUNTER_COHORT (STUB)' \
             'MEI:MEI_COHORT (STUB)' \
             'CNV_COVERAGE:CNV_COVERAGE_FIT (STUB)' \
             'SAMPLEQC:SAMPLEQC_COHORT (STUB)' \
             'SAMPLEQC:SAMPLEQC_FAMILY (FAM03)' \
             'UPD:UPD_COHORT (STUB)' \
             'UPD:UPD_FAMILY (FAM03)' \
             'DEEPVARIANT_FAMILY:GLNEXUS_FAMILY (FAM03)'; do
    if ! grep -qxF -- "${merge}" "${out}/addfamily.tasks.txt"; then
        echo "  FAIL  addfamily: ${merge} was not run"; fail=1
    fi
done

# --- 5. a family's pedigree edited, its members unchanged ---------------------------------

awk -F '\t' -v OFS='\t' '$2 == "BC003" { $3 = "0" } { print }' "${data}/cohorts/STUB/STUB.pedigree.tsv" \
    > "${out}/edited.pedigree.tsv"
mv "${out}/edited.pedigree.tsv" "${data}/cohorts/STUB/STUB.pedigree.tsv"
stub_pass editpedigree

# Exactly the edited family and the cohort, as above regenerated lists do not prove it
for task in 'SAMPLEQC:SAMPLEQC_FAMILY (FAM01)' 'SAMPLEQC:SAMPLEQC_COHORT (STUB)' \
            'UPD:UPD_FAMILY (FAM01)' 'UPD:UPD_COHORT (STUB)' \
            'EXPANSIONHUNTER:EXPANSIONHUNTER_FAMILY (FAM01)' 'EXPANSIONHUNTER:EXPANSIONHUNTER_COHORT (STUB)' \
            'ROH:ROH_CALL (FAM01)' 'ROH:ROH_COHORT_MERGE (STUB)' 'MEI:MEI_FAMILY (FAM01)' \
            'MEI:MEI_COHORT (STUB)'; do
    if ! grep -qxF -- "${task}" "${out}/editpedigree.tasks.txt"; then
        echo "  FAIL  editpedigree: ${task} was not run"; fail=1
    fi
done
if grep -E 'SAMPLEQC_FAMILY \(FAM0[23]\)|UPD_FAMILY \(FAM0[23]\)|SOMALIER_EXTRACT|EXPANSIONHUNTER_FAMILY \(FAM0[23]\)|EXPANSIONHUNTER_CALL' \
        "${out}/editpedigree.tasks.txt"; then
    echo "  FAIL  editpedigree: the unedited families, the extracts or the calls were redone"; fail=1
fi
# roh and mei read who the parents are, the CNV coverage fit the sex: a parent edit leaves the
# fit and the MEI calls alone (the MEI cohort files, which carry each child's transmission,
# are rebuilt with the family)
if grep -E 'ROH_CALL \(FAM0[23]\)|MEI_FAMILY \(FAM0[23]\)|MEI_CALL|CNV_COVERAGE_FIT' "${out}/editpedigree.tasks.txt"; then
    echo "  FAIL  editpedigree: the ROH or MEI files of an unedited family, the MEI calls or the CNV fit were redone"; fail=1
fi

# --- 6. dummy members added to a family -----------------------------------------------------

# FAM02's singleton gets dummy parents, and its dummy mother dummy parents of her own: rows with
# no data anywhere. Were any taken for a sample, the run would stop on it as one with no input.
awk -F '\t' -v OFS='\t' '$2 == "BC004" { $3 = "DUMMY_BC004_F"; $4 = "DUMMY_BC004_M" } { print }' \
    "${data}/cohorts/STUB/STUB.pedigree.tsv" > "${out}/dummies.pedigree.tsv"
printf '%s\t%s\t%s\t%s\t%s\t%s\n' \
    FAM02 DUMMY_BC004_F 0 0 1 0 \
    FAM02 DUMMY_BC004_M DUMMY_BC004_MF DUMMY_BC004_MM 2 0 \
    FAM02 DUMMY_BC004_MF 0 0 1 0 \
    FAM02 DUMMY_BC004_MM 0 0 2 0 \
    >> "${out}/dummies.pedigree.tsv"
mv "${out}/dummies.pedigree.tsv" "${data}/cohorts/STUB/STUB.pedigree.tsv"
stub_pass adddummy

# FAM02's pedigree-reading tables and the cohort's are redone, and nothing is done for a dummy
for task in 'SAMPLEQC:SAMPLEQC_FAMILY (FAM02)' 'SAMPLEQC:SAMPLEQC_COHORT (STUB)' \
            'UPD:UPD_FAMILY (FAM02)' 'UPD:UPD_COHORT (STUB)' \
            'EXPANSIONHUNTER:EXPANSIONHUNTER_FAMILY (FAM02)' \
            'ROH:ROH_CALL (FAM02)' 'MEI:MEI_FAMILY (FAM02)'; do
    if ! grep -qxF -- "${task}" "${out}/adddummy.tasks.txt"; then
        echo "  FAIL  adddummy: ${task} was not run"; fail=1
    fi
done
if grep -E 'DUMMY_|SAMPLEQC_FAMILY \(FAM0[13]\)|UPD_FAMILY \(FAM0[13]\)|SOMALIER_EXTRACT|EXPANSIONHUNTER_CALL' "${out}/adddummy.tasks.txt"; then
    echo "  FAIL  adddummy: a task for a dummy, an unedited family, an extract or a call"; fail=1
fi
if ! grep -qF 'Pedigree has 4 dummy member(s)' "${out}/adddummy.out"; then
    echo "  FAIL  adddummy: the plan does not report the 4 dummies"; fail=1
fi

# Four passes have made a frequency version each: the run that made v4 left the pointer on it,
# kept v3 (the previous one) and v2 (snapshot snap1), deleted v1, and joined the cohort Wombat
# tables with v4
freq_dir="${data}/cohorts/STUB/freq/freq_stub"
versions=$(cd "${freq_dir}" && find . -maxdepth 1 -name 'v*' -type d | sed 's|^\./||' | sort | tr '\n' ' ')
if [[ "$(cat "${freq_dir}/current" 2> /dev/null)" != "v4" || "${versions}" != "v2 v3 v4 " ]]; then
    echo "  FAIL  adddummy: frequency versions: current $(cat "${freq_dir}/current" 2> /dev/null), on disk ${versions}"; fail=1
elif grep -L '"version": 4' "${freq_dir}"/wombat/*.json | grep -q .; then
    echo "  FAIL  adddummy: a cohort Wombat table was not joined with v4"; fail=1
else
    echo "  ok    adddummy: frequency versions v2 (snapshot), v3 and v4, current v4, Wombat tables joined with v4"
fi

# --- 7. a phenotype edited ------------------------------------------------------------------

awk -F '\t' -v OFS='\t' '$2 == "BC004" { $6 = "1" } { print }' "${data}/cohorts/STUB/STUB.pedigree.tsv" \
    > "${out}/phenotype.pedigree.tsv"
mv "${out}/phenotype.pedigree.tsv" "${data}/cohorts/STUB/STUB.pedigree.tsv"
stub_pass editphenotype

# FAM02's pedigree file is written again, and nothing but that and the extractor runs
if ! grep -qxF 'DEEPVARIANT_FAMILY:FAMILIAL_PEDIGREE (FAM02)' "${out}/editphenotype.tasks.txt"; then
    echo "  FAIL  editphenotype: FAM02's pedigree file was not written again"; fail=1
fi
if grep -vE '^EXTRACTOR:|^DEEPVARIANT_FAMILY:FAMILIAL_PEDIGREE \(FAM02\)$' "${out}/editphenotype.tasks.txt"; then
    echo "  FAIL  editphenotype: a phenotype edit redid more than the family's pedigree file"; fail=1
fi

# --- 7a. a sex edited, planned only ---------------------------------------------------------

# The other half of pass 5: the CNV coverage fit holds each sample's pedigree sex, and roh and
# mei do not read it. Planned with -preview on FAM03's sex edited, then the pedigree put back.
cp -p "${data}/cohorts/STUB/STUB.pedigree.tsv" "${out}/kept.pedigree.tsv"
awk -F '\t' -v OFS='\t' '$2 == "BC005" { $5 = "1" } { print }' "${out}/kept.pedigree.tsv" \
    > "${data}/cohorts/STUB/STUB.pedigree.tsv"
(cd "${out}/launch" && "${nextflow}" run "${root}/main.nf" -preview -stub-run -params-file "${file}" \
    -c "${here}/ci.config" > "${out}/editsex.out" 2>&1) || true
cp -p "${out}/kept.pedigree.tsv" "${data}/cohorts/STUB/STUB.pedigree.tsv"
if ! grep -qF 'cohort fit: Yes (changed inputs)' "${out}/editsex.out"; then
    echo "  FAIL  editsex: the CNV coverage fit is not planned again for an edited sex (see ${out}/editsex.out)"; fail=1
elif ! grep -qF 'ROH: 3 families done and 0 to do' "${out}/editsex.out" ||
     ! grep -qF '0 families to joint-call' "${out}/editsex.out"; then
    echo "  FAIL  editsex: roh or mei is planned again for an edited sex (see ${out}/editsex.out)"; fail=1
else
    echo "  ok    editsex: the CNV coverage fit is planned again, roh and mei are not"
fi

# --- 7b. the fastVEP engine -----------------------------------------------------------------

# Annotation under a new vep_config_name, with fastVEP and loftee: every family is annotated
# again by FASTVEP_LOFTEE (no VEP_ANNOTATION), and Wombat runs on the new files
stub_file=${file}
file=$(params fastvep "${valid_scenario[0]}" 'steps: ["annotation", "wombat"]' \
    'vep_config_name: "fastvep_stub"' 'annotation_engine: "fastvep"' \
    "fastvep_gff3: \"${fixture}/refs/fastvep/basic.gff3.gz\"" \
    "fastvep_transcript_cache: \"${fixture}/refs/fastvep/basic.cache\"" \
    "fastvep_fasta: \"${fixture}/refs/ref.fa\"" "fastvep_cache_dir: \"${fixture}/refs/fastvep/vep_cache\"" \
    "loftee_gtf: \"${fixture}/refs/fastvep/genes.gtf.gz\"" "loftee_resources: \"${fixture}/refs/fastvep/loftee\"")
stub_pass fastvep
file=${stub_file}

if grep -q 'VEP_ANNOTATION' "${out}/fastvep.tasks.txt"; then
    echo "  FAIL  fastvep: VEP_ANNOTATION ran with annotation_engine: fastvep"; fail=1
fi
for fam in FAM01 FAM02 FAM03; do
    if ! grep -qxF "ANNOTATION:FASTVEP_LOFTEE (${fam})" "${out}/fastvep.tasks.txt"; then
        echo "  FAIL  fastvep: ${fam} was not annotated by FASTVEP_LOFTEE"; fail=1
    fi
done

# --- 7b'. a labelled rare/common split ---------------------------------------------------

# gnomad_split_label: every family is split, annotated and filtered again under the label's
# names, the cohort merges with them; the unlabelled files the passes before left stay as they are
fam1_vcfs="${data}/families/1/0/FAM01/vcfs"
touch -t 202001010000 "${fam1_vcfs}/FAM01.rare.vcf.gz"
stub_file=${file}
file=$(params splitlabel "${valid_scenario[0]}" 'steps: ["annotation", "wombat", "wombat_cohort", "snvs_cohort"]' \
    'gnomad_split_label: "lab1"')
stub_pass splitlabel
file=${stub_file}
for fam in FAM01 FAM02 FAM03; do
    if ! grep -qxF "ANNOTATION:GNOMAD_FREQ_FILTER (${fam})" "${out}/splitlabel.tasks.txt"; then
        echo "  FAIL  splitlabel: ${fam} was not split again under the label"; fail=1
    fi
done
missing_labelled=()
for f in "${fam1_vcfs}/FAM01.rare.lab1.vcf.gz" "${fam1_vcfs}/FAM01.common.lab1.bcf" \
         "${fam1_vcfs}/FAM01.common_gt.lab1.bcf" "${fam1_vcfs}/FAM01.rare.lab1.vep_stub.annotated.bcf" \
         "${data}/families/1/0/FAM01/wombat/FAM01.rare.lab1.vep_stub.annotated.parquet" \
         "${data}/families/1/0/FAM01/wombat/FAM01.rare.lab1.vep_stub.annotated.standard.tsv" \
         "${data}/cohorts/STUB/vcfs/STUB.common_gt.lab1.bcf" \
         "${data}/cohorts/STUB/wombat/STUB.rare.lab1.vep_stub.annotated.standard.results.tsv"; do
    [[ -e "${f}" ]] || missing_labelled+=("${f#"${data}"/}")
done
if (( ${#missing_labelled[@]} )); then
    echo "  FAIL  splitlabel: labelled outputs missing: ${missing_labelled[*]}"; fail=1
elif [[ -n "$(find "${fam1_vcfs}/FAM01.rare.vcf.gz" -newermt 2020-01-02)" ]]; then
    echo "  FAIL  splitlabel: the unlabelled FAM01.rare.vcf.gz was written again"; fail=1
else
    echo "  ok    splitlabel: labelled files beside the unlabelled ones, which are left alone"
fi

# A label bound to another split in families/annotation_splits.tsv is refused
splits="${data}/families/annotation_splits.tsv"
printf 'label\tfield\tthreshold\tgnomad_file\trecorded\tcohort\nlab1\tAF\t0.05\t.\t2026-01-01\tOTHER\n' > "${splits}"
mkdir -p "${out}/splitrefused"
if (cd "${out}/splitrefused" && NXF_JVM_ARGS="${short_run_jvm}" "${nextflow}" run "${root}/main.nf" -preview \
        -params-file "${out}/splitlabel.yml" -c "${here}/ci.config" > "${out}/splitrefused.out" 2>&1); then
    echo "  FAIL  splitrefused: a label recorded for another threshold was accepted"; fail=1
elif ! grep -qF "gnomad_split_label 'lab1' was made with AF < 0.05" "${out}/splitrefused.out"; then
    echo "  FAIL  splitrefused: refused, but without naming the recorded split (see ${out}/splitrefused.out)"; fail=1
else
    echo "  ok    splitrefused: a label recorded for another threshold is refused"
fi
rm -f "${splits}"

# --- 7c. samples left out of the frequencies by hand ----------------------------------------

# FAM03 as a family and FAM01's BC003 as a sample: FAM03 leaves the counts (no member is left),
# FAM01's share is rebuilt without BC003, and the new version lists both in excluded.tsv. Both
# stay in the cohort: the later passes keep the list, and no other step reruns (but the extractor).
printf 'family\tsample\treason\nFAM03\t.\tstub family left out\n.\tBC003\tstub sample left out\n' \
    > "${out}/freq_exclude.tsv"
file=$(params freqexclude "${valid_scenario[@]}" "freq_exclude: \"${out}/freq_exclude.tsv\"")
stub_pass freqexclude

if ! grep -qF 'Left out of the cohort frequencies by freq_exclude: 2 samples of 2 families' "${out}/freqexclude.out"; then
    echo "  FAIL  freqexclude: the plan does not report the 2 samples left out by hand"; fail=1
fi
if grep -vE '^(FREQ|EXTRACTOR):' "${out}/freqexclude.tasks.txt"; then
    echo "  FAIL  freqexclude: a step other than freq (and the extractor, which every pass runs) ran"; fail=1
fi
current_dir="${freq_dir}/$(cat "${freq_dir}/current" 2> /dev/null)"
if ! grep -qxF $'FAM01\tBC003\tmanual: stub sample left out' "${current_dir}/excluded.tsv" 2> /dev/null \
        || ! grep -qxF $'FAM03\tBC005\tmanual: stub family left out' "${current_dir}/excluded.tsv" \
        || grep -q $'^FAM03\t' "${current_dir}/manifest.tsv"; then
    echo "  FAIL  freqexclude: ${current_dir} does not leave out BC003 and FAM03, listed in excluded.tsv"; fail=1
else
    echo "  ok    freqexclude: BC003 and FAM03 left out of $(basename "${current_dir}"), listed in excluded.tsv"
fi

# --- 7d. a sample left out of mei for its chimeric library ---------------------------------

# BC003's share, from the table genomeqc wrote, above the threshold: it is not called again
# (its call is on disk) but left out of FAM01's joint call and of the cohort's files, which say so.
# The mei step alone, so that nothing else is planned on the tree the passes before left.
chim="${data}/samples/3/0/BC003/qc/genomeqc/BC003.gqc_stub.chimeric.tsv"
before_file=${file}
cp "${chim}" "${out}/BC003.chimeric.before.tsv"
printf 'sample\treads_mapped\tdiff_chrom_reads\tdiff_chrom_share\tsupplementary\tsupplementary_share\nBC003\t1000\t200\t0.200000\t9\t0.009000\n' > "${chim}"
fam01_mei="$(dirname "$(find "${data}/families" -name FAM01.pedigree.tsv)")/mei/megane/FAM01.mei_stub.inputs.tsv"
cohort_mei="${data}/cohorts/STUB/mei/megane/STUB.mei_stub.inputs.tsv"
file=$(params meichimeric "${valid_scenario[0]}" 'steps: ["mei"]' 'mei_label: "mei_stub"' 'genomeqc_label: "gqc_stub"' \
    'mei_max_diff_chrom_share: 0.1')
stub_pass meichimeric

if ! grep -qF '1 individuals have a chimeric share above mei_max_diff_chrom_share 0.1 and are left out of every MEI file, call or not: BC003 (0.200)' "${out}/meichimeric.out"; then
    echo "  FAIL  meichimeric: the plan does not report BC003 left out, with its share"; fail=1
fi
if ! grep -qxF $'#chimeric_excluded\tBC003' "${fam01_mei}" 2> /dev/null || ! grep -qxF 'BC003' "${cohort_mei}" 2> /dev/null; then
    echo "  FAIL  meichimeric: FAM01's and the cohort's MEI inputs.tsv do not name BC003"; fail=1
else
    echo "  ok    meichimeric: BC003 left out of FAM01's and the cohort's MEI files, and named in their inputs.tsv"
fi

# Without the threshold BC003 is back: the same two are redone, and name no one
cp "${out}/BC003.chimeric.before.tsv" "${chim}"
file=$(params meichimeric_back "${valid_scenario[0]}" 'steps: ["mei"]' 'mei_label: "mei_stub"' 'genomeqc_label: "gqc_stub"')
stub_pass meichimeric_back

if grep -q 'chimeric_excluded' "${fam01_mei}" || grep -qx 'BC003' "${cohort_mei}"; then
    echo "  FAIL  meichimeric_back: FAM01's or the cohort's MEI inputs.tsv still names BC003"; fail=1
else
    echo "  ok    meichimeric_back: BC003 back in FAM01's and the cohort's MEI files"
fi

# --- 7e. a cohort related in blocks ------------------------------------------------------------

# With blocks of 2, the cohort's sample QC relates each pair of blocks in its own task and
# gathers their pairs; its tables are taken away so that it is redone
rm -f "${data}/cohorts/STUB/qc/STUB.sqc_stub.samples.tsv"
file=$(params sampleqcblocks "${valid_scenario[0]}" 'steps: ["sampleqc"]' 'sampleqc_label: "sqc_stub"' \
    'sampleqc_relate_block_size: 2')
stub_pass sampleqcblocks

if ! grep -qF "Sample QC: the cohort's 5 samples are related in 3 blocks of up to 2, 3 block pairs" "${out}/sampleqcblocks.out"; then
    echo "  FAIL  sampleqcblocks: the run does not report 5 samples in 3 blocks"; fail=1
elif [[ "$(grep -c '^SAMPLEQC:SAMPLEQC_RELATE_BLOCK ' "${out}/sampleqcblocks.tasks.txt")" != 3 ]] || \
        ! grep -qxF 'SAMPLEQC:SAMPLEQC_COHORT (STUB)' "${out}/sampleqcblocks.tasks.txt"; then
    echo "  FAIL  sampleqcblocks: not 3 block pairs and the cohort tables"; fail=1
else
    echo "  ok    sampleqcblocks: 5 samples related in 3 block pairs, then the cohort tables"
fi

# The passes after run on the parameters of the one before
file=${before_file}

# --- 8. another cohort lists a family with other rows ---------------------------------------

# OTHER lists FAM01 with BC003's father, which STUB has removed (pass 5), and has run since STUB
# last did: FAM01's pedigree file holds OTHER's rows, and its joint call is being redone
mkdir -p "${data}/cohorts/OTHER" "${data}/cohorts/.trash"
printf '%s\t%s\t%s\t%s\t%s\t%s\n' \
    FAM01 BC001 0 0 1 1 \
    FAM01 BC002 0 0 2 1 \
    FAM01 BC003 BC001 BC002 1 2 \
    FAM03 BC005 0 0 2 2 \
    FAM99 BC004 0 0 2 2 \
    > "${data}/cohorts/OTHER/OTHER.pedigree.tsv"
# A hidden directory is not a cohort
printf 'FAM01\tBC003\tX\tY\t1\n' > "${data}/cohorts/.trash/.trash.pedigree.tsv"
fam01=$(dirname "$(find "${data}/families" -name FAM01.pedigree.tsv)")
grep -v $'^FAM0[23]\t' "${data}/cohorts/OTHER/OTHER.pedigree.tsv" > "${fam01}/FAM01.pedigree.tsv"
cp "${fam01}/FAM01.pedigree.tsv" "${out}/FAM01.pedigree.before.tsv"
rm -f "${fam01}/vcfs/FAM01.norm.bcf" "${fam01}/vcfs/FAM01.norm.bcf.csi" "${fam01}/qc/FAM01.sqc_stub.samples.tsv"
stub_pass conflict

if grep -E '\(FAM01' "${out}/conflict.tasks.txt" | grep -v '^EXTRACTOR:'; then
    echo "  FAIL  conflict: a family-level task ran for FAM01, which is held"; fail=1
fi
if ! cmp -s "${out}/FAM01.pedigree.before.tsv" "${fam01}/FAM01.pedigree.tsv"; then
    echo "  FAIL  conflict: FAM01's pedigree file was written again"; fail=1
fi
if ! grep -qF 'FAM01 differs from OTHER: BC003: father 0 -> BC001' "${out}/conflict.out"; then
    echo "  FAIL  conflict: the summary does not list FAM01 as held, with what differs"; fail=1
fi
if grep -qE 'FAM03 differs|differs from \.trash' "${out}/conflict.out"; then
    echo "  FAIL  conflict: a phenotype-only difference, or a hidden directory, was taken for a conflict"; fail=1
fi
if ! grep -qF 'FAM02 is FAM99 in OTHER (BC004)' "${out}/conflict.out"; then
    echo "  FAIL  conflict: FAM02's alias in OTHER is not reported"; fail=1
fi

# A real run, not a stub, so that the state file is written: the one step asked for has nothing
# to do but FAM01's joint call, which is held
file=$(params state "${valid_scenario[0]}" 'steps: ["deepvariant_family"]')
state="${data}/cohorts/STUB/.ghfc-ngs.state.json"
rm -f "${state}"
if ! (cd "${out}/launch" && "${nextflow}" run "${root}/main.nf" -params-file "${file}" \
        -c "${here}/ci.config" > "${out}/state.out" 2>&1); then
    echo "  FAIL  conflict: the real run failed (see ${out}/state.out)"; fail=1
elif ! python3 - "${state}" << 'PY'
import json, sys
state = json.load(open(sys.argv[1]))
run = state["last_run"]
assert run["status"] == "success", run["status"]
# The per-step record holds the one step asked for, under this run, and no other step
by_step = state["last_run_by_step"]
assert list(by_step) == ["deepvariant_family"], list(by_step)
for slot in ("last", "last_success"):
    entry = by_step["deepvariant_family"][slot]
    assert entry["run_id"] == run["run_id"] and entry["status"] == "success", entry
    assert entry["pedigree_sha256"] == run["pedigree"]["sha256"], entry
    assert entry["completion"] == run["completion"]["deepvariant_family"], entry
assert run["pedigree_conflicts"] == [
    {"family": "FAM01", "cohorts": ["OTHER"], "changes": {"OTHER": ["BC003: father 0 -> BC001"]}}
], run["pedigree_conflicts"]
# A held family is never stale; deepvariant_family was asked for, so the ploidy half was looked at
stale = run["stale_families"]
assert stale["pedigree"] == {"count": 0, "families": []}, stale
assert stale["ploidy"] is not None and "FAM01" not in stale["ploidy"]["families"], stale
PY
then
    echo "  FAIL  conflict: the state file does not record FAM01 as held, or its per-step record, or its stale families (${state})"; fail=1
else
    echo "  ok    conflict: FAM01 held and recorded in the state file, with the per-step record"
fi
cp "${state}" "${out}/state.before.json" 2> /dev/null || true

# --- 9. a project parameters file and a cohort one ------------------------------------------

# The project says what shapes samples/ and families/, the cohort what is its own. The launcher
# writes the effective file from the two (run_pipeline.sh --effective-params: no Nextflow, and
# the cluster's modules and limits made to do nothing), and a real run reads it. A cohort file
# that sets a key of the project's is refused before anything is planned. The project file also
# sets three keys that are a cohort's (the fixture's extractor list, and the scenario's panel
# version and frequency label): the run warns, goes on, and records where its parameters came from.
{
    cat "${base}"
    printf '%s\n' "${valid_scenario[@]:2}"
    printf '%s\n' 'wombat_acmg_ruleset: "acmg-svi-2024.1"'
    printf '%s\n' 'resources:' '  PYWOMBAT:' '    memory: 9.GB'
} > "${data}/data.params.yml"
printf 'module() { :; }\nulimit() { :; }\n' > "${out}/no_cluster.sh"
effective_of_stub() {
    GHFC_NGS_COHORTS="${data}/cohorts" GHFC_NGS_RUNS="${out}/runs" BASH_ENV="${out}/no_cluster.sh" \
        bash "${root}/run_pipeline.sh" STUB --effective-params 2> "${out}/projectfile.launcher.err" | tail -n 1
}
echo "=== projectfile"
printf '%s\n' 'cohort_name: "STUB"' 'steps: ["deepvariant_family"]' 'gnomad_filter_threshold: "0.01"' \
    'resources:' '  GLNEXUS_FAMILY: { cpus: 2 }' > "${data}/cohorts/STUB/STUB.params.yml"
effective=$(effective_of_stub) || true
mkdir -p "${out}/projectfile_refused"
if [[ ! -f "${effective}" ]]; then
    echo "  FAIL  projectfile: the launcher wrote no effective parameters file (see ${out}/projectfile.launcher.err)"; fail=1
elif (cd "${out}/projectfile_refused" && NXF_JVM_ARGS="${short_run_jvm}" "${nextflow}" run "${root}/main.nf" -preview \
        -params-file "${effective}" -c "${here}/ci.config" > "${out}/projectfile_refused.out" 2>&1); then
    echo "  FAIL  projectfile: a project key in the cohort file was accepted (see ${out}/projectfile_refused.out)"; fail=1
elif ! grep -qF "ERROR: STUB.params.yml sets gnomad_filter_threshold, which is the project's to say" "${out}/projectfile_refused.out"; then
    echo "  FAIL  projectfile: refused, but without naming the project key in the cohort file (see ${out}/projectfile_refused.out)"; fail=1
else
    echo "  ok    projectfile: a project key in the cohort file is refused"
fi

printf '%s\n' 'cohort_name: "STUB"' 'steps: ["deepvariant_family"]' \
    'resources:' '  GLNEXUS_FAMILY: { cpus: 2 }' > "${data}/cohorts/STUB/STUB.params.yml"
effective=$(effective_of_stub) || true
rm -f "${state}"
if [[ ! -f "${effective}" ]]; then
    echo "  FAIL  projectfile: the launcher wrote no effective parameters file (see ${out}/projectfile.launcher.err)"; fail=1
elif ! (cd "${out}/launch" && "${nextflow}" run "${root}/main.nf" -params-file "${effective}" \
        -c "${here}/ci.config" > "${out}/projectfile.out" 2>&1); then
    echo "  FAIL  projectfile: the run on the effective file failed (see ${out}/projectfile.out)"; fail=1
else
    if ! grep -qF "data.params.yml sets cnv_panel_version, extractor_tsvs_list, freq_label, which are a cohort's own" "${out}/projectfile.out"; then
        echo "  FAIL  projectfile: no warning for a cohort key in the project file"; fail=1
    else
        echo "  ok    projectfile: the run warns of a cohort key in the project file"
    fi
    if python3 - "${state}" "${effective}" "${data}" << 'PY'
import hashlib, json, sys
state, effective, data = sys.argv[1:4]
run = json.load(open(state))["last_run"]
sha = lambda path: hashlib.sha256(open(path, "rb").read()).hexdigest()
assert run["status"] == "success", run["status"]
assert run["params_file"] == {"path": effective, "sha256": sha(effective)}, run["params_file"]
project, cohort = data + "/data.params.yml", data + "/cohorts/STUB/STUB.params.yml"
assert run["params_sources"] == {
    "project": {"path": project, "sha256": sha(project)},
    "cohort": {"path": cohort, "sha256": sha(cohort)},
}, run["params_sources"]
assert run["wombat_acmg_ruleset"] == "acmg-svi-2024.1", run["wombat_acmg_ruleset"]
# The step the run asked for holds the checksum of each of the two files
entry = json.load(open(state))["last_run_by_step"]["deepvariant_family"]["last"]
assert entry["params_sources_sha256"] == {"project": sha(project), "cohort": sha(cohort)}, entry
PY
    then
        echo "  ok    projectfile: the run record names the effective file and its two sources"
    else
        echo "  FAIL  projectfile: the state file does not record the effective file and its sources (${state})"; fail=1
    fi
fi
# A run on one parameters file has no sources
if python3 -c 'import json, sys; sys.exit(0 if json.load(open(sys.argv[1]))["last_run"].get("params_sources", 0) is None else 1)' \
        "${out}/state.before.json" 2> /dev/null; then
    echo "  ok    projectfile: a run on one parameters file records no sources"
else
    echo "  FAIL  projectfile: the single-file run's record has params_sources set, or was not kept"; fail=1
fi
rm -f "${data}/data.params.yml" "${data}/cohorts/STUB/STUB.params.yml"

expect_refusal pedigree_conflicts_fail "another cohort lists with other rows, and pedigree_conflicts is fail" \
    "${valid_scenario[@]}" 'pedigree_conflicts: "fail"'
refusals_report

finish
