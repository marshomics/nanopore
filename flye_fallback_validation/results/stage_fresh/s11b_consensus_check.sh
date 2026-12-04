#!/bin/bash
#$ -N s11b_consensus_check
#$ -o /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/stdout/s11b_consensus_check.log
#$ -j y
#$ -cwd
#$ -l h_rt=200:0:0
#$ -l h_vmem=16G
#$ -pe parallel 8
#$ -m a
#$ -M james.marsh@tuebingen.mpg.de
#$ -hold_jid s11_combine
. ~/.bashrc
# one BLAS thread while activating (R CMD javareconf); README "Demux resources and conda activation"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 mamba activate /ebio/abt3_scratch/jmarsh/software/science/autocycler_env_test/env

PIPELINE_LOG=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/pipeline.log
STAGE_LOG=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/stdout/s11b_consensus_check.log
JOB_NAME=s11b_consensus_check
# SGE appends every run of a stage to the same -o file, so note where
# this run starts; log_warn_errors_from scans only the lines after it.
STAGE_LOG_START_LINE=$( { wc -l < "$STAGE_LOG"; } 2>/dev/null || echo 0 )
STAGE_FAIL_COUNT=0
log_event() {
    local level="$1"; shift
    local ts line
    ts="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    line="$(printf '%s [%s] %s %s' "$ts" "$level" "$JOB_NAME" "$*")"
    # Serialise the append. Dozens of s06 batch jobs write to this one
    # file concurrently, and appends are NOT atomic on NFS — without a
    # lock, lines get interleaved or silently dropped (which made
    # pipeline_status.sh report phantom "stalled" stages).
    if command -v flock >/dev/null 2>&1; then
        (
            flock -w 15 9 2>/dev/null || true
            printf '%s\n' "$line" >> "$PIPELINE_LOG"
        ) 9>>"$PIPELINE_LOG.lock"
    else
        printf '%s\n' "$line" >> "$PIPELINE_LOG"
    fi
    printf '%s\n' "$line" >&2
}
log_warn_errors_from() {
    local f="$1"
    [ -f "$f" ] || return 0
    # For the stage's own SGE log, skip the lines left by earlier runs
    # (STAGE_LOG_START_LINE, recorded at stage start); other files are
    # scanned in full. Reported line numbers stay absolute.
    local skip=0
    if [ "$f" = "$STAGE_LOG" ]; then skip="${STAGE_LOG_START_LINE:-0}"; fi
    skip="${skip//[!0-9]/}"; skip="${skip:-0}"
    # Only match definitive error markers. We drop Traceback because
    # Python-based assemblers (nextDenovo especially) emit tracebacks
    # during normal retry behaviour — real failures still surface as
    # non-zero return codes, which the per-command wrapper logs as WARN.
    # Negative filter excludes:
    #   - canu algorithm names containing "error" (errorRate, error
    #     detection, error adjustment, error threshold)
    #   - nextDenovo retry chatter (nextDenovo, cns_align, Re-write
    #     workdir, empty job, log.critical, .tmpfrunt, sgs_fofn,
    #     hifi_fofn, Delete task:)
    #   - plassembler INFO/WARNING noise about canu/unicycler/no plasmids
    #   - flye's abort lines when it assembled nothing (s14 logs that as
    #     INFO; other flye failures get their own WARN from s14 or s06)
    #   - our own log events ([SCAN], [WARN], etc.) to prevent
    #     feedback loops when stage stderr is captured into stage log
    tail -n +"$((skip + 1))" "$f" 2>/dev/null \
        | grep -nE '(ERROR:|Error:|FATAL:|Fatal:|FAIL:|panic:|Segmentation fault|core dumped|^Killed$)' \
        | awk -F: -v s="$skip" 'BEGIN { OFS = ":" } { $1 = $1 + s; print }' \
        | grep -viE '(error[_ ]?rate|error[_ ]detection|error[_ ]adjustment|error[_ ]threshold|fraction[_ ]error|error[_ ]correction|nextDenovo|cns_align|Re-write workdir|empty job|log\.critical|\.tmpfrunt|sgs_fofn|hifi_fofn|Delete task:|plassembler|Unicycler has failed|no plasmids|uncorrected reads|Canu failed to correct|pymp-|_remove_temp_dir|multiprocessing/util|Device or resource busy|No disjointigs were assembled|No contigs were assembled|No reads above minimum length threshold|ERROR: Pipeline aborted|\[(SCAN|WARN|OK|SKIP|START|DONE|FAIL|INFO|SUMMARY)\])' \
        | head -20 \
        | sed -E 's/\x1B\[[0-9;]*[mGK]//g' \
        | while IFS= read -r line; do
            log_event SCAN "$line"
        done
}
# samtools 0.1.x parses `sort -o out.bam -` as input=out.bam (in 0.1.x
# -o is a boolean meaning "write to stdout"), so it tries to READ the
# not-yet-existent output and dies with ENOENT, which in turn SIGPIPEs
# minimap2 (rc=141). Catch that here rather than emitting confusing
# "[bam_sort_core] fail to open file" errors.
check_samtools() {
    local envname="${1:-this}"
    if ! command -v samtools >/dev/null 2>&1; then
        log_event WARN "samtools not found on PATH in the '$envname' conda env"
        return 1
    fi
    local ver major
    ver=$(samtools --version 2>/dev/null | head -1 | awk '{print $2}')
    if [ -z "$ver" ]; then
        log_event WARN "samtools in '$envname' is pre-1.0 (no --version support). This pipeline needs samtools >= 1.10 — 0.1.x parses 'sort -o out.bam -' backwards. Fix with: mamba install -n $envname -c bioconda -c conda-forge 'samtools>=1.18'"
        return 1
    fi
    major=${ver%%.*}
    if ! [ "$major" -ge 1 ] 2>/dev/null; then
        log_event WARN "samtools $ver in '$envname' is too old; need >= 1.10. Fix with: mamba install -n $envname -c bioconda -c conda-forge 'samtools>=1.18'"
        return 1
    fi
    log_event OK "samtools $ver"
    return 0
}
on_exit() {
    local rc=$?
    if [ "$rc" -eq 0 ] && [ "$STAGE_FAIL_COUNT" -eq 0 ]; then
        log_event DONE "stage finished successfully"
    elif [ "$rc" -eq 0 ]; then
        log_event DONE "stage finished with $STAGE_FAIL_COUNT per-sample failures"
    else
        log_event FAIL "stage exited with code $rc"
    fi
}
trap on_exit EXIT
log_event START


MS=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/submit_scripts/_min_search.py
D=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search
mkdir -p "$D"
MM=$(command -v minimap2 || true)

# One phase of min_search.py: its events (lines "LEVEL<tab>message") go to pipeline.log as they come, its
# own errors to $D/engine.log. Returns the phase's exit status (call it in an if).
ms_phase() {  # phase [--search [--flye-fallback]]
    local rc lvl msg
    set +e
    python3 "$MS" "$1" --samples /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/submit_scripts/s11b_samples.tsv --autocycler /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler --search-dir /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search --consensus-dir /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus --threads 8 --fraction 0.5 --max-fraction 1.25 --min-completeness 90 --max-contamination 1 --min-gain 10 --tolerance 1 --shared-warn-bp 20000 --max-unitigs 100 --reads-dir /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/fastq_filtered --minimap2 "$MM" --autocycler-bin "$(command -v autocycler || echo autocycler)" "${@:2}" \
        2>> "$D/engine.log" | while IFS=$'\t' read -r lvl msg; do
            case "$lvl" in
                OK|SKIP|WARN) log_event "$lvl" "$msg" ;;
                *) if [ -n "$lvl$msg" ]; then log_event WARN "$lvl $msg"; fi ;;
            esac
        done
    rc=${PIPESTATUS[0]}
    set -e
    if [ $rc -ne 0 ]; then
        log_event WARN "consensus checks: min_search.py $1 failed (rc=$rc); see $D/engine.log"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
    return $rc
}

# CheckM2 in its own env on the FASTA files of one folder; back to the autocycler env afterwards.
run_checkm2() {  # input_dir output_dir what
    local n rc old_tmp="${TMPDIR:-}" ck_tmp=""
    n=$(ls "$1"/*.fasta 2>/dev/null | wc -l)
    [ "$n" -gt 0 ] || return 0
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 mamba activate /tmp/global2/jmarsh/code/conda_envs/checkm2
    export CHECKM2DB="/ebio/abt3_scratch/jmarsh/checkm2/db/CheckM2_database/uniref100.KO.1.dmnd"
    # python multiprocessing's temp dir off NFS (see s17_checkm2)
    [ -n "$ck_tmp" ] || ck_tmp="/tmp/checkm2.$$"
    mkdir -p "$ck_tmp" 2>/dev/null && export TMPDIR="$ck_tmp"
    rm -rf "$2"
    set +e
    checkm2 predict --threads 8 --input "$1" --output-directory "$2" \
        --force --extension fasta > "$2.log" 2>&1
    rc=$?
    set -e
    rm -rf "$ck_tmp" 2>/dev/null || true
    if [ -n "$old_tmp" ]; then export TMPDIR="$old_tmp"; else unset TMPDIR; fi
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 mamba activate /ebio/abt3_scratch/jmarsh/software/science/autocycler_env_test/env
    if [ $rc -ne 0 ] || [ ! -s "$2/quality_report.tsv" ]; then
        log_event WARN "consensus checks: CheckM2 failed on $n $3 (rc=$rc; $2.log); they have no CheckM2 value"
    else
        log_event OK "consensus checks: CheckM2 assessed $n $3"
    fi
}


# Flye in its env (conda_env_flye_meta) on all reads of the samples in $D/flye_plan.tsv (the samples for
# which no cluster minimum is acceptable); back to the autocycler env afterwards.
run_flye() {
    local rc
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 mamba activate /tmp/global2/jmarsh/code/conda_envs/nanopore
    ms_phase flye --search --flye-fallback
    rc=$?
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 mamba activate /ebio/abt3_scratch/jmarsh/software/science/autocycler_env_test/env
    return $rc
}

if ms_phase phase1 --search --flye-fallback; then
    run_checkm2 "$D/checkm2_consensus/input" "$D/checkm2_consensus/output" "consensus genomes"
    if ms_phase phase2 --search --flye-fallback; then
        run_checkm2 "$D/checkm2_candidates/input" "$D/checkm2_candidates/output" "candidates"
        # phase3 writes flye_plan.tsv when no minimum is acceptable for a sample; phase4 then decides on
        # the Flye assemblies and makes the checks (README "Consensus checks and the cluster minimum")
        if ms_phase phase3 --search --flye-fallback && [ -s "$D/flye_plan.tsv" ]; then
            if run_flye; then
                run_checkm2 "$D/checkm2_flye/input" "$D/checkm2_flye/output" "Flye assemblies"
            fi
            ms_phase phase4 --search --flye-fallback || true
        fi
    else
        ms_phase phase3 || true      # no search results to use: the checks only
    fi
fi

log_warn_errors_from "$STAGE_LOG"
