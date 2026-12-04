#!/bin/bash
#$ -N s12_collect
#$ -o /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/stdout/s12_collect.log
#$ -j y
#$ -cwd
#$ -l h_rt=200:0:0
#$ -l h_vmem=20G
#$ -pe parallel 1
#$ -m a
#$ -M james.marsh@tuebingen.mpg.de
#$ -hold_jid s11b_consensus_check
PIPELINE_LOG=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/pipeline.log
STAGE_LOG=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/stdout/s12_collect.log
JOB_NAME=s12_collect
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

mkdir -p /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus

check_consensus_size() {  # sample consensus.fasta genome_length autocycler_dir min_fraction [min_search_dir]
    local s=$1 fa=$2 gl=$3 ac=$4 frac=$5 msd=${6:-}
    local bp=0 nc=0 pct ma na mina pass all top="" id med k note=""
    [ -s "$fa" ] || return 0
    read -r bp nc < <(awk '/^>/ {n++; next} {gsub(/[ \t\r]/, ""); b += length($0)} END {print b + 0, n + 0}' "$fa") || true
    awk -v b="$bp" -v g="$gl" -v m="$frac" 'BEGIN {exit !(g > 0 && m > 0 && b < m * g)}' || return 0
    pct=$(awk -v b="$bp" -v g="$gl" 'BEGIN {printf "%.1f", 100 * b / g}')
    if [ ! -s "$ac/clustering/clustering.yaml" ]; then
        log_event WARN "$s: consensus is $bp bp in $nc contigs, $pct % of genome_length $gl; no Autocycler clustering summary in $ac/clustering. See README, Consensus smaller than the genome"
        return 0
    fi
    na=$(awk -F'\t' 'NR > 1 && !($5 in a) {a[$5] = 1; n++} END {print n + 0}' "$ac/clustering/clustering.tsv" 2>/dev/null || echo 0)
    ma=$(tr -d ' \t\r\n' 2>/dev/null < "$ac/clustering/pipeline_min_assemblies.txt" || true)
    case "$ma" in ''|*[!0-9]*) ma=automatic ;; esac
    if [ "$ma" = automatic ]; then
        # Autocycler 0.8: a quarter of the assemblies, rounded, at least 2 (1 for a single assembly)
        mina="$(awk -v a="$na" 'BEGIN {m = int((a + 2) / 4); if (m < 2) m = 2; if (a == 1) m = 1; print m}') (automatic, $na assemblies)"
    elif [ -n "$msd" ] && [ "$(tr -d ' \t\r\n' 2>/dev/null < "$msd/chosen_min_assemblies.txt" || true)" = "$ma" ]; then
        mina="$ma (chosen by s11b_consensus_check, $na assemblies)"
    else
        mina="$ma (autocycler_min_assemblies, $na assemblies)"
    fi
    if [ -n "$msd" ] && [ -s "$msd/candidates.tsv" ] && awk -F'\t' '$1 == "decision" && $2 == "keep" {f = 1} END {exit !f}' "$msd/decision.tsv" 2>/dev/null; then
        note="; s11b_consensus_check found no acceptable lower minimum ($msd/candidates.tsv)"
    fi
    pass=$(awk '/^pass_cluster_count:/ {print $2}' "$ac/clustering/clustering.yaml")
    all=$(awk '/^(pass|fail)_cluster_count:/ {t += $2} END {print t + 0}' "$ac/clustering/clustering.yaml")
    # the three failed clusters with the longest median contig, each with the number of assemblies it is in
    while read -r id med; do
        k=$(awk -F'\t' -v c="$((10#${id#cluster_}))" 'NR > 1 && $3 == c && !($5 in a) {a[$5] = 1; n++} END {print n + 0}' "$ac/clustering/clustering.tsv" 2>/dev/null || echo "?")
        top="$top${top:+, }$med bp in $k"
    done < <(for u in "$ac"/clustering/qc_fail/cluster_*/1_untrimmed.yaml; do
                 [ -s "$u" ] || continue
                 awk -v c="$(basename "$(dirname "$u")")" '/^untrimmed_cluster_median:/ {print c, $2}' "$u"
             done | sort -k2,2nr | head -n 3)
    log_event WARN "$s: consensus is $bp bp in $nc contigs, $pct % of genome_length $gl; Autocycler passed $pass of $all clusters with min_assemblies $mina; longest failed clusters (median length, assemblies): ${top:-none}$note. See README, Consensus smaller than the genome"
}


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0075_i4.fasta ]; then
    log_event SKIP "G0075_i4 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0075_i4/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/G0075_i4/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0075_i4.fasta
        log_event OK "G0075_i4 collected from $src"
    else
        log_event WARN "G0075_i4: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "G0075_i4" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0075_i4.fasta 2000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0075_i4 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/G0075_i4


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0174_i2.fasta ]; then
    log_event SKIP "G0174_i2 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0174_i2/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/G0174_i2/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0174_i2.fasta
        log_event OK "G0174_i2 collected from $src"
    else
        log_event WARN "G0174_i2: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "G0174_i2" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0174_i2.fasta 2000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0174_i2 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/G0174_i2


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/V356_i4.fasta ]; then
    log_event SKIP "V356_i4 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/V356_i4/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/V356_i4/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/V356_i4.fasta
        log_event OK "V356_i4 collected from $src"
    else
        log_event WARN "V356_i4: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "V356_i4" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/V356_i4.fasta 1800000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/V356_i4 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/V356_i4


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0416_i3.fasta ]; then
    log_event SKIP "G0416_i3 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0416_i3/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/G0416_i3/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0416_i3.fasta
        log_event OK "G0416_i3 collected from $src"
    else
        log_event WARN "G0416_i3: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "G0416_i3" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0416_i3.fasta 2000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0416_i3 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/G0416_i3


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0349_i1.fasta ]; then
    log_event SKIP "G0349_i1 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0349_i1/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/G0349_i1/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0349_i1.fasta
        log_event OK "G0349_i1 collected from $src"
    else
        log_event WARN "G0349_i1: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "G0349_i1" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0349_i1.fasta 2000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0349_i1 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/G0349_i1


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0354_i4.fasta ]; then
    log_event SKIP "G0354_i4 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0354_i4/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/G0354_i4/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0354_i4.fasta
        log_event OK "G0354_i4 collected from $src"
    else
        log_event WARN "G0354_i4: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "G0354_i4" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0354_i4.fasta 2000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0354_i4 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/G0354_i4


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0380_i2.fasta ]; then
    log_event SKIP "G0380_i2 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0380_i2/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/G0380_i2/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0380_i2.fasta
        log_event OK "G0380_i2 collected from $src"
    else
        log_event WARN "G0380_i2: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "G0380_i2" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0380_i2.fasta 2000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0380_i2 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/G0380_i2


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0391_i2.fasta ]; then
    log_event SKIP "G0391_i2 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0391_i2/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/G0391_i2/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0391_i2.fasta
        log_event OK "G0391_i2 collected from $src"
    else
        log_event WARN "G0391_i2: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "G0391_i2" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0391_i2.fasta 2000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0391_i2 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/G0391_i2


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/LL_i39.fasta ]; then
    log_event SKIP "LL_i39 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/LL_i39/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/LL_i39/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/LL_i39.fasta
        log_event OK "LL_i39 collected from $src"
    else
        log_event WARN "LL_i39: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "LL_i39" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/LL_i39.fasta 2000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/LL_i39 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/LL_i39


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0032_i2.fasta ]; then
    log_event SKIP "G0032_i2 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0032_i2/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/G0032_i2/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0032_i2.fasta
        log_event OK "G0032_i2 collected from $src"
    else
        log_event WARN "G0032_i2: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "G0032_i2" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0032_i2.fasta 2000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0032_i2 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/G0032_i2


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0065_i2.fasta ]; then
    log_event SKIP "G0065_i2 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0065_i2/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/G0065_i2/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0065_i2.fasta
        log_event OK "G0065_i2 collected from $src"
    else
        log_event WARN "G0065_i2: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "G0065_i2" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0065_i2.fasta 2000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0065_i2 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/G0065_i2


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0393_i1.fasta ]; then
    log_event SKIP "G0393_i1 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0393_i1/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/G0393_i1/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0393_i1.fasta
        log_event OK "G0393_i1 collected from $src"
    else
        log_event WARN "G0393_i1: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "G0393_i1" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0393_i1.fasta 2000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0393_i1 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/G0393_i1


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0333_i1.fasta ]; then
    log_event SKIP "G0333_i1 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0333_i1/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/G0333_i1/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0333_i1.fasta
        log_event OK "G0333_i1 collected from $src"
    else
        log_event WARN "G0333_i1: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "G0333_i1" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0333_i1.fasta 2000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0333_i1 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/G0333_i1


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0361_i1.fasta ]; then
    log_event SKIP "G0361_i1 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0361_i1/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/G0361_i1/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0361_i1.fasta
        log_event OK "G0361_i1 collected from $src"
    else
        log_event WARN "G0361_i1: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "G0361_i1" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0361_i1.fasta 2000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0361_i1 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/G0361_i1


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0363_i4.fasta ]; then
    log_event SKIP "G0363_i4 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0363_i4/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/G0363_i4/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0363_i4.fasta
        log_event OK "G0363_i4 collected from $src"
    else
        log_event WARN "G0363_i4: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "G0363_i4" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0363_i4.fasta 2000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0363_i4 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/G0363_i4


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0317_i1.fasta ]; then
    log_event SKIP "G0317_i1 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0317_i1/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/G0317_i1/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0317_i1.fasta
        log_event OK "G0317_i1 collected from $src"
    else
        log_event WARN "G0317_i1: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "G0317_i1" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0317_i1.fasta 2000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0317_i1 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/G0317_i1


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0411_i1.fasta ]; then
    log_event SKIP "G0411_i1 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0411_i1/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/G0411_i1/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0411_i1.fasta
        log_event OK "G0411_i1 collected from $src"
    else
        log_event WARN "G0411_i1: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "G0411_i1" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/G0411_i1.fasta 2000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/G0411_i1 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/G0411_i1


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/Helper_anaerob.fasta ]; then
    log_event SKIP "Helper_anaerob (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/Helper_anaerob/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/Helper_anaerob/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/Helper_anaerob.fasta
        log_event OK "Helper_anaerob collected from $src"
    else
        log_event WARN "Helper_anaerob: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "Helper_anaerob" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/Helper_anaerob.fasta 5000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/Helper_anaerob 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/Helper_anaerob


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/Helper_aerob.fasta ]; then
    log_event SKIP "Helper_aerob (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/Helper_aerob/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/Helper_aerob/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/Helper_aerob.fasta
        log_event OK "Helper_aerob collected from $src"
    else
        log_event WARN "Helper_aerob: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "Helper_aerob" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/Helper_aerob.fasta 5000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/Helper_aerob 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/Helper_aerob


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/T002_E_coli.fasta ]; then
    log_event SKIP "T002_E_coli (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/T002_E_coli/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/T002_E_coli/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/T002_E_coli.fasta
        log_event OK "T002_E_coli collected from $src"
    else
        log_event WARN "T002_E_coli: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "T002_E_coli" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/T002_E_coli.fasta 5000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/T002_E_coli 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/T002_E_coli


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/T112_E_coli.fasta ]; then
    log_event SKIP "T112_E_coli (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/T112_E_coli/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/T112_E_coli/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/T112_E_coli.fasta
        log_event OK "T112_E_coli collected from $src"
    else
        log_event WARN "T112_E_coli: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "T112_E_coli" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/T112_E_coli.fasta 5000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/T112_E_coli 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/T112_E_coli


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/T150_E_coli.fasta ]; then
    log_event SKIP "T150_E_coli (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/T150_E_coli/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/T150_E_coli/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/T150_E_coli.fasta
        log_event OK "T150_E_coli collected from $src"
    else
        log_event WARN "T150_E_coli: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "T150_E_coli" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/T150_E_coli.fasta 5000000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/T150_E_coli 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/T150_E_coli


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/Copy_Cutter_Epi400.fasta ]; then
    log_event SKIP "Copy_Cutter_Epi400 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/Copy_Cutter_Epi400/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/Copy_Cutter_Epi400/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/Copy_Cutter_Epi400.fasta
        log_event OK "Copy_Cutter_Epi400 collected from $src"
    else
        log_event WARN "Copy_Cutter_Epi400: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "Copy_Cutter_Epi400" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/Copy_Cutter_Epi400.fasta 4500000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/Copy_Cutter_Epi400 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/Copy_Cutter_Epi400


if [ -s /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/ElectroMAX_St614.fasta ]; then
    log_event SKIP "ElectroMAX_St614 (already collected)"
else
    src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/ElectroMAX_St614/consensus_assembly.fasta
    if [ ! -f "$src" ]; then
        src=/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/cluster/ElectroMAX_St614/consensus_assembly.fasta
    fi
    if [ -f "$src" ]; then
        cp "$src" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/ElectroMAX_St614.fasta
        log_event OK "ElectroMAX_St614 collected from $src"
    else
        log_event WARN "ElectroMAX_St614: no consensus_assembly.fasta found"
        STAGE_FAIL_COUNT=$((STAGE_FAIL_COUNT+1))
    fi
fi
check_consensus_size "ElectroMAX_St614" /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/consensus/ElectroMAX_St614.fasta 4500000 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/autocycler/ElectroMAX_St614 0.5 /ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb/fbfresh/run/min_search/ElectroMAX_St614


log_warn_errors_from "$STAGE_LOG"
