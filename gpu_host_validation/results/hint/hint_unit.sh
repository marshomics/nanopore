set -eo pipefail
log_event() { echo "EVENT $*"; }
gpu_memory_hint() {
    # grep without -q reads all of tail's output, so pipefail cannot turn a match into a miss
    if tail -n +"$(( ${STAGE_LOG_START_LINE:-0} + 1 ))" "$STAGE_LOG" 2>/dev/null \
        | grep -E 'Less than 1GB GPU memory available|CUDA out of memory' > /dev/null; then
        local cards
        # || cards="": the hint must not end a set -e / pipefail script where nvidia-smi is missing
        cards=$(nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null | sort | uniq -c | sed 's/^ *//' | paste -sd ';' -) || cards=""
        log_event WARN "dorado could not get enough GPU memory on $(hostname) (${cards:-GPUs not reported}): if these cards are too small for the model set, add the host to basecall_exclude_hosts and re-run generate_pipeline.py; on large cards, raise the h_vmem request (README \"GPU hosts for basecalling\")"
    fi
}
STAGE_LOG=$(mktemp); STAGE_LOG_START_LINE=1
printf "earlier run\n[error] Failed to determine safe batch size. Less than 1GB GPU memory available.\n" > $STAGE_LOG; echo "case match_in_current_run:"; gpu_memory_hint
printf "earlier run\nsome other error\n" > $STAGE_LOG; echo "case other_error:"; gpu_memory_hint
printf "[error] Less than 1GB GPU memory available.\nthis run: other error\n" > $STAGE_LOG; echo "case match_only_before_start_line:"; gpu_memory_hint
printf "earlier run\nCUDA out of memory. Tried to allocate 2.67 GiB\n" > $STAGE_LOG; echo "case cuda_oom:"; gpu_memory_hint
rm -f $STAGE_LOG; echo "end rc=$?"
