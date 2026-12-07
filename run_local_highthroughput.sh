#!/usr/bin/env bash
# High-throughput complex screen on this machine: every distinct protein is searched
# once, then MSAs are paired and structures predicted chunk by chunk, one chunk per GPU
# at a time. See how_to_run_highthroughput_screens.md.

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/highthroughput/common.sh"

usage() {
    cat << EOF
Usage: $0 PROTEINS.fasta OUTDIR [options]

  PROTEINS.fasta         FASTA file (or directory of FASTA files), one record per protein
  OUTDIR                 Output directory. Run the same command again to continue a
                         run that was interrupted.

Options:
  --gpus 0,1             GPUs to use (default: \$CUDA_VISIBLE_DEVICES, else all GPUs)
  --threads N            CPU threads to use (default: all, $(nproc))
$HT_COMMON_HELP
EOF
}

GPUS="${CUDA_VISIBLE_DEVICES:-}"
POSITIONAL=()
while [ $# -gt 0 ]; do
    if ht_common_opt "$@"; then
        shift "$HT_SHIFT"
        continue
    fi
    case "$1" in
        -h | --help) usage; exit 0 ;;
        --gpus) [ $# -ge 2 ] || ht_die "--gpus needs a value"; GPUS="$2"; shift 2 ;;
        -*) ht_die "unknown option $1 (see --help)" ;;
        *) POSITIONAL+=("$1"); shift ;;
    esac
done
[ ${#POSITIONAL[@]} -eq 2 ] || { usage >&2; exit 1; }
PROTEINS="${POSITIONAL[0]}"
OUT="${POSITIONAL[1]}"

if [ -z "$GPUS" ] && command -v nvidia-smi > /dev/null; then
    GPUS=$(nvidia-smi --query-gpu=index --format=csv,noheader | paste -sd, -)
fi
IFS=, read -ra GPU_LIST <<< "$GPUS"
N_WORKERS=${#GPU_LIST[@]}
if [ "$N_WORKERS" -eq 0 ]; then
    echo "No GPU found: searching and predicting on CPU, which is very slow." >&2
    N_WORKERS=1
    GPU_SEARCH=0
fi
THREADS="${THREADS:-$(nproc)}"

ht_prepare
mapfile -t PENDING < <(ht_pending_chunks)
echo "Output:    $OUT"
echo "Database:  $DB"
echo "GPUs:      ${GPUS:-none}"
echo "Chunks:    $N_CHUNKS, ${#PENDING[@]} still to do"
if [ "$DRY_RUN" = 1 ]; then
    echo "Dry run: the complexes are listed in $OUT/pairs.tsv. Nothing was run."
    exit 0
fi

trap 'trap - INT TERM; kill 0' INT TERM
export CUDA_VISIBLE_DEVICES="$GPUS"
ht_search

# One worker per GPU; worker w takes every N_WORKERS-th chunk that is left. The first
# chunk runs on its own, so that the model weights are downloaded by one process only.
run_chunks() {
    local failed=0 i
    for i in "$@"; do
        ht_chunk "$i" || failed=1
    done
    return $failed
}
SEARCH_THREADS="$THREADS"
FAILED=0
if [ ${#PENDING[@]} -gt 0 ]; then
    CUDA_VISIBLE_DEVICES="${GPU_LIST[0]:-}" run_chunks "${PENDING[0]}" || FAILED=1
    PENDING=("${PENDING[@]:1}")
fi
THREADS=$((SEARCH_THREADS / N_WORKERS > 0 ? SEARCH_THREADS / N_WORKERS : 1))
PIDS=()
for w in $(seq 0 $((N_WORKERS - 1))); do
    MINE=()
    for k in "${!PENDING[@]}"; do
        [ $((k % N_WORKERS)) -eq "$w" ] && MINE+=("${PENDING[$k]}")
    done
    [ ${#MINE[@]} -gt 0 ] || continue
    CUDA_VISIBLE_DEVICES="${GPU_LIST[$w]:-}" run_chunks "${MINE[@]}" &
    PIDS+=($!)
done
for pid in ${PIDS[@]+"${PIDS[@]}"}; do
    wait "$pid" || FAILED=1
done

ht_summary
if [ "$FAILED" = 1 ]; then
    echo "Some chunks failed (see above). Run the same command again to retry them." >&2
    exit 1
fi
echo "All done."
