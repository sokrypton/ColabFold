#!/usr/bin/env bash
# High-throughput complex screen on a Slurm cluster. Run this script directly on the
# login node (not with sbatch): it writes the job scripts to OUTDIR/slurm and submits
#   1. one job that searches every distinct protein once, and
#   2. a job array with one task per chunk of complexes (pair MSAs, predict structures),
#      which starts when the search has finished.
# See how_to_run_highthroughput_screens.md.

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/highthroughput/common.sh"

usage() {
    cat << EOF
Usage: $0 PROTEINS.fasta OUTDIR [options]

  PROTEINS.fasta         FASTA file (or directory of FASTA files), one record per protein
  OUTDIR                 Output directory, on a file system the compute nodes can see.
                         Run the same command again to resubmit what did not finish.

Slurm options:
  --account NAME         Slurm account / project (-A)
  --partition NAME       Slurm partition (-p)
  --time TIME            Time limit of one chunk (default: 6:00:00)
  --search-time TIME     Time limit of the MSA search job (default: 6:00:00)
  --cpus N               CPU cores per job (default: 16)
  --gpu-flag FLAG        How one GPU is requested (default: --gpus=1),
                         e.g. --gpu-flag "--gres=gpu:a100:1"
  --max-jobs N           Run at most N chunks at the same time (default: no limit)
  --sbatch "FLAGS"       Extra sbatch flags for all jobs, one or several in one pair of
                         quotes, e.g. --sbatch "--mem=64G --qos=high"
  --search-sbatch "FLAGS"  Extra sbatch flags for the search job only
  --chunk-sbatch "FLAGS"   Extra sbatch flags for the chunk jobs only
  --setup "COMMANDS"     Shell commands to run at the start of every job,
                         e.g. --setup "module load cuda"

Other options:
$HT_COMMON_HELP
EOF
}

ACCOUNT=""
PARTITION=""
TIME="6:00:00"
SEARCH_TIME="6:00:00"
CPUS=16
GPU_FLAG="--gpus=1"
MAX_JOBS=""
SBATCH_ALL=""
SBATCH_SEARCH=""
SBATCH_CHUNK=""
SETUP=""
POSITIONAL=()
while [ $# -gt 0 ]; do
    if ht_common_opt "$@"; then
        shift "$HT_SHIFT"
        continue
    fi
    case "$1" in
        -h | --help) usage; exit 0 ;;
        --account | --partition | --time | --search-time | --cpus | --gpu-flag | --max-jobs | --sbatch | --search-sbatch | --chunk-sbatch | --setup)
            [ $# -ge 2 ] || ht_die "$1 needs a value"
            case "$1" in
                --account) ACCOUNT="$2" ;;
                --partition) PARTITION="$2" ;;
                --time) TIME="$2" ;;
                --search-time) SEARCH_TIME="$2" ;;
                --cpus) CPUS="$2" ;;
                --gpu-flag) GPU_FLAG="$2" ;;
                --max-jobs) MAX_JOBS="$2" ;;
                --sbatch) SBATCH_ALL+=" $2" ;;
                --search-sbatch) SBATCH_SEARCH+=" $2" ;;
                --chunk-sbatch) SBATCH_CHUNK+=" $2" ;;
                --setup) SETUP="$2" ;;
            esac
            shift 2
            ;;
        -*) ht_die "unknown option $1 (see --help)" ;;
        *) POSITIONAL+=("$1"); shift ;;
    esac
done
[ ${#POSITIONAL[@]} -eq 2 ] || { usage >&2; exit 1; }
PROTEINS="${POSITIONAL[0]}"
OUT="${POSITIONAL[1]}"
[ "$DRY_RUN" = 1 ] || command -v sbatch > /dev/null || ht_die "sbatch not found: this is not a Slurm login node (use --dry-run to only write the job scripts)"

ht_prepare
mapfile -t PENDING < <(ht_pending_chunks)
mkdir -p "$OUT/slurm"

# Write a job script: $1 file, $2 job name, $3 time limit, $4 log file, $5 GPU flag
# ("" for none), $6 the command to run. The jobs use the ColabFold that is active now.
write_job() {
    {
        echo "#!/bin/bash"
        echo "#SBATCH --job-name=$2"
        echo "#SBATCH --time=$3"
        echo "#SBATCH --cpus-per-task=$CPUS"
        echo "#SBATCH --output=$4"
        [ -z "$ACCOUNT" ] || echo "#SBATCH --account=$ACCOUNT"
        [ -z "$PARTITION" ] || echo "#SBATCH --partition=$PARTITION"
        [ -z "$5" ] || echo "#SBATCH $5"
        echo
        echo "set -eo pipefail"
        [ -z "$SETUP" ] || echo "$SETUP"
        echo "export PATH=\"$(dirname "$(command -v colabfold_batch)"):$(dirname "$(command -v mmseqs)"):\$PATH\""
        echo "source \"$HT_DIR/common.sh\""
        echo "source \"$OUT/run_config.sh\""
        echo "THREADS=\"\${SLURM_CPUS_PER_TASK:-$CPUS}\""
        echo "$6"
    } > "$1"
}
SEARCH_GPU_FLAG="$GPU_FLAG"
[ "$GPU_SEARCH" = 1 ] || SEARCH_GPU_FLAG=""
write_job "$OUT/slurm/search.sh" cf_htp_search "$SEARCH_TIME" "$OUT/logs/slurm_search_%j.out" "$SEARCH_GPU_FLAG" "ht_search"
write_job "$OUT/slurm/chunk.sh" cf_htp "$TIME" "$OUT/logs/slurm_chunk_%a_%A.out" "$GPU_FLAG" 'ht_chunk "$SLURM_ARRAY_TASK_ID"'

# the pending chunks as a Slurm array specification, e.g. 1-4,7,9-12
ARRAY=""
start=""
prev=""
for i in ${PENDING[@]+"${PENDING[@]}"} end; do
    if [ -n "$prev" ] && [ "$i" != end ] && [ "$i" -eq $((prev + 1)) ]; then
        prev="$i"
        continue
    fi
    if [ -n "$prev" ]; then
        [ "$start" -eq "$prev" ] && ARRAY+="$start," || ARRAY+="$start-$prev,"
    fi
    start="$i"
    prev="$i"
done
ARRAY="${ARRAY%,}${MAX_JOBS:+%$MAX_JOBS}"

echo "Output:    $OUT"
echo "Database:  $DB"
echo "Chunks:    $N_CHUNKS, ${#PENDING[@]} still to do"
echo "Jobs:      $OUT/slurm/search.sh, $OUT/slurm/chunk.sh"
if [ ${#PENDING[@]} -eq 0 ]; then
    echo "Every chunk is finished."
    ht_summary
    exit 0
fi

# sbatch, or with --dry-run only show the command
submit() {
    if [ "$DRY_RUN" = 1 ]; then
        echo "  sbatch $*" >&2
        echo "JOBID"
    else
        sbatch --parsable "$@" | cut -d';' -f1
    fi
}
[ "$DRY_RUN" = 0 ] || echo "Dry run: nothing is submitted. The commands would be:"
DEPENDENCY=()
if [ ! -e "$OUT/done/search" ]; then
    # shellcheck disable=SC2086
    SEARCH_JOB=$(submit $SBATCH_ALL $SBATCH_SEARCH "$OUT/slurm/search.sh")
    DEPENDENCY=("--dependency=afterok:$SEARCH_JOB")
    echo "MSA search: job $SEARCH_JOB"
fi
# shellcheck disable=SC2086
CHUNK_JOB=$(submit --array="$ARRAY" ${DEPENDENCY[@]+"${DEPENDENCY[@]}"} $SBATCH_ALL $SBATCH_CHUNK "$OUT/slurm/chunk.sh")
echo "Chunks:     job array $CHUNK_JOB ($ARRAY)"
echo
echo "Follow the jobs with:  squeue -u \$USER"
echo "When they are done:    python3 $HT_DIR/summarize.py $OUT"
