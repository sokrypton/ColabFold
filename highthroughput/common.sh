# Shared by run_local_highthroughput.sh and run_slurm_highthroughput.sh, and sourced by
# the Slurm jobs. Not meant to be run on its own.
#
# The screen runs as three ColabFold calls:
#   1. colabfold_search --chains-only   every distinct protein searched once  -> OUT/store
#   2. colabfold_pair --chunk i/n       MSAs of one chunk of complexes        -> OUT/msas/chunk_i
#   3. colabfold_batch                  structures of that chunk              -> OUT/predictions/chunk_i
# Steps 2 and 3 run chunk by chunk, and the MSAs of a chunk are deleted once it is predicted.

HT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# settings, changed by the options below
DB="${COLABFOLD_DB:-}"
CHUNK_SIZE=100
THREADS=""
GPU_SEARCH=1
KEEP_MSAS=0
DRY_RUN=0
PAIR_ARGS=()
BATCH_ARGS=()

HT_COMMON_HELP='  --db DIR               ColabFold database directory (default: $COLABFOLD_DB)
  --pair-list FILE       Predict only the complexes listed in FILE (one per line: two or
                         more protein ids) instead of all-vs-all
  --include-homodimers   All-vs-all: also pair every protein with itself
  --include-mirrored     All-vs-all: predict both A:B and B:A
  --chunk-size N         Complexes per chunk (default: 100)
  --cpu-search           Run the MSA search on CPU (for databases not set up for GPU search)
  --keep-msas            Keep the MSA files of every chunk instead of deleting them
  --dry-run              Write the list of complexes and show the plan, run nothing
  -h, --help             Show this help
  --batch-args "ARGS"    Options to pass on to colabfold_batch, in quotes,
                         e.g. --batch-args "--num-models 1 --num-recycle 3"'

ht_die() {
    echo "Error: $*" >&2
    exit 1
}

# Handle one option shared by both run scripts. Sets HT_SHIFT to the number of
# arguments used; returns 1 if the option is not a shared one.
ht_common_opt() {
    HT_SHIFT=1
    case "$1" in
        --include-homodimers | --include-mirrored) PAIR_ARGS+=("$1") ;;
        --cpu-search) GPU_SEARCH=0 ;;
        --keep-msas) KEEP_MSAS=1 ;;
        --dry-run) DRY_RUN=1 ;;
        --db | --pair-list | --chunk-size | --threads | --batch-args)
            [ $# -ge 2 ] || ht_die "$1 needs a value"
            HT_SHIFT=2
            case "$1" in
                --db) DB="$2" ;;
                --pair-list) PAIR_ARGS+=(--pair-list "$(realpath "$2")") ;;
                --chunk-size) CHUNK_SIZE="$2" ;;
                --threads) THREADS="$2" ;;
                --batch-args) read -ra BATCH_ARGS <<< "$2" ;;
            esac
            ;;
        *) return 1 ;;
    esac
}

# Check the installation and the inputs, write the list of complexes and the run
# settings to OUT. Needs PROTEINS and OUT.
ht_prepare() {
    local tool
    for tool in colabfold_search colabfold_pair colabfold_batch mmseqs; do
        command -v "$tool" > /dev/null || ht_die "$tool not found. Activate the conda environment with this ColabFold branch first."
    done
    colabfold_search --help | grep -q -- --chains-only \
        || ht_die "the installed colabfold_search has no --chains-only option: it is not the msa-reuse branch (see step 1 of the instructions)"
    [ -e "$PROTEINS" ] || ht_die "protein FASTA not found: $PROTEINS"
    [ -n "$DB" ] || ht_die "no database directory: use --db DIR or set COLABFOLD_DB"
    [ -e "$DB/uniref30_2302_db.dbtype" ] || ht_die "no ColabFold databases in $DB (uniref30_2302_db is missing)"
    [[ "$CHUNK_SIZE" =~ ^[1-9][0-9]*$ ]] || ht_die "--chunk-size must be a positive number"
    DB="$(realpath "$DB")"
    PROTEINS="$(realpath "$PROTEINS")"
    mkdir -p "$OUT"
    OUT="$(realpath "$OUT")"
    mkdir -p "$OUT/logs" "$OUT/done"

    python3 "$HT_DIR/make_pairs.py" "$PROTEINS" "$OUT/pairs.new.fasta" --table "$OUT/pairs.new.tsv" \
        ${PAIR_ARGS[@]+"${PAIR_ARGS[@]}"} || exit 1
    if [ -e "$OUT/pairs.fasta" ] && ! cmp -s "$OUT/pairs.fasta" "$OUT/pairs.new.fasta"; then
        rm "$OUT/pairs.new.fasta" "$OUT/pairs.new.tsv"
        ht_die "$OUT holds a screen of a different set of complexes. Use a new output directory."
    fi
    mv "$OUT/pairs.new.fasta" "$OUT/pairs.fasta"
    mv "$OUT/pairs.new.tsv" "$OUT/pairs.tsv"

    N_PAIRS=$(grep -c '>' "$OUT/pairs.fasta")
    if [ -e "$OUT/n_chunks" ]; then
        # continuing an earlier run: its chunks stay as they were
        N_CHUNKS=$(cat "$OUT/n_chunks")
    else
        N_CHUNKS=$(((N_PAIRS + CHUNK_SIZE - 1) / CHUNK_SIZE))
        echo "$N_CHUNKS" > "$OUT/n_chunks"
    fi
    declare -p DB OUT N_CHUNKS GPU_SEARCH KEEP_MSAS BATCH_ARGS | sed 's/^declare -[^ ]* /declare -g /' > "$OUT/run_config.sh"
}

ht_chunk_name() {
    printf 'chunk_%04d' "$1"
}

# The chunks that are not finished yet, one number per line.
ht_pending_chunks() {
    local i
    for i in $(seq 1 "$N_CHUNKS"); do
        [ -e "$OUT/done/$(ht_chunk_name "$i")" ] || echo "$i"
    done
}

# Step 1: search every distinct protein once.
ht_search() {
    if [ -e "$OUT/done/search" ]; then
        echo "MSA search: already done"
        return 0
    fi
    echo "MSA search: started $(date '+%F %T'), log in $OUT/logs/search.log"
    rm -rf "$OUT/store"
    colabfold_search "$OUT/pairs.fasta" "$DB" "$OUT/store" --chains-only \
        --gpu "$GPU_SEARCH" --threads "$THREADS" > "$OUT/logs/search.log" 2>&1 \
        || { echo "MSA search failed, see $OUT/logs/search.log" >&2; return 1; }
    touch "$OUT/done/search"
    echo "MSA search: finished $(date '+%F %T')"
}

# Steps 2 and 3 for chunk number $1: build its MSAs, predict its structures.
ht_chunk() {
    local chunk msas pred n_msas n_done
    chunk="$(ht_chunk_name "$1")"
    msas="$OUT/msas/$chunk"
    pred="$OUT/predictions/$chunk"
    [ -e "$OUT/done/$chunk" ] && return 0
    [ -e "$OUT/done/search" ] || { echo "$chunk: the MSA search has not finished" >&2; return 1; }

    echo "$chunk of $N_CHUNKS: started $(date '+%F %T')"
    rm -rf "$msas"
    colabfold_pair "$OUT/pairs.fasta" "$OUT/store" "$DB" "$msas" --chunk "$1/$N_CHUNKS" \
        --threads "$THREADS" > "$OUT/logs/pair_$chunk.log" 2>&1 \
        || { echo "$chunk: pairing failed, see $OUT/logs/pair_$chunk.log" >&2; return 1; }
    colabfold_batch "$msas" "$pred" --skip-output msa ${BATCH_ARGS[@]+"${BATCH_ARGS[@]}"} \
        > "$OUT/logs/predict_$chunk.log" 2>&1 \
        || { echo "$chunk: prediction failed, see $OUT/logs/predict_$chunk.log" >&2; return 1; }

    n_msas=$(find "$msas" -maxdepth 1 -name '*.a3m' | wc -l)
    n_done=$(find "$pred" -maxdepth 1 -name '*.done.txt' | wc -l)
    [ "$KEEP_MSAS" = 1 ] || { rm -rf "$msas"; rmdir "$OUT/msas" 2> /dev/null || true; }
    if [ "$n_done" -lt "$n_msas" ]; then
        echo "$chunk: only $n_done of $n_msas complexes were predicted, see $OUT/logs/predict_$chunk.log" >&2
        return 1
    fi
    touch "$OUT/done/$chunk"
    echo "$chunk of $N_CHUNKS: finished $(date '+%F %T'), $n_done complexes"
}

ht_summary() {
    python3 "$HT_DIR/summarize.py" "$OUT"
}
