# How to use ColabFold for high-throughput protein screens (beta)

## Motivation

Standard ColabFold searches the sequence databases again for every chain of every
complex, even when the same protein occurs in thousands of complexes. This branch
(`msa-reuse`) searches every distinct protein **once** and reuses the result for every
complex the protein is part of. The MSAs are identical to the ones standard
`colabfold_search` produces, they are just made much faster and take far less disk space.

A screen runs in three stages, which the scripts below handle for you:

1. **Search** – every distinct protein is searched once (`colabfold_search --chains-only`).
2. **Pair** – the MSAs of one chunk of complexes are built from the stored search results (`colabfold_pair`).
3. **Predict** – the structures of that chunk are predicted (`colabfold_batch`).

Stages 2 and 3 run chunk by chunk (100 complexes per chunk by default), and the MSA
files of a chunk are deleted once it has been predicted, so the MSAs of the whole
screen never sit on disk at the same time.

## Setup (once)

### 1. Install this branch

```bash
git clone -b msa-reuse https://github.com/SarahND97/ColabFold.git
cd ColabFold
conda create -n colabfold -c conda-forge -c bioconda python=3.13 mmseqs2=18.8cc5c
conda activate colabfold
python -m pip install -e ".[alphafold,openmm]" "jax[cuda12]" "openmm[cuda12]"
```

Check that it worked: `colabfold_search --help` must list `--chains-only`, and
`colabfold_pair --help` must work.

### 2. Get the databases

The screen needs the ColabFold databases on local disk (about 940 GB); the public MSA
server cannot be used. If you already have them, skip this step. Otherwise:

```bash
GPU=1 ./setup_databases.sh /path/to/colabfold_db
```

`GPU=1` prepares the databases for GPU search, which is the default in the scripts
below. If your databases were set up without it, add `--cpu-search` when you run a screen.
Keep the databases on a fast disk (NVMe SSD) if you can: on our machine a 10-protein
run took 16 minutes from SSD and 52 minutes from a hard disk.

Tell the scripts where the databases are, either with `--db /path/to/colabfold_db` on
every run or once per shell with:

```bash
export COLABFOLD_DB=/path/to/colabfold_db
```

## Input

**One FASTA file with all proteins of the screen, one record per protein.** (A directory
of FASTA files works too.) The first word of each header is used as the protein id; for
UniProt headers (`>sp|P99999|CYC_HUMAN ...`) the accession is used. Ids must be unique.

```
>P99999
MGDVEKGKKIFIMKCSQCHTVEKGGKHKTGPNLHGLFGRKTGQAPGYSYTAANKNKGIIW...
>P14854
MAEDMETKIKNYKTAPFDSRFPNQNQTRNCWQNYLDFHRCQKAMTAKGGDISVCEWYQRV...
```

### Which complexes are predicted

By default every protein is paired with every other protein (**all-vs-all**). Each pair
is predicted once (A:B, not also B:A) and proteins are not paired with themselves.
Two proteins with identical sequences count as a homodimer and are skipped as well.

| Option | Effect |
| --- | --- |
| `--include-homodimers` | also pair every protein with itself (A:A) |
| `--include-mirrored` | predict both orders of every pair (A:B and B:A) |
| `--pair-list FILE` | predict only the complexes listed in `FILE` instead of all-vs-all |

A pair list is a text file with one complex per line: the protein ids, separated by
spaces, tabs or commas. Lines can have more than two ids (trimers and larger), the same
id twice (homodimer), and `#` starts a comment. Exactly the listed complexes are
predicted, in the chain order given:

```
P99999 P14854
P99999 Q5TGZ0 O43678    # a trimer
O43678 O43678           # a homodimer
```

A complex is named after its ids joined by `_`, for example `P99999_P14854`.

## Running locally

Activate the environment, then:

```bash
./run_local_highthroughput.sh /path/to/proteins.fasta /path/to/output
```

All GPUs of the machine are used. To choose GPUs, for example the first two:

```bash
./run_local_highthroughput.sh proteins.fasta output --gpus 0,1
```

Try it on the example file first: ten small proteins, 45 pairs. `--batch-args` passes
options on to `colabfold_batch`; one model and one recycle keep the test to a few
minutes of prediction after the search:

```bash
./run_local_highthroughput.sh highthroughput/example_proteins.fasta test_output \
    --batch-args "--num-models 1 --num-recycle 1"
```

The search uses all the GPUs together; after that each GPU predicts one chunk at a time.
The very first chunk runs alone, so that the model weights are downloaded only once.

To see what would be run without running it, add `--dry-run`: this writes the list of
complexes to `output/pairs.tsv` and prints the plan.

### More examples (local)

Options can be combined freely and given in any order after the two paths.

Databases in a specific place, without setting `COLABFOLD_DB`:

```bash
./run_local_highthroughput.sh proteins.fasta output --db /path/to/colabfold_db
```

Only the complexes in a pair list instead of all-vs-all:

```bash
./run_local_highthroughput.sh proteins.fasta output --pair-list my_pairs.txt
```

All-vs-all including homodimers and both orders of every pair:

```bash
./run_local_highthroughput.sh proteins.fasta output --include-homodimers --include-mirrored
```

Only GPU 1, and at most 24 CPU threads (for a machine you share with others):

```bash
./run_local_highthroughput.sh proteins.fasta output --gpus 1 --threads 24
```

Databases that were not set up for GPU search (the prediction still uses the GPUs):

```bash
./run_local_highthroughput.sh proteins.fasta output --cpu-search
```

Smaller chunks, and keep the MSA files of every complex:

```bash
./run_local_highthroughput.sh proteins.fasta output --chunk-size 50 --keep-msas
```

Change how the structures are predicted, here three models and relaxation of the best one:

```bash
./run_local_highthroughput.sh proteins.fasta output \
    --batch-args "--num-models 3 --num-recycle 3 --amber --num-relax 1"
```

Several of these together, checked with a dry run first:

```bash
./run_local_highthroughput.sh proteins.fasta output \
    --db /path/to/colabfold_db --pair-list my_pairs.txt --gpus 0,1 \
    --batch-args "--num-models 1" --dry-run
```

## Running with Slurm - not tested

Run the script **directly on the login node** (not with `sbatch`), with the environment
activated. It writes the job scripts and submits them for you:

```bash
./run_slurm_highthroughput.sh /path/to/proteins.fasta /path/to/output \
    --account your_project --partition your_gpu_partition
```

Two things are submitted: one job for the search, and a job array with one task per
chunk, which starts when the search has finished. Each job asks for one GPU. The output
directory, the databases and this ColabFold folder must be visible from the compute nodes.

| Option | Default | Meaning |
| --- | --- | --- |
| `--account NAME` | – | Slurm account / project |
| `--partition NAME` | – | Slurm partition |
| `--time TIME` | `6:00:00` | time limit of one chunk |
| `--search-time TIME` | `6:00:00` | time limit of the search job |
| `--cpus N` | `16` | CPU cores per job |
| `--gpu-flag FLAG` | `--gpus=1` | how a GPU is requested on your cluster, e.g. `--gpu-flag "--gres=gpu:a100:1"` |
| `--max-jobs N` | no limit | run at most N chunks at the same time |
| `--sbatch "FLAGS"` | – | any extra `sbatch` flags for all jobs, one or several in one pair of quotes, e.g. `--sbatch "--mem=64G --qos=high"` |
| `--search-sbatch "FLAGS"` | – | extra flags for the search job only |
| `--chunk-sbatch "FLAGS"` | – | extra flags for the chunk jobs only |
| `--setup "COMMANDS"` | – | commands to run at the start of every job, e.g. `--setup "module load cuda"` |

For full control, add `--dry-run`: the job scripts are written to `output/slurm/` and
the `sbatch` commands are printed but not run, so you can edit and submit them yourself.

### More examples (Slurm)

All the options of the local script except `--gpus` and `--threads` work here too
(`--pair-list`, `--include-homodimers`, `--batch-args`, ...). The lines below continue
this basic command:

```bash
./run_slurm_highthroughput.sh proteins.fasta output --account your_project --partition gpu
```

Longer time limits, 12 hours per chunk and 2 hours for the search:

```bash
./run_slurm_highthroughput.sh proteins.fasta output --account your_project --partition gpu \
    --time 12:00:00 --search-time 2:00:00
```

At most 10 chunks running at the same time, 8 CPU cores per job:

```bash
./run_slurm_highthroughput.sh proteins.fasta output --account your_project --partition gpu \
    --max-jobs 10 --cpus 8
```

A cluster where GPUs are requested with `--gres`, and that needs modules loaded in every job:

```bash
./run_slurm_highthroughput.sh proteins.fasta output --account your_project --partition gpu \
    --gpu-flag "--gres=gpu:a100:1" --setup "module load cuda"
```

Extra `sbatch` flags: 64 GB of memory and a QOS for all jobs, but 200 GB for the search job:

```bash
./run_slurm_highthroughput.sh proteins.fasta output --account your_project --partition gpu \
    --sbatch "--mem=64G --qos=high" --search-sbatch "--mem=200G"
```

The search on a CPU partition (no GPU is requested for the search job then), the
predictions on the GPU partition:

```bash
./run_slurm_highthroughput.sh proteins.fasta output --account your_project --partition gpu \
    --cpu-search --search-sbatch "--partition=cpu --mem=200G" --cpus 32
```

A pair list, one model per complex, bigger chunks:

```bash
./run_slurm_highthroughput.sh proteins.fasta output --account your_project --partition gpu \
    --pair-list my_pairs.txt --chunk-size 200 --batch-args "--num-models 1"
```

Write the job scripts without submitting anything:

```bash
./run_slurm_highthroughput.sh proteins.fasta output --account your_project --partition gpu --dry-run
```

Before the first submission, download the model weights once on the login node, so
that the array tasks do not all try to download them at the same time:

```bash
python -c "from colabfold.download import download_alphafold_params; download_alphafold_params('alphafold2_multimer_v3')"
```

When the jobs are done, make the results table (see below):

```bash
python3 highthroughput/summarize.py /path/to/output
```

Things to know:

- Complexes are sorted by length before they are split into chunks, so the last chunks
  hold the largest complexes and take the longest. Set `--time` for those.
- The search job needs a lot of memory (the ColabFold README says about 128 GB; we
  measured up to 200 GB resident on a 376 GB machine, part of which is file cache).
  If the search job is killed for memory, raise it with `--search-sbatch "--mem=..."`.
- If the search job fails, the chunk array stays in the queue and never starts. Cancel
  it with `scancel`, fix the problem and run the script again.
- Clusters limit the size of job arrays (often 1000). For very large screens raise
  `--chunk-size` so that there are fewer chunks.
- The Slurm script has so far only been tested with `--dry-run` (we have no Slurm on
  the development machine). Please report what breaks.

## Options for both scripts

| Option | Default | Meaning |
| --- | --- | --- |
| `--db DIR` | `$COLABFOLD_DB` | database directory |
| `--chunk-size N` | `100` | complexes per chunk |
| `--cpu-search` | off | search on CPU instead of GPU |
| `--keep-msas` | off | keep the MSA files (`output/msas/`) instead of deleting them after prediction |
| `--dry-run` | off | show the plan, run nothing |
| `--batch-args "ARGS"` | – | options for `colabfold_batch`, see below |
| `--threads N` | all cores | CPU threads (local script only; with Slurm use `--cpus`) |

`--batch-args "..."` hands options on to `colabfold_batch`, so all its options work
(`colabfold_batch --help` lists them). Put them together in one pair of quotes:

```bash
./run_local_highthroughput.sh proteins.fasta output --batch-args "--num-models 1 --num-recycle 3"
```

## Using AlphaFold3 or another model - not tested

By default complexes are predicted with AlphaFold2-multimer (`alphafold2_multimer_v3`).
The scripts only build the MSAs and hand them to `colabfold_batch`, so in principle any
model that `colabfold_batch` offers can be used by passing `--model-type` through
`--batch-args`. The search and pairing stages stay the same, so the MSAs are still
made only once per protein. **This has not been tested yet; only AlphaFold2-multimer has.**

The AlphaFold3-family models need an extra install first:

```bash
python -m pip install -e ".[alphafold3]"
```

Then choose the model, for example:

```bash
./run_local_highthroughput.sh proteins.fasta output --batch-args "--model-type boltz2"
```

```bash
./run_local_highthroughput.sh proteins.fasta output \
    --batch-args "--model-type alphafold3 --accept-model-terms"
```

`colabfold_batch --help` lists every model under `--model-type` (among them
`alphafold3`, `openfold3`, `protenix`, `boltz2`, `chai1`, `rosettafold3` and
`helixfold3`). The weights of AlphaFold3 itself and of HelixFold3 are for
non-commercial use only and are downloaded only with `--accept-model-terms`, which
means you accept their terms.

What may not work yet with these models:

- `summary.tsv` and the check that every complex of a chunk was predicted were written
  for the output files of AlphaFold2. The table may come out empty, or a finished chunk
  may be reported as failed. The predictions themselves are in `output/predictions/`
  either way.
- The weight download command in the Slurm section only fetches the AlphaFold2
  weights. For another model, run one small screen locally (or on one node) first so
  that its weights are downloaded before a job array starts.

Please report what you find.

## Output

```
output/
  summary.tsv          one line per complex, best ipTM first  <- start here
  missing.txt          complexes without a prediction (only if there are any)
  pairs.tsv            all complexes of the screen: name, total length, protein ids
  pairs.fasta          the same as FASTA, chains separated by ':'
  predictions/chunk_0001/ ...   structures, scores and plots, as written by colabfold_batch
  logs/                search.log, pair_chunk_*.log, predict_chunk_*.log (and Slurm logs)
  store/               the per-protein search results (about 13 MB per protein)
  done/                markers of the finished stages
```

`summary.tsv` has, for the best-ranked model of each complex: ipTM, pTM, mean pLDDT,
ipSAE and pDockQ2 (the highest value over the chain pairs) and the path of the structure file.

## Continuing and repeating a run

- **Interrupted or partly failed run:** run the same command again, with the same
  options. Finished stages, chunks and predictions are skipped. With Slurm, wait until
  the earlier jobs have left the queue, otherwise chunks are submitted twice.
- **A different set of complexes** (other proteins, another pair list, other
  `--include-...` flags) needs a new output directory; the scripts refuse to mix two
  screens in one directory.
- `--chunk-size` is fixed by the first run in an output directory.

## Limitations of the beta

- Templates (`--use-templates`) and environmental pairing (`--use-env-pairing`) are
  not supported in the search.
- UniRef is still searched twice per protein (once for the unpaired and once for the
  paired MSA).
- Chunks hold the same number of complexes, not the same amount of work (see above).
- Only AlphaFold2-multimer has been tested as the prediction model (see "Using
  AlphaFold3 or another model").

## How much faster is it?

MSA generation only (no structure prediction), all-vs-all, on 2 × RTX A6000 with the
databases on an NVMe SSD and 48 threads:

| Proteins | Pairs | Standard `colabfold_search` | This branch | MSA files on disk |
| --- | --- | --- | --- | --- |
| 10 | 45 | 18 min | 14 min (12.5 min search + 1.5 min pairing) | 138 MB both |
| 100 | 4,950 | 28 h 33 min | 1 h 56 min (39 min search + 77 min pairing) | 110 GB vs. 1.3 GB store + one chunk at a time |

The MSA files of all 45 and all 4,950 pairs are byte-for-byte identical between the two.
In the 100-protein run a chunk of about 250 complexes takes 0.6 GB (shortest) to several
GB (longest) while it is being predicted.
