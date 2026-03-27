# AF3_MMseqs

**AF3_MMseqs** is a modified AlphaFold 3 data pipeline that replaces the original protein MSA search (JackHMMer) with **MMseqs2-GPU**, delivering large speedups while keeping the overall AlphaFold 3 workflow unchanged (data pipeline → inference).

Key ideas:
- **MMseqs2-GPU for protein MSAs** (instead of JackHMMer).
- **Batch MSA search** when you submit multiple inputs (amortizes MMseqs overhead).
- Inspired by **AF3Complex**: **unpaired-only MSAs** (no paired MSAs), often improving complex predictions.
- Flexible database control:
  - Use **any subset** of the default AF3 protein MSA databases (`sm`, `ur`, `up`, `mg`).
  - Add **custom user MSA databases** (useful for viral / specialized datasets).
  - Optional **custom template databases** (FASTA + mmCIF repository).

This repository **does not ship AlphaFold 3 model weights**. You must obtain them separately under the official terms.

---

## Quick Start (recommended)

1) Activate an **existing AlphaFold 3 (v3.0.1) conda environment**, then clone it to a new env so you don’t modify your original setup:

```bash
conda create -n af3_mmseqs --clone <YOUR_AF3_ENV_NAME>
conda activate af3_mmseqs
```

2) Install/prepare this repo’s `alphafold3` package in that environment (Route A / B1 style, see below), then:

```bash
build_data
```

3) Run a single job:

```bash
export CUDA_VISIBLE_DEVICES=0,1

python run_af3_mmseqs.py \
  --json_path /path/to/input.json \
  --output_dir /path/to/out \
  --model_dir /path/to/af3_model_dir \
  --db_dir /path/to/af3_db_dir \
  --mmseqs2_binary_path /path/to/mmseqs \
  --mmseqs2_n_cpu 32 \
  --mode normal \
  --default_msa_database sm,ur,up,mg
```

---

## Installation (Route A / Route B1)

> **We intentionally do not provide a “one-line pip install” (Route B2).**  
> Follow the steps below to keep deployment predictable on HPC systems.

### Route A (you already have an AF3 conda env)

**Goal:** create a new env `af3_mmseqs`, then replace only `alphafold3` inside that new env.

1) Clone your working AF3 environment:

```bash
conda create -n af3_mmseqs --clone <YOUR_AF3_ENV_NAME>
conda activate af3_mmseqs
```

2) Find where `site-packages/alphafold3` lives:

```bash
python - <<'PY'
import pathlib, alphafold3
print(pathlib.Path(alphafold3.__file__).parent)
PY
```

3) Backup the original `alphafold3` directory, then replace it with this repo’s version:

```bash
# Example only: replace <SITE_PKGS_ALPHAFOLD3_DIR> with the printed path above.
mv <SITE_PKGS_ALPHAFOLD3_DIR> <SITE_PKGS_ALPHAFOLD3_DIR>.bak
rsync -a ./src/alphafold3/ <SITE_PKGS_ALPHAFOLD3_DIR>/
```

4) Build the C++ extension (`alphafold3.cpp`) in the target environment:

```bash
# From the repo root (AF3_MMseqs/), inside the af3_mmseqs conda env:
python -m pip install -e . --no-deps --no-build-isolation
```

5) Generate required converter pickles (must be done once per environment):

```bash
build_data
```

### Route B1 (fresh setup)

1) Follow the official AlphaFold 3 installation instructions first (GPU, CUDA, JAX, RDKit, etc.).  
2) Then follow **Route A** steps on top of that environment.

---

## Required Assets (weights, inputs, outputs)

- **Model weights**: must be obtained separately per the official AlphaFold 3 terms.
- **Input/Output JSON formats**: see the official AlphaFold 3 repository/documentation for schema and examples.

---

## MMseqs2 Installation (GPU)

MMseqs2 GPU support requires a sufficiently recent version. We recommend **`17-b804f` or newer**.

MMseqs2 can be **I/O- and memory-heavy**. For best speed, use:
- A GPU node with **fast local SSD** for MMseqs temporary files
- Sufficient RAM to cache large databases

### Build from source (recommended for GPU)

```bash
git clone https://github.com/soedinglab/MMseqs2.git
cd MMseqs2
git checkout 17-b804f

mkdir -p build && cd build
cmake -DCMAKE_BUILD_TYPE=Release -DENABLE_CUDA=1 ..
cmake --build . -j

# The binary is typically:
./src/mmseqs
```

Then point `--mmseqs2_binary_path` to your built `mmseqs`.

---

## Database Setup

### Directory layout (`--db_dir`)

For databases you want to use, the following must be accessible under the `--db_dir` path:

- The original FASTA file: `/<db_name>.fasta` (or `.fa` depending on your AF3 database files)
- The MMseqs2 database directory: `/<db_name>_mmseqs2/`
- The MMseqs2 GPU database prefix inside that directory: `/<db_name>_mmseqs2/<db_name>`
- The mmCIF repository directory for templates: typically `/<db_dir>/mmcif_files`

> In AF3_MMseqs, the default database filenames follow AlphaFold 3 conventions.  
> If your filenames differ, run `run_intermediate.py` directly and override the database path flags there.

### Build MMseqs2 databases

Scripts:
- `database_pipeline/MMseqs_createDB_normal.sh`
- `database_pipeline/MMseqs_createDB_fast.sh`

Before running them, edit the script variables:
- `BASE_DIR` (where your `*.fasta` lives and where `<db>_mmseqs2/` will be created)
- `DBNAME`, `FASTA_NAME`
- `TMP_DIR` (ideally on local SSD)

**When to use which:**
- `--mode normal` (full/ColabFold-like pipeline): **you must use** `MMseqs_createDB_normal.sh`
- `--mode fast` (simplified pipeline): **either script works**, but `MMseqs_createDB_fast.sh` is much faster to build

**Pipeline meaning:**
- `normal`: `createdb → search → (mvdb/lndb/expandaln/align/filterresult) → result2msa → unpackdb`
- `fast`: `createdb → search → result2msa → unpackdb` (no expansion/filtering stages)

---

## GPU Selection (data pipeline vs inference)

When running **both** data pipeline and inference, it is recommended to use **two GPUs**:

```bash
export CUDA_VISIBLE_DEVICES=0,1
```

- GPU `0` is used for the **data pipeline** (MMseqs2-GPU)
- GPU `1` is used for **inference**

If you only have one GPU, you can force both stages onto the same device:

```bash
export CUDA_VISIBLE_DEVICES=4,4
```

If you run only one stage, specify a single GPU:

```bash
export CUDA_VISIBLE_DEVICES=4
```

---

## Usage

### Main entrypoint

- `run_af3_mmseqs.py` (recommended)
- `run_intermediate.py` (advanced / direct AlphaFold3-style runner)

### Single JSON

```bash
python run_af3_mmseqs.py \
  --json_path /path/to/input.json \
  --output_dir /path/to/out \
  --model_dir /path/to/af3_model_dir \
  --db_dir /path/to/af3_db_dir \
  --mmseqs2_binary_path /path/to/mmseqs \
  --mmseqs2_n_cpu 32 \
  --mode normal
```

### Batch directory of JSONs (batch MSA acceleration)

```bash
python run_af3_mmseqs.py \
  --input_dir /path/to/json_dir \
  --output_dir /path/to/out \
  --model_dir /path/to/af3_model_dir \
  --db_dir /path/to/af3_db_dir \
  --mmseqs2_binary_path /path/to/mmseqs \
  --mmseqs2_n_cpu 32 \
  --mode fast
```

### Run only one stage

Data pipeline only:

```bash
python run_af3_mmseqs.py \
  --json_path /path/to/input.json \
  --output_dir /path/to/out \
  --model_dir /path/to/af3_model_dir \
  --db_dir /path/to/af3_db_dir \
  --mmseqs2_binary_path /path/to/mmseqs \
  --run_inference false
```

Inference only (requires a `*_data.json` produced by the pipeline):

```bash
python run_af3_mmseqs.py \
  --json_path /path/to/job_data.json \
  --output_dir /path/to/out \
  --model_dir /path/to/af3_model_dir \
  --db_dir /path/to/af3_db_dir \
  --mmseqs2_binary_path /path/to/mmseqs \
  --run_data_pipeline false
```

---

## Parameters (most important)

### Inputs / Outputs

- `--json_path`: a single AlphaFold3 JSON (or a JSON list of jobs)
- `--input_dir`: directory containing `*.json` inputs (batch submit)
- `--output_dir`: output root directory; each job writes into `output_dir/<job_name>/`

### Stage control

- `--run_data_pipeline`: run MSA/template search (default: `true`)
- `--run_inference`: run structure prediction (default: `true`)
- `--num_diffusion_samples`: number of diffusion samples per seed (default: `5`)

### Model / databases / tools

- `--model_dir`: AlphaFold3 weights directory (obtain separately)
- `--db_dir`: directory containing AF3 databases (FASTA + mmseqs2 DB folders + mmcif repo)
- `--mmseqs2_binary_path`: path to `mmseqs`
- `--mmseqs2_n_cpu`: CPU threads for MMseqs2

### Template search

- `--template_search`: enable/disable template search (default: `true`)
- `--custom_template_fasta_path`: custom template FASTA (HMMsearch DB)
- `--custom_template_cif_dir`: mmCIF repository matching the custom template FASTA  
  Both custom template flags must be provided together.

### MSA databases selection

- `--default_msa_database`: comma-separated list of which default protein MSA DBs to use:
  - `sm`: small_bfd
  - `ur`: uniref90
  - `up`: uniprot
  - `mg`: mgnify
  - `na`: use none of the default DBs (requires `--custom_msa_database_path`)

### MMseqs2 pipeline mode

- `--mode normal`: full MMseqs2 pipeline (more steps; requires `MMseqs_createDB_normal.sh`)
- `--mode fast`: simplified MMseqs2 pipeline (fewer steps; compatible with either DB build script)

### Custom MSA databases

- `--custom_msa_database_path`: user-provided FASTA database path for additional MSA searches  
  - This flag can be passed **multiple times** to use multiple custom databases (both in `run_af3_mmseqs.py` and `run_intermediate.py`):

```bash
python run_af3_mmseqs.py \
  --json_path /path/to/input.json \
  --output_dir /path/to/out \
  --model_dir /path/to/af3_model_dir \
  --db_dir /path/to/af3_db_dir \
  --mmseqs2_binary_path /path/to/mmseqs \
  --custom_msa_database_path /path/to/custom1.fasta \
  --custom_msa_database_path /path/to/custom2.fasta
```

### Custom template databases

- `--custom_template_fasta_path`: FASTA used by HMMsearch for template candidates
- `--custom_template_cif_dir`: directory containing mmCIF structure files for those templates  

Both must be provided together.

---

## Examples

See `example_scripts/` for runnable command templates.

---

## Acknowledgements

- AlphaFold 3: `https://github.com/google-deepmind/alphafold3`
- MMseqs2: `https://github.com/soedinglab/MMseqs2`
- ColabFold: `https://github.com/sokrypton/ColabFold`
- AF3Complex: `https://github.com/Jfeldman34/AF3Complex`
- AlphaFast: `https://github.com/RomeroLab/alphafast`

---

## Notes / Potential improvements (no code changes made here)

None.
