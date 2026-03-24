#!/bin/bash
#SBATCH -J AF3_mmseqs
#SBATCH --gpus=1
#SBATCH --cpus-per-gpu=8

export XLA_FLAGS="--xla_gpu_enable_triton_gemm=false"
# export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_CLIENT_MEM_FRACTION=0.95
export CUDA_VISIBLE_DEVICES=2,2

eval "$(conda shell.bash hook)"
# Activate your environment outside or set CONDA_ENV_PATH to auto-activate here.
if [ -n "${CONDA_ENV_PATH:-}" ]; then
  conda activate "${CONDA_ENV_PATH}"
fi

input_dir="$1"
output_dir="$2"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Required paths are provided via environment variables (avoid hard-coded absolute paths).
: "${MODEL_DIR:?Please export MODEL_DIR (AF3 parameters directory)}"
: "${DB_DIR:?Please export DB_DIR (database directory)}"
MMSEQS2_BIN="${MMSEQS2_BIN:-mmseqs}"
MODE="${MODE:-normal}"

for json_file in "$input_dir"/*.json; do
    if [ -f "$json_file" ]; then
        echo "Staring inference: $json_file"
        
        filename=$(basename "$json_file")
        
        python "${SCRIPT_DIR}/run_af3complex.py" \
            --model_dir "${MODEL_DIR}" \
            --db_dir "${DB_DIR}" \
            --mmseqs2_binary_path "${MMSEQS2_BIN}" \
            --num_diffusion_samples 5 \
            --mmseqs2_n_cpu 32 \
            --mode "${MODE}" \
            --json_path "$json_file" \
            --output_dir "$output_dir" \
            --run_data_pipeline false
        
        echo "Finish inference: $filename"
    fi
done
