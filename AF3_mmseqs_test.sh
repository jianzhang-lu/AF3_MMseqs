#!/bin/bash
#SBATCH -J AF3_mmseqs
#SBATCH --gpus=1
#SBATCH --cpus-per-gpu=8

export XLA_FLAGS="--xla_gpu_enable_triton_gemm=false"
# export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_CLIENT_MEM_FRACTION=0.95
export CUDA_VISIBLE_DEVICES=2,2

eval "$(conda shell.bash hook)"
conda activate /sfs/home/lujianzhang/miniconda3/envs/af3_mmseqs_test

input_dir="$1"
output_dir="$2"


for json_file in "$input_dir"/*.json; do
    if [ -f "$json_file" ]; then
        echo "Staring inference: $json_file"
        
        filename=$(basename "$json_file")
        
        python /sfs/home/lujianzhang/Software/AF3Complex_mmseqs/run_af3complex.py \
            --input_json_type="af3" \
            --model_dir "/sfs/home/lujianzhang/Software/AF3_mmseqs/AF3_paras" \
            --db_dir "/data1/xuchunfu_ssd1/ljz/Database/" \
            --mmseqs2_binary_path "/sfs/home/lujianzhang/miniconda3/envs/mmseqs/bin/mmseqs" \
            --num_diffusion_samples 5 \
            --mmseqs2_n_cpu 32 \
            --json_file_path="$json_file" \
            --output_dir="$output_dir" \
            --run_data_pipeline=false
        
        echo "Finish inference: $filename"
    fi
done

