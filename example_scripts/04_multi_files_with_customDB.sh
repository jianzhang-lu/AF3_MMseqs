export XLA_FLAGS="--xla_gpu_enable_triton_gemm=false"
export XLA_CLIENT_MEM_FRACTION=0.95
export CUDA_VISIBLE_DEVICES=1,1

eval "$(conda shell.bash hook)"
conda activate af3_mmseqs

input_dir="$1"
output_dir="$2"

python /path/to/run_af3_mmseqs.py \
    --model_dir "/path/to/AF3_paras_dir/" \
    --db_dir "/path/to/database_dir/" \
    --mmseqs2_binary_path "/path/to/mmseqs_binary_file" \
    --default_msa_database "sm,ur" \
    --custom_msa_database_path "/path/to/test1.fasta" \
    --custom_msa_database_path "/path/to/test2.fasta" \
    --num_diffusion_samples 5 \
    --mmseqs2_n_cpu 32 \
    --input_dir "$input_dir" \
    --output_dir "$output_dir"

# e.g. --mmseqs2_binary_path /home/miniconda3/envs/mmseqs/bin/mmseqs

# --run_data_pipeline false/true
# --run_inference false/true
# --template_search false/true
# --mode normal/fast
# --num_diffusion_samples <int>

# --default_msa_database "sm,ur,up,mg"/"sm,ur"/"na"
## 'sm: small_bfd, ur: uniref90, up: uniprot, mg: mgnify.

# --custom_msa_database_path
