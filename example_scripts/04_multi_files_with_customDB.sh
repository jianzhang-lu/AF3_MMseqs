export XLA_FLAGS="--xla_gpu_enable_triton_gemm=false"
export XLA_CLIENT_MEM_FRACTION=0.95
export CUDA_VISIBLE_DEVICES=1,1

eval "$(conda shell.bash hook)"
conda activate af3_mmseqs

input_dir="$1"
output_dir="$2"

python /sfs/home/lujianzhang/Software/AF3_mmseqs/run_af3_mmseqs.py \
    --model_dir "/sfs/home/lujianzhang/Software/AF3_mmseqs/AF3_paras/" \
    --db_dir "/data1/xuchunfu_ssd1/ljz/Database/" \
    --mmseqs2_binary_path "/sfs/home/lujianzhang/miniconda3/envs/mmseqs/bin/mmseqs" \
    --default_msa_database "sm,ur" \
    --custom_msa_database_path "/data1/xuchunfu_ssd1/ljz/Database/test.fasta" \
    --num_diffusion_samples 5 \
    --mmseqs2_n_cpu 32 \
    --input_dir "$input_dir" \
    --output_dir "$output_dir"

# --run_data_pipeline false/true
# --run_inference false/true
# --template_search false/true
# --mode normal/fast
# --num_diffusion_samples <int>

# --default_msa_database "sm,ur,up,mg"/"sm,ur"/"na"
## 'sm: small_bfd, ur: uniref90, up: uniprot, mg: mgnify.

# --custom_msa_database_path
