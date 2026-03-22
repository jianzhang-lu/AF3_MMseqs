eval "$(conda shell.bash hook)"
conda activate /xcfhome/jzlu/miniconda3/envs/MMseqs2-GPU/

BASE_DIR="/xcfhome/jzlu/Database"

DBNAME="v6_95"
FASTA_NAME="v6_95.fasta"

# ====================================================
FASTA=${BASE_DIR}/${FASTA_NAME}
DATA_DIR=${BASE_DIR}/${DBNAME}_mmseqs2
TMP_DIR="./tmp"


# (1) CPU Database
mkdir -p $DATA_DIR
chmod 754 $DATA_DIR
mmseqs createdb ${FASTA} ${DATA_DIR}/seqdb

# (2) GPU Database
mmseqs makepaddedseqdb ${DATA_DIR}/seqdb ${DATA_DIR}/${DBNAME}

# (3) Index
mmseqs createindex ${DATA_DIR}/${DBNAME} ${TMP_DIR} --index-subset 2 --split 1 --threads 32

# (4) Clean up tmp files
find "${DATA_DIR}" -maxdepth 1 -mindepth 1 ! -name "${DBNAME}*" -exec rm -rf {} +
