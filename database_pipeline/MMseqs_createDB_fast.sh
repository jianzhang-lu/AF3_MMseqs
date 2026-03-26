eval "$(conda shell.bash hook)"
conda activate MMseqs2

BASE_DIR="/directory/to/restore_db"   # e.g. BASE_DIR="/home/user/Database"

DBNAME="example"   # e.g. The name of your custom database/AF3 database (suggest to be named as the prefix of your .fasta file)
FASTA_NAME="example.fasta" 

FASTA=${BASE_DIR}/${FASTA_NAME}    # The .fasta file should in the BASE_DIR and in the same directory as the mmseqs database folder.
DATA_DIR=${BASE_DIR}/${DBNAME}_mmseqs2    # The mmseqs database must be named with the 'mmseqs2' suffix
TMP_DIR="/path/to/tmp_dir"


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