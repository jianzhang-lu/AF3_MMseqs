eval "$(conda shell.bash hook)"
conda activate /xcfhome/jzlu/miniconda3/envs/MMseqs2-GPU/

# ====================================================
# BASE_DIR="/xcfhome/jzlu/Software/AF3_mmseqs2/public_databases/"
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

# (2) Expandable Search Database

# Parameter choice is very important here, 
# generally we want to cluster to a low sequence identity however keep a high coverage.

# Without a high coverage, we might lose a domain in the representative sequence 
# and then not be able to find the domain in any of the members anymore, 
# since we always first need to match the cluster representative.

mmseqs cluster \
  ${DATA_DIR}/seqdb \
  ${DATA_DIR}/clu \
  ${TMP_DIR} \
  --min-seq-id 0.3 \
  -c 0.8

# Disable E-value threshold with -e inf, accept everything that was clustered
mmseqs align \
  ${DATA_DIR}/seqdb \
  ${DATA_DIR}/seqdb \
  ${DATA_DIR}/clu \
  ${DATA_DIR}/aln \
  -a -e inf
  
mmseqs result2profile \
  ${DATA_DIR}/seqdb \
  ${DATA_DIR}/seqdb \
  ${DATA_DIR}/aln \
  ${DATA_DIR}/prof
  
mmseqs profile2consensus \
  ${DATA_DIR}/prof \
  ${DATA_DIR}/cons
  
mmseqs prefixid ${DATA_DIR}/cons ${DATA_DIR}/${DBNAME}.tsv --tsv --threads 32
mmseqs prefixid ${DATA_DIR}/seqdb ${DATA_DIR}/${DBNAME}_seq.tsv --tsv --threads 32
mmseqs prefixid ${DATA_DIR}/seqdb_h ${DATA_DIR}/${DBNAME}_h.tsv --tsv --threads 32
mmseqs prefixid ${DATA_DIR}/aln ${DATA_DIR}/${DBNAME}_aln.tsv --tsv --threads 32
mmseqs tsv2exprofiledb ${DATA_DIR}/${DBNAME} ${DATA_DIR}/${DBNAME} --gpu 1

# (3) Index
mmseqs createindex ${DATA_DIR}/${DBNAME} ${TMP_DIR} --index-subset 2 --split 1 --threads 32

# (4) Clean up tmp files
find "${DATA_DIR}" -maxdepth 1 -mindepth 1 ! -name "${DBNAME}*" -exec rm -rf {} +
