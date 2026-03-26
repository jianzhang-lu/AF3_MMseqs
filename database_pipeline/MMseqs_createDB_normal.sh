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