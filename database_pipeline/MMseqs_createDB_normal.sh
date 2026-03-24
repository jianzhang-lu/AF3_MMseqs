#!/bin/bash
set -euo pipefail

eval "$(conda shell.bash hook)" || true
# Activate your environment outside or set CONDA_ENV_PATH to auto-activate here.
if [ -n "${CONDA_ENV_PATH:-}" ]; then
  conda activate "${CONDA_ENV_PATH}"
fi

# ====================================================
# Required: directory containing the FASTA file.
: "${BASE_DIR:?Please export BASE_DIR (directory containing FASTA and output DB folder)}"

DBNAME="${DBNAME:-v6_95}"
FASTA_NAME="${FASTA_NAME:-${DBNAME}.fasta}"
MMSEQS2_BIN="${MMSEQS2_BIN:-mmseqs}"
THREADS="${THREADS:-32}"
TMP_DIR="${TMP_DIR:-./tmp}"

# ====================================================
FASTA=${BASE_DIR}/${FASTA_NAME}
DATA_DIR=${BASE_DIR}/${DBNAME}_mmseqs2


# (1) CPU Database
mkdir -p $DATA_DIR
chmod 754 $DATA_DIR
${MMSEQS2_BIN} createdb ${FASTA} ${DATA_DIR}/seqdb

# (2) Expandable Search Database

# Parameter choice is very important here, 
# generally we want to cluster to a low sequence identity however keep a high coverage.

# Without a high coverage, we might lose a domain in the representative sequence 
# and then not be able to find the domain in any of the members anymore, 
# since we always first need to match the cluster representative.

${MMSEQS2_BIN} cluster \
  ${DATA_DIR}/seqdb \
  ${DATA_DIR}/clu \
  ${TMP_DIR} \
  --min-seq-id 0.3 \
  -c 0.8

# Disable E-value threshold with -e inf, accept everything that was clustered
${MMSEQS2_BIN} align \
  ${DATA_DIR}/seqdb \
  ${DATA_DIR}/seqdb \
  ${DATA_DIR}/clu \
  ${DATA_DIR}/aln \
  -a -e inf
  
${MMSEQS2_BIN} result2profile \
  ${DATA_DIR}/seqdb \
  ${DATA_DIR}/seqdb \
  ${DATA_DIR}/aln \
  ${DATA_DIR}/prof
  
${MMSEQS2_BIN} profile2consensus \
  ${DATA_DIR}/prof \
  ${DATA_DIR}/cons
  
${MMSEQS2_BIN} prefixid ${DATA_DIR}/cons ${DATA_DIR}/${DBNAME}.tsv --tsv --threads ${THREADS}
${MMSEQS2_BIN} prefixid ${DATA_DIR}/seqdb ${DATA_DIR}/${DBNAME}_seq.tsv --tsv --threads ${THREADS}
${MMSEQS2_BIN} prefixid ${DATA_DIR}/seqdb_h ${DATA_DIR}/${DBNAME}_h.tsv --tsv --threads ${THREADS}
${MMSEQS2_BIN} prefixid ${DATA_DIR}/aln ${DATA_DIR}/${DBNAME}_aln.tsv --tsv --threads ${THREADS}
${MMSEQS2_BIN} tsv2exprofiledb ${DATA_DIR}/${DBNAME} ${DATA_DIR}/${DBNAME} --gpu 1

# (3) Index
${MMSEQS2_BIN} createindex ${DATA_DIR}/${DBNAME} ${TMP_DIR} --index-subset 2 --split 1 --threads ${THREADS}

# (4) Clean up tmp files
find "${DATA_DIR}" -maxdepth 1 -mindepth 1 ! -name "${DBNAME}*" -exec rm -rf {} +
