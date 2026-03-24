#!/bin/bash
set -euo pipefail

eval "$(conda shell.bash hook)" || true
# Activate your environment outside or set CONDA_ENV_PATH to auto-activate here.
if [ -n "${CONDA_ENV_PATH:-}" ]; then
  conda activate "${CONDA_ENV_PATH}"
fi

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

# (2) GPU Database
${MMSEQS2_BIN} makepaddedseqdb ${DATA_DIR}/seqdb ${DATA_DIR}/${DBNAME}

# (3) Index
${MMSEQS2_BIN} createindex ${DATA_DIR}/${DBNAME} ${TMP_DIR} --index-subset 2 --split 1 --threads ${THREADS}

# (4) Clean up tmp files
find "${DATA_DIR}" -maxdepth 1 -mindepth 1 ! -name "${DBNAME}*" -exec rm -rf {} +
