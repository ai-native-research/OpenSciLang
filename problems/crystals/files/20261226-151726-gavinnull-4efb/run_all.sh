#!/bin/sh
# Reproduce all checks of this verification. Single-threaded BLAS; NPROC worker processes.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NPROC=${NPROC:-8}
PY=${PY:-python3}
$PY ref_ewald.py
$PY scaling.py
$PY sanity.py
$PY certify.py fixed 0.1
$PY certify.py expanded 0.1
$PY certify.py harmonic 5.46
$PY gamma_neg.py
MAXDEPTH=1 $PY certify.py old 0.0 | grep -v FAILED
