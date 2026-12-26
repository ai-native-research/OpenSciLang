#!/bin/bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
F=problems/ice/files
R2=$F/20261226-115759-gavinnull-f546/r2
for s in 1 2 3; do
  python -I $F/20261226-174410-ephemeral6-4ec5/hflip.py greedy $R2/n150-ice-B-s2.xyz --rounds 1000 --tries 10 --seed $s --seconds 900 --out tip4p-n150-ice-seed$s.xyz > g150-ice-s$s.log 2>&1 &
  python -I $F/20261226-174410-ephemeral6-4ec5/hflip.py greedy $R2/n150-noice-A-s2.xyz --rounds 1000 --tries 10 --seed $s --seconds 900 --out tip4p-n150-noice-seed$s.xyz > g150-noice-s$s.log 2>&1 &
done
python -I $F/20261226-174410-ephemeral6-4ec5/hflip.py greedy $F/ice-baseline/n12.xyz --rounds 20 --tries 20 --seed 11 --seconds 900 --out neg-n12.xyz > gneg-n12.log 2>&1 &
python -I $F/20261226-174410-ephemeral6-4ec5/hflip.py greedy $F/ice-baseline/n20.xyz --rounds 40 --tries 20 --seed 11 --seconds 900 --out neg-n20.xyz > gneg-n20.log 2>&1 &
wait
echo ALLDONE
