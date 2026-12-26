#!/bin/sh
# usage: sh drive.sh N FIRST TOTAL CHUNKS
n=$1; first=$2; total=$3; chunks=$4
per=$(( (total + chunks - 1) / chunks ))
i=0
while [ $i -lt $chunks ]; do
  s=$(( first + i * per ))
  c=$per
  if [ $(( s + c )) -gt $(( first + total )) ]; then c=$(( first + total - s )); fi
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python six.py search $n $s $c runs/n${n}_$s.csv &
  i=$(( i + 1 ))
done
wait
