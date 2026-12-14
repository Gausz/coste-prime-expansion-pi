#!/bin/bash
# Lanza dos calculos a la vez con precisiones distintas (comprobacion cruzada).
BITS=${1:-10000000}
BITS2=$((BITS + BITS/20))
gcc -O2 coste_rec.c -o coste_rec -lmpfr -lgmp || exit 1
nohup ./coste_rec $BITS a > a_log.txt 2>&1 &
nohup ./coste_rec $BITS2 b > b_log.txt 2>&1 &
echo "Lanzados: $BITS y $BITS2 bits. Mira el progreso con: tail a_log.txt"
