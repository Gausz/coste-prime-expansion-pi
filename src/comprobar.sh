#!/bin/bash
# Compara las dos ejecuciones: los terminos de a deben ser un prefijo exacto de los de b.
n=$(wc -l < a_terminos.txt)
if head -n $n b_terminos.txt | cmp -s - a_terminos.txt; then
  echo "OK: los $n terminos coinciden en ambas precisiones."
  echo "Records fiables (posicion valor):"; cat a_records.txt
else echo "DIFERENCIA: avisa a Claude"; fi
