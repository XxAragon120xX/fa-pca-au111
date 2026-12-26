#!/bin/bash
# Lanza las 6 combinaciones (3 configuraciones x 2 ajustes). Ejecutar en convergencia/
for C in FA_V-Z-Pt PCA_F-B PCA_V-Z-COOH; do
  for S in e70 k6; do
    cp run_conv.sh "$C/$S/"
    ( cd "$C/$S" && sbatch -J "cv_${C}_${S}" run_conv.sh )
  done
done
squeue -u "$USER"
