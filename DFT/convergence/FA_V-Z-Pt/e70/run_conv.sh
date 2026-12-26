#!/bin/bash
#SBATCH --partition=multi
#SBATCH --nodes=4
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=2
#SBATCH --mem=0
#SBATCH --time=1-00:00:00
#SBATCH --output=conv.log
#SBATCH --open-mode=append
# ---------------------------------------------------------------------------
# run_conv.sh - SCF A (complejo), B (slab) y C (molecula) de UNA configuracion
# y UN ajuste de convergencia. Se lanza dentro de convergencia/<conf>/<set>/
#     sbatch -J C_FA-VZPt-e70 run_conv.sh
# Salta las etapas ya terminadas, asi que se puede relanzar sin perder trabajo.
# ---------------------------------------------------------------------------
set -u
module load quantum-espresso/7.2 2>/dev/null
ulimit -s unlimited
MPI=${MPI:-"srun -n ${SLURM_NTASKS:-64}"}
PW=${PW:-pw.x}

for S in A B C; do
  if grep -q 'JOB DONE' "$S.out" 2>/dev/null; then
      echo "[$(date +%F_%T)] $S ya terminado, se salta"; continue
  fi
  echo "[$(date +%F_%T)] lanzando $S"
  $MPI $PW -in "$S.in" > "$S.out" 2>&1
  if ! grep -q 'JOB DONE' "$S.out"; then
      echo "[$(date +%F_%T)] ERROR: $S no termino. Revisa $S.out"; exit 1
  fi
done
echo "[$(date +%F_%T)] los tres SCF terminaron"
grep -H '^!    total energy' A.out B.out C.out
