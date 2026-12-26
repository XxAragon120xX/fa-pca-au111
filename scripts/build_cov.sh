#!/bin/bash
# Serie de cobertura: FA3- sobre Au(111) en agua, con 4, 8 y 16 ligandos.
# Reutiliza prep/ (parametros del ligando y slab) que ya construyo build_au.sh.
#   ./build_cov.sh          -> construye cov04, cov08, cov16 y verifica con grompp
#   ./build_cov.sh lanzar   -> manda los 3 trabajos a la cola
set -e
set -o pipefail
B=${AU_BASE:-~/MD/Au_MD}; S=$B/scripts; M=$B/mdp; P=$B/prep
L=FA3
NS=(4 8 16)

if [ "$1" == "lanzar" ]; then
  for n in "${NS[@]}"; do d=$(printf "cov%02d" $n)
    [ -f $B/$d/sys.gro ] || { echo "ERROR: falta $d/sys.gro; corre primero ./build_cov.sh"; exit 1; }
  done
  for n in "${NS[@]}"; do d=$(printf "cov%02d" $n); (cd $B/$d && sbatch pipeline_au.sh); done
  squeue -u $USER; exit 0
fi

[ -f $P/$L/${L}_q.mol2 ] || { echo "ERROR: falta $P/$L/${L}_q.mol2 (corre build_au.sh primero)"; exit 1; }
[ -f $P/slab.gro ]       || { echo "ERROR: falta $P/slab.gro"; exit 1; }

if [ -z "$AMBER_LOCAL" ]; then
  source ~/miniconda3/etc/profile.d/conda.sh
  CB=$(conda info --base); AMB=""
  for e in $(conda env list | awk '!/^#/ && NF {print $1}'); do
    conda activate $e 2>/dev/null || continue
    command -v tleap >/dev/null && python -c "import parmed" 2>/dev/null && AMB=$e && break
    conda deactivate
  done
  [ -n "$AMB" ] || { echo "ERROR: no encuentro el entorno de AmberTools"; exit 1; }
  module load gromacs/2022.5 2>/dev/null || true
fi
GMX=${GMX:-$(command -v gmx_mpi || command -v gmx)}
NAU=$(sed -n '2p' $P/slab.gro)
echo "== GROMACS: $GMX | slab: $NAU atomos de Au"

for n in "${NS[@]}"; do
  NAME=$(printf "cov%02d" $n)
  D=$B/$NAME; mkdir -p $D; cd $D
  echo "== $NAME ($n x $L)"
  python $S/place_n.py $P/slab.gro $P/$L/${L}_q.mol2 $P/$L/$L.json $n 1 start.gro | sed 's/^/   /'
  $GMX solvate -cp start.gro -cs spc216.gro -o solv.gro > solvate.log 2>&1
  python $S/clean_water.py solv.gro solv_w.gro | sed 's/^/   /'
  NW=$(awk 'NR>2 && substr($0,6,3)=="WAT" && substr($0,11,5)=="    O"' solv_w.gro | wc -l)
  python $S/topo_n.py $P/$L/base.top $L $NAU $NW sys.top $n | sed 's/^/   /'
  python $S/index.py solv_w.gro $L idx0.ndx > /dev/null
  $GMX grompp -f $M/ions.mdp -c solv_w.gro -p sys.top -n idx0.ndx -o ions.tpr -maxwarn 1 > grompp_ions.log 2>&1
  echo WAT | $GMX genion -s ions.tpr -n idx0.ndx -o sys.gro -p sys.top -pname Na+ -nname Cl- -neutral -conc 0.15 > genion.log 2>&1
  python $S/fix_ion_names.py sys.gro
  python $S/index.py sys.gro $L index.ndx | sed 's/^/   /'
  echo "   moleculas: $(sed -n '/molecules/,$p' sys.top | grep -v -E '^\[|^;' | awk 'NF{printf "%s %s  ",$1,$2}')"
  if $GMX grompp -f $M/em.mdp -c sys.gro -p sys.top -n index.ndx -o check.tpr > grompp_check.log 2>&1; then
    echo "   grompp OK: $(grep -o 'System has non-zero total charge.*' grompp_check.log || echo 'carga total 0')"
  else
    echo "   ERROR en grompp, ver $D/grompp_check.log:"; grep -A6 -E "ERROR|Fatal" grompp_check.log | head -20; exit 1
  fi
  rm -f check.tpr mdout.mdp ions.tpr \#*
  cp $M/{em,nvt,npt,md}.mdp $B/pipeline_au.sh .
  sed -i "s/^#SBATCH --job-name=.*/#SBATCH --job-name=$NAME/" pipeline_au.sh
done
echo "== listo. Si todo esta bien:  ./build_cov.sh lanzar"
