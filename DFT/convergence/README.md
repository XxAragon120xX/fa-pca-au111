# Convergence of the interaction energy

Supporting the convergence test of Section S10 and Table S13 of the Supporting Information.

The production single-point calculations use a 60 Ry wavefunction / 600 Ry charge-density cutoff
and a 4×4×1 Monkhorst–Pack mesh. Two refinements are tested here, one parameter at a time:

| Directory | Setting |
| --- | --- |
| `e70/` | 70 Ry / 700 Ry cutoffs, 4×4×1 mesh |
| `k6/` | 60 Ry / 600 Ry cutoffs, 6×6×1 mesh |

Three configurations are covered: the most stable arrangement of each adsorbate
(`FA_V-Z-Pt`, `PCA_F-B`) and the one that competes most closely with the PCA minimum
(`PCA_V-Z-COOH`).

Each directory holds the same three single-point calculations as the rest of `DFT/`, with
`A` the complex, `B` the frozen slab and `C` the frozen adsorbate, all at the geometry of the
relaxed complex, with an SCF threshold of 10⁻⁸ Ry and `nosym = .true.`. `run_conv.sh` is the
submission script of that cell and `conv.log` its log.

Running

```
python3 extraer.py
```

from this directory reads the `.out` files and prints Table S13, including the deviation of each
setting from the production value and the energy separation between the F–B and V–Z–COOH
configurations of PCA. The production values themselves are not recomputed here; they are taken
from the main `DFT/` series and are hard-coded as the reference in `extraer.py`.
