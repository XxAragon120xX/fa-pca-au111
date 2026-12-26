#!/usr/bin/env python3
"""extraer.py - lee los .out y arma la tabla de convergencia de DeltaE_int.
Uso:  python3 extraer.py        (dentro de convergencia/)
DeltaE = E(A) - E(B) - E(C), igual que en produccion."""
import os, re, sys
RY = 13.605693122994
CONF = ['FA_V-Z-Pt', 'PCA_F-B', 'PCA_V-Z-COOH']
SETS = [('produccion', None), ('e70', 'e70'), ('k6', 'k6')]
REF = {'FA_V-Z-Pt': -1.516, 'PCA_F-B': -0.990, 'PCA_V-Z-COOH': -0.943}
def energy(fn):
    if not os.path.exists(fn): return None
    m = re.findall(r'^!\s+total energy\s+=\s+(-?[\d.]+)\s+Ry', open(fn, errors='ignore').read(), re.M)
    return float(m[-1]) if m else None
def dE(d):
    e = [energy(os.path.join(d, f'{s}.out')) for s in 'ABC']
    if any(v is None for v in e): return None
    return (e[0] - e[1] - e[2]) * RY
print(f"{'configuracion':<16}{'ajuste':<12}{'DeltaE (eV)':>14}{'vs produccion (meV)':>22}")
print('-' * 64)
rows = {}
for c in CONF:
    for label, sub in SETS:
        v = dE(os.path.join(c, sub)) if sub else REF.get(c)
        rows[(c, label)] = v
        base = rows.get((c, 'produccion'))
        d = '' if (v is None or base is None or label == 'produccion') else f'{(v-base)*1000:+.1f}'
        print(f"{c:<16}{label:<12}{'' if v is None else f'{v:>14.3f}'}{d:>22}")
print('-' * 64)
for label, _ in SETS:
    a, b = rows.get(('PCA_F-B', label)), rows.get(('PCA_V-Z-COOH', label))
    if a is not None and b is not None:
        print(f'separacion F-B menos V-Z-COOH, {label:<11}: {(a-b)*1000:+7.1f} meV')
