"""Coloca N ligandos en solucion sobre la cara superior del slab (serie de cobertura).
Uso: python place_n.py slab.gro lig.mol2 lig.json N SEMILLA salida.gro

Equivalente al modo 'sol' de place.py, pero con N copias: orientacion aleatoria,
posicion aleatoria en x,y (con imagen minima) y altura repartida en la columna de
agua, de modo que la adsorcion y la orientacion final sean resultado y no condicion
inicial. Ningun par de atomos pesados queda a menos de DMIN.
"""
import sys, json
import numpy as np

slab, mol2, js, nlig, seed, out = sys.argv[1:7]
N = int(nlig); seed = int(seed)
DMIN = 4.0          # A: separacion minima entre atomos PESADOS de ligandos distintos
DMIN_ALL = 3.0      # A: separacion minima entre atomos CUALESQUIERA (incluye H)
ZLO, ZHI = 10.0, 40.0   # A sobre la capa superior de Au donde se reparten los ligandos
rng = np.random.default_rng(seed)
info = json.load(open(js))

G = open(slab).read().split('\n')
n_au = int(G[1]); au = G[2:2 + n_au]
box = np.array([float(v) for v in G[2 + n_au].split()])
ztop = np.array([float(l[36:44]) for l in au]).max() * 10
BX, BY, BZ = box[:3] * 10

L = open(mol2).read().split('\n')
i0 = L.index('@<TRIPOS>ATOM')
i1 = next(i for i in range(i0 + 1, len(L)) if L[i].startswith('@<TRIPOS>'))
A = [l.split() for l in L[i0 + 1:i1]]
names = [a[1] for a in A]; resn = A[0][7][:5]
X0 = np.array([[float(a[2]), float(a[3]), float(a[4])] for a in A])
heavy = info['heavy']; pt = info['pterin']
X0 = X0 - X0[heavy].mean(0)

def rand_rot():
    q = rng.normal(size=4); q /= np.linalg.norm(q); a, b, c, d = q
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)],
                     [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                     [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])

zmax_ok = BZ - 15.0
placed, placed_heavy, placed_all = [], np.empty((0, 3)), np.empty((0, 3))
for i in range(N):
    for intento in range(20000):
        X = X0 @ rand_rot().T
        X[:, 0] += rng.uniform(0, BX) - X[heavy, 0].mean()
        X[:, 1] += rng.uniform(0, BY) - X[heavy, 1].mean()
        X[:, 2] += (ztop + rng.uniform(ZLO, ZHI)) - X[heavy, 2].min()
        if X[:, 2].max() > zmax_ok or X[heavy, 2].min() < ztop + 5.0:
            continue
        H = X[heavy]
        def sep(A, B):
            d = A[:, None, :] - B[None, :, :]
            d[..., 0] -= BX * np.round(d[..., 0] / BX)     # imagen minima en x, y
            d[..., 1] -= BY * np.round(d[..., 1] / BY)
            return np.linalg.norm(d, axis=2).min()
        if len(placed_heavy) and (sep(H, placed_heavy) < DMIN or sep(X, placed_all) < DMIN_ALL):
            continue
        placed.append(X)
        placed_heavy = np.vstack([placed_heavy, H])
        placed_all = np.vstack([placed_all, X])
        break
    else:
        raise SystemExit(f'no consegui colocar el ligando {i+1} de {N} sin solapar; '
                         f'baja N o amplia ZLO-ZHI')

nat = n_au + N * len(X0)
with open(out, 'w') as f:
    f.write(f'Au(111) + {N} x {resn} (sol, semilla {seed})\n{nat}\n')
    f.write('\n'.join(au) + '\n')
    k = n_au
    for m, X in enumerate(placed):
        res = (n_au + 1 + m) % 100000
        for nm, (x, y, z) in zip(names, X / 10):
            k += 1
            f.write(f'{res:5d}{resn:<5}{nm:>5}{k % 100000:5d}{x:8.3f}{y:8.3f}{z:8.3f}\n')
    f.write(f'{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n')

hs = [X[pt].mean(0)[2] - ztop for X in placed]
area = BX * BY / 100.0
print(f'{out}: {N} ligandos en solucion | area del slab {area:.1f} nm^2 | '
      f'cobertura {N/area:.2f} moleculas/nm^2')
print(f'   altura del centroide del pterin: {min(hs):.1f} - {max(hs):.1f} A sobre el Au')
