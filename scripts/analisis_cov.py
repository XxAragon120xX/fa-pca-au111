"""Analisis de la serie de cobertura: N ligandos de FA o PCA sobre Au(111) en agua.
Uso (entorno mda), desde ~/MD/Au_MD:   python scripts/analisis_cov.py cov04 cov08 cov16 fa3_sol1

Extiende analisis_au.py a N moleculas. Todas las definiciones son identicas a las de
aquel script (H_CONTACT, H_ADS, H_RECOG, cara mas cercana del slab, angulo del plano de
la pterina), de modo que el punto N=1 de la curva de cobertura se puede recalcular con
ESTE mismo script sobre fa3_sol1/2/3 y es directamente comparable.

v2 (dic. 2026): separa las moleculas ADSORBIDAS de las que se quedan EN SOLUCION y
promedia cada poblacion por separado. En las coberturas altas solo una fraccion de los
ligandos llega al oro; promediar todo junto mezcla dos poblaciones distintas y da una
altura media que no describe a ninguna de las dos. El criterio esta en una sola linea
(F_ADS) para poder cambiarlo y rehacer la tabla.

Salida en <corrida>/an_cov/: resumen.txt, serie.csv (series temporales, promediadas
sobre todas las moleculas y sobre las adsorbidas) y por_molecula.csv (ultimo tramo,
una fila por molecula, con su clase).
"""
import os, sys, json, warnings
import numpy as np
import MDAnalysis as mda
warnings.filterwarnings('ignore')

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
H_CONTACT = 3.5     # A: atomo pesado "en contacto" con el oro
H_ADS     = 4.0     # A: umbral de adsorcion por fotograma (igual que en analisis_au.py)
H_RECOG   = 15.0    # A: altura minima del pterin compatible con el reconocimiento por FRa
F_ADS     = 0.5     # fraccion del ultimo tramo adsorbida para clasificar la molecula


def gro_atoms(fn):
    G = open(fn).read().split('\n'); n = int(G[1])
    A = [(int(l[0:5]), l[5:10].strip(), l[10:15].strip(),
          float(l[20:28])*10, float(l[28:36])*10, float(l[36:44])*10) for l in G[2:2+n]]
    box = np.array([float(v) for v in G[2+n].split()[:3]])*10
    return A, box


def _stat(v):
    """media +- desviacion de un bloque, o '-' si la poblacion esta vacia."""
    return f'{v.mean():.2f} +- {v.std():.2f}' if v.size else '      -'


def analizar(run):
    D = os.path.join(B, run); out = os.path.join(D, 'an_cov'); os.makedirs(out, exist_ok=True)
    gro = 'npt.gro' if os.path.exists(os.path.join(D, 'npt.gro')) else 'sys.gro'
    A, box = gro_atoms(os.path.join(D, gro))
    zau = np.array([a[5] for a in A if a[1] == 'AU'])
    zs = np.sort(zau); cuts = np.where(np.diff(zs) > 1.0)[0]
    capas = np.split(zs, cuts+1)
    ztop, zbot = capas[-1].mean(), capas[0].mean()

    lig = [a for a in A if a[1] not in ('AU', 'WAT', 'Na+', 'Cl-')]
    if not lig: raise SystemExit(f'{run}: no encuentro atomos de ligando en {gro}')
    resn = lig[0][1]
    # agrupar por numero de residuo, conservando el orden del fichero
    orden, grupos = [], {}
    for k, a in enumerate(lig):
        grupos.setdefault(a[0], []).append(k)
        if a[0] not in orden: orden.append(a[0])
    mols = [np.array(grupos[r]) for r in orden]
    N = len(mols); napm = len(mols[0])
    if any(len(m) != napm for m in mols):
        raise SystemExit(f'{run}: los residuos de ligando no tienen el mismo numero de atomos')

    info = json.load(open(os.path.join(B, 'prep', resn, f'{resn}.json')))
    heavy = np.array(info['heavy']); pt = np.array(info['pterin'])

    pdb = os.path.join(out, 'lig.pdb')
    with open(pdb, 'w') as f:
        for i, (ri, rn, an, x, y, z) in enumerate(lig, 1):
            f.write(f'HETATM{i:5d} {an:<4} {rn:<3} A{ri%10000:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00\n')
        f.write('END\n')
    u = mda.Universe(pdb, os.path.join(D, 'md.xtc'))
    if u.atoms.n_atoms != N*napm:
        raise SystemExit(f'{run}: el xtc tiene {u.atoms.n_atoms} atomos y esperaba {N*napm} '
                         f'({N} x {napm}). Revisa compressed-x-grps en md.mdp.')

    T, HP, ANG, ADS, HMIN = [], [], [], [], []
    for ts in u.trajectory:
        Xall = u.atoms.positions.copy()
        L = ts.dimensions[:3] if ts.dimensions is not None else box
        hp_f, ang_f, ads_f, hmin_f = [], [], [], []
        for idx in mols:
            X = Xall[idx]
            X = X[0] + (X - X[0]) - L*np.round((X - X[0])/L)   # molecula entera
            cz = X[heavy, 2].mean()
            dtop = (cz - ztop) % L[2]; dbot = (zbot - cz) % L[2]
            if dtop <= dbot:
                h = ((X[:, 2] - ztop + L[2]/2) % L[2]) - L[2]/2
            else:
                h = ((zbot - X[:, 2] + L[2]/2) % L[2]) - L[2]/2
            hp_f.append(h[pt].mean())
            hmin_f.append(h[heavy].min())
            ads_f.append(h[heavy].min() < H_ADS)
            P = X[pt] - X[pt].mean(0); nrm = np.linalg.svd(P)[2][2]
            ang_f.append(np.degrees(np.arccos(abs(nrm[2]))))
        T.append(ts.time/1000); HP.append(hp_f); ANG.append(ang_f)
        ADS.append(ads_f); HMIN.append(hmin_f)
    T = np.array(T); HP = np.array(HP); ANG = np.array(ANG)
    ADS = np.array(ADS); HMIN = np.array(HMIN)

    last = T >= T[-1]-100 if T[-1] > 150 else T >= T[-1]/2

    # --- clasificacion por molecula sobre el ultimo tramo -------------------
    f_ads = ADS[last].mean(0)                 # fraccion de frames adsorbida, por molecula
    es_ads = f_ads >= F_ADS                   # mascara de moleculas adsorbidas
    n_ads = int(es_ads.sum())
    i_ads = np.where(es_ads)[0]; i_sol = np.where(~es_ads)[0]

    # series temporales: todas, y solo las adsorbidas (si no hay, queda NaN)
    hp_ads_t = HP[:, i_ads].mean(1) if n_ads else np.full(len(T), np.nan)
    ang_ads_t = ANG[:, i_ads].mean(1) if n_ads else np.full(len(T), np.nan)
    np.savetxt(os.path.join(out, 'serie.csv'),
               np.column_stack([T, HP.mean(1), ANG.mean(1), ADS.mean(1)*100, hp_ads_t, ang_ads_t]),
               delimiter=',', fmt='%.3f',
               header='t_ns,h_pterina_media_todas,angulo_pterina_medio_todas,pct_adsorbidas,'
                      'h_pterina_media_adsorbidas,angulo_pterina_medio_adsorbidas', comments='')
    np.savetxt(os.path.join(out, 'por_molecula.csv'),
               np.column_stack([np.arange(1, N+1), HP[last].mean(0), ANG[last].mean(0),
                                HMIN[last].mean(0), f_ads*100, es_ads.astype(int)]),
               delimiter=',', fmt='%.3f',
               header='molecula,h_pterina,angulo_pterina,h_min_ligando,pct_frames_adsorbida,adsorbida',
               comments='')

    area = box[0]*box[1]/100.0
    hp_a = HP[last][:, i_ads]; ang_a = ANG[last][:, i_ads]; hmin_a = HMIN[last][:, i_ads]
    hp_s = HP[last][:, i_sol]; ang_s = ANG[last][:, i_sol]
    L_ = [f'== {run} ({N} x {resn}, {len(T)} frames, {T[-1]:.1f} ns)',
          f'cobertura: {N/area:.3f} moleculas/nm^2 (area del slab {area:.1f} nm^2)',
          f'ultimo tramo: t >= {T[last][0]:.0f} ns ({last.sum()} frames)',
          f'criterio: molecula adsorbida si algun atomo pesado esta a < {H_ADS:.1f} A del oro '
          f'en >= {F_ADS*100:.0f} % del ultimo tramo', '',
          f'moleculas adsorbidas: {n_ads} de {N} ({100*n_ads/N:.0f} %)'
          + (f'   ->  {n_ads/area:.3f} moleculas/nm^2 efectivas' if n_ads else ''), '',
          '                                   adsorbidas        en solucion         todas',
          f'  altura pterina (A)           {_stat(hp_a):>14}  {_stat(hp_s):>16}  {_stat(HP[last]):>14}',
          f'  angulo pterina (grados)      {_stat(ang_a):>14}  {_stat(ang_s):>16}  {_stat(ANG[last]):>14}',
          f'  altura minima ligando (A)    {_stat(hmin_a):>14}  {_stat(HMIN[last][:, i_sol]):>16}  {_stat(HMIN[last]):>14}',
          '',
          f'fraccion de frames-molecula con la pterina a >= {H_RECOG:.0f} A:',
          f'  adsorbidas: ' + (f'{100*np.mean(hp_a >= H_RECOG):.2f} %' if n_ads else '-')
          + f'   |  todas: {100*np.mean(HP[last] >= H_RECOG):.2f} %',
          '', 'por molecula (ultimo tramo):',
          '  mol   h_pterina (A)   angulo (grados)   h_min (A)   frames ads. (%)   clase']
    for i in range(N):
        L_.append(f'  {i+1:3d} {HP[last][:, i].mean():10.2f} {ANG[last][:, i].mean():15.0f} '
                  f'{HMIN[last][:, i].mean():13.2f} {f_ads[i]*100:15.1f}   '
                  f'{"adsorbida" if es_ads[i] else "en solucion"}')
    if n_ads == 0:
        L_ += ['', 'AVISO: ninguna molecula cumple el criterio de adsorcion en este tramo;',
               '       las columnas de "adsorbidas" quedan vacias.']
    txt = '\n'.join(L_)
    open(os.path.join(out, 'resumen.txt'), 'w').write(txt+'\n'); print(txt+'\n')


for r in sys.argv[1:]:
    analizar(r)
