# -*- coding: utf-8 -*-
# ==============================================================================
# 11b_especificidad_GSE5281_local.py
# ------------------------------------------------------------------------------
# Caso especial GSE5281: R y Python seleccionaron MUESTRAS DISTINTAS para este
# dataset (overlap 0 con etiquetas_permutadas.csv), así que las roturas NO se
# pueden reusar de R. Acá se generan en Python, sobre las muestras que
# PathIntegrate realmente usó, con la MISMA regla balanceada (mitad CTRL<->mitad
# CASE) y semillas espejo de R (1000+i). Mismo analizador que las corridas reales.
#
# Reanudable: salta las réplicas/ssPA ya hechos. Reusa cache_processed_datasets.pkl
# y cache_reactome.pkl (no baja nada). Escribe en resultados_pathintegrate/especificidad/
# para que la consolidación del script 11/10 lo tome junto con los otros 8 datasets.
#
# USO:  python 11b_especificidad_GSE5281_local.py
# ==============================================================================

import os, time, csv, tracemalloc, warnings, pickle, glob
from contextlib import contextmanager
import numpy as np, pandas as pd
import pathintegrate, sspa
from sklearn.cross_decomposition import PLSRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score
warnings.filterwarnings('ignore')

# ----------------------------- CONFIG -----------------------------------------
GSE          = 'GSE5281'
SEED         = 42
N_PERM       = 2000
P_NOM        = 0.05
VIP_MIN      = 1.0
TOP_N        = 20
SEMILLA_BASE = 1000          # réplica i -> semilla 1000+i (espejo de R / 00b)
N_REPS       = 20
SSPA_USAR    = ['zscore', 'kpca', 'svd']

OUT          = 'resultados_pathintegrate'
OUT_ESP      = os.path.join(OUT, 'especificidad')
REAL_GLOBAL  = os.path.join(OUT, 'resumen_global.csv')
CACHE_DATA   = 'cache_processed_datasets.pkl'
CACHE_REAC   = 'cache_reactome.pkl'
os.makedirs(OUT_ESP, exist_ok=True)

@contextmanager
def medir(bloque):
    tracemalloc.start(); t0 = time.perf_counter()
    try: yield
    finally:
        seg = time.perf_counter() - t0
        _, peak = tracemalloc.get_traced_memory(); tracemalloc.stop()
        print(f'[tiempo] {bloque}: {seg:.1f}s | {peak/1024**2:.0f} MB')

# ----------------------------- Cargar cachés ----------------------------------
with open(CACHE_DATA, 'rb') as f: processed_datasets = pickle.load(f)
with open(CACHE_REAC, 'rb') as f: mo_paths = pickle.load(f)
if GSE not in processed_datasets:
    raise SystemExit(f'{GSE} no está en {CACHE_DATA}; regenerá la caché primero.')

def resolver_sspa(cands):
    d = {}
    for n, ops in cands.items():
        for op in ops:
            if hasattr(sspa, op): d[n] = getattr(sspa, op); break
    return d
SSPA_METODOS = resolver_sspa({'zscore': ['sspa_zscore'], 'kpca': ['sspa_KPCA','sspa_kpca'],
                              'svd': ['sspa_SVD','sspa_svd']})
SSPA_METODOS = {k: v for k, v in SSPA_METODOS.items() if k in SSPA_USAR}

# ----------------------------- Estadística (idéntica al real) -----------------
def calcular_vip(model):
    T, W, Q = model.x_scores_, model.x_weights_, model.y_loadings_
    p, h = W.shape
    s = np.diag(T.T @ T @ Q.T @ Q); total = np.sum(s)
    if total == 0: return np.zeros(p)
    vips = np.zeros(p)
    for i in range(p):
        peso = np.array([(W[i, j] / np.linalg.norm(W[:, j]))**2 for j in range(h)])
        vips[i] = np.sqrt(p * (s @ peso) / total)
    return vips

def bh_fdr(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = p[o] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[o] = np.clip(q, 0, 1)
    return out

def cv_auc_n_componentes(Xp, y, max_comp=5, seed=SEED):
    y = np.asarray(y).astype(int)
    n_splits = min(5, int(np.min(np.bincount(y))))
    if n_splits < 2: return max(1, min(2, Xp.shape[1], Xp.shape[0] - 1))
    max_comp = min(max_comp, Xp.shape[0] - 2, Xp.shape[1])
    if max_comp < 1: return 1
    Xv = np.asarray(Xp); cv = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    mejor_k, mejor_auc = 1, -np.inf
    for k in range(1, max_comp + 1):
        aucs = []
        for tr, te in cv.split(Xv, y):
            pls = PLSRegression(n_components=k).fit(Xv[tr], y[tr])
            try: aucs.append(roc_auc_score(y[te], pls.predict(Xv[te]).ravel()))
            except ValueError: pass
        if aucs and np.mean(aucs) > mejor_auc: mejor_auc, mejor_k = np.mean(aucs), k
    return mejor_k

def vip_con_permutacion(Xp, y, n_comp, seed=SEED):
    Xv = np.asarray(Xp); y = np.asarray(y).astype(int)
    vip_obs = calcular_vip(PLSRegression(n_components=n_comp).fit(Xv, y))
    rng = np.random.default_rng(seed); cont = np.zeros(len(vip_obs))
    for _ in range(N_PERM):
        vip_p = calcular_vip(PLSRegression(n_components=n_comp).fit(Xv, rng.permutation(y)))
        cont += (vip_p >= vip_obs)
    pval = (cont + 1) / (N_PERM + 1)
    return vip_obs, pval, bh_fdr(pval)

def analizar_dataset(Xdf, ydf, etiqueta, sspa_fn):
    pi = pathintegrate.PathIntegrate(omics_data={'Microarray': Xdf}, metadata=ydf,
                                     pathway_source=mo_paths, sspa_scoring=sspa_fn, min_coverage=5)
    sv = pi.SingleView(model=PLSRegression, model_params={'n_components': 2})
    Xp = sv.sspa_scores; y = pi.labels.loc[Xp.index]
    Xp = Xp[Xp.var(axis=0)[Xp.var(axis=0) > 0.01].index]
    n_opt = cv_auc_n_componentes(Xp, y)
    vip, pval, fdr = vip_con_permutacion(Xp, y, n_opt)
    df = pd.DataFrame({'GSE': etiqueta, 'Pathway_ID': Xp.columns, 'VIP': vip,
                       'p_perm': pval, 'FDR': fdr, 'n_comp': n_opt})
    df['Pathway_Name'] = df['Pathway_ID'].map(mo_paths['Pathway_name'].to_dict()).fillna(df['Pathway_ID'])
    df['Sig_nominal'] = (df['p_perm'] <= P_NOM) & (df['VIP'] >= VIP_MIN)
    df['Sig_FDR']     = df['FDR'] <= 0.05
    return df.sort_values('VIP', ascending=False)

# ----------------------------- Rotura balanceada en Python --------------------
def romper_balanceado(y, seed):
    """Mitad de CTRL -> CASE y mitad de CASE -> CTRL (floor), como en R / 00b."""
    y = y.astype(int).copy()
    rng = np.random.default_rng(seed)
    idx0 = y[y == 0].index.to_numpy()   # CTRL
    idx1 = y[y == 1].index.to_numpy()   # CASE
    k0 = len(idx0) // 2; k1 = len(idx1) // 2
    flip0 = rng.choice(idx0, size=k0, replace=False)
    flip1 = rng.choice(idx1, size=k1, replace=False)
    yp = y.copy(); yp.loc[flip0] = 1; yp.loc[flip1] = 0
    return yp

def contar(df):
    sig_nom = int(((df['p_perm'] <= P_NOM) & (df['VIP'] >= VIP_MIN)).sum())
    sig_fdr = int((df['FDR'] <= 0.05).sum())
    return int(df['n_comp'].iloc[0]), len(df), sig_nom, sig_fdr, round(float(df['p_perm'].min()), 4)

# ----------------------------- Corrida reanudable -----------------------------
y_real = processed_datasets[GSE]['y']
X_full = processed_datasets[GSE]['X']
print(f'{GSE}: {X_full.shape[0]} muestras | CTRL={int((y_real==0).sum())} CASE={int((y_real==1).sum())}')

with medir(f'especificidad_{GSE}'):
    for i in range(1, N_REPS + 1):
        rep_id = f'rep{i:02d}'
        etiqueta = f'{GSE}_permutado_{rep_id}'
        yp = romper_balanceado(y_real, seed=SEMILLA_BASE + i)
        roto = {'X': X_full, 'y': yp}
        X_clean = roto['X'].loc[:, roto['X'].std() > 0].fillna(0)
        print(f'\n===== {etiqueta}  (CASE={int(yp.sum())}, CTRL={int((yp==0).sum())}) =====')
        filas = []
        for met, fn in SSPA_METODOS.items():
            outdir = os.path.join(OUT_ESP, met); os.makedirs(outdir, exist_ok=True)
            comp = os.path.join(outdir, f'{etiqueta}_COMPLETO.csv')
            if os.path.exists(comp):
                df = pd.read_csv(comp); n_opt, n_eval, sn, sf, pm = contar(df)
                print(f'  [ok-cache] {met} -> sig={sn}')
            else:
                try:
                    df = analizar_dataset(X_clean, yp, etiqueta, fn)
                    df.to_csv(comp, index=False)
                    df[df['Sig_nominal']].to_csv(os.path.join(outdir, f'{etiqueta}_SIGNIFICATIVAS.csv'), index=False)
                    df.head(TOP_N).to_csv(os.path.join(outdir, f'{etiqueta}_TOP{TOP_N}_VIP.csv'), index=False)
                    n_opt, n_eval, sn, sf, pm = contar(df)
                    print(f'  [corrido] {met} n_comp={n_opt} eval={n_eval} sig(p<=0.05&VIP>=1)={sn} FDR={sf} p_min={pm}')
                except Exception as e:
                    print(f'  [error] {met}: {e}'); continue
            filas.append({'Dataset': etiqueta, 'ssPA': met, 'n_comp': n_opt, 'Vias_Evaluadas': n_eval,
                          'Sig_p<=0.05_VIP>=1': sn, 'Sig_FDR<=0.05': sf, 'p_min': pm})
        if filas:
            pd.DataFrame(filas).to_csv(os.path.join(OUT_ESP, f'resumen_pathintegrate_{etiqueta}.csv'), index=False)

print(f'\n{GSE} terminado (o reanudable).')

# ----------------------------- Consolidación global ---------------------------
def consolidar():
    arch = sorted(glob.glob(os.path.join(OUT_ESP, 'resumen_pathintegrate_*permutado*.csv')))
    if not arch: print('No hay resúmenes para consolidar.'); return
    perm = pd.concat([pd.read_csv(a) for a in arch], ignore_index=True)
    partes = perm['Dataset'].str.split('_permutado_', n=1, expand=True)
    perm['Dataset_base'] = partes[0]; perm['FP'] = perm['Sig_p<=0.05_VIP>=1']
    perm['tasa_FP'] = perm['FP'] / perm['Vias_Evaluadas']
    agg = perm.groupby(['Dataset_base','ssPA']).agg(
        n_replicas=('FP','size'), FP_media=('FP','mean'), FP_mediana=('FP','median'),
        FP_sd=('FP','std'), FP_max=('FP','max'), tasa_FP_media=('tasa_FP','mean')
    ).reset_index().rename(columns={'Dataset_base':'Dataset'})
    if os.path.exists(REAL_GLOBAL):
        real = pd.read_csv(REAL_GLOBAL).rename(
            columns={'Sig_p<=0.05_VIP>=1':'n_sig_real','Vias_Evaluadas':'n_eval_real'})[
            ['Dataset','ssPA','n_sig_real','n_eval_real']]
        res = agg.merge(real, on=['Dataset','ssPA'], how='left')
        res['FDR_empirico'] = np.minimum(1.0, res['FP_media'] / res['n_sig_real'].replace(0, np.nan))
        res['senal_ruido']  = res['n_sig_real'] / res['FP_media'].clip(lower=1)
    else:
        print(f'[aviso] falta {REAL_GLOBAL}; se omiten n_sig_real/FDR_empirico/senal_ruido'); res = agg
    res['metodo'] = 'PathIntegrate'
    orden = {'zscore':0,'kpca':1,'svd':2}; res['_o'] = res['ssPA'].map(orden).fillna(99)
    res = res.sort_values(['Dataset','_o']).drop(columns='_o').round(4)
    res.to_csv(os.path.join(OUT_ESP, 'resumen_especificidad_pathintegrate.csv'), index=False)
    print('\n== Especificidad PathIntegrate (incluye GSE5281) ==')
    print(res.to_string(index=False))

consolidar()
print('\nListo. Salidas en:', os.path.abspath(OUT_ESP))
