# -*- coding: utf-8 -*-
# ==============================================================================
# PathIntegrate — Single-View PLS + VIP + permutación + BH-FDR
# ------------------------------------------------------------------------------
# Cambios de esta versión:
#   - N_PERM = 10000 (como en Wieder et al., 2024): el BH-FDR sobre ~2.300 vías
#     exige p-valores de hasta ~1e-4; con 1000 permutaciones el piso (1/1001) es
#     demasiado grueso y NINGUNA vía puede pasar FDR<=0.05 (de ahí los ceros).
#   - Una tabla POR DATASET (no una sola tabla común).
#   - Diagnóstico por dataset: p mínimo y nº de vías en el "piso" de permutación.
#   - Null AGRUPADO opcional (plan B): junta las VIP permutadas de todas las vías
#     en una sola distribución nula -> resolución mucho más fina con menos
#     permutaciones, de modo que incluso 1-2 vías fuertes puedan pasar el FDR.
#
# Salidas (en OUT/real/ y OUT/roto/):
#   <GSE>_COMPLETA.csv      -> todas las vías con VIP, p_perm, FDR, flags
#   <GSE>_FILTRADA_FDR.csv  -> solo FDR <= 0.05
#   resumen.csv             -> una fila por dataset (incluye diagnóstico)
#   tiempos_pathintegrate.csv -> tiempo + pico de RAM (Python) por bloque
# ==============================================================================

!pip install -q PathIntegrate GEOparse sspa pandas numpy scikit-learn

import os, time, csv, tracemalloc
from contextlib import contextmanager
import numpy as np, pandas as pd
import GEOparse, sspa, pathintegrate
from sklearn.cross_decomposition import PLSRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score

SCRIPT           = 'pathintegrate'
SEED             = 42
OUT              = 'resultados_pathintegrate'
NULL_AGRUPADO    = False     # <- poné True para usar el plan B (null agrupado)
N_PERM           = 10000     # permutaciones para el null POR VÍA (per-paper)
N_PERM_AGRUPADO  = 1000      # permutaciones para el null AGRUPADO (basta menos)
os.makedirs(OUT, exist_ok=True)

# ------------------------------------------------------------------------------
# Medición de tiempo y RAM (pico de Python)
# ------------------------------------------------------------------------------
@contextmanager
def medir(bloque):
    tracemalloc.start(); t0 = time.perf_counter()
    try:
        yield
    finally:
        seg = time.perf_counter() - t0
        _, peak = tracemalloc.get_traced_memory(); tracemalloc.stop()
        mb = peak / 1024**2
        archivo = f'tiempos_{SCRIPT}.csv'; nuevo = not os.path.exists(archivo)
        with open(archivo, 'a', newline='') as f:
            w = csv.writer(f)
            if nuevo: w.writerow(['script', 'bloque', 'tiempo_s', 'ram_MB_pico'])
            w.writerow([SCRIPT, bloque, round(seg, 3), round(mb, 1)])
        print(f'[tiempo] {bloque}: {seg:.1f}s | {mb:.0f} MB (pico Python)')

# ==============================================================================
# PARTE 1 — Descarga y preprocesamiento de los 9 datasets
# ==============================================================================
truth_table = pd.DataFrame({
    'GSE': ['GSE5281','GSE1297','GSE29221','GSE20153','GSE20164','GSE15568','GSE139993','GSE8762','GSE15471'],
    'group_keyword': ['disease state','group','description','disease state','diagnosis','genotype','source_name','sample group','sample'],
    'control_pattern': ['normal','Control','Non-diabetic','control','normal','non-CF','cardiac','control','normal'],
    'treatment_pattern': ['Alzheimer','Severe','Diabetic','Parkinson','Parkinson','CFTR D508','hepatic','HD patient','tumor'],
    'apply_log2': [True,True,True,True,True,True,False,False,False],
})

def cargar_datasets():
    processed = {}
    for _, row in truth_table.iterrows():
        gse_id = row['GSE']; print(f'--- {gse_id} ---')
        try:
            gse = GEOparse.get_GEO(geo=gse_id, destdir='./data', silent=True)
            meta = gse.phenotype_data
            target_col = next((c for c in meta.columns if row['group_keyword'].lower() in c.lower()), None)
            if not target_col: print('  no se hallo la columna de grupo'); continue
            mask = meta[target_col].str.contains(f"{row['control_pattern']}|{row['treatment_pattern']}", case=False, na=False)
            y = meta[mask][target_col].str.contains(row['treatment_pattern'], case=False).astype(int)
            exp = gse.pivot_samples('VALUE')[y.index]
            if row['apply_log2']: exp = np.log2(exp.clip(lower=0) + 1)
            gpl = gse.gpls[next(iter(gse.gpls))].table
            sym_col = next((c for c in gpl.columns if any(x in c.lower() for x in ['symbol','gene_assignment','gene_symbol'])), None)
            if sym_col:
                mapping = gpl.set_index('ID')[sym_col].astype(str).apply(lambda x: x.split('//')[0].strip().split(' ')[0])
                exp.index = exp.index.map(mapping)
                exp = exp[exp.index.notnull() & (exp.index != 'nan')]
                exp = exp.T.groupby(level=0).mean().T
            processed[gse_id] = {'X': exp.T, 'y': y}
            print(f'  OK: {exp.shape[0]} genes, {exp.shape[1]} muestras')
        except Exception as e:
            print(f'  error: {e}')
    return processed

with medir('descarga_datasets'):
    processed_datasets = cargar_datasets()

# Corrección específica de grupos para GSE29221 (diabetes)
if 'GSE29221' in processed_datasets:
    gse = GEOparse.get_GEO(geo='GSE29221', destdir='./data', silent=True)
    meta = gse.phenotype_data
    col = next((c for c in meta.columns if 'disease state' in c.lower()), None)
    if col:
        idx = processed_datasets['GSE29221']['X'].index
        y_new = meta.loc[idx, col].apply(lambda t: 0 if ('non' in str(t).lower() or 'control' in str(t).lower()) else 1)
        processed_datasets['GSE29221']['y'] = y_new
        print('GSE29221 corregido ->', dict(y_new.value_counts()))

import urllib.request
opener = urllib.request.build_opener()
opener.addheaders = [('User-Agent', 'Mozilla/5.0 (Windows NT 10.0; Win64; x64)')]
urllib.request.install_opener(opener)

with medir('descarga_reactome'):
    mo_paths = sspa.process_reactome(organism='Homo sapiens', download_latest=True,
                                     omics_type='multiomics', identifiers=['gene_symbol'], filepath='.')
print(f'Reactome: {len(mo_paths)} vias')

# ==============================================================================
# PARTE 2 — Estadística
# ==============================================================================
def calcular_vip(model):
    # VIP estándar para un PLSRegression ajustado (cumple sum(VIP^2)=p)
    T, W, Q = model.x_scores_, model.x_weights_, model.y_loadings_
    p, h = W.shape
    s = np.diag(T.T @ T @ Q.T @ Q)
    total = np.sum(s)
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
    # n_components por CV maximizando AUROC, SOBRE LAS PUNTUACIONES DE VÍA
    y = np.asarray(y).astype(int)
    n_min = int(np.min(np.bincount(y)))
    n_splits = min(5, n_min)
    if n_splits < 2:
        return max(1, min(2, Xp.shape[1], Xp.shape[0] - 1))
    max_comp = min(max_comp, Xp.shape[0] - 2, Xp.shape[1])
    if max_comp < 1: return 1
    Xv = np.asarray(Xp)
    cv = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    mejor_k, mejor_auc = 1, -np.inf
    for k in range(1, max_comp + 1):
        aucs = []
        for tr, te in cv.split(Xv, y):
            pls = PLSRegression(n_components=k).fit(Xv[tr], y[tr])
            try: aucs.append(roc_auc_score(y[te], pls.predict(Xv[te]).ravel()))
            except ValueError: pass
        if aucs and np.mean(aucs) > mejor_auc:
            mejor_auc, mejor_k = np.mean(aucs), k
    return mejor_k

def vip_con_permutacion(Xp, y, n_comp, null_agrupado=NULL_AGRUPADO, seed=SEED):
    """VIP observada + p-valor empírico por permutación de etiquetas + BH-FDR.
    - null POR VÍA (default): cada VIP se compara con su propia distribución nula (N_PERM).
    - null AGRUPADO (plan B): todas las VIP permutadas forman una única distribución
      nula (N_PERM_AGRUPADO); da resolución mucho más fina por vía."""
    Xv = np.asarray(Xp); y = np.asarray(y).astype(int)
    vip_obs = calcular_vip(PLSRegression(n_components=n_comp).fit(Xv, y))
    rng = np.random.default_rng(seed)

    if not null_agrupado:
        n_perm = N_PERM
        cont = np.zeros(len(vip_obs))
        for _ in range(n_perm):
            vip_p = calcular_vip(PLSRegression(n_components=n_comp).fit(Xv, rng.permutation(y)))
            cont += (vip_p >= vip_obs)
        pval = (cont + 1) / (n_perm + 1)
    else:
        n_perm = N_PERM_AGRUPADO
        pool = np.empty(n_perm * len(vip_obs))
        for b in range(n_perm):
            pool[b*len(vip_obs):(b+1)*len(vip_obs)] = calcular_vip(
                PLSRegression(n_components=n_comp).fit(Xv, rng.permutation(y)))
        pool.sort()
        ge = pool.size - np.searchsorted(pool, vip_obs, side='left')
        pval = (ge + 1) / (pool.size + 1)

    return vip_obs, pval, bh_fdr(pval), n_perm

def puntuaciones_de_via(Xdf, ydf):
    pi = pathintegrate.PathIntegrate(omics_data={'Microarray': Xdf}, metadata=ydf,
                                     pathway_source=mo_paths, sspa_scoring=sspa.sspa_zscore, min_coverage=5)
    sv = pi.SingleView(model=PLSRegression, model_params={'n_components': 2})   # fit descartable
    Xp = sv.sspa_scores
    y  = pi.labels.loc[Xp.index]
    return Xp, y

def analizar_dataset(Xdf, ydf, gse_id, null_agrupado=NULL_AGRUPADO):
    Xp, y = puntuaciones_de_via(Xdf, ydf)
    n_opt = cv_auc_n_componentes(Xp, y)
    vip, pval, fdr, n_perm = vip_con_permutacion(Xp, y, n_opt, null_agrupado=null_agrupado)
    df = pd.DataFrame({'GSE': gse_id, 'Pathway_ID': Xp.columns, 'VIP': vip,
                       'p_perm': pval, 'FDR': fdr, 'n_comp': n_opt})
    df['Pathway_Name']      = df['Pathway_ID'].map(mo_paths['Pathway_name'].to_dict()).fillna(df['Pathway_ID'])
    df['Es_Significativa']  = df['FDR'] <= 0.05
    df['VIP_mayor_igual_1'] = df['VIP'] >= 1.0
    return df, n_perm

# ==============================================================================
# PARTE 3 — Corrida con guardado POR DATASET + diagnóstico
# ==============================================================================
def correr_pathintegrate(datasets, etiqueta_bloque, subdir, null_agrupado=NULL_AGRUPADO):
    outdir = os.path.join(OUT, subdir); os.makedirs(outdir, exist_ok=True)
    perf = []
    with medir(etiqueta_bloque):
        for gse_id, data in datasets.items():
            try:
                X_clean = data['X'].loc[:, data['X'].std() > 0].fillna(0)
                df, n_perm = analizar_dataset(X_clean, data['y'], gse_id, null_agrupado=null_agrupado)

                # tablas POR DATASET
                df.to_csv(os.path.join(outdir, f'{gse_id}_COMPLETA.csv'), index=False)
                df[df['Es_Significativa']].to_csv(os.path.join(outdir, f'{gse_id}_FILTRADA_FDR.csv'), index=False)

                # diagnóstico
                pmin = float(df['p_perm'].min())
                piso = int((df['p_perm'] <= (1.0/(n_perm+1)) + 1e-12).sum()) if not null_agrupado else -1
                sig  = int(df['Es_Significativa'].sum())
                perf.append({'Dataset': gse_id, 'Componentes_PLS': int(df['n_comp'].iloc[0]),
                             'Vias_Evaluadas': len(df), 'p_min': pmin,
                             'Vias_en_piso': piso, 'Sig_FDR<=0.05': sig,
                             'VIP>=1': int(df['VIP_mayor_igual_1'].sum())})
                print(f"OK {gse_id}: n_comp={int(df['n_comp'].iloc[0])} | {len(df)} vías | "
                      f"p_min={pmin:.2e} | piso={piso} | sig={sig}")
            except Exception as e:
                print(f'error {gse_id}: {e}')
    perf_df = pd.DataFrame(perf)
    perf_df.to_csv(os.path.join(outdir, 'resumen.csv'), index=False)
    print(f'\n== Resumen ({subdir}) ==')
    print(perf_df.to_string(index=False))
    return perf_df

# ---- Datos REALES ----
perf_real = correr_pathintegrate(processed_datasets, 'pathintegrate_real', subdir='real')

# ==============================================================================
# PARTE 4 — Ruptura de etiquetas (especificidad) -> falsos positivos
# ==============================================================================
def romper_etiquetas(y, seed=SEED):
    y = y.copy()
    idx_c = np.array(y[y == 0].index); idx_t = np.array(y[y == 1].index)
    rng = np.random.default_rng(seed)
    if len(idx_c) > 1: y.loc[rng.choice(idx_c, len(idx_c)//2, replace=False)] = 1
    if len(idx_t) > 1: y.loc[rng.choice(idx_t, len(idx_t)//2, replace=False)] = 0
    return y

datasets_rotos = {g: {'X': d['X'], 'y': romper_etiquetas(d['y'])} for g, d in processed_datasets.items()}
perf_roto = correr_pathintegrate(datasets_rotos, 'pathintegrate_roto', subdir='roto')
