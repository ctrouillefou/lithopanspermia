#!/usr/bin/env python3
# ============================================================================
# MELANIN-DNA — Phase 3B : cartes S_DNA, tests chimiques T1/T7, Monte-Carlo
# (protocole Article 1 phase3D : surface de réponse L2, 3 états, stats
#  conditionnelles, erreur d'interpolation vérifiée)
# Sorties : results/phase3b_*.csv + phase3b_summary.json
# ============================================================================
import sys, csv, json, time
import numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from melanin_dna_1d import solve, VERSION
from melanin_dna_level1 import (R_GAS, KREF_W, TREF_W, EA_W, EA_D, LAM_65,
                                T_ANCHOR, E_AP, F_PURINE)

OUT = Path(__file__).parent / 'results'
OUT.mkdir(exist_ok=True)
RNG = np.random.default_rng(42)

# --- scénarios cinétiques corrélés (poids = choix de scénario DÉCLARÉ) -------
def k_wet_alt(T):
    A = KREF_W * np.exp(121.3e3 / (R_GAS * TREF_W))     # Marrone 2010, tampon NaCl
    return A * np.exp(-121.3e3 / (R_GAS * T))

A1_mix = 0.5 * LAM_65 / (E_AP * F_PURINE) * np.exp(EA_D / (R_GAS * T_ANCHOR))
A2_mix = 0.5 * LAM_65 * np.exp(EA_W / (R_GAS * T_ANCHOR))
def k1_mix(T): return A1_mix * np.exp(-EA_D / (R_GAS * T))
def k2_mix(T): return A2_mix * np.exp(-EA_W / (R_GAS * T))

SCEN = [
    dict(key='A_wet',      w=0.50, kin='wet',     k1=None,    k2=None,    F_ads=1.0,  F_hyd=1.0,  thr=373.15,
         label='wet nominal (Ea=129.7 kJ/mol, pH 7.4)'),
    dict(key='B_wet_alt',  w=0.20, kin='wet',     k1=k_wet_alt, k2=None,  F_ads=1.0,  F_hyd=1.0,  thr=373.15,
         label='wet alt-buffer (Ea=121.3 kJ/mol, Marrone 2010)'),
    dict(key='C_dry_mix',  w=0.20, kin='dry_mix', k1=k1_mix,   k2=k2_mix, F_ads=1.0,  F_hyd=1.0,  thr=453.15,
         label='dry, allocation K1/K2 = 50/50 (bande Ea 79.5-129.7)'),
    dict(key='D_adsorb',   w=0.05, kin='wet',     k1=None,     k2=None,   F_ads=1e-2, F_hyd=1.0,  thr=373.15,
         label='wet + adsorption F_ads=1e-2 (protective bound)'),
    dict(key='E_hygro',    w=0.05, kin='wet',     k1=None,     k2=None,   F_ads=1.0,  F_hyd=10.0, thr=373.15,
         label='wet + hygroscopicity F_hyd=10 (deleterious bound)'),
]

def run_case(q, mat, scen, eps=0.8, nx=200, dt=0.1, L=0.02):
    r = solve(q, mat, scen['kin'], eps=eps, L=L, nx=nx, dt=dt,
              F_ads=scen['F_ads'], F_hyd=scen['F_hyd'],
              k1_override=scen['k1'], k2_override=scen['k2'])
    d = r['d50_1k']
    state = 'zero' if (d is not None and d == 0.0) else ('cens' if d is None else 'front')
    Tf = float(np.interp(d, r['x'], r['Tmax'])) if state == 'front' else np.nan
    return state, (d * 1e3 if state == 'front' else np.nan), Tf

print("=" * 78)
print("PHASE 3B — MELANIN-DNA : cartes, chimie T1/T7, Monte-Carlo")
print("=" * 78)

print("\n[1] Cartes S_DNA : d50 (mm) vs q — L=20 mm, nx=400, dt=0,05")
Q_G = np.linspace(100e3, 500e3, 9)
map_rows = []
print(f"    {'mat':>7} {'kin':>6} | " + " ".join(f"{q/1e3:6.0f}" for q in Q_G))
for mat in ('M1', 'M5b', 'M3_ser'):
    for kin in ('wet', 'dry_b'):
        vals50, vals100 = [], []
        for q in Q_G:
            r = solve(q, mat, kin, L=0.02, nx=400, dt=0.05)
            vals50.append(None if r['d50_1k'] is None else r['d50_1k'] * 1e3)
            vals100.append(None if r['d50_100'] is None else r['d50_100'] * 1e3)
        print(f"    {mat:>7} {kin:>6} | " + " ".join(
            "   NA" if v is None else f"{v:6.2f}" for v in vals50))
        for v50, v100, q in zip(vals50, vals100, Q_G):
            map_rows.append([mat, kin, q / 1e3, v50, v100])
with open(OUT / 'phase3b_maps.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['mat', 'kin', 'q_kWm2', 'd50_1kb_mm', 'd50_100bp_mm'])
    for r in map_rows:
        w.writerow([r[0], r[1], r[2], '' if r[3] is None else round(r[3], 3),
                    '' if r[4] is None else round(r[4], 3)])

print("\n[2] Tests chimiques (T1/T7) — M1, wet, q=300, L=20 mm, nx=400, dt=0,05")
base = solve(3e5, 'M1', 'wet', L=0.02, nx=400, dt=0.05)['d50_1k'] * 1e3
print(f"    référence (F_ads=1, F_hyd=1, e_AP=0.5) : d50_1kb = {base:.2f} mm")
chem_rows = [['F_ads', 1.0, base, 0.0]]
for F_ads in (0.1, 0.01, 0.001):
    r = solve(3e5, 'M1', 'wet', L=0.02, nx=400, dt=0.05, F_ads=F_ads)
    d = r['d50_1k'] * 1e3 if r['d50_1k'] is not None else np.nan
    print(f"    F_ads={F_ads:6.1e} : d50_1kb = {d:6.2f} mm (Δd50 = {d-base:+6.2f} mm)")
    chem_rows.append(['F_ads', F_ads, d, d - base])
r = solve(3e5, 'M1', 'wet', L=0.02, nx=400, dt=0.05, F_hyd=10.0)
d = r['d50_1k'] * 1e3
print(f"    F_hyd=10       : d50_1kb = {d:6.2f} mm (Δd50 = {d-base:+6.2f} mm, délétère)")
chem_rows.append(['F_hyd', 10.0, d, d - base])
for e_ap in (0.1, 0.5, 1.0):
    r = solve(3e5, 'M1', 'wet', L=0.02, nx=400, dt=0.05, E_AP=e_ap)
    d = r['d50_1k'] * 1e3
    print(f"    e_AP={e_ap:.1f}       : d50_1kb = {d:6.2f} mm (Δd50 = {d-base:+6.2f} mm)")
    chem_rows.append(['e_AP', e_ap, d, d - base])
with open(OUT / 'phase3b_chemistry.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['factor', 'value', 'd50_1kb_mm', 'dD50_mm'])
    for r in chem_rows:
        w.writerow([r[0], r[1], round(r[2], 3) if r[2] == r[2] else '',
                    round(r[3], 3) if r[3] == r[3] else ''])

print("\n[3] Monte-Carlo — surfaces de réponse L2 (M1, 8×8), N=20000")
EPS_G = np.array([0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95])
Q_G2 = np.linspace(100e3, 500e3, 8)
surf = {}
for s in SCEN:
    D = np.full((len(EPS_G), len(Q_G2)), np.nan)
    st = np.zeros((len(EPS_G), len(Q_G2)), dtype='U5')
    Tf = np.full((len(EPS_G), len(Q_G2)), np.nan)
    for i, eps in enumerate(EPS_G):
        for j, q in enumerate(Q_G2):
            st[i, j], dv, tf = run_case(q, 'M1', s, eps=eps)
            if st[i, j] == 'front':
                D[i, j] = dv; Tf[i, j] = tf
    surf[s['key']] = (D, st, Tf)
    print(f"    {s['key']:>10}: états zero={np.sum(st=='zero'):3d} front={np.sum(st=='front'):3d} "
          f"cens={np.sum(st=='cens'):3d}")

def interp(eps0, q0, D, st, Tf):
    ie = int(np.searchsorted(EPS_G, eps0)); jq = int(np.searchsorted(Q_G2, q0))
    i0, i1 = max(ie - 1, 0), min(ie, len(EPS_G) - 1)
    j0, j1 = max(jq - 1, 0), min(jq, len(Q_G2) - 1)
    corners = [st[i0, j0], st[i1, j0], st[i0, j1], st[i1, j1]]
    if all(c == 'zero' for c in corners):
        return 'zero', 0.0, np.nan
    if any(c == 'cens' for c in corners):
        return 'cens', np.nan, np.nan
    vals = [D[i, j] if st[i, j] == 'front' else 0.0 for i, j in
            ((i0, j0), (i1, j0), (i0, j1), (i1, j1))]
    t = (eps0 - EPS_G[i0]) / (EPS_G[i1] - EPS_G[i0]) if i1 > i0 else 0.0
    u = (q0 - Q_G2[j0]) / (Q_G2[j1] - Q_G2[j0]) if j1 > j0 else 0.0
    d = ((1 - t) * (1 - u) * vals[0] + t * (1 - u) * vals[1]
         + (1 - t) * u * vals[2] + t * u * vals[3])
    tv = [Tf[i, j] if st[i, j] == 'front' and not np.isnan(Tf[i, j]) else np.nan
          for i, j in ((i0, j0), (i1, j0), (i0, j1), (i1, j1))]
    tf = np.nan
    if not all(np.isnan(v) for v in tv):
        tw = [0.0 if np.isnan(v) else v for v in tv]
        ww = [(1 - t) * (1 - u), t * (1 - u), (1 - t) * u, t * u]
        ok = [k for k in range(4) if not np.isnan(tv[k])]
        tf = sum(ww[k] * tw[k] for k in ok) / sum(ww[k] for k in ok)
    return 'front', d, tf

print("\n    Précision d'interpolation (20 points L2 indépendants) :")
for s in SCEN:
    D, st, Tf = surf[s['key']]
    errs = []
    for _ in range(20):
        eps0 = RNG.uniform(0.5, 0.95)
        q0 = 10**RNG.uniform(np.log10(1e5), np.log10(5e5))
        state, d_interp, _ = interp(eps0, q0, D, st, Tf)
        st2, d_direct, _ = run_case(q0, 'M1', s, eps=eps0)
        if state == 'front' and st2 == 'front':
            errs.append(abs(d_interp - d_direct))
    print(f"    {s['key']:>10}: |err| moy = {np.mean(errs):.2f} mm, max = {np.max(errs):.2f} mm")

print("\n    Statistiques (N=20000 ; conditionnelles aux fronts) :")
N = 20000
eps = RNG.triangular(0.5, 0.8, 0.95, N)
q = 10**RNG.uniform(np.log10(1e5), np.log10(5e5), N)
keys = [s['key'] for s in SCEN]
wts = np.array([s['w'] for s in SCEN])
scen_idx = RNG.choice(len(SCEN), N, p=wts)
summary = {}
all_fronts = []
for k, s in enumerate(SCEN):
    m = scen_idx == k
    d50s = np.full(int(m.sum()), np.nan); tf = np.full(int(m.sum()), np.nan)
    state = np.zeros(int(m.sum()), dtype='U5')
    for i, idx in enumerate(np.nonzero(m)[0]):
        D, st, Tf = surf[s['key']]
        state[i], d50s[i], tf[i] = interp(eps[idx], q[idx], D, st, Tf)
    n_zero = int(np.sum(state == 'zero')); n_cens = int(np.sum(state == 'cens'))
    n_front = int(np.sum(state == 'front'))
    p0 = n_zero / len(state)
    dfr = d50s[state == 'front']; tff = tf[state == 'front']
    q5, q50, q95 = (np.quantile(dfr, p) for p in (0.05, 0.5, 0.95)) if n_front else (np.nan,) * 3
    frac_extrap = float(np.mean(tff > s['thr'])) if n_front else np.nan
    summary[s['key']] = dict(P_zero=p0, n_censored=n_cens, n_front=n_front,
                             q50_mm=float(q50), q5_mm=float(q5), q95_mm=float(q95),
                             mean_mm=float(np.mean(dfr)) if n_front else np.nan,
                             frac_extrapolated=frac_extrap,
                             label=s['label'], weight=s['w'])
    print(f"    {s['key']:>10}: P(d50=0)={p0:.3f} ; censuré={n_cens} ; fronts={n_front} ; "
          f"q50={q50:5.2f} [{q5:4.2f},{q95:5.2f}] mm ; mean={np.mean(dfr):5.2f} ; "
          f"extrapolé={frac_extrap*100:4.0f} %")
    all_fronts.append((s['key'], s['w'], dfr, tff, s['thr']))

with open(OUT / 'phase3b_summary.json', 'w') as f:
    json.dump({'campaign': 'phase3b', 'version': VERSION,
               'date': time.strftime('%Y-%m-%d %H:%M:%S'),
               'distributions': 'eps~triangular(0.5,0.8,0.95); q~logU[100,500] kW/m2; '
                                'weights scenario DECLARED (0.50/0.20/0.20/0.05/0.05)',
               'note': 'scenario analysis, not experimental probability propagation; '
                       'chemistry factors F_ads/F_hyd are bounded hypotheses',
               'scenarios': summary}, f, indent=2, ensure_ascii=False)
with open(OUT / 'phase3b_samples.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['eps', 'q_kWm2', 'scenario', 'state', 'd50_mm', 'T_front_K'])
    for k in range(0, N, 20):
        s = SCEN[scen_idx[k]]
        D, st, Tf = surf[s['key']]
        state, d50s, tf = interp(eps[k], q[k], D, st, Tf)
        w.writerow([round(eps[k], 3), round(q[k] / 1e3, 0), s['key'], state,
                    '' if np.isnan(d50s) else round(d50s, 2),
                    '' if np.isnan(tf) else round(tf, 1)])
print(f"\nSorties : {OUT}/phase3b_maps.csv + phase3b_chemistry.csv + "
      f"phase3b_summary.json + phase3b_samples.csv")
