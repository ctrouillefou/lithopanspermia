#!/usr/bin/env python3
# ============================================================================
# MELANIN-DNA — Extension 1 : composites M3/M3b au Monte-Carlo
# k_eff échantillonné dans les bornes de Wiener (k_norm ~ U[0,1], choix DÉCLARÉ) ;
# ρc_p additif. UN SEUL passage thermique par point (ε, q, k_norm) calcule les
# doses des 5 scénarios cinétiques (le champ T ne dépend pas de la cinétique).
# Surface 3-D (8×6×3), interpolation trilinéaire, 3 états, N=20000 par composite.
# Sorties : results/ext1_summary.json + ext1_samples.csv
# ============================================================================
import sys, csv, json, time
import numpy as np
from pathlib import Path
from scipy.linalg import solve_banded
sys.path.insert(0, str(Path(__file__).parent))
from melanin_dna_1d import VERSION
from melanin_dna_level1 import (R_GAS, SIGMA, T0, T_PEAK, SIGMA_T, T_END,
                                KREF_W, TREF_W, EA_W, EA_D, LAM_65, T_ANCHOR,
                                E_AP, F_PURINE, k_wet, k_ssb as k_ssb_full)

OUT = Path(__file__).parent / 'results'
OUT.mkdir(exist_ok=True)
RNG = np.random.default_rng(43)

EPS_G = np.array([0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95])
Q_G = np.linspace(100e3, 500e3, 6)
K_G = np.array([0.0, 0.5, 1.0])
COMPS = {'M3':  dict(k_ser=0.184, k_par=0.403, rho_cp=1.18e6,
                     name='melanin+montmorillonite 50/50'),
         'M3b': dict(k_ser=0.187, k_par=0.453, rho_cp=1.13e6,
                     name='melanin+CM2 50/50 (exploratoire)')}
SCEN = ['A_wet', 'B_wet_alt', 'C_dry_mix', 'D_adsorb', 'E_hygro']
W = np.array([0.50, 0.20, 0.20, 0.05, 0.05])

def k_wet_alt(T):
    A = KREF_W * np.exp(121.3e3 / (R_GAS * TREF_W))
    return A * np.exp(-121.3e3 / (R_GAS * T))
A1m = 0.5 * LAM_65 / (E_AP * F_PURINE) * np.exp(EA_D / (R_GAS * T_ANCHOR))
A2m = 0.5 * LAM_65 * np.exp(EA_W / (R_GAS * T_ANCHOR))
def k1_mix(T): return A1m * np.exp(-EA_D / (R_GAS * T))
def k2_mix(T): return A2m * np.exp(-EA_W / (R_GAS * T))

def heat_flux(t, q):
    return q * np.exp(-((t - T_PEAK) / SIGMA_T)**2)

def solve_all(q, eps, k_eff, rho_cp, L=0.02, nx=100, dt=0.1):
    """Un passage thermique → d50_1kb des 5 scénarios (dict)."""
    K, RC = k_eff, rho_cp
    dx = L / nx
    Kr = K * dt / (RC * dx * dx)
    T = np.full(nx, T0)
    Ts = T0
    lam_w = np.zeros(nx); lam_wa = np.zeros(nx)
    lam_1 = np.zeros(nx); lam_2 = np.zeros(nx)
    lam_ssb = np.zeros(nx)
    ab = np.zeros((3, nx))
    ab[0, 1:] = -Kr
    ab[1, :] = 1.0 + 2 * Kr
    ab[1, -1] = 1.0 + Kr
    ab[2, :-1] = -Kr
    d = np.empty(nx)
    t = 0.0
    while t < T_END - 1e-12:
        q_abs = eps * heat_flux(t, q)
        for _ in range(3):
            den = 1.0 + 2 * eps * SIGMA * Ts**3 * dx / K
            Aco = (dx / (2 * K)) * (q_abs + eps * SIGMA * (3 * Ts**4 + T0**4)) / den
            Bco = 1.0 / den
            ab[1, 0] = 1.0 + Kr + 2 * Kr * (1.0 - Bco)
            d[:] = T
            d[0] = T[0] + 2 * Kr * Aco
            Tn = solve_banded((1, 1), ab, d)
            Ts = Aco + Bco * Tn[0]
        T = Tn
        lam_w += k_wet(T) * dt
        lam_wa += k_wet_alt(T) * dt
        lam_1 += k1_mix(T) * dt
        lam_2 += k2_mix(T) * dt
        lam_ssb += k_ssb_full(T) * dt
        t += dt
    x = (np.arange(nx) + 0.5) * dx

    def front(lam):
        S = np.exp(-1000 * lam)
        above = S > 0.5
        if above.all():
            return 0.0
        if not above.any():
            return None
        i0 = int(np.argmax(above)); i1 = i0 - 1
        return x[i1] + (0.5 - S[i1]) * (x[i0] - x[i1]) / (S[i0] - S[i1])

    f0 = E_AP * F_PURINE
    return {'A_wet': front(f0 * lam_w),
            'B_wet_alt': front(f0 * lam_wa),
            'C_dry_mix': front(f0 * lam_1 + lam_2),
            'D_adsorb': front(1e-2 * f0 * lam_w),
            'E_hygro': front(10.0 * f0 * lam_w),
            'dry_b': front(lam_ssb)}

print("=" * 78)
print("EXTENSION 1 — composites M3/M3b au Monte-Carlo (bornes de Wiener)")
print("=" * 78)

t0 = time.time()
surf = {}
for ckey, comp in COMPS.items():
    for s in SCEN:
        surf[(ckey, s)] = (np.full((len(EPS_G), len(Q_G), len(K_G)), np.nan),
                            np.zeros((len(EPS_G), len(Q_G), len(K_G)), dtype='U5'))
    for i, eps in enumerate(EPS_G):
        for j, q in enumerate(Q_G):
            k_eff_pts = comp['k_ser'] + (comp['k_par'] - comp['k_ser']) * K_G
            res = [solve_all(q, eps, ke, comp['rho_cp']) for ke in k_eff_pts]
            for l, r in enumerate(res):
                for s in SCEN:
                    D, st = surf[(ckey, s)]
                    dval = r[s]
                    if dval is None:
                        st[i, j, l] = 'cens'
                    elif dval == 0.0:
                        st[i, j, l] = 'zero'
                    else:
                        st[i, j, l] = 'front'
                        D[i, j, l] = dval * 1e3
    for s in SCEN:
        D, st = surf[(ckey, s)]
        print(f"    {ckey} {s:>10}: zero={np.sum(st=='zero'):3d} "
              f"front={np.sum(st=='front'):3d} cens={np.sum(st=='cens'):3d}")
print(f"    (surfaces construites en {time.time()-t0:.0f} s)")

def interp3(eps0, q0, kn0, D, st):
    ie = int(np.searchsorted(EPS_G, eps0)); jq = int(np.searchsorted(Q_G, q0))
    lk = int(np.searchsorted(K_G, kn0))
    i0, i1 = max(ie - 1, 0), min(ie, len(EPS_G) - 1)
    j0, j1 = max(jq - 1, 0), min(jq, len(Q_G) - 1)
    l0, l1 = max(lk - 1, 0), min(lk, len(K_G) - 1)
    idx = [(i0, j0, l0), (i1, j0, l0), (i0, j1, l0), (i1, j1, l0),
           (i0, j0, l1), (i1, j0, l1), (i0, j1, l1), (i1, j1, l1)]
    corners = [st[a] for a in idx]
    if all(c == 'zero' for c in corners):
        return 'zero', 0.0
    if any(c == 'cens' for c in corners):
        return 'cens', np.nan
    t = (eps0 - EPS_G[i0]) / (EPS_G[i1] - EPS_G[i0]) if i1 > i0 else 0.0
    u = (q0 - Q_G[j0]) / (Q_G[j1] - Q_G[j0]) if j1 > j0 else 0.0
    v = (kn0 - K_G[l0]) / (K_G[l1] - K_G[l0]) if l1 > l0 else 0.0
    d = 0.0
    for (a, b, g) in idx:
        w = ((t if a == i1 else 1 - t) * (u if b == j1 else 1 - u)
             * (v if g == l1 else 1 - v))
        d += w * (D[a, b, g] if st[a, b, g] == 'front' else 0.0)
    return 'front', d

print("\n    Précision d'interpolation (10 points L2 indépendants par composite) :")
for ckey, comp in COMPS.items():
    errs = []
    for _ in range(10):
        eps0 = RNG.uniform(0.5, 0.95)
        q0 = 10**RNG.uniform(np.log10(1e5), np.log10(5e5))
        kn0 = RNG.uniform(0, 1)
        ke = comp['k_ser'] + (comp['k_par'] - comp['k_ser']) * kn0
        direct = solve_all(q0, eps0, ke, comp['rho_cp'])
        for s in SCEN:
            D, st = surf[(ckey, s)]
            state, d_int = interp3(eps0, q0, kn0, D, st)
            dv = direct[s]
            if state == 'front' and dv is not None and dv > 0:
                errs.append(abs(d_int - dv * 1e3))
    print(f"    {ckey}: |err| moy = {np.mean(errs):.2f} mm, max = {np.max(errs):.2f} mm")

N = 20000
summary = {}
all_rows = []
for ckey, comp in COMPS.items():
    eps = RNG.triangular(0.5, 0.8, 0.95, N)
    q = 10**RNG.uniform(np.log10(1e5), np.log10(5e5), N)
    kn = RNG.uniform(0, 1, N)
    scen_idx = RNG.choice(len(SCEN), N, p=W)
    states = np.zeros(N, dtype='U5')
    d50s = np.full(N, np.nan)
    for k, s in enumerate(SCEN):
        D, st = surf[(ckey, s)]
        m = scen_idx == k
        for ii in np.nonzero(m)[0]:
            states[ii], d50s[ii] = interp3(eps[ii], q[ii], kn[ii], D, st)
    agg = {}
    for k, s in enumerate(SCEN):
        m = scen_idx == k
        st_m = states[m]; d_m = d50s[m]
        n_zero = int(np.sum(st_m == 'zero')); n_cens = int(np.sum(st_m == 'cens'))
        n_front = int(np.sum(st_m == 'front'))
        dfr = d_m[st_m == 'front']
        q5, q50, q95 = (np.quantile(dfr, p) for p in (0.05, 0.5, 0.95)) if n_front else (np.nan,) * 3
        agg[s] = dict(P_zero=n_zero / len(st_m), n_cens=n_cens,
                      q50_mm=float(q50), q5_mm=float(q5), q95_mm=float(q95))
        print(f"    {ckey} {s:>10}: P(d50=0)={n_zero/len(st_m):.3f} ; "
              f"q50={q50:5.2f} [{q5:4.2f},{q95:5.2f}] mm")
    d_front = d50s[states == 'front']
    q50_all = float(np.quantile(d_front, 0.5))
    q5_all, q95_all = float(np.quantile(d_front, 0.05)), float(np.quantile(d_front, 0.95))
    print(f"    {ckey} TOUS scénarios : q50 = {q50_all:.2f} [{q5_all:.2f}, {q95_all:.2f}] mm ; "
          f"P(d50=0) global = {np.mean(states == 'zero'):.3f}")
    summary[ckey] = dict(name=comp['name'], P_zero_global=float(np.mean(states == 'zero')),
                         q50_mm=q50_all, q5_mm=q5_all, q95_mm=q95_all, per_scenario=agg)
    for k in range(0, N, 20):
        all_rows.append([ckey, round(eps[k], 3), round(q[k] / 1e3, 0), round(kn[k], 3),
                         SCEN[scen_idx[k]], states[k],
                         '' if np.isnan(d50s[k]) else round(d50s[k], 2)])

with open(OUT / 'ext1_summary.json', 'w') as f:
    json.dump({'campaign': 'extension1', 'version': VERSION,
               'date': time.strftime('%Y-%m-%d %H:%M:%S'),
               'note': 'k_eff ~ U[Wiener series, parallel] (non-informative microstructure, '
                       'declared); rho_cp additive; one thermal pass computes all 5 kinetic '
                       'scenarios; scenario analysis, not experimental probabilities',
               'results': summary}, f, indent=2, ensure_ascii=False)
with open(OUT / 'ext1_samples.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['comp', 'eps', 'q_kWm2', 'k_norm', 'scenario', 'state', 'd50_mm'])
    w.writerows(all_rows)
print(f"\nSorties : {OUT}/ext1_summary.json + ext1_samples.csv")
