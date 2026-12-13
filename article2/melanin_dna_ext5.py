#!/usr/bin/env python3
# ============================================================================
# MELANIN-DNA — Cohérence revue GPT3000 (point 1) : Monte-Carlo conditionnel
# sur la branche de RÉFÉRENCE dry_b (seule branche dont les fronts tombent dans
# un régime cinétique documenté). M1 + composites M3/M3b (bornes de Wiener,
# k_norm ~ U[0,1]). Surface (ε × q × k_norm), interpolation trilinéaire,
# N=20000 par matériau. Aucune pondération de scénario : un seul régime cinétique.
# Sorties : results/ext5_dryb_summary.json
# ============================================================================
import sys, csv, json, time
import numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from melanin_dna_ext1 import interp3, EPS_G, Q_G, K_G, COMPS, solve_all, VERSION  # noqa

OUT = Path(__file__).parent / 'results'
OUT.mkdir(exist_ok=True)
RNG = np.random.default_rng(44)

M1_COMP = dict(k_ser=0.106, k_par=0.106, rho_cp=0.357e6, name='melanin')
MATS = {'M1': M1_COMP, **COMPS}

print("=" * 78)
print("MONTE-CARLO CONDITIONNEL dry_b (branche de référence) — M1, M3, M3b")
print("=" * 78)
t0 = time.time()
surf = {}
for ckey, comp in MATS.items():
    D = np.full((len(EPS_G), len(Q_G), len(K_G)), np.nan)
    st = np.zeros((len(EPS_G), len(Q_G), len(K_G)), dtype='U5')
    for i, eps in enumerate(EPS_G):
        for j, q in enumerate(Q_G):
            k_eff_pts = comp['k_ser'] + (comp['k_par'] - comp['k_ser']) * K_G
            res = [solve_all(q, eps, ke, comp['rho_cp']) for ke in k_eff_pts]
            for l, r in enumerate(res):
                dval = r['dry_b']
                if dval is None:
                    st[i, j, l] = 'cens'
                elif dval == 0.0:
                    st[i, j, l] = 'zero'
                else:
                    st[i, j, l] = 'front'
                    D[i, j, l] = dval * 1e3
    surf[ckey] = (D, st)
    print(f"    {ckey}: zero={np.sum(st=='zero'):3d} front={np.sum(st=='front'):3d} "
          f"cens={np.sum(st=='cens'):3d}")
print(f"    (surfaces construites en {time.time()-t0:.0f} s)")

N = 20000
summary = {}
for ckey, comp in MATS.items():
    D, st = surf[ckey]
    eps = RNG.triangular(0.5, 0.8, 0.95, N)
    q = 10**RNG.uniform(np.log10(1e5), np.log10(5e5), N)
    kn = RNG.uniform(0, 1, N)
    states = np.zeros(N, dtype='U5')
    d50s = np.full(N, np.nan)
    for ii in range(N):
        states[ii], d50s[ii] = interp3(eps[ii], q[ii], kn[ii], D, st)
    n_zero = int(np.sum(states == 'zero')); n_cens = int(np.sum(states == 'cens'))
    n_front = int(np.sum(states == 'front'))
    dfr = d50s[states == 'front']
    q5, q50, q95 = (np.quantile(dfr, p) for p in (0.05, 0.5, 0.95))
    summary[ckey] = dict(name=comp['name'], P_zero=n_zero / N, n_cens=n_cens,
                         q50_mm=float(q50), q5_mm=float(q5), q95_mm=float(q95),
                         mean_mm=float(np.mean(dfr)))
    print(f"    {ckey} dry_b : P(d50=0)={n_zero/N:.3f} ; censuré={n_cens} ; "
          f"q50 = {q50:.2f} [{q5:.2f}, {q95:.2f}] mm ; mean = {np.mean(dfr):.2f} mm")

json.dump({'campaign': 'ext5_dryb', 'version': VERSION,
           'date': time.strftime('%Y-%m-%d %H:%M:%S'),
           'note': 'single kinetic regime (dry_b reference branch); eps triangular, '
                   'q log-uniform, k_norm uniform (Wiener); NO scenario weighting; '
                   'simulated frequencies, not experimental probabilities',
           'results': summary},
          open(OUT / 'ext5_dryb_summary.json', 'w'), indent=2, ensure_ascii=False)
print(f"\nSorties : {OUT}/ext5_dryb_summary.json")
