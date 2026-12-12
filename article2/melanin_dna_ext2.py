#!/usr/bin/env python3
# ============================================================================
# MELANIN-DNA — Extension 2 : modes d'incorporation de l'ADN (G1/G2/G3)
# G1 : plan ADN à l'arrière de la poche (référence, ext4)
# G2 : ADN dispersé uniformément → S moyen sur l'épaisseur de la poche (moyenne
#      volumique ; l'environnement thermique par grain n'est PAS résolu)
# G3 : ADN adsorbé sur grain minéral → position dans la poche (f = 0,2/0,5/0,8)
#      × facteur d'adsorption F_ads ∈ {1, 10⁻², 10⁻³} (littérature DNase, hypothèse
#      affichée, PAS une cinétique thermique mesurée)
# Géométrie : poche matricielle x_M = 5 mm derrière acier d_S, dos acier 10 mm ;
# branche humide, ε=0,8. Sorties : results/ext2_geometries.csv
# ============================================================================
import csv, json, time
import numpy as np
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).parent))
from melanin_dna_char import solve_char, VERSION

OUT = Path(__file__).parent / 'results'
OUT.mkdir(exist_ok=True)

SS = dict(k=16.2, rho_cp=4.0e6)
MAT = {'M1': dict(k=0.106, rho_cp=0.357e6, name='melanin'),
       'M3_ser': dict(k=0.184, rho_cp=1.18e6, name='mel+montmorillonite (ser.)'),
       'M5b': dict(k=0.8, rho_cp=1.9e6, name='CM2')}
X_M = 5e-3
BACK = 10e-3

def solve_pocket(q, mat_key, d_S, F_ads=1.0):
    L = d_S + X_M + BACK
    nx = 400
    dx = L / nx
    x = (np.arange(nx) + 0.5) * dx
    k = np.where(x < d_S, SS['k'], MAT[mat_key]['k'])
    rcp = np.where(x < d_S, SS['rho_cp'], MAT[mat_key]['rho_cp'])
    k[x > d_S + X_M] = SS['k']
    rcp[x > d_S + X_M] = SS['rho_cp']
    r = solve_char(q, 'M1', 'wet', eps=0.8, L=L, nx=nx, dt=0.05, coupled=False,
                   k_arr0=k, rcp_arr0=rcp, F_ads=F_ads)
    return x, r

def G1(x, r, d_S):
    i = int(np.argmin(np.abs(x - (d_S + X_M))))
    return float(r['S1k'][i]), float(r['S100'][i])

def G2(x, r, d_S):
    m = (x >= d_S) & (x <= d_S + X_M)
    return float(np.mean(r['S1k'][m])), float(np.mean(r['S100'][m]))

def G3(x, r, d_S, f):
    i = int(np.argmin(np.abs(x - (d_S + f * X_M))))
    return float(r['S1k'][i]), float(r['S100'][i])

print("=" * 78)
print("EXTENSION 2 — modes d'incorporation G1 / G2 / G3 (poche x_M = 5 mm)")
print("=" * 78)
rows = []
for q in (3e5, 5e5):
    for d_S_mm in (0, 5):
        d_S = d_S_mm * 1e-3
        print(f"\n    q = {q/1e3:.0f} kW/m², d_S = {d_S_mm} mm")
        print(f"    {'matrice':>8} | {'G1 arrière':>14} | {'G2 dispersé':>14} | "
              f"{'G3 f=0,5 ads':>14} | {'G3 f=0,8 ads':>14}")
        for mkey in MAT:
            x, r = solve_pocket(q, mkey, d_S)
            g1_1k, g1_100 = G1(x, r, d_S)
            g2_1k, g2_100 = G2(x, r, d_S)
            _, rA = solve_pocket(q, mkey, d_S, F_ads=1e-2)
            g3m_1k, _ = G3(x, rA, d_S, 0.5)
            g3h_1k, _ = G3(x, rA, d_S, 0.8)
            print(f"    {MAT[mkey]['name']:>8} | {g1_1k:14.3e} | {g2_1k:14.3e} | "
                  f"{g3m_1k:14.3e} | {g3h_1k:14.3e}")
            rows.append([q / 1e3, d_S_mm, mkey, g1_1k, g1_100, g2_1k, g2_100,
                         g3m_1k, g3h_1k])
print("\n    Lecture : G1 = tout l'ADN au fond de la poche ; G2 = dispersé (moyenne) ;")
print("    G3 = adsorbé (F_ads=10⁻², littérature DNase — hypothèse affichée) à deux positions.")

with open(OUT / 'ext2_geometries.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['q_kWm2', 'dS_mm', 'mat', 'G1_S1k', 'G1_S100', 'G2_S1k', 'G2_S100',
                'G3_f05_ads_S1k', 'G3_f08_ads_S1k'])
    for r in rows:
        w.writerow([r[0], r[1], r[2], f"{r[3]:.6e}", f"{r[4]:.6e}", f"{r[5]:.6e}",
                    f"{r[6]:.6e}", f"{r[7]:.6e}", f"{r[8]:.6e}"])
json.dump({'campaign': 'extension2', 'version': VERSION,
           'date': time.strftime('%Y-%m-%d %H:%M:%S'),
           'note': 'G2 = volume average (per-grain micro-environment unresolved); '
                   'G3 F_ads from DNase literature, NOT a thermal kinetics measurement',
           'rows': rows}, open(OUT / 'ext2_geometries.json', 'w'), indent=2)
print(f"\nSorties : {OUT}/ext2_geometries.csv + ext2_geometries.json")
