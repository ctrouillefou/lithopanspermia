#!/usr/bin/env python3
# ============================================================================
# MELANIN-DNA — Extension 4 : composite lithopanspermique
# blindage acier (d_S) + poche matricielle (x_M = 5 mm), plan ADN à l'arrière
# de la poche. Comparaison : S_1kb / S_100bp au plan ADN vs acier PUR de même
# profondeur totale (gain marginal de la matrice, pas de double comptage —
# le gradient métallique est celui de l'Article 1, la matrice est quantifiée
# LOCALEMENT). Branche humide (référence), ε=0,8. Propriétés Article 1 : SS.
# Sorties : results/ext4_shielding.csv + ext4_shielding.json
# ============================================================================
import csv, json, time
import numpy as np
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).parent))
from melanin_dna_char import solve_char, VERSION

OUT = Path(__file__).parent / 'results'
OUT.mkdir(exist_ok=True)

SS = dict(k=16.2, rho_cp=4.0e6)                     # Article 1 (méthode/valeurs citées)
MAT = {'M1': dict(k=0.106, rho_cp=0.357e6, name='melanin'),
       'M3_ser': dict(k=0.184, rho_cp=1.18e6, name='mel+montmorillonite (Wiener ser.)'),
       'M5b': dict(k=0.8, rho_cp=1.9e6, name='CM2')}
X_M = 5e-3                                          # épaisseur de la poche matricielle
D_S = (0, 2, 5, 10, 20)                             # mm d'acier
QS = (100e3, 300e3, 500e3)
BACK = 10e-3                                        # dos en acier derrière le plan ADN

def layered(q, mat_key, d_S, nx=400, dt=0.05):
    """Profil acier + poche matricielle ; S au plan ADN (arrière de la poche)."""
    L = d_S + X_M + BACK
    dx = L / nx
    x = (np.arange(nx) + 0.5) * dx
    k = np.where(x < d_S, SS['k'], MAT[mat_key]['k'])
    rcp = np.where(x < d_S, SS['rho_cp'], MAT[mat_key]['rho_cp'])
    k[x > d_S + X_M] = SS['k']                       # dos acier
    rcp[x > d_S + X_M] = SS['rho_cp']
    r = solve_char(q, 'M1', 'wet', eps=0.8, L=L, nx=nx, dt=dt, coupled=False,
                   k_arr0=k, rcp_arr0=rcp)
    iDNA = int(np.argmin(np.abs(x - (d_S + X_M))))
    return dict(S_1kb=float(r['S1k'][iDNA]), S_100=float(r['S100'][iDNA]),
                T_plane=float(r['Tmax'][iDNA]), Ts_max=r['Ts_max'])

def steel_only(q, d_S, nx=400, dt=0.05):
    """Référence : acier pur, plan de référence à la même profondeur d_S + X_M."""
    L = d_S + X_M + BACK
    r = solve_char(q, 'M1', 'wet', eps=0.8, L=L, nx=nx, dt=dt, coupled=False,
                   k_arr0=np.full(nx, SS['k']), rcp_arr0=np.full(nx, SS['rho_cp']))
    x = r['x']
    i = int(np.argmin(np.abs(x - (d_S + X_M))))
    return dict(S_1kb=float(r['S1k'][i]), S_100=float(r['S100'][i]),
                T_plane=float(r['Tmax'][i]), Ts_max=r['Ts_max'])

print("=" * 78)
print("EXTENSION 4 — blindage acier + poche matricielle (x_M = 5 mm), humide")
print("=" * 78)
rows = []
print(f"\n    S_1kb au plan ADN (x_DNA = d_S + 5 mm) — acier SS")
print(f"    {'q kW/m2':>8} | {'d_S mm':>6} | {'SS pur':>8} {'M1 mel':>8} "
      f"{'M3_ser':>8} {'M5b CM2':>8} | {'T_plane K (M1)':>14}")
for q in QS:
    for d_S_mm in D_S:
        d_S = d_S_mm * 1e-3
        ref = steel_only(q, d_S)
        vals = {m: layered(q, m, d_S) for m in MAT}
        print(f"    {q/1e3:8.0f} | {d_S_mm:6d} | {ref['S_1kb']:8.2e} "
              f"{vals['M1']['S_1kb']:8.2e} {vals['M3_ser']['S_1kb']:8.2e} "
              f"{vals['M5b']['S_1kb']:8.2e} | {vals['M1']['T_plane']:14.1f}")
        rows.append([q / 1e3, d_S_mm, ref['S_1kb'], ref['S_100'],
                     vals['M1']['S_1kb'], vals['M1']['S_100'], vals['M1']['T_plane'],
                     vals['M3_ser']['S_1kb'], vals['M5b']['S_1kb']])

print("\n    Lecture : gain marginal de la poche = S(poche) − S(acier pur) à même profondeur.")
print("\n[2] Interaction T6 : poche M1 avec pyrolyse de la matrice (q=500, d_S=0)")
for d_S_mm in (0, 2):
    d_S = d_S_mm * 1e-3
    L = d_S + X_M + BACK
    nx0 = 400
    dx = L / nx0
    x = (np.arange(nx0) + 0.5) * dx
    karr = np.where(x < d_S, SS['k'], MAT['M1']['k'])
    rcparr = np.where(x < d_S, SS['rho_cp'], MAT['M1']['rho_cp'])
    karr[x > d_S + X_M] = SS['k']
    rcparr[x > d_S + X_M] = SS['rho_cp']
    mask = (x >= d_S) & (x <= d_S + X_M)
    for coup in (False, True):
        r = solve_char(5e5, 'M1', 'wet', eps=0.8, L=L, nx=400, dt=0.05,
                       coupled=coup, k_arr0=karr, rcp_arr0=rcparr, pyro_mask=mask)
        iDNA = int(np.argmin(np.abs(x - (d_S + X_M))))
        print(f"    d_S={d_S_mm} mm, pyrolyse={str(coup):>5} : S_1kb = {r['S1k'][iDNA]:.4f} ; "
              f"S_100 = {r['S100'][iDNA]:.4f} ; T_plane = {r['Tmax'][iDNA]:6.1f} K")
with open(OUT / 'ext4_shielding.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['q_kWm2', 'dS_mm', 'SS_S1k', 'SS_S100', 'M1_S1k', 'M1_S100',
                'M1_Tplane_K', 'M3ser_S1k', 'M5b_S1k'])
    for r in rows:
        w.writerow([r[0], r[1], f"{r[2]:.6e}", f"{r[3]:.6e}", f"{r[4]:.6e}",
                    f"{r[5]:.6e}", round(r[6], 1), f"{r[7]:.6e}", f"{r[8]:.6e}"])
json.dump({'campaign': 'extension4', 'version': VERSION,
           'date': time.strftime('%Y-%m-%d %H:%M:%S'),
           'note': 'wet branch, eps=0.8, x_M=5 mm, SS shield (Article-1 properties); '
                   'plane S at rear of matrix pocket; steel-only reference at same depth '
                   '(no double counting of the metallic gradient)',
           'rows': rows}, open(OUT / 'ext4_shielding.json', 'w'), indent=2)
print(f"\nSorties : {OUT}/ext4_shielding.csv + ext4_shielding.json")
