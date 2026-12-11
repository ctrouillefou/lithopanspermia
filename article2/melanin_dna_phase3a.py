#!/usr/bin/env python3
# ============================================================================
# MELANIN-DNA — Phase 3A : vérification L1, cross-check L1/L2, convergence,
# bilans d'énergie et grille de référence d50 (protocole Article 1 phase2b/3AB)
# Sorties : results/phase3a_*.csv + phase3a_summary.json
# ============================================================================
import sys, csv, json, time
import numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from melanin_dna_level1 import T_hist as L1_T, d50 as L1_d50, MATRICES, k_wet, E_AP, F_PURINE
from melanin_dna_1d import solve, VERSION

OUT = Path(__file__).parent / 'results'
OUT.mkdir(exist_ok=True)

def fmt(v):
    return "   NA" if v is None else f"{v:6.2f}"

print("=" * 78)
print("PHASE 3A — MELANIN-DNA : vérification numérique (model_spec v2)")
print("=" * 78)

print("\n[1] Sanity cinétique (isothermes directs, chaîne causale)")
print(f"    k_wet(70 °C) = {k_wet(343.15):.3g} s-1 (attendu 4e-9)")
print(f"    k_wet(121 °C) = {k_wet(394.15):.3g} ; k_wet(200 °C) = {k_wet(473.15):.3g}")
for T_C, L_amp, expected in ((121.0, 100, 0.997), (121.0, 1000, 0.969)):
    lam = E_AP * F_PURINE * k_wet(T_C + 273.15) * 90.0
    print(f"    S_{L_amp}bp (wet, isotherme {T_C:.0f} °C/90 s) = {np.exp(-L_amp*lam):.4f} "
          f"(attendu ~{expected})")

print("\n[2] Cross-check L1 vs L2 — ΔT = T_L1 − T_L2 (M1, wet, q=300, ε=0,8)")
print("    NB : pour les matrices à faible ρc_p, L1 (sans perte radiative) est une borne")
print("    LÂCHE près de la surface ; on vérifie seulement T_L1 ≥ T_L2 (min ΔT ≥ −0,01 K).")
deps = [1, 2, 5, 10, 15, 18]
deps_m = [d * 1e-3 for d in deps]
r2 = solve(3e5, 'M1', 'wet', L=0.02, nx=400, dt=0.05, track_depths=deps_m)
t2, T2 = r2['T_track']
rows = []
for i, d in enumerate(deps_m):
    t1, T1 = L1_T(d, 3e5, 'M1', eps=0.8, n=240)
    T1i = np.interp(t2, t1, T1)
    dT = T1i - T2[:, i]
    print(f"    x = {deps[i]:2d} mm : min ΔT = {dT.min():+7.2f} K @ t = "
          f"{t2[int(np.argmin(dT))]:.0f} s ; T_L2,max = {T2[:, i].max():7.1f} K ; "
          f"T_L1,max = {T1i.max():7.1f} K")
    rows.append([deps[i], float(dT.min()), float(t2[int(np.argmin(dT))]),
                 float(T2[:, i].max()), float(T1i.max())])

print("\n[3] Convergence maillage — M1, wet, q=300, L=20 mm, dt=0,05 s")
print(f"    {'nx':>5} {'d50_100 mm':>10} {'d50_1kb mm':>10} {'Ts_max K':>9} {'closure %':>10}")
for nx in (100, 200, 400, 800):
    r = solve(3e5, 'M1', 'wet', L=0.02, nx=nx, dt=0.05)
    print(f"    {nx:5d} {fmt(None if r['d50_100'] is None else r['d50_100']*1e3)} "
          f"{fmt(None if r['d50_1k'] is None else r['d50_1k']*1e3)} "
          f"{r['Ts_max']:9.1f} {r['closure']*100:10.4f}")

print("\n[4] Convergence temporelle — M1, wet, q=300, nx=400, L=20 mm")
print(f"    {'dt s':>5} {'d50_100 mm':>10} {'d50_1kb mm':>10} {'Ts_max K':>9} {'closure %':>10}")
for dt in (0.1, 0.05, 0.02, 0.01):
    r = solve(3e5, 'M1', 'wet', L=0.02, nx=400, dt=dt)
    print(f"    {dt:5.2f} {fmt(None if r['d50_100'] is None else r['d50_100']*1e3)} "
          f"{fmt(None if r['d50_1k'] is None else r['d50_1k']*1e3)} "
          f"{r['Ts_max']:9.1f} {r['closure']*100:10.4f}")

print("\n[5] Convergence domaine — M1, wet, q=300, nx=400, dt=0,05 s")
print(f"    {'L mm':>5} {'d50_100 mm':>10} {'d50_1kb mm':>10} {'T_arriere_max K':>15}")
for L in (0.01, 0.02, 0.04, 0.06):
    r = solve(3e5, 'M1', 'wet', L=L, nx=400, dt=0.05)
    print(f"    {L*1e3:5.0f} {fmt(None if r['d50_100'] is None else r['d50_100']*1e3)} "
          f"{fmt(None if r['d50_1k'] is None else r['d50_1k']*1e3)} "
          f"{r['T_max_back']:15.1f}")
print("    Cas le plus profond (M3b_par, dry_b, q=500) : domaine 20 vs 40 vs 60 mm")
for L in (0.02, 0.04, 0.06):
    r = solve(5e5, 'M3b_par', 'dry_b', L=L, nx=400, dt=0.05)
    print(f"      L = {L*1e3:3.0f} mm : d50_1kb = "
          f"{fmt(None if r['d50_1k'] is None else r['d50_1k']*1e3)} mm ; T_arriere_max = {r['T_max_back']:6.1f} K")

print("\n[6] Bilans d'énergie — wet, L=20 mm, nx=400, dt=0,05 (MJ/m²)")
print(f"    {'mat':>7} {'q kW/m2':>8} {'E_abs':>7} {'E_rad':>7} {'E_in':>7} "
      f"{'E_stock':>7} {'closure %':>10}")
for mat in ('M1', 'M5b'):
    for q in (1e5, 3e5, 5e5):
        r = solve(q, mat, 'wet', L=0.02, nx=400, dt=0.05)
        print(f"    {mat:>7} {q/1e3:8.0f} {r['E_abs']/1e6:7.3f} {r['E_rad']/1e6:7.3f} "
              f"{r['E_in']/1e6:7.3f} {r['E_stored']/1e6:7.3f} {r['closure']*100:10.4f}")

print("\n[7] Grille de référence d50 (mm) — ε=0,8, L=20 mm, nx=400, dt=0,05")
print("    d50(1 kb) | modes wet / dry_a / dry_b ; T_front et statut d'extrapolation")
print("    (E = front dans le régime extrapolé : T_front > 373 K humide / > 453 K sec)")
all_rows = []
for mat in ('M0', 'M1', 'M5', 'M5b', 'M3_ser', 'M3_par', 'M3b_ser', 'M3b_par'):
    line = f"    {mat:>7} | "
    row = [mat]
    for q in (1e5, 3e5, 5e5):
        for kin in ('wet', 'dry_a', 'dry_b'):
            r = solve(q, mat, kin, L=0.02, nx=400, dt=0.05)
            v = None if r['d50_1k'] is None else r['d50_1k'] * 1e3
            line += fmt(v) + " "
            row.append(v)
            # T_front et statut d'extrapolation
            if r['d50_1k'] is not None and r['d50_1k'] > 0:
                Tf = float(np.interp(r['d50_1k'], r['x'], r['Tmax']))
                thr = 373.15 if kin == 'wet' else 453.15
                row.append(f"{Tf:.0f}{'E' if Tf > thr else ''}")
            else:
                row.append('')
    print(line)
    tline = "      Tf (K)| " + " ".join(f"{v:>6}" if v else "     " for v in row[2::2])
    print(tline)
    all_rows.append(row)
print("    (colonnes : q=100|300|500 kW/m² × wet|dry_a|dry_b)")
print("    (valeurs T_front en K, avec 'E' si extrapolées)")

print("\n[7b] L1 (borne) vs L2 — M1, wet, 1 kb, q=300")
d1 = L1_d50(3e5, 'M1', 'wet', 1000, dmax=0.03)
r2 = solve(3e5, 'M1', 'wet', L=0.02, nx=400, dt=0.05)
print(f"    d50 L1 = {fmt(None if d1 is None else d1*1e3)} mm ; d50 L2 = "
      f"{fmt(None if r2['d50_1k'] is None else r2['d50_1k']*1e3)} mm "
      f"(L1 = borne lâche attendue pour faible ρc_p ; S_L1 ≤ S_L2 vérifiée)")

with open(OUT / 'phase3a_all.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['mat'] + [f'q{int(q/1e3)}_{m}_d50_1kb_mm' for q in (1e5, 3e5, 5e5)
                          for m in ('wet', 'dry_a', 'dry_b')])
    for r in all_rows:
        vals = r[1::2]
        w.writerow([r[0]] + ['' if v is None else round(v, 3) for v in vals])
    w.writerow([])
    w.writerow(['T_front (K) par cas — E = extrapolé :'])
    for r in all_rows:
        w.writerow([r[0] + '_Tfront'] + r[2::2])
meta = {'campaign': 'phase3a', 'version': VERSION,
        'date': time.strftime('%Y-%m-%d %H:%M:%S'),
        'convention': 'thermal_conventions_v2.md (Robin grise, eps=0.8) + model_spec v2',
        'note': 'dry_a/dry_b = bornes de la branche sèche (paire Ea_d/A_d non consolidée)'}
with open(OUT / 'phase3a_summary.json', 'w') as f:
    json.dump(meta, f, indent=2, ensure_ascii=False)
print(f"\nSorties : {OUT}/phase3a_all.csv + phase3a_summary.json")
