#!/usr/bin/env python3
# ============================================================================
# MELANIN-DNA — Extension 3 : couplage pyrolyse de la MATRICE (carbonisation)
# M_matrix(x,t) = exp(−∫ k_pyr(T) dt) — cinétique 1er ordre EXPLORATOIRE calée
# sur l'étape TGA majeure de l'eumélanine microbienne (perte 20,8 % centrée
# 224,37–377,11 °C, pic 319,72 °C à 10 °C/min — El-Naggar et al. 2026) ;
# chaîne causale : cinétique 1er ordre reproduisant le pic TGA (Kissinger).
# Résidu char χ_char = 0,32 (N2, 800 °C) ; k_char = 3×k_vierge ; ρc_p,char =
# 0,7×ρc_p (valeurs par défaut à confirmer [B] — model_spec §2).
# Solveur couplé : k(x,t), ρc_p(x,t) actualisés ; conductances d'interface en
# moyenne harmonique ; bilan d'énergie avec enthalpie des volatils ESTIMÉE
# (non comptabilisée dans la clôture — affichée).
# ============================================================================

import numpy as np
from scipy.linalg import solve_banded
import json, time

VERSION = "melanin_dna_char v1.0 (extension 3)"

from melanin_dna_level1 import (MATRICES, R_GAS, SIGMA, T0, T_PEAK, SIGMA_T,
                                T_END, k_wet, F_PURINE, E_AP)

# --- cinétique de pyrolyse de la matrice (exploratoire, calage Kissinger) -----
EA_PYR = 150e3                      # J/mol — choix exploratoire dans [100, 200]
BETA_PYR = 10.0 / 60.0              # K/s (10 °C/min, conditions TGA)
T_PYR = 319.72 + 273.15             # K — pic de l'étape majeure [V El-Naggar 2026]
A_PYR = EA_PYR * BETA_PYR / (R_GAS * T_PYR**2) * np.exp(EA_PYR / (R_GAS * T_PYR))
CHI_CHAR = 0.32                     # résidu à 800 °C (N2) [V El-Naggar 2026]
K_CHAR_F = 2.0                      # k_char = k_vierge × (1 + 2(1−χ)) = 2,36× [B]
RHOCP_CHAR_F = 0.7                  # ρc_p,char / ρc_p,vierge [B]

def k_pyr(T):
    return A_PYR * np.exp(-EA_PYR / (R_GAS * T))

def heat_flux(t, q_peak):
    return q_peak * np.exp(-((t - T_PEAK) / SIGMA_T)**2)

def solve_char(q_peak, mat, kin, eps=0.8, L=0.02, nx=400, dt=0.05,
               coupled=True, snap_times=None, k_char_f=K_CHAR_F,
               rhocp_char_f=RHOCP_CHAR_F, k_arr0=None, rcp_arr0=None,
               pyro_mask=None, F_ads=1.0):
    """Solveur couplé : conduction + pyrolyse matrice + cinétique ADN.
    coupled=False → propriétés constantes (référence de comparaison T6).
    k_arr0/rcp_arr0 : profils initiaux de propriétés (matériaux en couches).
    pyro_mask : cellules où la pyrolyse agit (par défaut toutes)."""
    K0, RC0 = MATRICES[mat]['k'], MATRICES[mat]['rho_cp']
    dx = L / nx
    k = np.full(nx, K0)
    rcp = np.full(nx, RC0)
    if k_arr0 is not None:
        k = k_arr0.copy()
    if rcp_arr0 is not None:
        rcp = rcp_arr0.copy()
    k0 = k.copy()
    rcp0 = rcp.copy()
    if pyro_mask is None:
        pyro_mask = np.ones(nx, dtype=bool)
    Spyr = np.ones(nx)               # fraction de matrice dégradable restante
    T = np.full(nx, T0)
    Ts = T0
    lam = np.zeros(nx)
    Tmax = T.copy()
    snaps = {}
    E_abs = E_rad = E_in = 0.0
    t = 0.0
    while t < T_END - 1e-12:
        q_abs = eps * heat_flux(t, q_peak)
        # --- Robin (Picard) avec k de surface local -------------------------
        for _ in range(3):
            den = 1.0 + 2 * eps * SIGMA * Ts**3 * dx / k[0]
            Aco = (dx / (2 * k[0])) * (q_abs + eps * SIGMA * (3 * Ts**4 + T0**4)) / den
            Bco = 1.0 / den
            # conductances d'interface (moyenne harmonique)
            kf = np.zeros(nx + 1)
            kf[1:-1] = 2 / (1 / k[:-1] + 1 / k[1:])
            kf[0] = k[0]
            kf[-1] = 0.0              # face arrière adiabatique
            Cr_p = kf[1:] * dt / (rcp * dx * dx)      # vers i+1
            Cr_m = kf[:-1] * dt / (rcp * dx * dx)     # vers i-1
            b = np.full(nx, 1.0 + Cr_p + Cr_m)
            d = T.copy()
            b[0] = 1.0 + Cr_p[0] + 2 * Cr_m[0] * (1.0 - Bco)
            d[0] = T[0] + 2 * Cr_m[0] * Aco
            b[-1] = 1.0 + Cr_m[-1]                    # arrière adiabatique
            ab = np.zeros((3, nx))
            ab[0, 1:] = -Cr_p[:-1]
            ab[1, :] = b
            ab[2, :-1] = -Cr_m[1:]
            Tn = solve_banded((1, 1), ab, d)
            Ts = Aco + Bco * Tn[0]
        T = Tn
        q_cond = q_abs - eps * SIGMA * (Ts**4 - T0**4)
        E_abs += q_abs * dt
        E_rad += eps * SIGMA * (Ts**4 - T0**4) * dt
        E_in += q_cond * dt
        lam += k_wet(T) * dt * F_ads
        if coupled:
            Spyr *= np.exp(-np.where(pyro_mask, k_pyr(T) * dt, 0.0))
            M = CHI_CHAR + (1.0 - CHI_CHAR) * Spyr
            k = k0 * (1.0 + k_char_f * (1.0 - M))
            rcp = rcp0 * (rhocp_char_f + (1.0 - rhocp_char_f) * M)
        if snap_times is not None:
            for st in snap_times:
                if abs(t - st) < 0.6 * dt:
                    snaps[float(st)] = T.copy()
        Tmax = np.maximum(Tmax, T)
        t += dt
    lam_dam = E_AP * F_PURINE * lam
    S100 = np.exp(-100 * lam_dam)
    S1k = np.exp(-1000 * lam_dam)
    x = (np.arange(nx) + 0.5) * dx

    def front(Sx):
        above = Sx > 0.5
        if above.all():
            return 0.0
        if not above.any():
            return None
        i0 = int(np.argmax(above)); i1 = i0 - 1
        return x[i1] + (0.5 - Sx[i1]) * (x[i0] - x[i1]) / (Sx[i0] - Sx[i1])

    M_end = CHI_CHAR + (1.0 - CHI_CHAR) * Spyr
    char_depth = float(np.max(x[M_end < 0.66])) if np.any(M_end < 0.66) else 0.0
    E_stored = np.sum(rcp * dx * (T - T0))
    E_vol_est = np.sum((RC0 - rcp) * dx * (T - T0))     # enthalpie volatils (estimée)
    closure = (E_in - E_stored) / E_in if E_in > 0 else 0.0
    return {'d50_100': front(S100), 'd50_1k': front(S1k),
            'Ts_max': float(Tmax.max()), 'T_max_back': float(Tmax[-1]),
            'char_depth_mm': char_depth * 1e3, 'M_min': float(M_end.min()),
            'E_abs': E_abs, 'E_rad': E_rad, 'E_in': E_in, 'E_stored': E_stored,
            'E_vol_est': E_vol_est, 'closure': closure,
            'x': x, 'M_end': M_end, 'S100': S100, 'S1k': S1k, 'Tmax': Tmax,
            'lam_dam': lam_dam, 'snaps': snaps, 'params': {'version': VERSION,
                                       'date': time.strftime('%Y-%m-%d %H:%M:%S'),
                                       'q_peak': q_peak, 'mat': mat, 'kin': kin,
                                       'eps': eps, 'L': L, 'nx': nx, 'dt': dt,
                                       'coupled': coupled,
                                       'Ea_pyr': EA_PYR, 'A_pyr': A_PYR,
                                       'chi_char': CHI_CHAR}}

if __name__ == '__main__':
    print("=" * 78)
    print("EXTENSION 3 — couplage pyrolyse de la matrice (T6)")
    print("=" * 78)
    # sanity : le calage Kissinger doit replacer le pic de dM/dt à 319,72 °C
    Tr = np.linspace(300, 800, 2000)
    m = np.ones_like(Tr)
    for i in range(1, len(Tr)):
        m[i] = m[i - 1] * np.exp(-k_pyr(Tr[i]) * (Tr[i] - Tr[i - 1]) / BETA_PYR)
    dm = -np.diff(m) / np.diff(Tr)
    print(f"[sanity] pic TGA simulé : T_pic = {Tr[1 + int(np.argmax(dm))]:.1f} K "
          f"(attendu 592,9 K / 319,72 °C) ; A_pyr = {A_PYR:.3g} s-1")
    print(f"\n[1] T6 — pyrolyse ON vs OFF (M1, wet, ε=0,8, L=20 mm, nx=400, dt=0,05)")
    print(f"    {'q':>5} {'couplé':>7} {'d50_1kb mm':>10} {'d50_100 mm':>10} "
          f"{'Ts_max K':>9} {'char mm':>8} {'M_min':>7} {'clôture %':>9}")
    rows = []
    for q in (3e5, 5e5):
        for coupled in (False, True):
            r = solve_char(q, 'M1', 'wet', L=0.02, nx=400, dt=0.05,
                           coupled=coupled)
            d1 = '   NA' if r['d50_1k'] is None else f"{r['d50_1k']*1e3:6.2f}"
            d2 = '   NA' if r['d50_100'] is None else f"{r['d50_100']*1e3:6.2f}"
            print(f"    {q/1e3:5.0f} {str(coupled):>7} {d1:>10} {d2:>10} "
                  f"{r['Ts_max']:9.1f} {r['char_depth_mm']:8.2f} {r['M_min']:7.3f} "
                  f"{r['closure']*100:9.4f}")
            rows.append(r)
    print("    (clôture du couplé = E_in vs E_stocké avec ρc_p final ; enthalpie")
    print("     des volatils estimée à part : "
          f"{rows[1]['E_vol_est']/1e6:.3f} MJ/m² (q=300) ; "
          f"{rows[3]['E_vol_est']/1e6:.3f} MJ/m² (q=500))")
    print(f"\n[2] Profil M_matrix(x) final (q=300, couplé) :")
    r = rows[1]
    for d in (0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0):
        i = int(np.argmin(np.abs(r['x'] - d * 1e-3)))
        print(f"    x = {d:5.1f} mm : M_matrix = {r['M_end'][i]:.3f} ; "
              f"T_max = {r['Tmax'][i]:6.1f} K")
    json.dump({'campaign': 'extension3', 'version': VERSION,
               'date': time.strftime('%Y-%m-%d %H:%M:%S'),
               'rows': [{k: (None if v is None else v) for k, v in rr.items()
                         if k in ('d50_100', 'd50_1k', 'Ts_max', 'char_depth_mm',
                                  'M_min', 'closure', 'E_vol_est', 'E_abs', 'E_rad',
                                  'E_in', 'E_stored')} for rr in rows]},
              open('results/extension3_char.json', 'w'), indent=2)
    print("\n-> results/extension3_char.json")

    print("\n[3] Sensibilité aux propriétés du char (q=300, M1, wet) — [B] défauts")
    print(f"    {'k_char ×':>9} {'ρc_p,char ×':>11} {'d50_1kb mm':>10} {'char mm':>8}")
    sweep = []
    for kf_ in (0.5, 1.0, 2.0, 3.0):
        for rf_ in (0.5, 0.7, 1.0):
            r = solve_char(3e5, 'M1', 'wet', L=0.02, nx=400, dt=0.05,
                           coupled=True, k_char_f=kf_, rhocp_char_f=rf_)
            d1 = '   NA' if r['d50_1k'] is None else f"{r['d50_1k']*1e3:6.2f}"
            print(f"    {kf_:9.1f} {rf_:11.1f} {d1:>10} {r['char_depth_mm']:8.2f}")
            sweep.append([kf_, rf_, None if r['d50_1k'] is None else r['d50_1k']*1e3,
                          r['char_depth_mm']])
    import csv as _csv
    with open('results/extension3_char_sweep.csv', 'w', newline='') as f:
        w = _csv.writer(f)
        w.writerow(['k_char_factor', 'rhocp_char_factor', 'd50_1kb_mm', 'char_depth_mm'])
        for s in sweep:
            w.writerow([s[0], s[1], '' if s[2] is None else round(s[2], 3),
                        round(s[3], 3)])
    print("   -> results/extension3_char_sweep.csv")
