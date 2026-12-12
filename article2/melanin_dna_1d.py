#!/usr/bin/env python3
# ============================================================================
# MELANIN-DNA (Article 2) — Level 2 : conduction 1-D transitoire implicite
# Protocole verrouillé Article 1 (thermal_1d_np.py, LECTURE SEULE) : Robin grise
# avec Picard, tridiagonale, arrière adiabatique, bilan d'énergie.
# Cinétiques ADN (model_spec v2) : S_amp = exp(-L_amp * (e_AP*f_purine*lam1 + lam2)).
# ============================================================================

import numpy as np
from scipy.linalg import solve_banded
import json, time

VERSION = "melanin_dna_1d v1.0 (model_spec v2)"

R_GAS, SIGMA, T0 = 8.314, 5.67e-8, 293.15
T_PEAK, SIGMA_T, T_END = 45.0, 15.0, 90.0

from melanin_dna_level1 import MATRICES, k_wet, k_dry, k_ssb, F_PURINE, E_AP

def heat_flux(t, q_peak):
    return q_peak * np.exp(-((t - T_PEAK) / SIGMA_T)**2)

def _k1(kin, T):
    if kin == 'wet':   return k_wet(T)
    if kin == 'dry_a': return k_dry(T)
    raise ValueError(kin)

def solve(q_peak, mat, kin, eps=0.8, L=0.02, nx=400, t_end=T_END, dt=0.05,
          n_picard=3, track_depths=None, snap_times=None, F_ads=1.0, F_hyd=1.0,
          E_AP=None, k1_override=None, k2_override=None, k_override=None,
          rho_cp_override=None):
    """kin : 'wet' (K1 humide), 'dry_a' (K1 sec), 'dry_b' (K2 sec).
    Facteurs chimiques (model_spec v2) : F_ads (adsorption), F_hyd (hygroscopie,
    appliqué à la branche humide uniquement), E_AP (blocage amplicon, défaut 0,5).
    k1_override/k2_override : fonctions k(T) de scénario (Monte-Carlo corrélé).
    k_override/rho_cp_override : propriétés effectives (bornes de Wiener).
    Retourne dict : d50_100, d50_1k, Ts_max, T_max_back, bilan, profils."""
    if E_AP is None:
        E_AP = globals()['E_AP']
    if k1_override is not None:
        k1_fn = k1_override
    elif kin == 'wet':
        k1_fn = k_wet
    elif kin == 'dry_a':
        k1_fn = k_dry
    elif kin == 'dry_mix':
        k1_fn = k_dry
    else:
        k1_fn = None
    if k2_override is not None:
        k2_fn = k2_override
    elif kin == 'dry_b':
        k2_fn = k_ssb
    elif kin == 'dry_mix':
        k2_fn = k_ssb
    else:
        k2_fn = None
    F_chim = F_ads * (F_hyd if kin == 'wet' else 1.0)
    K = k_override if k_override is not None else MATRICES[mat]['k']
    RHO_CP = rho_cp_override if rho_cp_override is not None else MATRICES[mat]['rho_cp']
    dx = L / nx
    Kr = K * dt / (RHO_CP * dx * dx)
    T = np.full(nx, T0)
    lam1 = np.zeros(nx)   # dose K1 (s) : dépurination par purine
    lam2 = np.zeros(nx)   # dose K2 (s) : SSB par base
    Ts = T0
    Tmax = T.copy()
    xg = (np.arange(nx) + 0.5) * dx
    snaps = {}
    if track_depths is not None:
        tidx = np.array([int(np.argmin(np.abs(xg - d))) for d in track_depths])
        t_tr, T_tr = [], []
    E_abs = E_rad = E_in = 0.0
    t = 0.0
    while t < t_end - 1e-12:
        qinc = heat_flux(t, q_peak)
        q_abs = eps * qinc
        for _ in range(n_picard):
            den = 1.0 + 2 * eps * SIGMA * Ts**3 * dx / K
            Aco = (dx / (2 * K)) * (q_abs + eps * SIGMA * (3 * Ts**4 + T0**4)) / den
            Bco = 1.0 / den
            b = np.full(nx, 1.0 + 2 * Kr)
            d = T.copy()
            b[0] = 1.0 + Kr + 2 * Kr * (1.0 - Bco)
            d[0] = T[0] + 2 * Kr * Aco
            b[-1] = 1.0 + Kr
            ab = np.zeros((3, nx))
            ab[0, 1:] = -Kr
            ab[1, :] = b
            ab[2, :-1] = -Kr
            Tn = solve_banded((1, 1), ab, d)
            Ts = Aco + Bco * Tn[0]
        T = Tn
        q_cond = q_abs - eps * SIGMA * (Ts**4 - T0**4)
        E_abs += q_abs * dt
        E_rad += eps * SIGMA * (Ts**4 - T0**4) * dt
        E_in  += q_cond * dt
        if k1_fn is not None:
            lam1 += k1_fn(T) * dt * F_chim
        if k2_fn is not None:
            lam2 += k2_fn(T) * dt * F_chim
        if track_depths is not None:
            T_tr.append(T[tidx].copy())
            t_tr.append(t)
        if snap_times is not None:
            for st in snap_times:
                if abs(t - st) < 0.6 * dt:
                    snaps[float(st)] = T.copy()
        Tmax = np.maximum(Tmax, T)
        t += dt
    E_stored = RHO_CP * dx * np.sum(T - T0)
    closure = (E_in - E_stored) / E_in if E_in > 0 else 0.0
    lam_dam = E_AP * F_PURINE * lam1 + lam2
    x = (np.arange(nx) + 0.5) * dx

    def front(Sx):
        above = Sx > 0.5
        if above.all():
            return 0.0
        if not above.any():
            return None
        i0 = int(np.argmax(above)); i1 = i0 - 1
        return x[i1] + (0.5 - Sx[i1]) * (x[i0] - x[i1]) / (Sx[i0] - Sx[i1])

    S100 = np.exp(-100 * lam_dam)
    S1k  = np.exp(-1000 * lam_dam)
    return {'d50_100': front(S100), 'd50_1k': front(S1k),
            'Ts_max': float(Tmax.max()), 'T_max_back': float(Tmax[-1]),
            'E_abs': E_abs, 'E_rad': E_rad, 'E_in': E_in, 'E_stored': E_stored,
            'closure': closure, 'resid_J': float(E_in - E_stored),
            'x': x, 'S100': S100, 'S1k': S1k, 'Tmax': Tmax,
            'lam_dam': lam_dam, 'snaps': snaps,
            'T_track': (np.array(t_tr), np.array(T_tr)) if track_depths is not None else None,
            'params': {'version': VERSION, 'date': time.strftime('%Y-%m-%d %H:%M:%S'),
                       'q_peak': q_peak, 'mat': mat, 'kin': kin, 'eps': eps,
                       'L': L, 'nx': nx, 't_end': t_end, 'dt': dt}}

if __name__ == '__main__':
    r = solve(3e5, 'M1', 'wet', L=0.02, nx=400, dt=0.05,
              track_depths=[1e-3, 2e-3, 5e-3, 10e-3])
    out = {k: (None if v is None else (round(v * 1e3, 3) if k.startswith('d50') else round(v, 4)))
           for k, v in r.items() if k not in ('params', 'x', 'S100', 'S1k', 'Tmax',
                                              'lam_dam', 'T_track')}
    print(json.dumps(out, indent=2))
    print(json.dumps(r['params'], indent=2))
