#!/usr/bin/env python3
# ============================================================================
# MELANIN-DNA (Article 2) — Level 1 : référence analytique semi-infinie
# Méthode verrouillée Article 1 (level1_convolution.py, LECTURE SEULE) :
# conduction semi-infinie pilotée par eps*q_inc(t), sans pertes radiatives
# ni ablation -> borne sup de T(x,t) ; avec cinétiques monotones, borne inf
# de S (sur le domaine de comparaison vérifié).
# Cinétiques ADN (model_spec v2) : K1 humide (Lindahl) / K1 sec (Greer) /
# K2 SSB sec (Marrone) ; S_amp = exp(-L_amp * lambda_damage), lambda_damage
# = e_AP * f_purine * int(k1) + int(k2). Branchage sec = bande dry_a/dry_b.
# ============================================================================

import numpy as np
from scipy.special import erfc

R_GAS, SIGMA, T0 = 8.314, 5.67e-8, 293.15
T_PEAK, SIGMA_T, T_END = 45.0, 15.0, 90.0
EPS = 0.8
VERSION = "melanin_dna_level1 v1.0 (model_spec v2)"

# --- matrices (model_spec v2, §1) -------------------------------------------
MATRICES = {
    'M0':      {'k': 0.106, 'rho_cp': 0.357e6, 'name': 'TMA (inerte, apparié thermiquement)'},
    'M1':      {'k': 0.106, 'rho_cp': 0.357e6, 'name': 'mélanine (électropolymérisée)'},
    'M2':      {'k': 0.106, 'rho_cp': 0.357e6, 'name': 'DHN-mélanine (props = M1, hyp.)'},
    'M3_ser':  {'k': 0.184, 'rho_cp': 1.18e6, 'name': 'mélanine+montmorillonite 50/50 (Wiener bas)'},
    'M3_par':  {'k': 0.403, 'rho_cp': 1.18e6, 'name': 'mélanine+montmorillonite 50/50 (Wiener haut)'},
    'M3b_ser': {'k': 0.187, 'rho_cp': 1.13e6, 'name': 'mélanine+CM2 50/50 exploratoire (Wiener bas)'},
    'M3b_par': {'k': 0.453, 'rho_cp': 1.13e6, 'name': 'mélanine+CM2 50/50 exploratoire (Wiener haut)'},
    'M4':      {'k': 0.8,   'rho_cp': 1.9e6,  'name': 'analogue IOM (minéral + IOM natif, ~CM2)'},
    'M5':      {'k': 0.7,   'rho_cp': 2.0e6,  'name': 'montmorillonite (défaut à confirmer [B])'},
    'M5b':     {'k': 0.8,   'rho_cp': 1.9e6,  'name': 'CM2 entière (nominal groupe)'},
}

# --- cinétiques ADN (model_spec v2, §3) --------------------------------------
F_PURINE = 0.5          # fraction purique des cibles de dépurination
E_AP     = 0.5          # efficacité de blocage d'amplicon par site abasique
                        # (hypothèse de modèle, chaîne = biochimie qPCR ; sensibilité [0,1;1])
EA_W   = 129.7e3        # J/mol — Lindahl & Nyberg 1972 (Marrone 2010 : 129,7 ± 8,4)
KREF_W = 4.0e-9         # s^-1 PAR PURINE à 70 °C, pH 7,4, tampon physiologique Mg²+
TREF_W = 343.15         # K (70 °C)
A_W    = KREF_W * np.exp(EA_W / (R_GAS * TREF_W))

EA_D     = 79.5e3       # J/mol — Greer & Zamenhof 1962 (état sec in vacuo, 19 kcal/mol)
LAM_65   = 4.18e-9      # s^-1 PAR BASE à 65 °C — ancre Marrone & Ballantyne 2010
                        # (t½ SSB = 24 ± 2 j, duplex sec 40 bp -> ln2/24j/80 bases, ordre de grandeur)
T_ANCHOR = 338.15       # K (65 °C)
# dry_a : tous les dégâts secs attribués à K1 (dépuration, Ea_d) -> A_d maximale
A_D   = (LAM_65 / (E_AP * F_PURINE)) * np.exp(EA_D / (R_GAS * T_ANCHOR))
# dry_b : tous les dégâts secs attribués à K2 (SSB, Ea_W par hyp. Marrone
# « Ea hydrolyse ≈ identique sec/humide ») -> A_SSB minimale sur le haut T
A_SSB = LAM_65 * np.exp(EA_W / (R_GAS * T_ANCHOR))

def k_wet(T):  return A_W  * np.exp(-EA_W / (R_GAS * T))
def k_dry(T):  return A_D  * np.exp(-EA_D / (R_GAS * T))
def k_ssb(T):  return A_SSB * np.exp(-EA_W / (R_GAS * T))

def heat_flux(t, q_peak):
    return q_peak * np.exp(-((t - T_PEAK) / SIGMA_T)**2)

def T_hist(d, q_peak, mat, eps=EPS, n=240):
    """T(t) à la profondeur d (semi-infinie, flux absorbé) — méthode verrouillée."""
    rho_cp = MATRICES[mat]['rho_cp']
    alpha = MATRICES[mat]['k'] / rho_cp
    t = np.linspace(0, T_END, n)
    T = np.full(n, T0)
    h = t[1] - t[0]
    for i in range(1, n):
        tpr = t[:i]
        tau = t[i] - tpr
        qv = eps * q_peak * np.exp(-((tpr - T_PEAK) / SIGMA_T)**2)
        kern = np.exp(-d**2 / (4 * alpha * tau)) / np.sqrt(np.pi * alpha * tau)
        T[i] = T0 + np.trapezoid(qv * kern / rho_cp, tpr)
        a = d**2 / (4 * alpha)
        u = np.sqrt(a / h)
        corr = eps * q_peak * np.exp(-((t[i] - T_PEAK) / SIGMA_T)**2) / rho_cp \
            * (2 * np.sqrt(h) / np.sqrt(np.pi * alpha) * np.exp(-a / h)
               - (d / alpha) * erfc(u))
        T[i] += corr
    return t, T

def dose_damage(q_peak, d, mat, mode, eps=EPS, n=240):
    """lambda_damage [lésions/base] intégré sur [0, 90 s]."""
    t, T = T_hist(d, q_peak, mat, eps, n)
    if mode == 'wet':
        lam = E_AP * F_PURINE * np.trapezoid(k_wet(T), t)
    elif mode == 'dry_a':
        lam = E_AP * F_PURINE * np.trapezoid(k_dry(T), t)
    elif mode == 'dry_b':
        lam = np.trapezoid(k_ssb(T), t)
    else:
        raise ValueError(mode)
    return lam

def S(q_peak, d, mat, mode, L_amp, eps=EPS, n=240):
    return float(np.exp(-L_amp * dose_damage(q_peak, d, mat, mode, eps, n)))

def d50(q_peak, mat, mode, L_amp, eps=EPS, dmax=0.03, n=240):
    """Profondeur (m) où S = 0,5 ; None si jamais atteinte dans [0, dmax]."""
    if S(q_peak, dmax, mat, mode, L_amp, eps, n) < 0.5:
        return None
    lo, hi = 0.0, dmax
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if S(q_peak, mid, mat, mode, L_amp, eps, n) > 0.5:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)

if __name__ == '__main__':
    print(f"{VERSION}\n")
    print("[sanity] k_wet : 70 °C = %.3g s-1 (attendu 4e-9) ; 121 °C = %.3g ; 200 °C = %.3g"
          % (k_wet(343.15), k_wet(394.15), k_wet(473.15)))
    print("[sanity] k_dry : 65 °C = %.3g ; 200 °C = %.3g | k_ssb : 65 °C = %.3g ; 200 °C = %.3g"
          % (k_dry(338.15), k_dry(473.15), k_ssb(338.15), k_ssb(473.15)))
    print("[sanity] S_100bp (wet, 121 °C/90 s) = %.4f (attendu ~0,997)"
          % S(3e5, 0.0, 'M1', 'wet', 100))
    for q in (1e5, 3e5, 5e5):
        for mode in ('wet', 'dry_a', 'dry_b'):
            d = d50(q, 'M1', mode, 1000)
            print(f"[L1] M1 q={q/1e3:.0f} kW/m2 mode={mode:6s} d50(1kb) = "
                  f"{None if d is None else d*1e3:.2f} mm")
