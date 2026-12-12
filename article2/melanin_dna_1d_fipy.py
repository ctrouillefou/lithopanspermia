#!/usr/bin/env python3
# ============================================================================
# MELANIN-DNA — Level 2 (FiPy) : cross-check de l'implémentation NumPy
# Protocole Article 1 (thermal_1d_fipy.py, LECTURE SEULE) : BC Robin grise par
# terme source implicite sur la cellule 0 + Picard ; arrière adiabatique.
# Comparaison des d50_1kb avec melanin_dna_1d.py (accord attendu ≤ 0,1 %).
# Environnement : /home/cmtro/reentry-bio-env/bin/python (FiPy 4.0.3)
# ============================================================================
import numpy as np
from fipy import CellVariable, Grid1D, TransientTerm, DiffusionTerm, ImplicitSourceTerm
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from melanin_dna_level1 import MATRICES, k_wet, F_PURINE, E_AP, T0, T_PEAK, SIGMA_T, T_END

SIGMA = 5.67e-8
VERSION = "melanin_dna_1d_fipy v1.0 (cross-check)"

def heat_flux(t, q):
    return q * np.exp(-((t - T_PEAK) / SIGMA_T)**2)

def solve_fipy(q, mat, eps=0.8, L=0.02, nx=400, dt=0.05, n_picard=3):
    K, RC = MATRICES[mat]['k'], MATRICES[mat]['rho_cp']
    dx = L / nx
    mesh = Grid1D(nx=nx, dx=dx)
    T = CellVariable(mesh=mesh, value=T0, hasOld=True)
    cell0 = CellVariable(mesh=mesh, value=0.0); cell0[0] = 1.0
    rad_coeff = CellVariable(mesh=mesh, value=0.0)
    src = CellVariable(mesh=mesh, value=0.0)
    eq = (TransientTerm(coeff=RC, var=T) ==
          DiffusionTerm(coeff=K, var=T) + src
          - ImplicitSourceTerm(coeff=rad_coeff, var=T))
    lam = np.zeros(nx)
    t = 0.0
    while t < T_END - 1e-12:
        q_abs = eps * heat_flux(t, q)
        Told = T.value.copy()
        for _ in range(n_picard):
            rad_coeff.setValue(4 * eps * SIGMA * Told**3 / dx * cell0.value)
            src.setValue((q_abs + eps * SIGMA * (3 * Told**4 + T0**4)) / dx * cell0.value)
            eq.solve(var=T, dt=dt)
            Told = T.value.copy()
        T.updateOld()
        lam += k_wet(T.value) * dt
        t += dt
    lam_dam = E_AP * F_PURINE * lam
    S1k = np.exp(-1000 * lam_dam)
    x = (np.arange(nx) + 0.5) * dx
    above = S1k > 0.5
    if above.all():
        return 0.0
    if not above.any():
        return None
    i0 = int(np.argmax(above)); i1 = i0 - 1
    return x[i1] + (0.5 - S1k[i1]) * (x[i0] - x[i1]) / (S1k[i0] - S1k[i1])

if __name__ == '__main__':
    import json, time
    from melanin_dna_1d import solve as solve_np
    print(f"{VERSION}\n")
    print(f"    {'cas':>18} {'d50 NumPy mm':>13} {'d50 FiPy mm':>13} {'écart %':>9}")
    cases = [(3e5, 'M1')]
    for q, mat in cases:
        d_np = solve_np(q, mat, 'wet', L=0.02, nx=400, dt=0.05)['d50_1k'] * 1e3
        d_fi = solve_fipy(q, mat, L=0.02, nx=400, dt=0.05) * 1e3
        ecart = 100 * abs(d_np - d_fi) / d_np
        print(f"    {mat+' q='+str(int(q/1e3)):>18} {d_np:13.3f} {d_fi:13.3f} {ecart:9.3f}")
    print("\n    Critère protocole : accord ≤ 0,1 % (Article 1).")
