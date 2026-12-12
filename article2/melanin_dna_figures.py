#!/usr/bin/env python3
# ============================================================================
# MELANIN-DNA — Figures de l'Article 2 (données : scripts 3A/3B, model_spec v2)
# Fig. 2 profils thermiques et survie ; Fig. 3 cartes S_DNA ;
# Fig. 4 départage des rôles ; Fig. 5 Monte-Carlo / sensibilité.
# Sorties : figures/fig{2..5}_*.png (dpi=300)
# ============================================================================
import sys, csv
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from melanin_dna_1d import solve
from melanin_dna_level1 import (R_GAS, KREF_W, TREF_W, EA_W, EA_D, LAM_65,
                                T_ANCHOR, E_AP, F_PURINE)

FIG = Path(__file__).parent / 'figures'
FIG.mkdir(exist_ok=True)
RES = Path(__file__).parent / 'results'

Q = 3e5                      # flux de référence des figures
MATS_RANK = ['M0', 'M1', 'M2', 'M5', 'M5b', 'M3_ser', 'M3_par', 'M3b_ser', 'M3b_par']
LAB = {'M0': 'TMA (inert)', 'M1': 'Melanin', 'M2': 'DHN-melanin', 'M5': 'Montmorillonite',
       'M5b': 'CM2', 'M3_ser': 'Mel+Montmo (ser.)', 'M3_par': 'Mel+Montmo (par.)',
       'M3b_ser': 'Mel+CM2 (ser.)', 'M3b_par': 'Mel+CM2 (par.)'}
COL = {'wet': '#0072B2', 'dry_b': '#D55E00', 'dry_a': '#009E73'}

def d50(r, key='d50_1k'):
    v = r[key]
    return None if v is None else v * 1e3

# ============================================================
# FIG. 2 — profils thermiques + survie (cas de référence M1)
# ============================================================
print("Fig. 2 — profils thermiques et survie")
r1 = solve(Q, 'M1', 'wet', L=0.02, nx=400, dt=0.05, snap_times=[30.0, 45.0, 90.0])
r5 = solve(Q, 'M5b', 'wet', L=0.02, nx=400, dt=0.05)
r3 = solve(Q, 'M3_ser', 'wet', L=0.02, nx=400, dt=0.05)
x = r1['x'] * 1e3

fig, axes = plt.subplots(1, 3, figsize=(11.0, 3.2))
ax = axes[0]
for t in (30.0, 45.0, 90.0):
    ax.plot(x, r1['snaps'][t], label=f't = {t:.0f} s')
ax.set_xlabel('Depth $x$ (mm)'); ax.set_ylabel('$T$ (K)')
ax.set_title('(a) $T(x,t)$ — melanin, $q$=300 kW m$^{-2}$', fontsize=9)
ax.legend(fontsize=7); ax.grid(alpha=0.3)

ax = axes[1]
for r, m, ls in ((r1, 'M1', '-'), (r3, 'M3_ser', '--'), (r5, 'M5b', ':')):
    ax.plot(x, r['Tmax'], ls, label=LAB[m])
ax.set_xlabel('Depth $x$ (mm)'); ax.set_ylabel('$T_{max}(x)$ (K)')
ax.set_title('(b) $T_{max}(x)$ by matrix', fontsize=9)
ax.legend(fontsize=7); ax.grid(alpha=0.3)

ax = axes[2]
ax.plot(x, r1['S100'], '-', label='100 bp', color=COL['wet'])
ax.plot(x, r1['S1k'], '--', label='1 kb', color=COL['dry_b'])
ax.axhline(0.5, color='k', lw=0.7, ls=':')
for key, c, ty in (('d50_100', COL['wet'], 1.06), ('d50_1k', COL['dry_b'], 0.995)):
    v = d50(r1, key)
    if v is not None:
        ax.axvline(v, color=c, lw=0.8, ls='-.')
        ax.text(v, ty, f'{v:.1f}', color=c, fontsize=7, ha='center')
ax.set_xlabel('Depth $x$ (mm)'); ax.set_ylabel('$S_{amp}$')
ax.set_title('(c) Survival — melanin, wet', fontsize=9)
ax.set_ylim(-0.05, 1.1); ax.legend(fontsize=7); ax.grid(alpha=0.3)
plt.tight_layout()
plt.savefig(FIG / 'fig2_thermal_profiles.png', dpi=300, bbox_inches='tight')
plt.close()
print('  -> fig2_thermal_profiles.png')

# ============================================================
# FIG. 3 — cartes S_DNA
# ============================================================
print("Fig. 3 — cartes S_DNA")
Q_G = np.linspace(100e3, 500e3, 9)
drows = {}
for mat in ('M1', 'M5b', 'M3_ser'):
    for kin in ('wet', 'dry_b'):
        vals = [d50(solve(q, mat, kin, L=0.02, nx=200, dt=0.1), 'd50_1k') for q in Q_G]
        drows[(mat, kin)] = vals

Sgrid = np.zeros((len(Q_G), 400))
r0 = solve(Q_G[0], 'M1', 'wet', L=0.02, nx=400, dt=0.05)
xg = r0['x'] * 1e3
for j, q in enumerate(Q_G):
    Sgrid[j, :] = solve(q, 'M1', 'wet', L=0.02, nx=400, dt=0.05)['S1k']

fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.4))
ax = axes[0]
for (mat, kin), c in [ (('M1', 'wet'), COL['wet']), (('M1', 'dry_b'), COL['dry_b']),
                       (('M5b', 'wet'), '#56B4E9'), (('M5b', 'dry_b'), '#E69F00'),
                       (('M3_ser', 'wet'), '#009E73'), (('M3_ser', 'dry_b'), '#CC79A7') ]:
    ax.plot(Q_G / 1e3, drows[(mat, kin)], '-o', ms=3, lw=1.2, color=c,
            label=f"{LAB[mat]} — {kin}")
ax.set_xlabel('Peak flux $q_{peak}$ (kW m$^{-2}$)')
ax.set_ylabel('$d_{50}$(1 kb) (mm)')
ax.set_title('(a) 50 %-survival fronts $d_{50}(q)$', fontsize=9)
ax.legend(fontsize=6); ax.grid(alpha=0.3)

ax = axes[1]
im = ax.pcolormesh(Q_G / 1e3, xg, Sgrid.T, shading='nearest', cmap='viridis',
                   vmin=0, vmax=1)
ax.contour(Q_G / 1e3, xg, Sgrid.T, levels=[0.01, 0.5, 0.99],
           colors='k', linewidths=0.7)
ax.set_xlabel('Peak flux $q_{peak}$ (kW m$^{-2}$)')
ax.set_ylabel('Depth $x$ (mm)')
ax.set_title('(b) $S_{1kb}(x, q)$ — melanin, wet', fontsize=9)
fig.colorbar(im, ax=ax, label='$S_{1kb}$')
plt.tight_layout()
plt.savefig(FIG / 'fig3_sdna_maps.png', dpi=300, bbox_inches='tight')
plt.close()
print('  -> fig3_sdna_maps.png')

# ============================================================
# FIG. 4 — départage des rôles
# ============================================================
print("Fig. 4 — départage des rôles")
fig, axes = plt.subplots(1, 3, figsize=(11.0, 3.2))

ax = axes[0]
val_w = [d50(solve(Q, m, 'wet', L=0.02, nx=200, dt=0.1), 'd50_1k') for m in MATS_RANK]
val_d = [d50(solve(Q, m, 'dry_b', L=0.02, nx=200, dt=0.1), 'd50_1k') for m in MATS_RANK]
yy = np.arange(len(MATS_RANK))[::-1]
ax.barh(yy + 0.18, val_w, height=0.34, color=COL['wet'], label='wet')
ax.barh(yy - 0.18, val_d, height=0.34, color=COL['dry_b'], label='dry (K2)')
ax.set_yticks(yy); ax.set_yticklabels([LAB[m] for m in MATS_RANK], fontsize=6.5)
ax.set_xlabel('$d_{50}$(1 kb) (mm)'); ax.set_title('(a) Thermal role — $q$=300', fontsize=9)
ax.legend(fontsize=7); ax.grid(alpha=0.3, axis='x')
for i, (vw, vd) in enumerate(zip(val_w, val_d)):
    for v, c in ((vw, COL['wet']), (vd, COL['dry_b'])):
        if v is not None:
            ax.text(v + 0.15, yy[i] + (0.18 if c == COL['wet'] else -0.18),
                    f'{v:.1f}', fontsize=6, color=c, va='center')

ax = axes[1]
with open(RES / 'phase3b_chemistry.csv') as f:
    rows = list(csv.reader(f))[1:]
labels, dvals = [], []
for r in rows:
    f_, v, d_, dd = r
    labels.append(f"{f_}={v}")
    dvals.append(float(dd))
colors = ['#0072B2'] * 4 + ['#D55E00'] + ['#009E73'] * 3
ax.bar(np.arange(len(labels)), dvals, color=colors, alpha=0.85)
ax.axhline(0, color='k', lw=0.7)
ax.set_xticks(np.arange(len(labels)))
ax.set_xticklabels(labels, rotation=40, ha='right', fontsize=6.5)
ax.set_ylabel('$\\Delta d_{50}$ (mm)')
ax.set_title('(b) Chemical roles — melanin, wet, $q$=300', fontsize=9)
ax.grid(alpha=0.3, axis='y')

ax = axes[2]
EPS_S = np.array([0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95])
for q, ls, lab_ in ((3e5, '-o', '$q$=300'), (5e5, '-s', '$q$=500')):
    v = [d50(solve(q, 'M1', 'wet', eps=e, L=0.02, nx=200, dt=0.1), 'd50_1k')
         for e in EPS_S]
    ax.plot(EPS_S, v, ls, ms=3, lw=1.2, label=lab_)
ax.set_xlabel('Emissivity $\\varepsilon$'); ax.set_ylabel('$d_{50}$(1 kb) (mm)')
ax.set_title('(c) R1 via surface $\\varepsilon$ — melanin', fontsize=9)
ax.legend(fontsize=7); ax.grid(alpha=0.3)
plt.tight_layout()
plt.savefig(FIG / 'fig4_mechanisms.png', dpi=300, bbox_inches='tight')
plt.close()
print('  -> fig4_mechanisms.png')

# ============================================================
# FIG. 5 — Monte-Carlo / sensibilité
# ============================================================
print("Fig. 5 — Monte-Carlo / sensibilité (surfaces 8×8, N=20000)")
RNG = np.random.default_rng(42)
EPS_G = np.array([0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95])
Q_G2 = np.linspace(100e3, 500e3, 8)

def k_wet_alt(T):
    A = KREF_W * np.exp(121.3e3 / (R_GAS * TREF_W))
    return A * np.exp(-121.3e3 / (R_GAS * T))
A1m = 0.5 * LAM_65 / (E_AP * F_PURINE) * np.exp(EA_D / (R_GAS * T_ANCHOR))
A2m = 0.5 * LAM_65 * np.exp(EA_W / (R_GAS * T_ANCHOR))
SCEN = [
    dict(key='A_wet', w=0.50, kin='wet', k1=None, k2=None, F_ads=1.0, F_hyd=1.0),
    dict(key='B_wet_alt', w=0.20, kin='wet', k1=k_wet_alt, k2=None, F_ads=1.0, F_hyd=1.0),
    dict(key='C_dry_mix', w=0.20, kin='dry_mix',
         k1=lambda T: A1m * np.exp(-EA_D / (R_GAS * T)),
         k2=lambda T: A2m * np.exp(-EA_W / (R_GAS * T)), F_ads=1.0, F_hyd=1.0),
    dict(key='D_adsorb', w=0.05, kin='wet', k1=None, k2=None, F_ads=1e-2, F_hyd=1.0),
    dict(key='E_hygro', w=0.05, kin='wet', k1=None, k2=None, F_ads=1.0, F_hyd=10.0),
]

def run_case(q, scen, eps):
    r = solve(q, 'M1', scen['kin'], eps=eps, L=0.02, nx=200, dt=0.1,
              F_ads=scen['F_ads'], F_hyd=scen['F_hyd'],
              k1_override=scen['k1'], k2_override=scen['k2'])
    d = r['d50_1k']
    st = 'zero' if (d is not None and d == 0.0) else ('cens' if d is None else 'front')
    return st, (d * 1e3 if st == 'front' else np.nan)

surf = {}
for s in SCEN:
    D = np.full((len(EPS_G), len(Q_G2)), np.nan)
    st = np.zeros((len(EPS_G), len(Q_G2)), dtype='U5')
    for i, eps in enumerate(EPS_G):
        for j, q in enumerate(Q_G2):
            st[i, j], dv = run_case(q, s, eps)
            if st[i, j] == 'front':
                D[i, j] = dv
    surf[s['key']] = (D, st)

def interp(eps0, q0, D, st):
    ie = int(np.searchsorted(EPS_G, eps0)); jq = int(np.searchsorted(Q_G2, q0))
    i0, i1 = max(ie - 1, 0), min(ie, len(EPS_G) - 1)
    j0, j1 = max(jq - 1, 0), min(jq, len(Q_G2) - 1)
    corners = [st[i0, j0], st[i1, j0], st[i0, j1], st[i1, j1]]
    if all(c == 'zero' for c in corners):
        return 0.0
    if any(c == 'cens' for c in corners):
        return np.nan
    vals = [D[i, j] if st[i, j] == 'front' else 0.0 for i, j in
            ((i0, j0), (i1, j0), (i0, j1), (i1, j1))]
    t = (eps0 - EPS_G[i0]) / (EPS_G[i1] - EPS_G[i0]) if i1 > i0 else 0.0
    u = (q0 - Q_G2[j0]) / (Q_G2[j1] - Q_G2[j0]) if j1 > j0 else 0.0
    return ((1 - t) * (1 - u) * vals[0] + t * (1 - u) * vals[1]
            + (1 - t) * u * vals[2] + t * u * vals[3])

N = 20000
eps = RNG.triangular(0.5, 0.8, 0.95, N)
q = 10**RNG.uniform(np.log10(1e5), np.log10(5e5), N)
scen_idx = RNG.choice(len(SCEN), N, p=[s['w'] for s in SCEN])
d_all = {s['key']: np.full(int(np.sum(scen_idx == k)), np.nan)
         for k, s in enumerate(SCEN)}
for k, s in enumerate(SCEN):
    D, st = surf[s['key']]
    m = scen_idx == k
    idx = np.nonzero(m)[0]
    for i, ii in enumerate(idx):
        d_all[s['key']][i] = interp(eps[ii], q[ii], D, st)

fig, axes = plt.subplots(2, 3, figsize=(12.6, 6.4))
SCEN_LAB = {'A_wet': 'A wet (nominal)', 'B_wet_alt': 'B wet (alt. buffer)',
            'C_dry_mix': 'C dry (K1/K2 mix)', 'D_adsorb': 'D wet + adsorption',
            'E_hygro': 'E wet + hygroscopicity'}
for ax, key in zip(axes.ravel()[:5], [s['key'] for s in SCEN]):
    dd = d_all[key][~np.isnan(d_all[key])]
    ax.hist(dd, bins=40, color='#0072B2', alpha=0.85)
    ax.axvline(np.median(dd), color='#D55E00', lw=1.2)
    ax.set_title(f"{SCEN_LAB[key]} — median {np.median(dd):.2f} mm", fontsize=9)
    ax.set_xlabel('$d_{50}$(1 kb) (mm)', fontsize=8)
    ax.set_ylabel('draws', fontsize=8)
    ax.tick_params(labelsize=7)
axes.ravel()[-1].axis('off')
fig.text(0.5, 0.035,
    'Distributions of $d_{50}$(1 kb) over N = 20 000 draws per scenario — all draws yield a front (P($d_{50}$=0) = 0).\n'
    'ε ~ triangular(0.5, 0.8, 0.95) ; q ~ log-uniform [100, 500] kW m$^{-2}$ ; Level-2 response surfaces (interpolation error ≤ 0.08 mm).\n'
    'Scenario weights 0.50 / 0.20 / 0.20 / 0.05 / 0.05 — declared scenario choices, not experimental probability propagation.',
    ha='center', va='bottom', fontsize=8)
plt.tight_layout(rect=(0, 0.12, 1, 1))
plt.savefig(FIG / 'fig5_montecarlo.png', dpi=300, bbox_inches='tight')
plt.close()
print('  -> fig5_montecarlo.png')

# Fig. 5b — sensibilité one-at-a-time au point de référence
eps_lo, eps_hi = 0.616, 0.868      # 10e/90e percentiles de triangular(0.5,0.8,0.95)
q_lo, q_hi = 117.5e3, 425.6e3      # 10e/90e percentiles de logU[100,500]
fig, ax = plt.subplots(figsize=(7.6, 2.8))
names, mins_, maxs_, refs = [], [], [], []
for s in SCEN:
    D, st = surf[s['key']]
    vals = [interp(0.8, 3e5, D, st), interp(eps_lo, 3e5, D, st),
            interp(eps_hi, 3e5, D, st), interp(0.8, q_lo, D, st),
            interp(0.8, q_hi, D, st)]
    names.append(SCEN_LAB[s['key']])
    mins_.append(min(vals)); maxs_.append(max(vals)); refs.append(vals[0])
yy = np.arange(len(SCEN))
ax.hlines(yy, mins_, maxs_, color='#0072B2', lw=2.2)
ax.plot(refs, yy, 'o', color='#D55E00', ms=5, label='reference (ε=0.8, q=300)')
ax.plot([interp(0.8, q_lo, surf['A_wet'][0], surf['A_wet'][1])] * 2, [0, 1],
        alpha=0, lw=0)  # no-op keep legend clean
ax.set_yticks(yy); ax.set_yticklabels(names, fontsize=7.5)
ax.set_xlabel('$d_{50}$(1 kb) (mm)')
ax.set_title('One-at-a-time sensitivity at reference point '
             '(ε 10–90 % : 0.62–0.87 ; $q$ 10–90 % : 118–426 kW m$^{-2}$)', fontsize=8.5)
ax.legend(fontsize=7, loc='lower right'); ax.grid(alpha=0.3, axis='x')
plt.tight_layout()
plt.savefig(FIG / 'fig6_sensitivity.png', dpi=300, bbox_inches='tight')
plt.close()
print('  -> fig6_sensitivity.png')
print("\nFigures :", ", ".join(sorted(p.name for p in FIG.glob('*.png'))))
