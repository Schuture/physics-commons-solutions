"""Generate 3 publication-grade figures for PC-005269 directly from results_data.json."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

DIR = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(DIR, 'results_data.json')))

plt.rcParams.update({
    'font.size': 9.5,
    'axes.labelsize': 10,
    'axes.titlesize': 10.5,
    'legend.fontsize': 8,
    'figure.dpi': 150,
})

# --- Figure 1: Coherence length vs crossing angle, waist, and (p, eta) phase map ---
fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.8))

# Panel (a): L_c vs crossing half-angle alpha (H22, m=0, 0.5 bar carvone, eta=0.5%, w0=60 um)
ax = axes[0]
sa = d['parameter_scans']['scan_alpha']
al = np.array([r['alpha_deg'] for r in sa])
lc_ch = np.array([r['Lc_ch_mm'] for r in sa])
lc_sl = np.array([r['Lc_slip_mm'] for r in sa])
lc_gm = np.array([np.pi / abs(r['dk_geom']) * 1e3 for r in sa])
ax.loglog(al, lc_ch, 'o-', color='#1f77b4', lw=1.8, label=r'$L_{c,\mathrm{ch}}$ (total)')
ax.loglog(al, lc_gm, '--', color='#7f7f7f', lw=1.3, label=r'$L_{c,\mathrm{geom}}=\pi/|\Delta k_{\mathrm{geom}}|$')
ax.loglog(al, lc_sl, 's-', color='#d62728', lw=1.6, label=r'$L_{c,\mathrm{slip}}$ (chiral-achiral)')
ax.axhline(0.00265, color='#2ca02c', ls=':', lw=1.0)
ax.annotate('10 deg: 2.65 um', xy=(10.0, 0.00265), xytext=(2.4, 0.0012),
            fontsize=7.5, color='#2ca02c', arrowprops=dict(arrowstyle='->', color='#2ca02c', lw=0.8))
ax.set_xlabel(r'Crossing half-angle $\alpha$ (deg)')
ax.set_ylabel('Coherence length (mm)')
ax.set_title(r'(a) H22 ($m=0$): $L_c$ vs $\alpha$')
ax.grid(True, which='both', alpha=0.25)
ax.legend(loc='lower left')

# Panel (b): L_c vs focal waist w0 (H22, m=0, alpha=1 deg, 0.5 bar carvone, eta=0.5%)
ax = axes[1]
sw = d['parameter_scans']['scan_w0']
w0s = np.array([r['w0_um'] for r in sw])
ax.loglog(w0s, [r['Lc_ch_mm'] for r in sw], 'o-', color='#1f77b4', lw=1.8, label=r'$L_{c,\mathrm{ch}}$')
ax.loglog(w0s, [r['Lc_slip_mm'] for r in sw], 's-', color='#d62728', lw=1.8, label=r'$L_{c,\mathrm{slip}}$')
ax.loglog(w0s, [r['zR1_mm'] for r in sw], '^--', color='#2ca02c', lw=1.3, label=r'$z_{R,1}$')
ax.set_xlabel(r'Focal waist $w_{0,1}$ ($\mu$m)')
ax.set_ylabel('Length (mm)')
ax.set_title(r'(b) Gouy clamping vs waist $w_0$')
ax.grid(True, which='both', alpha=0.25)
ax.legend(loc='upper left')

# Panel (c): 3D Maxwell H22 |CD| and L_c vs diffraction order m & harmonic q
ax = axes[2]
sq = d['parameter_scans']['scan_q']
qs = np.array([r['q'] for r in sq])
cd_th = np.array([r['CD_thin_pct'] for r in sq])
cd_3d = np.array([r['CD_3d_pct'] for r in sq])
w_bar = 0.36
ax.bar(qs - w_bar/2, cd_th, width=w_bar, color='#aec7e8', edgecolor='#1f77b4', label='Thin plane (z=0)')
ax.bar(qs + w_bar/2, cd_3d, width=w_bar, color='#ff7f0e', edgecolor='#b44c00', label='3D Maxwell (L=1.2 mm)')
ax.axhline(0.0, color='k', lw=0.7)
ax.set_xlabel('Harmonic order $q$')
ax.set_ylabel('Far-field CD (%)')
ax.set_title(r'(c) Thin-plane vs 3D Maxwell CD')
ax.set_xticks(qs)
ax.grid(True, axis='y', alpha=0.25)
ax.legend(loc='upper left')

plt.tight_layout()
plt.savefig(os.path.join(DIR, 'fig1_coherence_lengths.png'), bbox_inches='tight')
plt.close()

# --- Figure 2: 2-color slip-limited vs 3-color exact phase-matched buildup + capillary ---
fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.8))

# Panel (a): 2-color H22 at exact dk_ch=0 (0.5 bar carvone, alpha=0.5 deg, w0=300 um, eta=0.820%)
ax = axes[0]
c2 = d['two_vs_three_vs_capillary']['two_color_dkch0']
Lz2 = np.array(c2['Lz_mm'])
dI2 = np.array(c2['dI'])
dI2_n = dI2 / np.max(np.abs(dI2))
CD2 = np.array(c2['CD_pct'])
ax.plot(Lz2, dI2_n, color='#d62728', lw=1.8, label=r'Normalized $\Delta I = I_R - I_S$')
ax.axhline(0.0, color='k', lw=0.7)
ax.axvline(c2['Lc_slip_mm'], color='#d62728', ls='--', lw=1.0, label=rf"$L_{{c,\mathrm{{slip}}}}={c2['Lc_slip_mm']:.2f}$ mm")
ax.set_xlabel('Medium length $L$ (mm)')
ax.set_ylabel(r'$\Delta I(L) / \max|\Delta I|$')
ax.set_title(r'(a) 2-color ($\omega,2\omega$) at $\Delta k_{\mathrm{ch}}=0$')
ax.grid(True, alpha=0.25)
ax.legend(loc='lower right')

# Panel (b): 3-color (w, 3w, 4w) H21 monotonic L^2 buildup vs collinear mismatch
ax = axes[1]
c3 = d['two_vs_three_vs_capillary']['three_color_w3w4w_3d']
Lz3 = np.array(c3['Lz_mm'])
dI_m = np.array(c3['dI_matched'])
dI_c = np.array(c3['dI_collinear'])
sc = np.max(np.abs(dI_m))
ax.plot(Lz3, dI_m / sc, color='#1f77b4', lw=2.0, label=rf"Matched ($\alpha_{{3\omega}}={c3['alpha_3w_mrad']:.2f}$ mrad)")
ax.plot(Lz3, dI_c / sc, color='#ff7f0e', ls='--', lw=1.6, label=r'Collinear ($\alpha_{3\omega}=0$)')
# Ideal L^2 guide
ax.plot(Lz3, (Lz3 / Lz3[-1])**2, 'k:', lw=1.2, label=r'Ideal $L^2$')
ax.set_xlabel('Medium length $L$ (mm)')
ax.set_ylabel(r'$\Delta I(L) / \Delta I_{\mathrm{matched}}(20\mathrm{mm})$')
ax.set_title(r'(b) 3-color ($\omega,3\omega,4\omega$) H21')
ax.grid(True, alpha=0.25)
ax.legend(loc='upper left')

# Panel (c): Capillary 2-color simultaneous phase-matching curve a(p) for TM0 + TE2/TE3 -> TM0
ax = axes[2]
p_vals = np.linspace(0.05, 2.0, 200)
for rec in d['two_vs_three_vs_capillary']['capillary_high_q']:
    if rec['pa2_star'] is None:
        continue
    m_lbl = 'TE2' if abs(rec['u2'] - 10.1735) < 0.01 else 'TE3'
    ls = '-' if rec['gas'] == 'carvone' else '--'
    col = '#1f77b4' if m_lbl == 'TE2' else '#2ca02c'
    a_um = np.sqrt(rec['pa2_star'] / p_vals) * 1e6
    ax.plot(p_vals, a_um, ls=ls, color=col, lw=1.8,
            label=f"{rec['gas'].capitalize()} TM0+{m_lbl} ($\\eta_*={100*rec['eta_star']:.2f}\\%$)")
ax.set_xlabel('Gas pressure $p$ (bar)')
ax.set_ylabel(r'Capillary radius $a$ ($\mu$m)')
ax.set_title(r'(c) 2-color capillary $\Delta k_{\mathrm{ch}}=\Delta k_{21}=0$')
ax.set_ylim(30, 420)
ax.grid(True, alpha=0.25)
ax.legend(loc='upper right', fontsize=7.2)

plt.tight_layout()
plt.savefig(os.path.join(DIR, 'fig2_two_vs_three_color.png'), bbox_inches='tight')
plt.close()

# --- Figure 3: Convergence suite (orientation, dipole table, dx/dy/dz + finer run) ---
fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.6))
cv = d['convergence']

# Panel (a): Orientation & dipole-table convergence
ax = axes[0]
n_ori = [r['n_ori'] for r in cv['conv_orientation'][:-1]]
ax.loglog(n_ori, [max(r['rel_err_ach'], 1e-16) for r in cv['conv_orientation'][:-1]], 'o-', label='SO(3) achiral')
ax.loglog(n_ori, [max(r['rel_err_ch'], 1e-16) for r in cv['conv_orientation'][:-1]], 's-', label='SO(3) chiral')
ax.set_xlabel(r'Orientation grid size $N_{\mathrm{ori}}$')
ax.set_ylabel('Relative error vs 14x28x28')
ax.set_title('(a) Orientation quadrature')
ax.grid(True, which='both', alpha=0.25)
ax.legend()

# Panel (b): dx and dy convergence of far-field CD
ax = axes[1]
ref_cd = cv['finer_run']['CD_pct']
ax.semilogx([r['Nx'] for r in cv['conv_dx']], [r['CD_pct'] for r in cv['conv_dx']], 'o-', color='#1f77b4', label='Scan $N_x$ ($N_y=24,N_z=97$)')
ax.axhline(ref_cd, color='#d62728', ls='--', lw=1.2, label=f'Finer ($1024\\times48\\times193$): {ref_cd:.3f}%')
ax.set_xlabel(r'Transverse grid $N_x$ ($L_x=600\,\mu$m)')
ax.set_ylabel('Far-field H22 ($m=0$) CD (%)')
ax.set_title(r'(b) Transverse $\Delta x$ convergence')
ax.grid(True, which='both', alpha=0.25)
ax.legend(loc='lower right')

# Panel (c): dz convergence of far-field CD & Ich
ax = axes[2]
ax.semilogx([r['dz_um'] for r in cv['conv_dz']], [r['CD_pct'] for r in cv['conv_dz']], 'o-', color='#2ca02c', label='Scan $\\Delta z$ ($N_x=512,N_y=24$)')
ax.axhline(ref_cd, color='#d62728', ls='--', lw=1.2, label=f'Finer run: {ref_cd:.3f}%')
ax.set_xlabel(r'Axial step $\Delta z$ ($\mu$m)')
ax.set_ylabel('Far-field H22 ($m=0$) CD (%)')
ax.set_title(r'(c) Axial $\Delta z$ convergence')
ax.invert_xaxis()
ax.grid(True, which='both', alpha=0.25)
ax.legend(loc='lower right')

plt.tight_layout()
plt.savefig(os.path.join(DIR, 'fig3_convergence.png'), bbox_inches='tight')
plt.close()

print("Generated fig1_coherence_lengths.png, fig2_two_vs_three_color.png, fig3_convergence.png")
