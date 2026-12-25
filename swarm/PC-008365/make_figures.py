"""Generate publication-quality summary figures for PC-008365 from JSON outputs."""
from __future__ import annotations
import json
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    tr = json.load(open(os.path.join(HERE, 'trajectories_results.json')))
    sup = json.load(open(os.path.join(HERE, 'supplement_checks.json')))
    plt.rcParams.update({'font.size': 9.5, 'axes.linewidth': 0.9, 'lines.linewidth': 1.8})

    # === FIGURE 1: Bulk La3Ni2O7 pressure, envelope, BKT, and Shapley decomposition ===
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.2), dpi=180)
    A = tr['A_bulk_pressure']
    P = np.array(A['P_grid'])
    env = A['core_24_envelope']

    # Panel (a): Independently constrained J_perp(P) and delta_z(P)
    ax = axes[0, 0]
    ax.plot(P, A['inputs']['J_yi'], 'o-', color='#c0392b', label=r'$J_{\perp}$ [Yi25] TB2J ($U$=2 eV)')
    ax.plot(P, A['inputs']['J_zh8'], 's-', color='#2980b9', label=r'$J_{\perp}$ [Zh26] $8|J_{z^2}|$ ($U\approx$4 eV)')
    ax.plot(P, A['inputs']['J_zh4'], 's--', color='#5dade2', label=r'$J_{\perp}$ [Zh26] $4|J_{z^2}|$')
    ax.plot(P, A['inputs']['J_se_ve'], '^-', color='#27ae60', label=r'$J_{\perp}$ [Ve26] scaled $4t_z^2/U_z$')
    ax.set_xlabel('Hydrostatic pressure $P$ (GPa)')
    ax.set_ylabel(r'Interlayer $J_{\perp}$ (eV, $S=1/2$)')
    ax.set_title('(a) Ab-initio bulk $J_{\\perp}(P)$ spread & $\\delta_z(P)$')
    ax.set_ylim(0, 0.80)
    ax.legend(loc='upper left', fontsize=7.5, frameon=False)
    ax2 = ax.twinx()
    ax2.plot(P, A['inputs']['dz_yi'], ':', color='#7f8c8d', label=r'$\delta_z$ [Yi25] TB')
    ax2.plot(P, A['inputs']['dz_ch'], '-.', color='#34495e', label=r'$\delta_z$ [Ch26] full TB')
    ax2.plot(P, A['inputs']['dz_dmft_static'], '-', color='#8e44ad', lw=1.4, label=r'$\delta_z$ [Cr23] DMFT static')
    ax2.set_ylabel(r'$d_{z^2}$ hole doping $\delta_z$', color='#5b2c6f')
    ax2.set_ylim(-0.03, 0.32)
    ax2.legend(loc='upper right', fontsize=7.2, frameon=False)

    # Panel (b): Core 24 envelope + representative trajectories vs [Li25]
    ax = axes[0, 1]
    ax.fill_between(P, env['T_pair_min_K'], env['T_pair_max_K'], color='#bdc3c7', alpha=0.45, label=r'Core-24 $T_{\mathrm{pair}}$ envelope')
    ax.fill_between(P, env['T_BKT_min_K'], env['T_BKT_max_K'], color='#85c1e9', alpha=0.40, label=r'Core-24 $T_{\mathrm{BKT}}$ ($2\Delta/T_c=8$)')
    for k, lbl, col, ls in [
        ('V_txz|J_yi|dz_ch|U_zh|bs1', r'$V=t_{xz}, J_{\mathrm{Yi}}, \delta_z^{\mathrm{Ch}}$ ($T_{\mathrm{pair}}$)', '#c0392b', '-'),
        ('V_txz|J_zh8|dz_dmft_static|U_zh|bs1', r'$V=t_{xz}, J_{\mathrm{Zh8}}, \delta_z^{\mathrm{DMFT}}$ ($T_{\mathrm{BKT}}$)', '#2980b9', '-'),
        ('V_renorm|J_zh8|dz_dmft_static|U_zh|bs1', r'$V=\sqrt{Z_x}2t_{xz}, J_{\mathrm{Zh8}}, \delta_z^{\mathrm{DMFT}}$ ($T_{\mathrm{BKT}}$)', '#8e44ad', '--'),
    ]:
        pts = A['curves'][k]['points']
        y = [p['T_pair_K'] if 'T_{\\mathrm{pair}}' in lbl else p['T_BKT_K']['8.0'] for p in pts]
        ax.plot(P, y, color=col, ls=ls, label=lbl)
    e_on = np.array(A['exp']['onset'])
    e_md = np.array(A['exp']['mid'])
    e_zr = np.array(A['exp']['zero'])
    ax.errorbar(e_on[:, 0], e_on[:, 1], yerr=e_on[:, 2], fmt='ko', ms=4, capsize=2, lw=1.0, label=r'[Li25] $T_c^{\mathrm{onset}}$')
    ax.plot(e_md[:, 0], e_md[:, 1], 'k^', ms=4, mfc='white', label=r'[Li25] $T_c^{\mathrm{mid}}$')
    ax.plot(e_zr[:, 0], e_zr[:, 1], 'ks', ms=3.5, label=r'[Li25] $T_c^{\mathrm{zero}}$')
    ax.set_xlabel('Hydrostatic pressure $P$ (GPa)')
    ax.set_ylabel('Temperature (K)')
    ax.set_ylim(-5, 435)
    ax.set_title('(b) Bulk DSB predictions vs. [Li25] (zero $T_c$ fitting)')
    ax.legend(loc='upper left', fontsize=6.6, frameon=True, framealpha=0.88)

    # Panel (c): Matched-criterion zoom (0-180 K)
    ax = axes[1, 0]
    for k, fld, lbl, col, ls in [
        ('V_txz|J_yi|dz_dmft_static|U_zh|bs1', 'T_0p3_K', r'$0.3T_{\mathrm{pair}}$: $V=t_{xz}, J_{\mathrm{Yi}}, \delta_z^{\mathrm{DMFT}}$', '#e74c3c', '-'),
        ('V_txz|J_zh8|dz_dmft_static|U_zh|bs1', 'T_BKT_K', r'$T_{\mathrm{BKT}}$: $V=t_{xz}, J_{\mathrm{Zh8}}, \delta_z^{\mathrm{DMFT}}$', '#2980b9', '-'),
        ('V_txz|J_se_ve|dz_dmft_static|U_zh|bs1', 'T_BKT_K', r'$T_{\mathrm{BKT}}$: $V=t_{xz}, J_{\mathrm{Ve}}, \delta_z^{\mathrm{DMFT}}$', '#27ae60', '--'),
        ('V_renorm|J_zh8|dz_dmft_dyn|U_zh|bs1|dilJ', 'T_BKT_K', r'$T_{\mathrm{BKT}}$: $V_{\mathrm{ren}}, J_{\mathrm{Zh8}}^{\mathrm{dil}}, \delta_z^{\mathrm{dyn}}$', '#8e44ad', '-.'),
        ('V_txz|J_yi|dz_ch|U_zh|bs1', 'T_BKT_K', r'$T_{\mathrm{BKT}}$: $V=t_{xz}, J_{\mathrm{Yi}}, \delta_z^{\mathrm{Ch}}$', '#d35400', ':'),
    ]:
        pts = A['curves'][k]['points']
        y = [p[fld]['8.0'] if fld == 'T_BKT_K' else p[fld] for p in pts]
        ax.plot(P, y, color=col, ls=ls, label=lbl)
    ax.plot(e_on[:, 0], e_on[:, 1], 'ko-', ms=3.5, lw=1.0, alpha=0.85, label=r'[Li25] $T_c^{\mathrm{onset}}$')
    ax.plot(e_md[:, 0], e_md[:, 1], 'k^--', ms=3.5, lw=1.0, mfc='white', label=r'[Li25] $T_c^{\mathrm{mid}}$')
    ax.plot(e_zr[:, 0], e_zr[:, 1], 'ks', ms=3.2, label=r'[Li25] $T_c^{\mathrm{zero}}$')
    ax.set_xlabel('Hydrostatic pressure $P$ (GPa)')
    ax.set_ylabel('Temperature (K)')
    ax.set_ylim(-5, 175)
    ax.set_title('(c) Matched transition criteria ($0.3T_{\\mathrm{pair}}$, $T_{\\mathrm{BKT}}$ vs. exp)')
    ax.legend(loc='upper right', fontsize=6.7, frameon=True, framealpha=0.88)

    # Panel (d): Exact 5-player Shapley decomposition
    ax = axes[1, 1]
    B = tr['B_shapley_decomposition']
    b_labels = [
        'Yi, Ch\n15→30', 'Yi, Ch\n30→80',
        'Zh8, DMFT\n15→30', 'Zh8, DMFT\n30→80',
        'Zh4, 2txz\n15→30', 'Zh4, 2txz\n30→80',
    ]
    b_items = [
        B['V_txz|J_yi|dz_ch']['rise_15_to_30']['shapley_K'],
        B['V_txz|J_yi|dz_ch']['fall_30_to_80']['shapley_K'],
        B['V_renorm|J_zh8|dz_dmft_static']['rise_15_to_30']['shapley_K'],
        B['V_renorm|J_zh8|dz_dmft_static']['fall_30_to_80']['shapley_K'],
        B['V_2txz|J_zh4|dz_ch']['rise_15_to_30']['shapley_K'],
        B['V_2txz|J_zh4|dz_ch']['fall_30_to_80']['shapley_K'],
    ]
    x = np.arange(len(b_labels))
    p_colors = {'dz': '#8e44ad', 'J': '#c0392b', 't': '#2980b9', 'V': '#e67e22', 'U': '#95a5a6'}
    p_names = {'dz': r'$\delta_z$', 'J': r'$J_{\perp}$', 't': '$t$', 'V': '$V$', 'U': '$U$'}
    pos_b = np.zeros(len(b_labels))
    neg_b = np.zeros(len(b_labels))
    for p_k in ['dz', 'J', 't', 'V', 'U']:
        vals = np.array([it[p_k] for it in b_items])
        pos_v = np.where(vals >= 0, vals, 0.0)
        neg_v = np.where(vals < 0, vals, 0.0)
        ax.bar(x, pos_v, bottom=pos_b, width=0.62, color=p_colors[p_k], label=p_names[p_k])
        ax.bar(x, neg_v, bottom=neg_b, width=0.62, color=p_colors[p_k])
        pos_b += pos_v
        neg_b += neg_v
    totals = [sum(it.values()) for it in b_items]
    ax.plot(x, totals, 'kD', ms=5, label=r'Total $\Delta T_{\mathrm{pair}}$')
    ax.axhline(0, color='k', lw=0.7)
    ax.set_xticks(x)
    ax.set_xticklabels(b_labels, fontsize=7.5)
    ax.set_ylabel(r'Shapley contribution to $\Delta T_{\mathrm{pair}}$ (K)')
    ax.set_title('(d) Exact 5-player Shapley decomposition (GPa)')
    ax.legend(loc='upper right', ncol=3, fontsize=7.2, frameon=False)

    plt.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig1_bulk_pressure_and_shapley.png'))
    plt.close(fig)

    # === FIGURE 2: Strained films (pressure, Ln series, hole doping) & Hund SBMF ===
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.2), dpi=180)

    # Panel (a): Film hydrostatic pressure [Os26] & [Lq26]
    ax = axes[0, 0]
    D = tr['D_film_pressure']
    Pf = np.array(D['P_grid'])
    for k, fld, lbl, col, ls in [
        ('V_txz|J_zh|dz_0_to_0065', 'T_pair_K', r'$V=t_{xz}, J_{\mathrm{Zh}}, \delta_z:0\!\to\!0.065$', '#95a5a6', ':'),
        ('V_txz|J_zh|dz_006_to_014', 'T_BKT_K', r'$T_{\mathrm{BKT}}$: $V=t_{xz}, J_{\mathrm{Zh}}, \delta_z:0.06\!\to\!0.14$', '#2980b9', '-'),
        ('V_2txz|J_zh|dz_006_to_014', 'T_BKT_K', r'$T_{\mathrm{BKT}}$: $V=2t_{xz}, J_{\mathrm{Zh}}, \delta_z:0.06\!\to\!0.14$', '#c0392b', '--'),
        ('V_2txz|J_ve|dz_const0', 'T_BKT_K', r'$T_{\mathrm{BKT}}$: $V=2t_{xz}, J_{\mathrm{Ve}}, \delta_z=0$', '#27ae60', '-.'),
    ]:
        y = [p[fld]['8.0'] if fld == 'T_BKT_K' else p[fld] for p in D['curves'][k]]
        ax.plot(Pf, y, color=col, ls=ls, label=lbl)
    sm = np.array(D['exp']['Os26_Sm'])
    nd = np.array(D['exp']['Os26_Nd'])
    lq = np.array(D['exp']['Lq26_LaPr'])
    ax.plot(sm[:, 0], sm[:, 1], 'ko-', ms=4, lw=1.1, label=r'[Os26] La$_2$SmNi$_2$O$_7$ onset')
    ax.plot(nd[:, 0], nd[:, 1], 'ks--', ms=3.8, lw=1.0, mfc='white', label=r'[Os26] La$_2$NdNi$_2$O$_7$ onset')
    ax.plot(lq[:, 0], lq[:, 1], 'k^:', ms=4, lw=1.0, label=r'[Lq26] (La,Pr)$_3$Ni$_2$O$_7$ onset')
    ax.set_xlabel('Film hydrostatic pressure $P$ (GPa)')
    ax.set_ylabel('Temperature (K)')
    ax.set_ylim(-5, 165)
    ax.set_title('(a) Strained films under pressure (bracketed inputs)')
    ax.legend(loc='lower right', fontsize=6.5, frameon=True, framealpha=0.88)

    # Panel (b): La2LnNi2O7 c-axis series ([Os26])
    ax = axes[0, 1]
    ln_s = sup['Ln_dz_neg006']
    c_vals = [r['c_A'] for r in ln_s]
    tc_exp = [r['Tc_exp_K'] for r in ln_s]
    ln_names = [r['Ln'] for r in ln_s]
    ax.plot(c_vals, tc_exp, 'ko-', ms=5, label=r'[Os26] $T_c^{\mathrm{onset}}$')
    for r in ln_s:
        ax.annotate(r['Ln'], (r['c_A'], r['Tc_exp_K']), textcoords='offset points', xytext=(0, 6), ha='center', fontsize=7.5)
    ax.plot(c_vals, [0.3 * r['Tp_dz_m006_K'] for r in ln_s], 's--', color='#c0392b', label=r'$0.3T_{\mathrm{pair}}$: fixed $\delta_z=-0.06$, $J(c)\propto c^{-7}$')
    ax.plot(c_vals, [0.3 * r['Tp_dz_shift_K'] for r in ln_s], '^-', color='#8e44ad', label=r'$0.3T_{\mathrm{pair}}$: hyp. $\delta_z:-0.06\!\to\!+0.02$')
    ax.plot(c_vals, [0.3 * r['Tp_Jyi_dz_p006_K'] for r in ln_s], 'd:', color='#2980b9', label=r'$0.3T_{\mathrm{pair}}$: $J_{\mathrm{Yi}}$, fixed $\delta_z=+0.06$')
    ax.set_xlabel(r'$c$-axis lattice constant ($\mathrm{\AA}$)')
    ax.set_ylabel('Temperature (K)')
    ax.set_ylim(-4, 62)
    ax.set_title(r'(b) AP La$_2$LnNi$_2$O$_7$ $c$-axis trend ($a=3.75\,\mathrm{\AA}$)')
    ax.legend(loc='upper left', fontsize=6.9, frameon=True, framealpha=0.88)

    # Panel (c): Film hole doping ([Lu26] La2SmNi2O7+delta)
    ax = axes[1, 0]
    E = tr['E_film_doping']
    exp_lu = np.array(E['exp_Lu26'])
    dO = exp_lu[:, 0]
    ax.plot(dO, exp_lu[:, 1], 'ko-', ms=4.5, lw=1.2, label=r'[Lu26] $T_c^{\mathrm{onset}}$')
    ax.plot(dO, exp_lu[:, 2], 'k^--', ms=4.0, lw=1.0, mfc='white', label=r'[Lu26] $T_c^{50\%}$')
    ax.plot(dO, [0.3 * p['T_pair_K'] for p in E['dsb_curves']['TB_no_gamma_U4|J_rixs|V_txz']], 's-', color='#c0392b',
            label=r'$0.3T_{\mathrm{pair}}$: TB no-$\gamma$ ($U$=4, $\delta_z:-0.14\!\to\!+0.03$)')
    ax.plot(dO, [0.3 * p['T_pair_K'] for p in E['dsb_curves']['TB_gamma_at_EF|J_rixs|V_txz']], 'o--', color='#2980b9',
            label=r'$0.3T_{\mathrm{pair}}$: TB $\gamma$@$E_F$ ($\delta_z:+0.02\!\to\!+0.21$)')
    ax.plot(dO, [0.3 * p['T_pair_K'] for p in E['dsb_curves']['linear_dz0_0.0|dil0|J_wy01|V_txz']], '^:', color='#27ae60',
            label=r'$0.3T_{\mathrm{pair}}$: linear $\delta_z=\delta_O$, $J=0.1t$')
    ax.plot(dO, [p['TBKT_K'] for p in sup['doping_tb_U4_BKT']], 'd-.', color='#8e44ad',
            label=r'$T_{\mathrm{BKT}}$: TB no-$\gamma$ ($U$=4, $J_{\mathrm{RIXS}}$)')
    ax.axvline(0.0, color='gray', lw=0.7, ls=':')
    ax.set_xlabel(r'Added holes/Ni ($\delta_O$ or $x_{\mathrm{Ca}}/2$)')
    ax.set_ylabel('Temperature (K)')
    ax.set_ylim(-5, 118)
    ax.set_title(r'(c) Film hole doping vs. [Lu26] La$_2$SmNi$_2$O$_{7+\delta}$')
    ax.legend(loc='upper right', fontsize=6.4, frameon=True, framealpha=0.88)

    # Panel (d): Competing one-orbital Hund t-J_perp SBMF baseline (bulk P)
    ax = axes[1, 1]
    F = tr['F_hund_sbmf']
    ax.plot(P, [p['T_pair_K'] for p in F['bulk_P']['J_yi|pure']], 'o-', color='#c0392b', label=r'Hund SBMF pure, $J_{\mathrm{Yi}}$')
    ax.plot(P, [p['T_pair_K'] for p in F['bulk_P']['J_zh8|pure']], 's-', color='#2980b9', label=r'Hund SBMF pure, $J_{\mathrm{Zh8}}$')
    ax.plot(P, [p['T_pair_K'] for p in F['bulk_P']['J_zh8|gutz']], 's--', color='#5dade2', label=r'Hund SBMF Gutzwiller, $J_{\mathrm{Zh8}}$')
    ax.plot(P, [p['T_pair_K'] for p in F['bulk_P']['J_se_ve|pure']], '^-', color='#27ae60', label=r'Hund SBMF pure, $J_{\mathrm{Ve}}$')
    ax.plot(e_on[:, 0], e_on[:, 1], 'ko-', ms=4, lw=1.1, label=r'[Li25] $T_c^{\mathrm{onset}}$')
    ax.set_xlabel('Hydrostatic pressure $P$ (GPa)')
    ax.set_ylabel('Temperature (K)')
    ax.set_ylim(-15, 570)
    ax.set_title(r'(d) Competing 1-orbital Hund $t$–$J_{\perp}$ SBMF baseline')
    ax.legend(loc='upper right', fontsize=7.1, frameon=True, framealpha=0.88)

    plt.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig2_films_doping_and_hund.png'))
    plt.close(fig)
    print("Saved fig1_bulk_pressure_and_shapley.png and fig2_films_doping_and_hund.png")


if __name__ == '__main__':
    main()
