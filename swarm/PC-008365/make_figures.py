"""Plot the stored pressure, strain and doping calculations. No fitted curves."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
import numpy as np

HERE = Path(__file__).resolve().parent
INK, BLUE, RED, PURPLE = '#16283c', '#11699d', '#be402f', '#74449c'
TEAL, AMBER, SLATE = '#087b72', '#c67b12', '#697c8d'
PRESSURE, KELVIN = 'Hydrostatic pressure (GPa)', 'Temperature (K)'
DOPING = r'Nominal added holes per Ni, $\delta_O$'


def read(filename):
    return json.loads((HERE / filename).read_text())


def setup(ax, title, x, y=KELVIN):
    ax.set_title(title, loc='left', pad=10, weight='bold', size=11.5)
    ax.set(xlabel=x, ylabel=y)
    ax.grid(axis='y', color='#e1e7ea', lw=0.75)
    ax.set_axisbelow(True)
    ax.margins(x=0.04)


def key(ax, cols=2, other=None, offset=-.235):
    handles, labels = ax.get_legend_handles_labels()
    if other is not None:
        extra_handles, extra_labels = other.get_legend_handles_labels()
        handles += extra_handles
        labels += extra_labels
    ax.legend(handles, labels, loc='upper center', ncol=cols,
              bbox_to_anchor=(.5, offset), frameon=False, fontsize=8.5,
              borderaxespad=0., handlelength=2.3, columnspacing=1.35, handletextpad=.55)


def bkt(rows):
    return [p['T_BKT_K']['8.0'] for p in rows]


def pair(rows):
    return np.array([p['T_pair_K'] for p in rows])


def exp_bulk(ax, a, errors=False):
    on, mid, zr = (np.asarray(a['exp'][k]) for k in ('onset', 'mid', 'zero'))
    if errors:
        ax.errorbar(on[:, 0], on[:, 1], yerr=on[:, 2], fmt='o', color=INK, ms=4,
                    capsize=2, lw=1, label='[Li25] onset', zorder=5)
    else:
        ax.plot(on[:, 0], on[:, 1], 'o', c=INK, ms=4, label='[Li25] onset')
    ax.plot(mid[:, 0], mid[:, 1], '^', ms=5, mew=1.2, mfc='white', c=INK,
            label='[Li25] midpoint', zorder=5)
    ax.plot(zr[:, 0], zr[:, 1], 's', c=INK, ms=4, label='[Li25] zero R', zorder=5)


def bulk_figure(tr, peak):
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.2), layout='constrained')
    a = tr['A_bulk_pressure']
    p = np.array(a['P_grid'])
    env = a['core_24_envelope']

    ax = axes[0, 0]
    setup(ax, '(a)  Exchange and orbital filling', PRESSURE, r'$J_\perp$ (eV)')
    for name, label, color, mark in [
        ('J_yi', r'$J$ Yi', RED, 'o-'), ('J_zh8', r'$J$ Zh8', BLUE, 's-'),
        ('J_zh4', r'$J$ Zh4', SLATE, 's--'), ('J_se_ve', r'$J$ Ve', TEAL, '^-')
    ]:
        ax.plot(p, a['inputs'][name], mark, color=color, label=label)
    ax.set_ylim(0, .81)
    other = ax.twinx()
    other.spines['right'].set_visible(True)
    other.plot(p, a['inputs']['dz_ch'], ':', color=PURPLE, lw=2.5, label=r'$\delta_z$ TB')
    other.plot(p, a['inputs']['dz_dmft_static'], '-.', color=PURPLE, lw=2.,
               label=r'$\delta_z$ shifted')
    other.set_ylabel(r'$1-n_z$ per Ni', color=PURPLE)
    other.tick_params(axis='y', labelcolor=PURPLE)
    other.set_ylim(-.02, .20)
    key(ax, 3, other=other)

    ax = axes[0, 1]
    setup(ax, '(b)  Range across 24 input sets', PRESSURE)
    for name, color, label in [('T_pair', '#e0e5eb', r'$T_{\rm pair}$ range'),
                               ('T_BKT', '#96cadd', r'$T_{\rm BKT}$ range')]:
        ax.fill_between(p, env[name + '_min_K'], env[name + '_max_K'], color=color, label=label)
    ax.plot(p, pair(a['curves']['V_txz|J_yi|dz_ch|U_zh|bs1']['points']), 'o-',
            c=RED, label=r'$T_{\rm pair}$, Yi + TB, $V=t_{xz}$')
    exp_bulk(ax, a, errors=True)
    ax.set_ylim(-8, max(env['T_pair_max_K']) * 1.07)
    key(ax, 2)

    ax = axes[1, 0]
    setup(ax, '(c)  Refined stiffness estimates at gap ratio 8', PRESSURE)
    for n, color, marker in [(24, RED, 'o-'), (40, AMBER, 's--')]:
        pts = peak[f'refined_{n}']['points']
        ax.plot([r['P'] for r in pts], [r['T_BKT_K'] for r in pts], marker,
                color=color, mfc='white', mew=1.4, label=rf'$V=2t_{{xz}}$, $n_k={n}$')
    ax.plot(p, bkt(a['curves']['V_txz|J_zh8|dz_dmft_static|U_zh|bs1']['points']),
            '^-', c=BLUE, label=r'$V=t_{xz}$, $n_k=24$')
    ax.axvline(18, c=SLATE, ls=':', lw=1., zorder=0)
    exp_bulk(ax, a)
    ax.set_ylim(-4, 130)
    ax.text(.98, .96, r'Zh8, shifted $\delta_z$', transform=ax.transAxes,
            ha='right', va='top', fontsize=9, color=SLATE)
    key(ax, 3)

    ax = axes[1, 1]
    setup(ax, '(d)  Contributions to the pairing change', 'Pressure interval (GPa)',
          r'Contribution to $\Delta T_{\rm pair}$ (K)')
    b = tr['B_shapley_decomposition']
    ticks, items = [], []
    for label, name in [('Yi, TB', 'V_txz|J_yi|dz_ch'),
                        ('Zh8, TB', 'V_txz|J_zh8|dz_ch'),
                        ('Zh8, S', 'V_renorm|J_zh8|dz_dmft_static'),
                        ('Zh4, TB', 'V_2txz|J_zh4|dz_ch')]:
        for interval, tag in [('15→30', 'rise_15_to_30'), ('30→80', 'fall_30_to_80')]:
            ticks.append(label+'\n'+interval)
            items.append(b[name][tag]['shapley_K'])
    x = np.arange(len(ticks))
    pos = np.zeros(len(ticks))
    neg = np.zeros(len(ticks))
    for k, label, col in [('dz', r'$\delta_z$', PURPLE), ('J', r'$J_\perp$', RED),
                          ('t', '$t$', BLUE), ('V', '$V$', AMBER), ('U', '$U$', '#819891')]:
        vals = np.array([r[k] for r in items])
        ax.bar(x, vals, bottom=np.where(vals >= 0, pos, neg), width=.62, color=col, label=label)
        pos += np.maximum(vals, 0)
        neg += np.minimum(vals, 0)
    ax.plot(x, [sum(it.values()) for it in items], 'D', mfc=INK, mec='white',
            ms=6.5, label='Total')
    ax.axhline(0, c=INK, lw=.8)
    for split in [1.5, 3.5, 5.5]:
        ax.axvline(split, color='#c6d3da', lw=.8)
    ax.set_xticks(x, ticks, fontsize=8)
    key(ax, 6)
    fig.savefig(HERE / 'fig1_bulk_pressure_and_shapley.png', dpi=175)
    plt.close(fig)


def film_figure(tr, sup, grid):
    fig, axes = plt.subplots(3, 2, figsize=(12.5, 13.5), layout='constrained')
    a, d, e, f = (tr[name] for name in
                  ['A_bulk_pressure', 'D_film_pressure', 'E_film_doping', 'F_hund_sbmf'])
    pf = d['P_grid']
    ax = axes[0, 0]
    setup(ax, '(a)  Strained films under hydrostatic pressure', PRESSURE)
    for v, label, col in [('V_txz', r'$V=t_{xz}$', BLUE), ('V_2txz', r'$V=2t_{xz}$', RED)]:
        ax.plot(pf, bkt(d['curves'][v+'|J_zh|dz_006_to_014']), 'o-', c=col,
                label=r'$T_{\rm BKT}$, '+label)
    for name, ion, mark, color in [('Os26_Sm', 'Sm', 's', INK), ('Os26_Nd', 'Nd', '^', PURPLE)]:
        data = np.array(d['exp'][name], dtype=float)
        ax.plot(data[:, 0], data[:, 1], mark+'--', c=color, ms=5, lw=1.2, label=ion+' high')
        ax.plot(data[:, 0], data[:, 2], mark+':', c=color, ms=5, lw=1.2, mfc='white', label=ion+' low')
    la = np.array(d['exp']['Lq26_LaPr'])
    ax.plot(la[:, 0], la[:, 1], 'd-.', c=TEAL, lw=1.2, label='[Lq26] onset')
    ax.set_ylim(-5, 119)
    ax.set_xticks([0, 4, 8, 12, 16, 20])
    ax.text(.025, .96, r'$\delta_z:0.06\rightarrow0.14$, $\alpha=0.34$', transform=ax.transAxes,
            ha='left', va='top', color=SLATE, fontsize=9)
    key(ax, 3)

    ax = axes[0, 1]
    setup(ax, '(b)  Rare-earth substitution at ambient pressure', r'$c$-axis lattice constant (Å)')
    ln = sup['Ln_dz_neg006']
    c = [r['c_A'] for r in ln]
    for name, col, ls, label in [
        ('Tp_dz_m006_K', RED, 's--', r'RIXS, $\delta_z=-0.06$'),
        ('Tp_dz_shift_K', PURPLE, '^:', r'RIXS, shifted $\delta_z$'),
        ('Tp_Jyi_dz_p006_K', BLUE, 'd-.', r'Yi, $\delta_z=+0.06$')]:
        ax.plot(c, [.3*r[name] for r in ln], ls, color=col, label=label)
    ax.plot(c, [r['Tc_exp_K'] for r in ln], 'o-', color=INK, lw=1.35, label='[Os26] onset')
    for r in ln:
        delta = {'Nd': (-12, 4), 'Sm': (-4, 8), 'Eu': (11, -4), 'Dy': (-10, 4)}.get(r['Ln'], (0, 7))
        ax.annotate(r['Ln'], (r['c_A'], r['Tc_exp_K']), textcoords='offset points',
                    xytext=delta, ha='center', fontsize=8, color=INK)
    ax.text(.03, .96, r'Model curves show $0.3T_{\rm pair}$', transform=ax.transAxes,
            ha='left', va='top', color=SLATE, fontsize=9)
    ax.set_ylim(-3, 56)
    key(ax)

    ax = axes[1, 0]
    setup(ax, '(c)  Oxygen tuning in the two-component model', DOPING)
    exp = np.asarray(e['exp_Lu26'])
    dh = exp[:, 0]
    u4 = 'TB_no_gamma_U4|'
    for name, col, ls, label in [
        (u4+'J_rixs|V_txz', RED, 's-', r'$0.3T_{\rm pair}$, RIXS'),
        (u4+'J_yi|V_txz', BLUE, '^--', r'$0.3T_{\rm pair}$, Yi'),
        ('TB_gamma_at_EF|J_rixs|V_txz', TEAL, 'd:', r'$0.3T_{\rm pair}$, RIXS with $\gamma$')]:
        ax.plot(dh, .3*pair(e['dsb_curves'][name]), ls, color=col, mfc='white', label=label)
    ax.plot(dh, bkt(e['dsb_curves'][u4+'J_rixs|V_txz']), 'o-.', color=PURPLE,
            label=r'$T_{\rm BKT}$, RIXS')
    ax.plot(dh, exp[:, 1], 'o-', color=INK, lw=1.15, label='[Lu26] onset')
    ax.plot(dh, exp[:, 2], '^--', color=INK, lw=1.15, mfc='white', label='[Lu26] 50%')
    ax.set_xticks(dh)
    ax.set_ylim(-4, 92)
    key(ax)

    ax = axes[1, 1]
    setup(ax, '(d)  Bulk Hund pairing and resistive onset', PRESSURE)
    for name, label, ls, col in [('J_yi|pure', 'Yi, pure', 'o-', RED),
                                  ('J_zh8|pure', 'Zh8, pure', 's-', BLUE),
                                  ('J_zh8|gutz', 'Zh8, Gutzwiller', 's--', PURPLE),
                                  ('J_se_ve|pure', 'Ve, pure', '^-', TEAL)]:
        ax.plot(a['P_grid'], pair(f['bulk_P'][name]), ls, c=col, label=label)
    on = np.asarray(a['exp']['onset'])
    ax.plot(on[:, 0], on[:, 1], 'o-', lw=1.2, color=INK, label='[Li25] onset')
    ax.set_ylim(-14, 565)
    key(ax, 3)

    ax = axes[2, 0]
    setup(ax, '(e)  Substrate strain with TB occupations', 'Signed biaxial strain (%)',
          r'$T_{\rm pair}$ (K, log scale)')
    strain = f['strain']
    eps = [r['strain_pct'] for r in strain]
    for tag, color, marker in [('yi', RED, 'o'), ('rixs', BLUE, 's')]:
        label = 'Yi' if tag == 'yi' else 'RIXS'
        ax.plot(eps, [r['Tp_J'+tag+'_K'] for r in strain], marker+'-', color=color, ms=5,
                label='Hund, '+label+' (64)')
        ax.plot(eps, [r.get('J_'+tag+'|V_txz', {}).get('Tp_K') for r in sup['strain_dz_tb']],
                marker+'--', color=color, ms=5, mfc='white', label='DSB, '+label)
    ax.plot(eps, [r['T_pair_K']['128'] or np.nan for r in grid['strain']],
            'D:', color=PURPLE, ms=4.5, label='Hund, Yi (128)')
    ax.text(.03, .40, 'No Hund bracket at 0% on the 128 grid',
            transform=ax.transAxes, fontsize=8.5, color=PURPLE)
    ax.set_yscale('log')
    ax.set_ylim(.078, 245)
    ax.set_yticks([.1, 1, 10, 100], ['0.1', '1', '10', '100'])
    ax.set_xticks(eps)
    ax.invert_xaxis()
    key(ax)

    ax = axes[2, 1]
    setup(ax, '(f)  Film doping in the Hund baseline', DOPING, r'$T_{\rm pair}$ (K, log scale)')
    for label, tag, color, style in [('Yi (64)', 'J_yi', RED, 'o-'), ('RIXS (64)', 'J_rixs', BLUE, 's-'),
                                      (r'$0.8t$ (64)', 'J_0p8t', TEAL, 'd--')]:
        ax.plot(dh, pair(f['doping'][u4 + tag]), style, color=color, label=label)
    ax.plot(dh, [r['T_pair_K']['128'] or np.nan for r in grid['TB_no_gamma_U4']],
            'D:', color=PURPLE, ms=4.5, label='Yi (128)')
    ax.set_xticks(dh)
    ax.set_yscale('log')
    ax.set_ylim(.14, 37)
    ax.set_yticks([.2, .5, 1, 2, 5, 10, 20])
    ax.yaxis.set_major_formatter(ScalarFormatter())
    key(ax, 2)
    fig.savefig(HERE / 'fig2_films_doping_and_hund.png', dpi=175)
    plt.close(fig)


def main():
    plt.rcParams.update({'font.size': 10, 'axes.linewidth': .85, 'lines.linewidth': 1.8,
                         'axes.spines.top': False, 'axes.spines.right': False,
                         'lines.markersize': 4, 'axes.labelcolor': INK, 'text.color': INK,
                         'axes.edgecolor': SLATE, 'xtick.color': INK, 'ytick.color': INK,
                         'figure.constrained_layout.hspace': .08, 'figure.constrained_layout.wspace': .09})
    tr = read('trajectories_results.json')
    bulk_figure(tr, read('bulk_peak_checks.json'))
    film_figure(tr, read('supplement_checks.json'), read('hund_grid_check.json'))
    print("Saved fig1_bulk_pressure_and_shapley.png and fig2_films_doping_and_hund.png")


if __name__ == '__main__':
    main()
