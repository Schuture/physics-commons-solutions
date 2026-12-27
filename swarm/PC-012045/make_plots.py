"""Rebuild the three figures from the numerical tables in this directory."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from models import model_luo2023, build_hk_ba_2d

HERE = Path(__file__).resolve().parent
plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.19,
                     "axes.spines.right": False, "axes.spines.top": False,
                     "axes.axisbelow": True, "figure.dpi": 160, "legend.frameon": False,
                     "axes.titleweight": "bold", "axes.titlepad": 12})
BLUE, RED, GREEN, PURPLE = "#205D9B", "#BB4325", "#0C806F", "#6C4883"
INK = "#323841"


def read(name):
    return json.loads((HERE / name).read_text())


def save(fig, name):
    fig.savefig(HERE / name, bbox_inches="tight", pad_inches=.14)
    plt.close(fig)


def grid(risb):
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.2), sharey=True, layout='constrained')
    for ax, model, title in zip(axes, ['Luo2023','Sakakibara2024'],
                                ['L   Luo bilayer','S   Sakakibara Table 1 only']):
        for dc, color, mark, label, dx in [
                ('none', BLUE, 'o', 'No subtraction', -.0025),
                ('hf_bare', GREEN, 's', 'HF at bare density', 0),
                ('hf_sc', RED, '^', 'Self-consistent HF', .0025)]:
            rows = risb['phase_diagram'].get(model+'__'+dc, [])
            if not rows:
                continue
            ax.plot([], [], marker=mark, color=color, label=label, lw=0)
            for ju in sorted(set(row['JU'] for row in rows)):
                points = [r for r in rows if r['JU']==ju]
                for a,b in zip(points, points[1:]):
                    if a['eM_phys'] > 0 >= b['eM_phys']:
                        ax.vlines(ju+dx, a['U'], b['U'], lw=2, color=color)
                        ax.scatter([ju+dx], [a['U']], marker=mark, s=26,
                                   facecolor='white', edgecolor=color, zorder=3)
                        ax.scatter([ju+dx], [b['U']], marker=mark, s=26,
                                   color=color, zorder=3)
        ax.axvline(.20, color=INK, ls=':', lw=.9)
        ax.set(xlabel="Hund ratio  $J/U$", title=title, xlim=(.038, .262), ylim=(1.8, 5.75))
        ax.legend(fontsize=8.5, loc='upper left')
    axes[0].set_ylabel("Sampled interaction  $U$  (eV)")
    save(fig, 'fig1_phase_diagram.png')


def baths():
    fig, (ax, dens) = plt.subplots(1, 2, figsize=(10.2, 4.0),
                                   width_ratios=[1.5, 1], layout='constrained')
    ax.axhline(0., color=INK, lw=1)
    dens.axvline(3., color=INK, lw=1.1, ls='--')
    m = np.array([np.pi])
    h = build_hk_ba_2d(model_luo2023(), m, m)[0,1,1]
    labs = []
    for i, (layout, color, marker) in enumerate(
            [('1111', GREEN, 's'), ('1212', BLUE, 'o'), ('2121', RED, '^')]):
        d = read(f'bath_{layout}.json')
        lab = '(' + ','.join(layout) + ')'
        labs.append(lab)
        freq = np.pi*(1+2*np.arange(9))/d['beta']
        y = h + np.asarray(d['sigma_re'])[1, :len(freq)] - d['mu']
        ax.plot(freq, y, marker+'-', ms=4.5, color=color, label=lab)
        ax.scatter(0, d['eM_zp_0'], s=40, facecolor="white", edgecolor=color,
                   marker=marker, linewidth=1.5, zorder=3)
        dens.hlines(i, d['n_imp'], 3., color=color, lw=2)
        dens.scatter(d['n_imp'], i, color=color, marker=marker, s=58)
        dens.text(d['n_imp'], i+.14, f"{d['n_imp']:.3f}", ha='center', va='bottom', color=color)
    ax.set(xlabel=r"Matsubara frequency  $\omega_n$  (eV)",
           ylabel=r"$T_z^+(M)+\mathrm{Re}\,\Sigma_{z_+}^{\mathrm{lat}}(i\omega_n)-\mu$  (eV)",
           title="HF subtraction with different baths", xlim=(-.017,.39))
    ax.legend(fontsize=8.6, ncol=3, loc='upper center', handlelength=1, columnspacing=1.)
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo-.007, hi+.038)
    dens.set(yticks=range(3), yticklabels=labs, ylim=(-.5,2.65), xlim=(2.4,3.06),
             xlabel='Electrons on the impurity', title="Filling against lattice target")
    dens.text(2.988, 2.4, '3', ha='right', color=INK)
    save(fig, 'fig2_self_energy.png')


def paths(risb):
    fig, (path, dop) = plt.subplots(1, 2, figsize=(11.0, 4.2), layout='constrained')
    for ax in [path, dop]:
        ax.axhline(0., color=INK, lw=1)
        ax.set_ylabel(r"$D_M$  (eV)")
    for dc, col, fmt, label in [('none', BLUE, 'o-', 'Dimer, no subtraction'),
                                ('hf_sc', RED, 's--', 'Dimer, self-consistent HF'),
                                ('none', INK, '^:', 'Single site, no subtraction')]:
        series = [x for x in risb["pressure_trajectory"] if x['dc']==dc]
        key = 'single_eM' if label.startswith('Single') else 'dimer_eM'
        path.plot([x["hop_scale"] for x in series], [x[key] for x in series],
                  fmt, color=col, lw=1.7, label=label, ms=4.5)
    path.set(xlabel="Assumed hopping scale", title="Illustrative path in hopping and U",
             xticks=[x["hop_scale"] for x in series], ylim=(-.18,.22))
    for u, dc, fmt, col, label in [
            (3.7, 'none', 'o-', BLUE, '3.70, 0.60   none'),
            (3.7, 'hf_sc', 's--', RED, '3.70, 0.60   HF'),
            (4.18, 'none', '^-', GREEN, '4.18, 0.63   none'),
            (4.18, 'hf_sc', 'v--', PURPLE, '4.18, 0.63   HF')]:
        series = [x for x in risb["doping_sweep"] if x["U"]==u and x["dc"]==dc]
        assert all(x['converged'] for x in series)
        dop.plot([x["delta"] for x in series], [x["eM_phys"] for x in series],
                 fmt, color=col, lw=1.7, ms=4.5, label=label)
    dop.axvline(0., color=INK, ls=':', lw=1.)
    dop.set(xlabel=r"Filling change  $n-3$  (electrons per dimer)", title="Filling sensitivity in L")
    path.legend(fontsize=8, loc='lower right')
    dop.legend(fontsize=8, loc='lower left', ncol=2, title='U, J  (eV)', title_fontsize=8,
               frameon=True, framealpha=1., facecolor='white', edgecolor='none')
    dop.set_ylim(min(dop.get_ylim()[0]-.12, -.31), dop.get_ylim()[1]+.01)
    save(fig, 'fig3_pressure_doping.png')


if __name__ == '__main__':
    data = read('risb_results.json')
    grid(data)
    paths(data)
    baths()
