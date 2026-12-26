#!/usr/bin/env python3
"""Draw the two size comparisons from analysis_out/epm_summary.json (Matplotlib)."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FormatStrFormatter, NullLocator
import numpy as np

OUT = Path(__file__).resolve().parent / 'analysis_out'
INK = '#152E42'
MUTED = '#445963'
BLUE, GREEN, ORANGE = '#1961AB', '#087569', '#BA4807'
plt.rcParams.update({
    "figure.facecolor": "white", "axes.facecolor": "white",
    "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
    "font.size": 10.5, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.labelcolor": INK, "text.color": INK, "axes.edgecolor": '#9FADB6',
    "axes.spines.right": False, "axes.spines.top": False, "axes.linewidth": .8,
    "legend.frameon": False, "axes.titleweight": "semibold", "axes.titlepad": 10,
})


def base(ax, title, ticks, y, fmt):
    ax.set_xscale('log', base=2)
    ax.set_xlim(ticks[0] / 1.2, ticks[-1] * 1.2)
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(FormatStrFormatter('%d'))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FormatStrFormatter(fmt))
    ax.set_ylim(*y)
    ax.set_title(title, loc='left', fontsize=12)
    ax.grid(axis='y', color='#E3E9ED', lw=.85)
    ax.set_axisbelow(True)
    ax.tick_params(length=3.5, width=.8, pad=5)


def series(ax, data, key, color, marker, label, style='-'):
    x = np.array([r["L"] for r in data])
    y = np.array([r[key] for r in data])
    se = np.array([r[key + "_err"] for r in data])
    ax.errorbar(x, y, yerr=se, marker=marker, markersize=6, markeredgewidth=1.45,
                color=color, markerfacecolor='white', linestyle=style, label=label,
                linewidth=1.8, elinewidth=1.35, capsize=3.5, zorder=4)


def driven(s):
    fig, axes = plt.subplots(2, 2, figsize=(9.3, 6.9))
    fig.subplots_adjust(left=.09, bottom=.115, top=.865, right=.974, wspace=.24, hspace=.42)
    definitions = [
        ('dsig', r'Drop magnitude  $\Delta\sigma$', (.307, .416), '%.2f'),
        ('dgam1090', r'Strain width  $\Delta\gamma_{10–90}$', (.01, .152), '%.2f'),
        ('pr_p', r'Plastic participation  $P$', (.072, .329), '%.2f'),
        ('xi', r'Chord spacing  $\xi$', (0, 67), '%d'),
    ]
    for ax, (key, title, limits, fmt) in zip(axes.flat, definitions):
        base(ax, title, [64, 128, 256, 512], limits, fmt)
        if key == 'dgam1090':
            ax.yaxis.set_major_locator(FixedLocator(np.arange(.02, .15, .02)))
        for gd, color, marker, style in [(.03, BLUE, 'o', '-'), (.01, GREEN, 's', '--'),
                                         (.003, ORANGE, '^', '-.')]:
            sub = [r for r in s["finite_size"]["rows"] if r["T"] == 0 and r["gdot"] == gd]
            series(ax, sub, key, color, marker, rf'$\dot\gamma = {gd:g}$', style)
    fig.text(.038, .958, r'Driven startup at $T=0$', size=14, weight='bold', va='center')
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc='center right', ncol=3,
               bbox_to_anchor=(.991, .958), columnspacing=1.45, handletextpad=.65)
    fig.text(.53, .027, r'Linear size  $L$', ha='center', fontsize=11.5)
    fig.savefig(OUT / 'driven_sizes.png', dpi=190)
    plt.close(fig)


def replay(s):
    fig, axes = plt.subplots(1, 2, figsize=(9.3, 3.72))
    fig.subplots_adjust(left=.09, bottom=.19, top=.745, right=.972, wspace=.22)
    ticks = [16, 32, 64, 128, 256, 384]
    data = s["replay_size_scan"]
    base(axes[0], r'Starting stress  $\sigma_{\rm start}$', ticks, (.645, .809), '%.2f')
    base(axes[1], r'Drop duration  $\tau_{\rm SB}$', ticks, (4, 24), '%g')
    axes[0].yaxis.set_major_locator(FixedLocator(np.arange(.66, .81, .02)))
    series(axes[0], data, "spk", GREEN, "o", 'Size means')
    series(axes[1], data, "tau", INK, "o", 'Size means', 'none')
    x = np.geomspace(16, 384, 200)
    f = s["tau_sb_fit"]
    axes[1].plot(x, f['a_pow'] * x**f['beta'], lw=1.8, color=ORANGE,
                 label=r'$%.3f L^{%.3f}$' % (f['a_pow'], f['beta']))
    axes[1].legend(loc="upper left", borderaxespad=.3)
    fig.text(.038, .926, r'Replay from each sample’s AQS peak at $T=0$',
             size=14, weight='bold', va='center')
    fig.text(.53, .04, r'Linear size  $L$', ha='center', fontsize=11.5)
    fig.savefig(OUT / 'replay_sizes.png', dpi=190)
    plt.close(fig)


if __name__ == '__main__':
    summary = json.loads((OUT / 'epm_summary.json').read_text())
    driven(summary)
    replay(summary)
