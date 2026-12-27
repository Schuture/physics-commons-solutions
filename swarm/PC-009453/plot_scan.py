#!/usr/bin/env python3
"""Draw the two primary-octave panels from the verified CSV, without interpolation."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

HERE = Path(__file__).resolve().parent


def main():
    with (HERE/'table_growth_scan.csv').open(newline='') as src:
        rows = [r for r in csv.DictReader(src)
                if r['benchmark'] == 'octave_20dB' and r['gap_pct']]
    rate, lower, upper, gap = [[float(r[key]) for r in rows]
                                for key in ('sigma', 'far_lower', 'sheet_upper', 'gap_pct')]
    i = lower.index(max(lower))
    j = gap.index(max(gap))
    ink, blue, rust, green = '#14283e', '#1756a0', '#b84919', '#007462'
    plt.rcParams.update({'text.color': ink, 'axes.labelcolor': ink, 'xtick.color': ink,
                         'ytick.color': ink, 'font.size': 11, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.spines.left': False,
                         'axes.edgecolor': '#9aaabb', 'axes.titleweight': 'bold'})
    fig, (a, b) = plt.subplots(2, 1, figsize=(10, 6.5), sharex=True)
    fig.subplots_adjust(left=.095, right=.97, top=.88, bottom=.105, hspace=.33)
    fig.text(.095, .955, 'One octave, 1% energy tolerance', fontweight='bold', fontsize=16)
    fig.text(.095, .912, 'Limiting line condition   /   Each dot represents one sampled growth rate',
             color='#44596c')
    for ax in (a, b):
        ax.grid(axis='y', color='#dae3eb', lw=.7)
        ax.set_axisbelow(True)
        ax.set_xlim(.17, 3.03)
        ax.tick_params(axis='y', length=0, pad=7)
        ax.set_xticks([.2, .5, .8, 1, 1.25, 1.5, 1.75, 2, 2.25, 2.5, 2.75, 3],
                      ['0.2', '0.5', '0.8', '1', '1.25', '1.5', '1.75', '2', '2.25', '2.5', '2.75', '3'])
    a.set_ylim(.93, 2.73)
    a.set_yticks([1, 1.5, 2, 2.5])
    a.set_ylabel(r'Thickness / $d_{\rm Roz}$')
    a.scatter(rate, upper, 6, color=rust, linewidths=0, label='Vacuum + sheet upper bound')
    a.scatter(rate, lower, 6, color=blue, linewidths=0, label='Relaxed lower bound')
    a.legend(frameon=True, framealpha=1., edgecolor='white', loc='upper right', markerscale=3, handletextpad=.15)
    b.set_ylim(.55, 8.25)
    b.set_yticks([1, 3, 5, 7])
    b.yaxis.set_major_formatter(PercentFormatter(100, 0))
    b.set_xlabel(r'Growth rate $\sigma/\omega_1$')
    b.set_ylabel('Relative width')
    b.set_title('Width of the physical bracket relative to the lower bound', loc='left',
                fontsize=12, pad=9)
    b.scatter(rate, gap, 7, color=green, linewidths=0)

    def mark(ax, x, y, tx, ty, title, color):
        ax.scatter([x], [y], s=65, facecolor=color, edgecolor='white', lw=1.3, zorder=4)
        ax.annotate(title, (x, y), (tx, ty), color=color, fontsize=11, fontweight='bold',
                    ha='left', va='center', arrowprops=dict(arrowstyle='-', color=color,
                                                           lw=1, shrinkB=6, shrinkA=3))

    mark(a, rate[i], lower[i], .46, 1.74, f'Highest sampled lower bound\n{lower[i]:.5f} at {rate[i]:.3f}', blue)
    mark(b, rate[j], gap[j], 1.11, 7.33, f'Widest sampled bracket   {gap[j]:.3f}% at {rate[j]:.3f}', green)
    k = rate.index(1.)
    mark(b, 1., gap[k], .55, 2.4, f'{gap[k]:.3f}% at 1', green)
    fig.savefig(HERE/'octave_scan.png', dpi=150, facecolor='white')


if __name__ == '__main__':
    main()
