#!/usr/bin/env python3
"""Render the q=.5 cutoff comparison from the published CSV, with no refits."""
import csv
import os
from pathlib import Path
import tempfile

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'


def draw():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter

    with (DATA/'estimator_comparison.csv').open() as f:
        rows = [r for r in csv.DictReader(f) if float(r['q']) == .5]
    rows.sort(key=lambda r: int(r['Lmax']))
    cutoff = [r['Lmax'] for r in rows]
    if cutoff != ['64', '96', '128', '192', '256']:
        raise ValueError('Expected the five upper cutoffs in the archived analysis')
    blue, orange, ink = '#12618A', '#B74319', '#182A3A'
    plt.rcParams.update({
        'font.family': 'DejaVu Sans', 'font.size': 12, 'axes.labelcolor': ink,
        'xtick.color': ink, 'ytick.color': ink, 'text.color': ink,
        'axes.spines.top': False, 'axes.spines.right': False, 'axes.spines.left': False,
        'axes.spines.bottom': False, 'axes.axisbelow': True, 'mathtext.fontset': 'dejavusans',
        'xtick.major.size': 0, 'ytick.major.size': 0, 'ytick.major.pad': 7})
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.65), sharey=True)
    fig.subplots_adjust(left=.105, right=.985, top=.855, bottom=.245, wspace=.07)
    for ax, model, title in zip(axes, ['lin', 'invL'],
                                 [r'Linear in $\ln L$', r'With a $1/L$ correction']):
        ax.set_title(title, loc='left', pad=11, fontsize=14, color=ink, fontweight='semibold')
        ax.set(ylim=(-.065, .035), xlim=(-.53, 4.53), xticks=range(5), xticklabels=cutoff,
               yticks=[-.06, -.04, -.02, 0, .02])
        ax.yaxis.set_major_formatter(FuncFormatter(
            lambda y, _: f'{y:.2f}'.replace('-', '−') if abs(y) > 1e-9 else '0'))
        ax.grid(axis='y', color='#DFE4E9', linewidth=1)
        ax.axhline(0, color='#586573', linewidth=1.15)
        ax.set_xlabel(r'Largest size included, $L_{\max}$', labelpad=5)
        for series, offset, shape, color, label in [
                ('Z', -.115, 'o', blue, r'$Z$    Direct moments'),
                ('Y',  .115, 's', orange, r'$Y$    Divided by $\sqrt{Z_1}$ in each region')]:
            field = model + '_' + series
            avg = [float(r[field]) for r in rows]
            se = [float(r[field+'_se']) for r in rows]
            pos = [j+offset for j in range(len(avg))]
            ax.errorbar(pos, avg, yerr=se, fmt=shape, color=color, capsize=4.3,
                        capthick=1.5, markersize=6.5, elinewidth=1.6,
                        markeredgewidth=1.25, markerfacecolor=color if series == 'Z' else 'white',
                        label=label)
    axes[0].set_ylabel(r'Fitted difference  $\widehat{\delta}_{0.5}$', labelpad=6, fontsize=13)
    fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, loc='lower center',
               bbox_to_anchor=(.54, .006), ncol=2, columnspacing=2.5, handletextpad=.25)
    fig.savefig(DATA / 'cutoff_comparison.png', dpi=160, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    with tempfile.TemporaryDirectory(dir=ROOT) as d:
        os.environ.setdefault('MPLCONFIGDIR', d)
        draw()
