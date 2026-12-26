#!/usr/bin/env python3
"""Regenerate survey and finite-size figures from the numerical tables."""
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FuncFormatter

ROOT = Path(__file__).resolve().parent
DATA = ROOT/'data'
FIGS = ROOT/'figures'
FIGS.mkdir(exist_ok=True)
INK = '#162d41'
BLUE = '#12629b'
TEAL = '#08726e'
ORANGE = '#bc5023'
PALE = '#f2f6f8'
plt.rcParams.update({'font.size':10, 'text.color':INK, 'axes.labelcolor':INK,
                     'xtick.color':INK, 'ytick.color':INK,'axes.edgecolor':'#b4bec4',
                     'axes.spines.top':False, 'axes.spines.right':False,
                     'legend.frameon':False, 'axes.titleweight':'bold',
                     'axes.titlepad':11, 'savefig.facecolor':'white'})


def rows(name):
    with (DATA/name).open() as f:
        return list(csv.DictReader(f))


def save(fig, filename):
    fig.savefig(FIGS/filename,dpi=150,bbox_inches='tight',pad_inches=.17)
    plt.close(fig)


def fig1_phase_map(states=None, nseed=None):
    if states is None:
        states=rows('map_states.csv')
    if nseed is None:
        nseed=len(json.loads((DATA/'map_summary.json').read_text())['survey']['by_seed'])
    n=len(states)
    fig,axs=plt.subplots(1,5,figsize=(12,10),
                         gridspec_kw={'width_ratios':[3.25,2.55,1.28,1.28,1.28]})
    fig.subplots_adjust(left=.02,right=.985,top=.875,bottom=.08,wspace=.15)
    fig.text(.02,.967,'Avalanche windows across the survey',size=18,weight='bold')
    fig.text(.02,.935,'Each cell counts the seeds passing the one-decade screen. '
             'Columns give the lower fit endpoint.',size=11)
    for ax in axs:
        ax.set_ylim(n-.5,-.5)
        ax.set_yticks([])
        ax.tick_params(length=0)
        ax.spines[:].set_visible(False)
        for y in np.arange(.5,n,2):
            ax.axhspan(y,y+1,color=PALE,zorder=0)
        for y in [11.5,20.5,23.5,26.5]:
            ax.axhline(y,color='#b8c9d1',lw=.9,zorder=3)
    labels=axs[0]
    labels.set_xlim(0,1)
    labels.set_xticks([])
    labels.set_title('Network parameters',loc='left',fontsize=12,y=1.025)
    headings=['Row', r'$C_E$',r'$g$',r'$\eta$',r'$J$',r'$D$',r'$f$']
    xpos=np.array([.01,.205,.38,.54,.69,.82,.96])
    for pos,label in zip(xpos,headings):
        labels.text(pos,1.007,label,transform=labels.transAxes,ha='left' if pos==.01 else 'center',
                    va='bottom',size=9,weight='bold')
    for i,s in enumerate(states):
        values=[f"{int(s['id']):02d}",s['CE'],f"{float(s['g']):g}",f"{float(s['eta']):.2f}",
                f"{float(s['J']):.1f}",f"{float(s['D']):.1f}",f"{float(s['frac']):.2f}"]
        for j,(pos,v) in enumerate(zip(xpos,values)):
            labels.text(pos,i,v,ha='left' if j==0 else 'center',va='center',size=9.1,
                        color=INK if int(s['n_active']) else '#697c85',
                        weight='bold' if j==0 else 'normal')
    a=axs[1]
    a.set_xlim(-.4,1.68)
    a.set_xticks([0,.5,1,1.5],['0','0.5','1','1.5'])
    a.tick_params(labelsize=9,pad=5)
    a.set_title('Diffusion loop gain',fontsize=12,y=1.025)
    a.axvline(1,color=INK,ls='--',lw=1,zorder=1)
    for i,s in enumerate(states):
        g=float(s['gain'])
        c=ORANGE if g>1 else BLUE
        a.plot([1,g],[i,i],color=c,alpha=.6,lw=1.5)
        a.scatter(g,i,c=c,s=25,zorder=4)
        left=g<1
        a.annotate(f'{g:.3f}',(g,i),xytext=(-6 if left else 6,0),textcoords='offset points',
                   ha='right' if left else 'left',va='center',color=c,size=8.6)
    cmap=LinearSegmentedColormap.from_list('nr',[PALE,'#91d0c5','#004b50'])
    for ax,key,title in zip(axs[2:],['S','T','both'],['Size','Duration','Both']):
        ax.set_xlim(-.5,2.5)
        ax.set_xticks([0,1,2],[2,3,5])
        ax.xaxis.tick_top()
        ax.tick_params(labelsize=10,pad=6)
        ax.set_title(title,fontsize=12,y=1.025)
        for i,s in enumerate(states):
            for j,lo in enumerate((2,3,5)):
                hit=s[f'{key}_{lo}']
                val=None if hit in ('',None) else int(hit)
                color='#e0e4e6' if val is None else cmap(float(val/nseed))
                ax.add_patch(plt.Rectangle((j-.49,i-.48),.98,.96,fc=color,ec='white',lw=.6))
                ax.text(j,i,'–' if val is None else str(val),ha='center',va='center',
                        color='white' if val and val/nseed>=.75 else INK,
                        size=9.5,weight='bold' if val else 'normal')
    fig.text(.02,.022,f'{nseed} seeds per setting.  Gray dashes mark skipped fits.  '
             'The dashed line marks gain 1.  J in mV, D in ms.  N = 5,000 except row 28 (N = 1,000).',size=9.5)
    save(fig,'fig1_phase_map.png')


FAMILIES = {
  'SI_slow_c400_g5_e080_J04':('400, 5, 0.80, 0.4, 1.8', '#007369','o'),
  'SI_slow_c400_g45_e080':('400, 4.5, 0.80, 0.2, 1.8', '#bf4d1e','s'),
  'SI_slow_canon_g45_e085':('1000, 4.5, 0.85, 0.1, 1.5','#7b65ad','^'),
  'SI_slow_canon_g45_e090':('1000, 4.5, 0.90, 0.1, 1.5','#405170','v'),
  'TD17_fixed_eps_g5_e090':('0.08N, 5, 0.90, 0.2, 1.8','#8e415d','D'),
  'SI_fast_canon_g6_e40':('1000, 6, 4, 0.1, 1.5','#bf8a18','P'),
  'AI_canon_g5_e15':('1000, 5, 1.5, 0.1, 1.5','#2777b5','X'),
}


def fig2_fss_pdfs():
    audit=rows('fss_audit.csv')
    fams=[list(FAMILIES)[i] for i in (0,1,5,6)]
    fig,axes=plt.subplots(2,4,figsize=(14.2,7.3),layout='constrained')
    titles=['Principal series, G = 1.037','Turnover, G = 1.195',
            'High drive, G = 1.117','Comparison, G = 0.719']
    for j,fn in enumerate(fams):
        runs=[r for r in audit if r['family']==fn]
        colors=plt.cm.viridis(np.linspace(.03,.83,len(runs)))
        for r,c in zip(runs,colors):
            n=int(r['N'])
            with np.load(DATA/'fss_histograms'/f'{fn}_N{n}.npz') as d:
                for i,x in enumerate('ST'):
                    vals,weights=d[f'{x}_vals'],d[f'{x}_cnts']
                    edges=np.unique(np.rint(np.geomspace(1,vals.max()+1,28)).astype(int))
                    counts=np.histogram(vals,edges,weights=weights)[0]
                    xx=np.sqrt(edges[:-1]*(edges[1:]-1))
                    y=counts/np.diff(edges)/weights.sum()
                    use=counts>=3
                    axes[i,j].loglog(xx[use],y[use],'.-',c=c,ms=4.2,lw=1.2,label=f'{n:,}')
        axes[0,j].set_title(titles[j],fontsize=11)
        for i in (0,1):
            ax=axes[i,j]
            ax.grid(alpha=.22,which='both')
            ax.set_xlabel(['Size (spikes)','Duration (mean-ISI bins)'][i])
            if not j:
                ax.set_ylabel('Probability per integer')
            if i==0:
                ax.legend(fontsize=7.8,title='N',title_fontsize=8,labelspacing=.2)
    fig.suptitle('Recorded distributions for seed 1',weight='bold',size=16)
    save(fig,'fig2_fss_pdfs.png')


def fig3_fss_cutoffs_and_slopes():
    audit=rows('fss_audit.csv')
    fig,axs=plt.subplots(2,2,figsize=(11.8,9.2))
    fig.subplots_adjust(top=.77,bottom=.10,left=.085,right=.985,wspace=.19,hspace=.35)
    cols=['S_q999_original_mean','T_q999_original_mean','T_q999_original_ms_mean','chi_mean']
    titles=['Size (spikes)','Duration (mean-ISI bins)','Duration (ms)','Voltage synchrony']
    for fn,(label,color,marker) in FAMILIES.items():
        runs=[r for r in audit if r['family']==fn]
        ns=[int(r['N']) for r in runs]
        for ax,k in zip(axs.flat,cols):
            vals=[float(r[k]) for r in runs]
            ax.plot(ns,vals,marker=marker,ms=5,lw=2.2 if fn==list(FAMILIES)[0] else 1.4,
                    color=color,ls='--' if fn.startswith('TD17') else '-',
                    label=f"{label}  /  {float(runs[0]['frac']):g}")
    for ax,tit,k in zip(axs.flat,titles,cols):
        ax.set_xscale('log',base=2)
        if k!='chi_mean':
            ax.set_yscale('log')
        ax.set_xticks([1000*2**i for i in range(8)])
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v,_: f'{v/1000:g}k'))
        ax.set_title(tit,loc='left',size=12)
        ax.set_xlabel('Network size')
        ax.grid(alpha=.23,which='both')
    fig.text(.02,.97,'Upper quantiles and synchrony across seven size series',size=16,weight='bold')
    fig.text(.02,.935,'First three panels show the 99.9th percentile using the original per-run sampling protocol. '
             'Symbols show means across available seeds.',size=10)
    h,l=axs[0,0].get_legend_handles_labels()
    fig.legend(h,l,title=r'$C_E,\ g,\ \eta,\ J,\ D$  /  sampling fraction',loc='upper center',
               bbox_to_anchor=(.5,.93),ncol=4,fontsize=8.8,title_fontsize=10,columnspacing=1.4)
    fig.text(.018,.016,'The principal series uses all avalanches through 64k and subsets of 3,000 at 128k.'
             ' See the equal-sample check in Section 4.',size=9)
    save(fig,'fig3_fss_cutoffs_and_slopes.png')


if __name__=='__main__':
    fig1_phase_map()
    fig2_fss_pdfs()
    fig3_fss_cutoffs_and_slopes()
