"""Render the five illustrations from tabulated numbers. Requires Matplotlib."""
from pathlib import Path
import csv

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, FormatStrFormatter
import numpy as np

BASE=Path(__file__).resolve().parent
OUT=BASE/'figures'
OUT.mkdir(exist_ok=True)
INK='#182f45'
GRAY='#495f72'
TEAL='#037974'
ORANGE='#c3551d'
BLUE='#285ba3'
PLUM='#86579c'
LIGHT='#d9e1e7'
NAMES=['Σ5 (310) tilt','Σ3 (112) twin','Σ5 (210) tilt','Σ5 (001) twist',
       'Σ5 (100) / (430)','Σ17 (410) tilt','Σ29 (100) / (21,20,0)']
MODELS={'pace':('PACE',BLUE,'o','-'),'nqc':('NQC-PACE',ORANGE,'s','--'),
        'wen':('Wen',TEAL,'^','-.'),'kumar':('Kumar',PLUM,'D',':')}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':INK,
    'axes.labelcolor':INK,'axes.titleweight':'bold','axes.titlesize':11.5,
    'xtick.color':GRAY,'ytick.color':GRAY,'axes.edgecolor':LIGHT,
    'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.85,
    'xtick.major.size':3,'ytick.major.size':3,'axes.axisbelow':True,
    'grid.color':'#e3e8ed','grid.linewidth':.8,'legend.frameon':False,
    'savefig.dpi':180,'figure.facecolor':'white','axes.facecolor':'white'})


def read(name):
    with (BASE/'data'/name).open() as f:
        return list(csv.DictReader(f))


def val(rows,col):
    return np.array([float(r[col]) for r in rows])


def filt(rows,**want):
    return [r for r in rows if all(str(r[k])==str(v) for k,v in want.items())]


def title(fig,heading,note):
    fig.text(.045,.963,heading,fontsize=15,fontweight='bold',va='top')
    fig.text(.045,.036,note,fontsize=9,color=GRAY,va='bottom',linespacing=1.35)


def finish(fig,name):
    fig.savefig(OUT/name,metadata={'Software':'Matplotlib'})
    plt.close(fig)


def curves(ax,rows,label,models,maximum=.33):
    for key in models:
        name,color,mark,style=MODELS[key]
        g=sorted(filt(rows,label=label,pot=key),key=lambda r:int(r['n_h']))
        x=np.r_[0.,val(g,'gamma_H_A2')]
        y=np.r_[float(g[0]['W_sep_0_Jm2']),val(g,'W_sep_relax_Jm2')]
        ax.plot(x,y,style,color=color,marker=mark,lw=1.7,ms=5.0,markeredgewidth=.8,
                markerfacecolor='white' if key=='nqc' else color,label=name)
    ax.grid(axis='y')
    ax.set_xlim(-.011,maximum)
    ax.xaxis.set_major_locator(MultipleLocator(.05 if maximum<.2 else .10))
    ax.xaxis.set_major_formatter(FormatStrFormatter('%.2f'))


def context(rows):
    ref=read('dft_context.csv')
    fig,axs=plt.subplots(1,2,figsize=(10.4,4.7),sharey=True)
    fig.subplots_adjust(left=.093,right=.973,top=.705,bottom=.25,wspace=.13)
    title(fig,'Comparison with two published symmetric tilts',
          'DFT values from Azócar Guzmán & Janisch (2024), Table I and Figs. 4 and 12a. Twin plateaus are approximate.\n'
          'The DFT loading protocol and end states differ from the sampled slabs. Lines connect calculated inventories.')
    for i,ax in enumerate(axs):
        label=f'G{i}'
        curves(ax,rows,label,['pace','nqc'])
        g=filt(ref,label=label)
        ax.scatter(val(g,'coverage_H_A2'),val(g,'W_approx_Jm2'),c=INK,marker='x',s=56,
                   linewidth=1.8,zorder=5,label='Published DFT')
        ax.set_title(NAMES[i],loc='left',pad=8)
        ax.set_xlabel('Hydrogen per boundary area (H/Å²)')
    axs[0].set_ylabel('Work of separation (J/m²)')
    axs[0].set_ylim(.55,5.03)
    axs[0].yaxis.set_major_locator(MultipleLocator(1))
    fig.legend(*axs[0].get_legend_handles_labels(),loc='upper left',ncol=3,
               bbox_to_anchor=(.035,.895),columnspacing=2.0)
    finish(fig,'fig1_stgb_dft_validation.png')


def shifts():
    fs=read('facet_shifts.csv')
    decomp=read('decomposition.csv')
    fig,(a,b)=plt.subplots(1,2,figsize=(10.7,5.1))
    fig.subplots_adjust(left=.094,right=.97,bottom=.245,top=.78,wspace=.31)
    title(fig,'Trapping differences between NQC-PACE and PACE',
          'Left, one H on each isolated facet. Ito’s Supplementary Fig. 2c already compares (100), (110) and (111).\n'
          'Right, each point uses one loaded boundary and both products. Points above the diagonal have a higher work in NQC-PACE.')
    a.set_title('Single H on a free surface',loc='left',pad=12)
    yy=np.arange(len(fs))
    for y,r in enumerate(fs):
        x=float(r['shift_meV'])
        c=GRAY if r['facet'] in ('100','110','111') else TEAL
        a.hlines(y,35.,x,color=LIGHT,lw=2)
        a.scatter(x,y,c=c,s=44,zorder=3)
        a.text(x+.85,y,f'{x:.2f}',va='center',fontsize=9,color=c)
    a.set_yticks(yy,[f"({r['facet']})" for r in fs])
    a.set_ylim(len(fs)-.5,-.5)
    a.set_xlim(35,72.5)
    a.grid(axis='x')
    a.set_xlabel('Increase in trapping energy (meV)')
    b.set_title('Finite H inventory',loc='left',pad=12)
    xs,ys=val(decomp,'dT_S_meV'),val(decomp,'dT_G_meV')
    lo=np.floor((min(xs.min(),ys.min())-3)/10)*10
    hi=np.ceil((max(xs.max(),ys.max())+3)/10)*10
    b.plot([lo,hi],[lo,hi],ls='--',color=GRAY,lw=1.0)
    for prefix,c,m,name in [('G',BLUE,'o','Small cell'),('B',ORANGE,'D','Large cell')]:
        mask=np.array([r['label'].startswith(prefix) for r in decomp])
        b.scatter(xs[mask],ys[mask],color=c,marker=m,edgecolor='white',lw=.6,s=45,zorder=3,label=name)
    b.set(xlim=(lo,hi),ylim=(lo,hi),xlabel='Cleaved products, shift (meV/H)',
          ylabel='Intact boundary, shift (meV/H)')
    b.legend(loc='upper left',fontsize=9,handletextpad=.3)
    b.grid()
    finish(fig,'fig2_nqe_rice_wang.png')


def all_cells(rows):
    fig,axs=plt.subplots(4,2,figsize=(10.4,11.5),sharey=True)
    fig.subplots_adjust(left=.105,right=.97,top=.90,bottom=.117,wspace=.12,hspace=.52)
    title(fig,'Fixed-inventory separation across seven boundaries',
          'The last panel of data uses a shorter coverage axis. A line joins independently selected structures at discrete inventories.\n'
          'The CSV gives the spread of random starts and two independent half-search estimates for each point.')
    lo=min(-.05,np.min(val(rows,'W_sep_relax_Jm2'))-.12)
    for i,a in enumerate(axs.flat[:7]):
        curves(a,rows,f'G{i}',MODELS,.17 if i==6 else .33)
        a.set_title(f'G{i}    {NAMES[i]}',loc='left',pad=7)
        a.set_ylim(lo,4.95)
        a.yaxis.set_major_locator(MultipleLocator(1))
    axs[-1,-1].axis('off')
    axs[-1,-1].legend(*axs[0,0].get_legend_handles_labels(),loc='upper left',fontsize=11,
                     ncol=2,bbox_to_anchor=(.03,.97),handlelength=3)
    axs[-1,-1].text(.055,.44,'Lower face receives half the H, rounded down.\n'
                   'Upper face receives the rest.\nClean values correspond to zero H.',
                   transform=axs[-1,-1].transAxes,color=GRAY,va='top',linespacing=1.6,fontsize=10)
    fig.text(.045,.52,'Work of separation (J/m²)',rotation=90,ha='center',va='center',fontsize=11)
    fig.text(.54,.073,'Hydrogen per boundary area (H/Å²)',ha='center',fontsize=11)
    finish(fig,'fig3_general_gb_hede.png')


def large_cells(rows):
    large=read('gb_large_cells.csv')
    h=read('gb_h_large.csv')
    fig,(a,b)=plt.subplots(1,2,figsize=(10.6,5.3),gridspec_kw={'width_ratios':[1,1.25]})
    fig.subplots_adjust(left=.092,right=.97,top=.78,bottom=.25,wspace=.46)
    title(fig,'Checks on the larger cells',
          'Left, G0–G6 identify the same boundaries as in the coverage curves. PACE and NQC-PACE have the same clean Fe energies.\n'
          'Right, markers give selected work, horizontal lines span the 10th to 90th percentiles of independent random end states.')
    a.set_title('Clean size change',loc='left',pad=13)
    a.axvline(0,color=GRAY,lw=1)
    for j,key in enumerate(['pace','wen','kumar']):
        name,c,m,_=MODELS[key]
        xx=[]
        for i in range(7):
            gb=filt(rows,label=f'G{i}')[0]['gb']
            x=filt(large,gb=gb,pot=key)[0]
            xx.append(float(x['large_minus_small_0_Jm2']))
        a.scatter(xx,np.arange(7)+.19*(j-1),s=32,marker=m,c=c,label=name,zorder=3)
    a.grid(axis='y')
    a.set(yticks=np.arange(7),yticklabels=[f'G{i}' for i in range(7)],ylim=(6.5,-.5),
          xlabel='Large minus small work (J/m²)')
    a.legend(loc='upper left',bbox_to_anchor=(.0,.83),fontsize=9,handletextpad=.35)
    b.set_title('H-loaded cells near 0.15 H/Å²',loc='left',pad=13)
    yt=[]
    for i,r in enumerate(h):
        name,c,m,_=MODELS[r['pot']]
        y=i+(i//2)*.4
        yt.append(y)
        b.hlines(y,float(r['W_p10_Jm2']),float(r['W_p90_Jm2']),color=c,lw=3,alpha=.42)
        b.scatter(float(r['W_sep_relax_Jm2']),y,c=c,marker=m,s=58,edgecolor='white',zorder=3)
    b.grid(axis='x')
    b.set(yticks=yt,yticklabels=[f"{r['label']}   {MODELS[r['pot']][0]}" for r in h],
          ylim=(max(yt)+.63,-.63),xlabel='Work of separation (J/m²)')
    b.margins(x=.13)
    finish(fig,'fig4_large_cell_and_scaling.png')


def review(rows):
    checks=filt(read('review_check.csv'),stage='selected')
    fig,a=plt.subplots(figsize=(10.5,4.9))
    fig.subplots_adjust(left=.225,right=.965,top=.73,bottom=.255)
    title(fig,'Reproducing the three PACE checks',
          'Squares keep the posted intact energy and update only the cleaved products. Circles use all three new energies.\n'
          'Each gray line spans the central 80% of the random-start distribution. The tick marks its median.')
    ys=np.arange(3)
    names=[]
    for j,check in enumerate(checks):
        r=filt(rows,gb=check['gb'],pot='pace',n_h=check['n_h'])[0]
        names.append(NAMES[int(r['label'][1:])]+f"\n{check['L']} + {check['U']} H")
        a.hlines(j+.19,float(r['W_p10_Jm2']),float(r['W_p90_Jm2']),color='#9cacba',lw=3)
        a.vlines(float(r['W_median_Jm2']),j+.10,j+.28,color=GRAY,lw=1.6)
        for field,c,m,name,dy in [('W_posted_Jm2',INK,'x','Posted',-.10),
                      ('W_with_old_G_Jm2',ORANGE,'s','New surfaces only',-.10),
                      ('W_with_new_G_Jm2',TEAL,'o','New surfaces and boundary',.055)]:
            x=float(check[field])
            a.scatter(x,j+dy,c=c,marker=m,s=54,zorder=4,label=name if j==0 else None)
    a.set_yticks(ys,names)
    a.grid(axis='x')
    a.set_ylim(2.5,-.52)
    a.margins(x=.06)
    a.set_xlabel('Work of separation (J/m²)')
    fig.legend(*a.get_legend_handles_labels(),loc='upper left',ncol=3,
               bbox_to_anchor=(.035,.89),columnspacing=2.1,handletextpad=.4)
    finish(fig,'fig5_review_checks.png')


if __name__=='__main__':
    data=read('gb_h_decohesion.csv')
    context(data)
    shifts()
    all_cells(data)
    large_cells(data)
    review(data)
