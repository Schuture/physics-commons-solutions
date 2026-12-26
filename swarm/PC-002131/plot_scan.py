#!/usr/bin/env python3
"""Local scans, support dependence and empirical CCDFs for PC-002131."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D

ROOT=Path(__file__).resolve().parent
PALETTE={'A':'#126293', 'B':'#AE432C', 'C':'#088265', 'D':'#764796'}
MARKERS=dict(zip('ABCD',['o','s','^','D']))
PARAMS={'A':(.9998,.5,1.3,2.85), 'B':(.999,.1,1.5,2.5),
        'C':(.999,.5,1.5,2.5), 'D':(.999,5.,1.5,2.5)}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':11,
    'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#88939C',
    'xtick.color':'#354653','ytick.color':'#354653','text.color':'#1C3142',
    'axes.labelcolor':'#1C3142','figure.facecolor':'white','mathtext.fontset':'dejavusans',
    'axes.titleweight':'semibold','axes.titlepad':10,'savefig.dpi':165})


def frametitle(fig,title,sub):
    fig.text(.067,.961,title,fontsize=15.5,fontweight='bold',ha='left',va='top')
    fig.text(.067,.908,sub,fontsize=10,ha='left',va='top',color='#485F73')


def plot_widths(data,figdir):
    df=pd.read_csv(data/'widths.csv')
    fig,ax=plt.subplots(2,2,figsize=(11,7.25),sharex=True,sharey='col')
    fig.subplots_adjust(left=.077,right=.975,top=.745,bottom=.1,wspace=.19,hspace=.35)
    frametitle(fig,'Bin width and fit range change the measured slopes',
               'm = 0.9998 at A and 0.999 at B–D. Bars show one SD across five fresh seeds. Shading marks the target ranges.')
    legend=[]
    for point in 'ABCD':
        x=df[(df.point==point)&(df.cohort=='fresh')].sort_values('mult')
        assert len(x)==12
        m,h,rho,z=PARAMS[point]
        color=PALETTE[point]
        legend.append(Line2D([],[],lw=1.8,marker=MARKERS[point],ms=5,color=color,
            label=fr'{point}   $h={h:g}$, $z={z:g}$, $\rho={rho:g}$'))
        for axis,col in zip(ax.flat,['tau_3','alp_2','tau_w','alp_w']):
            axis.errorbar(x['mult'],x[col],yerr=x[col+'_sd'],ms=4,marker=MARKERS[point],
                color=color,capsize=1.7,elinewidth=.8,mew=.65,mec='white',lw=1.6,zorder=3)
    fig.legend(handles=legend,loc='upper center',bbox_to_anchor=(.525,.878),
               ncol=4,frameon=False,fontsize=9.1,handlelength=1.6,columnspacing=1.35)
    for i,axis in enumerate(ax.flat):
        title=[r'Size,  $S\geq 3$',r'Duration,  $D\geq 2$',
               r'Size,  $3\leq S\leq50$',r'Duration,  $2\leq D\leq30$'][i]
        axis.set_title(title,loc='left')
        size=(i%2==0)
        axis.set_xlim(.47,2.08)
        axis.set_xscale('log',base=2)
        axis.set_xticks([.5,.75,1,1.25,1.5,2],['0.5','0.75','1','1.25','1.5','2'])
        axis.minorticks_off()
        axis.set_ylim(*( (1.3,1.98) if size else (1.75,2.47)))
        axis.set_yticks(np.arange(1.3,2,.1) if size else np.arange(1.8,2.5,.1))
        axis.axhspan(*( (1.35,1.65) if size else (1.8,2.2)),color='#E7EFF5',lw=0,zorder=-1)
        axis.axhline(1.5 if size else 2.,color='#849BAC',ls=(0,(3,3)),lw=1)
        axis.axvline(1.,color='#374C5A',ls=':',lw=1)
        axis.grid(axis='y',color='#D7E3E9',lw=.5,zorder=0)
        axis.set_ylabel('Size exponent' if size else 'Duration exponent')
        if i>=2:
            axis.set_xlabel('Requested width / mean observed IEI')
    fig.savefig(figdir/'fig5_widths.png')
    plt.close(fig)


def plot_neighborhood(data,figdir):
    full=pd.read_csv(data/'stability.csv')
    fresh=full[full.cohort=='fresh']
    fig,axes=plt.subplots(1,2,figsize=(11.8,7.8))
    fig.subplots_adjust(left=.135,right=.98,top=.765,bottom=.10,wspace=.43)
    frametitle(fig,'Where both marginal slopes stay near target',
       'Colors show which fits meet both targets for every fresh seed at five widths from 0.9 to 1.1 IEIs. Boxes mark points A–D.')
    colors=['#EDF1F4','#28678A','#EEB660','#1F826C']
    labels=['Neither','Lower-cutoff fit','Short-window fit','Both fits']
    fig.legend(handles=[Patch(facecolor=c,label=l) for c,l in zip(colors,labels)],
        loc='upper center',bbox_to_anchor=(.515,.88),ncol=4,frameon=False,fontsize=9.7,handlelength=1.3)
    for axis,rho in zip(axes,[1.3,1.5]):
        df=fresh[fresh.rho==rho].copy()
        rows=sorted(set(zip(df.m,df.h)))
        x=sorted(df.z.unique())
        matrix=np.full((len(rows),len(x)),np.nan)
        row_labels=[]
        for i,(m,h) in enumerate(rows):
            s=df[(df.m==m)&(df.h==h)].sort_values('z')
            assert list(s.z)==x and s.mean_n.nunique()==1
            n=s.mean_n.iloc[0]
            matrix[i]=(s.near_pair==n).astype(int)+2*(s.near_win_pair==n).astype(int)
            row_labels.append(f'{m:.4f}   {h:4g}    {n}')
        axis.imshow(matrix,aspect='auto',cmap=ListedColormap(colors),vmin=-.5,vmax=3.5)
        axis.set_xticks(range(len(x)),[f'{v:.2f}' for v in x],fontsize=9)
        axis.set_yticks(range(len(rows)),row_labels,fontfamily='DejaVu Sans Mono',fontsize=8.5)
        axis.set_xticks(np.arange(len(x)+1)-.5,minor=True)
        axis.set_yticks(np.arange(len(rows)+1)-.5,minor=True)
        axis.tick_params(which='both',length=0,pad=4)
        axis.grid(which='minor',lw=1.,color='white')
        for i in range(1,len(rows)):
            if rows[i][0]!=rows[i-1][0]:
                axis.axhline(i-.5,color='#A1B1BB',lw=1.1)
        for side in axis.spines.values():
            side.set_visible(False)
        axis.text(-.012,1.02,'  m       h   n',transform=axis.transAxes,ha='right',
                  fontsize=8.6,fontweight='bold',fontfamily='DejaVu Sans Mono')
        for point,(m,h,r,z) in PARAMS.items():
            if r!=rho: continue
            i,j=rows.index((m,h)),x.index(z)
            axis.add_patch(Rectangle((j-.47,i-.46),.94,.92,fill=False,ec='#13252D',lw=1.6))
            axis.text(j,i,point,weight='bold',fontsize=9.5,ha='center',va='center',
                      color='white' if matrix[i,j] in [1,3] else '#122334')
        axis.set_title(fr'Noise ratio $\rho={rho}$',loc='center')
        axis.set_xlabel(r'Standardized cutoff $z$')
    fig.savefig(figdir/'fig6_neighborhood.png')
    plt.close(fig)


def plot_profiles(data,figdir):
    df=pd.read_csv(data/'profiles.csv')
    fig,axes=plt.subplots(1,3,figsize=(11,4.1))
    fig.subplots_adjust(left=.078,right=.975,bottom=.17,top=.73,wspace=.32)
    fig.text(.065,.95,'Similar fitted slopes can hide curvature',fontsize=15,fontweight='bold',va='top')
    fig.text(.065,.865,'Five pooled fresh records at one mean IEI. Dashed curves show the lower-cutoff power-law fits.',
             fontsize=10,color='#485F73',va='top')
    for point in 'AB':
        s=df[(df.point==point)&(df.cohort=='fresh')]
        color=PALETTE[point]
        for axis,kind in zip(axes[:2],['S','D']):
            a=s[s.kind==kind]
            # Pooled survival shown up to the last value with at least
            # ten observations remaining in that tail.
            a=a[a.n[::-1].cumsum()[::-1]>=10]
            axis.step(a.value,a.empirical,color=color,where='pre',lw=1.5)
            axis.step(a.value,a.fitted,color=color,where='pre',ls='--',alpha=.85,lw=1.15)
            axis.set_xscale('log')
            axis.set_yscale('log')
        v=s[(s.kind=='D')&(s.n>=25)]
        axes[2].plot(v.value,v.mean_S/v.value,marker=MARKERS[point],lw=1.1,
                     color=color,ms=3.3,mec='white',mew=.5,label='Point '+point)
    axes[0].set_title('Size survival',loc='left')
    axes[1].set_title('Duration survival',loc='left')
    axes[2].set_title('Peaks per occupied bin',loc='left')
    axes[0].set_xlabel('Size (peaks)')
    axes[1].set_xlabel('Duration (bins)')
    axes[2].set_xlabel('Duration (bins)')
    axes[0].set_ylabel(r'$P(S\geq s\mid S\geq3)$')
    axes[1].set_ylabel(r'$P(D\geq d\mid D\geq2)$')
    axes[2].set_ylabel(r'$\overline{S}_d/d$')
    axes[2].legend(frameon=False,loc='upper left')
    axes[2].set_ylim(bottom=0)
    for axis in axes:
        axis.grid(which='major',lw=.5,color='#DFE8EE')
        axis.set_axisbelow(True)
    fig.savefig(figdir/'fig7_profiles.png')
    plt.close(fig)


if __name__=='__main__':
    data=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'data'
    figdir=Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/'figures'
    figdir.mkdir(exist_ok=True,parents=True)
    plot_widths(data,figdir)
    plot_neighborhood(data,figdir)
    plot_profiles(data,figdir)
