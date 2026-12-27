"""Draw the three figures in solution.md from results_data.json, offline."""
import json
import os
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS'] = '1'

import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

HERE = Path(__file__).resolve().parent
BLUE, GOLD, TEAL, GREY = '#125DA0', '#C55615', '#007967', '#586576'
INK, GRID = '#162537', '#DCE4EA'
mpl.rcParams.update({
    'font.family':'DejaVu Sans', 'font.size':10, 'axes.labelsize':10,
    'axes.titlesize':11, 'axes.titleweight':'bold', 'axes.titlepad':10,
    'axes.edgecolor':'#A2B5C7','axes.labelcolor':INK,'text.color':INK,
    'axes.spines.top':False, 'axes.spines.right':False, 'axes.axisbelow':True,
    'xtick.color':GREY,'ytick.color':GREY, 'xtick.minor.size':0, 'ytick.minor.size':0,
    'legend.frameon':True, 'legend.framealpha':1., 'legend.edgecolor':'none', 'legend.fontsize':9, 'legend.handlelength':2.4,
    'lines.linewidth':2.2, 'lines.markersize':5, 'lines.solid_capstyle':'round',
    'grid.color':GRID, 'grid.linewidth':.75, 'mathtext.fontset':'dejavusans',
    'savefig.facecolor':'white'
})


def save(fig, name):
    fig.savefig(HERE/name, dpi=180, bbox_inches='tight', pad_inches=.14,
                metadata={'Software':'Matplotlib'})
    plt.close(fig)


def angle_plot(data):
    case = data['analytic']['states']['main']
    ref = case['H22']
    angle = np.geomspace(.5, 13, 800)
    co = np.cos(np.deg2rad(angle))
    # The expressions in Section 4.1, q=22, m=0, N2^c=0 and N2^a=1.
    ch = 22*ref['k1']*co - ref['kq'] + ref['dk_gouy_ch']
    slip = ref['dk21']*co + ref['dk_gouy_21']
    lf = {s['sigma_Mb']:s['Lfield_um'] for s in case['H22_by_sigma'] if s['sigma_Mb']}
    proxy = ref['slab']['sigma_Mb']
    fig, (a,b) = plt.subplots(1,2,figsize=(10.4,4.35),layout='constrained')
    fig.suptitle('H22 at 0.50 bar and 490 K  ·  60 μm waists, 0.5% ionization',
                 weight='bold', size=13)
    for ax in (a,b):
        ax.set_xscale('log')
        ax.set_xlim(.50, 13)
        ax.set_xticks([.5,1,2,5,10],['0.5','1','2','5','10'])
        ax.set_xlabel('Crossing half-angle (degrees)')
        ax.grid(axis='y')
        ax.axvline(1., color=GREY, lw=.8, alpha=.6, ls=':')
    a.set_title('A    Focal phase and field lengths', loc='left')
    a.set_yscale('log')
    a.set_ylim(1,13500)
    a.set_yticks([1,10,100,1000,10000])
    a.yaxis.set_major_formatter(ScalarFormatter())
    a.set_ylabel('Length (μm)')
    a.axhspan(lf[100],lf[20],color=GOLD,alpha=.12)
    a.axhline(lf[proxy], color=GOLD, lw=1.9)
    a.plot(angle,np.pi*1e6/np.abs(slip),color=TEAL,ls='--')
    a.plot(angle,np.pi*1e6/np.abs(ch),color=BLUE)
    a.plot(1.,ref['Lc_ch']*1e6,'o',color=BLUE)
    a.text(2.,7000,r'Slip $L_s$',color=TEAL)
    a.text(1.10,403,r'Chiral $L_c$',color=BLUE)
    a.text(1.07,40,r'$\ell_F$  20–100 Mb',color='#963F0D',size=9.5)
    a.text(.565,4.25,rf'$\ell_F$  {proxy:g} Mb',color=GOLD,size=9.5)
    b.set_title('B    Uniform-source interference factor',loc='left')
    b.set_ylabel(r'$R_\infty$ relative to matching with the same loss')
    b.set_ylim(-.025,1.045)
    for loss,color,style in [(20,TEAL,':'),(100,BLUE,'--'),(proxy,GOLD,'-')]:
        weight = lf[loss]*1e-6
        r = 1/np.hypot(1,ch*weight)/np.hypot(1,(ch+slip)*weight)
        b.plot(angle,r,style,color=color,label=f'{loss:g} Mb')
    b.plot(1,ref['slab']['R_inf'],'o',color=GOLD)
    b.legend(loc='upper right',bbox_to_anchor=(1.,.94))
    save(fig,'fig1_coherence_lengths.png')


def lengths_plot(data):
    fig, ax = plt.subplots(2,2,figsize=(10.6,7.3),layout='constrained')
    fig.suptitle('Wide beams  ·  gas added upstream or downstream of a fixed boundary',
                 weight='bold',size=13)
    for j, (tag,name) in enumerate([('two','H22 two-colour window'),
                                    ('three','H21 three-colour illustration')]):
        d = data['wide'][tag]
        top, bottom = ax[:,j]
        top.set_title('AB'[j]+'    '+name+'  ·  fixed exit',loc='left')
        bottom.set_title('CD'[j]+'    '+name+'  ·  moving exit',loc='left')
        for row, col, ls in zip(d['fixed_exit'][1:], [TEAL,BLUE,GOLD], [':','--','-']):
            L = np.array(row['curve']['L_mm'])*1e3
            y = np.array(row['curve']['dI'])
            top.plot(L[1:],y[1:]/y[-1],ls,color=col,label=f"{row['sigma_Mb']:g} Mb")
        top.set_xscale('log')
        top.set_xlim(5,2000)
        top.set_xticks([5,10,30,100,300,1000,2000],['5','10','30','100','300','1000','2000'])
        top.set_ylim(-.035,1.06)
        top.set_xlabel('Length upstream of exit at +10 mm (μm)')
        top.set_ylabel(r'$\Delta I(L) \,/\, \Delta I(20\,\mathrm{mm})$')
        top.legend(loc='lower right')
        top.grid(axis='y')
        for row, col, ls in zip([d['losses'][0], d['losses'][-1]], [GREY,GOLD], ['--','-']):
            L = np.array(row['curve']['L_mm'])
            y = np.array(row['curve']['dI'])
            label = 'Lossless' if not row['sigma_Mb'] else f"{row['sigma_Mb']:g} Mb"
            bottom.plot(L,y/np.max(np.abs(y)),ls,color=col,label=label)
        bottom.grid(axis='y')
        bottom.set_xlim(0,20)
        bottom.set_xticks([0,5,10,15,20])
        bottom.set_ylim((-.06,1.09) if j else (-1.09,.30))
        bottom.axhline(0, color=GREY, lw=.8)
        bottom.set_xlabel('Length from entrance at −10 mm (mm)')
        bottom.set_ylabel(r'$\Delta I$  /  peak $|\Delta I|$ of each trace')
        bottom.legend(loc='center left' if j else 'upper left',borderaxespad=.65)
    save(fig,'fig2_two_vs_three_color.png')


def convergence_plot(data):
    d = data['convergence']
    rows = d['axial']
    fig, (a,b) = plt.subplots(1,2,figsize=(10.7,4.55),layout='constrained')
    fig.suptitle('Focused H22  ·  numerical checks at 250 Mb',weight='bold',size=13)
    a.set_title('A    Power in the displaced ray',loc='left')
    a.set_ylabel('Absolute relative difference')
    a.set_xlabel('Axial step (μm)')
    # The power from exponential integration at 2.5 μm is the reference,
    # so its own zero error is excluded from these log axes.
    for col, marker, ls, name, key, use in [
            (GOLD,'s','--','Trapezoid on full integrand','trap',rows),
            (BLUE,'o','-','Exponential integrated exactly','kernel',rows[:-1])]:
        x = [r['dz_um'] for r in use]
        y = [abs(r[key+'_ray_power_over_fine']-1) for r in use]
        a.loglog(x,y,ls,marker=marker,color=col,label=name)
    a.set_xticks([2.5,5,10,20,40],['2.5','5','10','20','40'])
    a.set_xlim(2.25,45)
    a.grid(axis='y')
    a.legend(loc='upper left')
    a.text(.04,.045,'Relative to exponential integration at 2.5 μm',
           transform=a.transAxes,fontsize=8.8,color=GREY)
    a.set_ylim(2.5e-6,20)
    b.set_title('B    Change in window contrast',loc='left')
    base = d['spatial']['base']['CD_pct']
    cases = [('Coarse grid',d['spatial']['coarse']),('Finer z',rows[-1]),
             ('Combined grid',d['spatial']['combined']),('No taper',d['plateau_edge'][0]),
             ('0.0005 a.u. taper',d['plateau_edge'][1]),('0.0015 a.u. taper',d['plateau_edge'][2]),
             ('Finer SFA table',d['fine_table'])]
    b.axvline(0,lw=1.1,color=GREY)
    for i,(name,r) in enumerate(cases):
        diff = (r['CD_pct']-base)*1e3
        color = [BLUE,BLUE,BLUE,GOLD,GOLD,GOLD,TEAL][i]
        b.plot([0,diff],[i,i],color=color,lw=2.5)
        b.plot(diff,i,'o',color=color)
    b.set_yticks(range(len(cases)),[n for n,r in cases])
    b.set_xlabel(r'Change from main result ($10^{-3}$ percentage points)')
    b.set_xlim(-1.65,1.65)
    b.set_ylim(len(cases)-.4,-.6)
    b.grid(axis='x')
    save(fig,'fig3_convergence.png')


if __name__=='__main__':
    results = json.loads((HERE/'results_data.json').read_text())
    angle_plot(results)
    lengths_plot(results)
    convergence_plot(results)
