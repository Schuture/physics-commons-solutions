"""Make all figures from the saved scans and phase libraries, with no field interpolation."""
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np

from analysis_revision import load, weights, roc
from paths import HERE, DATA_DIR
from run_revision import records, shifts

INK = '#17384a'
BLUE = '#235f95'
GREEN = '#08786a'
RED = '#b54429'
PURPLE = '#6c5395'
MUTED = '#496574'
GRAY = '#e6ebee'
COLORS = dict(fail='#f8c1a6', pass_='#c2e7dd', edge='#f9e29c', unresolved=GRAY)
COLORS['pass'] = COLORS.pop('pass_')

plt.rcParams.update({
    'font.size': 10, 'text.color': INK, 'axes.labelcolor': INK,
    'axes.titlelocation':'left', 'axes.titleweight':'bold', 'axes.titlesize':11,
    'axes.spines.right':False, 'axes.spines.top':False, 'axes.edgecolor':'#abc0c7',
    'font.family':'DejaVu Sans', 'xtick.color':MUTED, 'ytick.color':MUTED,
    'axes.axisbelow':True, 'grid.color':'#dce5e8', 'grid.linewidth':.7,
    'legend.frameon':False, 'legend.fontsize':9, 'savefig.facecolor':'white',
    'figure.dpi':150, 'savefig.dpi':180, 'savefig.bbox':'tight',
})


def rows(name='fields'):
    with (DATA_DIR / (name+'.csv')).open() as f:
        out = []
        for row in csv.DictReader(f):
            for k, v in row.items():
                if v in ['True','False']:
                    row[k] = v == 'True'
                elif v == '':
                    row[k] = None
                elif k not in ('state','ad_state','level','tag'):
                    row[k] = float(v)
            out.append(row)
        return out


def finish(fig, filename):
    fig.savefig(HERE / filename, pad_inches=.14)
    plt.close(fig)


def heading(fig, title, subtitle):
    fig.text(.055, .97, title, ha='left', va='top', fontsize=16, weight='bold')
    fig.text(.055, .906, subtitle, ha='left', va='top', fontsize=10, color=MUTED)


def fig1_phase_diagram(allrows):
    fig, axes = plt.subplots(2,2,figsize=(13,7.2),gridspec_kw={'width_ratios':[10,13]})
    fig.subplots_adjust(left=.085, right=.99, bottom=.195, top=.80, hspace=.51, wspace=.155)
    heading(fig, 'The first failure can be followed by a pass',
            r'MgO line scans  /  Each cell gives $|P-P_0|/\sigma_{\rm ret}$ at one sampled field.  '
            r'$T_2=2.0$ fs known exactly, $\sigma_\Phi=0.10$ rad, trial step 0.010 eV.')
    for ia, (level, nk, steps) in enumerate([('review',64,128),('fine',256,256)]):
        for ib, phi in enumerate([0,45]):
            ax = axes[ia, ib]
            data = [r for r in allrows if r['level']==level and r['tag']=='MgO_phi'+str(phi)
                    and r['lam_nm']>=800]
            fs = sorted({r['F0'] for r in data})
            lams = sorted({r['lam_nm'] for r in data})
            assert len(data)==len(fs)*len(lams)
            for y, lam in enumerate(lams):
                hit = False
                for x, r in enumerate(sorted((r for r in data if r['lam_nm']==lam), key=lambda r:r['F0'])):
                    state = r['state']
                    first = state=='fail' and not hit
                    hit |= first
                    ax.add_patch(Rectangle((x-.485,y-.475),.97,.95,
                                           facecolor=COLORS[state],edgecolor='none'))
                    if first:
                        ax.add_patch(Rectangle((x-.447,y-.44),.894,.88,
                                               facecolor='none',edgecolor=INK,linewidth=1.55))
                    val = '—' if state=='unresolved' else ('E' if state=='edge' else
                          (f"{r['z']:.2f}" if r['z']<10 else f"{r['z']:.1f}"))
                    if state in ('pass','fail') and val=='1.00':
                        val = f"{r['z']:.3f}"
                    ax.text(x, y, val, va='center',ha='center',fontsize=8.4,
                            color=INK if state!='unresolved' else MUTED, weight='bold' if first else 'normal')
            ax.set(xlim=(-.5,len(fs)-.5),ylim=(len(lams)-.5,-.5))
            ax.set_xticks(range(len(fs)),[str(round(f*1000)) for f in fs])
            ax.set_yticks(range(len(lams)),[str(int(l)) for l in lams])
            ax.tick_params(length=0, labelsize=9)
            for s in ax.spines.values():
                s.set_visible(False)
            if ib==0:
                ax.set_ylabel('Wavelength (nm)',fontsize=9.5)
            ax.set_title(f'{phi}°    /    {nk} momenta, {steps} steps per cycle', pad=9)
    fig.text(.525,.114,r'Fundamental field $F_0$ in $10^{-3}$ a.u.   (one unit = 0.05142 V/Å)   /   Columns are discrete samples',
             ha='center',fontsize=10)
    handles = [Patch(facecolor=COLORS[s],label=label) for s,label in
               [('pass','Pass'),('fail','Fail'),('unresolved','Unresolved'),('edge','Fit at edge')]]
    handles.append(Patch(facecolor='white',edgecolor=INK,lw=1.55,label='First failing sample'))
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.018),ncol=5,fontsize=10)
    finish(fig,'fig1_phase_diagram.png')


def fig2_collapse(allrows):
    sel = [r for r in allrows if r['level']=='fine' and r['selected']]
    ad = [r for r in sel if r['ad_state'] in ('pass','fail')]
    fig, axes = plt.subplots(1,3,figsize=(13.4,5.1))
    fig.subplots_adjust(left=.066, right=.99, top=.72, bottom=.23, wspace=.30)
    heading(fig, 'What the Stark estimate predicts',
            rf'256 momenta, 256 steps per cycle  /  Selected full fits $N={len(sel)}$.  '
            r'Known $T_2=2.0$ fs and assumed phase noise 0.10 rad.')
    legend = []
    for ax, sub, y, title in [(axes[0],sel,'dP_eV','a    Full dynamics'),
                              (axes[1],ad,'dP_ad_eV','b    Imposed adiabatic shift')]:
        lim = max(r['dE_AS_eV'] for r in sub)*1000*1.04
        ax.plot([0,lim],[0,lim],lw=1.25,ls='--',color=MUTED,zorder=1)
        ax.axhline(0,color='#a1b6bc',lw=.8,zorder=1)
        for tag, color, mark, label in [('ablation_Eg_d',PURPLE,'^','Gap / hopping variations'),
                                        ('MgO_phi0',BLUE,'o','MgO 0°'),('MgO_phi45',RED,'s','MgO 45°')]:
            subset = [r for r in sub if r['tag']==tag]
            ax.scatter([1000*r['dE_AS_eV'] for r in subset],[1000*r[y] for r in subset],
                       c=color,marker=mark,s=21,alpha=.77,lw=.3,edgecolors='white',zorder=2)
            if ax is axes[0]:
                legend.append(Line2D([],[],color=color,linestyle='none',marker=mark,ms=6,label=label))
        ax.set_xlim(0,lim)
        ax.grid()
        ax.set(xlabel=r'Estimated $\Delta_{\rm AS}$ (meV)',ylabel='Signed gap error (meV)')
        ax.set_title(title,pad=9)
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.yaxis.set_major_locator(MaxNLocator(6))
    legend.append(Line2D([],[],lw=1.25,ls='--',color=MUTED,label='Equal shift and error'))
    fig.legend(handles=legend,loc='lower left',bbox_to_anchor=(.046,.03),ncol=4,frameon=False,
               fontsize=8.6, columnspacing=1.0,handletextpad=.3)
    ax = axes[2]
    y = np.array([r['state']=='fail' for r in sel])
    ax.plot([0,1],[0,1],color='#b8c8ce',lw=1,ls=':')
    for k, lab, color, ls in [('Xi_AS',r'$\Xi_{\rm AS}$',RED,'-'),('Xi_Gamma',r'$\Xi_\Gamma$',BLUE,'--'),
                              ('inv_sigma',r'$1/\sigma_{\rm ret}$',GREEN,'-.'),('Bloch',r'$F_0a/\omega$',PURPLE,':')]:
        x = np.array([r[k] for r in sel])
        s = np.unique(x)[::-1]
        pred = x[None,:]>=s[:,None]
        area = roc(y,x)['auc']
        ax.plot(np.r_[0,pred[:,~y].mean(1)], np.r_[0,pred[:,y].mean(1)],
                color=color,lw=1.65,ls=ls,label=f'{lab}   {area:.3f}')
    ax.set(xlim=(-.01,1.01),ylim=(-.01,1.01),xlabel='False positive rate',ylabel='True positive rate')
    ax.set_title('c    Ranking full failures',pad=9)
    ax.legend(loc='lower right',title='ROC area',fontsize=8.6,title_fontsize=8.6)
    ax.grid()
    finish(fig,'fig2_collapse.png')


def fig3_controls():
    # Compare identical undressed observations against three dephasing times.
    chosen = [r for r in rows('t2_mismatch') if r['phi_deg']==0 and
              r['lam_nm']==1030 and r['F0']==.009]
    assert len(chosen)==3
    for r, _, spectra, phi in records('review'):
        if r['phi_deg']==0 and r['lam_nm']==1030 and r['F0']==.009:
            break
    obs = spectra[3]
    mask, w = weights(obs)
    grid = shifts(10)
    fig, axes = plt.subplots(1,2,figsize=(11.5,4.85),gridspec_kw={'width_ratios':[1.25,1]})
    fig.subplots_adjust(left=.076,right=.981,top=.72,bottom=.205,wspace=.31)
    heading(fig,'Dephasing mismatch can bias even an undressed fit',
            r'Identical undressed data at 2.0 fs  /  0°, 1030 nm, $F_0=0.009$ a.u., 64 momenta, 128 steps per cycle.')
    left, right = axes
    left.axvline(0,lw=.9,color=MUTED,ls=':')
    right.axvline(0,lw=1,color=INK)
    for y, rec in enumerate(chosen):
        tt = rec['template_fs']
        color = {1.8:RED, 2.:GREEN, 2.2:BLUE}[tt]
        j = [2.,1.8,2.2].index(tt)
        loss = 2*(1-np.cos(phi[j][:,mask]-obs[mask,3])) @ w
        ii = np.argmin(loss)
        left.plot(1000*grid,loss,ls='-',color=color,lw=1.8,label=f'{tt:.1f} fs')
        left.scatter(1000*grid[ii],loss[ii],color=color,s=50,edgecolor='white',zorder=4)
        bias, sig = rec['dP_eV']*1000, rec['sigma_eV']*1000
        right.errorbar(bias,y,xerr=sig,fmt='o',color=color,capsize=4,
                       elinewidth=2.2,ms=8,mec='white',zorder=4)
        right.text(bias,y+.29,f'{bias:+.1f} ± {sig:.1f}' if bias else f'0.0 ± {sig:.1f}',
                   ha='center',va='center',fontsize=9,color=color,
                   bbox=dict(facecolor='white',edgecolor='none',pad=1.0))
    left.set(xlabel='Trial shift (meV)', ylabel='Weighted circular loss', xlim=(-120,120), ylim=(-1,48))
    left.set_title('a    Fit to the same five harmonic phases',pad=9)
    left.grid()
    left.legend(loc='upper center',ncol=3,frameon=True,framealpha=.97,edgecolor='none',fontsize=8.5)
    right.set(xlabel='Fitted gap error (meV)', xlim=(-100,118),ylim=(2.56,-.45))
    right.set_title('b    Error and phase-only uncertainty',pad=9)
    right.set_yticks(range(3),[f"{r['template_fs']:.1f} fs" for r in chosen])
    right.set_ylabel(r'Template $T_2$')
    right.grid(axis='x')
    fig.text(.075,.044,'Dots in panel a mark the best trial values. Panel b uses quadratic refinement unless the loss is zero.',
             ha='left',fontsize=9.2,color=MUTED)
    finish(fig,'fig3_mechanisms_and_control.png')


def fig4_multiband_conv():
    a = load('converged_2d_1300')
    b = load('sevenband_wide')
    c = load('kp_tdse_nb3_clean')
    fig, axes = plt.subplots(1,3,figsize=(12.8,4.8))
    fig.subplots_adjust(left=.07,right=.985,top=.71,bottom=.21,wspace=.36)
    heading(fig,'Sensitivity to the electronic model',
            'Auxiliary calculations from the original submission  /  Separate grids and fit windows. These points are excluded from the classifier.')
    ax = axes[0]
    for angle, col, marker in [(0,BLUE,'o'),(45,RED,'s')]:
        ss = [r for r in a if r['phi_deg']==angle]
        ax.scatter([r['F0']*1000 for r in ss],[r['rms_dphi_fu'] for r in ss],
                   label=f'{angle}°',marker=marker,color=col,s=47)
    ax.set_title('a    Two-dimensional cut, 1300 nm',pad=9)
    ax.set(xlabel=r'$F_0$ ($10^{-3}$ a.u.)',ylabel='RMS phase difference (rad)',xlim=(10.5,26.5),ylim=(0,.65))
    ax.set_xticks([12,18,25])
    ax.grid()
    ax.legend()
    ax = axes[1]
    for d, col, symbol, shift in [(0,BLUE,'o',-.07),(1,RED,'s',.07)]:
        sel = sorted((r for r in b if r['deph_cb']==d),key=lambda r:r['lam_nm'])
        ax.scatter(np.arange(2)+shift,[r['fit_full']['P']-r['eg0_ev'] for r in sel],
                   marker=symbol,color=col,label='V–C only' if not d else 'Additional dephasing',s=48)
    ax.axhline(0,color=MUTED,lw=.8)
    ax.set_title('b    Seven-band cut, wider fit',pad=9)
    ax.set(xlim=(-.42,1.42),ylim=(-.61,.38),ylabel='Signed gap error (eV)')
    ax.set_xticks([0,1],['800 nm\n0.020 a.u.','1300 nm\n0.022 a.u.'])
    ax.grid()
    ax.legend(loc='upper left')
    ax = axes[2]
    for n, col, symbol in [(21,BLUE,'o'),(31,RED,'x')]:
        ss = [r for r in c if r['Npw']==n]
        ax.scatter([r['F0']*1000 for r in ss],[r['fit_full']['P']-7.8 for r in ss],
                   s=46 if n==21 else 84,marker=symbol,color=col,label=f'{n} plane waves')
    ax.axhline(0,color=MUTED,lw=.8)
    ax.set_title('c    Kronig–Penney, 1300 nm',pad=9)
    ax.set(xlabel=r'$F_0$ ($10^{-3}$ a.u.)',ylabel='Signed gap error (eV)',xlim=(3.5,21.5),ylim=(-.2,.23))
    ax.set_xticks([5,9,14,20])
    ax.legend(loc='upper left')
    ax.grid()
    fig.text(.07,.044,'Panel a compares full and undressed phases. Panel b changes the damping prescription. Panel c retains three active bands.',
             ha='left',fontsize=9.1,color=MUTED)
    finish(fig,'fig4_multiband_kp_conv.png')


if __name__ == '__main__':
    fields = rows()
    fig1_phase_diagram(fields)
    fig2_collapse(fields)
    fig3_controls()
    fig4_multiband_conv()
    print('Wrote figures 1–4.')
