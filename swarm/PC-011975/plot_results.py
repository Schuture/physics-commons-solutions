"""Figures for the fixed-catalog comparisons. All points come from saved fits."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
import lisa_model as lm

HERE = Path(__file__).resolve().parent
DATA, FIGS = HERE/'data', HERE/'figures'
FIGS.mkdir(parents=True,exist_ok=True)
INK = '#172c42'
BLUE = '#145b87'
ORANGE = '#bf4814'
GREEN = '#137562'
GRAY = '#586a7e'
plt.rcParams.update({
    'font.size':10, 'axes.titlesize':12, 'axes.titleweight':'bold',
    'axes.labelsize':10, 'legend.fontsize':9, 'figure.dpi':150,
    'savefig.bbox':'tight', 'axes.spines.right':False, 'axes.spines.top':False,
    'axes.labelcolor':INK, 'axes.titlecolor':INK, 'text.color':INK,
    'axes.edgecolor':'#91a3b0','xtick.color':INK, 'ytick.color':INK,
    'axes.grid':True, 'axes.axisbelow':True,'grid.alpha':.32,
    'grid.color':'#b0bfcd', 'legend.frameon':False, 'axes.titlepad':10,
    'mathtext.fontset':'dejavusans',
})


def load(stem):
    return json.loads((DATA/(stem+'.json')).read_text())


def save(fig, name):
    fig.savefig(FIGS/(name+'.png'),dpi=175,pad_inches=.13)
    plt.close(fig)


def plot_expA():
    data = load('expA')
    fig,(ax,bx) = plt.subplots(1,2,figsize=(12,4.5),layout='constrained')
    rows = data['fisher_overlap_regimes']
    time = [r['dtc_s'] for r in rows]
    x = np.arange(len(time))
    for key,legend,marker,col in [
        ('dphi_m2',r'$\delta\varphi_{-2}$','o',BLUE),
        ('dphi_0',r'$\delta\varphi_0$','s','#6f4fa1'),
        ('dphi_2',r'$\delta\varphi_2$','^',GREEN),
        ('df_220',r'$\delta f_{220}$','D',ORANGE),
        ('dtau_220',r'$\delta\tau_{220}$','v','#ac7714'),
    ]:
        ax.plot(x,[r[key]['R'] for r in rows],marker=marker,color=col,
                label=legend,lw=1.7,ms=5.4)
    ax.plot(x,[r['rd_2param']['sqrt_w_min'] for r in rows],ls='--',
            label=r'2-parameter $\sqrt{w_{\min}}$',color=GRAY,lw=1.4)
    ax.set_xticks(x,[f'{v:,.0f}' for v in time])
    ax.set_ylim(.66,1.025)
    ax.set_xlabel('Sampled merger-time separations (s)')
    ax.set_ylabel(r'Masking ratio $R$')
    ax.set_title('A    Two-binary Fisher scan',loc='left')
    ax.legend(loc='lower right',ncol=2,columnspacing=1.1)
    records = load('relocation_8sig')['records']
    pp = np.array([r['PP']['z'] for r in records])
    joint = np.array([r['joint']['z'] for r in records])
    order = np.argsort(abs(pp))
    xx = np.arange(1,len(order)+1)
    bx.vlines(xx,abs(pp[order]),abs(joint[order]),color='#a4b4c5',lw=1.25)
    for z,col,m,label in [(pp,ORANGE,'o','PP'),(joint,BLUE,'D','Joint')]:
        bx.scatter(xx,abs(z[order]),s=23,c=col,marker=m,zorder=4,
                   label=f'{label}   {sum(abs(z)>3)}/{len(z)} above 3')
    bx.axhline(3,ls='--',lw=1.2,color=GRAY)
    bx.set_xlim(0,len(order)+1)
    bx.set_ylim(0,max(6.3,abs(joint).max()+1.4))
    bx.set_title(r'B    GR neighbour, $8\sigma$ injected in source 1',loc='left')
    bx.set_ylabel(r'$|z|$ for the deviation in source 2')
    bx.set_xlabel(r'Paired draws ordered by PP $|z|$')
    bx.legend(loc='upper left')
    save(fig,'fig1_masking_and_relocation')


def plot_expB():
    cal = load('expB')['df220_calibration']
    fig,axes = plt.subplots(1,3,figsize=(13.7,4),layout='constrained')
    keys = sorted(cal,key=lambda k:cal[k]['mult'])
    amps = np.array([cal[k]['mult'] for k in keys])
    null = cal['0sig']
    axes[0].plot([0,1],[0,1],color=GRAY,ls=':',lw=1.5)
    for i,(key,label,col,marker,ls) in enumerate([
        ('GF','GF',BLUE,'o','-'),('PP','PP',ORANGE,'s','--'),
        ('PP_sub2','Refit #2',GREEN,'^','-.')]):
        cdfs = np.clip(np.sort(null[key]['cdfs']),0.,1.)
        n = len(cdfs)
        axes[0].step(np.r_[0.,cdfs,1.],np.r_[0.,np.arange(1,n+1)/n,1.],where='post',
                     color=col,label=label,ls=ls,lw=1.8)
        for ax,field in zip(axes[1:],['cov90','rate_z_gt_3']):
            p = np.array([cal[k][key][field] for k in keys])
            ax.plot(amps,p,ls=ls,marker=marker,color=col,label=label,lw=1.6,ms=5)
    axes[0].set_xlabel('Posterior CDF at the injection')
    axes[0].set_ylabel('Empirical cumulative fraction')
    axes[0].set_title(f"A    Null P–P plot (N = {null['n_real']})",loc='left')
    axes[0].legend(loc='upper left')
    axes[1].axhline(.90,color=GRAY,ls=':',lw=1.3)
    axes[1].set_title('B    Central 90% coverage',loc='left')
    axes[1].set_ylabel('Fraction containing the injection')
    axes[2].set_title(r'C    Detection rate ($|z|>3$)',loc='left')
    axes[2].set_ylabel('Fraction above threshold')
    for ax in axes[1:]:
        ax.set_ylim(-.035,1.045)
        ax.set_xticks(amps)
        ax.set_xlabel(r'Injected $\delta f_{220}^{(1)} / \sigma_{\rm GF,0}$')
    axes[2].legend(loc='lower right')
    fig.suptitle('Original importance sampling on source 1 · known PSD · low effective sample size in GF',
                 fontsize=12,color=INK)
    save(fig,'fig2_calibration_pp_coverage_power')


def plot_expC():
    rows = load('expC')['rows']
    fits = load('expC_fits')
    selected = []
    for key,m in [('dphi_m2',30),('df_220',50)]:
        selected.extend(sorted((r for r in rows if r['K_splines']==12 and r['mult_sig']==m
                                and r['tgr_param']==key), key=lambda r:r['T_days']))
    assert len(selected)==6
    fig,axes = plt.subplots(2,2,figsize=(12.2,7.7),layout='constrained')
    gf = np.array([r['z_GF'] for r in selected])
    fix = np.array([r['z_allS_fixedPSD'] for r in selected])
    x = np.array([0,1,2,3.5,4.5,5.5])
    ax,bx = axes[0]
    for a in [ax,bx]:
        a.axvline(2.75,color='#c0cdda',lw=1)
        a.set_xticks(x,[f"{r['T_days']} d" for r in selected])
        a.set_xlim(-.65,6.15)
        a.set_xlabel(' ', labelpad=6)
        for xgroup,label in [(1,r'$-1$PN, $30\sigma$'),(4.5,r'Ringdown, $50\sigma$')]:
            a.text(xgroup,-.105,label,transform=a.get_xaxis_transform(),
                   ha='center',va='top',color=INK)
    ax.vlines(x,fix,gf,color='#97aabd',lw=2)
    ax.scatter(x,gf,s=46,color=BLUE,zorder=4,label='Joint fit with free PSD')
    ax.scatter(x,fix,s=50,marker='D',color=ORANGE,zorder=4,label='Refit with GR PSD fixed')
    for xx,y,z in zip(x,gf,fix):
        ax.text(xx,y+1.7,f'{y:.1f}',ha='center',fontsize=9,color=BLUE)
        ax.text(xx,z-2.9,f'{z:.1f}',ha='center',fontsize=9,color=ORANGE)
    ax.set_ylim(min(fix)-6,max(gf)+7)
    ax.set_ylabel(r'Local significance $\hat b/\sigma$')
    ax.set_title('A    Both sources free',loc='left')
    ax.legend(loc='upper left',fontsize=8.8)
    bx.axhspan(-1,1,color='#e9f2f7')
    bx.axhline(0,lw=1,color=GRAY)
    for shift,ident,col,marker in [(-.11,'GF',BLUE,'o'),(.11,'allS_fixedPSD',ORANGE,'D')]:
        vals = [r['error_sigma_'+ident] for r in selected]
        bx.scatter(x+shift,vals,c=col,marker=marker,s=47,zorder=3)
    bx.set_ylim(-1.6,1.6)
    bx.set_yticks([-1.5,-1,-.5,0,.5,1,1.5])
    bx.set_ylabel(r'Signed error $(\hat b-b_{\rm inj})/\sigma$')
    bx.set_title('B    Error in the same noise realization',loc='left')
    for ax,r,title in [(axes[1,0],selected[0],r'C    $-1$PN, $30\sigma$, 2 days'),
                       (axes[1,1],selected[3],r'D    Ringdown, $50\sigma$, 2 days')]:
        df = r['df_hz']
        f = (np.arange(r['n_f'])+int(np.ceil(.0003/df)))*df
        nom = lm.noise_psd_aet(f)[0]
        B = lm.make_bspline_basis(f,r['K_splines'])
        for mode,lab,col,ls in [('GR','GR-only PSD',ORANGE,'-'),('GF','PSD with deviation free',BLUE,'--')]:
            eta = np.asarray(fits[r['id']][mode]['eta'])
            s = lm.noise_psd_aet(f,*eta[:3],eta[3:],B)[0]
            ax.plot(f*1e3,s/nom,color=col,lw=2,ls=ls,label=lab)
        l,h = r['band_bins']
        ax.axvspan(f[l]*1e3,f[h]*1e3,color='#e9f2f7',zorder=-2,label='Derivative band')
        ax.axhline(1.,lw=1.,color=GRAY,ls=':')
        ax.set_xscale('log')
        ax.set_xlim(.30,20.)
        ax.set_xticks([.3,.5,1,2,3,5,10,20])
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'))
        ax.set_ylabel(r'$S_{AE,\,\mathrm{fit}}/S_{AE,\,\mathrm{nominal}}$')
        ax.set_xlabel('Frequency (mHz)')
        ax.set_title(title,loc='left')
        ax.legend(loc='upper right',fontsize=8.5)
    fig.suptitle('Noise fitted with 12 spline coefficients · one draw per duration',fontsize=13)
    save(fig,'fig3_noise_psd_absorption')


if __name__ == '__main__':
    plot_expA()
    plot_expB()
    plot_expC()
    print('Generated figures in',FIGS)
