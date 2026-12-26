#!/usr/bin/env python3
"""Regenerate the figure entirely from the revised tables."""
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from analyze import PRIMARY
from validate import read,matched

INK='#172c3b'
BLUE='#2166a6'
ORANGE='#ba480e'
GREEN='#137960'
PURPLE='#71448a'
GRAY='#687888'

def main():
    data=matched(read('all_results.dat'),grid=PRIMARY,ref='g0')
    sweep=read('angular_convergence.dat')
    rs=data['rs']
    mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
                         'text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':'#a8b6be',
                         'xtick.color':INK,'ytick.color':INK,'axes.spines.right':False,
                         'axes.spines.top':False,'axes.titlelocation':'left',
                         'axes.titleweight':'bold','axes.titlepad':9,
                         'axes.titlesize':12,'legend.frameon':False,'legend.fontsize':9,
                         'lines.linewidth':1.8,'lines.markersize':5.2,
                         'axes.axisbelow':True})
    fig,panels=plt.subplots(2,2,figsize=(11.7,7.7))
    fig.subplots_adjust(left=.09,bottom=.108,right=.978,top=.855,hspace=.58,wspace=.26)
    fig.text(.035,.949,'Plasmon pairing in the 3D electron gas',fontsize=19,weight='bold')
    fig.text(.036,.905,
             r'Fixed RPA screening    /    bare propagators    /    even-frequency $s$ wave    /    $T=0.01\,E_F$',
             fontsize=11,color=GRAY)
    for ax in panels.flat:
        ax.grid(axis='y',color='#dce5e9',lw=.8)
        ax.tick_params(axis='both',which='major',length=3,pad=4)
    a,b,c,d=panels.flat
    for ax in (a,b,c):
        ax.set_xscale('log')
        ax.set_xticks(rs,['0.03','0.10','0.25','0.5','1','2','4','6'])
        ax.set_xlim(.025,7.)
        ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
        ax.set_xlabel(r'Effective radius $r_s^*$')
    a.set_title('A   Leading eigenvalue')
    a.set_yscale('log')
    a.set_ylim(.001,2.2)
    a.axhline(1,color=GRAY,ls=':',lw=1.1)
    a.plot(rs,data['lam0'],'o-',color=BLUE,label=r'One loop $\lambda_0$')
    a.plot(rs,data['lam_vc_full'],'s-',color=ORANGE,label=r'Rediagonalized $\lambda_{\rm tr}$')
    a.set_ylabel('Eigenvalue')
    a.legend(loc='upper left',bbox_to_anchor=(.0,.93))
    b.set_title('B   Projections on the one-loop mode')
    b.axhline(1,color=GRAY,ls=':',lw=1.1)
    b.plot(rs,data['RV'],'o-',color=INK,label=r'$R_V$')
    for col,marker,color,tag in [('dlam_tri','s',GREEN,'t'),('dlam_cr','^',PURPLE,'c'),
                                 ('dlam_sig2','d',ORANGE,r'\Sigma')]:
        b.plot(rs,-data[col]/data['lam0'],marker+'--',color=color,lw=1.4,
               label=rf'$-\delta\lambda_{{{tag}}}/\lambda_0$')
    b.set_ylabel('Relative shift')
    b.legend(loc='upper left',ncol=2,columnspacing=1.2)
    c.set_title('C   Angular refinement of the box projection')
    c.axhline(0,color=GRAY,ls=':',lw=1.1)
    def base(n):
        return matched(sweep,grid='base',ref='g0',external='reg',momentum='both',nr=4,nc=n)
    for n,style,color in [(12,'o-',BLUE),(24,'s-',GREEN)]:
        drift=100*(base(n)['dlam_cr']/base(48)['dlam_cr']-1)
        c.plot(rs,drift,style,color=color,label=rf'$n_c={n}$')
    c.set_ylabel(r'Change in $\delta\lambda_c$ vs. $n_c=48$ (%)')
    c.margins(y=.32)
    c.legend(loc='upper right',ncol=2)
    d.set_title(r'D   Projected interaction at $r_s^*=2$')
    cut=np.loadtxt('rpa2_test_vc.dat')
    w,v,t,cr=cut[:,1:5].T
    d.semilogx(w,v,'o-',color=BLUE,label=r'$V_1$')
    d.semilogx(w,v+t+cr,'s-',color=ORANGE,label=r'$V_1+V_t+V_c$')
    d.semilogx(w,t,'d--',color=GREEN,lw=1.3,label=r'$V_t$')
    d.semilogx(w,cr,'^--',color=PURPLE,lw=1.3,label=r'$V_c$')
    d.axhline(0,color=GRAY,ls=':',lw=1)
    d.set_xlabel(r'External frequency $\omega/E_F$')
    d.set_ylabel(r'$V(k_\star,\omega;k_\star,\pi T)$')
    d.legend(loc='upper left',ncol=2,columnspacing=1.)
    fig.text(.036,.022, r'A, B, D use the refined internal grid. C holds the base grid fixed. '
             r'The diagonal in D uses a radial quadrature weight at $k_\star=0.97742\,k_F$.',
             fontsize=9,color=GRAY)
    fig.savefig('fig_plasmon_vc.png',dpi=180,facecolor='white')
    plt.close(fig)
if __name__=='__main__':
    main()
