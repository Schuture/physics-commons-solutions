"""Finite-parameter diagnostic for the long dimer runs.
Use raw cell transfers, without gauging away first order. Compute the
exact-in-W step statistics by quadrature and Monte Carlo with a control
variate linear in the (1.2) projection. This small-fluctuation estimate
is not a controlled remainder bound at the simulated parameters.
"""
from pathlib import Path
import argparse,csv
import numpy as np
from stealth import cutoff,cells,lattice
from check_coherent import response,power

def covhat(z,L):
    return np.fft.fft(abs(np.fft.fft(z-z.mean()))**2)[:L+1]/len(z)**2
def running(z,t,L):
    return z[0].real*.5+np.exp(1j*t*np.arange(1,L+1))@z[1:L+1]
def bare(A,b,k,W):
    # Symmetric direct two-inclusion cell at c=0
    x=cells(A,0.,b,k*k,W).real
    assert np.max(abs(x[:,0,0]-x[:,1,1]))<1.e-12
    return x[:,0,0],x[:,0,1],x[:,1,0]
def stats(A,c,C,H,b,k,W):
    L=80
    t,weight=np.polynomial.legendre.leggauss(64)
    X=.015+.005*t;weight*=.5
    E=lambda f:weight@f
    a0,b0,c0=bare(X,b,k,W)
    G0=k*k*b0+c0
    a1,b1,c1=bare(A,b,k,W)
    G1=k*k*b1+c1
    # C is the linear filter H on A^2. C_j is independent of A_j
    # in the reference theory since the multiplier is odd.
    var=E((X**2-E(X**2))**2)
    varC=var*np.mean(abs(H)**2)
    corr=G1*(np.sin(k*c)/k)**2
    avg=E(G0)*varC+np.mean(corr-G1*C*C)
    mu=np.sqrt(-(E(c0)-k*k*avg)/(E(b0)-avg))
    theta=np.angle(E(a0)+1j*mu*(E(b0)-avg))
    b2=b1-corr
    c2=c1-k*k*corr
    al=a1+.5j*(b2*mu-c2/mu)
    be=-G1*np.sin(2*k*c)/(2*k)-.5j*(b2*mu+c2/mu)
    h=(al*np.exp(-1j*theta)).imag
    # Cross spectrum corrected due to lag sign and reference harmonic.
    beA=-.5j*(b1*mu+c1/mu)-E(G0)*C
    hA=((a1+.5j*(b1*mu-c1/mu))*np.exp(-1j*theta)).imag
    approx=-.5j*(b0*mu+c0/mu)
    hq=((a0+.5j*(b0*mu-c0/mu))*np.exp(-1j*theta)).imag
    U=approx-E(approx)
    F=-E(G0)*H
    S=E(abs(U)**2)+var*abs(F)**2+2*np.real(F*E(U.conj()*(X**2-E(X**2))))
    rb=np.fft.fft(S)[:L+1]/len(H)+covhat(be,L)-covhat(beA,L)
    rh=covhat(h,L)-covhat(hA,L);rh[0]+=E((hq-E(hq))**2)
    out=[mu,theta]
    for ell in [16,40,80]:
        Q=running(rb,2*theta,ell)
        D=2*running(rh,0.,ell).real
        out.extend([Q.real,Q.imag,D])
    return out

def estimate(pow2=17,seeds=5):
    n=1<<pow2
    t=2*np.pi*np.fft.fftfreq(n)
    H=.5j*t*cutoff(t)
    args=[(.01,.1,-.115),(0.,.1,-.115),(.01,.28,-.0784)]
    print('N, seeds, base',n,seeds,29416600,flush=True)
    results=[]
    for seed in range(29416600,29416600+seeds):
        A=np.random.default_rng(seed).uniform(.01,.02,n)
        c=lattice(A)
        C=np.fft.ifft(H*np.fft.fft(A*A)).real
        results.append([stats(A,c,C,H,*row) for row in args])
    g=np.array(results)
    for i in range(3):
        print('case',i,'mu, angle, then c, omega, d0 at lags 16,40,80 with eps absorbed')
        print('mean',g[:,i].mean(axis=0))
        print('se  ',g[:,i].std(axis=0,ddof=1)/np.sqrt(seeds),flush=True)
    return g.mean(axis=0)

def output(dir,est):
    tab=np.genfromtxt(dir/'long_line_summary.csv',delimiter=',',names=True)
    with (dir/'kinetic_line.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('case cells mu_ratio theta c_e2 omega_e2 d_e2 L D phase t_r t_i power amp power_matched amp_matched mc_r mc_i mc_power mc_amp se_complex se_power amp_dist_se power_bias_se'.split())
        for i,g in enumerate(est):
            print('case',i,'N, L, phase mod 2pi, amp_est, amp_MC, distance in complex se, power_est, power_MC, residual in power se')
            mu=g[0]/(.1 if i<=1 else .28)
            theta=g[1]
            ce,om,de=g[5:8] # lag 40
            for x in tab[tab['case']==i]:
                n=int(x['cells'])
                L=n*ce
                phi=n*(theta-om)
                c,p=response(L,n*de,phi,mu,70)
                tc=x['re']+1j*x['im']
                scale=abs(c-tc)/x['se_complex']
                bias=(p-x['power'])/x['se_power']
                if n>=2**19:
                    print('%11d %.8g %.7f %.8g %.8g %.4g %.7g %.7g %.4g'%(
                       n,L,phi%(2*np.pi),abs(c),abs(tc),scale,p,x['power'],bias))
                w.writerow([i,n,mu,theta,ce,om,de,L,n*de,phi,
                       c.real,c.imag,p,abs(c),power(L),np.exp(-L-n*de/2),
                       tc.real,tc.imag,x['power'],abs(tc),x['se_complex'],x['se_power'],
                       scale,bias])
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--data',type=Path,default=Path('data'))
    ap.add_argument('--only-estimate',action='store_true')
    args=ap.parse_args()
    np.set_printoptions(precision=15,linewidth=138)
    est=estimate()
    if not args.only_estimate:output(args.data,est)
