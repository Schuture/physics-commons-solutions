"""Sections 59-60 compared to long Maxwell transmission.
The predictions use correlations of a finite window transfer computed
directly by enumerating the words. No fit to transmission samples.
Run only after very_long.py for d=2,3 has completed.
"""
import numpy as np
from pathlib import Path
import argparse,csv
from check_coherent import response,power
from multipole import row
from stack_samples import tables,small_prediction

def word_sum(a,theta):
    n=round(np.log2(len(a)))
    u=(a-a.mean()).reshape((2,)*n)
    val=.5*np.mean(abs(u)**2)
    for j in range(1,n):
        f=u.mean(axis=tuple(range(n-j,n))) # current labels overlapping the old
        g=u.mean(axis=tuple(range(j))) # old labels overlapping the current
        val+=np.exp(2j*j*theta)*np.mean(f.conj()*g)
    return val

def rates(d,k,L,g,H,R):
    rows,P=row(d,.226,k,7.,L,g,H,'E')
    T,_=tables(rows,P,R)
    M=T[0]
    mu,theta,diag=small_prediction(M)
    a,b,c,e=M.T
    al=(a+e+1j*(mu*b-c/mu))*.5*np.exp(-1j*theta)
    be=(a-e-1j*(mu*b+c/mu))*.5*np.exp(-1j*theta)
    h=al.imag
    assert abs(be.mean())+abs(h.mean())<1.e-12
    Q=word_sum(be,theta)
    D=2*word_sum(h,0.).real
    assert abs(Q.real/diag-1)<1.e-9
    print('L,g,H,R,mu,theta,c_eps^2,omega_eps^2,d_eps^2, ratio d/(2c)')
    print(L,g,H,R,mu,theta,Q.real,Q.imag,D,D/(2*Q.real))
    return mu,theta,Q,D

def calc(d,folder,run_fine=True):
    tab=np.genfromtxt(folder/('very_long_%d_summary.csv'%d),delimiter=',',names=True)
    k=.28 if d==2 else .56
    print('Maxwell E, d, k',d,k,flush=True)
    mu,theta,Q,D=rates(d,k,8,12,3,3)
    if run_fine:
        fm,ft,fq,fd=rates(d,k,9,13,4,3)
        print('finer relative c,d shifts and total phase shift at last n',
              fq.real/Q.real-1,fd/D-1,(ft-theta-(fq-Q).imag)*tab[-1]['cells'])
    print('N, L, phase mod 2pi, amp_est, amp_MC, distance in complex se, power_est, power_MC, residual in power se')
    results=[]
    for x in tab:
        n=int(x['cells'])
        L=n*Q.real
        phi=n*(theta-Q.imag)
        c,p=response(L,n*D,phi,mu)
        tc=x['real_t']+1j*x['imag_t']
        scale=abs(c-tc)/x['se_complex']
        bias=(p-x['power'])/x['se_power']
        print('%11d %.8g %.7f %.8g %.8g %.4g %.7g %.7g %.4g'%(
             n,L,phi%(2*np.pi),abs(c),abs(tc),scale,p,x['power'],bias))
        results.append((d,n,k,mu,theta,Q.real,Q.imag,D,L,n*D,phi,
                    c.real,c.imag,p,abs(c),power(L),np.exp(-L-n*D/2),
                    tc.real,tc.imag,x['power'],abs(tc),x['se_complex'],x['se_power'],
                    scale,bias))
    return results

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--data',default=Path('data'),type=Path)
    ap.add_argument('--no-fine',action='store_true')
    args=ap.parse_args()
    h='d cells k mu theta c_e2 omega_e2 d_e2 L D phase t_r t_i power amp power_matched amp_matched mc_r mc_i mc_power mc_amp se_complex se_power amp_dist_se power_bias_se'
    with (args.data/'kinetic.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(h.split())
        for d in (2,3):
            w.writerows(calc(d,args.data,not args.no_fine))
