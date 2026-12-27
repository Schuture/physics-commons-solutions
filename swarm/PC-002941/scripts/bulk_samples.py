"""Large disordered cubic samples for the normalized dilute coefficients.
This computes low-frequency statistics of effective sources. It does not
solve time-dependent radiation from these very dilute structures.
"""
import argparse
import csv
import numpy as np
from dilute import (clusters,closed_form,interpolator,row_map,lines,newton,
                    volume,scalar_cell,pi)
K=1./np.sqrt(2.)

def stats(x,d,n,mask):
    ncell=n**d
    fields=np.asarray(x).reshape((ncell,-1))
    spatial=np.sum(fields.var(axis=0))/np.sqrt(fields.shape[1])
    h=[]
    for f in fields.T:
        z=np.fft.fftn(f.reshape((n,)*d))
        h.append(abs(z[mask])**2/ncell)
    low=np.sum(h,axis=0)/np.sqrt(fields.shape[1])
    return spatial,low.mean()

def sample(d,n,a,lam,seed):
    coords=np.indices((n,)*d).reshape((d,-1))
    u,v=clusters(d)
    nf=len(v)
    ng=n**d
    rng=np.random.default_rng(seed)
    radius=a**(1.+.5/d)
    print('\nd',d,'side',n,'cubes',ng,'points',ng*2*nf,'a,r,lambda',a,radius,lam,'seed',seed,flush=True)
    print('protected reciprocal samples, first 3 in gap')
    qs=[(1,)+(0,)*(d-1),(n//16,)*d,(int(.10*n),)+(0,)*(d-1),
        (int(.32*n),)+(0,)*(d-1),(int(.41*n),int(.25*n))+(0,)*(d-2),
        (int(.36*n),)*d]
    q=np.array(qs)*(2*pi/n)
    phase=np.exp(-2j*pi*((np.array(qs)@coords)%n)/n)
    amp=np.zeros(len(q),complex)
    y0=np.zeros(ng)
    b0=np.zeros((ng,d,d))
    bfull=np.zeros_like(b0)
    alpha=lam/(1.+lam/d)
    s_d=d*volume(d,1.)
    xy=interpolator(d,a,lam)
    S=np.empty((ng,nf),order='F')
    C=np.empty_like(S)
    orders={}
    for h,(uh,vh) in enumerate(zip(u,v)):
        tag=tuple(vh)
        if tag not in orders:
            orders[tag]=row_map(coords,vh,n)
        # Independent line arrays map bijectively onto the sites.
        lab=rng.uniform(1.,2.,(ng//n,n))
        cen=lines(lab,a)
        m=orders[tag]
        s=lab.ravel()[m]
        c=cen.ravel()[m]
        S[:,h]=s;C[:,h]=c/a
        # Direct Fourier sum after removing the constant lattice part at each tested q.
        for l,z in enumerate(q@vh):
            if z==0:continue
            y=np.expm1(-1j*z*c)
            y-=2*(1.+y)*np.sin(.5*z*a*s)**2
            amp[l]+=2*np.exp(-1j*np.dot(q[l],.5+np.sqrt(a)*uh))*np.dot(phase[l],y)
        t=2.*s*np.linalg.norm(vh)
        y0+=newton(t,d)
        nv=vh/np.linalg.norm(vh)
        proj=nv[:,None]*nv[None,:]
        tensor=d*proj-np.eye(d)
        b0+=(alpha**2/(s_d*t**d))[:,None,None]*tensor
        vals=xy(t)
        bfull+=vals[:,1,None,None]*np.eye(d)+(vals[:,0]-vals[:,1])[:,None,None]*proj
    shole=abs(amp)**2/(ng*2*nf*a**4)
    assert max(shole[:3])<1.e-16 and max(shole[3:])>1.e-3
    for qq,h in zip(q,shole):
        print('  |q| %.8g S(q)/a^4 %.9g'%(np.linalg.norm(qq),h))
    print('max |c|/a²',abs(C).max()/a,flush=True)
    assert abs(C).max()<50*a
    # Scalar all inter-family interactions within a cell, including primary center shifts.
    extra=scalar_cell(u,v,S,C,a)
    print('rms intra-cube scalar correction',extra.std(),'pair-only spread',y0.std(),flush=True)
    m=np.sum(((2*pi/n)*np.minimum(coords,n-coords))**2,axis=0)
    mask=((m>0)&(m<K*K)).reshape((n,)*d)
    print('Nonzero reciprocal modes in protected ball',mask.sum())
    ys,bs=closed_form(d,lam)
    print('normalized large-volume dilute limits %.10g %.10g'%(ys,bs))
    result=[]
    for tag,field,pred in [('scalar',y0,ys),('same_cube',y0+extra,ys),
                           ('dipole',b0,bs),('pair_Mie',bfull,bs)]:
        var,low=stats(field,d,n,mask)
        print('  %-12s all-mode var %.9g low power %.9g ratios %.6f %.6f'%(
             tag,var,low,var/pred,low/pred),flush=True)
        result.append([seed,d,n,nf,a,lam,mask.sum(),tag,pred,var,low,var/pred,low/pred,
                       *shole,abs(C).max()/a,extra.std()])
    return result

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--d',required=True,type=int,choices=[2,3])
    ap.add_argument('--small',action='store_true')
    ap.add_argument('--save')
    args=ap.parse_args()
    d=args.d
    n=512 if d==2 else 64
    rows=[]
    for j in range(1 if args.small else 5):
        rows+=sample(d,n//2 if j==0 else n,1.e-5,7.,29410300+10*d+j)
    if args.save:
        with open(args.save+'.csv','w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['seed','d','side','families','a','lambda','modes','field','dilute',
                        'variance','low','variance_ratio','low_ratio']+['S'+str(i) for i in range(6)]+
                      ['max_c_a2','rms_extra'])
            w.writerows(rows)
    print('All gap checks passed.')
if __name__=='__main__':main()
