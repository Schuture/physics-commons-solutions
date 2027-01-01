"""Certified pre-data intervals for the proposed linear contrasts.
See PREDICTION.md. Counts are independent Poisson. No data are simulated.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, floor, ceil
from camera_witness import sqrt_up
import camera_bins as cam
import folds as f

t4 = [Q(1),0,Q(-8),0,Q(8)]
N = f.n_total
n0 = f.n_scene
nt = sum(f.n_ref)
tap_noise = Q(2,10**8)
pilot = Q(10**8)


def avg(p, sign):
    # (1+sign*3T4/4) times arcsine
    q=f.add(p,f.scale(f.mul(p,t4),sign*Q(3,4)))
    return sum(y*Q(comb(j,j//2),2**j) for j,y in enumerate(q) if not j%2)


def mat_bias(resids,errs):
    lo=hi=Q(0)
    for d,z,e in zip(f.D2,resids,errs):
        lo+=d*max(abs(z)-e,0)**2
        hi+=d*(abs(z)+e)**2
    return lo,hi


def metrics(zerrs,channels):
    """Channels are (squared length of estimator vector, mean count/N,
    absolute error on that mean). All linear estimators divide by N."""
    vlo=sum(c*(p-e) for c,p,e in channels)
    vhi=sum(c*(p+e) for c,p,e in channels)
    uhi=sum(c**2*(p+e) for c,p,e in channels)
    assert all(p>=e>=0 and c>=0 for c,p,e in channels)
    assert 0<vlo<=vhi and zerrs[1]<Q(1,100)
    return (vlo,vhi,uhi,max(c for c,p,e in channels),*zerrs)


def mode(sign,m=4,pp=None,custom_W=None):
    if pp is None:
        pp = f.resp()
    W = f.W if custom_W is None else custom_W
    scene = [avg(p,sign) for p in pp]
    ref = [[f.ev(p,u) for p in pp] for u in f.nodes]
    residual=[]; errors=[]
    for j,w in enumerate(f.transpose(W)[:m]):
        r=f.sub(f.mix(pp,w),f.P[j+1])
        residual.append(avg(r,sign)-sum(n*f.ev(r,u) for n,u in zip(f.n_ref,f.nodes))/nt)
        errors.append(2*f.port_err*f.abscoef(w))
    out=[]
    for i,row in enumerate(W):
        z=f.vnorm2(row[:m])
        out.append((z*(3*Q(N,n0))**2,scene[i]*n0/(3*N),f.port_err*n0/(3*N)))
        for ni,probes in zip(f.n_ref,ref):
            out.append((z*(3*Q(N,nt))**2,probes[i]*ni/(3*N),f.port_err*ni/(3*N)))
    return metrics(mat_bias(residual,errors),out)


@lru_cache(maxsize=16)
def camera(sign,m=4,perfect=False):
    pp,W,offset,lengths,v,ve,vmax,b2=cam.estimator(m)
    residual=[]; errors=[]
    for j,w in enumerate(f.transpose(W)):
        r=f.sub(f.add([offset[j]],f.mix(pp,w)),f.P[j+1])
        residual.append(avg(r,sign))
        errors.append(cam.err*f.abscoef(w))
    gain=Q(1) if perfect else Q(1,2)
    dark=Q(0) if perfect else tap_noise
    out=[]
    for p,z in zip(pp,lengths):
        out.append((z/gain**2,gain*avg(p,sign)+dark,gain*cam.err))
        if not perfect:
            out.append((z/gain**2,dark,Q(0)))
    return metrics(mat_bias(residual,errors),out)


def compare(d,q,budget=N):
    # probability >= .95 by two Chebyshev bounds with failure <= .025 each.
    dlo,dhi,ud,_,db0,db1=d
    qlo,qhi,uq,_,qb0,qb1=q
    bd=sqrt_up(40*ud/budget)
    bq=sqrt_up(40*uq/budget)
    assert min(dlo-bd,qlo-bq)>0
    rlo=dlo/qhi
    rhi=dhi/qlo
    tau2=Q(1,100)
    return dict(
        nD=(dlo/(tau2-db0),dhi/(tau2-db1)),
        nQ=(qlo/(tau2-qb0),qhi/(tau2-qb1)),
        exposure=(rlo*(tau2-qb1)/(tau2-db0),rhi*(tau2-qb0)/(tau2-db1)),
        slope=(rlo,rhi),
        forecast=((dlo-bd)/(qhi+bq),(dhi+bd)/(qlo-bq)))


def pair_ports():
    # centered, tilts OFF. f=2c is global randomization. Dark flux included.
    common = f.eta_ref*f.c_ref+f.dark_ref
    x,y=[f.eta_ref*a+f.dark_ref for a in (f.c_ref**2,f.c_ref/2)]
    nx,ny = pilot*x,pilot*y
    dx,dy=sqrt_up(40*nx),sqrt_up(40*ny)
    assert nx>dx and ny>dy
    return pilot*common,nx,ny,y/x,((ny-dy)/(nx+dx),(ny+dy)/(nx-dx))


def outward(t,places=3):
    """Enclosing integer or decimal pair."""
    scale=10**places
    i=floor(t[0]*scale)
    j=ceil(t[1]*scale)
    def fmt(n):
        if not places:
            return str(n)
        return str(n//scale)+"."+str(n%scale).rjust(places,'0')
    return "["+fmt(i)+", "+fmt(j)+"]"


def correlated():
    pp = f.resp(c=Q(0),f=2*f.c_ref)
    coef = f.describe(pp,False)[4]
    # Refreeze the gains for the second, known noise law.
    W = f.mm(f.W,f.inverse(coef[1:]))
    return pp,[[cam.ratround(z,1000) for z in row] for row in W]


def show():
    print("Pre-data forecasts, 95 percent per ratio, outward enclosures")
    print("nominal local noise, 3/4 T4 tilt times arcsine")
    print("sign degree arm nD nQ exposure_ratio slope_ratio predicted_slope_interval")
    for sign in [1,-1]:
        for m in ([1,2,3,4] if sign==1 else [4]):
            for perf in [True,False]:
                d=camera(sign,m,perf)
                q=mode(sign,m)
                tb=compare(d,q)
                print(sign,m,"ideal" if perf else "matched",
                      *[outward(v,0 if k in ['nD','nQ'] else 4) for k,v in tb.items()])
    print("correlated divided by local, same allocations, re-frozen weights")
    pp,ww=correlated()
    print("weight numerators, denominator 1000",[list(map(int,f.scale(row,1000))) for row in ww])
    for sign in [1,-1]:
        d=mode(sign,4,pp,ww)
        q=mode(sign)
        tb=compare(d,q)
        print(sign,*[outward(v,0 if k in ['nD','nQ'] else 4) for k,v in tb.items()])
    p,x,y,r,bounds=pair_ports()
    print("center single-stage expected counts incl dark",p)
    print("joint local, global, ratio, predicted interval",x,y,r,outward(bounds))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    show()
