"""Generate integer trial functions for the polar certificate.
Only their residual in verify.py matters. This is NOT field data.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from shells import np,Z4,A,TF,BASE,COEF,bump,quadrature,rho,time
from scipy.interpolate import CubicSpline
import gzip,argparse

SCALE=10**11
def fit(nr,nt,n,degree,path):
    start=time.perf_counter()
    z,w,s,K,bar=quadrature(nr,nt)
    a=np.asarray([abs(z-Z4[s])/A]).reshape(4,nr,nt)[:,:,0]
    u0=.5+4*z.real*TF
    coeff=[]
    for sign in [1,-1]:
        beta,alpha=bar@BASE,sign*(bar@COEF)
        u=u0.copy()
        for j in range(300):
            new=u0-K@rho(u,s,sign)+beta*bump(u,2.75,2.25)
            new+=alpha*(bump(u,.75,.25)-.5*(bump(u-1.5,.75,.25)+bump(u+1.5,.75,.25)))
            err=np.max(abs(new-u))
            u=.95*new+.05*u
            if err<5e-13:break
        assert err<5e-13
        print('sign',sign,'iteration',j,'residual',err,'elapsed',time.perf_counter()-start,flush=True)
        for i,v in enumerate(u.reshape(4,nr,nt)):
            knots=np.linspace(0,.4,n+1)+.6*(i%2)
            interp=CubicSpline(a[i],v,axis=0)(knots)
            if i%2==0:interp[0]=interp[0].mean()
            for values in [interp,rho(interp,i,sign)]:
                raw=np.fft.rfft(values,axis=1)[:,:degree+1]*(2/nt)
                raw[:,0]*=.5
                if i%2==0:raw[0,1:]=0
                coeff.append(np.rint(SCALE*np.stack([raw.real,raw.imag],axis=-1)).astype(np.int64))
    with gzip.GzipFile(filename=str(path),mode='wb',mtime=0) as f:
        f.write(f'{n} {degree} {SCALE}\n'.encode())
        np.savetxt(f,np.array(coeff).reshape(-1,2*(degree+1)),fmt='%d')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--nr',type=int,default=22);ap.add_argument('--nt',type=int,default=160)
    ap.add_argument('--m',type=int,default=64);ap.add_argument('--n',type=int,default=192)
    ap.add_argument('--out',type=Path,default=Path(__file__).with_name('trial.gz'))
    args=ap.parse_args();assert 2*args.m<args.nt
    fit(args.nr,args.nt,args.n,args.m,args.out)
