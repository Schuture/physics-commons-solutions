"""Darboux synthesis and separate forward-scattering readout."""
import ctypes as ct
from pathlib import Path
import numpy as np

lib = ct.CDLL(str(Path(__file__).with_name('libfield.so').resolve()))
di,dd = ct.c_int,ct.c_double
cvec = np.ctypeslib.ndpointer(np.complex128,flags='C_CONTIGUOUS')
rvec = np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
lib.field.argtypes=[di,cvec,cvec,rvec,dd,di,rvec,dd,di,cvec,rvec]
lib.field.restype=di

def field(z,zet,y,t,x,cutoff=43,prec=-1,stats=False):
    x,z,zet,y=[np.ascontiguousarray(v,dtype=d) for v,d in zip([x,z,zet,y],['d','D','D','d'])]
    assert z.ndim==x.ndim==1 and len(x)>0 and z.shape==zet.shape==y.shape
    out=np.empty(len(x),complex)
    info=np.zeros(3)
    err=lib.field(len(z),z,zet,y,t,len(x),x,cutoff,prec,out,info)
    if err or not np.all(np.isfinite(out)): raise ValueError(('synthesis error',err,info))
    if stats:return out,info
    return out

lib.scatter.argtypes=[di,cvec,dd,di,cvec,cvec]
lib.scatter.restype=None

def loga(q,dx,probes):
    """Log-modulus plus i times wrapped phase, for complex spectral probes."""
    q=np.ascontiguousarray(q,dtype='D')
    probes=np.ascontiguousarray(probes,dtype='D')
    assert len(q)%2==1 and q.ndim==1
    out=np.empty(probes.shape,'D')
    lib.scatter(len(q),q,dx,probes.size,probes,out)
    if not np.all(np.isfinite(out)):raise ArithmeticError('scattering under/overflow')
    return out

def probe_grid(centers,nang=32,radii=(.20,.29),alpha=.318309886):
    return np.asarray(centers)[:,None,None]+np.asarray(radii)[None,:,None]*np.exp((2j*np.pi/nang)*(np.arange(nang)+alpha))

def circles(q,dx,probes):
    """Jensen differences, one entry per center and consecutive pair of radii."""
    z=loga(q,dx,probes)
    r=abs(probes[:,:,0]-np.mean(probes,axis=-1))
    return np.diff(np.mean(z.real,axis=-1),axis=1)/np.diff(np.log(r),axis=1)

def taper(q,dx,width):
    if width<=0:return q
    ns=int(np.ceil(width/dx))
    assert 2*ns<=len(q)
    win=np.sin(.5*np.pi*np.arange(ns)*dx/width)**2
    q=q.copy()
    q[:ns]*=win
    q[-ns:]*=win[::-1]
    return q

def read(q,dx,bins,probes,width=0.):
    """Report density per actual rectangular length and mean intensity.
    The optional taper is for scattering only. No fit or renormalization."""
    vals=[]
    for a,b in bins:
        f=q[a:b+1]
        mass=np.trapezoid(abs(f)**2)/(b-a)
        c=circles(taper(f,dx,width),dx,probes)/((b-a)*dx)
        vals.append(np.r_[c[:,-1],mass,c[:,0]] if c.shape[1]>1 else np.r_[c[:,0],mass])
    return np.array(vals)
