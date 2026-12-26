"""Band pilot for two oppositely swept one-dimensional weak reflectors.
Classifications by mass inside and outside the local Bragg point are diagnostic.
"""
import numpy as np
from scipy.linalg import eigh
def run(M,K,C,cut=5,derivative=0.,offset=0):
    D=np.pi*M
    T=2*K*D
    n=int(np.ceil(cut*K*M))
    size=2**int(np.ceil(np.log2(10*n)))
    labels=np.arange(-n,n+1)
    x=(np.arange(size)/size-.5)*T
    w=abs(x)/D
    q=4*C*w/np.sqrt(D)*np.cos(x*x/D+offset+derivative*np.log(1+w))
    hats=np.fft.fft(q)/size
    V=hats[(labels[:,None]-labels)%size]
    vmin=np.min(q)
    energies=[]
    interior=[]
    for k in [0.,.25,.5]:
        H=V+np.diag(((labels+k)/(M*K))**2)
        E,Y=eigh(H,subset_by_value=(vmin-.1,1.35))
        y=np.zeros((size,len(E)),complex)
        y[labels%size]=Y
        W=abs(np.fft.ifft(y,axis=0))**2*size
        assert abs(W.sum(axis=0)-1).max()<1.e-10
        energies.append(E)
        interior.append((W*(w[:,None]<np.sqrt(np.maximum(0,E)))).sum(axis=0))
    count=min(map(len,energies))
    data=np.array([z[:count] for z in energies])
    center=data.mean(axis=0)
    loc=np.array([z[:count] for z in interior]).mean(axis=0)
    test=(center>.13)&(center<1.)
    # A perfect grid would have modulus of the fractional moment equal to 1.
    phase=M*center
    other=M*(2*K*np.sqrt(np.maximum(0,center))-center)
    def moment(mask,p):
        return abs(np.mean(np.exp(2j*np.pi*p[mask]))) if mask.any() else np.nan
    inside=test&(loc>.65)
    outside=test&(loc<.35)
    fine=np.sort(phase[test]%1.)
    largest=np.diff(np.r_[fine,fine[0]+1]).max()
    # Add three interval families formed from sampled band edges.
    lo=data.min(axis=0)
    hi=data.max(axis=0)
    lo3=(lo[:,None,None]+lo[None,:,None]+lo[None,None,:]).ravel()
    hi3=(hi[:,None,None]+hi[None,:,None]+hi[None,None,:]).ravel()
    sel=(lo3<1.1)&(hi3>.9)
    ll,rr=lo3[sel],hi3[sel]
    ii=ll.argsort()
    L,R=ll[ii],np.maximum.accumulate(rr[ii])
    gaps=max(0,(L[1:]-R[:-1]).max())*M
    print('M',M,'C',C,'cut',cut,'peak %.4g'%np.max(abs(q)),
          'counts',inside.sum(),outside.sum(),'of',test.sum())
    print('  energy phase moments interior %.4f outer %.4f all %.4f'%(
          moment(inside,phase),moment(outside,phase),moment(test,phase)))
    print('  outer alternate phase moment %.4f largest mod-1 arc %.4g, max 3-sum gap*M %.4g'%(
          moment(outside,other),largest,gaps))
    return center[test]
if __name__=='__main__':
    for C in (.65,1.05):
        for m in (16,32,64,120):
            ref=run(m,1.25,C,5)
            if m==64:
                val=run(m,1.25,C,7)
                if len(val)==len(ref):
                    print('  max change of band centre*M %.4g'%(abs(ref-val).max()*m))
