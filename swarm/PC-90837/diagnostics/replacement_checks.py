"""Small periodic checks for the maximal-region and entropy estimates."""
import numpy as np
from scipy.ndimage import maximum_filter,uniform_filter
rng=np.random.default_rng(811)
def regions(n=41,d=2):
    t=.22
    cut=.18*t
    z=rng.normal(size=(n,n))*.0005
    # two rare gradient regions, square periodic lattice
    z[3,5]=.62;z[n//2, n//2]=.63
    q=np.stack([np.cos(z),np.sin(z),z*0],-1)
    def gradient(q):
        return [np.linalg.norm(q-np.roll(q,-1,axis=a),axis=-1) for a in [0,1]]
    r=gradient(q)
    f=np.maximum.reduce(r+[np.roll(r[a],1,axis=a) for a in [0,1]])
    U=np.zeros((n,n),dtype=bool)
    for a in range(n//4+1):
        v=uniform_filter(f,size=2*a+1,mode='wrap')>cut
        U|=maximum_filter(v,size=2*a+1,mode='wrap')
    V=maximum_filter(U,size=2*d+1,mode='wrap')
    i,j=np.where(~U)
    take=rng.integers(0,len(i),size=(2,50000))
    pts=np.array([i,j])[:,take]
    ell=np.abs(pts[:,0]-pts[:,1])
    dist=np.minimum(ell,n-ell).max(axis=0)
    chord=np.linalg.norm(q[i[take[0]],j[take[0]]]-q[i[take[1]],j[take[1]]],axis=-1)
    print("marked sites",U.sum(),"expanded",V.sum(),
          "exterior ratios",np.max(chord/np.maximum(1,dist)/cut))
    assert np.all(chord<=10*dist*cut)
    assert all(np.all((j<=t)|V) for j in r)
    qp=q.copy();qp[V]=[1,0,0]
    assert max(x.max() for x in gradient(qp))<t
    e=sum(np.where(x<=t,.5*x*x,.02*t*x)[V].sum() for x in r)
    print("energy per diluted site in threshold units",e*d*d/(V.sum()*t*t))
    assert e*d*d/(V.sum()*t*t)>1e-4
def caps():
    p=8
    r=2
    logH=20
    for j in [0,1,3,5]:
        n=j+1
        # Area of a chordal cap radius t/100 is (t/100)^2/4.
        t=p*np.exp(-logH/2)
        print("log of cap sampling density",n*(-2*np.log(t/100)+np.log(4)))
        assert -2*np.log(t/100)+np.log(4)<2*logH
if __name__=='__main__':
    regions();caps()
