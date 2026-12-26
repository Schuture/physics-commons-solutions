"""Boundary charge transport, square-root convolution and time gradients."""
import numpy as np
from scipy.linalg import eigh
from power_checks import dense_sector
from triplet_checks import low

def calc(b,n):
    w,a,aa,_,H=dense_sector(b,n,0)
    a=a.astype(np.int64)
    _,c,cc,_,G=dense_sector(b,n,1)
    e,V=eigh(H.toarray())
    i=np.searchsorted(aa,b*(np.arange(n)%2)@w)
    f=V[:,0]/V[i,0]
    E,W=eigh(G.toarray())
    E-=e[0]
    u=np.zeros((len(c),n))
    for j in range(n):
        ix=np.nonzero(a[:,j]<b)[0]
        dest=np.searchsorted(cc,aa[ix]+w[j])
        u[dest,j]=f[ix]*np.sqrt((b-a[ix,j])*(1+a[ix,j]))
    m=np.searchsorted(cc,aa[i]+w[0])
    B=(W[m,:,None]*(W.T@u))/(b**1.5)
    def R(t):return np.exp(-t*E)@B
    def avg(t):return (-np.expm1(-t*E)/(t*E))@B
    P=R(0)
    assert abs(P[0]-1/b)<1.e-9,(P,a.dtype)
    assert abs(P[2::2]).max()<1.e-9
    d=np.arange(n)
    diff=np.minimum(d,n-d)
    step=diff[1:]-1+diff[1:]%2
    def M(t):
        v=V@(np.exp(-(e-e[0])*t)*V[i])
        r=[]
        for j in range(1,n):
            # site 0 is odd distance away from the other reflected point
            k=diff[j]+1-diff[j]%2
            s=0.
            a0,ak=(f,v) if diff[j]%2 else (v,f)
            for x in np.where((a[:,0]>0)&(a[:,k]<b))[0]:
                y=np.searchsorted(aa,aa[x]-w[0]+w[k])
                l=a[x,0];r1=a[x,k]
                s+=a0[x]*ak[y]*np.sqrt(float(l)*(b-l+1)*(r1+1)*(b-r1))
            r.append(s/b**2)
        return np.array(r)
    linear=0;worst=0;bound=0;gradient=0
    for s in [0,.02,.2,.7,1.,2.,3.,6.,9.]:
        z=R(s)
        assert min(z)>-1.e-10
        # insertion at the positive-time point is reversed on its sublattice
        y=M(s)
        assert max(y)<=1+1.e-9
        assert np.max(z[1:]**2-P[step]*y)<1.e-9,(b,n,s,z[1:],P[step],y)
        for t in [.07,.51,1.,3.]:
            left=np.sqrt(np.maximum(0,R(s+t)))
            right=b*sum(np.sqrt(max(0,z[j])*np.maximum(0,np.roll(R(t),j))) for j in range(0,n,2))
            assert np.max(left-right)<1.e-7
            if s>0:
                worst=max(worst,(left/right).max())
                lin=b*sum(max(0,z[j])*np.maximum(0,np.roll(R(t),j)) for j in range(0,n,2))
                linear=max(linear,(left**2/lin).max())
        if s>0:
            assert b*np.sqrt(np.maximum(0,z[::2])).sum()+1.e-10>=np.exp(-s*E[0]/2)
            v=avg(s)
            g=np.linalg.norm(v-np.roll(v,1))*b*np.sqrt(s)/2
            assert g<1+1.e-9
            gradient=max(gradient,g)
            for l0 in range(1,n//2+1,2):
                rhs=b*(l0+1)*(P[l0]**.25+np.sqrt(2/b)*(l0/s)**.25)+2*b*sum(P[k]**.25 for k in range(l0,n//2+1,2))
                assert rhs+1.e-9>=np.exp(-s*E[0]/2)
            for k in range(2,n//4+1,2):
                eta=sum(P[l]**.25 for l in range(k+1,n//2+1,2))
                rhs=6*b*eta+4*np.sqrt(b)*k*(k/s)**.25
                assert rhs+1.e-9>=np.exp(-s*E[0]/2)
            bound=max(bound,np.max(z[1:]**2/np.maximum(P[step],1.e-10)))
    # exact identification with zero-sector products at transverse distance.
    for t in [0,.14,.9]:
        x=b/2-a
        g=np.sqrt(np.prod(np.array([__import__('math').comb(b,j) for j in range(b+1)])[a],axis=1))
        r=(V.T@(g*x[:,0]))*np.exp(-(e-e[0])*t)
        coord=(r@(V.T@(f[:,None]*x)))/(g@f)
        assert abs(4*(-1.)**d*coord/(b*b)-R(t)).max()<1.e-9
    print("b,n",b,n,"gap,convolution-ratio,mirror-ratio,gradient-ratio",E[0],worst,bound,gradient,"stronger linear ratio",linear)
if __name__=="__main__":
    for b,n in [(1,4),(1,8),(1,10),(2,4),(2,6),(2,8),(3,4),(3,6),(4,4)]:
        calc(b,n)


    for b,n in [(1,4),(1,6),(1,8),(1,10),(1,12),(1,14),(1,16),(1,18),(2,6),(2,8),(2,10),(2,12),(3,8)]:
        E,F,r,i,w=low(b,n,0)
        E1,G,u,j,w=low(b,n,1)
        D=np.zeros(len(G))
        for k in range(0,n,2):
            o=u[:,k]>0
            D[o]+=u[o,k]*F[np.searchsorted(i,j[o]-w[k])]
        print("triplet ratio",b,n,np.min(G/D),np.max(G/D),u[np.argmax(G/D)])
