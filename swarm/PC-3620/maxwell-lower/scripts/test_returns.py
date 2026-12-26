"""Short-return calculations for TRIAD, with noncommuting frequency shifts.
All 54 fast modes and a zero mode are retained through four scatterings.
"""
import numpy as np
from itertools import product
from test_triad import E,P,Q,G,A,C,L,base3,base7,all_words
from numpy.linalg import norm
def projection(x):
    d=np.sum(x*x,axis=-1)
    return x[...,None,:]*x[...,None]/d[...,None,None]
def slowG(x):
    d=np.sum(x*x,axis=-1)
    return (E-x[...,None,:]*x[...,None])/np.where(d>4,d-1,np.inf)[...,None,None]
def fastG(u,x,t):
    y=u+t*x
    return (t*t*E-y[...,None,:]*y[...,None])/(np.sum(y*y,axis=-1)-t*t)[...,None,None]
def firstQ(u,x):
    return (u[...,None,:]*x[...,None]+x[...,None,:]*u[...,None]
            -2*projection(u)*np.sum(u*x,axis=-1)[...,None,None])/np.sum(u*u,axis=-1)[...,None,None]
def secondS(u,x):
    return (E-x[...,None,:]*x[...,None]+2*firstQ(u,x)*np.sum(u*x,axis=-1)[...,None,None]+
            projection(u)*(np.sum(x*x,axis=-1)-1)[...,None,None])/np.sum(u*u,axis=-1)[...,None,None]
def waveset(d):
    # each ray has a real-valued envelope or i times one
    M=55
    w=np.zeros((M,3),complex)
    w[:-1:2,1]=np.r_[np.ones(3)*A,1j*np.linspace(-.018,.027,6),np.sqrt(base3),np.sqrt(base7)]
    w[1:-1:2,1]=np.conj(w[:-1:2,1])
    w[:-1,0]=np.repeat((.011+.015j)*np.ones(27),2)
    w[:-1,2]=w[:-1,0].conj()
    w[:6,0]=w[:6,2]=0
    w[6:18:2,0]*=1j
    w[6:18:2,2]*=1j
    w[7:18:2,0]*=-1j
    w[7:18:2,2]*=-1j
    w[-1,1]=-2*d*(L[0]+2*L[3])
    return d*w
def run():
    words,v=all_words()
    d=2.e-4
    f=waveset(d)
    n0=np.array([.8,1.2,.2])
    p=np.array([.33,-.82,.2])
    adj=v[:-1:2]
    assert np.all(v[1:-1:2]==-adj)
    # matrix products across one primitive return
    t=.012
    errors=[]
    for degree in [2,3,4]:
        wds=words[degree]
        counts=len(wds)
        u=v[wds].cumsum(axis=1)[:,:-1]
        J=np.array(list(product(range(3),repeat=degree)))
        exact=np.zeros((2*degree+1,3,3),complex)
        approx=exact.copy()
        for inds in J:
            pos=np.cumsum(inds-1)
            # low output
            bpos=pos[-1]+degree
            if norm(p+pos[-1]*n0)>2:continue
            mul=f[wds,inds].prod(axis=1)
            Pmid=p+pos[:-1,None]*n0
            gx=-fastG(u,Pmid,t)
            if degree==2:
                appr=projection(u[:,0])-t*t*secondS(u[:,0],Pmid[0])
                a=gx[:,0]
            elif degree==3:
                a=gx[:,1]@gx[:,0]
                appr=projection(u[:,1])@projection(u[:,0])
                appr+=t*(firstQ(u[:,1],Pmid[1])@projection(u[:,0])+
                         projection(u[:,1])@firstQ(u[:,0],Pmid[0]))
            else:
                a=gx[:,2]@gx[:,1]@gx[:,0]
                appr=projection(u[:,2])@projection(u[:,1])@projection(u[:,0])
            exact[bpos]+=np.einsum('i,ijk->jk',mul,a)
            approx[bpos]+=np.einsum('i,ijk->jk',mul,appr)
        power={2:4,3:2,4:1}[degree]
        err=norm(exact-approx)/d**degree/t**power
        print("variable primitive length, Taylor mismatch/(d^length t^order)",degree,err)
        assert err<1.e6
        errors.append(err)

    # All paths with two consecutive pieces, length <=4, no zero intermediate
    # inside a piece, with one zero cumulative mode and G at the interface.
    def kernel(k,t=0):
        # retain singletons and length two only
        W=np.zeros((5,3,3),complex)
        W[2]=f[-1,1]*E
        for u0,b0 in enumerate(v[:-1]):
            for i,j in product(range(3),repeat=2):
                W[i+j]+=-f[u0,i]*f[u0^1,j]*fastG(b0,k+(i-1)*n0,t)
        return W
    def closed(t):
        W=np.zeros((9,3,3),complex)
        for i,mat in enumerate(kernel(p,t)):
            k=p+(i-2)*n0
            for j,ret in enumerate(kernel(k,t)):
                if norm(k+(j-2)*n0)<=2:W[i+j]-=ret@slowG(k)@mat
        return W
    # check relation to convolution by static return B2
    W=kernel(p)
    assert norm(W-kernel(p+.4*n0))<1.e-13
    assert norm(W-W[::-1].conj().transpose((0,2,1)))<1.e-13
    c=closed(t)
    rel=norm(c-closed(0))/(t*t*d**4)
    print("pair of returns correction /(t² d^4)",rel)
    assert rel<1.e6 and norm(c)>0
def scales():
    for x in [1.e12,1.e16,1.e22]:
        B=np.log(2)+30*np.log(10)+4*x+np.log(np.log(400+x))
        logq=np.log(2)-B
        logs=logq/8-100*np.log(B)
        H=50*np.log(B)
        # d/q^(1/4), computed with cancellation removed
        ratio=4.5*np.log(10)+np.log(np.log(400+x))/4
        assert 0<=ratio<3*np.log(B)
        logd=.25*logq+ratio
        loga=201*np.log(B)+logq/2
        logy=1000*np.log(B)+logq/8
        assert 502*np.log(B)+np.log(1.e4)-3*ratio<1000*np.log(B) and logy<np.log(.0001)
        # ratios to q avoiding catastrophic cancellation
        ratios=[2*ratio-200*np.log(B), 3*ratio-100*np.log(B),
                4*ratio+logs+H,5*ratio+logq/4,
                3*ratio+3*logy-logq/8-50*np.log(B)]
        assert max(ratios)<-200
        print("log B, log d/q^.25, log10 of relative errors",np.log(B),ratio,np.array(ratios)/np.log(10))
        assert 1.e6*np.log(B)<=B/100
        assert 2.e-9*B**4>20*B
        assert 4*np.log(B)*1000<-logq/8
        assert 8*3+10<50
        assert 1.e6*np.sqrt(2)*1.e-15*1.e6<.002
        assert 200*1.e-3<.3
        assert 8*.2>1.
    print("scale checks passed")
if __name__=="__main__":
    run()
    scales()
