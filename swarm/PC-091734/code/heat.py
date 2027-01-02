"""Numerical tests of Appendix F. Gaussian expectations by Gauss-Hermite
quadrature and an independent check of the conditional-score identity."""
import numpy as np
from numpy.linalg import eigh, norm
from numpy.polynomial.hermite_e import hermegauss
from numpy.polynomial.legendre import leggauss

def data(y):
    p=.49+.29*np.cos(.7*y+.15)
    X=np.array([[0,1],[1,0]],dtype=complex)
    Y=np.array([[0,-1j],[1j,0]])
    Z=np.diag([1,-1])
    def term(q,g):
        return q[...,None,None]/2*(np.eye(2)+.37*np.sin(y*g)[...,None,None]*X
                +.44*np.cos(.41*y+.53)[...,None,None]*Y+.27*np.sin(.8*y)[...,None,None]*Z)
    return np.stack((term(p,.6),term(1-p,-.92)),axis=-3)

def conditional(z,v,h,w,s=0.):
    # Before the record, X|z has this Gaussian law. Keep z undisplaced.
    std=np.sqrt(v/(1+v))
    y=z[...,None]/(1+v)+std*h
    op=data(y+s)
    T=np.einsum('j,...jabc->...abc',w,op)
    # Differentiate in the mean direction by the score of that Gaussian.
    U=np.einsum('j,...jabc->...abc',w*h/std,op)
    p=T.trace(axis1=-2,axis2=-1).real
    score=U.trace(axis1=-2,axis2=-1).real/p
    Q=T/p[...,None,None]
    L=U/p[...,None,None]-score[...,None,None]*Q
    return p,Q,L,score

def functional(v,h,w):
    z=h*np.sqrt(1+v)
    p,Q,L,score=conditional(z,v,h,w)
    t,V=eigh(Q)
    B=V.conj().swapaxes(-2,-1)@(L/(1+v))@V
    a,b=t[...,None,:],t[..., :,None]
    div=2/(a+b)
    diff=np.log(a)-np.log(b)
    F=np.divide(diff,a-b,out=div.copy(),where=abs(a-b)>1.e-13)
    J=(abs(B)**2*F).sum((-2,-1))
    I=(abs(B)**2*div).sum((-2,-1))
    ent=-(t*np.log(t)).sum(-1)
    return np.array([np.sum(w[:,None]*p*x) for x in [ent,J,I]])

def run(n):
    h,w=hermegauss(n)
    w=w/np.sqrt(2*np.pi)
    z=np.array([-.81,0.,.63,1.73])
    v=1.43
    _,Q,L,_=conditional(z,v,h,w)
    e=2.e-5
    dif_s=(conditional(z,v,h,w,e)[1]-conditional(z,v,h,w,-e)[1])/(2*e)
    dif_z=(conditional(z+e,v,h,w)[1]-conditional(z-e,v,h,w)[1])/(2*e)
    err_s=np.max(abs(L-dif_s))
    err_z=np.max(abs(L-(1+v)*dif_z))
    H1,H2=functional(1.,h,w)[0],functional(2.,h,w)[0]
    pts,ws=leggauss(16)
    _,J,I=sum(.5*wt*functional(1.5+.5*pt,h,w) for wt,pt in zip(ws,pts))
    print('n',n,'score errors %.4g %.4g'%(err_s,err_z),'2*entropy change %.12g'% (2*(H2-H1)),
          'log metric %.12g SLD %.12g residual %.4g'%(J,I,abs(J-2*(H2-H1))))
    assert max(err_s,err_z)<2.e-9 and I<=J+1.e-13 and abs(J-2*(H2-H1))<1.e-8

if __name__=='__main__':
    for n in (32,64,104):
        run(n)
