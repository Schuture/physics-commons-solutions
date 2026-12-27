from math import *
from scipy.integrate import quad
import numpy as np
from scipy.optimize import minimize, differential_evolution
def C(x,y):
    a,b=sorted([x,y])
    return 2/(b*(sqrt(b+a)+sqrt(b-a)))
def k(x):return x**-1.5

def W(p,z):
    f=lambda r:r*r*C(r,p)*C(r,z)**3
    a,b=sorted([p,z])
    return sum(quad(f,i,j)[0] for i,j in [(0,a),(a,b),(b,np.inf)])
def vals(x,d=False,plane=False):
    a,b,h,H,b1,b2=x
    c=sqrt(2)
    p,q=1+h,1-H
    A=C(a,1)
    B=C(b,1)/k(b)
    exact=True
    cross=C(a,b)/k(b) if exact else 1
    pp=C(p,p)
    qq=C(q,q)
    pf=C(p,a)
    ql=C(q,b)/k(b)
    gap=cross-(A+B)**2/(2*c)+b1*(pf-b1*pp/2)+b2*(ql-b2*qq/2)
    if gap<=0:return 50-gap
    def E(p,a,w,r,b,h_factor):
        U=W(p,a)*w**3
        V=W(p,p)
        A=C(p,a)*w
        B=C(p,p)
        E1=(A*U)**.5
        E2=b*b*(B*V)**.5
        f=(h_factor*6)**.25
        if d:print(U,V,E1,E2,f)
        return b*f*sqrt(E1+E2/3)
    E_f=E(p,a,1,p,b1,(2*k(2*h) if plane else 6*k(1.63*h)))
    E_l=E(q,b,1/k(b),q,b2,(2*k(2*H) if plane else 12*k(1.154*H)))
    L=((E_f+E_l)/gap)**4
    if d:print(gap,E_f,E_l,L,1/(2*L))
    return log10(L)
if __name__=='__main__':
    for plane in [False,True]:
        x=[.3,4,.08,.08,.55,.55]
        print(vals(x,True,plane))
        r=minimize(lambda x:vals(x,plane=plane),x,bounds=[(.02,.8),(1.01,20),(.005,.4),(.005,.4),(.05,1),(.05,1)])
        print(r.x)
        vals(r.x,True,plane)
