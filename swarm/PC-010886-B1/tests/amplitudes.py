"""Fixed-ratio and inverse checks on oscillating model normalizations."""
from math import log,sqrt,sin,exp
import numpy as np
def main():
    Y=1.54; E=3-Y; p=1.05
    def g(t):return t**(-p)*exp(-.5*sin(log(log(t+3))))
    def v(t):return t**Y*exp(.83*sin(log(log(t+3))))
    def inverse(t):
        a,b=0,1
        while v(b)*t<1:a,b=b,2*b
        while a+1<b:
            c=(a+b)//2
            if v(c)*t<1:a=c
            else:b=c
        assert t*v(b)>=1 and t*v(b-1)<1
        return b
    for z in [8,16,32,64,100]:
        t=exp(-z)
        R=inverse(t)
        M=inverse(2*t)
        assert t*v(R)<=1+4./R+5.e-15
        f=(M/R)
        m=sqrt(g(M)/g(R))
        chi=f**3*m*m
        print('log(1/t) %d doubled-temperature ratios xi %.8g m %.8g chi %.8g'%(z,f,m,chi))
    for a in (.25,.52,.91):
        u=np.array([a,0.,0.]);y=u/a**2
        assert abs(a**(-2*E)*np.linalg.norm(u-y)**(-2*E)-(1-a*a)**(-2*E))<1.e-12
    # Exponential rate from fixed-width slabs.
    for y in (1.03,1.9,3.0):
        aa=np.array([y,y+.2,y+2.2])
        b=np.array([.51,.29,.20])
        h=lambda x:np.sum(np.exp(-aa*x)*b)
        for size in (4,8,16,24,48,96):
            lo=-log(h(size))/size
            assert y-1.e-14<=lo<=y+log(2)/size
        print('input scaled mass %.8g upper from n=96 %.8g'%(y,lo))
if __name__=='__main__':main()
