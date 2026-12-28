#!/usr/bin/env python3
"""Numerical check of (P1), holding geometric mean density fixed."""
from flow import test
from math import exp

# Midpoints rounded as in certified.txt at c/d_m=3.
H, C=1.5549965321013, .222354903/300
print("limits",*(f"{x:.12g}" for x in (-720*C*H/7, -720*C*H/4)))
print("lambda order cut KappaFinalScaled slope_BFT slope_fixed")
for lam in (.4,.2,.1,.05,.025):
    for size in [(8,32,8),(12,64,12),(16,96,16)]:
        a=test(3*exp(lam/2),lam,*size)
        b,j=[x*exp(-lam) for x in a[6:8]]
        print(lam,*size[:2],*(f"{x:.10g}" for x in
            (a[1]/lam**5,(b-300*C)/lam,(j-360*C)/lam)),flush=True)

# Independent unbiased dressing for the scaled endpoint of the zero.
from flow import Mesh, logit, P, expit, np

def endpoint(order,cut):
    x,w,_=Mesh(order,cut).tails(0.,0.)
    n=expit(logit(x,1/3))
    chi=n*expit(-logit(x,1/3))
    K=P(x[:,None]-x)*w
    W=2*x
    r=P(x)
    h=np.ones_like(x)
    for _ in range(150):
        W,r,h=2*x+K@(n*W),P(x)+K@(n*r),1+K@(n*h)
    r0=P(0)+(w*P(x))@(n*r)
    h0=1+(w*P(x))@(n*h)
    M=2+(w*P(x)*2*x/(1+x*x))@(n*W)
    G=(w*r)@(chi*h*abs(W))
    b=G/M
    alpha=.67008643367503
    E=(2/3)*alpha*h0**2*b**3*((w*r*r)@(chi*abs(W)))+.5*alpha*h0*M*b**4*r0
    return -.8*E/M

print("order cut predicted_KappaFinalScaled")
for steps in [(8,32),(12,64),(16,96)]:
    print(*steps,"%.12g"%endpoint(*steps))
