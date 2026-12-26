"""Exploratory nearest-edge toy, unrelated to rigorous bounds."""
import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
n=np.arange(-100,100)
s=(-1.)**n
for a,b in [(.4,.32),(.6,.35),(.65,.5),(.9,.34),(.8,.6),(.6,.1),(.7,.4)]+[(v,v) for v in [.17,.26,.35,.5,.8]]:
    print("even/odd links",a,b)
    for t in [.01,.04,.1,.2,.3,.4,.5,-.01,-.04,-.1,-.2,-.3,-.4,-.5]:
        def small(E):
            diag=t*t+s*(E+2*n*t)
            return eigvalsh_tridiagonal(diag,np.where(n[:-1]%2==0,a,b),select='i',select_range=(98,101))
        vals=np.array([small(E) for E in np.linspace(0,4*t,50 if a!=b else 33)])
        print(t, np.round([vals[:,1].min(),vals[:,1].max(),vals[:,2].min(),vals[:,2].max()],4))
