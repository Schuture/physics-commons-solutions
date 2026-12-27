"""Numerical exploration of a single junction in the angular hopping problem.
The finite line has alternating ends, an even length, and a double + at 0,1.
"""
import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
A=.30
kappa=.259
def alternating(n):
 return A*np.where((n-(n>=1))%2==0,1,-1)
def site(n,C):
 t=alternating(n)
 for k,v in C.items(): t[n==k]=v
 return t
def spectrum(C={},M=400,b=None):
 if b is None:b=np.r_[0,np.geomspace(.01,7,100)]
 n=np.arange(-M,M+2)
 t=site(n,C); r=(site(n+1,C)+site(n-1,C))/2
 z=np.array([[eigvalsh_tridiagonal(kappa+d,B*np.ones(len(n)-1),select='i',select_range=(j-1,j)) for B in b] for d,j in [(t,M),(r,M+1)]])
 return z,b
def display(C):
 z,b=spectrum(C)
 print(C)
 for t,v in zip(['TM','TE'],z):
  print("   ",t,"at b=0",v[0],"max lower",v[:,0].max(),"at",b[np.argmax(v[:,0])],"min upper",v[:,1].min(),"at",b[np.argmin(v[:,1])])
if __name__=="__main__":
 for C in [{},{-1:-.9},{-1:-.60,1:0},{-1:-.55,1:-.05},{-1:-.45,1:-.15},{-1:-.4,1:-.20},{-1:-.3,1:-.24},{-1:-.5,1:-.1,0:.34},{-1:-.60,1:0,0:.48,3:.48}]:
  display(C)
