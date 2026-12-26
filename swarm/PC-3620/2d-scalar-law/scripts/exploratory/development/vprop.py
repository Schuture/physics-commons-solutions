"""Numerical exploration only. Bin maxima from the last witness vector. Used in selecting layers."""
import gzip
from pathlib import Path
import numpy as np
with gzip.open(Path(__file__).resolve().parents[3]/'output/witness.txt.gz','rt') as f:
  for line in f:
    if line.startswith('Tail'):u=int(line.split()[3][2:])
    if line.startswith('Core'):step,m=map(int,line.split()[3].split(','))
    if line.startswith('vector'): vals=np.array(list(map(int,line.split()[1:])))/1e9
t=36
B=292000 if u==0 else ((t+100)*(300000**2)+u*t-1)//(u*t)-u*(3*t+400)//(4*(100+t))
y=[-B]
for j in range(len(vals)):
    y.append(y[-1]+min(m,max(step,step*abs(y[-1])//1000000)))
y=np.array(y)*1.e-6
print(len(y),y[-1])
a,b=y[:-1],y[1:]
for p,q in [(0,.1),(.1,.35),(.35,.5),(.5,.6),(.6,.75),(.75,1.),(1.,1.5),(1.5,2.),(2.,2.5),(2.5,3),(3.,4),(4.,6),(6.,8)]+[(2**p,2**(p+1))for p in range(3,11)]:
  i=(a<q)&(b>p)
  j=(a<-p)&(b>-q)
  print(p,q,'peak',vals[i].max(),(vals*b)[i].max(),vals[j].max(initial=0))
