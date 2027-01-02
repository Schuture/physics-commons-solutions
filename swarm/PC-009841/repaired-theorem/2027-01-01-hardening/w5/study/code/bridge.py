"""Diagnose the independent-reference heavy tails in sector.py.
Q = independent Haar and mean mask, P = true circuit and conditioned mask.
If w=dP/dQ, E_Q[w f(w) 1_{w<=M}] + E_P[f(w) 1_{w>M}] = E_P f(w).
Replay the first two fixed-size original seed sets then draw fresh cohorts.
"""
from math import exp
import sector

def design():
    for k,index,n in ((4,3,2500),(8,8,3600)):
        yield n,(400,k,16,index)
    for k,n in ((4,50000),(8,7200)):
        yield n,(400,k,16,-1)

def sample(params,seed):
    m,k,n,index=params
    if index>=0:
        seed=[seed[0],sum((i+1)*ord(c) for i,c in enumerate('sector')),index,seed[3]]
    row=sector.sample((m,k,n),seed)
    p=exp(m*row['direct'])
    q=row['w']
    obs=dict(goal=row['goal'],mass=q,ref=row['weighted'],direct=row['direct'],
             max_ref=q,max_true=p,reciprocal=1/p,square=q*q)
    for M in (10,100,1000,10000,100000):
        left=float(q<=M)
        right=float(p>M)
        suffix='_'+str(M)
        x=dict(rare=float(q>M),tail=right,below=left*q,tailw=(1-left)*q,
               norm=left*q+right,ll=left*row['weighted']+right*row['direct'])
        for s in x: obs[s+suffix]=x[s]
    return obs
