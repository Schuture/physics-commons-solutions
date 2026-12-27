"""Trial exchange-dimension grid points from earlier functionals.
An extra convenience for search; never called by verify.py.
"""
from fractions import Fraction
from flint import arb as A,arb_mat as Mat
import numpy as np
from pathlib import Path
import json
import oracle


def inverse(T,row):
    values=[]
    n=T.n
    for k,H in enumerate(T.block):
        b=Mat(n,1,[A(x)/(A(10)**42) for x in row['alpha'][n*k:n*(k+1)]])
        v=H.solve(b)
        values.extend([float(x) for x in v.entries()])
    return np.array(values)


def roots(T,row):
    vec=inverse(T,row)
    a,b,c,d=row['box']
    s=(a+b)/2.e9
    e=(c+d)/2.e9
    _,_,values,t=T.frame(s,e)
    out=[]
    for k,H in enumerate(values):
        _,_,xs=oracle.minima(T,k,H@vec,H,float('inf'),refine=7)
        points={l:[] for l in T.ell[k]}
        for l,z,y in xs:
            if z>1.e-6 and z<T.K-(l+1 if l else 3)-1.e-5:
                points[l].append(float(round(z,8)))
        out.append([sorted(set(x)) for x in points.values()])
    return out


def compile(T,rows,sep=.001):
    out=[[[] for l in ells] for ells in T.ell]
    for row in rows:
        hs=roots(T,row)
        for k,w in enumerate(hs):
            for i,u in enumerate(w):
                for z in u:
                    if all(abs(z-x)>sep for x in out[k][i]):
                        out[k][i].append(z)
                out[k][i].sort()
    return out


def read(file):
    return json.loads((Path(__file__).parent/'grids'/(file+'.json')).read_text())


def save(T,rows,name,sep=.001):
    out=compile(T,rows,sep)
    f=Path(__file__).parent/'grids'
    f.mkdir(exist_ok=True)
    (f/(name+'.json')).write_text(json.dumps(out,separators=(',',':'))+'\n')
    print(name,[sum(map(len,w)) for w in out])
    return out
