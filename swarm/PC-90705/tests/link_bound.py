"""Exact integer certificate for the singlet bound used in Appendix Z."""
from functools import lru_cache

@lru_cache(None)
def match(n):
    if n==0:
        return [()]
    return [(j,)+tuple(x+1 for x in a)+(0,)+tuple(x+j+1 for x in b)
            for j in range(1,n,2) for a in match(j-1) for b in match(n-1-j)]

def check():
    n=10
    w=(10,35,65,90,100,90,65,35,10)
    v=match(n)
    assert len(v)==len(set(v))==42
    # T is the integer matrix for 3 sum w_j P_j with input the row.
    T=[]
    for a in v:
        row=[0]*len(v)
        for j,b in enumerate(w):
            d=list(a)
            k=j+1
            if a[j]==k:
                c=3
            else:
                d[a[j]]=a[k]
                d[a[k]]=a[j]
                d[j]=k
                d[k]=j
                c=1
            row[v.index(tuple(d))]+=b*c
        T.append(row)
    def step(x):
        return [sum(a*b for a,b in zip(row,x)) for row in T]
    z=[1]*len(v)
    for _ in range(60):
        z=step(z)
    left=step(z)
    margins=[61*3*sum(w)*a-100*b for a,b in zip(z,left)]
    assert min(z)>0 and min(margins)>0
    print('n',n,'weights',w,'patterns',len(v))
    print('min v',min(z))
    print('min (61*3*sum(w)*v-100*T*v)',min(margins))
    print('CERTIFIED rational bound 61/100')
    print('PASS')
if __name__=='__main__':check()

