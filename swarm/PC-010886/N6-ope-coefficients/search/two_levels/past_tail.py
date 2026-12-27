"""Numerical comparisons of different finite levels at the quoted dimensions."""
from obsolete import *
X=F('.518148806');Y=F('1.41262528')
def one(r):
    L=r[4][0]
    scale=max(abs(x) for v in r[5] for x in v)
    cols=[[D(v)/scale for v in t] for t in r[5]]
    for j,odd,Q in [(0,True,['1','2.5','2.75']), (0,False,['1','2.5']),(2,False,['3','4'])]:
        for q in Q:
            a=[block(L,cols,dec(X),dec(Y),F(q),j,k,odd)[3 if odd else 2] for k in [16,28,52]]
            print('odd' if odd else 'epsilon',j,q,*[format(h,'.11E') for h in a],flush=True)
if __name__=='__main__':
    for mode,r in read('base_e.json').items():
        print(mode)
        one(r)
