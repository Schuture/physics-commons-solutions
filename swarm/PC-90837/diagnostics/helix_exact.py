"""Exact signed history checks. All arithmetic in the integer ring."""
from itertools import product
from collections import defaultdict
def paths(word,n=4):
    count=defaultdict(int)
    for r in product(range(3),repeat=n):
        if sum(r)!=n:continue
        table={(r,0):1}
        for x in word:
            y=(x+1)%n
            new=defaultdict(int)
            for (u,d),a in table.items():
                new[u,d]+=a*(1-(1-u[x])*(1-u[y]))
                for h in (1,-1):
                    if 0<=u[x]-h<=2 and 0<=u[y]+h<=2:
                        w=list(u);w[x]-=h;w[y]+=h
                        new[tuple(w),d+h]+=a
            table=new
        for (u,d),a in table.items():
            if u==r[1:]+r[:1]:
                assert d%n==0
                count[d//n]+=a
    return dict(count)
def signed(count):
    return sum((1 if j%2==0 else -1)*x for j,x in count.items())
if __name__=='__main__':
    for word in [[0]*4+[2]*5,[0]*5+[2]*5,[2,0,2,0,2,2,0,2,3],[0,0,0,2,2,2,2,2,3]]:
        z=paths(word);print('word',word,'powers',z,'signed',signed(z))
        assert signed(z)<0

