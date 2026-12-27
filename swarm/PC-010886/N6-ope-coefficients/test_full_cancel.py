"""Check the high-spin norm estimate against explicit low levels and long numerical sums."""
from full_cancel import *
from test_blocks import evaluated
from audit_pde import block,dec
from decimal import Decimal as Real

def check():
    cases=[(16,F(27,4)),(20,F(1)),(24,F(0))]
    total=0
    for l,w in cases:
        C=angular_bound(l)
        B=evaluated(F(l+1),l,l+8)
        for n in range(0,l+9,2):
            u=[(j,e) for (k,j),e in B.items() if k==n]
            require(min(j for j,e in u)>=max(0,l-n),'lower spin')
            v=sum(e**2/(2*j+1) for j,e in u)
            h=sum(abs(e) for j,e in u)
            require(v<=(C*2**n)**2 and h*h<=(l+n+1)**2*v,'norm')
            total+=1
    print('PASS exact angular estimates',total,flush=True)
    row=json.loads((Path(__file__).resolve().parent/'diagnostics'/'rejected47.json').read_text())[3]
    x,y=F(row[0]),F(row[2])
    a,b,c,z=row[5]
    L=row[4][0]
    unit=max(abs(a) for v in row[5] for a in v)
    cols=[[dec(F(u,unit)) for u in v] for v in row[5]]
    for l,w in cases:
        terms=[(a,x,F(1)),(c,(x+y)/2,w),(b,y,w*w)]
        lo,hi=signed(terms,L,l,72,unit)
        e=remainder(L,terms,l,72)/unit
        p,q,r,_=block(L,cols,dec(x),dec(y),l+1,l,104)
        v=p+q*dec(w)+r*dec(w)**2
        require(dec(lo-e)<v<dec(hi+e) and v<0,'sample')
        require(max(abs(v-dec(lo)),abs(v-dec(hi)))<Real('1e-13')*abs(v),'finite convergence')
        print('PASS numerical level-104 sum, spin',l,v,flush=True)
if __name__=='__main__':check()
