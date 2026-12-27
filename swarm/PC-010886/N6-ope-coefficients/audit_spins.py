"""Check challenging finite spinning sums at points via Fourier intervals.
This is a diagnostic. The full-box, full-spectrum verifier is verify.py.
"""
from audit_exact import F, jet, dot, add, scale, times
from itertools import product
from contextlib import redirect_stdout
from pathlib import Path
from multiprocessing import get_context
from radial import require
import io,json,argparse,time


def even(row,x,y,ell):
    L,K=row[4][:2]
    A,B,C,_=row[5]
    def channel(v,h):
        return dot(v,jet(L,h,F(ell+1),ell,K,F(0)))
    return channel(A,x),channel(B,y),channel(C,(x+y)/2)


def odd(row,x,y,ell):
    L,_,K,_,H,_=row[4]
    K=min(K,H+5-ell+int(ell in (32,33)))
    require(H==50 and K+ell+2>=H,'cut')
    A,B,C,Z=row[5]
    D=F(ell+1)+F(1,10**5)
    v=[(-1)**(n+1)*C[k] for k,(n,j) in
       enumerate((n,j) for n in range(L+1) for j in range(n//2+1))]
    def term(p,rev):
        return dot(p,jet(L,(x+y)/2,D,ell,K,y-x,rev))
    return add(term(v,False),term(Z,True))


def rejected():
    from test_cancel import cases
    row=json.loads((Path(__file__).parent/'diagnostics/rejected47.json').read_text())[3]
    m=max(abs(p) for v in row[5] for p in v)
    x,y=map(F,row[:4:2])
    for l,r,a,b in cases:
        P,Q,T=even(row,x,y,l)
        u,v=add(P,scale(r*r,Q),scale(r,T))
        require(m*F(a)<u<=v<m*F(b)<0,('negative control',l))
        print('PASS independently negative at spin',l,'between',a,b,flush=True)


def check(task):
    parity,ell,rows=task
    n=0
    t=time.monotonic()
    for label,row in rows:
        a,b,c,d=map(F,row[:4])
        for x,y in product((a,b),(c,d)):
            if parity=='even':
                (p,_),(q,_),(l,r)=even(row,x,y,ell)
                require(min(p,q)>0 and 4*p*q>max(l*l,r*r),('matrix',ell,label,x,y))
            else:
                u,v=odd(row,x,y,ell)
                require(0<u<=v,('odd',ell,label,x,y))
            n+=1
    return parity,ell,n,round(time.monotonic()-t,2)


def main():
    from verify import original,no_gap
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=3)
    w=p.parse_args().workers
    require(1<=w<=8,'worker count')
    with redirect_stdout(io.StringIO()):
        jobs=[]
        original(jobs)
        no_gap(jobs)
    rows=[(label,row) for label,(row,*_) in jobs if row[4][0]==47]
    require(rows and all(row[4][:5]==[47,52,52,50,50] for _,row in rows),'order 47')
    print('Point checks on',len(rows),'rows',[label for label,row in rows],flush=True)
    tasks=[(p,l,rows) for p,spins in [('odd',[14,11,32,33,36]),('even',[16,20,24])] for l in spins]
    t=time.monotonic()
    rejected()
    with get_context('fork').Pool(w) as pool:
        for p,l,n,seconds in pool.imap(check,tasks):
            print('PASS',p,'spin',l,'point tests',n,'seconds',seconds,flush=True)
    print('PASS',4*len(tasks)*len(rows),'positive corner tests, seconds',round(time.monotonic()-t,2))


if __name__=='__main__':main()
