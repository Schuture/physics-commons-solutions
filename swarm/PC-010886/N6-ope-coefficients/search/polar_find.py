"""Search for polar inequalities in the cone of low polynomials already in the final calculation."""
from aggregate12 import *
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import polar
def solve(B,rows):
    P=np.array(list(rows.values()),dtype=float)/e.SCALE
    A=-np.r_[P,np.ones((1,P.shape[1]))].T
    obj=np.r_[np.zeros(len(rows)),1.]
    out={}
    for kind in ('ratio','norm2'):
        limits=[];ww=[]
        for sign in (-1,1):
            r=F('1.45689') if kind=='ratio' else None
            for it in range(4 if r else 1):
                V=[sign*a for a in polar.controls(B,r)]
                z=min(V);scale=max(V)-z
                T=np.array([float((w-z)/scale) for w in V])
                sol=linprog(obj,A_ub=A,b_ub=-T,bounds=[(0,None)]*len(rows)+[(None,None)],method='highs',
                    options={'threads':1,'dual_feasibility_tolerance':1.e-9,'primal_feasibility_tolerance':1.e-9})
                assert sol.success
                u=float(z)+float(scale)*sol.x[-1]
                w={k:int(round(e.DEN*float(scale)*v)) for k,v in zip(rows,sol.x) if round(e.DEN*float(scale)*v)>0}
                if r:r=F(str(float(r)+sign*u/1.05185))
            d=10**11
            m=math.ceil((sign*float(r) if r else u)*d)
            for i in range(10):
                limit=F(sign*(m+i),d)
                try:polar.certify(B,kind,limit,sign,w,rows)
                except ArithmeticError:continue
                break
            else:raise ValueError(kind,sign,m)
            ww.append(w);limits.append(show(limit))
            print(kind,'sign',sign,'endpoint',show(limit),'rows',*w,flush=True)
        out[kind]=dict(interval=limits,weights=ww)
    return out
def main():
    with redirect_stdout(io.StringIO()):
        a=original([]);b=no_gap([])
    q={}
    for key,plan in [('gap',a),('nogap',b)]:
        c=plan.combination
        g=gather(c.domain,c.names)
        assert set(g)==c.names
        q[key]=solve(c.domain,g)
    target=Path(__file__).resolve().parents[1]/'polar.json'
    if sys.argv[1:]==['--write']:target.write_text(json.dumps(q,indent=2)+'\n')
    assert q==json.loads(target.read_text())
    polar.convert(q)
    print('PASS identical polar coefficients')
if __name__=='__main__':main()
