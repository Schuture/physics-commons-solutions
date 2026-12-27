"""Cross-check the short proof that has no odd block inputs."""
import json
from fractions import Fraction as F
from pathlib import Path
import test_level2 as diag
import level2
import all_odd as a
from positive import (state_check,make_legs,common_bern,merge,contract,externalize,
                      state_ray,screen_one,bern,check_curve)
from radial import require,state_jets,mul

def check():
    data=json.loads(Path(__file__).with_name('all_odd.json').read_text())
    diag.cases=lambda:[data['elo'],data['eup']]
    diag.compare_taylor()
    L=a.L
    for mode,J,end in (('elo',16,50),('eup',12,3850)):
        cols=data[mode]
        ev,od=make_legs(L,cols)
        stats=[0]*4
        state_check(L,a.BOX,ev,od,(0,1),J,stats)
        V=merge(externalize(contract(state_jets(L)[2],[od[0]]),[common_bern(L,a.BOX)[1]]))
        B=bern(L,F(1,2),None,6)[0]
        n=check_curve(mul(B,state_ray(V,L,0)),screen_one,('other odd',0))
        print('PASS',mode,'alternate state verification',stats[:2],n)
        w=a.polynomials(cols)
        u=list(a.even_grid(w))
        require(u==list(level2.grid(w[:3]+[{},{}])),'low columns')
        require(all(c[-2:]==[0,0] for r in u for c in r),'zero odd')
        q=a.coefficients(u)
        require(len(q)==12,'number of low columns')
        for x,y in ((a.BOX[0],a.BOX[3]),(a.BOX[1],a.BOX[2]),(F('.51815'),F('1.412625'))):
            def state(i,E,j,n):
                h=(x,(x+y)/2,y)[i]
                v=tuple(sum(z[k]*E**p*j**r*h**s for (p,r,s),z in w[i].items()) for k in range(2))
                return level2.mul(v,level2.radius(n))
            def plus(terms):
                return [sum(c*z[i] for c,z in terms) for i in range(2)]
            v=plus([(1,state(i,0,0,0)) for i in range(3)])
            v+=plus([(c,state(i,3,2,0)) for i,c in enumerate((x*x,x*y,y*y))])
            Q=3*y*(2*y-1)*(y+1)
            for i in range(3):
                v+=plus([(Q,state(i,y,0,0)),
                         (Q*y/(3*(2*y-1)),state(i,y+2,0,2)),
                         (Q*4*y/(3*(y+1)),state(i,y+2,2,2))])
            scale=2**L*level2.fact(L+5)**2
            for f,p in zip(v+[0,0],q):
                require(f*scale==a.value([a.value(r,y) for r in p],x),'rational evaluation')
        print('PASS',mode,'direct sums at 3 rational points and zeroing the odd columns')
        try:a.low(w,mode,1532)
        except ArithmeticError as e:print('PASS rejected changed endpoint',mode,repr(e))
        else:raise ArithmeticError('test control unexpectedly valid')
if __name__=='__main__':check()
