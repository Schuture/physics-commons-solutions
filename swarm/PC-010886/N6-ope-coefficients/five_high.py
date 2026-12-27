"""Complete the high strip for the weakened open spin-two gap (3,5).
Run with no arguments for the main sign code. With --fourier independently
check the same strip by literal Fourier interpolation at higher orders.
See FOURIER.md. Must be a separate Python process.
"""
from fractions import Fraction as F
from math import factorial,gcd
from pathlib import Path
import json,time,argparse

def quick(rows):
    from radial import require
    from paving import inflate,rectangle,cover
    from positive import make_legs,common_bern
    from continuum import even_check
    from targets import verify_alpha
    area=(F(1),F('1.1'),F('.5'),F(3))
    print('PASS closed cover',cover(area,list(map(lambda r:rectangle(r[:4]),rows))),'strips')
    for i,row in enumerate(rows):
        L,K=row[4][:2]
        require(row[4]==[21,30,0,30,0,30],'orders')
        box=rectangle(row[:4])
        cols=inflate(L,row[5])
        verify_alpha(box,'exclude',None,row[4],cols,F(11,2))
        ev,od=make_legs(L,cols)
        stats=[0]*4
        even_check(L,K,ev,common_bern(L,box),True,2,F(5),F(11,2),stats,'spin two')
        print('PASS',i,'all standard signs plus spin two in [5, 11/2], leaves',stats[3],flush=True)

def independent(rows):
    import fourier as f
    import five
    # A separate process, so no order-13 data in any of the caches.
    f.L,f.K=21,30
    f.GRID=range(f.L+1)
    f.ORDERS=[(i-j,j) for i in range(1,f.L+1,2) for j in range(i//2+1)]
    f.EVEN=range(0,f.K,2)
    f.XWIN=F(1),F('1.1')
    def block(ell):
        d=len(list(f.factors(ell)))
        a=2000
        values=[f.solution(x,ell) for x in range(a,a+d+2)]
        pairs=[(n,h) for n in range(0,f.K+1,2) for h in range(ell+n,max(0,ell-n)-1,-2)]
        f.need(all(len(row)==len(pairs) for row in values),'angular sizes')
        P=f.multiply(f.interpolation(d,a),values[:-1])
        f.need(all(sum(z*(a+d+1)**i for i,z in enumerate(col))==factorial(d)*v
                   for col,v in zip(zip(*P),values[-1])),'additional interpolation node')
        common=gcd(*(gcd(*row) for row in P))
        f.need(common>0,'empty block')
        print('PASS angular PDE through level 30, spin',ell,'nodes',d+2,flush=True)
        return common,{key:tuple(z//common for z in c) for key,c in zip(pairs,zip(*P))}
    f.block=block
    boxes=[]
    for i,row in enumerate(rows):
        box,count=five.signs(row)
        boxes.append(box)
        print('PASS',i,'combined leaves',count,flush=True)
    f.need(f.two.BOX[1]<1,'no retained region')
    print('PASS high strip covering',f.cover(boxes))

def main():
    t=time.monotonic()
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fourier',action='store_true')
    arg=p.parse_args()
    rows=json.loads(Path(__file__).with_name('five_high.json').read_text())
    (independent if arg.fourier else quick)(rows)
    print('PASS exclusion of [1,1.1] for the open gap (3,5), seconds',round(time.monotonic()-t,2))
if __name__=='__main__':main()
