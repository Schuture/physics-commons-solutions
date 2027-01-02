#!/usr/bin/env python3
"""Check exact tiling and margins from the leaf files alone. No tree traversal,
floating-point parsing, integration code, or FLINT is used in this audit.
The independent sign check for the recorded values is a rerun of verify.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
import argparse
import re

def require(test, detail):
    if not test:
        raise ValueError(detail)

@lru_cache(100000)
def dyadic(token):
    m = re.fullmatch(r'(-?)0x([0-9a-f]+)(?:\.([0-9a-f]+))?p([+-]\d+)', token)
    require(m, f"not a hexadecimal dyadic {token}")
    frac = m[3] or ''
    return F(int(m[1] + m[2] + frac, 16)) * F(2)**(int(m[4])-4*len(frac))

def domain(g):
    # The targets are written as a few large boxes, independently of
    # any of the initial grids, mesh parameters or splitting rules.
    unit = (0,1)
    if g == 3:
        return [(unit,(0,F(1,64)),(0,F(1,32)))]
    if g == 0:
        return [(unit,(F(1,64),1),unit),
                (unit,(0,F(1,64)),(0,F(63,64)))]
    if g == 1:
        return [(unit,(F(1,64),1),unit)]
    if g == 2:
        return [(unit,(F(1,2**68),F(1,64)),unit)]
    raise ValueError("unknown target")

def contribute(corners, box, sign):
    for ix,iy,iz in product((0,1), repeat=3):
        key = (box[0][ix],box[1][iy],box[2][iz])
        corners[key] += sign*(-1)**(ix+iy+iz)
        if not corners[key]:
            del corners[key]
    return sign*(box[0][1]-box[0][0])*(box[1][1]-box[1][0])*(box[2][1]-box[2][0])

def initial_side(g,i,x):
    # Recover the size of the containing root separately, just to audit
    # reported depths. The signed-corner coverage test needs no root data.
    if g==3:
        return F(1,[32,128,64][i])
    if (g<2 and i==1) or (g==2 and i==0):
        if x<F(1,64):
            return F(1,64)
        if x<F(1,16):
            return F(3,64)
    if g==2 and i==1:
        require(x>0, 'positive ratio band')
        return F(2)**(x.numerator.bit_length()-x.denominator.bit_length())
    return F(1,16)

def check_depth(g,box,depth):
    total=0
    for i,(lo,hi) in enumerate(box):
        scale=initial_side(g,i,lo)
        if g==0 and i==2 and box[1][0]<F(1,64) and lo>=F(15,16):
            scale=F(3,64)
        ratio=scale/(hi-lo)
        u=ratio.numerator
        require(ratio.denominator==1 and not u & (u-1),'non-binary split')
        total+=u.bit_length()-1
    require(total==depth, 'inconsistent reported depth')

def audit(g, path, report=True, legacy=False):
    net, methods = Counter(), Counter()
    volume, deepest, panels = F(0), 0, 0
    top = [-10**100,-10**100]
    count = 0
    arg = ['', '']
    with path.open(encoding='ascii') as src:
        for n,line in enumerate(src, 1):
            fields=line.split()
            require(len(fields)==13, f"{path}:{n} row length")
            tag, depth, method, length, factor = fields[:5]
            require(int(tag)==g and 0<=int(depth)<=22 and 0<int(length)<=8000
                    and dyadic(factor)>0, f"{path}:{n} parameters")
            require(method=='C' if g==3 else re.fullmatch('[FDS]R?U?[TJ]?',method),
                    f"{path}:{n} mode {method}")
            box=[tuple(map(dyadic,fields[i:i+2])) for i in (5,7,9)]
            require(all(0<=low<high<=1 for low,high in box),f"{path}:{n} invalid box")
            if not legacy:
                check_depth(g,box,int(depth))
            l,r=map(dyadic,fields[11:13])
            require(l<0 and r<0 and (g==3 or l==r),f"{path}:{n} nonnegative or mismatched upper")
            if legacy:
                if g==3:
                    require(l<-F(35,1000) and r<-F(25,1000), f"{path}:{n} archived partials")
                else:
                    require(l<-F(1,2**[21,20,81][g]),f"{path}:{n} archived sign")
            elif g==3:
                require(l<=-F(5,128) and r<=-F(103,4096), f"{path}:{n} corner margin")
            elif g==2:
                require(l<=-box[1][0]/1024, f"{path}:{n} relative margin")
            else:
                require(l<=-F(1,2**17), f"{path}:{n} absolute margin")
            for j,value in enumerate((l,r)):
                if value>top[j]:
                    top[j]=value
                    arg[j]=f"line {n}, {fields[11+j]}, {method}, " + " ".join(
                        f"[{a},{b}]" for a,b in box)
            volume += contribute(net,box,1)
            deepest=max(deepest,int(depth))
            panels+=int(length)
            methods[method]+=1
            count+=1
    covered=volume
    for b in domain(g):
        volume+=contribute(net,b,-1)
    if net:
        key=next(iter(net))
        raise ValueError(f"group {g} unmatched signed corner {key} multiplicity {net[key]}")
    require(count and volume==0,f"group {g} volume")
    if report:
        print(f"group {g}  boxes {count}  deepest {deepest}  panels {panels}  volume {covered}")
        print("  unmatched corners 0, all upper endpoints strictly negative")
        print("  modes", " ".join(f"{k}={methods[k]}" for k in sorted(methods)))
        for j in range(2 if g==3 else 1):
            print(f"  worst {arg[j]}")
    return count,panels,deepest,top

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('directory',type=Path,nargs='?',default=Path(__file__).parent/'outputs')
    parser.add_argument('--prefix',default='group')
    parser.add_argument('--groups',nargs='+',type=int,default=[0,1,2,3])
    opts=parser.parse_args()
    results={}
    for g in opts.groups:
        results[g]=audit(g,opts.directory/f"{opts.prefix}{g}.tsv")
    if set(results)==set(range(4)):
        require(1-F(63,64)**2==F(127,4096)<F(1,32),"spin overlap")
        require(domain(2)[0][1][1]==domain(1)[0][1][0]==F(1,64),"band overlap")
        require(domain(2)[0][1][0]<=F(1,2**60),"analytic overlap")
        print("charts agree at H=K=1, corner reaches 1/32 > 127/4096, analytic overlap through 2^-60")
        print("ordinary boxes",sum(results[g][0] for g in (0,1,2)))
        print("accepted panels including corner",sum(r[1] for r in results.values()))
    print("PASS")

if __name__ == '__main__':
    main()
