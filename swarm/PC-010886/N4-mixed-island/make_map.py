#!/usr/bin/env python3
"""Make the optional self-contained coverage map from the submitted files.
The proof does not read either this file or its output.
"""
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
import json
import verify as v

HERE=Path(__file__).resolve().parent


def decimal(x):
    y=F(x)
    a=Decimal(y.numerator)/Decimal(y.denominator)
    if F(a)==y:return format(a,'f')
    return str(y)


def arc(r):
    if 'wedge' not in r:return None
    a,b,c,d=map(F,r['wedge'])
    if (a,b,c)==(0,-1,1):return [None,decimal(d)]
    if (a,c,d)==(1,0,1):return [decimal(b),None]
    if a==c==1 and b<d:return [decimal(b),decimal(d)]
    raise ValueError('map requires slope intervals')


def witnesses(available,inside=False):
    """Find the smallest sufficient maximum L within these records.
    Among ties give one irredundant set, preferring a single unrestricted row.
    """
    def test(seq):
        return v.covers_angle([r for name,r in seq],v.RATIO if inside else None)
    active=[]
    for name,r in sorted(available,key=lambda p:(p[1]['L'],'wedge' in p[1],p[0])):
        active.append((name,r))
        if test(active):break
    else:return []
    if 'wedge' not in active[-1][1]:return [active[-1][0]]
    for i in range(len(active)-1,-1,-1):
        rest=active[:i]+active[i+1:]
        if test(rest):active=rest
    return [name for name,r in active]


def records():
    items=v.readfiles(v.FILES)
    v.frame_coverage([r for name,r in items],v.OUTER,v.INNER)
    tiles={name:dict(L=r['L'],K=r['K'],arc=arc(r),box=r['box'],
                     ends=[decimal(x) for x in r['ends']] if 'ends' in r else None)
           for name,r in items}
    orders=sorted({r['L'] for name,r in items})
    a,b,c,d=v.OUTER
    cells=[]
    def inside(B,x,y,z,w):
        return B[0]<=x and y<=B[1] and B[2]<=z and w<=B[3]
    for s,S in v.intervals(a,b,[x for _,r in items for x in r['box'][:2]]+list(v.INNER[:2])+list(v.PLAIN[:2])):
        strip=[(k,r) for k,r in items if r['box'][0]<=s and S<=r['box'][1]]
        for e,E in v.intervals(c,d,[x for _,r in strip for x in r['box'][2:]]+list(v.INNER[2:])+list(v.PLAIN[2:])):
            rows=[(k,r) for k,r in strip if r['box'][2]<=e and E<=r['box'][3]]
            plain=min(((r['L'],k) for k,r in rows if 'wedge' not in r),default=(0,None))[1]
            ids=witnesses(rows)
            op=inside(v.INNER,s,S,e,E)
            if not (ids or op):raise ValueError('gap in scanned frame',s,S,e,E)
            if not (plain or inside(v.PLAIN,s,S,e,E)):raise ValueError('gap in plain frame')
            ratios=witnesses(rows,True) if op and not ids else []
            if not ids and not ratios:raise ValueError('gap in ratio scan')
            cells.append([s,S,e,E,plain,ids,ratios])
    return dict(orders=orders,tiles=tiles,cells=cells,limits=v.OUTER,plain=v.PLAIN,
                inner=v.INNER,ratio=list(map(decimal,v.RATIO)),unit=v.D,reference=[518148806,1412625280],
                early=list(map(decimal,v.EARLY_A)),mid=list(map(decimal,v.MID_A)))


def joint_bounds(path):
    """Use only recomputable display data, verifying the cube and projection."""
    import sys
    sys.path.insert(0,str(HERE/'projection'))
    from eliminate import eliminate,compare
    from enclose import inputs
    from hull import magnitudes,points,polygon,area,physical
    from flint import fmpq as Q
    x=json.loads(path.read_text())
    region,limits,bc=inputs(False)
    if x['box']!=[list(map(str,t)) for t in limits]:
        raise ValueError('regenerate the projection for the submitted box')
    rows=list(map(tuple,x['constraints']))
    cuts=rows[8:]
    if cuts[-2:]!=list(map(tuple,magnitudes(limits,bc))):
        raise ValueError('inconsistent a,b bounds')
    p=polygon([physical(limits,t) for t in points(cuts)])
    vec,_,source=compare(cuts,limits,p)
    fraction=area(p)/((limits[0][1]-limits[0][0])*(limits[1][1]-limits[1][0]))
    if source!=rows or [list(map(str,t)) for t in vec]!=x['polygon'] or str(fraction)!=x['relative_area']:
        raise ValueError('inconsistent projected polygon')
    # Remove u. The remaining inequalities are linear in the centered
    # s, e and ratio. The viewer clips their 2D slices at a chosen ratio.
    strip=eliminate(dict.fromkeys(source,()))
    r=F('1.53244304')/F('1.05185373')
    u=2*(r-v.RATIO[0])/(v.RATIO[1]-v.RATIO[0])-1
    if not -1<u<1:raise ValueError('reference ratio outside')
    from corollaries import FINE_A,FINE_B,from_polygon,check
    check(*from_polygon(x))
    return dict(planes=[[float(F(t,max(map(abs,d)))) for t in d] for d in source],
                u=list(map(float,limits[3])),a=list(map(float,FINE_A)),b=list(map(float,FINE_B)),
                edges=[[float(q*v.D) for q in t] for t in vec],
                strip=[[float(F(t,max(map(abs,d)))) for t in d] for d in strip],
                percent=float(fraction)*100,r0=float(u),count=len(cuts)-2)


def main():
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--polygon',type=Path,default=HERE/'projection'/'polygon.json')
    p.add_argument('--out',type=Path,default=HERE/'coverage.html')
    args=p.parse_args()
    data=records()
    if args.polygon.is_file():
        data['projection']=joint_bounds(args.polygon)
        print('Projection',len(data['projection']['edges']),'edges,',
              len(data['projection']['strip']),'inequalities after eliminating u')
    template=(HERE/'map_template.html').read_text()
    if template.count('__MAP_DATA__')!=1:raise ValueError('template')
    raw=json.dumps(data,separators=(',',':'),ensure_ascii=True).replace('<','\\u003c')
    out=args.out
    out.write_text(template.replace('__MAP_DATA__',raw))
    print('Wrote',out.name,len(data['tiles']),'functionals',len(data['cells']),'display cells')
    print('Orders',*data['orders'])
    print('Scanned enclosure',data['inner'],'ratio',*data['ratio'])


if __name__=='__main__':main()
