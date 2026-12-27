"""Independent review of the logic displayed in CHAIN.md and row_index.tsv.

This does not test block signs or the final joint polynomial combinations.
It verifies the intermediate geometric implications and the interface to
the joint step, taking each row's specified sign conclusion as a premise.
Only Python standard library imports, no imports from the proof.
"""
import csv, json, re
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache

root=Path(__file__).resolve().parents[1]

def check(test, detail):
    if not test:
        raise ValueError(detail)

def box(values):
    q=tuple(map(Q,values))
    check(len(q)%2==0 and all(l<r for l,r in zip(q[::2],q[1::2])),q)
    return q

def inside(a,b):
    return len(a)==len(b) and all(l<=x<y<=r for x,y,l,r in zip(a[::2],a[1::2],b[::2],b[1::2]))

def cover(domain,pieces):
    # Recursively slice into closed elementary cells along each coordinate.
    # Every complete cell must lie in some one member. No point sampling.
    if not pieces:
        raise ValueError(('hole',domain))
    if not domain:
        return 1
    a,b=domain[:2]
    cuts=sorted({a,b}|{z for p in pieces for z in p[:2] if a<z<b})
    return sum(cover(domain[2:],[p[2:] for p in pieces if p[0]<=l and r<=p[1]])
               for l,r in zip(cuts,cuts[1:]))

@lru_cache(maxsize=None)
def get(name):
    return json.loads((root/'certificates'/name).read_text())

def entry(row,threshold,files):
    name,k=row['file'],row['key']
    check(row['threshold']==threshold and name in files,(threshold,name,files))
    data=get(name)
    r=data[int(k)] if isinstance(data,list) else data[k]
    if name=='base_s.json':
        r=r[1]
    rect=box(row[f] for f in ('x0','x1','y0','y1'))
    pars=[int(row[f]) for f in ('L','Ke','Ko','He','Ho','J')]
    check(rect==box(r[:4]) and pars==r[4],(name,k,'row mismatch'))
    return row['test'],rect,tuple(map(Q,row['test arguments'].split())),pars[2]

def branch(rows,source,threshold,start):
    initial=box(['.5',start,'.5','3'])
    xy=initial
    tu=charge=()
    top=[]
    checked={}
    scalar=False
    cells=used=steps=0
    for s in source.splitlines():
        if not re.match(r'^\| \d+ \|',s):
            continue
        step,file,n,orders,tests,claim=map(str.strip,s.strip('|').split('|'))
        steps+=1
        check(int(step)==steps,step)
        files=re.findall(r'certificates/([A-Za-z0-9_]+\.json)',file)
        step_rows=[next(rows) for _ in range(int(n))]
        group=[entry(row,threshold,files) for row in step_rows]
        for row,(_,domain,_,ko) in zip(step_rows,group):
            tag=Path(row['file']).stem+'_'+row['key']
            check(tag not in checked,tag)
            checked[tag]=(domain,ko)
        used+=len(group)
        labels=[e[0] for e in group]
        nums=re.findall(r'\d+(?:\.\d+)?',claim) if '∈' in claim else []
        if tests=='cover':
            cells+=cover(initial[:2],top)
            scalar=True
            continue
        if tests=='joint':
            chart=json.loads((root/('chart12.json' if threshold=='5.5' else 'ngchart12.json')).read_text())
            check(xy+tu+charge==box(chart['domain']),'input to joint')
            check(box(nums)==box(chart['limits']),'outputs of joint')
            check(inside(box(nums),xy+tu+charge),'joint subset')
            changed={str(j) for j,(a,b) in enumerate(zip(xy+tu+charge,box(nums))) if a!=b}
            check(changed==set(chart['weights']),'joint changed axes')
            combos=list(chart['weights'].values())+chart.get('band_weights',[])
            check(len(combos)==len(changed)+2*len(chart.get('bands',[])),'bands')
            names=set()
            for combo in combos:
                check(combo,'empty combination')
                for tag,m in combo.items():
                    check(type(m) is int and m>0 and tag in checked,tag)
                    rect,ko=checked[tag]
                    check(ko>0 and inside(xy,rect),('joint parent domain',tag))
                    names.add(tag)
            print('PASS',len(names),'earlier mixed rows for',len(combos),'joint directions')
            break
        check(set(labels)==set(tests.split()),(step,labels))
        if labels==['slo','sup','elo','eup']:
            check(scalar and claim.startswith('(t, u)'),step)
            tu=box(nums)
            check(len(tu)==4 and tu[0]>0 and tu[2]>0,tu)
            for _,r,v,_ in group:
                check(inside(xy,r) and v==tu,(step,r,v))
        elif labels==['clo','cup']:
            charge=box(nums)
            check(threshold=='5.5' and len(charge)==2 and charge[0]>0,step)
            for _,r,v,_ in group:
                check(inside(xy,r) and v==tu+charge,(step,r,v))
        elif set(labels)=={'affine'}:
            new=list(xy)
            for _,r,v,_ in group:
                check(inside(xy,r) and v[:8]==xy+tu and len(v)==13,step)
                if nums:
                    a=v[8:12]
                    check(sum(map(abs,a))==1 and 1 in map(abs,a) and a[2:]==(0,0),a)
                    i=0 if a[0] else 1
                    new[2*i+int(a[i]>0)]=v[12]/a[i]
            if nums:
                check(claim.startswith('(x, y)') and inside(new,xy) and tuple(new)==box(nums),step)
                xy=tuple(new)
        elif claim.startswith('(t, u)'):
            # Cover each closed strip separately, including the claimed
            # new endpoint to check strictness. Leave unchanged ends alone.
            check(set(labels)=={'box'} and inside(box(nums),tu),step)
            pieces=[r+box(v) for _,r,v,_ in group]
            for i,(a,b) in enumerate(zip(tu,box(nums))):
                if a!=b:
                    strip=list(tu)
                    strip[i^1]=b
                    cells+=cover(xy+box(strip),pieces)
            tu=box(nums)
        else:
            new=box(nums)
            check(claim.startswith('(x, y)') and inside(new,xy),step)
            pieces=[new]
            for test,r,v,ko in group:
                if test=='exclude':
                    check(not v,step)
                    if r[3]==3 and ko==0:
                        top.append(r[:2])
                else:
                    check(scalar and test in ('discard','box') and v==tu and len(v)==4,step)
                pieces.append(r)
            cells+=cover(xy,pieces)
            xy=new
    else:
        raise ValueError('missing final joint step')
    print('PASS threshold',threshold,'steps',steps,'rows',used,'top-edge rows',len(top),
          'closed cells',cells,'including strict OPE cuts and joint input agreement')
    return used

def main():
    # A closed seam is covered, a slit of width 10^(-60) must fail.
    check(cover((0,2),[(0,1),(1,2)])==2,'seam')
    try:
        cover((0,2),[(0,1),(1+Q(1,10**60),2)])
    except ValueError as exc:
        check(exc.args[0][0]=='hole','unexpected rejection')
    else:
        raise ValueError('missed a slit')
    print('PASS seam and negative control with a rational gap of width 10^-60')
    first,second=(root/'CHAIN.md').read_text().split('## Without stress-tensor input')
    # Claim a smaller rectangle than a step supplies, and move an OPE
    # lower bound inward. Both altered claims must be rejected at that step.
    for old,new in [('0.5095','0.50951'),('1.05182199','1.05182200')]:
        changed=first.replace(old,new,1)
        check(changed!=first,old)
        with (root/'row_index.tsv').open() as f:
            try:
                branch(csv.DictReader(f,delimiter='\t'),changed,'5.5','1.1')
            except ValueError as exc:
                check(exc.args[0][0]=='hole','unexpected rejection '+str(exc))
            else:
                raise ValueError('missed altered cutoff '+new)
        print('PASS detected uncovered strip when changing',old,'to',new)
    with (root/'row_index.tsv').open() as f:
        rows=csv.DictReader(f,delimiter='\t')
        n=branch(rows,first,'5.5','1.1')+branch(rows,second,'3','.58')
        check(n==861 and next(rows,None) is None,'inventory')
    print('PASS map audit conditioned on the sign tests and the final joint projections')

if __name__=='__main__':
    main()
