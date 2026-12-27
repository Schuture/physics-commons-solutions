"""Typeset outward window bounds from a successful batched replay.

This is for producing the table, after the verifier has done the proof.
"""
from fractions import Fraction as F
from decimal import Decimal
from pathlib import Path
from windows import read,v,require,expected
import argparse

def dec(x):
    a=F(x)
    t=Decimal(a.numerator)/Decimal(a.denominator)
    require(F(t)==a)
    return format(t,'f')

def parse(log):
    rows=read()
    seen={}
    for line in log.splitlines():
        if not line.startswith('PASS window#'):continue
        _,name,c,l,a,b,label,sign,w,grp,n,mode=line.split()
        i=int(name.split('#')[1])
        require(1<=i<=len(rows) and i not in seen)
        row=rows[i-1]
        require([c,int(l),a,b]==row['window'])
        require(label=='squared-weight' and grp=='groups' and int(n)==expected(row))
        require(mode==row.get('mode','open') and sign==('<=' if mode in ('cap','orth') else '>='))
        require(F(w)>0)
        seen[i]=(mode,c,int(l),F(a),F(b),F(w),row['L'])
    require(len(seen)==len(rows) and ('WINDOWS VERIFIED '+str(len(rows))) in log.splitlines())
    return seen

def check_stress(data):
    # Any row supported within this initial interval suffices.
    totals=[w for m,c,j,a,b,w,L in data.values() if m=='initial' and c=='even'
             and j==2 and a==3 and b<=F('3.01')]
    require(totals and max(totals)>=F('2.388'))
    upper=[w for m,c,j,a,b,w,L in data.values() if m=='orth' and c=='even'
            and j==2 and a<=3 and b>=F('3.01')]
    require(upper and min(upper)<=F('.00014')<F('.03')*F('.0047'))
    s,e=F(v.INNER[1],v.D),F(v.INNER[3],v.D)
    require(s<F('.518152') and e<F('1.412646'))
    require(F('.518152')**2+F('1.412646')**2<F('.9481')*F('2.388'))
    require(F('2.388')-(F('.518152')**2+F('1.412646')**2)/F('.95')>F('.0047'))

def blocks(data):
    for section in ('even','odd','initial','cap','orth'):
        def group(k):
            m,c,*r=data[k]
            return c if m=='open' else m
        ids=sorted((i for i in data if group(i)==section),key=lambda k:data[k][1:5])
        if section=='initial':yield '### Weight near the spin-2 unitarity bound'
        if section=='orth':yield '### Component perpendicular to the Ward direction'
        if section=='cap':yield '### Upper bounds on closed intervals'
        for start in range(0,len(ids),16):
            x=[r'$$',r'\begin{array}{rcrcrc}',
               r'\text{Row} & \mathbb Z_2 & \ell & \Delta & L & \text{Bound} \\ \hline']
            for i in ids[start:start+16]:
                m,c,l,a,b,w,L=data[i]
                left='(' if m=='open' else '['
                right=']' if m in ('cap','orth') else ')'
                charge='+' if c=='even' else '-'
                interval=left+dec(a)+','+dec(b)+right
                estimate=(r'S_{\perp}\le ' if m=='orth' else r'S\le ' if m=='cap' else r'S\ge ')+dec(w)
                x.append(' & '.join(map(str,[i,charge,l,interval,L,estimate]))+r' \\')
            yield '\n'.join(x+[r'\end{array}',r'$$'])

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('log',type=Path)
    args=ap.parse_args()
    data=parse(args.log.read_text())
    check_stress(data)
    print('\n\n'.join(blocks(data)))

if __name__=='__main__':main()
