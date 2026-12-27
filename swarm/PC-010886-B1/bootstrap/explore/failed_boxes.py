"""Diagnostic only. List failures instead of stopping at the first one.
Does not use the coverage checker to assess a row when any test was bypassed.
"""
import sys
import json
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent))
from check_positive import Q,positive
import polys as P
if not __debug__:raise RuntimeError("assertions required")
row=json.loads((base/'advanced'/'w8_k37.json').read_text())
a,b,k,M,g,L=map(row.__getitem__,('a','b','k','M','gap','L'))
top=2*M+3
p=(Q(a,10**6),Q(b,10**6))
gap=Q(g,3*10**6)
B,_=P.crossing(row)
F={j:P.fixed(B,j) for j in range(0,max(4*M+2,L),2)}
fail=[]
def test(tag,poly,*box):
    try:positive(poly,[*box,p],tag,True)
    except ArithmeticError:fail.append(tag)
test("id",P.identity(B))
for l in range(0,top-1,2):
    test(('block',l),P.block_poly(F,l,M),(gap if not l else l+1,top))
for j in range(0,L,2):
    test(('single',j),P.tail(F[j],k),(0,Q(1,max(top,j+1))))
test(('large',L),P.large(B,k),(0,1),(0,Q(1,L+1)))
print('Rejected candidate. Failures',len(fail),fail)
assert 'id' in fail
