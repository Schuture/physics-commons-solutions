"""Check true-division types on small examples of every site in verify.py's
local dependency tree. This is a diagnostic. It changes no source files."""
import ast,sys,importlib.abc,importlib.util
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from contextlib import redirect_stdout
from io import StringIO

root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'search'))
from proof_tree import modules
files={p.stem:p for p in modules('verify')}
sites={}
counts=Counter()
def checked_division(key,a,b):
    v=a/b
    if not isinstance(v,(Q,Path)):
        raise TypeError((key,type(a),type(b),type(v)))
    counts[key]+=1
    return v

class Watch(ast.NodeTransformer):
    def __init__(self,p):
        self.p=p
    def visit_BinOp(self,node):
        if not isinstance(node.op,ast.Div):
            return self.generic_visit(node)
        key=f'{self.p.name}:{node.lineno}:{node.col_offset}-{node.end_col_offset}'
        sites[key]=ast.unparse(node)
        self.generic_visit(node)
        return ast.copy_location(ast.Call(ast.Name('_audit_div',ast.Load()),
                                          [ast.Constant(key),node.left,node.right],[]),node)
    def visit_Constant(self,node):
        if isinstance(node.value,float):
            raise ValueError('float literal in '+self.p.name)
        return node
    def visit_AugAssign(self,node):
        if isinstance(node.op,ast.Div):
            raise ValueError('unchecked division assignment')
        return self.generic_visit(node)

compiled={}
for name,p in files.items():
    tree=Watch(p).visit(ast.parse(p.read_text()))
    compiled[name]=compile(ast.fix_missing_locations(tree),str(p),'exec')

class Loader(importlib.abc.MetaPathFinder,importlib.abc.Loader):
    def find_spec(self,fullname,path=None,target=None):
        if fullname in files:
            return importlib.util.spec_from_loader(fullname,self)
    def create_module(self,spec):
        return None
    def exec_module(self,module):
        module.__file__=str(files[module.__name__])
        module._audit_div=checked_division
        exec(compiled[module.__name__],module.__dict__)

sys.meta_path.insert(0,Loader())
import verify,atlas,coarse,positive,joint,separable,envelope,smalllegs
jobs=[]
with redirect_stdout(StringIO()):
    g=verify.original(jobs)
    h=verify.no_gap(jobs)
for p in g,h:
    list(envelope.coordinates(p.combination.domain))
coarse.coarse()
positive.common_bern(5,coarse.RECT)
joint.weights(coarse.RECT)
separable.triangular(7)
smalllegs.steps(3,coarse.RECT,[[[1]]*4])
# A mixed continuum example with nonzero odd-state range.
candidate=next(job for job in jobs if job[0]==('base','elo'))
print('PASS mixed row',atlas.run_one(candidate))
for key,expr in sorted(sites.items()):
    print(key,counts[key],expr)
if counts.keys()!=sites.keys():
    raise ValueError(('unreached sites',sites.keys()-counts.keys()))
print('PASS',len(files),'modules,',len(sites),'sites,',sum(counts.values()),
      'executions returned Fraction or Path on these tests')
