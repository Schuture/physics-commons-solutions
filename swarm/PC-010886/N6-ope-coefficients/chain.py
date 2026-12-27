"""Print a compact map of the logical steps, with links to the data.
This is a reader aid. Use verify.py to check every sign and containment.
"""
from contextlib import redirect_stdout
from functools import wraps
from io import StringIO
from unittest.mock import patch
import verify
from verify import Proof,show
from radial import require


def display(x):
    try:return show(x)
    except ArithmeticError:return str(x)


def intervals(limits,closed=False):
    l,r=('[' ,']') if closed else ('(',')')
    return ' × '.join(l+display(a)+', '+display(b)+r for a,b in zip(limits[::2],limits[1::2]))


def files(name):
    def cert(s):
        return '['+s.removesuffix('.json')+'](certificates/'+s+')'
    if name=='base':
        return cert('base_s.json')+' and '+cert('base_e.json')
    return cert(name)


def describe(modes):
    order=['exclude','discard','slo','sup','elo','eup','box','affine','clo','cup','cbox']
    require(set(modes)<=set(order),'step type')
    return ' '.join(key for key in order if key in modes)


class Outline(Proof):
    def __init__(self,jobs,box,threshold):
        super().__init__(jobs,box,threshold)
        self.initial=box
        self.trace=[]
        self.nested=False


def record(method):
    @wraps(method)
    def wrapper(self,*args,**kw):
        if self.nested:return method(self,*args,**kw)
        start=len(self.jobs)
        prev=(self.box,self.bounds,self.stress_limits)
        self.nested=True
        try:answer=method(self,*args,**kw)
        finally:self.nested=False
        after=(self.box,self.bounds,self.stress_limits)
        new=self.jobs[start:]
        if method==Proof.need_scalar:
            self.trace.append(('Top edge',0,'','cover','An even scalar occurs in σ × σ'))
            return answer
        name=args[0]
        require(new and all(label[0]==name for label,job in new),'step attribution')
        orders=', '.join(map(str,sorted(set(row[4][0] for _,(row,*_) in new))))
        tests=describe(set(mode for _,(_,mode,*_) in new))
        conclusion=[]
        for j,q in enumerate(['(x, y)','(t, u)','c']):
            if after[j]!=prev[j]:conclusion.append(q+' ∈ '+intervals(after[j],not j))
        if not conclusion:
            require(method==Proof.planes,'unexpected step without change')
            conclusion.append(str(len(new))+' affine '+('inequality' if len(new)==1 else 'inequalities'))
        self.trace.append((files(name),len(new),orders,tests,' and '.join(conclusion)))
        return answer
    return wrapper


for name in ('shrink','ope','refine','charge','need_scalar','planes','dimensions'):
    setattr(Outline,name,record(getattr(Proof,name)))


def section(title,proof,stop):
    count=stop-proof.start
    require(sum(r[1] for r in proof.trace)==count,'count')
    print('## '+title+'\n')
    print('**Computer-assisted (certified).** Start with (x, y) ∈ '+intervals(proof.initial,True)+
          ' as the range to check, including endpoints. There are '+str(count)+' row uses.\n')
    print('| Step | File | Uses | Orders | Tests | Conclusion |')
    print('|---|---|---:|---|---|---|')
    for j,row in enumerate(proof.trace,1):
        print('|',j,'|',' | '.join(map(str,row)),'|')
    c=proof.combination
    s='(x, y) ∈ '+intervals(proof.box,True)+' and (t, u) ∈ '+intervals(proof.bounds)
    if proof.stress_limits:s+=', c ∈ '+intervals(proof.stress_limits)
    print('|',len(proof.trace)+1,'| ['+c.name+']('+c.name+') | 0 | | joint |',s,'|\n')
    print('The last step reuses '+str(len(c.names))+' earlier rows to prove '+str(c.axis_count)+
          ' strict coordinate bounds'+(' and '+str(len(c.bounds)-c.axis_count)+
          ' additional affine bounds' if len(c.bounds)>c.axis_count else '')+'.\n')


def main():
    jobs=[]
    with patch.object(verify,'Proof',Outline),redirect_stdout(StringIO()):
        first=verify.original(jobs)
        k=len(jobs)
        second=verify.no_gap(jobs)
        verify.one_channel_transition(jobs)
    print('# Certificate map\n')
    print("""**Computer-assisted (certified).** This is the logical order in [verify.py](verify.py).
Each conclusion is conditional on the branch assumptions and all earlier tests in the branch.
Use [NOTES.md](NOTES.md) for the proof, [row_index.tsv](row_index.tsv) for the arguments
of each test and [verify.log](verify.log) for the full verification. Regenerate this table
with `python3 -B -S chain.py`. Generating the table checks the stage descriptions and covers only.

Here x and y denote the dimensions of σ and ε, t and u denote λσσε and λεεε
with t positive, and c denotes c_T/c_B. The upper starting endpoint 3 in y is for
the top-edge test. Until that test the dimension cuts refer to an appearing ε if one exists.
The single-correlator tests on the top edge separately rule out its absence.
The OPE and central charge intervals are open. Only changed intervals are shown.
Row uses count repeated obligations before removing duplicates.

| Tests | Function |
|---|---|
| exclude | Exclude dimension rectangles without OPE bounds |
| discard | Exclude dimension rectangles using the previous interval for t |
| slo, sup | Prove a lower or upper bound on t |
| elo, eup | Use the new t interval to prove a lower or upper bound on u |
| box | Exclude the preceding OPE box over a dimension tile or an unwanted strip of the OPE box |
| clo, cup | Prove a lower or upper bound on c |
| affine | Prove an affine inequality on the dimensions and OPE coefficients |
| joint | Combine necessary inequalities using the same values of the unknowns |

The separate four [coarse rows](coarse.json) apply on the first branch after
`outer` and the existence argument. They give (t, u) ∈ (0.97, 1.19) × (0.5, 2.4).
The longer proof does not require those estimates.
""")
    section('With the N1 stress tensor and gap',first,k)
    section('Without stress-tensor input',second,len(jobs))


if __name__=='__main__':main()
