"""Optional application of equation (8) inside the extra-scalar enclosures."""
from fractions import Fraction as F
import json
from pathlib import Path
import verify as v
from radial import require


def read(lower,inner,ratio):
    name='lower' if lower else 'threshold'
    path=Path(__file__).resolve().parent/(name+'-magnitudes.jsonl')
    require(ratio and 0<ratio[0]<ratio[1])
    tasks=[]
    targets={}
    for i,line in enumerate(path.read_text().splitlines(),1):
        r=json.loads(line)
        require(set(r)=={'box','L','K','t','wedge','ope','alpha'})
        # Use the general validation of the ordinary wedge data.
        # The four targets are specific to this choice of scalar gap.
        v.validate({k:x for k,x in r.items() if k!='ope'})
        require(r['box'][0]>v.D//2)
        j,sign,value=r['ope']
        require(type(j) is int and type(sign) is int and type(value) is str)
        require(value==str(F(value)) and F(value)>0)
        require((j,sign) not in targets)
        targets[j,sign]=F(value)
        tasks.append(('magnitude#'+str(i),r))
    require(set(targets)=={(j,s) for j in [0,1] for s in [1,-1]})
    for j,t in enumerate([F('1.05185373'),F('1.53244304')]):
        require(targets[j,1]<t<targets[j,-1])
    v.magnitude_cover(tasks,inner,ratio,targets)
    return tasks,targets
