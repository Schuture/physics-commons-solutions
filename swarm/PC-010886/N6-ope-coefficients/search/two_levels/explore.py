"""Numerical search for low-level N6 bounds without stress-tensor input.
Run in this directory, after sourcing setup.sh from an unpacked .tmp/work.
Use different file names for new trials.
"""
import sys
from few2 import options, run, Few, asbox
from pathlib import Path
import json
import time

frames=[
    (.5095,.526,1.26,1.48),    # 6652
    (.517,.520,1.39,1.427),   # NG2
    (.5055,.540,1.23,1.55),   # Reehorst
    (.5,.5405,1.23,1.55),
    (.509,.532,1.26,1.49),
]
def main(name,L,Jo,frame,bounds,modes,grid=1,pre=False,mixed=False):
    options(True)
    box=asbox(frames[frame])
    certs={}
    t=time.monotonic()
    for mode in modes:
        s=Few(L=L,K=(2,2),Jo=Jo,tensor=0,ward=True,single=mode[0]=='s' and not mixed)
        C=s.generate(box,mode,bounds,pre=pre,grid=grid,verb=1)
        if C:certs[mode]=C
        print(name,L,Jo,frame,mode,'OK' if C else 'failed',round(time.monotonic()-t,2),flush=True)
    q=dict(box=list(map(str,box)),limits=list(map(str,bounds)),order=L,cuts=[2,2],J=Jo,rows=certs)
    Path(name+'.json').write_text(json.dumps(q,separators=(',',':'))+'\n')

if __name__=='__main__':
    import ast
    for command in sys.argv[1:]:
        main(*ast.literal_eval(command))
