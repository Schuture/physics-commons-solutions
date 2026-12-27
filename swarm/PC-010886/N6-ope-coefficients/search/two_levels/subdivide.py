"""Check a search output on a regular tiling and print first failure."""
from inspect_trial import *
def test(name,n):
    a=json.loads(Path(name+'.json').read_text())
    x0,x1,y0,y1=map(F,a['box'])
    X=[x0+(x1-x0)*i/n for i in range(n+1)]
    Y=[y0+(y1-y0)*i/n for i in range(n+1)]
    for mode,v in a['rows'].items():
        if mode.startswith('s'):continue
        try:
            for i in range(n):
                for j in range(n):
                    box=(X[i],X[i+1],Y[j],Y[j+1])
                    q=check(box,tuple(map(F,a['limits'])),a['order'],a['J'],a['H'][0],*a['cuts'],mode,v)
        except Reject as r:print(mode,'reject',name,i,j,repr(r),flush=True)
        else:print(name,mode,'PASS',n*n,'tiles',flush=True)
if __name__=='__main__':
    for name in sys.argv[2:]:test(name,int(sys.argv[1]))
