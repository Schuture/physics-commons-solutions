"""Subdivide in x for the high strip, gap 5. Only search, never used by proof."""
from high_five import *
def run():
    i=int(sys.argv[1])
    t0=time.monotonic()
    t.setup(5)
    S=t.system(21,30)
    rows=json.loads((P.parents[1]/'certificates'/'outer.json').read_text())
    a,b,c,d=box=tuple(map(t.F,rows[i][:4]))
    boxes=[(a,(a+b)/2,c,d),((a+b)/2,b,c,d)]
    data=[]
    while boxes:
        v=boxes.pop(0)
        a,b,c,d=v
        r=t.trybox(S,v)
        print(i,*map(float,v),'OK' if r else 'failed',round(time.monotonic()-t0,2),flush=True)
        if r:data.append(r)
        elif b-a>t.F('.0125'):boxes.extend([(a,(a+b)/2,c,d),((a+b)/2,b,c,d)])
        elif d-c>t.F('.15'):boxes.extend([(a,b,c,(c+d)/2),(a,b,(c+d)/2,d)])
        else:print('MISS',i,*map(float,v),flush=True)
        (P/('top_'+str(i)+'.json')).write_text(json.dumps(data,separators=(',',':'))+'\n')
if __name__=='__main__':run()
