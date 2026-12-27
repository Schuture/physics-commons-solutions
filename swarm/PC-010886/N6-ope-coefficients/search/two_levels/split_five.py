"""Split the remaining tiles at L=13, spin-two threshold 5."""
import try_five as t
import sys,json,time
from pathlib import Path
P=Path(__file__).resolve().parent
def go(S,i,box,depth=0):
    a,b,c,d=box
    j=0 if depth%2==0 else 2
    mid=sum(box[j:j+2])/2
    rows=[]
    for k in (j+1,j):
        v=box[:k]+(mid,)+box[k+1:]
        r=t.trybox(S,v)
        print(i,depth,*map(float,v),'OK' if r else 'failed',round(time.monotonic()-start,2),flush=True)
        if r:rows.append(r)
        elif depth<3:rows+=go(S,i,v,depth+1)
    return rows
if __name__=='__main__':
    start=time.monotonic()
    proc=int(sys.argv[1])
    rows=json.loads((P.parents[1]/'certificates'/'outer.json').read_text())
    done=json.loads((P/'five_1.json').read_text())
    S=t.setup(5)
    ids=[i for i in range(len(rows)) if str(i) not in done]
    ids.sort(key=lambda i:t.F(rows[i][0]))
    result={}
    for i in ids[proc::4]:
        if '--through-one' in sys.argv and t.F(rows[i][0])>=1:continue
        result[str(i)]=go(S,i,tuple(map(t.F,rows[i][:4])))
        Path('five_2_'+str(proc)+'.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
