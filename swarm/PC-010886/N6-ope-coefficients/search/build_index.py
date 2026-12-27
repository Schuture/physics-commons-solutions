"""Index every integer functional against the unfiltered saved solver output.
Run on the full unpacked work directory. This script is not part of verification."""
from pathlib import Path
from collections import defaultdict,Counter
import json,sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def encode(o):
    return json.dumps(o,separators=(',',':'))


def row(x):
    return (type(x)==list and len(x)==6 and all(type(v)==str for v in x[:4])
            and type(x[4])==list and len(x[4])==6 and all(type(y)==int for y in x[4])
            and type(x[5])==list and len(x[5])>0)


def iterate(x,path=()):
    if row(x):
        yield x,path
    elif type(x)==list:
        for i,r in enumerate(x):
            if type(r) in (list,dict):
                yield from iterate(r,(*path,i))
    elif type(x)==dict:
        for i,r in x.items():
            if type(r) in (list,dict):
                yield from iterate(r,(*path,i))


def index(src):
    rows=defaultdict(list)
    for p in sorted(src.glob('*.json')):
        if p.name in ('frame1.json','ngframe.json','reduce3.json','outer_all.json'):
            # These are assemblies, prefer the underlying raw outputs.
            continue
        try:
            data=json.loads(p.read_text())
        except json.JSONDecodeError:
            continue
        for v,path in iterate(data):
            rows[encode(v[-1])].append((v[:-1],[p.name,*path]))
    # Three final outer rows were only written to outer_all at search time.
    for v,path in iterate(json.loads((src/'outer_all.json').read_text())):
        key=encode(v[-1])
        if key not in rows:rows[key].append((v[:-1],['outer_all.json',*path]))
    return rows


def priority(origin):
    name=origin[0]
    return ('_pass' in name or '_long' in name or 'sharp' in name,
            len(name),name,str(origin[1:]))


def make_index(src,remove):
    origins=index(src)
    files={}
    used=set()
    tweaks=Counter()
    count=0
    for p in sorted((ROOT/'certificates').glob('*.json')):
        if p.name in remove:continue
        sources=Counter()
        def project(x):
            nonlocal count
            if row(x):
                options=origins[encode(x[5])]
                if not options:raise ValueError((p.name,x[:5],'missing solver row'))
                prefix,ptr=min(options,key=lambda y:(y[0]!=x[:5],priority(y[1])))
                used.add(ptr[0])
                sources[ptr[0]]+=1
                count+=1
                result={'take':ptr}
                if prefix!=x[:5]:
                    result['frame']=x[:5]
                    tweaks[p.name]+=1
                return result
            if isinstance(x,list):return [project(v) for v in x]
            if isinstance(x,dict):return {i:project(v) for i,v in x.items()}
            return x
        files['certificates/'+p.name]=project(json.loads(p.read_text()))
        print(p.name,sum(sources.values()),dict(sources))
    if json.loads((src/'initial.json').read_text())!=json.loads((ROOT/'coarse.json').read_text()):
        raise ValueError('coarse')
    files['coarse.json']={'take':['initial.json']}
    used.add('initial.json')
    # Separate two-level proof uses raw order-eleven arrays directly.
    small=json.loads((ROOT/'level2.json').read_text())
    short={'limits':small['limits'],'box':small['box']}
    for mode,stem in zip(('slo','sup','elo','eup'),
                         ('sm11q1','few2_11_False','sm11r3','full11r1')):
        name=stem+'.json'
        raw=json.loads((src/name).read_text())
        if small[mode]!=raw['rows'][mode] or small['box']!=raw['box']:
            raise ValueError(('two-level row',mode))
        short[mode]={'take':[name,'rows',mode]}
        used.add(name)
    files['level2.json']=short
    for name in ['chart12.json','ngchart12.json']:
        if json.loads((ROOT/name).read_text())!=json.loads((src/name).read_text()):
            raise ValueError(name)
        files[name]={'take':[name]}
        used.add(name)
    print('changed frames',dict(tweaks))
    print('total',len(files),'files',len(used),'sources',count,'rows plus two sets of four small functionals')
    return files


if __name__=='__main__':
    dest=Path(sys.argv[2])
    files=make_index(Path(sys.argv[1]),set(sys.argv[3:]))
    dest.write_text(json.dumps(files,indent=1)+'\n')
