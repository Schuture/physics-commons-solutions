"""Offline check that the saved raw candidate arrays assemble to the certificate.
No solvers or third-party packages are used. Optionally write the assembled files
to a fresh directory with --output NEW_DIRECTORY.
"""
import argparse
from functools import lru_cache
from pathlib import Path
import json,zipfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path)
    p.add_argument('--work',type=Path,help='unpacked work directory, in place of the ZIP')
    p.add_argument('--index',type=Path,default=HERE/'index.json')
    p.add_argument('--archive',type=Path,default=HERE/'search.zip')
    a=p.parse_args()
    plan=json.loads(a.index.read_text())
    if a.output:a.output.mkdir(parents=True)
    if not a.work:archive=zipfile.ZipFile(a.archive)
    @lru_cache(None)
    def raw(file):
        if a.work:return json.loads((a.work/file).read_bytes())
        return json.loads(archive.read('.tmp/work/'+file))
    n=0
    def resolve(x):
        nonlocal n
        if type(x)==dict:
            if 'take' in x:
                name,*path=x['take']
                v=raw(name)
                for j in path:v=v[j]
                n+=1
                if 'frame' in x:
                    if len(v)!=6 or v[4]!=x['frame'][4]:raise ArithmeticError('unexpected order change')
                    v=x['frame']+[v[5]]
                return v
            return {i:resolve(y) for i,y in x.items()}
        if type(x)==list:return [resolve(y) for y in x]
        return x
    for name,tree in plan.items():
        v=resolve(tree)
        if v!=json.loads((ROOT/name).read_text()):raise ArithmeticError(name)
        if a.output:
            f=a.output/name
            f.parent.mkdir(parents=True,exist_ok=True)
            f.write_text(json.dumps(v,separators=(',',':'))+'\n')
    print('PASS',len(plan),'JSON files from',raw.cache_info().currsize,'raw search outputs')
    print('Reassembled',n-7,'rows, both sets of four low-order functionals and both combinations')
    if not a.work:archive.close()


if __name__=='__main__':
    main()
