"""Numerical search for the final multipliers in relaxed_project.json."""
from pathlib import Path
import sys,io,contextlib,json
path=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(path))
import relaxed_project as extra
from unittest.mock import patch
from project12 import project

def main():
    with patch.object(extra.r,'supplement',lambda *a:None),contextlib.redirect_stdout(io.StringIO()):
        cases,jobs=extra.plan()
    docs={}
    for key,(b,rows) in cases.items():
        print('case',key,'inputs',*rows)
        grids={k:extra.grid(b,row) for k,row in rows.items()}
        limits,doc=project(b,digits=(7,6,7,6),data=grids)
        doc['limits']=list(map(extra.show,limits))
        docs[key]=doc
        print('used',*extra.prove(b,rows,doc)[1],flush=True)
    f=path/'relaxed_project.json'
    if sys.argv[1:]==['--write']:f.write_text(json.dumps(docs,indent=2)+'\n')
    if f.exists():
        if docs!=json.loads(f.read_text()):raise ArithmeticError('different result')
        print('PASS both sets of joint multipliers match the certificate')
if __name__=='__main__':main()
