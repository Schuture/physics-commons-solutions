"""Consistency checks on the published files. No positivity claims depend on this."""
from pathlib import Path
from fractions import Fraction as F
import csv,json,sys,re,zipfile
from collections import Counter
P=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(P))
from radial import require
from verify import RJOINT,OJOINT,CJOINT,NGRJOINT,NGOJOINT,show
from proof_tree import parse

def check_data():
    data=[p for p in P.glob('*.json')]+list((P/'certificates').glob('*.json'))
    for p in data:parse(p.read_bytes())
    print('PASS',len(data),'proof and top-level JSON files, unique keys and no floating tokens')
    n=0
    for p in P.rglob('*.py'):
        compile(p.read_text(),str(p),'exec')
        n+=1
    print('PASS',n,'Python source files compile')
    with (P/'row_index.tsv').open() as fh:
        tab=list(csv.DictReader(fh,delimiter='\t'))
    require(len(tab)==861 and Counter(r['threshold'] for r in tab)=={'3':507,'5.5':354},'index')
    require({r['file'] for r in tab}=={q.name for q in (P/'certificates').glob('*.json')},'file coverage')
    print('PASS both branches and all',len(tab),'uses in row_index.tsv')
    for name in ('quick-proof.zip','search/search.zip'):
        with zipfile.ZipFile(P/name) as f:
            require(f.testzip() is None,'ZIP error')
            require(len(set(f.namelist()))==len(f.namelist()),'duplicate archive paths')
            require(all(not Path(z).is_absolute() and '..' not in Path(z).parts for z in f.namelist()),'parent path')
            print('PASS',name,len(f.namelist()),'members')

def check_claims():
    result=parse((P/'result.json').read_bytes())
    require(result['verdict']=='proved','reported status')
    docs=[(P/f).read_text() for f in ['NOTES.md','report.md']]
    for name,box,claims,charge in [('chart12',RJOINT,OJOINT,CJOINT),('ngchart12',NGRJOINT,NGOJOINT,())]:
        j=parse((P/(name+'.json')).read_bytes())
        require(tuple(map(F,j['limits']))==box+claims+charge,'table')
        x0,x1,y0,y1=map(show,box)
        t,T,u,U=map(show,claims)
        for doc in docs:
            row=f'[{x0},{x1}] '+r'\times'+f' [{y0},{y1}]$ | $({t},{T})$ | $({u},{U})$'
            require(row in doc,'summary table')
        for path in ('verify.log','polar.log'):
            txt=(P/path).read_text()
            require(f'dimensions in [{x0},{x1}] x [{y0},{y1}]' in txt,'recorded dimensions')
            require(f'{t} < lambda_sse < {T}     {u} < lambda_eee < {U}' in txt,'recorded OPE bounds')
            require('PASS 861 obligations 817 distinct rows' in txt,'replay count')
        require(f'{t} < lambda_sse < {T} and {u} < lambda_eee < {U}' in result['statement'],'result.json')
        print('PASS',name,'limits agree with the main code, statement, both tables and both full logs')
    # Extra checks of same-branch numbers in the two supplementary notes.
    for filename,k,fields in [('polar','POLAR',('gap','nogap')),('relaxed_project','ALL_ODD',('A','B'))]:
        doc=(P/(k+'.md')).read_text()
        j=parse((P/(filename+'.json')).read_bytes())
        for b in fields:
            vals=([x for z in j[b].values() for x in z['interval']] if k=='POLAR' else j[b]['limits'][4:])
            require(all(v in doc for v in vals),'supplementary statement')
        print('PASS',k,'quoted OPE or ratio and squared norm endpoints')

def links():
    n=0
    for p in P.rglob('*.md'):
        for z in re.findall(r'\]\(([^)\n ]+)\)',p.read_text()):
            if z.startswith(('https://','http://','#')):continue
            q=(p.parent/z.split('#')[0]).resolve()
            require(q.is_relative_to(P) and q.is_file(),('local link',p,z))
            n+=1
    print('PASS',n,'relative file links in Markdown')

if __name__=='__main__':
    check_data()
    check_claims()
    links()
