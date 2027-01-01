"""Further public bibliographic checks. Coverage is limited to records returned.
Use python3 -B submission/search_more.py in the run root. No credentials needed.
"""
from pathlib import Path
from urllib.parse import urlencode
import hashlib,json,subprocess as sp
d=Path('.tmp/search');d.mkdir(exist_ok=True,parents=True)
def get(key,url):
    print('query',url,flush=True)
    f=d/key
    if not f.is_file():
        proc=sp.run(['curl','--max-time','40','--retry','1','-fsSL',url,'-o',str(f)+'.part'])
        if proc.returncode:
            print('query unavailable');return {}
        Path(str(f)+'.part').rename(f)
    print('sha256',hashlib.sha256(f.read_bytes()).hexdigest())
    return json.loads(f.read_text())
for kw in ('omnigenous','omnigenity','omnigeneity','quasisymmetry'):
    q={'search':kw,'filter':'from_publication_date:2026-09-01,to_publication_date:2026-12-28',
       'select':'id,publication_date,doi,title','sort':'publication_date:desc','per_page':100}
    j=get('oa-'+kw+'.json','https://api.openalex.org/works?'+urlencode(q))
    print('OpenAlex results',j.get('meta',{}).get('count'))
    for t in j.get('results',[]):
        print(t['publication_date'],t['doi'] or t['id'],t.get('title'))
for kw in ('omnigenous','omnigenity','omnigeneity','quasisymmetry'):
    q={'query.title':kw,'filter':'from-pub-date:2026-09-01,until-pub-date:2026-12-28',
       'select':'DOI,title,issued','sort':'published','order':'desc','rows':100}
    j=get('cr-'+kw+'.json','https://api.crossref.org/works?'+urlencode(q))
    print('Crossref results',j.get('message',{}).get('total-results'))
    for t in j.get('message',{}).get('items',[]):
        print(t.get('issued',{}).get('date-parts'),t['DOI'],t.get('title'))
for k in ('25502019','25574459','25586394'):
    j=get('dc-'+k+'.json','https://api.datacite.org/dois/10.5281/zenodo.'+k)
    if 'data' in j:
        a=j['data']['attributes']
        print(a['dates'],a['titles'][0]['title'])
