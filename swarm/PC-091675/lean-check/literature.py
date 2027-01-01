"""Recheck the bounded priority search. Uses curl, pdftotext and a scratch directory.
The PDF word counts are mechanical checks, not semantic exclusions. Search results
and even PDF bytes may change. Versions read are identified in logs/literature.log.
"""
from pathlib import Path
from urllib.parse import urlencode
import hashlib, json, re, subprocess as sp, sys, unicodedata
import xml.etree.ElementTree as ET
d=Path(sys.argv[1] if len(sys.argv)>1 else '.tmp/literature')
d.mkdir(parents=True,exist_ok=True)
def get(key,url):
    f=d/key
    if not f.is_file():
        print('get',url)
        sp.run(['curl','-fLsS','--max-time','120','--retry','2',url,'-o',str(f)+'.part'],check=True)
        Path(str(f)+'.part').rename(f)
    return f
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def joined(s):
    s=unicodedata.normalize('NFKC',s).lower()
    return re.sub('[^a-z]','',s)
def compact(s):return ' '.join(s.split())
ids="""2612.38852v1 2612.23286v1 2612.27180v1 2612.28015v1 2612.28230v1 2612.26303v1
2609.26742v3 2609.09517v1 2608.20042v1 2211.13367v2 2208.02391v5 1912.06468v1
1112.5725v1 1410.5618v2 1909.08919v1 2305.08026v3 2612.03976v2 2610.28466v1 2611.10786v1 2612.20126v1""".split()
for id in ids:
    k=id.split('v')[0]
    f=get(k+'.pdf','https://arxiv.org/pdf/'+id)
    s=sp.check_output(['pdftotext','-layout',str(f),'-'],text=True)
    assert id in s[:10000],id
    pages=[joined(p) for p in s.split('\f') if p.strip()]
    print('\n',id,'pdf sha256',digest(f),'pages',len(pages))
    for word in ('omnigen','omnige','radialdrift','trapped','bounce','caryandshasharina'):
        counts=[p.count(word) for p in pages]
        print(word,sum(counts),'pages',[i+1 for i,x in enumerate(counts) if x])
q={'search_query':'all:omnigenous OR all:omnigenity OR all:omnigeneity','sortBy':'submittedDate',
   'sortOrder':'descending','max_results':25}
print('\narXiv metadata search',q)
f=get('latest-arxiv.xml','https://export.arxiv.org/api/query?'+urlencode(q))
doc=ET.parse(f)
print('feed',digest(f),doc.findtext('{*}updated'))
for e in doc.findall('{*}entry'):
    print(e.findtext('{*}published'),e.findtext('{*}id'),compact(e.findtext('{*}title')))
for kw in ('omnigenity','omnigeneity','omnigenous','quasisymmetry'):
    q={'query':kw,'page[size]':100,'sort':'-created'}
    f=get(kw+'.json','https://api.datacite.org/dois?'+urlencode(q))
    data=json.loads(f.read_bytes())
    print('\nDataCite',q,'total',data['meta']['total'],'received',len(data['data']),
          'listing records created since 2026-09-01',digest(f))
    for item in data['data']:
        a=item['attributes']
        if a['created']>='2026-09-01':print(a['created'][:10],item['id'],compact(a['titles'][0]['title']))
for k in ('25574479','25586361'):
    url='https://api.datacite.org/dois/10.5281/zenodo.'+k
    f=get(k+'.json',url)
    a=json.loads(f.read_bytes())['data']['attributes']
    t=a['descriptions'][0]['description']
    print('\n',url,a['creators'][0]['name'],a['dates'],a['titles'][0]['title'])
    print('abstract sha256',hashlib.sha256(t.encode()).hexdigest())
    for w in ['exactly omnigenous','analytic','axisymmetric','rotational transform','irrational']:
        print(w,t.lower().count(w))
