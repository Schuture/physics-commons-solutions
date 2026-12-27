"""Metadata only. Read a saved DataCite response or re-query the live index."""
from pathlib import Path
import json
import subprocess
import sys
import re
query=("https://api.datacite.org/dois?query=titles.title%3A%28Ising%29"
       "+AND+created%3A%5B2026-12-01+TO+2026-12-25%5D&page[size]=1000")
if len(sys.argv)>1:
    meta=json.loads(Path(sys.argv[1]).read_bytes())
else:
    meta=json.loads(subprocess.check_output(['curl','-gfsSL','--max-time','90',query]))
data=[]
for r in meta['data']:
    if not r['id'].startswith('10.5281/zenodo.'):continue
    a=r['attributes']
    date=a['created'][:10]
    if not ('2026-12-01'<=date<='2026-12-25'):continue
    name=' '.join(a['titles'][0]['title'].split())
    if not re.search('3D|three.dimension|cubic|Ising exponent|spontaneous magnet|ferromagnetic Ising|Ising scaling limit|Ising model at critical|critical Ising|Ising universality|inverse covariance|anomalous dimension|loop.soup',name,re.I):continue
    issued=','.join(sorted(d['date'] for d in a['dates'] if d['dateType']=='Issued'))
    if issued and issued[:10]>'2026-12-25':continue
    urls=sorted(d['relatedIdentifier'] for d in a['relatedIdentifiers'] if d['relatedIdentifierType']=='URL' and d['relationType'] in ('IsSupplementedBy','IsIdenticalTo','IsDocumentedBy'))
    data.append((date,issued,r['id'],a.get('version') or '',name,' '.join(urls)))
print('created\tissued\tdoi\tversion\ttitle\trelated URLs')
for row in sorted(data):
    print(*row,sep='\t')
