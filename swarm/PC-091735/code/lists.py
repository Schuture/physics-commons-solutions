"""Monthly arXiv screen. Read-only public GETs with caching. No local inputs uploaded."""
from pathlib import Path
from time import sleep
import re, urllib.request, sys, hashlib
from bs4 import BeautifulSoup

root=Path('.tmp')/'new-lists'
(root/'abstracts').mkdir(parents=True,exist_ok=True)
base=('quant-ph','cond-mat.dis-nn','math.PR','math-ph','cond-mat.stat-mech','cs.CC')
extra=('cond-mat.str-el','hep-th','math.FA','cs.IT','cond-mat.mes-hall')
def fetch(path,url):
    if not path.exists():
        path.parent.mkdir(exist_ok=True,parents=True)
        for attempt in range(3):
            sleep(3.5*(attempt+1))
            try:
                data=urllib.request.urlopen(url,timeout=50).read()
                assert len(data)>1000
                path.write_bytes(data)
                break
            except Exception as e:
                if attempt==2:
                    raise e
    return BeautifulSoup(path.read_text(encoding='utf-8'),'html.parser')

def digest(data):
    return hashlib.sha256(data.encode('utf-8')).hexdigest()

def monthly(cat,m):
    total=1
    skip=0
    while skip<total:
        path=root/'list'/f'{cat}-{m}-{skip}.html'
        opts=f'skip={skip}&' if skip else ''
        url=f'https://arxiv.org/list/{cat}/2026-{m}?{opts}show=2000'
        soup=fetch(path,url)
        total=int(re.search(r'Total of\s+(\d+)\s+entries',soup.get_text(' ',strip=True))[1])
        ids=[a['href'][5:] for a in soup.select('dt a[title="Abstract"]')]
        titles=[' '.join(t.get_text(' ',strip=True).removeprefix('Title:').split())
                for t in soup.select('dd div.list-title')]
        assert len(set(ids))==len(titles)==len(ids)==min(total-skip,2000),(url,len(ids),len(titles),total)
        print(url,len(ids),'/',total,digest(''.join(i+'\n' for i in sorted(ids))),flush=True)
        yield from zip(ids,titles)
        skip+=2000

def abstract(ident):
    path=root/'abstracts'/(ident+'.txt')
    if not path.exists():
        soup=fetch(root/'landing'/(ident+'.html'),'https://arxiv.org/abs/'+ident)
        path.write_text(soup.find('blockquote',class_='abstract').get_text(' ',strip=True))
    return path.read_text(encoding='utf-8')

catalog={}
for cat in base+extra:
    for m in ('11','12'):
        try:
            catalog.update(monthly(cat,m))
        except Exception as err:
            print('incomplete',cat,m,repr(err),flush=True)
    if cat==base[-1]:
        print('Base unique IDs',len(catalog))
print('Total distinct',len(catalog))
# Independent title filter also catches complexity, bipartition, approximation,
# and SYK papers that do not use the term spin glass.
patterns=[
    r'spin.{0,5}glass|Sherrington|two.spin|quantum.{0,8}p.spin|spin.{0,7}SYK|SYK.{0,12}spin|quantum glass',
    r'volume.{0,4}law|NLTS|Schmidt (rank|spectrum)|entanglement (depth|width)|bond dimension|correlation rounding|low.entanglement|entanglement lower',
    r'(random|all.to.all|dense|Pauli|mean.field|fully.connected|disorder|bipartit|low.energy|ground.state|SYK|spin model).{0,50}(entangl|Hamiltonian|tensor network|preparation complexity|matrix product)',
    r'(entangl|tensor network|preparation complexity|matrix product|separab).{0,50}(random|dense|all.to.all|Pauli|mean.field|fully.connected|disorder|Hamiltonian|bipartit|low.energy|ground.state|spin model|SYK)',
    r'product.state approximation|quantum.{0,4}de Finetti|low.energy (state|subspace)|strong converse.{0,20}entangl|entanglement.{0,20}strong converse'
]
screen=re.compile('|'.join(patterns),re.I)
hits=[i for i in sorted(catalog) if screen.search(catalog[i])]
print('Title candidates',len(hits),flush=True)
for i in hits:
    print(i,catalog[i],flush=True)
if '--abstracts' in sys.argv:
    texts={}
    for i in hits:
        try:
            texts[i]=abstract(i)
        except Exception as error:
            print('abstract unavailable',i,repr(error),flush=True)
    print('Abstracts',len(texts),digest('\n'.join(i+' '+texts[i] for i in sorted(texts))))
    for pat in ('spin.glass|Sherrington|quantum p.spin','volume.law','entangl.{0,25}(ground|cut|low.energy)|(ground|cut|low.energy).{0,25}entangl',
                'Schmidt|bond dimension|entanglement of formation|separable state'):
        print('Match',pat,[i for i,t in texts.items() if re.search(pat,t,re.I)])
