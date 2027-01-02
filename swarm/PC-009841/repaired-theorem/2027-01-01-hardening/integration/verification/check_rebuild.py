"""Check a clean ZIP build against the dated manuscript and review links.
Usage: python3 check_rebuild.py DIR, where DIR has main.aux and main.pdf.
Rendering the same sources on a different date may change the title page.
"""
from pathlib import Path
import hashlib, re, sys, unicodedata
from collections import Counter
import pymupdf as fitz

root=Path(__file__).resolve().parents[1]
build=Path(sys.argv[1])
aux=(build/'main.aux').read_text()
pages={key:int(p) for key,p in re.findall(r'^\\newlabel\{([^}]+)\}\{\{[^{}]*\}\{(\d+)\}',aux,re.M)}
md=(root/'CHANGES.md').read_text()
def require(ok,*what):
    if not ok: raise ValueError(what)

def refs(s):
    return [int(v) for v in re.findall(r'\(main\.pdf#page=([0-9]+)\)',s)]
main_keys='cor:fixed int:costs sec:guide app:status app:w7'.split()
review_keys=[
    'eq:all-images',
    'int:fitseq int:packseq int:transferseq int:spinseq int:rectseq int:evalseq sec:localuniform',
    'w3:diff w3:outcome',
    'eq:openerror int:plans',
    'int:flip',
    'sec:fixed-total sec:conj',
    'int:ties',
]
main_pages=[pages[k] for k in main_keys]
require(refs(md.split('| Review | Principal change')[0])==main_pages,'Overview links')
allpages=main_pages[:]
for i,keys in enumerate(review_keys,1):
    line=next(x for x in md.splitlines() if x.startswith('| w%d |'%i))
    target=[pages[k] for k in keys.split()]
    require(refs(line)==target,'Top fix',i,target,refs(line))
    allpages.extend(target)
require(refs(md)==allpages,'Unverified link in the change log')
print(len(allpages),'overview and review links match the freshly compiled labels.')
for key,other in [('w3:outcome','int:ceilings'),('int:flip','eq:w5ham')]:
    require(pages[other]==pages[key]+1,key,other)

def links(p):
    return [(x['kind'],tuple(x['from']),x.get('page'),tuple(x['to']) if 'to' in x else (),x.get('uri')) for x in p.get_links()]
def content(p):
    return ' '.join(unicodedata.normalize('NFKC',p.get_text()).split())

with fitz.open(root/'main.pdf') as a, fitz.open(build/'main.pdf') as b:
    require(len(a)==len(b)==pages['LastPage'],'page count')
    require('Stored rows are authoritative' in content(b[pages['int:ties']]),'Top-line rule')
    require('230 replacements' in content(b[pages['w3:outcome']-1]),'Clamps')
    require('An optional guarantee' in content(b[pages['sec:fixed-total']+1]),'Sector continuation')
    guide=b[pages['sec:guide']-1]
    starts=[pages[k] for k in 'app:closed sec:rates app:poly app:sampling app:info sec:conj app:field app:edge app:pilot app:weights app:transfer app:spin app:rect app:cost app:cert sec:data app:context app:status app:w7'.split()]
    dests=Counter(link['page']+1 for link in guide.get_links() if 'page' in link)
    require(all(dests[n]>=2 for n in starts),'Guide destination',dests)
    print('Appendix letter and page links reach all 19 appendix opening pages.')
    rms=hashlib.sha256()
    count=pixels=0
    for n in range(len(a)):
        x,y=a[n],b[n]
        require(x.rect==y.rect and x.get_text()==y.get_text(),'Text or page size differs',n+1)
        u,v=links(x),links(y)
        require(u==v,'Link destinations or rectangles differ',n+1)
        count+=len(u)
        p=x.get_pixmap(dpi=144,alpha=False,colorspace=fitz.csRGB)
        q=y.get_pixmap(dpi=144,alpha=False,colorspace=fitz.csRGB)
        require(p.width==q.width and p.height==q.height and p.samples_mv==q.samples_mv,'Rendering differs',n+1)
        pixels+=p.width*p.height
        rms.update(p.samples_mv)
    print('Identical page text, page sizes and',count,'link annotations including rectangles and destinations.')
    print(len(a),'page pairs pixel-identical at 144 dpi in RGB,',pixels,'pixels compared.')
    print('SHA-256 of the concatenated rendered pages with PyMuPDF',fitz.VersionBind,rms.hexdigest())
