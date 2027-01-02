"""PDF geometry and link destination checks. Requires PyMuPDF."""
from pathlib import Path
from collections import Counter
import pymupdf as fitz
import sys

path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'main.pdf'
totals=Counter()
with fitz.open(path) as doc:
    lowx=lowy=9999
    highx=highy=-1
    for n,page in enumerate(doc,1):
        bounds=page.rect
        words=page.get_text('words')
        if not words or '??' in page.get_text():
            raise ValueError('missing text or unresolved reference',n)
        for w in words:
            box=fitz.Rect(w[:4])
            if not bounds.contains(box):
                raise ValueError('text outside page',n,w)
            lowx,lowy=min(lowx,w[0]),min(lowy,w[1])
            highx,highy=max(highx,w[2]),max(highy,w[3])
        for link in page.get_links():
            if not bounds.contains(link['from']):
                raise ValueError('annotation outside page',n,link)
            if link['kind'] in (fitz.LINK_GOTO,fitz.LINK_NAMED):
                if not 0<=link['page']<len(doc):
                    raise ValueError('invalid destination',n,link)
                totals['internal']+=1
            elif link['kind']==fitz.LINK_URI:
                totals['external']+=1
            else:
                raise ValueError('unexpected link type',n,link)
    toc=doc.get_toc()
    for level,title,n in toc:
        if not 1<=n<=len(doc):
            raise ValueError('invalid bookmark',title,n)
    print(len(doc),'pages with text')
    print(totals['internal'],'internal links with valid destinations,',totals['external'],'external links, left unopened')
    print('All text and link rectangles inside pages. Word bounding box (points)',*(round(x,2) for x in (lowx,lowy,highx,highy)))
    print('No unresolved cross-reference markers detected.')
