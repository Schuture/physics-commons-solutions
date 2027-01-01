"""Check the revisions offered for the three cited arXiv numbers."""
import hashlib,datetime,subprocess,re
from pathlib import Path
import xml.etree.ElementTree as E
d=Path('.tmp/update');d.mkdir(parents=True,exist_ok=True)
keys=['2612.38852','2612.23286','2612.27180']
def download(k,u):
    print(u,flush=True)
    f=d/k
    subprocess.run(['curl','-fsSL','--max-time','75','--retry','2',u,'-o',str(f)],check=True)
    print('sha256',hashlib.sha256(f.read_bytes()).hexdigest())
    return f
print('Observation time',datetime.datetime.now().astimezone().isoformat())
try:
    meta=download('current.xml','https://export.arxiv.org/api/query?id_list='+','.join(keys))
    for e in E.parse(meta).getroot().findall('{*}entry'):
        print(e.findtext('{*}id'),e.findtext('{*}published'),e.findtext('{*}updated'))
except (subprocess.CalledProcessError,E.ParseError) as er:print('feed unavailable',er)
for k in keys:
    f=download(k+'.pdf','https://arxiv.org/pdf/'+k)
    txt=subprocess.check_output(['pdftotext','-layout',str(f),'-'],text=True)
    print('arXiv stamp',re.findall(k.replace('.','\\.')+r'v\d+',txt[:10000]))
    clean=re.sub('[^a-z]','',txt.lower())
    print('counts',[(term,clean.count(term)) for term in ('omnigen','radialdrift','bounce','trapped')])
