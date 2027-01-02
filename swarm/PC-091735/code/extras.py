"""Additional public catalog queries. Requires Python 3 with requests and bs4."""
import requests
from bs4 import BeautifulSoup
from time import sleep
for term in ('quantum spin glass','quantum p-spin','two-spin glass','entanglement depth','volume law',
             'quantum entanglement spin','bipartition entanglement','Pauli Hamiltonians'):
    sleep(2)
    res=requests.get('https://hexagonmath.org/search',params={'q':term},timeout=45)
    print(res.url,res.status_code,flush=True)
    doc=BeautifulSoup(res.content,'html.parser')
    txt=doc.get_text(' ',strip=True)
    print(txt.partition('Matching works')[-1][:28])
    for e in doc.select('h3 a'):
        print(e['href'],e.get_text(' ',strip=True)[:155])
for term in ('quantum spin glass pauli entanglement volume law ground state',
             'Product state approximations quantitative entanglement low energy Hamiltonian'):
    sleep(2)
    res=requests.get('https://api.crossref.org/works',params={'query.bibliographic':term,
                 'rows':25,'select':'title,DOI'},timeout=45)
    print(res.url,res.status_code,flush=True)
    if res.ok:
        for e in res.json()['message']['items']:
            print(e['DOI'],e.get('title',[''])[0][:155])
