"""Optional search aid used for the Hexagon part of the literature survey. Live index may change."""
import datetime
import re
from subprocess import check_output
from bs4 import BeautifulSoup
host = 'https://hexagonmath.org'
url = host + '/search?q=ising'
while url:
    s = BeautifulSoup(check_output(['curl', '-fsSL', '--max-time', '60', url]), 'html.parser')
    for article in s.select('article'):
        t = article.select_one('h3 a')
        dt = datetime.datetime.strptime(article.select_one('.record-date-summary span').get_text(), '%b %d, %Y').date()
        if dt > datetime.date(2026, 12, 25): continue
        title = ' '.join(t.stripped_strings)
        if re.search('Ising|critical|thermodynamic|three.dimension|magneti|anomalous|Gibbs|scaling limit|cluster|Glauber|bootstrap',title, re.I):
            print(dt,t['href'],title,flush=True)
    nxt = next((a for a in s.select("a[href]") if a.get_text().startswith('Next ') and "cursor" in a['href']),None)
    url = (host+nxt["href"]) if nxt else None
