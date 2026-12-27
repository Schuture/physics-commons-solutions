#!/usr/bin/env python3
"""Optional, online literature search. The mathematical tests are all offline.
The DOI metadata service changes over time. Only pre-freeze deposit dates retained.
Metadata is a discovery aid, never a proof source."""
import json
import urllib.parse
import urllib.request

queries = ['"many-body localization" AND "weak links"', '"kicked Ising" AND "localization"',
           '"level curvature" AND "Floquet"', '"quasienergy" AND "spin" AND "localization"',
           '"localization" AND "weak bonds"', '"localized" AND "Lieb-Robinson"']
for q in queries:
    params={'query':q,'client-id':'cern.zenodo','page[size]':100}
    url="https://api.datacite.org/dois?"+urllib.parse.urlencode(params)
    with urllib.request.urlopen(url,timeout=60) as response:
        obj=json.load(response)
    print(q)
    for s in obj['data']:
        a=s['attributes']
        if a['created'][:10] <= '2026-12-25':
            print(a['created'][:10],s['id'],a['titles'][0]['title'])
