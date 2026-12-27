#!/usr/bin/env python3
"""Optional, online literature search. The mathematical tests are all offline.
The DOI metadata service changes over time. Only pre-freeze deposit dates retained.
Metadata is a discovery aid, never a proof source."""
import json
import urllib.parse
import urllib.request

queries = ['"many-body localization" AND "Floquet"', '"kicked Ising" AND "disorder"',
           '"many-body localization" AND "proof"', '"PC-4439"',
           '"prethermal" AND "many-body localization"']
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
