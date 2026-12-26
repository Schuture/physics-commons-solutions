"""
Fetch SDSS DR16 PhotoObj + SpecObj over Secrest et al. (2021) Stripe 82
calibration footprint (-42 < RA < 45 deg, -1.26 < Dec < 1.26 deg) to
calibrate Gaia-unmatched CatWISE2020 sources (obscured Type 2 AGN vs
galaxies vs cool stars/artifacts).
"""
import os, time, urllib.request, urllib.parse
import pandas as pd

OUT = '.tmp/PC-006489/data/sdss_s82_spec.csv'
BASE = 'https://skyserver.sdss.org/dr16/SkyServerWS/SearchTools/SqlSearch'

def query_sdss(sql, timeout=60):
    u = BASE + '?' + urllib.parse.urlencode({'format': 'csv', 'cmd': sql})
    with urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'curl/8.0'}), timeout=timeout) as r:
        txt = r.read().decode('utf-8', 'replace')
    lines = [l for l in txt.splitlines() if l and not l.startswith('#')]
    return lines

def main():
    # Fetch spectroscopic classifications in RA chunks across Stripe 82
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    ra_ranges = [(-42, -25), (-25, -10), (-10, 0), (0, 10), (10, 22), (22, 34), (34, 45)]
    header = None
    rows = []
    for rlo, rhi in ra_ranges:
        if rlo < 0 and rhi <= 0:
            cond = f"s.ra BETWEEN {360+rlo} AND {360+rhi}"
        elif rlo < 0 and rhi > 0:
            cond = f"(s.ra >= {360+rlo} OR s.ra <= {rhi})"
        else:
            cond = f"s.ra BETWEEN {rlo} AND {rhi}"
        sql = (
            "SELECT s.ra, s.dec, s.class, s.subClass, s.z, s.zWarning, "
            "p.type AS ptype, p.modelMag_r, p.modelMag_i "
            "FROM SpecObj s LEFT JOIN PhotoObj p ON s.bestObjID = p.objID "
            f"WHERE {cond} AND s.dec BETWEEN -1.30 AND 1.30 AND s.sciencePrimary = 1"
        )
        t0 = time.time()
        lines = query_sdss(sql, timeout=120)
        if header is None and lines:
            header = lines[0]
        rows.extend(lines[1:])
        print(f'SDSS S82 RA [{rlo},{rhi}]: {len(lines)-1} rows ({time.time()-t0:.1f}s)', flush=True)
    with open(OUT, 'w') as f:
        f.write(header + '\n')
        for l in rows:
            f.write(l + '\n')
    print(f'Saved {len(rows)} SDSS DR16 S82 spectra -> {OUT}', flush=True)

if __name__ == '__main__':
    main()
