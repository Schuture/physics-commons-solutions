"""
Selectively download SXS BBH CCE waveforms (via HTTP Range from CaltechDATA dg36q-8nm21)
and multi-Lev SXS v3 extrapolated benchmarks (SXS:BBH:0305 Lev2..6, SXS:BBH:2423 Lev1..3)
into ./.tmp/PC-002461/raw/ .
"""
import subprocess, json, struct, zlib, os, re, time

RAW_DIR = '.tmp/PC-002461/raw'
os.makedirs(RAW_DIR, exist_ok=True)

def curl_bytes(url, byte_range=None):
    cmd = ['curl', '-sL', '--retry', '3', '--retry-delay', '2']
    if byte_range:
        cmd += ['--range', byte_range]
    cmd.append(url)
    return subprocess.check_output(cmd, timeout=180)

def get_zip_index(url, size):
    tail = curl_bytes(url, f'{max(0, size-131072)}-{size-1}')
    eocd_pos = tail.rfind(b'PK\x05\x06')
    assert eocd_pos != -1, "EOCD not found"
    cd_size, cd_offset = struct.unpack('<II', tail[eocd_pos+12:eocd_pos+20])
    start_tail = max(0, size-131072)
    cd = tail[cd_offset - start_tail : eocd_pos] if cd_offset >= start_tail else curl_bytes(url, f'{cd_offset}-{cd_offset+cd_size-1}')
    pos, idx = 0, {}
    while pos < len(cd) and cd[pos:pos+4] == b'PK\x01\x02':
        cm = struct.unpack('<H', cd[pos+10:pos+12])[0]
        csz, usz, fnl, exl, cml = struct.unpack('<IIHHH', cd[pos+20:pos+34])
        lo = struct.unpack('<I', cd[pos+42:pos+46])[0]
        fn = cd[pos+46:pos+46+fnl].decode('utf-8', errors='replace')
        if not fn.startswith('__MACOSX') and '/._' not in fn and not fn.endswith('/'):
            idx[fn] = (cm, csz, usz, lo)
        pos += 46 + fnl + exl + cml
    return idx

def fetch_zip_member(url, entry, outpath):
    if os.path.exists(outpath) and os.path.getsize(outpath) == entry[2]:
        return False
    os.makedirs(os.path.dirname(outpath), exist_ok=True)
    cm, csz, usz, lo = entry
    hdr = curl_bytes(url, f'{lo}-{lo+29}')
    assert hdr[:4] == b'PK\x03\x04'
    fnl, exl = struct.unpack('<HH', hdr[26:30])
    raw = curl_bytes(url, f'{lo+30+fnl+exl}-{lo+30+fnl+exl+csz-1}')
    data = raw if cm == 0 else zlib.decompress(raw, -15)
    assert len(data) == usz, f"Size mismatch: {len(data)} != {usz}"
    with open(outpath, 'wb') as f:
        f.write(data)
    return True

DG_RECORD_PATH = '.tmp/PC-002461/dg36q_record.json'
if not os.path.exists(DG_RECORD_PATH):
    os.makedirs(os.path.dirname(DG_RECORD_PATH), exist_ok=True)
    with open(DG_RECORD_PATH, 'wb') as f:
        f.write(curl_bytes('https://data.caltech.edu/api/records/dg36q-8nm21'))
dg = json.load(open(DG_RECORD_PATH))

CCE_SIMS = [
    'bbh_q4_nospin',
    'bbh_q1_nospin',
    'bbh_q4_aligned_chi0_4',
    'bbh_q1_antialigned_chi0_6',
    'GW150914',
    'bbh_q1_aligned_chi0_4',
    'bbh_q1_aligned_chi0_6',
]

t0 = time.time()
manifest = {}
for sim in CCE_SIMS:
    zname = sim + '.zip'
    ent = dg['files']['entries'][zname]
    url, size = ent['links']['content'], ent['size']
    idx = get_zip_index(url, size)
    # Find available Levs and sorted CCE extraction radii
    levs = sorted({k.split('/')[1] for k in idx if len(k.split('/')) > 2 and k.split('/')[1].startswith('Lev')})
    radii_map = {}
    for k in idx:
        m = re.search(r'rhOverM_BondiCce_(R\d+)\.h5$', k)
        if m:
            lev = k.split('/')[1]
            radii_map.setdefault(lev, set()).add(m.group(1))
    # Sort radii numerically; pick 2nd smallest (standard SXS CCE primary) and 3rd smallest (secondary for R-convergence!)
    # Note: smallest R (~60-70M) is near-zone; 2nd (~235-292M) and 3rd (~400-513M) are optimal middle extraction radii!
    all_r = sorted(list(set.intersection(*[radii_map[lv] for lv in levs])), key=lambda s: int(s[1:]))
    r_prim, r_sec = all_r[1], ('R0600' if (sim == 'GW150914' and 'R0600' in all_r) else all_r[2])
    manifest[sim] = {'levs': levs, 'all_radii': all_r, 'r_prim': r_prim, 'r_sec': r_sec}
    print(f"[{sim}] Levs={levs}, radii={all_r}, chosen=({r_prim}, {r_sec})", flush=True)
    # Fetch metadata.json (both Levs if present), rhOverM (both Levs, r_prim; Lev_hi also r_sec),
    # plus r2News and r3Psi2OverM for Lev_hi r_prim (for BMS verification & null memory!)
    lev_hi = levs[-1]
    want = []
    for lv in levs:
        for mf in [f'{sim}/{lv}/metadata.json', f'{sim}/{lv}/metadata.txt']:
            if mf in idx: want.append(mf)
        want.append(f'{sim}/{lv}/bondi_cce/rhOverM_BondiCce_{r_prim}.h5')
        want.append(f'{sim}/{lv}/bondi_cce/rhOverM_BondiCce_{r_prim}.json')
    want.append(f'{sim}/{lev_hi}/bondi_cce/rhOverM_BondiCce_{r_sec}.h5')
    want.append(f'{sim}/{lev_hi}/bondi_cce/r2News_BondiCce_{r_prim}.h5')
    want.append(f'{sim}/{lev_hi}/bondi_cce/r3Psi2OverM_BondiCce_{r_prim}.h5')
    for fn in want:
        if fn in idx:
            outp = os.path.join(RAW_DIR, fn)
            dl = fetch_zip_member(url, idx[fn], outp)
            if dl:
                print(f"  fetched {fn} ({idx[fn][2]/1e6:.1f} MB)", flush=True)

# Also fetch SXS:BBH:0305 (zggft-s0306) Lev2..Lev6 and SXS:BBH:2423 (36a49-7tg85) Lev1..Lev3
for sxs_id, rid, levs in [
    ('SXS_BBH_0305', 'zggft-s0306', ['Lev2', 'Lev3', 'Lev4', 'Lev5', 'Lev6']),
    ('SXS_BBH_2423', '36a49-7tg85', ['Lev1', 'Lev2', 'Lev3']),
]:
    os.makedirs(os.path.join(RAW_DIR, sxs_id), exist_ok=True)
    for lv in levs:
        for fn in [f'{lv}:metadata.json', f'{lv}:Strain_N2.h5', f'{lv}:Strain_N2.json']:
            outp = os.path.join(RAW_DIR, sxs_id, fn.replace(':', '_'))
            if not os.path.exists(outp) or os.path.getsize(outp) == 0:
                u = f'https://data.caltech.edu/api/records/{rid}/files/{fn}/content'
                data = curl_bytes(u)
                with open(outp, 'wb') as f: f.write(data)
    print(f"[{sxs_id}] fetched {levs}", flush=True)

with open(os.path.join(RAW_DIR, 'manifest.json'), 'w') as f:
    json.dump(manifest, f, indent=2)
print(f"All downloads complete in {time.time()-t0:.1f}s!")
