"""
Resumable chunked IRSA TAP_UPLOAD cross-matcher: CatWISE2020 -> Gaia DR3
(`gaia_dr3_source`). Queries radius = 3.0 arcsec so convergence across
1.0, 1.5, 2.0, and 3.0 arcsec can be tested locally without re-querying.
Uses at most 3 concurrent HTTP requests (I/O bound; OMP_NUM_THREADS=1).
"""
import os, sys, time, gzip, urllib.request, urllib.parse
import concurrent.futures as cf
import numpy as np
import pandas as pd

IRSA_ASYNC = 'https://irsa.ipac.caltech.edu/TAP/async'
IRSA_SYNC = 'https://irsa.ipac.caltech.edu/TAP/sync'
RADIUS_ARCSEC = 3.0
CHUNK_SIZE = 25000
MAX_WORKERS = 3

QUERY_TMPL = (
    "SELECT c.cw_idx, g.source_id AS gaia_id, g.ra AS gra, g.dec AS gdec, "
    "g.phot_g_mean_mag, g.bp_rp, g.bp_g, g.g_rp, g.phot_bp_rp_excess_factor, "
    "g.parallax, g.parallax_error, g.pm, "
    "g.pmra, g.pmra_error, g.pmdec, g.pmdec_error, g.ruwe, "
    "g.astrometric_excess_noise, g.astrometric_excess_noise_sig, "
    "g.ipd_gof_harmonic_amplitude, g.ipd_frac_multi_peak, "
    "g.astrometric_params_solved, g.non_single_star, "
    "g.in_qso_candidates, g.in_galaxy_candidates, "
    "g.classprob_dsc_combmod_star, g.classprob_dsc_combmod_quasar, "
    "g.classprob_dsc_combmod_galaxy "
    "FROM TAP_UPLOAD.cat AS c, gaia_dr3_source AS g "
    f"WHERE 1=CONTAINS(POINT('J2000', c.ra, c.dec), CIRCLE('J2000', g.ra, g.dec, {RADIUS_ARCSEC}/3600.0))"
)


def build_multipart(fields, file_tuple):
    boundary = '----cwgaia9f8e7d'
    parts = []
    for k, v in fields:
        parts.append(
            f'--{boundary}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n'.encode()
        )
    fk, fn, data = file_tuple
    parts.append(
        f'--{boundary}\r\nContent-Disposition: form-data; name="{fk}"; filename="{fn}"\r\n'
        f'Content-Type: text/csv\r\n\r\n'.encode() + data + b'\r\n'
    )
    parts.append(f'--{boundary}--\r\n'.encode())
    return b''.join(parts), f'multipart/form-data; boundary={boundary}'


def run_chunk(chunk_id, idx_arr, ra_arr, dec_arr, out_dir):
    out_path = os.path.join(out_dir, f'gaia_chunk_{chunk_id:03d}.csv.gz')
    if os.path.exists(out_path) and os.path.getsize(out_path) > 50:
        return chunk_id, 'cached', 0, 0.0

    buf = ['cw_idx,ra,dec'] + [f'{int(i)},{r:.7f},{d:.7f}' for i, r, d in zip(idx_arr, ra_arr, dec_arr)]
    csv_bytes = ('\n'.join(buf) + '\n').encode()
    fields = [
        ('REQUEST', 'doQuery'),
        ('LANG', 'ADQL'),
        ('FORMAT', 'csv'),
        ('MAXREC', '200000'),
        ('UPLOAD', 'cat,param:cat'),
        ('QUERY', QUERY_TMPL),
        ('PHASE', 'RUN'),
    ]
    body, ctype = build_multipart(fields, ('cat', 'cat.csv', csv_bytes))
    t0 = time.time()
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                IRSA_ASYNC, data=body,
                headers={'Content-Type': ctype, 'User-Agent': 'curl/8.0'}
            )
            with urllib.request.urlopen(req, timeout=60) as r:
                jurl = r.geturl()
            while True:
                time.sleep(3)
                ph = urllib.request.urlopen(
                    urllib.request.Request(jurl + '/phase', headers={'User-Agent': 'curl/8.0'}),
                    timeout=20
                ).read().decode().strip()
                if ph in ('COMPLETED', 'ERROR', 'ABORTED'):
                    break
                if time.time() - t0 > 600:
                    raise TimeoutError(f'chunk {chunk_id} exceeded 600s')
            if ph != 'COMPLETED':
                err = urllib.request.urlopen(jurl + '/error', timeout=15).read().decode('utf-8', 'replace')[:300]
                raise RuntimeError(f'chunk {chunk_id} {ph}: {err}')
            req_res = urllib.request.Request(jurl + '/results/result', headers={'User-Agent': 'curl/8.0'})
            raw = urllib.request.urlopen(req_res, timeout=180).read()
            tmp = out_path + '.tmp'
            with gzip.open(tmp, 'wb', compresslevel=5) as gz:
                gz.write(raw)
            os.replace(tmp, out_path)
            nrows = raw.count(b'\n') - 1
            return chunk_id, 'ok', nrows, time.time() - t0
        except Exception as e:
            print(f'  chunk {chunk_id} attempt {attempt+1} ERR: {e}', flush=True)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(f'chunk {chunk_id} failed after 4 attempts')


def main():
    in_parquet_or_npz = sys.argv[1]  # expected .npz with cw_idx, ra, dec
    out_dir = sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)
    d = np.load(in_parquet_or_npz)
    cw_idx = d['cw_idx']
    ra = d['ra']
    dec = d['dec']
    n = len(cw_idx)
    chunk_size = int(sys.argv[3]) if len(sys.argv) > 3 else CHUNK_SIZE
    max_workers = int(sys.argv[4]) if len(sys.argv) > 4 else MAX_WORKERS
    n_chunks = (n + chunk_size - 1) // chunk_size
    print(f'Cross-matching {n} CatWISE rows in {n_chunks} chunks (size={chunk_size}, workers={max_workers})', flush=True)
    t0 = time.time()
    total_matches = 0
    with cf.ThreadPoolExecutor(max_workers=max_workers) as ex:
        futs = []
        for c in range(n_chunks):
            s = c * chunk_size
            e = min(n, s + chunk_size)
            futs.append(ex.submit(run_chunk, c, cw_idx[s:e], ra[s:e], dec[s:e], out_dir))
        done = 0
        for fut in cf.as_completed(futs):
            cid, st, nr, dt = fut.result()
            total_matches += nr
            done += 1
            print(f'[{done:3d}/{n_chunks}] chunk {cid:03d}: {st} ({nr} matches, {dt:.1f}s) | elapsed {time.time()-t0:.0f}s', flush=True)
    print(f'COMPLETE: {total_matches} new Gaia matches in {time.time()-t0:.1f}s', flush=True)


if __name__ == '__main__':
    main()
