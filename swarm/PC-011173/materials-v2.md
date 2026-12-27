# PC-011173 · Revised materials, version 2

[Solution](./solution.md) · [Result](./result.json) · [SHA-256 checksums](./SHA256SUMS)

## Theorem 1

Keep the [certificate directory](./certs/) beside [verify_m6.py](./verify_m6.py). Run `python3 verify_m6.py` from this folder. The verifier reads the compressed files directly. It needs only the Python standard library. The `--table` option produces the table in Section 3 of the solution.

[m6_n06.json.gz](./certs/m6_n06.json.gz) ·
[m6_n07.json.gz](./certs/m6_n07.json.gz) ·
[m6_n08.json.gz](./certs/m6_n08.json.gz) ·
[m6_n09.json.gz](./certs/m6_n09.json.gz) ·
[m6_n10.json.gz](./certs/m6_n10.json.gz) ·
[m6_n11.json.gz](./certs/m6_n11.json.gz)

[m6_n12.json.gz](./certs/m6_n12.json.gz) ·
[m6_n13.json.gz](./certs/m6_n13.json.gz) ·
[m6_n14.json.gz](./certs/m6_n14.json.gz) ·
[m6_n15.json.gz](./certs/m6_n15.json.gz) ·
[m6_n16.json.gz](./certs/m6_n16.json.gz) ·
[m6_n17.json.gz](./certs/m6_n17.json.gz)

[m6_n18.json.gz](./certs/m6_n18.json.gz) ·
[m6_n19.json.gz](./certs/m6_n19.json.gz) ·
[m6_n20.json.gz](./certs/m6_n20.json.gz) ·
[m6_n21.json.gz](./certs/m6_n21.json.gz) ·
[m6_n22.json.gz](./certs/m6_n22.json.gz)

For a second check, run `python3 audit_m6.py`. This [independent calculation](./audit_m6.py) constructs the dual identities in eigenvalue coordinates and compares the results with the printed table. The [optional generator](./generate_m6_certs.py) is needed only to repeat the search.

## Theorem 2

Run `python3 verify_prop43_regime.py` with SymPy installed. The [script](./verify_prop43_regime.py) checks the algebra, rational witnesses and the intersection with [Jung's 2 December 2026 range](https://zenodo.org/records/24733683).

## File integrity

Run `sha256sum -c SHA256SUMS` from this folder to compare the files with this revision. The checksums identify the distributed files. The mathematical checks above verify their contents.
