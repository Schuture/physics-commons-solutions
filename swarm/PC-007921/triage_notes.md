# PC-007921 Triage Notes (2026-12-25)

## Problem
Mechanical rigidity of spanning contact networks in 3D shear-thickening suspensions (`files/problems.json`, ID: `PC-007921`, status: `partially_resolved`, type: `computational_prediction`).

## Exact search queries run
1. `"2606.04605" suspension rigidity`
2. `"2603.13611" rigid cluster suspension`
3. `"2612.21998" suspension shear thickening`
4. `"3D" rigidity matrix OR rank "rigid cluster" "shear thickening" OR "shear jamming" suspension 2024 2025 2026`
5. `"LF_DEM" github OR zenodo shear thickening suspension snapshots`
6. `"Minimally rigid clusters in dense suspension flow" "Nature Physics" 2024`
7. `"Quick starch guide" "Rheologica Acta" 2025`
8. `"10.1122/8.0000786" suspension`
9. `"JRheol" "70" "343" 2026 OR "Journal of Rheology" shattuck 2026`
10. `site:zenodo.org "shear thickening" OR "LF_DEM" suspension 2024 2025 2026`
11. `site:arxiv.org "shear thickening" OR "shear jamming" "rigidity" "3D" OR "three-dimensional" 2025 2026`
12. `site:arxiv.org "rigidity matrix" OR "infinitesimal rigidity" "frictional" "suspension" OR "granular" 2024 2025 2026`
13. `"van der Naald" "minimally rigid clusters" github OR zenodo OR code OR data`
14. `"three-dimensional" "rigid cluster" "shear thickening" "LF_DEM" OR "simulation" 2025 2026`
15. `"Minimally rigid clusters in dense suspension flow" arxiv`
16. `"Flow induced rigidity percolation in shear thickening suspensions" arxiv`
17. `site:github.com "LF_DEM" OR "rigidity" "pebble game" "3D" suspension OR granular`
18. `"rigidity" "3D" "frictional" "spanning" "shear-thickening" OR "shear thickening" 2026`
19. `"rigidity matrix" "3D" OR "three-dimensional" "shear thickening" OR "shear-thickening" OR "dense suspension"`
20. `"rigid cluster" "3D" OR "three-dimensional" "granular" OR "suspension" "singular value" OR "rank" OR "null space" 2023 2024 2025 2026`
21. `"LF_DEM" OR "LF-DEM" ("dataverse" OR "figshare" OR "zenodo" OR "dryad" OR "osf.io") "3D" OR "snapshots" OR "contacts"`
22. `"frictional" "rigid cluster" "body-bar" OR "3D pebble game" "suspension" OR "jamming" 2024 2025 2026`
23. `"3D" "frictional" "rigidity percolation" OR "rigid cluster" "granular" OR "sphere packing" "matrix" OR "SVD"`
24. `"Aminimajd" "OSF" "E9PYV" OR "Scalability of a graph neural network" "3D" "LF-DEM"`
25. `"LF-DEM" OR "LF_DEM" "phi = 0.5" "data" OR "repository" OR "available at" OR "github"`
26. `"D'Amico" "Singh" "third-order loops" OR "Sharma" "Newton" "frictional contact network" data OR github OR osf OR zenodo`

## Sources directly opened and inspected
- `arXiv:2612.21998v1` (PDF downloaded & extracted, 12 pp, Dec 14, 2026): Agrawal, Orsi, Trulsson, Brandt — 2D sliding+rolling friction constraint rank ($C_{\rm net}$ vs $C_{\rm ind}$) and `(3,3)` PG vs $C_{\rm net}$-neighbor clusters. Explicitly states 3D geometry-dependent constraint matrix null-space check of proposed clusters remains untested. Data/code: upon request.
- `arXiv:2606.04605v2` (PDF downloaded & extracted, 12 pp, Aug 25, 2026): Orsi, Pandare, Adu-Poku, Chakraborty, Morris — 2D `(3,3)` PG; 3D only rotational PDFs and $k\ge 4,5$ neighbor classification. Data: upon request.
- `arXiv:2603.13611v1` (PDF downloaded & extracted, 23 pp, Mar 13, 2026): Mao, van der Naald, Singh, Jaeger — 2D & 3D LF-DEM ($N=3000$ in 3D), constraint ratio $\chi = \alpha Z_{NL} + \beta Z_L$ collapses $\eta_r(\chi)$; rigid-cluster decomposition in 2D only. Data/code: upon request.
- `arXiv:2506.11951` (PDF downloaded & extracted, 39 pp, Jun 13, 2025): Clavaud & Singh perspective — explicitly notes 3D rigidity/pebble-game extension as open challenge #5.
- `arXiv:2401.15165` (PDF downloaded & extracted, 6 pp): Santra, Orsi, Chakraborty, Morris (PRR 7, 013275, 2025) — 2D rigid-cluster criticality.
- `arXiv:2210.00337` (PDF downloaded & extracted, 8 pp): Goyal, Martys, Del Gado (J. Rheol. 68, 219, 2024) — 3D thermal suspensions, $k\ge 4$ frictional-neighbor percolation (no rigidity-matrix rank test).
- Abstracts only: `arXiv:2510.16464v2` (PDF downloaded, abstract read; 2D polydisperse PG), `arXiv:2609.21066` (2D rolling kinematics), `arXiv:2501.02062` (2D third-order loops), `arXiv:2505.22747` (rolling vs sliding FCN).
- Not accessible / not opened: `JRheol70(343)2026.pdf` (download failed from `gibbs.ccny.cuny.edu`; identified as Pandare et al. 2026, 2D bidisperse), Nature Physics 2024 (`s41567-023-02354-3`, cookie-gated).

## Public data and code checked
- `OSF.IO/E9PYV` (Aminimajd et al. 2025): **2D only** (confirmed via `Readme.txt` and `Pt Datasets` filenames `vf70..76`).
- `github.com/ryseto/LF_DEM`: open-source C++ LF-DEM (last pushed 2020-09-17); requires SuiteSparse (not installed locally; only `openblas` and `lapack` present via `pkg-config`).
- `github.com/mikevandernaald/rigidCluster_LFDEM`: 2D pebble game scripts (`Pebbles.py`, `Hessian_LFDEM.py`).
- No public 3D LF-DEM snapshot archive found on Zenodo/OSF/GitHub.
