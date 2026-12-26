# Build & Environment Notes (PC-015783)

## System Toolchain
- OS: Linux (x86_64), 16 CPU cores (max 2 cores used during this solve; `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`).
- Compiler: `g++ (Ubuntu 11.4.0-1ubuntu1~22.04.3) 11.4.0`.
- Python: `<path> with `numpy 2.2.6`, `scipy 1.15.3`, `matplotlib 3.10.8`.

## Upstream Repositories Inspected (cloned into `.tmp/PC-015783/`)
| Repo | URL | Commit | Build Feasibility |
|---|---|---|---|
| `NSphere` | `https://github.com/kris-sigurdson/NSphere` | `8f146665af4f1031d4c0c6008e034ec3de67afba` | **Blocked on missing system dev headers**: `src/c/nsphere.c` requires `<gsl/gsl_*.h>` (`gsl_integration`, `gsl_spline`, `gsl_interp`, `gsl_rng`, `gsl_randist`, `gsl_sf_gamma`, `gsl_sf_hyperg`) and `<fftw3.h>` (`libfftw3_threads` dev headers). Neither `/usr/include/gsl/` nor `/usr/include/fftw3.h` nor offline conda packages are present. |
| `KiSS-SIDM` | `https://gitlab.com/Socob/KiSS-SIDM` | `bf97ff2b57c98999b807c7bd10ee23e6a6cf5e3b` | **Blocked on missing runtime**: Julia code (`dsmc-run.jl`); no `julia` binary installed on host. |
| `BaryonicPSIDM` | `https://github.com/MeiwenYang/BaryonicPSIDM` | `34bd48e72de759dd78bebdc485a474a3b204ba0a` | Pure Python/NumPy/SciPy (works directly). Used to verify exact Yang et al. (2024) Eq. (2.3)–(2.4) formulas (`lib/parametricCoredDZ_legacy.py` lines 31–48) and benchmark parameters `BM10_c`, `BM11_c` (`lib/parametricCoredDZ.py`). |

## Kinetic Solver Adopted (`submission/PC-015783/sphdsmc.cpp`)
Because neither `NSphere`'s GSL/FFTW3 headers nor `KiSS-SIDM`'s Julia runtime are present (and per the ~10-minute build cap), we implemented a clean, zero-dependency C++17 softening-free spherical DSMC solver (`sphdsmc.cpp`, ~450 lines) directly following Section 2.2 (Eqs. 4–13) of van den Bosch & Tokayer (2026, arXiv:2610.28890):
- Exact Newton shell-theorem gravity with Spitzer & Hart (1971) self-gravity factor `(i + 0.5) * m_p`.
- Symplectic KDK leapfrog with **post-drift re-sorting** prior to the second half-kick (eliminating rank-crossing energy drift; reduced $|\Delta E/E_0|$ by >500× from `6.3e-2` to `1.2e-4` over `50 t_core`).
- 2D orbital-plane adaptive sub-stepped KDK fallback whenever `|dE_i / E_i| > delta_crit` or `r_new` approaches 0 / jumps >4× (zero centrifugal singularity, exact angular momentum conservation).
- Adaptive radial shell refinement (`N_shell_max = 4096` down to `N_shell_min = 32`) enforcing `dr <= lambda_mfp = 1 / (rho * sigma_m)`, explicitly tracking `r_fail`.
- Bird (1994) NTC elastic isotropic scattering with per-particle remainder accumulator (`scatter_ratio` verified to `1.004` against hard-sphere Maxwellian expectation).
- Supports optional static Hernquist baryonic potential `Phi_b(r) = -G M_b / (r + r_H)` and optional spherical tidal stripping radius `r_strip`.

Build command:
```bash
g++ -O3 -std=c++17 -march=native -Wall -Wextra submission/PC-015783/sphdsmc.cpp -o .tmp/PC-015783/sphdsmc
```
Compiles cleanly with zero warnings in < 1 second.
