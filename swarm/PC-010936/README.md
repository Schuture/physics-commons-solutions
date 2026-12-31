# PC-010936: Breaking the Lyman-Continuum Escape vs. Recent-Quenching Degeneracy via Rest-UV Stellar Absorption

Forecast study evaluating whether rest-frame UV stellar absorption diagnostics (JWST/NIRSpec `G140M`/`G140H` with exact Jakobsen et al. 2022 Table 4 filter settings) break the Lyman-continuum ($f_{\rm esc}$) versus recent-quenching degeneracy beyond **full pixel-level JWST/NIRSpec PRISM spectra** ($\lambda_{\rm rest}\ge 1300\,\mathrm{\AA}$; 312 pixels at $z=6$, 344 at $z=8.5$, with explicit 0–10% per-pixel noise floors and analytically marginalized multiplicative flux-calibration polynomials), using dual real SPS libraries (Starburst99 v7.0.1 WM-Basic+PoWR+Lejeune and 14 BPASS v2.2.1/v2.3 cubes).

## Main Findings (Narrowed Forecast Scope)

1. **Full pixel-level PRISM is full-rank at $z=8.5$ and separates older ($t_q\gtrsim 6\text{--}20\text{ Myr}$) $f_{\rm esc}=0$ impostors, but continuous ultra-recent quenching ($t_q\approx 2.6\text{ Myr}$) degrades PRISM alone:**
   - Full pixel-level PRISM is full-rank at $z=8.5$ across all noise/calibration regimes ($\sigma(f_{\rm esc})=0.014$ at `0%/amp`, `0.049` at `5%/5%`, `0.229` at `5%/free_quad` at $m_{\rm AB}=25, 5.22\text{ h}$) and separates the $z=6$ ongoing leaker (`A1`, $f_{\rm esc}=0.55$) from older $t_q=20\text{ Myr}, D=5\times$ impostors ($\chi^2=20.9$, `AUC = 0.992` at `4.77 h`, `5%/5%`).
   - Searching **continuously** over $(t_q, D, Z, E(B-V))$ at $f_{\rm esc}=0$ reveals an ultra-recent quenching valley at **`t_q = 2.64 Myr, D = 9.0x, Z = 0.00482, E(B-V) = 0`** (`AdvImp_cont`), reducing full-PRISM $\chi^2$ to **`3.98`** at $z=6$ (`4.77 h`) and **`4.18`** at $z=8.5$ (`5.22 h`) under `5%/5%` (down to `1.50` / `1.74` under `5%/free_quad` and `1.08` / `1.17` under `10%/10%`; `2.86` at finer `dt_fine = 0.0625 Myr`).
   - Against `AdvImp_cont`, the original coarse `176k`-state grid suffers off-grid false positives (`z=6, 4.77 h, 5%/5%`: `AUC = 0.838, FPR = 0.300`; `z=8.5, 5.22 h`: `AUC = 0.798, FPR = 0.360`). Refining the fitting grid (`189k` states resolving $t_q=2.5\text{ Myr}, D=10, Z=0.005$; converged against `445k` states) eliminates off-grid false positives (`FPR = 0.01–0.02`), but the physical degeneracy caps full-PRISM `A1` $B_{12}>100$ completeness at **`TPR = 0.51–0.53`** (`AUC = 0.922–0.947` at `5%/5%`), collapsing to **`TPR = 0.03–0.06`** (`AUC = 0.774–0.815`) under `5%/free_quad`.

2. **Rest-UV `G140M` follow-up improves separation once deep ($\ge 10\text{--}19\text{ h}$ at $m_{\rm AB}=25$), but ultra-recent quenching is only partially broken at 5 h and at $z=8.5$:**
   - At matched `4.77 h` ($z=6, m_{\rm AB}=25$), standalone `G140M/F070LP` yields only $\Delta\chi^2=2.86$ (`AUC_NP = 0.884`) on `AdvImp_cont`, and joint `PRISM + G140M` reaches `AUC = 0.959, TPR = 0.69` (`5%/5%`) and `AUC = 0.893, TPR = 0.23` (`5%/free_quad`).
   - Deep `10 h` (`19.1 h`) `G140M/F070LP` lifts `z=6` separation on `AdvImp_cont` to **`AUC = 0.990, TPR = 0.81`** (`0.995, 0.90` at `19.1 h`) at `5%/5%` and **`AUC = 0.968, TPR = 0.51`** (`0.985, 0.67`) at `5%/free_quad`. Against a joint continuous `(PRISM + G140M)` adversary (`10 h`), total $\chi^2 = 9.37$ (`z=6`: `P=4.70 + G=4.67`) and `8.22` (`z=8.5`: `P=5.55 + G=2.67`, where the DLA mask removes N V 1240).

3. **Exact Jakobsen et al. (2022, Table 4) filter settings and exposure times ($m_{\rm AB}=25$, 3-shutter nod; master-sky in parentheses):**
   - $z=6$ `G140M/F070LP` ($0.70\text{--}1.26\,\mu\text{m}$, rest $1000\text{--}1800\,\mathrm{\AA}$; keeps N V & C IV, loses Fe III): `4.77 h` (`3.37 h`) at $1500\,\mathrm{\AA}$, `3.92 h` at C IV, `12.18 h` (`8.44 h`) at N V.
   - $z=6$ `G140M/F100LP` ($0.98\text{--}1.88\,\mu\text{m}$; loses N V): `4.37 h` (`3.09 h`) at $1500\,\mathrm{\AA}$; dual `F070LP+F100LP`: `9.14 h`.
   - $z=8.5$ `G140M/F100LP` (covers full DLA-masked $1300\text{--}1980\,\mathrm{\AA}$): `5.22 h` (`3.68 h`) at $m_{\rm AB}=25$, `699 h` (`469 h`) for `JADES-GS8-RL-1` ($m_{\rm AB}=27.72$).
   - Fixed-time `G140M` beats `G140H` by `1.28–1.42x` (`1.84–2.07x` with `G140H`'s $0.037\,\mu\text{m}$ chip gap on C IV) on wind-dominated older impostors (`t_q=6–20 Myr`), while on the metallicity-shifted `t_q=2.64 Myr` continuous PRISM impostor they are nearly tied (`0.96–1.04x` without gap, `1.17–1.21x` with gap).

4. **Remnant leakers & SPS systematics:** Neither full PRISM nor rest-UV stellar absorption constrains $f_{\rm esc}$ in `JADES-GS8-RL-1`-like remnant leakers (`Fisher sigma = 8.5–31.0`, `TPR = 0.00` without assuming $C_f = 1 - f_{\rm esc}$), and SPS model mismatch (binaries, rotation, $t_{\rm form}$, fast outflows) dominates over photon noise in both PRISM and gratings.

## Contents

- `solution.md` — full technical report
- `result.json`, `ISSUE.md`, `RESPONSE.md` — structured claim, issue body, and reviewer reply
- `full_prism_grating.py` — full pixel-level PRISM, continuous worst-case impostor optimizer, refined 5D Bayesian grid, and filter-specific grating suite
- `exposure_time.py` — Jakobsen et al. (2022) filter-specific JWST/NIRSpec SNR and exposure-time calculator
- `sb99_synth.py`, `uv_fesc_engine.py`, `run_experiments.py`, `fetch_bpass_fast.py`, `make_figures.py`, `requirements.txt`
- `results/{summary.json, contours.npz, exposure_table.json}`, `data/{sb99_sha256.txt, bpass_fast/*}`, `figures/fig1..fig5.png`

## Quick Reproduction

```bash
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
mkdir -p .tmp/sb99/full .tmp/sb99_ssp .tmp/results
curl -sL -o .tmp/sb99/galaxy.tar.gz https://massivestars.stsci.edu/starburst99/src/galaxy.tar.gz
tar -xzf .tmp/sb99/galaxy.tar.gz -C .tmp/sb99/full && rm -f .tmp/sb99/full/galaxy
python3 sb99_synth.py --sb99-dir .tmp/sb99/full --n-sub 16 --out-dir .tmp/sb99_ssp
python3 exposure_time.py --out-json results/exposure_table.json
python3 full_prism_grating.py --sb99-dir .tmp/sb99_ssp --bpass-dir data/bpass_fast --out-json .tmp/results/full_prism_grating.json --n-mc 200 --seed 42 --merge-into results
python3 make_figures.py --sb99-dir .tmp/sb99_ssp --bpass-dir data/bpass_fast --results-dir results --exp-json results/exposure_table.json --fig-dir figures
```
