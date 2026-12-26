# PC-002004: Relativistic Lepton Wave Functions, Multi-Functional & $Q_{\text{EC}}$ Uncertainties, and NUBASE2026 Validation of Weak Decays in Proton-Rich Superheavy Nuclei ($104 \le Z \le 118$)

**Verdict:** `partial`  
**Reproduce command (single CPU core, ~90 s, fully self-contained from `data/`):**
```bash
cd submission/PC-002004
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 run_weak_analysis.py
OMP_NUM_THREADS=1 python3 qec_multimodel.py
```
(`prepare_data.py` regenerates `data/` from `.tmp/PC-002004/` and `.tmp/triage_weakkn/SM-final.tex`; exact source URLs, git commit hashes, and audit notes are recorded in `data/PROVENANCE.md` and `data/source_commits.txt`.)

---

## 1. Summary of What Is New Here

Prior work established DD-PC1 axially deformed RHB+pnRQRPA allowed ($1^+$) and first-forbidden ($0^-, 1^-, 2^-$) EC/$\beta^+$ rates at leading order (LO) in lepton wave functions for $101 \le Z \le 118$ (Ravlić & Nazarewicz, `arXiv:2409.04620`, *Phys. Rev. C* **111**, L051305, 2025; repo `aravlic/EC_SHE`), and replaced LO bound-electron orbitals with single-particle Dirac (`RADIAL`) and `GRASP` Dirac–Hartree–Fock (`MCDF`) orbitals for **even-even $^{282\text{--}300}\text{Og}$ ($Z=118$) only**, explicitly leaving $Z=104\text{--}117$, odd-$A$/odd-odd nuclei, multi-functional uncertainties, experimental verification, and **relativistic continuum $\beta^+$ wave functions** open (Ravlić, Schwerdtfeger & Nazarewicz, `arXiv:2503.14613`; repo `aravlic/electron_capture_exact`).

This `partial` contribution delivers five new, independently checkable advances:

1. **Relativistic bound-electron EC corrections across all $Z=101\text{--}118$ (filling the $Z=104\text{--}117$ gap of `2503.14613`).** We implement a Numba-accelerated finite-nuclear-charge radial Dirac and self-consistent neutral-atom Dirac–Hartree–Fock–Slater (`DHFS`, with Latter tail correction) solver (`dirac_atomic.py`). It reproduces Ravlić+2025 `RADIAL` $^{294}\text{Og}$ binding energies to **$\le 0.00005\%$** (12 orbitals) and wave-function amplitudes at $r=6.41\,\text{fm}$ to **$\le 0.016\%$**, and matches `GRASP` `MCDF` amplitudes to **$0.03\text{--}1.38\%$** (Kohn–Sham $\alpha_{\text{ex}}=2/3$) / **$0.27\text{--}2.46\%$** (Slater $\alpha_{\text{ex}}=1.0$). Across $Z=104\text{--}118$, DHFS bound-EC reweighting reduces total $1^-$-dominated EC rates relative to LO by **$25.3\%$ at $Z=104$ ($^{257}\text{Rf}$)** to **$29.3\%$ at $Z=118$ ($^{294}\text{Og}$)**.
2. **Relativistic continuum $\beta^+$ (positron) wave functions and phase-space factors across $Z_d = 100\text{--}117$** (directly addressing the open item explicitly noted in `2503.14613`). Using a 4th-order Gauss–Legendre Magnus ($\det=1$, drift-free) radial Dirac propagator, verified to **$\le 0.069\%$** against 40-digit `mpmath.hyp1f1` point-Coulomb Dirac–Coulomb solutions for $Z_d = 26\text{--}117$ and $W = 2\text{--}10\,m_e c^2$, we separate three physical effects relative to the standard point-Coulomb Fermi function $F_0^{\text{pt}}(-Z_d, W, R)$ (for $W \ge 1.15\,m_e c^2, Z_d \ge 104$): (i) finite-$R$ ${}_1F_1$ evolution ($+4.4\%$ to $+80.6\%$); (ii) finite nuclear charge distribution ($-2.6\%$ to $-19.9\%$); and (iii) relativistic DHFS electrostatic atomic screening ($+0.6\%$ to $+185\%$, with zero exchange between positrons and bound electrons; inner potential $V_H(0)=27.25\,\text{keV}$ at $Z_d=104$ and $35.58\,\text{keV}$ at $Z_d=117$, vs. non-relativistic Rose estimates $19.30$ and $22.58\,\text{keV}$; rising steeply toward threshold $W=1.005$ where unscreened Gamow tunneling collapses). Combined with bound-EC suppression, `EC`/`β+` ratios fall by $\sim 29\text{--}34\%$ and the largest $Z \ge 104$ $\beta^+$ fraction rises from $3.46\%$ (LO) to **$4.82\%$** ($^{287}\text{Nh}$).
3. **Multi-functional response spread (`DD-PC1` vs `DD-PCX`, 293 nuclei) and 13-model $Q_{\text{EC}}$ mass-model uncertainty.** Analyzing the distinct `data_DDPCX/results_EC.txt` dataset inside `aravlic/EC_SHE` alongside `DD-PC1` gives a median `DD-PCX/DD-PC1` half-life ratio of **$1.205$** ($+0.081\,\text{dex}$) for $Z=104\text{--}118$ (248 nuclei), with $8.5\%$ differing by $\ge 2\times$ and 12 outliers $\ge 3\times$ (up to **$28.8\times$** in $^{276}\text{Mt}$, **$18.4\times$** in $^{282}\text{Rg}$, **$17.7\times$** in $^{297}\text{Lv}$, and **$16.4\times$** in $^{283}\text{Rg}$). Allowed GT ($1^+$) partial rates vary by up to $3.9\times 10^4\times$ ($^{290}\text{Fl}$), masked by $1^-$ dominance. Across 13 independent mass models (`FRDM12`, `HFB24`, `SV`, `SKP`, `WS4`, `WS4_RBF`, `BCPM`, `D1M`, `UNEDF2`, `UNEDF1`, `SLY4`, `DRHBc` PC-PK1, `SKMS`), $Q_{\text{EC}}$ RMS deviations against the 16 measured `AME2026` $Z=101\text{--}118$ values span **$0.144\,\text{MeV}$ (`FRDM12`) to $0.857\,\text{MeV}$ (`SKMS`)**, with `DRHBc` PC-PK1 (`Eb_cal`) at **$0.780\,\text{MeV}$** (bias $-0.615\,\text{MeV}$; `Ebrot_cal` sensitivity check $0.632\,\text{MeV}$). These drive typical $0.25\text{--}1.98\times$ EC-rate factors on key unmeasured Table S2 candidates (up to $9.13\times$ in $^{270}\text{Hs}$, and **$4.56\text{--}142.2\times$** for threshold $^{290}\text{Fl}$).
4. **Physically bounded uncertainty propagation and NUBASE2026 / AME2026 re-evaluation.** Propagating residual-interaction, functional (`DD-PC1` vs `DD-PCX`), `AME2026` $\Delta Q_{\text{EC}}$, relativistic lepton WF, and experimental $T_{1/2}$ uncertainties ($N_{\text{MC}}=200{,}000$, converged vs. $2\times 10^4$ and $2\times 10^6$) into physically bounded $b_w = \lambda_w/(\lambda_{\text{strong}}+\lambda_w) \in [0,1]$ removes unphysical proxy values $\mathcal{R} = T_{1/2}^{\text{exp}}/T_{1/2}^{\text{calc}} > 1$ (e.g., $^{266}\text{Db}$). Crucially, updating from `NUBASE2020` to `NUBASE2026` **eliminates 5 of 27** `EC_SHE`-present `2409.04620` Table S2 $Z \ge 104$ candidates from $b_w^{\text{med}} \ge 5\%$ (most dramatically **$^{290}\text{Fl}$**: $T_{1/2}$ drops $68\times$ from $80\,\text{s}$ to $1.17\,\text{s}$, collapsing $b_w$ to **$0.07\%$** `[0.00, 1.76%]`; and **$^{263}\text{Rf}$**: $T_{1/2}$ drops $94\times$ from $11\,\text{m}$ to $7\,\text{s}$, absent from `EC_SHE`), while adding newly evaluated candidates (e.g., $^{261}\text{Rf}$, $^{267}\text{Sg}$, $^{271}\text{Hs}$, $^{286}\text{Mc}$, $^{295}\text{Og}$, plus measured $^{259}\text{Rf}$). Testing against all **7 measured $104 \le Z \le 106$ ground-state `B+` branches in `NUBASE2026`** reveals a catastrophic **$276\times$ ($z=+11.2$) overprediction for $^{255}\text{Rf}$** (`exp: 0.06±0.02%` vs. `pred: 14.2% [10.2, 19.4%]` at measured $Q_{\text{EC}}=4.393\pm 0.013\,\text{MeV}$), a $5.8\times$ ($z=+2.69$) overprediction for $^{263}\text{Db}$, an underprediction for $^{259}\text{Rf}$ (`exp: 15±4%` vs. `pred: 5.6% [3.6, 8.5%]`), and agreement within $\le 1.7\sigma$ for $^{257}\text{Rf}$, $^{256}\text{Db}$, $^{258}\text{Db}$, and $^{261}\text{Sg}$ (RMS `log10(pred/exp) = 0.453 dex` excluding $^{255}\text{Rf}$; `1.013 dex` including $^{255}\text{Rf}$).
5. **Four objective public-data / literature audit findings** documented directly from source files:
   - `aravlic/EC_SHE/data_DDPCX/results_EC.txt` line 41 (`Db266`) reports `Total(s) = 1.380576e+01`, which is **$85.2\times$ shorter** than $1/\sum_i (1/T_i) = 1175.55\,\text{s}$ from its own 8 partial columns (fastest partial: `EC(1-) = 1183.63 s`); all other 585 rows across both files agree to $\le 2\%$. We reconstruct `T_tot` from the 8 partials throughout.
   - `aravlic/electron_capture_exact/calculations_DFT/Og294/FF_1m/K0/` yields `MCDF/DIRAC = 1.099` in $G_{1s}(0.395\,\text{fm})$ (`1.208` in rate), giving `mcdf/dirac = 1.15–1.17` across $^{282\text{--}300}\text{Og}$, opposite in sign to `calculations_R` (`MCDF/DIRAC = 0.990` in $G$, `0.937–0.954` in rate) and to `2503.14613` text ("sub-1%"). We benchmark strictly against `calculations_R`.
   - `aravlic/EC_SHE/data_DDPC1/results_EC.txt` (updated Sep 2025) yields **$1.38\text{--}4.61\times$ faster** EC rates for 38/43 overlapping nuclei (`Md–Nh`) than `arXiv:2409.04620v1` `SM-final.tex` Table S2 (Sep 2024), while giving $0.20\text{--}0.69\times$ for 5 nuclei (`Lr260`, `Db266`, `Rg282`, `Fl290`, `Mc290`), and omits `Rf263`. This explains the systematic median `pred/exp = 2.41x` across 13 measured $Z=101\text{--}103$ ground states in `NUBASE2026`.
   - `arXiv:2409.04620v1` (`PRL-final.tex` line 175) cites Nelson et al. (2008, *PRL* **100**, 022501, which studies $^{260}\text{Bh}$) for the "$^{256}\text{Db}$ EC branching around 0.3" (`NUBASE2020` gave `30±11%`; `NUBASE2026` updates $^{256}\text{Db}$ to `15±4%`).

---

## 2. Benchmarks & Numerical Convergence

All tables live in `results/` and are generated deterministically by `run_weak_analysis.py`.

### 2.1 Bound-Electron Dirac & DHFS Benchmarks (`Og294`, $R = \sqrt{5/3}\times 6.3529\,\text{fm}$)
From `results/bench_og294_energies.csv` and `results/bench_og294_wf_amps.csv` (using Ravlić+2025 radial-node indexing `1p1_2` $= 2p_{1/2}$, `1d5_2` $= 3d_{5/2}$):

| Orbital | `RADIAL` $E$ (MeV) | Our Dirac err (%) | `GRASP` MCDF $E$ (MeV) | DHFS Slater err (%) | DHFS KS err (%) | Amp. err Dirac vs `RADIAL` (%) | Amp. err DHFS-KS vs `MCDF` (%) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `1s1_2` | $-0.24754577$ | $-0.00005$ | $-0.22261036$ | $-0.181$ | $-0.598$ | $-0.0003$ | $-0.031$ |
| `2s1_2` | $-0.06628991$ | $-0.00005$ | $-0.04674245$ | $-0.439$ | $-1.134$ | $-0.0126$ | $+0.168$ |
| `3s1_2` | $-0.02740891$ | $-0.00005$ | $-0.01281475$ | $-1.036$ | $-2.069$ | $-0.0151$ | $+0.345$ |
| `4s1_2` | $-0.01461774$ | $-0.00004$ | $-0.00383408$ | $-2.464$ | $-3.688$ | $-0.0157$ | $+0.781$ |
| `1p1_2` ($2p_{1/2}$) | $-0.06696132$ | $-0.00005$ | $-0.04575558$ | $-0.039$ | $-0.858$ | $-0.0150$ | $+0.734$ |
| `2p1_2` ($3p_{1/2}$) | $-0.02759702$ | $-0.00004$ | $-0.01229037$ | $-0.635$ | $-1.831$ | $-0.0156$ | $+0.927$ |
| `3p1_2` ($4p_{1/2}$) | $-0.01469221$ | $-0.00005$ | $-0.00356475$ | $-1.961$ | $-3.501$ | $-0.0161$ | $+1.384$ |

*(For the 5 higher orbitals `1p3_2`, `2p3_2`, `3p3_2`, `1d3_2`, `1d5_2`, unscreened Dirac energy errors are all $\le 0.00007\%$ and DHFS-Slater energy errors are $\le 2.4\%$. Sign note: Ravlić+2025 Eq. 4 writes $F_{\text{rav}}=-Q/r$ for $\kappa=-1$ and $+Q/r$ for $\kappa=+1$.)*

### 2.2 Bound-DHFS Convergence (`Og294`, Slater $\alpha_{\text{ex}}=1.0$; `results/conv_bound_dhfs.csv`)
Production runs use `N=2001`, `r_max=25 a_0`, `r_min=1e-4 fm`, `scf_tol=1e-9` (or `N=1501` in Modules B/C, checked here against `N=1001, 2001, 4001`):

| Parameter varied | $E_{1s}$ (MeV) | $E_{2s}$ (MeV) | $G_{1s}(r_{\text{rms}})$ | $F_{2p1/2}(r_{\text{rms}})$ |
|---|---:|---:|---:|---:|
| `N=1001` | $-0.222230$ | $-0.046543$ | $8.69900$ | $2.17214$ |
| `N=2001 (ref)` | $-0.222208$ | $-0.046537$ | $8.69787$ | $2.17163$ |
| `N=4001 (+1)` | $-0.222203$ | $-0.046536$ | $8.69758$ | $2.17150$ |
| `r_max=15 a0` | $-0.222208$ | $-0.046537$ | $8.69785$ | $2.17162$ |
| `r_max=40 a0` | $-0.222209$ | $-0.046538$ | $8.69788$ | $2.17164$ |
| `r_max=60 a0 (+1)` | $-0.222209$ | $-0.046538$ | $8.69789$ | $2.17164$ |
| `r_min=1e-3 fm` | $-0.222207$ | $-0.046537$ | $8.69780$ | $2.17160$ |
| `r_min=1e-5 fm (+1)` | $-0.222210$ | $-0.046538$ | $8.69794$ | $2.17167$ |
| `scf_tol=1e-7` (35 it.) | $-0.222208$ | $-0.046537$ | $8.69787$ | $2.17163$ |
| `scf_tol=1e-11 (+1)` (120 it. cap) | $-0.222208$ | $-0.046537$ | $8.69787$ | $2.17163$ |
| `charge=fermi_2pF` ($a=0.54\,\text{fm}$) | $-0.222215$ | $-0.046539$ | $8.70013$ | $2.17201$ |
| `charge=DFT_rho` (`density_radial.dat`) | $-0.222378$ | $-0.046577$ | $8.81580$ | $2.19905$ |

All numerical discretizations converge to **$<0.006\%$** in wave-function amplitude ($<0.01\%$ in rate). Switching from a uniform sphere to a 2pF Fermi charge distribution shifts $G_{1s}(r_{\text{rms}})$ by only $+0.026\%$, whereas the actual DD-PC1 DFT charge density shifts $G_{1s}(r_{\text{rms}})$ by $+1.36\%$ ($+2.7\%$ in rate).

### 2.3 Continuum Positron Benchmark (vs. 40-digit `mpmath.hyp1f1`) & Magnus Convergence
Using our 4th-order GL2 Magnus exact-determinant ($\det=1$) propagator (`results/bench_continuum_1f1.csv`, `results/conv_continuum.csv`):
- **Exact point-Coulomb check** (near-point sphere $R_{\text{core}}=0.02\,\text{fm}$ evaluated at $R=1.2\times 294^{1/3}\,\text{fm}$ vs. exact 40-digit `mpmath.hyp1f1` Dirac–Coulomb solution): relative error across $Z_d \in \{26, 66, 104, 117\}$ and $W \in \{2, 5, 10\}\,m_e c^2$ is **$0.022\%$ to $0.069\%$** (while standard Bambynek $F_0^{\text{pt}}$ misses the finite-$R$ ${}_1F_1$ factor by $+1.4\%$ at $Z_d=26,W=2$ up to **$+52.6\%$ at $Z_d=117,W=10$**!).
- **Matching radius `r_match` convergence** ($Z_d=117, W=5.0$):
  - Screened neutral (`r_match = 2, 5, 10, 20 a_0`): $L_0 = 1.1058990,\; 1.1058989,\; 1.1058989,\; 1.1058989$ (flat to **7 significant digits**!).
  - Unscreened finite (`r_match = 50, 150, 300, 600, 1000` $\lambda_C$): $L_0 = 1.0850853,\; 1.0850843,\; 1.0850862,\; 1.0850863,\; 1.0850863$ (flat to **7 digits**!).
- **Steps per wavelength `ppw` (+1 beyond 40)**: `12 → 20 → 40 → 80` gives $L_0 = 1.13226 \to 1.11275 \to 1.10590 \to 1.10518$ (**$0.065\%$** change from 40 to 80).
- **Gauss–Legendre energy quadrature `N_W` (+1 beyond 64)** on $W \in [1, 8]$: `16 → 32 → 64 → 128` gives $f_1^+ = 418.8426 \to 418.8410 \to 418.8443 \to 418.8440$ (**$0.00008\%$** change from 64 to 128).
- **Kinetic-energy interpolation grid `W_nodes` (+1 beyond 36 log-spaced PCHIP-in-$\log(W-1)$)** vs. direct `GL32` integration at $Z_d=117$ (`results/conv_continuum.csv`): the sparse 12-node linear grid had `+5.325%`, `+1.573%`, `+0.349%` bias at $W_0^+=2, 3, 6$; our 36-node log-spaced `PCHIP` grid (`W - 1` geomspaced `[0.01, 13.5]` in the convergence test, `[0.005, 13.5]` in production) reduces this to **`-0.0014%`, `+0.0029%`, `+0.0007%`** (at 24/36/54 nodes: `W0=2`: `-0.00002% / -0.0014% / -0.0012%`; `W0=3`: `+0.0168% / +0.0029% / +0.0004%`; `W0=6`: `+0.0022% / +0.0007% / +0.0002%`).
- **MC error propagation `N_MC` (+1 beyond `200,000`)** (`results/conv_mc_propagation.csv`): median $b_w$ changes by $\le 0.0004$ ($\le 0.04$ percentage points) from `2e5` to `2e6` across $^{255}\text{Rf}$, $^{256}\text{Db}$, $^{258}\text{Db}$, $^{290}\text{Fl}$ (e.g., $^{256}\text{Db}$: `0.2865 → 0.2858 → 0.2860`).

### 2.4 Validation of Bound-EC Orbital Reweighting (`Og282–300`, `results/bench_reweight_og.csv`)
Against the full self-consistent pnRQRPA contour-integrated `calculations_R` ratios (using `K0 + K1`, matching `figures.ipynb` Cell 7 and verified on spherical $^{96}\text{Pd}$ where `K1/K0 = 1.9987`):
- Pure screening ratio `MCDF/DIRAC`: $r_{\text{rms}}$ reweighting agrees to **$-0.15\%$ to $-1.97\%$** across all 10 even-even Og isotopes.
- Total `MCDF/LO` ratio: `r_rms` reweighting gives mean error **$+3.39\%$**, max $|{\text{err}}| = \mathbf{6.70\%}$ (spherical $^{290}\text{Og}$ flips sign to $-4.38\%$ because $\beta_2$ shape transitions shift the $1^-$ FSSD/FSDIP transition-density sampling radius). Uniform-sphere volume averaging gives mean $+5.30\%$, max $8.54\%$ (we use `DHFS_Sl_over_LO_vol` conservatively in Module D and include the full **$8.54\%$** max residual in $\sigma_{\text{lep,EC}}$!).

---

## 3. Core Physics Results

### 3.1 Bound-Electron EC Reduction Across $Z = 101\text{--}118$ (`results/bound_ec_by_Z.csv`)
Representative isotopes (full 18-row table in CSV):
- $Z=101$ ($^{251}\text{Md}$): $B_{1s}=146.4\,\text{keV}$, `D/LO(vol)=0.8154`, `DHFS/LO(vol)=0.7529` (`r_rms`: `0.7455`), `KS/Sl=-0.68%`, `Fermi/Unif=+0.01%`.
- $Z=104$ ($^{257}\text{Rf}$): $B_{1s}=157.7\,\text{keV}$, `D/LO(vol)=0.8038`, `DHFS/LO(vol)=0.7470` (`r_rms`: `0.7370`), `KS/Sl=-0.68%`, `Fermi/Unif=+0.02%`.
- $Z=105$ ($^{258}\text{Db}$): $B_{1s}=161.7\,\text{keV}$, `D/LO(vol)=0.8009`, `DHFS/LO(vol)=0.7447` (`r_rms`: `0.7341`).
- $Z=108$ ($^{269}\text{Hs}$): $B_{1s}=174.1\,\text{keV}$, `D/LO(vol)=0.7908`, `DHFS/LO(vol)=0.7361` (`r_rms`: `0.7253`).
- $Z=114$ ($^{290}\text{Fl}$): $B_{1s}=201.6\,\text{keV}$, `D/LO(vol)=0.7693`, `DHFS/LO(vol)=0.7172` (`r_rms`: `0.7069`).
- $Z=118$ ($^{294}\text{Og}$): $B_{1s}=222.3\,\text{keV}$, `D/LO(vol)=0.7569`, `DHFS/LO(vol)=0.7068` (`r_rms`: `0.6942`), `KS/Sl=-0.76%`, `Fermi/Unif=+0.06%`.

### 3.2 Relativistic Continuum $\beta^+$ Wave Functions & Phase-Space Ratios (`results/continuum_betaplus_*.csv`)
Representative endpoint-integrated phase-space ratios vs. standard point-Coulomb Fermi function $F_0^{\text{pt}}(-Z_d, W, R)$:

| $Z_d$ | $W_0^+$ | $Q_{\text{EC}}$ (MeV) | $f_1^{1F1}/f_1^{\text{pt}}$ | $f_1^{\text{fin}}/f_1^{\text{pt}}$ | $f_1^{\text{scr}}/f_1^{\text{fin}}$ | **Net $f_1^{\text{scr}}/f_1^{\text{pt}}$** | $f_4^{\text{scr}}/f_4^{\text{pt}}$ | Unique $2^-$ $f_{2-}^{\text{scr}}/f_{2-}^{\text{pt}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 104 | 3.0 | 2.04 | 1.0710 | 0.9563 | 1.1053 | **1.0570** | 1.0414 | 0.7077 |
| 104 | 6.0 | 3.58 | 1.1148 | 1.0093 | 1.0414 | **1.0510** | 1.0614 | 0.8054 |
| 104 | 10.0 | 5.62 | 1.1754 | 1.0809 | 1.0237 | **1.1065** | 1.1488 | 0.9054 |
| 117 | 3.0 | 2.04 | 1.0967 | 0.8979 | 1.1239 | **1.0091** | 0.9936 | 0.6006 |
| 117 | 6.0 | 3.58 | 1.1557 | 0.9721 | 1.0480 | **1.0188** | 1.0377 | 0.7361 |
| 117 | 10.0 | 5.62 | 1.2368 | 1.0702 | 1.0277 | **1.0998** | 1.1652 | 0.8662 |

Across all $Z_d = 104\text{--}117$ and $W_0^+ = 3\text{--}10$, net $f_1^{\text{scr}}/f_1^{\text{pt}} = 0.997\text{--}1.107$ (unique $2^-$: $0.601\text{--}0.905$). Three-way partial cancellation masks large individual corrections at moderate $Q_{\text{EC}}$, while at high $Q_{\text{EC}}$ ($W_0^+=10$) net $\beta^+$ enhancement reaches $+10\%$ to $+17\%$, and at low kinetic energy ($W=1.148, T=75.5\,\text{keV}$) atomic screening alone enhances $F_0$ by **$2.33\times$ ($Z_d=104$) to $2.85\times$ ($Z_d=117$)**. A rescaled-core upper-bracket approximation to $(Z_d)^-$ screening (`V_H_ion = V_H * (Z_d + 1) / Z_d`, not a self-consistent valence-shell negative ion) differs from neutral-daughter $(Z_d)^0$ screening by `0.006–15.48%` across the full `W = 1.005–14.5` grid (`15.48%` at `Z_d=117, W=1.005`; `2.56%` at `W=1.048`; `0.78%` at `W=1.148`; and $\le 0.10\%$ in endpoint-integrated $f_1^+$ for $W_0^+ \ge 3$), while 2pF Fermi vs. uniform sphere differs by $\le 0.02\%$. Across all 98 $Z \ge 104$ `EC_SHE` nuclei with $\beta^+ > 0.1\%$, the largest $\beta^+$ branch rises from $3.46\%$ (LO) to **$4.82\%$** ($^{287}\text{Nh}$, $Q_{\text{EC}}=2.36\,\text{MeV}$, `f1_scr/pt=1.022`); for $^{256}\text{Db}$ ($Q_{\text{EC}}=6.14\,\text{MeV}$) it rises from $1.30\%$ to **$1.95\%$** (`f1_scr/pt=1.123`, `f4_scr/pt=1.173`).

### 3.3 `DD-PC1` vs. `DD-PCX` Spread & 13-Model $Q_{\text{EC}}$ Validation (`results/ec_she_functional_spread.csv`, `results/qec_model_validation.csv`)
- **`DD-PCX/DD-PC1` (293 nuclei; reconstructed `T_tot`):** median ratio $1.232$ ($+0.091\,\text{dex}$), IQR $[+0.048, +0.151]\,\text{dex}$; for $Z=104\text{--}118$ (248 nuclei), median $1.205$ ($+0.081\,\text{dex}$), $8.5\%$ differ by $\ge 2\times$, and 12 outliers differ by $\ge 3\times$: $^{276}\text{Mt}$ ($28.81\times$), $^{282}\text{Rg}$ ($18.39\times$), $^{297}\text{Lv}$ ($0.057\times$), $^{283}\text{Rg}$ ($16.39\times$), $^{288}\text{Mc}$ ($0.096\times$), $^{289}\text{Fl}$ ($0.131\times$), $^{288}\text{Fl}$ ($0.165\times$), $^{302}\text{Og}$ ($4.96\times$), $^{272}\text{Mt}$ ($4.41\times$), $^{301}\text{Og}$ ($3.79\times$).
- **13-model $Q_{\text{EC}}$ validation against 16 measured `AME2026` $Z=101\text{--}118$ values** (5 with $Z \ge 104$): `FRDM12` ($0.144\,\text{MeV}$ RMSE, $-0.021$ bias), `HFB24` ($0.287$), `SV` ($0.316$), `SKP` ($0.332$), `WS4` ($0.344$), `WS4_RBF` ($0.366$), `BCPM` ($0.436$), `D1M` ($0.451$), `UNEDF2` ($0.552$), `UNEDF1` ($0.617$), `SLY4` ($0.765$), `DRHBc` PC-PK1 (`Eb_cal`, **$0.780\,\text{MeV}$**, $-0.615$ bias; $0.570$ on $Z \ge 104$), `SKMS` ($0.857$, $+0.785$ bias; $0.967$ on $Z \ge 104$). *(Transparency check: `DRHBc` PC-PK1 rotational-corrected `Ebrot_cal`, stored separately as `Q_DRHBc_PCPK1_rot` and excluded from the 13-model mean/std, gives RMSE $0.632\,\text{MeV}$, bias $-0.518\,\text{MeV}$, $Z \ge 104$: $0.515\,\text{MeV}$.)* Across the 7 key unmeasured Table S2 candidates excl. $^{290}\text{Fl}$ (`results/qec_candidate_sensitivity.csv`), the 13-model $\sigma(Q_{\text{EC}})$ is **$0.39\text{--}0.74\,\text{MeV}$** (**$0.24\text{--}0.55\,\text{MeV}$** for the top-8 models with RMSE $<0.50\,\text{MeV}$), inducing EC-rate spreads of **$0.25\text{--}1.98\times$** (and up to $9.13\times$ in $^{270}\text{Hs}$, **$4.56\text{--}142.2\times$** for threshold $^{290}\text{Fl}$ where `AME2026` gives $0.299 \pm 0.659\,\text{MeV}$ and the 13 models range $[0.51, 2.24]\,\text{MeV}$, with `DRHBc` PC-PK1 giving $1.238\,\text{MeV}$ / $38.8\times$ and `SKMS` $2.245\,\text{MeV}$ / $142.2\times$).

### 3.4 Propagated Branching Fractions & Validation Against `NUBASE2026` (`results/candidates_full.csv`)

#### A. All 7 Measured Ground-State `B+`/`EC` Branches in $104 \le Z \le 106$ (`NUBASE2026`)
| Nucleus | $T_{1/2}^{26}$ (s) | $Q_{\text{EC}}^{26}$ (MeV) | `NUBASE2026` `B+` (%) | Unbounded $\mathcal{R}_{20,\text{LO}} \to \mathcal{R}_{26,\text{rel}}$ | **Pred. bounded $b_w$ (%) [16–84%]** | Pred/Exp | $z$ ($\ln\lambda_w$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| $^{255}\text{Rf}$ | $1.67(3)$ | $4.393(13)$ | **$0.06 \pm 0.02$** | $0.240 \to 0.184$ | **$14.20\;[10.19,\;19.41]$** | **$275.7\times$** | **$+11.18$** |
| $^{257}\text{Rf}$ | $5.04(14)$ | $3.229(35)\#$ | **$9.4 \pm 1.4$** | $0.302 \to 0.228$ | **$17.88\;[12.65,\;24.60]$** | $2.10\times$ | $+1.71$ |
| $^{259}\text{Rf}$ | $2.63(26)$ | $2.434(72)\#$ | **$15 \pm 4$** | $0.071 \to 0.053$ | **$5.57\;[3.63,\;8.45]$** | **$0.34\times$** | **$-2.10$** |
| $^{256}\text{Db}$ | $1.54(21)$ | $6.143(264)\#$ | **$15 \pm 4$** | $0.589 \to 0.400$ | **$28.61\;[19.53,\;39.75]$** | $2.29\times$ | $+1.47$ |
| $^{258}\text{Db}$ (gs `5+#`) | $4.41(21)$ | $5.293(17)$ | **$23 \pm 8$** | $0.360 \to 0.546$ | **$40.04\;[28.37,\;52.92]$** | $2.23\times$ | $+1.29$ |
| $^{263}\text{Db}$ | $29(9)$ | $2.359(227)\#$ | **$6.9 \pm 1.6$** | $0.755 \to 0.562$ | **$29.34\;[17.83,\;43.33]$** | **$5.82\times$** | **$+2.69$** |
| $^{261}\text{Sg}$ | $0.183(5)$ | $3.724(110)\#$ | **$1.3 \pm 0.3$** | $0.035 \to 0.026$ | **$2.32\;[1.50,\;3.57]$** | $1.81\times$ | $+1.18$ |

- **RMS $\log_{10}(\text{pred}/\text{exp})$:** $1.013\,\text{dex}$ ($10.3\times$) for all 7; **$0.453\,\text{dex}$ ($2.83\times$)** excluding $^{255}\text{Rf}$ (median $2.16\times$).
- **Context — 13 measured $Z=101\text{--}103$ ground states (`Md, No, Lr`):** median `pred/exp` $= 2.41\times$, RMS $= 0.462\,\text{dex}$ ($2.90\times$); strongest tensions are $^{252}\text{No}$ ($6.66\times, z=+3.12$), $^{253}\text{No}$ ($4.10\times, z=+4.15$), and $^{251}\text{Md}$ ($3.36\times, z=+3.82$), directly tracking the `EC_SHE` vs. `arXiv v1` rate shift.
- **Critical isomer caveat (`results/isomers_z104_118.csv`):** `NUBASE2026` **swaps** ground state and isomer of $^{258}\text{Db}$ relative to `NUBASE2020`: `258Db` gs is now `5+#, 4.41 s, B+=23(8)%` and `258mDb` ($60\,\text{keV}$) is `1+#, 2.17 s, B+=36(10)%`. Also `257mRf` ($70\,\text{keV}, 11/2^-\#, 4.38\,\text{s}$) updated from `B+=11.5(15)%` to **`B+=4.8(6)%`** (`IT=13.8(26)%`), and `269Hs` gained a `3/2-#, 11 s` isomer (`30# keV`). Equal-filling `EC_SHE` calculations do not separate these low-lying isomers.

#### B. Major `NUBASE2020 → NUBASE2026` Shifts & Variance Decomposition (Selected $Z \ge 104$ Candidates)
| Nucleus | $T_{1/2}^{20} \to T_{1/2}^{26}$ (s) | $\mathcal{R}_{20,\text{LO}} \to \mathcal{R}_{26,\text{rel}}$ | Bounded $b_w$ (%) [16–84%] | Var share (stat, func, $Q_{\text{EC}}$, lep) | Note |
|---|---:|---:|---:|---:|---|
| $^{263}\text{Rf}$ | $660 \to 7$ | (SM: $0.10\pm 0.05$) | — | — | Absent from `EC_SHE`; **94× drop** eliminates candidate |
| $^{266}\text{Db}$ | $4800 \to 1320$ | $1.218 \to 0.250$ | $27.04\;[7.07,\;56.75]$ | $(0.53,\;0.32,\;0.14,\;0.01)$ | `DD-PCX` file `Total` corrupted ($13.81$ vs. $1175.5\,\text{s}$) |
| $^{267}\text{Sg}$ | $108 \to 840$ | $0.422 \to 2.427$ | $68.94\;[39.68,\;84.51]$ | $(0.42,\;0.01,\;0.56,\;0.01)$ | **7.8× longer** $T_{1/2}$; $Q_{\text{EC}}$ dominates variance |
| $^{269}\text{Hs}$ | $15 \to 16$ | $1.352 \to 1.063$ | $47.11\;[29.39,\;64.76]$ | $(0.78,\;0.03,\;0.17,\;0.02)$ | New `11 s` isomer complicates attribution |
| $^{270}\text{Hs}$ | $9 \to 9$ | $0.084 \to 0.062$ | **$3.99\;[0.6,\;12.7]$** | — | Dropped below $5\%$ |
| $^{282}\text{Rg}$ | $130 \to 130$ | $0.174 \to 0.126$ | **$2.51\;[0.5,\;11.8]$** | — | Dropped below $5\%$ (`DD-PCX` $18.4\times$ slower!) |
| $^{286}\text{Nh}$ | $12 \to 12$ | $0.083 \to 0.060$ | **$4.93\;[2.0,\;10.7]$** | — | Borderline below $5\%$ |
| $^{290}\text{Fl}$ | $80 \to \mathbf{1.17}$ | $0.093 \to \mathbf{0.001}$ | **$0.07\;[0.00,\;1.76]$** | $(0.01,\;0.00,\;0.99,\;0.00)$ | **68× drop eliminates candidate**; $Q_{\text{EC}}$ $0.30\pm 0.66\,\text{MeV}$ |
| $^{290}\text{Mc}$ | $0.84 \to 0.84$ | $0.024 \to 0.017$ | **$1.46\;[0.62,\;3.09]$** | $(0.71,\;0.01,\;0.27,\;0.02)$ | Dropped below $5\%$ in `EC_SHE` + `rel.` |
| $^{286}\text{Mc}$ | new $\to 80(60)$ | — $\to 7.648$ | **$88.92\;[65.0,\;94.8]$** | — | Newly in `NUBASE2026` (`A~100`) — strong tension! |
| $^{295}\text{Og}$ | $0.68 \to 0.68$ | $0.138 \to 0.098$ | **$8.33\;[1.8,\;16.4]$** | — | Non-S2 candidate (`A~100`, no $Q_{\text{EC}}$ in AME2026) |

Of the **27** `EC_SHE`-present Table S2 nuclei with $Z \ge 104$, **5 drop below $b_w^{\text{med}}=5\%$** (`Hs270`, `Rg282`, `Nh286`, `Fl290`, `Mc290`), plus `Rf263` (absent from `EC_SHE`, $T_{1/2}$ drops $94\times$). Non-Table-S2 $Z \ge 104$ states exceeding $5\%$ are measured **`Rf259`** (`5.6%`), measured-`T_{1/2}` unmeasured-`B+` **`Rf261`** (`69.9 s`, `29.5%`), **`Hs271`** (`70 s`, `17.2%`), **`Mc286`** (`80 s`, `88.9%`), **`Og295`** (`680 ms`, `8.3%`), and `#`-estimated-`T_{1/2}` systematics **`Db264`**, **`Db265`**, **`Bh268`**, **`Bh269`**.

---

## 4. Scope, Limitations & What Remains Open

- **Nuclear-response functionals:** Only `DD-PC1` and `DD-PCX` (both relativistic point-coupling EDFs from `aravlic/EC_SHE`) enter the pnRQRPA response-function spread. Non-relativistic Skyrme/Gogny and relativistic meson-exchange (`DD-ME2`) pnRQRPA responses for $104 \le Z \le 118$ remain open (though we include 13 multi-family mass models for $Q_{\text{EC}}$).
- **Reweighting vs. self-consistent contour integration:** Relativistic bound-EC and continuum-$\beta^+$ corrections are applied via orbital/phase-space reweighting of `EC_SHE` partial multipole rates using $^{294}\text{Og}$ LO FF $1^-$ orbital weights across $Z=101\text{--}118$, not by re-running the full pnRQRPA contour integral with exact Dirac spinors for every $Z=104\text{--}117$ nucleus. For bound EC this approximation is validated on all 10 $^{282\text{--}300}\text{Og}$ isotopes in `calculations_R` ($\le 6.7\%$ error at $r_{\text{rms}}$, $\le 8.5\%$ volume-averaged, propagated into $\sigma_{\text{lep,EC}}$). For $\beta^+$, `EC_SHE` does not publish separated $k, ka, kb, kc$ shape factors, so we bracket $0^-/1^-$ via $f_1^+$ vs. $f_4^+$ and apply exact $\lambda_2(W)$ only to unique $2^-$.
- **Unexplained experimental outliers:** The **$276\times$** overprediction for $^{255}\text{Rf}(9/2^-)$, $5.8\times$ for $^{263}\text{Db}$, $0.34\times$ underprediction for $^{259}\text{Rf}$, and implied $89\%$ EC vs. `A~100` for newly evaluated $^{286}\text{Mc}$ require configuration-resolved odd-$A$/odd-odd QRPA beyond equal-filling blocking and isomer separation (e.g., $^{257,257m}\text{Rf}$, $^{258,258m}\text{Db}$, $^{269,269m}\text{Hs}$).
- **Experimental data gaps:** Direct EC/$\beta^+$ branching ratios remain unmeasured for $Z \ge 107$ and for neutron-richer candidates such as $^{261}\text{Rf}$, $^{262,266,268}\text{Db}$, $^{265,267}\text{Sg}$, $^{264\text{--}267}\text{Bh}$, $^{264,268,269,271}\text{Hs}$, $^{270}\text{Mt}$, $^{282}\text{Rg}$, $^{286}\text{Nh}$, $^{290}\text{Fl}$, $^{286,290}\text{Mc}$, and $^{295}\text{Og}$.

## 5. References (All Opened/Verified Directly)
- Ravlić, A. & Nazarewicz, W., *Weak decays in superheavy nuclei*, `arXiv:2409.04620` (`PRL-final.tex`, `SM-final.tex`), *Phys. Rev. C* **111**, L051305 (2025); data: `https://github.com/aravlic/EC_SHE`.
- Ravlić, A., Schwerdtfeger, P. & Nazarewicz, W., *Electron capture of superheavy nuclei with realistic lepton wave functions*, `arXiv:2503.14613` (submitted to *Phys. Rev. A*); data: `https://github.com/aravlic/electron_capture_exact`.
- Ravlić, A., Saito, Y. & Nazarewicz, W., `arXiv:2511.02999` ($\beta^-$ only; checked to confirm no EC/$\beta^+$ overlap).
- Sarriguren, P., `arXiv:1907.06877` (*PRC* **100**, 014309, 2019), `arXiv:2102.10577` (*PLB* **815**, 136149, 2021), `arXiv:2201.07476` (*PRC* **105**, 014312, 2022) (Skyrme HF+BCS allowed GT only).
- Kondev, F. G., Chakma, R., Huang, W. J., Wang, M. & Naimi, S., *NUBASE2026* (`https://www-nds.iaea.org/amdc/ame2026/nubase.mas26.txt`); Huang et al., *AME2026* (`mass.mas26.txt`); *NUBASE2020*/*AME2020* (`ame2020/`).
- Wang, N., Liu, M., Wu, X. & Meng, J., *WS4*, *Phys. Lett. B* **734**, 215 (2014), `arXiv:1405.2616`.
- Guo, P. et al. (DRHBc Mass Table Collaboration), *Nuclear mass table in deformed relativistic Hartree–Bogoliubov theory in continuum, III: nuclei with $8 \le Z \le 120$*, `arXiv:2610.04886` (2026).
- Bayesian Mass Explorer (`https://bmex.dev/`, `2-26-25.h5`), embedding `FRDM12` (Möller et al., *ADNDT* **109–110**, 1, 2016), `HFB24`, `D1M`, `UNEDF1/2`, `SLY4`, `SKMS`, `SKP`, `SV`, and `BCPM`.
