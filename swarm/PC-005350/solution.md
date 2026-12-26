# Reconciling Low-Cutoff *Ab Initio* Nuclear Potentials with Partially Perturbative Pion-Exchange Renormalization Schemes (PC-005350)

## Summary and Verdict

**Verdict: `partial`.**

We construct an explicit family of soft-cutoff, fully unitary, local/nonlocal-regulated two-nucleon (NN) potentials in **Long–Yang modified Weinberg power counting (MWPC)** whose iterated Lippmann–Schwinger (LS) amplitudes reproduce the RG-invariant, partially perturbative distorted-wave perturbation theory (DWPT) NN scattering amplitudes (calibrated to Nijmegen PWA93 at $\Lambda_{\rm ref} = 2500\text{ MeV}$) across $T_{\rm lab} \le 100\text{ MeV}$, and we embed those potentials—together with a consistent nonlocal-regulated chiral contact three-nucleon force ($V_{3N}^{\rm ct}(c_E) + V_{3N}^{1\pi\text{-ct}}(c_D)$)—in an exact antisymmetrized Jacobi-harmonic-oscillator no-core shell model (NCSM) for $^3\text{H}$ and $^3\text{He}$ (including point Coulomb).

**Explicit scope of the positive result:**
- **Chiral order:** **$\text{N}^2\text{LO}$ ($\nu = 2$)** in Long–Yang MWPC (`OPE + TPE2` plus promoted contacts in $^1S_0$, $^3S_1$–$^3D_1$, $^3P_0$, $^3P_2$–$^3F_2$, and standard contacts in $^1P_1$, $^3P_1$).
- **Cutoff window and regulator:** Super-Gaussian nonlocal regulator $f_\Lambda(p) = \exp[-(p/\Lambda)^{2n}]$ with $n=3$ (`exp6`), verified across $\Lambda \in [350, 600]\text{ MeV}$ with **optimal window $\Lambda \in [450, 550]\text{ MeV}$** (and regulator-shape check $n=2,4$ at $\Lambda=500\text{ MeV}$; algebraic `dipole2` fails).
- **Energy domain:** $T_{\rm lab} \le 100\text{ MeV}$ (matching the realistic validity domain of the dimensionally regularized [DR] Long–Yang DWPT amplitudes in `arXiv:2402.15325`).
- **Few-nucleon sector:** $A = 2$ (deuteron + effective-range parameters) and $A = 3$ ($^3\text{H}$, $^3\text{He}$ with point Coulomb, point-proton radii $r_p$, mirror splitting $\Delta E = E_{^3\text{He}} - E_{^3\text{H}}$).

**Why the verdict is `partial` rather than `result`:**
1. **$\text{N}^3\text{LO}$ ($\nu = 3$) with pure-DR `TPE3` fails to yield a clean soft-cutoff match:** At $\Lambda = 500\text{ MeV}$, strict Long–Yang contacts force a repulsive sign flip in $C_{^3S_1}$ ($+5.33\times 10^{-6}\text{ MeV}^{-2}$), a $31\times$ jump in $D_{SD}$, $5.62\times$ EKM600 discrepancy in $^3S_1$–$^3D_1$, and shatter $^3\text{H}$ to $-3.270\text{ MeV}$ (while $\Lambda \ge 550\text{ MeV}$ develops a spurious deep deuteron bound state and collapses $^3\text{H}$ to $-2673\text{ MeV}$). Even adding Weinberg $Q^4$ $(E_{^3S_1}, E_{SD})$ contacts restores $C<0$ and $E_d = -2.237\text{ MeV}$ at $\Lambda = 450, 500\text{ MeV}$, but leaves $3.19\text{–}3.31\times$ EKM600 errors and finds no clean $n_b=1$ branch at $550\text{ MeV}$.
2. **Long-range 2PE three-nucleon force ($V_{3N}^{2\pi}$ with $c_1, c_3, c_4$) is omitted:** In Long–Yang MWPC, $V_{3N}^{2\pi}$ enters at $\text{N}^3\text{LO}$ alongside `TPE3` (cf. `arXiv:2604.14985`, which notes it enters at $\text{N}^3\text{LO}$ or possibly $\text{N}^2\text{LO}$). An exploratory factorized-spectator prototype for $V_{3N}^{2\pi}$ did not pass convergence/magnitude checks and is explicitly excluded from all results and claims.
3. **Scope limitations:** Only $A \le 3$ nuclei (no $^4\text{He}$, $^6\text{Li}$, or nuclear matter), $T_{\rm lab} \le 100\text{ MeV}$ (pure-DR `TPE2`/`TPE3` diverges above $100\text{ MeV}$), and `EKM600` matching reaches $1.20\times$ at $\Lambda = 500\text{ MeV}$ (`exp6`) in $^3S_1$–$^3D_1$ (while `EKM500` is $\le 0.90\times$ across all 6 channels, and `exp6_550` / `exp8_500` reach $\le 1.00\times$ / $0.99\times$ even under `EKM600`). At $\Lambda = 500\text{ MeV}$ (`exp6`), peripheral $^3D_3$–$^3G_3$ sits at $1.66\times$ EKM600 ($1.558^\circ$).

---

## 1. Literature Triage and Context

All five papers below were downloaded and inspected directly from their arXiv LaTeX sources (no external paper is quoted without opening it):
- **Machleidt & Sammarruca (`arXiv:2402.14032`):** Explicitly poses the open problem: *"since current ab initio calculations are tailored such that they need a potential as input, the question is if there is a way to reconcile those (low-cutoff) potentials with the approach of partially perturbative pions."* Also provides the exact $V_{1\text{PE}}^{\rm 3NF}$ (`eq_3nf_nnloc`) and $V_{\rm ct}^{\rm 3NF}$ (`eq_3nf_nnlod`) operator definitions with $\Lambda_\chi = 700\text{ MeV}$.
- **Pavón Valderrama (`arXiv:1902.08172v3`, *"Scattering amplitudes versus potentials in nuclear effective field theory: Search for a potential compromise"*):** Tests whether amplitudes from iterated potentials can be expanded perturbatively following the counting of the potential; finds violations in standard Weinberg-counted potentials and explores EFT-inspired modifications. Does not construct a soft-cutoff potential matched to RG-invariant Long–Yang DWPT through $\text{N}^2\text{LO}$ and does not include a 3N force or few-nucleon benchmark.
- **Thim, Ekström, & Forssén (`arXiv:2402.15325`):** Computes $np$ scattering up to $\text{N}^3\text{LO}$ in Long–Yang MWPC using DWPT at $\Lambda = 500$ and $2500\text{ MeV}$, finding steady order-by-order convergence and realistic descriptions up to $T_{\rm lab} \approx 100\text{ MeV}$. Supplies the exact physical constants, pion-exchange potentials, contact basis (`tab:LYvK_LECs_up_to_N3LO`), and perturbative conventions reproduced here.
- **Thim, Ekström, & Forssén (`arXiv:2510.12207`):** Computes the deuteron and triton up to $\text{N}^2\text{LO}$ in Long–Yang MWPC using Jacobi-HO NCSM (up to $N_{\max}=46$, antisymmetric dim $6336$) with Rayleigh–Schrödinger perturbation theory (RS-PT), mapping exceptional cutoffs ($\Lambda \approx 650\text{ MeV}$ from $^3P_0$, $\Lambda \approx 900, 1340\text{ MeV}$ from $^3S_1$–$^3D_1$) and noting there are *"no exceptional cutoffs in the vicinity of $\Lambda \approx 500\text{ MeV}$ where many-body computations can be converged."* No 3NF is included and the many-body solver must be modified to RS-PT.
- **Thim, Ekström, & Forssén (`arXiv:2604.14985`):** Extends perturbative Long–Yang calculations of $^{2,3}\text{H}$, $^4\text{He}$, and $^6\text{Li}$ up to $\text{N}^3\text{LO}$ using finite-difference Lanczos derivatives (again modifying the many-body solver rather than constructing a drop-in soft-cutoff potential). Notes that $\text{N}^3\text{LO}$ cutoff dependence in $\epsilon_1$ is *"reinforced by the absence of a three-nucleon force that should enter at this order (or possibly even at $\text{N}^2\text{LO}$ [Friar 1996])."*

**Novel contribution here:** Rather than modifying the many-body solver to perform RS-PT or Lanczos derivatives, we construct **explicit drop-in soft-cutoff potentials** (compatible with standard nonperturbative *ab initio* solvers) matched directly to the RG-invariant ($\Lambda_{\rm ref} = 2500\text{ MeV}$) Long–Yang DWPT on-shell amplitudes, diagnose why naive direct LEC transfer, Weinberg $Q^3$ counting, and pure-DR $\text{N}^3\text{LO}$ fail, demonstrate why naive Valderrama reexpansion diverges in $^1S_0$ even at $\text{N}^2\text{LO}$, and run an exact nonperturbative $^3\text{H}$/$^3\text{He}$ + chiral 3N ($c_E, c_D$) benchmark compared apples-to-apples against direct Long–Yang RS-PT.

---

## 2. Formalism, Conventions, and Numerical Implementation

### 2.1 Physical constants and NN Lippmann–Schwinger / DWPT conventions (`nn_eft.py`)

Following `arXiv:2402.15325`:
- $\hbar c = 197.3269804\text{ MeV}\cdot\text{fm}$, $m_n = 939.5654205\text{ MeV}$, $m_p = 938.27208816\text{ MeV}$, $m_N = 2m_n m_p/(m_n+m_p) = 938.9183089\text{ MeV}$.
- $g_A = 1.29$, $f_\pi = 92.1\text{ MeV}$, $m_\pi = 138.039\text{ MeV}$.
- NLO Roy–Steiner $\pi N$ LECs: $c_1 = -0.74$, $c_3 = -3.61$, $c_4 = +2.44\text{ GeV}^{-1}$.
- Partial-wave identity $\mathbf{1} = \sum_l \int_0^\infty dk\,k^2 |k,l\rangle\langle k,l|$, $S_{l'l} = \delta_{l'l} - i\pi m_N p_{\rm on} T_{l'l}(p_{\rm on}, p_{\rm on})$, Stapp nuclear-bar phase shifts.
- Nonlocal regulator $f_\Lambda(p) = \exp[-(p/\Lambda)^{2n}]$ (`exp4`: $n=2$, `exp6`: $n=3$, `exp8`: $n=4$) and `dipole2`: $[1 + (p/\Lambda)^2]^{-2}$.
- **Contact normalization:** Code LECs absorb $(2\pi^2)^{-1}$, i.e., $C_{\rm code} = C_{3\rm D}/(2\pi^2)$:
  - $^1S_0$: $C + D(p'^2+p^2) + E p'^2 p^2 + F p'^2 p^2(p'^2+p^2)$
  - $^3S_1$–$^3D_1$: $C$ ($SS$), $D(p'^2+p^2)$ ($SS$), $D_{SD}(p'^2\text{ on }DS,\, p^2\text{ on }SD)$
  - $^1P_1, ^3P_1$: $D p' p$; $^3P_0$: $D p' p + E p' p (p'^2+p^2)$
  - $^3P_2$–$^3F_2$: $D p' p$ ($PP$), $E p' p(p'^2+p^2)$ ($PP$), $E_{PF}(p' p^3\text{ on }PF,\, p'^3 p\text{ on }FP)$.
  - For primary `exp6_500` $\text{N}^2\text{LO}$, $C_{3\rm D} = 2\pi^2 C_{\rm code}$ converts to $-4.7567\text{ fm}^2$ ($^1S_0$) and $-4.5494\text{ fm}^2$ ($^3S_1$).
- **Long–Yang MWPC operator sets** (`SOFT_OPS_LY`):
  - $\nu=0$ (LO): `OPE` nonperturbative in $^1S_0, {}^3S_1\text{–}{}^3D_1, {}^1P_1, {}^3P_0, {}^3P_1, {}^3P_2\text{–}{}^3F_2$; contacts $^1S_0(C), {}^3S_1(C), {}^3P_0(D), {}^3P_2(D)$.
  - $\nu=1$ (NLO): adds $^1S_0(D)$.
  - $\nu=2$ ($\text{N}^2\text{LO}$, **primary**): adds `TPE2` plus $^1S_0(E), {}^3S_1(D, D_{SD}), {}^1P_1(D), {}^3P_0(E), {}^3P_1(D), {}^3P_2(E, E_{PF})$.
  - $\nu=3$ ($\text{N}^3\text{LO}$): adds pure-DR `TPE3` plus $^1S_0(F)$.
  - Higher waves ($^1D_2, {}^3D_2, {}^3D_3\text{–}{}^3G_3, {}^1F_3, {}^3F_3$): purely perturbative pion exchange (no contacts) in Long–Yang DWPT, iterated pion-only in the soft potential.

### 2.2 Soft-cutoff matching protocol and EFT truncation error (`run_nn_matching.py`)

- Target amplitudes: Long–Yang DWPT at $\Lambda_{\rm ref} = 2500\text{ MeV}$, $N_{\rm quad} = 128$, calibrated to `data/pwa93_np.json` (Nijmegen PWA93 $np$ phase shifts).
- Matching grid: $T_{\rm lab}^{\rm match} = \{5, 15, 25, 35, 50, 75, 100\}\text{ MeV}$.
- Disjoint held-out validation grid inside $[1, 100]\text{ MeV}$: $T_{\rm lab}^{\rm hold} = \{1, 10, 20, 30, 40, 60, 80\}\text{ MeV}$.
- Extrapolation grid beyond $100\text{ MeV}$: $\{120, 125, 150, 175, 200\}\text{ MeV}$.
- Weights: $w = 1/\max(\Delta\delta_\nu^{\rm EKM600}, 0.05^\circ)$, where $\Delta\delta_\nu^{\rm EKM}(T_{\rm lab}; \Lambda_b)$ is the EKM (2015) truncation estimate with $Q = \max(p_{\rm on}, m_\pi)/\Lambda_b$:
  $$\Delta\delta_\nu^{\rm EKM} = \max\Big\{Q^{\nu+1}|\delta_0|,\; \max_{1\le k\le \nu} Q^{\nu+1-k}|\delta_k - \delta_{k-1}|\Big\},$$
  evaluated primarily at $\Lambda_b = 600\text{ MeV}$ (also cross-checked at $\Lambda_b = 500\text{ MeV}$).
- Multi-start Levenberg–Marquardt fit explicitly enforces the physical bound-state count ($n_b = 1$ deuteron in $^3S_1$–$^3D_1$ with $-3.2 \le E_d \le -1.4\text{ MeV}$ for $\nu \ge 2$; $n_b = 0$ in all other channels).

### 2.3 Consistent chiral 3N force and *ab initio* $A=3$ solver (`triton_ncsm.cpp`, `faddeev_check.py`)

We implement an exact antisymmetrized Jacobi-HO NCSM solver for $J^\pi = \frac{1}{2}^+, T = \frac{1}{2}$ in C++17/LAPACK (`triton_ncsm.cpp`), including:
- Exact Raynal–Revai brackets and diagonalized three-body antisymmetrizer $\mathcal{A} = (1 + P_{123} + P_{132})/3$ up to $N_{\max} = 32$ ($\dim_{\rm AS} = 2280$).
- Nonlocal 3N regulator $f_{3N}(p, q) = \exp\!\big[-((p^2 + \tfrac{3}{4}q^2)/\Lambda_{3N}^2)^{n_{3N}}\big]$ with $\Lambda_{3N} = \Lambda$, $n_{3N} = 3$, $\Lambda_\chi = 700\text{ MeV}$.
- Verified 3N force operators matching `arXiv:2402.14032` Eqs. (`eq_3nf_nnloc`, `eq_3nf_nnlod`):
  $$V_{3N}^{\rm ct} = \frac{c_E}{2 f_\pi^4 \Lambda_\chi} \sum_{i\ne j\ne k} (\boldsymbol{\tau}_i\cdot\boldsymbol{\tau}_j)\, f_{3N}(p',q') f_{3N}(p,q),$$
  $$V_{3N}^{1\pi\text{-ct}} = -\frac{c_D g_A}{8 f_\pi^4 \Lambda_\chi} \sum_{i\ne j\ne k} \frac{\boldsymbol{\sigma}_j\cdot\mathbf{Q}_j}{Q_j^2+m_\pi^2}(\boldsymbol{\tau}_i\cdot\boldsymbol{\tau}_j)(\boldsymbol{\sigma}_i\cdot\mathbf{Q}_j)\, f_{3N}(p',q') f_{3N}(p,q).$$
- Point-Coulomb interaction $V_C = \alpha/r_{12}$ projected on $pp$ pairs ($3 \cdot \frac{2}{3} = 2$ for $t=1$, $0$ for $t=0$ in $^3\text{He}$) and exact point-proton rms radius $r_p$.
- Built-in Rayleigh–Schrödinger perturbation theory mode (`do_pert=1`) for apples-to-apples direct Long–Yang RS-PT comparison in the exact same Jacobi-HO basis.
- Independent 5-channel ($^1S_0 + {}^3S_1\text{–}{}^3D_1$) momentum-space Faddeev solver (`faddeev_check.py`) to cross-check `triton_ncsm.cpp` (`j_nn_max=-1`).

---

## 3. Code Verification, Limiting Cases, and Numerical Audits

### 3.1 NN engine self-tests (`nn_eft.py`) and quadrature convergence
- Built-in self-tests pass: Born OPE vs PWA93 signs and magnitudes ($^3G_3: -0.262^\circ$ vs $-0.259^\circ$, $\epsilon_3: +1.671^\circ$ vs $+1.600^\circ$); coordinate-space Bessel transform ratios for off-diagonal tensor block (`-1.00000017`, `+0.99999977`, `-1.00000000`); $\max|T_{\rm DWPT} - T_{\rm modLS}| = 8.4\times 10^{-19}$ to $1.3\times 10^{-22}$; Stapp perturbative phase shifts vs 4th-order central FD ($2\times 10^{-13}$ to $2\times 10^{-3}$ on $442^\circ$); exact potential Hermiticity ($<10^{-14}$).
- Quadrature convergence (`max|delta(N) - delta(160)|` in degrees at $\text{N}^3\text{LO}$, $T_{\rm lab} = 50, 150\text{ MeV}$):

| $\Lambda$ (MeV) | Channel | $N=48$ | $N=64$ | $N=96$ | $N=128$ |
|---:|---|---:|---:|---:|---:|
| 500 | $^1S_0$ | $6.20\times 10^{-9}$ | $2.93\times 10^{-11}$ | $1.13\times 10^{-11}$ | $1.15\times 10^{-11}$ |
| 500 | $^3S_1$–$^3D_1$ | $1.91\times 10^{-7}$ | $4.02\times 10^{-11}$ | $1.69\times 10^{-12}$ | $3.49\times 10^{-12}$ |
| 500 | $^3P_0$ | $1.38\times 10^{-8}$ | $4.82\times 10^{-12}$ | $1.31\times 10^{-13}$ | $1.21\times 10^{-13}$ |
| 2500 | $^1S_0$ | $1.14\times 10^{-4}$ | $1.75\times 10^{-6}$ | $7.94\times 10^{-7}$ | $1.14\times 10^{-6}$ |
| 2500 | $^3S_1$–$^3D_1$ | $2.72\times 10^{-5}$ | $7.56\times 10^{-7}$ | $5.25\times 10^{-9}$ | $3.51\times 10^{-9}$ |
| 2500 | $^3P_0$ | $6.86\times 10^{-6}$ | $3.29\times 10^{-8}$ | $7.66\times 10^{-11}$ | $1.47\times 10^{-10}$ |

### 3.2 `triton_ncsm.cpp` unit tests and 3N-force audits
- Wigner 6j orthogonality error: $3.33\times 10^{-16}$.
- Raynal–Revai orthogonality $B^T B = I$ and $B^3 = I$: $<10^{-11}$ for all $Q \le 12, L \le 3$.
- Antisymmetrizer projector $\mathcal{A}^2 = \mathcal{A}$ eigenvalue error: $5.55\times 10^{-17}$ ($Q=0$) to $1.84\times 10^{-14}$ ($Q=16$), with exact dimensions $d_{\rm AS} = 1, 4, 10, 19, 30, 44, 61, 80, 102$ (cumulative $351$ at $Q=16$).
- Kinetic identity $\max|T_{12} + T_3 - 2T_{12}| = 2.84\times 10^{-13}\text{ MeV}$ at $N_{\max}=12$.
- Baker (1962) soft Gaussian benchmark ($V = -51.5 e^{-(r/1.6)^2}\text{ MeV}$, $\hbar^2/m_N = 41.47\text{ MeV}\cdot\text{fm}^2$): $N_{\max}=12, 16, 20, 24 \to E_0 = -9.72709, -9.74730, -9.75350, -9.75567\text{ MeV}$ ($r_p = 1.49087\text{ fm}$), converging monotonically toward the published reference $-9.782\text{ MeV}$.
- **3N-force ($V_E, V_D$) independent audit — bugs caught and fixed during development:**
  1. $V_E$ on pure $(1s)^3$ ($Q=0, c_E=1$, unregulated): exact coordinate-space $\pi^{-3}(b_r b_\rho)^{-3} (-3)/(f_\pi^4\Lambda_\chi) = -4.230292\text{ MeV}$ matches the code formula (`ratio = 1.000000000000`); with $\Lambda_{3N}=500\text{ MeV}, n_{3N}=3$, independent Python quadrature gives $-3.9027\text{ MeV}$ vs C++ $-3.902721475\text{ MeV}$.
  2. $V_D$ scalar ($K=0$) on $(1s)^3$ ($Q=0, c_D=1, \Lambda_{3N}=500\text{ MeV}$): independent Python gives $+0.9195\text{ MeV}$ vs C++ $+0.9195297681\text{ MeV}$.
  3. **Bugs caught in $V_D$ tensor ($K=2$) and fixed in `triton_ncsm.cpp` (including after independent review):** (a) `y_leg_c2(L=0, m)` omitted the `m == 0` guard (corrupting $W_{20}$); (b) `fill_W2` carried a spurious extra factor $(2L'+1)$ (inflating $W_{20}$ and $W_{22}$ by $5\times$); (c) `rme_sigma1`, `me_dot_13`, and `rme_tensor_13_K2` used $(-1)^{s'}$ instead of $(-1)^s$; (d) `sg_k2` requires exact Edmonds (7.1.6) phase $(-1)^{L+S'+1/2}$ (`chs[b].Lq, chs[a].S2`), confirmed by `sympy.physics.wigner`, brute-force 8$\times$8 spin + 4D spherical-harmonic quadrature, and direct $(Y,s,t)$ 3-spin check (so $K=2$ lowers $E_{^3\text{H}}$ for $c_D > 0$, same tensor sign as OPE). (e) Momentum quadrature in `build_v3n_cD` was tightened from `(24,24,28)` with $k_{\max}=2.5\Lambda_{3N}b_r+4$ to **`(48,48,48)`** with $k_{\max}=\max(6.0,\, 2.0\Lambda_{3N}b_r+1.0)$; at `exp6_500` $\text{N}^2\text{LO}$ ($c_D=+2.0, c_E=+0.7819, N_{\max}=24$), `(40,40,44)`, `(48,48,48)`, and `(56,56,56)` all give identically $E_{^3\text{H}}=-9.403741\text{ MeV}$, $\langle V_D\rangle = +0.785787\text{ MeV}$, and $dE/dc_D = +0.392894\text{ MeV}$ (to all 6 printed digits). All four checks are now enforced in `triton_ncsm.cpp --test` (`Test 4`: `me_dot_13 err=1.78e-15`, `K2_5ch err=8.33e-16`, `V_E(1s3)=-3.90272` err `1.24e-8`, `V_D(1s3)=+0.919531` err `1.58e-6`). Across `exp6_350..600` $\text{N}^2\text{LO}$ (NN-only, $N_{\max}=20$), $dE/dc_D = +0.334, +0.405, +0.379, +0.243, +0.039, -0.129\text{ MeV}$ (crossing zero near $\Lambda \approx 560\text{ MeV}$ as the $K=2$ tensor attraction overtakes the $K=0$ short-range repulsion).

### 3.3 Exact 5-channel Faddeev cross-check (`faddeev_check.py`)

Comparing the independent 5-channel ($^1S_0 + {}^3S_1\text{–}{}^3D_1$) momentum-space Faddeev solver (`n_p=28, n_q=20, n_x=14, \Lambda_{\max}=1000\text{ MeV}`) against `triton_ncsm.cpp` (`j_nn_max=-1, Nmax=24, \hbar\omega=24\text{ MeV}`):

| Model | $\nu$ | NCSM (5ch, $N_{\max}=24$) (MeV) | Faddeev (5ch) (MeV) | Diff (MeV) |
|---|---:|---:|---:|---:|
| `exp6_450` | 0 | $-12.82805$ | $-12.83304$ | $+0.00498$ |
| `exp6_450` | 2 | $-8.31773$ | $-8.32775$ | $+0.01002$ |
| `exp6_450` | 3 | $-9.85676$ | $-9.86671$ | $+0.00995$ |
| `exp6_500` | 0 | $-10.64582$ | $-10.65342$ | $+0.00759$ |
| `exp6_500` | 2 | $-8.04275$ | $-8.05406$ | $+0.01131$ |
| `exp6_500` | 3 | $-4.44174$ | $-4.57900$ | $+0.13726$ |

Agreement is $0.005\text{–}0.011\text{ MeV}$ ($0.04\text{–}0.14\%$) for all well-bound states; the larger $+0.137\text{ MeV}$ residual for `exp6_500` $\nu=3$ reflects slow HO convergence of its weakly bound extended state ($r_p \approx 2.3\text{ fm}$) at $N_{\max}=24$.

---

## 4. Reference RG-Invariant Long–Yang DWPT Amplitudes ($\Lambda_{\rm ref} = 2500\text{ MeV}$)

RMS phase-shift deviation vs Nijmegen PWA93 over $T_{\rm lab} \le 100\text{ MeV}$ ($\nu = 0 \to 1 \to 2 \to 3$, degrees):

| Channel | LO ($\nu=0$) | NLO ($\nu=1$) | $\text{N}^2\text{LO}$ ($\nu=2$) | $\text{N}^3\text{LO}$ ($\nu=3$) |
|---|---:|---:|---:|---:|
| $^1S_0$ | 23.708 | 4.284 | 0.986 | 0.143 |
| $^3S_1$–$^3D_1$ | 0.832 | 0.832 | 0.627 | 0.183 |
| $^1P_1$ | 1.257 | 1.257 | 0.578 | 0.281 |
| $^3P_0$ | 0.081 | 0.081 | 0.192 | 0.161 |
| $^3P_1$ | 0.757 | 0.757 | 0.429 | 0.746 |
| $^3P_2$–$^3F_2$ | 1.888 | 1.888 | 1.191 | 1.170 |
| $^1D_2$ | 1.784 | 0.858 | 0.845 | 0.435 |
| $^3D_2$ | 8.530 | 1.329 | 0.316 | 0.664 |
| $^3D_3$–$^3G_3$ | 1.006 | 0.801 | 0.165 | 0.609 |
| $^1F_3$ | 1.035 | 0.118 | 0.093 | 0.111 |
| $^3F_3$ | 0.643 | 0.137 | 0.119 | 0.101 |

- **Perturbative deuteron at $\Lambda_{\rm ref} = 2500\text{ MeV}$:** $E_d^{(0)} = -1.8004$, $E_d^{(\le 2)} = -1.9466$, $E_d^{(\le 3)} = -2.1988\text{ MeV}$ ($n_b^{\rm LO} = 2$, with one spurious deep state at $-2041.2\text{ MeV}$).
- **RG invariance at $\text{N}^3\text{LO}$ ($\max|\delta(\Lambda) - \delta(2500)|$, $T_{\rm lab} \le 100\text{ MeV}$, deg):**

| Channel | $\Lambda=500$ | $1000$ | $1500$ | $2000$ | $3000$ | $4000$ |
|---|---:|---:|---:|---:|---:|---:|
| $^1S_0$ | 0.264 | 0.159 | 0.081 | 0.032 | 0.023 | 0.054 |
| $^3S_1$–$^3D_1$ | 6.146 | 0.206 | 0.116 | 0.309 | 0.051 | 0.081 |
| $^1P_1$ | 0.427 | 0.121 | 0.042 | 0.013 | 0.007 | 0.015 |
| $^3P_0$ | 0.006 | 0.057 | 0.006 | 0.011 | 0.455 | 0.007 |
| $^3P_1$ | 3.118 | 0.851 | 0.276 | 0.077 | 0.019 | 0.433 |
| $^3P_2$–$^3F_2$ | 6.483 | 4.092 | 1.030 | 0.349 | 0.985 | 8.502 |

- **Perturbative unitarity defect** $\max|S^\dagger S - I|$ at $\Lambda_{\rm ref} = 2500\text{ MeV}$: in $^1S_0$, $3.30$ (NLO), $1.84$ ($\text{N}^2\text{LO}$), $0.787$ ($\text{N}^3\text{LO}$) for $T_{\rm lab} \le 100\text{ MeV}$ (and $23.2$ up to $200\text{ MeV}$); in $^3P_2$–$^3F_2$, $0.346$ ($\text{N}^2\text{LO}$) and $0.015$ ($\text{N}^3\text{LO}$) for $\le 100\text{ MeV}$ ($21.0$ up to $200\text{ MeV}$). By construction, our iterated soft-cutoff potentials restore exact unitarity ($|S^\dagger S - I| \sim 10^{-13}$).

---

## 5. Why Naive Approaches Fail

### 5.1 Direct LEC transfer (iterating DWPT LECs without refitting)
Plugging $\Lambda_{\rm ref} = 2500$ or same-$\Lambda$ DWPT LECs directly into the LS equation fails catastrophically in both NN scattering ($T_{\rm lab} \le 100\text{ MeV}$) and $^3\text{H}$ ($N_{\max}=24$):

| Test | $^1S_0$ | $^3S_1$–$^3D_1$ | $^1P_1$ | $^3P_0$ | $^3P_1$ | $^3P_2$–$^3F_2$ | $E_{^3\text{H}}$ (MeV) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `ref2500 -> LS` ($\Lambda=450$, $\nu=2$) | 75.90$^\circ$ | 85.75$^\circ$ | 0.34$^\circ$ | 10.35$^\circ$ | 18.04$^\circ$ | 19.86$^\circ$ | — |
| `sameLam -> LS` ($\Lambda=450$, $\nu=2$) | 21.23$^\circ$ (33.9$\times$) | 8.03$^\circ$ (31.7$\times$) | 0.22$^\circ$ (0.4$\times$) | 19.91$^\circ$ (49.2$\times$) | 0.38$^\circ$ (0.6$\times$) | 8.20$^\circ$ (6.2$\times$) | $-12.075$ |
| `sameLam -> LS` ($\Lambda=450$, $\nu=3$) | 11.92$^\circ$ (82.8$\times$) | 30.79$^\circ$ (192$\times$) | 1.49$^\circ$ (8.0$\times$) | 24.73$^\circ$ (142$\times$) | 2.15$^\circ$ (21.2$\times$) | 5.90$^\circ$ (8.9$\times$) | $-13.086$ |
| `sameLam -> LS` ($\Lambda=500$, $\nu=2$) | 32.41$^\circ$ (51.8$\times$) | 12.31$^\circ$ (52.1$\times$) | 0.14$^\circ$ (0.2$\times$) | 32.18$^\circ$ (136$\times$) | 0.30$^\circ$ (0.6$\times$) | 9.68$^\circ$ (10.5$\times$) | $-21.166$ |
| `sameLam -> LS` ($\Lambda=500$, $\nu=3$) | 44.99$^\circ$ (313$\times$) | 87.75$^\circ$ (366$\times$) | 2.26$^\circ$ (12.5$\times$) | 22.16$^\circ$ (261$\times$) | 4.99$^\circ$ (35.3$\times$) | 5.52$^\circ$ (11.2$\times$) | $-70.050$ |

(Parentheses give max error divided by `EKM600`.)

### 5.2 Weinberg $Q^3$ contact baseline fails matching to Long–Yang DWPT
Omitting the promoted Long–Yang contacts ($^1S_0(E), {}^3P_0(E), {}^3P_2(E, E_{PF})$) at $\text{N}^3\text{LO}$ leaves massive mismatches ($\max|\Delta\delta|$ and `EKM600` ratio, $T_{\rm lab} \le 100\text{ MeV}$):
- $\Lambda = 450\text{ MeV}$: $^1S_0$: $47.93^\circ$ ($333\times$, $n_b=1$ spurious), $^3P_0$: $4.72^\circ$ ($22.5\times$), $^3P_2$–$^3F_2$: $14.37^\circ$ ($14.8\times$).
- $\Lambda = 500\text{ MeV}$: $^1S_0$: $23.54^\circ$ ($115\times$, $n_b=1$ spurious), $^3P_0$: $3.90^\circ$ ($18.6\times$), $^3P_2$–$^3F_2$: $13.50^\circ$ ($13.0\times$).

### 5.3 Naive Valderrama perturbative reexpansion diagnostic
Splitting our matched soft potential $V_{\rm soft}$ and applying DWPT diverges catastrophically in $^1S_0$ even at $\text{N}^2\text{LO}$ where LECs are completely smooth and natural (`nn_extras.json`):
- Reexpanding $V_{\rm soft}^{(2)}$ around the $a_s$-anchored LO potential $V_{\rm dwpt}^{(0)}$ ($a_s^{\rm LO} = -14.16, -13.94, -13.78\text{ fm}$ vs soft-LO $a_s = -21.26, -19.40, -18.15\text{ fm}$ for $\Lambda = 450, 500, 550\text{ MeV}$):
  - 1-step DWPT error ($\le 100\text{ MeV}$): $58.5^\circ$ ($450$), $93.2^\circ$ ($500$), $129.8^\circ$ ($550$).
  - 2-step DWPT error ($\le 100\text{ MeV}$): $597.7^\circ$ ($450$), $4733.4^\circ$ ($500$), $178603.8^\circ$ ($550$).
- At $\text{N}^3\text{LO}$ (`exp6_500`, `nn_results.json`), all 6 channels diverge ($9.6\times\text{–}1.65\times 10^5\times$ EKM600; e.g. $^1S_0: 23781^\circ$, $^3S_1\text{–}{}^3D_1: 229^\circ$, $^3P_0: 78.4^\circ$, $^3P_1: 24.0^\circ$). Thus matching the *on-shell amplitudes* does **not** make $V_{\rm soft}$ perturbatively reexpandable around a soft LO core in near-unitary $^1S_0$ due to the shallow virtual-state pole interacting with `TPE2`/`TPE3`.

---

## 6. Reconciled Soft-Cutoff Potential at $\text{N}^2\text{LO}$ ($\nu=2$)

### 6.1 NN matching across $\Lambda = 300\text{–}600\text{ MeV}$ and regulator shapes ($T_{\rm lab} \le 100\text{ MeV}$)

Entries give `max_err_100 (deg) / max_ratio_EKM600`. (Note: in `data/nn_results.json`, the initial multi-start run for `exp6_600` $\nu=2$ hit a deep spurious $^1S_0$ branch with $n_b=1$, collapsing $^3\text{H}$ to $-29679\text{ MeV}$; `data/nn_extras.json` stores the clean physical $n_b=0$ refit seeded from `exp6_550`/`500` shown below and used in all `exp6_600 (clean)` entries.)

| Model ($\nu=2$) | $^1S_0$ | $^3S_1$–$^3D_1$ | $^1P_1$ | $^3P_0$ | $^3P_1$ | $^3P_2$–$^3F_2$ | Max EKM600 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `exp6_300` | 1.71 (0.34$\times$) | 10.68 (5.59$\times$) | 1.79 (3.02$\times$) | 0.03 (0.10$\times$) | 1.57 (2.00$\times$) | 4.39 (5.86$\times$) | 5.86$\times$ |
| `exp6_350` | 1.69 (0.51$\times$) | 7.30 (3.95$\times$) | 0.66 (1.12$\times$) | 0.09 (0.25$\times$) | 0.44 (0.56$\times$) | 5.21 (2.61$\times$) | 3.95$\times$ |
| `exp6_400` | 1.61 (0.54$\times$) | 5.15 (2.71$\times$) | 0.28 (0.47$\times$) | 0.10 (0.29$\times$) | 0.06 (0.08$\times$) | 5.57 (1.24$\times$) | 2.71$\times$ |
| `exp6_450` | 1.56 (0.56$\times$) | 3.61 (1.82$\times$) | 0.13 (0.21$\times$) | 0.10 (0.33$\times$) | 0.07 (0.10$\times$) | 5.77 (0.95$\times$) | 1.82$\times$ |
| **`exp6_500`** | **1.51 (0.58$\times$)** | **2.49 (1.20$\times$)** | **0.06 (0.10$\times$)** | **0.11 (0.35$\times$)** | **0.12 (0.15$\times$)** | **5.94 (0.98$\times$)** | **1.20$\times$** |
| `exp6_550` | 1.45 (0.61$\times$) | 1.67 (0.79$\times$) | 0.03 (0.05$\times$) | 0.11 (0.38$\times$) | 0.13 (0.17$\times$) | 6.08 (1.00$\times$) | 1.00$\times$ |
| `exp6_600` (clean) | 1.33 (0.69$\times$) | 1.06 (0.50$\times$) | 0.01 (0.02$\times$) | 0.12 (0.42$\times$) | 0.13 (0.17$\times$) | 6.23 (1.02$\times$) | 1.02$\times$ |
| `exp4_500` | 1.67 (0.72$\times$) | 3.18 (1.51$\times$) | 0.32 (0.53$\times$) | 0.16 (0.48$\times$) | 0.17 (0.21$\times$) | 5.84 (1.59$\times$) | 1.59$\times$ |
| `exp8_500` | 1.49 (0.57$\times$) | 1.97 (0.93$\times$) | 0.003 (0.01$\times$) | 0.10 (0.36$\times$) | 0.18 (0.22$\times$) | 6.01 (0.99$\times$) | **0.99$\times$** |
| `dipole2_500` | 2.10 (0.56$\times$) | 5.47 (10.3$\times$) | 0.42 (3.01$\times$) | 0.64 (4.74$\times$) | 1.09 (3.38$\times$) | 7.05 (9.82$\times$) | 10.31$\times$ |

- **Against `EKM500` ($\Lambda_b = 500\text{ MeV}$), `exp6_500` $\text{N}^2\text{LO}$ is below $1\times$ in every fitted wave:** $^1S_0$: $0.33\times$, $^3S_1$–$^3D_1$: $0.78\times$, $^1P_1$: $0.07\times$, $^3P_0$: $0.20\times$, $^3P_1$: $0.10\times$, $^3P_2$–$^3F_2$: $0.90\times$.
- **Disjoint held-out points ($T_{\rm lab} = 1, 10, 20, 30, 40, 60, 80\text{ MeV}$):** For `exp6_450 / 500 / 550 / 600(clean)`, max held-out errors are $^1S_0$: $0.49/0.50/0.52/0.55^\circ$; $^3S_1$–$^3D_1$: $2.23/1.52/1.01/0.64^\circ$; $^1P_1$: $0.04/0.02/0.01/0.003^\circ$; $^3P_0$: $0.07/0.07/0.08/0.09^\circ$; $^3P_1$: $0.04/0.05/0.06/0.05^\circ$; $^3P_2$–$^3F_2$: $1.71/1.78/1.84/1.90^\circ$.
- **Peripheral waves (`exp6_500` $\text{N}^2\text{LO}$, $T_{\rm lab} \le 100\text{ MeV}$, no contacts):** $^1D_2$: $0.027^\circ$ ($0.12\times$), $^3D_2$: $0.547^\circ$ ($0.46\times$), $^3D_3$–$^3G_3$: $1.558^\circ$ ($1.66\times$), $^1F_3$: $0.023^\circ$ ($0.08\times$), $^3F_3$: $0.014^\circ$ ($0.06\times$).
- **Smoothness of fitted LECs (`exp6_350..600` $\text{N}^2\text{LO}$, code units $\text{MeV}^{-2/-4/-6}$):**
  - $^1S_0$ $(C\times 10^6, D\times 10^{11}, E\times 10^{16})$: $(-6.50, 7.42, -3.10) \to (-6.41, 7.29, -2.42) \to (-6.33, 7.20, -2.12) \to (-6.19, 7.05, -1.91) \to (-5.94, 6.80, -1.65) \to (-5.62, 6.46, -1.30)$.
  - $^3S_1$–$^3D_1$ $(C\times 10^6, D\times 10^{11}, D_{SD}\times 10^{12})$: $(-7.80, -2.07, 3.72) \to (-7.03, -2.52, 2.88) \to (-6.42, -2.87, 2.02) \to (-5.92, -3.02, 1.45) \to (-5.39, -2.90, 1.44) \to (-4.05, -2.22, 2.52)$.
  - `exp6_500` $P$-waves: $^1P_1$ $D = +9.15\times 10^{-12}$; $^3P_0$ $(D, E) = (+6.04\times 10^{-11}, -5.99\times 10^{-17})$; $^3P_1$ $D = -2.22\times 10^{-11}$; $^3P_2$–$^3F_2$ $(D, E, E_{PF}) = (-1.64\times 10^{-11}, +1.01\times 10^{-16}, -1.27\times 10^{-17})$.
- **Regulator-shape takeaway:** `exp6` ($1.20\times$) and `exp8` ($0.99\times$) sharply suppress high-momentum artifacts while preserving pion exchange; `dipole2` fails ($10.31\times$, $Q_d = -7.56\text{ fm}^2$) because its slow algebraic tail leaks into the iterated LS loop.

### 6.2 Extrapolation beyond $100\text{ MeV}$ (`exp6_500` vs DR DWPT vs PWA93)
Because the iterated soft potential enforces exact unitarity, it degrades much more gracefully above $100\text{ MeV}$ than the pure-DR DWPT amplitudes it was matched to (degrees):

| Channel ($\nu$) | $T_{\rm lab}=100$ (s / d / p) | $125$ (s / d / p) | $150$ (s / d / p) | $200$ (s / d / p) |
|---|---:|---:|---:|---:|
| $^1S_0$ ($\nu=2$) | 25.0 / 23.5 / 26.8 | 19.5 / 14.2 / 21.5 | 15.2 / 3.6 / 16.9 | 11.1 / $-22.1$ / 8.9 |
| $^3S_1$ ($\nu=2$) | 39.5 / 42.0 / 43.2 | 30.4 / 34.3 / 36.5 | 21.9 / 27.5 / 30.7 | 5.9 / 15.6 / 21.2 |
| $^3P_1$ ($\nu=2$) | $-12.1$ / $-12.0$ / $-13.2$ | $-13.5$ / $-13.3$ / $-15.4$ | $-14.7$ / $-14.3$ / $-17.5$ | $-16.8$ / $-16.1$ / $-21.3$ |
| $^3P_2$ ($\nu=2$) | 9.7 / 3.7 / 10.9 | 9.5 / $-7.2$ / 12.6 | 8.2 / $-26.3$ / 13.8 | 2.6 / $-77.0$ / 15.5 |
| $^3P_2$ ($\nu=3$) | 11.8 / 18.2 / 10.9 | 14.7 / 36.2 / 12.6 | 17.7 / 70.1 / 13.8 | 204.9 / 188.4 / 15.5 |

### 6.3 Accurate deuteron ($N_{\rm quad}=128$) and effective-range observables

Cross-checked coordinate-space Bessel $r_d^{(r)}$ vs momentum-space spline $r_d^{(k)}$ (agreeing to $\le 0.0001\text{ fm}$). All $\nu=2$ models are spurious-free ($n_b = 1$) and smoothly approach the RG-invariant perturbative $\text{N}^2\text{LO}$ binding energy $E_d^{\text{N}^2\text{LO}} = -1.9466\text{ MeV}$ (experimental: $E_d = -2.2246\text{ MeV}, r_d = 1.9754\text{ fm}, Q_d = 0.2859\text{ fm}^2, \eta = 0.0256$).

| Model ($\nu=2$) | $n_b$ | $E_d$ (MeV) | $r_d^{(r)}/r_d^{(k)}$ (fm) | $Q_d$ ($\text{fm}^2$) | $P_D$ (%) | $\eta$ | $a_s, r_s$ (fm) | $a_t, r_t$ (fm) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `exp6_350` | 1 | $-2.3058$ | 1.9275 / 1.9276 | 0.2726 | 2.98 | 0.0281 | $-23.10, 2.67$ | 5.28, 1.68 |
| `exp6_400` | 1 | $-2.1814$ | 1.9659 / 1.9660 | 0.2789 | 3.42 | 0.0267 | $-23.07, 2.67$ | 5.40, 1.68 |
| `exp6_450` | 1 | $-2.0961$ | 1.9947 / 1.9948 | 0.2828 | 3.76 | 0.0257 | $-23.06, 2.66$ | 5.49, 1.69 |
| **`exp6_500`** | **1** | **$-2.0395$** | **2.0152 / 2.0153** | **0.2852** | **4.02** | **0.0251** | **$-23.04, 2.66$** | **5.55, 1.69** |
| `exp6_550` | 1 | $-2.0030$ | 2.0294 / 2.0295 | 0.2867 | 4.23 | 0.0247 | $-23.00, 2.66$ | 5.59, 1.69 |
| `exp6_600` (clean) | 1 | $-1.9799$ | 2.0391 / 2.0391 | 0.2877 | 4.40 | 0.0244 | $-22.93, 2.66$ | 5.62, 1.70 |
| `exp4_500` | 1 | $-2.1059$ | — / 1.9898 | 0.2822 | 3.72 | 0.0259 | $-22.90, -$ | 5.48, $-$ |
| `exp8_500` | 1 | $-2.0125$ | — / 2.0254 | 0.2868 | 4.22 | 0.0248 | $-23.04, -$ | 5.58, $-$ |
| `exp6_500` ($\nu=0$) | 1 | $-3.3243$ | 1.6354 / 1.6355 | 0.2693 | 9.40 | 0.0397 | — | — |
| `exp6_500` ($\nu=3$) | 1 | $-2.3094$ | 1.9762 / 1.9763 | 0.2694 | 3.56 | 0.0258 | — | — |

### 6.4 Diagnosis of $\text{N}^3\text{LO}$ ($\nu=3$) breakdown with pure-DR `TPE3`
- At $\Lambda = 500\text{ MeV}$ (`exp6`), strict Long–Yang $\text{N}^3\text{LO}$ yields a repulsive $C_{^3S_1} = +5.33\times 10^{-6}\text{ MeV}^{-2}$ (vs $-5.92\times 10^{-6}$ at $\text{N}^2\text{LO}$), $D = +3.76\times 10^{-11}$, $D_{SD} = +4.52\times 10^{-11}$ ($31\times$ jump), $^3S_1$–$^3D_1$ error $2.79^\circ$ ($5.62\times$ EKM600), and $^3\text{H}$ energy $-3.270\text{ MeV}$ ($T = 54.3\text{ MeV}, r_p = 2.304\text{ fm}, dE/dc_E = -0.142\text{ MeV}$ at $N_{\max}=28$; at $N_{\max}=20$, $E_{^3\text{H}} = -2.933\text{ MeV}, dE/dc_E = -0.161\text{ MeV}, dE/dc_D = +0.060\text{ MeV}$). Changing regulator shape (`exp4_500`: $-2.896\text{ MeV}$, `exp8_500`: $-3.245\text{ MeV}$) gives the same breakdown.
- At $\Lambda = 550, 600\text{ MeV}$, $\text{N}^3\text{LO}$ produces spurious $n_b = 2$ deuteron states ($E_d = -3.55, -3.67\text{ MeV}$) and collapses $^3\text{H}$ to $-2672.9\text{ MeV}$ and $-294170\text{ MeV}$.
- `dipole2_500` at $\text{N}^3\text{LO}$ collapses to $E_d = -758\text{ GeV}$.
- **Ablation adding Weinberg $Q^4$ $(E_{^3S_1}, E_{SD})$ contacts (`nn_extras.json`):** restores $n_b=1$, attractive $C < 0$, and $E_d = -2.240\text{ MeV}$ ($\Lambda=450$, $Q_d = 0.2742\text{ fm}^2$, $P_D = 4.68\%$, $\max\text{err}=1.68^\circ, 3.19\times$ EKM600) and $E_d = -2.237\text{ MeV}$ ($\Lambda=500$, $Q_d = 0.2747\text{ fm}^2$, $P_D = 5.77\%$, $\max\text{err}=1.75^\circ, 3.31\times$ EKM600), but still exceeds EKM600 by $>3\times$ and yields no clean $n_b=1$ branch at $\Lambda = 550\text{ MeV}$.

---

## 7. *Ab Initio* $^3\text{H}$ and $^3\text{He}$ Benchmark (Jacobi-HO NCSM)

### 7.1 Convergence tables (`exp6_500` $\text{N}^2\text{LO}$, including $N_{\max}=32$ beyond relied-on $N_{\max}=28$)

| $\hbar\omega$ (MeV) | $N_{\max}=12$ (dim 169) | $16$ (351) | $20$ (632) | $24$ (1033) | $28$ (1575) | $32$ (2280) |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | $-7.26740$ (1.607) | $-7.92265$ (1.586) | $-8.14164$ (1.579) | $-8.17424$ (1.581) | $-8.17847$ (1.582) | — |
| 20 | $-7.81882$ (1.554) | $-8.13544$ (1.564) | $-8.17161$ (1.574) | $-8.17742$ (1.578) | $-8.17879$ (1.580) | — |
| **24** | $-8.02450$ (1.528) | $-8.14692$ (1.554) | $-8.16770$ (1.567) | $-8.17442$ (1.573) | $-8.17728$ (1.577) | **$-8.17853$ (1.579)** |
| 28 | $-8.03617$ (1.509) | $-8.12658$ (1.539) | $-8.15577$ (1.556) | $-8.16861$ (1.567) | $-8.17419$ (1.573) | — |

($E_{^3\text{H}}$ in MeV; $r_p$ in fm in parentheses. At $\hbar\omega=24\text{ MeV}$, $\Delta E_{28\to 32} = -1.25\text{ keV}$; $E_{^3\text{He}}$ converges $-7.31994 \to -7.45011 \to -7.47393 \to -7.48215 \to -7.48576 \to -7.48740\text{ MeV}$.)

- **Partial-wave truncation ($N_{\max}=24, \hbar\omega=24$):** `5ch(S,D)`: $-8.04275$; $j\le 1$: $-8.07880$; $j\le 2$: $-8.17867$; $j\le 3$: $-8.17377$; $j\le 4$: $-8.17442\text{ MeV}$ ($|\Delta E_{3\to 4}| = 0.65\text{ keV}$).
- **HO-transform quadrature ($N_{\max}=24, \hbar\omega=24$):** $(48,24) \to -8.174423$, $(72,36) \to -8.174422$, $(96,48) \to -8.174422\text{ MeV}$ ($<10^{-6}\text{ MeV}$).
- **Comparison `exp6_500` $\text{N}^3\text{LO}$ ($\hbar\omega=24$):** $N_{\max}=12 \to 32$: $+0.22655, -2.32859, -2.93268, -3.15724, -3.26962, -3.33410\text{ MeV}$ ($r_p = 2.354\text{ fm}$).

### 7.2 NN-only order and cutoff dependence vs direct Long–Yang RS-PT

| Model | $E_{^3\text{H}}$ LO | NLO | **$\text{N}^2\text{LO}$** ($T$, $r_p$, $\Delta_{24\to 28}$) | $\text{N}^3\text{LO}$ | Direct RS-PT $\text{N}^2\text{LO}$ ($E_2$) | Direct RS-PT $\text{N}^3\text{LO}$ ($E_3$) |
|---|---:|---:|---:|---:|---:|---:|
| `exp6_350` | $-15.403$ | $-11.099$ | **$-9.070$** (28.6, 1.545, $-0.0006$) | $-6.998$ | — | — |
| `exp6_400` | $-14.413$ | $-10.133$ | **$-8.726$** (29.5, 1.553, $-0.0007$) | $-9.633$ | $-9.048$ ($-3.75$) | $-9.665$ ($-0.62$) |
| `exp6_450` | $-12.382$ | $-9.332$ | **$-8.427$** (30.2, 1.563, $-0.0023$) | $-9.469$ | $-9.639$ ($-4.29$) | $-8.552$ ($+1.09$) |
| **`exp6_500`** | $-9.954$ | $-8.881$ | **$-8.177$** (31.3, 1.577, $-0.0029$) | $-3.270$ | $-9.804$ ($-4.20$) | $-7.123$ ($+2.68$) |
| `exp6_550` | $-7.975$ | $-8.651$ | **$-7.914$** (33.3, 1.596, $-0.0045$) | $-2672.9$ | $-9.723$ ($-3.90$) | $-5.976$ ($+3.75$) |
| `exp6_600` (clean) | $-6.718$ | $-8.255$ | **$-7.516$** (36.9, 1.622, $-0.0138$) | $-294170$ | $-9.890$ ($-3.92$) | $-5.194$ ($+4.70$) |
| `exp4_500` | — | — | $-8.420$ (31.3, 1.563, $-0.0032$) | $-2.896$ | — | — |
| `exp8_500` | — | — | $-8.055$ (31.6, 1.584, $-0.0029$) | $-3.245$ | — | — |

(Soft NN-only at $N_{\max}=28$; direct RS-PT at $N_{\max}=24$. Notice in direct Long–Yang RS-PT, the $\text{N}^2\text{LO}$ shift $E_2 = -3.75$ to $-4.29\text{ MeV}$ is comparable to $E_{\rm LO} = -4.37$ to $-6.51\text{ MeV}$, and $\text{N}^3\text{LO}$ drifts by $4.47\text{ MeV}$ across $\Lambda = 400\text{–}600\text{ MeV}$! By contrast, our matched $\text{N}^2\text{LO}$ soft potential converges smoothly order-by-order—e.g. `exp6_500`: $-9.954 \to -8.881 \to -8.177\text{ MeV}$—and stays within $0.51\text{ MeV}$ across $450\text{–}550\text{ MeV}$ even *before* adding the 3N force.)

### 7.3 Consistent 3N force $V_{3N}^{\rm ct}(c_E)$ calibration and $^3\text{He}$ predictions

Calibrating $c_E(\Lambda)$ (with $c_D = 0$, $\Lambda_{3N}=\Lambda$, $n_{3N}=3$) to $E_{^3\text{H}}^{\rm exp} = -8.4818\text{ MeV}$ at $N_{\max}=20$, then predicting $E_{^3\text{He}}$, mirror splitting $\Delta E = E_{^3\text{He}} - E_{^3\text{H}}$, and point-proton radii at $N_{\max}=28$ ($N_{\max}=32$ for `exp6_500_nu2`):

| Model | $c_E$ | $E_{^3\text{H}}$ (MeV) | $E_{^3\text{He}}$ (MeV) | $\Delta E$ (MeV) | $r_p(^3\text{H})$ (fm) | $r_p(^3\text{He})$ (fm) | Iter $-$ Pert (MeV) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `exp6_350` ($\nu=2$) | $-0.3509$ | $-8.4849$ | $-7.7859$ | 0.6990 | 1.589 | 1.777 | $-0.0301$ |
| `exp6_400` ($\nu=2$) | $-0.1115$ | $-8.4848$ | $-7.7785$ | 0.7064 | 1.572 | 1.756 | $-0.0069$ |
| `exp6_450` ($\nu=2$) | $+0.0264$ | $-8.4894$ | $-7.7810$ | 0.7084 | 1.558 | 1.736 | $-0.0006$ |
| **`exp6_500` ($\nu=2$, $N=32$)** | **$+0.1482$** | **$-8.4910$** | **$-7.7848$** | **0.7061** | **1.553** | **1.730** | **$-0.0221$** |
| `exp6_550` ($\nu=2$) | $+0.3819$ | $-8.5000$ | $-7.7938$ | 0.7062 | 1.545 | 1.716 | $-0.1218$ |
| `exp6_600` ($\nu=2$, clean) | $+1.0636$ | $-8.5320$ | $-7.8051$ | 0.7269 | 1.527 | 1.689 | $-0.5840$ |
| `exp4_500` ($\nu=2$) | $+0.0348$ | $-8.4973$ | $-7.7926$ | 0.7047 | 1.556 | 1.734 | $-0.0014$ |
| `exp8_500` ($\nu=2$) | $+0.2057$ | $-8.4909$ | $-7.7824$ | 0.7085 | 1.547 | 1.722 | $-0.0423$ |
| `exp6_400` ($\nu=3$) | $-0.3555$ | $-8.4857$ | $-7.7253$ | 0.7605 | 1.599 | 1.796 | $-0.1350$ |
| `exp6_450` ($\nu=3$) | $-0.1755$ | $-8.4930$ | $-7.6730$ | 0.8200 | 1.597 | 1.807 | $-0.1162$ |

(Experimental: $E_{^3\text{He}} = -7.7180\text{ MeV}$, $\Delta E = 0.7638\text{ MeV}$; missing $\approx 0.058\text{ MeV}$ in $\Delta E$ at $\text{N}^2\text{LO}$ is consistent with omitted charge-symmetry breaking and finite nucleon-size Coulomb terms. `exp6_500` $\nu=3$ is excluded because its repulsive $C_{^3S_1}$ leaves $E_{^3\text{H}}(N=20) = -2.9327\text{ MeV}$ with $dE/dc_E = -0.1607\text{ MeV}$.)

Key findings from Table 7.3:
- **Regulator-cutoff independence at $\text{N}^2\text{LO}$:** Across $\Lambda = 350\text{–}550\text{ MeV}$, $E_{^3\text{He}}$ varies by only **$0.015\text{ MeV}$ ($0.2\%$)** and $\Delta E$ by **$0.009\text{ MeV}$ ($1.3\%$)**, vs $0.060\text{ MeV}$ jump between $\Lambda=400$ and $450$ at $\text{N}^3\text{LO}$.
- **Regulator-shape independence at $\Lambda = 500\text{ MeV}$ ($\text{N}^2\text{LO}$):** Across `exp4`, `exp6`, and `exp8`, $E_{^3\text{He}}$ spans $-7.7926$ to $-7.7824\text{ MeV}$ ($0.010\text{ MeV}$, $0.13\%$) and $\Delta E$ spans $0.7047\text{–}0.7085\text{ MeV}$ ($0.004\text{ MeV}$, $0.5\%$).
- **Perturbativeness of $V_{3N}^{\rm ct}$ pinpoints the optimal window:** $|\text{iter} - \text{pert}|$ is $0.0006\text{–}0.122\text{ MeV}$ for $\Lambda = 450\text{–}550\text{ MeV}$, but climbs to $-0.584\text{ MeV}$ ($c_E = +1.064$) at $\Lambda = 600\text{ MeV}$.

### 7.4 $(c_D, c_E)$ correlation trajectory (`exp6_500` $\text{N}^2\text{LO}$, $N_{\max}=24, \hbar\omega=24\text{ MeV}$)

Scanning $c_D \in [-2, +2]$ and solving for $c_E$ to hold $E_{^3\text{H}} = -8.4818\text{ MeV}$ at $N_{\max}=20$ (with $\Lambda_{3N} = 500\text{ MeV}, n_{3N} = 3, \Lambda_\chi = 700\text{ MeV}$, `V_D` quadrature `(48,48,48)`), then evaluating $^3\text{H}$ and $^3\text{He}$ at $N_{\max}=24$:

| $c_D$ | $c_E$ | $\langle V_E\rangle$ (MeV) | $\langle V_D\rangle$ (MeV) | $E_{^3\text{H}}$ (MeV) | $\Delta E$ (MeV) | $r_p(^3\text{H})$ (fm) | $r_p(^3\text{He})$ (fm) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $-2.0$ | $-0.1434$ | $+0.3768$ | $-0.8221$ | $-8.48746$ | 0.7156 | 1.541 | 1.713 |
| $-1.0$ | $+0.0078$ | $-0.0191$ | $-0.3568$ | $-8.48750$ | 0.7113 | 1.544 | 1.717 |
| $0.0$ | $+0.1482$ | $-0.3368$ | $0.0000$ | $-8.48753$ | 0.7071 | 1.548 | 1.720 |
| $+1.0$ | $+0.2770$ | $-0.5837$ | $+0.2585$ | $-8.48757$ | 0.7032 | 1.551 | 1.723 |
| $+2.0$ | $+0.3933$ | $-0.7675$ | $+0.4283$ | $-8.48761$ | 0.6994 | 1.554 | 1.726 |

The correlation curve is smooth with mean positive slope $dc_E/dc_D = +0.134$ (piecewise $+0.151, +0.140, +0.129, +0.116$), gently curving because the $K=2$ tensor component of $V_D$ is attractive for $c_D > 0$ (partially offsetting the repulsive $K=0$ component and slightly increasing $r_p$ from $1.541$ to $1.554\text{ fm}$). Across $c_D \in [-2, +2]$, the mirror splitting $\Delta E$ varies by $0.0162\text{ MeV}$ ($2.3\%$), $r_p(^3\text{H})$ by $0.013\text{ fm}$, and $r_p(^3\text{He})$ by $0.013\text{ fm}$.

---

## 8. Weakest Step and Open Issues

- **Weakest step:** The matching at $\text{N}^2\text{LO}$ rests on pure-DR `TPE2` amplitudes calibrated at $\Lambda_{\rm ref} = 2500\text{ MeV}$ up to $T_{\rm lab} = 100\text{ MeV}$ (where perturbative unitarity is violated by $|S^\dagger S - I| = 1.84$ in $^1S_0$), and at $\Lambda = 500\text{ MeV}$ (`exp6`) the $^3S_1$–$^3D_1$ matching error sits at $1.20\times$ EKM600 (peripheral $^3D_3$–$^3G_3$ at $1.66\times$). Furthermore, our $A=3$ 3N extension includes only the unit-tested short-range $V_{3N}^{\rm ct}(c_E)$ and one-pion-contact $V_{3N}^{1\pi\text{-ct}}(c_D)$ terms (not $V_{3N}^{2\pi}(c_1, c_3, c_4)$), and $c_D$ is scanned rather than fixed to a second observable such as $^2a_{nd}$ or the $^3\text{H}$ Gamow–Teller matrix element.
- **Still open:**
  1. Reconciling **$\text{N}^3\text{LO}$ ($\nu=3$)** soft-cutoff potentials (testing spectral-function regularization [SFR] for `TPE3`, alternative contact bases, or higher-energy constraints beyond $T_{\rm lab}=100\text{ MeV}$).
  2. Including and independently verifying the long-range **$V_{3N}^{2\pi}(c_1, c_3, c_4)$** force (needed alongside $\text{N}^3\text{LO}$ `TPE3`, and possibly $\text{N}^2\text{LO}$).
  3. Fixing $c_D$ independently (e.g. $^3\text{H}$ $\beta$-decay GT matrix element or $^2a_{nd}$) and benchmarking **$A \ge 4$** nuclei ($^4\text{He}$, $^6\text{Li}$, $^{16}\text{O}$) and nuclear matter saturation.
  4. Charge-symmetry breaking, finite nucleon size, and relativistic/electromagnetic corrections (accounting for the $\approx 0.058\text{ MeV}$ residual in $\Delta E(^3\text{He}\text{–}{}^3\text{H})$).
  5. Extending the NN matching domain above $T_{\rm lab} = 100\text{ MeV}$ (requiring unitarization or SFR/modified counting of `TPE2`/`TPE3`).

---

## 9. Files and Reproduction

Inside `submission/PC-005350/`:
- `nn_eft.py` — Long–Yang DWPT and LS NN scattering engine (with built-in self-tests).
- `run_nn_matching.py` — Reference $\Lambda_{\rm ref}=2500$ calibration, soft-cutoff matching, direct-transfer, WPC $Q^3$, and Valderrama reexpansion tests $\to$ `data/nn_results.json`.
- `run_nn_extras.py` — High-accuracy ($N_{\rm quad}=128$) deuteron cross-check, $\text{N}^3\text{LO}$ $Q^4$ ablation, $^1S_0$ Valderrama diagnostic, extrapolation $>100\text{ MeV}$, clean `exp6_600` $\text{N}^2\text{LO}$ $^1S_0$ refit, and `exp4/exp8/dipole2` $\text{N}^2\text{LO}$ regulator-shape checks $\to$ `data/nn_extras.json`.
- `triton_ncsm.cpp` — Antisymmetrized Jacobi-HO NCSM solver ($^3\text{H}$, $^3\text{He}$ point Coulomb, $r_p$, RS-PT mode, verified $V_{3N}^{\rm ct}(c_E)$ and $V_{3N}^{1\pi\text{-ct}}(c_D)$, built-in `--test`).
- `faddeev_check.py` — Independent 5-channel momentum-space Faddeev cross-check.
- `run_triton_benchmark.py` — Checkpointed $A=3$ benchmark driver (supports `--resume`) $\to$ `data/triton_results.json`.
- `data/pwa93_np.json` — Nijmegen PWA93 $np$ phase shifts (17 partial waves, $T_{\rm lab}=1\text{–}300\text{ MeV}$).
- `reproduce.sh` — Single-core (`OMP/OPENBLAS/MKL/NUMBA_NUM_THREADS=1`, $\le 3\text{ GB}$ RAM) end-to-end reproduction script.
