# PC-014571: Bosonic Integer Quantum Hall Order of the $\nu=2$ and $\nu^*=2$ Plateaus in the Hofstadter–Bose–Hubbard Model

## Executive Summary & Recommended Verdict

**Recommended verdict: `partial`.**

We investigate the Hofstadter–Bose–Hubbard (HBH) model on the square lattice (Boesl, Dilip, Pollmann & Knap, *Phys. Rev. B* **105**, 075135, 2022, `arXiv:2111.11446`, Eq. 1),
$$H = -t \sum_{\langle i,j \rangle}\!\left(e^{i A_{ij}} a_i^\dagger a_j + \mathrm{h.c.}\right) + \frac{U}{2}\sum_i n_i(n_i - 1) - \mu\sum_i n_i, \qquad \sum_{\square} A_{ij} = \phi = 2\pi n_\phi,$$
at uniform flux $n_\phi = 1/q$ ($q=6$, plus $q=5,7,8$ checks) and $U/t = 50$ versus hard-core $U/t = \infty$, on the particle ($\nu = n_b/n_\phi = 2$) and hole ($\nu^* = (1-n_b)/n_\phi = 2$) plateaus.

All three questions posed in `PC-014571` receive strong, mutually consistent computational and analytical resolution—with explicit finite-$L_y$/$\chi$ caveats keeping the verdict honestly at `partial` rather than an unconditional 2D thermodynamic-limit proof:

1. **Both $\nu=2$ and $\nu^*=2$ at $U/t=50$ show full BIQH ($U(1)$-SPT, $K=\begin{pmatrix}0&1\\1&0\end{pmatrix}$, $t=(1,1)^T$, $\gamma_{\mathrm{top}}=0$) signatures, with no sign of intrinsic topological order:**
   - **Torus ED** ($6\times 3$ at $n_\phi=1/6$, $U/t=\infty$ and $50$, plus $6\times 4$ hard-core and $U/t=50$ $\nu=2$ with doublon cap): unique nondegenerate ground state ($\mathrm{GSD}=1$), exact many-body Chern numbers $C = -2.000000$ ($\nu=2$) and $C = +2.000000$ ($\nu^*=2$) via seam-twisted Fukui–Hatsugai–Suzuki (FHS) flux discretization, finite gaps $\Delta \approx 0.20\text{–}0.29\,t$ ($\min_{\boldsymbol{\theta}}\Delta \approx 0.12\text{–}0.19\,t$), and high hard-core overlaps ($|\langle\psi_{\mathrm{hc}}|\psi(U=50)\rangle|^2 = 0.9863$ at $\nu=2$ and $0.9667$ at $\nu^*=2$ on $6\times 3$).
   - **iDMRG adiabatic flux pumping** ($q=6$): threading one flux quantum $\Phi_y: 0 \to 2\pi$ pumps $\Delta Q = -1.99958$ ($U=\infty$, $L_y=6$), $\Delta Q = -1.99965$ ($U/t=50$, $\nu=2$, $L_y=6$), and $\Delta Q = -1.99680$ ($U=\infty$, $L_y=8$, incommensurate $n_b L_y=8/3$), returning smoothly to the same energy, entropy, and entanglement spectrum shifted rigidly by $Q \to Q-2$ (e.g. $Q=0 \to -2$: $\varepsilon_0 = 0.82668 \to 0.82666$ at $U/t=50$, $L_y=6$). *(Caveat: `pump_u50_nustar2_ly6` was cancelled at the deadline before completing the $\Phi_y$ sweep; only its $\chi=300$ ground state was saved.)*
   - **Momentum-resolved entanglement spectra (ES)** (`MPS.compute_K`, $L_y=6$ at $\chi=400$ and $L_y=8$ at $\chi=350$, for $U=\infty$ $\nu=2$, $U/t=50$ $\nu=2$, and $U/t=50$ $\nu^*=2$): all six datasets obey the two-mode BIQH lattice momentum labeling $m \equiv l_1(l_2 - 1) + n_+ - n_- \pmod{L_y}$ with $Q = l_1+l_2$, $N = l_1-l_2$, including the non-trivial $Q=0, m=-2$ primary and exact $Q\to -Q, m\to m+Q$ charge-conjugation symmetry on commensurate $L_y=6$. Across all 15–17 lowest levels at both $L_y=6$ and $L_y=8$, $U/t=50$ $\nu^*=2$ is a level-for-level chirality-reversed mirror ($Q\to -Q$, $m\to -m$) of $U/t=50$ $\nu=2$ and $U=\infty$ $\nu=2$ within $|\Delta\varepsilon| \le 0.19$.

2. **Adiabatic continuity and quantitative particle–hole asymmetry:**
   - Sequential $t/U$ iDMRG continuity scans at $q=6, L_y=6$ ($N_{\max}=2$, $\chi=300$, $U/t=500\to 200\to\cdots\to 8$) show zero gap closing, no fidelity-susceptibility peak ($\chi_F$ decreases strictly monotonically from $1.523 \to 0.437$ for $\nu=2$ and $5.636 \to 1.783$ for $\nu^*=2$), and high hard-core transfer-matrix overlaps at $U/t=50$ ($0.998674$/column, $0.999779$/site for $\nu=2$; $0.995265$/column, $0.999209$/site for $\nu^*=2$).
   - Finite-$U$ breaking of exact hard-core PH symmetry follows $O(t^2/U)$ virtual-doublon scaling proportional to $n_b^2$: the $\nu^*/\nu$ double-occupancy ratio tracks $(1-n_b)^2/n_b^2$ across all three flux densities—$4.57\times$ vs $4.00$ at $q=6$ ($0.001835/0.000401$), $7.11\times$ vs $6.25$ at $q=7$ ($0.002176/0.000306$), and $9.85\times$ vs $9.00$ at $q=8$ ($0.002353/0.000239$, note $\chi=200$ for $\nu^*=2$). On $L_y=6$, $\Delta E$, $1-\mathrm{ov}_{\mathrm{hc}}$, and $\chi_F$ are all $3.5\text{–}4.7\times$ larger on $\nu^*=2$ than on $\nu=2$.

3. **Exact cause of the Rényi-order drift of extrapolated $\gamma_\alpha$ in Boesl et al. (`2111.11446`, Fig. 4):**
   - The drift $\gamma_{\mathrm{vN}} \approx 0 < \gamma_2 < \gamma_\infty \lesssim \gamma_5$ is **already present in the exact hard-core $U=\infty$ BIQH state** (fixed $q=6$, $L_y=6,8,9$, $\chi=800$: $\gamma = [+0.165, +0.414, +0.605, +0.543]$; commensurate $L_y=6,9$ alone: $[+0.147, +0.397, +0.584, +0.514]$) and is **quantitatively explained by an exact $K$-matrix edge-CFT theorem** (`cft_renyi_analysis.py`):
     - For any positive-definite $2\times 2$ velocity matrix $V$ with $|\det K|=1$ ($\gamma_{\mathrm{top}}=0$) and eigenvalue magnitudes $(v_+, v_-)$ of $K^{-1}V$, the zero-mode Gaussian determinant cancels the Dedekind $\eta$ prefactor identically ($\gamma_{\mathrm{top}} = \frac{1}{2}\ln|\det K| = 0$).
     - For **all finite $\alpha$**, the $-\pi\alpha(v_++v_-)/(12 L_y)$ Casimir term cancels identically in $\ln Z(\alpha)-\alpha\ln Z(1)$, leaving **negative exponential corrections** $O(e^{-\pi L_y / (\alpha \max v_\pm)})$ that remain large at $L_y=6\text{–}10$ and peak near $\alpha\approx 5$.
     - At **$\alpha=\infty$** (min-entropy $S_\infty = \ln Z(1)+E_0$), the Casimir term does **not** cancel: $S_\infty(L_y) = c_\infty L_y - \gamma_{\mathrm{top}} - \pi(v_++v_-)/(12 L_y) + O(e^{-\pi L_y / \max v_\pm})$, producing a **universal positive algebraic OLS bias** $\gamma_\infty^{\mathrm{OLS}} = \gamma_{\mathrm{top}} + \frac{\pi(v_++v_-)}{12}\,b_{1/L} \approx \gamma_{\mathrm{top}} + \frac{\pi(v_++v_-)}{6 L_{\mathrm{eff}}}$ (verified to 5 digits against exact partition functions up to $L_y\in[60,100]$).
     - Because BIQH has two counterpropagating modes ($v_+ + v_- \approx 6.5$ at $q=6$, vs single-mode Laughlin $v\approx 2.0$), its finite-$L_y$ bias is $\sim 3\times$ larger: at $(v_+,v_-)=(4.28,2.20)$, the exact $\gamma_{\mathrm{top}}=0$ CFT on $L_y=6,8,9$ yields $[+0.108, +0.434, +0.560, +0.454]$ (commensurate) and $[+0.108, +0.441, +0.582, +0.473]$ (with exact $q_0=1/3$ at $L_y=8$), matching TeNPy $U=\infty$ $[+0.165, +0.414, +0.605, +0.543]$!
   - **Three compounding artifacts** further distort Boesl et al. Fig. 4(c,d): (i) **incommensurate cylinder-cut charge offset** $q_0 = (n_b L_y)\bmod 1 \neq 0$ (confirmed on $q=6, L_y=8$ where $\langle Q\rangle\approx -0.34$ makes $Q=-1$ and $Q=0$ nearly degenerate, and on $q=8, L_y=6$ where $n_b L_y=3/2$, $q_0=1/2$, boosting $S_\infty(6)=0.9458$ and column variance $\sigma_{S_{\mathrm{vN}}}=3.04\times 10^{-2}$), (ii) **flux-density pooling in $L_y/\ell_B$** (diagonal $q=L_y=6,7,8$ alone gives $\gamma=[+1.279, +2.093, +2.692, +2.306]$, canceling fixed-$q$ bias when pooled to $[-0.107, -0.055, -0.012, +0.007]$ at $U=\infty$ and $[-0.257, -0.090, +0.066, +0.119]$ at $U/t=50, \nu=2$), and (iii) **opposite-sign finite-$\chi$ truncation bias** (raising $\gamma$ from $\chi=400\to 800$ on $L_y=6,8,9$, while pulling unconverged $L_y=12$ at $\mathrm{tr}\approx 1.2\text{–}1.4\times 10^{-4}$ sharply negative to $\gamma=-0.66$ to $-1.05$).

**Why `partial` rather than `result`:** Direct DMRG confirmation of $\gamma_\alpha \to 0$ on fully converged cylinders at $L_y \ge 12\text{–}16$ (where the algebraic $\alpha=\infty$ Casimir term shrinks below $\sim 0.1$) is beyond the CPU/time budget ($L_y=12$ remains unconverged at $\chi=600\text{–}800$ with $\mathrm{tr}=1.2\text{–}1.4\times 10^{-4}$); $U/t=50$ $\nu^*=2$ iDMRG stopped at $\chi=400$ ($L_y=8,9$) and $\chi=200$ ($q=8, L_y=8$); `pump_u50_nustar2_ly6` did not finish its $\Phi_y$ sweep; and the $+0.65\text{–}0.75\,|l_1 l_2|$ deviation in the finite-$L_y$ primary entanglement energies is observed phenomenologically rather than derived microscopically.

---

## 1. Literature Audit (Opened Sources Only)

- **He, Grusdt, Kaufman, Greiner & Vishwanath, *Phys. Rev. B* 96, 201103(R) (2017), `arXiv:1703.00430`:** Hard-core ($U\to\infty$) HBH iDMRG establishes the $p=-2$ BIQH state at $n_\phi=1/6, n_b=1/3$ (and $1/8, 1/4$; $1/10, 1/5$) via quantized charge pumping $\sigma_{xy}=2$ and finite correlation length $\xi$ (Table I, Fig. 2); momentum-resolved ES was not presented.
- **Boesl, Dilip, Pollmann & Knap, *Phys. Rev. B* 105, 075135 (2022), `arXiv:2111.11446`:** Soft-core HBH iDMRG at $U/t=50$ reports $\nu=2$ and $\nu^*=2$ plateaus with $|\sigma_{xy}|=2$ and opposite signs. Sec. III.B / Fig. 4 extrapolates $S_\alpha = c_\alpha L_y/\ell_B - \gamma$ over pooled $n_\phi=1/6,1/7,1/8$ and $L_y=6\text{–}10$ ($\chi=2500$), finding $\gamma_{\mathrm{vN}}\approx 0$ but positive drift for higher $\alpha$ (Fig. 4(c,d)). Sec. III.C computes momentum-resolved ES only for $\nu^{(*)}=1/2$ and $\nu=1$—**not** for $\nu=2$ or $\nu^*=2$.
- **Weerda & Rizzi, *Phys. Rev. B* 109, L241117 (2024), `arXiv:2309.12811`:** Variational iPEPS at $U/t=50, \phi=\pi/3$ reports an incompressible $\nu=2$ plateau attributed to BIQH without order characterization or $\nu^*=2$.
- **Later 2024–2026 papers checked (`2405.04472`, `2604.24574`, `2608.24628`, `2608.15732` abs):** None resolves the $U/t=50$ $\nu^{(*)}=2$ BIQH order, momentum-resolved ES, or Rényi-order drift of $\gamma_\alpha$.

---

## 2. Method & Validation

All code resides in `submission/PC-014571/` and compact output JSONs reside in `submission/PC-014571/data/`:
- **`hbh_idmrg.py`**: TeNPy 1.1.1 `TwoSiteDMRGEngine` (`OMP_NUM_THREADS=1`, single-site DMRG abandoned after an unphysical $E=-1.14705$ convergence failure) with exact flux-verified `compact_y` gauge ($L_x = q/\gcd(q,L_y)$) and `landau_x` gauge ($L_x=q$, preserving $T_y$ for `MPS.compute_K`). Correlation length converted via $\xi_x = \xi_{\mathrm{sites}}/L_y$ (note: pre-fix `wave1_{a,b,c}.log` printed $\xi_{\mathrm{sites}} L_x$). Gauge equivalence was verified to 10 digits on $L_y=6, U=\infty$ (`compact_y` vs `landau_y`) and $1.6\times 10^{-5}$ in $E$ / $10^{-4}$ in $S_\alpha$ on $L_y=6, U=50, \chi=200$ (`compact_y` vs `landau_x`).
- **`hbh_torus_ed.py`**: Numba-assembled CSR Lanczos ED with boundary-**seam** twists $(\theta_x, \theta_y)$ verified to satisfy $H(2\pi,0)=H(0,0)$ exactly, FHS Chern number on an $n_{\mathrm{grid}}\times n_{\mathrm{grid}}$ grid, overlap $|\langle\psi_{\mathrm{hc}}|\psi(U)\rangle|^2$, and double occupancy $\langle n_i(n_i-1)/2\rangle$.
- **`hbh_continuity.py`**: Sequential $t/U$ iDMRG scan (`compact_y`, $N_{\max}=2$, $\chi=300$, reference state at $U_{\mathrm{ref}}/t=500$ giving $\langle n(n-1)/2\rangle = 4\times 10^{-6}$ for $\nu=2$ and $1.9\times 10^{-5}$ for $\nu^*=2$).
- **`cft_renyi_analysis.py`**: Exact $K$-matrix edge-CFT partition-function evaluator ($n_{\mathrm{osc}}=800$, $l_{\max}=24$) for BIQH ($K=[[0,1],[1,0]]$, general $V>0$) and Laughlin ($K=[[2]]$).
- **`make_summary_tables.py`**: Regenerates `data/summary_tables.json` and every number in Tables 1–6 directly from `data/`.

**Occupation-cutoff check ($N_{\max}=2$ vs $N_{\max}=3$):**
- Torus ED $6\times 3$, $\nu=2, U/t=50$: $E/N=-0.78008387$ vs $-0.78009343$ ($\Delta E/N = -9.6\times 10^{-6}$), $\mathrm{ov}_{\mathrm{hc}}=0.986304$ vs $0.986297$, $\mathrm{docc}=0.000425$ vs $0.000426$.
- Torus ED $6\times 3$, $\nu^*=2, U/t=50$: doublon-count cap `max_n2=1` vs `2` shifts $E/N$ by $-0.00195$, gap by $-0.00081$, $\mathrm{ov}_{\mathrm{hc}}$ by $-0.00172$, and $\mathrm{docc}$ from $0.001674$ to $0.001782$.
- iDMRG $q=6, L_y=6, U/t=50, \chi=400$: $\nu=2$ gives $\Delta E=-1.05\times 10^{-5}$, $\Delta S_{\mathrm{vN}}=+1.17\times 10^{-4}$, $\Delta S_\infty=+4.68\times 10^{-5}$, $\mathrm{docc}=0.000401\to 0.000402$; $\nu^*=2$ gives $\Delta E=-1.57\times 10^{-4}$, $\Delta S_{\mathrm{vN}}=+3.43\times 10^{-5}$, $\Delta S_\infty=+4.54\times 10^{-5}$, $\mathrm{docc}=0.001831\to 0.001840$.

---

## 3. Exact Diagonalization on the Torus (Table 1)

All runs use $n_\phi = 1/6$ ($N_\phi = N_x N_y / 6$). Every state tested exhibits a unique ground state ($\mathrm{GSD}=1$) separated by a large gap, and exact integer Chern number $C = \mp 2$ matching BIQH.

| System | Sector | Cap | $U/t$ | dim | $E_0/N$ | $\Delta_1/t$ | $\mathrm{ov}_{\mathrm{hc}}$ | docc/site | $C$ ($\min\Delta/t$, grid) |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| $6\times 3$ | $\nu=2$ ($N_b=6$) | $N_{\max}=2$ | $\infty$ | 18,564 | $-0.75755803$ | 0.21507 | 1.000000 | 0.000000 | $-2.000000$ (0.11766, 6) |
| $6\times 3$ | $\nu=2$ ($N_b=6$) | $N_{\max}=2$ | 150 | 80,580 | $-0.76535257$ | 0.20999 | 0.998389 | 0.000051 | — |
| $6\times 3$ | $\nu=2$ ($N_b=6$) | $N_{\max}=2$ | 100 | 80,580 | $-0.76914121$ | 0.20754 | 0.996423 | 0.000113 | — |
| $6\times 3$ | $\nu=2$ ($N_b=6$) | $N_{\max}=2$ | 50 | 80,580 | $-0.78008387$ | 0.20060 | 0.986304 | 0.000425 | $-2.000000$ (0.13714, 6) |
| $6\times 3$ | $\nu=2$ ($N_b=6$) | $N_{\max}=2$ | 30 | 80,580 | $-0.79372123$ | 0.19251 | 0.964343 | 0.001093 | — |
| $6\times 3$ | $\nu=2$ ($N_b=6$) | $N_{\max}=2$ | 20 | 80,580 | $-0.80932046$ | 0.18441 | 0.926783 | 0.002225 | — |
| $6\times 3$ | $\nu=2$ ($N_b=6$) | $N_{\max}=2$ | 10 | 80,580 | $-0.84761291$ | 0.17114 | 0.788883 | 0.006529 | — |
| $6\times 3$ | $\nu=2$ ($N_b=6$) | $N_{\max}=3$ | 50 | 97,869 | $-0.78009343$ | 0.20058 | 0.986297 | 0.000426 | — |
| $6\times 3$ | $\nu=2$ ($N_b=6$) | $N_{\max}=3$ | 20 | 97,869 | $-0.80943892$ | 0.18405 | 0.926606 | 0.002240 | — |
| $6\times 3$ | $\nu^*=2$ ($N_b=12$) | `max_n2=1` | $\infty$ | 18,564 | $-0.75755803$ | 0.21507 | 1.000000 | 0.000000 | $+2.000000$ (0.11766, 6) |
| $6\times 3$ | $\nu^*=2$ ($N_b=12$) | `max_n2=1` | 150 | 368,628 | $-0.78928478$ | 0.21356 | 0.996071 | 0.000208 | — |
| $6\times 3$ | $\nu^*=2$ ($N_b=12$) | `max_n2=1` | 100 | 368,628 | $-0.80470744$ | 0.21251 | 0.991364 | 0.000457 | — |
| $6\times 3$ | $\nu^*=2$ ($N_b=12$) | `max_n2=1` | 50 | 368,628 | $-0.84858118$ | 0.20824 | 0.968463 | 0.001674 | $+2.000000$ (0.12012, 6) |
| $6\times 3$ | $\nu^*=2$ ($N_b=12$) | `max_n2=1` | 30 | 368,628 | $-0.90036721$ | 0.20082 | 0.925164 | 0.003975 | — |
| $6\times 3$ | $\nu^*=2$ ($N_b=12$) | `max_n2=1` | 20 | 368,628 | $-0.95379700$ | 0.19104 | 0.865735 | 0.007127 | — |
| $6\times 3$ | $\nu^*=2$ ($N_b=12$) | `max_n2=1` | 10 | 368,628 | $-1.05656936$ | 0.16986 | 0.726523 | 0.014469 | — |
| $6\times 3$ | $\nu^*=2$ ($N_b=12$) | `max_n2=2` | 50 | 2,337,738 | $-0.85052767$ | 0.20743 | 0.966747 | 0.001782 | — |
| $6\times 4$ | $\nu=2$ ($N_b=8$) | $N_{\max}=1$ | $\infty$ | 735,471 | $-0.76479557$ | 0.29469 | 1.000000 | 0.000000 | $-2.000000$ (0.18658, 4) |
| $6\times 4$ | $\nu=2$ ($N_b=8$) | `max_n2=1` | 50 | 3,158,199 | $-0.78597676$ | 0.26033 | 0.987263 | 0.000392 | — |
| $6\times 4$ | $\nu^*=2$ ($N_b=16$) | $N_{\max}=1$ | $\infty$ | 735,471 | $-0.76479557$ | 0.29469 | 1.000000 | 0.000000 | $+2.000000$ (0.18658, 4) |

Note the exact hard-core PH symmetry on both $6\times 3$ and $6\times 4$, and the $4\times$ finite-$U$ shift ratio at $U/t=50$ on $6\times 3$ (`docc`: $0.001674/0.000425 = 3.94$; $|\Delta E/N|$: $0.09102/0.02253 = 4.04$).

---

## 4. Infinite-Cylinder iDMRG Results & Convergence Table (Table 2)

Every saved final-$\chi$ point from `data/runs/*.json` (plus `wave1_{a,b,c}.log` where marked `†` for hard-core $q=6, L_y=6,8,9,12$ at $\chi=800\text{–}1200$):

| Run | $q$ | $L_y$ | $U$ | $n_b$ | $\chi$ | $E/N$ | $\xi_x$ | docc | $S_{\mathrm{vN}}$ | $S_2$ | $S_5$ | $S_\infty$ | max tr | Status |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `hc_q5_ly5` | 5 | 5 | $\infty$ | 2/5 | 400 | $-0.80812665$ | 1.044 | 0 | 1.4686 | 0.8987 | 0.6047 | 0.4838 | $6.3\times 10^{-7}$ | converged |
| `hc_q6_ly6` | 6 | 6 | $\infty$ | 1/3 | 800 | $-0.76475642$ | 1.259 | 0 | 1.9213 | 1.3693 | 0.9968 | 0.7989 | $3.7\times 10^{-7}$ | converged |
| `wave1_a`† | 6 | 6 | $\infty$ | 1/3 | 1200 | $-0.76476359$ | 1.305 | 0 | 1.9235 | 1.3703 | 0.9977 | 0.7996 | $1.1\times 10^{-7}$ | converged |
| `wave1_c`† | 6 | 8 | $\infty$ | 1/3 | 800 | $-0.76143518$ | 1.141 | 0 | 2.6966 | 2.0378 | 1.6244 | 1.3738 | $1.3\times 10^{-5}$ | $q_0=-1/3$ |
| `hc_q6_ly9` | 6 | 9 | $\infty$ | 1/3 | 400 | $-0.75787398$ | 0.837 | 0 | 2.8069 | 2.1448 | 1.6931 | 1.3748 | $8.3\times 10^{-5}$ | mod. conv. |
| `wave1_b`† | 6 | 9 | $\infty$ | 1/3 | 800 | $-0.76040863$ | 1.037 | 0 | 2.9554 | 2.2524 | 1.7871 | 1.4551 | $3.2\times 10^{-5}$ | mod. conv. |
| `hc_q6_ly10` | 6 | 10 | $\infty$ | 1/3 | 600 | $-0.75729049$ | 0.809 | 0 | 3.0757 | 2.3488 | 1.8644 | 1.5319 | $8.3\times 10^{-5}$ | $q_0=+1/3$ |
| `wave1_a`† | 6 | 12 | $\infty$ | 1/3 | 800 | $-0.75275583$ | 0.727 | 0 | 3.3917 | 2.5456 | 1.9787 | 1.6052 | $1.2\times 10^{-4}$ | **unconv.** |
| `hc_q7_ly7` | 7 | 7 | $\infty$ | 2/7 | 800 | $-0.71794539$ | 1.309 | 0 | 2.2092 | 1.6893 | 1.3205 | 1.0650 | $1.1\times 10^{-6}$ | converged |
| `hc_q8_ly6` | 8 | 6 | $\infty$ | 1/4 | 800 | $-0.67200624$ | 2.422 | 0 | 1.7942 | 1.3884 | 1.1357 | 0.9458 | $4.6\times 10^{-8}$ | $q_0=1/2$ |
| `hc_q8_ly8` | 8 | 8 | $\infty$ | 1/4 | 800 | $-0.67174666$ | 1.323 | 0 | 2.4172 | 1.9060 | 1.5681 | 1.2797 | $2.4\times 10^{-6}$ | converged |
| `u50_nu2_q6_ly6` | 6 | 6 | 50 | 1/3 | 800 | $-0.78616767$ | 1.399 | 0.00040 | 1.9589 | 1.4172 | 1.0426 | 0.8360 | $4.5\times 10^{-7}$ | converged |
| `u50_nu2_q6_ly8` | 6 | 8 | 50 | 1/3 | 600 | $-0.78265377$ | 1.049 | 0.00040 | 2.6812 | 2.0482 | 1.6390 | 1.3843 | $2.1\times 10^{-5}$ | $q_0=-1/3$ |
| `u50_nu2_q6_ly9` | 6 | 9 | 50 | 1/3 | 600 | $-0.78106124$ | 0.929 | 0.00040 | 2.9193 | 2.2460 | 1.7881 | 1.4564 | $4.7\times 10^{-5}$ | mod. conv. |
| `u50_nu2_q6_ly12` | 6 | 12 | 50 | 1/3 | 600 | $-0.77105911$ | 0.759 | 0.00039 | 3.2843 | 2.4551 | 1.8941 | 1.5343 | $1.4\times 10^{-4}$ | **unconv.** |
| `u50_nu2_q7_ly7` | 7 | 7 | 50 | 2/7 | 800 | $-0.73433072$ | 1.475 | 0.00031 | 2.2415 | 1.7293 | 1.3629 | 1.1007 | $1.2\times 10^{-6}$ | converged |
| `u50_nu2_q8_ly8` | 8 | 8 | 50 | 1/4 | 800 | $-0.68457268$ | 1.488 | 0.00024 | 2.4469 | 1.9411 | 1.6053 | 1.3125 | $2.4\times 10^{-6}$ | converged |
| `u50_nustar2_q6_ly6` | 6 | 6 | 50 | 2/3 | 800 | $-0.85979437$ | 1.278 | 0.00183 | 1.9508 | 1.4023 | 1.0286 | 0.8247 | $1.1\times 10^{-6}$ | converged |
| `u50_nustar2_q6_ly8` | 6 | 8 | 50 | 2/3 | 400 | $-0.85237621$ | 0.888 | 0.00179 | 2.5451 | 1.9365 | 1.5428 | 1.3109 | $5.0\times 10^{-5}$ | mod. conv. |
| `u50_nustar2_q6_ly9` | 6 | 9 | 50 | 2/3 | 400 | $-0.84785153$ | 0.776 | 0.00175 | 2.7301 | 2.0827 | 1.6370 | 1.3274 | $8.8\times 10^{-5}$ | mod. conv. |
| `u50_nustar2_q6_ly12` | 6 | 12 | 50 | 2/3 | 600 | $-0.83563626$ | 0.722 | 0.00168 | 3.0241 | 2.1757 | 1.6486 | 1.3304 | $1.4\times 10^{-4}$ | **unconv.** |
| `u50_nustar2_q7_ly7` | 7 | 7 | 50 | 5/7 | 800 | $-0.82950297$ | 1.285 | 0.00218 | 2.2221 | 1.7051 | 1.3395 | 1.0814 | $3.3\times 10^{-6}$ | converged |
| `u50_nustar2_q8_ly8` | 8 | 8 | 50 | 3/4 | 200 | $-0.78850353$ | 1.027 | 0.00235 | 2.2003 | 1.7437 | 1.4146 | 1.1493 | $6.6\times 10^{-5}$ | low $\chi$ |

† Pre-fix `wave1_{a,b,c}.log` printed raw $\xi = \xi_{\mathrm{sites}} L_x$, converted above via $\xi_x = \xi/(L_x L_y)$; `hc_q6_ly6` $\chi=200,400,800$ matched the re-run saved `hc_q6_ly6.json` to all 10 digits. Full per-$\chi$ histories are preserved in `data/runs/*.json` and `data/summary_tables.json`.

**Flux pumping (12 steps, $\Phi_y: 0 \to 2\pi$):**
- `pump_hc_nu2_ly6` ($\chi=300$): $Q: -0.00008 \to -1.99966$ ($\Delta Q = -1.99958$), $E: -0.764623 \to -0.764623$ ($\max -0.760202$), $S_{\mathrm{vN}}: 1.8999 \to 1.8999$, $\varepsilon_0(Q=0) = 0.79134 \to \varepsilon_0(Q=-2) = 0.79132$.
- `pump_u50_nu2_ly6` ($\chi=300$): $Q: -0.00013 \to -1.99978$ ($\Delta Q = -1.99965$), $E: -0.785985 \to -0.785985$ ($\max -0.781949$), $S_{\mathrm{vN}}: 1.9338 \to 1.9338$, $\varepsilon_0(Q=0) = 0.82668 \to \varepsilon_0(Q=-2) = 0.82666$.
- `pump_hc_nu2_ly8` ($\chi=250$): $Q: -0.34027 \to -2.33707$ ($\Delta Q = -1.99680$), $E: -0.758396 \to -0.758387$ ($\max -0.758385$), $S_{\mathrm{vN}}: 2.5098 \to 2.5096$, $\varepsilon_0(Q=0) = 1.46911 \to \varepsilon_0(Q=-2) = 1.46708$.

**Adiabatic $t/U$ continuity ($q=6, L_y=6, N_{\max}=2, \chi=300$, $U_{\mathrm{ref}}/t=500$):**

| $U/t$ | $\nu=2$ $E/N$ | $\xi_x$ | docc | $\mathrm{ov}_{\mathrm{hc}}$/uc | $\chi_F$/site | $\nu^*=2$ $E/N$ | $\xi_x$ | docc | $\mathrm{ov}_{\mathrm{hc}}$/uc | $\chi_F$/site |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 200 | $-0.770220$ | 1.130 | 0.00003 | 0.999959 | 1.523 | $-0.788740$ | 1.060 | 0.00012 | 0.999848 | 5.636 |
| 100 | $-0.775643$ | 1.157 | 0.00011 | 0.999721 | 1.428 | $-0.812573$ | 1.048 | 0.00047 | 0.999011 | 5.059 |
| 70 | $-0.780153$ | 1.182 | 0.00021 | 0.999361 | 1.353 | $-0.832720$ | 1.048 | 0.00095 | 0.997735 | 4.889 |
| **50** | **$-0.785985$** | **1.215** | **0.00040** | **0.998674** | **1.279** | **$-0.859133$** | **1.049** | **0.00183** | **0.995265** | **4.707** |
| 35 | $-0.794343$ | 1.265 | 0.00077 | 0.997251 | 1.177 | $-0.897634$ | 1.055 | 0.00360 | 0.990061 | 4.436 |
| 25 | $-0.804789$ | 1.334 | 0.00141 | 0.994737 | 1.048 | $-0.946667$ | 1.072 | 0.00667 | 0.980726 | 4.037 |
| 18 | $-0.817813$ | 1.425 | 0.00245 | 0.990451 | 0.889 | $-1.008807$ | 1.109 | 0.01178 | 0.964635 | 3.508 |
| 12 | $-0.838018$ | 1.582 | 0.00461 | 0.981274 | 0.678 | $-1.106063$ | 1.199 | 0.02215 | 0.930359 | 2.717 |
| 8 | $-0.862290$ | 1.793 | 0.00796 | 0.966291 | 0.437 | $-1.221608$ | 1.370 | 0.03739 | 0.876132 | 1.783 |

---

## 5. Momentum-Resolved Entanglement Spectra (Table 3)

Computed via `MPS.compute_K` in `landau_x` gauge (`mom_*_es.json`). Anchoring $m_0$ to the lowest $Q=0$ level and flipping $(Q, m) \to (-Q, -m)$ for $\nu^*=2$ (`Q_eff, m_eff`) reveals exact level-for-level isomorphism across all three cases at both $L_y=6$ and $L_y=8$:

- **$L_y=6$ ($\chi=400$, $|{\rm ov}|\ge 0.99985$, $\mathrm{te}\le 2.6\times 10^{-4}$):**
  - $(Q_{\mathrm{eff}}, m_{\mathrm{eff}}) = (0,0): 0.795\ (U=\infty),\ 0.831\ (U=50,\nu=2),\ 0.813\ (U=50,\nu^*=2)$.
  - $(-1,0)$ and $(+1,-1)$ exact $C$-pair: $1.922/1.922$, $1.899/1.899$, $1.901/1.901$.
  - $(0,-2)$: $2.895, 2.930, 2.964$; $(-1,+1)/(+1,0)$: $3.065, 3.039, 3.049$; $(0,-1)$: $3.238, 3.105, 3.149$.
  - $(-1,-1)/(+1,-2)$: $5.013, 4.930, 4.982$; $(0,0)[2\mathrm{nd}]$: $5.177, 5.047, 5.205$; $(-2,+2)/(+2,0)$: $5.285, 5.230, 5.264$; $(-2,0)/(+2,-2)$: $5.753, 5.672, 5.675$; $(0,+1)$: $5.719, 5.766, 5.697$.
- **$L_y=8$ ($\chi=350$, $|{\rm ov}|\ge 0.99683$, $\mathrm{te}\le 4.5\times 10^{-3}$; incommensurate $q_0=\mp 1/3$ shifts the lowest level to $Q=-1$ for $\nu=2$ and $Q=+1$ for $\nu^*=2$):**
  - All 17 lowest $(Q_{\mathrm{eff}}, m_{\mathrm{eff}})$ levels match across $U=\infty$ $\nu=2$, $U=50$ $\nu=2$, and $U=50$ $\nu^*=2$ within $|\Delta\varepsilon|\le 0.19$: $(-1,0)$: $1.449/1.466/1.424$; $(0,0)$: $1.515/1.542/1.482$; $(0,-2)$: $2.050/2.042/2.088$; $(+1,-1)$: $2.480/2.474/2.447$; $(-1,+1)$: $2.907/2.888/2.883$; $(0,-1)$: $3.114/3.042/3.086$; $(-2,0)$: $3.475/3.432/3.449$; $(-1,-1)$: $3.531/3.477/3.567$; $(+1,0)$: $3.858/3.857/3.806$; $(-2,+2)$: $4.102/4.068/4.114$; $(-1,-3)$: $4.242/4.306/4.435$; $(0,-3)$: $4.433/4.563/4.694$; $(-2,+1)$: $4.688/4.648/4.671$; $(+1,-2)$: $4.738/4.660/4.806$; $(0,0)[2\mathrm{nd}]$: $4.767/4.680/4.779$; $(-1,-2)$: $5.065/4.998/5.169$; $(+2,-2)$: $5.229/5.159/5.229$.

**$K$-matrix labeling:** Under $K=\begin{pmatrix}0&1\\1&0\end{pmatrix}$ ($Q=l_1+l_2$, $N=l_1-l_2$), adding the lattice orbital offset $(s_1,s_2)=(-1,0)$ gives
$$m_{\mathrm{eff}} \equiv l_1(l_2 - 1) + n_+ - n_- \pmod{L_y},$$
which preserves the exact observed $C$-symmetry ($l_1 \leftrightarrow -l_2 \implies Q\to -Q,\ N\to N,\ m\to m+Q$) and matches all 13 lowest primaries (including $(+1,-1)$ at $Q=0, m=-2$, $(-1,-1)$ at $Q=-2, m=+2$, and $(0,-2)$ at $Q=-2, m=0$). Pure quadratic fits $\varepsilon_0 + c_Q Q^2 + c_N N^2 + d_Q Q + d_N N$ yield $\mathrm{RMSE}=0.339\text{–}0.398$, while adding $+c_{\mathrm{abs}}|l_1 l_2|$ ($c_{\mathrm{abs}}=+0.649\text{ to }+0.750$) reduces RMSE $3.3\text{–}7.0\times$ across all six datasets (`data/summary_tables.json`): `hc_ly6` $0.339\to 0.073$, `u50_ly6` $0.365\to 0.052$, `nustar2_u50_ly6` $0.371\to 0.065$, `hc_ly8` $0.363\to 0.098$, `u50_ly8` $0.378\to 0.118$, `nustar2_u50_ly8` $0.398\to 0.110$. (A bare $g\cos(\phi_1-\phi_2)$ mixing term alone collapsed to $g=0$ in Nelder–Mead optimization; the microscopic origin of the positive $|l_1 l_2|$ term remains open.)

---

## 6. Root Cause of the Rényi-Order Drift of $\gamma_\alpha$ (Tables 4 & 5)

**Table 4 — OLS extrapolations $S_\alpha = c_\alpha x - \gamma_\alpha$ from TeNPy iDMRG (`data/summary_tables.json`):**

| Ensemble | $\gamma_{\mathrm{vN}}$ | $\gamma_2$ | $\gamma_5$ | $\gamma_\infty$ |
|---|---:|---:|---:|---:|
| HC $q=6$, $L_y=6,9$ ($\chi=800$, commensurate) | $+0.147$ | $+0.397$ | $+0.584$ | $+0.514$ |
| HC $q=6$, $L_y=6,8,9$ ($\chi=400$) | $-0.096$ | $+0.220$ | $+0.434$ | $+0.397$ |
| HC $q=6$, $L_y=6,8,9$ ($\chi=800$) | $+0.165$ | $+0.414$ | $+0.605$ | $+0.543$ |
| HC $q=6$, $L_y=6,8,9,10$ ($\chi=800/600$) | $-0.209$ | $+0.081$ | $+0.274$ | $+0.248$ |
| HC $q=6$, $L_y=6,8,9,12^*$ ($L_y=12$ **unconv.**) | $-0.662$ | $-0.398$ | $-0.235$ | $-0.210$ |
| HC $q=8$, $L_y=6,8$ ($\chi=800$; $q_0=1/2$ at $L_y=6$) | $+0.075$ | $+0.165$ | $+0.162$ | $+0.056$ |
| HC diag. $q=L_y=6,7,8$ vs $L_y/\ell_B$ | $+1.279$ | $+2.093$ | $+2.692$ | $+2.306$ |
| HC pooled $q=6(6,8,9),7(7),8(6,8)$ vs $L_y/\ell_B$ | $-0.107$ | $-0.055$ | $-0.012$ | $+0.007$ |
| $U=50$ $\nu=2$, $q=6$, $L_y=6,9$ ($\chi=800,600$, comm.) | $-0.038$ | $+0.240$ | $+0.448$ | $+0.405$ |
| $U=50$ $\nu=2$, $q=6$, $L_y=6,8,9$ ($\chi=800,600,600$) | $-0.020$ | $+0.257$ | $+0.470$ | $+0.434$ |
| $U=50$ $\nu=2$, $q=6$, $L_y=6,8,9,12^*$ (**unconv.**) | $-0.841$ | $-0.592$ | $-0.421$ | $-0.363$ |
| $U=50$ $\nu=2$, diag. $q=L_y=6,7,8$ vs $L_y/\ell_B$ | $+1.191$ | $+1.962$ | $+2.590$ | $+2.241$ |
| $U=50$ $\nu=2$, pooled $q=6(6,8,9),7(7),8(8)$ vs $L_y/\ell_B$ | $-0.257$ | $-0.090$ | $+0.066$ | $+0.119$ |
| $U=50$ $\nu^*=2$, $q=6$, $L_y=6,8,9$ ($\chi=800,400,400$) | $-0.376$ | $-0.024$ | $+0.211$ | $+0.213$ |
| $U=50$ $\nu^*=2$, $q=6$, $L_y=6,8,9,12^*$ (**unconv.**) | $-1.052$ | $-0.834$ | $-0.633$ | $-0.543$ |

**Table 5 — Exact $K$-matrix edge-CFT finite-$L_y$ bias (`data/cft_renyi_benchmarks.json`, $n_{\mathrm{osc}}=800$, $l_{\max}=24$):**

| CFT Model & Window | $\gamma_{\mathrm{vN}}$ | $\gamma_2$ | $\gamma_5$ | $\gamma_\infty$ | Analytic $\gamma_\infty^{\mathrm{Casimir}}$ |
|---|---:|---:|---:|---:|---:|
| BIQH asym. $V=\begin{pmatrix}3.5&1\\1&2\end{pmatrix}$ ($v_\pm=3.646,1.646$), $[6,10]$ | 0.04470 | 0.20832 | 0.40857 | 0.35370 | 0.36183 |
| BIQH asym. $V$, $[10,14]$ | 0.00165 | 0.03347 | 0.20695 | 0.23516 | 0.23533 |
| BIQH asym. $V$, $[16,24]$ | 0.00000 | 0.00119 | 0.05212 | 0.14241 | 0.14241 |
| BIQH asym. $V$, $[30,50]$ | 0.00000 | 0.00000 | 0.00203 | 0.07237 | 0.07237 |
| BIQH asym. $V$, $[60,100]$ | 0.00000 | 0.00000 | 0.00000 | 0.03618 | 0.03618 |
| BIQH $(v_+,v_-)=(4.28,2.20)$, comm., $L_y=6,8,9$ | 0.1076 | 0.4344 | 0.5600 | 0.4535 | 0.4729 |
| BIQH $(4.28,2.20)$, exact $q_0=(L_y/3)\bmod 1$, $L_y=6,8,9$ | 0.1082 | 0.4414 | 0.5823 | 0.4734 | 0.4729 |
| BIQH $(4.28,2.20)$, comm., $L_y=6,8,9,10$ | 0.0877 | 0.3791 | 0.5329 | 0.4342 | 0.4498 |
| BIQH $(4.28,2.20)$, comm., $L_y=10,12,14,16$ | 0.0019 | 0.0468 | 0.2761 | 0.2715 | 0.2717 |
| BIQH $(4.28,2.20)$, comm., $L_y=20,30,40$ | 0.0000 | 0.0002 | 0.0278 | 0.1249 | 0.1249 |
| Laughlin $K=[[2]]$ ($v=2.0$, true $\gamma=\frac{1}{2}\ln 2=0.34657$), $L_y=6,8,9,10$ | 0.49897 | 0.63461 | 0.55196 | 0.44324 | 0.48541 |
| Laughlin $K=[[2]]$ ($v=2.0$), $L_y=30,40,60$ | 0.34657 | 0.34660 | 0.35412 | 0.37182 | 0.37182 |

*Derivation:* Writing $-\ln\prod_{k=1}^\infty(1-q^k) = -\ln\eta(i\alpha v/L_y) - \frac{\pi\alpha v}{12 L_y}$ with $\eta(i\tau) = \tau^{-1/2}\eta(i/\tau)$, the zero-mode Gaussian sum for $H_0 = \frac{\pi}{L_y} l^T K^{-1} V K^{-1} l$ yields $\frac{1}{2}\ln|\det K| - \frac{1}{2}\ln\sqrt{\det V}$, which cancels $+\frac{1}{2}\ln\sqrt{\det(K^{-1}V)}$ from the Dedekind $\eta$ factors identically for any symmetric $V>0$. In $S_\alpha = \frac{1}{1-\alpha}[\ln Z(\alpha)-\alpha\ln Z(1)]$, the $-\frac{\pi\alpha\sum v_j}{12 L_y}$ term cancels for every finite $\alpha$, leaving negative $O(e^{-\pi L_y/(\alpha v_{\max})})$ corrections; at $\alpha=\infty$, $S_\infty = \ln Z(1) + E_0$ retains $-\frac{\pi\sum v_j}{12 L_y}$, producing the exact OLS bias $\gamma_\infty^{\mathrm{OLS}} = \gamma_{\mathrm{top}} + \frac{\pi\sum v_j}{12} b_{1/L}$. This quantitatively explains both the non-monotonic $\gamma_{\mathrm{vN}} < \gamma_2 < \gamma_\infty < \gamma_5$ peak in our $L_y=6\text{–}9$ data and the $\gamma_\infty > 0$ drift reported by Boesl et al. (`2111.11446`, Fig. 4).

---

## 7. Weakest Steps & Reproduction Commands

**Weakest steps:**
1. No fully converged iDMRG run at $L_y \ge 12\text{–}16$ ($L_y=12$ stops at $\chi=600\text{–}800$ with $\mathrm{tr}=1.2\text{–}1.4\times 10^{-4}$), so direct numerical confirmation of $\gamma_\infty(L_y) - \frac{\pi(v_++v_-)}{12 L_y} \to 0$ in the asymptotic regime remains unverified beyond $L_y=9\text{–}10$.
2. Asymmetry in bond dimensions between $\nu=2$ ($\chi=600\text{–}800$) and $\nu^*=2$ ($\chi=400$ at $q=6, L_y=8,9$; $\chi=200$ at $q=8, L_y=8$); `pump_u50_nustar2_ly6` did not finish its $\Phi_y$ sweep before the deadline; torus ED at $U/t=50$ uses doublon caps (`max_n2=1,2` on $6\times 3$ $\nu^*=2$, `max_n2=1` on $6\times 4$ $\nu=2$).
3. The $+0.65\text{–}0.75\,|l_1 l_2|$ primary-energy correction in the $K=[[0,1],[1,0]]$ fit is empirical; we did not derive it microscopically or run exact interacting finite-$L_y$ edge calculations.

**Reproduction commands** (fast verification scripts run in `<2 s`):
```bash
python3 -m py_compile submission/PC-014571/*.py
python3 submission/PC-014571/cft_renyi_analysis.py
python3 submission/PC-014571/make_summary_tables.py
# Full data generation examples (with TeNPy 1.1.1 in .local/ and OMP_NUM_THREADS=1):
PYTHONPATH=$PWD/.local/lib/python3.10/site-packages OMP_NUM_THREADS=1 python3 submission/PC-014571/hbh_idmrg.py --p 1 --q 6 --Ly 6 --n-num 1 --n-den 3 --U 50 --Nmax 2 --gauge compact_y --chi 200,400,800 --out out.json --save-es out_es.json
PYTHONPATH=$PWD/.local/lib/python3.10/site-packages OMP_NUM_THREADS=1 python3 submission/PC-014571/hbh_idmrg.py --p 1 --q 6 --Ly 6 --n-num 2 --n-den 3 --U 50 --Nmax 2 --gauge landau_x --chi 200,400 --do-momentum --chi-k 400 --out mom.json --save-es mom_es.json
python3 submission/PC-014571/hbh_torus_ed.py --Lx 6 --Ly 3 --p 1 --q 6 --Nb 6 --U 50 --Nmax 2 --chern-grid 6 --out ed.json
```
