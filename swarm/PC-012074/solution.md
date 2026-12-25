# Scar Revivals Across the Checkerboard Quantum Phase Transition of Two-Dimensional Square-Lattice Rydberg Arrays (PC-012074)

## Executive Summary

This is a partial answer to PC-012074, mainly to question **(b)**. We study periodic square-lattice Rydberg blockade arrays on six isotropic bipartite tilted square tori $N \in \{16, 18, 20, 26, 32, 36\}$ ($L = \sqrt{N} \in [4.00, 6.00]$, constrained Hilbert space up to $D = 2{,}406{,}862$) in the $(k=(0,0), A_1)$ and $(k=(\pi,\pi), A_1)$ symmetry sectors. We use full diagonalization and half-system entanglement entropy up to $N=32$, sparse Krylov time evolution and Lanczos low-energy spectra up to $N=36$, and a time-dependent variational principle (TDVP) on the projected-PEPS manifold of Li, Giudici, & Pichler [arXiv:2311.08965]. Two models are treated: the pure 2D PXP model (**Model A**, $V_2 = 0$) and PXP with the next-nearest-neighbor repulsion of the $R_b/a = 1.2$ van der Waals tail (**Model B**, $V_2 = (1.2/\sqrt{2})^6\,\Omega = 0.373248\,\Omega$).

1. **Critical point (Sec. 2).** Finite-size scaling gives $\delta_c = -0.115 \pm 0.010$ (Model A) and $+0.48 \pm 0.03$ (Model B). The value for the pure model agrees with the one already in arXiv:2311.08965 once conventions are matched. In contrast to 1D PXP ($\delta_c^{\mathrm{1D}} = +0.655$), $\delta_c$ is negative in Model A, so $\delta=0$ lies slightly inside the ordered phase.

2. **Part (a), small clusters only (Sec. 3).** On clusters with $L \le 6$, near-critical quenches to selected $\delta_f$ on the disordered side show weakly damped, sign-changing sublattice-imbalance oscillations. This is the low-energy amplitude mode already observed on a $16\times16$ array by Manovitz et al. [arXiv:2407.03249], and the decay time at large $L$ is not determined here. In Model A the fitted decay time grows with $N$ at $\delta_f = -0.50$ and $-0.75$ but shrinks at $-0.30$ and $-1.00$. In Model B it is erratic at $\delta_f=-0.50$ (18.6, 65.8, 23.8, 62.2, 39.1, 43.2 for $N=16$–$36$) and shrinks at $\delta_f = 0$. The critical quenches keep 36–68% ground-state weight at $N=36$, so they mostly probe a few low-energy modes. Quenches deep into the ordered side show no sign change.

3. **Part (b) (Sec. 4).** Individual mid-spectrum scar eigenstates of $\delta=0$ cannot be followed continuously to the critical low-energy states for $N \le 32$; collective revivals still survive at $\delta_c$ in the pure model. In Model A the median single-step overlap across $\Delta\delta = 0.115$ falls from $0.931$ ($N=16$) to $0.121$ ($N=32$) while the participation ratio grows from $1.2$ to $21.6$. A collective tower remains at mid-spectrum at $\delta_c$ (first revival $F_1 = 0.730$, $f_1 = 0.0098$ at $N=32$). The low-energy critical states instead continue smoothly to the bottom edge states at $\delta=0$. In Model B the $\delta=0$ scar states with large Néel overlap sit near the upper spectral edge and stay at $\varepsilon \ge 0.79$ at $\delta_c$ for $N=32$.

---

## 1. Models, Geometry, Symmetry Reduction, and Verification

### 1.1 Hamiltonians and Convention Reconciliation
Following the PC-012074 specification (setting $\Omega = 1$), we study the nearest-neighbor Rydberg-blockaded 2D square-lattice Hamiltonian
$$H(\delta; V_2, V_3) = \sum_{i=1}^N \left[\frac{1}{2} Q_i \sigma_i^x Q_i - \delta n_i\right] + V_2 \sum_{\langle\langle i,j\rangle\rangle} n_i n_j + V_3 \sum_{\langle\langle\langle i,j\rangle\rangle\rangle} n_i n_j,$$
where $Q_i = \prod_{j \in \mathcal{N}_1(i)} (1 - n_j)$ projects the four nearest neighbors onto $|0\rangle$, $\langle\langle i,j\rangle\rangle$ runs over the $2N$ diagonal next-nearest-neighbor bonds ($r = \sqrt{2}a$), and $\langle\langle\langle i,j\rangle\rangle\rangle$ runs over the $2N$ third-neighbor bonds ($r = 2a$). We analyze:
- **Model A (Pure 2D PXP, primary model):** $V_2 = V_3 = 0$. Note that Li, Giudici, & Pichler [2311.08965] write $H = \sum_i (\Omega\sigma_i^x - \Delta n_i)$ without the $1/2$, so $\Delta/\Omega = 2\,\delta/\Omega$ and their time unit is $t_{\mathrm{LGP}} = t/2$.
- **Model B (2D PXP + $R_b/a = 1.2$ NNN vdW tail):** $V_2 = (1.2/\sqrt{2})^6 = 0.373248$, $V_3 = 0$.
- **Model B3 ($R_b/a = 1.2$ NNN + N3 tail):** $V_2 = 0.373248$, $V_3 = (1.2/2)^6 = 0.046656$ (equilibrium benchmark).
- **Soft-blockade full vdW ($N=16$, $R_b/a = 1.2$):** Unconstrained $2^{16}$ Hilbert space with $H = \sum_i (\frac{1}{2}\sigma_i^x - \delta n_i) + \sum_{i<j} (1.2/r_{ij})^6 n_i n_j$ (minimum-image torus distance) to compare hard-blockade PXP with Samajdar et al. (2020).

### 1.2 Isotropic Bipartite Square Tori and Exact Symmetry Sectors
To preserve square-lattice isotropy, bipartiteness ($a+b$ even, ensuring both checkerboard states $|\mathbb{Z}_2\rangle, |\mathbb{Z}_2'\rangle$ fit without frustration), and clean finite-size scaling in $L = \sqrt{N}$, we use the six isotropic tilted square tori spanned by $\mathbf{L}_1 = (a,b)$, $\mathbf{L}_2 = (-b,a)$:

| $N$ | $(a,b)$ | $L=\sqrt{N}$ | Point $\times$ Trans. Group $G$ ($|G|$) | Full PXP dim | $\dim(0,A_1)$ | $\dim(\pi,\pi,A_1)$ | Half-cut $\dim\mathcal{H}_A$ |
|---:|:---:|---:|:---|---:|---:|---:|---:|
| 16 | $(4,0)$ | 4.000 | $C_{4v}\times T_{16}$ ($128$) | 743 | 29 | 25 | 35 |
| 18 | $(3,3)$ | 4.243 | $C_{4v}\times T_{18}$ ($144$) | 1,650 | 42 | 35 | 80 |
| 20 | $(4,2)$ | 4.472 | $C_{4}\times T_{20}$ ($80$) | 3,692 | 77 | 68 | 97 |
| 26 | $(5,1)$ | 5.099 | $C_{4}\times T_{26}$ ($104$) | 41,707 | 479 | 455 | 317 |
| 32 | $(4,4)$ | 5.657 | $C_{4v}\times T_{32}$ ($256$) | 473,863 | 2,429 | 2,397 | 1,440 |
| 36 | $(6,0)$ | 6.000 | $C_{4v}\times T_{36}$ ($288$) | 2,406,862 | 9,702 | 9,558 | — |

The checkerboard order parameter $M_{\mathrm{stag}} = \frac{1}{N}\sum_i (-1)^{x_i+y_i} n_i$ is invariant under all point-group operations (which preserve sublattices on our bipartite tori) and changes sign under odd lattice translations, hence it strictly couples $(0,A_1) \leftrightarrow (\pi,\pi,A_1)$ with exact orbit-diagonal matrix elements $\langle r_0 | M_{\mathrm{stag}} | r_P\rangle = \delta_{r_0, r_P} m_{\mathrm{stag}}(r_P)$. Thus for any symmetry-broken superposition $|\psi_{\mathrm{SB}}\rangle = \frac{1}{\sqrt{2}}(|\psi_0\rangle + |\psi_P\rangle)$ (sign-aligned so $m_0 := \langle \psi_0 | M_{\mathrm{stag}} | \psi_P\rangle \ge 0$), time evolution under $H(\delta_f)$ decouples into two independent sectors yielding exact $M_{\mathrm{stag}}(t) = \operatorname{Re}\langle \psi_0(t) | M_{\mathrm{stag}} | \psi_P(t)\rangle$, $F_{\mathrm{sym}}(t) = |\langle \psi_0(0)|\psi_0(t)\rangle|^2$, and $F_{\mathrm{SB}}(t) = |\frac{1}{2}(a_0(t) + a_P(t))|^2$.

**Self-test (`pxp2d_lib.py`):** Verified at $N=16$ ($\delta=0.37, V_2=0.373248, V_3=0.046656$) against full unreduced $743\times 743$ ED: max eigenvalue error $5.33\times 10^{-15}$ in both $(0,A_1)$ and $(\pi,\pi,A_1)$, $M_{\mathrm{stag}}$ expectation error $1.11\times 10^{-16}$, checkerboard cat-state entropy $S_E = \ln 2$ to $10^{-15}$, product $|\mathbb{Z}_2\rangle$ entropy $S_E = 0$ to $10^{-16}$, and sparse Krylov `expm_multiply` evolution error $2.17\times 10^{-14}$ vs dense ED.

---

## 2. Equilibrium 3D-Ising Criticality Across $N = 16 \dots 36$

All numbers below are reproduced by `part0_critical_point.py` (`data_part0_critical.json`).

### Table 1: Finite-Size Scaling of the 3D-Ising Checkerboard Transition
| $N$ ($L$) | Model A $\delta_c^\chi$ | $\chi_{\max}/N$ | $U_4(\delta_c^\chi)$ | $m_{\mathrm{SB}}(\delta_c^\chi)$ | Model B $\delta_c^\chi$ | $\chi_{\max}/N$ | $U_4(\delta_c^\chi)$ | $m_{\mathrm{SB}}(\delta_c^\chi)$ | Model B3 $\delta_c^\chi$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 (4.00) | $+0.0713$ | 0.284 | 0.4558 | 0.2400 | $+0.7222$ | 0.107 | 0.4799 | 0.2223 | $+0.8245$ |
| 18 (4.24) | $+0.0531$ | 0.304 | 0.4589 | 0.2323 | $+0.6926$ | 0.113 | 0.4824 | 0.2155 | $+0.7957$ |
| 20 (4.47) | $+0.0403$ | 0.326 | 0.4614 | 0.2260 | $+0.6639$ | 0.122 | 0.4825 | 0.2087 | $+0.7729$ |
| 26 (5.10) | $+0.0118$ | 0.384 | 0.4675 | 0.2108 | $+0.6377$ | 0.148 | 0.4887 | 0.1977 | $+0.7412$ |
| 32 (5.66) | $-0.0077$ | 0.436 | 0.4724 | 0.1997 | $+0.6062$ | 0.168 | 0.4912 | 0.1875 | $+0.7129$ |
| 36 (6.00) | $-0.0172$ | 0.470 | 0.4743 | 0.1935 | $+0.5989$ | 0.184 | 0.4935 | 0.1832 | — |
| **$\infty$ (FSS)** | **$-0.1129 \pm 0.0027$** | $\propto L^{1.24}$ | $\to 0.465$ | $\propto L^{-0.530}$ | **$+0.4733 \pm 0.0127$** | $\propto L^{1.37}$ | $\to 0.465$ | $\propto L^{-0.474}$ | **$+0.5757 \pm 0.0107$** |

- **Crossing checks:** In **Model A**, $L\Delta E$ crossings ($z=1$) lie at $-0.1213$ ($18\text{--}20$), $-0.1220$ ($20\text{--}26$), $-0.1269$ ($26\text{--}32$), and $-0.1162$ ($32\text{--}36$), while $U_4$ crossings converge upward ($-0.177 \to -0.164 \to -0.160 \to -0.135$); combining all three estimators yields $\delta_c^{\mathrm{A}}(\infty) = -0.115 \pm 0.010$. In **Model B**, the largest-size ($32\text{--}36$) crossings give $+0.497$ ($L\Delta E$) and $+0.515$ ($U_4$), combining with $\delta_c^\chi$ FSS ($+0.473 \pm 0.013$) to yield $\delta_c^{\mathrm{B}}(\infty) = +0.48 \pm 0.03$.
- **Reconciliation with Samajdar et al. (2020) ($\delta_c/\Omega \approx +1.15$ at $R_b/a=1.2$):** Hard-blockade NNN repulsion ($V_2 = 0.373248$, Hartree shift $+2V_2 \approx +0.746$ minus a fluctuation correction) shifts $\delta_c$ from $-0.115 \to +0.48$ ($\Delta\delta_c \approx +0.60$), $V_3 = 0.046656$ adds $+0.102$ ($\delta_c \approx +0.58$), and relaxing the hard NN blockade to the physical soft blockade $V_{\mathrm{NN}} = 1.2^6 = 2.986$ lowers the disordered ground state via virtual double excitations: our exact $N=16$ full $2^{16}$ vdW calculation (`dim0 = 805`) gives $\delta_c^\chi(16) = +1.300$ ($U_4 = 0.511$), which after an estimated $\sim -0.25$ finite-size shift is compatible with Samajdar et al.'s $+1.15$. This is a single-size estimate.
- **Critical entanglement:** At $\delta_c(\infty)$, the half-system strip entanglement entropy is fitted by a line in $L$ across $N=16, 18, 20, 26, 32$:
  - Model A: $S_E^{\mathrm{SB}}(0) = 0.1826\,L - 0.4304$ ($R^2 = 0.9979$), $S_E^{\mathrm{sym}}(0) = 0.2130\,L - 0.1208$ ($R^2 = 0.9916$).
  - Model B: $S_E^{\mathrm{SB}}(0) = 0.2211\,L - 0.5022$ ($R^2 = 0.9958$), $S_E^{\mathrm{sym}}(0) = 0.2546\,L - 0.1439$ ($R^2 = 0.9947$).

---

## 3. Part (a): Ramp-and-Quench Map and Critical Quenches on Small Clusters

**Relation to earlier work.** Manovitz et al. [arXiv:2407.03249, Nature 638, 86 (2025)] prepared a $16\times16$ square Rydberg array with a pinning field on either side of the transition and quenched the field. They observed long-lived order-parameter oscillations about zero on the disordered side and about a finite offset on the ordered side, with frequency matching the gap and damping increasing toward the critical point, and they distinguish this low-energy amplitude mode from scars. The near-critical oscillations below are largely this mode. What is added here is a small-cluster map in the $(\delta_i,\delta_f)$ plane.

**Limits.** With $L \le 6$ only a few excitation quanta are present in the whole cluster, so the fitted $\tau_{\mathrm{AC}}$ of 40–90 measures dephasing of a few discrete levels, not decay at finite excitation density.

All results below are reproduced by `part_a_phase_diagram.py` (`data_part_a.json`).

### 3.1 Regions of the $(\delta_i, \delta_f)$ Map
Mapping $\delta F_{\mathrm{sym}}$, $f_1 = -\frac{1}{N}\ln F_1$, sign-resolved $M_{\mathrm{dc}}$ and $\Delta M_{\mathrm{AC}}$, sign-flip count $n_{\mathrm{zc}}$, late-time density thermalization deviation $D_{\mathrm{th}} = \overline{|n(t)-\overline{n}|}$, normalized energy density $\varepsilon$, and post-quench ground-state overlap $p_0$ across $21\times 21$ grids ($N=20, 26$) and $11\times 11$ grids ($N=32$) shows four regions on these clusters in both Model A and Model B:

1. **Region I: high-revival ridge (crossing $\delta_i = \delta_c$).** Near $\delta_c$ this ridge is largely the low-energy amplitude mode, not a scar effect.
   Starting from the checkerboard scar point $(\delta_i \gg \delta_c, \delta_f \approx 0)$ (where pure PXP $|\mathbb{Z}_2\rangle$ revives with $f_1 = 0.0047$, $T/2 = 5.15$, $\tau_{\mathrm{AC}} = 71.3$ at $N=36$), a continuous high-revival ridge bends toward $\delta_f < \delta_c$ as $\delta_i$ decreases: at $N=32$ in Model A, $(\delta_i, \delta_f) = (+1.50, -0.25) \to (+1.00, -0.25) \to (+0.50, -0.25) \to (+0.25, -0.50) \to (0.00, -0.75) \to \mathbf{(-0.115, -0.75/-0.50)} \to (-0.25, -1.00)$ maintains $\delta F_{\mathrm{sym}} \in [0.69, 0.93]$, $f_1 \in [0.0007, 0.0058]$, and clean sign-flipping sublattice-imbalance oscillations ($\Delta M_{\mathrm{AC}} = 0.90\text{--}0.99$ along the ridge from $\delta_i=+1.50$ through $\delta_c$, and $0.613$ at $(-0.25, -1.00)$, with $n_{\mathrm{zc}} = 3\text{--}6$ on $t\le 16$). A similar ridge appears in Model B, passing through $\delta_i = \delta_c^{\mathrm{B}} = +0.48$ at $\delta_f^* = -0.50$ ($\delta F = 0.900$, $f_1 = 0.0026$, $\Delta M_{\mathrm{AC}} = 0.91$).
2. **Region II: weak-revival valleys (deep ordered-to-disordered and disordered-to-ordered).**
   - Upper-right ($\delta_i \le -0.50, \delta_f \ge +0.50$ in Model A: $\delta F_{\mathrm{sym}} = 0.01\text{--}0.10$; $\delta_i \le 0.00, \delta_f \ge +1.25$ in Model B: $\delta F_{\mathrm{sym}} = 0.01\text{--}0.105$): almost no revival.
   - Lower-left ($\delta_i \ge +1.00, \delta_f = -1.00$ in Model A: $\delta F_{\mathrm{sym}} = 0.030\text{--}0.058$, $\Delta M_{\mathrm{AC}} \le 0.086$; note that at extreme detuning $(+1.50, -1.50)$, $\delta F_{\mathrm{sym}}$ rebounds to $0.445$ via detuning-shell $n$-sector revivals while $\Delta M_{\mathrm{AC}}$ remains small at $0.159$; in Model B, $\delta_i \ge +1.50, \delta_f \le -0.50$: $\delta F_{\mathrm{sym}} = 0.05\text{--}0.13$, $\Delta M_{\mathrm{AC}} = 0.09\text{--}0.20$).
3. **Region III: near-critical disordered-to-ordered pocket.**
   Moderately below $\delta_c$ quenched just above $\delta_c$ (e.g., Model A $\delta_i = -0.25 \to \delta_f = 0.00$: $\delta F = 0.90$ at $N=32$), separated from Region II by a steep crossover as $\delta_f$ increases.
4. **Region IV: quenches deep into the ordered side ($\delta_f > \delta_c^\chi(N)$).**
   Deep inside the ordered post-quench phase (e.g., $\delta_f \ge +0.50$ for critical/ordered $\delta_i \ge \delta_c$ in Model A; $\delta_f \ge +1.00$ in Model B, and $\delta_f = +0.75$ for $N\ge 26$), quenches exhibit **zero sign flips** ($n_{\mathrm{zc}} = 0$) and positive order-parameter locking ($M_{\mathrm{dc}} \approx +1.0\text{ to }+1.6\,m_0$): because $E_0^{(\pi\pi)} - E_0^{(0)}$ vanishes exponentially in the ordered phase, the sublattice imbalance cannot invert and instead undergoes damped intra-well Higgs/amplitude oscillations around a nonzero checkerboard bias. (By contrast, deep-ordered quenches *down* to the near-resonant $\delta_f \approx 0$ scar ridge—such as $(+0.50/+1.00/+1.50, 0.00)$ and $(+1.50, +0.25)$ in Model A, or $(+1.75, +0.7465)$ in Model B—still show sign changes with $n_{\mathrm{zc}} = 2\text{--}3$, bridging into Region I; similarly, right inside the narrow finite-size crossover $\delta_c(\infty) < \delta_f \lesssim \delta_c^\chi(N)$ at $\delta_i = \delta_c(\infty)$, e.g. Model A $\delta_f=0.00$, $1\text{--}3$ slow tunneling crossings persist while $M_{\mathrm{dc}}$ climbs monotonically $-0.34 \to +0.75$ from $N=16\to 36$.)

### 3.2 Size Dependence of Critical Quenches ($N = 16 \dots 36$, $T = 40$)
To separate the equilibrium critical order-parameter scaling $M_{\mathrm{stag}}(0) \propto L^{-\beta/\nu}$ ($\beta/\nu \approx 0.518$) from dynamical decay, we track the normalized imbalance $\tilde{M}(t) = M_{\mathrm{stag}}(t)/M_{\mathrm{stag}}(0) = M_{\mathrm{dc}} + M_{\mathrm{AC}}(t)$ across all six cluster sizes ($L = 4.00\text{--}6.00$), extracting early ($t\in[4,16]$) and late ($t\in[20,40]$) AC RMS amplitudes, exponential peak-envelope decay time $\tau_{\mathrm{AC}}$, sign-flip count $n_{\mathrm{zc}}$, fidelity density $f_1 = -\frac{1}{N}\ln F_1$ (random hard-square benchmark $\ln\kappa_{\mathrm{2D}} \approx 0.4075$), excess energy per site $\Delta e$, and post-quench ground-state overlap $p_0 = |\langle E_0(\delta_f)|\mathrm{GS}_0(\delta_i)\rangle|^2 = e^{-f_{p0} N}$.

#### Table 2: Critical quenches in Model A (Pure 2D PXP, $V_2 = 0$, $t \in [0, 40]$)
| Protocol & $\delta_f$ | Metric | $N=16$ ($L=4.00$) | $N=18$ ($4.24$) | $N=20$ ($4.47$) | $N=26$ ($5.10$) | $N=32$ ($5.66$) | $N=36$ ($6.00$) | Behavior over these sizes |
|:---|:---|---:|---:|---:|---:|---:|---:|:---|
| **$\delta_c(\infty) \to -0.75$** | $\tau_{\mathrm{AC}}$ / late RMS | 21.1 / 0.173 | 24.3 / 0.184 | 28.5 / 0.213 | 45.7 / 0.335 | 59.9 / 0.428 | **64.0 / 0.458** | **Grows ($3\times$), $n_{\mathrm{zc}}=11$** |
| ($\Delta e = 0.032, M_{\mathrm{dc}}\approx 0$) | $p_0$ ($f_{p0}$) / $f_1$ | 0.724 (.020) / .0002 | 0.695 (.020) / .0002 | 0.671 (.020) / .0003 | 0.605 (.019) / .0006 | 0.546 (.019) / .0008 | **0.512 (.019) / .0009** | $f_1 \ll 0.408$ |
| **$\delta_c(\infty) \to -0.50$** | $\tau_{\mathrm{AC}}$ / late RMS | 64.6 / 0.459 | 61.1 / 0.441 | 63.6 / 0.449 | 73.4 / 0.484 | 83.4 / 0.505 | **89.3 / 0.518** | **Grows, $n_{\mathrm{zc}}=8$** |
| ($\Delta e = 0.014, M_{\mathrm{dc}}\approx 0$) | $p_0$ ($f_{p0}$) / $f_1$ | 0.840 (.011) / .0007 | 0.819 (.011) / .0011 | 0.802 (.011) / .0015 | 0.754 (.011) / .0027 | 0.709 (.011) / .0035 | **0.682 (.011) / .0039** | $f_1 \ll 0.408$ |
| **$\delta_c^\chi(N) \to -0.75$** | $\tau_{\mathrm{AC}}$ / late RMS | 30.7 / 0.205 | 33.2 / 0.249 | 39.3 / 0.270 | 61.2 / 0.389 | 77.5 / 0.464 | **86.8 / 0.480** | **Grows ($2.8\times$), $n_{\mathrm{zc}}=11$** |
| (size-dep. $\delta_c^\chi(N)$) | $p_0$ ($f_{p0}$) / $f_1$ | 0.410 (.056) / .0043 | 0.386 (.053) / .0033 | 0.364 (.051) / .0026 | 0.310 (.045) / .0016 | 0.267 (.041) / .0012 | **0.245 (.039) / .0010** | $f_1$ decreases |
| **$\delta_c^\chi(N) \to -0.50$** | $\tau_{\mathrm{AC}}$ / late RMS | 51.3 / 0.394 | 56.6 / 0.413 | 58.4 / 0.420 | 71.7 / 0.467 | 80.1 / 0.488 | **83.0 / 0.497** | **Grows, $n_{\mathrm{zc}}=9$** |
| **$\delta_c(\infty) \to -0.30$** | $\tau_{\mathrm{AC}}$ / late RMS | $>100$ / 0.575 | $>100$ / 0.572 | $>100$ / 0.551 | 102.8 / 0.444 | 49.3 / 0.334 | **37.4 / 0.280** | **Shrinks** |
| **$\delta_c(\infty) \to -1.00$** | $\tau_{\mathrm{AC}}$ / late RMS | 23.9 / 0.312 | 16.1 / 0.338 | 13.7 / 0.278 | 16.5 / 0.211 | 10.2 / 0.159 | **8.9 / 0.136** | Beats ($f_1=.0020$) |
| **$\delta_c(\infty) \to +1.00$** | $M_{\mathrm{dc}}$ / $\tau_{\mathrm{AC}}$ | $+1.36$ / 19.0 | $+1.49$ / 20.4 | $+1.31$ / 20.1 | $+1.56$ / 22.6 | $+1.44$ / 13.4 | **$+1.41$ / 15.0** | No sign change (`nz=0`) |
| **$|\mathbb{Z}_2\rangle \to 0.00$** | $f_1$ / $\tau_{\mathrm{AC}}$ / late | .0058 / 480 / .577 | .0049 / 121 / .506 | .0046 / 78.3 / .461 | .0046 / 94.9 / .480 | .0047 / 76.5 / .455 | **.0047 / 71.3 / .449** | Scar benchmark |

#### Table 3: Critical quenches in Model B ($V_2 = 0.373248$, $R_b/a=1.2$, $t \in [0, 40]$)
| Protocol & $\delta_f$ | Metric | $N=16$ | $N=18$ | $N=20$ | $N=26$ | $N=32$ | $N=36$ | Behavior over these sizes |
|:---|:---|---:|---:|---:|---:|---:|---:|:---|
| **$\delta_c(\infty) \to -0.50^*$** | $\tau_{\mathrm{AC}}$ / early–late RMS | 18.6 / .488–.359 | 65.8 / .586–.590 | 23.8 / .526–.304 | 62.2 / .602–.549 | 39.1 / .586–.357 | **43.2 / .586–.378** | Erratic (`nz=12`) |
| ($\Delta\delta=-0.98$, $\Delta e=.052$) | $p_0$ ($f_{p0}$) / $f_1$ | 0.627 (.029) / .0015 | 0.590 (.029) / .0017 | 0.554 (.030) / .0022 | 0.474 (.029) / .0021 | 0.399 (.029) / .0024 | **0.360 (.028) / .0023** | $f_1$ 7× lower than at $\delta_f=0$ |
| **$\delta_c^\chi(N) \to -0.50^*$** | $\tau_{\mathrm{AC}}$ / early–late RMS | 11.1 / .366–.219 | 47.4 / .495–.490 | 17.3 / .431–.208 | 42.6 / .519–.445 | 27.3 / .511–.258 | **29.0 / .516–.280** | Erratic ($p_0=.190$) |
| **$\delta_c(\infty) \to 0.00$** | $\tau_{\mathrm{AC}}$ / late RMS | $>100$ / 0.488 | $>100$ / 0.447 | $>100$ / 0.493 | 88.3 / 0.296 | 37.6 / 0.204 | **28.2 / 0.163** | **Shrinks** |
| ($\Delta\delta=-0.48$, $\Delta e=.016$) | $p_0$ / $f_1$ | 0.844 / .0085 | 0.820 / .0094 | 0.798 / .0115 | 0.748 / .0141 | 0.694 / .0125 | **0.666 / .0163** | $f_1$ grows |
| **$\delta_c^\chi(N) \to 0.00$** | $\tau_{\mathrm{AC}}$ / late RMS | $>100$ / 0.389 | $>100$ / 0.336 | 77.3 / 0.398 | 13.5 / 0.175 | 8.9 / 0.121 | **7.6 / 0.082** | **Shrinks** |
| **$\delta_c(\infty) \to +1.25$** | $M_{\mathrm{dc}}$ / $f_1$ | $+0.72$ / .0089 | $+0.71$ / .0051 | $+1.04$ / .0104 | $+1.29$ / .0232 | $+1.42$ / .0327 | **$+1.37$ / .0400** | No sign change (`nz=0`) |
| **$|\mathbb{Z}_2\rangle \to 2V_2$** | $f_1$ / $\tau_{\mathrm{AC}}$ / late | .0692 / 12.7 / .118 | .0686 / 22.2 / .106 | .0569 / 14.3 / .113 | .0452 / 15.3 / .044 | .0423 / 8.4 / .046 | **.0402 / 8.9 / .041** | Weakened by $V_2$ |

- **Explicit pinning-field preparation control ($H_{\mathrm{prep}} = H(\delta_c) - h_s N M_{\mathrm{stag}}$ in $(0,A_1)\oplus(\pi,\pi,A_1)$):** Across $N=16, 20, 26, 32$ with weak staggered fields $h_s = 0.02, 0.05$, quenching to $\delta_f = -0.50$ also gives sign-changing oscillations: in Model A ($h_s = 0.02$: $\tau_{\mathrm{AC}} = 60.3 \to 60.0 \to 70.3 \to \mathbf{79.3}$, late RMS $0.505 \to 0.551$; $h_s = 0.05$: $58.0 \to 57.8 \to 69.6 \to \mathbf{79.3}$), and in Model B ($h_s = 0.02$: $\tau_{\mathrm{AC}} = 18.2 \to 23.2 \to 63.1 \to \mathbf{36.9}$; $h_s = 0.05$: $17.2 \to 22.1 \to 58.0 \to \mathbf{32.6}$).
- **Entanglement dynamics at $N=26$:** At $N=26$, quenching from $\delta_c$ to $\delta_f^* = -0.50$ gives entanglement below the mid-spectrum bulk value ($S_{\mathrm{bulk}} = 4.90$): Model A starts at $S_E^{\mathrm{SB}}(0) = 0.504$, dips to $0.358$, peaks at $0.782$, and sits at $S_E(20) = 0.567$; Model B starts at $0.629$, dips to $0.321$, and reaches only $1.210$ at $t=20$ (compared to $S_E(20) = 1.739$ for the $\delta=0$ Néel scar quench at $N=26$).

### 3.3 Few-Level Spectra at $N=26$ and Projected-PEPS TDVP
1. **Post-quench spectral towers ($N=26$):** The spectra show why, on this cluster, Model B $\delta_c \to -0.50$ has a smaller fidelity density than the smaller quench $\delta_c \to 0.00$.
   - At **Model B $\delta_f^* = -0.50$** ($\beta_{\mathrm{eff}} = 1.09$): the top overlaps in $(0,A_1)$ sit at $E - E_0 = 0.00\,(0.474),\, 1.91\,(0.335),\, 3.82\,(0.085)$, and in $(\pi,\pi,A_1)$ at $0.95\,(0.517),\, 2.87\,(0.297)$, close to a harmonic ladder $E_n - E_0 \approx n\,\omega_m$ ($\omega_m = 0.955$, $n=0,\dots,4$).
   - At **Model B $\delta_f = 0.00$** ($\beta_{\mathrm{eff}} = 1.78$): $(0,A_1)$ sits at $0.00\,(0.748),\, 1.21\,(0.149),\, 1.82\,(0.070)$ while $(\pi,\pi,A_1)$ sits at $0.53\,(0.800),\, 1.97\,(0.132),\, 2.41\,(0.043)$—**incommensurate** spacings ($0.53$ vs $1.21/2 = 0.605$ vs $1.97-0.53 = 1.44$), which gives faster dephasing.
   - At **Model A $\delta_f = -0.50$** ($\beta_{\mathrm{eff}} = 1.71$): $(0,A_1)$ sits at $0.00\,(0.754),\, 1.31\,(0.204),\, 2.71\,(0.022)$ and $(\pi,\pi,A_1)$ at $0.64\,(0.773),\, 2.01\,(0.203),\, 3.43\,(0.018)$, a nearly even spacing $\omega_m \approx 0.66$, close to $\omega_{\mathrm{ED}} = 0.63$. At $\delta_f = -1.00$ ($\beta_{\mathrm{eff}} = 1.00$), $(0,A_1)$ remains harmonic ($0.00, 2.05, 4.03 \implies f_1 = 0.0020$), while $(\pi,\pi,A_1)$ shifts to $1.17, 3.11, 5.03$ ($\Delta\omega = 1.17 - 1.025 = 0.145$), consistent with the fact that $F_{\mathrm{sym}}$ revives to $0.931$ at $N=36$ while $M_{\mathrm{stag}}(t)$ beats on timescale $\pi/\Delta\omega \approx 10\text{--}20$.
   - At **Model A $\delta_f = +1.00$** ($\beta_{\mathrm{eff}} = 0.58$): $E_0^{(\pi\pi)} - E_0^{(0)} = 0.000$ and the dominant overlaps form degenerate $(0,A_1)/(\pi,\pi,A_1)$ doublets at $2.78/2.78$ and $4.15/4.16$, locking $M_{\mathrm{dc}} = +1.41\,m_0$ (`nz = 0`).
2. **Projected-PEPS TDVP (`Exact2DPEPSTDVP`, $N=20$ torus):**
   Parameterizing the sublattice-alternating projected product state $|\Psi(x_A, x_B, \phi_A, \phi_B)\rangle = Z^{-1/2} \sum_s \exp[\frac{1}{2}(x_A n_A + x_B n_B) + i(\phi_A-\frac{\pi}{2})n_A + i(\phi_B-\frac{\pi}{2})n_B]|s\rangle$ via the exact 2D hard-square partition function $Z(x_A, x_B)$, we obtain the TDVP Lagrangian $L = -(\bar{n}_A \dot{\phi}_A + \bar{n}_B \dot{\phi}_B) - \mathcal{H}$ and 4D symplectic equations $C \dot{x} = +\nabla_\phi \mathcal{H}$, $C \dot{\phi} = -\nabla_x \mathcal{H}$ ($C_{\alpha\beta} = \operatorname{Cov}(n_\alpha, n_\beta)$, energy drift $\le 5\times 10^{-8}$), together with the quantum leakage density $\gamma^2 = \frac{1}{N}(\operatorname{Var}_\Psi(H) - \frac{1}{4}\dot{x}^T C \dot{x} - \dot{\phi}^T C \dot{\phi})$:
   - Variational transitions: $\delta_c^{\mathrm{PEPS}} = -0.180$ (Model A) and $+0.460$ (Model B). Near-Néel $\delta_f=0$ orbit in Model A: $T_{\mathrm{TDVP}}/2 = 5.013$, $\overline{\gamma^2} = 0.00057$.
   - **Comparison with exact dynamics:** Starting from a near-critical PEPS initial state ($m_0 \approx 0.13\text{--}0.14$), TDVP gives oscillation frequencies close to exact diagonalization, and on the coarse grid of $\delta_f$ used here the leakage is smallest at $\delta_f = -0.50$:
     - **Model A:** $\delta_f = -1.50, -1.00, \mathbf{-0.50}, 0.00, +0.50, +1.00 \implies \overline{\gamma^2} = 0.00256, 0.00252, \mathbf{0.00200}, 0.00238, 0.01127, 0.01188$; $\omega_{\mathrm{TDVP}}(-0.50) = \mathbf{0.627}$ (ED: $0.63$); `nz = 4` for $\delta_f=-0.50$ vs `nz = 0` ($M_{\mathrm{dc}} = +0.200, +0.287, +0.271$, i.e. $+0.20\text{ to }+0.29$) for $\delta_f \ge 0.00$.
     - **Model B:** $\delta_f = -1.00, \mathbf{-0.50}, 0.00, +0.746, +1.25 \implies \overline{\gamma^2} = 0.00253, \mathbf{0.00220}, 0.00262, 0.00626, 0.02022$; $\omega_{\mathrm{TDVP}}(-0.50) = \mathbf{0.940}$ (ED: $0.94$); `nz = 6` at $\delta_f=-0.50$ vs `nz = 0` at $\delta_f = +0.746$.

---

## 4. Part (b): Following the $\delta = 0$ Scar States to the 2D Critical Point

All results below are reproduced by `part_b_scar_tracking.py` (`data_part_b.json`) across $N = 16, 18, 20, 26, 32$ (full symmetry-resolved ED and exact half-system bipartite entanglement entropy $S_E$ up to $N=32$) plus $N=36$ low-energy 3D-Ising CFT spectra via sparse Lanczos (`eigsh`).

### 4.1 Exact Chiral Mirror Symmetry, Rydberg-Density Slope, and GOE Thermal Bulk
In **Model A** ($V_2 = 0$), the chiral operator $\mathcal{C} = \prod_{i=1}^N \sigma_i^z$ anticommutes with $H_X$ and commutes with $n_i$, yielding the exact mirror identity
$$\mathcal{C} H_{\mathrm{PXP}}(\delta) \mathcal{C} = -H_{\mathrm{PXP}}(-\delta),$$
verified numerically on $N=20$ to $4.44\times 10^{-15}$ in eigenvalues and $6.18\times 10^{-15}$ in $|\langle\mathbb{Z}_2|E_n\rangle|^2$ (and directly visible at $N=32$ in Table 4, where $\delta=-0.50$ and $\delta=+0.50$ share identical $F_1 = 0.0928$, $|\langle\mathbb{Z}_2|E\rangle|^2 = 0.0208$, and $S_E = 4.80$ at mirror energy densities $\varepsilon = 0.73$ vs $0.27$).

This immediately yields a **contrast with 1D** via the Hellmann–Feynman energy slope $\frac{dE_k}{d\delta} = -\langle E_k | \sum_i n_i | E_k\rangle$:
- At $\delta = 0$, the mid-spectrum scar states have **strictly higher Rydberg density** than the GOE thermal bulk ($n_{\mathrm{scar}}/N = 0.262\text{–}0.269$ across the top mid-spectrum scar states at $N=32, \delta=0$, and up to $0.309\text{–}0.310$ at $\delta_c^\chi(32)$ / $N=16\text{–}18$, vs $n_{\mathrm{bulk}}/N = 0.232$ at $N=32$).
- In **1D PXP** (Yao et al. [2108.05113]), $\delta_c^{\mathrm{1D}} = +0.655 > 0$, so increasing $\delta$ from $0 \to \delta_c^{\mathrm{1D}}$ would drive the higher-density scar states **downward** in energy toward the low-energy 1D Ising CFT spectrum.
- In **pure 2D PXP (Model A)**, coordination $z=4$ reverses the sign to $\delta_c^{\mathrm{A}} = -0.115 < 0$, so tuning $\delta$ from $0 \to \delta_c^{\mathrm{A}}$ pushes the mid-spectrum scar band **upward** in energy density, away from the low-energy critical states.
- Meanwhile, the surrounding mid-spectrum bulk ($\varepsilon \in [0.25, 0.75]$) has GOE-like level statistics at $N=26, 32$: $\langle r \rangle = 0.5342$ ($\delta=0$, $(0,A_1)$), $0.5468$ ($\delta=0$, $(\pi,\pi,A_1)$), $0.5244$ ($\delta_c^{\mathrm{A}} = -0.115$), $0.5370$ ($\delta_c^{\mathrm{A}}$, $(\pi,\pi,A_1)$), and in Model B $\langle r \rangle = 0.5390$ ($\delta_c^{\mathrm{B}} = +0.480$), $0.5211$ ($\delta_{\mathrm{res}} = 0.7465$), compared with the GOE value $0.5307$.

### 4.2 Unbiased $\delta$-Resolved Spectral Characterization ($N = 16 \dots 32$)
To avoid any tracking-algorithm bias, we first inspect the exact spectrum, checkerboard quench revival $F_1(\delta)$ ($f_1 = -\frac{1}{N}\ln F_1$), bulk median entropy $S_{\mathrm{bulk}}$, and maximal mid-spectrum ($\varepsilon \in [0.25, 0.75]$) Néel-overlap eigenstate directly at fixed $\delta$:

#### Table 4: Unbiased Mid-Spectrum Scar Diagnostics & Entanglement Gap $\Delta S = S_{\mathrm{bulk}} - S_{\mathrm{scar}}$
| Model & $\delta$ | $N$ | $\langle r\rangle$ | $F_1^{\mathbb{Z}_2}$ ($f_1$) | $S_{\mathrm{bulk}}$ | Top mid-spec $\varepsilon$ | Top mid $|\langle\mathbb{Z}_2|E\rangle|^2$ | $S_{\mathrm{scar}}$ ($\Delta S$) |
|:---|---:|---:|---:|---:|---:|---:|---:|
| **Model A, $\delta=0.000$** | 16 | 0.311 | 0.911 (.0058) | 2.61 | 0.35 | 0.2324 | 1.74 ($+0.87$) |
| | 20 | 0.545 | 0.912 (.0046) | 3.59 | 0.62 | 0.1521 | 2.60 ($+0.98$) |
| | 26 | 0.547 | 0.887 (.0046) | 4.84 | 0.36 | 0.1301 | 2.79 ($+2.05$) |
| | **32** | **0.534** | **0.860 (.0047)** | **6.13** | **0.57** | **0.0744** | **5.06 ($+1.07$)** |
| **Model A, $\delta_c^{\mathrm{A}}=-0.115$** | 16 | 0.309 | 0.815 (.0128) | 2.64 | 0.52 | 0.3176 | 1.80 ($+0.84$) |
| | 20 | 0.510 | 0.818 (.0101) | 3.59 | 0.52 | 0.2787 | 1.96 ($+1.63$) |
| | 26 | 0.507 | 0.777 (.0097) | 4.88 | 0.57 | 0.1951 | 3.12 ($+1.76$) |
| | **32** | **0.524** | **0.730 (.0098)** | **6.15** | **0.45** | **0.1010** | **3.92 ($+2.22$)** |
| **Model A, $\delta=-0.300$** | 26 | 0.514 | 0.382 (.0370) | 4.81 | 0.60 | 0.1010 | 3.81 ($+1.00$) |
| | **32** | **0.521** | **0.289 (.0388)** | **6.00** | **0.69** | **0.0368** | **5.16 ($+0.84$)** |
| **Model A, $\delta=-0.500$** | 26 | 0.563 | 0.245 (.0541) | 4.73 | 0.70 | 0.0619 | 4.01 ($+0.72$) |
| | **32** | **0.536** | **0.093 (.0743)** | **6.04** | **0.73** | **0.0208** | **4.80 ($+1.24$)** |
| **Model B, $\delta=0.000$** | 26 | 0.549 | 0.729 (.0122) | 4.87 | (top 0.92) | (glob 0.316) / mid 0.024 | (1.43) / 3.22 |
| | **32** | **0.522** | **0.664 (.0128)** | **6.13** | **(top 0.93)** | **(glob 0.287) / mid 0.015** | **(1.44) / 3.59** |
| **Model B, $\delta_c^{\mathrm{B}}=+0.480$** | 26 | 0.520 | 0.332 (.0424) | 4.88 | (top 0.80) | (glob 0.192) / mid 0.116 | (2.21) / 3.24 |
| | **32** | **0.539** | **0.260 (.0421)** | **6.16** | **(top 0.85)** | **(glob 0.117) / mid 0.107** | **(2.53) / 3.19** |
| **Model B, $\delta_{\mathrm{res}}=+0.747$** | 26 | 0.528 | 0.309 (.0452) | 4.93 | 0.69 | 0.0960 | 3.72 ($+1.21$) |
| | **32** | **0.521** | **0.258 (.0423)** | **6.15** | **(top 0.77) / mid 0.71** | **(glob 0.062) / mid 0.0337** | **(3.75) / 4.55 ($+1.60$)** |

**Key spectral conclusion:** In Model A, because $|\delta_c^{\mathrm{A}}| = 0.115$ is very small, a **collective mid-spectrum scar tower** still survives directly at $\delta = \delta_c^{\mathrm{A}} = -0.115$ ($f_1 = 0.0097$ and $0.0098$ at $N=26, 32$; top mid-spectrum scar state at $N=32$ has $|\langle\mathbb{Z}_2|E\rangle|^2 = 0.1010$—$245\times$ the bulk average $1/2429$—and $S_E = 3.92$, $\Delta S = +2.22$ nats below the GOE bulk $6.15$; similarly in $(\pi,\pi,A_1)$: $F_1 = 0.729$, $|\langle\mathbb{Z}_2|E\rangle|^2 = 0.0809$, $\Delta S = +1.03$). It remains **mid-spectrum** ($\varepsilon \approx 0.45\text{–}0.56$) and does not descend to the low-energy critical sector. The revivals weaken once $|\delta|$ increases to $0.30\text{–}0.50$ ($F_1$ falls to $0.093$ at $N=32$). In Model B, $+N V_2$ pushes the $\delta=0$ scar band to the **upper edge** ($\varepsilon = 0.93$), and at $\delta_c^{\mathrm{B}} = +0.480$ it sits degraded at $\varepsilon = 0.80\text{–}0.85$ ($F_1 = 0.260, f_1 = 0.0421$).

### 4.3 Continuous Forward & Reverse Eigenstate Tracking ($N = 16 \dots 32$) and 3D-Ising CFT Spectrum ($N = 16 \dots 36$)
Following Yao et al. [2108.05113], we test continuous max-overlap tracking of the $\delta=0$ scar band across $\delta_c$ comparing **fine/adiabatic steps** ($d\delta = 0.0115\text{–}0.023$) against **coarse/diabatic jumps** ($\Delta\delta = 0.115$ in Model A, matching Yao et al.'s $\delta m = 0.1$; $d\delta = 0.16$ in Model B), measuring minimum step overlap $\min O_{\mathrm{step}}$, step-overlap participation ratio $\mathrm{PR} = (\sum_m O_m^2)^{-1}$, tracked energy density $\varepsilon(\delta_c)$, tracked Néel overlap, and tracked half-system entanglement entropy $S_E(\delta_c)$:

#### Table 5: Breakdown of Mid-Spectrum Continuous Tracking vs Low-Edge Continuity ($N = 16 \dots 32$)
| Size $N$ | Low-edge $(0,1)$ $\min O_{\mathrm{step}}$ | Model A $(0,A_1)$ mid-scars FINE: med $\min O$ / $|\langle\mathbb{Z}_2|\rangle|^2$ / $S_E$ | Model A $(0,A_1)$ mid-scars JUMP ($\Delta\delta=0.115$): med $O$ / $\mathrm{PR}$ / $S_E$ | Model A $(\pi,\pi,A_1)$ mid-scars JUMP: med $O$ / $\mathrm{PR}$ | Model B ($0\to+0.48$) all 5 $\mathbb{Z}_2$-scars: $\varepsilon(0)\to\varepsilon(\delta_c)$ / $\min O_{\mathrm{fine}}$ (lower 4; top edge) |
|---:|:---|:---|:---|:---|:---|
| 16 | 0.9995, 0.9992 | 0.999 / 0.2625 / 1.80 | 0.931 / **1.2** / 1.80 | 0.935 / **1.1** | $[0.58,1.00]\to[0.60,1.00]$ / 0.84–0.98; 0.994 |
| 18 | 0.9993, 0.9990 | 0.971 / 0.1009 / 2.34 | 0.750 / **1.7** / 1.98 | 0.832 / **1.4** | $[0.64,1.00]\to[0.67,1.00]$ / 0.91–0.97; 0.994 |
| 20 | 0.9992, 0.9988 | 0.693 / 0.0004 / 3.03 | 0.564 / **2.6** / 2.46 | 0.487 / **2.9** | $[0.66,1.00]\to[0.71,1.00]$ / 0.52–0.96; 0.994 |
| 26 | 0.9987, 0.9981 | 0.535 / 0.0001 / 4.60 | 0.350 / **5.4** / 3.00 | 0.356 / **4.8** | $[0.73,1.00]\to[0.76,1.00]$ / 0.65–0.96; 0.993 |
| **32** | **0.9927, 0.9893** | **0.222 / 0.0000 / 5.72** | **0.121 / 21.6 / 5.33** | **0.158 / 22.4** | **$[0.76,1.00]\to[0.79,1.00]$ / 0.38–0.88; 0.970** |

- **Loss of continuity of individual mid-spectrum eigenstates:** Across the small interval $|\Delta\delta| = 0.115$ in Model A, individual mid-spectrum $\delta=0$ scar eigenstates lose their identity as $N$ grows: by $N=32$, fine tracking drops to median $\min O_{\mathrm{step}} = 0.222$ with near-bulk entropy ($S_E = 5.72$ vs $6.15$) and negligible Néel overlap, while single-step diabatic jump tracking drops to median overlap $0.121$ ($0.158$ in $(\pi,\pi,A_1)$) with participation ratio **$\mathrm{PR} = 21.6$ ($22.4$ in $(\pi,\pi,A_1)$)** eigenstates and tracked entropy $5.33$. All 7 tracked mid-spectrum states at $N=32$ stay at $\varepsilon \in [0.29, 0.73]$ and do not reach low energy. This concerns individually tracked eigenstates; the collective tower and its revivals survive at $\delta_c$ in Model A (Sec. 4.2). No 1D control calculation was run in this work.
- **Reverse tracking from low-energy 3D-Ising critical states ($|\mathbb{I}\rangle, |\sigma\rangle, |\epsilon\rangle$) & $N=16\dots 36$ CFT spectrum:**
  - Across $N=16, 18, 20, 26, 32, 36$, the lowest excitations at $\delta_c(\infty)$ are as follows: in Model A, $L\Delta E_\sigma = 0.925 \to 0.886$, $L\Delta E_\epsilon = 3.147 \to 3.249$, $\Delta E_\epsilon/\Delta E_\sigma = 3.400 \to \mathbf{3.665}$ (Model B: $L\Delta E_\sigma = 0.799 \to 0.721$, $\Delta E_\epsilon/\Delta E_\sigma = 4.27 \to 4.32$).
  - Their checkerboard overlap decreases rapidly with $N$: in Model A, $|\langle\mathbb{Z}_2|\mathbb{I}\rangle|^2$ drops from $4.10\times 10^{-4}$ ($N=16$) $\to 6.05\times 10^{-5}$ ($20$) $\to 3.35\times 10^{-6}$ ($26$) $\to 1.88\times 10^{-7}$ ($32$) $\to \mathbf{2.73\times 10^{-8}}$ ($36$), and $|\langle\mathbb{Z}_2|\epsilon\rangle|^2$ drops from $5.81\times 10^{-3} \to \mathbf{4.46\times 10^{-7}}$ (in Model B, $6.47\times 10^{-5} \to \mathbf{4.11\times 10^{-10}}$).
  - Reverse tracking $(0, 1, 2)$ from $\delta_c \to \delta=0$ connects smoothly ($\min O_{\mathrm{step}} \ge 0.975$ in Model A, $\ge 0.950$ in Model B at $N=32$) strictly to the bottom edge states `(0, 1, 2)` at $\delta=0$ ($\varepsilon \le 0.08$, $|\langle\mathbb{Z}_2|E\rangle|^2 = 4.5\times 10^{-6}\text{ to }2.5\times 10^{-4}$ in Model A and $5.7\times 10^{-13}\text{ to }6.2\times 10^{-11}$ in Model B at $N=32$). A small Néel overlap by itself does not separate these edge states from the scar tower, because the extreme members of a tower spanning the spectrum are also expected to have exponentially small overlap. The conclusion is limited to mid-spectrum states: they are not continuously connected to the critical low-energy states at these sizes.

---

## 5. Scope, Limitations, and Reproduction

### 5.1 Scope and Limitations
- **System-size scope:** Full diagonalization up to $N=32$ ($\dim(0,A_1) = 2{,}429$, full PXP $D = 473{,}863$) and exact sparse Krylov dynamics & Lanczos low-energy spectra up to $N=36$ ($6\times 6$, $L = 6.00$, full PXP $D = 2{,}406{,}862$) across six isotropic bipartite square tori. These sizes do not determine the $L\to\infty$ decay time of the critical-quench oscillations.
- **Finite-temperature vs infinite-temperature scarring:** In Part (a), the near-critical quenches sit at finite effective temperature ($\beta_{\mathrm{eff}} \approx 1.0\text{--}1.7$, $\Delta e = 0.014\text{--}0.052$) rather than $T=\infty$ mid-spectrum ($\varepsilon = 0.5$); compare the 1D study of Daniel et al. [2301.03631].
- **Hard vs soft blockade:** Models A and B enforce exact NN blockade ($V_{\mathrm{NN}} = \infty$); the soft-blockade model was treated only in equilibrium at $N=16$.

### 5.2 Exact Reproduction Commands
Run from this folder (part 0 first; parts (a) and (b) read its output):
```bash
# 0. Self-test of symmetry reduction, M_stag cross-sector matrix elements, entropy, and Krylov evolution (~4s)
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 pxp2d_lib.py

# 1. Equilibrium 3D-Ising critical point across N=16..36 + N=16 soft-blockade vdW (~26s -> data_part0_critical.json)
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 part0_critical_point.py

# 2. Part (a) 2D phase diagrams (N=20,26,32), 6-size FSS (N=16..36), pinning control, S_E(t), towers, 4D PEPS TDVP (~9 min -> data_part_a.json)
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 part_a_phase_diagram.py

# 3. Part (b) Unbiased delta-resolved scar spectra, S_E up to N=32, forward/reverse tracking, 3D-Ising CFT ratios N=16..36 (~12 min -> data_part_b.json)
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 part_b_scar_tracking.py
```

### References
1. A. A. Michailidis, C. J. Turner, Z. Papić, D. A. Abanin, and M. Serbyn, *Stabilizing two-dimensional quantum scars by deformation and synchronization*, Phys. Rev. Research **2**, 042023(R) (2020) [arXiv:2003.02825].
2. Z. Yao, L. Pan, S. Liu, and H. Zhai, *Quantum Many-Body Scars and Quantum Criticality*, Phys. Rev. Lett. **128**, 190601 (2022) [arXiv:2108.05113].
3. A. Daniel, A. Hallam, J.-Y. Desaules, A. Hudomal, G.-X. Su, J. C. Halimeh, and Z. Papić, *Bridging quantum criticality via many-body scarring*, Phys. Rev. B **107**, 235108 (2023) [arXiv:2301.03631].
4. J. Li, G. Giudici, and H. Pichler, *Variational manifolds for ground states and scarred dynamics of blockade-constrained spin models on two and three dimensional lattices*, Phys. Rev. Research **6**, 023046 (2024) [arXiv:2311.08965].
5. A. Hudomal, A. Daniel, T. S. do Espirito Santo, M. Kornjača, T. Macrì, J. C. Halimeh, G.-X. Su, A. Balaž, and Z. Papić, *Ergodicity breaking meets criticality in a gauge-theory quantum simulator*, arXiv:2512.23794 (2025).
6. T. Manovitz, S. H. Li, S. Ebadi, et al., *Quantum coarsening and collective dynamics on a programmable simulator*, Nature **638**, 86 (2025) [arXiv:2407.03249].
7. R. Samajdar, W. W. Ho, H. Pichler, M. D. Lukin, and S. Sachdev, *Complex density wave orders and quantum phase transitions in a model of square-lattice Rydberg atom arrays*, Phys. Rev. Lett. **124**, 103601 (2020) [arXiv:1910.09548].
