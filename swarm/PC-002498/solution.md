# PC-002498: Corner and Straight-Boundary Multifractal Exponents at the 2D Symplectic Anderson Transition

**Recommended verdict:** `partial` (high-precision null test ruling out $>1$–$2\%$ deviations from the right-angle wedge conformal prediction $\Delta_q^{\pi/2} = 2\Delta_q^{\mathrm{edge}}$ in the unbiased, well-sampled pre-cutoff window $q \in [-0.50, +0.60]$ up to $L = 256$ with $118{,}600$ attempted / $118{,}595$ accepted realizations, plus identification of a corner-mean normalization estimator trap; $q \in [0.75, q_{\pi/2})$ remains unresolved due to finite-size crossover in $\Delta_1^{\pi/2}$ and heavy-tail saddle-point undersampling; other angles $\theta \neq \pi/2$ and helical $\nu=\mathbb{Z}_2$ edges remain open).

---

## 1. Problem, Definitions, and Conformal Prediction

At the 2D symplectic (class AII) Anderson metal–insulator transition, take normalized critical eigenstates $\psi(\mathbf{r})$ ($\sum_{\mathbf{r}} \rho(\mathbf{r}) = 1$, $\rho(\mathbf{r}) = |\psi_\uparrow(\mathbf{r})|^2 + |\psi_\downarrow(\mathbf{r})|^2$) on open $L \times L$ square samples with reflecting boundaries. For sites in a fixed microscopic region $g$ along a straight edge ($g = \mathrm{edge}$, $d_{\mathrm{edge}} = 1$) or at a corner of opening angle $\theta$ ($g = \theta$, $d_\theta = 0$), the anomalous multifractal exponent $\Delta_q^g$ and singularity spectrum $(\alpha_q^g, f^g(\alpha_q^g))$ are defined by (Obuse et al., `cond-mat/0609161`, PRL 98, 156802 (2007)):
$$Z_q^g(L) \equiv L^{2q}\,\overline{\rho(\mathbf{r})^q}_g \propto L^{-\Delta_q^g}, \qquad \alpha_q^g = 2 + \frac{d\Delta_q^g}{dq}, \qquad f^g(\alpha_q^g) = q\alpha_q^g - 2q - \Delta_q^g + d_g.$$
Under the conformal map $w = z^{\theta/\pi}$ from the half-plane to a wedge of angle $\theta$, primary boundary operators satisfy (for $q < q_\theta$ where $\alpha_q^\theta = 2 + (\pi/\theta)\,d\Delta_q^{\mathrm{edge}}/dq > 0$):
$$\Delta_q^\theta = \frac{\pi}{\theta}\,\Delta_q^{\mathrm{edge}}, \qquad \alpha_q^\theta - 2 = \frac{\pi}{\theta}(\alpha_q^{\mathrm{edge}} - 2).$$
For a right-angle corner ($\theta = \pi/2$), we test the paired difference
$$\delta_q \equiv \Delta_q^{\pi/2} - 2\Delta_q^{\mathrm{edge}}, \qquad R_q(L) \equiv \frac{Z_q^{\mathrm{corner}}(L)}{\bigl[Z_q^{\mathrm{edge}}(L)\bigr]^2} \propto L^{-\delta_q}.$$
Using the exact same ensemble of square samples in jackknife blocks cancels sample-to-sample covariance in $\ln R_q(L)$.

**Context from opened prior work:**
- Obuse et al., PRL 98, 156802 (2007) (`cond-mat/0609161`): 2D SU(2) model ($W_c = 5.952, E_c = 1.0$), $L = 24\text{--}120$, $6\times 10^4$ samples/size; found $\alpha_0^{\mathrm{b}} = 2.173 \pm 0.001$, $\alpha_0^{\mathrm{s}} = 2.417 \pm 0.002$, $\alpha_0^{\pi/2} = 2.837 \pm 0.003$; conformal relation holds near $q=0$, deviations at $q \gtrsim 1$ attributed to rare events.
- Obuse et al., Physica E 40, 1404 (2008) (`0709.1018`): reflex angle $\theta = 3\pi/2$ ($L=24\text{--}120$); refined Mirlin symmetry $\Delta_q^g = \Delta_{1-q}^g$ to $1 - q_g \le q \le q_g$.
- Obuse et al., NJP 12, 065009 (2010) (`0912.2158`): $\mathbb{Z}_2$ network model ($X_l = 0.971$), $L = 50\text{--}180$, $10^5$ samples/size; helical edge $\alpha_0^{(1,\mathbb{Z}_2)} = 2.091 \pm 0.002$, corner $\alpha_0^{(0,\mathbb{Z}_2)} = 2.179 \pm 0.01$.
- Karcher et al., Ann. Phys. 435, 168584 (2021) (`2107.06414`): flags whether Obuse's deviations away from $q=0$ reflect conformal violation or numerical error.
- Karcher, Gruzberg, Mirlin, PRB 106, 104202 (2022) (`2206.12226`) and Babkin, Karcher, Burmistrov, Mirlin, PRB 108, 104205 (2023) (`2306.09455`): bulk and surface generalized multifractality in class AII strongly violate generalized parabolicity (ruling out local CFT), yet the exponential strip-to-half-plane map holds accurately (`2306.09455` does not test the wedge/corner map).
- Padayasi & Gruzberg, PRL 131, 266401 (2023) (`2306.07340`): conformal bootstrap rules out local CFT for non-parabolic bulk spectra; lists boundary/corner multifractality as an open direction.
- No follow-up through Dec 2026 settles PC-002498 (`2408.01498` covers class C instantons; `2612.24068` covers 2D class AII instanton scaling without corner exponents).

---

## 2. Model and Numerical Algorithm (`nd_su2.cpp`)

We simulate the 2D **SU(2) model** of Asada, Slevin, and Ohtsuki, PRL 89, 256601 (2002) (`cond-mat/0204544`, verified directly from LaTeX source):
$$H = \sum_{i,\sigma} \epsilon_i c_{i,\sigma}^\dagger c_{i,\sigma} - \sum_{\langle i,j\rangle,\sigma,\sigma'} R(i,j)_{\sigma\sigma'} c_{i,\sigma}^\dagger c_{j,\sigma'}, \qquad R = \begin{pmatrix} e^{i\alpha}\cos\beta & e^{i\gamma}\sin\beta \\ -e^{-i\gamma}\sin\beta & e^{-i\alpha}\cos\beta \end{pmatrix},$$
with $\epsilon_i \sim \mathrm{Uniform}[-W/2, W/2]$, exact SU(2) Haar measure ($\alpha, \gamma \sim \mathrm{Uniform}[0, 2\pi)$, $P(\beta)\,d\beta = \sin(2\beta)\,d\beta \implies \sin^2\beta \sim \mathrm{Uniform}[0, 1)$), critical disorder $W_c = 5.952$ at energy $E_c = 1.0$ (negligible bulk irrelevant corrections; $\ln\Lambda_c = 0.612 \pm 0.001 \implies \alpha_0^{\mathrm{b}} = 2 + 1/(\pi\Lambda_c) = 2.1726$).

### Eigen-Delayed Recursive Nested-Dissection Shift-Invert Lanczos (`ND-EigDelay`)
`scipy.sparse.linalg.splu` (`SuperLU`, `MMD_AT_PLUS_A`) scales as $\sim L^{5.5}$ on this indefinite 2D complex operator (`12.84 s`/sample at $L=64$), and static nested dissection without cross-level pivoting suffers catastrophic Schur-complement pivot growth at $L \ge 128$ (measured: `max_piv = 3.57e4`, relative solve error `e0 = 2.87` at $L=128$, `12.0` at $L=192$).

`nd_su2.cpp` implements a custom C++ recursive nested-dissection solver calling OpenBLAS (`zgetrf_`, `zgetrs_`, `zgemm_`, `zgemv_`, `zheevd_`, strictly single-threaded per process with `OPENBLAS_NUM_THREADS=1`):
- Exploits exact Hermiticity ($A_{BS} = A_{SB}^\dagger$): stores only `LU(A_SS)` and $W = A_{SS}^{-1} A_{SB}$, applying $W^\dagger b_S$ in forward elimination (50% memory reduction).
- On each node, runs `zgetrf_` + 3-step inverse-norm check; whenever `min_i |U_ii| < tau/4` or the estimated $\|A_{SS}^{-1}\|_2 > 1/\tau$ ($\tau = 0.02$), switches to exact `zheevd_` on $A_{SS}$, eliminates only well-conditioned modes $|\lambda_i| \ge \tau$, and delays the rare near-zero modes ($|\lambda_i| < \tau$, empirically per-node `max_ndel <= 4`; root sums both children, e.g. `del=6` in `verify 0.02`) into the parent separator. At the root (`nb = 0`), solves all remaining modes directly with `zheevd_`.
- Multi-Ritz Hermitian shift-invert Lanczos with 2-pass Gram–Schmidt reorthogonalization (`m_min = 12`, `m_max = 48`, retry `m_max = 64`), polishing with up to 2 iteratively refined inverse-iteration steps once residual $< 10^{-7}$ to reach `< 1e-11` (`avg_k = 12.6–13.9`). Samples with residual $> 10^{-9}$ are strictly dropped (5 dropped across 118,600 samples, $0.004\%$).
- Single-core speed (vs `SuperLU` `12.84 s` at $L=64$): `0.0527 s` at $L=64$ (**244× speedup**), `0.376 s` at $L=128$, `1.10 s` at $L=192$, `~2.4 s` at $L=256$ (with shared-machine contention).

### Solver Validation Checks (All Passed)
1. **Exact dense `zheevd_` match ($L = 4, 6, 8$, both square OBC and cylinder PBC$_x$/OBC$_y$):** relative solve error `3.2e-15–5.8e-13`, eigenvalue mismatch `|dE| <= 8.9e-16`, residual `<= 4.8e-13`, site density mismatch `rho_err <= 1.7e-14`, Kramers degeneracy exact (`<= 5.3e-15`), $\langle\psi|\mathcal{T}\psi\rangle = 0$.
2. **Multi-Ritz closest-eigenvalue test (`m_min = 12` vs pure `m = 48`):** $L=32$ (50 reps): `0` mismatches (`max|dE| = 9.55e-15`); $L=64$ (20 reps): `0` mismatches (`max|dE| = 7.84e-12`).
3. **Previously catastrophic samples with `tau = 0.02`:** `L=128 r=4`: `e0` improved `2.87 -> 9.04e-10`; `L=192 r=0`: `12.0 -> 7.45e-08`.
4. **Metallic control ($W = 1.5, E_c = 1.0$, $L = 24, 32, 48$, $n = 2{,}500$):** $\alpha_0^{\mathrm{b}} = 2.019 \pm 0.014$, $\Delta_{0.5}^{\mathrm{edge}} = 0.020 \pm 0.007$ (5× smaller than criticality, drifting toward 0).
5. **Cylinder PBC$_x$/OBC$_y$ straight-edge check ($L = 24, 32, 48$, $n = 4000, 4000, 2000$):** $\alpha_0^{\mathrm{edge}} = 2.388 \pm 0.017$, $\Delta_{0.5}^{\mathrm{edge}} = +0.1023 \pm 0.0089$, $\Delta_{1.0}^{\mathrm{edge}} = +0.026 \pm 0.023$, matching the square central-$L/2$ straight edge ($\alpha_0^{\mathrm{edge}} = 2.411 \pm 0.003$, $\Delta_{0.5}^{\mathrm{edge}} = +0.1017 \pm 0.0013$).
6. **Published `Obuse 2007` exponents ($L=24\text{--}256$, linear fits):**
   - `bulk`: $\alpha_0^{\mathrm{b}} = 2.1626 \pm 0.0032$ ($L\ge 24$), $2.1756 \pm 0.0065$ ($L\ge 48$) vs published $2.173 \pm 0.001$.
   - `edge_h1`: $\alpha_0^{\mathrm{edge}} = 2.4110 \pm 0.0031$ ($L\ge 24$), $2.4150 \pm 0.0064$ ($L\ge 48$) vs published $2.417 \pm 0.002$.
   - `corn_w4`: $\alpha_0^{\pi/2} = 2.8236 \pm 0.0050$ ($L\ge 24$), $2.8431 \pm 0.0122$ ($L\ge 48$) vs published $2.837 \pm 0.003$.

---

## 3. Production Ensembles and Region Definitions

All four corners of each open $L \times L$ square are averaged per realization; straight-edge regions exclude distance $< L/4$ from corners (`edge_h1`: distance $d=0$; `edge_h2`: $d\le 1$; `edge_d1`: $d=1$; `edge_h1_l6`: central $L/6$ matching Obuse 2007). Corner regions: `corn_w1` ($1\times 1$), `corn_w2` ($2\times 2$), `corn_w4` ($4\times 4$, matching Obuse 2007), plus shells `corn_sh01` and `corn_sh11`.

| $L$ | $N_{\mathrm{samp}}$ | Dropped (`res>1e-9`) | JK blocks | `max_res` | $\overline{\rho}_c L^2$ (`corn_w4`) | `maxFc` ($q=0.5, 1.0, 1.5$) |
|---:|---:|---:|---:|---:|---:|---:|
| 24 | 34,000 | 0 | 90 | $1.00\times 10^{-11}$ | $0.9702 \pm 0.0042$ | 0.0001, 0.0002, 0.0012 |
| 32 | 34,000 | 0 | 90 | $8.57\times 10^{-11}$ | $0.9643 \pm 0.0053$ | 0.0001, 0.0004, 0.0022 |
| 48 | 19,000 | 0 | 90 | $1.29\times 10^{-10}$ | $0.9335 \pm 0.0103$ | 0.0002, 0.0018, 0.0082 |
| 64 | 19,500 | 1 | 140 | $1.98\times 10^{-6}$ | $0.9435 \pm 0.0126$ | 0.0003, 0.0024, 0.0097 |
| 96 | 6,500 | 1 | 100 | $1.19\times 10^{-7}$ | $0.9507 \pm 0.0243$ | 0.0010, 0.0074, 0.0277 |
| 128 | 3,600 | 1 | 90 | $2.86\times 10^{-7}$ | $0.8366 \pm 0.0363$ | 0.0017, 0.0172, 0.0781 |
| 192 | 1,300 | 1 | 65 | $1.30\times 10^{-7}$ | $1.0401 \pm 0.0935$ | 0.0073, 0.0611, 0.1801 |
| 256 | 700 | 1 | 70 | $1.33\times 10^{-7}$ | $0.8743 \pm 0.0914$ | 0.0098, 0.0591, 0.1442 |
| **Total** | **118,600** | **5** | — | — | — | — |

*(Note: `max_res` records the maximum residual including the 1 dropped sample; all retained samples satisfy `res <= 1e-9`. `maxFc` is the shard-merged single-sample maximum weight fraction across the combined ensemble at each $L$; per-shard `MAX_FRAC` values are $\sim 2\times$ larger, e.g. `0.0196, 0.1191, 0.3028` at $L=256$ for $q=0.5, 1.0, 1.5$. In the $L=256$ log-density histogram `HIST`, `corn_w1` retains $2{,}795/2{,}796$ sites inside $[-32, 32]$ with 1 site outside.)*

---

## 4. Crucial Methodological Finding: Corner-Mean Normalization Trap

In bulk/surface studies, one often forms $Y_q^g(L) = \overline{\rho^q}_g / (\overline{\rho}_g)^q$ to cancel the non-critical local density of states. On a 0D corner ($\theta = \pi/2$), however, $\overline{\rho}_c$ is **already heavy-tailed** ($\alpha_1^{\pi/2} \approx 1.34$, $f_c(\alpha_1^{\pi/2}) \approx -0.69$), so $\overline{\rho}_c L^2$ fluctuates strongly at large $L$ ($0.970 \to 0.934 \to 0.837 \to 1.040 \to 0.874$). Dividing by $(\overline{\rho}_c)^q$ injects a coherent spurious drift $-q\,d\ln(\overline{\rho}_c L^2)/d\ln L$ across *all* $q$, creating a **fake $-3.8\sigma$ apparent violation at $q = 0.50$** (`dqY = -0.0137 ± 0.0036`) and fake opposite-sign violations at $q = \pm 0.25$ (`dqY = +0.0069 ± 0.0032` and `-0.0075 ± 0.0024`), as well as a mismatch with the direct `q=0` paired derivative $\alpha_0^{\pi/2} - 2(\alpha_0^{\mathrm{edge}} - 2) - 2 = +0.0015 \pm 0.0069$.

Using the **unbiased** estimator $Z_q^g(L) = L^{2q}\,\overline{\rho^q}_g$ (exact Obuse et al. 2007 Eq. (1)) eliminates this artifact completely.

---

## 5. Main Results (`corn_w4` vs `edge_h1`, Unbiased $Z_q$)

### A. Pre-cutoff, well-sampled window $q \in [-0.50, +0.60]$ ($f_c \ge -0.28$, `maxFc <= 0.01`)

| $q$ | $\Delta_q^{\mathrm{edge}}$ | $\Delta_q^{\pi/2}$ | $\alpha_q^{\pi/2}$ | $f_c$ | $\delta_q^Z$ (lin, $L\ge 24$) | $\chi^2/\mathrm{dof}$ ($p$) | Rel. $\delta_q/(2\Delta_q^{\mathrm{edge}})$ | $\delta_q^Z$ ($y=1.0$) | $\delta_q^Z$ (lin, $L\ge 48$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $-0.50$ | $-0.3169\pm 0.0026$ | $-0.6318\pm 0.0044$ | $3.713$ | $-0.22$ | $+0.0001\pm 0.0054$ | $8.00/6$ ($0.24$) | $-0.01\%\pm 0.84\%$ | $+0.0044\pm 0.0219$ | $-0.0052\pm 0.0126$ |
| $-0.30$ | $-0.1628\pm 0.0012$ | $-0.3255\pm 0.0019$ | $3.351$ | $-0.08$ | $-0.0009\pm 0.0025$ | $7.87/6$ ($0.25$) | $+0.29\%\pm 0.75\%$ | $+0.0010\pm 0.0098$ | $-0.0038\pm 0.0056$ |
| $-0.25$ | $-0.1300\pm 0.0010$ | $-0.2602\pm 0.0015$ | $3.261$ | $-0.06$ | $-0.0008\pm 0.0020$ | $7.99/6$ ($0.24$) | $+0.30\%\pm 0.75\%$ | $+0.0008\pm 0.0078$ | $-0.0030\pm 0.0044$ |
| $-0.10$ | $-0.0454\pm 0.0003$ | $-0.0910\pm 0.0005$ | $2.996$ | $-0.01$ | $-0.0002\pm 0.0007$ | $8.35/6$ ($0.21$) | $+0.25\%\pm 0.78\%$ | $+0.0004\pm 0.0028$ | $-0.0010\pm 0.0016$ |
| $0.00$ ($\alpha_0$) | $0$ ($\alpha_0=2.4110$) | $0$ ($\alpha_0=2.8236$) | $2.824$ | $0.00$ | $+0.0015\pm 0.0069^*$ | $8.5/6$ ($0.20$) | — | — | $+0.0085\pm 0.0158^*$ |
| $+0.10$ | $+0.0369\pm 0.0003$ | $+0.0738\pm 0.0005$ | $2.653$ | $-0.01$ | $+0.0001\pm 0.0007$ | $8.53/6$ ($0.20$) | $+0.10\%\pm 0.93\%$ | $-0.0005\pm 0.0028$ | $+0.0007\pm 0.0016$ |
| $+0.25$ | $+0.0765\pm 0.0007$ | $+0.1531\pm 0.0012$ | $2.404$ | $-0.05$ | $+0.0000\pm 0.0018$ | $8.41/6$ ($0.21$) | $+0.01\%\pm 1.16\%$ | $-0.0015\pm 0.0072$ | $+0.0010\pm 0.0042$ |
| $+0.50$ | $+0.1017\pm 0.0013$ | $+0.2041\pm 0.0027$ | $2.013$ | $-0.20$ | $+0.0009\pm 0.0041$ | $7.93/6$ ($0.24$) | $+0.43\%\pm 2.00\%$ | $-0.0026\pm 0.0167$ | $-0.0001\pm 0.0099$ |
| $+0.60$ | $+0.0977\pm 0.0016$ | $+0.1977\pm 0.0036$ | $1.867$ | $-0.28$ | $+0.0025\pm 0.0053$ | $7.69/6$ ($0.26$) | $+1.29\%\pm 2.72\%$ | $-0.0017\pm 0.0219$ | $-0.0003\pm 0.0130$ |

*($^*$Paired $\alpha_0^{\pi/2} - 2(\alpha_0^{\mathrm{edge}} - 2) - 2$. Across all $q \in [-0.50, +0.60]$, adding irrelevant corrections $L^{-|y|}$ with $|y| = 0.5, 1.0, 1.5, 2.0$ or $1/\ln L$ lowers $\chi^2$ by $< 0.2$ and keeps every $\delta_q$ within $0.3\sigma$ of zero; e.g., at $q = 0.50$: $y=0.5$: $-0.0049\pm 0.0303$, $y=1.5$: $-0.0019\pm 0.0123$, $y=2.0$: $-0.0016\pm 0.0101$, $\log$: $-0.0052\pm 0.0297$.)*

**Microscopic region independence** ($\delta_q^Z$, $L\ge 24$, linear fit): at $q = 0.50$, `w4/h1 = +0.0009±0.0041`, `w2/h1 = +0.0008±0.0046`, `w1/h1 = +0.0018±0.0052`, `w4/h2 = -0.0003±0.0039`, `w4/d1 = -0.0014±0.0038`, `w4/h1_l6 = +0.0006±0.0054`. All 6 pairs agree within $<0.5\sigma$ and are consistent with zero throughout $q \in [-0.50, +0.60]$.

**Running two-point slopes $\delta_q^Z(L_1, L_2)$ (`corn_w4` vs `edge_h1`):**
| $L_1\text{--}L_2$ | $q=-0.50$ | $q=-0.30$ | $q=+0.25$ | $q=+0.50$ | $q=+0.75$ | $q=+1.00$ | $q=+1.25$ | $q=+1.50$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 24–32 | $-0.017\pm 0.020$ | $-0.013\pm 0.009$ | $+0.006\pm 0.007$ | $+0.006\pm 0.015$ | $+0.006\pm 0.027$ | $+0.015\pm 0.043$ | $+0.045\pm 0.067$ | $+0.110\pm 0.101$ |
| 32–48 | $+0.020\pm 0.019$ | $+0.009\pm 0.009$ | $-0.003\pm 0.007$ | $+0.003\pm 0.016$ | $+0.026\pm 0.027$ | $+0.068\pm 0.044$ | $+0.132\pm 0.069$ | $+0.215\pm 0.107$ |
| 48–64 | $-0.019\pm 0.035$ | $-0.006\pm 0.016$ | $-0.001\pm 0.012$ | $-0.010\pm 0.026$ | $-0.027\pm 0.046$ | $-0.043\pm 0.078$ | $-0.041\pm 0.127$ | $-0.006\pm 0.200$ |
| 64–96 | $+0.026\pm 0.036$ | $+0.015\pm 0.016$ | $-0.012\pm 0.011$ | $-0.022\pm 0.025$ | $-0.023\pm 0.050$ | $+0.004\pm 0.091$ | $+0.090\pm 0.159$ | $+0.276\pm 0.269$ |
| 96–128 | $-0.141\pm 0.078$ | $-0.072\pm 0.034$ | $+0.070\pm 0.026$ | $+0.165\pm 0.062$ | $+0.288\pm 0.121$ | $+0.426\pm 0.217$ | $+0.553\pm 0.366$ | $+0.619\pm 0.592$ |
| 128–192 | $+0.217\pm 0.096$ | $+0.067\pm 0.041$ | $-0.045\pm 0.028$ | $-0.131\pm 0.070$ | $-0.283\pm 0.148$ | $-0.474\pm 0.289$ | $-0.601\pm 0.511$ | $-0.533\pm 0.834$ |
| 192–256 | $-0.317\pm 0.199$ | $-0.103\pm 0.084$ | $+0.004\pm 0.064$ | $+0.017\pm 0.152$ | $+0.119\pm 0.300$ | $+0.323\pm 0.557$ | $+0.562\pm 0.946$ | $+0.765\pm 1.487$ |

*(Note: 96–128 and 128–192 fluctuate oppositely with zero net trend because $\overline{\rho}_c L^2$ at $L=128$ dipped to $0.837\pm 0.036$ and rebounded to $1.040\pm 0.094$ at $L=192$.)*

### B. Higher positive moments $q \in [0.75, 1.50]$ — Unresolved (NOT claimed as conformal violation)

| $q$ | $\Delta_q^{\mathrm{edge}}$ | $\Delta_q^{\pi/2}$ | $f_c$ | $N_{\min}(256)$ | $\delta_q^Z$ (lin, $L\ge 24$) | $\delta_q^Z$ ($y=1.0$) | $\delta_q^Z$ ($L\le 96$) | Mirlin $\Delta_q^{\pi/2}-\Delta_{1-q}^{\pi/2}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.75$ | $+0.0767\pm 0.0022$ | $+0.1615\pm 0.0052$ | $-0.42$ | $10$ | $+0.0080\pm 0.0076$ | $+0.0040\pm 0.0319$ | $+0.0041\pm 0.0087$ | $-0.0093\pm 0.0044$ (vs $0.25$) |
| $1.00$ | $+0.0023\pm 0.0038$ | $+0.0359\pm 0.0092$ | $-0.69$ | $46$ | $+0.0302\pm 0.0132$ | $+0.0342\pm 0.0557$ | $+0.0247\pm 0.0149$ | — |
| $1.25$ | $-0.1192\pm 0.0064$ | $-0.1619\pm 0.0151$ | $-0.99$ | $240$ | $+0.0772\pm 0.0218$ | $+0.1062\pm 0.0913$ | $+0.0688\pm 0.0244$ | $-0.0975\pm 0.0153$ (vs $-0.25$); $-0.0815\pm 0.0139$ ($-0.20$ vs $1.20$) |
| $1.50$ | $-0.2842\pm 0.0105$ | $-0.4188\pm 0.0233$ | $-1.26$ | $1{,}054$ | $+0.1579\pm 0.0343$ | $+0.2392\pm 0.1425$ | $+0.1438\pm 0.0386$ | $-0.2117\pm 0.0235$ (vs $-0.5$) |

**Why these apparent positive deviations cannot be attributed to conformal-map breakdown:**
1. At $q = 1.00$, exact normalization/non-critical LDOS requires $\Delta_1^{\pi/2} = 0$, yet `corn_w4` yields $+0.0359\pm 0.0092$ ($+0.0318\pm 0.0101$ even on $L\le 96$), while `edge_h1` is clean ($+0.0023\pm 0.0038$) and `bulk` shows a small opposite drift ($\Delta_1^{\mathrm{b}} = -0.0108\pm 0.0025$, consistent with an $O(1/L)$ boundary-depletion probability-weight shift into the bulk).
2. The saddle-point fractal dimension falls below $-0.4$ at $q \ge 0.75$ (requiring $N_{\mathrm{samp}} \gg L^{-f_c}$ just to visit the dominating rarity once; at $q=1.50, L=256$, $N_{\min}(256) = 1{,}054 > N_{\mathrm{samp}} = 700$, reflected directly by `maxFc = 0.14–0.18`). Undersampling systematically suppresses $\overline{\rho^q}$, biasing $\Delta_q^{\pi/2}$ upward.
3. Exact Mirlin symmetry $\Delta_q^{\pi/2} = \Delta_{1-q}^{\pi/2}$ breaks down by comparable amounts at the exact same $q$ (`0.1 vs 0.9: -0.0220±0.0072`, `-0.5 vs 1.5: -0.2117±0.0235`), whereas `edge_h1` satisfies Mirlin symmetry within $q \in [0.1, 0.9]$ (`0.1 vs 0.9: -0.0010±0.0029`, `0.25 vs 0.75: -0.0002±0.0018`). Thus the apparent deviations at $q \ge 0.75$ are confounded by finite-size LDOS crossover and heavy-tail undersampling.

---

## 6. Open Questions and Limitations

- Resolving $q \in [0.75, q_{\pi/2})$ ($q_{\pi/2} \approx 1.68$) requires $N_{\mathrm{samp}} \gtrsim 10^5\text{--}10^6$ at $L = 128\text{--}256$ (to eliminate saddle-point bias and resolve the $\Delta_1^{\pi/2} = +0.036$ finite-size drift in $\overline{\rho}_c L^2$).
- Including irrelevant corrections $L^{-|y|}$ widens error bars on $\delta_q^\infty$ by $\sim 4\times$ at $y=1.0$ (e.g., $q=0.50$: $-0.0026 \pm 0.0167$), so a sub-percent *non-zero* violation smaller than $\sim 1\%$–$2\%$ (linear) or $\sim 8\%$ ($y=1.0$) cannot be excluded.
- Other wedge angles ($\theta = \pi/4, 3\pi/4, 3\pi/2$), the Ando model, and the $\mathbb{Z}_2$ network model with helical edge $\nu = \mathbb{Z}_2$ (where $\alpha_0^{(1,\mathbb{Z}_2)} - 2 \approx 0.091$ extends $q_{\pi/2}$ to $\approx 6$) were not simulated here.

---

## 7. Reproduction Commands

```bash
cd submission/PC-002498
g++ -O3 -march=native -Wall -Wextra nd_su2.cpp -o nd_su2 -lopenblas -llapack -lm
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./nd_su2 verify 0.02
# Example single shard (all pilot/prod seeds listed in data/pilot/*.dat and data/prod/*.dat headers):
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./nd_su2 run 64 0 5.952 1.0 10000 50 20000000064 data/prod/sq_L64_s1.dat 16 0.02
python3 analyze_final.py "data/pilot/sq_L*.dat" "data/prod/sq_L*.dat" --cyl "data/pilot/cyl_L*.dat" --json data/summary_final.json
```

All raw block-averaged shard files (`data/pilot/*.dat`, `data/prod/*.dat`), `data/summary_final.txt`, and `data/summary_final.json` are archived in `submission/PC-002498/`.
