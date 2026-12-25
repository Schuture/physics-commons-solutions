# PC-005006: Dispersive $S$-Matrix Positivity Bounds on Goldstone EFTs in the Weak Lorentz-Breaking Limit

**Verdict: `partial`** (all weak-density $\mathcal{O}(\lambda^2 \mu^2 / M^2)$ analytical, optical-theorem, IR-EFT, finite-radius dispersive arc, instability-suppression, and model-independence results are derived and verified; full off-shell 1-loop real parts at $\mathcal{O}(\lambda^2\mu^2)$, the 1-loop radial-pole mass/residue shifts $\delta s_{1,2}^{(2)}, \delta R_{1,2}^{(2)}$, nonperturbative unstable-particle analyticity, and arbitrary-$\mu$ / $t \neq 0$ bounds remain open).

## Exact Reproduction Command

Run from the workspace root `` (single CPU core, `<2 GB` RAM, total runtime ~4.5 min):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash -c '
  python3 -u submission/PC-005006/01_tree_and_feynman_rules.py &&
  python3 -u submission/PC-005006/02_oneloop_mu0_full.py &&
  python3 -u submission/PC-005006/03_oneloop_mu2_dispersion.py &&
  python3 -u submission/PC-005006/04_dispersion_eft_and_models.py &&
  python3 -u submission/PC-005006/05_poles_and_instability.py
'
```

Outputs generated:
- [data_01_tree_and_models.json](file://data_01_tree_and_models.json) (~61 s)
- [data_02_oneloop_mu0.json](file://data_02_oneloop_mu0.json) (~8 s)
- [data_03_oneloop_mu2_dispersion.json](file://data_03_oneloop_mu2_dispersion.json) (~76 s)
- [data_04_eft_arcs_models.json](file://data_04_eft_arcs_models.json) (~118 s)
- [data_05_poles_and_instability.json](file://data_05_poles_and_instability.json) (~0.5 s)

*(Note: [03_oneloop_mu2_full.py](file://03_oneloop_mu2_full.py) is an archived diagnostic implementing naive $\mu^2$-expansion of Feynman propagators at fixed $m_{\mathrm{ir}}^2 > 0$. It is **not** part of the reproduction command and its superseded JSON was removed; the exact algebraic reason for its $1/m_{\mathrm{ir}}^2$ breakdown is verified in `05_poles_and_instability.py` and explained in §3.2.)*

---

## 1. Model, Conventions, and Summary of Main Findings

We study the $U(1)$ complex scalar superfluid UV completion of `arXiv:2312.08440` Eq. (1):
$$S = \int d^4x \left[ |(\partial_\alpha + i\xi_\alpha)\Phi|^2 + M^2|\Phi|^2 - \lambda|\Phi|^4 \right], \qquad \xi_\alpha = (\mu, \mathbf{0}),$$
in mostly-minus signature $(+,-,-,-)$ (matching `2312.08440` Eqs. (20)–(77) and `2312.08441` App. B–C), with $v^2 = (M^2+\mu^2)/\lambda$, $m_\mu^2 = 2(M^2+\mu^2)$, $\Delta^2 = 2M^2 + 6\mu^2$, sound speed $c_s^2 = (M^2+\mu^2)/(M^2+3\mu^2)$, dimensionless density parameter $z \equiv \mu^2/M^2$, and forward Mandelstam-like variable $s \equiv 4\omega^2$ (evaluated at $t=0$). We denote the low-energy forward moments by $a_n = \mathcal{M}^{(n)}(0)/n! = b_{0,n} + b_{1,n}\frac{\mu^2}{M^2} + \mathcal{O}(\mu^4/M^4)$.

**Five main results:**

1. **Exact tree-level reproduction of `2312.08440` Eqs. (28)–(31), (76)–(78), (84)** (§2): Our lab-frame Feynman rules match `2312.08440` Eqs. (28)–(31) and (76)–(78), (84) exactly (`eigenvector_residual_Zpaper = 5.63e-41`, `norm_ratio_resmat_over_Apaper2 = 1.0`, `rad_k_vs_Eq30_denom = 0.0`, `eq76_residual = "0"`, `M_feyn - M_paper = 5.808e-17`; Eqs. (28)–(29) in $\mathbf{k}^2$ match to `4.30e-42` / `1.49e-40`).
2. **Exact instability suppression & outer-arc control** (§2.2, §5): At fixed $E \ll E_\star \sim M^2/\mu$, $\Gamma(E)/E \simeq \frac{3\lambda}{20\pi}\frac{\mu^6 E^4}{M^{10}} + \mathcal{O}(\mu^8)$ (ratio to `2312.08440` Eq. (54) = `0.999948` at $\mu = 0.003, E = M = 1$). Thus at $\mathcal{O}(\lambda^2\mu^2/M^2)$ external phonons are strictly stable ($\mathrm{Im}\,\Sigma_{--} = 0$) at all fixed $s \ll |s_\star| = (M^2+\mu^2)^2/\mu^2$ — zero pinch artifacts. Peak instability $\Gamma/E \sim \lambda\mu^2/M^2$ occurs at $E_{\mathrm{peak}} = 1.5 E_\star$ (`gamma_peak_over_gamma_star = 1.4567`), yielding outer-arc contributions bounded by $\mathcal{O}\big(\lambda(\mu^2/M^2)^n\big) \ll \lambda\mu^2/M^2$ for $n \ge 2$.
3. **Exact regulator-free $\mathcal{O}(\lambda^2\mu^2/M^2)$ discontinuities across all 3 thresholds & breakdown of crossed ($u$-channel) $-+$ positivity** (§3):
   - Naive Taylor expansion of Feynman propagators in $\mu^2$ at fixed $m_{\mathrm{ir}}^2 > 0$ fails right on the on-shell phonon pole ($\frac{4\mu^2(\ell_0+2w)^2}{d_0(k_2)d_1(k_2)}\big|_{\mathcal{O}(\mu^0)} = 1$). We bypass this completely with the exact finite-$\mu$ $s$-channel optical theorem and Lorentz-continued complex-momentum $u$-channel Cutkosky integral (`m_ir = 0` identically, agreeing with $\mu=0$ exact 1-loop amplitudes to `6.8e-16`–`4.5e-9` across $s \in [0.15, 25.0]$).
   - **Exact all-orders threshold positions**: $s_{--} = 0$, $s_{-+} = s_1 = 2M^2 + 6\mu^2$, $s_{++} = 4s_1 = 8M^2 + 24\mu^2$; $u_{--} = 0$, $u_{-+} = u_2 = -s_2 = 2M^2 - 2\mu^2 + \mathcal{O}(\mu^4)$, and $u_{++} = 8(M^2 - \mu^2)$ (exact to all orders for $\mu < M/\sqrt{3}$, verified `det K = 0`).
   - **Crossed ($u$-channel) $-+$ positivity violation at $\mathcal{O}(\lambda^2\mu^2)$**: Under crossing $s \to -u$ ($p_0 \to i w$), $R_{01}(p) = 2i\mu p_0 / \mathrm{ddet}$ becomes **real**, breaking $Z(-p) = Z(p)^*$. Exact residue factorization $R(q) = Z(q)Z(-q)^T$ forces the Cutkosky integrand to be $\mathcal{M}_L(p_1,p_2,q_1,q_2)\,\mathcal{M}_R(-q_1,-q_2,-p_1,-p_2)$, giving $+|\mathcal{M}_L|^2 \ge 0$ in the $\mathbb{Z}_2$-even $--$ and $++$ channels, but **$-|\mathcal{M}_L|^2 \le 0$ in the $\mathbb{Z}_2$-odd $-+$ channel** (so $\mathrm{Im}\,\mathcal{M}_1(-u+i0, 0)|_{-+} > 0$, same sign as $s$-channel, violating naive positivity of the crossed $-+$ discontinuity and adding constructively to **odd** $n$!).
4. **Exact $P(X)$ EFT discontinuities (both channels), $\mathcal{L}_{\mathrm{eff}}^{(2)}$ matching with LSZ factor, & IR-safe finite-radius dispersive arcs** (§4):
   $$\frac{\mathrm{Im}\,\mathcal{M}_1^{P(X)}(+s+i0,0)}{s^4} = \frac{\lambda^2}{\pi M^8}\!\left(\frac{7}{320} - \frac{107}{320}z + \frac{1921}{640}z^2 + \mathcal{O}(z^3)\right),$$
   $$\frac{-\mathrm{Im}\,\mathcal{M}_1^{P(X)}(-s+i0,0)}{s^4} = \frac{\lambda^2}{\pi M^8}\!\left(\frac{7}{320} - \frac{59}{320}z + \frac{149}{128}z^2 + \mathcal{O}(z^3)\right).$$
   The exact $s$/$u$ asymmetry ($c_{1,s} - c_{1,u} = -3/20$) makes the $\mathcal{O}(\lambda^2\mu^2)$ $n=4$ arc IR-log slope **flip sign** to $+\frac{83}{160}\frac{\lambda^2\mu^2}{\pi^2 M^{10}}$ (vs $-\frac{7}{160}\frac{\lambda^2}{\pi^2 M^8}$ at $\mu=0$) and introduces an odd $n=5$ IR power term $-\frac{3}{20}\frac{\lambda^2\mu^2}{\pi^2 M^{10} s_0}$ (strictly negative, same sign as tree). Pure-continuum arcs $\Delta b_{1,n}^{\mathrm{cut}}(s_0, 1.5M^2)$ are strictly negative for all $n=2..6$; at $\lambda=0.1, s_0=0.1M^2$, the $n=6$ IR cut reaches **+38.74%** of the tree $\mathcal{O}(\mu^2)$ coefficient (`-2.905e-2` vs `-7.500e-2`).
5. **Model-independence test answering `2312.08440`'s open question on generality in the negative** (§6):
   - For **all** single-scalar potentials $V(|\Phi|^2)$, $\frac{ds_1}{d\mu^2} + \frac{ds_2}{d\mu^2} = +8$ identically; a neutral scalar $\chi$ ($Q=0$) gives $\frac{ds_1}{d\mu^2}=0, \frac{ds_2}{d\mu^2}=+4m_\chi^2/m_0^2 > 0$.
   - `2312.08440` states Eq. (103) only for its single-scalar quartic model and explicitly notes after Eq. (115) (§5.2) that generality of the sign is open. We answer that open question in the negative with an explicit **renormalizable, globally bounded-below, unitary, microcausal ($c_s^2 < 1$), $U(1)$-SSB two-scalar theory** containing a light charge-2 scalar $\Psi$ ($-\kappa(\Phi^2\Psi^*+\mathrm{h.c.})$, $m_\Psi < m_\rho$), which flips **all** $b_{1,n} > 0$ for $n = 2,\dots,15$ (both even and odd!).

---

## 2. Tree-Level Feynman Rules and External-Leg Instability

From [01_tree_and_feynman_rules.py](file://01_tree_and_feynman_rules.py) and [data_01_tree_and_models.json](file://data_01_tree_and_models.json):

### 2.1 Verification of `2312.08440` Eqs. (28)–(31), (76)–(78), (84)

| Check | Result |
|---|---|
| `M_feyn` vs `M_paper` (`Eq. 76`) | `0.027516333931081685` vs `0.027516333931081743` (`diff = 5.808e-17`, ratio `0.9999999999999979`) |
| `eq76_residual` (symbolic) | `"0"` |
| `A_true_vs_A_k`, `B_true_vs_B_k` (`Eqs. 28–29` in $\mathbf{k}^2$) | `4.30e-42`, `1.49e-40` |
| `eigenvector_residual_Zpaper` (`Eqs. 30–31`, $\mp(1-c_s^2) = +(1-c_s^2)$ on `(-)` branch) | `5.63e-41` |
| `norm_ratio_resmat_over_Apaper2` (`Eqs. 30–31`) | `1.0` |
| `rad_k_vs_Eq30_denom` (`Eq. 30`) | `0.0` |
| `low_s_coeff_s0_z`, `s1_z` | `"0"`, `"0"` (exact Adler zero) |
| `low_s_coeff_s2_z` (`Eq. 78`) | $\lambda(9z^3+9z^2+6z+2)/[2(z+1)^2(3z+1)^3]$ |
| `low_s_coeff_s3_z` (`Eq. 84`) | $-\lambda z(63z^4+126z^3+117z^2+58z+12)/[4(z+1)^4(3z+1)^4]$ |
| `eq77_series` ($\mathcal{O}(\lambda\mu^2)$, $x=s/M^2$) | $-\lambda\big(8x^2 + 3x^3 + \frac{5}{2}x^4 + \frac{5}{4}x^5 + \frac{3}{4}x^6 + \frac{7}{16}x^7 + \frac{7}{32}x^8\big)$ |

*(All displayed formulas in `2312.08440` Eqs. (28)–(31) are exact; on the minus branch, `\mp(1-c_s^2)` evaluates to `+(1-c_s^2)`.)*

Verified independently via Cauchy contour integration of the exact lab-frame tree amplitude at $r = 0.25$ in [data_05_poles_and_instability.json](file://data_05_poles_and_instability.json): $b_{0,n}/\lambda = (1, 0, \frac{1}{4}, 0, \frac{1}{16}, 0)$ and $b_{1,n}/\lambda = (-8, -3, -\frac{5}{2}, -\frac{5}{4}, -\frac{3}{4}, -\frac{7}{16})$ for $n=2..7$ (Richardson error `2.0e-10`–`1.4e-9`).

### 2.2 Phonon $1\to 2$ Decay Width $\gamma(E) = \Gamma(E)/E$

At fixed $E = M = 1$ (`data_01_tree_and_models.json`), $\gamma(E)/\lambda$ scales strictly as $\frac{3}{20\pi}\frac{\mu^6 E^4}{M^{10}}$, confirming `2312.08440` Eq. (54) (note: this differs in $(\lambda, \mu)$ scaling from the heuristic estimate right after `2312.08441` Eq. (81), which prints $\frac{\Gamma}{\omega}(\omega\ll M) \sim (1-c_s^{-2})^2(\omega/M)^4\frac{\mu^4\lambda^2}{M^4} \sim \lambda(\omega/M)^4(\lambda\mu^4/M^4)^3$, and from the looser $\lambda(\omega/M)^4(\mu/M)^4$ paraphrase in `problems.json`):

| $\mu/M$ | $\gamma/(\lambda\mu^6)$ | `ratio_to_eq54` |
|---|---|---|
| `0.3` | `0.0170465` | `0.690865` |
| `0.1` | `0.0417446` | `0.946324` |
| `0.03` | `0.0471601` | `0.994848` |
| `0.01` | `0.0476808` | `0.999424` |
| `0.003` | `0.0477406` | `0.999948` |

At $\mu = 0.03$, $E_\star = 33.3783$, the peak occurs at $E_{\mathrm{peak}} = 50.0675 = 1.5 E_\star$ with $\gamma_{\mathrm{peak}}/\gamma_\star = 1.45669$ (matching Eq. (58)).

---

## 3. One-Loop Amplitude: Exact $\mu=0$ Baseline and Regulator-Free $\mathcal{O}(\lambda^2\mu^2)$ Discontinuities

### 3.1 Exact $\mu=0$ 1-Loop Forward Amplitude

In [02_oneloop_mu0_full.py](file://02_oneloop_mu0_full.py) ([data_02_oneloop_mu0.json](file://data_02_oneloop_mu0.json)), with $\lambda = 0.1, M = 1$ ($m_\rho^2 = 2$):
- All four $C_0(0,0,s)$ closed forms (`mmm`, `mm0`, `m0m`, `0m0`) match 1D quadrature to `8.46e-35` (`mmm_Eucl`), `4.25e-62` (`mmm_Cplx`), and `7.50e-24`–`3.29e-23` (IR-regulated massless cases).
- UV $1/\epsilon$ pole cancellation across all 8 points ($s = -1.3, 0.15, 0.7, 1.5, 3.1, 5.5, 10.5, 25.0$): `uv_residual` $= 3.04\times 10^{-64}$ to $2.73\times 10^{-63}$.
- Goldstone theorem residual: `3.04e-64` at every point.
- Optical theorem match across all 7 positive-$s$ points (including $s > 4m_\rho^2 = 8$): `Im_diff_rel` $= 8.67\times 10^{-18}$ (`s=0.7`) to $8.04\times 10^{-17}$ (`s=0.15`); above two-radial threshold: `6.25e-17` (`s=10.5`), `1.03e-17` (`s=25.0`).
- Exact Adler zero and IR log scaling: `ReM1/s^2` $= -6.543652\times 10^{-4}$ (`s=1e-2`) $\to -6.543660\times 10^{-4}$ (`s=1e-4`), and `ImM1/s^4` $= 6.9832\times 10^{-5} \to 6.9632\times 10^{-5}$, converging to $\frac{7\lambda^2}{320\pi M^8} = 6.963029\times 10^{-5}$.

### 3.2 Exact Breakdown of Naive Propagator Expansion & $\Sigma_{01}^{(1)}$ IR Log

Two subtleties arise if one attempts a direct Feynman-diagram Taylor expansion in $\mu^2$ at fixed regulator $m_{\mathrm{ir}}^2 > 0$ (archived diagnostic [03_oneloop_mu2_full.py](file://03_oneloop_mu2_full.py)):
1. **On-shell pole expansion breakdown**: At loop momentum $\ell = -k_1$ (where $\ell+Q = k_2$, $Q=(2w,\mathbf{0})$, $k_2^2 = -\mu^2 s / m^2 + \mathcal{O}(\mu^4)$, $(\ell_0+2w)^2 = s/4$), the exact propagator expansion parameter equals
   $$\left.\frac{4\mu^2(\ell_0+2w)^2}{d_0(k_2)\,d_1(k_2)}\right|_{\mathcal{O}(\mu^0)} = \frac{4\mu^2(s/4)}{(-m^2)(-\mu^2 s/m^2)} = 1$$
   (verified symbolically in `data_05_poles_and_instability.json`). Expanding $D^{00}(\ell+Q)$ in $\mu^2$ before removing $m_{\mathrm{ir}}^2$ diverges right on the on-shell phonon pole, creating spurious $1/m_{\mathrm{ir}}^2$ terms.
2. **IR log in $\Sigma_{01}^{(1)}(w,0)$**: The naive $U(1)$ Ward check $\partial_w\Sigma_{01}\big|_0 = -2i\mu\partial_{p^2}\Sigma_{11}\big|_0$ is shifted by a two-phonon IR log, $\Sigma_{01}^{(1)}(w,0)/(\mu w) = -\frac{i\lambda}{8\pi^2}[\ln(-w^2/m^2)+1] + \mathcal{O}(w^2)$. Note that `verify_sigma01_ir_log()` in `05_poles_and_instability.py` verifies the Cutkosky real part $+\frac{\lambda}{8\pi} = 0.003978873577$ as an algebraic identity (`diff = 0.0`) rather than via an independent numerical cut integral (the accompanying imaginary log term was observed in archived diagnostic `03_oneloop_mu2_full.py`).

### 3.3 Exact Regulator-Free $s$- and $u$-Channel Discontinuities at $\mathcal{O}(\lambda^2\mu^2)$

By evaluating every internal line on its **exact finite-$\mu$ mass shell** with $m_{\mathrm{ir}} = 0$ identically ([03_oneloop_mu2_dispersion.py](file://03_oneloop_mu2_dispersion.py), [data_03_oneloop_mu2_dispersion.json](file://data_03_oneloop_mu2_dispersion.json)), we extract both $\mathrm{Im}\,\mathcal{M}_1(+s+i0, 0)$ ($s$-channel) and $-\mathrm{Im}\,\mathcal{M}_1(-u+i0, 0)$ ($u$-channel) via Richardson extrapolation in $\mu = 5\times 10^{-4}, 10^{-3}$ ($\lambda = 0.1, M = 1$).

**Crucial crossing subtlety in the $u$-channel $-+$ discontinuity:** At $s = -u < 0$, $p_1 = (i w, 0, i K)$, $p_2 = (-i w, 0, i K)$ with $w = \sqrt{u}/2$ and $K^2 = -k_-^2(iw) > 0$. The exact propagator residue factorizes as $R(q) = Z(q)Z(-q)^T$ (checked to $\sim 10^{-36}$). Because $R_{01}(q) = 2i\mu q_0/\mathrm{ddet}$ is **real** when $q_0 = iw_1$, we have $Z(-q) \neq Z(q)^*$, so the true Cutkosky integrand is $\mathrm{Re}[\mathcal{M}_L(p_1,p_2,q_1,q_2)\,\mathcal{M}_R(-q_1,-q_2,-p_1,-p_2)]$, not $|\mathcal{M}_L|^2$:
- In the $\mathbb{Z}_2$-even $--$ and $++$ channels, $\mathcal{M}_R = +\mathcal{M}_L \implies \mathcal{M}_L\mathcal{M}_R = +|\mathcal{M}_L|^2 \ge 0$.
- In the $\mathbb{Z}_2$-odd $-+$ channel (which vanishes at $\mu=0$ and starts at $\mathcal{O}(\mu^2)$), $\mathcal{M}_R = -\mathcal{M}_L \implies \mathcal{M}_L\mathcal{M}_R = -|\mathcal{M}_L|^2 \le 0$. Thus $-\mathrm{Im}\,\mathcal{M}_1(-u+i0,0)\big|_{-+} < 0$, i.e., **$\mathrm{Im}\,\mathcal{M}_1(-u+i0,0)\big|_{-+} > 0$** (same sign as the $s$-channel $-+$ cut), violating naive positivity of the crossed $-+$ discontinuity and contributing constructively to odd dispersive moments! *(This matches the direct Feynman-parameter sign of the external mixing term $Z_0(p_1)Z_0(-p_1)\,I_{00,11}(P) = (+\mu^2 s/m^4)\,I_{00,11}(P)$, which flips sign between $s > 0$ and $s = -u < 0$.)*

Full UV scan ($\lambda = 0.1, M = 1$, columns show total $\mathcal{O}(\mu^2)$ coefficient and $[--, -+, ++]$ breakdown):

| $x=s,u$ | `s0_err` / `u0_err` vs `02` | $\mathrm{Im}_2\,\mathcal{M}_s$ ($[--,\,-+,\,++]$) | $-\mathrm{Im}_2\,\mathcal{M}_u$ ($[--,\,-+,\,++]$) |
|---|---|---|---|
| `0.15` | `2.1e-15` / `2.1e-15` | `-5.981568e-07` (`[-5.98e-7, 0, 0]`) | `-2.901261e-07` (`[-2.90e-7, 0, 0]`) |
| `0.70` | `1.3e-15` / `1.3e-15` | `-5.097770e-04` (`[-5.10e-4, 0, 0]`) | `-1.417967e-04` (`[-1.42e-4, 0, 0]`) |
| `1.30` | `6.8e-16` / `6.8e-16` | `-2.242010e-02` (`[-2.24e-2, 0, 0]`) | `-1.381794e-03` (`[-1.38e-3, 0, 0]`) |
| `3.50` | `7.0e-16` / `7.0e-16` | `-1.049385e-02` (`[-0.026269, +0.015775, 0]`) | `-2.960612e-02` (`[-0.029577, -2.96e-5, 0]`) |
| `5.50` | `1.3e-15` / `1.3e-15` | `-1.278658e-02` (`[-0.035963, +0.023176, 0]`) | `-1.159477e-02` (`[-0.010926, -6.69e-4, 0]`) |
| `10.50` | `1.1e-15` / `1.1e-15` | `-2.159840e-02` (`[-0.051104, +0.031743, -0.002238]`) | `-2.545081e-03` (`[+5.49e-4, -0.003480, +3.86e-4]`) |
| `25.00` | `4.5e-09` / `4.5e-09` | `-6.716896e-02` (`[-0.092312, +0.047400, -0.022257]`) | `+1.909486e-02` (`[+0.025017, -0.011203, +0.005281]`) |

Low-$s$ UV vs EFT verification (`s0 - u0` relative diff $= 8.1\times 10^{-62}$ to $2.5\times 10^{-61}$):
- `x=0.10`: `c1_s = -0.357709`, `c1_u = -0.181160`
- `x=0.05`: `c1_s = -0.345477`, `c1_u = -0.182599`
- `x=0.02`: `c1_s = -0.338687`, `c1_u = -0.183623`
- `x=0.01`: `c1_s = -0.336510` (EFT `-107/320 = -0.334375`), `c1_u = -0.183992` (EFT `-59/320 = -0.184375`).

High-$s$ scaling (`Im2/s`): `s = 10.5` (`-2.057e-3`, `-2.424e-4`), `25.0` (`-2.679e-3`, `+7.587e-4`), `50.0` (`-2.635e-3`, `+9.694e-4`), `100.0` (`-2.365e-3`, `+8.377e-4`), confirming UV convergence of all $n \ge 2$ dispersive integrals.

---

## 4. Low-Energy $P(X) + \mathcal{L}_{\mathrm{eff}}^{(2)}$ Matching and Finite-Radius Dispersive Arcs

### 4.1 Exact EFT Matching ([04_dispersion_eft_and_models.py](file://04_dispersion_eft_and_models.py), [data_04_eft_arcs_models.json](file://data_04_eft_arcs_models.json))

- $\mathcal{L}_{\mathrm{eff}}^{(0)} = \frac{1}{4\lambda}(X - M^2)^2$: `M_eff_fwd_minus_eq78 = "0"`, `L0_4_plus_1pr_minus_eq78 = "0"`.
- $\mathcal{L}_{\mathrm{eff}}^{(2)} = \frac{(\partial X)^2}{8\lambda(X + M^2)}$ including the exact LSZ factor $Z_\pi^2 = (1 + zs/4)^{-2} = 1 - zs/2$:
  - Forward ($\cos\theta = 1$): `L2_a = -lam*s^3*z/2`, `L2_b_plus_b2 = 0`, `L2_1pr = -2*lam*s^3*z`, `L2_lsz = -lam*s^3*z/2`, total `-3*lam*s^3*z`, **`residual = "0"`**.
  - Perpendicular ($\cos\theta = 0$): `no_lsz = -49*lam*s^3/16`, `lsz = -3*lam*s^3/8`, total `-55*lam*s^3/16`, **`residual = "0"`**.
- Exact all-orders $P(X)$ EFT discontinuities (`data_03_oneloop_mu2_dispersion.json`, `forward_eq78_checks = "all_zero"`):
  - $s$-channel: `Ms_z0 = (x^2+3)/4`, `Ms_z1 = -(x^2+15)/2`, giving
    $$\frac{M^2}{\lambda^2}\langle\mathcal{M}_s^2\rangle = \frac{81z^6+162z^5+135z^4+60z^3+60z^2+52z+14}{20(z+1)^4(3z+1)^6} \implies c_{0,s}=\frac{7}{320},\; c_{1,s}=-\frac{107}{320},\; c_{2,s}=\frac{1921}{640}.$$
  - $u$-channel: `Mu_z0 = (x^2+3)/4`, `Mu_z1 = -5x^2-3`, giving
    $$\frac{M^2}{\lambda^2}\langle\mathcal{M}_u^2\rangle = \frac{729z^6+2214z^5+2799z^4+1872z^3+708z^2+148z+14}{20(z+1)^4(3z+1)^6} \implies c_{0,u}=\frac{7}{320},\; c_{1,u}=-\frac{59}{320},\; c_{2,u}=\frac{149}{128}.$$
  - Consequent IR running of finite-$s_0$ arcs:
    - $\mu=0$, $n=4$ $\ln s_0$ slope: $-\frac{7}{160}\frac{\lambda^2}{\pi^2 M^8}$ (`-4.4328e-5` vs observed `-4.7017e-5` on `[0.1, 0.25]`, `6.07%` err).
    - $\mathcal{O}(\mu^2)$, $n=4$ $\ln s_0$ slope: $-(c_{1,s}+c_{1,u})\frac{\lambda^2}{\pi^2 M^{10}} = +\frac{83}{160}\frac{\lambda^2}{\pi^2 M^{10}}$ (**sign flip** vs $\mu=0$!).
    - $\mathcal{O}(\mu^2)$, $n=5$ $1/s_0$ coeff: $(c_{1,s}-c_{1,u})\frac{\lambda^2}{\pi^2 M^{10}} = -\frac{3}{20}\frac{\lambda^2}{\pi^2 M^{10}}$ (strictly negative; $n=3$ arc is IR-finite at 1 loop).

### 4.2 $\mu = 0$ Annulus Validation & $\mathcal{O}(\lambda^2\mu^2)$ Pure-Continuum Arcs

At $\mu = 0$ (`data_04_eft_arcs_models.json`), the upper-semicircle Gauss-Legendre arc check over `[0.5, 1.0]` matches the dispersion integral to `1.97e-8` (`a2`), `2.96e-9` (`a4`), and `3.79e-10` (`a6`), with odd arcs `a3, a5 ~ 1e-21`–`1e-17` and outer $R=30$ tail `a2 = 1.345e-6`, `a4 = 7.20e-10`, `a6 = 5.25e-13`.

At $\mathcal{O}(\lambda^2\mu^2)$ (`data_03_oneloop_mu2_dispersion.json`, $\lambda = 0.1, M = 1$), pure-continuum dispersive arcs $\Delta b_{1,n}^{\mathrm{cut}}(s_0, 1.5M^2) = \frac{1}{\pi}\int_{s_0}^{1.5}\frac{ds}{s^{n+1}}[\mathrm{Im}_2\mathcal{M}_s(s) + (-1)^n(-\mathrm{Im}_2\mathcal{M}_u(s))]$ exclude both radial poles ($s_1 > 2, u_2 \approx 2$):

| $s_0$ | `db1_n2` | `db1_n3` | `db1_n4` | `db1_n5` | `db1_n6` |
|---|---|---|---|---|---|
| `0.05` | `-2.171054e-03` | `-1.578484e-03` | `-2.985937e-03` | `-4.614710e-03` | `-1.098420e-01` |
| `0.10` | `-2.169025e-03` | `-1.569890e-03` | `-2.611798e-03` | `-2.911599e-03` | `-2.905470e-02` |
| `0.25` | `-2.154085e-03` | `-1.539602e-03` | `-2.096016e-03` | `-1.742236e-03` | `-5.655886e-03` |
| `0.50` | `-2.093338e-03` | `-1.469858e-03` | `-1.655885e-03` | `-1.209537e-03` | `-1.919618e-03` |
| `1.00` | `-1.724229e-03` | `-1.184406e-03` | `-1.020304e-03` | `-7.008658e-04` | `-6.363413e-04` |

- **IR scaling checks (`s0 = 0.05` vs `0.10`)**:
  - `n=4` $\ln s_0$ slope: `+5.3977e-4` vs EFT `+5.2560e-4` (`2.69%` err).
  - `n=5` $1/s_0$ coeff: `-1.7031e-4` vs EFT `-1.5198e-4` (`12.1%` err from subleading $\ln s_0$).
- **Finite-$\mu$ (non-expanded) convergence at $s_0 = 0.1, s_{\mathrm{hi}} = 1.5$**: ratios $(a_n^{\mathrm{cut}}(\mu) - a_n^{\mathrm{cut}}(0))/(\mu^2 \Delta b_{1,n}^{\mathrm{cut}})$ approach `1.000` quadratically:
  - $\mu = 0.01$: `n2=0.99836`, `n3=0.99818`, `n4=0.99875`, `n5=0.99852`, `n6=0.99914`
  - $\mu = 0.03$: `n2=0.98538`, `n3=0.98381`, `n4=0.98890`, `n5=0.98677`, `n6=0.99230`
  - $\mu = 0.10$: `n2=0.85637`, `n3=0.84053`, `n4=0.88839`, `n5=0.86591`, `n6=0.91973`
  - $\mu = 0.20$: `n2=0.58826`, `n3=0.54070`, `n4=0.66123`, `n5=0.58702`, `n6=0.73450`
- **High-$s$ tail `[2.5, 40.0]` & tree comparison** (`data_05_poles_and_instability.json`, $\lambda = 0.1, s_0 = 0.1$):
  - `n=2`: tree `-0.8000`, cut `[0.1..1.5]` `-2.169e-3` (`+0.27%`), cut `[2.5..40]` `-9.893e-4` (`+0.12%`)
  - `n=3`: tree `-0.3000`, cut `[0.1..1.5]` `-1.570e-3` (`+0.52%`), cut `[2.5..40]` `+4.871e-4` (`-0.16%`)
  - `n=4`: tree `-0.2500`, cut `[0.1..1.5]` `-2.612e-3` (`+1.04%`), cut `[2.5..40]` `-9.087e-5` (`+0.04%`)
  - `n=5`: tree `-0.1250`, cut `[0.1..1.5]` `-2.912e-3` (`+2.33%`), cut `[2.5..40]` `+6.735e-5` (`-0.05%`)
  - `n=6`: tree `-0.0750`, cut `[0.1..1.5]` `-2.905e-2` (**`+38.74%`** — strong IR enhancement from $1/s_0^2$!), cut `[2.5..40]` `-1.026e-5` (`+0.01%`)

Notice the **opposite signs** of the high-$s$ tail for odd $n=3$ (`+4.871e-4`) and $n=5$ (`+6.735e-5`), driven by the exact $s$-channel $+(-+)$ and $u$-channel $-(-+)$ cuts adding constructively!

---

## 5. Radial-Mode Width, Exact Thresholds, and Outer-Arc Instability Bounds

From [05_poles_and_instability.py](file://05_poles_and_instability.py) ([data_05_poles_and_instability.json](file://data_05_poles_and_instability.json), $\lambda = 0.1, M = 1$):
- **Radial-mode decay width at rest** ($\rho \to \pi\pi$): $\Gamma_\rho(0) = \frac{\lambda m_0}{16\pi} = 0.002813488$ (`rel_err = 4.18e-36`, $\Gamma_\rho(0)/m_0 = 0.001989$), with $\mathcal{O}(\mu^2)$ shift $\frac{1}{\Gamma_0}\frac{d\Gamma_\rho}{d\mu^2} = -1.50000000004$ ($=-3/(2M^2)$). The $\mathcal{O}(\lambda^3)$ width shift of $a_2$ is `-1.979e-7`.
- **Exact finite-$\mu$ thresholds**:
  - $s_1 = s_{-+} = 2M^2 + 6\mu^2$, $s_{++} = 4s_1 = 8M^2 + 24\mu^2$.
  - $u_2 = u_{-+} = 2M^2 - 2\mu^2 + \mathcal{O}(\mu^4)$ (`1.999800, 1.998205, 1.980588, 1.928880` for $\mu = 0.01, 0.03, 0.1, 0.2$).
  - $u_{++} = 8(M^2 - \mu^2)$ **exact to all orders in $\mu$ for $\mu < M/\sqrt{3}$** (`det K = 0` at $u_{\mathrm{phys}} = 4m_\mu^2$, `(u_pp - 8M^2)/mu^2 = -8.0` identically across tested $\mu$; at $w = i\sqrt{2(M^2-\mu^2)}$, the dispersion discriminant equals $(M^2-3\mu^2)^2/(M^2+3\mu^2)^2$, changing branch sign at $\mu = M/\sqrt{3}$).
- **Outer-arc instability bounds** ($\int_{|s_\star|/2}^\infty \frac{ds}{\pi}\frac{s\gamma_{\mathrm{peak}}}{s^{n+1}}$ divided by $\lambda\mu^2$):
  - $\mu = 0.1$ ($|s_\star| = 102.01$): `4.34e-4` ($n=2$), `4.26e-6` ($n=3$), `5.56e-8` ($n=4$).
  - $\mu = 0.03$ ($|s_\star| = 1113.11$): `3.98e-5` ($n=2$), `3.57e-8` ($n=3$), `4.28e-11` ($n=4$).
  - $\mu = 0.01$ ($|s_\star| = 10002.0$): `4.43e-6` ($n=2$), `4.43e-10` ($n=3$), `5.90e-14` ($n=4$).
  - $\mu = 0.003$ ($|s_\star| = 111113.1$): `3.98e-7` ($n=2$), `3.59e-12` ($n=3$), `4.30e-17` ($n=4$).

---

## 6. Model-Independence Test (Addressing `2312.08440`'s Open Generality Question)

`arXiv:2312.08440` states Eq. (103) strictly for its single-scalar quartic model, and after Eq. (115) (§5.2) explicitly notes that it did not find a general physical proof of the sign of $ds_1/d\mu^2 + ds_2/d\mu^2$ beyond that model. From [data_01_tree_and_models.json](file://data_01_tree_and_models.json) and [data_04_eft_arcs_models.json](file://data_04_eft_arcs_models.json):

- **Class A — General single-scalar $V(|\Phi|^2)$**: $s_1 = m_0^2 + (\alpha+4)\mu^2$, $\frac{ds_1}{d\mu^2} = \alpha+4$, $\frac{ds_2}{d\mu^2} = 4-\alpha$, hence **$\frac{ds_1}{d\mu^2} + \frac{ds_2}{d\mu^2} = 8$ identically** (independent of $\alpha$).
- **Class B — Neutral scalar $\chi$ ($Q=0$)**: $\frac{ds_1}{d\mu^2} = 0$, $\frac{ds_2}{d\mu^2} = +4m_\chi^2/m_0^2 > 0$ (odd derivatives stay negative).
- **Class C — Charged scalar $\Psi$ ($Q=q$, interaction $-\kappa(\Phi^q\Psi^*+\mathrm{h.c.})$)**: Symbolic $\mathcal{O}(\kappa^2)$ doublet splitting gives
  $$b_{1,n}^{(s)} = g_\Psi^2 m_\Psi^{-2n-4} q^2 (n+1)(2n+3), \qquad b_{1,n}^{(u)} = (-1)^n g_\Psi^2 m_\Psi^{-2n-4} \frac{m_0^2(n+1)q^2 + 4m_\Psi^2 n}{m_0^2},$$
  so for odd $n=2k-1$: $b_{1,2k-1} = 4 g_\Psi^2 m_\Psi^{-4k-2}\frac{2k^2 m_0^2 q^2 - 2km_\Psi^2 + m_\Psi^2}{m_0^2} > 0$ at large $n$ (or for all $n$ when $m_\Psi < m_\rho$!).
- **Explicit renormalizable $Q=2$ model answering the open generality question in the negative (full 4-field model, Goldstone theorem verified `["0","0","0","0"]`)**:

| Case ($M=1, \lambda=\lambda_\Psi=0.1$) | $\lambda_{\mathrm{eff}} = \lambda - \kappa^2/m_\Psi^2$ | $c_s^2$ ($\mu=10^{-3}$) | Positive nonzero Hessian eigs | `b_1,2` | `b_1,3` | `b_1,5` | `b_1,15` | Signs $n=2..15$ |
|---|---|---|---|---|---|---|---|---|
| `baseline_kap0` ($m_\Psi=3, \kappa=0$) | `0.10000` | `0.99999800` | `2.000, 9.000, 9.000` | `-0.8000` | `-0.3000` | `-0.1250` | `-3.66e-4` | all `-1` |
| `charge2_heavy_mP3` ($m_\Psi=3, \kappa=0.4$) | `0.08222` | `0.99999763` | `1.888, 9.446, 9.587` | `-0.7314` | `-0.3406` | `-0.1603` | `-8.38e-4` | all `-1` |
| `charge2_light_mP0.9_kap0.05` | `0.09691` | `0.99999629` | `0.8262, 0.8915, 2.1039` | **`+0.9871`** | **`+2.396`** | **`+12.57`** | **`+720.3`** | **all `+1`** |
| `charge2_light_mP0.8_kap0.02` | `0.09938` | `0.99999742` | `0.6487, 0.6573, 2.0184` | **`+0.3698`** | **`+2.138`** | **`+17.04`** | **`+11705.2`** | **all `+1`** |

*(Strong mixing in `mP=1, kap=0.2` and `mP=0.8, kap=0.2` pushes the light eigenstate above $m_\rho$, restoring all `-1`. In the weakly mixed `mP0.8_kap0.02` point, exact $\sigma$–$\psi_1$ mixing and small doublet splitting $\Delta m^2 = 0.657349 - 0.648702 = 0.008647$ shift the full 4-field values (`b_1,2 = +0.3698`, `b_1,15 = +11705.2`) well above the unmixed naive $\mathcal{O}(\kappa^2)$ estimate (`0.4700 - 0.8000 = -0.3300` at $n=2$, `3200.9` at $n=15$). Both light cases remain globally bounded below with $\lambda_{\mathrm{eff}} > 0$, unitary, microcausal with $c_s^2 < 1$, and $U(1)$-SSB, showing that the negative-sign pattern of `2312.08440` Eqs. (103)/(115) does not generalize to all such UV completions.)*

---

## 7. Closest Prior Results and Literature Searches

- **Closest prior results**:
  - `arXiv:2312.08440` (Hui, Kourkoulou, Nicolis, Podo, Zhou, *JHEP* 04 (2024) 145): full tree-level 2-to-2 amplitude, $s_1, s_2, s_\star$, Eq. (114)–(115); leaves 1-loop amplitudes, instability treatment, and universality of odd-derivative signs open.
  - `arXiv:2312.08441` (Creminelli, Delladio, Janssen, Longo, Senatore, *JHEP* 06 (2024) 201): tree-level LSZ non-analyticity and heuristic estimate after Eq. (81), $\Gamma/\omega(\omega\ll M) \sim (1-c_s^{-2})^2(\omega/M)^4\mu^4\lambda^2/M^4 \sim \lambda(\omega/M)^4(\lambda\mu^4/M^4)^3$ (different $(\lambda,\mu)$ scaling than exact `2312.08440` Eq. (54)).
  - `arXiv:2502.04215` (Hui, Nicolis, Podo, Zhou, *JHEP* 2025): microcausality in $(t,\vec{k})$ space and 1-loop 2-pt retarded correlator in $P(X)$ EFT (not 4-pt scattering).
  - `arXiv:2512.10843` (Creminelli, Longo, Salehian, Dec 2025): 2-pt retarded Green's function analyticity/positivity without Lorentz.
  - `arXiv:2611.17407` & `arXiv:2611.38176` (Nov 2026): microcausality bounds on tree-level non-dissipative dispersion laws $\omega(k)$.
- **Searches performed**: INSPIRE-HEP `refersto:recid:` citation audits through Dec 2026 for `2312.08440` (`recid=2737273`, 35 cites) and `2312.08441` (`recid=2737277`, 34 cites), plus arXiv keyword searches (`superfluid` + `one-loop`/`1-loop` + `amplitude`/`S-matrix`/`phonon`). Caveat: two non-arXiv PhD theses (`Zhou, Shengjia`, 2025; `Kourkoulou, Ioanna`, 2024) were inaccessible and not read.

---

## 8. Weakest Step and Still Open Items

- **Weakest step**: The crossed ($u$-channel) Cutkosky calculation relies on the exact analytic continuation $s = -u + i0$ of the tree-level $2\to 2$ sub-amplitudes using $R(q) = Z(q)Z(-q)^T$ and has been checked directly against exact $\mu=0$ 1-loop amplitudes (to `6.8e-16`–`4.5e-9`), the exact $\mathcal{O}(\mu^2)$ $P(X)$ EFT discontinuity (`c1_u -> -59/320`), the exact $u_2$ and $u_{++}$ threshold locations, and the exact contact-bubble matrix contraction $R(q_1)R(q_2)$ (to `7.5e-37`), **but** was not cross-checked against an independent full off-shell 1-loop Feynman-diagram evaluation of $\mathrm{Re}\,\mathcal{M}_1^{(2)}(s,0)$ and $\mathrm{Im}\,\mathcal{M}_1^{(2)}(s,0)$ at $\mathcal{O}(\lambda^2\mu^2)$ with $m_{\mathrm{ir}} = 0$ (because naive $\mu^2$-expansion hits the $1/m_{\mathrm{ir}}^2$ pole identity in §3.2). Similarly, the outer-arc instability bound (§5) uses the tree-level decay peak scaling Eq. (54)/(58) rather than a resummed all-orders self-energy near $s_\star$.
- **Still open**:
  1. Direct regulator-free evaluation of the full off-shell 1-loop $\mathrm{Re}\,\mathcal{M}_1^{(2)}(s,0)$ at $\mathcal{O}(\lambda^2\mu^2)$, including the 1-loop radial pole mass and residue shifts $\delta s_{1,2}^{(2)}, \delta R_{1,2}^{(2)}$.
  2. Rigorous nonperturbative unstable-particle $S$-matrix analyticity / dispersion relations across $s_\star = -(M^2+\mu^2)^2/\mu^2$ and finite-$\mu$ resummation in the region $s \sim |s_\star|$.
  3. Non-forward ($t \neq 0$) positivity bounds, arbitrary-$\mu$ bounds, and complete mapping onto higher-derivative superfluid EFT operator bases beyond $\mathcal{L}_{\mathrm{eff}}^{(2)}$.
  4. Checking whether the two inaccessible non-arXiv PhD theses (`Zhou 2025`, `Kourkoulou 2024`) contain any overlapping results.
