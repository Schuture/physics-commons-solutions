# PC-002799: Gauge-Independent Thermodynamics, Nucleation, Timescales, and Bubble-Wall Velocity in the $\mathbb{Z}_2$ Real-Singlet Extension (xSM)

Full technical writeup: [`solution.md`](solution.md). Machine-readable summary: [`result.json`](result.json).

## Summary of Key Results

Model slice: electroweak $\mathbb{Z}_2$-symmetric real-singlet extension (xSM) at $M_{h_2} = 125\,\mathrm{GeV}$, $b_4 = \lambda_s = 1.0$, $\sin\theta = b_3 = 0$, $g_*^{\rm xSM} = 107.75$, sweeping $a_2 = \lambda_{hs} \in [0.85, 1.15]$ (fine turnover scan on $[1.010, 1.034]$ at $l_{\max} = 150$), plus Abelian Higgs benchmarks BP1 and BP2 (`arXiv:2612.12486`) for Phase 1 validation.

1. **Abelian Higgs validation (`arXiv:2612.12486` Table 3):** 3D EFT LO/NLO + `WallGo.Hydrodynamics.findvwLTE()` reproduces all four Table 3 velocities to $0.002\%\text{–}0.053\%$ (`BP1`: `0.57982` LO, `0.57814` NLO; `BP2`: `0.58272` LO, `0.57967` NLO), with $\xi_3 \in \{0, 1, 5, 20\}$ invariance to $1.4\text{–}3.3\times 10^{-7}$ in $T_N$.
2. **3D EFT NNLO gauge invariance vs conventional 4D daisy:** Strict-$\hbar$ 3D EFT NLO/NNLO phase free energies (with exact $v = 0$ `VSS0` sunset) satisfy the Nielsen identity across all 12 xSM points and $\xi \in \{0, 1, 5, 20\}$ to $|\Delta\mathcal{F}_-|/|\Delta\mathcal{F}| \le 6.75\times 10^{-14}$, with narrower $T_c$ scale bands ($\bar\mu_{4D} \in [\pi T, 4\pi T]$: $3.45\%/4.09\%$; $\bar\mu_{3D} \in [0.5 g_3^2, 2 g_3^2]$: $2.31\%/2.11\%$ at $a_2 = 0.95/1.00$) than conventional 4D Arnold–Espinosa daisy ($+28.6\%$ $T_c$ drift over $\xi: 0 \to 20$ at $a_2 = 0.95$; $+32.5\%$ $T_n$ and $-73.3\%$ $\alpha_\theta$ drift at $a_2 = 1.00$).
3. **Converged 1-loop 2-field Gel'fand–Yaglom determinant:** With the exact matrix trace $\mathrm{Tr}[\Delta M^2(\Delta M^2 + 2 M_F^2)]$ (`einsum("nij,nji->n", ...)`) in `bounce_and_det.py`, the $2\times 2$ GY solver agrees with `BubbleDet 1.0.7` to $0.004\%$ and the partial-wave $l$-sum converges cleanly: at $a_2 = 1.00, T = 104.03\,\mathrm{GeV}$ ($n_r = 600$), $\ln A_{\rm tot}$ shifts by only $-0.0007$ from $l_{\max} = 100$ (`-238.2153`) to $l_{\max} = 150$ (`-238.2160`), and across the fine scan the Richardson $(100, 150) \to \infty$ residual is $|\Delta\ln A_{\rm tot}| \le 0.014$. Exact 1-loop $-\ln A_{\rm corr}$ matches $B_1^{\rm loc}(\xi = 0)$ to $1\text{–}3\%$ across all 12 points while $B_1^{\rm loc}(\xi)$ drifts $+6.4\%\text{–}16.0\%$ over $\xi: 0 \to 20$. At weak transitions ($a_2 = 0.85, 0.90$), strict LO-bounce + 1-loop GY breaks down near $T_{\rm sp}^{\rm LO}$ ($B_1 \gg B_0$).
4. **Single-timescale $\beta_{1,p}$ breakdown in coupled Friedmann–JMAK evolution:** On the $l_{\max} = 150$ fine scan with degree-5 $1/T$ smooth fit on $[34, 85]\,\mathrm{GeV}$ (RMSE $0.45\text{–}1.65$), single-timescale $\beta_{1,p}$ breaks down across $a_2 \in (1.020, 1.032)$:
   - Transition-width error crosses $20\%$ between $a_2 = 1.020$ ($14.9\%$, $\alpha_\theta = 0.0635$) and $a_2 = 1.024$ ($26.7\%$, $\alpha_\theta = 0.0859$).
   - $\beta_\nu/\beta_{1,p}$ reaches $1.196$ at $a_2 = 1.026$ ($\alpha_\theta = 0.1067$) and $1.543$ at $a_2 = 1.028$ (`width_rel_err = 101.5%`).
   - $\beta_{1,p}/H_p$ turns negative at $a_2 = 1.030$ (raw `-5.6`; smooth `+2.4` with `929%` width error, $\beta_\nu/H_p = 16.8/20.1$) and $a_2 = 1.031$ (`-25.6` smooth / `-33.9` raw, $\beta_\nu/H_p = 8.7/8.6$).
   - Percolation/completion fails by $a_2 = 1.032$ ($h_{\rm final} = 0.846$ smooth / $0.511$ raw, $\min B_{\rm eff} = 150.4$) and $a_2 = 1.034$ ($\min B_{\rm eff} = 157.2$).
   - Separating effects relative to `arXiv:2608.30115v2`'s $(1.040, 1.062)$: on the fixed 3D EFT potential, `fj_lo` stays exponential past $a_2 = 1.034$ ($\min B_0 = 89.3$), so the overall shift reflects both the 1-loop GY determinant and the 2-loop 3D EFT vs 1-loop 4D Parwani potential.
5. **`WallGo` 1.1.2 out-of-equilibrium wall speed, Bödeker–Moore $1\to 1$ mean-field check, and tachyonic diagnostics:**
   - **Converged steady deflagrations ($a_2 = 0.90, 0.95$):**
     - $a_2 = 0.90$ ($T_n = 128.93\,\mathrm{GeV}$): $v_w^{\rm oe} = 0.4743 \pm 0.0070$ (`top`), $0.5677 \pm 0.0020$ (`TopL+TopR+W`, `su2`).
     - $a_2 = 0.95$ ($T_n = 112.60\,\mathrm{GeV}$, $v_w^{\rm LTE} = 1.0$): $v_w^{\rm oe} = 0.6097 \pm 0.0010$ (`top`), $0.5926 \pm 0.0025$ (`TopL+TopR+W`, `su2`). Equilibrium-input $\xi$-invariance across $\xi \in \{0, 1, 5, 20\}$ holds to relative spread $1.66\times 10^{-9}$ (`top`) and $3.99\times 10^{-7}$ (`TopL+TopR+W`), versus $-1.97\%$ drift over $\xi: 0 \to 5$ in conventional 4D 1-loop daisy ($0.5989 \to 0.5871$).
   - **No `WallGo` steady root up to $v_w = 0.99$ ($a_2 \in [1.00, 1.032]$):** Neither `top`-only nor `TopL + TopR + W` (`su2` and `wz_avg`) finds a deflagration/hybrid or detonation root up to $v_w = 0.99$ (`NO_WALLGO_ROOT`). Under the Bödeker–Moore $1\to 1$ mean-field criterion (`arXiv:0903.4099`), $\Delta\mathcal{F}_{\rm LO}(T_n) = \mathcal{F}_+^{\rm LO}(T_n) - \mathcal{F}_-^{\rm LO}(T_n) > 0$ at every point from $a_2 = 0.90$ ($+3.25\times 10^6\,\mathrm{GeV}^4 = 0.0117\,T_n^4$) to $a_2 = 1.032$ ($+4.04\times 10^7\,\mathrm{GeV}^4 = 7.78\,T_n^4$), indicating that $1\to 1$ ballistic friction alone cannot stop an ultrarelativistic detonation wall at $T_n$.
   - **Tachyonic wall diagnostics:** Across $a_2 \in [0.90, 1.032]$, $\min m_S^2/T_n^2 \in [-0.0118, -1.392]$ and $\min m_G^2/T_n^2 \in [-0.0212, -1.272]$ (at $a_2 = 1.00$: $-0.501$ and $-0.279$, safely above $\bar m_{\phi,3}^2(T_n)/T_n^2 = -0.654$); along the local wall temperature profile $T(z)$, $\min m_S^2/T(z)^2 \in [-0.0080, -0.452]$ ($3\%\text{–}13\%$ of grid) and $\min m_G^2/T(z)^2 \in [-0.0204, -0.419]$ ($13\%\text{–}52\%$ of grid).

## Scope and Open Limits

- Only the equilibrium 3D EFT NNLO free energies, hydrodynamics, and endpoint-matched driving pressure are proven gauge-independent; out-of-equilibrium `WallGoCollision` kernels use leading-log $2\to 2$ matrix elements for `top` and SU(2)-degenerate `W` bosons without proven gauge invariance or gluon/Higgs/singlet/hypercharge-split $Z$ transport.
- Steady-wall existence and terminal Lorentz factors on $a_2 \in [1.00, 1.032]$ (whether unmodeled $2\to 2$ species restore a finite-$v_w$ root near $a_2 \approx 1.00$, and what $\gamma_w$ is set by NLO $1\to 2$ gauge transition radiation, `arXiv:1703.08215`) remain open.
- Weak-transition LO-bounce breakdown near $T_{\rm sp}^{\rm LO}$ ($a_2 = 0.85, 0.90$), coupled $(A_L, G, c)$ mixing and two-loop determinants around the 2-field bounce, higher-dimensional 3D EFT operators below $T \sim 45\,\mathrm{GeV}$, and truncation uncertainties on outputs beyond $T_c$ remain open.

## Files & Reproduction

| File | Description |
|---|---|
| `solution.md`, `result.json`, `README.md` | Full report, structured summary, and overview. |
| `validate_ah_2612_12486.py` | Phase 1 Abelian Higgs BP1/BP2 validation (`data/phase1_ah_2612_12486.json`). |
| `xsm_3deft.py`, `xsm_4d_daisy.py` | $\mathbb{Z}_2$ xSM 2-loop 3D EFT $R_\xi$ potential and conventional 4D Arnold–Espinosa daisy baseline. |
| `bounce_and_det.py`, `friedmann_jmak.py` | 2-field bounce, $4\times 2$ MGS coupled GY determinant (`BubbleDet` self-test), coupled Friedmann–JMAK ODE + $\nu(t_L)$. |
| `run_xsm_sweep.py`, `run_xsm_fine.py`, `smooth_turnover_fit.py` | 12-point xSM sweep, $l_{\max}=150$ fine turnover scan, and smooth degree-5 $1/T$ fit (`data/xsm_*.{csv,json}`). |
| `generate_collisions.py`, `matrix_elements/` | `WallGoCollision` 1.1.1 QCD and QCD+EW collision-tensor generator and matrix elements. |
| `wallgo_runner.py`, `wallgo_ew_sweep.py`, `wallgo_a095_conv.py` | `WallGo` 1.1.2 top-only and `TopL+TopR+W` sweeps, $\xi$-invariance, convergence, and diagnostics (`data/wallgo_*.{csv,json}`). |

Environment: Python 3.10 with `numpy 2.2.6`, `scipy 1.15.3`, `sympy 1.14.0`, `numba 0.61.2`, `WallGo==1.1.2`, `WallGoCollision==1.1.1`, `BubbleDet==1.0.7`, `cosmoTransitions==2.0.7`, `findiff==0.17.1`.

```bash
python3 -u bounce_and_det.py
python3 -u friedmann_jmak.py
python3 -u validate_ah_2612_12486.py
python3 -u run_xsm_sweep.py
python3 -u run_xsm_fine.py
python3 -u smooth_turnover_fit.py
# Prepare WallGo collision tensors in .tmp/collisions/qcd_N{5,11,21} and .tmp/wg_sm_N11
# (via generate_collisions.py or WallGo's bundled SingletStandardModel_Z2 / StandardModel HDF5 tables)
python3 -u wallgo_runner.py --skip-ew --conv-a2 1.00
python3 -u wallgo_ew_sweep.py
python3 -u wallgo_a095_conv.py
```
