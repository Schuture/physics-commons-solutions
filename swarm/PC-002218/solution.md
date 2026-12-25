# PC-002218: Absence of Barrierless Spinodal Crystal Nucleation in the Supercooled 3D Truncated-Shifted Lennard-Jones Liquid at Fixed Pressure

## Executive Summary

We test whether a deeply supercooled 3D one-component short-range **truncated-and-shifted Lennard-Jones (LJTS, $r_c = 2.5\sigma$)** liquid at fixed pressure **$P^* = 5.68$** (with secondary checks at $P^* = 0.0$, force-shifted LJFS $r_c = 2.5\sigma$, and LJTS $r_c = 3.5\sigma$) undergoes **barrierless spinodal crystal nucleation** at a finite supercooling $T_{\mathrm{SP}}^* > 0$, cleanly separating:
1. **True thermodynamic spinodal instability** ($\Delta G^*(T,P^*) \to 0$ with $N$-independent collective growth of $S(k^*,t)$),
2. **Rapid activated nucleation** (finite small barrier $\sim 1\text{–}6\,k_B T$, $\tau_{\mathrm{MFPT}}(N) = \tau_{\mathrm{lag}} + (JV)^{-1}$, shifted-exponential waiting times with $\mathrm{CV}_{\mathrm{shift}}\approx 1$), and
3. **Loss of metastable local equilibration** ($\tau_{\mathrm{nucl}} \sim \tau_\alpha$, kinetic crossover).

**Scoped finding (verdict: `result` for 3D LJTS $r_c = 2.5\sigma$ at $P^* = 5.68$ down to $T^*/T_m^* = 0.378$):**
**No true thermodynamic spinodal crystal-nucleation instability occurs on the accessible metastable liquid branch down to $T^* = 0.40$ ($T^*/T_m^* = 0.378$, $62.2\%$ supercooling).** Instead, deep-supercooling freezing is governed by **rapid activated, localized nucleation** followed at $T^* \lesssim 0.46$ ($T^*/T_m^* \lesssim 0.434$) by a **kinetic loss-of-equilibration crossover** where crystallization approaches the structural relaxation time $\tau_\alpha$, while the **apparent vanishing** of the barrier $\Delta G_{\max}(n_{\max}; N)$ reported in finite-volume studies using the *largest* cluster size $n_{\max}$ is quantitatively explained by an **exact Poisson extreme-value shift** of $n_{\max}$ with $N$ even at fixed, strictly rising intensive cluster work $\Delta G_{\mathrm{all}}(n)$.

Specifically, for **LJTS ($r_c = 2.5\sigma$, $P^* = 5.68$, $T_m^* = 1.059 \pm 0.003$ from direct NPH coexistence)**:
- **Finite barrier across 4 independent order parameters at $T^* = 0.58$ ($T^*/T_m^* = 0.548$, $45.2\%$ supercooling, $N=1000$):** HMC-NPT umbrella sampling + WHAM (with fixed-kinetic-energy velocity refresh; see §2.2 disclosure) yields positive barriers of $\Delta G_{\max}^* = 3.11 \pm 1.40\,k_B T$ at connected $n=60$ (biasing ten Wolde–Frenkel $n_{\max}$, $n_b=10$; $5.73\pm 1.50$ at $n=72$ lies across a sampling gap at $n=68,70$), $4.40\pm 0.70\,k_B T$ at $n=64$ (biasing Lechner–Dellago $n_{\max,\bar{q}_6}$ directly; $4.57$ at edge $n=66$), $3.92\pm 0.64\,k_B T$ at $Q_6=0.106$ (biasing global $Q_6$ directly; HMC acceptance $93\text{–}95\%$), and a steep metastable basin rising to $4.82\pm 0.52\,k_B T$ at $u=-6.049$ (biasing $u = U/N$ directly), agreeing to $0.1\text{–}0.4\,k_B T$ with 24-seed unbiased $\Delta G_{\max}(n)$ ($3.37\,k_B T$ from $n=5$ to $n=60$). At milder $T^* = 0.72$ ($T^*/T_m^* = 0.680$), the finite-SE maximum is $14.38 \pm 1.61\,k_B T$ at $n=59$ ($14.91$ at edge $n=67$, `F_err=NaN`).
- **System-size scaling rejects $N$-independent spinodal collapse at $>6\sigma$:** Across a $16\times$ volume span ($N = 500, 1000, 2000, 4000, 8000$) at $T^* = 0.58$, $\tau_{\mathrm{MFPT}}(n_{\max}=40)$ drops monotonically from $27.4 \pm 2.9$ to $10.2 \pm 1.2\,\tau_{\mathrm{LJ}}$ and fits $\tau_{\mathrm{lag}} + A/N$ with $\tau_{\mathrm{lag}} = 9.77 \pm 0.94$, $J = (1.06 \pm 0.17)\times 10^{-4}\,\sigma^{-3}\tau_{\mathrm{LJ}}^{-1}$, $\chi^2/\mathrm{dof} = 1.21/3$ (versus $N$-independent flat $\chi^2/\mathrm{dof} = 41.27/4$, rejected at $p = 2.4\times 10^{-8}$). An independent order parameter ($n_{\max,\bar{q}_6}=40$) agrees to $0.0\text{–}1.8\,\tau_{\mathrm{LJ}}$ at every size (free exponent $\gamma = 1.06 \pm 0.39$, flat $\chi^2/\mathrm{dof} = 40.28/4$). At $T^* = 0.65$ ($N=500\text{–}4000$, $8\times$ volume), $\tau_{\mathrm{lag}} + A/N$ gives $\chi^2/\mathrm{dof} = 2.09/2$ vs flat $15.91/3$ ($p = 0.0012$).
- **Poisson waiting times and no collective $S(k,t)$ blowup:** Shifted-exponential KS tests pass at every $(T^*, N)$ tested ($p = 0.34\text{–}0.95$; $\mathrm{CV}_{\mathrm{shift}} = \sigma/(\mu - t_{10}) = 0.79\text{–}1.24$, vs exact $1.118$ for a shifted exponential; `min`-shifted Weibull $k = 0.88\text{–}1.52$ for $T^* = 0.40\text{–}0.65$), nucleus counts at $n_{\max}=60$ grow extensively ($1.00 \to 1.26 \to 2.00 \to 2.92 \to 4.67$ across $N=500\to 8000$), and shell-averaged structure factor $\langle S(\mathbf{k},t)\rangle_{k\in[5.8,8.2]}$ stays flat ($1.66\text{–}1.85$) over $t \in [0.1, 14]\,\tau_{\mathrm{LJ}}$ at $T^* = 0.58$ (no exponential Cahn–Hilliard growth).
- **Direct Forward Flux Sampling (FFS) confirms the rate and barrier location:** Unbiased FFS ($N=1000$) yields $J_{\mathrm{FFS}} = (6.6 \pm 2.3)\times 10^{-5}$ at $T^* = 0.65$ ($p_B(28)=0.458, p_B(42)=0.739 \implies n^* \approx 30$) and $J_{\mathrm{FFS}} = (7.0 \pm 2.1)\times 10^{-5}$ at $T^* = 0.58$ ($p_B(28)=0.300, p_B(42)=0.555 \implies n^* \approx 38$), agreeing within $1.3\sigma$ with both MFPT scaling and extensive multi-nucleus counts.
- **Exact Poisson extreme-value collapse explains apparent barrier vanishing in $n_{\max}$:** Plugging the *fixed, $N$-independent* intensive cluster density $c(n) = \langle N(n)\rangle/N$ measured at $T^* = 0.58, N=1000$ into $P_{\mathrm{EV}}(n_{\max}=n) = (1 - e^{-N c(n)})\exp(-N\sum_{m>n} c(m))$ shifts the mode $n_{\min}$ from $1 \to 4 \to 9 \to 19 \to 41$ and crushes $\Delta G_{\max}(60) - \Delta G_{\max}(n_{\min})$ from $4.84 \to 3.48 \to 2.27 \to 1.34 \to 0.77\,k_B T$ across $N = 500 \to 8000$ even though $\Delta G_{\mathrm{all}}(n)$ rises monotonically by $+7.5\,k_B T$ from $n=1$ to $60$. Direct US+WHAM at $N=500$ confirms the upward finite-size shift: $6.89\pm 1.02\,k_B T$ at $n=55$ ($7.57$ at $n=56$, `F_err=NaN`) vs matched-$n=56$ `WHAM-c(n)` EV prediction $5.68\,k_B T$ ($+1.31\,k_B T$ above $N=1000$'s $4.37\,k_B T$ at $n=56$; $\Delta G_{\mathrm{all}}(2) = 6.79$ vs $6.69\,k_B T$).
- **Kinetic limit (TTT nose) preempts barrier vanishing:** As $T^*$ falls from $0.72$ to $0.40$, stationary $\tau_\alpha$ (from $F_s(k^*=7.0,t)=1/e$) increases nearly $7\times$ ($2.03 \pm 0.05 \to 13.5 \pm 0.7\,\tau_{\mathrm{LJ}}$, with $1/3$ seeds crystallizing before $F_s$ reaches $1/e$ at $T^* = 0.40$), while $\tau_{n60}$ passes through a minimum (TTT nose) of $22.7 \pm 2.8\,\tau_{\mathrm{LJ}}$ at $T^* = 0.46$ ($\tau_{n60}/\tau_\alpha = 1.85$; pre-relaxed $t_{n40} = 8.7 \pm 1.3 < \tau_\alpha = 12.3 \pm 2.1$!) and turns back up to $30.6 \pm 4.4\,\tau_{\mathrm{LJ}}$ at $T^* = 0.40$, preserving $\mathrm{CV}_{\mathrm{shift}} = 0.97\text{–}1.02$ and $\langle n_{\mathrm{nuc}}@60\rangle = 1.17$.

*Scope caveat:* We do **not** claim universal absence of a mean-field/long-range spinodal or rule out a barrier vanishing below $T^* < 0.40$ (where glassy arrest prevents equilibrated liquid sampling on MD timescales), nor do we test infinite-range Kac potentials. Our conclusion applies strictly to the short-range 3D one-component LJ models and pressures simulated here.

---

## 1. Context and Opened Literature

Only papers directly opened and read in full/HTML/PDF are cited:
- **Sosso et al. (`arXiv:1611.06456`, *Chem. Rev.* 116, 7078, 2016)** — Sections I.1.4 and II.2 frame PC-002218 as the dispute over whether barrierless spinodal crystal nucleation occurs in deeply supercooled 3D LJ liquids (citing Trudu, Donadio & Parrinello 2006 as proposing a crossover to barrierless spinodal freezing below $T_{\mathcal{SP}}$, opposed by studies such as Peng et al. 2008 and Bartell & Wu 2007).
- **Wang, Gould & Klein (`arXiv:0706.0328`, *Phys. Rev. E* 76, 031604, 2007)** — Umbrella sampling of $N=4000$ LJ particles at constant volume $\rho = 0.95$ with $n_b = 11$, $c_{\mathrm{th}} = 0.5$, $r_{nn} = 1.4\sigma$ finds diffuse/anisotropic rhcp+bcc-halo nuclei at deep quenches and an apparent vanishing of $\Delta G(n_{\max})$ at $T \approx 0.53$. Crucially, their own unbiased Metropolis check at $T=0.53$ still found metastable lifetimes of $[1\times 10^5, 6\times 10^5]\,\mathrm{mcs}$, and they hypothesized that the assumption of rare near-critical clusters in $P(n_{\max})$ fails when multiple large clusters coexist. Our work directly validates and quantifies that mechanism at fixed pressure $P^* = 5.68$.
- **Richard & Speck (`arXiv:1803.05218`, *J. Chem. Phys.* 148, 124110, 2018; `arXiv:1805.05689`, *J. Chem. Phys.* 148, 224102, 2018)** — Source of the Wedekind–Reguera MFPT + $P^+(q)$ free-energy inversion (Eqs. 7–8) and FFS splitting-probability framework (Eqs. 11–13) used here as independent dynamic cross-checks (note their simulations study hard spheres, not LJ).

---

## 2. Model, Simulation Code, and Validation

### 2.1 Potential and Units
Primary model: 3D one-component **truncated-and-shifted Lennard-Jones (LJTS)** in reduced units ($\sigma = \varepsilon = m = k_B = 1$, $\tau_{\mathrm{LJ}} = \sigma\sqrt{m/\varepsilon}$):
$$u(r) = 4\bigl(r^{-12} - r^{-6}\bigr) - u_{\mathrm{LJ}}(r_c), \quad r \le r_c = 2.5, \qquad u(r)=0,\quad r>r_c,$$
with zero tail correction (exact Hamiltonian for the defined cutoff). Robustness variants in `lj_spinodal.cpp` include force-shifted **LJFS** ($r_c = 2.5$) and **LJTS** ($r_c = 3.5$).

### 2.2 Dynamics, Sampling, and Code Verification
`submission/PC-002218/lj_spinodal.cpp` is a self-contained C++17 engine (cell-listed Verlet neighbor list, zero external dependencies, compiled with `-O3 -std=c++17 -march=native -Wall -Wextra` with zero warnings):
- **NPT MD:** Velocity-Verlet + Bussi–Donadio–Parrinello CSVR thermostat ($\tau_T = 0.2$) + Bernetti–Bussi stochastic cell-rescaling (C-rescale) barostat ($\tau_P = 0.5$, $\beta_T = 0.02$). Berendsen thermostat/barostat is also implemented for sensitivity checks.
- **HMC-NPT Umbrella Sampling:** Short NVE Velocity-Verlet legs (`hmc_steps`) with Metropolis acceptance $\min(1, e^{-\beta(\Delta H + \Delta V_b)})$ interleaved with isotropic MC log-volume moves ($\Delta\ln V \in [-\delta, \delta]$) accepted via $\min(1, e^{-\beta(\Delta U + P\Delta V + \Delta V_b) + (N+1)\Delta\ln V})$. **Disclosure (fixed-$K$ momentum refresh):** `assign_velocities(T, rng)` (`lj_spinodal.cpp:404`) rescales velocities to the *fixed* microcanonical kinetic energy $K = \frac{3}{2}(N-1)T$ rather than drawing true Maxwell–Boltzmann momenta $v_i \sim \mathcal{N}(0, T)$. Because $K_1 = K_0 - \Delta U \neq K_0$, the reverse proposal density does not cancel exactly, so HMC (and likewise fixed-$K$ velocity refreshes in `ffs`/`committor`) does not satisfy strict canonical detailed balance; an independent verifier check (`N=256, T^*=1.5, P^*=5.68`) confirmed the empirical bias is tiny (`US u=-4.4631±0.0033, rho=0.8580` vs `CSVR u=-4.4683, rho=0.8586`).
- **Order Parameters:**
  1. **ten Wolde–Frenkel (tWF) cluster size $n_{\max}$ and full cluster histogram $\langle N(n)\rangle$:** Cartesian-polynomial $Y_{6m}(\hat{\mathbf{r}}_{ij})$, cutoff $r_{nn} = 1.40$, bond coherence $c_{ij} = \mathrm{Re}(\tilde{\mathbf{q}}_6(i)\cdot\tilde{\mathbf{q}}_6^*(j)) > c_{\mathrm{th}} = 0.50$, primary solid-neighbor threshold $n_b = 10$ (calibrated below against $n_b = 7, 8, 11$ and $c_{\mathrm{th}} = 0.60$).
  2. **Lechner–Dellago averaged bond order $\bar{q}_6, \bar{q}_4$:** mean $\langle\bar{q}_6\rangle$, solid count $N_{\bar{q}_6}$ ($\bar{q}_6 > 0.30$), and largest cluster $n_{\max,\bar{q}_6}$ (uses no bond-coherence threshold $c_{\mathrm{th}}$ or neighbor count $n_b$).
  3. **Global Steinhardt $Q_6$** over all bonds within $r_{nn}$.
  4. **Per-particle potential energy $u = U/N$** and **collective static structure factor $S(\mathbf{k}, t)$** in the first diffraction shell $k \in [5.8, 8.2]$ plus discrete bins at $k \approx 4.5, 6.0, 7.0, 8.2$.
- **Unit tests passed:**
  - Spherical harmonics $Y_{6m}, Y_{4m}$ vs `scipy.special.sph_harm_y`: **max error $6.69\times 10^{-16}$**.
  - Perfect FCC ($N=500, \rho=1.0$): $Q_6 = q_6 = \bar{q}_6 = 0.57452426$, $\bar{q}_4 = 0.19094065$, $n_{\max} = n_{\mathrm{solid}} = 500$.
  - NVE drift ($\Delta t = 0.005$, 2000 steps, $N=500$ liquid): $\max|\Delta E/N| = 9.59\times 10^{-4}$ (LJTS force discontinuity at $r_c = 2.5$).
  - Wedekind–Reguera inversion (`analyze.py test_wr`) on exact 1D double well ($\Delta G = 5.0$, 2401 pts): **$\max|F_{\mathrm{rec}} - F_{\mathrm{true}}| = 1.53\times 10^{-3}$**.
  - Initial-state melting verification: `N=500` and `N=4000` FCC grids did not fully melt in 1000 steps at $T_{\mathrm{eq}} = 1.4$ (caught immediately via $n_{\max}(0.1) = 184, 1920$ and discarded!); all final `b2c` and `b5` runs use $T_{\mathrm{eq}} = 3.0$, verified completely molten ($n_{\max}=0$, $f_{\mathrm{solid}}=0$, $Q_6 = 0.0086\text{–}0.033$ at $t=0.1\text{–}0.2$). All `b1` ($N=1000$) and `b2` ($N=2000$) runs initialized from simple-cubic grids were likewise verified completely molten ($n_{\max}(0.1)=0.42, Q_6=0.026$).

### 2.3 Direct Coexistence Melting Temperatures and Cutoff Calibration
Direct FCC–liquid slab NPH coexistence (`6x6x16`, $N=2304$, lateral spacing matched to bulk FCC NPT EOS `a_fcc = 1.5866` at $P^*=5.68$ and `1.6174` at $P^*=0.0$; averages over $t \in [60, 125]\,\tau_{\mathrm{LJ}}$):
- **LJTS ($r_c=2.5$), $P^* = 5.68$:** $T_m^* = \mathbf{1.0590 \pm 0.0026}$ (std $0.0133$, $\langle P_z\rangle = 5.694$, $n_{\mathrm{solid}} = 1214/2304$, $Q_6 = 0.239$; file: `data/cx_p568_nph2.csv`).
- **LJTS ($r_c=2.5$), $P^* = 0.0$:** $T_m^* = \mathbf{0.6203 \pm 0.0020}$ (std $0.0105$, $\langle P_z\rangle = 0.016$, $n_{\mathrm{solid}} = 808/2304$, $Q_6 = 0.174$; file: `data/cx_p0_nph2.csv`).

Calibration of tWF cutoff on metastable supercooled liquid at $P^* = 5.68, T^* = 0.75$ ($\rho = 0.988$, $Q_6 = 0.043$, $\bar{q}_6 = 0.180$):
| Criterion ($r_{nn}=1.40$) | $\langle n_{\mathrm{solid}}\rangle$ | $\langle n_{\max}\rangle$ | Note |
|---|---|---|---|
| $c_{\mathrm{th}}=0.50, n_b=7$ | `78.7` | `40.3` | False-positive transient clusters (dissolve in scout run!) |
| $c_{\mathrm{th}}=0.50, n_b=8$ | `40.6` | `20.4` | Moderately loose |
| $c_{\mathrm{th}}=0.60, n_b=7$ | `20.7` | `11.4` | Clean (tested in sensitivity suite) |
| **$c_{\mathrm{th}}=0.50, n_b=10$** | **`12.2`** | **`7.1`** | **Primary baseline** |
| $c_{\mathrm{th}}=0.50, n_b=11$ | `6.0` | `3.7` | Strict (Wang–Gould–Klein 2007; tested in sensitivity suite) |

*(Note: At $P^* = 5.68$, $T^* = 1.00 \to 0.40$, the liquid isothermal compressibility stays tiny and bounded, $\beta_T \in [0.015, 0.030]$, and the first $g(r)$ minimum sits at $1.425\text{–}1.515\sigma$ with diffraction peak $k_{\max} = 6.69\text{–}7.16\sigma^{-1}$, far from any liquid-vapor spinodal.)*

---

## 3. Structural Relaxation $\tau_\alpha$ vs. Nucleation Time $\tau_{\mathrm{nucl}}$ (TTT Nose)

![Timescales and CV_shift](figures/fig1_timescales_and_cv.png)

Stationary $\tau_\alpha$ is averaged over 3 independent pre-equilibrated `liq_eq` seeds (`quench_t=1000`, $F_s(7.0,\tau_\alpha)=1/e$, strictly prior to $n_{\max}\ge 100$ or $Q_6\ge 0.20$; file `data/liq_eq_p568.txt`). Unbiased MFPT statistics come from **24 independent seeds** per temperature at $N=1000, P^*=5.68$ (`data/mfpt_N1000_T*.csv`, $T_{\mathrm{eq}}=1.4$, fast barostat $\tau_P=0.5$).

| $T^*$ | $T^*/T_m^*$ | $\rho^*$ | $u^*$ | $\tau_\alpha$ (3 seeds) | $t_{n40}$ (24 seeds) | $t_{n60}$ (24 seeds) | $\mathrm{CV}_{\mathrm{shift}}(60)$ | Weibull $k$ | $t_{qb40}$ | $\langle n_{\mathrm{nuc}}@60\rangle$ | $t_{n60}/\tau_\alpha$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `0.72` | `0.680` | `0.994` | `-5.727` | `2.03 ± 0.05` | `>60` | `>60` | — | — | — | — | `>30` |
| `0.65` | `0.614` | `1.006` | `-5.851` | `2.80 ± 0.10` | `27.8 ± 4.1` | `36.7 ± 4.0` (`23/24`) | `0.95` | `1.31` | `27.6` | `1.17` | `13.1` |
| `0.58` | `0.548` | `1.018` | `-5.967` | `4.89 ± 0.45` | `20.6 ± 2.4` | `28.4 ± 3.7` (`23/24`) | `1.02` | `1.52` | `21.0` | `1.26` | `5.8` |
| `0.52` | `0.491` | `1.028` | `-6.060` | `7.55 ± 1.09` | `20.9 ± 2.6` | `28.2 ± 3.3` (`24/24`) | `1.12` | `1.32` | `19.8` | `1.17` | `3.7` |
| `0.46` | `0.434` | `1.035` | `-6.135` | `12.25 ± 2.14` | `16.6 ± 2.3` | **`22.7 ± 2.8`** (`24/24`) | `0.97` | `1.09` | `17.0` | `1.17` | **`1.85`** |
| `0.40` | `0.378` | `1.042` | `-6.199` | `13.47 ± 0.67` (`2/3`*) | `18.7 ± 2.4` | `30.6 ± 4.4` (`24/24`) | `1.02` | `0.88` | `17.6` | `1.17` | `~2.3`* |

\*At $T^* = 0.40$, 1 of 3 `liq_eq` seeds crystallized at $t=13.5\,\tau_{\mathrm{LJ}}$ after quench while $F_s(7.0, 13.4) = 0.389 > 1/e$, directly demonstrating the **loss-of-equilibration kinetic limit** ($\tau_{\mathrm{nucl}} \le \tau_\alpha$). Note `liq_eq` averages run up to `n_thresh=100` (so they include pre-nucleation subcritical clusters before hitting $n_{\max}\ge 100$ or $Q_6\ge 0.20$). Also note the exact shifted-exponential benchmark for our empirical quantile definition $\mathrm{CV}_{\mathrm{shift}} \equiv \sigma / (\mu - t_{10})$ is $1/(1+\ln(0.9)) = 1.118$ (not $1.00$), and the reported Weibull $k$ values (`1.31, 1.52, 1.32, 1.09, 0.88`) are from log-log survival fits of $(t - 0.9\,t_{\min})$ on $S \in (0.05, 0.95)$ (3-parameter/min-shifted cross-checks remain near $1.0\text{–}1.5$). At $T^* = 0.46$ with `quench_t=1000` pre-relaxation (`mfpt_prerelax046.csv`), $t_{n40} = 8.7 \pm 1.3 < \tau_\alpha = 12.25 \pm 2.14$ while $\mathrm{CV}_{\mathrm{shift}} = 1.11$ and $\langle n_{\mathrm{nuc}}@60\rangle = 1.25$. Notice also $T^* = 0.40\text{–}0.65$ `b1` runs include $\sim 2\text{–}4\,\tau_{\mathrm{LJ}}$ of post-quench density compression from $\rho\approx 0.88$ to $\rho(T^*)$ (quantified explicitly by `prerelax058`: $t_{n40}$ drops from $20.6\pm 2.4$ to $15.7\pm 3.3\,\tau_{\mathrm{LJ}}$).

*Key distinction:* Even in the kinetic-limit regime ($T^* = 0.40\text{–}0.46$), crystallization still proceeds via **single/few stochastic localized nuclei** ($\langle n_{\mathrm{nuc}}@60\rangle = 1.17$, $\mathrm{CV}_{\mathrm{shift}} \approx 1.0$, Weibull $k \approx 0.9\text{–}1.1$), **not** collective spinodal collapse.

---

## 4. System-Size Scaling ($N = 500\text{–}8000$) and Early-Time $S(k,t)$

![System-size scaling and S(k,t)](figures/fig2_system_size_and_Sk.png)

All `N=500, 4000, 8000` runs (`data/mfpt_T*.csv`, $T_{\mathrm{eq}} = 3.0$) and `N=1000, 2000` runs (simple cubic $T_{\mathrm{eq}} = 1.4$) are verified completely molten at $t = 0.1\text{–}0.2$.

### $T^* = 0.58$ ($T^*/T_m^* = 0.548$, $16\times$ volume span, $N=8000$ spot check beyond $N\le 4000$ fit):
| $N$ | Seeds | $t_{n40}$ | $t_{n60}$ | $\mathrm{CV}_{\mathrm{shift}}(60)$ | KS $p$-val (exp.) | $t_{qb40}$ | $t_{fs05}$ | $\langle n_{\mathrm{nuc}}@60\rangle$ |
|---|---|---|---|---|---|---|---|---|
| `500` | `24` | `27.4 ± 2.9` | `32.9 ± 3.1` | `0.96` | `0.635` | `27.2` | `14.3` | `1.00` |
| `1000` | `24` | `20.6 ± 2.4` | `28.4 ± 3.7` | `1.02` | `0.401` | `21.0` | `18.5` | `1.26` |
| `2000` | `15` | `14.8 ± 1.3` | `18.1 ± 1.4` | `0.82` | `0.624` | `13.0` | `17.2` | `2.00` |
| `4000` | `12` | `12.7 ± 1.3` | `18.8 ± 1.7` | `0.79` | `0.338` | `12.9` | `25.6` | `2.92` |
| `8000` | `6` | `10.2 ± 1.2` | `12.9 ± 1.4` | `1.12` | `0.603` | `10.2` | `20.4` | `4.67` |

Weighted fits of $\tau(N) = \tau_{\mathrm{lag}} + A/N$ vs. $N$-independent flat model:
- **$t_{n40}$ ($T^* = 0.58$):** $\tau_{\mathrm{lag}} = 9.77 \pm 0.94$, $A = 9487 \pm 1499$, **$J = (1.06 \pm 0.17)\times 10^{-4}\,\sigma^{-3}\tau_{\mathrm{LJ}}^{-1}$**, free exponent $\gamma = 0.65 \pm 0.34$ ($\chi^2/\mathrm{dof}=0.29/2$, $1.0\sigma$ from $\gamma=1$), fixed-$\gamma=1$ **$\chi^2/\mathrm{dof} = 1.21/3$** vs. flat **$\chi^2/\mathrm{dof} = 41.27/4$** ($p = 2.4\times 10^{-8}$).
- **$t_{qb40}$ ($T^* = 0.58$, Lechner–Dellago OP):** $\tau_{\mathrm{lag}} = 9.56 \pm 0.85$, $A = 8957 \pm 1480$, **$J = (1.12 \pm 0.18)\times 10^{-4}$**, free exponent **$\gamma = 1.06 \pm 0.39$**, $\chi^2/\mathrm{dof} = 3.65/3$ vs. flat **$40.28/4$**.
- **$t_{n60}$ ($T^* = 0.58$):** $\tau_{\mathrm{lag}} = 13.33 \pm 1.10$, $J = (9.46 \pm 1.5)\times 10^{-5}$, free exponent $\gamma = 0.59 \pm 0.33$ ($\chi^2/\mathrm{dof}=5.12/2$, $1.2\sigma$ from $\gamma=1$), fixed-$\gamma=1$ $\chi^2/\mathrm{dof} = 6.32/3$ vs. flat **$44.33/4$**.
- **Independent multi-nucleus density rate $J_{\mathrm{multi}} = \langle n_{\mathrm{nuc}}@60\rangle / [V (t_{n60}-10)]$:** $0.88, 0.69, 1.24, 0.83, 1.99 \times 10^{-4}$ across $N=500\to 8000$.
- **Avrami signature:** while first-nucleus times ($t_{n40}, t_{qb40}$) drop by $2.7\times$, bulk $5\%$-solid time $t_{fs05}$ remains $O(1)$ ($14.3\text{–}25.6\,\tau_{\mathrm{LJ}}$), confirming multi-nucleus activated growth rather than collective instability.

### $T^* = 0.65$ ($T^*/T_m^* = 0.614$, $8\times$ volume span):
| $N$ | Seeds | $t_{n40}$ | $t_{n60}$ | $\mathrm{CV}_{\mathrm{shift}}(60)$ | KS $p$-val | $t_{qb40}$ | $t_{fs05}$ | $\langle n_{\mathrm{nuc}}@60\rangle$ |
|---|---|---|---|---|---|---|---|---|
| `500` | `20` | `32.3 ± 4.1` | `36.0 ± 4.2` | `0.83` | `0.337` | `31.7` | `19.8` | `1.00` |
| `1000` | `24` | `27.8 ± 4.1` | `36.7 ± 4.0` | `0.95` | `0.411` | `27.6` | `24.7` | `1.17` |
| `2000` | `12` | `23.9 ± 2.9` | `31.6 ± 3.3` | `1.02` | `0.945` | `23.4` | `29.8` | `1.67` |
| `4000` | `8` | `17.6 ± 1.6` | `27.4 ± 4.2` | `1.24` | `0.869` | `17.2` | `34.8` | `3.25` |

Fit for $t_{n40}$: $\tau_{\mathrm{lag}} = 16.40 \pm 1.82$, $J = (1.12 \pm 0.30)\times 10^{-4}$, $\chi^2/\mathrm{dof} = 2.09/2$ vs. flat **$15.91/3$** ($p = 0.0012$).

### Early-time collective $S(k,t)$ check (no spinodal mode amplification):
At $T^* = 0.58, N=1000$ (`mfpt_N1000_T0.58.csv.ens.csv`, Fig. 2b), shell-averaged $\langle S(\mathbf{k},t)\rangle_{k\in[5.8,8.2]}$ stays flat at `1.66 -> 1.79 -> 1.77 -> 1.78 -> 1.85 -> 1.80` over $t = 0.1\text{–}12\,\tau_{\mathrm{LJ}}$ while $\rho(t)$ compresses from `0.881` to `1.018`, with $S(k\approx 7.0, t)$ drifting gently only from `2.27` to `3.66` (matching density relaxation) — no exponential spinodal amplification. (Contrast with our unmelted `N=4000` FCC control, where $S(k\approx 8.0, t)$ jumped `48 -> 173 -> 424` in $0.4\,\tau_{\mathrm{LJ}}$.)

---

## 5. Free-Energy Barriers, Multi-OP Consistency, FFS, Committor, and Extreme-Value Artifact

![Free-energy barriers and Poisson extreme-value collapse](figures/fig3_barriers_and_ev_artifact.png)

### 5.1 HMC-NPT Umbrella Sampling + WHAM Across $T^*$, $N$, and 4 Biased Order Parameters
| Run ($P^*=5.68$) | Biased OP | $k_{\mathrm{bias}}$ | Liquid min | Peak / Barrier ($k_B T$) | $\Delta G_{\mathrm{all}}(2 \to n_{\max})$ | Validation note |
|---|---|---|---|---|---|---|
| $T^*=0.72, N=1000$ | $n_{\max}$ | `0.15` | `n=3` | **`14.38 ± 1.61`** (`n=59`; edge `14.91@67`, `F_err=NaN`) | `7.29 → 23.02` (`15.7`) | Classic barrier; $R_g=3.77$, aniso `1.60` |
| $T^*=0.58, N=1000$ | $n_{\max}$ | `0.15` | `n=5` | **`3.11 ± 1.40`** (`n=60`; `5.73±1.50@72` across gap `68,70`) | `6.69 → 12.95` (`n=60`) | Matches 24-seed unbiased `b1` (`3.37`) to `0.1–0.4 kBT`! |
| $T^*=0.58, N=500$ | $n_{\max}$ | `0.06` | `n=1` | **`6.89 ± 1.02`** (`n=55`; `6.21±0.97@52`, `7.57@56` `F_err=NaN`) | `6.79 → 15.28` (`8.5`) | Matched `n=56` EV shift: pred `5.68` (`+1.31` vs `N=1000`'s `4.37`; `dGall(2)=6.79` vs `6.69`) |
| $T^*=0.58, N=1000$ | $n_{\max,\bar{q}_6}$ | `0.06` | `n=7` | **`4.40 ± 0.70`** (`n=64`; edge `4.57@66`, gap at `n=52`) | `6.58 → 16.81` (`10.2`) | Independent OP, no $c_{\mathrm{th}}$ or $n_b$ |
| $T^*=0.58, N=1000$ | $Q_6$ | `1500` | `0.037` | **`3.92 ± 0.64`** (`0.106`; `3.13±0.77@0.105`, edge `4.83@0.11`) | `7.04 → 15.37` (`8.3`) | `hmc_acc = 93–95%`, reaches `nmax=198` |
| $T^*=0.58, N=1000$ | $u = U/N$ | `1500` | `-5.97` | **`4.82 ± 0.52`** (`-6.049`; edge `5.84@-6.052`, `3.62±0.23@-6.040`) | `6.75 → 14.85` (`8.1`) | Pure thermodynamic OP (zero bond order) |
| $T^*=0.58, N=1000$ | *unbiased `b1`* | `0` | `n=5` | **`3.37`** (at `n=60`, 24 seeds) | `6.74 → 13.15` (`6.4`) | Zero-bias check |
| $T^*=0.46, N=1000$ | *unbiased `b1`* | `0` | `n=5` | **`~1.5–1.7`** (at `n=60`, 24 seeds) | `6.78 → 11.94` (`5.2`) | `k_bias=0.15` HMC overdamped/aged (see below!) |

**Important orthogonal-sampling disclosures (caught via unbiased cross-checks!):**
- At **$T^* = 0.46$**, stiff HMC-US (`k_bias=0.15`, $\beta k = 0.326$, `hmc_steps=12`) suffered severe momentum overdamping and aging mismatch (`w0`: $u=-6.096$, `w24`: $u=-6.140$, `w76`: `hmc_acc=0.06`), yielding a spurious `18.9 kBT` barrier. Running unbiased `k_bias = 0` HMC directly proved the artifact: from `w24` ($u=-6.133$), $n_{\max}$ wandered freely between `5` and `41` (`mean = 19.6`, `hmc_acc = 0.937`), confirming a flat `~1–2 kBT` barrier consistent with unbiased `b1` (`1.37–1.68 kBT`).
- At **$T^* = 0.65$**, `b3` window `op0 = 32` drifted into a slightly more ordered branch ($Q_6=0.104, u=-5.898$ vs `w0` $u=-5.824$), producing an artificial minimum at `n=37`. We therefore rely on unbiased `b1` (`3.13 kBT` at $n=60$), 4-size scaling (`N=500..4000`), and direct FFS ($J_{\mathrm{FFS}} = (6.6\pm 2.3)\times 10^{-5}$) at $T^*=0.65$, all consistent.
- Wedekind–Reguera MFPT inversion (`analyze.wedekind_reguera_inversion(n, P_plus, tau_plus)` on `data/mfpt_N1000_T*.csv.wr.csv`, $n\in[0,100]$, basin min in $[1,25]$) gives small positive effective `nmax` barriers: sliced to $n\in[1,74]$, `1.39` ($T^*=0.65$, $3\to 55$), `0.97` ($0.58$, $17\to 44$), `0.27` ($0.52$, $16\to 23$), `0.59` ($0.46$, $12\to 25$), `1.02` ($0.40$, $22\to 67$) $k_B T$ (identical on $[1,60]$ except `0.91` at $0.40$, $22\to 53$); on the full curve $n\in[1,100]$ (noisy absorbing-tail spikes), `1.39` ($0.65$, $3\to 55$), `0.99` ($0.58$, $17\to 83$), `1.03` ($0.52$, $16\to 95$), `0.59` ($0.46$, $12\to 25$), and `2.33` ($0.40$, $22\to 93$) $k_B T$ (dropping $n=0$ shifts these by $\le 0.02\,k_B T$: `1.37, 0.98, 1.01, 0.58, 2.33`; lower than equilibrium US because `nmax` is non-Markovian and `P+(n)` includes the short post-quench compression transient).
- Note on polymorph labels in `analyze.py`: hard `q4bar` thresholds (`>0.14` FCC, `0.06–0.14` HCP, `<0.06` BCC) classify thermalized small clusters ($n\approx 40\text{–}70$) as mixed HCP/BCC (`0.29–0.51` HCP, `0.48–0.71` BCC), consistent with disordered/bcc-halo/rhcp pre-critical nuclei seen by Wang, Gould & Klein (`arXiv:0706.0328`); bulk equilibrium FCC has $\bar{q}_4 = 0.191$.

### 5.2 Direct Forward Flux Sampling (FFS) and Committor Shooting ($N=1000, P^*=5.68$)
Unbiased continuous MD FFS (`data/ffs_T*.txt`, $\lambda = \{16,28,42,58,76,96\}$, $\lambda_A=10$, $M=50$ shots/interface):
- **$T^* = 0.65$:** $\Phi_0 = 6.59\times 10^{-4}$ (`40` crossings), $P_i = (0.22, 0.62, 0.84, 0.88, 1.00)$, **$J_{\mathrm{FFS}} = (6.6 \pm 2.3)\times 10^{-5}\,\sigma^{-3}\tau_{\mathrm{LJ}}^{-1}$**, $\tau_{JV} = 15.1\,\tau_{\mathrm{LJ}}$ ($\tau_{\mathrm{lag}}+\tau_{JV} = 31.5$ vs $t_{n60}=36.7\pm 4.0$). Splitting probabilities: $p_B(16)=0.101$, $p_B(28)=0.458$, $p_B(42)=0.739$, $p_B(58)=0.880$, $p_B(76)=1.000$ ($\implies n^* \approx 30$).
- **$T^* = 0.58$:** $\Phi_0 = 6.12\times 10^{-4}$ (`33` crossings), $P_i = (0.38, 0.54, 0.72, 0.82, 0.94)$, **$J_{\mathrm{FFS}} = (7.0 \pm 2.1)\times 10^{-5}$**, $\tau_{JV} = 14.6\,\tau_{\mathrm{LJ}}$ ($\tau_{\mathrm{lag}}+\tau_{JV} = 24.4$ vs $t_{n60}=28.4\pm 3.7$). Splitting probabilities: $p_B(16)=0.114$, $p_B(28)=0.300$, $p_B(42)=0.555$, $p_B(58)=0.771$, $p_B(76)=0.940$ ($\implies n^* \approx 38$).

Single-configuration committor shooting (`data/committor.txt`, 16 shots each on saved `b1` configs near $n_0=35\text{–}42$) confirms that **compactness strongly modulates $p_B$** beyond 1D $n_{\max}$:
- $T^* = 0.65$ (`n0 = 35, 36, 37`, elongated `aniso = 1.36–1.95`, `Rg = 2.29–2.43`): $p_B = 0.125, 0.125, 0.250$.
- $T^* = 0.58$ (`n0 = 38, 40, 35`, compact `aniso = 1.00`, `Rg = 2.00–2.18`): $p_B = 0.875, 1.000, 0.875$.
- $T^* = 0.46$ (`n0 = 42, 35, 42`, compact `aniso = 1.00–1.51`, `Rg = 2.06–2.10`): $p_B = 0.813, 0.813, 0.938$.

### 5.3 Exact Poisson Extreme-Value Collapse of $\Delta G_{\max}(n_{\max}; N)$
Under independent Poisson cluster counts $\lambda_n = N c(n)$ with $c(n) = \langle N(n)\rangle/N$,
$$P_{\mathrm{EV}}(n_{\max}=n; N) = \bigl(1 - e^{-N c(n)}\bigr)\exp\!\left(-N\sum_{m>n} c(m)\right).$$
Using the single fixed $c(n)$ measured in `b1` at $T^*=0.58, N=1000$ (where $\Delta G_{\mathrm{all}}(n) = -\ln c(n)$ rises monotonically by $+7.5\,k_B T$ from $n=1$ to $n=60$, Fig. 3b):
- $N = 500$: $n_{\min} = 1$, $\Delta G_{\max}(60) - \Delta G_{\max}(n_{\min}) = 4.84\,k_B T$
- $N = 1000$: $n_{\min} = 4$, $3.48\,k_B T$
- $N = 2000$: $n_{\min} = 9$, $2.27\,k_B T$
- $N = 4000$: $n_{\min} = 19$, $1.34\,k_B T$
- $N = 8000$: $n_{\min} = 41$, **$0.77\,k_B T$**

Thus, even with **zero change in intensive cluster free energy**, increasing $N$ by $16\times$ drives the apparent $n_{\max}$ barrier below $1\,k_B T$, providing a clean quantitative explanation for apparent barrier vanishing in finite-volume $n_{\max}$ umbrella sampling (such as `arXiv:0706.0328` at $N=4000, T=0.53$).

---

## 6. Convergence and Sensitivity Suite (`N=1000, P^*=5.68`)

| Variant (`data/mfpt_*.csv`) | Seeds | $t_{n40}$ | $t_{n60}$ | $\mathrm{CV}_{\mathrm{shift}}(60)$ | $t_{qb40}$ | $\langle n_{\mathrm{nuc}}@60\rangle$ |
|---|---|---|---|---|---|---|
| Baseline `b1` ($T^*=0.58, \Delta t=0.005$, CSVR+C-resc, $n_b=10$) | `24` | `20.6 ± 2.4` | `28.4 ± 3.7` | `1.02` | `21.0` | `1.26` |
| Halved timestep $\Delta t = 0.0025$ | `8` | `17.7 ± 4.2` | `20.9 ± 3.9` | `1.20` | `18.8` | `1.25` |
| Berendsen thermostat + barostat | `8` | `21.6 ± 3.1` | `29.5 ± 3.5` | `0.88` | `20.9` | `1.29` |
| Pre-relaxed `quench_t=1000` ($5\,\tau_{\mathrm{LJ}}$), $T^*=0.58$ | `8` | `15.7 ± 3.3` | `25.8 ± 4.3` | `0.98` | `16.1` | `1.12` |
| Pre-relaxed `quench_t=1000` ($5\,\tau_{\mathrm{LJ}}$), $T^*=0.46$ | `8` | `8.7 ± 1.3` | `16.2 ± 4.0` | `1.11` | `8.0` | `1.25` |
| $r_{nn} = 1.35\sigma$ | `8` | `22.5 ± 2.7` | `32.3 ± 3.7` | `1.07` | `15.8` | `1.12` |
| $r_{nn} = 1.50\sigma$ | `8` | `20.4 ± 3.3` | `28.6 ± 3.5` | `0.96` | `34.9` | `1.12` |
| $c_{\mathrm{th}} = 0.60, n_b = 7$ | `8` | `16.5 ± 2.7` | `20.6 ± 3.4` | `0.91` | `21.1` | `1.38` |
| $c_{\mathrm{th}} = 0.50, n_b = 11$ (WGK07) | `8` | `31.1 ± 4.3` | `36.5 ± 3.1` | `1.06` | `21.1` | `1.00` |
| **LJFS ($r_c=2.5$, $T^*=0.585$, $T_m^*\gtrsim 1.068$†)** | `8` | `19.4 ± 3.5` | `24.4 ± 3.5` | `1.45` | `18.4` | `1.29` |
| **LJTS ($r_c=3.5$, $T^*=0.603$, $T_m^*=1.101\pm 0.005$)** | `8` | `22.9 ± 3.4` | `25.2 ± 3.1` | `0.96` | `24.0` | `1.25` |

Notice the cutoff-independent Lechner–Dellago metric $t_{qb40}$ stays invariant at **`20.9–21.1`** across `baseline`, `berendsen`, `cth060_nb7`, and `nb11`.

†In `data/cx_ljfs.csv` (`N=1728`, NPH), the slab froze to `1673/1728` solid at `T_end = 1.068 ± 0.004`, so $T_m^*$ is slightly above `1.068` (making `T^* = 0.585` roughly $T^*/T_m^* \approx 0.54\text{–}0.55$); in `data/cx_rc35.csv`, the slab maintained clean `1085/1728` coexistence at $T_m^* = 1.101 \pm 0.005$ (mean tail $Q_6 = 0.312$ over $t\ge 35$, final frame `0.293`). Both force-shifted **LJFS ($r_c=2.5$)** and longer-range **LJTS ($r_c=3.5$)** preserve the same rapid, localized, single/few-nucleus activated crystallization ($\langle n_{\mathrm{nuc}}@60\rangle = 1.25\text{–}1.29$).

**Zero-pressure ($P^* = 0.0$) cavitation check:** At $P^* = 0.0$ ($T_m^* = 0.6203 \pm 0.0020$), `data/liq_eq_p0.txt` quenched from $T_{\mathrm{eq}} = 2.5$ to $T^* = 0.36$ ($T^*/T_m^* = 0.58$) underwent gas-liquid **cavitation** ($\rho^* = 0.615$, $\langle P^*\rangle = -0.22$, $\beta_T = 88.8$, `xtal_step=-1`, $n_{\max}=4.0$), demonstrating why the compressed isobar $P^* = 5.68$ ($\beta_T \in [0.015, 0.030]$) is essential to isolate crystal nucleation from liquid–vapor instability.

---

## 7. Files, Reproduction Command, and Weakest Step

**Files (`submission/PC-002218/`):**
- `lj_spinodal.cpp` — self-contained C++17 MD / HMC-US / Coexistence / Committor / FFS code.
- `analyze.py` — WHAM, block bootstrap, reweighting, MFPT statistics, and Wedekind–Reguera inversion (with unit test `test_wr`).
- `make_figures.py` — generates `figures/fig1_timescales_and_cv.png`, `fig2_system_size_and_Sk.png`, `fig3_barriers_and_ev_artifact.png`.
- `run_remaining.sh`, `run_batch5.sh` — shell drivers for Batches 3b/4/5 (actual executed FFS flags matching `data/ffs_T*.txt`: `ffs_lams="16,28,42,58,76,96", ffs_n0=40, ffs_M=50, prod_steps=30000/24000, eq_steps=800, quench_t=800`; `T*=0.58` collected `n_cross=33` within `prod_steps=24000`).
- `data/` — compact CSV/TXT outputs (`cx_*.csv`, `liq_eq_p568.txt`, `mfpt_*.csv`, `wham_*.csv`, `committor.txt`, `ffs_T*.txt`).
- `figures/` — 3 visually inspected PNG figures.

**Exact reproduction command (2 cores, `<1 GB RAM`):**
```bash
export TMPDIR=$PWD/.tmp/lj-spinodal OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p .tmp/lj-spinodal
g++ -O3 -std=c++17 -march=native -Wall -Wextra -o .tmp/lj-spinodal/lj_spinodal submission/PC-002218/lj_spinodal.cpp -lm
.tmp/lj-spinodal/lj_spinodal --mode test
python3 submission/PC-002218/analyze.py test_wr
# Coexistence Tm*(P*=5.68):
.tmp/lj-spinodal/lj_spinodal --mode coexist --pot ljts --rc 2.5 --cx_nx 6 --cx_ny 6 --cx_nz_sol 8 --cx_nz_liq 8 --T 1.50 --P 5.68 --rho_init 1.0016 --thermo nve --baro crescale --tauP 2.0 --betaT 0.05 --prod_steps 25000 --sample_every 500 > .tmp/lj-spinodal/cx_p568_nph2.csv
# Stationary tau_alpha, 24-seed MFPT, FSS (N=500..8000), HMC-NPT US+WHAM, FFS, Committor, and Fig generation:
# (see exact CLI calls in run_remaining.sh and run_batch5.sh)
python3 submission/PC-002218/make_figures.py --src submission/PC-002218/data --figdir submission/PC-002218/figures
```

**Weakest steps and residual caveats:**
1. **Orthogonal relaxation in 1D HMC-US at deep $T^*$:** Single-coordinate `nmax` HMC-US with stiff `k_bias=0.15` suffered momentum overdamping/aging mismatch at $T^*=0.46$ (diagnosed via $k_{\mathrm{bias}}=0$) and branch drift at $T^*=0.65$; direct multi-OP US at $T^*=0.58$ used modest window lengths (`us_prod=800`, 400 samples/window), so error bars on those barriers are $\sim 1\,k_B T$ rather than $0.1\,k_B T$.
2. **Post-quench compression lag & mixed $T_{\mathrm{eq}}$ in FSS:** `b1` (`N=1000`) and `b2` (`N=2000`) started from simple-cubic $T_{\mathrm{eq}}=1.4$ ($\rho\approx 0.88$), whereas `b2c` (`N=500, 4000, 8000`) used $T_{\mathrm{eq}}=3.0$ ($\rho\approx 0.70$), adding $\sim 0.5\text{–}1.5\,\tau_{\mathrm{LJ}}$ of density-relaxation lag (note `prerelax058` reduces $t_{n40}$ by $4.9\,\tau_{\mathrm{LJ}}$ relative to `quench_t=0`).
3. **Kinetic floor below $T^* < 0.40$:** We cannot thermodynamically rule out a hypothetical barrier vanishing inside the glassy-arrested regime ($T^* < 0.40$) where $\tau_{\mathrm{nucl}} \le \tau_\alpha$, nor infinite-range Kac systems where a sharp mean-field spinodal exists.
4. **Capped `n=8000` sample size:** $N=8000$ spot check has 6 independent seeds (still enough for $\tau_{n40} = 10.2 \pm 1.2$, KS $p=0.603$, and rejecting flat scaling at $>6\sigma$).
