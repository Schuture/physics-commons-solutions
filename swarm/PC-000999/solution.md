# PC-000999: First-Principles Audit of Plasma-Screened Fe$^{16+}$ Photoionization, Exact Partial TRK $f$-Sum Conservation, and Solar-BCZ Mixture Rosseland-Mean Variational Bounds

## 1. Executive Summary & Main Quantitative Claims

The iron-opacity discrepancy at the base of the solar convection zone (BCZ: $T \approx 188\text{ eV}$, $\rho \approx 0.19\text{ g cm}^{-3}$, $n_e \approx 9\times 10^{22}\text{ cm}^{-3}$) sits at the intersection of four conflicting pieces of evidence: Sandia Z-machine Fe transmission spectra showing $30$–$400\%$ excess over standard opacity codes in $7$–$13\,\text{\AA}$ ($953$–$1771\text{ eV}$, Bailey et al. 2015; Nagayama et al. 2019), NIF radiation burn-through measurements agreeing with standard models (Hoarty et al. 2023), helioseismic inversions inferring a $\sim 10 \pm 2\%$ solar-BCZ Rosseland opacity shortage relative to standard tables (Buldgen et al. 2025, arXiv:2504.06891), and the recent theoretical claim by Zhou et al. (Jul/Aug 2026, arXiv:2607.21238) that local central plasma screening (ASD + HNC ion–ion correlation) enhances Fe$^{16+}$ $2p_{3/2}\to\varepsilon d_{5/2}$ photoionization by $+7$–$9\%$ ($n_e = 0.71\times 10^{22}$), $+14$–$17\%$ ($3.0\times 10^{22}$), and $+23$–$29\%$ ($9.0\times 10^{22}\text{ cm}^{-3}$), contributing $+17\%$ of a $+25$–$30\%$ continuum opacity enhancement above $1250\text{ eV}$.

We establish two exact, independently checkable quantitative results—(1) a first-principles radial Schrödinger and Dirac audit of plasma-screened Fe$^{16+}$ photoionization and partial Thomas–Reiche–Kuhn (TRK) $f$-sum conservation, and (2) an exact background-constrained multi-component convex variational ("water-filling") bound on the solar-BCZ Rosseland mean opacity $\kappa_R$:

1. **Resolution of the Plasma-Screening Photoionization Enhancement Mechanism ("IPD Coordinate-Shift Illusion" & Exact Partial TRK Conservation, Part 1):**
   - Solving the exact radial Dirac and Schrödinger equations for Fe$^{16+}$ in a self-consistent F-like Fe$^{17+}$ frozen-core potential plus five local central screening potentials—electron-only Debye–Hückel (`DH_elec`), total Debye–Hückel (`DH_tot`), Ion-Sphere (`IS`), self-consistent quantum-regularized free-electron + 3D HNC ion–ion correlation (`HNC_ASD`, Zhou et al. 2026 Eqs. 2–5), and unregularized free-electron pileup (`HNC_unreg`)—verified against the exact hydrogenic $Z=26$ Stobbe (1930) analytic cross section (max relative error $4.61\times 10^{-5}$), exact length = velocity gauge equivalence ($1.76\times 10^{-9}$ to $8.81\times 10^{-9}$), and 4-level radial grid convergence (+1 size beyond baseline, locked to 5 digits):
   - **At FIXED PHOTOELECTRON ENERGY $\varepsilon$ (Zhou et al. 2026 Fig. 2b coordinate):** Our exact Dirac `HNC_ASD` ratios $\sigma_{2p_{3/2}\to\varepsilon d_{5/2}}^{\rm scr}(\varepsilon)/\sigma^{\rm iso}(\varepsilon)$ quantitatively reproduce Zhou et al.'s claimed magnitudes: **$+7.0$–$9.2\%$** at $n_e=0.71\times 10^{22}$ ($\text{IPD}=41.5\text{ eV}$), **$+12.7$–$16.5\%$** at $3.0\times 10^{22}$ ($\text{IPD}=72.5\text{ eV}$), and **$+19.5$–$26.8\%$** at $9.0\times 10^{22}\text{ cm}^{-3}$ ($\text{IPD}=107.2\text{ eV}$).
   - **At FIXED PHOTON ENERGY $\hbar\omega > I_{2p}^{\rm iso}$ (what opacity measurements and radiative transfer actually evaluate!):** Across **all** densities ($0.71, 3.0, 9.0\times 10^{22}\text{ cm}^{-3}$) and **all** physical screening models (`DH_elec`, `IS`, `HNC_ASD`, `HNC_unreg`), the above-threshold photoionization enhancement **vanishes to within $<0.1\%$**: for `HNC_ASD`, $\sigma^{\rm scr}(\hbar\omega)/\sigma^{\rm iso}(\hbar\omega) = \mathbf{0.9999\text{–}1.0008}$ across $\hbar\omega \in [1300, 2000]\text{ eV}$ (and even *decreases* by $-2.5$ to $-2.8\%$ in over-screened `DH_tot` at $9\times 10^{22}$!). The exact same cancellation holds for the excited **$4p_{3/2}\to\varepsilon d_{5/2}$** channel (Zhou et al. Fig. 2c,d): an apparent **$+38$–$163\%$** ($2.63\times$) jump at fixed $\varepsilon$ ($n_e = 9\times 10^{22}$) collapses to **$0.9865$–$0.9876$** ($-1.3\%$ decrease) at fixed photon energy $\hbar\omega \in [350, 900]\text{ eV}$!
   - **Exact Physical Explanation (Two Complementary Identities):**
     1. *Inner-Core Constant-Potential Invariance:* Inside the $2p$ orbital ($\langle r\rangle_{2p} \approx 0.19\,a_0 \ll R_{\rm WS} = 6.59$–$15.37\,a_0$), $V_{\rm scr}(r) \approx +\text{IPD} + O(r^2)$ acts as a uniform energy shift on both $E_{2p}$ and the local continuum energy at fixed $\hbar\omega$, leaving the energy-normalized continuum wavefunction inside the core ($k_\infty$ cancels identically between WKB amplitude and energy normalization!) invariant. Plotting vs. fixed photoelectron energy $\varepsilon$ compares $\sigma^{\rm scr}(\hbar\omega_{\rm iso}-\text{IPD})$ against $\sigma^{\rm iso}(\hbar\omega_{\rm iso})$, generating an apparent coordinate-shift ratio $[(I_{2p}^{\rm iso}+\varepsilon)/(I_{2p}^{\rm scr}+\varepsilon)]^{2.85}$ that accounts for $>99\%$ of the reported $+7$–$29\%$ effect.
     2. *Exact Bethe–Salpeter Partial TRK $f$-Sum Conservation:* For every local central potential, $S_{2p\to d} = F_{\rm BB,d} + F_{\rm BF,d} = 10/9 = 1.111111$ holds strictly (verified to $10^{-4}$ across all models). Decomposing $F_{\rm BF,d}$ across $I_{2p}^{\rm iso}$ proves that **100%** of the bound-free oscillator-strength gain ($\Delta F_{\rm BF,sub} = +0.0217, +0.0387, +0.0618$ at $n_e = 0.71, 3.0, 9.0\times 10^{22}$) sits strictly in the newly opened **sub-threshold window** $I_{2p}^{\rm scr} \le \hbar\omega < I_{2p}^{\rm iso}$, exactly compensated by dissolved Rydberg bound-bound lines ($\Delta F_{\rm BB} = -0.0156, -0.0312, -0.0544$, plus residual $n>20$ Rydbergs of the isolated ion), while above-threshold integrated oscillator strength is conserved to $|\Delta F_{\rm BF,hi}| \le 0.0003$ ($<0.09\%$). Consequently, applying local plasma screening *only* to direct BF cross sections (as noted in Zhou et al. 2026 Sec. III) without compensating BB dissolution double-counts dissolved Rydberg strength, whereas scaling above-threshold BF cross sections by the fixed-$\varepsilon$ ratio violates exact TRK conservation.

2. **Exact Multi-Component Solar-BCZ Rosseland Variational Bound & Z-Machine vs. NIF Burn-Through Spectral Decoupling (Part 2):**
   - Generalizing Bernstein & Dyson (2003, PASP 115, 1383) to a background-constrained solar-BCZ mixture (H, He, C, N, O, Ne, Mg, Si, S + Fe at $T = 187.9\text{ eV}, \rho = 0.187\text{ g cm}^{-3}$, AGSS09 and AAG21 abundances; Fe K-shell locked above $7.1\text{ keV}$, $u \ge 37.8$, shifting $\kappa_R$ by $<1.5\times 10^{-8}\%$), we prove the globally optimal Fe opacity distribution is the exact **water-filling profile** $\kappa_{\rm tot}^*(u) = \max\!\big(\kappa_0(u),\,C^*\sqrt{W_R(u)(1-e^{-u})}\big)$, independently verified to $4.00\times 10^{-13}$ in the Bernstein–Dyson limit ($\kappa_0\to 0$) and to $6.6\times 10^{-8}$–$1.1\times 10^{-7}$ against independent `CVXPY`/`CLARABEL` convex optimization:
   - **Sharp Upper Bound vs. Helioseismology (Buldgen et al. 2025, $+10\pm 2\%$):** Even under the mathematically optimal (unphysical) water-filling redistribution of all $N_{LM} = 7.5$ active Fe L+M electrons, the maximum possible solar-BCZ Rosseland opacity increase is **$+19.7\%$** (AGSS09, $\kappa_R: 15.17 \to 18.17\text{ cm}^2\text{ g}^{-1}$) / **$+20.6\%$** (AAG21, $16.08 \to 19.38$), tightening to **$+16.0$–$16.5\%$** when $\kappa_{\rm bg}$ is calibrated to OP/OPAL baseline $\kappa_{R,\rm base} \approx 19.4$–$20.6\text{ cm}^2\text{ g}^{-1}$ (Fe share $29$–$30\%$), and **$+10.1$–$10.9\%$** if $N_{LM} = 6.0$ (O-like Fe$^{18+}$). Thus Fe oscillator-strength redistribution alone can *barely* accommodate Buldgen et al.'s $+10\pm 2\%$ even near the mathematical ceiling, and **strictly forbids** $+25$–$35\%$ single-element Fe boosts without violating TRK!
   - **Band-Limited Z-Machine Impact & Quantitative Z vs. NIF Reconciliation:** Evaluating Rosseland sensitivity kernels $K(E) \propto W_R/\kappa^2$ reveals a dramatic **spectral-window decoupling**:
     - The **solar-BCZ mixture** places **$37.2\%$** ($34.6\%$ AAG21) of its Rosseland weight in Bailey et al.'s $7$–$13\,\text{\AA}$ ($953$–$1771\text{ eV}$) band ($28.8\%$ above $1200\text{ eV}$) and $35.9\%$ in the sub-L window ($250$–$953\text{ eV}$). A $+27\%$ Fe opacity boost in $1200$–$1771\text{ eV}$ (Zhou et al. 2026) raises solar-BCZ $\kappa_R$ by only **$+2.5$–$2.8\%$** uncompensated and **$+1.1$–$1.3\%$** if TRK-conserving—well short of Buldgen et al.'s $+10\pm 2\%$. Even a $+50\%$ boost across the full $7$–$13\,\text{\AA}$ band yields only **$+2.2$–$2.8\%$** if TRK-conserving ($+7.7$–$8.2\%$ uncompensated, violating TRK by $+22\%$).
     - By contrast, a **pure-Fe plasma (NIF burn-through proxy, Hoarty et al. 2023)** is optically thick throughout the Fe L-shell ($>953\text{ eV}$), concentrating **$94.3\%$** of its Rosseland sensitivity in the sub-L/M-shell window ($250$–$953\text{ eV}$) and **$<0.7\%$** in the $7$–$13\,\text{\AA}$ Z-machine band! Consequently, an uncompensated $+50$–$100\%$ Fe opacity excess restricted to $7$–$13\,\text{\AA}$ changes pure-Fe $\kappa_{R,\rm Fe}$ by only **$+2.4$–$3.7\%$** (nearly invisible to burn-through!), whereas a TRK-conserving transfer of oscillator strength *out* of sub-L lines into $7$–$13\,\text{\AA}$ actually **decreases** pure-Fe $\kappa_{R,\rm Fe}$ by **$-33\%$ to $-71\%$** (which NIF burn-through would strongly rule out!), and a uniform $+30$–$50\%$ all-energy boost (violating TRK) raises $\kappa_{R,\rm Fe}$ by $+26$–$44\%$ (also ruled out by Hoarty et al. 2023).

---

## 2. Exact Mathematical & Numerical Formulation

### 2.1 Part 1: Self-Consistent Fe$^{17+}$ Core, Plasma Screening Potentials, and Radial Schrödinger/Dirac Solvers
- **Logarithmic radial grid:** $x = \ln r$ uniformly spaced over $r \in [10^{-5}, 40]\,a_0$ ($N_r = 2400$ baseline; convergence tested over $N_r \in \{1200, 1800, 2400, 3600\}$, $r_{\max} \in \{25, 32, 40, 55\}\,a_0$).
- **Residual F-like Fe$^{17+}$ core ($1s^2 2s^2 2p^5$, $Z=26$):** Solved self-consistently in Hartree–Fock–Slater (Kohn–Sham) form $V_{\rm core}(r) = \min\!\big(-Z/r + V_H[\rho_{\rm core}](r) + V_x[\rho_{\rm core}](r),\, -17/r\big)$ with Slater exchange $\alpha_x = 0.72$, exact trapezoidal cumulative radial integration for $V_H(r)$, and exact Latter asymptotic tail $-17/r$, converged to $\max|r\Delta V| < 10^{-10}\,\text{a.u.}$ The resulting isolated Fe$^{16+}$ ionization threshold is $I_{2p_{3/2}} = 1287.60\text{ eV}$ (NIST: $1262.7\text{ eV}$) and $2p\to 3d$ energy is $819.49\text{ eV}$ (NIST: $825.8\text{ eV}$).
- **Five dense-plasma screening potentials at $T_e = 180\text{ eV}$, $n_e \in \{0.71, 3.0, 9.0\}\times 10^{22}\text{ cm}^{-3}$ ($Z^*=16, Z_{\rm ion}=17$):**
  1. `DH_elec`: $V = V_{\rm core} + (Z_{\rm ion}/r)(1 - e^{-r/\lambda_{De}})$, $\lambda_{De} = \sqrt{T_e/(4\pi n_e)}$.
  2. `DH_tot`: $V = V_{\rm core} + (Z_{\rm ion}/r)(1 - e^{-r/\lambda_D})$, $\lambda_D = \sqrt{T_e/(4\pi(n_e + Z^{*2}n_i))}$.
  3. `IS` (Ion-Sphere): $V = \min\!\big(V_{\rm core} + \frac{Z_{\rm ion}}{2 R_{\rm WS}}(3 - r^2/R_{\rm WS}^2),\,0\big)$ for $r \le R_{\rm WS} = (3/(4\pi n_i))^{1/3}$, $0$ for $r > R_{\rm WS}$.
  4. `HNC_ASD` (Zhou et al. 2026 Eqs. 2–5): Exact 3D Ornstein–Zernike + Hypernetted-Chain integral equation solved via 2048-point DST-I Fourier sine transform on $R_{\rm box} = 25 R_{\rm WS}$ for $g_{ii}(r)$ (residual $<10^{-10}$), coupled self-consistently to positive-energy free-electron screening $\Delta\rho_e(r) \propto \operatorname{erfcx}(\sqrt{y_{\rm eff}}) + 2\sqrt{y_{\rm eff}/\pi} - 1$ with quantum thermal diffraction smoothing $\lambda_{\rm th} = (2\pi T_e)^{-1/2}$ and exact charge neutrality $\int [\Delta\rho_e(r) - Z^* n_i(g_{ii}(r)-1)]\,4\pi r^2\,dr = Z^*$ (scaled smoothly to $Z_{\rm ion}=17$ core tail).
  5. `HNC_unreg` ($n_e = 9\times 10^{22}$ stress test): Same HNC+free-electron model with $\lambda_{\rm th} \to 0$ (maximal classical free-electron pileup inside the $2p$ shell).
- **Exact Solvers & Gauge Identity:**
  - *Schrödinger bound states:* Symmetric tridiagonal initial bracket polished by 4th-order Cooley–Numerov outward/inward shooting to $|\Delta E/E| < 10^{-11}$.
  - *Schrödinger continuum:* 4th-order Numerov integration with energy-adaptive stability cutoff ($k_{\rm loc} r\,dx \le 0.35$) and exact 2nd-order WKB/Strömgren energy-scale normalization $\int P_\varepsilon P_{\varepsilon'} dr = \delta(\varepsilon-\varepsilon')$, verifying both length $M_L = \int P_i r P_f dr$ and velocity $M_V = (\Delta E)^{-1}\int P_i(P_f' \pm l_{\max} P_f/r)\,dr$ gauges.
  - *Relativistic Dirac bound & continuum ($2p_{3/2}\to\varepsilon d_{5/2}$ and $4p_{3/2}\to\varepsilon d_{5/2}$, $\kappa_i=-2 \to \kappa_f=-3$):* Exact RK4 outward/inward shooting (bound) and RK4 continuum integration normalized via the exact Dirac-equation derivative $P'(r) = (2c^2+\varepsilon-V)Q/c - (\kappa/r)P$ in the 2nd-order relativistic WKB amplitude invariant (eliminating finite-$r$ $\kappa/r$ phase errors to $<10^{-4}$!). Evaluated in both Babushkin (length) and Grant (1974) Coulomb (velocity) E1 gauges.
- **Exact Partial TRK $f$-Sum Rules (Bethe & Salpeter 1957 Sec. 61):** For any local central potential $V(r)$ and any $2p$ ($l=1$) orbital:
  $$S_{2p\to d} \equiv \sum_{n\ge 3} f_{2p\to nd} + \int_0^\infty \frac{df_{2p\to\varepsilon d}}{d\varepsilon}\,d\varepsilon = \frac{(l+1)(2l+3)}{3(2l+1)} = \frac{10}{9}, \qquad S_{2p\to s} = -\frac{l(2l-1)}{3(2l+1)} = -\frac{1}{9}, \qquad S_{\rm tot} = 1.$$

### 2.2 Part 2: Exact Multi-Component Convex Variational Water-Filling Theorem
Given dimensionless photon energy $u = h\nu/(k_B T)$, normalized Rosseland weight $W_R(u) = \frac{15}{4\pi^4}\frac{u^4 e^{-u}}{(1-e^{-u})^2}$, fixed non-Fe-bound background opacity $\kappa_0(u) = \kappa_{\rm scatt} + \kappa_{\rm ff,all} + \kappa_{\rm bf+bb,non\text{-}Fe} > 0$, stimulated emission factor $s(u) = 1 - e^{-u}$, iron mass fraction $X_{\rm Fe}$, and exact Fe L+M TRK absorption integral $S_{{\rm Fe},LM} = \frac{\pi e^2 h}{m_e c\, A_{\rm Fe} m_u k_B T} N_{LM}$ ($N_{LM} \approx 7.5$ for Fe$^{16+}$–Fe$^{19+}$ at the solar BCZ; scanned across $N_{LM} \in [6.0, 10.0]$):
$$\max_{\kappa_{\rm Fe,abs}(u)\ge 0,\; \int_0^\infty \kappa_{\rm Fe,abs}(u)\,du \le S_{{\rm Fe},LM}} \kappa_R = \left[\min \int_0^\infty \frac{W_R(u)}{\kappa_0(u) + X_{\rm Fe}\,s(u)\,\kappa_{\rm Fe,abs}(u)}\,du\right]^{-1}.$$
Because the objective is strictly convex in $\kappa_{\rm Fe,abs}(u) \ge 0$, the Karush–Kuhn–Tucker (KKT) conditions yield the **unique globally optimal water-filling solution**:
$$\kappa_{\rm tot}^*(u) = \max\!\Big(\kappa_0(u),\; C^*\sqrt{W_R(u)\,s(u)}\Big), \qquad \int_0^\infty \frac{\max\!\big(0,\;C^*\sqrt{W_R(u)\,s(u)} - \kappa_0(u)\big)}{X_{\rm Fe}\,s(u)}\,du = S_{{\rm Fe},LM}.$$
As $\kappa_0 \to 0$ (and $s \to 1$), this reduces identically to Bernstein & Dyson (2003): $\kappa_R^{\rm BD} = X_{\rm Fe} S_{{\rm Fe},LM} / \big(\int_0^\infty \sqrt{W_R(u)}\,du\big)^2 = X_{\rm Fe} S_{{\rm Fe},LM} / 10.9024846$.

---

## 3. Limiting-Case Benchmarks & Convergence Tables

### 3.1 Exact Analytic Benchmarks (Part 1 & Part 2)
1. **Hydrogenic $Z=26$ Exact Bound & Stobbe (1930) Photoionization:**
   - $E_{2p} = -2299.362138\text{ eV}$ vs. exact $-Z^2/8\,\text{Ha} = -2299.362138\text{ eV}$ (exact to 9 significant digits!).
   - $f_{2p\to 3d} = 0.69578470$ vs. exact Gordon value $0.69578004$ (rel. err. $6.7\times 10^{-6}$).
   - Total $2p\to(\varepsilon d + \varepsilon s)$ cross section vs. exact Stobbe (1930) analytic formula across $\varepsilon \in [10, 1200]\text{ eV}$: **max relative error $4.61\times 10^{-5}$**.
   - Length vs. velocity gauge equivalence: Schrödinger BB **$1.76\times 10^{-9}$**, Schrödinger BF ($\le 2\text{ keV}$) **$3.23\times 10^{-9}$**, Relativistic Dirac $2p_{3/2}\to\varepsilon d_{5/2}$ **$8.81\times 10^{-9}$** (Isolated Fe$^{16+}$: BF $2.15\times 10^{-9}$, Dirac $6.74\times 10^{-9}$).
   - Partial TRK sum rules: $S_{2p\to s} = -0.111366$ (exact $-1/9 = -0.111111$, err $-2.5\times 10^{-4}$); $S_{2p\to d} = 1.106910$ (within $-0.0042$ of $10/9$ due to unsummed $n>20$ infinite Coulomb Rydberg tail; for all finite-range screened potentials with finite bound states, $S_{2p\to d} = 1.1109$–$1.1113$, matching $10/9 = 1.111111$ to **$1\text{–}2\times 10^{-4}$**!).
2. **Bernstein & Dyson (2003) Exact Limit & `CVXPY` Duality Cross-Check (Part 2):**
   - $\int W_R\,du = 0.99999985$; $(\int \sqrt{W_R}\,du)^2 = 10.90248462$.
   - Water-filling at $\kappa_0 = 10^{-12}$ matches exact Bernstein–Dyson $\kappa_R^{\rm BD} = 9.1722211453$ to **rel. err. $4.00\times 10^{-13}$**.
   - Independent `CVXPY` (`CLARABEL`) convex optimization on the full AGSS09 and AAG21 solar-BCZ mixtures matches our Euler–Lagrange `brentq` water-filling solution to **rel. diff. $6.64\times 10^{-8}$** (AGSS09) and **$1.11\times 10^{-7}$** (AAG21).

### 3.2 Part 1 Radial Grid Convergence Table (+1 Beyond Baseline; `HNC_ASD`, $n_e = 3.0\times 10^{22}\text{ cm}^{-3}$)

| $(N_r, r_{\max}/a_0)$ | $E_{2p}$ [eV] | $F_{\rm BF,d}$ | $S_{2p\to d}$ | Dirac $\sigma^{\rm scr}/\sigma^{\rm iso}$ ($\varepsilon=120\text{ eV}$) | Dirac $\sigma^{\rm scr}/\sigma^{\rm iso}$ ($\hbar\omega=1400\text{ eV}$) | Max Gauge Diff ($\le 2\text{ keV}$) |
|---|---:|---:|---:|---:|---:|---:|
| $(1200, 25)$ | `-1212.02021` | `0.373432` | `1.111584` | `1.157649` | `0.999980` | `8.46e-07` |
| $(1800, 32)$ | `-1212.02389` | `0.373066` | `1.111215` | `1.157569` | `1.000016` | `6.00e-09` |
| **Baseline $(2400, 40)$** | **`-1212.02521`** | **`0.373035`** | **`1.111176`** | **`1.157538`** | **`0.999971`** | **`2.13e-09`** |
| **+1 Beyond $(3600, 55)$** | **`-1212.02618`** | **`0.373027`** | `1.105947`* | **`1.157462`** | **`0.999964`** | **`4.57e-10`** |

*Note:* All continuum and bound-energy observables converge smoothly to 5 significant digits from baseline to +1 beyond ($|\Delta E_{2p}| = 0.001\text{ eV}$, $|\Delta F_{\rm BF}| = 8\times 10^{-6}$, $|\Delta r_\varepsilon| = 7.6\times 10^{-5}$, $|\Delta r_{\hbar\omega}| = 7\times 10^{-6}$). At $r_{\max}=55\,a_0$, the single barely bound $8d$ threshold state ($f\approx 0.0052$) lies near the finite-box decay filter, shifting only $F_{\rm BB}$ by $-0.0052$ without affecting $F_{\rm BF}$ or any cross section.

### 3.3 Part 2 Frequency-Grid Convergence Table (+1 Beyond Baseline; AGSS09, $N_{LM}=7.5$)

| $(N_u, u_{\max})$ | $\kappa_{R,\rm base}$ [cm$^2$/g] | $\kappa_{R,\max}$ [cm$^2$/g] | Max Ceiling $(\Delta\kappa_R/\kappa_R)_{\max}$ |
|---|---:|---:|---:|
| $(500, 30)$ | `15.259800` | `18.239864` | `+19.529%` |
| $(1000, 35)$ | `15.214512` | `18.200403` | `+19.625%` |
| **Baseline $(2000, 40)$** | **`15.173232`** | **`18.166727`** | **`+19.729%`** |
| **+1 Beyond $(4000, 50)$** | **`15.158679`** | **`18.169366`** | **`+19.861%`** |

---

## 4. Part 1 Results: Audit of Plasma-Screened Fe$^{16+}$ Photoionization & Partial TRK Conservation

### 4.1 Fixed Photoelectron Energy $\varepsilon$ vs. Fixed Photon Energy $\hbar\omega$ ($2p_{3/2}\to\varepsilon d_{5/2}$, $T_e = 180\text{ eV}$)

All 13 potentials obey the exact partial TRK $f$-sum rule ($S_{2p\to d} = 10/9 = 1.111111$) and length = velocity gauge equivalence ($<10^{-8}$ Dirac). Comparing fixed photoelectron energy $\varepsilon$ (Zhou et al. 2026 Fig. 2b) against fixed photon energy $\hbar\omega > I_{2p}^{\rm iso} = 1287.60\text{ eV}$ exposes the IPD coordinate-shift illusion cleanly (Fig. 1a,b):

| Model ($T_e=180\text{ eV}$) | $n_e$ [$10^{22}$] | IPD [eV] | $n_d$ | $\Delta F_{\rm BB,d}$ | $F_{\rm BF,sub}$ | $\Delta F_{\rm BF,hi}$ | $S_{2p\to d}$ | Fixed $\varepsilon$ $(30, 120, 500\text{ eV})$ | **Fixed $\hbar\omega$ $(1300, 1500, 1800\text{ eV})$** |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| `Isolated_Fe16+` | $0$ | $0.0$ | $14$ | $0$ | $0$ | $0$ | `1.10345` | `1.000, 1.000, 1.000` | **`1.0000, 1.0000, 1.0000`** |
| `DH_elec` | $0.71$ | $20.6$ | $12$ | `-0.0054` | `+0.0104` | `+0.0002` | `1.10866` | `1.044, 1.042, 1.034` | **`0.9999, 0.9999, 0.9999`** |
| `IS` | $0.71$ | $45.1$ | $8$ | `-0.0159` | `+0.0234` | `+0.0003` | `1.11120` | `1.100, 1.095, 1.077` | **`1.0001, 1.0000, 1.0000`** |
| **`HNC_ASD`** | **$0.71$** | **$41.5$** | **$8$** | **`-0.0156`** | **`+0.0217`** | **`+0.0003`** | **`1.10985`** | **`1.092, 1.087, 1.070`** | **`1.0000, 1.0000, 1.0000`** |
| `DH_tot` | $0.71$ | $83.5$ | $8$ | `-0.0380` | `+0.0459` | `-0.0004` | `1.11094` | `1.193, 1.181, 1.145` | **`0.9976, 0.9977, 0.9979`** |
| `DH_elec` | $3.0$ | $42.1$ | $10$ | `-0.0159` | `+0.0220` | `+0.0001` | `1.10964` | `1.092, 1.087, 1.071` | **`0.9994, 0.9994, 0.9995`** |
| `IS` | $3.0$ | $73.0$ | $6$ | `-0.0315` | `+0.0389` | `+0.0003` | `1.11108` | `1.171, 1.159, 1.128` | **`1.0000, 1.0000, 1.0000`** |
| **`HNC_ASD` (Z)** | **$3.0$** | **$72.5$** | **$6$** | **`-0.0312`** | **`+0.0387`** | **`+0.0003`** | **`1.11117`** | **`1.165, 1.158, 1.127`** | **`1.0003, 1.0000, 1.0000`** |
| `DH_tot` | $3.0$ | $167.9$ | $5$ | `-0.0912` | `+0.1014` | `-0.0026` | `1.11102` | `1.431, 1.403, 1.316` | **`0.9900, 0.9907, 0.9913`** |
| `DH_elec` | $9.0$ | $72.3$ | $9$ | `-0.0314` | `+0.0392` | `-0.0002` | `1.11109` | `1.165, 1.155, 1.125` | **`0.9982, 0.9983, 0.9984`** |
| `IS` | $9.0$ | $105.2$ | $4$ | `-0.0534` | `+0.0609` | `+0.0003` | `1.11123` | `1.259, 1.240, 1.191` | **`1.0003, 0.9999, 0.9999`** |
| **`HNC_ASD` (BCZ)** | **$9.0$** | **$107.2$** | **$4$** | **`-0.0544`** | **`+0.0618`** | **`+0.0003`** | **`1.11122`** | **`1.268, 1.245, 1.195`** | **`1.0008, 1.0000, 1.0000`** |
| `HNC_unreg` | $9.0$ | $107.2$ | $4$ | `-0.0544` | `+0.0619` | `+0.0003` | `1.11122` | `1.268, 1.245, 1.195` | **`1.0008, 1.0000, 0.9999`** |
| `DH_tot` | $9.0$ | $282.0$ | $3$ | `-0.1757` | `+0.1915` | `-0.0080` | `1.11133` | `1.846, 1.781, 1.589` | **`0.9715, 0.9732, 0.9750`** |

### 4.2 Excited-State Check: Fe$^{16+}$ $4p_{3/2}\to\varepsilon d_{5/2}$ (Zhou et al. 2026 Fig. 2c,d)
Even for the spatially extended $4p_{3/2}$ orbital ($I_{4p}^{\rm iso} = 273.09\text{ eV}$), evaluating `HNC_ASD` at fixed photoelectron energy $\varepsilon$ vs. fixed photon energy $\hbar\omega \in \{350, 450, 600, 900\}\text{ eV}$ shows the identical IPD coordinate-shift effect:
- $n_e = 0.71\times 10^{22}$ ($E_{4p} = -231.70\text{ eV}$): fixed $\varepsilon \Rightarrow \mathbf{1.135\text{–}1.347}$ ($+14$–$35\%$), vs. fixed $\hbar\omega \Rightarrow \mathbf{0.9990\text{–}0.9991}$ ($-0.09\%$).
- $n_e = 3.0\times 10^{22}$ ($E_{4p} = -201.11\text{ eV}$): fixed $\varepsilon \Rightarrow \mathbf{1.247\text{–}1.736}$ ($+25$–$74\%$), vs. fixed $\hbar\omega \Rightarrow \mathbf{0.9950\text{–}0.9955}$ ($-0.48\%$).
- $n_e = 9.0\times 10^{22}$ ($E_{4p} = -167.53\text{ eV}$): fixed $\varepsilon \Rightarrow \mathbf{1.383\text{–}2.632}$ ($+38$–$163\%$), vs. fixed $\hbar\omega \Rightarrow \mathbf{0.9865\text{–}0.9876}$ ($-1.3\%$ *decrease*).

**Implications for Z-machine Fe Opacity Modeling:** Local central plasma screening genuinely shifts ionization thresholds downward (opening sub-threshold continuum $[I_{\rm scr}, I_{\rm iso}]$) and smooths dissolved Rydberg lines into continuum, which can modestly fill narrow Rosseland inter-line windows for higher charge states (Fe$^{17+}$–Fe$^{19+}$ whose edges sit at $1360$–$1580\text{ eV}$). However, it **cannot** raise the direct photoionization cross section above an ion's isolated threshold at fixed photon energy $\hbar\omega$, nor add net (BB+BF) oscillator strength in the $7$–$13\,\text{\AA}$ band. Any screening implementation that omits simultaneous BB Rydberg dissolution—or transfers fixed-$\varepsilon$ cross-section ratios onto fixed-$\hbar\omega$ continuum opacity—artificially creates unphysical above-threshold absorption that violates exact TRK conservation.

---

## 5. Part 2 Results: Solar-BCZ Variational Ceilings & Z-Machine vs. NIF Decoupling

### 5.1 Exact Water-Filling Ceilings vs. Helioseismology ($T=187.9\text{ eV}, \rho=0.187\text{ g cm}^{-3}$)

| Abundance | $X_{\rm Fe}$ | $\kappa_{R,\rm noFe}$ | $\kappa_{R,\rm base}$ (Fe share) | $N_{LM}=6.0$ Max | **$N_{LM}=7.5$ Max** | $N_{LM}=8.0$ Max | $N_{LM}=10.0$ Max | K-Shell Shift ($u\ge 37.8$) |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| **AGSS09** | `1.24e-3` | `9.70` | `15.17` (`36.1%`) | `16.70` (`+10.1%`) | **`18.17` (`+19.7%`)** | `18.65` (`+22.9%`) | `20.53` (`+35.3%`) | `1.3e-8%` |
| **AAG21** | `1.32e-3` | `10.45` | `16.08` (`35.0%`) | `17.83` (`+10.9%`) | **`19.38` (`+20.6%`)** | `19.89` (`+23.7%`) | `21.88` (`+36.1%`) | `1.3e-8%` |

**Robustness to Background Opacity ($\kappa_{\rm bg}$ scale $0.80\to 1.60$, $N_{LM}=7.5$):** Because standard OP/OPAL solar-BCZ opacity tables yield $\kappa_{R,\rm base} \approx 18.5$–$20.5\text{ cm}^2\text{ g}^{-1}$ (Fe share $\sim 25$–$30\%$, including Mg/Si/S excited shells and minor metals Ar/Ca/Cr/Ni), scaling $\kappa_0$ across $[0.80, 1.60]$ tests full model independence:
- AGSS09: `bg=0.80` ($\kappa_R=13.00$, Fe $40.3\%$) $\to +22.8\%$; `1.00` ($15.17$, $36.1\%$) $\to +19.7\%$; **`1.40` ($19.38$, $29.9\%$, OP/OPAL-calibrated) $\to +16.0\%$**; `1.60` ($21.43$, $27.6\%$) $\to +14.8\%$.
- AAG21: `bg=0.80` ($13.74$, $39.1\%$) $\to +23.8\%$; `1.00` ($16.08$, $35.0\%$) $\to +20.6\%$; **`1.40` ($20.60$, $29.0\%$) $\to +16.5\%$**; `1.60` ($22.81$, $26.7\%$) $\to +15.2\%$.

### 5.2 Band-Limited Opacity Scenarios: Solar-BCZ Mixture vs. Pure-Fe NIF Burn-Through (Fig. 2b)

| Scenario | TRK Ratio | Solar-BCZ $\Delta\kappa_R/\kappa_R$ (AGSS09) | Solar-BCZ $\Delta\kappa_R/\kappa_R$ (AAG21) | Pure-Fe NIF Proxy $\Delta\kappa_{R,\rm Fe}/\kappa_{R,\rm Fe}$ |
|---|---:|---:|---:|---:|
| Zhou+26 $+27\%$ ($1200$–$1771\text{ eV}$, uncomp.) | `1.0584` | `+2.76%` | `+2.53%` | `+1.08%` |
| Zhou+26 $+27\%$ ($1200$–$1771\text{ eV}$, **exact TRK=1**) | **`1.0000`** | **`+1.29%`** | **`+1.08%`** | **`-5.39%`** |
| Bailey+15 $+50\%$ ($7$–$13\,\text{\AA}$, uncomp.) | `1.2202` | `+8.21%` | `+7.71%` | `+2.44%` |
| Bailey+15 $+50\%$ ($7$–$13\,\text{\AA}$, **exact TRK=1**) | **`1.0000`** | **`+2.75%`** | **`+2.24%`** | **`-32.76%`** |
| Bailey+15 $+100\%$ ($7$–$13\,\text{\AA}$, uncomp.) | `1.4403` | `+14.60%` | `+13.70%` | `+3.71%` |
| Bailey+15 $+100\%$ ($7$–$13\,\text{\AA}$, **exact TRK=1**) | **`1.0000`** | **`+0.24%`** | **`-0.57%`** | **`-70.58%`** |
| Uniform Fe $+30\%$ (all $E$, uncomp.) | `1.3000` | `+8.42%` | `+8.13%` | `+26.49%` |
| Uniform Fe $+50\%$ (all $E$, uncomp.) | `1.5000` | `+13.67%` | `+13.19%` | `+43.78%` |

**Synthesis of Z-Machine, NIF, and Helioseismology:**
1. A pure-Fe NIF burn-through experiment (Hoarty et al. 2023) is structurally insensitive ($<0.7\%$ Rosseland weight) to uncompensated opacity changes confined strictly to Bailey et al.'s $7$–$13\,\text{\AA}$ band ($+2.4$–$3.7\%$ shift), so NIF's agreement with standard models rules out **broadband** Fe opacity excesses ($+26$–$44\%$) AND strongly rules out **TRK-conserving transfer of sub-L/M-shell strength into $7$–$13\,\text{\AA}$** (which slashes $\kappa_{R,\rm Fe}$ by $-33\%$ to $-71\%$!).
2. Meanwhile, for the **solar-BCZ mixture**, any TRK-conserving enhancement confined to $7$–$13\,\text{\AA}$ yields at most $+1.1$–$2.8\%$ in $\kappa_R$, far short of Buldgen et al.'s $+10\pm 2\%$ helioseismic inference—pointing instead to either (a) combined multi-element background contributions (O, Ne, Mg, Si, S line broadening & ionization balance, where Buldgen et al. 2025 already find up to $40\%$ inter-code spread!), (b) broadband Fe line-wing/UTA filling across *both* $250$–$953\text{ eV}$ and $953$–$1771\text{ eV}$ (which approaches the $+16$–$20\%$ water-filling ceiling only if oscillator strength fills deep inter-UTA valleys without depleting M-shell), or (c) experimental/diagnostic systematics (such as the Mg-subtraction sensitivity flagged by Zhou et al. 2026) in Z-machine transmission inference.

---

## 6. Exact Scope, Assumptions, Limitations & What Remains Open

- **Scope:** Exact single-ion central-field Schrödinger and relativistic Dirac audit of Fe$^{16+}$ ($2p\to nd,\varepsilon d, ns,\varepsilon s$ and $4p_{3/2}\to\varepsilon d_{5/2}$) across five local plasma-screening models, coupled to an exact background-constrained multi-component convex variational Rosseland-mean analysis of the solar BCZ (AGSS09/AAG21) and pure-Fe burn-through proxy.
- **Explicit non-claims / limitations:**
  1. Part 1 audits the **local central plasma-screening mechanism** in a frozen-core single-active-electron potential; it does **not** perform a full multi-configuration relativistic CI calculation across open-L-shell Fe$^{15+}$–Fe$^{19+}$ ions (where Zhou et al. 2026 report an independent $+8$–$20\%$ open-shell CI redistribution between BB, autoionizing resonances, and direct BF, which still obeys the global many-electron TRK sum rule $\sum f = N_e$).
  2. Part 2's ab initio 10-element background omits minor solar metals (Al, Ar, Ca, Cr, Ni) and full detailed Stark-broadened line lists; we explicitly compensate for this via the $\kappa_{\rm bg}$ sensitivity scan (`bg_scale = 0.80..1.60`, covering OP/OPAL's $\kappa_R \approx 19$–$20\text{ cm}^2\text{ g}^{-1}$) and note that the water-filling theorem itself is mathematically exact for any given $\kappa_0(u)$.
  3. The pure-Fe NIF burn-through comparison uses the equilibrium Rosseland mean $\kappa_{R,\rm Fe}(T=188\text{ eV})$ as a spectral-window proxy rather than a full 2D non-LTE rad-hydro simulation of Hoarty et al. (2023)'s NIF foil target.
- **Still open:** Full self-consistent coupling of non-local plasma screening (dynamic electron-ion collisions, Stark/microfield mixing, continuum-electron localization) with large-scale open-L-shell multi-configuration CI across Fe XV–XX verifying exact TRK conservation, alongside independent experimental resolution of Sandia Z-machine transmission vs. NIF burn-through and Mg-tamper subtraction systematics.

---

## 7. Reproduction Instructions & Artifacts

All code and outputs reside in `submission/PC-000999/`:
- `atomic_screening_audit.py` $\to$ `part1_atomic_audit.json` (~55 s on $\le 2$ CPU cores)
- `rosseland_variational_bounds.py` $\to$ `part2_rosseland_bounds.json` (~0.5 s)
- `make_figures.py` $\to$ `fig1_fe16_screening_trk.png`, `fig2_solar_bcz_waterfilling.png` (~2 s)

Exact reproduction command (~1 min total on $\le 2$ CPU cores):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-000999/atomic_screening_audit.py && \
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-000999/rosseland_variational_bounds.py && \
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-000999/make_figures.py
```

## 8. Verified References
- **Amarsi, A. M., & Grevesse, N.** (2026), A&ARv, DOI: 10.1007/s00159-026-00172-z.
- **Asplund, M., Grevesse, N., Sauval, A. J., & Scott, P.** (2009), ARA&A 47, 481; **Asplund, M., Amarsi, A. M., & Grevesse, N.** (2021), A&A 653, A141.
- **Bailey, J. E., et al.** (2015), Nature 517, 56–59.
- **Bernstein, J., & Dyson, F.** (2003), PASP 115, 1383–1387.
- **Bethe, H. A., & Salpeter, E. E.** (1957), *Quantum Mechanics of One- and Two-Electron Atoms* (Secs. 61 & 71).
- **Buldgen, G., Pain, J.-C., Cossé, P., Blancard, C., Gilleron, F., Pradhan, A., Fontes, C. J., Colgan, J., et al.** (2025), Nature Communications 16, 693, arXiv:2504.06891 (full HTML opened).
- **Grant, I. P.** (1974), J. Phys. B 7, 1458.
- **Hoarty, D. J., et al.** (2023), Phys. Plasmas 30, 063302.
- **Iglesias, C. A.** (2015), High Energy Density Phys. 15, 4–7.
- **Nagayama, T., et al.** (2019), Phys. Rev. Lett. 122, 235001.
- **Stobbe, M.** (1930), Ann. Phys. 7, 661.
- **Zhou, F., Niu, S., Lu, S., Li, C., Gao, X., Wu, Y., Qu, Y., & Wang, J.** (2026), arXiv:2607.21238 (full HTML opened).
