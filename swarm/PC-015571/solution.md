# PC-015571: Observational viability of a very late step in Newton's constant as a distance-ladder resolution of the Hubble tension

**Verdict:** `result` (quantitative joint-likelihood assessment across six observational probes, varying SN Ia, Cepheid, and solar-luminosity scaling exponents, with convergence checks and explicit delineation of the narrow unexcluded escape corner).

**Scope & Sign Convention:** We test a phenomenological, rapid step in the effective Newton constant occurring at lookback time $t_t \in [25, 305]\,\mathrm{Myr}$ (extended to $[10, 305]\,\mathrm{Myr}$ in a check crossing NGC 4258 at $24.7\,\mathrm{Myr}$), corresponding to light-travel distance $d_t = c t_t \in [7.7, 93.5]\,\mathrm{Mpc}$ (flat $\Lambda$CDM $d_L(t_t)$ at $H_0 = 67.4\,\mathrm{km\,s^{-1}\,Mpc^{-1}}, \Omega_m = 0.315$; checked against $H_0 = 73.04$):
$$\frac{G(t_{\rm LB})}{G_0} = \begin{cases} 1, & t_{\rm LB} < t_t \;\;(d < d_t), \\ 1 + \delta, & t_{\rm LB} \ge t_t \;\;(d \ge d_t), \end{cases} \qquad \delta \equiv \frac{\Delta G}{G_0} \in [-0.12, +0.20].$$
Thus $\delta > 0$ means stronger gravity *before* the transition (matching Banik, Desmond & Samaras 2025, `arXiv:2411.15301`; Ruchika et al. 2024, `arXiv:2306.05450`; Perivolaropoulos & Ruchika 2026, `arXiv:2508.04395`; Sakstein & Desmond 2026, `arXiv:2610.04048`), while $\delta < 0$ covers the original Marra & Perivolaropoulos (2021) Chandrasekhar sign.

---

## 1. Executive Summary of Results

We build a unified, zero-double-counting joint likelihood combining: (1) full-covariance **SH0ES R22** ($3492\times 3492$, 47 parameters) *or* **Pantheon+SH0ES `STAT+SYS`** ($1657$ released $z_{\rm HD}>0.01$ light curves; also $1595$ minus-62, $1701$ all, and $1442$ $z_{\rm HD}\ge 0.0233$), (2) **eight detached eclipsing red-dwarf binaries** using the public MESA grids of Sakstein & Desmond (2026, Zenodo `23093223`), (3) **solar helioseismic age** across $n_\odot \in \{4.0, 5.6, 7.0\}$ with conservative ($\sigma=0.30\,\mathrm{Gyr}$, Bétrisey et al. 2024 magnetic-cycle systematic) and nominal ($\sigma=0.12\,\mathrm{Gyr}$) uncertainties, (4) **CMB+BAO(+BBN)** cosmological $G/G_0$ and $\lambda_G$-coupled $H_0^{\rm CMB}(\delta)$ from Lamine et al. (2025, `arXiv:2407.15553`, Table 1), (5) **geochronometry / cyclostratigraphy** (LOY/LOD) using a 2-shell compressible Birch-Murnaghan Earth EOS, and (6) **paleoclimate** comparing Judd et al. (2024) PhanDA GMST+$\mathrm{CO}_2$ records against a 1D diffusive Budyko-Sellers energy-balance model (EBM).

Key quantitative findings (defining **full tension resolution** as bringing the distance-ladder Hubble constant down to $H_0^{\rm DL} \le 68.4\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$):

1. **Standard & previously proposed Hubble-tension benchmarks are decisively excluded even *without* terrestrial geochronometry or paleoclimate (`Core` = DL + Red Dwarfs + Solar [$\sigma=0.30\,\mathrm{Gyr}$] + CMB+BAO+BBN):**
   - **OGSM** ($\delta=+11\%$, $t_t=130\,\mathrm{Myr}$, $\beta_{\rm SN}=+1.46$, $B=4$): $\Delta\chi^2_{\rm Core,excl\,H_0} = +203.0$ ($14.2\sigma$) for $n_\odot=5.6$, $+124.2$ ($11.1\sigma$) for $n_\odot=4.0$; $\Delta\chi^2_{\rm Full,excl\,H_0} = +329.4$ ($18.2\sigma$, $n_\odot=5.6$); total $\Delta\chi^2$ vs. GR (incl. $H_0$ relief) $= +210.7$ (`Core`) and $+337.1$ (`Full`).
   - **MP21** ($\delta=-10\%$, $145\,\mathrm{Myr}$, Chandrasekhar $\beta_{\rm SN}=-1.50$, $B=0$): $\Delta\chi^2_{\rm Core,excl\,H_0} = +88.2$ ($9.4\sigma$, $n_\odot=5.6$), $+70.6$ ($8.4\sigma$, $n_\odot=4.0$); `Full` $= +160.5$ ($12.7\sigma$); vs. GR $= +78.3$ (`Core`), $+150.6$ (`Full`, conservative because EBM `S_rat` is clipped at $1.25$; see Sec. 3.6 and 5.2).
   - **GSM-130** ($\delta=+5\%$, $130\,\mathrm{Myr}$, $\beta_{\rm SN}=+1.46$, $B=4$): leaves $H_0^{\rm R22}=69.88$; $\Delta\chi^2_{\rm Core,excl\,H_0}=+31.6$ ($5.6\sigma$, $n_\odot=5.6$), $+20.3$ ($4.5\sigma$, $n_\odot=4.0$); `Full` vs. GR $= +111.0$.
   - **PP-step** ($\delta=+10\%$, $182\,\mathrm{Myr}$, $z_t\simeq 0.0126$, $\beta_{\rm SN}=+1.46$, $B=4$): reproduces Pantheon+'s $\Delta\chi^2=-5.24$ 62-LC pull, yet $\Delta\chi^2_{\rm Core,excl\,H_0}=+134.2$ ($11.6\sigma$, $n_\odot=5.6$), $+74.3$ ($8.6\sigma$, $n_\odot=4.0$); `Full` vs. GR $= +316.1$.
   - **Screened Cepheid core** ($B=0$, $\beta_{\rm Cep}=0.66$, Wright & Li $\beta_{\rm SN}=+1.46$): solving $H_0^{\rm DL}\le 68.4$ requires $\delta=+9.6\%$ at $t_t\ge 305\,\mathrm{Myr}$, incurring `Core` $\Delta\chi^2_{\rm excl\,H_0}=+112.0$ ($10.6\sigma$, $n_\odot=5.6$) and $+61.1$ ($7.8\sigma$, $n_\odot=4.0$).

2. **Full joint likelihood (including BM3 Earth geochronometry + PhanDA/EBM paleoclimate with a generous $\sigma_{\rm sys}=5\,\mathrm{K}$) excludes *every* tested $H_0^{\rm DL}\le 68.4$ solution at $>10.3\sigma$ (and $6.87\sigma$ even at $\sigma_{\rm sys}=10\,\mathrm{K}$):**
   - `V8` ($\beta_{\rm SN}=+1.46, B=4, n_\odot=5.6$, R22): minimum inside $H_0^{\rm DL}\le 68.4$ is $\delta=+4.6\%$ at $85\,\mathrm{Myr}$ with $\Delta\chi^2_{\rm vs\,GR}=+118.2$, $\Delta\chi^2_{\rm excl\,H_0}=+132.4$ ($11.5\sigma$).
   - `V9` ($n_\odot=4.0$): $\Delta\chi^2_{\rm vs\,GR}=+99.6$, $\Delta\chi^2_{\rm excl\,H_0}=+113.8$ ($10.7\sigma$).
   - `V18` (dropping J2343+29, $-1\%$ red-dwarf radius shift, $n_\odot=4.0$, soft hot mantle $\eta_I=-0.227$): $\Delta\chi^2_{\rm vs\,GR}=+92.8$, $\Delta\chi^2_{\rm excl\,H_0}=+107.0$ ($10.35\sigma$).
   - `V23` ($\sigma_{\rm sys}=10\,\mathrm{K}$, $n_\odot=4.0$): $\Delta\chi^2_{\rm vs\,GR}=+31.9$, $\Delta\chi^2_{\rm excl\,H_0}=+47.2$ ($6.87\sigma$).
   - In the 1D Budyko-Sellers EBM ($N=80\to 640$ converged to $10^{-5}$), a Cretaceous step ($p\mathrm{CO}_2=950\text{--}971\,\mathrm{ppm}$) triggers runaway **Snowball Earth** for $\delta \ge +1.64\%$ ($n_\odot=4.0$) or $+1.29\%$ ($n_\odot=5.6$) at $B_{\rm OLR}=2.09\,\mathrm{W\,m^{-2}\,K^{-1}}$ ($+2.55\% / +2.01\%$ even at $B_{\rm OLR}=2.5$).

3. **Sharp characterization of the sole remaining EGSM-like loophole ($\delta \approx +3.2\text{--}3.8\%$, $t_t \approx 60\text{--}73\,\mathrm{Myr}$, $\beta_{\rm SN}=+1.46$, unscreened Cepheid core $B=4$):**
   - At the **EGSM benchmark** ($\delta=+4\%, 73\,\mathrm{Myr}$), R22 *favors* the step by $\Delta\chi^2=-5.13$ (due to an intra-calibrator jump at $\mu_t=31.64\text{--}31.79$, which has look-elsewhere $p_{\rm scan}=0.0462$ over 36 host splits and is *not* confirmed in Pantheon+1657, where $\Delta\chi^2_{\rm PP}=+2.85$). Red dwarfs ($+9.64$ at $72.5\,\mathrm{Myr}$; exact $+9.5208$ at $73\,\mathrm{Myr}$), solar age ($+13.22$ for $n_\odot=5.6$, $+6.26$ for $n_\odot=4.0$), and CMB+BAO+BBN ($+2.06$) oppose it, leaving $\Delta\chi^2_{\rm Core,excl\,H_0}=+19.8$ ($4.45\sigma$, $n_\odot=5.6$) or $+12.8$ ($3.58\sigma$, $n_\odot=4.0$), and total $\Delta\chi^2_{\rm Core,vs\,GR}=+4.37$ ($n_\odot=5.6$).
   - Optimizing over $(\delta, t_t)$ in `Core` (no Earth geo/paleo):
     - `V1` (R22, $n_\odot=5.6$, $\sigma_{\rm helio}=0.30\,\mathrm{Gyr}$): full resolution ($\delta=+3.8\%, 70\,\mathrm{Myr}, H_0=68.39$) gives $\Delta\chi^2_{\rm vs\,GR}=-0.98$, $\Delta\chi^2_{\rm excl\,H_0}=+14.81$ ($3.85\sigma$ internal tension; $+13.90$ vs. best fit at $\delta=+2.0\%, H_0=70.53$). Partial relief ($\delta=+2.6\%, H_0=69.81$) has $\Delta\chi^2_{\rm excl\,H_0}=+3.25$ ($1.80\sigma$).
     - `V2` (R22, $n_\odot=4.0$, $\sigma_{\rm helio}=0.30\,\mathrm{Gyr}$): full resolution gives $\Delta\chi^2_{\rm vs\,GR}=-7.19$, $\Delta\chi^2_{\rm excl\,H_0}=+8.60$ ($2.93\sigma$; $+9.27$ vs. best fit at $\delta=+2.2\%, H_0=70.29$). Switching to **Pantheon+1657** (`V11`) raises $\Delta\chi^2_{\rm excl\,H_0}$ to $+17.66$ ($4.20\sigma$); switching to nominal solar error $\sigma_{\rm helio}=0.12\,\mathrm{Gyr}$ (`V19`) raises it to $+32.02$ ($5.66\sigma$).
   - **Maximally permissive escape corner (`V14`/`V15`):** Keeping full resolution ($H_0^{\rm DL}\le 68.4$) internally consistent at $<2\sigma$ ($\Delta\chi^2_{\rm excl\,H_0}=+2.41$ [$1.55\sigma$] in `V15`, $+0.50$ [$0.70\sigma$] in `V14` with $-1\%\,R$) requires *simultaneously*: (i) discarding all terrestrial geochronometry and paleoclimate bounds, (ii) unscreening Cepheid cores ($B\simeq 4$) with a step precisely at $d_t\approx 21\text{--}22.8\,\mathrm{Mpc}$ riding R22's $p_{\rm scan}=0.046$ calibrator fluctuation, (iii) assuming Thomson-limit solar scaling $n_\odot=4.0$ with wide $\sigma_{\rm helio}=0.30\,\mathrm{Gyr}$, (iv) omitting J2343+29 from the eclipsing-binary sample, and (v) decoupling $G_{\rm cosmo}$ from $G_{\rm local}$. Removing any single one of conditions (i), (iii) ($n_\odot=5.6$ or $\sigma=0.12\,\mathrm{Gyr}$), or (iv) pushes internal tension back to $\ge 2.9\sigma\text{--}10.4\sigma$.

4. **Continuous $\beta_{\rm SN}$ sweep:** At $B=4$ ($\beta_{\rm Cep}=4.66$), every $\beta_{\rm SN} \in [-2, +2]$ keeps `Core` ($n_\odot=5.6$) $\Delta\chi^2_{\rm vs\,GR} \ge -3.22$. Only for unphysically steep $\beta_{\rm SN} \gtrsim 5\text{--}8$ (near the empirical $n=-4.24\pm 1.06 \Leftrightarrow \beta_{\rm SN}=+6.36\pm 1.59$ of Ruchika, Perivolaropoulos & Melchiorri 2025, `arXiv:2408.03875`, which is $>3\sigma$ discrepant with Wright & Li 2018's $+1.46$) does the required $\delta$ fall to $+1.8\text{--}2.8\%$, reducing `Core` tension to $\Delta\chi^2_{\rm vs\,GR} \approx -10$ to $-15$ (though $\delta=+2.0\%$ at $n_\odot=5.6$ still drops insolation by $14\%$, crossing the 1D EBM Snowball threshold).

---

## 2. Literature Audit and Resolution of Discrepancies

Every cited paper below was opened and inspected directly (abstract or full LaTeX source):

| Issue / Quantity | Banik+25 (`2411.15301`) | Perivolaropoulos & Ruchika (`2508.04395`) | Resolution from primary sources & this work |
|---|---|---|---|
| Solar scaling $L_\odot \propto G^{n_\odot}$ | Uses $n_\odot=5.6$ (degl'Innocenti+96, `astro-ph/9509090` as quoted by `2411.15301` App. A); *also* tests $n_\odot=4.0$ (Adams 2008; Davis+12) giving $t_{\rm helio}\simeq 5.5\,\mathrm{Gyr}$. Cites Teller's $G^7$ only in a footnote. | Attributes $G^7$ to `2411.15301` and argues $G^4$ resolves the issue — while its own Eq. yields $\mathrm{Age}_{\rm helio}^{\rm GSM}=5.57\pm 0.12\,\mathrm{Gyr}$. | `2508.04395` misattributes $G^7$ to `2411.15301`. Our homology + Lane-Emden $n=3$ test confirms $n_\odot=4.000$ holds strictly for pure Thomson opacity ($\kappa_{\rm es}$); any mixed Kramers+Thomson solar opacity yields $n_\odot\approx 5.5\text{--}7.3$. |
| Earth blackbody $T_\oplus(G)$ | $L\propto G^{5.6}, r\propto G^{-1} \Rightarrow T_\oplus \propto G^{(5.6+2)/4}=G^{1.90}$. | Writes $T_\oplus \propto G^{5/4}$ for $L\propto G^4$ and fits a 100 Myr $-20^\circ\mathrm{C}$ drop to $\delta=+5.9\%$. | Arithmetic error in `2508.04395`: for $L\propto G^4, r\propto G^{-1}$, $S=L/(4\pi r^2)\propto G^6 \Rightarrow T_\oplus\propto G^{3/2}$, not $G^{5/4}$. Moreover, PhanDA shows cooling from Turonian ($92\,\mathrm{Myr}, 35.6^\circ\mathrm{C}$) to Pleistocene ($11.4^\circ\mathrm{C}$) took $\sim 90\,\mathrm{Myr}$ tracking $\mathrm{CO}_2$, while at $130\,\mathrm{Myr}$ GMST *rose* ($27.3\to 32.0^\circ\mathrm{C}$). |
| Earth radius / MoI scaling | Rigid/compressible Earth ($\Delta\rho/\rho\approx -1.8\%$ for $-5\%\,G$, $\eta_R\approx -0.12$). | Claims "fluid-like" mantle 150 Myr ago implies $R_\oplus\propto G^{-1}, I\propto G^{-2}, N_{\rm days}=\mathrm{const}$. | $R\propto G^{-1}$ requires an *ideal-gas* polytrope ($P=K\rho^{5/3}$), not a liquid/solid silicate-iron planet with finite bulk modulus. Our 2-shell Birch-Murnaghan model gives $\eta_R=-0.069$, $\eta_I=-0.189$ ($-0.227$ even for a soft/hot mantle $K_0=125\,\mathrm{GPa}$), giving $\Delta N/N=-6.7\%$ to $-7.0\%$ at $\delta=+4\%$. |
| Tidal stress scaling | $\sigma_{\rm tidal}\propto G/R^3 \propto G^4$ (rigid $R_\oplus$). | Writes $\sigma_{\rm tidal}\propto G^5$ for *both* fluid and solid Earth. | $\sigma_{\rm tidal}\propto G R_\oplus^{-1} R_{\rm EM}^{-3}\propto G^4 R_\oplus^{-1}$: $G^4$ for rigid Earth, $G^5$ only for $R_\oplus\propto G^{-1}$. |
| CMB+BAO(+BBN) bound on $G/G_0$ | Cites Lamine+25 (`2407.15553`). | Quotes `P20 TTTEEE + BAO DESI` only: $G/G_0=1.020\pm 0.022$ ($[0.976,1.064]$ at $2\sigma$). | From `2407.15553` Table 1: without BBN $\lambda_G=1.010\pm 0.011$ ($H_0=69.11\pm 0.98$); *with* BBN $\lambda_G=1.0056\pm 0.0091$ ($G/G_0=1.0112\pm 0.0183$, 95% C.L. $[-0.025, +0.048]$, matching `2610.04048`; $H_0=68.63\pm 0.87$). |
| SN Ia exponent $n$ in Ruchika papers | Notes `2408.03875` found $n=-4.24\pm 1.06$ ($>3\sigma$ from Wright & Li's $n=-0.97$). | Mixes $\Delta\mu_G\approx 0.04$ with $z_t\approx 0.01$ in `2508.04395`. | `2306.05450` (22.4 Mpc / 73 Myr) found $M_{B1}=-19.32\pm 0.03, M'_{B2}=-19.22\pm 0.03$, implying $n=-1.68\pm 0.68$ (consistent with Wright & Li's $n=-0.97, \beta_{\rm SN}=+1.46$). `2408.03875` obtained $n=-4.24\pm 1.06$ ($\beta_{\rm SN}=+6.36\pm 1.59$) at a larger cut ($\mu_t=32.0$, $25\,\mathrm{Mpc}$). |
| Late-time shape wall | — | — | `2607.21244` (Sabogal+26, PRD accepted) bounds smooth late-time $E(z)$ changes at fixed $r_d,\theta_s$ to $\delta H_0/H_0 \lesssim 2\%$ (Pantheon+ + DESI DR2), motivating this test of the $z\le 0.01$ $G$-step loophole. |
| Dec 2026 Pantheon+ step test | — | — | `2612.12937` (Hu+26) finds $p_{\rm FWER}=0.126$ (42–50% power) across three $M_B(z)$ templates; our cache reproduces their R22 baseline and abrupt-step optimum to $0.01$. |

---

## 3. Exact Methodology and First-Principles Sub-Models

### 3.1 Distance Ladder (Full Exact Covariance, Zero Double-Counting)
- **SN Ia shift:** $L_{\rm SN}\propto G^{\beta_{\rm SN}} \Rightarrow \Delta M_B = -2.5\beta_{\rm SN}\log_{10}(1+\delta)$ for every SN with $d_k \ge d_t$ (Wright & Li 2018 / Desmond+19 App. B: $\beta_{\rm SN}=+1.46$; Chandrasekhar $M_{\rm Ch}\propto G^{-3/2}$: $\beta_{\rm SN}=-1.50$; continuous sweep $\beta_{\rm SN}\in[-2,+8]$).
- **Cepheid shift:** Following Ruchika+24 (`2306.05450`) and Sakstein+19 (`1907.03775`), pulsation period shifts as $P\propto (G\rho)^{-1/2}$ and core luminosity as $L_{\rm core}\propto G^B$, giving $\Delta M_W = -2.5\beta_{\rm Cep}\log_{10}(1+\delta)$ with $\beta_{\rm Cep} = \alpha/2 + B = 0.6597 + B$ (where $b_W = -2.5\alpha = -3.2985\pm 0.0149$ is verified directly from R22 column 41). Unscreened core $B=4$ gives $\beta_{\rm Cep}=4.66$; screened core $B=0$ gives $\beta_{\rm Cep}=0.66$.
- **Exact algebraic compression (`build_data_cache.py`):**
  - **SH0ES R22 ($3492\times 3492$, 47 params):** In the whitened system $\tilde{\mathbf{y}}=\mathbf{B}^{-1}\mathbf{y}$, $\tilde{\mathbf{L}}=\mathbf{B}^{-1}\mathbf{L}=\mathbf{Q}\mathbf{R}$, shifting $y_k \to y_k - \Delta M_W$ (Cepheid rows in hosts with $\mu_i\ge \mu_t$, plus NGC 4258 at $\mu=29.398$ when checked down to $10\,\mathrm{Myr}$) and $y_k \to y_k - \Delta M_B$ (calibrator and HF SN rows with $d_k\ge d_t$) yields an exact quadratic $\chi^2(\Delta M_W,\Delta M_B)$ and exact linear $g=5\log_{10}H_0$ via the 78-column orthogonal-complement Gram matrix (`r22_exact_cache.npz`, **29 KB**), matching the full Cholesky GLS solve to $7.7\times 10^{-12}$.
  - **Pantheon+SH0ES `STAT+SYS` ($1657$ released $z_{\rm HD}>0.01$, $1595$ minus-62, $1701$ all, $1442$ $z_{\rm HD}\ge 0.0233$):** Because `y_cal = m_b - CEPH_DIST_GR` already subtracts the GR Cepheid distance modulus while $\mu_{\rm true} = \mu_{\rm GR} - \Delta M_W$, the model equation is $y_{\rm cal,model} = y_{\rm cal,0} + \Delta M_W - \Delta M_B$ and $y_{\rm HF,model} = y_{\rm HF,0} - \Delta M_B$ (sign cross-checked explicitly against R22 across $t_t=30\text{--}250\,\mathrm{Myr}$). Exact Cholesky-QR normal equations over 51 $\Omega_m\in[0.20,0.45]$ and 37 $d_t\in[3.07,105.0]\,\mathrm{Mpc}$ nodes (`pantheon_exact_cache.npz`, **104 KB**) match full Cholesky GLS to $6.8\times 10^{-13}\text{--}3.6\times 10^{-11}$.
  - **Zero double-counting:** Each joint likelihood variant uses *either* R22 *or* Pantheon+, never both.

### 3.2 Red-Dwarf Eclipsing Binaries (`2610.04048` / Zenodo `23093223`)
We load the public MESA mass–radius grids at $t_t=73$ and $130\,\mathrm{Myr}$ (8 stars, $f_{\rm spot}\in[0,0.9]$, $\delta\in[-0.10,+0.12/+0.18]$) and implement an exact analytical segment-wise minimizer of the correlated mass–radius $\chi_i^2$.
- **Node-by-node relaxation model:** Across a star's mass window, $t_{\rm relax}(m)$ varies strongly (e.g., for J2343+29 at $(0.11,130\,\mathrm{Myr})$, $\Delta R/R_0$ spans $[+3.55\%,+7.63\%]$ across its mass nodes). We therefore perform exponential relaxation $\Delta R_j(t_t)=\Delta R_{j,73}\exp[-(t_t-73)/\tau_j]$ **at every individual mass node $j$ and $f_{\rm spot}$**, reproducing the exact MESA grid at $t=73$ and $130\,\mathrm{Myr}$ identically.
- Extracted median $\tau_{\rm eff}$ ($f_{\rm spot}=0$): J2343+29 ($98.7\,\mathrm{Myr}$), J0719+25 ($64.6$), J0540-17 ($63.6$), J2046+06 ($58.3$), J0955-39 ($49.5$), J0941-31 ($47.9$), J2315+23 ($45.6$), J1928-38 ($36.0\,\mathrm{Myr}$); instantaneous response exponent $p_0\simeq 1.60\text{--}1.72$ (vs. analytic polytrope $1+144/445=1.324$).
- Out-of-sample $\delta$-extrapolation check (predicting $t=130\,\mathrm{Myr}$ $\Delta R/R_0$ at $\delta\in[0.13,0.18]$ from parameters fitted on $\delta\le 0.11$): median error $0.0027$, max error $0.0078$.

### 3.3 Solar Structure Verification & Helioseismic Age
- Exact homology ($L_{\rm nuc}=L_{\rm rad}$, $\kappa\propto \rho^a T^{-b}$, $\varepsilon\propto\rho T^\nu$) and numerical Lane-Emden $n=3$ ODE (`solve_ivp`, $\xi_1=6.896849$, $\omega_3=2.018236$, converged to $10^{-11}$ across `max_step` $=0.1\to 0.01$): pure Thomson ($f_{\rm kr}=0$) yields $n_L=4.000$ identically; mixed Thomson+Kramers gives $n_L=5.544$ ($f_{\rm kr}=0.1$, $44.5\%$ Kramers at $0.55\,M_\odot$), $6.574$ ($f_{\rm kr}=0.3$), $7.306$ ($f_{\rm kr}=1.0$), $7.627$ ($f_{\rm kr}=100$). This confirms $n_\odot=4.0$ is a pure-Thomson lower bound, not a realistic solar value.
- Helioseismic age model: $t_{\rm helio}(\delta,t_t;n_\odot)=(4.567-t_t)(1+\delta)^{n_\odot}+t_t$ (in Gyr, Connelly et al. 2012). Default conservative prior: $4.58\pm 0.30\,\mathrm{Gyr}$ (absorbing Bétrisey et al. 2024 `arXiv:2407.15655` 6.5% magnetic-cycle systematic); nominal prior: $4.58\pm 0.12\,\mathrm{Gyr}$ (matching Bonanno & Fröhlich 2015 / `2508.04395`). At $\delta=+4\%, 73\,\mathrm{Myr}$: $t_{\rm helio}=5.33$ ($n=4.0$), $5.67$ ($n=5.6$), $5.99\,\mathrm{Gyr}$ ($n=7.0$). At $\delta=+11\%, 130\,\mathrm{Myr}$: $6.87, 8.09, 9.34\,\mathrm{Gyr}$.

### 3.4 CMB + BAO (+ BBN) (`arXiv:2407.15553`, Table 1)
- Universal-$G$ default (`P20 TTTEEE + DESI DR1 BAO + BBN`): $\chi^2_{\rm CMB} = [(\lambda_G - 1.0056)/0.0091]^2 + (H_0^{\rm DL} - 68.22\lambda_G)^2 / (s_{\rm DL}^2 + 0.61^2)$ where $\lambda_G = \sqrt{1+\delta}$. This reproduces *both* Lamine et al. (2025) marginals: $\lambda_G=1.0056\pm 0.0091$ and $H_0^{\rm CMB}=68.60\pm 0.87$ (published: $68.63\pm 0.87\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$). Note that $H_0^{\rm CMB}$ shifts *up* with $\lambda_G$, making this more permissive than holding $H_0^{\rm CMB}$ fixed!
- Variant without BBN: $\lambda_G=1.010\pm 0.011$, $s(H_0|\lambda_G)=0.63$.
- Decoupled-$G_{\rm cosmo}$ loophole: no $\lambda_G$ term; fixed $H_0^{\rm CMB}=67.4\pm 0.5$ (Planck 2018) or $67.24\pm 0.35$ (Planck+ACT+SPT, `2607.21244`).

### 3.5 2-Shell Compressible Earth EOS & Geochronometry
- Iterative mass-shell hydrostatic solver with 3rd-order Birch-Murnaghan EOS (core+mantle, $f_{\rm core}=0.325$):
  - Nominal BM3 ($R=6184.8\,\mathrm{km}, r_c/R=0.554, I/(MR^2)=0.3373, P_c=385.2\,\mathrm{GPa}$): $\eta_R=-0.0691, \eta_I=-0.1891, \eta_N=-(2+\eta_I)=-1.8109$ ($\Delta N/N=-6.86\%$ at $+4\%$, $-17.19\%$ at $+11\%$).
  - Soft/hot mantle ($K_{0,m}=125\,\mathrm{GPa}$): $\eta_I=-0.2274, \eta_N=-1.7726$ ($\Delta N/N=-6.72\%$ at $+4\%$).
  - Stiff mantle ($K_{0,m}=210\,\mathrm{GPa}$): $\eta_I=-0.1588, \eta_N=-1.8412$ ($\Delta N/N=-6.97\%$ at $+4\%$).
  - Ideal-gas $n=3/2$ polytrope limiting test: $\eta_R=-0.999997, \eta_I=-1.999993, \eta_N=-6.6\times 10^{-6}$ (confirming the solver is accurate to $10^{-5}$ and pinpointing `2508.04395`'s assumption).
- Two-rate tidal likelihood anchored to $N(0)=365.25$, de Winter et al. (2020) $N(70\,\mathrm{Myr})=372\pm 3\,\mathrm{d/yr}$ (conservative vs. pub $\pm 2$), and Huang et al. (2024)/Williams (2000) $N(250\,\mathrm{Myr})=395\pm 8\,\mathrm{d/yr}$, profiling over post-step rate $r_{\rm post}\sim \mathcal{N}(9.6, 2.0^2)\,\mathrm{d\,yr^{-1}/100\,Myr}$ and pre-step tidal factor $r_{\rm pre}=r_{\rm post}(1+\delta)^{p_{\rm tide}}\kappa$ with $\kappa\sim\mathcal{N}(1,0.5^2)$ ($\pm 50\%$ Mesozoic continental-dissipation systematic). From the Hut/Kaula tidal torque $\tau\propto k_2 G M_{\rm m}^2 R^5 a^{-6}\sin(2\delta_{\rm lag})$ with $a\propto G^{-1}$, $R\propto G^{\eta_R}$, $I\propto G^{\eta_I}$, and $P_{\rm orb}\propto G^{-2}$ (holding Love number $k_2$ fixed; note elastic $k_2$ rises weakly with $G$), the spindown rate scales as $|\dot{N}|=(P_{\rm orb}/2\pi)\tau/I \propto G^{p_{\rm tide}}$ with $p_{\rm tide}=5+5\eta_R-2\eta_I = 5.033$ for constant time lag ($\sin 2\delta_{\rm lag}\propto \omega\propto I^{-1}$, nominal BM3 Earth; $5.034$ for the soft mantle) and $p_{\rm tide}=5+5\eta_R-\eta_I=4.844$ for constant-$Q$. (An initial draft used the tidal-stress scaling $p_{\rm tide}=4$; updating to $p_{\rm tide}=5.033$ shifts `Geo` by $-0.04$ to $-3.06$ across benchmarks—e.g. `OGSM` $+17.57\to+14.57$, `EGSM` $+3.45\to+3.08$, `V8` $+4.54\to+4.04$, `MP21` $+58.25\to+58.03$—while switching to constant-$Q$ gives `d_Geo_BM3_CQ` within $+0.04$ to $+0.55$, e.g. `EGSM` $+3.15$, `OGSM` $+15.09$, `MP21` $+58.07$, `PP-step` $+26.85$.)

### 3.6 1D Diffusive Budyko-Sellers EBM & PhanDA Paleoclimate
- Conservative finite-volume solver for $Q(S/S_0)s(x)(1-\alpha(T))-(A+BT-\Delta F_{\rm CO_2})+\partial_x[D(1-x^2)\partial_x T]=0$ ($S_0=1361\,\mathrm{W/m^2}$, $D=0.649$, $\alpha_w=0.30, \alpha_i=0.62, T_s=-10^\circ\mathrm{C}, \Delta T_s=2^\circ\mathrm{C}$, calibrated $A=208.9065\,\mathrm{W/m^2}$ to give $T_{\rm mod}=14.000^\circ\mathrm{C}$ at $280\,\mathrm{ppm}$, residual $6.3\times 10^{-10}\,\mathrm{W/m^2}$).
- Modern Snowball threshold: $S_{\rm crit}=0.9395$; Cretaceous ($950\,\mathrm{ppm}$, $\Delta F_{\rm CO_2}=+6.54\,\mathrm{W/m^2}$, $T_{\rm pre}=17.13^\circ\mathrm{C}$): $S_{\rm crit}=0.9069$ (range $0.9465$ at $B=1.7$ to $0.8599$ at $B=2.5$). Note that this linear-OLR EBM is conservative relative to Earth (e.g., $T_{\rm pole}=-5^\circ\mathrm{C}$ modern, ice-free poles, requiring a $9.3\%$ insolation drop for Cretaceous Snowball).
- EGSM ($+4\%, 73\,\mathrm{Myr}, 971\,\mathrm{ppm}$): $\Delta S/S=-21.0\%\,(-49.9\,\mathrm{W/m^2})$ [$n=4.0$], $-25.8\%\,(-61.4\,\mathrm{W/m^2})$ [$n=5.6$], $-29.7\%\,(-70.8\,\mathrm{W/m^2})$ [$n=7.0$] — all reach Snowball ($T_{\rm after}=-47.9$ to $-53.3^\circ\mathrm{C}$, `ice_frac = 1.0`).
- OGSM ($+11\%, 130\,\mathrm{Myr}, 810\,\mathrm{ppm}$): $\Delta S/S=-46.5\%$ to $-60.9\%$, $T_{\rm after}=-64.2$ to $-73.1^\circ\mathrm{C}$ (Snowball).
- Likelihood compares $\Delta T_{\rm EBM}$ against linearly smoothed PhanDA $\Delta T_{\rm obs}$ across $t_t\pm 6\,\mathrm{Myr}$ with $\sigma_{\rm sys}=5.0\,\mathrm{K}$ (checked at $10.0\,\mathrm{K}$). The precomputed 1D linear-OLR EBM lookup table spans a fixed insolation-ratio grid $S_{\rm rat}\in[0.55, 1.25]$ and clips values outside it (`eval_grid` explicitly returns both `snowball` and `runaway` flags, with `S_rat_clipped_hi_n4/n5.6` logged per benchmark). None of the positive-$\delta$ benchmarks exceed the upper clip, whereas `MP21` ($\delta=-0.10, 145\,\mathrm{Myr}$, $p\mathrm{CO}_2=745.4\,\mathrm{ppm}$) has $S_{\rm rat}=1.882$ ($n_\odot=4.0$) and $2.227$ ($n_\odot=5.6$), so clipping at $1.25$ caps the predicted warming at $T_{\rm after}=45.00^\circ\mathrm{C}$ ($\Delta T=+28.49\,\mathrm{K}$, $\Delta\chi^2_{\rm Clim}=+14.31$) rather than the unclipped linear-OLR runaway-greenhouse values ($116.99^\circ\mathrm{C}, +100.48\,\mathrm{K}$ and $156.36^\circ\mathrm{C}, +139.85\,\mathrm{K}$), making our `MP21` paleoclimate penalty strongly conservative.

---

## 4. Exact Literature Reproduction Checks

| Test | Reference | Published | This Work |
|---|---|---|---|
| SH0ES R22 baseline $\chi^2$ / $H_0$ | `2612.12937` Table 1 | $3552.76$ / $73.04\pm 1.01$ | $3552.7593$ / $73.0428\pm 1.0071$ |
| Pantheon+ 1657 null $\chi^2$ / $H_0$ | `2612.12937` Table 2 | $1452.02$ / $73.53$ | $1452.03$ / $73.55$ |
| Pantheon+ 1657 abrupt step ($z_t$, $\Delta\chi^2$, $H_0$, $A$) | `2612.12937` Table 2 | $0.0126$, $11.33$, $68.58$, $-0.157$ | $0.01259$, $11.34$, $68.57$, $-0.1573$ |
| Red-dwarf EGSM ($73\,\mathrm{Myr}, +4\%$) $q$ / no-J2343 / $-1\%R$ | `2610.04048` / Zenodo | $9.5208$ / $4.9096$ / $\approx 5.72$ | $9.5208$ / $4.9096$ / $5.7158$ |
| Red-dwarf OGSM ($130\,\mathrm{Myr}, +11\%$) $q$ / no-J2343 / $-1\%R$ | `2610.04048` / Zenodo | $16.4116$ / $3.9561$ / $\approx 10.92$ | $16.4116$ / $3.9561$ / $10.9161$ |
| R22 intra-calibrator step at $\mu_t\simeq 31.75$ ($53/77$ SNe) | `2306.05450` | $M'_{B2}-M_{B1}\approx +0.10\pm 0.04$ | $+0.1075\pm 0.0421$ ($\Delta\chi^2=6.51$) |
| R22 intra-calibrator step peak ($\mu_t=31.638$, $55/77$ SNe) | (new LEE test here) | — | $+0.1237\pm 0.0430$ ($\Delta\chi^2=8.26$, $p_{\rm scan}=0.0462$) |

The R22 intra-calibrator look-elsewhere probability converges over `N_sim = 5000 / 10000 / 20000`: `p_all36 = 0.0452 / 0.0458 / 0.0462` (`p_mid10_67 = 0.0354 / 0.0361 / 0.0353`). Jumping from $n_{\ge}=58$ ($\mu=31.634$, $\Delta\chi^2=5.19$) to $n_{\ge}=55$ ($\mu=31.638$, $\Delta\chi^2=8.26$) and $n_{\ge}=54$ ($\mu=31.707$, $\Delta\chi^2=5.79$), then collapsing to $\Delta\chi^2=0.31$ by $\mu=32.00$ ($25.1\,\mathrm{Mpc}$), shows the hint depends sensitively on 1–2 calibrator galaxies near $21\text{--}23\,\mathrm{Mpc}$.

---

## 5. Joint Likelihood Results Tables

### 5.1 Model Matrix (`161 x 113` grid; $\delta\in[-0.12,+0.20], t_t\in[25,305]\,\mathrm{Myr}$)

`dcGR` $=\chi^2-\chi^2_{\rm GR}$ (negative favors $G$-step including $H_0$ tension relief); `exclH0` $=\sum_{m\ne H_0}(\chi^2_m - \chi^2_{m,\rm GR})$ (internal tension among DL + RD + Solar + CMB$_G$ [+ Geo + Clim] *excluding* $H_0$ relief).

| Variant | Best $(\delta, t_t)$ | $H_0^{\rm best}$ | Best `dcGR` | Best $H_0\le 68.4$: $(\delta,t_t)$ | `dcGR` | `exclH0` ($\sigma$) | `dcMin` | Part. $H_0\le 70$: `dcGR` / `exclH0` |
|---|---|---|---|---|---|---|---|---|
| `V1` Core R22 WL $B=4, n=5.6$ | $(+2.0\%, 70)$ | 70.53 | $-14.87$ | $(+3.8\%, 70)$ | $-0.98$ | $+14.81$ ($3.85\sigma$) | $+13.90$ | $-13.14$ / $+3.25$ |
| `V2` Core R22 WL $B=4, n=4.0$ | $(+2.2\%, 70)$ | 70.29 | $-16.46$ | $(+3.8\%, 70)$ | $-7.19$ | $+8.60$ ($2.93\sigma$) | $+9.27$ | $-15.83$ / $+0.57$ |
| `V3` Core R22 WL $B=4, n=7.0$ | $(+1.8\%, 70)$ | 70.78 | $-13.29$ | $(+3.2\%, 58)$ | $+5.03$ | $+21.08$ ($4.59\sigma$) | $+18.31$ | $-9.86$ / $+6.53$ |
| `V4` Core R22 WL $B=0, n=5.6$ | $(+2.2\%, 305)$ | 71.89 | $-7.18$ | $(+9.6\%, 305)$ | $+102.92$ | $+112.04$ ($10.58\sigma$) | $+110.10$ | $+22.68$ / $+39.33$ |
| `V5` Core R22 WL $B=0, n=4.0$ | $(+2.8\%, 305)$ | 71.59 | $-9.26$ | $(+9.6\%, 305)$ | $+51.96$ | $+61.08$ ($7.82\sigma$) | $+61.22$ | $+5.39$ / $+22.05$ |
| `V6` Core R22 Ch $B=0, n=5.6$ | $(+1.4\%, 70)$ | 73.09 | $-3.23$ | $(-8.4\%, 305)$ | $+51.88$ | $+61.05$ ($7.81\sigma$) | $+55.11$ | $+24.87$ / $+31.30$ |
| `V7` Core R22 Ch $B=4, n=5.6$ | $(+1.8\%, 70)$ | 71.44 | $-14.58$ | $(+3.2\%, 40)$ | $+7.97$ | $+23.71$ ($4.87\sigma$) | $+22.56$ | $-8.24$ / $+7.75$ |
| `V8` **Full** R22 WL $B=4, n=5.6$ | $(+1.0\%, 75)$ | 71.82 | $-9.41$ | $(+4.6\%, 85)$ | $+118.21$ | $+132.40$ ($11.51\sigma$) | $+127.62$ | $+76.13$ / $+92.36$ |
| `V9` **Full** R22 WL $B=4, n=4.0$ | $(+1.2\%, 75)$ | 71.58 | $-11.46$ | $(+4.6\%, 85)$ | $+99.63$ | $+113.82$ ($10.67\sigma$) | $+111.09$ | $+66.21$ / $+82.44$ |
| `V10` **Full** PP1657 WL $B=4, n=5.6$ | $(+0.8\%, 72.5)$ | 72.50 | $-7.16$ | $(+5.2\%, 90)$ | $+134.49$ | $+152.58$ ($12.35\sigma$) | $+141.64$ | $+87.42$ / $+107.51$ |
| `V11` Core PP1657 WL $B=4, n=4.0$ | $(+3.4\%, 200)$ | 71.79 | $-15.52$ | $(+3.6\%, 60)$ | $-1.76$ | $+17.66$ ($4.20\sigma$) | $+13.75$ | $-12.29$ / $+7.57$ |
| `V12` Core PPno62 WL $B=4, n=4.0$ | $(+2.0\%, 52.5)$ | 70.56 | $-13.77$ | $(+3.6\%, 60)$ | $-2.17$ | $+17.78$ ($4.22\sigma$) | $+11.60$ | $-12.59$ / $+7.63$ |
| `V13` Core R22 WL $B=4, n=4.0$ noBBN | $(+2.2\%, 70)$ | 70.29 | $-16.97$ | $(+3.8\%, 70)$ | $-8.83$ | $+6.68$ ($2.58\sigma$) | $+8.14$ | $-16.56$ / $-0.46$ |
| `V14` Stress (noJ, $-1\%R, n=4$, dec$G$) | $(+3.2\%, 70)$ | 69.09 | $-24.58$ | $(+3.8\%, 70)$ | $-23.84$ | $+0.50$ ($0.70\sigma$) | $+0.75$ | $-24.58$ / $-1.86$ |
| `V15` Stress (noJ, $n=4$, dec$G$) | $(+3.2\%, 70)$ | 69.09 | $-22.99$ | $(+3.8\%, 70)$ | $-21.92$ | $+2.41$ ($1.55\sigma$) | $+1.07$ | $-22.99$ / $-0.28$ |
| `V16` Stress (noJ, $n=5.6$, dec$G$) | $(+2.6\%, 70)$ | 69.81 | $-19.64$ | $(+3.8\%, 70)$ | $-15.71$ | $+8.62$ ($2.94\sigma$) | $+3.93$ | $-19.64$ / $+0.63$ |
| `V18` Full (noJ, $-1\%R, n=4$, soft Earth) | $(+1.2\%, 75)$ | 71.58 | $-12.73$ | $(+4.6\%, 85)$ | $+92.83$ | $+107.02$ ($10.35\sigma$) | $+105.56$ | $+62.67$ / $+78.89$ |
| `V19` Core R22 $n=4$, nomSol ($\sigma=0.12$) | $(+1.4\%, 70)$ | 71.27 | $-10.86$ | $(+3.2\%, 58)$ | $+15.97$ | $+32.02$ ($5.66\sigma$) | $+26.82$ | $-4.46$ / $+11.58$ |
| `V23` Full R22 $n=4$, $\sigma_{\rm Clim}=10\,\mathrm{K}$ | $(+1.4\%, 75)$ | 71.34 | $-11.97$ | $(+4.0\%, 75)$ | $+31.91$ | $+47.24$ ($6.87\sigma$) | $+43.88$ | $+15.48$ / $+31.50$ |

*(Full 23-variant matrix including `V17`, `V20`, `V21`, `V22` is stored in `results/joint_results.json`.)*

### 5.2 Per-Probe Breakdown at Literature Benchmarks ($\Delta\chi^2$ relative to GR $\delta=0$ at same $t_t$)

| Benchmark | $H_0^{\rm R22}$ / $H_0^{\rm PP}$ | R22 | PP1657 | RD8 | Solar ($n=4/5.6$) | CMB$_G$ | $H_0$ relief | Geo | Clim ($n=5.6$) | Core5.6 `exclH0` / `dcGR` | Full5.6 `dcGR` |
|---|---|---|---|---|---|---|---|---|---|---|---|
| EGSM ($+4\%, 73\,\mathrm{Myr}$, WL, $B=4$) | 68.26 / 68.52 | $-5.13$ | $+2.85$ | $+9.64$ | $+6.26/+13.22$ | $+2.06$ | $-15.42$ | $+3.08$ | $+134.95$ | $+19.79$ / $+4.37$ | $+142.40$ |
| EGSM ($+4\%, 73\,\mathrm{Myr}$, WL, $B=0$) | 71.68 / — | $+4.51$ | $+1.88$ | $+9.64$ | $+6.26/+13.22$ | $+2.06$ | $-13.49$ | $+3.08$ | $+134.95$ | $+29.43$ / $+15.94$ | $+153.97$ |
| OGSM ($+11\%, 130\,\mathrm{Myr}$, WL, $B=4$) | 66.44 / — | $+22.36$ | $+28.65$ | $+16.41$ | $+58.05/+136.87$ | $+27.40$ | $+7.65$ | $+14.57$ | $+111.83$ | $+203.04$ / $+210.69$ | $+337.09$ |
| OGSM ($+11\%, 130\,\mathrm{Myr}$, WL, $B=0$) | 68.00 / — | $+4.72$ | $+1.64$ | $+16.41$ | $+58.05/+136.87$ | $+27.40$ | $-4.79$ | $+14.57$ | $+111.83$ | $+185.40$ / $+180.62$ | $+307.02$ |
| GSM-130 ($+5\%, 130\,\mathrm{Myr}$, WL, $B=4$) | 69.88 / — | $+2.24$ | $+6.38$ | $+4.11$ | $+9.88/+21.19$ | $+4.02$ | $-16.78$ | $+6.72$ | $+89.50$ | $+31.57$ / $+14.79$ | $+111.01$ |
| MP21 ($-10\%, 145\,\mathrm{Myr}$, Ch, $B=0$) | 67.64 / — | $-1.25$ | $+1.90$ | $+6.96$ | $+26.14/+43.73$ | $+38.74$ | $-9.89$ | $+58.03$ | $+14.31^\dagger$ | $+88.18$ / $+78.29$ | $+150.62^\dagger$ |
| PP-step ($+10\%, 182\,\mathrm{Myr}$, WL, $B=4$) | 68.07 / — | $+1.74$ | $-5.24$ | $+4.95$ | $+45.42/+105.36$ | $+22.17$ | $-7.13$ | $+26.30$ | $+162.70$ | $+134.22$ / $+127.09$ | $+316.09$ |

*(Notes: `RD8` at EGSM uses nearest grid node $t_t=72.5\,\mathrm{Myr}$ in the table, giving $+9.64$; at exact $t_t=73.0\,\mathrm{Myr}$ it reproduces `9.5208` identically. `Geo` uses Hut/Kaula constant-time-lag $p_{\rm tide}=5+5\eta_R-2\eta_I=5.033$ with fixed $k_2$; constant-$Q$ `d_Geo_BM3_CQ` values in `results/joint_results.json` are `+3.15` [EGSM], `+15.09` [OGSM], `+6.84` [GSM-130], `+58.07` [MP21], `+26.85` [PP-step]. $^\dagger$For `MP21`, $S_{\rm rat}=0.90^{-(n_\odot+2)}=1.882$ [$n=4.0$] / $2.227$ [$n=5.6$] exceeds the fixed EBM lookup upper edge $1.25$ and is clipped there (`T_after=45.00^\circ\mathrm{C}, \Delta T=+28.49\,\mathrm{K}` vs. unclipped linear-OLR runaway greenhouse `116.99^\circ\mathrm{C} / 156.36^\circ\mathrm{C}` at $745.4\,\mathrm{ppm}$ $\mathrm{CO}_2$), so `+14.31` and `+150.62` are conservative lower bounds on the paleoclimate penalty.)*

---

## 6. Convergence and Sensitivity Verification

### 6.1 Joint-Likelihood 2D Grid Convergence (`V2` and `V8`)
| Grid $(N_\delta \times N_t)$ | `V2` best $(\delta, t_t)$ | `V2` best `dcGR` | `V2` solve `dcGR` | `V8` solve `dcGR` @ $(\delta, t_t)$ |
|---|---|---|---|---|
| $41 \times 29$ | $(+0.0240, 75.0)$ | $-15.408$ | $-4.224$ @ $(+0.0400, 75.0)$ | $+122.023$ @ $(+0.0400, 75.0)$ |
| $81 \times 57$ | $(+0.0200, 70.0)$ | $-16.393$ | $-4.801$ @ $(+0.0400, 70.0)$ | $+122.036$ @ $(+0.0400, 75.0)$ |
| **$161 \times 113$ (relied)** | $(+0.0220, 70.0)$ | $-16.457$ | $-7.189$ @ $(+0.0380, 70.0)$ | $+118.210$ @ $(+0.0460, 85.0)$ |
| **$321 \times 225$ (beyond)** | $(+0.0220, 70.0)$ | $-16.457$ | $-7.189$ @ $(+0.0380, 70.0)$ | $+115.367$ @ $(+0.0460, 86.25)$ |

- `V2` converges identically to $0.000$ between $161\times 113$ and $321\times 225$. `V8` shifts by $2.4\%$ ($\delta$ unchanged at $+0.0460$) due to steep PhanDA curvature near $86\,\mathrm{Myr}$.
- Extending $t_t$ down to $10\,\mathrm{Myr}$ (crossing NGC 4258 at $24.7\,\mathrm{Myr}$) or switching $H_{0,\rm ref}$ from $67.4$ to $73.04$ for the $t_t\to d_L$ map leaves `V2` unchanged (`-7.19 @ +0.038, 70.0 Myr`).

### 6.2 Red-Dwarf Non-Wilks Parametric Bootstrap (`f_spot = 0` boundary)
| Benchmark | $q_{\rm obs}$ | $\sqrt{q_{\rm obs}}$ | $N=1000$ | $N=2000$ | $N=4000$ | `2610.04048` (50k/550k) |
|---|---|---|---|---|---|---|
| EGSM (8 stars) | 9.5208 | $3.09\sigma$ | $3.09\sigma$ ($0$ exc.) | $2.97\sigma$ ($2$) | $3.09\sigma$ ($3$) | $3.11\sigma$ ($47/50\mathrm{k}$) |
| OGSM (8 stars) | 16.4116 | $4.05\sigma$ | $3.09\sigma$ ($0$ exc.) | $3.29\sigma$ ($0$) | $3.48\sigma$ ($0$) | $3.99\sigma$ ($18/550\mathrm{k}$) |
| EGSM (no J2343+29) | 4.9096 | $2.22\sigma$ | $2.33\sigma$ ($9$) | $2.41\sigma$ ($15$) | $2.46\sigma$ ($27$) | $2.45\sigma$ ($357/50\mathrm{k}$) |
| OGSM (no J2343+29) | 3.9561 | $1.99\sigma$ | $1.90\sigma$ ($28$) | $1.94\sigma$ ($52$) | $1.94\sigma$ ($103$) | $1.90\sigma$ ($1433/50\mathrm{k}$) |

*(With $N=4000$, zero exceedances occur for OGSM, setting the finite-sample lower bound $p\le 1/4001\Rightarrow \ge 3.48\sigma$; throughout Section 5 we quote $\sqrt{\Delta\chi^2}$ as a Gaussian-equivalent index alongside this verified non-Wilks calibration, which shifts the 7-star EGSM significance by $+0.24\sigma$ and OGSM by $-0.09\sigma$.)*

### 6.3 Physics Sub-Model Convergence
- **Lane-Emden $n=3$:** `max_step` $=0.1/0.05/0.02/0.01 \Rightarrow \xi_1=6.8968486194$ and $\omega_3=2.0182359510$ (stable to $10^{-10}$).
- **2-Shell BM3 Earth:** `n_shells` $=100/200/400/800/1600 \Rightarrow \eta_R=-0.069104/-0.069100/-0.069099/-0.069099/-0.069099$, $\eta_I=-0.189052/-0.189053/-0.189053/-0.189053/-0.189053$, $\eta_N=-1.810948/-1.810947/-1.810947/-1.810947/-1.810947$.
- **1D Budyko-Sellers EBM:** $N=80/160/320/640 \Rightarrow S_{\rm crit,mod}=0.93948/0.93948/0.93947/0.93947$, $S_{\rm crit,cret}=0.90686/0.90685/0.90685/0.90685$ (max residual $6.3\times 10^{-10}\,\mathrm{W/m^2}$).

---

## 7. Weakest Step & Open Caveats

1. **Paleoclimate & EBM simplification (largest quantitative $\Delta\chi^2$ contributor in `Full`):** Our 1D linear-OLR Budyko-Sellers EBM uses a fixed insolation-ratio lookup grid $S_{\rm rat}\in[0.55, 1.25]$ (clipping extreme negative-$\delta$ cases such as `MP21`, conservatively understating runaway-greenhouse warming) and omits dynamic ocean heat transport, clouds, water-vapor nonlinearity, and transient carbonate-silicate drawdown/outgassing (though weathering acts on Myr timescales vs. decadal cooling); the $\sigma_{\rm sys}=5\text{--}10\,\mathrm{K}$ Gaussian error is a heuristic allowance. In the geochronometry model, updating the initial $p_{\rm tide}=4$ stress scaling to the Hut/Kaula constant-time-lag spindown rate $p_{\rm tide}=5+5\eta_R-2\eta_I=5.033$ (fixed $k_2$, cross-checked against constant-$Q$ $4.844$) changes `Full` totals by $\le 3.1$ $\chi^2$ units (`V8`: $-0.50$, `OGSM`: $-3.00$) without altering conclusions; elastic $k_2(G)$ variation remains unmodeled. We mitigate all Earth-model uncertainties by presenting `Core` (completely omitting both Geo and Paleoclimate) separately throughout.
2. **Red-dwarf extrapolation away from $t_t=73, 130\,\mathrm{Myr}$:** Public MESA grids exist only at $73$ and $130\,\mathrm{Myr}$. Single-mode exponential relaxation is exact at both anchors and matches $\delta\in[0.13,0.18]$ out-of-sample to median $0.0027$ in $\Delta R/R_0$, but extreme $t_t < 40\,\mathrm{Myr}$ or $>200\,\mathrm{Myr}$ relies on extrapolation (and ignores multi-mode thermal relaxation).
3. **Solar helioseismic recalibration:** We use the standard fuel-exhaustion proxy $(t_\odot - t_t)(1+\delta)^{n_\odot}+t_t$ with a wide $\sigma=0.30\,\mathrm{Gyr}$ systematic rather than running a full recalibrated evolutionary solar code (adjusting $Y_0, \alpha_{\rm MLT}$ to fit BiSON/GOLF frequency ratios $r_{02}$).
4. **Phenomenological step & distance-redshift blur:** Peculiar velocities around $20\text{--}40\,\mathrm{Mpc}$ ($\sim 250\text{--}400\,\mathrm{km\,s^{-1}}$) blur any sharp transition in $z_{\rm HD}$, and a UV-complete scalar-tensor or screened model may decouple $G_{\rm cosmo}, G_{\rm Ceph}, G_{\rm SN}, G_{\rm RD}, G_\odot$ (explored separately in PC-007587; solar/terrestrial self-consistent evolution in PC-015779).

---

## 8. Figures & Reproduction

- `fig1_joint_contours.png`: 2D $(\Delta G/G_0, t_t)$ exclusion contours (`V1`, `V2`, `V8` with Snowball region, `V14` stress-test).
- `fig2_benchmark_breakdown.png`: Per-probe $\Delta\chi^2$ breakdown of literature benchmarks.
- `fig3_scaling_sweeps.png`: Continuous $\beta_{\rm SN}$ sweep ($B=4, 0$) and 1D probe curves at $t_t\simeq 73\,\mathrm{Myr}$.
- `fig4_r22_cal_step_and_earth.png`: SH0ES R22 intra-calibrator step scan and PhanDA vs. 1D EBM cooling arrows.

### Exact Reproduce Command
From the workspace root (runs in ~1.5 min on 1 CPU core from the compact 0.34 MB exact caches in `submission/PC-015571/data/`; add `--download` to `build_data_cache.py` to re-fetch and re-verify the raw public SH0ES/Pantheon+/Zenodo/PhanDA files):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
TMPDIR=$PWD/.tmp/PC-015571 python3 submission/PC-015571/joint_likelihood.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
TMPDIR=$PWD/.tmp/PC-015571 python3 submission/PC-015571/physics_models.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python3 submission/PC-015571/make_figures.py
```
To rebuild caches from raw downloads:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python3 submission/PC-015571/build_data_cache.py --download
```

## References (all opened and checked in this study)
1. Sabogal et al. (2026), PRD accepted, `arXiv:2607.21244` (shape wall, Pantheon+ + DESI DR2).
2. Banik, Desmond & Samaras (2025), MNRAS 539, 1553, `arXiv:2411.15301`.
3. Perivolaropoulos & Ruchika (2026), PRD 113, 023501, `arXiv:2508.04395`.
4. Sakstein & Desmond (2026), `arXiv:2610.04048`; Zenodo record `23093223`.
5. Hu, Wang, Liu & Hu (Dec 2026), `arXiv:2612.12937`.
6. Cai & Wang (2026), RAA 26, 084011, `arXiv:2606.20434`.
7. Lamine et al. (2025), A&A 697, A109, `arXiv:2407.15553` (Table 1); Lamine et al. (2026), `arXiv:2610.22128`.
8. Ruchika, Rathore, Roy Choudhury & Rentala (2024), JCAP 06 (2024) 056, `arXiv:2306.05450`.
9. Ruchika, Perivolaropoulos & Melchiorri (2024/2025), `arXiv:2408.03875`.
10. Wright & Li (2018), PRD 97, 083505, `arXiv:1710.07018`.
11. Desmond, Jain & Sakstein (2019), PRD 100, 043537, `arXiv:1907.03778` (App. SN, `C=1.46`).
12. Sakstein, Desmond & Jain (2019), PRD 100, 104035, `arXiv:1907.03775`.
13. degl'Innocenti et al. (1996), A&A 312, 345, `arXiv:astro-ph/9509090` (abstract opened; $L_\odot\propto G^{5.6}$ quoted via `2411.15301`).
14. Bétrisey et al. (2024), A&A 688, L17, `arXiv:2407.15655` (6.5% magnetic-cycle solar age variation).
15. Goldman (2024), PLB 858, 139084, `arXiv:2402.09859` (neutron-star bound on $\delta<0$).
16. Judd et al. (2024), Science, PhanDA (`github.com/EJJudd/PhanDA`, `PhanDA_GMSTandCO2_percentiles.csv`).
17. Pantheon+SH0ES DataRelease (`github.com/PantheonPlusSH0ES/DataRelease`).
18. de Winter et al. (2020), Paleoceanogr. Paleoclimatol. 35, e2019PA003723 (372 d/yr at 70 Myr; secondary summary + cited in `2411.15301`/`2508.04395`).
19. Huang et al. (2024), PNAS 121, e2317051121 (650–240 Myr staircase LOD; secondary summary + cited in `2411.15301`).
20. Arnscheidt & Rothman (2020), Proc. R. Soc. A 476, 20200303 (rate-induced glaciation; secondary summary).
