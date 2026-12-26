# PC-003184: Gravitational-Wave Spectrum of a Scaling Abelian–Higgs String Network with Particle Losses

## Executive Summary

We construct, derive analytically, solve numerically via the exact method of characteristics, validate against published Nambu–Goto (NG) and cusp-loss benchmarks, and propagate correlated lattice uncertainties for a **parametrized stochastic gravitational-wave background (SGWB) template** $h^2\Omega_{\rm GW}(f)$ from a scaling critical-coupling ($m_s = m_v$, $e^2/\lambda = 2$) Abelian–Higgs (AH) cosmic-string network whose loops simultaneously radiate GWs and massive scalar/gauge particles:
$$\frac{d\ell}{dt} = -\Gamma G\mu - \kappa_p \left(\frac{r_c}{\ell}\right)^\sigma \equiv -g(\ell), \qquad r_c = \frac{1}{m_s} = \frac{1}{\sqrt{2\lambda}\,v}, \qquad \frac{v}{m_{\rm p}} = \sqrt{8G\mu}.$$

Here $m_{\rm p} = (8\pi G)^{-1/2} = 2.435\times 10^{18}\,\mathrm{GeV}$ is the reduced Planck mass, $\mu = \pi v^2$, and the unified master formula covers all published particle-loss regimes ($\sigma = 0, 1, 1/2, 1/3$, arbitrary $\sigma > -1$) plus hybrid mixtures with a fraction $f_{\rm NG}$ of long-lived loops.

### Main Findings (Exact Scoped Results)

1. **Failure of naive BOS replacement ($\sigma = 0$) and exact RD plateau:** For network loops ($\sigma = 0$, $\lambda_0 \equiv \kappa_p + \Gamma_{\rm net}G\mu \gg \alpha \simeq 0.10$), substituting $\Gamma G\mu \to \lambda_0$ into the asymptotic BOS expression $\mathtt{n}_{r,\rm approx} = 0.18\,t^{-3/2}(\ell + \Gamma G\mu t)^{-5/2}$ violates energy conservation because it assumes $t_i \ll t$. Solving the exact characteristic equation yields $t_i^* = (\ell + \lambda_0 t)/(\alpha + \lambda_0) \in [\frac{\lambda_0}{\alpha+\lambda_0}t,\, t]$ and an exact enhancement factor
   $$\frac{\mathtt{n}_{\sigma=0}^{\rm exact}(\ell,t)}{\mathtt{n}_{\rm BOS}^{\rm naive}(\ell,t)} = \left(\frac{\alpha + \lambda_0}{\alpha}\right)^{3/2} \xrightarrow{\alpha=0.10,\,\kappa_p=4.057} \mathbf{268.04} \quad (\text{numerical quadrature: } \mathbf{271.22}).$$
   The exact constant-DOF radiation-dominated (RD) plateau for *any* $\lambda_0 > 0$ is
   $$h^2\Omega_{\rm GW,RD}^{\rm plat}(\sigma=0) = \frac{128\pi}{9}\,\Omega_{r,0}h^2\,\frac{\mathcal{C}_{\rm BOS}}{16}\left[\left(1+\frac{\alpha}{\lambda_0}\right)^{3/2}-1\right]\Gamma_{\rm net}(G\mu)^2,$$
   which recovers pure NG ($\propto \sqrt{G\mu/\Gamma}$) as $\lambda_0 \ll \alpha$ and gives $\frac{64\pi}{3}\Omega_{r,0}h^2\frac{\mathcal{C}_{\rm BOS}\alpha}{16}\frac{\Gamma_{\rm net}}{\kappa_p}(G\mu)^2$ for $\kappa_p \gg \alpha$ — agreeing with numerical quadrature at $n_{\max}=10^9$ to **$<0.06\%$** (tail-corrected `1.00061`; raw `0.99977`) at $G\mu=10^{-7}$ (Table 3).
   At $G\mu = 10^{-7}$ ($\Gamma_{\rm net} = 8\tilde P_{\rm GW}/\pi = 137.51 \pm 40.74$, $\kappa_p^{(L)} = 4.057 \pm 0.160$ from `arXiv:2408.02364v2` Table 2), the constant-DOF RD plateau is $h^2\Omega_{\rm GW,RD}^{\rm plat} = 5.5048\times 10^{-16}$ (with SM $g_*(T)$ and $n_{\max}=10^9$: deterministic $2.5134\times 10^{-16}$ at $1\,\mathrm{mHz}$, BB25 $L_0$-fit MC median $2.5244\times 10^{-16}$, 95% CI $[1.1145,\,4.0550]\times 10^{-16}$, 90% CI $[1.3062,\,3.7814]\times 10^{-16}$; combined stat+sys median $2.4612\times 10^{-16}$, 68% $[1.2814,\,4.2438]\times 10^{-16}$, 95% $[6.3270\times 10^{-17},\,5.9907\times 10^{-16}]$), suppressed by $4.08\times 10^{7}$ relative to pure NG ($1.0243\times 10^{-8}$) at $1\,\mathrm{mHz}$.
   Because loops decay immediately before crossing $t_{\rm eq}$, there is **no $r\to m$ tail**: the spectrum shifts its turnover from $f_{\rm peak}^{\rm NG}\propto (G\mu)^{-1}$ down to the $G\mu$-independent horizon scales $f_{\rm peak,MD} = 2/(\alpha t_0) = 4.57\times 10^{-17}\,\mathrm{Hz}$ and $f_{\rm eq} = 2/[\alpha t_{\rm eq}(1+z_{\rm eq})] = 3.58\times 10^{-15}\,\mathrm{Hz}$, with a matter-era bump $158\times$ above the $1\,\mathrm{mHz}$ value for BOS MD ($3.974\times 10^{-14}$ at $2.03\times 10^{-15}\,\mathrm{Hz}$; single-scale MD control peaks at $6.670\times 10^{-14}$ at $1.00\times 10^{-16}\,\mathrm{Hz}$, $267\times$).

2. **True spectral turnover $f_{\rm cut}^{\rm spec}$ for $\sigma > 0$:** Loops born with $\ell_i = \alpha t_i = \ell_{\rm cr}$ at $t_{\rm cr} = \ell_{\rm cr}/\alpha$ survive to radiate around $t_{\rm emit} = \min(t_0,\, t_{\rm cr} + \ell_{\rm cr}/(\Gamma G\mu)) \gg t_{\rm cr}$. The observed spectral turnover is therefore shifted *upward* in RD by $\sim \sqrt{\alpha/(\Gamma G\mu)}$ relative to the naive birth-epoch frequency $f_{\rm cut}^{\rm birth} = 2/[\ell_{\rm cr}(1+z_{\rm cr})]$:
   - $\sigma = 1$ (artificial Type I kinks, `2408.02364v2`, $\lambda=0.5$): $f_{\rm cut}^{\rm spec} \propto (G\mu)^{1/4}\lambda^{1/4}$, giving deterministic $4.078\times 10^9\,\mathrm{Hz}$ ($G\mu=10^{-7}$; MC median $4.096\times 10^9$, 95% $[3.435,\,4.752]\times 10^9$), $7.255\times 10^8\,\mathrm{Hz}$ ($10^{-10}$; MC median $7.286\times 10^8$, 95% $[6.109,\,8.452]\times 10^8$), and $1.296\times 10^8\,\mathrm{Hz}$ MC median (95% $[1.087,\,1.504]\times 10^8$) at $10^{-13}$ — far above LISA/LVK/ET/CE.
   - $\sigma = 1/2$ (Burden cusps, `2305.08155` Eq. 53, $\Gamma_0=88$, baseline $\kappa_p = 88/(2\sqrt{\pi}) = 24.824$): $f_{\rm cut}^{\rm spec} \propto (G\mu)^{3/4}$, giving $1.676\times 10^6\,\mathrm{Hz}$ ($10^{-7}$), $9.466\times 10^3\,\mathrm{Hz}$ ($10^{-10}$), and **$64.15\,\mathrm{Hz}$** ($10^{-13}$, directly in the LVK/ET/CE band). Because `2305.08155` Eq. (53) contains a $4\pi = 12.57\times$ dimensional/factor ambiguity (see Section 5 / Fig. 2 right), we also evaluate the alternative $\kappa_p = 2\sqrt{\pi}\times 88 = 312.0$, which lowers $f_{\rm cut}^{\rm spec}$ to $1.334\times 10^5\,\mathrm{Hz}$ ($10^{-7}$), $766.6\,\mathrm{Hz}$ ($10^{-10}$), and **$5.29\,\mathrm{Hz}$** ($10^{-13}$).
   - $\sigma = 1/3$ (cusp-based $Z'$ + Majorana loss, `2606.26805`, $m_{Z'}\delta=1$, $\mu\delta^2=\pi$): $f_{\rm cut}^{\rm spec} \propto (G\mu)^{5/4}$, giving $3.315\times 10^{12}\,\mathrm{Hz}$ ($10^{-7}$), $5.898\times 10^8\,\mathrm{Hz}$ ($10^{-10}$), and $1.085\times 10^5\,\mathrm{Hz}$ ($10^{-13}$).

3. **Hybrid $f_{\rm NG}$ bounds, crossover, and LISA reach:** Pooling the two disjoint network-loop campaigns (`arXiv:2103.16248`: $0/31$; `arXiv:2408.02364v2`: $0/69$, max $\Delta t_{\rm dec}/L_0 = 0.366$, max $\Delta t_{\rm dec}/T_{\rm osc} = 0.733$; note `2408.02364v2` itself does not pool or quote $f_{\rm NG}$) gives an exact one-sided 95% Clopper–Pearson upper bound $f_{\rm NG} < 0.0295$ ($0/100$; $0/69$ alone: $<0.0425$; $0/31$ alone: $<0.0921$). For BOS + SM $g_*$ ($n_{\max}=10^9$):
   - Pure $\sigma=0$ network loops ($f_{\rm NG}=0$) are **undetectable by LISA** (AA PLS, $\mathrm{SNR}=10$, $T_{\rm obs}=3\,\mathrm{yr}$, minimum $h^2\Omega_{\rm PLS} = 1.924\times 10^{-13}$ at $2.655\,\mathrm{mHz}$) even at the exact CMB AH bound $G\mu = 2.0\times 10^{-7}$ (`arXiv:1609.03386`), where $h^2\Omega_{\rm GW}^{\sigma=0}$ peaks at $1.137\times 10^{-15}$ in the LISA band ($[10^{-4}, 10^{-1}]\,\mathrm{Hz}$; $9.906\times 10^{-16}$ at $1\,\mathrm{mHz}$).
   - At the exact $G\mu = 2.0\times 10^{-7}$ grid point, LISA reaches down to $f_{\rm NG} \ge 1.513\times 10^{-5}$ (and $f_{\rm NG} \ge 4.864\times 10^{-4}$ at $G\mu = 10^{-10}$), while the $\sigma=0$ RD plateau overtakes the NG branch only below $f_{\rm NG}^{\rm cross} = 1.023\times 10^{-7}$ at $G\mu = 2.0\times 10^{-7}$, $3.617\times 10^{-8}$ at $10^{-7}$, and $1.144\times 10^{-12}$ at $10^{-10}$.
   - At exact $G\mu = 2.0\times 10^{-7}$, NANOGrav 15yr (`arXiv:2306.16219`, $\log_{10}G\mu < -9.71$ for `stable-n+SMBHB`, corresponding to $h^2\Omega_{\rm GW}(10\,\mathrm{nHz}) = 1.645\times 10^{-9}$) constrains $f_{\rm NG} \lesssim 0.0633$, while LVK O3 (`arXiv:2101.12248`, $\Omega_{\rm GW}(25\,\mathrm{Hz})\le 5.8\times 10^{-9}$, $h^2\Omega_{\rm GW}\le 2.635\times 10^{-9}$) gives $f_{\rm NG}\lesssim 0.2975$.

4. **Re-audit of `arXiv:2408.02364v2` lattice data (four concrete findings):**
   - **Table 1 Type II duplication:** All 6 printed Type II rows in Appendix A Table 1 of `arXiv:2408.02364v2` are bit-for-bit identical to Type I rows 9–14 ($v_1=0.3, v_2=0.6$). We do **not** double-count them; Type II is treated only via Sec. III's reported fit ($C_{\rm II}=47\pm 19$).
   - **Sec. IV vs Sec. V rounding discrepancy:** Sec. IV quotes $\tilde P_{\rm GW} = 54\pm 16$ and $\tilde P_{\rm part} = 7.8\pm 0.3$ (exact ratio $(6.92\pm 2.07)(v/m_{\rm p})^2$; Table 2 refit $(6.97\pm 2.08)(v/m_{\rm p})^2$), whereas Sec. V writes $\simeq 5(v/m_{\rm p})^2$ ($27.8\%$ lower, $0.93\sigma$).
   - **BPS vortex explanation of $\tilde E_{\rm str,0}/\tilde L_0 \approx 1.96$ vs $\tilde\mu=\pi$:** Solving the exact radial Bogomol'nyi vortex BVP ($\tilde\mu = 3.141597$, rel. err. $1.51\times 10^{-6}$) shows that the core weight $W(\varphi) = [V(\varphi)/W_0]\Theta(v^2/2-|\varphi|^2)$ captures $45.92\%$ of $\tilde\mu$ ($1.4426$). Multiplying by the average Lorentz factor $\gamma=(1-\bar v^2)^{-1/2}$ from `arXiv:2103.16248` gives $1.862$ ($\bar v^2=0.40$, vs observed $1.956\pm 0.106$) for network loops and $2.040$ ($\bar v^2=0.50$, vs observed $2.263\pm 0.016$) for artificial loops.
   - **Finite-volume wrap-ratio trend in Table 2 ($n=69$):** Every network loop in `2408.02364v2` Table 2 has $\tilde L_0/\tilde L_{\rm B} \in [1.19,\,9.61]$. A two-variable regression yields
     $$\ln\!\left(\frac{\Delta\tau_{\rm dec}}{\tilde L_0}\right) = (-1.466\pm 0.211) + (0.0754\pm 0.0370)\ln\tilde L_0 - (0.2950\pm 0.0619)\ln\!\left(\frac{\tilde L_0}{\tilde L_{\rm B}}\right),$$
     equivalently $\Delta\tau_{\rm dec}/\tilde L_0 \propto \tilde L_0^{-0.220}\tilde L_{\rm B}^{+0.295}$, with HC3 robust SEs $\pm 0.0342$ ($p_{\rm perm}=0.048$, Freedman–Lane, 20,000 permutations) for $\ln\tilde L_0$ and $\pm 0.0638$ ($t_{\rm HC3}=-4.62$, $p_{\rm perm}=5\times 10^{-5}$) for $\ln(\tilde L_0/\tilde L_{\rm B})$. Diagnostics confirm modest collinearity ($\mathrm{corr}(\ln\tilde L_0,\ln\tilde L_{\rm B})=0.8059$, $\mathrm{corr}(\ln\tilde L_0,\ln(\tilde L_0/\tilde L_{\rm B}))=0.6935$, $\mathrm{VIF}=1.9267$); a 10-box fixed-effects fit gives $\beta_{\ln\tilde L_0} = -0.2079\pm 0.0484$ ($t=-4.30$, $\mathrm{df}=58$); restricting to $\Delta\tilde x=0.25$ ($n=68$) leaves coefficients virtually unchanged ($+0.0810, -0.2974$); adding $\ln\tilde\ell_{\rm str}$ is not significant ($-0.0820\pm 0.0597$, $t=-1.37$). As an extreme sensitivity illustration (not a cosmological prediction, given box-time and selection confounding), extrapolating $\sigma_{\rm FV}=+0.0754$ ($\kappa_p(r_c)=4.446$) to $\tilde L_0/\tilde L_{\rm B}\to 1$ across $\sim 30$ decades raises $h^2\Omega_{\rm GW}(1\,\mathrm{mHz})$ at $G\mu=10^{-7}$ from $2.513\times 10^{-16}$ to $2.346\times 10^{-13}$ ($933\times$, slightly above the LISA AA PLS minimum $1.924\times 10^{-13}$), peaking at $5.092\times 10^{-10}$ at $5.62\times 10^{-14}\,\mathrm{Hz}$ (Fig. 2, left).

5. **Loop production function (LPF) systematic and energy-conservation cap:** At fixed $\sigma=0, G\mu=10^{-10}, f=1\,\mathrm{mHz}$ (`sensitivity.json`), varying BOS vs VOS changes $h^2\Omega_{\rm GW}$ by $-5.9\%$; varying $\alpha\in[0.03,0.30]$ at fixed energy injection shifts it by $+4.7\%$ to $-2.5\%$; varying $q\in\{4/3,5/3,2\}$ or smoothed $P_n$ shifts it by $-16.3\%$ to $+8.2\%$ (at $1\,\mathrm{nHz}$: $0.33\times$ to $1.34\times$); omitting SM $g_*(T)$ raises it by $2.16\times$. **Crucially, naively applying the LRS LPF while retaining the NG small-loop cutoff $\gamma_c = 20(G\mu)^{1.4}$ produces a $9.34\times 10^6\times$ jump ($2.629\times 10^{-22}\to 2.455\times 10^{-15}$), which is an unphysical violation of scaling energy conservation**: raw LRS injects $\dot\rho = 5.521\times 10^5\,\mu/t^3$ in RD ($9.59\times 10^5\times$ exact BOS $\mathcal{C}_{\rm BOS}\alpha/16 = 0.5758\,\mu/t^3$, and $1.518\times 10^4\,\mu/t^3$ in MD vs exact BOS $d_H=3t$ value $0.2667\,\mu/t^3$, $5.69\times 10^4\times$). Truncating LRS in `sensitivity.json` at the conservative cutoffs $\gamma_{\min,\rm econ}^{\rm RD}=0.004471$ and $\gamma_{\min,\rm econ}^{\rm MD}=0.001571$ (computed using `I_bos_rad` $=\mathcal{C}_{\rm BOS}\alpha_H/16 = 0.2879\,\mu/t^3$ and `I_bos_mat` $=0.1897\,\mu/t^3$; matching the exact `0.5758` / `0.2667` rates lowers these to `0.001611` / `0.000759`, still $\mathcal{O}(1)\times$ BOS) brings LRS right back to **$1.429\times 10^{-22}$ ($0.544\times$ of BOS)** at $1\,\mathrm{mHz}$ (Fig. 5c). Thus, the true open systematic for $\sigma=0$ is whether a local AH network emits a super-scaling population of small loops, not simply replacing BOS with energy-conserving LRS.

---

## 1. Sources Opened and Prior-Work Boundary

All citations below were opened and read directly (via arXiv HTML/abstracts):

- **Dimitriou, Figueroa, Simakachorn & Zaldívar (2026)**, `arXiv:2508.05395v2` (Sec. 3.1–3.2, 4.1, 4.4, App. A, C, D): Explicitly states (§4.4) that no GWB spectral template for a local field-theory network with particle losses exists yet; provides BOS/VOS/LRS formulas and LISA AA TDI noise/PLS equations (D.1)–(D.5), (5.6).
- **Sesana & Figueroa (2026)**, *ARAA* 64, 537–586, `arXiv:2512.18822v2` (§4.4.1): Reaffirms a frequency template for local AH strings with particle losses is still missing.
- **Zhao, Bian & Shu (2026)**, *PRD* 114, 023539, `arXiv:2507.00685v2`: Extracts transfer function $F(k/H,m_s/H)$ from $1024^3$ AH networks for $e=0.0005$ and $0.05$ only; excludes strongly coupled local strings ($m_v/m_s = 1$) because they deviate from a single power law and peak near $k\sim m_s$.
- **Okada & Seto (2026)**, `arXiv:2606.26805` (Sec. II, IV–V): NG loop distribution with cusp-based gauge + Majorana particle loss ($\sigma = 1/3$, Eqs. 47–55; Eq. 50 uses reduced Planck mass $M_P = 2.435\times 10^{18}\,\mathrm{GeV}$); produces only an ultra-high-frequency cutoff.
- **Baeza-Ballesteros, Copeland, Figueroa & Lizarraga (2025)**, *PRD* 112, 043540, `arXiv:2408.02364v2`: Lattice measurements of simultaneous GW and particle emission for 69 network loops ($L_0/r_c\in[284.7,5860.9]$) and 14 unique Type I artificial loops (Tables 1–2).
- **Hindmarsh, Lizarraga, Urio & Urrestilla (2021)**, *PRD* 104, 043519, `arXiv:2103.16248`: 31 Minkowski network loops ($0/31$ long-lived, $f_{\rm NG}<0.1$, $t_{\rm life}/\ell_{\rm init}=0.14\pm 0.04$, $\bar v^2=0.40\pm 0.04$; artificial $\bar v^2=0.500\pm 0.004$).
- **Kume & Hindmarsh (2024/2025)**, *JCAP* 12 (2024) 001, `arXiv:2404.02705v3`: Multiplies pure-NG templates by a constant $f_{\rm NG}$ without modifying $\dot\ell$; note a typographical error in its Eqs. (10) and (13) where $(1/2-2\chi_m)$ should read $(3\nu_m-2\chi_m-1)=(1-2\chi_m)$ per `arXiv:2508.05395v2` Eq. (4.1).
- **Rybak (2025)**, *EPJC* 85, 967, `arXiv:2305.08155` (Sec. 4.3, 5): Massive Kalb–Ramond dual description giving $\tau_*\propto \ell^2$ (cuspless) and $\tau_*\propto \ell^{3/2}$ ($\Gamma_0\approx 88$, Burden cusps, $\sigma=1/2$). Its Eq. (53) literally prints $-\Gamma_0\sqrt{M}/(2\sqrt{\ell\pi})$ (dimensionally $L^{-1}$, inconsistent with its own $\Gamma(\ell)\approx \Gamma_0(M/4\pi)^{-0.53}\ell^{-0.53}$ and Eq. 50), producing a $4\pi=12.57\times$ factor ambiguity between $\kappa_p = 88/(2\sqrt{\pi}) = 24.824$ and $\kappa_p = 2\sqrt{\pi}\times 88 = 312.0$ (both plotted in Fig. 2, right).
- **Matsunami, Pogosian, Saurabh & Vachaspati (2019)**, *PRL* 122, 201301, `arXiv:1903.05102`: Artificial AH loop kink-collision decay ($\tau_*\propto L^2$, $\sigma=1$).
- **Saikawa & Shirai (2018)**, `arXiv:1803.01038v2` (App. C, Eqs. C.1–C.9, Table 1): SM $g_{*\rho}(T)$ and $g_{*s}(T)$.
- **Observational bounds:** **Lizarraga et al. (2016)**, *JCAP* 10 (2016) 042, `arXiv:1609.03386` (Planck AH CMB $G\mu < 2.0\times 10^{-7}$, 95% CL); **NANOGrav Collaboration (2023)**, `arXiv:2306.16219` (`stable-n+SMBHB`: $\log_{10}G\mu < -9.71$); **LIGO–Virgo–KAGRA (2021)**, `arXiv:2101.12248` (O3 isotropic stochastic $\Omega_{\rm GW}\le 5.8\times 10^{-9}$ at $25\,\mathrm{Hz}$, Model A $G\mu < 9.6\times 10^{-9}$).

---

## 2. Exact Lattice Re-Extraction, BPS Audit, and Finite-Volume Analysis

Script: [lattice_reanalysis.py](file://lattice_reanalysis.py) → [lattice_fits.json](file://data/lattice_fits.json), [bb2025_table1_artificial_type1.csv](file://data/bb2025_table1_artificial_type1.csv), [bb2025_table2_network_loops.csv](file://data/bb2025_table2_network_loops.csv).

In `arXiv:2408.02364v2`, $V(\varphi)=\lambda(|\varphi|^2-v^2/2)^2$, $m_s=\sqrt{2\lambda}\,v$, $m_g=ev$, critical coupling $e^2/\lambda=2\implies m_g=m_s=1/r_c$, and dimensionless units are $\tilde L = \sqrt{\lambda}\,v L = (L/r_c)/\sqrt{2}$, $\tau = \sqrt{\lambda}\,v t$, $\tilde E_{\rm str} = (\sqrt{\lambda}/v)E_{\rm str}$. Therefore $\tilde\mu = \mu/v^2 = \pi$, $(v/m_{\rm p})^2 = 8G\mu$, and $\tilde P_{\rm GW} = (\pi/8)\Gamma$, so $\Gamma_{\rm NG}=50$ corresponds to $\tilde P_{\rm GW}^{\rm NG} = 19.635$, $\tilde P_{\rm GW}^{\rm art}=24.2\pm 1.4\Rightarrow \Gamma_{\rm art}=61.625\pm 3.565$, and $\tilde P_{\rm GW}^{\rm net}=54\pm 16\Rightarrow \Gamma_{\rm net}=137.510\pm 40.744$.

### Table 1: Reproduction of `arXiv:2408.02364v2` Fits and Parameter Mapping

| Quantity | Published (`2408.02364v2`) | Our Refit (method) | Notes |
|---|---|---|---|
| Network $c_1, c_2$ ($\Delta\tau_{\rm dec}=c_1\tilde L_0+c_2$) | $0.247\pm 0.010,\; 3\pm 19$ | $0.2465\pm 0.0097,\; 3.38\pm 18.65$ (OLS) | $\kappa_p^{(L)}=1/c_1=4.057\pm 0.160$ |
| Network $d_1, d_2$ ($\Delta\tau_{\rm dec}=d_1\tilde E_{\rm str,0}+d_2$) | $0.129\pm 0.005,\; -2\pm 17$ | $0.1291\pm 0.0048,\; -1.81\pm 17.75$ (OLS) | $\tilde P_{\rm part}=7.75\pm 0.29$; $\kappa_p^{(E/\pi)}=2.466\pm 0.092$ |
| Network $\alpha, \beta$ (power-law fits) | $0.95\pm 0.03,\; 0.99\pm 0.03$ | $0.9532\pm 0.0307,\; 0.9877\pm 0.0323$ (log-OLS) | $\gamma = \alpha(1-\beta)/\beta = 0.0119\pm 0.0344$ (boot) |
| Network $\tilde P_{\rm GW}/\tilde P_{\rm part}$ coeff | $\simeq 5$ (Sec. V) | $6.92\pm 2.07$ (Sec. IV); $6.97\pm 2.08$ (Table 2) | $27.8\%$ Sec. IV vs V rounding mismatch |
| Type I $A\times 10^3, \alpha_{\rm art}$ ($n=14$) | $21\pm 3,\; 2.027\pm 0.025$ | $21.78\pm 3.23,\; 2.0271\pm 0.0250$ (NLS) | Log-OLS gives $\alpha_{\rm art}=2.077\pm 0.021$ |
| Type I $B\times 10^3, \beta_{\rm art}$ ($n=14$) | $5.4\pm 1.0,\; 1.988\pm 0.026$ | $5.38\pm 0.96,\; 1.9878\pm 0.0265$ (NLS) | Exact match |
| Type I $C_{\rm art}(r_c) = \sqrt{2}/(2\sqrt{AB})$ | $66\pm 7$ | $65.34\pm 13.49$ (NLS boot; fixed $p=2$: $62.82$) | Log-OLS sys: $90.25$; $\kappa_p^{\rm art}=20.80\pm 4.29$ |
| Type I $\delta = \alpha_{\rm art}(\beta_{\rm art}-1)/\beta_{\rm art}-1$ | $0.007\pm 0.018$ | $0.0074\pm 0.0297$ (NLS boot) | Type II printed rows duplicate Type I rows 9–14 |

*Note on `arXiv:2103.16248`:* $c_1 = 0.14\pm 0.04 \implies \kappa_p^{\rm H21} = 7.143\pm 2.041$ (cf. circular-loop free collapse $t_c/L = 1/(2\pi)=0.159$, $\kappa_p = 2\pi$).

### Table 2: Finite-Volume Diagnostics (`2408.02364v2` Table 2, $n=69$) & Exact $f_{\rm NG}$ Bounds

Every loop in Table 2 satisfies $\tilde L_0/\tilde L_{\rm B} \in [1.19,\,9.61]$, with $\mathrm{corr}(\ln\tilde L_0,\ln\tilde L_{\rm B}) = 0.8059$, $\mathrm{corr}(\ln\tilde L_0,\ln(\tilde L_0/\tilde L_{\rm B})) = 0.6935$, and $\mathrm{VIF} = 1.9267$. Leave-one-box-size-out checks keep the wrap-ratio slope $\beta_{\ln(\tilde L_0/\tilde L_{\rm B})}$ between $-0.354$ and $-0.241$ (all $\le -3.7\sigma$), ruling out any single box driving the effect (Fig. 4). *Caveat:* with published Table 2 alone we cannot disentangle finite-volume wrap-ratio physics from box-dependent evolution-time or loop-selection confounding.

| Subset | $n$ | $\beta_{\ln\tilde L_0}$ | $\beta_{\ln(\tilde L_0/\tilde L_{\rm B})}$ | Interpretation |
|---|---:|---:|---:|---|
| Full Table 2 (`ln(dt/L0)` ~ `1+lnL0+lnWrap`) | 69 | $+0.0754\pm 0.0370$ (HC3 $\pm 0.0342$, $p_{\rm perm}=0.048$) | $-0.2950\pm 0.0619$ (HC3 $\pm 0.0638$, $p_{\rm perm}=5\times 10^{-5}$) | Equiv.: $\Delta\tau_{\rm dec}/\tilde L_0 \propto \tilde L_0^{-0.220}\tilde L_{\rm B}^{+0.295}$ |
| 10-box fixed effects (`N, L_tilde_B`) | 69 | $-0.2079\pm 0.0484$ ($t=-4.30$, $\mathrm{df}=58$) | (absorbed into FE) | Significant negative within-box slope |
| $\Delta\tilde x = 0.25$ only | 68 | $+0.0810$ | $-0.2974$ | Unchanged by lattice spacing |
| Full Table 2 + $\ln\tilde\ell_{\rm str}$ | 69 | (controlled) | (controlled) | $\beta_{\ln\tilde\ell_{\rm str}}=-0.0820\pm 0.0597$ ($t=-1.37$, n.s.) |
| Fixed $N=1024, \tilde L_{\rm B}=256$ | 23 | $-0.3935\pm 0.0991$ | (absorbed into $\ln\tilde L_0$) | $4.0\sigma$ negative trend at fixed box |
| Fixed $N=2240, \tilde L_{\rm B}=560$ | 13 | $-0.1178\pm 0.1495$ | (absorbed) | Consistent negative sign |
| Fixed $N=512, \tilde L_{\rm B}=128$ | 11 | $-0.0104\pm 0.0720$ | (absorbed) | Flat within error |
| $L_0/r_c \le 3000$ (FV reg) | 50 | $+0.064\pm 0.057$ | $-0.230\pm 0.074$ | Marginal $\alpha=0.941\pm 0.045$ |
| $L_0/r_c > 3000$ (FV reg) | 19 | $+0.329\pm 0.176$ | $-0.403\pm 0.173$ | Marginal $\alpha=1.571\pm 0.159$ |

Exact one-sided 95% Clopper–Pearson upper bounds $p_{95}=1-0.05^{1/n}$ for $k=0$ long-lived loops:
- `2103.16248` ($0/31$, Minkowski): $f_{\rm NG} < 0.0921$ (rule of three: $0.0968$).
- `2408.02364v2` ($0/69$, RD + extra-fattening + Minkowski; max $\Delta t_{\rm dec}/L_0 = 0.366$, max $\Delta t_{\rm dec}/T_{\rm osc} = 0.733$): $f_{\rm NG} < 0.0425$.
- Pooled ($0/100$, disjoint campaigns): $f_{\rm NG} < 0.0295$ ($99\%$ CL: $<0.0450$).
- `2408.02364v2` length bins: $L_0/r_c\ge 500$ ($n=67$): $<0.0437$; $\ge 1000$ ($n=57$): $<0.0512$; $\ge 2000$ ($n=34$): $<0.0843$; $\ge 3000$ ($n=19$): $<0.1459$; $\ge 4000$ ($n=13$): $<0.2058$; $\ge 5000$ ($n=3$): $<0.6316$.

---

## 3. Exact Boltzmann Characteristic Formulation

Implemented in [cosmology.py](file://cosmology.py) and [gw_spectrum.py](file://gw_spectrum.py).

For flat $\Lambda$CDM ($h=0.674$, $\Omega_{m,0}=0.308$, $\Omega_{\rm de,0}=0.692$, $\Omega_{r,0}h^2=4.183\times 10^{-5}$, $T_0=2.7255\,\mathrm{K}$) with SM $g_{*\rho}(T), g_{*s}(T)$ from `arXiv:1803.01038v2` App. C (verified at $T_0$: $g_{*\rho}=3.3830, g_{*s}=3.9310$; continuity at $120\,\mathrm{MeV}$: $19.7674$ vs $19.7635$; $t_0=13.878\,\mathrm{Gyr}$, $z_{\rm eq}=3331.8$, $t_{\rm eq}=53.12\,\mathrm{kyr}$), the loop number density obeys
$$\frac{1}{a^3}\frac{\partial}{\partial t}\!\left(a^3\mathtt{n}(\ell,t)\right) - \frac{\partial}{\partial\ell}\!\left(g(\ell)\,\mathtt{n}(\ell,t)\right) = \mathtt{f}(\ell,t).$$
Define the exact decay-time function $T(\ell) = \int_0^\ell d\ell'/g(\ell') = (\ell_{\rm cr}/g_{\rm gw})\,\mathcal{I}_\sigma(\ell/\ell_{\rm cr})$ with $\ell_{\rm cr}=r_c(\kappa_p/g_{\rm gw})^{1/\sigma}$ ($\sigma>0$, $g_{\rm gw}=\Gamma G\mu$) and closed-form $\mathcal{I}_\sigma(u)=\int_0^u y^\sigma(1+y^\sigma)^{-1}dy$:
- $\sigma=0$: $T(\ell)=\ell/(\kappa_p+g_{\rm gw})$.
- $\sigma=1$: $\mathcal{I}_1(u)=u-\ln(1+u)$.
- $\sigma=1/2$: $\mathcal{I}_{1/2}(u)=u-2\sqrt{u}+2\ln(1+\sqrt{u})$.
- $\sigma=1/3$: $\mathcal{I}_{1/3}(u)=u-\frac{3}{2}u^{2/3}+3u^{1/3}-3\ln(1+u^{1/3})$.
- General $\sigma>0$ (including small $\sigma=0.0754$ pure-particle fallback when $\ell_{\rm cr}>e^{600}r_c$): ${}_2F_1$ with asymptotic expansions.

Along characteristics $T(\ell_i)=T(\ell)+(t-t_i)$ with Jacobian $\partial\ell_i/\partial\ell = g(\ell_i)/g(\ell)$, the exact solution is
$$\mathtt{n}(\ell,t) = \frac{1}{g(\ell)}\int_{t_{\rm form}}^{t}dt_i\left(\frac{a(t_i)}{a(t)}\right)^3 g(\ell_i)\,\mathtt{f}(\ell_i,t_i).$$
For delta-function RD production $\mathtt{f}(\ell_i,t_i)=(\mathcal{C}/d_H^5)\delta(\ell_i/d_H-\alpha_H)$ (BOS: $\mathcal{C}=92.126$, $\alpha_H=0.05$; VOS: $\mathcal{C}=86.4$, $\alpha_H=0.05$), the unique root $t_i^*(\ell,t)$ of the 1D monotonic function $G(t_i)\equiv T(\alpha_H d_H(t_i))+t_i = T(\ell)+t$ gives
$$\mathtt{n}_{\rm RD}(\ell,t) = \frac{\mathcal{C}}{d_H^4(t_i^*)}\left(\frac{a(t_i^*)}{a(t)}\right)^3\frac{g(\ell_i^*)}{g(\ell)\,[g(\ell_i^*)+\alpha_H\dot d_H(t_i^*)]}\,\Theta(t_i^*-t_{\rm form})\,\Theta(t-t_i^*).$$
In constant-DOF RD ($d_H=2t$, $\alpha=2\alpha_H=0.10$) with $\sigma=0$ ($\lambda_0=\kappa_p+g_{\rm gw}$), this reduces analytically to
$$t_i^* = \frac{\ell+\lambda_0 t}{\alpha+\lambda_0}, \qquad \mathtt{n}_{\sigma=0}(\ell,t) = \frac{\mathcal{C}}{16}\frac{(\alpha+\lambda_0)^{3/2}}{t^{3/2}(\ell+\lambda_0 t)^{5/2}}\,\Theta(\alpha t-\ell),$$
which conserves loop energy rate density exactly ($\int_0^{\alpha t}\lambda_0\mathtt{n}\,d\ell \to \frac{\mathcal{C}\alpha}{16t^3} = \frac{\mathcal{C}\alpha_H}{8t^3} = 0.5758\,t^{-3}$ as $\lambda_0\gg\alpha$; note `sensitivity.json` stored the conservative half-value `I_bos_rad` $=\mathcal{C}\alpha_H/16 = 0.2879\,t^{-3}$), whereas naive BOS replacement $\Gamma G\mu\to\lambda_0$ undercounts by $[(\alpha+\lambda_0)/\alpha]^{3/2} = 268.04$ (at $\lambda_0=4.057, \alpha=0.10$).

For BOS MD ($\mathtt{f}_m = 5.34\,d_H^{-5}(\ell_i/d_H)^{-1.69}\Theta(0.06-\ell_i/d_H)\Theta(\ell_i/d_H-g_{\rm gw})$, injecting $0.2667\,\mu/t^3$ for $d_H=3t$; `sensitivity.json` used `3^3.31` giving `I_bos_mat` $=0.1897\,\mu/t^3$) and LRS ($\mathtt{f}_{\rm LRS}=C_0(1-\nu)^{1+2\chi}(3\nu-2\chi-1)t_i^{-5}(\ell_i/t_i)^{2\chi-3}$), the exact characteristic integral is evaluated via split Gauss–Legendre quadrature with `dt_lo = min(dc_a * 1e-8, 1e-5 * el_a / gel_a)` plus an exact `[0, dt_lo]` slab (`gw_spectrum.py:461-485`) cached on a log-spaced $(\ell/t, t)$ table. Direct pure-MD verification at $t=10^{15}\,\mathrm{s}$ ($d_H/t=2.67344$, $\kappa_p=1000$) yields `num/ana = [1.000054, 1.000038, 1.000007]` at $x=0.05, 0.10, 0.15$ (**$<0.006\%$ error**; $0$ at $x=0.17$ since $x/d_H>0.06$). The GW spectrum is
$$h^2\Omega_{\rm GW}(f) = \frac{8\pi h^2(G\mu)^2}{3H_0^2}\sum_{n=1}^{n_{\max}} P_n \frac{2n}{f}\int_0^{z_{\rm form}}\frac{dz}{H(z)(1+z)^6}\,\mathtt{n}\!\left(\frac{2n}{(1+z)f},\,t(z)\right),$$
summing $n=1\ldots 200$ directly and $n\in(200.5,n_{\max}+0.5]$ via `n_log=160`-node Gauss–Legendre quadrature in $\ln n$ (default `n_log=180` in `evaluate_template.py`), with $P_n = (\Gamma/\zeta(q))n^{-q}$ (plus a BO17-inspired smoothed-$P_n$ proxy). Network formation is set at $T_{\rm PT}=v=\sqrt{8G\mu}\,m_{\rm p}$ and loop cutoff at $\ell_{\min}=r_c$.

---

## 4. Validation and Numerical Convergence

### Table 3: Analytical & Literature Benchmarks (`n_max = 10^9, n_log = 160`)

| Test | Numerical | Analytic / Published | Ratio |
|---|---:|---:|---:|
| Pure NG BOS RD plateau ($G\mu=10^{-7}$, const DOF) | $1.5239\times 10^{-8}$ | $1.5220\times 10^{-8}$ (inf-$n$) | $1.00127$ (tail-corr: $1.00210$) |
| $\sigma=0$ RD plateau ($G\mu=10^{-7}$, $\kappa_p=4.057$, const DOF) | $5.5036\times 10^{-16}$ | $5.5048\times 10^{-16}$ (inf-$n$) | $0.99977$ (tail-corr: $1.00061$) |
| $\sigma=0$ RD plateau ($G\mu=10^{-7}$, $\kappa_p=0.100$, const DOF) | $2.7039\times 10^{-14}$ | $2.7053\times 10^{-14}$ (inf-$n$) | $0.99949$ (tail-corr: $1.00032$) |
| $\sigma=0$ RD plateau ($G\mu=10^{-7}$, $\kappa_p=0.010$, const DOF) | $5.2367\times 10^{-13}$ | $5.2406\times 10^{-13}$ (inf-$n$) | $0.99925$ (tail-corr: $1.00008$) |
| $\sigma=0$ RD plateau ($G\mu=10^{-9}, 10^{-11}$, $\kappa_p=4.057$) | $5.535\times 10^{-20},\,5.546\times 10^{-24}$ | $5.505\times 10^{-20},\,5.505\times 10^{-24}$ | $1.0055,\,1.0074$ |
| $\sigma=0$ exact / naive BOS replacement ($\kappa_p=4.057$) | $271.22$ | $268.04$ | $1.0119$ |
| Pure NG characteristic vs BOS closed-form (`1 mHz`, const DOF) | $0.9912$ ratio | $1.000$ (cf. `0.1821/0.1800`) | Within $0.9\%$ |
| VOS / BOS mean ratio in LISA band (`2508.05395v2` Fig. 3: $<20\%$ lower) | $0.9378$ | $\approx 0.94$ | Match |
| SM $g_*$ / const-DOF ratio (`1 mHz` / `10 Hz`, $G\mu=10^{-11}$) | $0.8870$ / $0.5469$ | Expected EW/QCD drop | Consistent |
| BOS MD pure-MD $\mathtt{n}(\ell,t)$ ($\kappa_p=1000$, $x=0.05,0.10,0.15$) | — | exact slab check | $1.00005, 1.00004, 1.00001$ |
| Okada & Seto (`2606.26805`, reduced $M_P$) $\sigma=1/3$ cutoff | $f_{\rm cut}(10^{-21},10^{40})=158.2\,\mathrm{Hz}$ | Sec. IV.2 flat region gone | Match (Fig. 5b) |
| $\sigma=1$ / pure NG at `1 mHz` ($G\mu=10^{-7}$, $\Gamma_{\rm art}=61.62$ vs $50$) | $0.8931$ | $\sqrt{50/61.62}=0.9008$ | $0.8\%$ |

*(Analytic RD harmonic tail $\int_{n_{\max}}^\infty n^{-4/3}dn / \zeta(4/3) = 3 n_{\max}^{-1/3}/\zeta(4/3)$ is $1.795\%$ at $10^5$, $0.833\%$ at $10^6$, $0.0833\%$ at $10^9$, and $0.0387\%$ at $10^{10}$.)*

### Table 4: Numerical Convergence (Production Uses $n_{\max}=10^9$, $n_{\log}=160$, $n_z=800$, $n_{\rm quad,MD}=80$, $n_{\rm quad,LRS}=160$, $N_{\rm MC}=5000$)

**Harmonic cutoff $n_{\max}$ progression ($\sigma=0$, $G\mu=10^{-7}$, BOS + SM $g_*$):**

| $n_{\max}$ | $10^{-15}\,\mathrm{Hz}$ | $1\,\mathrm{nHz}$ | $10\,\mathrm{nHz}$ | $1\,\mathrm{mHz}$ | $100\,\mathrm{Hz}$ |
|---:|---:|---:|---:|---:|---:|
| $10^3$ | $3.8939\times 10^{-14}$ | $5.9415\times 10^{-16}$ (`-70.7%`) | $4.6180\times 10^{-16}$ (`-61.3%`) | $2.1529\times 10^{-16}$ (`-15.5%`) | $1.9555\times 10^{-16}$ (`-8.6%`) |
| $10^4$ | $3.8939\times 10^{-14}$ | $9.1888\times 10^{-16}$ (`-54.7%`) | $5.2748\times 10^{-16}$ (`-55.8%`) | $2.3248\times 10^{-16}$ (`-8.7%`) | $2.0513\times 10^{-16}$ (`-4.2%`) |
| $10^5$ | $3.8939\times 10^{-14}$ | $1.3481\times 10^{-15}$ (`-33.5%`) | $6.7823\times 10^{-16}$ (`-43.1%`) | $2.4179\times 10^{-16}$ (`-5.1%`) | $2.0963\times 10^{-16}$ (`-2.1%`) |
| $10^6$ | $3.8939\times 10^{-14}$ | $1.7222\times 10^{-15}$ (`-15.0%`) | $8.7731\times 10^{-16}$ (`-26.4%`) | $2.4638\times 10^{-16}$ (`-3.3%`) | $2.1171\times 10^{-16}$ (`-1.1%`) |
| $10^7$ | $3.8939\times 10^{-14}$ | $1.9834\times 10^{-15}$ (`-2.1%`) | $1.0514\times 10^{-15}$ (`-11.8%`) | $2.4869\times 10^{-16}$ (`-2.3%`) | $2.1295\times 10^{-16}$ (`-0.5%`) |
| **$10^9$ (prod)** | $3.8939\times 10^{-14}$ | $2.0264\times 10^{-15}$ (**`-0.002%`**) | $1.1924\times 10^{-15}$ (**`+0.022%`**) | $2.5134\times 10^{-16}$ (`-1.30%`) | $2.1384\times 10^{-16}$ (**`-0.094%`**) |
| $10^{10}$ (ref) | $3.8939\times 10^{-14}$ | $2.0264\times 10^{-15}$ | $1.1921\times 10^{-15}$ | $2.5465\times 10^{-16}$ | $2.1404\times 10^{-16}$ |

*High-$n$ tail disclosure at $1\,\mathrm{mHz}$:* Because the BOS MD small-loop tail feeds high harmonics up to $n\sim 10^{13}$ at $t_0$, a supplemental high-$n_{\log}=240$ scan at $1\,\mathrm{mHz}$ yields $2.5159\times 10^{-16}$ ($10^9$) $\to 2.5460\times 10^{-16}$ ($10^{10}$) $\to 2.5905\times 10^{-16}$ ($10^{11}$) $\to 2.6278\times 10^{-16}$ ($10^{12}$) $\to 2.6539\times 10^{-16}$ ($10^{13}$), revealing a residual **$\sim 5.5\%$** tail beyond $n_{\max}=10^9$ specifically at $1\,\mathrm{mHz}$ (while $1\,\mathrm{nHz}$, $10\,\mathrm{nHz}$, and $100\,\mathrm{Hz}$ are converged to $\le 0.09\%$). For pure NG ($10^9$ vs $10^{10}$), all five frequencies converge to $\le 0.11\%$ (`1 mHz`: `1.0243e-8` vs `1.0249e-8`, `-0.057%`).

**Grid and MC convergence:**

| Parameter | Coarse | Production | Next | Finest (ref) | Rel. diff (prod vs finest) |
|---|---:|---:|---:|---:|---:|
| $n_z$ ($\sigma=0$, `1 mHz` / `100 Hz`) | $400$: `2.531e-16` / `2.146e-16` | $800$: `2.513e-16` / `2.138e-16` | $1600$: `2.519e-16` / `2.156e-16` | $3200$: `2.502e-16` / `2.154e-16` | `+0.47%` / **`-0.72%`** (SM step jitter) |
| $n_z$ ($\sigma=1$, `1 MHz`) | $400$: `1.7109e-10` | $800$: `1.7109e-10` | $1600$: `1.7109e-10` | $3200$: `1.7109e-10` | `0.000%` |
| $n_{\rm quad}$ (BOS MD, `1e-15 Hz`) | $40$: `3.8929e-14` | $80$: `3.8939e-14` | $160$: `3.8869e-14` | $320$: `3.8885e-14` | `+0.14%` |
| $n_{\rm quad}$ (LRS, `1 mHz` / `100 Hz`) | $40, 80$: `2.448e-15` / `6.549e-16` | $160$: `2.455e-15` / `6.380e-16` | — | $320$: `2.451e-15` / `6.380e-16` | `+0.18%` / **`-0.005%`** (`+2.65%` at $40,80$!) |
| $N_{\rm MC}$ ($\sigma=0$ `1 mHz` med; `[q05,q95]`) | $500$: `2.474e-16` (`[1.13,3.75]`) | $2000$: `2.485e-16` (`[1.28,3.78]`) | $5000$: `2.524e-16` (`[1.31,3.78]`) | — | $\mathrm{sd}/\mu: 0.318\to 0.303\to 0.299$ |

---

## 5. Parametrized Spectrum Template Results

### Table 5: Representative Spectra $h^2\Omega_{\rm GW}(f)$ (BOS + SM $g_*$, $q=4/3$, $\lambda=0.5$, $n_{\max}=10^9$)

All $f_{\rm cut}^{\rm spec}$ entries below are **deterministic** (MC 95% CIs for $\sigma=1$ are listed in Executive Summary #2). The fifth frequency column is the catalog grid point $31.62\,\mathrm{Hz}$ (nearest to $25\,\mathrm{Hz}$); exact $25.0\,\mathrm{Hz}$ values are noted beneath the table.

| $G\mu$ | Model | $f_{\rm cut}^{\rm spec}$ [Hz] | $10^{-15}\,\mathrm{Hz}$ | $10\,\mathrm{nHz}$ | $1\,\mathrm{mHz}$ | $31.62\,\mathrm{Hz}$ | $1\,\mathrm{MHz}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| $2\times 10^{-7}$ | Pure NG | — | $8.661\times 10^{-11}$ | $2.600\times 10^{-8}$ | $1.409\times 10^{-8}$ | $8.823\times 10^{-9}$ | $8.378\times 10^{-9}$ |
| $2\times 10^{-7}$ | $\sigma=0$ (BB25 $L_0$) | — | $1.558\times 10^{-13}$ | $4.505\times 10^{-15}$ | $9.906\times 10^{-16}$ | $8.571\times 10^{-16}$ | $8.565\times 10^{-16}$ |
| $2\times 10^{-7}$ | $\sigma=0$ (BB25 $E/\pi$) | — | $2.560\times 10^{-13}$ | $7.426\times 10^{-15}$ | $1.637\times 10^{-15}$ | $1.416\times 10^{-15}$ | $1.415\times 10^{-15}$ |
| $2\times 10^{-7}$ | $\sigma=0$ (H21) | — | $8.819\times 10^{-14}$ | $2.554\times 10^{-15}$ | $5.609\times 10^{-16}$ | $4.855\times 10^{-16}$ | $4.852\times 10^{-16}$ |
| $10^{-7}$ | Pure NG | — | $2.167\times 10^{-11}$ | $1.901\times 10^{-8}$ | $1.024\times 10^{-8}$ | $6.299\times 10^{-9}$ | $5.926\times 10^{-9}$ |
| $10^{-7}$ | $\sigma=0$ (BB25 $L_0$) | — | $3.894\times 10^{-14}$ | $1.192\times 10^{-15}$ | $2.513\times 10^{-16}$ | $2.147\times 10^{-16}$ | $2.154\times 10^{-16}$ |
| $10^{-7}$ | $\sigma=0$ (single-scale MD) | — | $4.735\times 10^{-14}$ | $7.377\times 10^{-16}$ | $2.502\times 10^{-16}$ | $2.147\times 10^{-16}$ | $2.154\times 10^{-16}$ |
| $10^{-7}$ | $\sigma_{\rm FV}=+0.0754$ (sens.) | — | $5.051\times 10^{-11}$ | $1.878\times 10^{-11}$ | $2.346\times 10^{-13}$ | $1.441\times 10^{-14}$ | $2.048\times 10^{-15}$ |
| $10^{-7}$ | $\sigma=1$ (Type I) | $4.078\times 10^{9}$ | $2.671\times 10^{-11}$ | $1.692\times 10^{-8}$ | $9.149\times 10^{-9}$ | $5.656\times 10^{-9}$ | $5.337\times 10^{-9}$ |
| $10^{-7}$ | $\sigma=1/2$ (Rybak25) | $1.676\times 10^{6}$ | $2.167\times 10^{-11}$ | $1.901\times 10^{-8}$ | $1.024\times 10^{-8}$ | $6.299\times 10^{-9}$ | $4.934\times 10^{-9}$ |
| $10^{-7}$ | $\sigma=1/3$ (OS26) | $3.315\times 10^{12}$ | $2.167\times 10^{-11}$ | $1.901\times 10^{-8}$ | $1.024\times 10^{-8}$ | $6.299\times 10^{-9}$ | $5.926\times 10^{-9}$ |
| $10^{-10}$ | Pure NG | — | $2.170\times 10^{-17}$ | $1.147\times 10^{-9}$ | $4.420\times 10^{-10}$ | $2.366\times 10^{-10}$ | $1.901\times 10^{-10}$ |
| $10^{-10}$ | $\sigma=1$ (Type I) | $7.255\times 10^{8}$ | $2.674\times 10^{-17}$ | $1.048\times 10^{-9}$ | $3.945\times 10^{-10}$ | $2.118\times 10^{-10}$ | $1.711\times 10^{-10}$ |
| $10^{-10}$ | $\sigma=1/2$ (Rybak25) | $9.466\times 10^{3}$ | $2.170\times 10^{-17}$ | $1.147\times 10^{-9}$ | $4.420\times 10^{-10}$ | $2.364\times 10^{-10}$ | $3.804\times 10^{-11}$ |
| $10^{-10}$ | $\sigma=1/3$ (OS26) | $5.898\times 10^{8}$ | $2.170\times 10^{-17}$ | $1.147\times 10^{-9}$ | $4.420\times 10^{-10}$ | $2.366\times 10^{-10}$ | $1.888\times 10^{-10}$ |
| $10^{-10}$ | $\sigma=0$ (BB25 $L_0$) | — | $3.894\times 10^{-20}$ | $1.883\times 10^{-21}$ | $2.658\times 10^{-22}$ | $2.136\times 10^{-22}$ | $2.169\times 10^{-22}$ |
| $10^{-13}$ | $\sigma=1/2$ (Rybak25) | $6.415\times 10^{1}$ | $2.170\times 10^{-23}$ | $5.202\times 10^{-14}$ | $2.400\times 10^{-11}$ | $7.946\times 10^{-12}$ | $2.981\times 10^{-13}$ |

*Exact $25.0\,\mathrm{Hz}$ evaluations:* $G\mu=2\times 10^{-7}$ pure NG $= 8.857\times 10^{-9}$, $\sigma=0$ (BB25 $L_0$) $= 8.546\times 10^{-16}$; $G\mu=10^{-10}$ $\sigma=0$ (BB25 $L_0$) $= 2.140\times 10^{-22}$; $G\mu=10^{-13}$ $\sigma=1/2$ $= 8.245\times 10^{-12}$.

Full $8\times 109$ grids spanning $G\mu\in[10^{-15},10^{-6}]$ (including exact $2.0\times 10^{-7}$) and $f\in[10^{-17},10^{10}]\,\mathrm{Hz}$ are stored in [template_catalog.json](file://data/template_catalog.json) and [template_benchmarks.csv](file://data/template_benchmarks.csv). Note that the first two frequency rows of `template_benchmarks.csv` ($f = 1.0\times 10^{-17}$ and $1.778\times 10^{-17}\,\mathrm{Hz}$) are identically `0.0` across all 14 curves because they lie below the fundamental present-day horizon mode $f_{\rm peak,MD} = 2/(\alpha t_0) = 4.57\times 10^{-17}\,\mathrm{Hz}$.

**Correlated MC uncertainty factor ($\sigma=0$, $N_{\rm MC}=5000$):** The ratio $\Gamma_{\rm net}/\kappa_p$ scales the exact $\sigma=0$ spectrum to $0.67\%$ accuracy at $\kappa_p=2$ and $0.32\%$ at $\kappa_p=8$. Its quantiles are:
- BB25 $L_0$-fit: median $34.04$, 68% $[23.93,\,43.80]$, 95% $[15.03,\,54.68]$.
- BB25 $E_{\rm str}/\pi$-fit: median $55.98$, 68% $[39.20,\,72.02]$, 95% $[24.77,\,89.89]$.
- Combined stat+sys (BB25 $L_0$, BB25 $E/\pi$, H21 equal weight) at $G\mu=10^{-7}, 1\,\mathrm{mHz}$: median $2.461\times 10^{-16}$, 68% $[1.281,\,4.244]\times 10^{-16}$, 90% $[8.081\times 10^{-17},\,5.403\times 10^{-16}]$, 95% $[6.327\times 10^{-17},\,5.991\times 10^{-16}]$ (Fig. 2, left).

**Figures:**
- [fig1_sigma_comparison.png](file://figures/fig1_sigma_comparison.png)
- [fig2_mc_uncertainty_bands.png](file://figures/fig2_mc_uncertainty_bands.png)
- [fig3_fng_hybrid_and_bounds.png](file://figures/fig3_fng_hybrid_and_bounds.png)
- [fig4_lattice_reanalysis.png](file://figures/fig4_lattice_reanalysis.png)
- [fig5_validation_convergence.png](file://figures/fig5_validation_convergence.png)

---

## 6. Reproducibility Commands

All scripts run strictly single-core (`<2 GB RAM`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR="$PWD/.tmp/PC-003184" \
  python3 submission/PC-003184/lattice_reanalysis.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR="$PWD/.tmp/PC-003184" \
  python3 submission/PC-003184/cosmology.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR="$PWD/.tmp/PC-003184" \
  python3 submission/PC-003184/run_analysis.py
# Standalone evaluator (defaults: n_max=1e9, n_log=180, n_z=800; sigma=1 uses
# Gamma_art=8*24.2/pi and kappa_p_art=C_art_rc_nls/pi from data/lattice_fits.json):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR="$PWD/.tmp/PC-003184" \
  python3 submission/PC-003184/evaluate_template.py --Gmu 1e-7 --sigma 0 --f-ng 0.0295 --model BOS
```

Runtime: `lattice_reanalysis.py` ~28 s; `run_analysis.py` **606.1 s** (10 min 6 s with `n_max=10^9, n_log=160, n_quad_lrs=160`); `evaluate_template.py` ~2–5 s. Cross-check of `evaluate_template.py` against `template_catalog.json` at $G\mu=10^{-10}$ gives max relative diff `1.43e-6` for `--sigma 1` and `1.85e-3` for `--sigma 0` (`n_log=180` vs `160`).

---

## 7. What Remains Open and Weakest Steps

1. **Unmeasured first-principles AH loop production function (weakest step):** All predictions are conditioned on an assumed loop production function (BOS, VOS, or LRS). Under energy conservation (`LRS_q43_econ` with $\gamma_{\min,\rm econ}^{\rm RD}=0.004471, \gamma_{\min,\rm econ}^{\rm MD}=0.001571$), LRS drops to $0.544\times$ of BOS (exact `0.5758`/`0.2667 mu/t^3` matching gives `0.001611`/`0.000759`, still $\mathcal{O}(1)\times$ BOS); only an unphysical NG cutoff $\gamma_c$ (violating scaling energy conservation by $9.59\times 10^5\times$ in exact RD, $5.69\times 10^4\times$ in exact MD) yields a $\sim 9.34\times 10^6\times$ jump (Fig. 5c). Whether real AH networks produce a super-scaling small-loop component remains unmeasured.
2. **Loop-size extrapolation beyond $L/r_c \approx 6000$:** Neither $\kappa_p(L)$ nor $f_{\rm NG}(L)$ is measured above $L_0/r_c = 5861$ (`2408.02364v2`), and the $p_{\rm perm}=5\times 10^{-5}$ wrap-ratio trend in Table 2 (coupled with box-time/selection confounding) leaves open whether $\Delta t_{\rm dec}\propto L^{1.0}$ persists in the infinite-box, cosmological limit $L/r_c \sim 10^{20}\text{–}10^{45}$ (as the $\sigma_{\rm FV}=+0.0754$ sensitivity curve demonstrates).
3. **Strong-coupling spectral shape & non-critical $\beta \ne 1$:** Lattice measurements use $\beta = m_v^2/m_s^2 = 1$ and assign NG harmonic spectra ($P_n\propto n^{-q}$) rather than the core-scale-peaked GW spectrum observed for strongly coupled local networks in `arXiv:2507.00685v2`.
4. **Residual `1 mHz` harmonic tail and `2305.08155` Eq. (53) ambiguity:** At `1 mHz`, `n_max=10^9` omits a $\sim 5.5\%$ BOS MD small-loop tail up to $n\sim 10^{13}$ (while `1 nHz`, `10 nHz`, and `100 Hz` are converged to $\le 0.09\%$). For $\sigma=1/2$, `2305.08155` Eq. (53) has a $4\pi=12.57\times$ factor ambiguity in $\kappa_p$ (Fig. 2, right).
5. **Type II artificial loop data & observational curve approximations:** Only reported fit parameters from `2408.02364v2` Sec. III were usable because Table 1's printed Type II rows duplicate Type I rows 9–14. The LISA curve uses the analytic single-channel AA response $\tilde R_{\rm AA}=9/(20+14x^2)$ (within a few percent of the exact TDI response; combining AA+EE improves amplitude sensitivity by $\sqrt{2}$); ET/CE are shown only as band guides in Fig. 2 rather than digitized PLISCs.
