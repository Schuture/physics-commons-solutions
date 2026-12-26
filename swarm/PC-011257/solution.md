# PC-011257: Two-Sided Bounds on the Comoving Lepton-to-Ion Ratio in Gamma-Ray-Bright Blazar Jets

**Status:** Revised per independent verification R1–R4 (`result.json` intentionally withheld until re-verification passes).  
**Author:** `triage-blazar` | **Date:** 2026-12-26  
**Reproduction command (offline, 1 CPU core, ~285 s):**
```bash
bash submission/PC-011257/run_all.sh
```
*(Optional step 0 to re-parse raw inputs from archived HTML/CSV: `python3 submission/PC-011257/data_prepare.py`; cleaned offline CSVs and SHA-256 provenance are already bundled in `submission/PC-011257/data/`.)*

---

## 1. Exact Scope, Notation, and Heavy-Ion Invariant Theorem

In the comoving frame of the $\gamma$-ray-emitting region, let $n'_{e^-}$, $n'_{e^+}$, and $n'_i$ be the number densities of electrons, positrons, and cold ions of mean mass number $A$ and charge number $Z$ ($A=Z=1$ for pure protons). Charge neutrality requires $n'_{e^-} - n'_{e^+} = Z n'_i$. Define the total comoving lepton-to-ion number ratio:
$$\xi \equiv \frac{n'_{e^-} + n'_{e^+}}{n'_i} = Z + 2\,\frac{n'_{e^+}}{n'_i} \ge Z.$$
Conversions to other conventions used in the literature:
- **Pairs per proton** ($Z=1$): $n_\pm / n_p \equiv n'_{e^+}/n'_p = (\xi - 1)/2$.
- **Positron fraction** (Liodakis et al. 2022a, 2024): $f \equiv n'_{e^+}/(n'_{e^-}+n'_{e^+}) = (\xi - Z)/(2\xi) \in [0, 1/2)$, so $1 - 2f = Z/\xi$.
- **Injection multiplicity** (Tavecchio et al. 2025): $\eta_\pm \equiv \dot{n}_e / \dot{n}_p = \xi$ (for $Z=1$ steady flow).
- Note on Sikora (2016): quotes $n_e/n_p \sim 30$ and $n_{\rm pairs}/n_p \sim 15$ (strictly $1 + 2\times 14.5 = 30.0$).

**Exact $(Z, A)$ scaling theorem:** Holding the radiatively inferred total lepton density $n'_e = n'_{e^-}+n'_{e^+}$ fixed:
1. Every **power-balance and inertia constraint** (radio-lobe calorimetry, MAD/Eddington ceilings, Compton-rocket recoil, internal-shock energy conservation) depends solely on the invariant **$\xi/A$**, with charge-neutrality floor $\xi/A \ge Z/A$ ($\ge 1$ for H; $\gtrsim 0.5$ for heavy nuclei).
2. Every **intrinsic circular-polarization constraint** depends solely on **$1 - 2f = Z/\xi$**, i.e., **$\xi/Z$**.
3. Thus inertia and optical CP break the $(A, Z)$ degeneracy jointly when both bounds are active.

**Main claim scope:** We establish rigorous, **two-sided, per-source and population bounds on $\xi/A$** (and $\xi/Z$ for 3 CP-observed sources) across two public datasets—Kang, Chen & Wu (2014, `arXiv:1409.3233`, 30 LSP blazars with $F_{151}$) and Rodrigues et al. (2024, `arXiv:2307.13024`, 324 Fermi-LAT blazars: 241 FSRQ, 38 LBL, 22 IBL, 17 HBL, 3 BCU, 3 NLS1)—**conditional on one-zone homogeneous leptonic SED fits, cold ions, and the stated lobe/MAD/BLR priors.** We do *not* claim a single universal unconditional value of $\xi$ independent of jet duty cycle $f_{\rm duty}$, emission-region radius $R$, or lobe-power calibration.

---

## 2. Data Provenance & Upstream Bugs Caught

All cleaned datasets and SHA-256 checksums live in [`data/provenance.json`](data/provenance.json):

1. **Kang, Chen & Wu (2014, ApJS 215, 5, [`arXiv:1409.3233`](https://arxiv.org/html/1409.3233)):** 30 LSP blazars, Tables 1 & 2 parsed directly from arXiv HTML (IR-torus one-zone fits). Internal consistency verified: $\max|\log_{10}(P_p+P_e+P_B) - \log_{10} P_{\rm jet}| = 0.0077\text{ dex}$ (table rounding limit). Cosmology/Eq. (7) cross-check against published $\log_{10} P_{\rm jet}^{151}$: median offset $+0.060\text{ dex}$, max $0.298\text{ dex}$ (due to flat $\Lambda$CDM $H_0=67.4,\Omega_m=0.315$ & $\alpha_r=0.8$ vs Kang's cosmology/individual $\alpha_r$).
   - **Critical upstream bugs caught (R1, R3):** (a) Although the text writes $R = c\delta t_{\rm var}/(1+z)$, **28/30 rows** in Table 2 ($P_B, P_e, P_p$) instead match **$R = c\delta t_{\rm var}$ (missing $1/(1+z)$)** to $\max|\Delta\log_{10}P_B|=0.0122$, $|\Delta\log_{10}P_e|=0.0170$, $|\Delta\log_{10}P_p|=0.0199\text{ dex}$—inflating $R^2$ by $(1+z)^2 = 1.10\text{--}12.30\times$ (median $3.54\times$). The remaining 2 rows (`PKS 0537-441`, `t_var=0.53 d`, and `OJ 287`, `t_var=1.49 d`) both imply `t_var ≈ 0.43 d` (`0.430` and `0.427 d`), matching the preceding row (`PKS 0521-36`, `0.43 d`). Moreover, **19/30** sources lack a measured $t_{\rm var}$ and default to `1.0 d`. (b) Kang Eq. (7) cites ref `[52]` = **Godfrey & Shabala (2013, ApJ 767, 12, `arXiv:1301.3499`, Eq. 11, $g=2$, FRII terminal hotspots, two-sided)**, *not* Cavagnolo et al. (2010, ref `[25]`, FRI cavities).
2. **Rodrigues et al. (2024, A&A 681, A119, [`arXiv:2307.13024`](https://arxiv.org/html/2307.13024)):** `model_parameters.csv` from `github.com/xrod/lephad-blazars` (commit `bc3731f2a59ac58c68a82698c28df9b32e442ec0`, 2024-07-15; 324/324 complete rows).
   - **Two upstream bugs caught and flagged:** (a) the `Fermi Name` column is corrupted—every single one of the 324 rows reads `3FGL J2036.8-2830`—so we drop it and key on `CGRABS Name` (324 unique); (b) the upstream README labels `BLR Radius` as `[erg/s]` (typo for `[cm]`; values $\sim 10^{17}\text{ cm}$).
3. **Optical circular polarization:** Liodakis et al. (2022a, `doi:10.1093/mnrasl/slab118`, `arXiv:2110.11434`, Table 1: 3C 279, PKS 1510$-$089; note L22a derived $f\ge 0.43$ using a **$2\sigma$** upper limit $\Pi_c < 0.0064$ MC-sampled over $\delta=18.3\pm 1.9$, whereas our Table/Test H reports $3\sigma$ $\Pi_c<0.0094$ giving $f\ge 0.437$ and $2\sigma$ fixed-$\delta$ giving $f\ge 0.457$) and Liodakis et al. (2024, `arXiv:2311.03450`, Table 1: S4 0954+65).

**Critical factor-of-2 convention catch:** Kang et al. (2014) Eq. (2) defines **one-sided** jet powers $P_i = \pi R^2 \Gamma^2 c U'_i$, whereas Willott et al. (1999), Ineson et al. (2017, `arXiv:1701.05612`, Sec. 4.6), and Kang's own Eq. (7) calibrate **two-sided** (jet + counter-jet) lobe power $Q_{\rm lobe}$. Sikora (2016) explicitly uses two-sided powers throughout. All comparisons in this solution are strictly matched **two-sided** ($P_i = 2\pi R^2\Gamma^2\beta c U'_i$).

---

## 3. Physical Formulation & Analytic Benchmarks

All code is in [`physics.py`](physics.py) and [`analyze_pc011257.py`](analyze_pc011257.py).

### 3.1 Five Physical Inequalities (Two-Sided Jet Power)

1. **Radio-lobe calorimetry (lower bound on $\xi/A$):**
   $$P_B(\kappa_B) + P_e + \frac{P_{p,0}}{\xi/A} \le \frac{f_{\rm lobe}\,Q_{\rm lobe}(L_{151})}{f_{\rm duty}},$$
   with $P_{p,0} = 2\pi R^2\Gamma^2\beta c\,n'_e m_p c^2$, magnetic enthalpy factor $\kappa_B = (U'_B + p'_B)/U'_B \in [4/3, 2]$ (fiducial $5/3$, equal isotropic-tangled and toroidal mix, following Sikora 2016; radiation power $P_r$ is radiated before reaching the lobes and excluded from the RHS per Sikora 2016 Eq. 1). We compare four calibrations:
   - Willott et al. (1999): $Q_W = 3\times 10^{45} f_W^{3/2} (L_{151}/10^{28}\ {\rm W\,Hz^{-1}\,sr^{-1}})^{6/7}\ {\rm erg\,s^{-1}}$, $f_W \in [1, 20]$ (quoted in `1701.05612`, `1511.06007`).
   - Ineson et al. (2017, `arXiv:1701.05612`): X-ray IC FRII $Q_{\rm In,IC} = 5\times 10^{46}(L_{151}/10^{28})^{0.89\pm 0.09}\ {\rm erg\,s^{-1}}$ ($\approx f_W\sim 6.5$) and equipartition $Q_{\rm In,eq} = 2\times 10^{46}(L_{151}/10^{28})^{1.0\pm 0.07}\ {\rm erg\,s^{-1}}$.
   - Kang et al. (2014) Eq. (7) / **Godfrey & Shabala (2013, `arXiv:1301.3499`, Eq. 11, $g=2$, terminal hotspots, two-sided)**: $Q_{\rm GS13} = (3\pm 1)\times 10^{44}(L_{151}/10^{25})^{0.67\pm 0.05}\ {\rm erg\,s^{-1}}$.
   - Godfrey & Shabala (2016, `arXiv:1511.06007`) distance-debiased sensitivity: flattened slope $\beta_L=0.3$ anchored at median $L_{151}$ with $\sigma_{\log Q} = 0.6\text{ dex}$ intrinsic scatter (their Table 1 shows partial Kendall's $\tau_{QL|D}=0.14\pm 0.1$ for GS13 FRII and $0.24\pm 0.13$ for Daly FRII).
   - Core contamination $f_{\rm lobe} = F_{151,\rm ext}/F_{151,\rm tot} \in [0.3, 1.0]$ accounts for flat-spectrum core emission in NED total 151 MHz fluxes (making $f_{\rm lobe}=1$ *conservative* for the lower bound).

   *Infeasibility diagnostic:* If $P_B + P_e \ge f_{\rm lobe} Q_{\rm lobe}/f_{\rm duty}$, then **no value of $\xi$** (even pure $e^\pm$, $\xi\to\infty$) satisfies the bound.

2. **MAD / Blandford–Znajek & Eddington ceilings (lower bound on $\xi/A$):**
   $$P_B(\kappa_B) + P_{e,\rm ss} + \frac{P_{p,0}}{\xi/A} + P_{r,\rm LAT} \le \frac{\eta_{\rm MAD}}{\epsilon_d} L_{\rm disk} \quad (\text{fiducial } \eta_{\rm MAD}/\epsilon_d = 14,\text{ swept } 5\text{--}30),$$
   and separately $P_{\rm jet,0} \le L_{\rm Edd} = 1.257\times 10^{38}(M_{\rm BH}/M_\odot)\ {\rm erg\,s^{-1}}$. For Rodrigues et al. (2024), $L'_e$ is spherical-blob injection power over $t'_{\rm esc}=R'_b/c$ (`2307.13024` Sec. 2.2), so $n'_e = 3L'_e/(4\pi R_b'^2 c \langle\gamma'\rangle_{\rm inj} m_e c^2)$ (conserved under cooling) and $P_{p,0} = \frac{3}{2}\Gamma^2\beta (m_p / (m_e\langle\gamma'\rangle_{\rm inj})) L'_e$ (we also test Rodrigues's Sec. 3.2 geometry factor $g_{\rm geom}=1.0$, i.e. $2\times \Gamma^2/2$). Electron power $P_{e,\rm ss}$ applies a **single-age ($t=t_{\rm esc}$)** number-conserving cooling proxy $f_{\rm cool} = \langle\gamma'_f\rangle/\langle\gamma'\rangle_{\rm inj}$ using Thomson synchrotron + BLR/torus EC cooling (conservative relative to exact exponential-escape steady state, which gives median $f_{\rm ss}/f_{\rm pulse} \approx 1.66\times$). Note $P_{r,\rm LAT}$ from Fermi-LAT only is a *lower bound* on bolometric $P_r$.

3. **Optical circular polarization (lower bound on $\xi/Z$):**
   Inverting published Eq. (1) of Liodakis et al. (2022a, 2024):
   $$\frac{\xi}{Z} = \frac{1}{1-2f} \ge \frac{\Pi_l}{0.71\,\Pi_{c,\max}}\left(\frac{B\,\Gamma^3}{2\times 10^7 (\nu_{\rm obs}/10^{15}\ {\rm Hz})}\right)^{1/2}.$$
   We compare this directly against the standard comoving perpendicular/tangled Legg & Westfold (1968) scaling ($\propto \delta^{1/2}|\cot\theta'_B|$ instead of $\Gamma^{3/2}$), using Liodakis's `2.0e7` prefactor at $\Gamma=1, \cot\theta'_B=1$ to isolate the pure $\Gamma^3$ vs $\delta^1$ scaling (the literal $3.5^2$ Legg–Westfold coefficient yields `2.916e7`, lifting $\xi/Z_{\min}$ by $1.207\times$).

4. **Exact Full Klein–Nishina + Anisotropic/Flattened-BLR Compton-Rocket Drag (upper bound on $\xi/A$):**
   Closing the exact gap noted in Sikora (2016) Sec. 5, we compute the exact comoving 4-force $(F'_z, -dE'/dt')$ per electron of Lorentz factor $\gamma'$ in an isotropic comoving pitch-angle distribution scattering an axisymmetric external radiation field (Ly$\alpha$ 10.2 eV thin spherical or flattened equatorial-ring BLR of half-opening angle $\theta_{\rm BLR}$ observed at $r=R_{\rm diss}/R_{\rm BLR}$, plus 0.3 eV IR torus). The electron-rest-frame (ERF) differential Klein–Nishina cross section is integrated over $t = 1-\cos\Theta_s \in [0,2]$ with 64-pt Gauss–Legendre quadrature (zero $x\to 0$ cancellation!) to obtain $(\sigma_{\rm KN}/\sigma_T, g_0(x), g_1(x))$, then Lorentz-boosted back to the comoving frame and integrated over $(\mu_{\rm lab}, \mu_e, \phi_e)$. Exact bulk Lorentz-factor deceleration obeys:
   $$\frac{d\Gamma}{dt_{\rm lab}} = \frac{\beta c\, n'_e \langle F'_z \rangle}{w'}, \qquad w' = n'_e\!\left[\frac{A}{\xi} m_p c^2 + \frac{4}{3}\langle\gamma'\rangle m_e c^2 + \kappa_B \frac{U'_B}{n'_e}\right].$$
   Requiring $|\dot{\Gamma}| t_{\rm dyn}/\Gamma \le \delta_{\rm frac}$ ($\delta_{\rm frac}=0.5$, matching Ghisellini & Tavecchio 2010's halving-$\Gamma$ criterion) yields $(\xi/A)_{\max}^{\rm CR}$.

   **Exact factor-of-2 theorem vs Ghisellini & Tavecchio (2010, `arXiv:1008.1982`) Eq. (3)–(4):** In the isotropic Thomson limit, exact ERF$\to$comoving 4-force integration recovers the classic drag coefficient (Phinney 1982; Sikora et al. 1996, SSBM96):
   $$f'_z = -\frac{8}{9}\sigma_T \Gamma^2\beta U_{\rm ext} n'_e\!\left(\langle\gamma'^2\rangle + \frac{1}{2}\right), \qquad t_{\rm dec}^{\rm exact} = \frac{9}{8}\frac{w'/n'_e}{\sigma_T c U_{\rm ext}\Gamma\beta^2(\langle\gamma'^2\rangle+1/2)},$$
   while the exact total lab-frame energy-loss time is $t_{\rm cool}^{\rm exact} = (3/8) w'/(\sigma_T c U_{\rm ext} n'_e \langle\gamma'^2\rangle \Gamma)$, giving $t_{\rm dec}^{\rm exact}/t_{\rm cool}^{\rm exact} = 3$ (numerically `3.0064`). GT10 Eq. (3) omits the relativistic number-density Jacobian $(1+\beta\beta_e\mu_e)$ when transforming isotropic comoving electrons to the lab frame (verified in `physics.py` Test C3: `no-jac/exact = 0.66743 → 2/3`; exact 4-force matches lab-frame Rybicki & Lightman 1979 *with* that Jacobian to `2.61e-16` in `physics.py` and `1.44e-15` in `analyze_pc011257.py`), inflating GT10 Eq. (4)'s cooling time to $t_{\rm cool}^{\rm GT10}/t_{\rm cool}^{\rm exact} = 3/2$ (`1.4966`). Combining both yields **$t_{\rm dec}^{\rm exact}/t_{\rm cool}^{\rm GT10} = 3 \times (2/3) = 2.000$** (numerically **`2.0088`** at $\Gamma=15, \gamma'=100$).

5. **Shock-energy / MeV-thermalization ceiling (Tavecchio et al. 2025, `arXiv:2412.09089` Eq. 7) & hadronic-fit floor:**
   $$\frac{\xi}{A} \le \frac{m_p}{m_e}\frac{\epsilon_e (\Gamma_u - 1)}{\langle\gamma'\rangle_{\rm inj}\,\delta_{\rm nth}},$$
   where $\delta_{\rm nth}\in(0,1]$ is the **non-thermal electron energy fraction** (Eq. 4 of `2412.09089`—*not* the Doppler factor!), $\epsilon_e$ is the fraction of shock kinetic energy going into non-thermal leptons, and $\Gamma_u$ is the upstream Lorentz factor in the downstream frame. Setting $\epsilon_e=\delta_{\rm nth}=1, \Gamma_u=2$ gives an absolute pure-power-law shock ceiling; setting $\epsilon_e=0.1, \delta_{\rm nth}=0.1$ reproduces Tavecchio et al.'s hybrid MeV-bump estimate $\eta_\pm \sim 10\text{--}20$. Separately, for the 62/324 non-leptonic blazars in Rodrigues et al. (2024) with $L'_{p,\min} > 0$, requiring $n'_p \ge n'_{p,\rm rel}$ gives a model-dependent upper bound $\xi \le n'_e / n'_{p,\rm rel}$.

### 3.2 Unit Tests & Literature Benchmarks (`outputs/benchmarks.json`, `outputs/optical_cp_bounds.csv`)

| Test / Benchmark | Numerical Result | Reference / Exact Limit | Error / Match |
|---|---|---|---|
| Thomson isotropic $\Gamma=1$, $\gamma'=100$ | $-dE'/dt'$ exact, $|F'_z|/(\sigma_T U_0\gamma'^2)=1.26\times 10^{-18}$ | $\frac{4}{3}\sigma_T c U_0(\gamma'^2-1)$, $F'_z=0$ | `0.00e+00` |
| Cold plasma drag $\Gamma=10$ (Phinney 1982) | $-2.3391\times 10^{-24}\text{ dyn}$ | $-\frac{4}{3}\sigma_T\Gamma^2\beta U_0 = -2.3388\times 10^{-24}$ | `1.33e-04` ($\gamma'=1.0001$) |
| Hot plasma drag $\Gamma=10, \gamma'=100$ | $F'_z/F'_{z,\rm cold} = 6667.000000$ | $1 + \frac{2}{3}(\gamma'^2-1) = 6667$ | exact |
| Exact 4-force transform vs RL79 w/ Jacobian | $dE_{\rm lab}/dt_{\rm lab} = -3.1638222792\times 10^{-9}$ | $-3.1638222792\times 10^{-9}$ (`G=15, g=100`) | `2.61e-16` (`1.44e-15` in driver) |
| Extreme KN ($4\gamma'\epsilon_0/m_e c^2 = 798.4$) | $2.3984\times 10^{-6}\text{ erg/s}$ | Blumenthal & Gould (1970): $2.4121\times 10^{-6}$ | `0.57%` |
| Sikora (2016) FSRQ average | $\xi = 30.00,\ n_\pm/n_p = 14.50,\ \sigma = 2.00,\ \eta_j = 0.142$ | $\xi\sim 30,\ n_\pm/n_p\sim 15,\ \sigma\sim 2,\ \eta_j\sim 0.13\text{--}0.14$ | exact |
| Liodakis+ (2022a) 3C 279 ($B=43\text{ G}, \delta=18.3$) | $3\sigma$: $\xi/Z\ge 7.91$ ($f\ge 0.437$); $2\sigma$: $11.62$ ($0.457$) | $2\sigma$ MC ($\delta=18.3\pm 1.9$): $f\ge 0.43$ (`2110.11434`) | consistent |
| Liodakis+ (2024) S4 0954+65 ($B=10\text{ G}$) | $\delta=11.6$: $\xi/Z\ge 11.54$ ($f\ge 0.457$); $\delta=6.1$: $\xi/Z\ge 4.40$ | Disfavors $B>10\text{ G}, f<0.2$ | consistent |

**Optical CP on leptonic vs hadronic magnetic fields:** At Rodrigues et al. (2024) leptonic fits, published Liodakis Eq. (1) yields $\xi/Z \ge 1.89$ ($f \ge 0.235$) for 3C 279 ($B=0.70\text{ G}, \Gamma=27.8$) and $\xi/Z \ge 1.51$ ($f \ge 0.169$) for S4 0954+65 ($B=0.69\text{ G}, \Gamma=7.28$), while giving unconstrained results for Kang's 3C 279 ($B=0.48\text{ G}$, $\xi/Z\ge 0.91$) and PKS 1510$-$089 ($B=1.0\text{ G}$, $\xi/Z\ge 0.54$). Under the weaker pure-comoving Legg–Westfold scaling ($\delta^{1/2}$ with $\cot\theta'_B=1$), **all** leptonic cases give $\xi/Z \ge 0.02\text{--}0.21$ (unconstrained) and even $B=43\text{ G}$ in 3C 279 drops to $0.43$. Thus **optical CP constrains low-pair jets firmly only in the high-$B$ hadronic regime** (or under the $\Gamma^{3/2}$ geometry of Liodakis Eq. 1).

---

## 4. Results

### 4.1 Full Klein–Nishina & Flattened-BLR Compton-Rocket Ablation

Quadrature convergence (`outputs/kn_quadrature_convergence.csv`, $r=0.5$, $\theta_{\rm BLR}=60^\circ$, $\Gamma=15$, $\gamma_{\min}=50, \gamma_b=500, p_1=2.2, p_2=4.0$, $t_{\rm var}=1\text{ d}$, $z=1$):

| $(n_{\rm quad}, n_\gamma)$ | $F'_z$ [dyn] | Rel. err in $F'_z$ | Rel. err in $dE'/dt'$ | $(\xi/A)_{\max}^{\rm CR}$ |
|---|---|---|---|---|
| (16, 24) | $-3.804700\times 10^{-20}$ | `1.30e-02` | `1.30e-02` | 1.132 |
| (24, 32) | $-3.828878\times 10^{-20}$ | `6.71e-03` | `6.73e-03` | 1.124 |
| (32, 48) [prod.] | $-3.845090\times 10^{-20}$ | `2.51e-03` | `2.51e-03` | 1.119 |
| (48, 64) | $-3.854391\times 10^{-20}$ | `9.51e-05` | `5.88e-05` | 1.116 |
| (64, 96) [ref.] | $-3.854758\times 10^{-20}$ | `0.00e+00` | `0.00e+00` | 1.116 |

**Key quantitative findings** (see [`figures/fig1_kn_compton_rocket.png`](figures/fig1_kn_compton_rocket.png) and `outputs/kn_blr_geometry_ablation.csv`, `kn_gmin_sweep.csv`):
- **KN suppression (BLR Ly$\alpha$ 10.2 eV, $\Gamma=15$, isotropic $r=0$):** Reduces drag to **`0.231–0.410×`** of Thomson across $\gamma_{\min}=5\text{--}300$, relaxing $(\xi/A)_{\max}^{\rm CR}$ by **$2.7\text{--}4.3\times$** (e.g., $\gamma_{\min}=5$: $4.45 \to 11.92$; $\gamma_{\min}=50$: $0.28 \to 0.81$; $\gamma_{\min}=300$: $0.03 \to 0.13$).
- **BLR flattening ($r/R_{\rm BLR}=0.5$, $\gamma_{\min}=50$):** Flattening $\theta_{\rm BLR}=90^\circ \to 15^\circ$ shifts $\langle\mu_{\rm lab}\rangle$ from $0.000$ to $+0.428$, increasing KN/Th from $0.371\to 0.550$ and relaxing $(\xi/A)_{\max}^{\rm CR}$ from **$0.73 \to 3.19$** ($4.4\times$). Combined KN + flattening relaxes the isotropic Thomson ceiling ($0.26$) by **$12.3\times$**.
- **Outside the BLR ($r \ge 1.5$ for flattened BLR) / IR torus (0.3 eV, $U_{\rm IR}=2.12\times 10^{-4}\ {\rm erg\,cm^{-3}}$):** Drag collapses; $(\xi/A)_{\max}^{\rm CR} \to \infty$ (no net deceleration in the fiducial $\Gamma=15, t_{\rm var}=1\text{ d}$ case).

### 4.2 Sample 1: Kang, Chen & Wu (2014) — 30 LSP Blazars

Per-source table: `outputs/kang2014_per_source_bounds.csv` | Plot: [`figures/fig2_kang2014_per_source.png`](figures/fig2_kang2014_per_source.png).

**Deterministic two-sided $(\xi/A)$ bounds across the 30 sources:**

| Scenario | Median (16–84% of finite) | Finite / 30 | Infeasible ($P_B+P_e \ge Q_{\rm cap}$) |
|---|---|---|---|
| Kang (2014) legacy 1-sided vs 2-sided $Q_{\rm GS13}$ | 4.58 (2.15–41.83) | 21 | 9 |
| Matched 2-sided vs $Q_{\rm GS13}$ ($\kappa_B=1, f_{\rm duty}=1$) | 6.86 (5.40–58.32) | 7 | **23** |
| Willott (1999) $f_W=10, \kappa_B=5/3, f_{\rm duty}=1$ | 4.43 (1.65–28.03) | 16 | **14** |
| Ineson (2017) IC FRII, $\kappa_B=5/3, f_{\rm duty}=1$ | 15.98 (3.41–19.92) | 6 | **24** |
| Ineson (2017) eq. FRII, $\kappa_B=5/3, f_{\rm duty}=1$ | 46.60 | 1 | **29** |
| Godfrey & Shabala (2016) $\beta_L=0.3, \kappa_B=5/3, f_{\rm duty}=1$ | 7.58 (1.38–39.67) | 10 | **20** |
| **$(1+z)^2$ Case A** ($P_B,P_e,P_p/(1+z)^2$): $Q_{\rm GS13}$ / W10 / InIC | 2.08 / 1.00 / 1.53 | 23 / 24 / 19 | **7 / 6 / 11** |
| **$(1+z)^2$ Case B** ($P_B/(1+z)^2, P_e(1+z), P_p(1+z)$): $Q_{\rm GS13}$ / W10 / InIC | 18.32 / 4.06 / 20.07 | 13 / 22 / 15 | **17 / 8 / 15** |
| Extreme conservative ($f_W=20, f_{\rm duty}=0.1, \kappa_B=4/3$) | 1.00 (1.00–1.00) | 30 | 0 |
| **Upper:** KN Compton-rocket ($r=0.5 R_{\rm BLR}, \theta_{\rm BLR}=90^\circ$) | 0.30 (0.13–1.65) | 30 | — |
| **Upper:** KN Compton-rocket (IR torus, 0.3 eV) | 24.92 (6.91–45.54) | 10 (20 = $\infty$) | — |
| **Upper:** Tavecchio+ (2025) $\epsilon_e=\delta_{\rm nth}=1, \Gamma_u=2$ | 11.54 (7.53–45.21) | 30 | — |
| **Upper:** Tavecchio+ (2025) $\epsilon_e=0.1, \delta_{\rm nth}=1$ (pure PL) | 1.15 (0.75–4.52) | 30 | — |
| **Upper:** Tavecchio+ (2025) $\epsilon_e=0.1, \delta_{\rm nth}=0.1$ (hybrid MeV) | 11.54 (7.53–45.21) | 30 | — |

**Major finding — why pairs alone do NOT close the published Kang (2014) jet-power gap at $f_{\rm duty}=1$, and sensitivity to Kang's $(1+z)^2$ Table 2 bug:** On a properly matched two-sided basis using Kang's **published** Table 2 powers, even with **zero protons ($\xi\to\infty$)**, $P_B(\kappa_B=5/3) + P_e$ alone exceeds $Q_{\rm In,IC}$ in **24/30** sources (median max feasible duty cycle $f_{\rm duty}^{\max,\rm pair}=0.57$, vs $f_{\rm duty}^{\max,e^-p}=0.15$) and exceeds $Q_{\rm W10}$ in **14/30** sources. **Crucial caveat (R1):** correcting Kang's missing $1/(1+z)$ factor in $R$ cuts the infeasible count from **24/30 → 11/30** (Case A: Table 2 bug only, dividing $P_B,P_e,P_p$ by $(1+z)^2$) or **15/30** (Case B: SED fit also used $R=c\delta t_{\rm var}$, scaling $P_B/(1+z)^2$ and $P_e, P_p$ by $(1+z)$ to preserve $P_e/P_p$), and reduces $Q_{\rm GS13}$ infeasible counts from **23/30 → 7/30** (Case A) or **17/30** (Case B). Even after this $(1+z)^2$ correction, **6–15/30** sources remain infeasible at $f_{\rm duty}=1$, confirming that resolving the discrepancy requires **intermittency ($f_{\rm duty}\sim 0.1\text{--}0.5$)**, updated $t_{\rm var}$ (missing in 19/30 rows), or smaller $R$/$B$ (notice Rodrigues+ 2024's $R=10^{15}\text{ cm}$ for 3C 279 reduces $P_B$ by **$2{,}295\times$** relative to Kang's published $R_{\rm imp}=1.00\times 10^{17}\text{ cm}$, or **$977\times$** after dividing by $(1+z)^2$!). Furthermore, **0/30** sources admit a feasible window inside a spherical BLR ($r=0.5$), whereas **20/30 (Ineson IC)** and **22/30 (Willott $f_W=10$)** are feasible in the **IR torus**.

**Monte Carlo convergence & systematic envelope (`outputs/kang2014_mc_summary.json`, [`figures/fig4_envelope_and_spine_sheath.png`](figures/fig4_envelope_and_spine_sheath.png)):**
- Convergence (Ineson IC, $f_{\rm duty}\in[0.1,1]$, log-uniform):
  - $N_{\rm MC}=2{,}000$: all-draw median `8.54`, cond. finite median `2.642`, med. infeas. `0.346`
  - $N_{\rm MC}=10{,}000$: all-draw median `9.18`, cond. finite median `2.909`, med. infeas. `0.343`
  - $N_{\rm MC}=50{,}000$ [prod.]: all-draw median `8.98`, cond. finite median `2.797`, med. infeas. `0.341`
  - $N_{\rm MC}=200{,}000$ [ref.]: all-draw median `8.87`, cond. finite median `2.803`, med. infeas. `0.340`
- Systematic envelope ($N_{\rm MC}=50{,}000$, sample-median $(\xi/A)_{\min}$ across 30 sources):
  - `ineson_ic, f_duty=1, f_lobe=1`: all-draw q50 = $\infty$ (99.5% of draws have $\ge 15$ infeasible sources); conditional finite median **89.9** (16–84%: 31.4–290.9).
  - `ineson_ic, f_duty∈[0.1,1], f_lobe=1`: all-draw q50 = **8.80**; cond. finite **2.81** (1.03–15.73); 40.0% source-draws infeasible.
  - `ineson_ic, f_duty∈[0.1,1], f_lobe∈[0.3,1]`: all-draw q50 = $\infty$ (55.0% med. infeas.); cond. finite **4.74** (1.48–25.04).
  - `willott_5_20, f_duty=1, f_lobe=1`: all-draw q50 = **9.00**; cond. finite **3.30** (1.66–18.86).
  - `willott_5_20, f_duty∈[0.1,1], f_lobe=1`: all-draw q50 = **1.00** (pure $e^-p$ allowed in 49.3% of source-draws; 54.4% of sample-median draws = 1.00; 84th pct = 4.96).
  - `gs16 (β_L=0.3, σ=0.6 dex), f_duty=1`: all-draw q50 = $\infty$ (92.2% med. infeas.); cond. finite **57.0** (18.9–213.6).
  - `gs16, f_duty∈[0.1,1], f_lobe∈[0.3,1]`: all-draw q50 = **38.6**; cond. finite **4.33** (1.25–26.13).
  - **R1 $(1+z)^2$ MC sensitivity (`ineson_ic`):** `Case A, f_duty=1`: all-draw q50 = **7.89**, cond. finite **7.03** (3.09–21.00), med. infeas. **8.7%**; `Case B, f_duty=1`: all-draw q50 = $\infty$ (83.7% med. infeas.), cond. finite **94.37** (33.87–363.95); `Case A, f_duty∈[0.1,1]`: all-draw q50 = **1.00**, med. infeas. **0.6%**.

### 4.3 Sample 2: Rodrigues et al. (2024) — 324 Gamma-Ray Blazars

Summary: `outputs/rodrigues2024_summary.json` | Per-source: `outputs/rodrigues2024_per_source_bounds.csv` | Plot: [`figures/fig3_rodrigues2024_windows.png`](figures/fig3_rodrigues2024_windows.png).

**R2 upgrades applied:** (i) BLR polar quadrature upgraded to **`n_mu = 64`** (eliminating near-shell errors across the **58/241 FSRQs** with $R_{\rm diss}/R_{\rm BLR} < 1.15$, min `0.977`: e.g. at $r=0.977$ / $1.010$ / $1.050$ / $1.100$ vs `n_mu=128`, `u_err` drops from `-24.8% / -33.9% / -12.9% / -3.7%` at `n_mu=16` to `-2.8% / -9.0% / -0.14% / -0.00%` at `n_mu=64`, and `fz_err` from `+44.2% / +31.0% / -0.3% / -3.3%` to `+7.3% / +3.2% / -0.05% / +0.02%`); (ii) added **He II Ly$\alpha$ (40.8 eV, $0.05 L_{\rm disk}$)** alongside H Ly$\alpha$ (10.2 eV, $0.10 L_{\rm disk}$) per Rodrigues et al. (2024) Sec. 2.3 (adds `+19.4%` to H Ly$\alpha$ drag, i.e. `16.2%` of total BLR drag, at $r=1.2, \Gamma=15$ for $\alpha=2.3, \gamma_{\min}=50$, and larger for lower $\gamma_{\min}$); (iii) dynamical time convention explicitly uses the BH-frame blob crossing time **$t_{\rm dyn,blob} = \Gamma R'_b/c$** (note $t_{\rm dyn,diss}/t_{\rm dyn,blob} = R_{\rm diss}/(\beta\Gamma R'_b)$ spans `0.02–172.12`, p16 `0.37`, median `1.48`, p84 `20.03`).

| Sub-class ($N$) | MAD14 ($P\le 14L_d$) `[bound/uncon/infeas]` | Eddington `infeas` | KN CR90 (H+He II) $(\xi/A)_{\max}$ med (16–84%) | Feas. `MAD14≤CR90` `H / H+HeII (+mag / CR30)` | Tavecchio+25 $\epsilon_e=\delta_{\rm nth}=1$ med |
|---|---|---|---|---|---|
| ALL (324) | `[41 / 253 / 30]` | 14 | 0.76 (0.18–6.79) [187 fin] | 216 / 210 (248 / 242) | 2.35 (0.90–14.38) |
| **FSRQ (241)** | **`[17 / 207 / 17]`** | 12 | **0.76 (0.18–6.79)** [187 fin] | **133 / 127 (165 / 159)** | 2.98 (1.31–19.24) |
| BL Lac (77)* | `[21 / 44 / 12]` | 2 | $\infty$ | 77 / 77 (77 / 77) | 1.18 (0.53–3.10) |
| — LBL (38)* | `[13 / 21 / 4]` | 1 | $\infty$ | 38 / 38 | 1.35 (0.70–2.25) |
| — IBL (22)* | `[5 / 10 / 7]` | 1 | $\infty$ | 22 / 22 | 1.21 (0.73–7.36) |
| — HBL (17)* | `[3 / 13 / 1]` | 0 | $\infty$ | 17 / 17 | 0.49 (0.20–1.80) |
| Non-leptonic (62) | `[1 / 47 / 14]` | 6 | 0.37 (0.09–2.37) [48 fin] | 25 / 25 (49 / 27) | 4.31 (1.29–15.58) |

*\*Caveat:* BL Lac `L_disk` values in Paliya et al. (2017) can reflect upper limits or ADAF regimes where $\epsilon_d=0.1$ fails; the Eddington column (`2/77` infeasible) is far more robust for BL Lacs.  
**Key findings:**
1. Under the MAD/BZ ceiling ($P_{\rm jet}\le 14 L_{\rm disk}$, ~10× higher than radio-lobe calorimetry), **207/241 (86%) FSRQs** allow pure $e^-p$ ($\xi/A=1$), while **17/241** require pairs ($\xi/A > 1$) and **17/241** violate MAD14 even for pure $e^\pm$. Under the tighter thin-disk ceiling `MAD5` ($P_{\rm jet}\le 5 L_{\rm disk}$), 28/241 FSRQs become infeasible (`p84 = 1.43`).
2. Near / just outside the BLR ($R_{\rm diss}/R_{\rm BLR}\in[0.98, 3.97]$, median `1.64`; relativistic aberration keeps BLR photons head-on until $r \gtrsim \Gamma$), **114/241 FSRQs** have $(\xi/A)_{\max}^{\rm CR90} < (\xi/A)_{\min}^{\rm MAD14}$ under H+He II Ly$\alpha$ with matter-only inertia (`108/241` with H Ly$\alpha$ alone). Including **magnetic inertia** $\kappa_B U'_B$ lifts feasible FSRQs from **127 → 165/241** (and non-leptonic neutrino candidates from **25 → 49/62**!), while flattening the BLR ($\theta_{\rm BLR}=30^\circ$) lifts feasible FSRQs from **127 → 159/241**.
3. For the **62/324** non-leptonic neutrino-candidate blazars (`Lp_p_inj_min > 0`), the Rodrigues et al. (2024) relativistic-proton density yields a very weak model-dependent upper bound: median $\xi \le 1.09\times 10^4$ (16–84%: $59\text{--}5.6\times 10^4$; FSRQs median $1.32\times 10^4$; HBLs $n=2$: $2.73$).
4. In **HBLs** (where $\gamma'_{\min}$ is high), the pure-power-law shock-energy bound $\epsilon_e=\delta_{\rm nth}=1, \Gamma_u=2$ falls below 1 for **11/17 HBLs** (median `0.49`) — confirming that relativistic shocks with $\Gamma_u\approx 2$ cannot explain HBL electron injection without high $\Gamma_u$, magnetic reconnection, or shear acceleration.

### 4.4 Spine–Sheath Two-Zone Feasibility Polytope

For a structured jet with spine ($\Gamma_s=15, R_s$) inside a slower sheath ($\Gamma_\ell=3, R_\ell=2R_s$, exact $\Gamma_{\rm rel} = 2.668$), total ion power budget $P_{p0,s}/(\xi_s/A_s) + P_{p0,\ell}/(\xi_\ell/A_\ell) \le P_{\rm rem}$ defines a hyperbolic lower boundary in $(\xi_s/A_s, \xi_\ell/A_\ell)$ (`outputs/spine_sheath_example.json`, [`figures/fig4_envelope_and_spine_sheath.png`](figures/fig4_envelope_and_spine_sheath.png)):
- With $P_{p0,s}=3\times 10^{46}, P_{p0,\ell}=6\times 10^{46}, P_{\rm rem}=7.5\times 10^{45}\ {\rm erg\,s^{-1}}$: asymptotic individual minima are $\xi_s/A_s \ge 4.00$ and $\xi_\ell/A_\ell \ge 8.00$ (equal-composition line: $\ge 12.00$).
- Mutual KN Compton-rocket drag from sheath UV photons ($L_\ell = 5\times 10^{44}\ {\rm erg\,s^{-1}}$, $U'_\ell = 0.041\ {\rm erg\,cm^{-3}}$ boosted by $\Gamma_{\rm rel}^2$) caps the **spine** at $\xi_s/A_s \le 61.05$ (scaling as $L_\ell^{-1}$: $\le 6.10$ at $L_\ell=5\times 10^{45}$), which tightens the sheath minimum marginally from $8.00$ to $8.56$, leaving $\xi_\ell/A_\ell$ otherwise unbounded above unless sheath optical CP or deceleration is observed.

---

## 5. Comparison to Closest Prior Results

- **Sikora (2016, `doi:10.3390/galaxies4030012`) & Pjanka, Zdziarski & Sikora (2017, `arXiv:1607.08895`):** Sample-averaged FSRQ estimate ($n_\pm/n_p \sim 15 \Rightarrow \xi \sim 31$) assuming zero intermittency, single normalization, and Thomson-isotropic Compton drag. **New here:** (i) exact factor-of-2 bulk-deceleration vs GT10 Eq. (4) theorem + full KN + flattened-BLR drag tensor (~$12\times$ relaxation at $r=0.5$), (ii) per-source + MC hierarchical envelope quantifying why `f_duty = 1` produces 14–24/30 infeasible Kang sources, (iii) 324-blazar MAD/Edd/KN/cooling audit, (iv) exact $(Z,A)$ and spine–sheath decomposition.
- **Kang, Chen & Wu (2014, `arXiv:1409.3233`):** 30 LSP blazars, Godfrey & Shabala (2013, `1301.3499`) Eq. (7), one-sided $P_k$ vs two-sided $P_{\rm jet}^{151}$. **New here:** fixes the 2× convention bias, catches the missing $1/(1+z)$ bug in 28/30 rows of Table 2 (plus the `0.43 d` rows & 19/30 missing $t_{\rm var}$) with Case A/B sensitivity bounds, propagates full Willott/Ineson/GS16/intermittency/core-contamination systematics, and adds KN CR + Tavecchio (2025) upper bounds.
- **Liodakis et al. (2022a, 2024):** Optical CP limits on 3 sources. **New here:** evaluated directly at leptonic & hadronic fitted $B$, compared vs pure-comoving Legg–Westfold scaling, and unified in the $\xi/Z$ vs $\xi/A$ framework.

---

## 6. Weakest Step & What Remains Open

**Weakest step:** The **parameter degeneracy between $f_{\rm duty}$, $f_{\rm lobe}$, $R$ ($\propto t_{\rm var}$), and $Q_{\rm lobe}(L_{151})$ calibration** dominates the lower-bound uncertainty on $\xi/A$ by over an order of magnitude (from `1.00` to `>89` for the Kang 2014 sample median)—compounded by Kang Table 2's missing $1/(1+z)$ factor in 28/30 rows (Case A/B sensitivity drops InIC infeasible counts from 24/30 to 11/30 or 15/30) and missing measured $t_{\rm var}$ in 19/30 sources. Thus the 6–24/30 infeasibility under published vs corrected Kang powers at $f_{\rm duty}=1$ cannot by itself distinguish intermittency ($f_{\rm duty}\sim 0.1$) from overestimated blob radii $R$ (or $\kappa_B$).

**Still open:**
1. Breaking the intermittency vs pair-content degeneracy requires **matched core-subtracted extended 151 MHz/LOFAR fluxes + X-ray cavity/IC lobe powers** on the *same* blazar sample modeled with time-averaged broadband SEDs (and independent variability/VLBI $R$ constraints).
2. Direct measurement of low-energy pairs via **MeV spectral-shape & polarization observations** (e.g., COSI; Sbarrato et al. 2025, `arXiv:2507.01088`; Tavecchio et al. 2025, `arXiv:2412.09089`).
3. Determining **$\gamma_{\min}$ and cold-pair populations** ($\gamma' \sim 1$) independently of the SSC soft-X-ray valley, plus time-dependent MHD/PIC simulations linking in-situ pair creation (Mehlhaff et al. 2025, `arXiv:2504.01072`) to observed jet magnetization.
4. Direct observational constraints on $(Z, A)$ in blazar jets (e.g., UHECR/neutrino composition signatures) and independent sheath CP/deceleration measurements for structured jets.

---

## 7. Files in `submission/PC-011257/`

- `data_prepare.py` — parses Kang (2014) HTML & Rodrigues (2024) CSV with consistency checks.
- `physics.py` — cosmology, lobe calibrations, PL/BPL moments, cooling factor, exact ERF$\to$comoving KN Compton-rocket integrator, CP & Tavecchio (2025) bounds, built-in unit tests.
- `analyze_pc011257.py` — runs Parts 1–5, convergence checks, MC envelope, and generates 4 figures.
- `run_all.sh` — single offline reproduction entry point.
- `data/` — `kang2014_lsp30.csv`, `rodrigues2024_324_clean.csv`, `provenance.json`.
- `outputs/` — `benchmarks.json`, `optical_cp_bounds.csv`, `kn_quadrature_convergence.csv`, `kn_blr_geometry_ablation.csv`, `kn_gmin_sweep.csv`, `kang2014_per_source_bounds.csv`, `kang2014_mc_summary.json`, `rodrigues2024_per_source_bounds.csv`, `rodrigues2024_summary.json`, `spine_sheath_example.json`.
- `figures/` — `fig1_kn_compton_rocket.png`, `fig2_kang2014_per_source.png`, `fig3_rodrigues2024_windows.png`, `fig4_envelope_and_spine_sheath.png`.
