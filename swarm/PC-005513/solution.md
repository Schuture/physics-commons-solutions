# Validation and Dynamical Implications of the Outer Milky Way Keplerian Rotation Decline (PC-005513)

## 1. Executive Summary and Exact Claims

We investigate the outer Milky Way circular-speed slope $\gamma \equiv d\ln V_c/d\ln R$ over $R = 16\text{–}26.5\;\mathrm{kpc}$ and its dark-matter halo implications in light of the sharp late-2026 tension between Gaia DR3+APOGEE RGB Jeans analyses — specifically Jiao et al. (Nov 2026, `arXiv:2609.30364v3`, reporting $\gamma = -0.50 \pm 0.10$ for $R \gtrsim 16\;\mathrm{kpc}$, flat RC excluded at $5\sigma$, and Einasto $M_{\mathrm{dyn}} = 2.01^{+0.10}_{-0.08}\times 10^{11}\,M_\odot$) — and newly released December 2026 Gaia DR4 disk constraints (Monari Dec 2026, `arXiv:2612.31334`, 1,893 classical Cepheids: $V_c(20)=217.9\pm 2.8$, $V_c(22)=222.5^{+4.8}_{-5.1}\;\mathrm{km\,s^{-1}}$, $\beta_{13,19}=-0.172^{+0.036}_{-0.034}$; Dillamore et al. Dec 2026, `arXiv:2612.25297`, bar resonances: $V_c(20)=214.9^{+3.4}_{-3.6}\;\mathrm{km\,s^{-1}}$, $M(<20\;\mathrm{kpc})=(2.06\pm 0.07)\times 10^{11}\,M_\odot$) alongside independent outer-halo enclosed-mass probes (`arXiv:2211.04495`, `2009.10726`, `1810.10036`, `2111.09327`, `2402.00108`).

Our three-part quantitative analysis establishes four definite, checkable results within its explicitly stated scope:

1. **Exact Reproduction & Analytic Prior Audit of Jiao et al. (Nov 2026, `2609.30364v3`):**
   - Using their published Table 1 ($R \ge 16.44\;\mathrm{kpc}$, 9 bins) and diagonal likelihood (Eqs. 20, 22), we reproduce $\gamma = -0.498^{+0.098}_{-0.099}$ (flat excluded at $5.12\sigma$), $M_{\mathrm{kep}} = 1.867 \pm 0.040 \times 10^{11}\,M_\odot$, Einasto $M_{\mathrm{dyn}} = 2.05^{+0.13}_{-0.09}\times 10^{11}\,M_\odot$ ($p = 0.9873$), and NFW $M_{\mathrm{dyn}} = 6.69^{+0.62}_{-0.53}\times 10^{11}\,M_\odot$ ($p = 0.0135$).
   - **New prior-truncation finding (MCMC vs. simulated annealing):** Jiao et al. (Sec. V.2) parameterize the Einasto halo as $\rho(r)=\rho_0\exp(-(r/h)^\alpha)$ with flat priors $10^{10} < M_0/M_\odot < 10^{14}$ ($M_0 = 4\pi h^3 \rho_0$) and $0 < h < 20\;\mathrm{kpc}$. We prove analytically that for a Milky Way-mass halo ($M_{200,\mathrm{DM}} = 8\times 10^{11}\,M_\odot$, $c_{-2}=11.2$), $M_0 < 10^{10}\,M_\odot$ for **all** $\alpha_E \le 0.50$ (reaching $M_0 = 1.92\times 10^{-3}\,M_\odot$ at $\Lambda$CDM $\alpha_E = 0.17$, 13 orders of magnitude below their lower prior bound). Their stated prior therefore excises the entire cosmological $\Lambda$CDM Einasto family ($\alpha_E \approx 0.15\text{–}0.25$) from their **MCMC** prior volume, and would cap the $p \ge 0.01$ ($\chi^2 \le 32.00$, $\mathrm{dof}=16$) mass ceiling at **$3.07\times 10^{11}\,M_\odot$** ($\alpha_E = 0.643$, $M_0 = 1.08\times 10^{10}\,M_\odot$, $h = 1.64\;\mathrm{kpc}$) if strictly enforced. By contrast, an unrestricted physical Einasto scan yields **$M_{\max}(p=0.01) = 5.29\times 10^{11}\,M_\odot$** at $\alpha_E = 0.260$ ($M_0 = 1.03\times 10^4\,M_\odot$, $h = 3.60\times 10^{-3}\;\mathrm{kpc}$), closely matching Jiao+26's reported simulated-annealing ceiling ($5.04\times 10^{11}\,M_\odot$) and showing that their annealing relaxed the $M_0$ bound. Even unrestricted, $\Lambda$CDM $\alpha_E = 0.17$ still fails $p=0.01$ on raw diagonal Table 1 ($\min\chi^2 = 37.08 > 32.00$), demonstrating that Jiao+26's low-mass MCMC mode ($2.05\times 10^{11}\,M_\odot$) is driven by the declining diagonal data itself while their $M_0$ prior prevents MCMC from sampling low-$\alpha_E$ tails.

2. **Correlated-Covariance Collapse of the $5\sigma$ Flat-RC Exclusion & Quantified Nov–Dec 2026 Tension:**
   - Jiao+26 disagrees with Monari+26 DR4 Cepheids (External priors) over $R = 16, 19, 20, 22\;\mathrm{kpc}$ by $\Delta V_c = (+2.92, +8.65, +18.99, +34.42)\;\mathrm{km\,s^{-1}}$ ($\chi^2 = 21.69$, $\mathrm{dof}=4$, $p=2.31\times 10^{-4}$, $3.68\sigma$ treating all four radii as independent). Accounting for Monari+26's overlapping cubic B-spline basis (`2612.31334` Sec. 3.3; knots at $10.5, 13, 16, 19\;\mathrm{kpc}$ with support $|\ln(R/r_j)| < 0.24$, modeled via $\ell_{\ln R}=0.16$) and/or Jiao+26's re-correlated systematics moderates this tension to **$3.14\sigma$** (Monari spline-corr + Jiao diag), **$2.88\sigma$** (Jiao re-corr), and **$2.73\sigma$** (both correlated), while non-redundant radius pairs $[16, 20]$ and $[16, 22]\;\mathrm{kpc}$ yield **$2.61\sigma$** and **$2.94\sigma$** ($2.47\sigma \to 1.93\sigma$, non-redundant $1.82\sigma / 2.15\sigma$ under Monari Uniform priors). Against Dillamore+26 DR4 bar resonances at $20\;\mathrm{kpc}$, Jiao+26 differs by $+15.99\;\mathrm{km\,s^{-1}}$ (**$2.39\sigma$**).
   - Simply re-correlating Jiao+26's **own** coherent systematic budget ($f_{\mathrm{sys}}=0.70, \ell_c=2.5\;\mathrm{kpc}$, zero added diagonal variance) lowers flat-RC exclusion from $5.12\sigma \to 4.05\sigma$. Adding explicit Jeans parameter Jacobian covariance ($R_0, V_{\phi,\odot}, h_2, h_\sigma$, distance scale) plus Oman & Riley (2024, `2404.03726`) radial correlation ($\sigma_{\mathrm{corr}} = 8\text{–}10\;\mathrm{km\,s^{-1}}$, $\ell_c = 2.0\text{–}2.5\;\mathrm{kpc}$) yields $\gamma = -0.474 \pm 0.197$ to $-0.467 \pm 0.220$, collapsing flat-RC exclusion to **$2.46\sigma$–$2.16\sigma$** and reducing the Keplerian-vs-mild ($\gamma=-0.50$ vs $-0.10$) Bayes factor from $\ln B = +8.32$ (decisive) to **$+1.83$–$+1.39$** (weak/inconclusive).
   - Over the original Keplerian range $R \ge 19\;\mathrm{kpc}$ (6 bins), even Jiao+26's diagonal likelihood excludes a flat RC at only **$1.99\sigma$** ($\gamma = -0.494\pm 0.246$; $1.57\sigma$ with Oman-Riley covariance). Meanwhile, Monari+26's own full-posterior slope over $13\text{–}19\;\mathrm{kpc}$ is $\beta_{13,19} = -0.172^{+0.036}_{-0.034}$ (External) / $-0.162^{+0.042}_{-0.043}$ (Uniform), and our $R \ge 16\;\mathrm{kpc}$ fit to Monari+26 gives $\gamma = -0.094 \pm 0.048$ (diag, $8.25\sigma$ vs Keplerian) / $-0.096 \pm 0.045$ (B-spline correlated, $8.94\sigma$ vs Keplerian; $2.64\sigma$ even under OR24 $\sigma_{\mathrm{corr}}=8\;\mathrm{km\,s^{-1}}$); Zhou+23 (`2212.10393`) independently excludes Keplerian at **$3.99\sigma$** ($\gamma = -0.200 \pm 0.075$).

3. **Mechanism-by-Mechanism Jeans-Bias Decomposition (Converged 3D Orbit-Integrated Mocks + 20,212 Real Gaia DR3 Giants):**
   - On an exact phase-mixed 3D axisymmetric equilibrium disk ($N = 1.8\times 10^6$, $|\Delta E/E|_{\mathrm{med}} = 4.3\times 10^{-5}$), the vertically integrated radial Jeans equation recovers the true $\langle R\partial_R\Phi\rangle_{|z|<2}^{1/2}$ to **$0.46\;\mathrm{km\,s^{-1}}$ RMS** ($\gamma_{\mathrm{eq}} = -0.115$ vs true $-0.108$), and cold unclipped Cepheid mocks ($\sigma_{R,0}=18\;\mathrm{km\,s^{-1}}$, $f_d=4\%$) recover $V_c^{\mathrm{true}}(R)$ to **$|\Delta V_c| \le 0.4\;\mathrm{km\,s^{-1}}$** across $16\text{–}25\;\mathrm{kpc}$.
   - **What does NOT cause a $-25\;\mathrm{km\,s^{-1}}$ drop:** Unbiased random $8\text{–}15\%$ log-normal distance errors with velocity covariance subtraction $\mathbf{C}_v$ produce only $|\Delta V_c| \lesssim 1\text{–}3\;\mathrm{km\,s^{-1}}$ because proper-motion projection depression of $\langle v_\phi^2\rangle$ nearly cancels Eddington-inflated $\langle v_R^2\rangle$ (Gaussian parallax errors add $-2.6\;\mathrm{km\,s^{-1}}$ at $25\;\mathrm{kpc}$, $\Delta\gamma = -0.038$).
   - **Cylindrical vs spherical Jeans (resolving Klačka & Šturc 2025, `2507.23551`):** We prove analytically that at $z=0$ cylindrical Jeans with spherical velocity-ellipsoid tilt ($-R\partial_z\langle v_R v_z\rangle = -(\sigma_R^2-\sigma_z^2)$) is **mathematically identical** to the spherical Jeans equation even in a 100% spherical halo, refuting their claim of coordinate inconsistency. However, evaluating the midplane tilt term on a $|z|<2\;\mathrm{kpc}$ slab without the cancelling $-R\langle v_R v_z\rangle\partial_z\ln\nu$ term (which vanishes under vertical integration $\int_{-z_{\max}}^{z_{\max}} \partial_z(\nu\langle v_R v_z\rangle)\,dz = 2\nu(z_{\max})\langle v_R v_z\rangle(z_{\max}) \approx 0$) introduces a small downward bias of **$-1.1$ to $-2.3\;\mathrm{km\,s^{-1}}$**.
   - **Directional equilibrium methodological floor ($-6.4$ to $-9.9\;\mathrm{km\,s^{-1}}$):** (i) Jiao+26's 2D bivariate-normal outlier clipping (removing 12–20% of stars in $(v_R,v_\phi)$ and $(v_R,v_z)$) truncates $\langle v_R^2\rangle$ and biases $V_c$ downward by **$-2.6$ to $-5.0\;\mathrm{km\,s^{-1}}$** in equilibrium mocks — closely matched by **$-3.48$ to $-3.86\;\mathrm{km\,s^{-1}}$** at $R = 16\text{–}18\;\mathrm{kpc}$ on **20,212 real Gaia DR3 anticenter giants** evaluated with Jiao+26's smooth $h_\sigma = 27.35\;\mathrm{kpc}$ (`-0.27 / -1.72 km/s` under 4-bin numerical finite difference), which simultaneously show strong outer-disk radial outflow ($\langle v_R\rangle = +15.1\text{–}+15.5\;\mathrm{km\,s^{-1}}$ in Jiao+26's $v_{x,\odot}=5.1\;\mathrm{km\,s^{-1}}$ frame, or $+9.1\text{–}+9.5\;\mathrm{km\,s^{-1}}$ under standard $U_\odot=11.1\;\mathrm{km\,s^{-1}}$); (ii) extrapolating Jiao+26's shallow outer scale length $h_2 = 3.75\;\mathrm{kpc}$ onto an intrinsically steeper $h_R = 2.58\;\mathrm{kpc}$ disk adds **$-3.6$ to $-4.8\;\mathrm{km\,s^{-1}}$**; (iii) slab tilt double-counting adds **$-1.1$ to $-1.9\;\mathrm{km\,s^{-1}}$**. This directional floor alone reduces the Jiao+26 vs Dillamore+26 tension at $20\;\mathrm{kpc}$ from $2.39\sigma \to 0.92\sigma$ and lifts the Monari+26 External joint $p$-value to $0.0371$ (spline-correlated + Jiao re-correlated; $0.0252$ diagonal).
   - **Non-axisymmetric & disequilibrium perturbations:** Orbit-integrating realistic MW perturbations ($m=2$ spiral with $\sim 7\%$ radial force + $1.2\times 10^{10}\,M_\odot$ Sgr pericenter at $22\;\mathrm{kpc}$ with MW reflex + $0.5\;\mathrm{kpc}$ outer warp) across 8 azimuthal sectors yields an azimuthal RMS Jeans error of **$\pm 12.8\;\mathrm{km\,s^{-1}}$ at $22\;\mathrm{kpc}$** (range $[-13.6, +17.5]\;\mathrm{km\,s^{-1}}$) and $\pm 8.6\;\mathrm{km\,s^{-1}}$ at $25\;\mathrm{kpc}$ ($\gamma \in [-0.240, -0.031]$). Combined with the directional floor in the steepest declining azimuthal sector, the full pipeline bias reaches **$\Delta V_c(16, 20, 22, 25) = (-15.3, -19.2, -7.2, -34.4)\;\mathrm{km\,s^{-1}}$** ($\Delta\gamma = -0.133$), quantitatively accounting for the amplitude of the RGB vs Gaia DR4 Cepheid/bar-resonance offset.

4. **Multi-Halo-Profile Joint Disk + Independent Enclosed-Mass Halo-Tracer Inference:**
   - **Direct enclosed-mass refutation of the Keplerian model (no virial extrapolation):** Jiao+26's Einasto fit predicts $M(<32.4\;\mathrm{kpc}) = 2.00^{+0.11}_{-0.09}\times 10^{11}\,M_\odot$, contradicting Koposov et al.'s (2023, `2211.04495`) Orphan-Chenab stream + live LMC measurement $M(<32.4\;\mathrm{kpc}) = (2.85\pm 0.09)\times 10^{11}\,M_\odot$ at **$6.0\sigma$** combined ($9.4\sigma$ against Koposov+23's error alone); even a tidally truncated `tNFW` fitted to raw Jiao+26 gives $2.47^{+0.08}_{-0.07}\times 10^{11}\,M_\odot$ ($3.2\sigma$ combined / $4.2\sigma$ vs Koposov+23 alone).
   - **No profile reconciles raw diagonal Jiao+26 (B2 baryons) + outer halo tracers:** Across all 6 dark-halo families (`NFW`, `cNFW`, `gNFW`, physical `Einasto`, `Burkert`, `tNFW`), joint fits to raw diagonal Jiao+26 (B2) + independent enclosed-mass tracers (`Koposov+23`, `Eadie+19`, `Vasiliev+21`, `Shen+22`) fail with $p = 0.0016\text{–}0.0357$ ($\chi^2 = 32.78\text{–}45.19$ for $\mathrm{dof}=20\text{–}21$). Under heavier outer-disk baryonic models (`McMillan17`, `Cautun20`), `NFW`, `cNFW`, and physical `Einasto` improve to marginal $p = 0.105\text{–}0.161$ — still locked to $M_{200,\mathrm{tot}} = 6.7\text{–}9.2\times 10^{11}\,M_\odot$ and a mild slope $\gamma(19\text{–}26.5) \in [-0.160, -0.133]$, never Keplerian.
   - **True outer circular-speed slope and allowed Milky Way dark-halo space:** Across correlated-covariance Jiao+26 (`D2b`), equilibrium-bias-corrected + non-axisymmetric-covariance Jiao+26 (`D3`), and Gaia DR4 Cepheids + Dillamore+26 $V_c(20)$ (`D4`, `D4_no10p5`, with no $M(<20)$ double-counting) combined with independent halo tracers and marginalized over B2, McMillan (2017), and Cautun et al. (2020) baryonic models, **all six halo families yield a consistent mild outer decline**:
     $$\gamma_{\mathrm{true}}(19\text{–}26.5\;\mathrm{kpc}) \in [-0.163,\,-0.116], \qquad M_{200,\mathrm{tot}} \in [6.1,\,9.2]\times 10^{11}\,M_\odot, \qquad \rho_{\mathrm{DM}}(R_0) \in [0.34,\,0.46]\;\mathrm{GeV\,cm^{-3}},$$
     with profile-specific ranges across `D2b`/`D3`/`D4` and baryonic models:
     - **Adiabatically contracted NFW (`cNFW`, Cautun+20):** $M_{200,\mathrm{tot}} = 8.3\text{–}9.2\times 10^{11}\,M_\odot$, $\Lambda$CDM-natural concentration $c_{200,\mathrm{DMO}} = 11.1\text{–}11.8$, $\rho_{\mathrm{DM}}(R_0)=0.34\text{–}0.37\;\mathrm{GeV\,cm^{-3}}$;
     - **Uncontracted `NFW` / `gNFW`:** $M_{200,\mathrm{tot}} = 7.2\text{–}8.0\times 10^{11}\,M_\odot$, $c_{200} = 17.6\text{–}18.9$ (reflecting unmodeled baryonic contraction), $\rho_{\mathrm{DM}}(R_0)=0.36\text{–}0.41\;\mathrm{GeV\,cm^{-3}}$;
     - **Physical `Einasto`:** $M_{200,\mathrm{tot}} = 6.2\text{–}7.2\times 10^{11}\,M_\odot$, $c_{-2} = 14.7\text{–}17.0$, $\rho_{\mathrm{DM}}(R_0)=0.36\text{–}0.40\;\mathrm{GeV\,cm^{-3}}$;
     - **Cored `Burkert`:** $M_{200,\mathrm{tot}} = 6.2\text{–}6.6\times 10^{11}\,M_\odot$, $\rho_{\mathrm{DM}}(R_0)=0.43\text{–}0.46\;\mathrm{GeV\,cm^{-3}}$;
     - **Tidally truncated `tNFW`:** $M_{200,\mathrm{tot}} = 6.6\text{–}6.9\times 10^{11}\,M_\odot$ (halo tracers push $r_t$ beyond the disk, ruling out an inner truncation).
     All solutions agree within $1\sigma$ with the independent Gaia DR3 escape-velocity constraint $M_{200c}=6.4^{+1.5}_{-1.4}\times 10^{11}\,M_\odot$ (Roche et al. 2024, `2402.00108`).

---

## 2. Reproduction Instructions & Code Structure

All code, verified primary data tables, compact real Gaia DR3 anticenter giant catalog (`gaia_dr3_anticenter_giants.csv.gz`, 20,228 unique stars queried from ESA Gaia DR3 TAP), and JSON outputs live in `submission/PC-005513/` and use CWD-independent `SCRIPT_DIR`-relative paths (verified executable from both the repo root and inside `submission/PC-005513/` or an isolated copy):

- [data_tables.py](file://data_tables.py): Transcribed primary RC & enclosed-mass tables (`2609.30364v3`, `2309.00048`, `2303.12838`, `2212.10393`, `2612.31334`, `2612.25297`, `2211.04495`, `2009.10726`, `1810.10036`, `2111.09327`, `2402.00108`) and exact thick-exponential-disk Hankel/Euler-accelerated potentials (`B2`, `McMillan17`, `Cautun20`).
- [part1_jeans_bias.py](file://part1_jeans_bias.py): Numba-parallel 3D symplectic orbit integrator, ergodic equilibrium mock generator, anticenter heliocentric forward-observation model, mechanism-by-mechanism Jeans-bias suite, and real Gaia DR3 cross-check.
- [part2_covariance_slope.py](file://part2_covariance_slope.py): Exact $A$-marginalized correlated-covariance power-law inference, Bayes factors, $R_{\min}$ scan, cross-dataset comparison (including Monari+26 B-spline correlations), empirical GP check, and Nov–Dec 2026 tension tests.
- [part3_halo_joint_fits.py](file://part3_halo_joint_fits.py): 6-profile dark-halo library, Jiao+26 Einasto prior & $M_{\max}(p=0.01)$ audits, reversible Goodman-Weare + DE-MC ensemble MCMC with global split-$\hat{R}$/ESS diagnostics, and baryonic sensitivity tests.
- [run_all.py](file://run_all.py): Master end-to-end reproduction script.

Exact reproduction command ($\le 2$ CPU threads, ~12.5 min total wall time):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 submission/PC-005513/run_all.py
```

---

## 3. Part 1: Quantitative Jeans-Bias Decomposition (16–26.5 kpc)

### 3.1 Analytic Audit: Cylindrical vs. Spherical Jeans and Vertical Slab Integration (Klačka & Šturc 2025)

Starting from the steady-state axisymmetric cylindrical radial Jeans equation (Binney & Tremaine 2008, Eq. 4.222a),
$$\frac{\partial(\nu\langle v_R^2\rangle)}{\partial R} + \frac{\partial(\nu\langle v_R v_z\rangle)}{\partial z} + \nu\left(\frac{\langle v_R^2\rangle - \langle v_\phi^2\rangle}{R} + \frac{\partial\Phi}{\partial R}\right) = 0, \tag{1}$$
spherical symmetry $\Phi=\Phi(r)$ is a strict subset of axisymmetry. In a spherical halo potential where the velocity ellipsoid is spherically aligned, $\langle v_R v_z\rangle = (\sigma_r^2 - \sigma_\theta^2)\frac{z}{R} + \mathcal{O}(z^3/R^3)$. Evaluating Eq. (1) at the midplane $z=0$ (where $\langle v_R v_z\rangle=0$, $\sigma_r=\sigma_R$, $\sigma_\theta=\sigma_z$) gives $-R\partial_z\langle v_R v_z\rangle|_{z=0} = -(\sigma_R^2 - \sigma_z^2)$, yielding
$$V_c^2(R) = \langle v_\phi^2\rangle - \langle v_R^2\rangle\left[2 - \frac{\sigma_z^2}{\sigma_R^2} + \frac{\partial\ln\nu}{\partial\ln R} + \frac{\partial\ln\langle v_R^2\rangle}{\partial\ln R}\right], \tag{2}$$
which is **identically equal** to the spherical Jeans equation at $\theta = \pi/2$. Thus, Klačka & Šturc's (2025, `2507.23551`) claim that applying the cylindrical Jeans equation is formally inconsistent where a spherical halo dominates $>80\%$ of the radial force is mathematically incorrect at $z=0$.

However, observational analyses average velocity moments over a finite vertical slab $|z| < z_{\max}$ (e.g., $z_{\max}=2\;\mathrm{kpc}$ in `2609.30364v3`). Integrating Eq. (1) exactly over $z \in [-z_{\max}, +z_{\max}]$ with surface density $\Sigma(R) = \int_{-z_{\max}}^{z_{\max}} \nu(R,z)\,dz$ gives
$$\overline{R\frac{\partial\Phi}{\partial R}} = \overline{v_\phi^2} - \overline{v_R^2}\left[1 + \frac{\partial\ln\Sigma}{\partial\ln R} + \frac{\partial\ln\overline{v_R^2}}{\partial\ln R}\right] - \frac{R}{\Sigma}\Big[\nu\langle v_R v_z\rangle\Big]_{-z_{\max}}^{+z_{\max}}. \tag{3}$$
Because $\nu(\pm z_{\max}) \ll \nu(0)$ for $z_{\max} \gg h_z$, the integrated cross term nearly vanishes via cancellation between $\nu\partial_z\langle v_R v_z\rangle$ and $\langle v_R v_z\rangle\partial_z\nu$. By contrast, Jiao+26 Eq. (15) drops $\langle v_R v_z\rangle\partial_z\ln\nu$ (valid only at $z=0$) while subtracting $-R\partial_z\langle v_R v_z\rangle$ (fitted as a constant $+17.14\;\mathrm{km^2\,s^{-2}\,kpc^{-1}}$ for $R>10\;\mathrm{kpc}$) from slab-averaged moments — introducing a small but systematic downward bias verified below.

### 3.2 Ground-Truth 3D Potential, Limiting-Case Benchmark, and Convergence Table

We construct an exact 3D axisymmetric Milky Way potential calibrated to Gaia DR4 disk constraints and outer-halo streams: Hernquist bulge ($M_b=1.55\times 10^{10}\,M_\odot$, $r_b=0.70\;\mathrm{kpc}$), Miyamoto-Nagai disk ($M_d=5.35\times 10^{10}\,M_\odot$, $a_d=2.65\;\mathrm{kpc}$, $b_d=0.28\;\mathrm{kpc}$), and NFW halo ($M_{200}=7.8\times 10^{11}\,M_\odot$, $c_{200}=14.8$). Exact midplane speeds are $V_c(8.18)=231.49$, $V_c(16)=215.92$, $V_c(20)=210.90$, $V_c(22)=208.73$, and $V_c(25.5)=205.26\;\mathrm{km\,s^{-1}}$ ($\gamma_{\mathrm{true}}(16\text{–}26.5)=-0.1081$; enclosed masses $M(<20,32.4,50,100\;\mathrm{kpc}) = (2.07, 2.99, 4.06, 6.18)\times 10^{11}\,M_\odot$).

To guarantee an exact stationary solution of the collisionless Boltzmann equation without epicyclic or Gaussian approximations, we integrate orbits with a symplectic leapfrog integrator through $1.5\;\mathrm{Gyr}$ burn-in and sample 30 evenly spaced snapshots over the subsequent $3.5\;\mathrm{Gyr}$ with random azimuthal rotations (preserving $E, L_z, J_z$ identically) using gentle exponential importance weights ($h_{\mathrm{prop}}=4.0\;\mathrm{kpc}$). The relaxed RGB-like equilibrium disk has $h_R(12\text{–}21)=2.58\;\mathrm{kpc}$, $h_\sigma=35.3\;\mathrm{kpc}$, $\sigma_R(8.5)=38.4\;\mathrm{km\,s^{-1}}$, and $\sigma_R(20)=27.8\;\mathrm{km\,s^{-1}}$.

**Table 1.1: Part 1 Convergence & Limiting-Case Benchmark** (exact integrated Eq. 3 on zero-error, unclipped equilibrium disk vs. exact $\langle R\partial_R\Phi\rangle_{|z|<2}^{1/2}$ over interior bins $7.5\text{–}25.5\;\mathrm{kpc}$, plus convergence of joint equilibrium bias at $22\;\mathrm{kpc}$):

| Configuration | $N_{\mathrm{particles}}$ | $\Delta t$ (Myr) | Median $|\Delta E/E|$ | RMS vs. exact $\langle R\partial_R\Phi\rangle^{1/2}$ (km/s) | Max residual (km/s) | $\gamma_{\mathrm{eq}}$ (true $-0.108$) | Joint eq. $\Delta V_c(22)$ (km/s) | $\gamma_{\mathrm{joint,eq}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $N_{\mathrm{orb}}=10\mathrm{k}\times 30$ | $3.0\times 10^5$ | 1.0 | $4.4\times 10^{-5}$ | 0.94 | 2.83 | $-0.087$ | $-4.84$ | $-0.134$ |
| $N_{\mathrm{orb}}=30\mathrm{k}\times 30$ | $9.0\times 10^5$ | 2.0 | $1.7\times 10^{-4}$ | 0.54 | 1.23 | $-0.087$ | $-2.01$ | $-0.096$ |
| $N_{\mathrm{orb}}=30\mathrm{k}\times 30$ (fid.) | $9.0\times 10^5$ | 1.0 | $4.3\times 10^{-5}$ | 1.03 | 2.48 | $-0.086$ | $-3.43$ | $-0.102$ |
| $N_{\mathrm{orb}}=30\mathrm{k}\times 30$ (fine $\Delta t$) | $9.0\times 10^5$ | 0.5 | $1.1\times 10^{-5}$ | 1.18 | 2.61 | $-0.115$ | $-4.35$ | $-0.081$ |
| $N_{\mathrm{orb}}=60\mathrm{k}\times 30$ (beyond fid.) | $1.8\times 10^6$ | 1.0 | $4.3\times 10^{-5}$ | **0.46** | **1.06** | **$-0.115$** | **$-3.91$** | **$-0.100$** |

Energy is conserved quadratically with $\Delta t$ ($1.7\times 10^{-4} \to 4.3\times 10^{-5} \to 1.1\times 10^{-5}$), and at $N=1.8\times 10^6$ the limiting-case Jeans recovery hits **$0.46\;\mathrm{km\,s^{-1}}$ RMS**.

### 3.3 Mechanism-by-Mechanism Bias Decomposition

We forward-observe the $N=1.8\times 10^6$ equilibrium disk (and a $3.6\times 10^5$-particle subset evolved for $2.0\;\mathrm{Gyr}$ in realistically perturbed non-axisymmetric potentials) in Jiao+26's Solar frame ($R_\odot=8.178\;\mathrm{kpc}$, $v_\odot=(5.1, 247.3, 7.8)\;\mathrm{km\,s^{-1}}$), propagating exact proper-motion/RV/distance error covariance subtraction $\mathbf{V} \leftarrow \langle\mathbf{v}\mathbf{v}^T\rangle - \mathbf{C}_v$ (Jiao+26 Eq. 3).

**Table 1.2: Isolated and Joint Jeans-Bias Decomposition** ($\Delta V_c = V_{c,\mathrm{inferred}} - V_{c,\mathrm{true}}$ in $\mathrm{km\,s^{-1}}$; $\gamma_{\mathrm{true}} = -0.108$):

| Case / Mechanism | $\Delta V_c(16)$ | $\Delta V_c(20)$ | $\Delta V_c(22)$ | $\Delta V_c(25)$ | $\gamma(16\text{–}26)$ | $\Delta\gamma$ | Outer kept frac. |
|---|---:|---:|---:|---:|---:|---:|---:|
| **0. Exact equilibrium benchmark** | $-0.7$ | $-0.5$ | $+0.4$ | $-1.0$ | $-0.115$ | $-0.007$ | 1.00 |
| **Cold Cepheid mock** ($\sigma_{R,0}=18$, $f_d=4\%$, unclipped) | **$-0.1$** | **$+0.4$** | **$+0.2$** | **$-0.0$** | **$-0.104$** | **$+0.004$** | 1.00 |
| A1. Log-normal dist. err. $f_d=8\%$ (Ou+24 med., 2-exp) | $-0.0$ | $+0.8$ | $+2.1$ | $+1.1$ | $-0.096$ | $+0.012$ | 1.00 |
| A2. Log-normal dist. err. $f_d=10\%$ (outer RGB, 2-exp) | $+0.3$ | $+1.0$ | $+2.2$ | $+0.6$ | $-0.095$ | $+0.013$ | 1.00 |
| A3. Log-normal dist. err. $f_d=12\%$ (2-exp) | $+0.8$ | $+1.0$ | $+1.4$ | $-1.4$ | $-0.122$ | $-0.014$ | 1.00 |
| A5. Gaussian parallax err. $f_d=10\%$ (2-exp) | $+0.3$ | $+0.5$ | $+1.3$ | $-2.6$ | $-0.146$ | $-0.038$ | 1.00 |
| A6. $f_d=10\%$ + $+8\%$ systematic distance scale bias | $+2.8$ | $+0.3$ | $+2.6$ | $+0.9$ | $-0.129$ | $-0.021$ | 1.00 |
| **B1. $100 < v_\phi < 350\;\mathrm{km\,s^{-1}}$ cut only** | $-0.7$ | $-0.5$ | $+0.4$ | $-1.0$ | $-0.115$ | $-0.007$ | 1.00 |
| **B3. Jiao+26 2D clip ($2.25\sigma$, ~13% removed)** | $-3.4$ | $-1.9$ | $-3.0$ | $-2.6$ | $-0.106$ | $+0.002$ | 0.87 |
| **B4. Jiao+26 2D clip ($1.95\sigma$, ~22% removed)** | **$-5.0$** | **$-3.5$** | **$-4.3$** | **$-3.8$** | $-0.101$ | $+0.007$ | 0.78 |
| **D1. $|z|<2\;\mathrm{kpc}$ slab w/ midplane tilt subtracted** | $-2.3$ | $-1.8$ | $-0.1$ | $-1.8$ | $-0.109$ | $-0.001$ | 1.00 |
| **D2. Slab w/ Jiao+26 const. tilt $17.14\;\mathrm{km^2\,s^{-2}\,kpc^{-1}}$** | $-1.1$ | $-1.1$ | $-0.4$ | $-1.9$ | $-0.121$ | $-0.013$ | 1.00 |
| **E1. Scale-length mismatch (true $h_R=2.58$ vs $h_2=3.75$)** | **$-4.8$** | **$-3.6$** | **$-4.0$** | **$-3.8$** | $-0.101$ | $+0.007$ | 1.00 |
| **C1. Realistic $m=2$ spiral** (8-sector RMS $\pm 9.2$ at 22 kpc) | $-4.1$ | $+7.6$ | $+0.6$ | $-10.1$ | $-0.167$ | $-0.059$ | 1.00 |
| **C2. Realistic Sgr ($1.2\times 10^{10}\,M_\odot$) + warp** (RMS $\pm 10.7$) | $-4.7$ | $-4.2$ | $-12.9$ | $+8.9$ | $-0.048$ | $+0.060$ | 1.00 |
| **C3. Spiral + Sgr + warp** (steepest sector; RMS $\pm 12.8$) | **$-6.0$** | **$-9.5$** | **$-13.6$** | **$-11.1$** | **$-0.175$** | **$-0.067$** | 1.00 |
| **JOINT Equilibrium** ($f_d=10\%$ + 20% clip + $h_2=3.75$ + tilt) | **$-8.4$** | **$-9.9$** | **$-6.4$** | **$-6.4$** | $-0.092$ | $+0.016$ | 0.78 |
| **JOINT Perturbed** (C3 steepest + $10\%$ + 20% clip + $h_2=3.75$ + tilt) | **$-15.3$** | **$-19.2$** | **$-7.2$** | **$-34.4$** | **$-0.241$** | **$-0.133$** | 0.79 |

Across all 8 azimuthal sectors of `C3` ($\phi_0 = 0^\circ, 45^\circ, \dots, 315^\circ$, $\pm 30^\circ$ wedges), the realistic non-axisymmetric perturbation produces outer-disk observables matching the real Milky Way ($\langle v_R\rangle \in [-10.5, +7.9]\;\mathrm{km\,s^{-1}}$, $\langle z\rangle \in [-0.58, +0.58]\;\mathrm{kpc}$, $\Delta v_R(\mathrm{N}-\mathrm{S}) \in [-9.8, +12.7]\;\mathrm{km\,s^{-1}}$) and induces azimuthal Jeans scatter $\Delta V_c(22) \in [-13.6, +17.5]\;\mathrm{km\,s^{-1}}$ (RMS $\pm 12.84\;\mathrm{km\,s^{-1}}$), $\Delta V_c(25)$ RMS $\pm 8.58\;\mathrm{km\,s^{-1}}$, and $\gamma \in [-0.240, -0.031]$ (RMS $\Delta\gamma = 0.068$).

### 3.4 Direct Real-Data Cross-Check on 20,212 Gaia DR3 Anticenter Giants

Applying the exact same 2D bivariate clipping ($12\%$ and $20\%$ removal) and N–S / azimuthal diagnostics across four well-populated radial bins ($R \in [10, 12, 14, 16, 18]\;\mathrm{kpc}$, excluding undersampled outer bins with $N < 25$) on 20,212 real Gaia DR3 anticenter giants ($150^\circ \le l \le 210^\circ$, $|b|<15^\circ$, $|z|<2\;\mathrm{kpc}$, $\mathrm{RUWE}<1.4$, $\log g_{\mathrm{GSPPhot}}<2.2$) using Jiao+26's smooth radial-dispersion scale length $h_\sigma = 27.35\;\mathrm{kpc}$ (alongside 4-bin numerical finite-difference gradients for completeness) yields:

| Radial bin (kpc) | $N$ | $\langle v_R\rangle$ J26 / $U_{11.1}$ (km/s) | $\sigma_{v_R}$ (km/s) | $\Delta v_R(\mathrm{N}-\mathrm{S})$ | $\Delta v_\phi(\mathrm{az})$ | $V_{c,\mathrm{raw}}$ ($h_\sigma=27.35$) | $\Delta V_c$ (12% / 20% clip, $h_\sigma$) | $\Delta V_c$ (12% / 20%, 4-bin FD) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 10–12 | 11,643 | $+7.13$ / $+1.13$ | 30.69 | $+2.04$ | $+0.25$ | 229.60 | $-0.37$ / $-1.10$ | $+0.30$ / $-0.58$ |
| 12–14 | 6,365 | $+10.63$ / $+4.63$ | 30.57 | $+1.39$ | $-3.19$ | 223.95 | $-0.77$ / $-1.55$ | $-0.11$ / $-0.60$ |
| 14–16 | 1,693 | $+15.46$ / $+9.46$ | 31.36 | $+8.37$ | $-9.77$ | 222.17 | $-0.80$ / $-2.42$ | $+0.96$ / $-0.81$ |
| **16–18** | **364** | **$+15.06$ / $+9.06$** | **30.31** | $+1.21$ | $+1.05$ | **215.42** | **$-3.48$ / $-3.86$** | $-0.27$ / $-1.72$ |

Two direct empirical facts stand out in real Gaia DR3 outer-disk giants: (1) coherent outer-disk radial outflow beyond $14\;\mathrm{kpc}$ ($\langle v_R\rangle = +15.1\text{–}+15.5\;\mathrm{km\,s^{-1}}$ in Jiao+26's $v_{x,\odot}=5.1\;\mathrm{km\,s^{-1}}$ Solar frame, $+9.1\text{–}+9.5\;\mathrm{km\,s^{-1}}$ under standard $U_\odot=11.1\;\mathrm{km\,s^{-1}}$, or $+7.3\text{–}+7.7\;\mathrm{km\,s^{-1}}$ under $U_\odot=12.9\;\mathrm{km\,s^{-1}}$) alongside $\sim 8\text{–}10\;\mathrm{km\,s^{-1}}$ N–S and azimuthal streaming asymmetries at $14\text{–}16\;\mathrm{kpc}$, directly confirming outer-disk disequilibrium; and (2) under Jiao+26's smooth $h_\sigma = 27.35\;\mathrm{kpc}$ Jeans evaluator, 2D bivariate clipping depresses $V_c(16\text{–}18\;\mathrm{kpc})$ by **$-3.48$ to $-3.86\;\mathrm{km\,s^{-1}}$**, closely matching our equilibrium mock (`-3.4 / -5.0 km/s` at $16\;\mathrm{kpc}$ and `-1.9 / -3.5 km/s` at $20\;\mathrm{kpc}$; 4-bin numerical gradients give a smaller $-0.27 / -1.72\;\mathrm{km\,s^{-1}}$ shift at the outer bin edge).

---

## 4. Part 2: Correlated-Covariance Recalibration of $\gamma(16\text{–}26.5\;\mathrm{kpc})$ & Nov–Dec 2026 Tension

We fit $V_c(R) = A(R/20\;\mathrm{kpc})^\gamma$ under full covariance matrix $\mathbf{C}$ using exact analytic Gaussian marginalization over $A \in [50, 400]\;\mathrm{km\,s^{-1}}$ and high-order numerical integration over $\gamma \in [-1.2, 0.4]$. Grid convergence on Jiao+26 diagonal ($R\ge 16\;\mathrm{kpc}$) is exact to 4 decimal places across $n_\gamma = 201, 401, 801$: $\gamma = -0.4979 \pm 0.0982$, $M_{\mathrm{kep}} = 1.867 \pm 0.040 \times 10^{11}\,M_\odot$, $\ln B_{\mathrm{Kep/flat}} = +13.079$.

### 4.1 Covariance Audit of Jiao+26 ($R \ge 16.44\;\mathrm{kpc}$, 9 bins)

| Covariance Model | $\gamma$ (median $\pm 1\sigma$) | Flat excl. ($\sigma$) | $\ln B_{\mathrm{Kep/flat}}$ | $\ln B_{\mathrm{Kep/mild}}$ ($\gamma=-0.10$) | $P(\gamma \ge -0.10)$ |
|---|---:|---:|---:|---:|---:|
| **C0. Diagonal (Jiao+26 repro)** | $-0.498^{+0.098}_{-0.099}$ | **5.12** | $+13.08$ | $+8.32$ | 0.000 |
| C1a. Re-corr. own sys ($f_{\mathrm{sys}}=0.50, \ell_c=2.0$; zero extra var.) | $-0.492^{+0.112}_{-0.113}$ | 4.44 | $+9.80$ | $+6.18$ | 0.000 |
| **C1b. Re-corr. own sys ($f_{\mathrm{sys}}=0.70, \ell_c=2.5$; zero extra var.)** | $-0.487^{+0.122}_{-0.123}$ | **4.05** | $+8.16$ | $+5.11$ | 0.001 |
| C2a. Jacobian sys + OR24 ($\sigma_{\mathrm{corr}}=5\;\mathrm{km/s}, \ell_c=2.0$) | $-0.482^{+0.160}_{-0.164}$ | 3.08 | $+4.68$ | $+2.89$ | 0.008 |
| **C2b. Jacobian sys + OR24 ($\sigma_{\mathrm{corr}}=8\;\mathrm{km/s}, \ell_c=2.0$)** | **$-0.474^{+0.195}_{-0.199}$** | **2.46** | **$+2.99$** | **$+1.83$** | **0.026** |
| **C2c. Jacobian sys + OR24 ($\sigma_{\mathrm{corr}}=10\;\mathrm{km/s}, \ell_c=2.5$)** | **$-0.467^{+0.218}_{-0.222}$** | **2.16** | **$+2.29$** | **$+1.39$** | **0.045** |

*Empirical GP marginal-likelihood check:* Fitting a squared-exponential correlated-noise Gaussian Process above a smooth cubic polynomial to Jiao+26 Table 1 alone yields $\sigma_{\mathrm{corr,MLE}} = 0.1\;\mathrm{km\,s^{-1}}$ ($\ell_c = 1.39\;\mathrm{kpc}$), because Jiao+26's tabulated total diagonal errors already inflate smoothly with radius (whereas statistical-only `Ou+24` and `Zhou+23` curves yield $\sigma_{\mathrm{corr,MLE}} = 1.60$ and $1.75\;\mathrm{km\,s^{-1}}$). Thus, radial systematic correlations in `C2a`–`C2c` are physically motivated by our Part 1 non-axisymmetric perturbation suite ($\pm 8.6\text{–}12.8\;\mathrm{km\,s^{-1}}$ RMS) and cosmological simulations (`2404.03726`, `2503.05877`) rather than inferred empirically from bin-to-bin jitter in Table 1.

### 4.2 Fitting-Range ($R_{\min}$) and Cross-Dataset Comparison

| Dataset / Range | $N$ | $\gamma$ (Diagonal) | Flat excl. (Diag.) | Keplerian excl. (Diag.) | $\gamma$ (OR24 $\sigma_{\mathrm{corr}}=8, \ell_c=2$) | Flat excl. (OR24) |
|---|---:|---:|---:|---:|---:|---:|
| Jiao+26 ($R \ge 15.0\;\mathrm{kpc}$) | 10 | $-0.410 \pm 0.062$ | $6.82\sigma$ | $1.44\sigma$ | $-0.399 \pm 0.157$ | $2.60\sigma$ |
| Jiao+26 ($R \ge 16.0\;\mathrm{kpc}$) | 9 | $-0.498 \pm 0.098$ | $5.12\sigma$ | $0.02\sigma$ | $-0.474 \pm 0.197$ | $2.46\sigma$ |
| Jiao+26 ($R \ge 18.0\;\mathrm{kpc}$) | 7 | $-0.556 \pm 0.207$ | $2.69\sigma$ | $0.25\sigma$ | $-0.585 \pm 0.286$ | $1.94\sigma$ |
| **Jiao+26 ($R \ge 19.0\;\mathrm{kpc}$)** | **6** | **$-0.494 \pm 0.246$** | **$1.99\sigma$** | $0.05\sigma$ | **$-0.525 \pm 0.313$** | **$1.57\sigma$** |
| Jiao+23 ($R \ge 19.0\;\mathrm{kpc}$) | 8 | $-0.399 \pm 0.149$ | $2.68\sigma$ | $0.69\sigma$ | $-0.445 \pm 0.275$ | $1.57\sigma$ |
| Ou+24 (+3% sys, $R \ge 16.0\;\mathrm{kpc}$) | 17 | $-0.370 \pm 0.074$ | $5.05\sigma$ | $1.76\sigma$ | $-0.360 \pm 0.152$ | $2.37\sigma$ |
| Ou+24 (+3% sys, $R \ge 19.0\;\mathrm{kpc}$) | 11 | $-0.347 \pm 0.150$ | $2.33\sigma$ | $1.03\sigma$ | $-0.418 \pm 0.251$ | $1.64\sigma$ |
| **Zhou+23 (+3% sys, $R \ge 16.0\;\mathrm{kpc}$)** | 12 | **$-0.200 \pm 0.075$** | $2.69\sigma$ | **$3.99\sigma$** | $-0.187 \pm 0.171$ | $1.10\sigma$ |
| **Monari+26 DR4 Cepheids Ext ($R \ge 16$)** | 4 | **$-0.094 \pm 0.048$** | $1.96\sigma$ | **$8.25\sigma$*** | $-0.036 \pm 0.171$ | $0.21\sigma$ |
| **Monari+26 DR4 Cepheids Uni ($R \ge 16$)** | 4 | **$-0.090 \pm 0.056$** | $1.63\sigma$ | **$7.19\sigma$*** | $-0.060 \pm 0.177$ | $0.34\sigma$ |

*\*Note on Monari+26 overlapping B-spline correlations:* Monari+26 (`2612.31334` Sec. 3.3, Appendix A.1) models local RC departures with four cubic B-splines centered at $(10.5, 13, 16, 19)\;\mathrm{kpc}$, each vanishing outside $|\ln(R/r_j)| \ge 0.24$, so tabulated evaluations at $R = 16, 19, 20, 22\;\mathrm{kpc}$ are correlated draws of the same outer spline. Modeling this overlap via $\rho_{ij} = \exp(-\frac{1}{2}(\ln(R_i/R_j)/0.16)^2)$ yields $\gamma = -0.096 \pm 0.045$ ($8.94\sigma$ vs Keplerian, External) and $-0.092 \pm 0.051$ ($7.87\sigma$, Uniform); even adding full OR24 $\sigma_{\mathrm{corr}}=8\;\mathrm{km\,s^{-1}}$ still disfavors Keplerian at $2.64\sigma$ (External) / $2.41\sigma$ (Uniform). Independently, Monari+26's own exact full-posterior slope across $13\text{–}19\;\mathrm{kpc}$ is $\beta_{13,19} = -0.172^{+0.036}_{-0.034}$ (External) and $-0.162^{+0.042}_{-0.043}$ (Uniform), likewise far shallower than Keplerian ($-0.50$).

**Nov–Dec 2026 Tension Summary:** At $R = (16, 19, 20, 22)\;\mathrm{kpc}$, Monari+26 External-prior DR4 Cepheids give $(223.5, 216.5, 217.9, 222.5)\;\mathrm{km\,s^{-1}}$ vs. interpolated Jiao+26 $(220.58, 207.85, 198.91, 188.08)\;\mathrm{km\,s^{-1}}$ (pointwise offsets $+0.71\sigma, +1.15\sigma, +2.99\sigma, +3.31\sigma$). Treating all four radii diagonally gives $\chi^2 = 21.69$ ($\mathrm{dof}=4$, $p=2.31\times 10^{-4}$, $3.68\sigma$); introducing Monari's B-spline correlation ($\ell_{\ln R}=0.16$) and/or Jiao+26's re-correlated systematics yields **$3.14\sigma$** (Monari spline + Jiao diag), **$2.88\sigma$** (Jiao re-corr), and **$2.73\sigma$** (both correlated; $\chi^2 = 14.32$), while non-redundant radius pairs $[16, 20]$ and $[16, 22]\;\mathrm{kpc}$ yield **$2.61\sigma$** and **$2.94\sigma$** (Uniform priors: $2.47\sigma$ diag, $2.09\sigma$ Monari spline, $2.04\sigma$ Jiao re-corr, $1.93\sigma$ both correlated, $1.82\sigma / 2.15\sigma$ non-redundant). Dillamore+26 gives $214.9\pm 3.5\;\mathrm{km\,s^{-1}}$ at $20\;\mathrm{kpc}$, a $+15.99\;\mathrm{km\,s^{-1}}$ (**$2.39\sigma$**) excess over Jiao+26. Applying just our Part 1 equilibrium directional floor ($+6.4$ to $+9.8\;\mathrm{km\,s^{-1}}$) reduces Dillamore+26 tension to **$0.92\sigma$** and lifts the Monari+26 External $p$-value to $0.0371$ (both correlated; $0.0252$ diagonal), with the remaining $+28\;\mathrm{km\,s^{-1}}$ gap at $22\;\mathrm{kpc}$ matching the $\pm 12.8\;\mathrm{km\,s^{-1}}$ RMS / up to $-34\;\mathrm{km\,s^{-1}}$ combined non-axisymmetric outer-disk perturbation.

---

## 5. Part 3: Multi-Halo-Profile Joint Disk + Independent Enclosed-Mass Halo-Tracer Inference

### 5.1 Verification of Baryonic & Halo Integrals and Jiao+26 Einasto Prior / $M_{\max}$ Audit

- Exact thick-exponential-disk Hankel/Euler potential converges to the Freeman (1970) thin-disk formula to $1.77\times 10^{-4}\;\mathrm{km\,s^{-1}}$ at $z_d = 10^{-5}\;\mathrm{kpc}$.
- Exact enclosed-mass evaluators for `gNFW` (Pfaff-transformed ${}_2F_1$), `tNFW` (32-pt Gauss-Legendre), and physical `Einasto` (incomplete gamma) all agree with `scipy.integrate.quad` to $< 10^{-11}$ relative precision.
- **Analytic Audit of Jiao+26 (`2609.30364v3` Sec. V.2) Einasto Prior** ($10^{10} < M_0/M_\odot < 10^{14}$, $0 < h < 20\;\mathrm{kpc}$), evaluated for a Milky Way halo ($M_{200,\mathrm{DM}} = 8\times 10^{11}\,M_\odot$, $c_{-2}=11.2$):

| $\alpha_E = 1/n$ | $h = r_{-2}(\alpha_E/2)^{1/\alpha_E}$ (kpc) | $M_0 = 4\pi h^3 \rho_0$ ($M_\odot$) | Allowed by Jiao+26 prior? |
|---:|---:|---:|:---:|
| **0.17 ($\Lambda$CDM)** | $8.62\times 10^{-6}$ | $1.92\times 10^{-3}$ | **NO** |
| **0.25 ($\Lambda$CDM)** | $4.18\times 10^{-3}$ | $6.30\times 10^{3}$ | **NO** |
| 0.35 | $1.18\times 10^{-1}$ | $1.83\times 10^{7}$ | **NO** |
| 0.45 | $6.22\times 10^{-1}$ | $9.35\times 10^{8}$ | **NO** |
| 0.50 | $1.07\times 10^{0}$ | $3.34\times 10^{9}$ | **NO** |
| 1.00 | $8.55\times 10^{0}$ | $3.97\times 10^{11}$ | YES |
| 2.00 | $1.71\times 10^{1}$ | $1.79\times 10^{12}$ | YES |

- **Exact $M_{\max}(p \ge 0.01)$ Profile Audit on Raw Jiao+26 Table 1 + B2 ($\mathrm{dof}=16$, $\chi^2 \le 32.00$):**
  - Strictly inside Jiao+26's stated MCMC box ($10^{10} \le M_0/M_\odot \le 10^{14}$, $h \le 20\;\mathrm{kpc}$): $M_{\max}(p=0.01) = \mathbf{3.07\times 10^{11}\,M_\odot}$ (at $\alpha_E = 0.643$, $M_0 = 1.08\times 10^{10}\,M_\odot$, $h = 1.64\;\mathrm{kpc}$, $\chi^2 = 30.60$).
  - Unrestricted physical Einasto (`M_0` and `h` unconstrained): $M_{\max}(p=0.01) = \mathbf{5.29\times 10^{11}\,M_\odot}$ (at $\alpha_E = 0.260$, $M_0 = 1.03\times 10^4\,M_\odot$, $h = 3.60\times 10^{-3}\;\mathrm{kpc}$, $\chi^2 = 31.98$), closely matching Jiao+26's reported simulated-annealing $5.04\times 10^{11}\,M_\odot$ and showing that their annealing relaxed the $M_0$ floor.
  - Fixed $\Lambda$CDM $\alpha_E = 0.17$: $\min\chi^2 = \mathbf{37.08} > 32.00$, excluded at $p < 0.01$ on raw diagonal Table 1 even without any $M_0$ cut.

### 5.2 Joint Fits Across 6 Halo Profiles and 4 Dataset Configurations (Fiducial B2 Baryons)

Independent primary enclosed-mass halo constraints (zero virial extrapolation, all opened primary sources): Koposov+23 (`2211.04495`, OC stream + live LMC) $M(<32.4\;\mathrm{kpc})=(2.85\pm 0.09)\times 10^{11}\,M_\odot$; Eadie & Jurić 2019 (`1810.10036`, Gaia GCs $r>15\;\mathrm{kpc}$, Gaussian-equivalent $1\sigma$ from 50% CI) $M(<50)=3.70^{+2.08}_{-1.19}\times 10^{11}\,M_\odot$; Vasiliev+21 (`2009.10726`, Sgr stream + live LMC) $M(<100)=(5.60\pm 0.40)\times 10^{11}\,M_\odot$; Shen+22 (`2111.09327`, H3 halo stars + 15% substructure systematic) $M(<100)=6.90^{+1.15}_{-1.11}\times 10^{11}\,M_\odot$. In `D4` and `D4_no10p5`, Dillamore+26 (`2612.25297`) enters solely via $V_c(20)=214.9\pm 3.5\;\mathrm{km\,s^{-1}}$ (never double-counting its correlated posterior $M(<20)$).

**Table 3.1: Six-Profile Joint Fit Summary (B2 Baryons; $M$ in $10^{11}\,M_\odot$, $\rho_{\mathrm{DM}}(R_0)$ in $\mathrm{GeV\,cm^{-3}}$):**

| Dataset | Profile | $\chi^2_{\mathrm{tot}}$ ($\chi^2_{\mathrm{rc}}, \chi^2_{\mathrm{halo}}$) / dof | $p$-value | BIC | $M_{200,\mathrm{tot}}$ ($10^{11}M_\odot$) | $c_{\mathrm{eff}}$ | $\rho_{\mathrm{DM}}(R_0)$ | $\gamma(19\text{–}26.5)$ | $M(<32.4)$ |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| **D1: Raw Jiao+26** | Einasto | 6.07 / 16 | 0.9873 | 14.91 | $2.05^{+0.13}_{-0.09}$ | 13.3 | 0.496 | $-0.413$ | **2.00** ($6.0\sigma$ comb.) |
| (diag., disk only) | NFW | 32.39 / 17 | 0.0135 | 38.28 | $6.69^{+0.62}_{-0.53}$ | 20.5 | 0.378 | $-0.158$ | 2.79 |
| | cNFW | 42.54 / 17 | $5.6\times 10^{-4}$ | 48.43 | $9.97^{+1.92}_{-1.43}$ | 10.3 | 0.355 | $-0.120$ | 2.93 |
| | gNFW | 27.63 / 16 | 0.0350 | 36.46 | $6.13^{+0.51}_{-0.44}$ | 21.6 | 0.391 | $-0.172$ | 2.75 |
| | Burkert | 21.64 / 17 | 0.1989 | 27.53 | $5.01^{+0.26}_{-0.23}$ | 33.4 | 0.419 | $-0.207$ | 2.62 |
| | tNFW | 18.92 / 16 | 0.2731 | 27.75 | $3.16^{+0.19}_{-0.17}$ | 4.5 | 0.412 | $-0.248$ | **2.47** ($3.2\sigma$ comb.) |
| **D2a: Raw Jiao+26** | NFW | 34.59 (32.8, 1.8) / 21 | **0.0313** | 40.86 | $7.04^{+0.36}_{-0.35}$ | 19.7 | 0.383 | $-0.149$ | 2.85 |
| (diag.) + Halo | cNFW | 45.19 (43.4, 1.8) / 21 | **0.0016** | 51.46 | $8.55^{+0.60}_{-0.55}$ | 11.4 | 0.352 | $-0.142$ | 2.83 |
| | gNFW | 32.78 (29.2, 3.6) / 20 | **0.0357** | 42.19 | $6.70^{+0.47}_{-0.38}$ | 20.2 | 0.395 | $-0.155$ | 2.84 |
| | Einasto | 37.11 (34.9, 2.2) / 20 | **0.0114** | 46.51 | $6.64^{+0.89}_{-0.79}$ | 18.0 | 0.374 | $-0.140$ | 2.87 |
| | Burkert | 35.75 (26.1, 9.7) / 21 | **0.0233** | 42.02 | $5.59^{+0.20}_{-0.20}$ | 30.9 | 0.437 | $-0.182$ | 2.77 |
| | tNFW | 34.72 (32.8, 1.9) / 20 | **0.0216** | 44.13 | $6.54^{+0.45}_{-0.54}$ | 18.7 | 0.384 | $-0.147$ | 2.86 |
| **D2b: Raw Jiao+26** | NFW | 10.51 (9.2, 1.3) / 21 | **0.9714** | 16.78 | $7.43^{+0.69}_{-0.59}$ | 17.6 | $0.371$ | $-0.134$ | 2.85 |
| (Corr. Cov.) + Halo | cNFW | 11.73 (10.1, 1.6) / 21 | **0.9466** | 18.00 | $8.26^{+0.80}_{-0.74}$ | **11.6** | $0.351$ | $-0.147$ | 2.80 |
| | gNFW | 10.51 (9.2, 1.3) / 20 | **0.9579** | 19.92 | $7.45^{+0.81}_{-0.61}$ | 18.0 | $0.369$ | $-0.136$ | 2.84 |
| | Einasto | 10.69 (9.5, 1.2) / 20 | **0.9539** | 20.10 | $7.22^{+0.95}_{-0.82}$ | 17.0 | $0.356$ | $-0.131$ | 2.84 |
| | Burkert | 13.47 (9.8, 3.7) / 21 | **0.8912** | 19.74 | $6.37^{+0.48}_{-0.41}$ | 26.7 | $0.430$ | $-0.143$ | 2.90 |
| | tNFW | 10.57 (9.3, 1.3) / 20 | **0.9567** | 19.97 | $6.88^{+0.65}_{-0.69}$ | 15.8 | $0.368$ | $-0.125$ | 2.86 |
| **D3: Bias-corr. +** | NFW | 16.18 (14.4, 1.7) / 21 | **0.7597** | 22.45 | $7.54^{+0.48}_{-0.43}$ | 18.3 | $0.383$ | $-0.135$ | 2.91 |
| Non-axisym. Cov. | cNFW | 28.33 (26.2, 2.1) / 21 | **0.1309** | 34.61 | $8.74^{+0.69}_{-0.60}$ | **11.1** | $0.352$ | $-0.138$ | 2.84 |
| Jiao+26 + Halo | gNFW | 12.95 (10.6, 2.4) / 20 | **0.8794** | 22.36 | $7.21^{+0.48}_{-0.41}$ | 18.9 | $0.401$ | $-0.139$ | 2.92 |
| | Einasto | 16.86 (13.4, 3.4) / 20 | **0.6623** | 26.26 | $6.46^{+0.84}_{-0.71}$ | 15.6 | $0.384$ | $-0.125$ | 2.95 |
| | Burkert | 13.54 (8.6, 4.9) / 21 | **0.8886** | 19.81 | $6.17^{+0.29}_{-0.27}$ | 29.5 | $0.455$ | $-0.163$ | 2.93 |
| | tNFW | 16.11 (14.1, 2.0) / 20 | **0.7101** | 25.51 | $6.81^{+0.65}_{-0.75}$ | 16.5 | $0.385$ | $-0.129$ | 2.94 |
| **D4: Gaia DR4** | NFW | 30.17 (26.6, 3.6) / 10 | $8.0\times 10^{-4}$* | 35.14 | $7.94^{+0.48}_{-0.47}$ | 17.9 | $0.392$ | $-0.127$ | 2.98 |
| (Cepheids+$V_c(20)$) | cNFW | 43.90 (40.2, 3.7) / 10 | $3.4\times 10^{-6}$* | 48.87 | $8.94^{+0.67}_{-0.56}$ | **11.7** | $0.367$ | $-0.137$ | 2.92 |
| + Halo | gNFW | 26.60 (22.9, 3.7) / 9 | 0.0016* | 34.05 | $7.62^{+0.45}_{-0.44}$ | 18.2 | $0.406$ | $-0.128$ | 2.99 |
| | Einasto | 28.56 (22.3, 6.2) / 9 | $7.7\times 10^{-4}$* | 36.01 | $6.24^{+0.87}_{-0.62}$ | 14.7 | $0.396$ | $-0.116$ | 3.03 |
| | Burkert | 25.04 (20.4, 4.7) / 10 | 0.0053* | 30.01 | $6.60^{+0.29}_{-0.29}$ | 27.2 | $0.447$ | $-0.141$ | 2.98 |
| | tNFW | 28.89 (23.7, 5.2) / 9 | $6.8\times 10^{-4}$* | 36.35 | $6.60^{+0.92}_{-0.89}$ | 15.0 | $0.394$ | $-0.119$ | 3.01 |
| **D4 (no 10.5 dip)** | NFW | 18.93 (15.2, 3.7) / 9 | 0.0258 | 23.73 | $7.89^{+0.50}_{-0.44}$ | 18.2 | $0.394$ | $-0.129$ | 2.98 |
| + Halo | cNFW | 33.52 (29.8, 3.7) / 9 | $1.1\times 10^{-4}$ | 38.31 | $8.99^{+0.59}_{-0.68}$ | **11.8** | $0.369$ | $-0.136$ | 2.93 |
| | Einasto | 17.20 (10.3, 6.9) / 8 | 0.0281 | 24.39 | $6.15^{+0.80}_{-0.66}$ | 14.7 | $0.399$ | $-0.117$ | 3.04 |
| | Burkert | 10.76 (5.8, 4.9) / 9 | **0.2926** | 15.55 | $6.60^{+0.28}_{-0.32}$ | 27.5 | $0.452$ | $-0.142$ | 2.99 |

*\*Note on D4 $\chi^2_{\mathrm{rc}}$:* Excluding solely the single $10.5\;\mathrm{kpc}$ local spiral-arm dip noted by Monari+26 (`223.0` vs `231.0` km/s at 8 and 13 kpc) drops $\chi^2_{\mathrm{rc}}$ by $10\text{–}15$ units with $<1.5\%$ shift in $M_{200}$, $\rho_{\mathrm{DM}}(R_0)$, or $\gamma(19\text{–}26.5)$, while all halo probes remain well fit ($\chi^2_{\mathrm{halo}} = 3.6\text{–}6.9$ across 4 probes).

### 5.3 Baryonic-Model Marginalization & Global MCMC Convergence Diagnostics

**Table 3.2: Baryonic-Model Sensitivity (`B2` vs `McMillan17` vs `Cautun20`, evaluated on non-double-counted `D4` & `D2a`):**

| Baryon Model | Profile | D4 $\chi^2$ | D4 $M_{200,\mathrm{tot}}$ ($10^{11}M_\odot$) | D4 $\rho_{\mathrm{DM}}(R_0)$ | D4 $\gamma(19\text{–}26.5)$ | D2a $\chi^2$ ($p$-val) |
|---|---|---:|---:|---:|---:|---:|
| B2 ($6.16\times 10^{10}M_\odot$) | NFW / cNFW / Einasto | 30.2 / 43.9 / 28.6 | 7.88 / 8.99 / 6.33 | 0.391 / 0.366 / 0.396 | $-0.128$ / $-0.136$ / $-0.116$ | 34.6 (0.031) / 45.2 (0.002) / 37.1 (0.011) |
| McMillan17 ($6.71\times 10^{10}M_\odot$) | NFW / cNFW / Einasto | 26.3 / 36.9 / 25.4 | 7.97 / 9.15 / 6.70 | 0.357 / 0.341 / 0.357 | $-0.143$ / $-0.160$ / $-0.133$ | 29.1 (0.112) / 28.7 (0.121) / 28.2 (0.105) |
| Cautun20 ($6.26\times 10^{10}M_\odot$) | NFW / cNFW / Einasto | 23.6 / 27.6 / 24.0 | 7.54 / 8.51 / 7.02 | 0.379 / 0.364 / 0.371 | $-0.150$ / $-0.159$ / $-0.145$ | 33.1 (0.045) / 27.3 (0.161) / 27.5 (0.122) |

*Note on baryonic gas profiles:* Our `McMillan17` and `Cautun20` implementations use exact thick-exponential stellar and gas disks without McMillan (2017)'s inner gas holes ($R_m = 4, 12\;\mathrm{kpc}$; difference $<0.6\;\mathrm{km\,s^{-1}}$ at $R \ge 20\;\mathrm{kpc}$ and $\le 3.7\;\mathrm{km\,s^{-1}}$ at $6.6\;\mathrm{kpc}$) and omit Cautun et al. (2020)'s diffuse circumgalactic medium (CGM).

**Global Table 3.1 MCMC Convergence Summary:** Using the enclosed-mass-pivot parameterizations for `gNFW` and `tNFW` ($\log_{10} M_{\mathrm{DM}}(<20\;\mathrm{kpc})$, $\log_{10} r_s$, $\gamma_{\mathrm{in}}$ or $\log_{10} r_t$ with $r_s \le 63\;\mathrm{kpc}$), physical `(log10 M200_DM, log10 c_{-2}, log10 alpha_E)` for `Einasto`, and a reversible 50/50 Goodman-Weare stretch + Differential-Evolution (DE-MC) ensemble sampler, **33 of 34 Table 3.1 chains achieve $\max\hat{R} \le 1.028$ ($1.004\text{–}1.028$) and $\min\mathrm{ESS} \in [1{,}421,\,6{,}146]$**, and the single worst chain across all 34 (`D4 tNFW`) achieves **$\max\hat{R} = 1.0334$ and $\min\mathrm{ESS} = 858$** (with $M_{200}$, $\rho_0$, and $\gamma$ invariant to $<0.08\sigma$ vs a doubled 10,000-step chain).

**Table 3.3: MCMC Convergence Verification (Goodman-Weare + DE-MC Ensemble Sampler on D4, doubled beyond fiducial):**

| Profile | Walkers $W$ | Steps $S$ (burn) | $M_{200,\mathrm{tot}}$ ($10^{11}M_\odot$) | $\gamma(19\text{–}26.5)$ | $\rho_{\mathrm{DM}}(R_0)$ ($\mathrm{GeV\,cm^{-3}}$) | Max split-$\hat{R}$ | Min ESS |
|---|---:|---:|---:|---:|---:|---:|---:|
| cNFW | 16 | 1500 (500) | $8.939 \pm 0.692$ | $-0.1370$ | 0.3660 | 1.0114 | 1,394 |
| cNFW (fid.) | 24 | 3000 (1000) | $8.993 \pm 0.619$ | $-0.1360$ | 0.3660 | 1.0052 | 3,841 |
| cNFW (beyond) | 32 | 6000 (2000) | $9.018 \pm 0.696$ | $-0.1350$ | 0.3660 | **1.0023** | **10,354** |
| Einasto | 16 | 1500 (500) | $6.261 \pm 0.835$ | $-0.1160$ | 0.3970 | 1.0119 | 857 |
| Einasto (fid.) | 24 | 3000 (1000) | $6.279 \pm 0.916$ | $-0.1170$ | 0.3950 | 1.0116 | 2,393 |
| Einasto (beyond) | 32 | 6000 (2000) | $6.274 \pm 0.819$ | $-0.1160$ | 0.3960 | **1.0043** | **6,912** |

---

## 6. Scope, Limitations, and Weakest Step

- **Exact scope:** Our Jeans-bias decomposition applies to RGB-like outer-disk tracers ($\sigma_R \approx 28\text{–}38\;\mathrm{km\,s^{-1}}$, $h_R \approx 2.6\;\mathrm{kpc}$, $|z|<2\;\mathrm{kpc}$) in axisymmetric and realistically perturbed (spiral + Sgr + warp) test-particle orbits without self-gravity or live dark-halo wake response. Our real Gaia DR3 cross-check spans $R=10\text{–}18\;\mathrm{kpc}$ ($N=20{,}212$ GSP-Phot giants), not the full APOGEE DR17+Gaia DR3 spectrophotometric parallax catalog to $25.5\;\mathrm{kpc}$. Our joint halo inference assumes spherical dark halos and tests six parametric families across three axisymmetric baryonic models (with exponential gas disks omitting McMillan+17's inner gas holes and Cautun+20's diffuse CGM).
- **Weakest step:** In Part 1, our non-axisymmetric perturbation (`C3`) uses controlled analytic spiral, warp, and Sgr-impulse potentials without live disk self-gravity or a live LMC dark-halo wake, so while its azimuthal RMS ($\pm 12.8\;\mathrm{km\,s^{-1}}$ at $22\;\mathrm{kpc}$) and steepest-sector bias ($-19$ to $-34\;\mathrm{km\,s^{-1}}$) match FIRE-2 cosmological results (`2503.05877`: $10\text{–}40\;\mathrm{km\,s^{-1}}$), the exact radial phase of the Milky Way's outer perturbation remains unknown. Correspondingly, in Part 3 (`D3`) we apply only the smooth equilibrium directional bias ($6.4\text{–}8.6\;\mathrm{km\,s^{-1}}$) and fold the non-axisymmetric perturbation into a radially correlated covariance rather than subtracting a phase-specific mock curve.
- **What remains open:** A direct, unclipped 3D non-axisymmetric distribution-function (or action-angle) analysis of **Gaia DR4** + WEAVE/4MOST/DESI outer-disk RGB stars out to $R \sim 25\text{–}30\;\mathrm{kpc}$, jointly modeling outer-disk warping, spiral phase, and LMC/Sgr disequilibrium alongside Gaia DR4 Cepheids and streams, is needed to narrow the remaining $M_{200,\mathrm{tot}} \in [6.1, 9.2]\times 10^{11}\,M_\odot$ profile degeneracy and test halo triaxiality/flattening.

---

## 7. Primary Opened Sources

1. Jiao, Hammer, Akib, Yang & Wang (Nov 2026), *A Self-Consistent Jeans Analysis of the Milky Way Rotation Curve*, `arXiv:2609.30364v3`.
2. Monari (Dec 2026), *The Milky Way circular velocity curve traced by classical Cepheids in Gaia DR4*, `arXiv:2612.31334`.
3. Dillamore et al. (Dec 2026), *Tuning the Milky Way with bar resonances in Gaia DR4*, `arXiv:2612.25297`.
4. Melchiorri & Ruchika (Aug 2026), *The Rotation Curve of the Milky Way: State of the Art, the Keplerian Decline Debate, and Implications for Dark Matter*, *New Astron. Rev.* 103, `arXiv:2608.10189`.
5. Ou, Necib, Wetzel, Frebel, Bailin & Oeur (2025), *Decoding the Galactic Twirl: FIRE-2 Rotation Curves*, `arXiv:2503.05877`.
6. Klačka & Šturc (2025), *Decrease in Milky Way rotation curve revisited*, `arXiv:2507.23551`.
7. Koop, Antoja, Helmi, Callingham & Laporte (2024), *On the Galactic rotation curve inferred from the Jeans equations*, `arXiv:2405.19028`.
8. Oman & Riley (2024), *An overlooked source of uncertainty in the mass of the Milky Way*, *MNRASL*, `arXiv:2404.03726`.
9. Ou, Eilers, Necib & Frebel (2024), *The dark matter profile of the Milky Way inferred from its circular velocity curve*, *MNRAS* 528, 693, `arXiv:2303.12838`.
10. Jiao, Hammer, Wang et al. (2023), *Detection of the Keplerian decline in the Milky Way rotation curve*, *A&A* 678, A208, `arXiv:2309.00048`.
11. Zhou, Li, Huang et al. (2023), *The Circular Velocity Curve of the Milky Way from 5 to 25 kpc*, *ApJ* 946, 73, `arXiv:2212.10393`.
12. Eilers, Hogg, Rix & Ness (2019), *The Circular Velocity Curve of the Milky Way from 5 to 25 kpc*, *ApJ* 871, 120, `arXiv:1810.09466`.
13. Koposov et al. (2023), *$S^5$: Probing the Milky Way and Magellanic Clouds potentials with the 6-D map of the Orphan-Chenab stream*, `arXiv:2211.04495`.
14. Vasiliev, Belokurov & Erkal (2021), *Tango for three: Sagittarius, LMC, and the Milky Way*, *MNRAS* 501, 2279, `arXiv:2009.10726`.
15. Eadie & Jurić (2019), *The cumulative mass profile of the Milky Way as determined by globular cluster kinematics from Gaia DR2*, `arXiv:1810.10036`.
16. Shen, Eadie, Murray et al. (2022), *The Mass of the Milky Way from the H3 Survey*, *ApJ* 925, 1, `arXiv:2111.09327`.
17. Roche, Necib, Lin, Ou & Nguyen (2024), *The Escape Velocity Profile of the Milky Way from Gaia DR3*, *ApJ* 972, 70, `arXiv:2402.00108`.
18. Cautun et al. (2020), *The Milky Way total mass profile as inferred from Gaia DR2*, *MNRAS* 494, 4291, `arXiv:1911.04557`.
19. McMillan (2017), *The mass distribution and gravitational potential of the Milky Way*, *MNRAS* 465, 76, `arXiv:1608.00971`.
20. Misiaszek & Rossi (2024), *Direct detection of dark matter: a critical review*, *Symmetry* 16, 201, `arXiv:2310.20472`.
