# Three-Scale Joint Dynamical and Orbital Analysis of Point Mass versus Extended Dark Mass in $\omega$ Centauri (PC-012766)

## Executive Summary

We resolve the acute $5\text{--}8\times$ discrepancy in the 2024–2026 literature regarding the central dark mass of $\omega$ Centauri—specifically between Bañares-Hernández et al. (2025, *A&A* 693, A104; `arXiv:2408.00939`, favoring an extended dark-remnant cluster of $2\text{--}3\times 10^5\,M_\odot$ with a $3\sigma$ point-mass limit $M_\bullet < 6\times 10^3\,M_\odot$) and Hénault-Brunet, Hayduk & Thompson (2026, `arXiv:2612.05975`, inferring $M_\bullet = 4.5^{+1.2}_{-0.7}\times 10^4\,M_\odot$ and $M_\bullet > 3.2\times 10^4\,M_\odot$ at 99% credibility from pure Keplerian fits to five fast-moving central stars)—by performing the **first self-consistent three-scale Bayesian inference** combining:
1. **Bulk stellar kinematics & photometry (`OCenKinematics`)**: LOS velocity dispersion (29 bins, $R=0.08\text{--}36\text{ pc}$), radial and tangential HST+Gaia proper-motion dispersions ($88+88$ bins down to $R=0.031\text{ pc}$), virial shape parameters (VSP1, VSP2), and $\alpha\beta\gamma$ photometry across three published centers (Anderson+2010, Noyola+2008, Noyola+2010), consistently rescaled from $d_0=5.2\text{ kpc}$ to the modern dynamical distance $d=5.429\text{ kpc}$ (Baumgardt & Vasiliev 2021 *Gaia* EDR3; adopted as $5.43\text{ kpc}$ in TRAPUM `arXiv:2603.21845` and `arXiv:2612.05975`) and cross-checked at $d=5.494\text{ kpc}$ (adopted in Häberle et al. 2024 `arXiv:2405.06015`);
2. **2026 TRAPUM millisecond pulsar timing (`arXiv:2603.21845`)**: all **8 phase-connected MSPs** (PSRs A–E, G, H, K; adding newly timed inner PSR H at $\theta=0.55'$, $R=0.87\text{ pc}$ with $a_{\rm obs}=+4.60\times 10^{-9}\text{ m s}^{-2}$) plus all **19 known MSP sky positions** (A–S), with exact 1D pre-convolved log-normal magnetic-field ($B_s$) and $N_l=1024$ `sinh`-mapped LOS-depth ($l$) marginalization;
3. **Fast-moving central stars (`arXiv:2405.06015`, `arXiv:2612.05975`)**: sky positions, proper motions, proper-motion accelerations, and MUSE LOS velocities (Stars E and F) for the 5 baseline stars (A, C, D, E, F) and full 7-star sample (A–G), modeled in the **full composite gravitational potential** $\Phi_{\rm tot}(r) = \Phi_\star(r) + \Phi_{\rm dark}(r) - G M_\bullet / r$ using self-consistent Eddington distribution functions $f_{\rm Edd}(\mathcal{E})$ (cored $\alpha\beta\gamma$ and Bahcall-Wolf $\gamma=1.5, 1.75$ cusps) with exact selected-state normalization $N_{\rm fast,field}$.

### Headline Quantitative Findings (Reproducible via One Command)

1. **Three-Scale Compactness Squeeze (No-Go Bound for Single-Component Dark Models)**:
   - **Pure extended dark cluster ($M_\bullet = 0$) fails if Star A is bound**: Across the continuous range of Plummer scale radii $r_{\rm dark} \in [0.005, 2.0]\text{ pc}$, multi-start optimization over all cluster, anisotropy, and pulsar parameters enforcing $v_{\rm esc}(0.007\text{ pc}; r_{\rm tid}=80\text{ pc}) \ge 113.0\text{ km s}^{-1}$ (minimum to bind Star A) incurs a global penalty **$2\Delta(-\ln\mathcal{L}) \ge +280.8$ ($16.8\sigma$)** against `OCenKinematics` + 8 TRAPUM MSPs (minimum at $r_{\rm dark}=0.07\text{ pc}, M_{\rm dark}=8.05\times 10^4\,M_\odot, M_\star=3.65\times 10^6\,M_\odot$; $+283.3$ relative to the $r_{\rm dark}=1.5\text{ pc}$ local refinement; climbing smoothly to $+301.9$ at $0.005\text{ pc}$ and $+246{,}209$ at $2.0\text{ pc}$). At the optimal extended fit ($M_{\rm dark}=2.65\times 10^5\,M_\odot, r_{\rm dark}=1.75\text{ pc}$), the central cluster escape velocity is only $67.3\text{ km s}^{-1}$ ($69.9\text{ km s}^{-1}$ for $r_{\rm tid}=\infty$), well below Star A ($113.0\text{ km s}^{-1}$) and Star C ($94.9\text{ km s}^{-1}$).
   - **Pure point-mass IMBH ($M_{\rm dark} = 0$, Model `M1`) fails catastrophically**: Stepping-Stone Bayesian evidence decisively rejects `M1` ($\ln Z = -139.03 \pm 0.17$, $M_\bullet = 7.76^{+0.25}_{-0.26}\times 10^4\,M_\odot$) relative to our composite models `M3`/`M3c` by **$\Delta\ln Z = +135.0\text{--}136.2 \pm 0.23$** ($>10^{58}:1$), fully consistent with the $r_{\rm dark}\to 0.005\text{ pc}$ compactness-squeeze asymptote ($2\Delta(-\ln\mathcal{L}) = +301.9$), because $0.5\text{--}4\text{ pc}$ kinematics and TRAPUM MSPs strictly demand an extended $\sim 2.7\text{--}3.0\times 10^5\,M_\odot$ dark-remnant component.
2. **Mathematical Origin of the $5\text{--}8\times$ Literature Clash & Composite Potential Shift**:
   - Hénault-Brunet et al. (2026) required each fast star to be bound to the **IMBH alone** ($E_{\rm Kep} = \frac{1}{2}v^2 - GM_\bullet/r < 0$), causing outer Star F ($r_{\rm proj}=2.41''$, $v_{2D}=67.4\text{ km s}^{-1}$) to force $M_\bullet > 3.2\times 10^4\,M_\odot$. In the true composite potential $\Phi_\star + \Phi_{\rm dark} - GM_\bullet/r$, Star F is already bound without any IMBH, and the **model-independent deterministic escape floor plunges by $3.76\times$**: from **$27{,}484\,M_\odot$** (pure Keplerian) to **$7{,}319\,M_\odot$** ($r_{\rm tid}=80\text{ pc}$; $7{,}099\,M_\odot$ at $150\text{ pc}$; $6{,}847\,M_\odot$ at $\infty$), controlled solely by Stars A and C.
   - Replacing pure Keplerian orbits with exact selection-conditioned Eddington DFs shifts the standalone 5-star 99% lower limit from $3.13\times 10^4\,M_\odot$ (pure-Keplerian benchmark) down to **$1.49\times 10^4\,M_\odot$** (cored $\alpha\beta\gamma$, median $2.79^{+0.99}_{-0.69}\times 10^4\,M_\odot$) and **$2.07\times 10^4\,M_\odot$** (Bahcall-Wolf $\gamma=1.5$, median $4.30^{+1.58}_{-1.16}\times 10^4\,M_\odot$).
   - Conversely, bulk stellar kinematics + 8 TRAPUM MSPs alone (`M0`) yield **$M_\bullet < 4{,}460\,M_\odot$ (99.7% CL)** at $d=5.429\text{ kpc}$ with $N_l=1024$ quadrature, and reject $M_\bullet = 4.5\times 10^4\,M_\odot$ monotonically across **every** center and dark-remnant profile at **$2\Delta(-\ln\mathcal{L}) = +67.1\text{ to }+79.4$ ($8.2\text{--}8.9\sigma$)**: $+71.5$ (Anderson+10 Plummer, $5.429\text{ kpc}$), $+67.1$ ($5.494\text{ kpc}$), $+79.4$ (Noyola+08), $+75.9$ (Noyola+10), $+71.9$ (Gaussian), and $+77.4$ (Dehnen-0.5). Exact Eddington DF velocity-clipping ($|v_{1D}|<60\text{ km s}^{-1}$) lowers $\sigma(0.031\text{ pc})$ by $2.62\text{--}6.18\text{ km s}^{-1}$ at $M_\bullet=4.5\times 10^4\,M_\odot$, **but** shifts $\sigma$ by only **$-0.19\text{ km s}^{-1}$ at $R=0.20\text{ pc}$** and **$-0.06\text{ km s}^{-1}$ at $R=0.40\text{ pc}$**—proving outlier clipping cannot rescue $4.5\times 10^4\,M_\odot$ where over half of the $\Delta\chi^2$ rejection originates.
3. **Full Three-Scale Joint Composite Posterior & Mass Decomposition**:
   - Including $\Phi_\star + \Phi_{\rm dark}$ in the fast-star likelihood improves the Stepping-Stone Bayesian evidence over the pure-Keplerian fast-star composite model `M4` ($\ln Z = -17.92 \pm 0.23$) by **$\Delta\ln Z = +15.08 \pm 0.27$** (`M3` BW1.5, $\ln Z = -2.84 \pm 0.15$) and **$\Delta\ln Z = +13.92 \pm 0.28$** (`M3c` cored, $\ln Z = -4.00 \pm 0.16$)—a Bayes factor $>10^6:1$, driven overwhelmingly by bulk kinematic relief ($\Delta\ln\mathcal{L}_J = +17.04$ for `M3` and $+18.29$ for `M3c` vs `M4`, outweighing the $-4.93$ / $-6.76$ phase-space normalization shift in $\ln\mathcal{L}_{\rm FS}$).
   - Across all composite variants, **$\sim 94\text{--}95\%$ of the central dark mass resides in the extended stellar-remnant cluster** and **$\sim 5\text{--}6\%$ in a lower-mass central IMBH**:
     - `M3` (BW $\gamma=1.5$, Anderson+10): $M_\bullet = 1.57^{+0.24}_{-0.21}\times 10^4\,M_\odot$ ($2\times$ refined: $1.61\times 10^4$), $M_{\rm dark} = 2.68^{+0.22}_{-0.24}\times 10^5\,M_\odot$, $r_{\rm dark} = 2.01^{+0.13}_{-0.14}\text{ pc}$;
     - `M3c` (Cored $\alpha\beta\gamma$, Anderson+10): $M_\bullet = 1.42^{+0.20}_{-0.18}\times 10^4\,M_\odot$, $M_{\rm dark} = 2.68^{+0.24}_{-0.25}\times 10^5\,M_\odot$, $r_{\rm dark} = 1.99^{+0.13}_{-0.14}\text{ pc}$;
     - `M3s` (BW $\gamma=1.5$ + hierarchical kinematic systematic error floor $\sigma_{\rm sys}=0.267^{+0.045}_{-0.046}\text{ km s}^{-1}$; $\ln Z = +9.56\pm 0.14$, $\Delta\ln Z=+12.40$ vs `M3`): $M_\bullet = 1.80^{+0.30}_{-0.25}\times 10^4\,M_\odot$, $M_{\rm dark} = 3.03^{+0.48}_{-0.40}\times 10^5\,M_\odot$, $r_{\rm dark} = 2.36^{+0.28}_{-0.24}\text{ pc}$;
     - `M3n10` (Noyola+10 center): $M_\bullet = 1.61^{+0.25}_{-0.20}\times 10^4\,M_\odot$, $M_{\rm dark} = 2.72^{+0.26}_{-0.24}\times 10^5\,M_\odot$, $r_{\rm dark} = 1.99^{+0.15}_{-0.13}\text{ pc}$.
   - **Residual tension**: Composite modeling cuts the bulk-kinematics vs fast-star tension from $8.2\text{--}8.9\sigma$ (at $4.5\times 10^4\,M_\odot$) down to a residual $\sim 3.5\text{--}4.9\sigma$ ($\Delta\chi^2_J \approx +24\text{--}26$ at $1.4\text{--}1.6\times 10^4\,M_\odot$, falling with $\sigma_{\rm sys}\approx 0.27\text{ km s}^{-1}$ or cuspier Dehnen-0.5 profiles where $2\Delta(-\ln\mathcal{L}) = +1.19$ at $10^4\,M_\odot$ and $+13.3$ at $2\times 10^4\,M_\odot$). Thus only two physical solutions survive: **(A)** a composite dark sector with $M_\bullet = (1.4\text{--}1.8)\times 10^4\,M_\odot$ and $M_{\rm dark} = (2.7\text{--}3.0)\times 10^5\,M_\odot$, or **(B)** an unbound transient-ejecta origin for at least Stars A and C ($M_\bullet < 4{,}460\,M_\odot$), which faces severe crossing-time ejection-rate tension.
4. **Falsifiable Next-Decade (2026–2036) Discriminants**:
   - **Astrometric accelerations**: Star D cleanly separates the composite solution ($|a_{2D}| = 6.5\,[1.3\text{--}11.5]\times 10^{-3}\text{ mas yr}^{-2}$) from HB26's $4.5\times 10^4\,M_\odot$ ($23.4\,[2.2\text{--}50.9]$) and $M_\bullet=0$ ($0.0002$); Star A ($19.0\,[12.3\text{--}22.4]$ vs $0.0001$) and Star C ($12.0\,[4.9\text{--}16.8]$ vs $0.0002$) decisively separate composite IMBH from $M_\bullet=0$, while Stars E/F scale down by $2.5\text{--}3.4\times$ relative to HB26.
   - **Inner MSP discovery zone**: Existing TRAPUM MSPs at $\theta \ge 0.55'$ (PSR H, $R=0.87\text{ pc}$) lie outside the IMBH dominance radius ($|a_{\rm LOS,max}| = 5.46\text{--}5.60\times 10^{-9}\text{ m s}^{-2}$ across all three models; ratio $0.98\times$). Any future MeerKAT+/SKA MSP discovered inside **$\theta < 0.25'$ ($R < 0.40\text{ pc}$)** breaks the degeneracy sharply: at $\theta = 0.10'$ ($0.16\text{ pc}$), $|a_{\rm LOS,max}| = 6.41$ ($M_\bullet=0$), **$34.54$** ($1.57\times 10^4\,M_\odot$, $5.4\times$), and **$97.22\times 10^{-9}\text{ m s}^{-2}$** ($4.5\times 10^4\,M_\odot$, $15.2\times$), while mean-field jerk $|\ddot{\nu}|$ jumps $66\times\text{--}187\times$ ($0.73 \to 48.3 \to 136.9\times 10^{-26}\text{ Hz s}^{-2}$). Moreover, smooth-potential jerk at PSR H ($\le 1.1\times 10^{-26}\text{ Hz s}^{-2}$) is $6.5\text{--}13\times$ below TRAPUM's tentative $3\sigma$ detection ($7.2\pm 2.4\times 10^{-26}\text{ Hz s}^{-2}$), attributing it to nearby stars or timing noise rather than the mean-field IMBH potential.

---

## 1. Datasets, Potential Formalism, and Reproduction Command

All code and bundled primary datasets are self-contained inside `submission/PC-012766/` with zero external network dependencies:
- [ocen_data.py](file://ocen_data.py): Exact physical constants (IAU 2015 $GM_\odot$, CODATA 2018) and loaders for:
  - `data/OCenKinematics/` (copied directly from `github.com/dadams42/OCenKinematics`, Bañares-Hernández et al. 2025): `Ocen_p0best.txt`, `Ocen_vel.txt` (29 LOS bins), `Ocen_velpropR.txt` (88 radial PM bins), `Ocen_velproptan.txt` (88 tangential PM bins), and `Ocen_vsps.txt` (VSP1, VSP2) for Anderson+2010, Noyola+2008, and Noyola+2010 centers, rescaled consistently from $d_0=5.2\text{ kpc}$ to $d$ ($R\propto d/d_0$, $\sigma_{\rm PM}\propto d/d_0$, $r_c\propto d/d_0$, $\text{VSP2}\propto (d/d_0)^2$; $\sigma_{\rm LOS}$ and $\text{VSP1}$ invariant). Our baseline adopts $d=5.429\text{ kpc}$ (Baumgardt & Vasiliev 2021 *Gaia* EDR3; adopted as $5.43\text{ kpc}$ in TRAPUM `2603.21845` and `2612.05975`) and cross-checks $d=5.494\text{ kpc}$ (adopted in Häberle et al. 2024 `2405.06015`).
  - 5 Dai+2023 MSPs (`arXiv:2408.00939` Table 1) and all 8 TRAPUM 2026 phase-connected MSPs (PSRs A, B, C, D, E, G, H, K; `arXiv:2603.21845` Tables A.1–A.2) plus all 19 MSP projected offsets (Table 1). Recomputed Shklovskii+Galactic-corrected $a_{\rm obs}$ match all 8 published TRAPUM values to $\le 0.004\times 10^{-9}\text{ m s}^{-2}$ at $d=5.494\text{ kpc}$ and $\le 0.008\times 10^{-9}\text{ m s}^{-2}$ at $d=5.429\text{ kpc}$ (both within $0.1\text{--}0.2\sigma$).
  - All 7 fast-moving stars A–G (`arXiv:2405.06015` Extended Data Table 1; `arXiv:2612.05975` Table A.1), with recomputed $v_{2D}$ at $d=5.43\text{ kpc}$ matching published speeds to $\le 0.1\text{ km s}^{-1}$.
- [jeans_and_pulsars.py](file://jeans_and_pulsars.py): 4th-order Gregory/cubic radial integrator for the spherical Jeans equations ($\sigma_{\rm LOS}, \sigma_{\rm PM,R}, \sigma_{\rm PM,t}$, VSP1, VSP2) with singularity-removed Gauss-Legendre projection ($r = R\cosh u$), supporting four dark-remnant profiles (Plummer, Hernquist, Gaussian, Dehnen $\gamma=1/2$), Numba-accelerated exact isotropic Eddington inversion $f_{\rm Edd}(\mathcal{E})$, and exact 1D pre-convolved log-normal+Gaussian `sinh`-mapped pulsar marginalization ($N_l=1024$ default).
- [faststar_engine.py](file://faststar_engine.py): Pure-Keplerian benchmark integrator (`arXiv:2612.05975`) and composite-potential 6D phase-space marginalization + deterministic escape-velocity floor engine.
- [run_all.py](file://run_all.py): Complete deterministic (`seed=2026`) end-to-end driver producing `results/benchmarks.json`, `results/squeeze_and_clipping.json`, `results/joint_inference.json`, `results/convergence_and_forecasts.json`, and 3 figures.

**Exact single-core reproduction command** (~29 min on 1 CPU core with $N_l=1024$ and 4-ensemble affine-invariant MCMC):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -u submission/PC-012766/run_all.py
```

### Composite Gravitational Potential and Likelihoods

The spherical total enclosed mass and gravitational potential are
$$M_{\rm enc}(r) = M_\star \tilde{M}_\star(r) + M_{\rm dark}(r; r_{\rm dark}) + M_\bullet, \qquad \Phi_{\rm tot}(r) = \Phi_\star(r) + \Phi_{\rm dark}(r) - \frac{G M_\bullet}{r},$$
where $\nu_\star(r) \propto (r/r_c)^{-\gamma}[1+(r/r_c)^\alpha]^{-(\beta-\gamma)/\alpha}$ is the `OCenKinematics` $\alpha\beta\gamma$ photometric profile ($\alpha=1.217, \beta=7.009, \gamma=1.6\times 10^{-4}$ for Anderson+10), $M_{\rm dark}(r)$ is a Plummer sphere $M_{\rm dark} r^3/(r^2+r_{\rm dark}^2)^{3/2}$ in the baseline model (plus Gaussian, Hernquist, and Dehnen-0.5 sensitivity tests), and velocity anisotropy follows $\beta(r) = \beta_0 + (\beta_\infty - \beta_0)/[1+(r_t/r)^\eta]$ with symmetrized $\tilde{\beta} = \beta/(2-\beta) \in [-0.8, 0.8]$.

For each timed MSP $i$, we marginalize over unknown surface magnetic field $\log_{10}(B_i/{\rm G})\sim\mathcal{N}(8.47, 0.33^2)$ ($a_{\rm int} = 7.96\times 10^{-10}(B_i/2\times 10^8\,{\rm G})^2(2\,{\rm ms}/P_i)^2\,\mathrm{m\,s}^{-2}$) and LOS position $l_i$ under the generalized King pulsar profile $n_p(r)\propto [1+(r/r_{0,p})^2]^{(\alpha_p-1)/2}$ by exact pre-convolution $p_{{\rm conv},i}(u) = \int_0^\infty p_{\rm LN}(a_{\rm int})\,\mathcal{N}(u-a_{\rm int};\delta a_i^2)\,da_{\rm int}$ followed by **$N_l=1024$-node** Gauss-Legendre integration in $u = \mathrm{arcsinh}(l_i/\sqrt{R_i^2+r_{0,p}^2}) \in [-4.5, 4.5]$ (eliminating the $0.16\text{--}0.32$/pulsar aliasing at $N_l=256$; $1024 \to 2048$ agrees to $|\Delta\ln\mathcal{L}|=0.028$ total across all 8 MSPs), combined with the exact projected-radius likelihood $P(R_j\mid \alpha_p, r_{0,p})$ over all 19 MSPs.

For the fast stars in $\Phi_{\rm tot}(r)$, we define relative potential $\Psi(r) = \Phi_{\rm tot}(r_{\rm tid}) - \Phi_{\rm tot}(r)$ and compute the exact isotropic Eddington distribution function
$$f_{\rm Edd}(\mathcal{E}) = \frac{1}{\sqrt{8}\pi^2}\frac{d}{d\mathcal{E}}\int_0^{\mathcal{E}}\frac{d\nu_{\rm eff}/d\Psi}{\sqrt{\mathcal{E}-\Psi}}\,d\Psi,$$
for both the cored $\alpha\beta\gamma$ tracer ($\nu_{\rm eff}=\nu_\star$) and a Bahcall-Wolf cusp smoothly joining inside $r_{\rm infl} = G M_\bullet/\sigma_0^2$ ($\nu_{\rm eff}\propto \nu_\star[1+(r_{\rm infl}/r)^2]^{\gamma_{\rm BW}/2}$, $\gamma_{\rm BW}=1.5$ or $1.75$). Conditioned on Häberle et al.'s selection ($R<90''\approx 2.37\text{ pc}$, $v_{2D}>62\text{ km s}^{-1}$), the exact normalized phase-space density of selected stars is $p(\mathbf{x},\mathbf{v}\mid \text{sel}) = f_{\rm Edd}(\mathcal{E}) / N_{\rm fast,field}$, where
$$N_{\rm fast,field} = 4\pi \int_0^{r_{\rm tid}} \nu_{\rm fast}(r)\,r\left[r - \sqrt{\max(0, r^2 - R_{\rm search}^2)}\right]\,dr, \qquad \nu_{\rm fast}(r) = 4\pi \int_0^{\Psi(r)-v_{\rm cut}^2/2} f_{\rm Edd}(\mathcal{E})\sqrt{2(\Psi(r)-\mathcal{E})-v_{\rm cut}^2}\,d\mathcal{E}.$$
Marginalizing each star over $(z_i, v_{z,i}, \mu_{\alpha^*,i}, \mu_{\delta,i})$ with the observed astrometric accelerations and MUSE LOS velocities (E, F) yields the exact composite fast-star likelihood, which is marginalized over the IMBH sky offset $(\Delta\alpha^*_0, \Delta\delta_0)\in[-3'',3'']^2$ and coupled self-consistently to the Jeans+MSP likelihood via the central cluster+remnant escape velocity $v_{\rm esc,cl}(0.007\text{ pc})$. Direct full evaluation at $M_\bullet=15{,}600\,M_\odot$ matches the smooth $(M_\bullet, v_{\rm esc,cl})$ interpolator to $|\Delta\ln\mathcal{L}| = 2.05\times 10^{-3}$.

---

## 2. Analytical Unit Tests & Benchmarks Against Published Literature

| Validation Test / Published Benchmark | Our Implementation (`results/benchmarks.json`) | Published Reference Target | Status |
|---|---|---|---|
| Plummer isotropic 3D $\sigma_r^2(r)$ ($r\in[0.01,100]$ pc) | Max rel. err $= 3.081\times 10^{-7}$ | Exact $GM/(6\sqrt{r^2+a^2})$ | Pass |
| Plummer isotropic projected $\sigma_{\rm LOS}(R)$ | Max rel. err $= 1.872\times 10^{-4}$ | Exact $\sqrt{(3\pi/64)GM/\sqrt{R^2+a^2}}$ | Pass |
| Hernquist + $5\times 10^4\,M_\odot$ BH $\sigma_r^2(0.2\text{ pc})$ | Rel. err $= 2.917\times 10^{-9}$ | Adaptive `scipy.quad` ($10^{-12}$) | Pass |
| Eddington DF normalization $\int_0^{r_{\rm tid}} 4\pi r^2\nu_{\rm rec}\,dr$ | $|\text{norm}-1| = 6.610\times 10^{-3}$ | Exact $1.0$ | Pass |
| **Benchmark A**: Bañares-Hernández+2025 (`2408.00939`, $d=5.2\text{ kpc}$, 5 Dai MSPs) | $M_\star=2.678\times 10^6$, $M_{\rm dark}=2.689\times 10^5\,M_\odot$, $r_{\rm dark}=1.895\text{ pc}$, $\chi^2_\nu=1.590$, $v_{\rm esc}(\infty)=66.66\text{ km s}^{-1}$ | $M_{\rm dark}\sim 2\text{--}3\times 10^5\,M_\odot$, $r_{\rm cen}\in[1.5,2.2]\text{ pc}$, $\chi^2_\nu=1.61$, $v_{\rm esc}\sim 68\text{ km s}^{-1}$ | Verified |
| **Benchmark B**: Hénault-Brunet+2026 (`2612.05975`, 5 fast stars pure Keplerian) | $M_\bullet = 4.35^{+1.09}_{-0.69}\times 10^4\,M_\odot$, $99\% > 3.13\times 10^4\,M_\odot$, pos $(+0.03'', +0.42'')$ | $M_\bullet = 4.5^{+1.2}_{-0.7}\times 10^4\,M_\odot$, $99\% > 3.2\times 10^4\,M_\odot$, pos $(+0.05'', +0.44'')$ | Verified |
| **Benchmark C**: TRAPUM 2026 (`2603.21845`, King + 8 MSPs, $d=5.494\text{ kpc}$) | $90\% < 65{,}351\,M_\odot$, $95\% < 92{,}036\,M_\odot$ on $[0, 2\times 10^5]\,M_\odot$ | $90\% < 80{,}000\,M_\odot$ on $[0, 10^6]\,M_\odot$ (flat high-$M$ tail) | Verified |

---

## 3. Core Scientific Results

### 3.1 Three-Scale Compactness Squeeze ($M_\bullet = 0$ No-Go Theorem)

![Three-Scale Compactness Squeeze and Multi-Center Profile Likelihoods](fig1_three_scale_squeeze.png)

*Figure 1 (`fig1_three_scale_squeeze.png`): (A) Multi-start profile $2\Delta(-\ln\mathcal{L})$ vs. Plummer scale radius $r_{\rm dark}$ at $M_\bullet=0$ for unconstrained best-fit $M_{\rm dark}$ (blue) and when $M_{\rm dark}\ge M_{\rm dark}^{\rm req}(M_\star, r_{\rm dark})$ is forced to bind Star A ($v_{\rm esc}(0.007\text{ pc})\ge 113\text{ km s}^{-1}$, red), establishing a global no-go floor $2\Delta(-\ln\mathcal{L})\ge +280.8$ ($16.8\sigma$) at $r_{\rm dark}=0.07\text{ pc}$, matching the pure point-mass (`M1`) limit as $r_{\rm dark}\to 0$. (B) Bulk `OCenKinematics` + 8 TRAPUM MSP profile likelihoods vs. $M_\bullet$ across centers and dark-remnant profiles; vertical red line marks Hénault-Brunet+2026's pure-Keplerian median ($4.5\times 10^4\,M_\odot$), cyan band marks our `M3` 3-scale joint 68% CI ($1.57^{+0.24}_{-0.21}\times 10^4\,M_\odot$).*

Sweeping a single-component Plummer dark cluster ($M_\bullet=0$) continuously from $r_{\rm dark}=2.0\text{ pc}$ down to $0.005\text{ pc}$ with multi-start global optimization across both the extended and compact basins (`results/squeeze_and_clipping.json`), and optimizing all 8 free parameters (including dynamic $M_{\rm dark}\ge M_{\rm dark}^{\rm req}(M_\star, r_{\rm dark})$, anisotropy, and pulsar profile $(\alpha_p, r_{0,p})$) under the Star-A binding constraint, demonstrates why **no single-component extended dark cluster can simultaneously fit bulk kinematics + 8 TRAPUM MSPs and bind Star A**:

| $r_{\rm dark}$ [pc] | Best-fit $M_\star$ [$10^6\,M_\odot$] | Best-fit $M_{\rm dark}$ [$M_\odot$] | $2\Delta(-\ln\mathcal{L})_{\rm best}$ | $v_{\rm esc,best}(0.007\text{ pc})$ [$\mathrm{km\,s^{-1}}$] | Optimal $M_{\rm dark}^{\rm req}$ ($v_{\rm esc}\ge 113$) [$M_\odot$] | $2\Delta(-\ln\mathcal{L})_{\rm req}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 2.000 | 3.002 | $3.124\times 10^5$ | $+4.27$ | 66.70 | $4.300\times 10^5$ | $+246{,}209.1$ |
| 1.500 | 3.187 | $2.262\times 10^5$ | $-2.49^*$ | 67.86 | $1.905\times 10^6$ | $+205{,}233.7$ |
| 1.000 | 3.354 | $1.620\times 10^5$ | $+25.91$ | 69.87 | $1.464\times 10^6$ | $+105{,}328.1$ |
| 0.500 | 3.516 | $1.118\times 10^5$ | $+121.18$ | 74.75 | $6.553\times 10^5$ | $+24{,}960.5$ |
| 0.250 | 3.598 | $9.150\times 10^4$ | $+208.86$ | 83.06 | $2.892\times 10^5$ | $+4{,}578.1$ |
| 0.100 | 3.640 | $8.195\times 10^4$ | $+269.26$ | 104.06 | $1.060\times 10^5$ | $+347.1$ |
| **0.070** | **3.647** | **$8.051\times 10^4$** | **$+280.82$** | **116.83** | **$8.051\times 10^4$** | **$+280.8$ (min)** |
| 0.050 | 3.651 | $7.966\times 10^4$ | $+288.31$ | 131.84 | $7.966\times 10^4$ | $+288.3$ |
| 0.020 | 3.657 | $7.860\times 10^4$ | $+298.71$ | 189.00 | $7.860\times 10^4$ | $+298.7$ |
| 0.010 | 3.658 | $7.838\times 10^4$ | $+301.16$ | 243.00 | $7.838\times 10^4$ | $+301.2$ |
| 0.005 | 3.658 | $7.832\times 10^4$ | $+301.86$ | 286.58 | $7.832\times 10^4$ | $+301.9$ |

*\*Relative to `scan_profile`'s $r_{\rm dark}=1.76\text{ pc}$ baseline (`f0_and`), the multi-start search at $r_{\rm dark}=1.50\text{ pc}$ improves $2(-\ln\mathcal{L})$ by $-2.49$, making the global Star-A binding floor $+283.3$ ($16.8\sigma$) relative to $r_{\rm dark}=1.50\text{ pc}$ (and $+280.8$ relative to $r_{\rm dark}=1.76\text{ pc}$).*

At $r_{\rm dark}\ge 0.25\text{ pc}$, binding Star A requires $M_{\rm dark}\ge 2.9\times 10^5\text{--}1.9\times 10^6\,M_\odot$ (or extreme $M_\star$ inflation), catastrophically overpredicting central velocity dispersions and TRAPUM accelerations. Compressing $r_{\rm dark}\le 0.07\text{ pc}$ lets the compact dark cluster naturally cross $v_{\rm esc}\ge 113\text{ km s}^{-1}$ at $M_{\rm dark}\approx 7.8\text{--}8.1\times 10^4\,M_\odot$ (matching our pure point-mass model `M1`'s $M_\star=3.66\times 10^6\,M_\odot, M_\bullet=7.76\times 10^4\,M_\odot$), but removes the extended $\sim 2.7\times 10^5\,M_\odot$ dark mass at $1\text{--}3\text{ pc}$ required by bulk dispersions and MSPs, leaving an irreducible floor **$2\Delta(-\ln\mathcal{L}) \ge +280.8$ ($16.8\sigma$)**.

### 3.2 Multi-Center, Multi-Profile Bulk Kinematics & Velocity-Clipping Audit

Updating `OCenKinematics` to consistent distances ($5.429\text{ kpc}$ per BV21/TRAPUM and $5.494\text{ kpc}$ per Häberle+2024) and replacing Dai+2023's 5 MSPs with all **8 TRAPUM 2026 MSPs** ($N_l=1024$, multi-start global optimization with $\log_{10}(M_{\rm dark}/M_\odot)\le 7.0$, $r_{\rm dark}\le 12\text{ pc}$) shows that bulk kinematics strictly and monotonically rule out $M_\bullet = 4.5\times 10^4\,M_\odot$ across **every** center and dark-remnant profile (`results/squeeze_and_clipping.json`):

| Configuration (Jeans + 8 TRAPUM MSPs) | $2\Delta(-\ln\mathcal{L})$ at $10^4\,M_\odot$ | at $2\times 10^4\,M_\odot$ | at $3.2\times 10^4\,M_\odot$ | at $4.5\times 10^4\,M_\odot$ |
|---|---:|---:|---:|---:|
| Anderson+2010, $d=5.429\text{ kpc}$, Plummer | $+12.27$ | $+34.12$ | $+39.17$ | **$+71.48$ ($8.5\sigma$)** |
| Anderson+2010, $d=5.494\text{ kpc}$, Plummer | $+14.23$ | $+34.78$ | $+36.79$ | **$+67.10$ ($8.2\sigma$)** |
| Noyola+2008, $d=5.429\text{ kpc}$, Plummer | $+14.48$ | $+38.29$ | $+77.03$ | **$+79.35$ ($8.9\sigma$)** |
| Noyola+2010, $d=5.429\text{ kpc}$, Plummer | $+8.99$ | $+27.92$ | $+43.63$ | **$+75.89$ ($8.7\sigma$)** |
| Anderson+2010, $d=5.429\text{ kpc}$, Gaussian | $+7.78$ | $+17.44$ | $+38.49$ | **$+71.89$ ($8.5\sigma$)** |
| Anderson+2010, $d=5.429\text{ kpc}$, Dehnen-0.5 | $+1.19$ | $+13.31$ | $+40.11$ | **$+77.36$ ($8.8\sigma$)** |

*(Note: Multi-start global optimization shows remarkably tight agreement across all 6 configurations at $4.5\times 10^4\,M_\odot$: $+67.1$ to $+79.4$, i.e. $8.2\text{--}8.9\sigma$. For Dehnen-0.5, the cuspy outer tail absorbs luminous stellar mass up to $M_{\rm dark}\sim 3.9\times 10^6\,M_\odot$ at $r_{\rm dark}\sim 5.2\text{ pc}$, reducing $2\Delta(-\ln\mathcal{L})$ to just $+1.19$ at $10^4\,M_\odot$ and $+13.31$ at $2\times 10^4\,M_\odot$ while still strictly rejecting $4.5\times 10^4\,M_\odot$ at $8.8\sigma$. Across Plummer/Gaussian runs, the 8 TRAPUM MSPs contribute $\Delta\ln\mathcal{L}_{\rm MSP} \approx +0.05$ to $+0.47$ at $M_\bullet=4.5\times 10^4\,M_\odot$, confirming that the upper limit on $M_\bullet$ comes overwhelmingly from the $0.15\text{--}0.5\text{ pc}$ HST proper-motion dispersion bins.)*

**Exact Eddington Velocity-Clipping Bias Test**: Computing the exact 1D projected velocity dispersion $\sigma_{\rm full}(R)$ vs. $3\sigma$-clipped $\sigma_{\rm clip60}(R)$ ($|v_{1D}| < 60\text{ km s}^{-1}$) directly from $f_{\rm Edd}(\mathcal{E})$ (`results/squeeze_and_clipping.json`):
- At $M_\bullet = 4.5\times 10^4\,M_\odot$ (cored tracer): $\sigma(0.031\text{ pc})$ drops $25.44 \to 22.82\text{ km s}^{-1}$ ($\Delta\sigma = -2.62\text{ km s}^{-1}$; BW $\gamma=1.5$: $31.79 \to 25.62$, $\Delta\sigma = -6.18\text{ km s}^{-1}$), and $\sigma(0.080\text{ pc})$ drops $-0.89\text{ km s}^{-1}$ (cored) / $-0.69\text{ km s}^{-1}$ (BW1.5).
- **However**, at $R = 0.200\text{ pc}$ and $R = 0.400\text{ pc}$—where over half of the $\Delta\chi^2$ penalty arises—clipping produces only **$\Delta\sigma = -0.19\text{ km s}^{-1}$** ($-0.16$ BW1.5) and **$-0.06\text{ km s}^{-1}$** ($-0.06$ BW1.5). At $M_\bullet = 1.56\times 10^4\,M_\odot$, clipping shifts are $-0.36\text{ km s}^{-1}$ at $0.031\text{ pc}$ and $\le -0.03\text{ km s}^{-1}$ at $R\ge 0.20\text{ pc}$. Thus outlier clipping cannot salvage a $4.5\times 10^4\,M_\odot$ IMBH.

### 3.3 Composite-Potential Fast-Star Shift & Joint 3-Scale Bayesian Posteriors

**Model-Independent Composite Escape Floors** (`results/squeeze_and_clipping.json`): Minimizing $M_\bullet \ge \max_i [(v_{\min,i}^2 - v_{\rm esc,cl}^2(r_{\perp,i})) / (2G(r_{\perp,i}^{-1}-r_{\rm tid}^{-1}))]$ over IMBH sky offsets $(\Delta\alpha^*_0, \Delta\delta_0)$:
- Pure Keplerian ($\Phi_\star=\Phi_{\rm dark}=0$): **$M_{\bullet,\min} = 27{,}484\,M_\odot$** at $(+0.35'', +0.30'')$;
- Visible stars only ($\Phi_\star$, $r_{\rm tid}=80\text{ pc}$): **$11{,}316\,M_\odot$** at $(-0.05'', +0.25'')$;
- Full composite ($\Phi_\star+\Phi_{\rm dark}$, $r_{\rm tid}=80\text{ pc}$): **$7{,}319\,M_\odot$** at $(-0.40'', +0.20'')$ (identical for all 7 stars A–G; $7{,}099\,M_\odot$ for $r_{\rm tid}=150\text{ pc}$; $6{,}847\,M_\odot$ for $r_{\rm tid}=\infty$).
- Leave-one-out in the composite potential: dropping Star F leaves $M_{\bullet,\min}=7{,}319\,M_\odot$ completely unchanged (unlike pure Keplerian where Star F dominates); dropping A gives $6{,}033\,M_\odot$; dropping C gives $4{,}844\,M_\odot$; dropping both A & C gives $3{,}929\,M_\odot$ (from Star E's 3D speed $75.4\text{ km s}^{-1}$).

**Standalone Selection-Conditioned Fast-Star Posteriors** (`results/joint_inference.json`, log-uniform $M_\bullet$ prior):
- Pure-Keplerian limit (`bound_mode=1`, uniform phase-space $f=1$ on $r<1.5\text{ pc}$): $M_\bullet = 4.09^{+1.05}_{-0.66}\times 10^4\,M_\odot$, $99\% > 2.90\times 10^4\,M_\odot$, pos $(-0.01'', +0.41'')$.
- Composite Eddington DF (cored $\alpha\beta\gamma$, $r_{\rm tid}=80\text{ pc}$): **$M_\bullet = 2.79^{+0.99}_{-0.69}\times 10^4\,M_\odot$, $99\% > 1.49\times 10^4\,M_\odot$**, pos $(-0.49'', +0.16'')$.
- Composite Eddington DF (BW $\gamma=1.5$, $r_{\rm tid}=80\text{ pc}$): **$M_\bullet = 4.30^{+1.58}_{-1.16}\times 10^4\,M_\odot$, $99\% > 2.07\times 10^4\,M_\odot$**, pos $(-0.19'', +0.35'')$ ($r_{\rm tid}=\infty$: $4.29\times 10^4, >2.07\times 10^4$; all 7 stars A–G: $4.19^{+1.29}_{-1.01}\times 10^4, >2.14\times 10^4$; BW $\gamma=1.75$: $4.55^{+1.61}_{-1.16}\times 10^4, >2.19\times 10^4$; drop A: $3.94\times 10^4, >1.72\times 10^4$; drop C: $4.61\times 10^4, >2.01\times 10^4$; drop F: $4.39\times 10^4, >2.05\times 10^4$).

![Fast-Star Potential Shift and Joint 3-Scale Posterior in the M_bh-M_dark Plane](fig2_joint_posteriors.png)

*Figure 2 (`fig2_joint_posteriors.png`): (A) Marginal IMBH mass posteriors comparing pure-Keplerian fast stars (red dashed), composite-potential Eddington fast stars (BW 1.5 blue solid, cored green dash-dot), the Jeans+8MSP $3\sigma$ limit (dotted vertical line, $<4{,}460\,M_\odot$), and our 3-scale joint composite posterior `M3` (cyan shaded). (B) Joint 2D posterior in $(M_\bullet, M_{\rm dark})$ for `M3`, `M3c`, `M3s`, and pure-Keplerian `M4`.*

**Full 3-Scale Joint Bayesian Ensemble MCMC & Stepping-Stone Evidences** (`results/joint_inference.json`, 4 independent affine-invariant stretch + DE-MC ensembles of 24 walkers $\times$ 1,100 steps, burn-in 400 = 67,200 post-burn-in draws/model; Stepping-Stone 12 temperatures $\beta_k=(k/11)^4$):

| Model (Same 3-Scale Data except `M0`, `M3n10`) | $M_\star$ [$10^6\,M_\odot$] | $M_{\rm dark}$ [$10^5\,M_\odot$] | $r_{\rm dark}$ [pc] | $M_\bullet$ [$10^4\,M_\odot$] (99.7% / 1%–99.7%) | MAP $(\ln\mathcal{L}_J, \ln\mathcal{L}_{\rm MSP}, \ln\mathcal{L}_{\rm FS})$ | Stepping-Stone $\ln Z$ | $\Delta\ln Z$ vs `M4` | Mass $\hat{R}_{\max}$ |
|---|---|---|---|---|---|---:|---:|---:|
| `M0` (Jeans+8MSP only, no fast stars) | $3.098^{+0.047}_{-0.049}$ | $2.653^{+0.186}_{-0.168}$ | $1.748^{+0.101}_{-0.098}$ | $< 0.446$ (99.7% CL) | $(-18.13, +109.35, 0.00)$ | $+71.18 \pm 0.22^*$ | — | $1.0262$ |
| `M1` (Joint, Pure Point Mass $M_{\rm dark}=0$) | $3.663^{+0.018}_{-0.018}$ | $0$ (fixed) | — | $7.758^{+0.250}_{-0.262}$ ($7.14\text{--}8.48$) | $(-170.39, +110.10, -56.04)$ | $-139.03 \pm 0.17$ | $-121.11$ | $1.0048$ |
| `M4` (Joint, Pure-Keplerian FS$^\ddagger$) | $3.054^{+0.056}_{-0.054}$ | $2.701^{+0.243}_{-0.221}$ | $2.250^{+0.139}_{-0.124}$ | $2.849^{+0.125}_{-0.038}$ ($2.80\text{--}3.27$) | $(-48.14, +109.90, -55.46)$ | $-17.92 \pm 0.23$ | $0.00$ | $1.0165$ |
| **`M3` (Joint Composite, BW $\gamma=1.5$)** | **$3.073^{+0.056}_{-0.055}$** | **$2.684^{+0.224}_{-0.241}$** | **$2.013^{+0.129}_{-0.139}$** | **$1.574^{+0.241}_{-0.211}$ ($1.13\text{--}2.48$)** | **$(-31.10, +109.84, -60.39)$** | **$-2.84 \pm 0.15$** | **$+15.08 \pm 0.27$** | $1.0859^\dagger$ |
| **`M3c` (Joint Composite, Cored $\alpha\beta\gamma$)** | **$3.073^{+0.060}_{-0.056}$** | **$2.683^{+0.240}_{-0.248}$** | **$1.992^{+0.133}_{-0.137}$** | **$1.424^{+0.200}_{-0.177}$ ($1.09\text{--}2.12$)** | **$(-29.85, +109.98, -62.22)$** | **$-4.00 \pm 0.16$** | **$+13.92 \pm 0.28$** | $1.0592^\dagger$ |
| **`M3s` (Joint BW1.5 + $\sigma_{\rm sys}=0.267\pm 0.046$)** | **$3.044^{+0.079}_{-0.086}$** | **$3.029^{+0.484}_{-0.402}$** | **$2.356^{+0.278}_{-0.237}$** | **$1.798^{+0.299}_{-0.253}$ ($1.29\text{--}2.74$)** | **$(-21.48, +110.67, -57.44)$** | **$+9.56 \pm 0.14$** | **$+27.48 \pm 0.27$** | **$1.0181$** |
| `M3n10` (Joint BW1.5, Noyola+10 center) | $3.081^{+0.059}_{-0.059}$ | $2.719^{+0.260}_{-0.244}$ | $1.991^{+0.153}_{-0.130}$ | $1.614^{+0.248}_{-0.197}$ ($1.17\text{--}2.44$) | $(-14.51, +109.28, -58.83)$ | — | — | **$1.0172$** |

*\*`M0` omits the 5 fast-star data terms so its $\ln Z$ is not on the same data space as `M1`/`M3`/`M3c`/`M4`/`M3s`. $\ddagger$For direct phase-space comparability on the same 6D data space, `M4` uses our uniform phase-space pure-Keplerian limit ($f=1$ on $r<1.5\text{ pc}$, `bound_mode=1`, $M_\bullet \ge 2.80\times 10^4\,M_\odot$) rather than HB26's $(P,e)$ orbital prior; as shown in the MAP likelihood breakdown, the decisive Bayes factor ($\Delta\ln Z = +15.08$ for `M3` and $+13.92$ for `M3c` vs `M4`) is driven by the $+17.04\text{--}18.29$ relief in bulk Jeans likelihood $\ln\mathcal{L}_J$ (with $\ln\mathcal{L}_{\rm MSP}$ invariant to $0.14$), outweighing the $-4.93$ / $-6.76$ phase-space normalization shift in $\ln\mathcal{L}_{\rm FS}$ between $f_{\rm Edd}$ and $f=1$. $\dagger$All models reach $\text{ESS}_{\min} = 399\text{--}843$ and $M_\bullet$ converges cleanly ($\hat{R}(\log M_\bullet) = 1.0149$ in `M3`); the mild residual $\hat{R}_{\max}=1.086$ (`M3` `logMd`) and $1.059$ (`M3c`) reflects slow drift along the curved $(r_t, \eta)$ anisotropy corridor; nearly doubling steps to 2,000 (`mcmc_2x_refinement_M3`) tightens `mass_Rhat` to $1.0728$ while shifting medians by only $+2.3\%$ in $M_\bullet$ ($1.574 \to 1.611\times 10^4\,M_\odot$) and $-3.1\%$ in $M_{\rm dark}$ ($2.684 \to 2.601\times 10^5\,M_\odot$).*

---

## 4. Falsifiable Next-Decade (2026–2036) Observational Discriminants

![Next-Decade Astrometric and Inner-Pulsar Discriminants](fig3_next_decade_discriminants.png)

*Figure 3 (`fig3_next_decade_discriminants.png`): (A) Posterior-weighted 2D astrometric accelerations $|a_{2D}|$ [$10^{-3}\text{ mas yr}^{-2}$] for Stars A–F contrasting $M_\bullet=0$, our 3-scale joint composite solution (`M3`, $M_\bullet=1.57\times 10^4\,M_\odot$), and HB26 ($4.5\times 10^4\,M_\odot$). (B) Maximum LOS pulsar acceleration envelope $|a_{\rm LOS,max}(\theta)|$ highlighting the SKA/MeerKAT+ IMBH discovery zone $\theta < 0.25'$ ($R < 0.40\text{ pc}$).*

| Observable (`results/convergence_and_forecasts.json`) | Pure Extended ($M_\bullet=0$) | 3-Scale Joint Composite ($M_\bullet=1.57\times 10^4\,M_\odot$) | Pure Kepler HB26 ($M_\bullet=4.5\times 10^4\,M_\odot$) |
|---|---:|---:|---:|
| **Star A** $|a_{2D}|$ [$10^{-3}\text{ mas yr}^{-2}$] (obs $10.9\pm 9.1$) | $0.0001$ | $19.0\,[12.3\text{--}22.4]$ ($\max 22.8$) | $20.9\,[6.8\text{--}31.5]$ ($\max 32.9$) |
| **Star C** $|a_{2D}|$ [$10^{-3}\text{ mas yr}^{-2}$] (obs $6.6\pm 25.1$) | $0.0002$ | $12.0\,[4.9\text{--}16.8]$ ($\max 17.4$) | $16.6\,[3.4\text{--}29.1]$ ($\max 30.9$) |
| **Star D** $|a_{2D}|$ [$10^{-3}\text{ mas yr}^{-2}$] (obs $40.6\pm 17.0$) | $0.0002$ | **$6.5\,[1.3\text{--}11.5]$** ($\max 12.2$) | **$23.4\,[2.2\text{--}50.9]$** ($\max 55.2$) |
| **Star E** $|a_{2D}|$ [$10^{-3}\text{ mas yr}^{-2}$] (obs $7.3\pm 6.1$) | $0.0004$ | $0.95\,[0.40\text{--}1.32]$ ($\max 1.37$) | $2.35\,[0.42\text{--}4.27]$ ($\max 4.54$) |
| **Star F** $|a_{2D}|$ [$10^{-3}\text{ mas yr}^{-2}$] (obs $5.4\pm 3.8$) | $0.0007$ | $0.34\,[0.07\text{--}0.61]$ ($\max 0.65$) | $1.15\,[0.20\text{--}2.16]$ ($\max 2.31$) |
| **MSP** $|a_{\rm LOS,max}|$ at $\theta=0.55'$ (PSR H, $0.87\text{ pc}$) [$10^{-9}\text{ m s}^{-2}$] | $5.60$ | $5.46$ ($0.98\times$) | $5.54$ ($0.99\times$) |
| **MSP** $|a_{\rm LOS,max}|$ at $\theta=0.20'$ ($0.32\text{ pc}$) [$10^{-9}\text{ m s}^{-2}$] | $6.31$ | **$9.86$ ($1.56\times$)** | **$25.03$ ($3.97\times$)** |
| **MSP** $|a_{\rm LOS,max}|$ at $\theta=0.10'$ ($0.16\text{ pc}$) [$10^{-9}\text{ m s}^{-2}$] | $6.41$ | **$34.54$ ($5.39\times$)** | **$97.22$ ($15.17\times$)** |
| **MSP** $|a_{\rm LOS,max}|$ at $\theta=0.05'$ ($0.08\text{ pc}$) [$10^{-9}\text{ m s}^{-2}$] | $6.43$ | **$135.77$ ($21.1\times$)** | **$387.42$ ($60.2\times$)** |
| **MSP Jerk** $|\ddot{\nu}|$ ($\nu=397\text{ Hz}, v=20\text{ km s}^{-1}$) at $0.55'$ [$10^{-26}\text{ Hz s}^{-2}$] | $0.55$ | $0.71$ | $1.10$ |
| **MSP Jerk** $|\ddot{\nu}|$ at $\theta=0.10'$ [$10^{-26}\text{ Hz s}^{-2}$] | $0.73$ | **$48.30$ ($66\times$)** | **$136.93$ ($187\times$)** |

---

## 5. Multi-Axis Numerical Convergence Table (Including One Refinement Beyond Relied-On)

All four numerical discretizations were verified across Coarse $\to$ Relied-On (Baseline) $\to$ Refined Beyond (`results/convergence_and_forecasts.json` & `results/joint_inference.json`):

| Discretization Axis | Coarse | Relied-On (Baseline) | Refined Beyond (+1) | Baseline $\to$ Refined Shift |
|---|---|---|---|---|
| **Jeans radial + GL projection** $(N_r, N_{\rm GL})$ | $(600, 48)$: $\chi^2=415.077$, $\sigma_0=21.4492$, $v_{\rm esc}=65.80744$ | $(1200, 96)$: $\chi^2=415.629$, $\sigma_0=21.4486$, $v_{\rm esc}=65.80751$ | $(2400, 192)$: $\chi^2=415.790$, $\sigma_0=21.4485$, $v_{\rm esc}=65.80756$ | $\Delta\chi^2=0.16$ ($0.04\%$), $\Delta\sigma_0/ \sigma_0 = 5.7\times 10^{-6}$, $\Delta v_{\rm esc}/v_{\rm esc}=7.6\times 10^{-7}$ |
| **Pulsar `sinh` LOS nodes** $N_l$ (8 MSPs) | $256$: $\ln\mathcal{L}_{\rm MSP}=109.0219$ | **$1024$**: $\ln\mathcal{L}_{\rm MSP}=108.9109$ | **$2048$**: $\ln\mathcal{L}_{\rm MSP}=108.8826$ | $|\Delta\ln\mathcal{L}| = 0.0283$ ($0.026\%$; $0.0035/\text{pulsar}$) |
| **Fast-star Eddington grid** $(n_M, n_{xy}, n_z, n_{\rm GH})$ | $(24,17,16,3)$: $M_{50}=3.780\times 10^4$, $M_{01}=1.866\times 10^4$ | $(36,25,24,3)$: $M_{50}=3.843\times 10^4$, $M_{01}=1.899\times 10^4$ | $(44,31,32,3)$: $M_{50}=3.874\times 10^4$, $M_{01}=1.917\times 10^4$ | $\Delta M_{50} = +0.79\%$, $\Delta M_{01} = +0.97\%$, $\Delta\text{pos}=0.011''$ |
| **Ensemble MCMC (`M3`, 4$\times$24 walkers)** | — | $1{,}100$ steps (burn $400$): $M_\bullet=1.574\times 10^4$, $M_{\rm dark}=2.684\times 10^5$ | $2{,}000$ steps (burn $600$): $M_\bullet=1.611\times 10^4$, $M_{\rm dark}=2.601\times 10^5$ | $\Delta M_\bullet = +2.3\%$, $\Delta M_{\rm dark} = -3.1\%$ |

---

## 6. Exact Scope, Assumptions, Limitations, and What Remains Open

1. **Spherical symmetry and steady-state equilibrium**: Following Bañares-Hernández et al. (2025), our Jeans solver assumes non-rotating spherical symmetry, whereas $\omega$ Cen rotates mildly ($v_{\rm rot}/\sigma \sim 0.3$ at $r\sim 5\text{--}15\text{ pc}$; negligible in the central $<0.5\text{ pc}$). Fast-star composite modeling uses isotropic Eddington DFs (both cored and Bahcall-Wolf $\gamma=1.5, 1.75$); strongly tangential or radial orbital anisotropy inside $r_{\rm infl}$ was not explored in the Eddington inversion.
2. **Fast-star boundness assumption (Weakest Step)**: Both our composite IMBH mass $M_\bullet = (1.4\text{--}1.8)\times 10^4\,M_\odot$ and our Three-Scale Compactness Squeeze no-go bound ($2\Delta(-\ln\mathcal{L}) \ge +280.8$ at $M_\bullet=0$) hold **under the assumption that the fast central stars (specifically Stars A and C) are gravitationally bound to $\omega$ Cen**. If Stars A and C are transient unbound 3-body escapers, `M0` ($M_\bullet < 4{,}460\,M_\odot$, $M_{\rm dark} = 2.65\times 10^5\,M_\odot$) explains all remaining data without tension—though sustaining 3–5 simultaneous unbound escapers within $R < 0.08\text{ pc}$ ($\tau_{\rm cross}\approx 700\text{ yr}$) requires an implausibly high steady ejection rate ($\gtrsim 3\text{--}7\times 10^{-3}\text{ yr}^{-1}$).
3. **Unresolved residual tension in `OCenKinematics` ($0.15\text{--}0.5\text{ pc}$)**: Even at our composite optimum ($1.4\text{--}1.8\times 10^4\,M_\odot$), the Bellini+2017/Vasiliev+2021 binned proper-motion dispersions at $0.15\text{--}0.5\text{ pc}$ retain a $\sim 3.5\text{--}4.9\sigma$ preference for $M_\bullet < 4{,}460\,M_\odot$ under a pure Plummer dark cluster without systematic error inflation (falling to $+1.2\text{--}13.3$ for a cuspy Dehnen-0.5 dark halo or with $\sigma_{\rm sys}\approx 0.27\text{ km s}^{-1}$). Direct re-analysis of the raw unbinned `oMEGACat` proper-motion catalog (Häberle+2024/2025) with joint non-Gaussian velocity distributions—combined with next-decade JWST/HST/ELT astrometric accelerations of Stars A, C, D and SKA/MeerKAT+ searches for MSPs inside $\theta < 0.25'$—remains necessary to definitively separate Resolution A (composite $1.4\text{--}1.8\times 10^4\,M_\odot$ IMBH + $2.7\text{--}3.0\times 10^5\,M_\odot$ dark cluster) from Resolution B (transient unbound ejecta).

## References (All Opened and Verified Directly from Primary Sources)
- Anderson, J. & van der Marel, R. P. 2010, *ApJ*, 710, 1032.
- Bañares-Hernández, A., Calore, F., Martin Camalich, J. & Read, J. I. 2025, *A&A*, 693, A104 (`arXiv:2408.00939`; `github.com/dadams42/OCenKinematics`).
- Colom i Bernadich, M., Dai, S., Abbate, F., et al. (TRAPUM) 2026, *A&A*, doi:10.1051/0004-6361/202659916 (`arXiv:2603.21845`).
- González Prieto, E., Rodriguez, C. L. & Cabrera, T. 2025, *ApJL* (`arXiv:2507.06316`).
- Häberle, M., Neumayer, N., Seth, A., et al. 2024, *Nature*, 631, 285 (`arXiv:2405.06015`).
- Hénault-Brunet, V., Hayduk, M. & Thompson, W. 2026, *submitted to ApJ* (`arXiv:2612.05975`).
- Noyola, E., Gebhardt, K. & Bergmann, M. 2008, *ApJ*, 676, 1008; Noyola, E., et al. 2010, *ApJL*, 719, L60.
