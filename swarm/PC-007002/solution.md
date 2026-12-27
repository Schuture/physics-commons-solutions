# PC-007002 — A Tidal Correction to the Excursion-Peak Prediction of Small-Void Abundances

**Proposed verdict:** `partial` (zero-free-parameter two-scale tidal/aspherical Lagrangian-to-Eulerian mapping removes the ~40–50% small-void excess at $R_{\rm E} \lesssim 40\,h^{-1}\mathrm{Mpc}$ in Verza et al. 2024 Fig. 4 — reducing total $\chi^2$ across 18 bins from $1104.5$ to $73.8$ [$15.0\times$], HR-DEMNUni $\chi^2$ from $228.8$ to $14.6$ [dof $= 8$], and DEMNUni $[28,40)\,h^{-1}\mathrm{Mpc}$ residuals from $+0.383,+0.354,+0.214,+0.207$ to $+0.052,+0.040,-0.046,-0.051$ — and matches the mean forward-traced $192^3$ PM radius ratio $R_{\rm E}/(\eta_{\rm sph} R_{\rm L})$ to $\le 0.030$ across $R_{\rm L}=11.8\text{--}36.9\,h^{-1}\mathrm{Mpc}$; classified as `partial` because the conditional $R_{\rm E}/(\eta_{\rm sph} R_{\rm L})$ distribution differs substantially from $192^3$ PM [near $R_{\rm L}=14.5\,h^{-1}\mathrm{Mpc}$: model vs. PM zero-radius fraction $f_0 = 0.097$ vs. $0.034$, $f_{<0.6} = 0.143$ vs. $0.099$, median $0.918$ vs. $0.870$, $D_{\rm KS} = 0.253$, so the PM comparison supports mean-radius agreement rather than reproducing the full PM shrinkage distribution or confirming the grazing-void mechanism], DEMNUni intermediate/large bins $[40,64)\,h^{-1}\mathrm{Mpc}$ exhibit a $-11.8\%$ to $-24.8\%$ residual undershoot [$\chi^2_{\rm STD} = 59.2$, dof $= 10$], 1D walks omit 3D local-minimum curvature conditioning and non-overlapping center optimization, the $T_3$ external-tide shell uses a fixed $R_{\rm env} = 2 R_{\rm L}$ [though $T_2$ has zero $R_{\rm env}$ and reaches $\chi^2 = 104.4$], and only a single published threshold/redshift [$\delta_{\rm v}^{\rm E}=-0.409, z=0$] is available for direct comparison to DEMNUni).

---

## 1. Executive Summary

In spherical excursion-peak theory (Verza et al. 2024, `arXiv:2401.14451v2`), Lagrangian voids of radius $R_{\rm L}$ and linear threshold $\delta_{\rm v}$ map deterministically to Eulerian radii $R_{\rm E} = \eta_{\rm sph} R_{\rm L} = R_{\rm L}(1+\delta_{\rm v}^{\rm E})^{-1/3}$ ($\eta_{\rm sph} = 1.192$ at $\delta_{\rm v}^{\rm E} = -0.409$). While accurate for intermediate/large voids, this overpredicts small voids ($R_{\rm E} \lesssim 40\,h^{-1}\mathrm{Mpc}$) at $z=0$ in the matter field of DEMNUni and HR-DEMNUni simulations by $\sim 40\text{--}50\%$ ($\chi^2_{\rm HR} = 228.8$, $\chi^2_{\rm STD} = 875.7$, total $\chi^2 = 1104.5$ over 18 bins).

We construct a **zero-free-parameter, two-scale tidal/aspherical Lagrangian-to-Eulerian mapping** combining:
1. **Exact Musso–Sheth conditional Gaussian first-crossing walks** $\delta_{\rm L}(r)$ pinned at $R_\times = R_{\rm L}$ against the Verza et al. (2024) effective moving barrier $B(\sigma) = \alpha[1+(\beta/\sigma)^\gamma]$ (Eqs. 17–18), rescaled to $\delta_{\rm v}$ via Eqs. (21)–(22);
2. **Exact 5-component traceless tidal-shear Gaussian walks** $\mathbf{s}(r)$ with $\mathrm{Cov}(s_a(r_1), s_a(r_2)) = C(r_1, r_2)/5$, giving $\mathbb{E}[q^2(r)] = S(r)$ and exact $\chi^2_5/5$ Doroshkevich marginal, coupled to the exact **Bond & Myers (1996)** (BM96) homogeneous-ellipsoid RK4 ODE (with machine-precision Carlson $R_D$ depolarization factors) shell-by-shell (**$T_{2,\mathrm{full5}}$, zero $R_{\rm env}$ parameter**); and
3. **Orthogonal external tidal shear** $\bar{s}_{ij}^{\rm orth}(2R_{\rm L})$ (independent of the void-scale $\ell=2$ quadrupole) evolved via BM96 and intersected with the Eulerian spherical top-hat $B_{R_{\rm E}}$ via Gauss–Legendre quadrature (**$T_{3,\mathrm{full5}+\mathrm{ext}}$** and pure-geometry **$T_{3,\mathrm{full5,geom}}$**).

**Key findings:**
- **Model mechanism and limits of PM confirmation:**
  - *Isolated homogeneous spheroid* (`arXiv:2607.08414`, zero external tide) changes final underdensity $\mu(z=0)$ by $<0.7\%$ even up to $e_0 = 0.90$ ($\mu = 0.5278 \to 0.5314$; $e: 0.866 \to 0.8088$ oblate, matching Fig. 2's $0.808$).
  - *Single-ellipsoid BM96 volume-only* ($M_{2,\mathrm{vol}}$) and *bulk 2LPT shift without profile walks* ($T_{2,\mathrm{bulk}}$) shift $\bar{R}_{\rm E}/R_{\rm sph}$ by $<1.6\%$ and leave $\chi^2 = 899.3$ / $898.5$ (vs. $1104.5$).
  - *Same-scale internal tidal shear* $s_{ij}(R_{\rm L})$ does **not** geometrically crush a void along its shortest axis because the Gaussian conditional mean carries a compensating $\ell=2$ quadrupole $\delta_2(\mathbf{q}) = -\frac{15}{2}[\xi_2(q;R_{\rm L})/S(R_{\rm L})]\sum_i t_i \hat{q}_i^2$. In deterministic $64^3$ PM (`TEST 1`), $R_{\rm E}$ *grows* monotonically ($26.53 \to 28.90 \to 32.94 \to 36.77$ as $t = 0 \to 0.65$), confirmed by stacked $192^3$ PM directional profiles ($\delta_{\rm L}(\hat{\mathbf{e}}_1, \hat{\mathbf{e}}_2, \hat{\mathbf{e}}_3)|_{r=R_{\rm L}} = -0.505, -0.205, +0.121$). In contrast, *uncorrelated external shear* (`TEST 2`) crushes $R_{\rm E}$ onto the BM96 shortest axis $a_1$ ($14.20$ vs $14.17$, $12.03$ vs $11.51$, $9.15$ vs $9.09\,h^{-1}\mathrm{Mpc}$ at $t = 0.25, 0.45, 0.65$).
  - *Grazing / shallow-core shattering inside the model — and why PM does not confirm it:* Within $T_2$ and $T_3$, the ~40–50% VSF reduction comes from shallow-core / non-monotonic excursion-peak walks that barely cross $\delta_{\rm v}^{\rm E}=-0.409$ near $R_{\rm L}$; adding the 2LPT/BM96 tidal shift ($\Delta\delta_{\rm E} \approx +\frac{4}{21}q^2(1+\delta_{\rm E})^{1.6}$) plus orthogonal external tidal distortion pushes these grazing walks above $-0.409$, reducing their radii sharply or to $R_{\rm E}=0$ ($T_3$ mean $R_{\rm E}/R_{\rm sph} = 0.766 \to 0.958$, $f_0 = 0.115 \to 0.014$, $f_{<0.6} = 0.167 \to 0.026$ for $R_{\rm L} = 12.5 \to 45.5\,h^{-1}\mathrm{Mpc}$). Although $192^3$ PM voids also contain shallow cores ($29.9\text{--}46.7\%$ have $\delta_{\rm L}(r=4\,h^{-1}\mathrm{Mpc}) > \delta_{\rm L}(R_{\rm L})$, with correlation $r(R_{\rm E,c}/R_{\rm E,s}, \delta_{\rm L,core}) = -0.264$), the forward-traced PM radius distribution differs substantially from $T_3$ (Sec. 5.3): near $R_{\rm L}=14.5\,h^{-1}\mathrm{Mpc}$, $T_3$ overpredicts both $f_0$ ($0.097$ vs. $0.034$) and $f_{<0.6}$ ($0.143$ vs. $0.099$) while keeping the median higher ($0.918$ vs. $0.870$). Thus, the PM data support agreement of the mean radius ratio, not quantitative reproduction of the PM shrinkage distribution or confirmation of grazing-void shattering as the true 3D mechanism.
- **Zero-free-parameter accuracy vs. Verza et al. (2024) Fig. 4 (18 bins, de-aliased 10-point sub-bin integration):**
  - $M_0$ (spherical published): HR $228.8$, STD $875.7$, **total $1104.5$**
  - $T_{2,\mathrm{full5}}$ (no $R_{\rm env}$): HR $15.8$, STD $88.6$, **total $104.4$** ($10.6\times$ reduction)
  - $T_{3,\mathrm{full5,geom}}$ (pure geometry, no volume double-count): HR $12.6$, STD $60.3$, **total $72.9$** ($15.2\times$ reduction)
  - $T_{3,\mathrm{full5}+\mathrm{ext}}$ ($R_{\rm env} = 2 R_{\rm L}$): HR **$14.6$** (dof $=8$), STD **$59.2$** (dof $=10$), **total $73.8$** ($15.0\times$ reduction)
- **Independent PM N-body tests:** Single-core 3D PM simulations ($128^3\text{--}256^3$ at $L=500$ and $192^3$ at $L=1000\,h^{-1}\mathrm{Mpc}$) with the exact Banerjee & Dalal (2016) / Pylians3 `mode=1` void finder reproduce the small-void excess, show that 1LPT/2LPT already capture the excess at $\delta_{\rm v}^{\rm E}=-0.409$ (arguing against virialization/late shell-crossing as the main cause), rule out constant barrier shifts, and match the $T_{3,\mathrm{full5}+\mathrm{ext}}$ mean $R_{\rm E}/(\eta_{\rm sph}R_{\rm L})$ to $\le 0.030$ across $R_{\rm L} = 11.8\text{--}36.9\,h^{-1}\mathrm{Mpc}$ (Fig. 2). However, like-for-like comparison of the conditional distributions (median, $p_{10}$, $p_{90}$, $f_0$, $f_{<0.6}$, and CDFs; Sec. 5.3) shows clear shape disagreement: mean-radius agreement arises from partial cancellation between a narrower, higher-median bulk peak and a heavier zero-radius/small-radius tail in $T_3$, so the PM test does not confirm the grazing-void mechanism.

---

## 2. Literature Triage & Prior Work Check

**Conclusion:** The problem is **not** already solved as of December 2026. All primary sources below were downloaded and opened directly (metadata, HTML/text, and for `2401.14451v2` the full LaTeX/PDF source tarball):

| Paper | arXiv / URL | Locator Read | Relevance |
|---|---|---|---|
| Verza, Carbone, Pisani, Porciani & Matarrese (2024), *The universal multiplicity function: counting halos and voids* | [2401.14451v2](https://arxiv.org/abs/2401.14451) (v2, 9 Oct 2024; JCAP 10 (2024) 079) | `main.tex` Eqs. (11)–(18), (20)–(22), Table 1, Fig. 4 vector PDF `VSFtheo_mn0.008_z99_Eu_spherical_map_vs_z0_doublebox.pdf`, App. A | **Poses the problem:** reports $\sim 50\%$ overprediction at small $R_{\rm E}$ using spherical map Eq. (20) and notes non-sphericity/non-locality as likely causes. Provides exact barrier, threshold table, and integer void counts used here. |
| Carbone, Petkova & Dolag (2016), *DEMNUni: ISW, Rees-Sciama, and weak-lensing in the presence of massive neutrinos* | [1605.02024v2](https://arxiv.org/abs/1605.02024) (v2, 2 Jul 2016) | Abstract & HTML | DEMNUni simulation suite background ($2048^3$, $L=2000\,h^{-1}\mathrm{Mpc}$). |
| DEMNUni cosmological parameter paper (2022) | [2207.13677](https://arxiv.org/html/2207.13677) | HTML cosmological parameter line | Exact massless-$\nu$ flat $\Lambda$CDM tuple: $\Omega_{\rm m}=0.32$, $\Omega_{\rm b}=0.05$, $h=0.67$, $n_{\rm s}=0.96$, $A_{\rm s}=2.1265\times 10^{-9}$. |
| Paz et al. (2023), *Guess the cheese flavour by the size of its holes: A cosmological test using the abundance of Popcorn voids* | [2212.06849v2](https://arxiv.org/abs/2212.06849) (v2, 3 Apr 2023) | Abstract, HTML, text | Free-form union-of-spheres voids; excursion-set fit modifies the linear barrier relation relative to spherical evolution; does not solve spherical excursion-peak tidal mapping. |
| Contarini, Verza & Pisani (2026), *The era of precision cosmology with voids* | [2601.14362](https://arxiv.org/abs/2601.14362) (20 Jan 2026) | Abstract, HTML, text (Sec. 2.1, 3.1.5) | Review restating that going beyond spherical evolution for small voids remains open. |
| Baushev, Nikiforov & Barkov (2026), *A semi-analytical approach to cosmic void evolution* | [2607.08414](https://arxiv.org/abs/2607.08414) (9 Jul 2026) | Abstract, HTML, text (Fig. 2, $\Omega_{\rm m}=0.306, z_0=500, \varepsilon_0=0.002$) | **Isolated** homogeneous spheroid (zero external tide): $e$ declines $0.866 \to 0.808$ and final underdensity is virtually independent of $e_0$. Does not resolve the ~50% small-void excess (reproduced in Sec. 4). |
| Lapi, Corioni, Haridasu, Ronconi & Danese (2026), *A Stochastic Framework for the Void Size Function* | [2612.18086](https://arxiv.org/abs/2612.18086) (11 Dec 2026) | Abstract, HTML, text | Phenomenological Tsallis-entropy nonlinear Fokker–Planck equation with fitted $\lambda$ and spherical Vdn mapping; not a first-principles tidal/aspherical mapping. |
| Paranjape, Lam & Sheth (2012), *A hierarchy of voids: More ado about nothing* | [1106.2041v2](https://arxiv.org/abs/1106.2041) (v2, 8 Nov 2011) | Abstract | Void-in-cloud excursion-set background. |
| Achitouv, Neyrinck & Paranjape (2015), *Testing spherical evolution for modelling void abundances* | [1309.3799v2](https://arxiv.org/abs/1309.3799) (v2, 3 Jul 2015) | Abstract | Prior test of spherical evolution for void abundances. |
| Massara & Sheth (2018), *Density and velocity profiles around cosmic voids* | [1811.03132](https://arxiv.org/abs/1811.03132) (7 Nov 2018) | Abstract | Void profile background. |
| Stopyra, Peiris & Pontzen (2021), *How to Build a Catalogue of Linearly-Evolving Cosmic Voids* | [2007.14395v3](https://arxiv.org/abs/2007.14395) (v3, 24 Nov 2020) | Abstract | Void catalogue / linear evolution background. |

Standard classical foundations referenced inside `2401.14451` or implemented directly: Doroshkevich (1970) tidal tensor PDF, Bardeen, Bond, Kaiser & Szalay (1986; BBKS), Bond & Myers (1996; BM96), Eisenstein & Hu (1998; EH98) transfer function, Sheth & van de Weygaert (2004; SVdW), Musso & Sheth (2012) up-crossing walks, Jennings et al. (2013; Vdn), and Banerjee & Dalal (2016) / Pylians3 `void_library.pyx` (`mode=1`, verified directly against GitHub source).

**Closest prior result:** Verza et al. (2024, `arXiv:2401.14451v2`) Eqs. (20)–(22) combined with the isolated spheroid dynamics of Baushev et al. (2026, `arXiv:2607.08414`) and classical BM96 ellipsoidal evolution; none combines conditional excursion-peak walks, scale-dependent 5-component shear, and orthogonal external tidal intersection to remove the small-void excess.

### Verbatim Web Search Log
1. `"2401.14451" "universal multiplicity function" voids 40 Mpc`
2. `"2607.08414" void eccentricity spheroid`
3. `"2212.06849" popcorn voids excursion-set barrier`
4. `"2601.14362" "era of precision cosmology with voids" tidal excursion peak`
5. `site:arxiv.org "void size function" ("tidal" OR "ellipsoidal" OR "aspherical") ("2024" OR "2025" OR "2026")`
6. `site:arxiv.org ("Verza" OR "Contarini" OR "Sheth" OR "Paranjape") "void" ("tidal" OR "shear" OR "ellipsoidal" OR "multiplicity") ("2025" OR "2026")`
7. `site:arxiv.org ("2401.14451" OR "universal multiplicity function") ("cited" OR "tidal" OR "ellipsoidal" OR "small voids")`
8. `site:arxiv.org "A Stochastic Framework for the Void Size Function"`
9. `site:arxiv.org "Tracing cosmic voids with fast simulations" OR "PINOCCHIO" "void size function" "ellipticity"`
10. `("ellipsoidal" OR "tidal") "void size function" ("excursion" OR "peak") ("Sheth" OR "Paranjape" OR "Achitouv" OR "Stopyra" OR "Pelliciari" OR "Chan" OR "Lam")`
11. `site:arxiv.org "void" ("homogeneous ellipsoid" OR "external tide" OR "tidal field" OR "Zel'dovich" OR "2LPT") ("abundance" OR "size function" OR "Eulerian mapping") ("2024" OR "2025" OR "2026")`
12. `("Lam" "Sheth" "2008" OR "Sheth" "van de Weygaert" "2004" OR "Eisenstein" "1995" OR "Bond" "Myers" "1996") "void" "ellipsoidal" "tidal"`
13. `"Plancks 2013" OR "DEMNUni" "Omega_m" "Omega_cdm" "Omega_b" "sigma_8" "n_s" "h" "2401.14451" OR "1605.02024"`
14. `site:arxiv.org "void" "size function" ("ellipsoidal" OR "tidal") ("moving barrier" OR "Lagrangian to Eulerian")`
15. `"Pylians3" "void_library" "banerjee" "2016" OR "1606.06167" "void" algorithm`
16. `("void size function" OR "void abundance") ("2LPT" OR "tidal shear" OR "external tide" OR "grazing" OR "shallow core" OR "non-overlapping") ("excursion" OR "Verza")`
17. `site:arxiv.org "Verza" "2026" "void" ("tidal" OR "Eulerian" OR "Lagrangian" OR "small")`
18. Two additional queries (`("void-in-cloud"...)` and `site:arxiv.org ("void-in-cloud"...)`) returned `no summary returned from GenerateContent` errors.

---

## 3. Theoretical Formulation

### 3.1 Cosmology, Barrier, and Exact Conditional First-Crossing Walks
We adopt the exact massless-neutrino DEMNUni flat $\Lambda$CDM parameters ($\Omega_{\rm m}=0.32$, $\Omega_{\rm b}=0.05$, $\Omega_\Lambda=0.68$, $h=0.67$, $n_{\rm s}=0.96$, $A_{\rm s}=2.1265\times 10^{-9}$, $T_{\rm CMB}=2.7255\,\mathrm{K}$) with the EH98 baryon+CDM transfer function, yielding $\sigma_8(z=0) = 0.83718$. The top-hat covariance matrix is $C(R_1, R_2) = \int \frac{k^3 P(k)}{2\pi^2} W_{\rm TH}(kR_1) W_{\rm TH}(kR_2)\, d\ln k$ and $S(R) = C(R, R)$.

From Verza et al. (2024) Eqs. (17)–(18), the effective moving barrier is
$$B(\sigma) = \alpha\left[1 + (\beta/\sigma)^\gamma\right], \qquad \alpha = 0.517|\delta_{\rm v}| - 0.089, \quad \beta = 0.098|\delta_{\rm v}| + 0.103, \quad \gamma = 0.87.$$
At $\delta_{\rm v} = -0.623$ ($\delta_{\rm v}^{\rm E} = -0.409$ at $z=0$): $\alpha = 0.233091$, $\beta = 0.164054$, $\gamma = 0.87$.

Instead of inefficiently drawing unweighted walks and discarding rare high-$R_{\rm L}$ crossings, we use **exact Musso & Sheth conditional Gaussian sampling** at every bin midpoint $R_\times = R_{\rm L} \in [10.5, 67.5]\,h^{-1}\mathrm{Mpc}$ (58 bins, zero padding inside $[14, 78)$):
1. Condition $\mathbf{W}(r)$ (plus auxiliary points $R_{\rm L} \pm 0.01 R_{\rm L}$) on $W(R_{\rm L}) = B(R_{\rm L})$ via the exact Schur complement $\mu_{\rm cond}(r) = \frac{C(r, R_{\rm L})}{S(R_{\rm L})} B(R_{\rm L})$, $C_{\rm cond}(r_1, r_2) = C(r_1, r_2) - \frac{C(r_1, R_{\rm L})C(r_2, R_{\rm L})}{S(R_{\rm L})}$.
2. Retain draws satisfying $W(r) < B(r)$ for all $r > R_{\rm L}$, $W(R_{\rm L}+0.01 R_{\rm L}) < B(R_{\rm L}+0.01 R_{\rm L})$, and positive up-crossing slope $B'(R_{\rm L}) - W'(R_{\rm L}) > 0$.
3. Weight each retained walk by $w_j \propto B'(R_{\rm L}) - W'_j(R_{\rm L})$ (giving minimum $\mathrm{ESS} = 1766 / 2500$ across all 58 bins in baseline).
4. Rescale to physical Lagrangian profiles $\delta_{\rm L}(r)$ via Verza et al. (2024) Eqs. (21)–(22):
   $$\delta_{\rm L}(r) = -W(r)\frac{|\delta_{\rm v}|}{B(r)} \quad (r > R_{\rm L}), \qquad \delta_{\rm L}(r) = -\big(W(r) - B(R_{\rm L}) + |\delta_{\rm v}|\big) \quad (r \le R_{\rm L}).$$

### 3.2 Bond & Myers (1996) Homogeneous Ellipsoid with Exact Carlson $R_D$
In $y = \ln a$, each comoving semi-axis $a_i$ satisfies (BM96; `cosmology.py:bm96_evolve`):
$$\frac{d^2 a_i}{dy^2} + \left(2 - \tfrac{3}{2}\Omega_{\rm m}(a)\right)\frac{da_i}{dy} = -\tfrac{3}{2}\Omega_{\rm m}(a)\left(\tfrac{1}{2}\alpha_i \delta + t_i D(a)\right) a_i,$$
where $\delta = V_0 / (a_1 a_2 a_3) - 1$, $t_i = \lambda_i - \frac{1}{3}\sum_k \lambda_k$ is the traceless tidal shear, and the depolarization factors are evaluated to machine precision via Carlson's symmetric elliptic integral $R_D$:
$$\alpha_i = \frac{2}{3} a_1 a_2 a_3\, R_D(a_j^2, a_k^2, a_i^2), \qquad \sum_{i=1}^3 \alpha_i = 2.$$
(Setting $t_i = 0$ reproduces the isolated homogeneous spheroid of `arXiv:2607.08414`.)

### 3.3 Two-Scale Tidal Mapping Hierarchy (Zero Free Parameters)
For each Lagrangian walk $\delta_{\rm L}(r)$ and companion 5-component orthonormal traceless shear walk $s_a(r)$ ($a=1\dots 5$) with exact Gaussian covariance $\mathrm{Cov}(s_a(r_1), s_a(r_2)) = C(r_1, r_2)/5$ (so $q^2(r) = \sum_{a=1}^5 s_a(r)^2$ has $\mathbb{E}[q^2(r)] = S(r)$ and exact $\chi^2_5/5$ Doroshkevich marginal):
- **$T_1$ (`T1_prof`):** Spherical-evolution map shell-by-shell, $r_{\rm E}(r) = r[1 - \delta_{\rm L}(r)/C_{\rm sph}]^{C_{\rm sph}/3}$ ($C_{\rm sph}=1.615$, matching Verza+24 Table 1 to $\le 0.0019$ across all 7 thresholds). Find the largest Eulerian radius $R_{\rm E}$ where enclosed spherical-top-hat overdensity $\bar{\delta}_{\rm E}(<R_{\rm E})$ crosses below $\delta_{\rm v}^{\rm E} = -0.409$ (or $0$ if never).
- **$T_{2,\mathrm{bulk}}$ (`T2_bulk`):** Bulk single-scale BM96 shear shift at $R_{\rm L}$ only (no grazing profile walk).
- **$T_{2,\mathrm{int2LPT}}$ (`T2_int2LPT`):** $T_1$ plus BM96 lookup table $\Delta\delta_{\rm E}(\delta_{\rm L}(r), c_r(r) q(R_{\rm L}))$ where $c_r(r) = C(r, R_{\rm L})/S(R_{\rm L})$.
- **$T_{2,\mathrm{full5}}$ (`T2_full5`, zero $R_{\rm env}$):** $T_1$ plus BM96 lookup table $\Delta\delta_{\rm E}(\delta_{\rm L}(r), q_{\rm full5}(r))$ shell-by-shell:
  $$r_{\rm E}^{\rm T2}(r) = r_{\rm E}^{\rm mono}(r)\left[1 + \frac{\Delta\delta_{\rm E}(\delta_{\rm L}(r), q_{\rm full5}(r))}{1 + \delta_{\rm E}^{\rm mono}(r)}\right]^{-1/3}.$$
- **$T_{3,\mathrm{noT2}}$ (`T3_noT2`):** $T_1$ plus orthogonal external shear at $R_{\rm env} = 2 R_{\rm L}$ ($\sigma_{\rm orth}^2 = S(R_{\rm env}) - C(R_{\rm L}, R_{\rm env})^2/S(R_{\rm L})$), evolved via BM96 to axis ratios $(f_1, f_2, f_3) = (a_1, a_2, a_3)/\eta_{\rm sph}$, and intersected with sphere $B_{R_{\rm E}}$ via Gauss–Legendre quadrature over a per-void 24-point table of $F(u) = \mathrm{Vol}(B_u \cap E(f_1,f_2,f_3))/\mathrm{Vol}(B_u)$ (verified exact to $2.18\times 10^{-5}$).
- **$T_{3,\mathrm{full5,geom}}$ (`T3_full5_geom`):** $T_{2,\mathrm{full5}}$ plus *purely geometric* distortion $g_i = f_i/(f_1 f_2 f_3)^{1/3}$ ($\prod g_i = 1$, strictly zero volume double-counting with $T_2$).
- **$T_{3,\mathrm{full5}+\mathrm{ext}}$ (`T3_full5+ext`):** $T_{2,\mathrm{full5}}$ plus full $(f_1, f_2, f_3)$ BM96 orthogonal external ellipsoid intersection.

The Eulerian VSF follows number-conserving (with crushed voids $R_{\rm E}=0$ dropping out) convolution integrated with 10-point sub-bin quadrature inside each $1\,h^{-1}\mathrm{Mpc}$ $R_{\rm L}$ bin (eliminating bin-edge aliasing against $[28,31,34,37,40]$):
$$\frac{dn}{dR_{\rm E}}\Big|_{\mathrm{bin}\,[r_1,r_2)} = \frac{1}{r_2 - r_1}\int dR_{\rm L}\,\frac{dn_{\rm L}}{dR_{\rm L}}\, P\big(R_{\rm E}\in[r_1,r_2)\mid R_{\rm L}\big).$$
$dn_{\rm L}/dR_{\rm L}$ is inverted from the published Fig. 4 numerical $B(S)$ curve (`verza2024_fig4.json`) to isolate the Eulerian mapping cleanly from CAMB vs. EH98 multiplicity differences; we also test the analytical Verza+24 Eq. (16) directly in Sec. 5.

---

## 4. Exact Limiting Cases & Verification Tests

From `data/theory_limits.json` and `data/pm_tests.json`:

| Test | Computed | Exact / Reference | Error / Status |
|---|---|---|---|
| Carlson $R_D$ sphere $\alpha_i(1,1,1)$ | $2/3$ | $2/3$ | **`0.00e+00`** |
| Carlson $R_D$ sum $\sum \alpha_i$ (incl. $1:0.5:0.05$) | $2.0$ | $2.0$ | **`8.88e-16`** |
| Uniform flat top-hat ($q=0$, $t_{\rm orth}=0$, $R_{\rm L}=15$) | $R_{\rm E}=17.88534$ | $17.87995$ | ratio **`1.000301`** ($0.03\%$, $\delta_{\rm E}=-0.409$ vs $-0.40956$) |
| EdS ($\Omega_{\rm m}=1$) $O(\epsilon^2)$ $\delta^2$ coeff. ($a_0=0.002, \epsilon=0.005$) | $0.80613$ | $17/21 = 0.80952$ | $0.42\%$ ($O(\epsilon)$ residual) |
| EdS ($\Omega_{\rm m}=1$) $O(\epsilon^2)$ $q^2$ coeff. ($a_0=0.002, \epsilon=0.005$) | $0.19088$ | $4/21 = 0.19048$ | $0.21\%$ |
| EdS exact cycloid ($\delta_{\rm L}=-0.623$) | $\delta_{\rm E}=-0.409441$ | $-0.409375$ | **`6.61e-05`** |
| BM96 ODE `nstep`: $40 \to 80 \to 160 \to 320$ | $1.64822265 \to 1.64822505$ | — | $10^{-8}$ (`160` vs `320`) |
| `arXiv:2607.08414` isolated spheroid ($e_0=0.866$, oblate) | $\mu=0.530333,\ e_f=0.8088$ | $e_f\approx 0.808$ (Fig. 2) | $<0.1\%$ in $e_f$ |
| `arXiv:2607.08414` sweep $e_0 = 0.001 \to 0.900$ | oblate $\mu=0.527828 \to 0.531405$; prolate $\to 0.530275$ | insensitive to $e_0$ | $<0.7\%$ total variation |
| Verza+24 Table 1 ($C_{\rm sph}=1.615$ / BM96 vs tab.) | max $|\Delta\delta_{\rm E}| = 0.0019$ / $0.0014$ | 7 thresholds $-2.786\dots -0.388$ | exact to $\le 0.002$ |
| Musso–Sheth vs brute-force rejection ($R_{\rm L}=14.5,25.5,35.5$) | $\delta_{\rm L}(0.5R)$: $-1.046,-0.927,-0.859$; $\delta_{\rm L}(2R)$: $+0.018,-0.089,-0.094$ | BF: $-1.053,-0.910,-0.853$; $+0.005,-0.087,-0.095$ | agrees within MC SE |
| BBKS min-conditioned $\mathbb{E}[q^2]/S$ ($R_{\rm L}=14.5,25.5,35.5,45.5$) | $0.803, 0.817, 0.851, 0.891$ | $192^3$ PM: $0.916, 0.897, 0.848\text{--}0.869, 0.762\text{--}0.783$ | consistent (Gaussian vs top-hat) |
| PM $32^3$ linear plane-wave growth & 2LPT $-\nabla\cdot(D_2\Psi_2)/I_2$ | $1.00134$ / $0.42857128$ | $1.0$ / $3/7 = 0.42857143$ | $0.13\%$ / **$3.4\times 10^{-7}$** |

*(At fixed $\delta_{\rm E}=-0.409$, `T3_full5+ext` also cleanly recovers the spherical limit at high $z$; see Sec. 6.2.)*

---

## 5. Main Results vs. Verza et al. (2024) Fig. 4

Vector PDF extraction of `VSFtheo_mn0.008_z99_Eu_spherical_map_vs_z0_doublebox.pdf` gives exact integer void counts:
- **HR-DEMNUni** ($L=500$, edges `[14,17,22,29,36,43,50,57,64]`): $N = [483, 358, 206, 70, 40, 13, 6, 2]$
- **DEMNUni** ($L=2000$, edges `[28,31,34,37,40,45,50,57,64,71,78]`): $N = [3163, 2162, 1615, 1080, 1103, 514, 255, 52, 9, 1]$

### 5.1 Zero-Free-Parameter Model Ladder (18 bins, Poisson errors $\sigma_i = 1/\sqrt{N_i}$, `theory_main.json`)

| Model | $\chi^2_{\rm HR}$ (dof=8) | $\chi^2_{\rm STD}$ (dof=10) | Total $\chi^2$ (18 bins) | Note |
|---|---:|---:|---:|---|
| $M_0$ published spherical (Verza+24) | 228.8 | 875.7 | **1104.5** | Baseline ~40–50% excess |
| $T_{1,\mathrm{prof}}$ (FC profile, no shear) | 188.3 | 722.1 | 910.4 | Profile alone insufficient |
| $M_{2,\mathrm{vol}}$ (BM96 single-ellipsoid vol.) | 170.5 | 728.8 | 899.3 | $O(q^2)$ volume too small |
| $T_{2,\mathrm{bulk}}$ (2LPT at $R_{\rm L}$, bulk only) | 170.0 | 728.6 | 898.5 | Matches $M_{2,\mathrm{vol}}$ to $0.08\%$ |
| $T_{3,\mathrm{noT2}}$ (ext. $2R_{\rm L}$ only, no $T_2$) | 65.3 | 346.7 | 411.9 | External tide alone gets ~63% |
| $T_{2,\mathrm{int2LPT}}$ (scalar $c_r q(R_{\rm L})$) | 17.1 | 104.2 | 121.2 | Profile walk + 2LPT removes most excess |
| **$T_{2,\mathrm{full5}}$ (5-comp. $q(r)$, no $R_{\rm env}$)** | **15.8** | **88.6** | **104.4** | **$10.6\times$ drop, zero $R_{\rm env}$** |
| $T_{3,\mathrm{int}+\mathrm{ext}}$ (scalar + ext. $2R_{\rm L}$) | 13.0 | 62.9 | 75.8 | — |
| **$T_{3,\mathrm{full5,geom}}$ (pure geom., $\prod g_i=1$)** | **12.6** | **60.3** | **72.9** | **$15.2\times$ drop, zero vol. dbl-count** |
| **$T_{3,\mathrm{full5}+\mathrm{ext}}$ (full BM96 $2R_{\rm L}$)** | **14.6** | **59.2** | **73.8** | **$15.0\times$ drop** |

*(Analytical Eq. 16 sensitivity: `Eq16_M0` gives $424.0 + 861.8 = 1285.9$; `Eq16_T3f` gives $12.2 + 158.2 = 170.3$ — HR drops $34.8\times$, while STD retains the known small difference between analytical Eq. 16 and exact numerical $B(S)$.)*

### 5.2 Bin-by-Bin Residuals $(n_{\rm th}/n_{\rm sim}) - 1$

- **HR-DEMNUni** ($R_{\rm E} \in [14,64)$, edges `[14,17,22,29,36,43,50,57,64]`):
  - $M_0$: `+0.420, +0.486, +0.410, +0.571, +0.062, +0.137, -0.318, -0.606`
  - $T_{2,\mathrm{full5}}$: `-0.010, +0.111, +0.113, +0.295, -0.118, -0.050, -0.431, -0.672`
  - $T_{3,\mathrm{full5}+\mathrm{ext}}$: **`-0.128, +0.006, +0.029, +0.211, -0.163, -0.103, -0.463, -0.695`**
- **DEMNUni** ($R_{\rm E} \in [28,78)$, edges `[28,31,34,37,40,45,50,57,64,71,78]`):
  - $M_0$: `+0.383, +0.354, +0.214, +0.207, +0.120, +0.086, +0.026, -0.030, -0.338, -0.615`
  - $T_{2,\mathrm{full5}}$: `+0.115, +0.110, +0.006, +0.012, -0.076, -0.091, -0.143, -0.194, -0.466, -0.698`
  - $T_{3,\mathrm{full5}+\mathrm{ext}}$: **`+0.052, +0.040, -0.046, -0.051, -0.118, -0.142, -0.192, -0.248, -0.488, -0.714`**

Why does DEMNUni $[40, 64)$ ($R_{\rm L} \approx 34\text{--}54$) undershoot by $-11.8\%$ to $-24.8\%$? Because the VSF tail is exponentially steep ($d\ln n/d\ln R \sim -10$), even the small $\sim 1.4\%$ median radius contraction ($\mathrm{med}=0.986$) together with the $\sim 1.4\%$ crushed-void tail ($f_0 = 0.014$, $\mathrm{mean}=0.958$, vs. $f_0 = 0.000$ in $192^3$ PM at $R_{\rm L}=36.9$) shifts $dn/dR_{\rm E}$ down by $\sim 15\%$. Unconstrained 1D Cholesky walks lack the 3D local-minimum curvature constraint (Sec. 4 BBKS check shows $\mathbb{E}[q^2]/S = 0.80\text{--}0.89$) and non-overlapping center optimization, slightly over-producing high-$\nu$ shrinkage and crushed walks.

### 5.3 Forward-Traced Mapping vs. $192^3$ PM (`theory_main.json` & `pm_trace_192.json`)

Table 5.3a compares like quantities — mean, median, zero-radius fraction $f_0 = P(R_{\rm E}=0)$, and small-radius fraction $f_{<0.6} = P(R_{\rm E}/R_{\rm sph} < 0.6)$ — between the excursion-peak models and forward-traced $192^3$ PM voids ($L = 500\,h^{-1}\mathrm{Mpc}$, `seed=42`):

| $R_{\rm L}$ [$h^{-1}\mathrm{Mpc}$] | $T_1$ mean | $T_{2,\mathrm{bulk}}$ | $T_{2,\mathrm{full5}}$ mean ($f_0, f_{<0.6}$) | $T_{3,\mathrm{full5,geom}}$ | $T_{3,\mathrm{full5}+\mathrm{ext}}$ mean (med, $f_0$, $f_{<0.6}$) | $192^3$ PM $R_{\rm E,c}/R_{\rm E,s}$ mean (med, $f_0$, $f_{<0.6}$) |
|---:|---:|---:|---:|---:|---:|---:|
| 12.5 | 0.989 | 0.984 | 0.817 (0.092, 0.136) | 0.782 | 0.766 (0.897, 0.115, 0.167) | *11.78:* **0.757** (0.812, 0.058, 0.187) |
| 14.5 | 0.990 | 0.987 | 0.839 (0.079, 0.120) | 0.811 | 0.798 (0.918, 0.097, 0.143) | *14.82:* **0.823** (0.870, 0.034, 0.099) |
| 17.5 | 0.990 | 0.991 | 0.870 (0.059, 0.096) | 0.849 | 0.835 (0.936, 0.074, 0.119) | *17.90:* **0.845** (0.902, 0.044, 0.071) |
| 20.5 | 0.991 | 0.993 | 0.889 (0.051, 0.080) | 0.871 | 0.858 (0.949, 0.065, 0.099) | *21.26:* **0.877** (0.929, 0.023, 0.081) |
| 25.5 | 0.995 | 0.995 | 0.908 (0.039, 0.068) | 0.894 | 0.888 (0.963, 0.046, 0.080) | *25.53:* **0.897** (0.949, 0.009, 0.075) |
| 30.5 | 0.992 | 0.997 | 0.932 (0.029, 0.048) | 0.921 | 0.914 (0.973, 0.035, 0.060) | *31.00:* **0.914** (0.963, 0.036, 0.036) |
| 35.5 | 0.990 | 0.998 | 0.942 (0.019, 0.043) | 0.933 | 0.929 (0.978, 0.023, 0.051) | *36.88:* **0.959** (0.987, 0.000, 0.042) |
| 40.5 | 0.989 | 0.998 | 0.954 (0.016, 0.031) | 0.949 | 0.946 (0.982, 0.018, 0.035) | — |
| 45.5 | 0.994 | 0.999 | 0.967 (0.011, 0.023) | 0.961 | 0.958 (0.986, 0.014, 0.026) | — |
| 50.5 | 0.993 | 0.999 | 0.975 (0.007, 0.014) | 0.971 | 0.970 (0.989, 0.008, 0.017) | — |
| 55.5 | 0.994 | 0.999 | 0.980 (0.005, 0.011) | 0.977 | 0.977 (0.990, 0.005, 0.012) | — |

Table 5.3b compares additional shape diagnostics across the 7 PM radial bins — 10th and 90th percentiles ($p_{10}, p_{90}$), surviving-void mean $\mathbb{E}[x \mid x>0]$ where $x \equiv R_{\rm E}/(\eta_{\rm sph} R_{\rm L})$, fraction $f_{>1} = P(x>1)$, and the Kolmogorov–Smirnov ($D_{\rm KS}$) and Wasserstein-1 ($W_1$) distances between the $T_{3,\mathrm{full5}+\mathrm{ext}}$ and PM CDFs (`cdf_grid` step $0.005$):

| $R_{\rm L}$ ($T_3$ / PM $\bar{R}_{\rm L}$, $N_{\rm PM}$) | $p_{10}$ ($T_3$ / PM) | $p_{90}$ ($T_3$ / PM) | $\mathbb{E}[x\mid x>0]$ ($T_3$ / PM) | $f_{>1}$ ($T_3$ / PM) | $D_{\rm KS}$ ($W_1$) |
|---|---:|---:|---:|---:|---:|
| 12.5 / 11.78 (927) | 0.000 / 0.400 | 0.951 / 1.006 | 0.866 / 0.804 | 0.000 / 0.107 | 0.278 (0.095) |
| **14.5 / 14.82 (507)** | **0.231 / 0.608** | **0.957 / 1.008** | **0.884 / 0.852** | **0.000 / 0.120** | **0.253 (0.085)** |
| 17.5 / 17.90 (225) | 0.455 / 0.681 | 0.968 / 1.002 | 0.901 / 0.884 | 0.000 / 0.124 | 0.232 (0.054) |
| 20.5 / 21.26 (172) | 0.603 / 0.715 | 0.974 / 1.011 | 0.918 / 0.898 | 0.000 / 0.157 | 0.204 (0.050) |
| 25.5 / 25.53 (107) | 0.745 / 0.809 | 0.981 / 1.007 | 0.930 / 0.906 | 0.000 / 0.159 | 0.246 (0.035) |
| 30.5 / 31.00 (56)  | 0.895 / 0.828 | 0.986 / 1.016 | 0.947 / 0.948 | 0.000 / 0.268 | 0.285 (0.038) |
| 35.5 / 36.88 (24)  | 0.928 / 0.911 | 0.988 / 1.011 | 0.951 / 0.959 | 0.000 / 0.167 | 0.455 (0.041) |

**Mean agreement vs. distributional mismatch:**
- The $T_{3,\mathrm{full5}+\mathrm{ext}}$ **mean** agrees with $192^3$ PM across all 7 radial bins to $\le 0.030$ ($\le 0.025$ for $R_{\rm L} \le 31$; linearly interpolating $T_3$ to each PM bin's $\bar{R}_{\rm L}$ gives $\le 0.027$).
- However, comparing **like quantities** shows that the conditional distributions differ systematically across the small-void regime ($D_{\rm KS} = 0.204\text{--}0.455$, $W_1 = 0.035\text{--}0.095$; Fig. 2). Near $R_{\rm L} = 14.5\,h^{-1}\mathrm{Mpc}$ ($T_3$ at $R_{\rm L}=14.5$ vs. PM $[14,17)$ at $\bar{R}_{\rm L}=14.82$, $N=507$):
  - zero-radius fraction $f_0 = 0.097$ for $T_3$ vs. $0.034$ for PM (nearly $3\times$ higher in the model),
  - fraction below $0.6 R_{\rm sph}$: $f_{<0.6} = 0.143$ for $T_3$ vs. $0.099$ for PM,
  - median ratio: $0.918$ for $T_3$ vs. $0.870$ for PM,
  - quantiles: $p_{10} = 0.231$ vs. $0.608$ and $p_{90} = 0.957$ vs. $1.008$,
  - surviving-void mean $\mathbb{E}[x \mid x>0] = 0.884$ vs. $0.852$.
  Linearly interpolating $T_3$ to the exact PM bin mean $\bar{R}_{\rm L} = 14.82$ gives nearly identical values (mean $0.802$, median $0.920$, $p_{10}=0.249$, $p_{90}=0.959$, $f_0=0.094$, $f_{<0.6}=0.142$), confirming that the mismatch is not a bin-centering effect.
- **Why the means agree despite different shapes:** Decomposing $1 - \mathbb{E}[x]$ into four disjoint regions ($x=0$, $0<x<0.6$, $0.6\le x<1$, and $x\ge 1$) near $R_{\rm L}=14.5$ gives:
  - $T_{3,\mathrm{full5}+\mathrm{ext}}$: $1 - \mathbb{E}[x] = 0.202 = (+0.097)_{x=0} + (+0.027)_{0<x<0.6} + (+0.078)_{0.6\le x<1} + (0.000)_{x\ge 1}$ ($48\%$ from complete shattering $x=0$);
  - $192^3$ PM $[14,17)$: $1 - \mathbb{E}[x] = 0.177 = (+0.034)_{x=0} + (+0.034)_{0<x<0.6} + (+0.116)_{0.6\le x<1} + (-0.007)_{x\ge 1}$ ($19\%$ from $x=0$, $66\%$ from moderate bulk shrinkage in $0.6\le x<1$).
  Thus the mean agreement reflects partial cancellation between opposing distributional biases: $T_3$ retains a narrower, higher-median bulk peak close to $R_{\rm sph}$ while placing substantially more weight in complete/severe shattering ($f_0, f_{<0.6}$), whereas PM shifts the surviving bulk more broadly toward smaller radii with far fewer $R_{\rm E}=0$ voids.
- **PM sensitivity checks in $[14,17)$ (`pm_trace_192.json`):** (i) Lowering the minimum scan radius in `_find_RE_centered` from $3.0$ to $1.5\,h^{-1}\mathrm{Mpc}$ reduces PM $f_0$ further ($0.034 \to 0.018$) while leaving mean ($0.827$), median ($0.871$), and $f_{<0.6}$ ($0.097$) essentially unchanged. (ii) Normalizing PM voids by each void's continuous Lagrangian crossing radius $R_{\rm L,\mathrm{exact}}$ (mean $15.51\,h^{-1}\mathrm{Mpc}$, removing the $1\,h^{-1}\mathrm{Mpc}$ discrete finder-step bias where mean $\delta_{\rm L} = -0.693 < -0.623$) eliminates most of the PM $x>1$ tail ($f_{>1}: 0.120 \to 0.036$, $p_{90}: 1.008 \to 0.958$), **but** lowers the PM median further to $0.835$ and widens the CDF gap ($D_{\rm KS}=0.392$, $W_1=0.095$; $f_0=0.034$, $f_{<0.6}=0.108$; Fig. 2, right panel). (iii) An independent $192^3$ realization (`seed=101`, $N=456$, $\bar{R}_{\rm L}=14.81$) yields very similar statistics (mean $0.825$, median $0.863$, $p_{10}=0.628$, $p_{90}=1.021$, $f_0=0.026$, $f_{<0.6}=0.086$).
- **Diagnosing the origin of the distributional mismatch (`factorization_14_17`):** Applying the $T_1, T_2, T_3$ operators void-by-void directly to the 40-point spherical Lagrangian profiles $\delta_{\rm L}(r)$ and tidal tensors of the 507 real PM voids in $[14,17)$ (normalized by $R_{\rm L,\mathrm{exact}}$ so $T_1$ yields the spherical baseline `mean 0.996, med 0.998, f_0 0.002`, void-by-void correlation $r=+0.065$ vs. PM) separates two distinct sources of error:
  1. *1D walk ensemble vs. real 3D PM profiles:* On the real PM profiles and tides, $T_3$ predicts `mean 0.886, med 0.953, f_0 0.055, f_{<0.6} 0.073` ($r=+0.307$ vs. PM; replacing each void's actual shear with independent unconditioned shear gives `mean 0.873, med 0.949, f_0 0.063, f_{<0.6} 0.081, r=+0.332`, showing that the modest void-by-void correlation comes mainly from radial profile shallowness rather than individual shear realizations). On the identical 40-point radial grid, unconstrained 1D Musso–Sheth walks nearly double the shattered tail (`mean 0.791, med 0.918, f_0 0.106, f_{<0.6} 0.152`), demonstrating that 1D walks over-produce grazing/crushed profiles relative to 3D Pylians3 Lagrangian minima.
  2. *Fixed-center tracing, Eulerian center drift, and non-overlap:* On identical profiles and tides, the concentric-shell $T_3$ operator predicts less bulk shrinkage than fixed-`x_bulk` 3D PM (`med 0.953` vs. `0.835`, `mean 0.886` vs. `0.786`). Simultaneously, fixed-center PM tracing is sensitive to 3D void-center drift: re-centering each void on the local minimum of $\delta_{\rm E}$ smoothed at $R_{\rm sph}$ within $5.2\,h^{-1}\mathrm{Mpc}$ (mean shift $4.36\,h^{-1}\mathrm{Mpc}$) raises the PM `exRL` distribution to `mean 0.903, med 0.945, f_0 0.024, f_{<0.6} 0.053` ($p_{90}=1.050$), whereas 1-to-1 matching to the non-overlapping Eulerian Pylians3 catalog within $0.75 R_{\rm sph}$ lowers it to `mean 0.728, med 0.839, f_0 0.095, f_{<0.6} 0.243` (integer $R_{\rm L}$; `0.698, 0.787, 0.095, 0.258` in `exRL`) due to neighbor exclusion. Finally, although the $T_3$ ($R_{\rm L}=14.5$) and PM $[14,17)$ distributions differ sharply, their low-to-moderate power-law moments $\mathbb{E}[x^p]$ relevant to a steep VSF ($p=1,2,3,4,5$) happen to stay within $3.1\%$ ($T_3$: $0.798, 0.720, 0.656, 0.602, 0.554$ vs. PM: $0.823, 0.724, 0.651, 0.598, 0.559$).
- **Conclusion:** The forward-traced PM data support agreement of the **mean** radius ratio $R_{\rm E}/(\eta_{\rm sph} R_{\rm L})$, but the conditional distributions differ significantly (and arise from cancelling walk-ensemble and 3D-evolution/centering discrepancies); accordingly, this comparison does **not** show that the model quantitatively reproduces the PM shrinkage distribution or confirm the grazing-void shattering mechanism.

![VSF comparison vs Verza et al. 2024 Fig. 4](figures/fig1_vsf_verza2024.png)
![Mean and median mapping shift and conditional radius PDF/CDF near R_L=14.5 vs 192^3 PM](figures/fig2_mapping_and_grazing.png)

---

## 6. Independent PM N-Body Causal Tests & Convergence

### 6.1 Deterministic Tide Tests & $128^3$ Causal Ablations (`pm_tests.json`)
- **TEST 1 (correlated $\ell=2$ quadrupole, $N=64, L=200$, $R_{\rm L}=15$):** $t = (0, 0.25, 0.45, 0.65) \implies R_{\rm E} = (26.53, 28.90, 32.94, 36.77)\,h^{-1}\mathrm{Mpc}$ (strictly *grows*).
- **TEST 2 (uncorrelated external tide, uniform sphere):** $t = (0, 0.25, 0.45, 0.65) \implies R_{\rm E} = (15.60, 14.20, 12.03, 9.15)$ vs. BM96 shortest axis $a_1 = (17.88, 14.17, 11.51, 9.09)\,h^{-1}\mathrm{Mpc}$ (the $t=0$ offset, $15.60$ at $N=64$ / $16.03$ at $N=96$ vs. $17.88$, reflects sharp top-hat boundary smearing on the PM grid, without affecting the monotonic external-tide crushing match at $t=0.25\text{--}0.65$).
- **Stacked $192^3$ PM directional profiles** ($n_{\rm stack}=400$, $R_{\rm L}\in[12,20)$): at $r/R_{\rm L}=1.0$, $\delta_{\rm L}(\hat{\mathbf{e}}_1, \hat{\mathbf{e}}_2, \hat{\mathbf{e}}_3) = (-0.505, -0.205, +0.121)$ and $\delta_{\rm E} = (-0.296, -0.222, -0.178)$; at $r/R_{\rm L}=1.6$, $\delta_{\rm L} = (-0.419, +0.236, +0.684)$ and $\delta_{\rm E} = (-0.271, +0.235, +0.756)$.
- **Causal ablations ($128^3, L=500$, bins `[14,17,22,29,36,43,50]`):**
  - Full PM $z=0$: `+0.66, +0.23, +0.27, +0.36, +0.08, -0.13`
  - 2LPT $z=0$: `+0.69, +0.31, +0.35, +0.47, +0.25, +0.00`
  - 1LPT (Zel'dovich) $z=0$: `+0.78, +0.41, +0.33, +0.47, +0.05, -0.07`
  - 2LPT $z=1$ ($\delta_{\rm v}^{\rm E}=-0.287$): `+0.09, +0.12, +0.08, +0.37, +0.06, -0.10`
  - 2LPT smoothed $R_c=5$: `+0.20, +0.11, +0.31, +0.21, +0.07, -0.44`
  - 2LPT smoothed $R_c=9$: `+0.21, +0.19, +0.01, +0.26, -0.08, -0.12`
  - Constant barrier shift ($\delta_{\rm L} = -0.623 \to -0.700 \to -0.780$): `[14,17)` excess stays `+0.66 -> +0.70 -> +0.72` while `[36,43)` collapses `+0.08 -> -0.14 -> -0.49` (rules out a constant barrier shift).
- **OLS causal regression** ($N=1486$, $R_{\rm L}\in[12,30)$, $R^2=0.294$): single-variable correlations with $\Delta\delta_{\rm E} = \delta_{\rm E,PM}(\mathbf{x}_{\rm bulk}, R_{\rm E,sph}) - \delta_{\rm E,sph}(\delta_{\rm L})$ are $r(\delta_{\rm L,orth}(2R_{\rm L})) = +0.502$, $r(q_{\rm orth}^2(2R_{\rm L})) = +0.274$, $r(\delta_{\rm L,sub}^2) = +0.113$, and $r(q^2(R_{\rm L})) = +0.035$ (confirming same-scale internal shear is screened by its $\ell=2$ quadrupole while orthogonal external shear and overdensity drive bulk crushing).
- **Deep-threshold caveat (2LPT breakdown):** Across Verza+24 Table 1 thresholds (`PM` vs `2LPT`, first 4 bins), `2LPT` tracks `PM` for $\delta_{\rm v}^{\rm E} = -0.294$ to $-0.497$, but badly over-expands at deep $\delta_{\rm v}^{\rm E} = -0.702$ (`PM: +0.40, +0.02, +0.29` vs `2LPT: +2.11, +2.02, +5.75`); full PM is required for deep voids.

![Deterministic tide tests, 192^3 directional quadrupole, and causal ablations](figures/fig3_tide_physics_and_pm.png)

### 6.2 Theory & PM Convergence Tables (+1 Step Beyond Baseline)

**Theory grid convergence (`theory_conv.json`; $R_{\rm env}=2 R_{\rm L}$, `seed=2026`):**

| Case | $(n_R, n_{\rm keep}, n_{R_{\rm scan}}, n_{\rm ang})$ | $T_3/R_{\rm sph}$ @(14.5, 25.5, 35.5, 45.5) | $T_{2,\mathrm{full5}}\ \chi^2$ | $T_{3,\mathrm{geom}}\ \chi^2$ | $T_{3,\mathrm{full5}+\mathrm{ext}}\ \chi^2$ (HR+STD) |
|---|---|---|---:|---:|---:|
| coarse | (64, 600, 31, 8) | (0.8032, 0.8849, 0.9257, 0.9507) | 83.6 | 79.4 | 87.5 (14.1+73.4) |
| medium | (96, 1200, 45, 12) | (0.7937, 0.8796, 0.9267, 0.9586) | 85.1 | 68.6 | 71.5 (12.7+58.7) |
| **baseline** | **(128, 2500, 61, 14)** | **(0.7982, 0.8876, 0.9290, 0.9581)** | **104.4** | **72.9** | **73.8 (14.6+59.2)** |
| **plus1** | **(192, 3000, 81, 18)** | **(0.7897, 0.8931, 0.9326, 0.9607)** | **116.4** | **75.9** | **72.9 (15.3+57.6)** |

Note transparently that $T_{2,\mathrm{full5}}\ \chi^2$ drifts upward from $83.6 \to 116.4$ as $n_R$ resolves finer small-scale sub-void fluctuations in the 1D Cholesky walk, whereas $T_{3,\mathrm{full5}+\mathrm{ext}}$ is stable ($71.5 \to 73.8 \to 72.9$; `baseline` $\to$ `plus1` mean-radius shifts $\le 0.0085$). Boundary pinning in `baseline` and `plus1` is `pin_hi = 0.0000`, `pin_lo <= 0.0008` (`[0.05, 2.50]` wide-scan test: `pin_lo = pin_hi = 0.0000`, $\chi^2 = 80.0$).

**Additional sensitivities (`theory_conv.json`):**
- **4-seed MC variance** ($n_{\rm keep}=1200$): seeds `101, 202, 303, 2026` give $\chi^2_{\rm TOT} = 82.1, 77.3, 68.9, 76.4$ (mean $76.15 \pm 2.73$ SEM; HR $15.74 \pm 1.10$, STD $60.40 \pm 2.38$).
- **$R_{\rm env}$ sensitivity** ($n_{\rm keep}=1200$, identical seed): $R_{\rm env}/R_{\rm L} = 1.5, 2.0, 2.5, 3.0, 4.0 \implies \chi^2_{\rm TOT} = 78.4, 76.4, 75.5, 78.4, 90.5$ (flat over $1.5\text{--}3.0$; rises only at $4.0$ where external shear decorrelates from the void wall).
- **$\sigma_8 = 0.830$ (Planck 2013 vs. EH98 $0.83718$):** $\chi^2_{\rm HR}=14.6$, $\chi^2_{\rm STD}=65.0$, total $79.6$.
- **High-$z$ recovery of the spherical limit** ($T_3/R_{\rm sph}$ at $R_{\rm L}=14.5, 25.5, 35.5$):
  - Fixed $\delta_{\rm E}=-0.409$: $z=0.0$ $(0.789, 0.889, 0.934) \to z=0.5$ $(0.846, 0.921, 0.957) \to z=1.0$ $(0.878, 0.952, 0.979) \to z=2.0$ **$(0.935, 0.987, 0.995)$**.
  - Fixed $\nu$ ($\delta_{\rm v}=-0.623 D(z)$): $z=0.0$ $(0.786, 0.884, 0.930) \to z=1.0$ $(0.862, 0.912, 0.937) \to z=2.0$ $(0.893, 0.940, 0.947)$.
- **Threshold scaling at $z=0$:** $\delta_{\rm v}^{\rm E} = -0.294 \to -0.702$ gives $T_3/R_{\rm sph}@(14.5,25.5,35.5) = (0.773,0.873,0.909) \to (0.874,0.974,0.988)$ (deeper voids are rarer and closer to spherical).

**PM N-body convergence (`pm_conv.json`, $N_{\rm L,sph}/N_{\rm E} - 1$):**

| Run | $\Delta x$ [$h^{-1}\mathrm{Mpc}$] | $P_{\rm E}/P_{\rm lin}$ | `[14,17)` | `[17,22)` | `[22,29)` | `[29,36)` | `[36,43)` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `N128_L500_20st_s42` | 3.91 | 0.925 | +0.60 | +0.26 | +0.26 | +0.36 | +0.14 |
| `N128_L500_40st_s42` | 3.91 | 0.939 | +0.66 | +0.23 | +0.27 | +0.36 | +0.08 |
| `N128_L500_80st_s42` | 3.91 | 0.943 | +0.64 | +0.24 | +0.26 | +0.36 | +0.08 |
| `N128_L500_40st_s101` | 3.91 | 0.982 | +0.43 | +0.24 | +0.42 | +0.20 | +0.05 |
| `N192_L500_40st_s42` | 2.60 | 0.950 | +0.40 | +0.31 | +0.37 | +0.32 | +0.05 |
| **`N256_L500_40st_s42`** | **1.95** | **0.999** | **+0.56** | **+0.39** | **+0.26** | **+0.21** | **+0.02** |

`N192_L1000_40st_s42` ($\Delta x=5.21$, $P_{\rm E}/P_{\rm lin}=0.938$) yields 6-Mpc-paired residuals `[28,34): +0.275`, `[34,40): +0.218`, `[40,45): +0.068`, `[45,50): +0.3125` (raw 3-Mpc bins oscillate `+0.53, -0.10, +0.41, -0.02` due to $1\,h^{-1}\mathrm{Mpc}$ discrete finder-step aliasing against integer bin edges).

![Convergence, redshift scaling, and PM resolution checks](figures/fig4_convergence_and_scaling.png)

---

## 7. Weakest Step, Scope & Open Questions

- **Weakest step:** First, the conditional $R_{\rm E}/(\eta_{\rm sph} R_{\rm L})$ distribution predicted by $T_{3,\mathrm{full5}+\mathrm{ext}}$ differs markedly from forward-traced $192^3$ PM voids (Sec. 5.3: near $R_{\rm L}=14.5\,h^{-1}\mathrm{Mpc}$, $f_0 = 0.097$ vs. $0.034$, $f_{<0.6} = 0.143$ vs. $0.099$, median $0.918$ vs. $0.870$, $D_{\rm KS}=0.253$), so the close agreement in the mean radius ratio reflects partial cancellation between a heavier zero-radius/small-radius tail and a narrower, higher-median bulk peak rather than confirmation of grazing-void shattering. Second, unconstrained 1D Cholesky first-crossing walks (with Verza+24 Eqs. 21–22 rescaling and independent Doroshkevich shear) omit the 3D local-minimum curvature conditioning ($\mathbb{E}[q^2]/S \approx 0.80\text{--}0.89$ at BBKS minima vs. $1.00$ used here) and Banerjee–Dalal non-overlapping center optimization; together with the simplified shell-by-shell BM96 $\Delta\delta_{\rm E}(d_{\rm L}, q)$ lookup ($p=0$ slice) and fixed $R_{\rm env} = 2 R_{\rm L}$ in $T_3$, this likely drives both the $+0.211$ residual at HR `[29,36)` (Poisson $1\sigma = 0.120$) and the $-11.8\%$ to $-24.8\%$ undershoot at DEMNUni `[40,64)` ($\chi^2_{\rm STD} = 59.2$).
- **Scope:** Dark-matter density field only, non-overlapping spherical-underdensity (Banerjee & Dalal 2016 / Pylians3 `mode=1`) voids, massless-$\nu$ flat $\Lambda$CDM, compared directly to the single published Verza+24 Fig. 4 ($\delta_{\rm v}^{\rm E}=-0.409, z=0$) plus our $128^3\text{--}256^3$ PM simulations.
- **Still open (`still_open`):**
  1. Reproducing the full conditional $P(R_{\rm E}/R_{\rm sph} \mid R_{\rm L})$ distribution measured in 3D simulations (lowering the excess $f_0$ and $f_{<0.6}$ tail while capturing the lower bulk median and broader surviving-void shrinkage), and establishing the true 3D physical mechanism behind the bulk shift.
  2. Conditioning the 5-component shear walks on the full 3D local-minimum Hessian ($H_{kl} \succ 0$) and explicit non-overlapping void-in-void/exclusion geometry to eliminate the $-12\%$ to $-25\%$ undershoot at $R_{\rm E} \in [40, 64)\,h^{-1}\mathrm{Mpc}$.
  3. Replacing the single external shell $R_{\rm env} = 2 R_{\rm L}$ with a continuous radial tidal profile $\bar{s}_{ij}^{\rm orth}(r)$ (eliminating the mild $R_{\rm env}$ choice altogether).
  4. Validation against full TreePM/DEMNUni catalogs across multiple thresholds ($\delta_{\rm v}^{\rm E}=-0.3$ to $-0.8$), higher redshifts ($z=0.5\text{--}2$), massive-neutrino cosmologies, and biased galaxy/halo tracers in redshift space.

---

## 8. Exact Reproduction Command

Strictly single-core (`< 1.5 GB` RAM, zero external dependencies beyond `requirements.txt`, run from the submission directory):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -u tidal_mapping.py --mode limits   # ~10 s
python3 -u tidal_mapping.py --mode main     # ~2.5 min
python3 -u tidal_mapping.py --mode conv     # ~15 min
python3 -u pm_nbody.py --mode tests         # ~4.3 min
python3 -u pm_nbody.py --mode trace         # ~5.0 min (seed=42 trace + [14,17) sensitivity, factorization & seed=101 check)
python3 -u pm_nbody.py --mode conv          # ~8.6 min
python3 -u make_figures.py                  # ~5 s
```

Files in the submission folder: `cosmology.py`, `verza_data.py`, `tidal_mapping.py`, `pm_nbody.py`, `make_figures.py`, `requirements.txt`, `solution.md`, `result.json`, `ISSUE.md`, `RESPONSE.md`, `data/{verza2024_fig4.json, theory_limits.json, theory_main.json, theory_conv.json, pm_tests.json, pm_trace_192.json, pm_conv.json}`, `figures/{fig1_vsf_verza2024.png, fig2_mapping_and_grazing.png, fig3_tide_physics_and_pm.png, fig4_convergence_and_scaling.png}`.
