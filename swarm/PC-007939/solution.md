# Effect of Dielectric Anisotropy of Confined Aqueous Electrolytes on Force-Derived Screening Lengths (PC-007939)

## 1. Main Verdict and Executive Summary

**Verdict: `result`** (complete analytical and numerical resolution within the stated continuum, one-loop variational, and bulk/slit correlation-closure model classes; see Section 8 for exact scope and remaining open questions beyond these models).

**Short answer:** **Within the tested continuum, one-loop variational, and $k_\parallel=0$ correlation-closure models, confinement-induced dielectric anisotropy of water ($\varepsilon_\perp \neq \varepsilon_\parallel$) cannot explain anomalous underscreening ($\lambda_{\text{app}}/\lambda_D \sim (a/\lambda_D)^3$, yielding $\lambda \sim 1\text{--}10\,\text{nm}$ at $1\text{--}4\,\text{M}$).** In fact, every standard continuum and nonlocal mechanism driven by reduced perpendicular permittivity $\varepsilon_\perp$ *shortens* the decay length (or leaves its asymptotic value strictly equal to the bulk Debye length $\lambda_D(c_r)$), while keeping $\varepsilon_\parallel$ bulk-like strongly suppresses both the force prefactor and the Born salt-expulsion penalty that would otherwise lengthen $\lambda$ in an *isotropic* low-dielectric slab.

Specifically, we establish five quantitative results across dilute to concentrated aqueous 1:1 electrolytes ($c_r = 0.01\text{--}4.0\,\text{M}$ NaCl with Gavish–Promislow bulk permittivity $\varepsilon_b(c_r)$, plus KCl/NaI/KI checks at $3.0\,\text{M}$ and fixed-$\varepsilon_b = 78.54$ controls) and gap widths $h = 1.0\text{--}20\,\text{nm}$:

1. **Exact 1D mean-field PB theorem ($\varepsilon_\parallel$ drops out; localized $\varepsilon_\perp(z)$ leaves asymptotics invariant):** For any planar slit with localized interfacial profile $\varepsilon_\perp(z; h) = \varepsilon_b$ outside zones of width $\delta$ from each wall ($h > 2\delta$), $\varepsilon_\parallel(z)$ cancels identically (`max_abs_diff = 0.0`). By exact grand-potential differentiation (verified against central finite differences to $\le 3.0\times 10^{-4}$ relative error for both constant charge [CC] and constant potential [CP]), $\Pi(h) = 2 k_B T n_r [\cosh(\beta e \phi_m(h)) - 1]$. The interfacial profile only shifts the amplitude and effective gap ($h \to h - 2\delta_\perp^S$ for an ion-excluding Stern layer); it leaves $\lambda_{\text{app}}(h) \equiv -(d\ln\Pi/dh)^{-1} \to \lambda_D$ strictly unchanged as $h \to \infty$, and *shortens* $\lambda_{\text{app}}(h)$ at finite $h$ relative to bare CC/CP (e.g., at $0.1\,\text{M}$, $\lambda_{\text{app}}/\lambda_D = 0.955$ over $2\text{--}6\,\text{nm}$ for graphene $\delta_\perp^S = 0.150\,\text{nm}$ vs $0.968$ bulk CC; $0.848$ for Fumagalli $h_i = 0.71\,\text{nm}$ dead layer).
2. **Naive gap-averaged substitution $\varepsilon_r \to \varepsilon_\perp^{\text{eff}}(h)$ has the wrong sign *and* violates thermodynamics:** Replacing $\varepsilon_\perp$ throughout the gap by the EMT capacitor average $\varepsilon_\perp^{\text{eff}}(h) = h / [2\delta_\perp^S + (h - 2\delta_\perp^S)/\varepsilon_b]$ strictly *shortens* $\lambda_{\text{app}}(h)$ at every $h > 0$ (e.g., at $0.1\,\text{M}$ CC, $\lambda_{\text{app}}/\lambda_D = 0.463\text{--}0.703$ at $h=2\text{--}6\,\text{nm}$ for graphene and $0.346\text{--}0.555$ for Fumagalli), and introduces a severe electrostrictive discrepancy $|\Pi_{\text{mid}} - (-\partial(\Omega/A)/\partial h)|/\Pi_{\text{mid}} = 306\text{--}307$ at $0.1\,\text{M}, h=3\,\text{nm}$.
3. **Exact 3D anisotropic one-loop variational PB (where $\varepsilon_\parallel(z)$ enters crucially):** Solving the coupled self-consistent anisotropic Green's function $\hat{G}(k; z, z')$ with wall permittivity $\varepsilon_w \in \{4, \varepsilon_b, \infty\}$, local anisotropic Born solvation, and the exact Wang (2010) variational stress tensor (verified against $-\partial F_{\text{VPB}}/\partial h$ to $1.55\times 10^{-3}$ relative error, versus a $12\times$ error if the double-counting term $+c_{\text{tot}}(0) u_{\text{img}}(0)$ is omitted):
   - For MD-parameterized localized profiles (graphene $\delta_\perp^S = 0.150\,\text{nm}$, illustrative silica-scale dead layer $\delta_\perp^S \approx 0.148\,\text{nm}$, Fumagalli $h_i = 0.71\,\text{nm}$ with ion exclusion), keeping $\varepsilon_\parallel(z)$ bulk-like shifts the **force amplitude** substantially ($-20\%$ to $-68\%$ relative to an isotropic dead layer at $0.1\text{--}1.0\,\text{M}$, and reduces the zero-frequency Lifshitz–vdW attraction by $17\text{--}38\%$ at $2\text{--}6\,\text{nm}$), **but shifts the far-field decay length by $\le 1.21\%$** (converging to $0.999\text{--}1.000\,\lambda_D$ in exact constant-$\Delta z$ scans at $0.1\text{--}0.3\,\text{M}$, and $1.008\,\lambda_D$ by $h = 3.8\text{--}4.2\,\text{nm}$ for Fumagalli at $1.0\,\text{M}$, where `M3` vs `M3b` differ by $1.21\%$ over $3.0\text{--}4.2\,\text{nm}$ and $0.14\%$ over $3.8\text{--}4.2\,\text{nm}$). *(Note: 1-loop weak-coupling $g = \kappa_D\ell_B$ exceeds $1$ for $c_r \ge 0.3\,\text{M}$, reaching $7.81\text{--}10.49$ at $3\text{--}4\,\text{M}$, so 1-loop VPB is formally uncontrolled at high salt; see Sections 5.2 and 8.)*
   - For a *hypothetical* uniform anisotropic gap ($\varepsilon_\perp = 20, \varepsilon_\parallel = \varepsilon_b$, $h \to \infty$), our exact prolate-spheroid Born formula gives $\beta\Delta\mu_{\text{Born}} \approx +1.00$ (only logarithmic growth in $\varepsilon_\parallel/\varepsilon_\perp$ because field lines escape laterally!), yielding **shortening** ($\lambda_{\text{app}}/\lambda_D = 0.795$ at $0.1\,\text{M}$ and $0.729$ at $1.0\,\text{M}$), in stark contrast to the isotropic $\varepsilon = 20$ control ($\beta\Delta\mu_{\text{Born}} = 5.34\text{--}5.63$, giving $99.95\%$ desalination and $\lambda_{\text{app}}/\lambda_D = 3.62\text{--}5.92$). Raising $\varepsilon_\parallel$ further to $160$ ("super-permittivity") reverses $\Delta\mu_{\text{Born}} < 0$, draws salt in, and shortens $\lambda_{\text{app}}/\lambda_D$ to $0.40\text{--}0.48$.
   - When ions are allowed to enter an anisotropic Fumagalli dead layer ($\varepsilon_{\perp,i}=2.1, \varepsilon_{\parallel,i}=\varepsilon_b$, $z_{\text{excl}}=0.125\,\text{nm}$, Born-only without point-ion DH collapse), $\beta\Delta\mu_{\text{Born}} \approx +2.8$ permits counterion entry, over-screening the wall charge and causing a sign flip from net attraction at $h=2\text{--}3\,\text{nm}$ to very weak repulsion ($\Pi/\Pi_{\text{iso}} \approx 0.04$) at $h=4\text{--}8\,\text{nm}$ with transient $\lambda_{\text{fit}}/\lambda_D = 1.092$, whereas the isotropic dead layer ($\beta\Delta\mu_{\text{Born}} \approx 70$) stays purely repulsive with $\lambda_{\text{fit}}/\lambda_D = 0.970$.
4. **Beyond-mean-field anisotropic correlations (MSA, shell-Coulomb, BSK, nonlocal solvent, and anisotropic Bjerrum pairing) in the extreme gap-wide upper bound:** Even if $\varepsilon_\perp = 4, \varepsilon_\parallel = \varepsilon_b$ filled the *entire* slit:
   - Exact prolate-spheroid Born + DH shifts sign only above a critical concentration ($c_r \ge 2.0\,\text{M}$ for NaCl, $a_B = 0.1845\,\text{nm}$), giving modest lengthening $\lambda_{D,\text{in}}/\lambda_D = 1.299$ at $3.0\,\text{M}$ ($0.184\,\text{nm}$) and $1.490$ at $4.0\,\text{M}$ ($0.173\,\text{nm}$), vs $\sim 10^7\times$ for isotropic $\varepsilon = 4$!
   - Waisman–Lebowitz anisotropic MSA ($k_\parallel = 0$ channel) with Born expulsion **shortens** relative to $\lambda_D$ for all four salts at $3.0\,\text{M}$: $\lambda_s/\lambda_D = 0.787$ (NaCl), $0.737$ (KCl), $0.937$ (NaI), $0.883$ (KI). Without Born expulsion, $\lambda_s/\lambda_D$ rises only to $1.49\text{--}2.16$ ($0.25\,\text{nm}$ for NaCl at $3.0\,\text{M}$).
   - Nonlocal solvent coupling (Behjatian, Blossey & Krishnan 2025, `arXiv:2410.23920`, $\xi_\perp = 0.3\,\text{nm}$) *shortens* when $\varepsilon_\perp$ decreases, because $\lambda_p = \xi_\perp\sqrt{\varepsilon_\perp/\varepsilon_\infty}$ shrinks (at $1.0\,\text{M}$: $4.063 \to 2.204 \to 0.244\,\lambda_D$ for $\varepsilon_\perp = 67.3 \to 20 \to 4$).
   - Exact 3D anisotropic Bjerrum ion pairing (capturing the in-plane correlation amplification of dos Santos & Levin 2026, `arXiv:2607.23812`) with Debye screening gives at gap-wide $\varepsilon_\perp = 4$: with fixed $c_{\text{in}}$ screening, $\lambda_{D,\text{free}} = 2.44\,\lambda_D = 0.34\,\text{nm}$ ($3.0\,\text{M}$) and $2.90\,\lambda_D = 0.34\,\text{nm}$ ($4.0\,\text{M}$); with **self-consistent** free-ion screening ($\tilde{\kappa} = \kappa_D\sqrt{\alpha_f c_{\text{in}}/c_r}$), $\lambda_{D,\text{free}} = 2.08\,\lambda_D$ ($0.585\,\text{nm}$ at $1\,\text{M}$), $3.44\,\lambda_D$ ($0.636\,\text{nm}$ at $2\,\text{M}$), $5.41\,\lambda_D$ ($0.765\,\text{nm}$ at $3\,\text{M}$), and $7.88\,\lambda_D$ ($0.916\,\text{nm}$ at $4\,\text{M}$)—still $2.8\text{--}3.5\times$ smaller than anomalous $p=3$ scaling ($2.15\text{--}3.17\,\text{nm}$ for $a = 0.35\,\text{nm}$ at $3\text{--}4\,\text{M}$), and this core enhancement disappears completely for $h > 2\,\text{nm}$ when local water permittivity recovers to bulk beyond $\sim 1\,\text{nm}$.
5. **Bottom line:** Realistic interfacial dielectric anisotropy strongly reshapes interfacial ion density, double-layer prefactors ($0.25\times$ to $2.4\times$ changes purely from $\varepsilon_\parallel$), and short-range ($h \lesssim 3\,\text{nm}$) forces/sign reversals, **but cannot produce anomalous underscreening at SFA/AFM gaps $h = 2\text{--}20\,\text{nm}$**.

---

## 2. Literature Context (Opened Primary Sources Only)

- **Elliott et al. (2024)**, *Chem. Phys. Lett.* **843**, 141190 (open bitstream from ANU repository): Sec. 5.4 poses PC-007939, noting that effective $\varepsilon_\perp(h)$ stays reduced for $h < 100\,\text{nm}$ (citing Fumagalli et al. 2018 and Motevaselian & Aluru 2020) and is omitted when computing $\lambda_D$ in SFA/AFM studies. Sec. 5.5 reviews ion-pairing arguments and notes they are insufficient in bulk electrolytes.
- **Stärk, Stooß, Loche, Bonthuis, Netz & Schlaich (2025/2026)**, `arXiv:2512.07548`: Re-derives the planar Green–Kubo relations, explicitly notes that $\nabla\cdot\mathbf{D} = 0$ restricts strict local $\varepsilon_\perp^{-1}(z)$ to ion-free systems (Sec. 2.2), and demonstrates that simulated TIP4P/$\epsilon$ and SPC/E water in graphene slits recovers bulk-like permittivity beyond $\sim 1\,\text{nm}$ from each wall. Reports asymptotic interfacial dielectric shifts (Table `shifts_materials` and Sec. V.B/V.D): graphene $\delta_\perp^w = 0.40 \pm 0.07\,\text{\AA}$, $\delta_\perp^S = 1.50\,\text{\AA}$, $\delta_\parallel^w = 1.92 \pm 0.09\,\text{\AA}$, $\delta_\parallel^S = -0.06\,\text{\AA}$; uncharged silica $\delta_\perp^w = 0.8\,\text{\AA}$ ($1.4\,\text{\AA}$ with surface polarization); hydrophilic diamond $\delta_\perp^w = -0.3\,\text{\AA}$, $\delta_\parallel^w = -0.2\,\text{\AA}$; and quotes the Fumagalli et al. (2018) dead-layer fit ($h_i \approx 7.1\,\text{\AA}$ per wall, $\varepsilon_{\perp,i} = 2.1$). Does *not* compute electrolyte disjoining pressure $\Pi(h)$ or $\lambda_{\text{app}}(h)$.
- **dos Santos & Levin (2026)**, *J. Chem. Phys.* (`10.1063/5.0345366`; `arXiv:2607.23812`): MC simulations of coarse-grained 1:1 electrolyte in a fixed $L = 1\,\text{nm}$ slit with uniform $\mathrm{diag}(\varepsilon_\parallel, \varepsilon_\parallel, \varepsilon_\perp)$ ($\varepsilon_\parallel = 78.54$, $\varepsilon_\perp = 78.54, 20, 4$). Derives the stretched-coordinate mapping $\tilde{z} = \sqrt{\varepsilon_\parallel/\varepsilon_\perp}\,z$, $\varepsilon_{\text{eff}} = \sqrt{\varepsilon_\parallel \varepsilon_\perp}$, self-image energy $U_{\text{self}}(d) = \gamma q^2/(4\varepsilon_\parallel d)$, and enhanced in-plane pair potential $q_i q_j / (\sqrt{\varepsilon_\parallel\varepsilon_\perp}\,\rho_{ij})$. Does *not* map $\Pi(h)$ or $\lambda_{\text{app}}(h)$ across variable $h$ or use spatially varying profiles.
- **dos Santos, He & Netz (2026)**, `arXiv:2612.14999`: GCMC of the primitive model with isotropic Gavish–Promislow $\varepsilon_b(c_r)$ (Table 1 parameters for NaCl, KCl, NaI, KI; $\varepsilon_w = 4$ silica surfaces; $\sigma = -0.088\,e/\text{nm}^2$ at $0.3\,\text{M}$ and $-0.25\,e/\text{nm}^2$ at $3.0\,\text{M}$). Shows low-$\varepsilon_w$ walls deplete confined salt while enhancing surface pressure. Does *not* include solvent dielectric anisotropy.
- **Behjatian, Blossey & Krishnan (2025)**, *J. Chem. Phys.* **162**, 064901 (`arXiv:2410.23920`): Isotropic scalar nonlocal electrostatics with correlation length $\xi$ and $\lambda = \xi\sqrt{\theta}$, giving double-exponential screening modes $\kappa_\pm$. Does *not* treat uniaxial slit tensors $\varepsilon_\perp(z) \neq \varepsilon_\parallel(z)$.
- **Tilger et al. (2026)**, `arXiv:2603.08326`: CP-AFM experiments on aqueous $\text{LaCl}_3$ showing apparent $p = 3$ scaling tails emerge when probe radius $R$, equilibration time $t$, and approach speed $v$ converge toward SFA conditions, accompanied by structural oscillations. Does not measure or isolate $\varepsilon_\perp(h)$.
- **de Souza, Kornyshev & Bazant (2022)**, *J. Chem. Phys.* **156**, 244705 (`arXiv:2204.07213`): Dipolar shell continuum theory predicting an interfacial anisotropic dielectric tensor and oscillatory hydration forces; does not compute $\lambda_{\text{app}}(h)$ across $1\text{--}20\,\text{nm}$ for concentrated salt with MD-parameterized profiles.
- **Other cited works checked via abstracts/summaries only** (not quoted beyond problem metadata / search summaries): Yang et al., *PRL* **131**, 118201 (2023); Jäger et al., *Faraday Discuss.* (`10.1039/d3fd00043e`, 2023); Hamza et al., *MRS Commun.* (`10.1557/s43579-026-01037-3`, 2026); Behjatian & Krishnan, *JCP* **165**, 044704 (`10.1063/5.0342582`, 2026); Baker et al., `arXiv:2408.15685` / *JCIS* **709**, 139953 (2026). None computes force-derived $\lambda_{\text{app}}(h)$ with realistic spatially varying anisotropic $\varepsilon_\perp(z), \varepsilon_\parallel(z)$ across SFA/AFM gaps.

---

## 3. Physical Parameters and Dielectric Profile Models

All calculations use $T = 298.15\,\text{K}$ and exact SI constants. Bulk salt-dependent permittivity uses the Gavish–Promislow model with Table 1 parameters from `arXiv:2612.14999` ($\varepsilon_w = 78.54$; NaCl: $d = 0.249\,\text{nm}$, $\varepsilon_{\text{ms}} = 27.9$, $|\alpha_p| = 11.59\,\text{M}^{-1}$, and Table 1 symbol `a_B` denoting mean Born *diameter* $d_B = 0.369\,\text{nm}$, so mean Born radius $a_B = d_B/2 = 0.1845\,\text{nm}$):
$$\varepsilon_b(c_r) = \varepsilon_w - (\varepsilon_w - \varepsilon_{\text{ms}})\, L\!\left(\frac{3|\alpha_p| c_r}{\varepsilon_w - \varepsilon_{\text{ms}}}\right), \qquad L(x) = \coth x - \frac{1}{x}.$$
*(Sign-convention note: Table 1 of `arXiv:2612.14999` lists $\alpha_p < 0$, while their Eq. (gavish) subtracts $(\varepsilon_w - \varepsilon_{\text{ms}}) L(x)$ with odd $L(x)$; taking $|\alpha_p|$ yields decreasing $\varepsilon_b(c_r)$ and reproduces their stated $\kappa_r^{-1} = 0.14\,\text{nm}$ at $3.0\,\text{M}$ NaCl: $\varepsilon_b = 50.812$, $\lambda_D = 0.14130\,\text{nm}$.)*

| $c_r$ [M] (NaCl) | $\varepsilon_b(c_r)$ | $\ell_B$ [nm] | $\lambda_D(c_r)$ [nm] | $\kappa_D d$ | $g = \kappa_D \ell_B$ | $\Gamma = \ell_B/d$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | 78.424 | 0.7147 | 3.04059 | 0.082 | 0.235 | 2.870 |
| 0.10 | 77.381 | 0.7243 | 0.95510 | 0.261 | 0.758 | 2.909 |
| 0.30 | 75.073 | 0.7466 | 0.54314 | 0.458 | 1.375 | 2.998 |
| 1.00 | 67.299 | 0.8328 | 0.28167 | 0.884 | 2.957 | 3.345 |
| 2.00 | 57.834 | 0.9691 | 0.18463 | 1.349 | 5.249 | 3.892 |
| 3.00 | 50.812 | 1.1030 | 0.14130 | 1.762 | 7.806 | 4.430 |
| 4.00 | 45.920 | 1.2205 | 0.11633 | 2.140 | 10.492 | 4.902 |

With $d(z) = h/2 - |z|$ the distance from the nearest wall in $[-h/2, h/2]$, we study nine profile models implemented in [dielectric_models.py](file://dielectric_models.py):
- **`M0_bulk`**: uniform isotropic $\varepsilon_\perp = \varepsilon_\parallel = \varepsilon_b(c_r)$ (baseline; $z_{\text{excl}} = 0.125\,\text{nm}$ in VPB, $0$ in PB1D).
- **`M1_graphene_smooth`** (and sharp `M1_graphene_step`): vacuum Stern layer $d_v = 0.150\,\text{nm}$ ($\varepsilon_\perp = 1$ smoothed by $\tanh$ of width $w$) plus a compensating hydration peak in $\varepsilon_\parallel(z)$ at $d = 0.32\,\text{nm}$, matching Stärk et al. (2025/2026) perpendicular shift exactly ($\delta_\perp^S = 0.150\,\text{nm}$, bulk-like beyond $\sim 1\,\text{nm}$). Because the parallel bump is multiplied by the smoothing step $s(d)$, its actual integrated $\delta_\parallel^S$ at $\varepsilon_b=78.54, h=4\,\text{nm}$ is $+0.007\,\text{nm}$ (vs $-0.006\,\text{nm}$ target; still negligible and bulk-like).
- **`M1b_graphene_iso_dead`**: identical $\varepsilon_\perp(z)$ to `M1_graphene_smooth`, but $\varepsilon_\parallel(z)$ drops to $1$ with no compensating peak ($\delta_\parallel^S = 0.150\,\text{nm}$), isolating pure $\varepsilon_\parallel(z)$ effects.
- **`M1c_silica`**: illustrative silica-scale low-$\varepsilon$ dead-layer sensitivity test ($d_i = 0.30\,\text{nm}$, $\varepsilon_{\perp,i} = 2.0$, equivalent vacuum Stern shift $\delta_\perp^S = 0.148\,\text{nm}$, $\varepsilon_{\parallel,i} = 0.9\varepsilon_b$ transitioning to $\varepsilon_b$, $z_{\text{excl}} = 0.125\,\text{nm}$). *Clarification:* distinct from `arXiv:2512.07548` Table `shifts_materials`, where $+0.8\,\text{\AA}$ ($+1.4\,\text{\AA}$ incl. surface polarization) denotes $\delta_\perp^w$ ($2\delta_\perp^w = L_\perp^{\text{eff}} - L_w > 0$, enhanced screening relative to a bulk slab of thickness $L_w$), not a Stern dead-layer thickness $\delta_\perp^S$.
- **`M1d_hydrophilic`**: hydrophilic diamond shift from `arXiv:2512.07548` ($\delta_\perp^w = -0.03\,\text{nm}$, $\delta_\parallel^w = -0.02\,\text{nm}$).
- **`M2_md_osc` (linear) & `M2p_md_osc_pos` (nonlinear)**: oscillating $\varepsilon_\perp^{-1}(z)$ decaying by $\sim 1\,\text{nm}$ with exact integral shift $\delta_\perp^S = 0.150\,\text{nm}$. `M2_md_osc` includes a negative lobe ($\min\varepsilon_\perp^{-1} = -0.882$) mimicking Fig. 2 of `arXiv:2512.07548` (its actual integrated $\delta_\parallel^S = +0.130\,\text{nm}$, irrelevant in 1D PB where $\varepsilon_\parallel$ drops out); because an unregularized local negative $\varepsilon_\perp^{-1}$ in the ion-accessible zone renders *nonlinear* local PB non-monotonic and multi-branched (explicitly verified by shooting: $d_{\text{end}}$ oscillates to $\pm 10^{15}$), we solve `M2_md_osc` in exact *linearized* Sturm–Liouville PB, and solve the strictly positive oscillating `M2p_md_osc_pos` in full nonlinear PB.
- **`M3_fumagalli_aniso` & `M3b_fumagalli_iso`**: dead layer $h_i = 0.71\,\text{nm}$ per wall, $\varepsilon_{\perp,i} = 2.1$ ($\delta_\perp^S = 0.333\,\text{nm}$), with $\varepsilon_{\parallel,i} = \varepsilon_b$ (anisotropic) vs $\varepsilon_{\parallel,i} = 2.1$ (isotropic); tested both with Stern exclusion ($z_{\text{excl}} = 0.71\,\text{nm}$) and without ($z_{\text{excl}} = 0.125\,\text{nm}$).
- **`M4_naive_eff_graph` / `M4_naive_eff_fuma`**: incorrect uniform substitution $\varepsilon_\perp(z; h) \equiv \varepsilon_\perp^{\text{eff}}(h)$ with $\delta_\perp^S = 0.150\,\text{nm}$ or $0.338\,\text{nm}$ ($0.71/2.1$, vs `M3`'s exact $0.333\,\text{nm}$ including $-0.71/\varepsilon_b$).
- **`M5_uniform_aniso`**: hypothetical gap-wide uniaxial tensor $\mathrm{diag}(\varepsilon_\parallel, \varepsilon_\parallel, \varepsilon_\perp)$ ($\varepsilon_\perp \in \{40, 20, 10, 4\}$, $\varepsilon_\parallel = \varepsilon_b$, matching `arXiv:2607.23812`) plus isotropic controls ($\varepsilon_\parallel = \varepsilon_\perp = 20, 4$).

*Caveat (from `arXiv:2512.07548` Sec. 2.2):* strictly speaking, $\nabla\cdot\mathbf{D}=0$ permits a unique local $\varepsilon_\perp^{-1}(z)$ only in the absence of free ions; applying MD pure-water profiles inside electrolyte PB/VPB is a standard continuum approximation valid when $\mathbf{D}_\perp(z)$ varies slowly or ions are excluded from the strongly oscillatory interfacial layer.

---

## 4. Exact Analytical Results and Asymptotics

### 4.1 Exact 1D Mean-Field PB Theorem
With planar symmetry, $\mathbf{E} = (0, 0, -\phi'(z))$, so $\varepsilon_\parallel(z)$ drops out identically. Using dimensionless $y = \beta e \phi$ and $\hat{d} = \beta e D_z/\varepsilon_0$, the singularity-free first-order ODE system on $[0, h/2]$ is
$$\frac{dy}{dz} = -\varepsilon_\perp^{-1}(z)\,\hat{d}(z), \qquad \frac{d\hat{d}}{dz} = -\varepsilon_b \kappa_D^2 \sinh(y)\,\Theta(z_{\text{ion,max}} - z),$$
with $\hat{d}(0) = 0$ and either CC ($\hat{d}(h/2) = -4\pi\ell_{B,\text{vac}}\sigma$) or CP ($y(h/2) = \beta e \phi_0$). For any localized profile ($\varepsilon_\perp^{-1}(z) = \varepsilon_b^{-1}$ for $d(z) > \delta$, rigidly shifting with each wall as $h$ increases beyond $2\delta$), inserting a slab of width $dh$ at the midplane $z=0$ yields exactly:
$$\Pi(h) = -\left.\frac{\partial(\Omega/A)}{\partial h}\right|_{\mu, T, \sigma\text{ or }\phi_0} = 2 k_B T n_r [\cosh y(0) - 1].$$
In the bulk core ($|z| < h/2 - \delta$), $y(z) = 2 A(\delta, \Delta\varepsilon_\perp, \kappa_D, \text{BC}) \cosh(\kappa_D z)$ in the asymptotic far field ($|y(0)| \ll 1$). Therefore:
- Every localized profile $\varepsilon_\perp^{-1}(z)$ (including negative overscreening lobes in linear Sturm–Liouville theory) only renormalizes the effective surface amplitude $A$ (and shifts the effective gap $h \to h - 2\delta_\perp^S$ for an ion-excluded Stern layer). It satisfies $\lim_{h\to\infty} \lambda_{\text{app}}(h) = \lambda_D$ **identically**.
- For bare CC, $\Pi \sim \operatorname{csch}^2(\kappa_D h/2)$ gives $\lambda_{\text{app}}(h) \approx \lambda_D \tanh(\kappa_D h/2) < \lambda_D$ (finite-$h$ shortening); for bare CP, $\lambda_{\text{app}}(h) \approx \lambda_D \coth(\kappa_D h/2) > \lambda_D$, and a low-$\varepsilon_\perp$ Stern layer (capacitance $C_S = \varepsilon_0/\delta_\perp^S$ in series) drives CP toward CC, *shortening* $\lambda_{\text{app}}(h)$ at finite $h$.

### 4.2 Exact Analysis of Naive $\varepsilon_\perp^{\text{eff}}(h)$ Substitution
Plugging $\varepsilon_\perp^{\text{eff}}(h) = h / [2\delta_\perp^S + (h-2\delta_\perp^S)/\varepsilon_b]$ into $\lambda_D^{\text{eff}}(h) = \lambda_D \sqrt{\varepsilon_\perp^{\text{eff}}(h)/\varepsilon_b}$ yields $u(h) \equiv h/\lambda_D^{\text{eff}}(h) = \kappa_D\sqrt{h(h + 2a)}$ where $a = \delta_\perp^S(\varepsilon_b - 1) > 0$. Since $(h+a)^2 > h(h+2a)$ for all $h, a > 0$,
$$\frac{\lambda_{\text{app}}^{\text{exp}}(h)}{\lambda_D} = \left(\frac{1}{\kappa_D}\frac{du}{dh}\right)^{-1} = \frac{\sqrt{h(h+2a)}}{h+a} < 1 \qquad \forall\, h > 0.$$
Including the prefactor $\Pi_0 \propto (\varepsilon_\perp^{\text{eff}})^{-1}$ (CC) shortens $\lambda_{\text{app}}$ even further ($\kappa_D\lambda_{\text{app}} = [(h+a)/\sqrt{h(h+2a)} + 2a\lambda_D/(h(h+2a))]^{-1}$); CP's $+2a\lambda_D/(h(h+2a))$ prefactor opposes it but never exceeds the exponential shortening at $\kappa_D \lambda_D = 1$ unless $h$ is tiny (numerical check in Table 2). Moreover, in a true variational functional, making $\varepsilon_\perp^{\text{eff}}(h)$ vary globally with $h$ introduces a spurious bulk electrostrictive stress $-\frac{1}{2}\int (\partial_h \varepsilon_\perp^{\text{eff}}) E^2 dz$.

### 4.3 Exact Anisotropic Born Self-Energy (Closed Form)
Under the dos Santos & Levin (2026) stretching transformation $\tilde{z} = \alpha z$ ($\alpha = \sqrt{\varepsilon_\parallel/\varepsilon_\perp}$), $\varepsilon_{\text{eff}} = \sqrt{\varepsilon_\parallel \varepsilon_\perp}$, a spherical ion of Born radius $a_B$ maps to a prolate ($\varepsilon_\parallel > \varepsilon_\perp$) or oblate ($\varepsilon_\parallel < \varepsilon_\perp$) spheroid of equatorial semi-axis $a_B$ and polar semi-axis $\alpha a_B$ in isotropic medium $\varepsilon_{\text{eff}}$. Evaluating its exact capacitance (and verifying to machine precision `abs_diff = 0.0` against the 256-point Fourier integral $\varepsilon_b \int_0^1 du / [\varepsilon_\parallel(1-u^2) + \varepsilon_\perp u^2]$) yields:
$$f_{\text{Born}}(\varepsilon_\parallel, \varepsilon_\perp; \varepsilon_b) \equiv \frac{U_{\text{Born}}(\varepsilon_\parallel, \varepsilon_\perp)}{U_{\text{Born}}(\varepsilon_b, \varepsilon_b)} = \begin{cases} \dfrac{\varepsilon_b}{\sqrt{\varepsilon_\parallel(\varepsilon_\parallel - \varepsilon_\perp)}}\operatorname{arcosh}\!\sqrt{\dfrac{\varepsilon_\parallel}{\varepsilon_\perp}}, & \varepsilon_\parallel > \varepsilon_\perp, \\[10pt] \dfrac{\varepsilon_b}{\sqrt{\varepsilon_\parallel(\varepsilon_\perp - \varepsilon_\parallel)}}\arccos\!\sqrt{\dfrac{\varepsilon_\parallel}{\varepsilon_\perp}}, & \varepsilon_\parallel < \varepsilon_\perp. \end{cases}$$
**Crucial physical consequence:** As $\varepsilon_\perp/\varepsilon_\parallel \to 0$, $f_{\text{Born}} \sim \frac{\varepsilon_b}{2\varepsilon_\parallel}\ln(4\varepsilon_\parallel/\varepsilon_\perp)$ diverges only **logarithmically** (because electric field lines escape laterally through the high-$\varepsilon_\parallel$ plane!), rather than as $\varepsilon_b/\varepsilon_\perp$. For NaCl at $c_r = 1.0\,\text{M}$ ($\varepsilon_b = 67.3, a_B = 0.1845\,\text{nm}$):
- Isotropic $\varepsilon_\parallel = \varepsilon_\perp = 4$: $f_{\text{Born}} = 16.82$, $\beta\Delta\mu_{\text{Born}} = 35.7$, $c_{\text{in}}/c_r = 3\times 10^{-16}$.
- Anisotropic $\varepsilon_\parallel = 67.3, \varepsilon_\perp = 4$: $f_{\text{Born}} = 2.156$, $\beta\Delta\mu_{\text{Born}} = 2.61$, $c_{\text{in}}/c_r = 0.074$.

In a uniform anisotropic slit with Born partitioning $c_{\text{in}} = c_r e^{-\beta\Delta\mu_{\text{Born}}}$, the normal DH length $\lambda_{D,\text{in}}/\lambda_D = \sqrt{(\varepsilon_\perp/\varepsilon_b) e^{+\beta\Delta\mu_{\text{Born}}}}$ exceeds $1$ iff $a_B < a_{B,\text{crit}} = \frac{\ell_B}{2} \frac{f_{\text{Born}} - 1}{\ln(\varepsilon_b/\varepsilon_\perp)}$. At $\varepsilon_\perp = 4$, $a_{B,\text{crit}} = 0.147\,\text{nm}$ ($0.01\,\text{M}$), $0.149$ ($0.1\,\text{M}$), $0.170$ ($1.0\,\text{M}$), $0.197$ ($2.0\,\text{M}$), $0.222$ ($3.0\,\text{M}$), and $0.245\,\text{nm}$ ($4.0\,\text{M}$)—so NaCl ($a_B = 0.1845\,\text{nm}$) flips from *shortening* ($c_r \le 1\,\text{M}$) to modest *lengthening* ($c_r \ge 2\,\text{M}$) only if $\varepsilon_\perp = 4$ fills the entire gap.

### 4.4 Exact Variational 3D Anisotropic One-Loop Disjoining Pressure
In the Wang (2010, *Phys. Rev. E* **81**, 021501) variational functional generalized to $\mathrm{diag}(\varepsilon_\parallel(z), \varepsilon_\parallel(z), \varepsilon_\perp(z))$:
$$\left[-\partial_z(\varepsilon_\perp(z)\partial_z) + \varepsilon_\parallel(z) k^2 + \kappa_{\text{vac}}^2(z)\right] \hat{G}(k; z, z') = \frac{1}{\varepsilon_0}\delta(z - z'), \qquad \kappa_{\text{vac}}^2 = \frac{\beta e^2}{\varepsilon_0}(c_+ + c_-),$$
with $c_\pm(z) = c_r \exp[\mp y(z) - u_{\text{self}}(z)]$, $u_{\text{self}} = \beta\Delta\mu_{\text{Born}} + u_{\text{img}} + \Delta u_{\text{DH}}$, and wall Robin BCs $\varepsilon_\perp(\pm h/2)\hat{G}' \pm \varepsilon_w k \hat{G} = 0$. Differentiating $\Omega_{\text{VPB}}/A$ w.r.t. $h$ at the midplane $z = 0$ yields the exact variational disjoining pressure (with double-counting cancellation of the spurious $O(\gamma e^{-\kappa_D h})$ midplane image-depletion term!):
$$\Pi_{\text{VPB}}(h) = k_B T \left[ c_{\text{tot}}(0) - 2c_r + c_{\text{tot}}(0) u_{\text{img}}(0) + \Pi_{\text{DH}}^{\text{ex}}(0) \right] + \Pi_{\text{fl}}(h),$$
where $\Pi_{\text{DH}}^{\text{ex}}(0) = \Pi_{\text{DH}}(c_{\text{tot}}(0), \varepsilon_{\parallel,m}, \varepsilon_{\perp,m}) - \Pi_{\text{DH}}(2c_r, \varepsilon_b, \varepsilon_b)$ with $\Pi_{\text{DH}} = -\frac{\kappa_t^3}{24\pi}\sqrt{\varepsilon_\parallel/\varepsilon_\perp}\,\sigma_{\text{DH}}(\kappa_t d)$ ($\sigma_{\text{DH}}(x) = \frac{3}{x^3}[1+x-\frac{1}{1+x}-2\ln(1+x)]$, $\kappa_t = \kappa_{\text{vac}}/\sqrt{\varepsilon_\parallel}$), and $\Pi_{\text{fl}}(h) = -\frac{k_B T}{2\pi}\int_0^\infty k\,dk\,q_m(k) R_0(k)^2 / [1 - R_0(k)^2]$ is the exact zero-frequency screened Lifshitz–vdW stress.

---

## 5. Numerical Results

### 5.1 1D Mean-Field PB (`pb1d_solver.py`, data in `data/pb1d_summary.{json,csv}`)
- **Exact $\varepsilon_\parallel$ invariance:** varying $\varepsilon_\parallel \in \{5, 77.38, 200\}$ at fixed $\varepsilon_\perp = 20$, $c_r = 0.1\,\text{M}$, $h = 3.0\,\text{nm}$ gives `max_abs_diff = 0.0`.
- **Thermodynamic consistency ($|\Pi_{\text{mid}} - (-\partial(\Omega/A)/\partial h)|/\Pi_{\text{mid}}$ at $c_r = 0.1\,\text{M}, h = 3.0\,\text{nm}$):** `M0_bulk` $1.15\times 10^{-4}$ (CC), $3.45\times 10^{-6}$ (CP); `M1_graphene_smooth` $1.42\times 10^{-4}$ (CC), $2.87\times 10^{-4}$ (CP); `M1c_silica` $1.87\times 10^{-4}$ (CC), $6.03\times 10^{-5}$ (CP); `M2p_md_osc_pos` $1.36\times 10^{-4}$ (CC), $7.52\times 10^{-5}$ (CP); `M2_md_osc_linear` $2.81\times 10^{-4}$ (CC), $3.01\times 10^{-4}$ (CP); `M3_fumagalli_aniso` $2.11\times 10^{-5}$ (CC), $6.53\times 10^{-5}$ (CP). By contrast, `M4_naive_eff_graph` gives **$306$ (CC) and $307$ (CP)** — quantifying the electrostrictive artifact.

**Table 1: 1D PB apparent decay lengths $\lambda_{\text{app}}/\lambda_D$ (CC, $\sigma = -0.088\,e/\text{nm}^2$ at $0.01\text{--}1.0\,\text{M}$, $-0.25\,e/\text{nm}^2$ at $3.0\,\text{M}$; GP $\varepsilon_b(c_r)$).**

| Model | $0.01\,\text{M}$ fit(2–6) / fit(10–20) | $0.1\,\text{M}$ (2, 4, 6 nm) | $0.1\,\text{M}$ fit(2–6) / fit(3–8) | $0.3\,\text{M}$ (2, 3, 4 nm) | $1.0\,\text{M}$ (2, 3, 4 nm) | $3.0\,\text{M}$ (2, 3 nm) |
|---|---:|---:|---:|---:|---:|---:|
| `M0_bulk` | 0.761 / 1.014 | 0.838, 0.981, 0.998 | 0.968 / 0.992 | 0.957, 0.993, 0.999 | 0.998, 1.000, 1.000 | 1.000, 1.000 |
| `M1_graphene_smooth` | 0.727 / 1.014 | 0.786, 0.973, 0.997 | 0.955 / 0.989 | 0.926, 0.988, 0.998 | 0.995, 1.000, 1.000 | 1.000, 1.000 |
| `M1c_silica` | 0.765 / 1.006 | 0.741, 0.964, 0.996 | 0.943 / 0.985 | 0.895, 0.983, 0.997 | 0.989, 1.000, 1.000 | — |
| `M1d_hydrophilic` | 0.744 / 1.014 | 0.797, 0.974, 0.997 | 0.958 / 0.990 | 0.928, 0.988, 0.998 | 0.995, 1.000, 1.000 | — |
| `M2p_md_osc_pos` | 0.728 / 1.014 | 0.786, 0.973, 0.997 | 0.955 / 0.989 | 0.925, 0.988, 0.998 | 0.994, 1.000, 1.000 | — |
| `M2_md_osc_linear` | 0.496 / 0.979 | 0.737, 0.959, 0.995 | 0.933 / 0.982 | 0.747, 0.925, 0.991 | −0.450, 0.842, 0.998 | — |
| `M3_fumagalli_aniso` | 0.536 / 1.016 | 0.429, 0.910, 0.990 | 0.848 / 0.962 | 0.548, 0.908, 0.985 | 0.780, 0.993, 1.000 | — |
| `M4_naive_eff_graph` | 0.605 / 0.857 | 0.463, 0.612, 0.703 | 0.601 / 0.674 | 0.481, 0.570, 0.635 | 0.520, 0.611, 0.852 | — |
| `M4_naive_eff_fuma` | 0.471 / 0.737 | 0.346, 0.470, 0.555 | 0.461 / 0.528 | 0.355, 0.426, 0.483 | 0.408, —, — | — |
| `M5_uniform_aniso_20` | 0.500 / 0.506 | 0.508, 0.509, 0.508 | 0.509 / 0.509 | 0.516, 0.516, 0.516 | 0.545, 0.545, 0.545 | — |
| `M5_uniform_aniso_4` | 0.232 / 0.226 | 0.228, 0.227, 0.227 | 0.227 / 0.228 | 0.231, 0.231, 0.231 | 0.244, —, — | — |

*(Dashes indicate $\Pi(h) < 10^{-250}\,k_B T/\text{nm}^3$ or outside the double-precision floor of `solve_bvp tol=1e-9`; e.g., at $4.0\,\text{M}$ and $h=4.0\,\text{nm}$, $h/\lambda_D = 34.4$ hits the BVP roundoff floor, while $h = 2.0, 3.0\,\text{nm}$ give $1.0000, 0.9999$ for `M0_bulk` and `M1_graphene_smooth`. At $0.1\,\text{M}$ CP, `M0_bulk` gives $1.129, 1.041, 1.008$, `M1_graphene_smooth` gives $0.752, 0.966, 0.996$, and `M3_fumagalli_aniso` gives $0.333, 0.883, 0.985$ — confirming the Stern layer flips CP toward CC shortening. Derjaguin force decay lengths $\lambda_F$ track $\lambda_{\text{app}}$ closely: e.g., `M1` $0.1\,\text{M}$ CC `fitF(2–6)/lD = 0.978` vs `fit(2–6)/lD = 0.955`. Fixed-$\varepsilon_b = 78.54$ controls at $1.0, 3.0\,\text{M}$ give identical asymptotic ratios $\lambda_{\text{app}}/\lambda_D = 1.0000$.)*

**Table 2: Naive EMT analytic check ($\lambda_D^{\text{eff}}(h) = \lambda_D\sqrt{\varepsilon_\perp^{\text{eff}}(h)/\varepsilon_b}$) vs apparent slope $\lambda_{\text{app}}/\lambda_D$.**

| $c_r$ [M] | Dead layer $\delta_\perp^S$ | $h$ [nm] | $\varepsilon_\perp^{\text{eff}}(h)$ | $\lambda_D^{\text{eff}}/\lambda_D$ | exp-only | CC | CP |
|---:|---|---:|---:|---:|---:|---:|---:|
| 0.1 | graphene (0.150 nm) | 2.0 | 6.212 | 0.283 | 0.525 | 0.426 | 0.682 |
| 0.1 | graphene (0.150 nm) | 10.0 | 23.510 | 0.551 | 0.846 | 0.801 | 0.896 |
| 0.1 | Fumagalli (0.338 nm) | 5.0 | 6.832 | 0.297 | 0.546 | 0.499 | 0.603 |
| 0.1 | Fumagalli (0.338 nm) | 20.0 | 21.605 | 0.528 | 0.826 | 0.803 | 0.850 |
| 3.0 | graphene (0.150 nm) | 2.0 | 5.998 | 0.344 | 0.615 | 0.592 | 0.639 |
| 3.0 | graphene (0.150 nm) | 10.0 | 20.371 | 0.633 | 0.904 | 0.897 | 0.911 |
| 3.0 | Fumagalli (0.338 nm) | 20.0 | 18.934 | 0.610 | 0.889 | 0.886 | 0.893 |

All entries strictly shorten $\lambda_{\text{app}}$ below $\lambda_D$.

### 5.2 3D Anisotropic One-Loop VPB (`vpb_aniso_solver.py`, `analytic_3region_check.py`, data in `data/vpb_aniso_summary.{json,csv}`)

**Analytic benchmarks (all verified independently):**
- Zero-frequency Lifshitz–vdW ($c\to 0, h=2.0\,\text{nm}$): $\varepsilon_w = 4$ exact $-4.63339\times 10^{-3}$ vs VPB $-4.63357\times 10^{-3}$ (`rel_err = 3.8e-5`); $\varepsilon_w = \infty$ exact $-5.97853\times 10^{-3}$ vs VPB $-5.97880\times 10^{-3}$ (`4.4e-5`).
- Unscreened midplane image energy ($h=10\,\text{nm}, \varepsilon_w = 4$): exact $0.166542$ vs VPB $0.166415$ (`7.7e-4`).
- Exact 3-layer planar Green's function (`analytic_3region_check.py`, $h=3.0\,\text{nm}, h_i=0.71\,\text{nm}, \varepsilon_{\perp,i}=2.1, \varepsilon_w=4, c_r=0.1\,\text{M}$) vs aligned FV ($\Delta z = 0.01\,\text{nm}$): anisotropic ($\varepsilon_{\parallel,i}=\varepsilon_b$) $u_{\text{img}}(0)$ `rel_err = 3.91e-4`, $\Pi_{\text{fl}}$ `3.46e-4`; isotropic ($\varepsilon_{\parallel,i}=2.1$) $u_{\text{img}}(0)$ `1.53e-4`, $\Pi_{\text{fl}}$ `4.90e-5`. Across $h=2\text{--}6\,\text{nm}$, bulk-like $\varepsilon_{\parallel,i}$ reduces $u_{\text{img}}(0)$ by $11\text{--}24\%$ and $|\Pi_{\text{fl}}|$ by $17\text{--}38\%$.
- Wang (2010) variational stress check ($\sigma=0, h=3.0\,\text{nm}, c_r=0.1\,\text{M}, \varepsilon_w=4$): $-\partial F_{\text{VPB}}/\partial h = -2.3883\times 10^{-4}$ vs $\Pi_{\text{mf}}+\Pi_{\text{dc}}+\Pi_{\text{tc}}+\Pi_{\text{fl}} = -2.3846\times 10^{-4}$ (`rel_err = 1.55e-3`, compared with $-2.8923\times 10^{-3}$ omitting $\Pi_{\text{dc}}+\Pi_{\text{tc}}$).

**Table 3: 3D anisotropic one-loop VPB results (CC; `conv = True` on all rows listed; `c_p/c_r` at smallest $h$).**

| $c_r$ [M] | $\varepsilon_w$ | Model | $\Pi_{\text{tot}}/\Pi_{\text{PB}}$ (mid $h$) | $c_{\text{pair}}/c_r$ (1st $h$) | `fit_far`/$\lambda_D$ |
|---:|---|---|---:|---:|---:|
| 0.10 | 4.0 | `M0_bulk` | 1.738 | 0.311 | 0.9988 |
| 0.10 | 4.0 | `M1_graphene_smooth` | 1.000 | 0.471 | 0.9992* |
| 0.10 | 4.0 | `M1b_graphene_iso_dead` | 1.292 | 0.358 | 0.9987* |
| 0.10 | 4.0 | `M1c_silica` | 0.388 | 0.481 | 0.9989 |
| 0.10 | 4.0 | `M3_fumagalli_aniso` | 4.585 | 0.048 | 0.9984 |
| 0.10 | 4.0 | `M3b_fumagalli_iso` | 5.713 | 0.024 | 0.9966 |
| 0.10 | matched | `M0_bulk` | 1.350 | 0.407 | 0.9993 |
| 0.10 | $\infty$ | `M0_bulk` | 0.880 | 0.605 | 1.0003 |
| 0.30 | 4.0 | `M0_bulk` | 2.403 | 0.444 | 0.9992* |
| 0.30 | 4.0 | `M1_graphene_smooth` | 0.734 | 0.741 | 0.9998* |
| 0.30 | 4.0 | `M1b_graphene_iso_dead` | 1.168 | 0.549 | 0.9999* |
| 0.30 | 4.0 | `M3_fumagalli_aniso` | 11.188 | 0.078 | 0.9994 |
| 0.30 | 4.0 | `M3b_fumagalli_iso` | 17.107 | 0.004 | 0.9970 |
| 1.00 | 4.0 | `M0_bulk` | 4.419 | 0.631 | 1.0008 |
| 1.00 | 4.0 | `M1_graphene_smooth` | 0.258 | 0.984 | 1.0035 |
| 1.00 | 4.0 | `M1b_graphene_iso_dead` | 0.796 | 0.739 | 1.0042 |
| 1.00 | 4.0 | `M3_fumagalli_aniso` | 91.436 | 0.421 | 1.0473† |
| 1.00 | 4.0 | `M3b_fumagalli_iso` | 197.049 | 0.005 | 1.0374† |
| 3.00 | 4.0 | `M0_bulk` ($\sigma=-0.25$) | 14.666 | 0.470 | 1.0237 |
| 3.00 | matched | `M0_bulk` ($\sigma=-0.25$) | 10.130 | 0.531 | 1.0464 |

*Asterisks (`*`) denote exact constant-$\Delta z = 0.015\,\text{nm}$ integer-core scans from `convergence_extra.json` (which removed the $\pm 0.03$ boundary-cell aliasing seen in the non-aligned `M1` sweep at $0.30\,\text{M}$, where `eff_lam/lD` is $0.9995$ at $\Delta z=0.015$ and $0.9994$ at $\Delta z=0.0075\,\text{nm}$). †For `M3` at $1.00\,\text{M}$ (`dz=0.01 nm` aligned, $h=3.0\text{--}4.2\,\text{nm}$), interval decay lengths collapse rapidly: `M3_aniso` $[1.173, 1.034, 1.008]\,\lambda_D$ and `M3b_iso` $[1.134, 1.028, 1.007]\,\lambda_D$ (`fit(3.0–4.2)` differs by $1.21\%$, `interval(3.8–4.2)` by $0.14\%$), while the prefactor ratio is $2.4\times$ ($\Pi_{\text{tot}}(3.0\,\text{nm}) = 2.71\times 10^{-4}$ vs $6.43\times 10^{-4}$, ratio $2.374$). Note also that `M1` vs `M1b` at $0.30\,\text{M}, h=1.62\,\text{nm}$ shows a genuine near-contact $\varepsilon_\parallel$ effect ($\lambda_{\text{app}}/\lambda_D = 1.111$ vs $2.170$) that collapses to $1.0000$ by $h \approx 3.5\,\text{nm}$. Omitted non-converged rows from `data/vpb_aniso_summary.csv`: `M5_aniso_ez4` at $1.0$ and $3.0\,\text{M}$ (`conv=False`, strong-coupling oscillation inside uniform $\varepsilon_\perp=4$ where $\ell_B^{\text{eff}}$ is large) and `M1b_graphene_iso_dead` at $3.0\,\text{M}$ (`conv=False`, near cancellation with $\Pi_{\text{fl}}$). At $3.0\,\text{M}$, `M1_graphene_smooth` hits $\Pi_{\text{tot}}/\Pi_{\text{PB}} < 0$ (near cancellation of weakened EDL repulsion with $\Pi_{\text{fl}}$ and the compensating $\varepsilon_\parallel$ hydration peak drawing ions in: $c_{\text{pair}}/c_r = 1.595$). Note that the 1-loop weak-coupling parameter $g = \kappa_D \ell_B$ reaches $1.38$ ($0.3\,\text{M}$), $2.96$ ($1.0\,\text{M}$), and $7.81$ ($3.0\,\text{M}$), so Table 3 at $c_r \ge 1.0\,\text{M}$ should be viewed as a qualitative continuum-plus-fluctuation guide rather than a formally controlled perturbative expansion.*

**Table 4: Isolated $\varepsilon_\parallel$ ablation in uniform slab (`M5_uniform_aniso`, fixed $\varepsilon_\perp = 20$, $\varepsilon_w = 4$, net $\Pi_{\text{net}} = \Pi(h) - \Pi(\infty)$).**

| $c_r$ [M] | $\varepsilon_\parallel$ | $\beta\Delta\mu_{\text{Born}}$ | $c_{\text{pair}}/c_r$ (mid $h$) | `fit_all`/$\lambda_D$ | `fit_far`/$\lambda_D$ |
|---:|---:|---:|---:|---:|---:|
| 0.1 | 4.0 | +19.06 | 0.000 | — (net attr.) | — |
| 0.1 | 20.0 (iso) | +5.63 | 0.00012 | 2.639 | 3.622 |
| 0.1 | 77.38 (aniso) | +1.00 | 0.237 | 0.806 | 0.795 |
| 0.1 | 160.0 (super-$\varepsilon_\parallel$) | −0.24 | 1.057 | 0.442 | 0.444 |
| 1.0 | 20.0 (iso) | +5.34 | 0.00063 | 4.698 | 5.922 |
| 1.0 | 67.30 (aniso) | +1.02 | 0.447 | 0.729 | 0.729 |
| 1.0 | 160.0 (super-$\varepsilon_\parallel$) | −0.53 | 1.700 | 0.400 | 0.479 |

Increasing $\varepsilon_\parallel$ lowers the Born penalty, draws salt into the slit, and monotonically *shortens* $\lambda_{\text{app}}$.

*(Note on `M3` without Stern exclusion, `du_dh = False`, $c_r = 0.1\,\text{M}, \varepsilon_w = 4$):* `M3_fumagalli_aniso` flips from $\Pi_{\text{tot}} = -0.1595, -1.43\times 10^{-3}$ ($h = 2, 3\,\text{nm}$) to weakly repulsive $+3.68\times 10^{-4}\text{--}+8.4\times 10^{-6}$ ($h = 4\text{--}8\,\text{nm}$, exact $8.37\times 10^{-6}$, `fit_far/lD = 1.092`), whereas `M3b_fumagalli_iso` stays purely repulsive ($+0.277\text{--}+1.91\times 10^{-4}$, `fit_far/lD = 0.970`). With `du_dh = True` at $1.0\,\text{M}$ and $z_{\text{excl}}=0.125\,\text{nm}$, point-ion 1-loop DH suffers the well-known strong-coupling collapse inside $\varepsilon_{\perp,i} = 2.1$ ($\ell_B^{\text{eff}}/2d \approx 53$), which is why the physical Stern-excluded runs ($z_{\text{excl}} = 0.71\,\text{nm}$) are reported in Table 3.

### 5.3 Beyond-One-Loop Anisotropic Correlations (`aniso_correlations.py`, data in `data/aniso_correlations.{json,csv}`)
Isotropic Waisman–Lebowitz MSA verification reproduces the exact Kirkwood point $x_K = \kappa_D a = 1.2289$ ($\lambda_s/\lambda_D = 0.5268$, rising to $1.0599$ at $x=2.0$, $4.3216$ at $x=5.0$, $13.990$ at $x=10.0$).

**Table 5: Hypothetical gap-wide anisotropic upper bound ($\varepsilon_\parallel = \varepsilon_b$, $\varepsilon_\perp = 20$ or $4$; NaCl $d=0.249\,\text{nm}$, $a_B=0.1845\,\text{nm}$).** Ratios are relative to bulk $\lambda_D(c_r)$.

| $c_r$ [M] | $\varepsilon_\perp$ | $\beta\Delta\mu_{\text{Born}}$ | DH noB | DH+Born | iso+Born | MSA noB | MSA+Born | MSA $x_\parallel$ LB | BSK | NL ($\xi_\perp=0.3$) | $p=3$ anom ($a=0.35$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 77.38 (iso) | 0.00 | 1.000 | 1.000 | 1.00 | 0.985 | 0.985 | 0.985 | 0.963 | 1.587 | 0.96 nm |
| 0.1 | 20.0 | 1.00 | 0.508 | 0.836 | 8.49 | 0.481 | 0.819 | 0.501 | 0.366 | 0.787 | 0.96 nm |
| 0.1 | 4.0 | 2.39 | 0.227 | 0.752 | $1.5\times 10^7$ | 0.156 | 0.733 | 0.224 | 0.287 | 0.227 | 0.96 nm |
| 1.0 | 67.30 (iso) | 0.00 | 1.000 | 1.000 | 1.00 | 0.838 | 0.838 | 0.838 | 1.063 | 4.063 | 0.54 nm |
| 1.0 | 20.0 | 1.02 | 0.545 | 0.906 | 7.86 | 0.426 | 0.722 | 0.457 | 0.858 | 2.204 | 0.54 nm |
| 1.0 | 4.0 | 2.61 | 0.244 | 0.897 | $1.4\times 10^7$ | 0.633 | 0.711 | 0.204 | 0.615 | 0.244 | 0.54 nm |
| 3.0 | 50.81 (iso) | 0.00 | 1.000 | 1.000 | 1.00 | 0.881 | 0.881 | 0.881 | 1.657 | 6.903 | 2.15 nm |
| 3.0 | 20.0 | 1.01 | 0.627 | 1.040 | 6.27 | 1.102 | 0.866 | 0.553 | 1.370 | 4.324 | 2.15 nm |
| 3.0 | 4.0 | 3.06 | 0.281 | 1.299 | $1.1\times 10^7$ | 1.762 | 0.787 | 0.247 | 0.957 | 0.281 | 2.15 nm |
| 4.0 | 45.92 (iso) | 0.00 | 1.000 | 1.000 | 1.00 | 1.171 | 1.171 | 1.171 | 1.863 | 7.951 | 3.17 nm |
| 4.0 | 20.0 | 0.99 | 0.660 | 1.082 | 5.63 | 1.443 | 1.128 | 0.773 | 1.565 | 5.242 | 3.17 nm |
| 4.0 | 4.0 | 3.24 | 0.295 | 1.490 | $9.9\times 10^6$ | 2.360 | 0.979 | 0.346 | 1.087 | 0.295 | 3.17 nm |

*(Multi-salt check at $3.0\,\text{M}, \varepsilon_\perp = 4$: DH+Born $\lambda_{D,\text{in}}/\lambda_D = 1.299$ NaCl, $1.031$ KCl, $1.417$ NaI, $1.123$ KI; MSA+Born $= 0.787, 0.737, 0.937, 0.883$ — all four shorten in MSA+Born. Anisotropic Bjerrum ion pairing at gap-wide $\varepsilon_\perp = 4$: fixed-$c_{\text{in}}$ Debye screening yields $\lambda_{D,\text{free}}/\lambda_D = 1.505$ ($1\,\text{M}$), $2.436$ ($3\,\text{M}$, $0.34\,\text{nm}$), $2.896$ ($4\,\text{M}$, $0.34\,\text{nm}$); **self-consistent** free-ion Debye screening ($\tilde{\kappa} = \kappa_D\sqrt{\alpha_f c_{\text{in}}/c_r}$) yields $2.078$ ($0.585\,\text{nm}$, $\alpha_f=0.186$ at $1\,\text{M}$), $3.442$ ($0.636\,\text{nm}$, $\alpha_f=0.101$ at $2\,\text{M}$), $5.415$ ($0.765\,\text{nm}$, $\alpha_f=0.058$ at $3\,\text{M}$), and $7.878$ ($0.916\,\text{nm}$, $\alpha_f=0.036$ at $4\,\text{M}$); bare unscreened Bjerrum — which overpredicts bulk $3\,\text{M}$ pairing as $80\%$ — gives $7.572$ ($3\,\text{M}$, $1.07\,\text{nm}$) and $10.785$ ($4\,\text{M}$, $1.25\,\text{nm}$). Even self-consistent screened pairing at gap-wide $\varepsilon_\perp = 4$ remains $2.8\text{--}3.5\times$ below $p=3$ anomalous scaling ($2.15\text{--}3.17\,\text{nm}$ at $a=0.35\,\text{nm}$) and vanishes in the bulk-like core for $h > 2\,\text{nm}$.)*

---

## 6. Convergence Tables (with One Resolution Beyond Relied-On)

Data stored in `data/convergence.json` and `data/convergence_extra.json`.

- **1D PB mesh/tolerance** (`M1_graphene_smooth`, $c_r = 0.1\,\text{M}$, CC):

| `n_init` | `tol` | `max_nodes` | $\Pi(2\,\text{nm})$ | $\Pi(4\,\text{nm})$ | $\lambda_{\text{app}}/\lambda_D(4)$ | $\lambda_F/\lambda_D(4)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 101 | `1e-6` | 706 | 0.027295060809 | 0.002692697497 | 0.9731061248 | 0.9869237612 |
| 201 | `1e-8` | 1454 | 0.027295060817 | 0.002692697495 | 0.9731061241 | 0.9869237581 |
| 401 (relied) | `1e-9` | 3386 | 0.027295060817 | 0.002692697495 | 0.9731061241 | 0.9869237581 |
| 801 (beyond) | `1e-11` | 4805 | 0.027295060817 | 0.002692697495 | 0.9731061241 | 0.9869237581 |

- **1D PB smoothing width** (`M1_graphene_smooth` $\to$ `M1_graphene_step`, $3\,\text{nm}, 0.1\,\text{M}$): `w = 0.06, 0.03, 0.015, 0.005, 1e-4 nm` $\implies \Pi = 0.007132, 0.008096, 0.008347, 0.008420, 0.008429$.
- **Derjaguin upper cutoff** (`h_max = 6, 8, 10, 14, 20 nm`, $0.1\,\text{M}, h=3\,\text{nm}$): `F/R = 0.0466319, 0.0466349, 0.0466354, 0.0466354, 0.0466357`; `lamF/lD = 0.95982..0.95990`.
- **3D VPB spatial grid $\Delta z$** (`M1_graphene_smooth`, $0.1\,\text{M}, \varepsilon_w=4$):

| $\Delta z$ [nm] | $\Pi_{\text{tot}}(3\,\text{nm})$ | $\Pi_{\text{tot}}(6\,\text{nm})$ | `eff_lam(3–6)`/$\lambda_D$ |
|---:|---:|---:|---:|
| 0.0500 | 0.004928 | 0.0001934 | 0.97008 |
| 0.0250 | 0.005351 | 0.0002200 | 0.98421 |
| 0.0200 (relied) | 0.006050 | 0.0002475 | 0.98266 |
| 0.0125 | 0.005834 | 0.0002389 | 0.98295 |
| 0.0080 (beyond) | 0.006040 | 0.0002476 | 0.98331 |

- **3D VPB exact $2\times$ aligned $\Delta z$ refinement** (`M1_graphene_smooth`, $0.3\,\text{M}, \varepsilon_w=4, k_{\max}=60$): $\Delta z = 0.0300, 0.0150, 0.0075\,\text{nm}$ (beyond) $\implies$ `eff_lam(3.6–4.8)/lD` $= 0.99974, 0.99951, 0.99943$ (`0.008%` change on halving $\Delta z$; note $\Pi$ amplitude rises $1.020 \to 1.276 \to 1.418\times 10^{-4}$ because the boundary cell straddles the $0.05\,\text{nm}$ $\tanh$ transition).
- **3D VPB $k$-quadrature `n_k`** ($k_{\max}=40$): `36, 54, 72, 108, 144` (beyond) $\implies \Pi_{\text{tot}}(3\,\text{nm}) = 0.00604999$ identical to 8 digits.
- **3D VPB cutoff `k_max`** (`n_k=96`, $0.1\,\text{M}$): `15, 25, 40, 60, 80, 120` (beyond) $\implies \Pi_{\text{tot}}(3\,\text{nm}) = 0.007113, 0.006471, 0.006050, 0.005824, 0.005726, 0.005647$ ($6.7\%$ residual shift from $40$ to $120\,\text{nm}^{-1}$ due to the smooth $\varepsilon'(z)$ transition at $z_{\text{excl}}$; `u_img_mid` shifts $4.0\%$).
- **3D VPB high concentration ($3.0\,\text{M}$, `M0_bulk`, $h=1.6\,\text{nm}, \varepsilon_w=4$):** $(\Delta z, k_{\max}) = (0.025, 50), (0.015, 80), (0.010, 110), (0.007, 150)$ (beyond) $\implies \Pi_{\text{tot}} = 2.9477, 2.9353, 2.9428, 2.9586\times 10^{-4}$ (`< 0.8%` variation, all `conv=True`).
- **3D VPB SCF tolerance** (`tol_scf = 1e-4, 1e-6, 1e-8, 1e-10`): $\Pi_{\text{tot}}(3\,\text{nm}) = 0.00605028, 0.00604999, 0.00604999, 0.00604999$.
- **Anisotropic Bjerrum quadrature** (`n_theta = n_r = 32, 64, 128, 256` at $3.0\,\text{M}, \varepsilon_\perp=4$): $K_A = 8012.5912935415$ identical to 13 digits.

---

## 7. Reproduction Command

Single CPU process/thread (`OMP_NUM_THREADS=1`):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-007939
python3 submission/PC-007939/run_all.py
python3 submission/PC-007939/analytic_3region_check.py
python3 submission/PC-007939/polish_checks.py
```
Outputs reside in `submission/PC-007939/data/` (`pb1d_summary.{json,csv}`, `vpb_aniso_summary.{json,csv}`, `aniso_correlations.{json,csv}`, `convergence.json`, `convergence_extra.json`).

---

## 8. Exact Scope, Caveats, and What Remains Open

- **Weakest numerical and theoretical steps:** (i) In the smooth-interface `M1_graphene_smooth` 3D VPB runs, $\Pi_{\text{tot}}$ amplitude retains a $\sim 4\text{--}10\%$ sensitivity to `k_max` ($40 \to 120\,\text{nm}^{-1}$) and boundary-cell alignment $\Delta z$ ($0.015 \to 0.0075\,\text{nm}$), because the ion-exclusion plane sits inside the $0.05\,\text{nm}$ $\tanh$ dielectric gradient; decay lengths $\lambda_{\text{app}}/\lambda_D$ remain converged to $< 0.06\%$ in constant-$\Delta z$ runs. (ii) The one-loop weak-coupling parameter $g = \kappa_D\ell_B$ crosses $1$ at $c_r \approx 0.17\,\text{M}$ and reaches $g = 2.96, 5.25, 7.81, 10.49$ at $1, 2, 3, 4\,\text{M}$ ($\Gamma = \ell_B/d = 3.35\text{--}4.90$), so 1-loop VPB is formally uncontrolled at $1\text{--}4\,\text{M}$ even for `M0_bulk` (which is why we also check Waisman–Lebowitz MSA, BSK, nonlocal solvent, and self-consistent screened anisotropic Bjerrum closures). (iii) In `M2_md_osc` (negative local $\varepsilon_\perp^{-1}$), only linearized Sturm–Liouville PB is unique; local nonlinear PB breaks down inside $\varepsilon_\perp^{-1} < 0$.
- **Model limits (what remains open):** We do *not* perform explicit-solvent all-atom MD, full 3D anisotropic hard-core primitive-model grand-canonical Monte Carlo with spatially varying $\varepsilon_\perp(z), \varepsilon_\parallel(z)$ across variable $h$, nonlocal tensorial kernel inversion $\varepsilon_{\alpha\beta}(\mathbf{r}, \mathbf{r}')$ with ions, quantum/electronic dispersion coupling, surface charge-regulation kinetics, or diffuse ion-cluster formation (as hypothesized in `arXiv:2603.08326`). Within our continuum, one-loop VPB, and bulk/slit correlation-closure frameworks, dielectric anisotropy of water does not account for anomalous ($p=3$) underscreening; explaining the experimentally observed long-range tails requires physics beyond passive interfacial dielectric anisotropy (such as ion clustering, slow nonequilibrium interfacial relaxation, or experimental protocol/geometry effects).
