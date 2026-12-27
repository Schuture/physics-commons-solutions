# PC-015152: Spontaneous Magnetic Fields and Screening Supercurrents at Muon Stopping Sites in Candidate Time-Reversal-Symmetry-Breaking Superconductors

## Summary Verdict

**Verdict: `partial`** — We resolve quantitatively the hierarchy and screening reduction factors of all three proposed origins of zero-field $\mu$SR (ZF-$\mu$SR) signals at the published DFT+$\mu$ interstitial stopping sites in $\mathrm{LaNiC}_2$ ($Amm2$) and elemental $\mathrm{Re}$ ($P6_3/mmc$) (with $\mathrm{LaNiGa}_2$ as an anisotropic cross-check), and synthesize the resulting field distributions $P(B)$ and fitted ZF-$\mu$SR relaxation rates ($\Delta\Lambda$, $\Delta\sigma$). The work is classified as `partial` because ab initio values of the two-component mixed-gradient stiffness $Q^{12}_{ij}$, phase-locking parameter $\eta$, realistic domain spacing $D$, contact hyperfine spin density, and non-perturbative short-range Yu–Shiba–Rusinov (YSR) / triplet-impurity back-action are not determined from first principles.

### Headline Quantitative Findings

1. **Uniform bulk magnetization + London/Meissner screening (Module 1):**
   - **Direct microscopic screening shift is negligible:** At any bulk interstitial site, London screening modifies the periodic lattice dipolar coupling tensor $\mathbb{D}(\mathbf{r}_\mu)$ relative to the zero-macroscopic-field ($\mathbf{B}_{\rm macro}=0$) Lorentz-Ewald sum by only $O((a/\lambda_L)^2) \sim 10^{-7}\text{–}10^{-6}$ ($< 10^{-3}\text{ G}/\mu_B$ in $\mathrm{LaNiC}_2$, $< 10^{-2}\text{ G}/\mu_B$ in $\mathrm{Re}$).
   - **Macroscopic Meissner screening reconciles $\mathrm{LaNiC}_2$ $\mu$SR ($\sim 0.10\text{ G}$) vs SQUID ($\sim 10^{-5}\text{ G}$):** For a uniform bulk spontaneous magnetization $\mathbf{M}_0$ with $\mu_0 M_0 < H_{c1}$, bulk Meissner surface currents cancel $\mathbf{B}_{\rm macro} \to 0$ inside the crystal while retaining 100% of $\mathbf{B}_{\rm dip}'(\mathbf{r}_\mu) - \frac{2}{3}\mu_0\mathbf{M}_0$ at the muon site (changing $|\mathbf{B}_{\rm loc}|$ by **$1.51\times$** for $\mathbf{m}\parallel c$ and **$0.75\times$** for $\mathbf{m}\parallel a$ relative to an unscreened sphere, $N=1/3$, where $\mathbf{B}_{\rm Lor}+\mathbf{B}_{\rm demag}=0$ and $\mathbf{B}_{\rm loc}=\mathbf{B}_{\rm dip}'$; relative to an unscreened needle, $N=0$, the ratios are $2.04\times$ and $0.66\times$). Simultaneously, they suppress the apparent external SQUID moment to $M_{\rm app}/M_0 = \frac{2\lambda}{L}\tanh(\frac{L}{2\lambda})$ (slab), $\frac{2\lambda}{R}\frac{I_1(R/\lambda)}{I_0(R/\lambda)}$ (cylinder), and $\frac{3\lambda}{R}(\coth\frac{R}{\lambda} - \frac{\lambda}{R})$ (sphere). At the Huddart et al. (2021) relaxed $\mathrm{LaNiC}_2$ site $(0.004, 0.498, 0.112)$, $B_{\rm loc} = 0.10\text{ G}$ ($\mathbf{m}\parallel c$) requires $\mu_s = 2.45\times 10^{-5}\,\mu_B/\mathrm{Ni}$ ($\mu_0 M_0 = 0.0509\text{ G}$), yielding $\mu_0 M_{\rm app} = 3.15\times 10^{-5}\text{ G}$ for a $0.5\text{ mm}$ slab ($1.58\times 10^{-5}\text{ G}$ for $1.0\text{ mm}$) — matching Sumiyama et al. (2015) ($\sim 10^{-5}\text{ G}$ along $c$) without tuning! However, a *spatially uniform* $B_{\rm loc}=0.10\text{ G}$ gives a **purely Gaussian** broadening $\Delta\sigma = 0.0049\,\mu\text{s}^{-1}$ (and Hillier-fit $\Delta\Lambda = 0.0002\,\mu\text{s}^{-1}$), far below the exponential relaxation $\Delta\Lambda \approx \gamma_\mu \times 0.10\text{ G} \approx 0.0085\,\mu\text{s}^{-1}$ reported in polycrystalline $\mathrm{LaNiC}_2$.
   - **Exact $\mathcal{P}\mathcal{T}$ vanishing theorem for elemental $\mathrm{Re}$:** In $P6_3/mmc$ $\mathrm{Re}$, the lowest-energy DFT+$\mu$ octahedral site $(0,0,0)$ (Wyckoff $2a$, $H_f = -2.16\text{ eV}$, $0.50\text{ eV}$ below the tetrahedral site) is an inversion center exchanging the two sublattices $\mathrm{Re1}\leftrightarrow\mathrm{Re2}$. Assuming opposite collinear moments $\mathbf{m}(\mathrm{Re2})=-\mathbf{m}(\mathrm{Re1})$ as stated in Csire et al. (PRB 106, L020501, 2022; arXiv:2005.05702), $\mathcal{P}\mathcal{T}$ is preserved, which forces **both** $\mathbf{B}(0,0,0) \equiv \mathbf{0}$ and the Fermi-contact spin density $\mathbf{s}(0,0,0) \equiv \mathbf{0}$ identically (for spin, dipolar, and orbital currents, with or without symmetric outward NN relaxation or screening; numerically $\le 5.7\times 10^{-12}\text{ G}/\mu_B$). *(Caveat: if in-plane moments instead preserved $6_3\mathcal{T}$ with $\mathbf{m}(\mathrm{Re2}) = -R_{60}\mathbf{m}(\mathrm{Re1})$ rather than $-\mathbf{m}(\mathrm{Re1})$, $\mathcal{P}\mathcal{T}$ would not hold.)* Conversely, at the metastable tetrahedral site $(\frac{2}{3},\frac{1}{3},0.388)$ ($H_f=-1.67\text{ eV}$), the staggered dipolar tensor is $\mathrm{diag}(+3650,+3650,-7300)\text{ G}/\mu_B$ (with Huddart's outward displacements), giving $7.3\text{–}14.6\text{ G}$ for $\mu_s = 0.002\,\mu_B/\mathrm{Re}$ and $36.5\text{–}73.0\text{ G}$ for $\mu_s = 0.01\,\mu_B/\mathrm{Re}$ — $36\text{–}365\times$ larger than Shang et al. (2018)'s $0.20\text{ G}$ ($17.5\,\mu\text{T}$ in Table SI) and excluded by the absence of coherent $0.1\text{–}1\text{ MHz}$ precession in ZF-$\mu$SR.

2. **Anisotropic two-component Ginzburg–Landau (GL) domain walls & current sheets (Module 2):**
   - We reproduce the Speight, Winyard & Babaev (arXiv:2106.00475, PRB 104, 174515, 2021) Appendix A benchmarks exactly ($H_{c2}$ to 5 digits; all 5 linearized complex masses at $\mathbf{n}=[1,1,0]/\sqrt{2}$ to 4 digits; flux neutrality $\int \mathbf{B}\,dx_1 = 0$ to $\le 8.2\times 10^{-17}$; free right-boundary global U(1) phase $\delta_R$ enforces $J_1 \to 0$ with $|J_1| \le 1.1\times 10^{-5}$ and eliminates spurious $O(1/L)$ energy drift).
   - Calibrating an orthorhombic $C_{2v}$ two-component GL model to single-crystal $\mathrm{LaNiC}_2$ ($\lambda_{bc} = 154.8\text{ nm}$, $\xi_{bc} = 46.4\text{ nm}$, $\kappa_{bc} = 3.34$, $H_{c2}^{\parallel a} = 1530\text{ G}$; Sundar et al., arXiv:2011.02503), the sampled off-axis domain walls (selecting the lower-energy winding throughout, including the $\eta$ sweep) produce peak screened spontaneous fields $B_{\rm max} = 0.64\text{–}8.57\text{ G}$ (exact zero along principal axes $\hat{a},\hat{b},\hat{c}$), lobe widths $215\text{–}627\text{ nm}$ ($214.5\text{–}627.1\text{ nm}$; mixed-mode decay length $\ell_1 = 166\text{–}176\text{ nm}$ across the orientation scan), and screening reduction factors $S_{\rm DW} = B_{\rm max}^{\rm scr}/B_{\rm max}^{\rm unscr} = 0.076\text{–}0.59$ ($1.7\text{–}13.1\times$ reduction relative to the unscreened Biot–Savart field of the longitudinal-current-conserving matter current) over the sampled cases. Even at $Q^{12}=0$, distinct band-anisotropy ratios ($Q^{11}\not\propto Q^{22}$) produce $B_{\rm max} = 2.35\text{ G}$ along $[1,1,1]$.
   - **Wall-energy hierarchy and pinning requirement:** In the orientation scan ($s_{12}=0.25, s_y=-1, \eta=1.0$), the field-free $[1,0,0]$ wall has the lowest energy ($E=0.1504$, followed by $[1,0,1]$ at $0.1525$ and $[0,0,1]$ at $0.1541$), whereas the $[1,1,1]$ wall used for the relaxation-rate match costs $17.7\%$ (about $18\%$) more ($E=0.1770$; similarly, for the weak $s_{12}=0.05$ calibration, $[1,0,0]$ has $E=0.1605$ while $[1,1,1]$ costs $12.0\%$ more at $E=0.1798$). Consequently, the nonzero domain-wall fields and the relaxation-rate match below apply to walls held away from the lowest-energy $[1,0,0]$ orientation—for example by pinning, grain/twin boundaries, or sample geometry—and are **not** a prediction for free flat walls in this model.
   - In periodic arrays of such off-axis $[1,1,1]$ walls of spacing $D$, the calibrated strong wall ($B_{\rm max} = 2.80\text{ G}$, $s_{12}=0.25$) yields Hillier fixed-$\sigma_n$ fitted $\Delta\Lambda = 0.0082\,\mu\text{s}^{-1}$ at $D = 5\,\mu\text{m}$ ($\Delta\Lambda = 0.0041\,\mu\text{s}^{-1}$ at $10\,\mu\text{m}$; weak wall $s_{12}=0.05$, $B_{\rm max}=1.51\text{ G}$ yields $\Delta\Lambda = 0.0096\,\mu\text{s}^{-1}$ at $D = 2\,\mu\text{m}$), matching the reported $\sim 0.10\text{ G}$ fitted $\Lambda_{\rm H}$ scale while carrying strictly zero bulk net moment ($\int \mathbf{B}\,dx_1 = 0$) — though pure Gaussian KT fits achieve lower RMSE than the fixed-$\sigma_n$ exponential fit (see Module 4).
   - For a localized current sheet of core width $\xi$ (e.g., twin boundary or chiral wall), exact Fourier screening gives $S_{\rm CS}(\kappa) = 1 - \kappa^{-1}\sqrt{\pi/2}\,\mathrm{erfcx}((\sqrt{2}\kappa)^{-1})$ (Gaussian profile), which equals **$0.0932$** ($10.7\times$ suppression) in clean type-I $\mathrm{Re}$ ($\kappa=0.35$), **$0.6999$** in $\mathrm{LaNiC}_2$ ($\kappa=3.34$), and **$0.9398$** in dirty type-II $\mathrm{Re}$ powder ($\kappa=20$) — a **$10.1\times$** screening-driven enhancement of type-II powder over clean type-I $\mathrm{Re}$ even for identical wall currents (`sech` profile: $0.0856/0.6541/0.9258$, ratio $10.8\times$).

3. **Muon-self-moment-induced supercurrent (Module 3):**
   - We pinpoint two errors in Pickett (arXiv:2602.12514v2, Nov 2026) Eq. (11): the Biot–Savart integrand for $\mathbf{A}^\mu \times \mathbf{r}'/r'^3$ has denominator $(\rho^2 + z^2)^3$, **not** $(\rho^2 + z^2)^{3/2}$, and the CGS prefactor is $-\mu/(4\pi\lambda_L^2)$ (not $-4\pi c \mu/\lambda_L^2$).
   - Solving the exact self-consistent isotropic London problem for a point dipole $\boldsymbol{\mu}_\mu$ inside a normal cavity of radius $r_c$ yields:
     $$B_z^{\rm sc}(0) = -\frac{\mu_0}{4\pi}\frac{2\mu_\mu}{3\lambda_L^2 r_c}\cdot\frac{1}{1 + r_c/\lambda_L + r_c^2/(3\lambda_L^2)}.$$
   - Including nonlocal Pippard/BCS electrodynamics softens the $1/r_c$ UV dependence to $\ln(\xi_{\rm eff}/r_c)$ and reduces $|\mathbf{B}^{\rm sc}(0)|$ by another factor of $40\text{–}250\times$. Across $\mathrm{LaNiC}_2$, $\mathrm{LaNiGa}_2$, clean type-I $\mathrm{Re}$, and dirty type-II $\mathrm{Re}$ powder, the induced self-field is **$7.4\times 10^{-6}\text{–}8.0\times 10^{-5}\text{ G}$** (London cavity at $r_c = r_{H_{c2}}$), **$1.3\times 10^{-7}\text{–}3.2\times 10^{-7}\text{ G}$** (Pippard/BCS), and **$2\times 10^{-8}\text{–}4\times 10^{-8}\text{ G}$** (smooth $\tanh^2((r-r_c)/\xi)$ GL recovery) — **$3\text{–}6$ orders of magnitude below $0.1\text{ G}$**.
   - Even with $\mathrm{LaNiGa}_2$'s measured $2.9\times$ penetration-depth anisotropy ($\lambda = 174, 509, 189\text{ nm}$), the transverse torque field $B_\perp^{\rm sc}(0)$ at $45^\circ$ off principal axes is $5.43\times 10^{-6}\text{ G}$ (London, $f_\perp = 0.074\text{ Hz}$) and $4.02\times 10^{-8}\text{ G}$ (Pippard, $f_\perp = 5.4\times 10^{-4}\text{ Hz}$). Moreover, clean type-I $\mathrm{Re}$ ($\lambda=70\text{ nm}$) yields a **$10.7\times$ larger** London self-field than dirty type-II $\mathrm{Re}$ powder ($\lambda=300\text{ nm}$), opposite to the experimental trend.

---

## Literature Context and Sources Opened

All references below were consulted directly:

- **Huddart et al.**, *Phys. Rev. Lett.* **127**, 237002 (2021) [PDF downloaded from ORA]: DFT+$\mu$ stopping sites and displacements in $\mathrm{Re}$ (octahedral $(0,0,0)$, $H_f=-2.16\text{ eV}$, $\sigma_{\rm VV}=0.372\text{ MHz}$, NN $+0.04\text{ \AA}$; tetrahedral $(\frac{2}{3},\frac{1}{3},0.388)$, $H_f=-1.67\text{ eV}$, $\sigma_{\rm VV}=0.420\text{ MHz}$, Re1 $+0.15\text{ \AA}$, Re2 $+0.09\text{ \AA}$) and $\mathrm{LaNiC}_2$ ($(0.004,0.498,0.112)$, $H_f=-2.01\text{ eV}$, $\sigma_{\rm VV}=0.120\text{ MHz}$, two NN Ni moved inward by $0.11$ and $0.14\text{ \AA}$ to $\approx 1.86\text{ \AA}$, three La moved outward by $0.02\text{–}0.06\text{ \AA}$). Also reports $<0.01\,\hbar/2$ per atom induced spin density in $\mathrm{LaNiC}_2$.
- **Ghosh et al.**, *Phys. Rev. B* **101**, 100506(R) (2020) [arXiv:1912.08160 HTML]: INT pairing model for $\mathrm{LaNiGa}_2$ ($Cmcm$, Ni $4i$ $(0,0.072,0)$), estimates $B_{\rm int} \approx \mu_0 \mu_s^0/(4\pi abc) \approx 0.3\text{ G}$ without stopping-site resolution or screening.
- **Csire, Annett, Quintanilla, Újfalussy**, *Phys. Rev. B* **106**, L020501 (2022) [arXiv:2005.05702 HTML]: magnetically textured state in elemental $\mathrm{Re}$ with opposite moments on Re1 and Re2 (zero net cell moment; text quotes $0.01\,\mu_B$, Fig. 1 caption quotes $0.002\,\mu_B$), estimates $B_{\rm int}^{\rm max} = \mu_0 \mu_s/(4\pi abc) \approx 0.06\text{ mT}$ ($0.6\text{ G}$) without stopping-site resolution or screening. (We note $0.002\,\mu_B \times \mu_0/(4\pi abc) = 0.055\text{ mT} \approx 0.06\text{ mT}$, missing the $4\pi$ of $\mu_0 M_0$ and the NN dipolar enhancement $V/r_{\rm NN}^3$.)
- **Speight, Winyard, Babaev**, *Phys. Rev. B* **104**, 174515 (2021) [arXiv:2106.00475 HTML]: dimensionless anisotropic two-component GL theory, linearized 12$\times$12 mode-mixing matrix $\Gamma(\hat{\mathbf{n}})$, clockwise/anticlockwise domain walls, and twisting in $s+id$.
- **Andersen, Kreisel, Hirschfeld**, *Front. Phys.* **12**, 1353425 (2024) [arXiv:2312.08099 HTML]: disorder/defect TRSB review; restates local current screening and material-specific magnitude as open.
- **Pickett**, arXiv:2602.12514v2 (Nov 2026 HTML): reviews ~20 "fragile magnetic superconductors", gives $\mathrm{LaNiGa}_2$ parameters ($a=4.29, b=17.83, c=4.27\text{ \AA}$, $\lambda_{\rm GL}=174, 509, 189\text{ nm}$, $\xi_{\rm GL}=51.5, 17.6, 47.3\text{ nm}$, $\kappa=3.38, 28.9, 4.00$, $H_{c2}=0.275, 0.094, 0.253\text{ T}$), explicitly notes in Sec. V.1.1 & Sec. VIII that the short-range muon-induced supercurrent field has not been quantified, and presents Eq. (11). (Note: Sec. IV.1 and Sec. XI.4.1 of v2 misquote Sumiyama's $10^{-5}\text{ G}$ as `0.01 G`, while Sec. XI writes `0.01 mG (μT)`; in fact $10^{-5}\text{ G} = 0.01\text{ mG} = 1\text{ nT}$.)
- **Sundar et al.**, arXiv:2011.02503 HTML: single-crystal $\mathrm{LaNiC}_2$ ($a=3.9578, b=4.5616, c=6.2001\text{ \AA}$, $T_c=2.7\text{ K}$, $H_{c2}^{\parallel a}=1.53\text{ kOe}$, $\lambda_{bc}(0,0)=1548\pm 24\text{ \AA}$, $\xi_{bc}=464\text{ \AA}$, $\kappa_{bc}=3.34$, two nodeless gaps $\Delta_i(0)/k_B T_c = 1.82, 0.77$, $\sigma_n = 0.104\pm 0.002\,\mu\text{s}^{-1}$, crystal thickness $\sim 0.5\text{ mm}$).
- **Hillier, Quintanilla, Cywinski**, *Phys. Rev. Lett.* **102**, 117007 (2009) [arXiv:0901.3153 HTML]: polycrystalline $\mathrm{LaNiC}_2$ ZF-$\mu$SR fitted with $G_{\rm KT}(\sigma,t)\exp(-\Lambda t)$, $\sigma_n = 0.08\,\mu\text{s}^{-1}$, electrostatic minimum $(1/2,1/2,0)$, characteristic spontaneous field $0.10\text{ G}$ (per Sundar et al. 2020).
- **Shang et al.**, *Phys. Rev. Lett.* **121**, 257002 (2018) [arXiv:1811.11793 HTML]: strained type-II $\mathrm{Re}$ powder ($T_c=2.7\text{ K}$), combined KT fit showing $\Delta\sigma > 0$ below $T_c$ (Table SI: $\sigma_n=0.326\,\mu\text{s}^{-1}$, fixed $\Lambda=0.003\,\mu\text{s}^{-1}$, $B_{\rm int}=17.5\,\mu\text{T}$, rounded to $0.02\text{ mT} = 0.20\text{ G}$ in main text).
- **Jonas et al.**, *Phys. Rev. B* **105**, L020503 (2022) [arXiv:2202.03171 HTML]: arc-melted strain-relieved type-I $\mathrm{Re}$ ($T_c^{\rm I}=1.7\text{ K}$, $\sigma_n=0.325(2)\,\mu\text{s}^{-1}$, normal above $25\text{ mT}$), no TRSB, quantum muon diffusion observed.

Additional literature checks through late 2026 (`arXiv:2610.37366` $\mathrm{LaNiGa}_2$ thin films, `arXiv:2412.10818` $\mathrm{LaNiGa}_2$ pressure dome, `arXiv:2311.00069` $\mathrm{LaNiGa}_2$ $\mu$SR gap, Ashcroft & Krusch PRD 2020 magnetic-impurity/vortex analogy) confirm no prior publication computes the combined site-resolved screened $P(B)$, finite-body Meissner suppression, calibrated $\mathrm{LaNiC}_2$ GL domain walls, and nonlocal muon-self-supercurrent field.

---

## Independent Verification of Crystal Geometries & Van Vleck Moments

To confirm our lattice coordinates match Huddart et al. (2021) and Hillier et al. (2009) before computing dipolar fields:
- $\mathrm{LaNiC}_2$ ($Amm2$, $a=3.9578, b=4.5616, c=6.2001\text{ \AA}$, La $2a$ $(0,0,0)$, Ni $2b$ $(\frac{1}{2},0,z_{\rm Ni})$ with $z_{\rm Ni}=0.612$, A-centering $+(0,\frac{1}{2},\frac{1}{2})$):
  - At Huddart's $(0.004,0.498,0.112)$, the three nearest La lie in the $bc$ plane at $2.375, 2.393, 2.406\text{ \AA}$, and two Ni lie along the $a$ axis at $1.963, 1.995\text{ \AA}$ (becoming $\approx 1.85\text{ \AA}$ after Huddart's $0.11\text{–}0.14\text{ \AA}$ inward shifts). The unrelaxed $^{139}\mathrm{La}$ strong-quadrupolar ($\frac{4}{9}$ Hayano factor) second moment is $0.1190\text{ MHz}$ (Huddart Table I: $0.120\text{ MHz}$).
  - At Hillier's $(0.5,0.5,0.0)$, $^{139}\mathrm{La}$ gives $\sigma_{\rm VV}^{\rm strong\text{-}Q}=0.0775\text{ MHz}$ (Hillier 2009: $0.08\text{ MHz}$), but with $z_{\rm Ni}=0.612$ it sits only $0.694\text{ \AA}$ from an A-centered Ni atom (explaining why full DFT+$\mu$ relaxation shifts the muon to $x\approx 0$).
- $\mathrm{Re}$ ($P6_3/mmc$, $a=2.761, c=4.456\text{ \AA}$, Re $2c$ $(\frac{1}{3},\frac{2}{3},\frac{1}{4}), (\frac{2}{3},\frac{1}{3},\frac{3}{4})$):
  - Octahedral $(0,0,0)$: six NN Re at $1.945\text{ \AA}$; unrelaxed $\sigma_{\rm VV}^{\rm strong\text{-}Q}=0.380\text{ MHz}$ (Huddart relaxed $+0.04\text{ \AA}$: $0.372\text{ MHz}$).
  - Tetrahedral $(\frac{2}{3},\frac{1}{3},0.388)$: NN Re at $1.613\text{ \AA}$ (Re1) and $3\times 1.709\text{ \AA}$ (Re2); unrelaxed $\sigma_{\rm VV}^{\rm strong\text{-}Q}=0.478\text{ MHz}$ (Huddart relaxed $+0.15/+0.09\text{ \AA}$: $0.420\text{ MHz}$).

---

## Module 1: Uniform Bulk Magnetization, London-Screened Dipolar Sums, and Finite-Body Meissner Suppression

### Method & Analytical Verification
For a periodic magnetic lattice in an anisotropic London superconductor with $\mathbf{J}_s = -\mu_0^{-1}\boldsymbol{\Gamma}(\mathbf{A}-\nabla\phi)$, $\boldsymbol{\Gamma}=\mathrm{diag}(\lambda_a^{-2},\lambda_b^{-2},\lambda_c^{-2})$, the exact Fourier-space field of the lattice is:
$$\tilde{\mathbf{B}}(\mathbf{G}) = -\mu_0\,[\mathbf{G}]_\times\Big((G^2\mathbb{I}-\mathbf{G}\mathbf{G}^T)+\boldsymbol{\Gamma}\Big)^{-1}[\mathbf{G}]_\times \tilde{\mathbf{M}}(\mathbf{G}),\qquad \mathbf{G}\neq\mathbf{0},$$
with $\tilde{\mathbf{B}}(\mathbf{0})=\mathbf{0}$ in the bulk Meissner state ($\mathbf{B}_{\rm macro}=0$). Separating $\tilde{\mathbf{B}} = \tilde{\mathbf{B}}_{\rm bare} + (\tilde{\mathbf{B}} - \tilde{\mathbf{B}}_{\rm bare})$ gives $\mathbb{D}_{\rm scr} = \mathbb{D}_{\rm bare}^{\rm Ewald} + \Delta\mathbb{D}_{\rm scr}$, where $\mathbb{D}_{\rm bare}^{\rm Ewald} = \mathbb{D}_{\rm dip}' - \frac{2}{3}\mu_0 M_0 \mathbb{I}$ is exact for $\mathbf{B}_{\rm macro}=0$ and $\Delta\mathbb{D}_{\rm scr}$ decays as $O(1/(G^2\lambda^2))$.

- **SymPy verification** of exact isotropic Yukawa-London dipole $\mathbf{B}_\lambda(\mathbf{r})$: formula diff $= 0.0$, $\nabla\cdot\mathbf{B}_\lambda = 0.0$, $(\nabla^2-\lambda^{-2})\mathbf{B}_\lambda = 0.0$.
- **Simple-cubic benchmark** at $(\frac{1}{2},\frac{1}{2},\frac{1}{2})$ ($a=4\text{ \AA}$): exact $-\frac{2}{3}\mu_0 M_0 = -1213.9651\text{ G}/\mu_B$ vs Ewald $-1213.9651\text{ G}/\mu_B$ (rel. err $3.57\times 10^{-11}$). Direct real-space Yukawa sum at $\lambda=4a$ converges monotonically toward Ewald ($-1211.4152\text{ G}/\mu_B$): $-966.61$ ($3\lambda$), $-1160.14$ ($5\lambda$), $-1200.31$ ($7\lambda$).
- **Non-cubic $\alpha$-invariance check** on $\mathrm{LaNiC}_2$ ($\alpha a_{\rm typ} = 1.5, 2.5, 3.5$): $\mathrm{diag}(3074.71064647, -3669.93673346, -3569.32007645)\text{ G}/\mu_B$ identical to all 12 digits.
- **Exact finite-body Meissner screening for uniform $\mathbf{M}_0$:**
  - Slab (thickness $L$): $B_z(x) = \mu_0 M_0 \frac{\cosh(x/\lambda)}{\cosh(L/2\lambda)}$, $M_{\rm app}/M_0 = \frac{2\lambda}{L}\tanh(\frac{L}{2\lambda})$.
  - Cylinder (radius $R$): $M_{\rm app}/M_0 = \frac{2\lambda}{R}\frac{I_1(R/\lambda)}{I_0(R/\lambda)}$.
  - Sphere (radius $R$, $u=R/\lambda$): exact match of $A_{\rm in}=C_{\rm in} i_1(r/\lambda)\sin\theta$ to dipole exterior gives $M_{\rm app}/M_0 = \frac{3}{u}(\coth u - \frac{1}{u})$, verified against `scipy.integrate.solve_bvp`:

| $u = R/\lambda$ | Analytic | `solve_bvp` | Abs. error |
|---|---|---|---|
| 0.5 | 0.9837204824 | 0.9837204824 | $3.33\times 10^{-16}$ |
| 2.0 | 0.8059720811 | 0.8059720811 | $5.11\times 10^{-15}$ |
| 5.0 | 0.4800544824 | 0.4800544824 | $1.39\times 10^{-15}$ |
| 15.0 | 0.1866666667 | 0.1866666667 | $1.67\times 10^{-16}$ |

### Site-Resolved Bulk Dipolar Tensors & Screening

| Material & Site | State | $\mathbb{D}_{\rm dip}'$ diag ($\text{G}/\mu_B$) | $\mathbb{D}_{\rm scr}$ diag ($\text{G}/\mu_B$) | Direct London shift $\Delta\mathbb{D}_{\rm scr}$ ($\text{G}/\mu_B$) |
|---|---|---|---|---|
| $\mathrm{LaNiC}_2$ $(0.004,0.498,0.112)$ unrel. | FM ($\mu_0 M_0 = 2082.3\text{ G}/\mu_B$) | $(+4462.9, -2281.8, -2181.1)$ | $(+3074.7, -3669.9, -3569.3)$ | $(-9.0, +5.9, +5.8)\times 10^{-4}$ |
| $\mathrm{LaNiC}_2$ $(0.004,0.498,0.112)$ rel. Ni | FM (Ni $-0.11/-0.14\text{ \AA}$) | — | $(+4117.5, -4191.3, -4090.7)$ | $(-9.0, +5.9, +5.8)\times 10^{-4}$ |
| $\mathrm{LaNiC}_2$ $(0.5,0.5,0.0)$ ($0.69\text{ \AA}$ from Ni) | FM | $(-27894, -27603, +55497)$ | $(-29282, -28991, +54109)$ | $(-1.5, -1.8, -3.8)\times 10^{-3}$ |
| $\mathrm{Re}$ oct $(0,0,0)$ | Staggered ($\mathbf{M}_0=0$) | $(0,0,0)$ | $(\le 5.7\times 10^{-12})$ | $\le 6.1\times 10^{-18}$ |
| $\mathrm{Re}$ tet $(\frac{2}{3},\frac{1}{3},0.388)$ unrel. | Staggered ($\mathbf{M}_0=0$) | $(+4410.7, +4410.7, -8821.4)$ | $(+4410.7, +4410.7, -8821.4)$ | $(-9.6, -9.6, +4.0)\times 10^{-3}$ |
| $\mathrm{Re}$ tet $(\frac{2}{3},\frac{1}{3},0.388)$ rel. | Staggered ($+0.15/+0.09\text{ \AA}$) | — | $(+3649.9, +3649.9, -7299.9)$ | $(-9.6, -9.6, +4.0)\times 10^{-3}$ |
| $\mathrm{LaNiGa}_2$ $(0.5,0,0.5)$ | FM ($\mu_0 M_0 = 1427.3\text{ G}/\mu_B$) | — | $(-284.1, -2267.0, -303.4)$ | $(-7.0, +10.9, -8.3)\times 10^{-4}$ |

*(Sensitivity to $z_{\rm Ni} \in [0.58, 0.64]$ in $\mathrm{LaNiC}_2$ changes $D_{zz}$ by only $2.8\%$ — from $-3469.4$ to $-3569.3\text{ G}/\mu_B$ unrelaxed. Anisotropic $\lambda=(100,155,240)\text{ nm}$ gives $\Delta\mathbb{D}_{\rm scr} = (-5.0,-14.3,-4.1)\times 10^{-4}\text{ G}/\mu_B$. For $\mathrm{LaNiC}_2$ relaxed Ni, unscreened sphere $N=1/3$ ($\mathbf{B}_{\rm loc}=\mathbf{B}_{\rm dip}'$) gives $D_{xx}=+5505.7, D_{zz}=-2702.5\text{ G}/\mu_B$ vs Meissner-screened $+4117.5, -4090.7\text{ G}/\mu_B$ (ratios $0.748\times$ and $1.514\times$); unscreened needle $N=0$ ($\mathbf{B}_{\rm dip}'+\frac{1}{3}\mu_0\mathbf{M}_0$) gives $+6199.8, -2008.5\text{ G}/\mu_B$ (ratios $0.664\times$ and $2.037\times$).)*

### Exact $\mathcal{P}\mathcal{T}$ Null Theorem for $\mathrm{Re}$ Octahedral Site $(0,0,0)$
In $P6_3/mmc$, spatial inversion $\mathcal{P}$ about the octahedral $2a$ site $(0,0,0)$ maps $\mathrm{Re1}=(\frac{1}{3},\frac{2}{3},\frac{1}{4}) \mapsto \mathrm{Re2}=(\frac{2}{3},\frac{1}{3},\frac{3}{4})$. Assuming opposite collinear moments $\mathbf{m}(\mathrm{Re2})=-\mathbf{m}(\mathrm{Re1})$ as stated in Csire et al. (2022), the combined operation $\mathcal{P}\mathcal{T}$ is a symmetry. Because $\mathbf{B}(\mathbf{r})$ and $\mathbf{s}(\mathbf{r})$ are $\mathcal{P}$-even, $\mathcal{T}$-odd axial vectors, $\mathcal{P}\mathcal{T}$ demands $\mathbf{B}(\mathbf{r}) = -\mathbf{B}(-\mathbf{r})$ and $\mathbf{s}(\mathbf{r}) = -\mathbf{s}(-\mathbf{r})$, hence **$\mathbf{B}(\mathbf{0})\equiv\mathbf{0}$ and $\mathbf{s}(\mathbf{0})\equiv\mathbf{0}$ identically** (including all multipoles, Fermi-contact hyperfine coupling, orbital currents, and screening). *(If in-plane moments instead preserved $6_3\mathcal{T}$ with $\mathbf{m}(\mathrm{Re2})=-R_{60}\mathbf{m}(\mathrm{Re1})$, $\mathcal{P}\mathcal{T}$ would not hold.)* Zero-point motion ($\sigma_{\rm zp}=0.08\text{ \AA}$) yields an instantaneous RMS gradient field of $1086.6\text{ G}/\mu_B$ ($\mathbf{m}\parallel c$) and $1023.6\text{ G}/\mu_B$ ($\mathbf{m}\parallel a$) that time-averages to zero on the muon timescale.

### Ewald Convergence Table ($\mathrm{LaNiC}_2$ Huddart unrelaxed; one step beyond relied-upon `5a, 8(2pi/a)`)

| $r_{\rm cut}/a_{\rm typ}$ | $g_{\rm cut}/(2\pi/a_{\rm typ})$ | $N_G$ | $D_{xx}$ ($\text{G}/\mu_B$) | $D_{yy}$ ($\text{G}/\mu_B$) | $D_{zz}$ ($\text{G}/\mu_B$) |
|---|---|---|---|---|---|
| 3 | 4 | 270 | 3074.70975072 | −3669.93613917 | −3569.31949217 |
| 4 | 6 | 900 | 3074.70983758 | −3669.93621796 | −3569.31965036 |
| 5 | 8 | 2170 | 3074.70989637 | −3669.93603959 | −3569.31945750 |
| 6 | 10 | 4170 | 3074.70985456 | −3669.93598134 | −3569.31937617 |
| 7 | 12 | 7262 | 3074.70983424 | −3669.93599338 | −3569.31939076 |

*(Converged to $2\times 10^{-8}$ relative. Re tetrahedral convergence likewise agrees to $5\times 10^{-15}$ relative between $r_{\rm cut}=5a$ and $7a$.)*

### Apparent SQUID Moment in $\mathrm{LaNiC}_2$ ($\lambda_{bc} = 154.8\text{ nm}$, single domain, $\mathbf{m}\parallel c$)

| Crystal size $L$ ($\mu\text{m}$) | $L/\lambda$ | Slab $M_{\rm app}/M_0$ | Sphere $M_{\rm app}/M_0$ | $\mu_0 M_{\rm app}$ (slab, for $B_{\rm loc}=0.10\text{ G}$) |
|---|---|---|---|---|
| 1.0 | 6.5 | $3.09\times 10^{-1}$ | $6.44\times 10^{-1}$ | $1.57\times 10^{-2}\text{ G}$ |
| 10.0 | 64.6 | $3.10\times 10^{-2}$ | $9.00\times 10^{-2}$ | $1.58\times 10^{-3}\text{ G}$ |
| 100.0 | 646 | $3.10\times 10^{-3}$ | $9.26\times 10^{-3}$ | $1.58\times 10^{-4}\text{ G}$ |
| 500.0 | 3230 | $6.19\times 10^{-4}$ | $1.86\times 10^{-3}$ | **$3.15\times 10^{-5}\text{ G}$** |
| 1000.0 | 6460 | $3.10\times 10^{-4}$ | $9.29\times 10^{-4}$ | **$1.58\times 10^{-5}\text{ G}$** |

For alternating $\pm M_0$ stripe domains of width $D$, the macroscopic flux sheet $B_z(x) = \mu_0 M_0 \frac{\sinh((D/2-x)/\lambda)}{\sinh(D/2\lambda)}$ reduces $B_{\rm rms}/(\mu_0 M_0)$ from $0.568$ ($D=\lambda$) to $0.224$ ($D=20\lambda$), $0.100$ ($D=100\lambda$), and $0.032$ ($D=1000\lambda$).

---

## Module 2: Anisotropic Two-Component GL Domain Walls & Screening Factor vs $\kappa$

### Benchmark Reproduction of Speight, Winyard & Babaev (arXiv:2106.00475)
Using the exact Appendix A parameters ($\alpha_1=\alpha_2=-0.5$, $\beta_1=4$, $\beta_2=6$, $\gamma=1.5$, $\eta=1.0$, $a_{1,2,3}=4,0.5,1$, $b_{1,2,3}=0.3,2,0.2$):
- $H_{c2}$ ($s+is$): basal $=1.6468$ (paper: $1.6468$), $c=4.2656$ (paper: $4.2656$).
- $H_{c2}$ ($s+id$): $c=2.6596$ (paper: $2.6596$), $[110]=1.0493$ (paper basal minimum: $1.0245$).
- Linearized masses at $\hat{\mathbf{n}}=[1,1,0]/\sqrt{2}$ ($s+id$): $0.3347$ (0°), $0.3874$ (90°), $0.6505\pm 0.0837i$ (61.39°), $1.6308$ (12.82°) vs paper: $0.33, 0.39, 0.65\pm 0.084i, 1.63$.
- Nonlinear domain walls (L-BFGS-B with finite-difference-verified analytic gradient, gauge $A_1=0$, **free right-boundary global U(1) phase $\delta_R$** so $J_1 \to 0$ with no spurious $O(1/L)$ supercurrent, preconditioned by $\sqrt{2L/h}$, $|\int \mathbf{B}\,dx_1| \le 8.2\times 10^{-17}$). The unscreened reference field $B_{\rm unscr}$ is computed by integrating the longitudinal-current-conserving ($J_1=0$) matter-driven current $J_i^{\rm eff,mat} = J_i^{\rm mat} - (\langle R\rangle_{i1}/\langle R\rangle_{11}) J_1^{\rm mat}$:
  - $s+is$, $(0.1736,0,0.9848)$: CW $B_{\rm max}=0.006197$, $B_{\rm unscr}=0.07746$ ($S_{\rm DW}=0.080$), $E=0.018615$, $\delta_R=+145.8^\circ$ ($\|\nabla F\|_\infty=2.7\times 10^{-6}$, $|J_1|=1.3\times 10^{-6}$); ACW $B_{\rm max}=0.004891$, $B_{\rm unscr}=0.08178$ ($S_{\rm DW}=0.060$), $E=0.015404$, $\delta_R=-132.7^\circ$ ($|J_1|=1.2\times 10^{-7}$) — reproducing CW/ACW non-degeneracy and zero twist.
  - $s+id$, $(-0.5878,-0.8090,0)$: $B_{\rm max}=0.010134$ ($B_{\rm max}/H_{c2}=0.0097$), $B_{\rm unscr}=0.06123$ ($S_{\rm DW}=0.166$), $E=0.014668$, $\delta_R=+12.6^\circ$, $|J_1|=2.3\times 10^{-7}$, zero twist (basal great circle).
  - $s+id$, $(-0.5,-0.7,0.5)$: $B_{\rm max}=0.011286$, $B_{\rm unscr}=0.08829$ ($S_{\rm DW}=0.128$), $E=0.016735$, $\delta_R=+46.3^\circ$, $|J_1|=3.0\times 10^{-7}$, twist $30.9^\circ$.
  - $s+id$, $(1,0,0)$: $B_{\rm max}=0.000000$ (exact axis null), $E=0.015959$, $\delta_R=-14.0^\circ$.

**Convergence table for twisting $s+id$ wall $(-0.5,-0.7,0.5)$ with free $\delta_R$ (one refinement beyond relied-upon $N=401, L=25$):**

| $N$ | $L$ | $h$ | $E$ | $B_{\rm max}$ | Twist (deg) | $\delta_R$ (deg) | $|J_1|_{\max}$ | Flux res. |
|---|---|---|---|---|---|---|---|---|
| 101 | 15.0 | 0.3000 | 0.01673788 | 0.01129411 | 30.12 | $+45.90$ | $1.6\times 10^{-6}$ | $3.3\times 10^{-17}$ |
| 201 | 20.0 | 0.2000 | 0.01673403 | 0.01128580 | 30.69 | $+46.28$ | $8.4\times 10^{-7}$ | $1.3\times 10^{-17}$ |
| 401 | 25.0 | 0.1250 | 0.01673465 | 0.01128647 | 30.90 | $+46.33$ | $3.0\times 10^{-7}$ | $0.0$ |
| 801 | 35.0 | 0.0875 | 0.01673489 | 0.01128600 | 31.02 | $+46.34$ | $3.5\times 10^{-7}$ | $8.2\times 10^{-17}$ |
| 1201 | 45.0 | 0.0750 | 0.01673495 | 0.01128612 | 30.91 | $+46.34$ | $2.6\times 10^{-7}$ | $3.4\times 10^{-17}$ |
| 1601 | 60.0 | 0.0750 | 0.01673495 | 0.01128604 | 30.88 | $+46.35$ | $6.0\times 10^{-7}$ | $6.5\times 10^{-18}$ |

*(Floating $\delta_R$ completely removes the $O(1/L)$ drift: $E$ converges to 8 digits, $B_{\rm max}$ to 6 digits, and $\delta_R$ to $0.02^\circ$ from $N=401,L=25$ to $N=1601,L=60$.)*

### Orthorhombic $C_{2v}$ $\mathrm{LaNiC}_2$-Calibrated Domain Walls
Parameters: $\alpha=(-1,-0.35)$, $\beta=(1,1)$, $\gamma=0.05$, $\eta=1.0$ ($u_1/u_2=1.554$, capturing two distinct gaps), $Q^{11}=q_0\,\mathrm{diag}(1,0.7,1.6)$, $Q^{22}=q_0\,\mathrm{diag}(0.55,0.945,0.56)$, $Q^{12}_{ii}=s_{12}\sqrt{Q^{11}_{ii}Q^{22}_{ii}}$ (with $Q^{12}_{yy}$ multiplied by $s_y=\pm 1$), $q_0=0.34611$, calibrated at $s_{12}=0.25, s_y=-1$ to $H_{c2}^{\parallel a}=1530\text{ G}$, $\lambda_{bc}=154.8\text{ nm}$, $\kappa_{bc}=3.336$ ($B_{\rm scale}=272.20\text{ G}$, $\ell_0=110.01\text{ nm}$; across $s_{12}\in[0,0.5]$, $\kappa_{bc}\in[3.29,4.06]$; across $\eta\in[0.1,2.5]$ with fixed $Q_{\rm ref}$ and $\ell_0$ rescaled to $\lambda_{bc}=154.8\text{ nm}$, $\kappa_{bc}\in[3.00,3.51]$). Every case in the orientation scan, $s_{12}$ sweep, and $\eta$ sweep is solved from both initial windings ($\pm 1$) on the $(N=401, L=30)$ grid, keeping the lower-energy wall.

| Sweep & Case | Wall energy $E$ | Winding | $B_{\rm max}$ (G) | $B_{\rm unscr}$ (G) | $S_{\rm DW}=B_{\rm max}/B_{\rm unscr}$ | Lobe width (nm) | Twist (deg) | $\delta_R$ (deg) |
|---|---|---|---|---|---|---|---|---|
| Orient $[1,0,0]$ ($s_{12}=0.25, s_y=-1$) | **0.1504** | acw | 0.00 | 0.00 | — | 0 | 0.0 | $-25.3$ |
| Orient $[1,0,1]$ | 0.1525 ($+1.4\%$) | acw | 1.44 | 3.64 | 0.397 | 231.0 | 0.0 | $-21.3$ |
| Orient $[0,0,1]$ | 0.1541 ($+2.5\%$) | acw | 0.00 | 0.00 | — | 0 | 0.0 | $-17.7$ |
| Orient $[1,1,1]$ | **0.1770** ($+17.7\%$) | acw | 2.80 | 4.72 | 0.594 | 214.5 | 13.8 | $-16.3$ |
| Orient $[1,1,0]$ | 0.1828 ($+21.5\%$) | cw | 7.46 | 17.29 | 0.432 | 264.0 | 0.0 | $+22.8$ |
| Orient $[0,1,1]$ | 0.1844 ($+22.6\%$) | cw | 8.57 | 21.57 | 0.397 | 247.5 | 0.0 | $+19.1$ |
| Orient $[0,1,0]$ | 0.1850 ($+23.0\%$) | cw | 0.00 | 0.00 | — | 0 | 0.0 | $+50.9$ |
| Orient $[0.58,0.81,0]$ | 0.1851 ($+23.1\%$) | cw | 7.16 | 16.97 | 0.422 | 264.0 | 0.0 | $+32.7$ |
| $s_{12}=0.00, s_y=+1$ ($[1,1,1]$) | 0.1801 | acw | 2.35 | 6.43 | 0.365 | 280.5 | 24.1 | $-13.1$ |
| $s_{12}=0.05, s_y=+1$ ($[1,1,1]$) | 0.1782 | acw | 3.01 | 8.07 | 0.373 | 272.3 | 24.6 | $-18.0$ |
| $s_{12}=0.05, s_y=-1$ ($[1,1,1]$) | 0.1798 | acw | 1.51 | 4.67 | 0.323 | 288.8 | 30.5 | $-14.0$ |
| $s_{12}=0.15, s_y=+1$ ($[1,1,1]$) | 0.1730 | acw | 3.74 | 9.80 | 0.381 | 264.0 | 24.9 | $-25.0$ |
| $s_{12}=0.15, s_y=-1$ ($[1,1,1]$) | 0.1787 | acw | 1.07 | 2.37 | 0.452 | 214.5 | 48.3 | $-15.4$ |
| $s_{12}=0.25, s_y=+1$ ($[1,1,1]$) | 0.1662 | acw | 4.07 | 10.46 | 0.389 | 255.8 | 25.2 | $-30.4$ |
| $s_{12}=0.50, s_y=+1$ ($[1,1,1]$) | 0.1424 | acw | 3.88 | 9.32 | 0.416 | 239.3 | 25.7 | $-40.8$ |
| $s_{12}=0.50, s_y=-1$ ($[1,1,1]$) | 0.1696 | acw | 7.40 | 13.45 | 0.550 | 231.0 | 13.2 | $-16.5$ |
| $\eta=0.1$ ($s_{12}=0.25, s_y=-1, [1,1,1]$) | **0.05724** (cw: 0.05771) | acw | **0.64** | 8.37 | **0.076** | **627.1** | 56.6 | $-32.8$ |
| $\eta=0.3$ ($s_{12}=0.25, s_y=-1, [1,1,1]$) | **0.09808** (cw: 0.09936) | acw | **1.00** | 6.78 | **0.147** | **451.6** | 55.8 | $-30.4$ |
| $\eta=1.0$ ($s_{12}=0.25, s_y=-1, [1,1,1]$) | 0.1770 | acw | 2.80 | 4.72 | 0.594 | 214.5 | 13.8 | $-16.3$ |
| $\eta=2.5$ ($s_{12}=0.25, s_y=-1, [1,1,1]$) | 0.3311 | acw | 6.83 | 11.79 | 0.579 | 229.1 | 14.4 | $-5.4$ |

*(Ranges over all sampled off-axis cases in the table above: $B_{\rm max} = 0.64\text{–}8.57\text{ G}$, $S_{\rm DW} = 0.076\text{–}0.59$ ($1.7\text{–}13.1\times$ screening suppression), and lobe widths $215\text{–}627\text{ nm}$ ($214.5\text{–}627.1\text{ nm}$). At $\eta=0.1$ and $\eta=0.3$, the two windings remain distinct local minima because $|\psi_2|$ stays finite in the wall core, and the anticlockwise winding ($+1$) has lower energy than the clockwise winding ($-1$): $E=0.05724$ vs $0.05771$ at $\eta=0.1$ and $E=0.09808$ vs $0.09936$ at $\eta=0.3$. Grid and domain-size checks for the widest $\eta=0.1$ ($+1$) wall confirm convergence: $(N=401, L=30)$ gives $E=0.0572427, B_{\rm max}=0.6374\text{ G}, S_{\rm DW}=0.07617, \text{lobe}=627.09\text{ nm}$; $(N=801, L=30)$ gives $E=0.0572497, B_{\rm max}=0.6378\text{ G}, S_{\rm DW}=0.07622, \text{lobe}=627.09\text{ nm}$; and $(N=801, L=60)$ gives $E=0.0572427, B_{\rm max}=0.6374\text{ G}, S_{\rm DW}=0.07616, \text{lobe}=627.09\text{ nm}$.)*

**Implication of the wall-energy orientation dependence:** Across the orientation scan ($s_{12}=0.25, s_y=-1, \eta=1.0$), the lowest-energy wall is the field-free $[1,0,0]$ principal axis ($E = 0.1504$, below the other two field-free principal axes $[0,0,1]$ at $0.1541$ and $[0,1,0]$ at $0.1850$, and below all sampled off-axis normals). The $[1,1,1]$ wall used for the Module 4 relaxation-rate match costs $17.7\%$ (about $18\%$) more ($E = 0.1770$), while the highest-field walls $[1,1,0]$ and $[0,1,1]$ cost $21.5\text{–}22.6\%$ more ($0.1828\text{–}0.1844$). The same ordering holds for the weak-wall calibration ($s_{12}=0.05, s_y=-1, \eta=1.0$): $[1,0,0]$ is lowest ($E = 0.1605$, field-free; $[0,0,1]$ is $0.1627$, $[0,1,0]$ is $0.2031$), and the $[1,1,1]$ wall costs $12.0\%$ more ($E = 0.1798$). Therefore, free flat domain walls in this model would orient along $[1,0,0]$ with zero spontaneous magnetic field; the nonzero domain-wall fields ($0.64\text{–}8.57\text{ G}$ over the sampled off-axis cases) and the $\mathrm{LaNiC}_2$ relaxation-rate match apply specifically to walls held away from the lowest-energy $[1,0,0]$ orientation—for example by defect/twin/grain-boundary pinning, sample geometry, or wall curvature—and are **not** a prediction for unconstrained flat walls.

### Exact Analytical Current-Sheet Screening Factor vs $\kappa = \lambda/\xi$
For a localized odd spontaneous current sheet $J_y^{\rm mat}(x) = J_0(x/\xi)e^{-x^2/(2\xi^2)}$ (unscreened field $B_z^{\rm unscr}(x) = -\mu_0 J_0\xi\,e^{-x^2/(2\xi^2)}$), the screened London solution satisfies $(\lambda^2\partial_x^2 - 1)B_z = \mu_0\lambda^2\partial_x J_y^{\rm mat}$ and yields:
$$S_{\rm CS}(\kappa) \equiv \frac{|B_z^{\rm scr}(0)|}{|B_z^{\rm unscr}(0)|} = 1 - \frac{1}{\kappa}\sqrt{\frac{\pi}{2}}\,\mathrm{erfcx}\!\left(\frac{1}{\sqrt{2}\kappa}\right) \xrightarrow{\kappa\ll 1} \kappa^2.$$
Key values (Gaussian profile): $\kappa=0.20$: $0.0360$; **$\kappa=0.35$ (clean type-I $\mathrm{Re}$): $0.0932$**; $\kappa=0.707$: $0.2421$; $\kappa=1.00$: $0.3443$; **$\kappa=3.34$ ($\mathrm{LaNiC}_2$): $0.6999$**; **$\kappa=20.0$ (dirty type-II $\mathrm{Re}$ powder): $0.9398$**; $\kappa=50.0$: $0.9753$. Profile robustness check using an odd `sech` wall ($J_y^{\rm mat} = J_0\tanh(x/\xi)\,\mathrm{sech}(x/\xi)$, $B_z^{\rm unscr} = -\mu_0 J_0\xi\,\mathrm{sech}(x/\xi)$): $\kappa=0.35$: **$0.0856$**; $\kappa=3.34$: **$0.6541$**; $\kappa=20.0$: **$0.9258$** (type-II/type-I enhancement ratio $10.8\times$ vs $10.1\times$ for Gaussian).

---

## Module 3: Exact Muon-Self-Moment-Induced Supercurrent

### Correction of Pickett (arXiv:2602.12514v2) Eq. (11)
For $\boldsymbol{\mu}_\mu = \mu_\mu \hat{z}$, $\mathbf{A}^\mu = \frac{\mu_0}{4\pi}\frac{\boldsymbol{\mu}_\mu\times\mathbf{r}'}{r'^3}$ gives $(\mathbf{A}^\mu\times\mathbf{r}')_z/r'^3 = -\frac{\mu_0}{4\pi}\frac{\mu_\mu \rho^2}{(\rho^2+z^2)^3}$ (verified symbolically in SymPy; Pickett Eq. (11) prints $(\rho^2+z^2)^{3/2}$ and CGS prefactor $-4\pi c\mu/\lambda_L^2$). The correct Born Biot–Savart integral for $r' > r_c$ is:
$$B_z^{\rm sc,Born}(0) = -\frac{\mu_0}{4\pi}\frac{\mu_\mu}{4\pi\lambda_L^2}\int_{r'>r_c}\frac{\rho^2\,d^3r'}{(\rho^2+z^2)^3} = -\frac{\mu_0}{4\pi}\frac{2\mu_\mu}{3\lambda_L^2 r_c} \quad \left(= -\frac{2\mu_\mu}{3\lambda_L^2 r_c}\text{ in CGS}\right).$$

### Exact Self-Consistent Cavity Solution & Cross-Checks
Inside a normal spherical cavity $r<r_c$ surrounded by a London superconductor ($r>r_c$), matching $\mathbf{A}_{\rm in}(r) = (\frac{\mu_0\mu_\mu}{4\pi r^2} + C_{\rm in}r)\sin\theta\,\hat{\phi}$ to $\mathbf{A}_{\rm out}(r) = C_{\rm out} k_1(r/\lambda_L)\sin\theta\,\hat{\phi}$ gives (SymPy ODE/BC residuals $= 0$):
$$B_z^{\rm sc}(0) = 2C_{\rm in} = -\frac{\mu_0}{4\pi}\frac{2\mu_\mu}{3\lambda_L^2 r_c}\cdot\frac{1}{1 + r_c/\lambda_L + r_c^2/(3\lambda_L^2)}.$$
In the $\lambda_L\to 0$ limit this reduces to $-\frac{\mu_0}{4\pi}\frac{2\mu_\mu}{r_c^3}$, exactly canceling $B_r(r_c)=0$ on the cavity wall. Cross-check against log-$r$ transformed `solve_bvp` ($w=r^2 a$, $w''-3w'-e^{2s}w=0$) and Biot–Savart quadrature agrees to $\le 3.5\times 10^{-8}$ (BVP) and $\le 1.2\times 10^{-14}$ (Biot–Savart) across $r_c=0.45\text{–}10\text{ \AA}$.

### Quantitative Results: Local London, Soft-Core GL, Pippard/BCS, ZPM, and Anisotropic Torque

| Material | $\lambda$ (nm) | $\xi_{\rm eff}$ (nm) | $r_c(H_{c2})$ ($\text{\AA}$) | London cavity ($r_c=H_{c2}$) | London cavity ($1\text{ \AA}$) | GL soft-core (quad) | GL $\tanh^2\frac{r-r_c}{\xi}$ | Pippard/BCS ($r_c=H_{c2}$) | Pippard ZPM ($0.08\text{ \AA}$) |
|---|---|---|---|---|---|---|---|---|---|
| $\mathrm{LaNiC}_2$ (type-II) | 154.8 | 46.4 | 0.389 | $-3.21\times 10^{-5}\text{ G}$ | $-1.25\times 10^{-5}\text{ G}$ | $-3.15\times 10^{-5}\text{ G}$ | $-3.90\times 10^{-8}\text{ G}$ | $-2.77\times 10^{-7}\text{ G}$ | $-3.11\times 10^{-7}\text{ G}$ |
| $\mathrm{LaNiGa}_2$ (type-II) | 256.0 | 35.0 | 0.355 | $-1.29\times 10^{-5}\text{ G}$ | $-4.57\times 10^{-6}\text{ G}$ | $-1.26\times 10^{-5}\text{ G}$ | $-2.05\times 10^{-8}\text{ G}$ | $-1.32\times 10^{-7}\text{ G}$ | $-1.47\times 10^{-7}\text{ G}$ |
| $\mathrm{Re}$ (clean type-I) | 70.0 | 200.0 | 0.766 | $-7.97\times 10^{-5}\text{ G}$ | $-6.10\times 10^{-5}\text{ G}$ | $-7.81\times 10^{-5}\text{ G}$ | $-2.39\times 10^{-8}\text{ G}$ | $-3.20\times 10^{-7}\text{ G}$ | $-3.89\times 10^{-7}\text{ G}$ |
| $\mathrm{Re}$ (dirty type-II powder) | 300.0 | 15.0 | 0.448 | $-7.43\times 10^{-6}\text{ G}$ | $-3.33\times 10^{-6}\text{ G}$ | $-7.28\times 10^{-6}\text{ G}$ | $-3.60\times 10^{-8}\text{ G}$ | $-1.91\times 10^{-7}\text{ G}$ | $-2.23\times 10^{-7}\text{ G}$ |

*(Even at an unphysical proton-radius cutoff $r_c = 1\text{ fm}$, Pippard/BCS $\mathrm{LaNiC}_2$ gives only $-7.04\times 10^{-7}\text{ G}$. Note that the $\tanh^2((r-r_c)/\xi)$ column assumes full superfluid suppression to zero at $r_c$ recovering over $\xi$, serving as a lower-bound bracket.)*

**Anisotropic transverse torque $B_\perp^{\rm sc}(0)$ (45° between principal axes, Fourier $q_{\rm max} = \pi/(2r_c)$):**
- Isotropic check ($\mathrm{LaNiC}_2$, $\lambda=154.8\text{ nm}$): $B_\perp = 1.17\times 10^{-15}\text{ G}$.
- $\mathrm{LaNiC}_2$ illustrative anisotropy $(100,155,240)\text{ nm}$, $\hat{\mu}\parallel [1,0,1]$: London $B_\perp = 1.24\times 10^{-5}\text{ G}$ ($21.8^\circ$, $f_\perp=0.168\text{ Hz}$); Pippard $B_\perp = 6.77\times 10^{-8}\text{ G}$ ($13.5^\circ$, $9.2\times 10^{-4}\text{ Hz}$).
- $\mathrm{LaNiGa}_2$ measured $(174,509,189)\text{ nm}$, $\hat{\mu}\parallel [1,1,0]$: London $B_\perp = 5.43\times 10^{-6}\text{ G}$ ($23.0^\circ$, $0.074\text{ Hz}$); Pippard $B_\perp = 4.02\times 10^{-8}\text{ G}$ ($15.5^\circ$, $5.4\times 10^{-4}\text{ Hz}$).
- $\mathrm{Re}$ type-I $(65,65,85)\text{ nm}$, $\hat{\mu}\parallel [1,0,1]$ (Pippard): $B_\perp = 2.65\times 10^{-8}\text{ G}$ ($4.4^\circ$, $3.6\times 10^{-4}\text{ Hz}$).

**Anisotropic quadrature convergence ($\mathrm{LaNiGa}_2$, London, $r_c=0.5\text{ \AA}$; one step beyond `n_ang=24, n_q=80`):**

| $n_\theta = n_\phi$ | $n_q$ | $B_\parallel$ (G) | $B_\perp$ (G) | Angle (deg) |
|---|---|---|---|---|
| 8 | 24 | $-1.2735468672\times 10^{-5}$ | $5.4692904078\times 10^{-6}$ | 23.241269 |
| 12 | 40 | $-1.2767318747\times 10^{-5}$ | $5.4367864520\times 10^{-6}$ | 23.066060 |
| 16 | 60 | $-1.2771584270\times 10^{-5}$ | $5.4324467635\times 10^{-6}$ | 23.042678 |
| 24 | 80 | $-1.2772373631\times 10^{-5}$ | $5.4316451926\times 10^{-6}$ | 23.038358 |
| 32 | 120 | $-1.2772399032\times 10^{-5}$ | $5.4316194422\times 10^{-6}$ | 23.038219 |

---

## Module 4: Field Distributions $P(B)$ and Fitted ZF-$\mu$SR Relaxation Rates

Static ZF-$\mu$SR polarization $G_z(t)$ convolving each spontaneous field distribution with the measured Gaussian nuclear Kubo–Toyabe field ($\mathrm{LaNiC}_2$ polycrystal: $\sigma_n=0.080\,\mu\text{s}^{-1}$, $t\in[0,12\,\mu\text{s}]$; single crystal: $\sigma_n=0.104\,\mu\text{s}^{-1}$; $\mathrm{Re}$: $\sigma_n=0.325\,\mu\text{s}^{-1}$, $t\in[0,8\,\mu\text{s}]$). Null check ($B_s=0$): $\max|G_z - G_{\rm KT}| = 4.04\times 10^{-9}$. Quadrature convergence (`n_orient = 20, 48, 80` on strong DW $D=5\,\mu\text{m}$): $\Lambda_{\rm H}=0.00822623\,\mu\text{s}^{-1}$, $\Delta\sigma_{\rm G}=0.03076350\,\mu\text{s}^{-1}$ identical to all 8 digits.

### $\mathrm{LaNiC}_2$ Unified Comparison ($\gamma_\mu = 2\pi\times 13.5539\text{ kHz/G} = 0.08516\text{ rad}\,\mu\text{s}^{-1}\,\text{G}^{-1}$)

| Origin | $B_{\rm rms}$ (G) | $\langle|B|\rangle$ (G) | $f(\ge 0.1\text{ G})$ | Hillier $\Delta\Lambda$ ($\mu\text{s}^{-1}$) | Gauss $\Delta\sigma$ ($\mu\text{s}^{-1}$) | Apparent SQUID (0.5 mm slab) |
|---|---|---|---|---|---|---|
| Uniform bulk $\mathbf{m}\parallel c$ ($2.45\times 10^{-5}\,\mu_B/\mathrm{Ni}$) | 0.100 | 0.100 | 1.000 | 0.0002 (rmse 0.0003) | **0.0049** (rmse 0.0000) | $3.15\times 10^{-5}\text{ G}$ |
| Uniform bulk $\mathbf{m}\parallel c$ ($1.0\times 10^{-4}\,\mu_B/\mathrm{Ni}$) | 0.409 | 0.409 | 1.000 | 0.0034 (rmse 0.0052) | 0.0202 (rmse 0.0000) | $1.29\times 10^{-4}\text{ G}$ |
| Single crystal $P(0)\parallel a$, $\mathbf{m}\parallel c$ ($0.10\text{ G}$) | 0.100 | 0.100 | 1.000 | 0.0003 | 0.0064 | $3.15\times 10^{-5}\text{ G}$ |
| Single crystal $P(0)\parallel c$, $\mathbf{m}\parallel c$ ($0.10\text{ G}$) | 0.100 | 0.100 | 1.000 | 0.0000 | 0.0000 | $3.15\times 10^{-5}\text{ G}$ |
| Stripe flux sheet only ($\mu_0 M_0=0.051\text{ G}$, $D=5\,\mu\text{m}$) | 0.009 | 0.003 | 0.000 | 0.0000 | 0.0004 | $0$ (balanced domains) |
| GL DW strong, pinned $[1,1,1]$ ($B_{\rm max}=2.80\text{ G}$, $D=2\,\mu\text{m}$) | 1.133 | 0.727 | 0.679 | 0.0214 (rmse 0.0233) | 0.0504 (rmse 0.0078) | $0$ (flux-neutral) |
| **GL DW strong, pinned $[1,1,1]$ ($B_{\rm max}=2.80\text{ G}$, $D=5\,\mu\text{m}$)** | 0.717 | 0.292 | 0.272 | **0.0082** (rmse 0.0088) | 0.0308 (rmse 0.0040) | $0$ (flux-neutral) |
| GL DW strong, pinned $[1,1,1]$ ($B_{\rm max}=2.80\text{ G}$, $D=10\,\mu\text{m}$) | 0.507 | 0.146 | 0.136 | 0.0041 (rmse 0.0043) | 0.0215 (rmse 0.0022) | $0$ (flux-neutral) |
| GL DW strong, pinned $[1,1,1]$ ($B_{\rm max}=2.80\text{ G}$, $D=30\,\mu\text{m}$) | 0.293 | 0.049 | 0.045 | 0.0013 (rmse 0.0014) | 0.0123 (rmse 0.0007) | $0$ (flux-neutral) |
| **GL DW weak, pinned $[1,1,1]$ ($B_{\rm max}=1.51\text{ G}$, $D=2\,\mu\text{m}$)** | 0.702 | 0.489 | 0.664 | **0.0096** (rmse 0.0134) | 0.0337 (rmse 0.0008) | $0$ (flux-neutral) |
| GL DW weak, pinned $[1,1,1]$ ($B_{\rm max}=1.51\text{ G}$, $D=5\,\mu\text{m}$) | 0.444 | 0.196 | 0.266 | 0.0038 (rmse 0.0052) | 0.0210 (rmse 0.0005) | $0$ (flux-neutral) |
| Muon self-current (London cavity, $r_{H_{c2}}$) | $3.2\times 10^{-5}$ | $3.2\times 10^{-5}$ | 0.000 | $< 10^{-8}$ | $< 10^{-4}$ (analytic $1.6\times 10^{-6}$) | $0$ |
| Muon self-current (Pippard/BCS, $r_{H_{c2}}$) | $2.8\times 10^{-7}$ | $2.8\times 10^{-7}$ | 0.000 | $< 10^{-8}$ | $< 10^{-4}$ (analytic $1.4\times 10^{-8}$) | $0$ |

*(Note: Hillier's reported characteristic field $0.10\text{ G}$ corresponds to $\gamma_\mu \times 0.10\text{ G} = 0.0085\,\mu\text{s}^{-1}$, which matches the **fitted** fixed-$\sigma_n$ Hillier $\Delta\Lambda$ of the strong $[1,1,1]$ GL DW at $D\approx 5\,\mu\text{m}$ ($0.0082\,\mu\text{s}^{-1}$) and weak $[1,1,1]$ GL DW at $D\approx 2\,\mu\text{m}$ ($0.0096\,\mu\text{s}^{-1}$). As shown in Module 2, these $[1,1,1]$ walls cost $17.7\%$ ($s_{12}=0.25$) and $12.0\%$ ($s_{12}=0.05$) more energy than the field-free $[1,0,0]$ wall, so this match applies to walls held away from $[1,0,0]$ by pinning or geometry, not to free flat walls. Importantly, these domain-wall curves are **not** strictly exponential: pure Gaussian KT fits have lower RMSE ($0.0040$ vs $0.0088$ for strong $D=5\,\mu\text{m}$; $0.0008$ vs $0.0134$ for weak $D=2\,\mu\text{m}$), and free CKT fits place most weight in $\Delta\sigma$ ($\Delta\sigma=0.0265, \Lambda=0.0018\,\mu\text{s}^{-1}$ for strong $D=5\,\mu\text{m}$, rmse $0.0020$; $\Delta\sigma=0.0330, \Lambda=0.0004\,\mu\text{s}^{-1}$ for weak $D=2\,\mu\text{m}$, rmse $0.0004$). Note also `frac_gt_0p1G` uses strict `>` for DWs and `frac_ge_0p1G` uses `>=` for the uniform $0.10\text{ G}$ row; `curve_fit` on `dv = ds^2` has a numerical floor of $\Delta\sigma \sim 10^{-5}\text{–}6\times 10^{-5}\,\mu\text{s}^{-1}$ at $B_s=0$ due to `kt_err = 4e-9`, so analytic values $\gamma_\mu B_s/\sqrt{3}$ are quoted in parentheses for the muon self-current.)*

### Elemental $\mathrm{Re}$ Unified Comparison ($\sigma_n = 0.325\,\mu\text{s}^{-1}$; Shang 2018 powder: $0.20\text{ G}$)

| Origin | $B_{\rm loc}$ (G) | Observable | Compatibility with experiment |
|---|---|---|---|
| Staggered texture, oct $(0,0,0)$ (lowest $H_f$) | **0** (exact $\mathcal{P}\mathcal{T}$) | $\Delta\sigma=0$, $\Delta\Lambda=0$ | Matches melted type-I $\mathrm{Re}$ (Jonas 2022); cannot explain powder $0.20\text{ G}$ |
| Staggered texture, tet $(\frac{2}{3},\frac{1}{3},0.388)$, $0.002\,\mu_B$ | $7.3\text{–}14.6$ | Coherent $99\text{–}198\text{ kHz}$ precession | Excluded (no oscillations in Shang 2018 ZF-$\mu$SR) |
| Staggered texture, tet $(\frac{2}{3},\frac{1}{3},0.388)$, $0.01\,\mu_B$ | $36.5\text{–}73.0$ | Coherent $495\text{–}989\text{ kHz}$ precession | Excluded |
| Localized wall/defect current sheet ($\kappa$-scaling) | $0.093\times$ (type-I) vs $0.940\times$ (type-II) | $10.1\times$ stronger in type-II powder | Consistent with powder vs melted type-I $\mathrm{Re}$ contrast |
| Reference $0.20\text{ G}$ (uniform) | 0.200 | $\Delta\sigma = 0.0098\,\mu\text{s}^{-1}$ | Matches scale of Shang 2018 |
| Muon self-current (type-I London / Pippard) | $8.0\times 10^{-5}$ / $3.2\times 10^{-7}$ | $< 10^{-4}\,\mu\text{s}^{-1}$ | $10^3\text{–}10^6\times$ too small (and opposite type-I/II trend) |
| Muon self-current (type-II London / Pippard) | $7.4\times 10^{-6}$ / $1.9\times 10^{-7}$ | $< 10^{-4}\,\mu\text{s}^{-1}$ | $10^4\text{–}10^6\times$ too small |

---

## Direct Confrontation with the Three Experimental Complications

1. **$\mathrm{LaNiC}_2$: $\sim 0.1\text{ G}$ ($\mu$SR) vs $\sim 10^{-5}\text{ G}$ (magnetometer, sample-dependent):**
   - For a *uniform bulk* $\mathbf{M}_0\parallel c$, Meissner surface screening explains the $10^4$-fold gap ($M_{\rm app}/M_0 = 2\lambda/L = 6.2\times 10^{-4}$ for $L=0.5\text{ mm}$ gives $3.15\times 10^{-5}\text{ G}$ for $B_{\rm loc}=0.10\text{ G}$), and two balanced domains cancel the SQUID signal in a second crystal. However, a uniform bulk $B_{\rm loc}=0.10\text{ G}$ produces a tiny *Gaussian* broadening ($\Delta\sigma = 0.0049\,\mu\text{s}^{-1}$, shifting $\sqrt{\sigma_n^2+\Delta\sigma^2}$ by only $0.19\%$), not Hillier's exponential $\Delta\Lambda \approx 0.0085\,\mu\text{s}^{-1}$.
   - *Anisotropic GL domain walls* held off the lowest-energy $[1,0,0]$ orientation (with $B_{\rm max}=0.64\text{–}8.57\text{ G}$ over the sampled off-axis cases, and $D\sim 2\text{–}5\,\mu\text{m}$ for pinned $[1,1,1]$ walls) reproduce the fitted fixed-$\sigma_n$ Hillier $\Delta\Lambda \approx 0.008\text{–}0.010\,\mu\text{s}^{-1}$ while carrying strictly zero bulk net moment (leaving only sample-dependent $\sim 10^{-5}\text{ G}$ residuals from uncompensated walls/edges). However, in this model such off-axis walls require pinning or geometric constraint (since the $[1,1,1]$ walls cost $12\text{–}18\%$ more energy than the lowest-energy field-free $[1,0,0]$ orientation), and their relaxation lineshape is closer to Gaussian than strictly exponential. Distinguishing bulk magnetization from pinned domain walls in single crystals is direct: uniform $\mathbf{m}\parallel c$ gives a strict longitudinal null for $P(0)\parallel c$ and Gaussian broadening for $P(0)\parallel a$.

2. **Elemental $\mathrm{Re}$: type-II powder ($0.20\text{ G}$) vs melted type-I ($0$):**
   - Bulk staggered magnetism fails at both DFT+$\mu$ sites: identically zero at the lowest-energy octahedral site $(0,0,0)$ ($\mathcal{P}\mathcal{T}$ theorem) and $36\text{–}365\times$ too large at the metastable tetrahedral site.
   - Defect/domain-wall currents are strongly favored in strained type-II powder ($\kappa\sim 20$: $S_{\rm CS}=0.940$, plus denser defects/twin boundaries pinning walls) and suppressed $10.1\times$ by screening in clean type-I $\mathrm{Re}$ ($\kappa\approx 0.35$: $S_{\rm CS}=0.093$, plus fewer walls and quantum muon diffusion documented by Jonas et al. 2022).

3. **Muon-self-moment-induced supercurrent:**
   - Within linear London and clean/dirty Pippard/BCS electrodynamics (plus continuous GL soft-core suppression and anisotropic torque), the muon-self-supercurrent field is $10^{-7}\text{–}10^{-4}\text{ G}$ across all four materials — **$3\text{–}6$ orders of magnitude below $0.1\text{–}1\text{ G}$**, and displays the *opposite* trend between clean type-I $\mathrm{Re}$ and dirty type-II $\mathrm{Re}$ powder.

---

## Scope, Assumptions, Weakest Steps, and What Remains Open

1. **Effective GL parameters ($Q^{12}, \eta$), wall pinning/orientation, and domain spacing $D$** in $\mathrm{LaNiC}_2$ are swept rather than derived microscopically (only $\lambda_{bc}, \xi_{bc}, \kappa_{bc}, H_{c2}^{\parallel a}, \Delta_1/\Delta_2$ are measured). In addition, within the orthorhombic model the field-free $[1,0,0]$ wall has the lowest energy, so nonzero domain-wall fields rely on pinning, sample geometry, or wall curvature holding walls off $[1,0,0]$ rather than arising for unconstrained flat walls. Real $\mathrm{LaNiC}_2$ has non-unitary INT symmetry ($C_{2v}$), whose GL free energy additionally contains spin-magnetization coupling terms ($\mathbf{M}\cdot i\boldsymbol{\eta}\times\boldsymbol{\eta}^*$) beyond the two-band $s+is$/$s+id$ effective model of arXiv:2106.00475.
2. **Contact hyperfine field** at the muon site is omitted for $\mathrm{LaNiC}_2$ and $\mathrm{Re}$ tetrahedral site (it vanishes identically by $\mathcal{P}\mathcal{T}$ at $\mathrm{Re}$ octahedral $(0,0,0)$). Spin-polarized DFT+$\mu$ with SOC in the superconducting state would be needed to bound it directly (Huddart 2021 found $<0.01\,\hbar/2$ normal-state induced spin density in $\mathrm{LaNiC}_2$).
3. **Short-range non-perturbative muon back-action** (strong-coupling YSR bound states, Kondo screening, local pairing suppression in triplet condensates on a tight-binding lattice at $r \lesssim a$, as in Tsuruta–Miyake's chiral $p$-wave model) is outside linear London/Pippard/GL theory.
4. **Individual $\lambda_a, \lambda_b, \lambda_c$ and $\mathrm{Re}$ type-II $\lambda, \xi$** are representative where unmeasured; $\mathrm{Re}$ powder strain-induced $T_c$ enhancement ($1.7\to 2.7\text{ K}$) and quantum muon diffusion dynamics are not modeled microscopically.

*(Weakest step: mapping the phenomenological $s+is$/$s+id$ two-component GL functional to non-unitary INT $\mathrm{LaNiC}_2$, assigning unmeasured $Q^{12}, \eta, D$ values, and requiring pinning or sample geometry to hold walls off the lowest-energy field-free $[1,0,0]$ orientation; secondary weakest step: applying continuum London/Pippard linear response down to $r_c \sim 0.4\text{–}1\text{ \AA}$ without a microscopic Bogoliubov–de Gennes lattice treatment of the muon's magnetic dipole.)*

---

## Files & Reproduction

- `module1_bulk_dipolar_and_meissner.py` $\to$ `module1_results.json`
- `module2_gl_domain_walls.py` $\to$ `module2_results.json`, `dw_profiles.json`
- `module3_muon_self_supercurrent.py` $\to$ `module3_results.json`
- `module4_field_dist_and_musr.py` $\to$ `module4_results.json`
- Reproduction command (run from the submission folder; 1 CPU core, $<3\text{ GB}$ RAM, $\sim 5\text{ min}$ total including free-$\delta_R$ $N=1601, L=60$ and $\eta=0.1$ $N=801, L=60$ refinements):
  ```bash
  bash reproduce_all.sh
  ```
