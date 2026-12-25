# PC-004715: Continuous Visible-Band Space Compression in a Passive Flat Dielectric Plate in Air

## Verdict and Executive Summary

**Verdict: `result` (rigorous impossibility theorem for transversely invariant and deeply subwavelength dielectric plates; quantitative delay/causality bounds plus numerical evidence for diffractive-internal periodic plates; explicit scope delineation).**

For a **passive, linear, nonmagnetic, low-loss, normally dispersive, transversely invariant flat dielectric spaceplate in air** (Class A: $\epsilon(z,\omega) = \mathrm{diag}(\epsilon_\parallel, \epsilon_\parallel, \epsilon_z)$ with arbitrary piecewise-smooth layering or continuous grading, including isotropic and $z$-aligned uniaxial crystals—and, via Wiener/Bergmann–Milton homogenization bounds, achiral, non-tilted deeply subwavelength 2D/3D metamaterials with period $a \ll \lambda_{\min}/n_{\max} \approx 151\text{ nm}$ whose effective tensor is diagonal and $z$-aligned), **emulating free-space propagation over $RL$ with $R \ge 10$ continuously across $\lambda \in [400, 700]\text{ nm}$ at benchmark $\mathrm{NA} = 0.3$ is rigorously impossible** using any realistic transparent visible dielectric material, **for both TE and TM polarizations (and dual polarization), for arbitrary total thickness $L > L_{\max}$ (including arbitrarily thick plates, $L \to \infty$), and for all phase-error tolerances $\delta\phi < \pi$ and transmittances $T_{\min} > 0$.**

Our proof does **not** rely on the heuristic transverse group-velocity assumption $v_{gx} \le c\sin\alpha_m$ or the narrowband approximation $\Delta f \ll f_c$ used in Shastri et al. (*Optica* **9**, 738, 2022; arXiv:2201.11340), and it resolves the TM polarization case that Shastri et al. explicitly left open. It yields closed-form, zero-approximation upper bounds on the asymptotic compression ratio $R_{\max}$ ($L\to\infty$):

- **$\mathrm{SiO}_2/\text{a-TiO}_2$** (no air voids, the platform of Pahlevaninezhad & Monticone, *ACS Nano* **18**, 28585, 2024; arXiv:2312.02378): **$R_{\max} \le 1.967$** (exact dispersive chain; $6.1\times$ tighter than Shastri's loose $v_{gx}\to c$ bound $12.05$, and $1.8\times$ tighter than Shastri's heuristic bound $3.61$).
- **$\text{Air}/\text{a-TiO}_2$** (ALD amorphous $\mathrm{TiO}_2$, Jolivet et al. 2023): **$R_{\max} \le 4.866$** (vs. Shastri loose $14.02$, heuristic $4.21$).
- **$\text{Air}/\text{anatase-TiO}_2$** (Jolivet et al. 2023): **$R_{\max} \le 5.138$**.
- **$\text{Air}/\text{diamond}$** (Peter 1923): **$R_{\max} \le 4.416$**.
- **$\text{Air}/\text{ZnS}$** (Debenham 1984 / Klein 1986): **$R_{\max} \le 4.626$**.
- **$\text{Air}/\text{4H-SiC}$** (Wang et al. 2013): **$R_{\max} \le 5.118$** ($o$-ray) / **$5.282$** ($e$-ray).
- **$\text{Air}/\text{rutile-TiO}_2(e)$** (Devore 1951, extrapolated from $430\text{ nm}$ down to $400\text{ nm}$ ignoring the UV absorption edge—conservative envelope): **$R_{\max} \le 6.609 < 10$**.
- **Critical refractive index to evade Theorem 4 at $R=10$, $\mathrm{NA}=0.3$, $[400,700]\text{ nm}$:** **$n_H(400\text{ nm}) \ge 4.857$** with air gaps (or $n_H(400\text{ nm}) \ge 10.022$ simple closed-form / $10.110$ exact chain with $\mathrm{SiO}_2$), far above any transparent visible natural dielectric ($\le 2.85$; Shim, Monticone & Miller, *Adv. Mater.* **33**, 2103946, 2021; arXiv:2103.15697, Table I caps $\mathrm{TiO}_2$ at $n \le 4.17$ even at the Kramers–Kronig/$f$-sum-rule limit).

For **finite $L$**, Theorem 4 establishes an explicit upper cutoff $L_{\max}$ above which $R=10$ is provably impossible:
- **Anchored phase** (literal statement, $\Delta\phi = \phi(k_\parallel,\lambda) - \phi(0,\lambda)$): for $\text{Air}/\text{a-TiO}_2$ ($T_{\min}\ge 0.5$), $L_{\max} = 0.232\,\mu\text{m}$ ($\delta\phi = \pi/5 = \lambda/10$), $0.286\,\mu\text{m}$ ($\pi/4$), $0.559\,\mu\text{m}$ ($\pi/2 = \lambda/4$). For $\mathrm{SiO}_2/\text{a-TiO}_2$, $L_{\max} = 0.149\,\mu\text{m}$ ($\lambda/10$), $0.184\,\mu\text{m}$ ($\pi/4$), $0.359\,\mu\text{m}$ ($\lambda/4$)—strictly **below** the threshold $L_{2\delta\phi}$ where the target phase excursion $RLk_2(1-\sqrt{1-\mathrm{NA}^2})$ even exceeds $2\delta\phi$ ($0.174\,\mu\text{m}$ for $\lambda/10$, $0.434\,\mu\text{m}$ for $\lambda/4$), leaving **zero** nontrivial thickness $L$ (even as $T_{\min}\to 0^+$: $0.1511 < 0.1735\,\mu\text{m}$ at $\lambda/10$ and $0.3604 < 0.4337\,\mu\text{m}$ at $\lambda/4$).
- **Free per-wavelength offset** ($\exists \phi_0(\lambda)$): $L_{\max}$ roughly doubles ($0.450\,\mu\text{m}$ at $\lambda/10$ and $1.104\,\mu\text{m}$ at $\lambda/4$ for $\text{Air}/\text{a-TiO}_2$; $0.289$ and $0.708\,\mu\text{m}$ for $\mathrm{SiO}_2/\text{a-TiO}_2$).
- **Trivial small-$L$ regime & numerical closure of $(L_{\mathrm{air}}, L_{\max}]$:** At $L \le L_{\mathrm{air}} = 0.096\,\mu\text{m}$ ($\lambda/10$ anch.) or $0.241\,\mu\text{m}$ ($\lambda/4$ anch.), even empty air ($n=1$, $R=1$) trivially satisfies $|\Delta\phi-\Delta\phi_{\mathrm{target}}|\le\delta\phi$. Single-threaded C (`-O3`) multilayer TMM optimization across $L \in [0.20, 10.0]\,\mu\text{m}$ (TE, TM, dual-pol, anchored & free offset) confirms that no Class A $\text{a-TiO}_2/\text{air}$ or $\text{a-TiO}_2/\mathrm{SiO}_2$ plate achieves $R_{\mathrm{eff}} \approx 10$ anywhere, including inside the sub-micron gap $(L_{\mathrm{air}}, L_{\max}]$: at $\lambda/4$ anchored, $L=0.25\,\mu\text{m}$ slips below $\pi/2$ only with $R_{\mathrm{eff}} = 0.72$ (TE) or $1.55$ (TM), and all polarizations fail $\pi/2$ by $L = 0.30\,\mu\text{m}$ (TE: $1.830\text{ rad}$, TM: $1.623\text{ rad}$, both: $1.830\text{ rad}$). Conversely, at $R \approx 1.24$, we explicitly construct a **broadband 40-period TM $\text{a-TiO}_2/\text{air}$ nanolayer spaceplate** ($L=2.0\,\mu\text{m}$, $50\text{ nm}$ period, $f=0.25$) achieving $R_{\mathrm{eff}} = 1.239$, $\max|\text{err}| = 0.223\text{ rad}$ ($<\lambda/28$), $T_{\min} = 0.752$, $T_{\mathrm{avg}} = 0.903$ across all of $400\text{–}700\text{ nm}$ at $\mathrm{NA}=0.3$, demonstrating that TM exceeds TE ($R_{\mathrm{eff}}=0.648$) via form birefringence yet stays $8\times$ below $R=10$.

For **Class B (subwavelength-periodic 2D/3D patterned dielectric plates** with period $\lambda_{\min}/n_{\max} \lesssim a < \lambda_{\min}/(1+\mathrm{NA}) = 307.7\text{ nm}$, where internal $m\neq 0$ Bloch diffraction orders propagate inside the dielectric while only $m=0$ propagates in air, covering photonic-crystal/Huygens' slabs), we prove two exact bounds: (i) an exact **3D Bloch Wigner–Smith / Minkowski delay bound** (Theorem 5, valid for all $L>0$ with air voids and verified with zero violations across 80 asymmetric 1D-periodic gratings via exact RCWA), requiring $c\bar{\tau}_g/L \ge 3.145$ ($T_{\min}=0.5$) to $3.300$ ($T_{\min}=1.0$) with air voids ($\ge 4.577$–$4.802$ asymptotically with $\mathrm{SiO}_2$ matrix; dropping the $O(\lambda/L)$ boundary term $\mathrm{Im}(r+r')/(2k_z^2 L)$ for $T_{\min}<1$, exact for all $L$ at $T_{\min}=1$), and (ii) **Einstein causality** (for $L \gg \lambda/\mathrm{NA}$), requiring on-axis delay $c\tau_0/L \ge 2.817$ (exceeding the refractive index of $\text{a-TiO}_2$, anatase $\mathrm{TiO}_2$, diamond, and $\text{4H-SiC-}o$). We also test 3-layer 1D-periodic $\text{a-TiO}_2/\text{air}$ gratings ($a = 0.20, 0.26, 0.30\,\mu\text{m}$, $L=0.5, 1.0\,\mu\text{m}$, TE & TM) with exact S-matrix RCWA (Li's rule for TM): none improves on empty air (errors $3.58\text{–}8.57\text{ rad}$, $T_{\min} \le 0.41$). However, a rigorous all-$L$ no-go theorem for Class B in the diffractive-internal regime $151\text{ nm} \lesssim a < 308\text{ nm}$ (and for general tilted-optic-axis uniaxial or macroscopic non-translation-invariant optical systems like the 3-lens $4f$ system) remains **open**.

---

## 1. Exact Problem Specification and Literature Status

### 1.1 Mathematical Specification

Using the $e^{-i\omega t}$ convention, a free-space plane wave with vacuum wavenumber $k_0 = 2\pi/\lambda$ and transverse wavevector $\mathbf{k}_\parallel$ ($|\mathbf{k}_\parallel| = k_0 \sin\theta$) propagates a distance $d$ along $+z$ with factor $e^{i k_z d}$, where $k_z = \sqrt{k_0^2 - |\mathbf{k}_\parallel|^2}$. A flat passive plate occupying $z \in [0, L]$ in air ($n_b = 1$) with specular transmission coefficient $t(k_\parallel, k_0) = |t| e^{i\phi_t(k_\parallel, k_0)}$ emulates free propagation over $RL$ ($R \ge 10$) across the visible band
$$k_0 \in [k_1, k_2], \qquad k_1 = \frac{2\pi}{0.70\,\mu\text{m}} = 8.9760\,\mu\text{m}^{-1}, \qquad k_2 = \frac{2\pi}{0.40\,\mu\text{m}} = 15.7080\,\mu\text{m}^{-1},$$
and acceptance cone $|\mathbf{k}_\parallel| \le \mathrm{NA}\, k_0$ ($\mathrm{NA} = 0.3$, $\theta_{\max} = \arcsin(0.3) = 17.458^\circ$), with transmitted power fraction $|t(k_\parallel, k_0)|^2 \ge T_{\min} \in (0, 1]$ and phase-error tolerance $\delta\phi \in (0, \pi)$:
- **Anchored phase (literal specification):**
  $$\bigl|\phi_t(k_\parallel, k_0) - \phi_t(0, k_0) - \Delta\phi_{\mathrm{target}}(k_\parallel, k_0)\bigr| \le \delta\phi \pmod{2\pi},$$
- **Free per-wavelength offset (weaker specification):** $\exists\, \phi_0(k_0)$ such that
  $$\bigl|\phi_t(k_\parallel, k_0) - \phi_0(k_0) - \Delta\phi_{\mathrm{target}}(k_\parallel, k_0)\bigr| \le \delta\phi \pmod{2\pi},$$
where $\Delta\phi_{\mathrm{target}}(k_\parallel, k_0) = RL\bigl(\sqrt{k_0^2 - k_\parallel^2} - k_0\bigr) \le 0$.

**Elimination of the $\bmod\,2\pi$ ambiguity.** For any finite lossless passive slab in air, $|t(k_\parallel, k_0)| \ge T_{\min}^{1/2} > 0$ on the simply connected propagating cone $\mathcal{C} = \{(k_0, k_\parallel) : k_0 > |k_\parallel|\}$, so $t$ is nowhere vanishing and $\phi_t$ lifts to a globally smooth single-valued function on $\mathcal{C}$. At $k_\parallel = 0$, both $\phi_t(0, k_0) - \phi_t(0, k_0)$ and $\Delta\phi_{\mathrm{target}}(0, k_0)$ vanish. Thus, for any $\delta\phi < \pi$, connectedness of $[0, \mathrm{NA}\,k_0]$ forces the anchored $\bmod\,2\pi$ inequality to hold **without wrapping** (zero $2\pi$-slip loophole) for all $(k_0, k_\parallel)$ in the band and cone. The same connectedness argument selects a unique continuous integer shift per $k_0$ in the free-offset case, yielding a continuous $\phi_0(k_0)$ satisfying the unwrapped inequality everywhere.

### 1.2 Prior Literature Checked (All Sources Opened)

| Reference | Key result | Gap relative to PC-004715 |
|---|---|---|
| Shastri et al., *Optica* **9**, 738 (2022), [arXiv:2201.11340](https://arxiv.org/abs/2201.11340) | Delay-bandwidth bound Eq. (3): $\Delta\omega/\omega_c \le \frac{\eta_{\max}(v_{gx}/c)}{2\sqrt{3}\max(R\cdot\mathrm{NA}-v_{gx}/c,0)}$, using Miller's 1D slow-light limit (*PRL* **99**, 203903, 2007; [arXiv:0710.3575](https://arxiv.org/abs/0710.3575)). | Loose bound ($v_{gx}\to c$) allows $R\approx 14.0$ ($\text{air/a-TiO}_2$) and $12.1$ ($\mathrm{SiO}_2/\text{a-TiO}_2$) at $\mathrm{NA}=0.3$, $[400,700]\text{ nm}$ (does not exclude $R=10$). Tighter $v_{gx}=c\sin\alpha_m$ relies on an empirical fit (Gerken & Miller, *Appl. Opt.* **44**, 3349, 2005), assumes $\Delta f \ll f_c$, and explicitly leaves TM open. |
| Sorensen, Weil & Lundeen, *Opt. Express* **31**, 19766 (2023), [arXiv:2302.04295](https://arxiv.org/abs/2302.04295) | Broadband three-lens $4f$ system, $R\le 15.6$, meter-scale compression, $L=300\text{ mm}$, $\mathrm{NA}\le 0.035$. | Not a flat dielectric plate (transversely inhomogeneous macroscopic lenses, image-inverting, $R\cdot\mathrm{NA}\le 0.55 < 1$). |
| Pahlevaninezhad & Monticone, *ACS Nano* **18**, 28585 (2024), [arXiv:2312.02378](https://arxiv.org/abs/2312.02378) | Inverse-designed $\text{a-TiO}_2/\mathrm{SiO}_2$ coupled FP multi-color spaceplates with $R\approx 4.6$ at three discrete RGB channels ($\mathrm{NA}=0.09$). | Explicitly notes continuous visible-band space compression remains unachieved; quotes $C\sim 2.8$ from Shastri's heuristic bound ($\Delta f/f_c=0.65$). |
| Díaz-Fernández et al., *npj Nanophotonics* (2024), [arXiv:2403.04425](https://arxiv.org/abs/2403.04425) | Huygens' photonic-crystal-slab spaceplate using opposite-symmetry resonances: $R=6.65$, $\mathrm{NA}=0.32$, $5\%$ relative bandwidth in NIR Si. | Single/narrowband in NIR, not continuous $400\text{–}700\text{ nm}$ at $R\ge 10$. |
| Hogan et al., *Nat. Commun.* (2026), [arXiv:2506.20647](https://arxiv.org/abs/2506.20647) | Experimental a-Si:H/$\mathrm{SiO}_2$ multilayer spaceplates near $1550\text{ nm}$: $R=176\pm 14$ at $0.055\text{ nm}$ FWHM, $\theta_{\max}=1^\circ$. | Ultra-narrowband NIR. |
| Kalyan, Chaudhary & Shitrit (2026), [arXiv:2605.08880](https://arxiv.org/abs/2605.08880) | Coupled cascaded poly-Si/$\mathrm{SiO}_2$ multilayer spaceplate at $4.05\,\mu\text{m}$: $R=14.2$, $D=1.09\text{ mm}$, $L=82.5\,\mu\text{m}$, $\mathrm{NA}=0.13$, TM. | Monochromatic MWIR. |
| Miller, *Science* **379**, 41 (2023), [arXiv:2209.03552](https://arxiv.org/abs/2209.03552) | Overlapping-nonlocality lower bound on device thickness $d$. | Bounds minimum thickness for a given pixel count, not broadband $R_{\max}$. |
| Roadmap on Nonlocality, *Opt. Mater. Express* **15**, 1544 (2025), [arXiv:2503.00519](https://arxiv.org/abs/2503.00519), Sec. 28 | Reviews spaceplates and restates broadband/high-$R$/moderate-NA/polarization-independent design as open. | No resolution of PC-004715. |
| Shim, Monticone & Miller, *Adv. Mater.* **33**, 2103946 (2021), [arXiv:2103.15697](https://arxiv.org/abs/2103.15697) | Kramers–Kronig + $f$-sum-rule bounds on visible refractive index $n$. | Caps natural transparent visible $n\le 2.85$ and $\mathrm{TiO}_2$ electron-density/dispersion bound at $n\le 4.17$. |

---

## 2. Verified Visible-Band Material Dispersion Curves

All optical constants are taken verbatim from the public-domain (CC0 1.0) RefractiveIndex.INFO database (stored locally in [`materials_data.json`](file://materials_data.json) for offline reproduction). Every transparent material satisfies normal dispersion ($\partial_{k_0} n \ge 0$, i.e., $dn/d\lambda \le 0$) throughout $[400, 700]\text{ nm}$:

| Material | Source | $n(400\text{ nm})$ | $n(550\text{ nm})$ | $n(700\text{ nm})$ | $\max k$ on $[400,700]\text{ nm}$ | Notes |
|---|---|---:|---:|---:|---:|---|
| Air | Vacuum reference | 1.000 | 1.000 | 1.000 | 0 | Background $n_b=1$ |
| $\mathrm{MgF}_2(o)$ | Dodge, *Appl. Opt.* **23**, 1980 (1984) | 1.384 | 1.379 | 1.376 | 0 | Sellmeier ($0.2\text{–}7.0\,\mu\text{m}$) |
| $\mathrm{SiO}_2$ | Malitson, *JOSA* **55**, 1205 (1965) | 1.470 | 1.460 | 1.455 | 0 | Sellmeier ($0.21\text{–}6.7\,\mu\text{m}$) |
| $\mathrm{Al}_2\mathrm{O}_3(o)$ | Malitson & Dodge (1972) / Dodge (1986) | 1.787 | 1.770 | 1.763 | 0 | Sellmeier ($0.20\text{–}5.0\,\mu\text{m}$) |
| $\mathrm{HfO}_2$ | Al-Kuhaili, *Opt. Mater.* **27**, 383 (2004) | 1.937 | 1.902 | 1.890 | 0 | Thin film ($0.2\text{–}2.0\,\mu\text{m}$) |
| $\mathrm{Si}_3\mathrm{N}_4$ | Luke et al., *Opt. Lett.* **40**, 4823 (2015) | 2.100 | 2.052 | 2.032 | 0 | Sellmeier ($0.31\text{–}5.5\,\mu\text{m}$) |
| $\mathrm{Ta}_2\mathrm{O}_5$ | Cheikh et al., *J. Alloys Compd.* **1040**, 183273 (2025) | 2.264 | 2.170 | 2.137 | 0.00000 | Tabulated ellipsometry |
| Diamond (C) | Peter, *Z. Phys.* **15**, 358 (1923) | 2.464 | 2.423 | 2.406 | 0 | Sellmeier ($0.226\text{–}0.760\,\mu\text{m}$) |
| ZnS | Debenham (1984) / Klein, *Appl. Opt.* **25**, 1873 (1986) | 2.554 | 2.386 | 2.332 | 0 | Valid $0.405\text{–}13\,\mu\text{m}$ |
| a-$\mathrm{TiO}_2$ | Jolivet et al., *Appl. Surf. Sci.* **608**, 155214 (2023) | 2.657 | 2.449 | 2.390 | 0.00000 | ALD amorphous, $200^\circ\text{C}$ |
| $\mathrm{TiO}_2$ (Siefke) | Siefke et al., *Adv. Opt. Mater.* **4**, 1780 (2016) | 2.681 | 2.460 | 2.365 | 0.00065 | ALD film ($T=0.5$ bulk: $33.9\,\mu\text{m}$) |
| 4H-SiC($o$/$e$) | Wang et al., *Laser Photonics Rev.* **7**, 831 (2013) | 2.765 / 2.835 | 2.660 / 2.715 | 2.619 / 2.669 | 0 | Valid $0.405\text{–}2.33\,\mu\text{m}$ |
| anatase-$\mathrm{TiO}_2$ | Jolivet et al., *Appl. Surf. Sci.* **608**, 155214 (2023) | 2.773 | 2.517 | 2.447 | 0.00000 | ALD anatase, $300^\circ\text{C}$ |
| rutile-$\mathrm{TiO}_2(o$/$e)^*$ | Devore, *JOSA* **41**, 416 (1951) | 2.996 / 3.404 | 2.648 / 2.953 | 2.551 / 2.831 | — | *Extrapolated $<430\text{ nm}$ (upper envelope only; absorbs near $400\text{ nm}$) |
| GaP (lossy control) | Aspnes & Studna, *Phys. Rev. B* **27**, 985 (1983) | 4.195 | 3.45 | 3.25 | 0.275 | $\alpha(400\text{ nm})=8.63\,\mu\text{m}^{-1}$ ($T=0.5$ at $L=80.3\text{ nm}$) |

*(GaP is explicitly excluded as a transparent full-visible material: at $400\text{ nm}$ its single-pass transmittance drops below $0.5$ at $L = 80.3\text{ nm}$!)*

---

## 3. Exact Theorems and Proofs (Class A: Transversely Invariant Slabs)

Consider any passive, linear, nonmagnetic ($\mu = 1$), lossless slab occupying $z \in [0, L]$ in air ($\epsilon_b = 1$), with permittivity tensor $\epsilon(z, k_0) = \mathrm{diag}(\epsilon_\parallel(z, k_0), \epsilon_\parallel(z, k_0), \epsilon_z(z, k_0))$ piecewise-smooth in $z$ and $C^1$ in $k_0 \in [k_1, k_2]$, satisfying
$$1 \le n_{\min}(k_0)^2 \le \epsilon_\parallel(z, k_0),\, \epsilon_z(z, k_0) \le n_{\max}(k_0)^2, \qquad \partial_{k_0}\epsilon_\parallel \ge 0,\quad \partial_{k_0}\epsilon_z \ge 0.$$
*(Achiral, non-tilted deeply subwavelength 2D/3D periodic metamaterials with period $a \ll \lambda_{\min}/n_{\max} \approx 151\text{ nm}$ homogenize to diagonal $z$-aligned effective tensors obeying Wiener bounds between harmonic and arithmetic means and Bergmann–Milton monotonicity $\partial_{k_0}\epsilon_{\mathrm{eff}} \ge 0$, hence satisfy the exact same hypotheses.)*

Both TE ($E_y = \psi e^{i(k_\parallel x - \omega t)}$) and TM ($H_y = \psi e^{i(k_\parallel x - \omega t)}$) obey the Sturm–Liouville equation
$$\frac{d}{dz}\bigl(p(z)\psi'(z)\bigr) + q(z)\psi(z) = 0,$$
with
- **TE:** $p = 1$, $q = k_0^2 \epsilon_\parallel(z, k_0) - k_\parallel^2$;
- **TM:** $p = 1/\epsilon_\parallel(z, k_0)$, $q = k_0^2 - k_\parallel^2/\epsilon_z(z, k_0)$.

In both polarizations, $\psi$ and $\chi \equiv p\psi'$ are continuous across all internal interfaces (even discontinuous jumps in $\epsilon$), and in the exterior air regions $p = 1$ and $q = k_z^2 = k_0^2 - k_\parallel^2 > 0$.

### Lemma (Exact Dispersive Uniaxial Wigner–Smith Identity)

Let $\psi_1, \psi_2$ be the unit-amplitude scattering states incident from $z<0$ and $z>L$, with unitary symmetric $2\times 2$ scattering matrix $S = \begin{pmatrix} r & t \\ t & r' \end{pmatrix}$ ($|r|=|r'|$, $|r|^2+|t|^2=1$, $r' = -r^* e^{2i\phi_t}$). For any smooth parameter $s$ (e.g., along any smooth curve $(k_0(s), k_\parallel(s))$ in $\mathcal{C}$),
$$\partial_s\phi_t + \frac{\partial_s k_z}{2 k_z}\,\mathrm{Im}(r + r') = \frac{1}{4 k_z}\int_0^L \Bigl[(\partial_s q)\bigl(|\psi_1|^2 + |\psi_2|^2\bigr) - (\partial_s p)\bigl(|\psi_1'|^2 + |\psi_2'|^2\bigr)\Bigr]\,dz. \tag{1}$$

**Proof.** Differentiating $\psi_a' = \chi_a/p$ and $\chi_a' = -q\psi_a$ with respect to $s$ (layer boundaries $z_j$ are fixed) yields
$$\frac{d}{dz}\bigl(\psi_a^*\partial_s\chi_a - \chi_a^*\partial_s\psi_a\bigr) = -(\partial_s q)|\psi_a|^2 + (\partial_s p)|\psi_a'|^2.$$
Because $\psi_a, \chi_a, \partial_s\psi_a, \partial_s\chi_a$ are all continuous across every internal discontinuity of $\epsilon$, there are **zero** interface jump terms when integrating over $[0, L]$. Taking the real part at $z=L$ and $z=0$ for $a=1$ ($\psi_1(0)=1+r, \chi_1(0)=ik_z(1-r), \psi_1(L)=t, \chi_1(L)=ik_z t$) gives
$$\mathrm{Re}\bigl[\psi_1^*\partial_s\chi_1 - \chi_1^*\partial_s\psi_1\bigr]_0^L = -2k_z\bigl(|t|^2\partial_s\phi_t + \mathrm{Im}(r^*\partial_s r)\bigr) - 2(\partial_s k_z)\,\mathrm{Im}\,r.$$
Adding the symmetric $a=2$ relation (with $r'$ replacing $r$) and using $\mathrm{Im}(r^*\partial_s r) + \mathrm{Im}((r')^*\partial_s r') = 2|r|^2\partial_s\phi_t$ (from $r' = -r^*e^{2i\phi_t}$, valid even where $r=0$) together with $|t|^2 + |r|^2 = 1$, then dividing by $-4k_z$, gives Eq. (1). $\square$

*(Remark: Setting $s=k_0$ and $s=k_\parallel$ separately proves that the bulk Wigner–Smith ratio satisfies $\frac{\partial_{k_0}\phi_t^{\mathrm{bulk}}}{-\partial_{k_\parallel}\phi_t^{\mathrm{bulk}}} \ge n_{\min}^2(k_0)\frac{k_0}{k_\parallel}$ **exactly**, for both TE and TM, with **no** spatial derivatives of $\epsilon(z)$!)*

### Theorem 1 (Exact Lorentz-Boost Phase Monotonicity, $n_{\min} = 1$)

Along every constant-$k_z$ hyperbola $k_0^2 - k_\parallel^2 = k_z^2 = \text{const}$ parametrized by $k_\parallel \ge 0$ (so $dk_0/dk_\parallel = k_\parallel/k_0$, smooth at $k_\parallel=0$), for both TE and TM polarizations and **all** $L > 0$, **all** transmittances $T_{\min} > 0$, and **all** layerings:
$$\frac{d\phi_t}{dk_\parallel}\bigg|_{k_z} \ge 0. \tag{2}$$

**Proof.** Along $k_z = \text{const}$, $\partial_s k_z = 0$, so the $\mathrm{Im}(r+r')$ boundary term in Eq. (1) **vanishes identically**. For TE, $\partial_s p = 0$ and $\partial_s q = 2k_\parallel(\epsilon_\parallel - 1) + k_0 k_\parallel \partial_{k_0}\epsilon_\parallel \ge 0$. For TM, $-\partial_s p = \frac{k_\parallel}{k_0\epsilon_\parallel^2}\partial_{k_0}\epsilon_\parallel \ge 0$ and $\partial_s q = 2k_\parallel(1 - \epsilon_z^{-1}) + \frac{k_\parallel^3}{k_0\epsilon_z^2}\partial_{k_0}\epsilon_z \ge 0$. Every integrand term in Eq. (1) is nonnegative. $\square$

### Theorem 2 (Generalized Characteristic Monotonicity, $n_{\min}(k_0) > 1$)

Along the characteristic curve $k_\parallel(k_0)$ defined by $dk_\parallel^2/dk_0 = 2 n_{\min}(k_0)^2 k_0$ (smooth at $k_\parallel = 0$ when parametrized by $k_\parallel$, $dk_0/dk_\parallel = k_\parallel/(n_{\min}^2 k_0)$), for both TE and TM and any plate with $|t|^2 \ge T_{\min}$:
$$\frac{d\phi_t}{dk_0}\bigg|_{\text{char}} \ge \frac{k_0(n_{\min}(k_0)^2 - 1)}{2 k_z^2}\,\mathrm{Im}(r + r') \ge -\frac{k_0(n_{\min}(k_0)^2 - 1)\sqrt{1 - T_{\min}}}{k_z^2}. \tag{3}$$

**Proof.** Along the curve, $\partial_{k_0} q \ge 0$ and $-\partial_{k_0} p \ge 0$ for both TE ($\partial_{k_0}q = 2k_0(\epsilon_\parallel - n_{\min}^2) + k_0^2\partial_{k_0}\epsilon_\parallel \ge 0$) and TM ($\partial_{k_0}q = 2k_0(1 - n_{\min}^2/\epsilon_z) + (k_\parallel^2/\epsilon_z^2)\partial_{k_0}\epsilon_z \ge 0$, $-\partial_{k_0}p = \epsilon_\parallel^{-2}\partial_{k_0}\epsilon_\parallel \ge 0$). Meanwhile, $\frac{dk_z^2}{dk_0} = 2k_0(1 - n_{\min}^2)$, so $\frac{\partial_{k_0}k_z}{2k_z} = \frac{k_0(1 - n_{\min}^2)}{2k_z^2}$. Finally, $|\mathrm{Im}(r+r')| \le |r| + |r'| = 2|r| \le 2\sqrt{1 - T_{\min}}$. $\square$

### Theorem 3 (Exact Normal-Incidence Prüfer–Sturm Phase Sandwich)

For any slab obeying the Class A hypotheses, the continuously unwrapped normal-incidence transmission phase $\phi_t(k_0, 0)$ (equal for TE and TM) satisfies, up to a single $k_0$-independent additive constant $2\pi m_0$ (which cancels in $\phi_t(k_2,0) - \phi_t(k_1,0)$):
$$n_{\min}(k_0) k_0 L - \delta\bigl(n_{\min}(k_0)\bigr) \le \phi_t(k_0, 0) \le n_{\max}(k_0) k_0 L + \delta\bigl(n_{\max}(k_0)\bigr), \qquad \delta(n) \equiv \arcsin\!\left(\frac{n-1}{n+1}\right) \in \bigl[0, \tfrac{\pi}{2}\bigr). \tag{4}$$

**Proof.** At $k_\parallel = 0$, TE gives $y'' + k_0^2\epsilon_\parallel(z, k_0) y = 0$. Let $f, g$ solve this ODE with $f(0)=1, f'(0)=0$ and $g(0)=0, g'(0)=k_0$. The transfer matrix $M = \begin{pmatrix} f(L) & g(L)/k_0 \\ f'(L) & g'(L)/k_0 \end{pmatrix}$ has $\det M = 1$, and
$$\frac{2}{t(k_0, 0)} = \left[f(L) + \frac{g'(L)}{k_0}\right] + i\left[\frac{f'(L)}{k_0} - g(L)\right] = \rho_f e^{-i\theta_f(L)} + \rho_g e^{-i(\theta_g(L)+\pi/2)},$$
where the continuous Prüfer coordinates are defined by $y = \rho_y\cos\theta_y$, $y'/k_0 = -\rho_y\sin\theta_y$ ($\rho_y > 0$), with $\theta_f(0)=0$, $\theta_g(0)=-\pi/2$. The Wronskian gives $\rho_f\rho_g\sin(\theta_f(z)-\theta_g(z)) = 1 > 0$ for all $z$, so $\theta_f(L)-\theta_g(L) \in (0, \pi)$, meaning $|(\theta_g(L)+\pi/2) - \theta_f(L)| < \pi/2$. Hence the sum of two positive phasors in an open cone of angle $<\pi/2$ has phase $-\phi_t(k_0,0)$ strictly between $-\theta_f(L)$ and $-(\theta_g(L)+\pi/2)$:
$$\min\bigl(\theta_f(L), \theta_g(L)+\tfrac{\pi}{2}\bigr) \le \phi_t(k_0, 0) \le \max\bigl(\theta_f(L), \theta_g(L)+\tfrac{\pi}{2}\bigr).$$
(If $\epsilon$ has IR/UV poles outside $[k_1, k_2]$, consider the homotopy $\tilde{\epsilon}(z; k, s) = \epsilon_\parallel(z, (1-s)k_1 + sk_2)$ on the simply connected rectangle $[0, k_2]\times[0,1]$: since $\tilde{\epsilon}\ge 1$ everywhere, $t\ne 0$ and $\arg t(0,s)=0$, so the continuous unwrapped branch on $[k_1, k_2]$ agrees with the physical $\phi_t$ up to one constant $2\pi m_0$ and coincides with the frozen-$\epsilon$ continuation to $k=0$ at both $k_1$ and $k_2$.)

Each Prüfer angle satisfies $\theta'(z) = k_0[\epsilon_\parallel(z, k_0)\cos^2\theta + \sin^2\theta]$ (continuous across interfaces). By ODE comparison against constant $n_H = n_{\max}(k_0)$, $\theta(L) \le \theta^{(n_H)}(L)$. Substituting $\alpha(z) = \arctan(\tan\theta/n_H)$ (unwrapped, $\alpha(0)=\theta(0)\in\{0,-\pi/2\}$) gives $\alpha'(z) = n_H k_0$, so $\alpha(L) = \theta(0) + n_H k_0 L$. The $\pi$-periodic function $h(\alpha) = \arctan(n_H\tan\alpha) - \alpha$ attains its extrema at $\tan\alpha = \pm n_H^{-1/2}$, yielding $|h(\alpha)| \le \arctan\sqrt{n_H} - \arctan(n_H^{-1/2}) = \arcsin\frac{n_H-1}{n_H+1} = \delta(n_H)$. Lower comparison with $n_L = n_{\min}(k_0)$ yields Eq. (4). $\square$

### Theorem 4 (Exact Class A Impossibility and Finite-$L$ Thickness Bound)

Partition $[k_1, k_2]$ backward from $k_2$ using $m$ characteristic hops $k_1 = h_0 < h_1 < \dots < h_m = k_2$, where each hop connects $(h_i, 0)$ to $(h_{i+1}, s_i h_{i+1})$ along the Theorem 2 curve ($s_i = \mathrm{NA}$ for $i=1,\dots,m-1$ and $s_0 \le \mathrm{NA}$ for the partial first hop). Combining Eq. (3) with the unwrapped phase-matching constraint gives, for every hop:
- **Anchored:** $\phi_t(h_{i+1}, 0) - \phi_t(h_i, 0) \ge RL h_{i+1}\bigl(1 - \sqrt{1-s_i^2}\bigr) - \delta\phi - B_i$;
- **Free offset:** summing $i=0$ ($\phi_{\mathrm{off}}(h_1)-\phi_t(h_0,0)\ge RL d_0 - \delta\phi - B_0$), $i=1,\dots,m-1$ ($\phi_{\mathrm{off}}(h_{i+1})-\phi_{\mathrm{off}}(h_i)\ge RL d_i - 2\delta\phi - B_i$), and $\phi_t(h_m,0)-\phi_{\mathrm{off}}(h_m)\ge -\delta\phi$ gives total tolerance penalty $(1 + 2(m-1) + 1)\delta\phi = 2m\,\delta\phi$.

Here $B_i = \int_{h_i}^{h_{i+1}} \frac{(n_{\min}(u)^2-1)\sqrt{1-T_{\min}}}{u(1-s_i^2)}\,du$ ($B_i \equiv 0$ when $n_{\min} = 1$). Telescoping and applying Theorem 3 to $\phi_t(k_2, 0) - \phi_t(k_1, 0)$ yields:
$$RL \underbrace{\sum_{i=0}^{m-1} h_{i+1}\bigl(1-\sqrt{1-s_i^2}\bigr)}_{\equiv\, \mathcal{Q}(\mathrm{NA}, n_{\min})} \le L\bigl[n_{\max}(k_2)k_2 - n_{\min}(k_1)k_1\bigr] + \delta(n_{\max}(k_2)) + \delta(n_{\min}(k_1)) + \sum_{i=0}^{m-1} B_i + c_{\mathrm{anch}}\,m\,\delta\phi, \tag{5}$$
where $c_{\mathrm{anch}} = 1$ (anchored) or $2$ (free offset).

**Corollary (Asymptotic $L\to\infty$ Bound).** Dividing Eq. (5) by $L\mathcal{Q}$ as $L\to\infty$ gives the exact bound
$$R \le R_{\max} \equiv \frac{n_{\max}(\lambda_{\min})k_2 - n_{\min}(\lambda_{\max})k_1}{\mathcal{Q}(\mathrm{NA}, n_{\min})}. \tag{6}$$
When air gaps are permitted ($n_{\min}\equiv 1$, $m = 12$ hops for $\mathrm{NA}=0.3$, $[400,700]\text{ nm}$), $\mathcal{Q} = k_2 - k_1$ identically, giving the remarkably simple closed form
$$R \le \frac{n_{\max}(400\text{ nm})\cdot 700 - 1\cdot 400}{700 - 400} = \frac{7\,n_{\max}(400\text{ nm}) - 4}{3} \qquad (\text{so } R\ge 10 \implies n_{\max}(400\text{ nm}) \ge \tfrac{34}{7} = 4.8571).$$
For constant $n_{\min} = n_L > 1$, $\mathcal{Q} \approx (k_2-k_1)/\gamma(n_L,\mathrm{NA})$ with $\gamma(n_L,\mathrm{NA}) = \frac{1-\sqrt{1-\mathrm{NA}^2/n_L^2}}{1-\sqrt{1-\mathrm{NA}^2}} \approx n_L^{-2}$ ($0.4666$ for $\mathrm{SiO}_2$ at $\mathrm{NA}=0.3$), reducing $R_{\max}$ by an extra factor of $\approx n_L^2$.

**Corollary (Finite-$L$ Impossibility).** Whenever $R > R_{\max}$, every Class A plate with
$$L > L_{\max} \equiv \frac{c_{\mathrm{anch}}\,m\,\delta\phi + \sum B_i + \delta(n_{\max}(k_2)) + \delta(n_{\min}(k_1))}{R\,\mathcal{Q} - \bigl[n_{\max}(k_2)k_2 - n_{\min}(k_1)k_1\bigr]} \tag{7}$$
is **provably impossible**.

### Loss and Anomalous-Dispersion Check (Beer–Lambert + Kramers–Kronig)

For small in-band absorption $\epsilon = \epsilon' + i\epsilon''$ ($\epsilon'' \ge 0$), energy balance for TE gives $1 - |r|^2 - |t|^2 = \frac{k_0^2}{k_z}\int_0^L \epsilon''|\psi_1|^2 dz \le 1 - T_{\min}$. For a uniform medium of index $n=2.5$ at $\lambda=550\text{ nm}$ requiring $T \ge 0.5$, $\epsilon''(\omega) \le n\ln(2)/(k_0 L) = 0.01517$ at $L=10\,\mu\text{m}$ and $0.00152$ at $L=100\,\mu\text{m}$. By Kramers–Kronig, any in-band absorption resonance capable of producing anomalous dispersion ($\partial_\omega\epsilon' < 0$) inside $[400,700]\text{ nm}$ while preserving $T\ge T_{\min}$ contributes at most $O(\ln(1/T_{\min})/(k_0 L)) = O(\lambda/L)$ to $\omega\partial_\omega\epsilon'$. Conversely, absorption bands outside $[400,700]\text{ nm}$ strictly produce normal dispersion ($\partial_\omega\epsilon' > 0$). Thus low-loss real materials cannot evade Theorem 4 via anomalous dispersion.

---

## 4. Exact Class B Delay & Causality Bounds (Subwavelength-Periodic Plates)

For a transversely periodic passive nonmagnetic plate of thickness $L$ in air with period $a_x, a_y < \lambda_{\min}/(1+\mathrm{NA}) = 307.7\text{ nm}$, only the $m=0$ diffraction order propagates in air across $[400, 700]\text{ nm}$ and $\mathrm{NA} = 0.3$. Let $S$ be the unitary $2\times 2$ (single polarization) $m=0$ scattering matrix with $t = S_{21}, t' = S_{12}, r = S_{11}, r' = S_{22}$, so $\det S = -e^{i(\phi_t + \phi_{t'})}$ and $\bar{\phi}_t \equiv \frac{1}{2}(\phi_t + \phi_{t'})$. Note that if $x$-inversion symmetry is broken, $t(k_0, k_\parallel) \neq t'(k_0, k_\parallel) = t(k_0, -k_\parallel)$, so $\bar{\phi}_t$ (not $\phi_t$ alone) enters the Wigner–Smith trace; for a spaceplate, $\Delta\phi_{\mathrm{target}}$ is even in $k_\parallel$, so both $t$ and $t'$ share the same phase target.

### Theorem 5 (Exact 3D Bloch Wigner–Smith / Minkowski Bound)

For any lossless, normally dispersive ($\partial_\omega\epsilon \ge 0$, $\epsilon \ge 1$) subwavelength-periodic dielectric slab in air, integrating the exact Maxwell energy and $x$-Poynting Wigner–Smith identities over $z \in [-Z, L+Z]$ and letting $Z\to\infty$ (so evanescent air orders vanish exponentially at $\pm Z$, while inside the evanescent air tails $S_z^{\mathrm{evan}}\equiv 0$ and $|S_x^{\mathrm{evan}}| \le c\,u^{\mathrm{evan}}$, and inside the slab $\sqrt{S_x^2 + S_z^2} \le (c/\sqrt{\epsilon_{\min}})u$ with conserved net flux $S_z = (2|t|^2-1)P_{\mathrm{inc}}$), Minkowski's inequality gives (for all $L > 0$, zero evanescent error when $n_{\min}=1$):
$$\frac{\partial\bar{\phi}_t}{\partial k_0} + \frac{k_0}{2k_z^2}\mathrm{Im}(r+r') \ge \sqrt{\left(-\frac{\partial\bar{\phi}_t}{\partial k_\parallel} + \frac{k_\parallel}{2k_z^2}\mathrm{Im}(r+r')\right)^2 + (2T_0 - 1)^2 L^2}. \tag{8}$$
(With a solid matrix $n_{\min} > 1$ filling $z\in[0,L]$, the RHS acquires a factor $n_{\min}$ asymptotically for $L \gg \lambda$, up to the $O(\lambda/L)$ evanescent air tail.) For a spaceplate with $R=10, \mathrm{NA}=0.3$, $-\partial_{k_\parallel}\bar{\phi}_t / L = R\tan\theta_{\max} = 3.145$, giving (dropping the $O(\lambda/L)$ boundary term $\mathrm{Im}(r+r')/(2k_z^2 L)$ for $T_{\min}<1$; exact for all $L>0$ at $T_{\min}=1$):

| $T_{\min}$ | $c\bar{\tau}_g/L$ lower bound (air voids, exact) | $c\bar{\tau}_g/L$ lower bound ($\mathrm{SiO}_2$ matrix, $L\gg\lambda$) |
|---:|---:|---:|
| 0.5 | 3.145 | 4.577 |
| 0.8 | 3.202 | 4.659 |
| 0.9 | 3.245 | 4.722 |
| 1.0 | 3.300 | 4.802 |

### Einstein Causality Bound on On-Axis Group Delay

By stationary phase (valid for $L \gg \lambda/\mathrm{NA}$) of $H(k_\parallel, \omega) = e^{i\phi_0(\omega)}e^{iRL(\sqrt{\omega^2/c^2 - k_\parallel^2}-\omega/c)}$, a wavepacket centered at $(k_0, k_\parallel)$ exits at $(x, z, t) = (RL\tan\theta,\, L,\, \tau_0 + \frac{RL}{c}(\sec\theta - 1))$. Einstein causality ($t \ge \sqrt{L^2 + x^2}/c$) requires
$$\frac{c\tau_0}{L} \ge \sqrt{1 + R^2\tan^2\theta_{\max}} - R(\sec\theta_{\max} - 1) = \mathbf{2.8172} \qquad (R=10,\; \mathrm{NA}=0.3).$$
This exceeds the refractive index of a-$\mathrm{TiO}_2$ ($\le 2.657$), anatase-$\mathrm{TiO}_2$ ($\le 2.773$), diamond ($\le 2.464$), and 4H-SiC($o$) ($\le 2.765$), ruling out any unguided straight-ray effective medium.

---

## 5. Numerical Verification and Results

All calculations ran single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`).

### 5.1 Verification of Analytical Theorems & Identities

From [`verify_theorems_and_bounds.py`](file://verify_theorems_and_bounds.py) (`theorems_and_bounds_results.json`):
- **Dispersive uniaxial Wigner–Smith Eq. (1)** (100 random stacks, 3–24 layers, TE + TM, air gaps + dispersion): max error $2.17\times 10^{-8}$ ($k_0$) and $4.35\times 10^{-9}$ ($k_\parallel$) for $T > 10^{-2}$; max unitarity error $1.33\times 10^{-15}$; min ratio margin above $n_{\min}^2\cot\theta$: $+2.438$.
- **Theorem 1** (300 stacks incl. Bragg, single/coupled FP, nanolayers, uniaxial, TE + TM): min $d\phi_t/dk_\parallel|_{k_z} = +1.14\times 10^{-3} > 0$ (zero violations). Dispersive 21-layer $\text{a-TiO}_2/\mathrm{SiO}_2$ Bragg stack: min $= +2.19\times 10^{-2} > 0$.
- **Theorem 2**: min margin above boundary bound $= +5.66\times 10^{-2} > 0$ (dispersive Bragg: $+0.119 > 0$).
- **Theorem 3** (120 full-spectrum sweeps + 2400 pointwise Prüfer checks): max $(\phi_t - \text{hi}) = -0.364$, max $(\text{lo} - \phi_t) = -1.66\times 10^{-4}$, max pointwise Prüfer sandwich violation $= -2.91\times 10^{-4}$ (zero violations).
- **Theorem 5** ([`classB_rcwa.py`](file://classB_rcwa.py), 80 random $x$-asymmetric 2–4 layer gratings, $a\in[0.18,0.30]\,\mu\text{m}$, internal $m=\pm 1,\pm 2$, TE + TM, using exact $\frac{1}{2}\arg\det S$): max $||\det S_2|-1| = 1.49\times 10^{-13}$, min $(\text{LHS}-\text{RHS})/L = +0.4706 > 0$ (zero violations).

### 5.2 Asymptotic Compression Bounds ($R_{\max}$) vs. Shastri et al. (2022)

![Comparison of Theorem 4 and Shastri 2022 bounds](file://fig1_bounds_comparison.png)

Selected rows at $\mathrm{NA}=0.3$, $\lambda\in[400,700]\text{ nm}$ (full 22-pair table in `theorems_and_bounds_results.json`):

| Material pair | $n_L(700)$ | $n_H(400)$ | $\eta_{\max}$ | Thm. 4 exact $R_{\max}$ | Shastri 2022 loose ($v_{gx}\to c$) | Shastri 2022 heur. ($v_{gx}=c\,\mathrm{NA}$) |
|---|---:|---:|---:|---:|---:|---:|
| $\mathrm{SiO}_2/\mathrm{Si}_3\mathrm{N}_4$ | 1.455 | 2.100 | 2.29 | **1.367** | 7.38 | 2.21 |
| $\mathrm{SiO}_2/\mathrm{Ta}_2\mathrm{O}_5$ | 1.455 | 2.264 | 3.01 | **1.544** | 8.64 | 2.59 |
| $\mathrm{SiO}_2/\text{Diamond}$ | 1.455 | 2.464 | 3.95 | **1.760** | 10.31 | 3.09 |
| $\mathrm{SiO}_2/\text{a-TiO}_2$ | 1.455 | 2.657 | 4.94 | **1.967** | 12.05 | 3.61 |
| $\mathrm{SiO}_2/\text{anatase-TiO}_2$ | 1.455 | 2.773 | 5.57 | **2.093** | 13.17 | 3.95 |
| $\mathrm{MgF}_2(o)/\text{a-TiO}_2$ | 1.376 | 2.657 | 5.16 | **2.267** | 12.44 | 3.73 |
| $\text{Air}/\mathrm{Si}_3\mathrm{N}_4$ | 1.000 | 2.100 | 3.41 | **3.568** | 9.35 | 2.81 |
| $\text{Air}/\mathrm{Ta}_2\mathrm{O}_5$ | 1.000 | 2.264 | 4.12 | **3.949** | 10.61 | 3.18 |
| $\text{Air}/\text{Diamond}$ | 1.000 | 2.464 | 5.07 | **4.416** | 12.28 | 3.68 |
| $\text{Air}/\text{ZnS}$ | 1.000 | 2.554 | 5.52 | **4.626** | 13.08 | 3.92 |
| $\text{Air}/\text{a-TiO}_2$ | 1.000 | 2.657 | 6.06 | **4.866** | 14.02 | 4.21 |
| $\text{Air}/\text{4H-SiC}(o)$ | 1.000 | 2.765 | 6.64 | **5.118** | 15.05 | 4.52 |
| $\text{Air}/\text{anatase-TiO}_2$ | 1.000 | 2.773 | 6.69 | **5.138** | 15.14 | 4.54 |
| $\text{Air}/\text{4H-SiC}(e)$ | 1.000 | 2.835 | 7.04 | **5.282** | 15.75 | 4.73 |
| $\text{Air}/\text{rutile-TiO}_2(e)^*$ | 1.000 | 3.404 | 10.59 | **6.609** | 22.01 | 6.60 |

*Every entry satisfies $R_{\max} \le 6.609 < 10$ (and $\le 5.282$ excluding extrapolated rutile).*

### 5.3 Finite-$L$ Exclusion Cutoffs & LP Mesh Convergence

![Finite-L exclusion map and TMM optimization](file://fig2_finite_L_and_opt.png)

Exact $L_{\max}$ ($\mu$m) above which $R=10$, $\mathrm{NA}=0.3$, $T_{\min}\ge 0.5$ is rigorously impossible (comparison with empty-air trivial threshold $L_{\mathrm{air}}$):

| Pair | Mode | $\delta\phi=\pi/10$ | $\delta\phi=\pi/5$ ($\lambda/10$) | $\delta\phi=\pi/4$ | $\delta\phi=\pi/2$ ($\lambda/4$) |
|---|---|---:|---:|---:|---:|
| $\text{Air}/\text{a-TiO}_2$ | anchored | 0.123 ($L_{\mathrm{air}}=0.048$) | 0.232 ($0.096$) | 0.286 ($0.121$) | 0.559 ($0.241$) |
| $\text{Air}/\text{a-TiO}_2$ | free offset | 0.232 ($0.096$) | 0.450 ($0.193$) | 0.559 ($0.241$) | 1.104 ($0.482$) |
| $\text{Air}/\text{anatase-TiO}_2$ | anchored | 0.130 ($0.048$) | 0.245 ($0.096$) | 0.303 ($0.121$) | 0.591 ($0.241$) |
| $\text{Air}/\text{rutile-TiO}_2(e)^*$ | anchored | 0.190 ($0.048$) | 0.356 ($0.096$) | 0.438 ($0.121$) | 0.851 ($0.241$) |
| $\mathrm{SiO}_2/\text{a-TiO}_2$ | anchored | **0.080** ($0.048$) | **0.149** ($0.096$) | **0.184** ($0.121$) | **0.359** ($0.241$) |
| $\mathrm{SiO}_2/\text{a-TiO}_2$ | free offset | **0.149** ($0.096$) | **0.289** ($0.193$) | **0.359** ($0.241$) | **0.708** ($0.482$) |

**LP cross-check & convergence** ($\delta\phi=\pi/2$, $T_{\min}\ge 0.5$, HiGHS solver over $[k_1, k_2]$):
- $\text{Air}/\text{a-TiO}_2$ anch.: $N_k=60\to 0.5869$, $120\to 0.5852$, $240\to 0.5674\,\mu\text{m}$ (converging downward to exact analytic $0.559\,\mu\text{m}$).
- $\text{Air}/\text{a-TiO}_2$ free: $N_k=60, 120, 240 \to 1.1595\,\mu\text{m}$ (exact analytic $1.104\,\mu\text{m}$, slightly tighter because hop endpoints are placed continuously).
- $\mathrm{SiO}_2/\text{a-TiO}_2$ anch.: $N_k=60\to 0.3766$, $120\to 0.3766$, $240\to 0.3693\,\mu\text{m}$ (exact analytic $0.359\,\mu\text{m}$).

**Kronig–Penney maximum passband group index** (full $[400,700]\text{ nm}$ inside one propagating Bloch passband, $|{\tfrac{1}{2}\mathrm{Tr}(M_{\mathrm{cell}})}|<0.999$): $\bar{n}_g \le 2.897$ ($\text{a-TiO}_2/\text{air}$), $2.825$ ($\text{a-TiO}_2/\mathrm{SiO}_2$), and $3.061$ ($\text{anatase-TiO}_2/\text{air}$)—all well below our unconditional Sturm-Prüfer upper bound ($4.87$ / $5.14$).

### 5.4 Multilayer TMM Optimization, Constructive Controls, and RCWA Class B Tests

![Verified dispersion curves and hypothetical nH sweep](file://fig3_dispersion_and_controls.png)

1. **Class A optimization ([`classA_opt.c`](file://classA_opt.c), `classA_opt_results.txt`; dense check $301\times 61$):**
   - For $\text{a-TiO}_2/\text{air}$ ($R=10$, $\mathrm{NA}=0.3$, $T_{\min}\ge 0.5$, 21 layers in the saved Part 1 run—`classA_opt.c` as updated sets 31 layers for $L\ge 2\,\mu\text{m}$—with 12–20 restarts; note Part 1 $L=10\,\mu\text{m}$ relaxed to $\min T = 0.4256\text{–}0.4891$):
     - **Anchored:** At $L=0.20\,\mu\text{m}$, $\max|\text{err}|=1.280\text{ rad}$ (TE), $1.061$ (TM), $1.277$ (both), vs. empty air $1.302\text{ rad}$. At $L=0.25\,\mu\text{m}$, TE gives $1.542\text{ rad}$ ($R_{\mathrm{eff}}=0.716$) and TM gives $1.345\text{ rad}$ ($R_{\mathrm{eff}}=1.546$)—both $< \pi/2$ solely because the target phase excursion ($1.809\text{ rad}$) barely exceeds $\pi/2$. By $L=0.30\,\mu\text{m}$, all fail $\pi/2$ (TE: $1.830$, TM: $1.623$, both: $1.830$). At $L=10.0\,\mu\text{m}$, error converges to empty air ($64.46, 64.18, 64.63\text{ rad}$ vs. $65.12\text{ rad}$; $R_{\mathrm{eff}}=0.99\text{–}1.02$).
     - **Free offset:** At $L=0.50\,\mu\text{m}$, TE: $1.514$ ($R_{\mathrm{eff}}=0.871$), TM: $1.371$ ($R_{\mathrm{eff}}=1.452$), both: $1.506$ (air: $1.628$). By $L=0.60\,\mu\text{m}$, all fail $\pi/2$ ($1.818, 1.669, 1.827$).
   - For $\mathrm{SiO}_2/\text{a-TiO}_2$ (15 layers, anchored, $T\ge 0.5$): $R_{\mathrm{eff}} = 0.485\text{–}0.641$ (TE/both) and $0.600\text{–}0.836$ (TM)—worse than air ($R=1$) across all tested $L\in[0.20, 2.00]\,\mu\text{m}$.
   - **Hypothetical $n_H$/air sweep ($L=1.0\,\mu\text{m}$, 15 layers, $T\ge 0.5$):** even up to $n_H = 16.0$ ($\epsilon_{\max}=256$), broadband optimization yields only $R_{\mathrm{eff}} = 0.95\text{–}1.23$ (TE) and $1.17\text{–}1.67$ (TM), far below $R=10$.

2. **Constructive broadband & narrowband controls (`controls.json`):**
   - **40-period $\text{a-TiO}_2/\text{air}$ subwavelength nanolayer plate** ($L=2.0\,\mu\text{m}$, period $50\text{ nm}$, $f=0.25$): achieves **TM $R_{\mathrm{eff}} = 1.2392$**, $\max|\text{err}| = 0.2225\text{ rad}$ ($<\lambda/28$), $T_{\min}=0.7521$, $T_{\mathrm{avg}}=0.9028$ across $400\text{–}700\text{ nm}$, $\mathrm{NA}=0.3$ (matching EMT prediction $n_o/n_e^2 = 1.188$ at $550\text{ nm}$ for $f=0.267$, slightly boosted by finite-period dispersion). TE gives $R_{\mathrm{eff}}=0.6483$. For $\mathrm{SiO}_2/\text{a-TiO}_2$, TM drops to $0.7043$.
   - **Narrowband DBR–FP cavity control** ($\mathrm{SiO}_2/\text{a-TiO}_2$, $L=0.902\,\mu\text{m}$, $\lambda_0=550\text{ nm}$, FWHM $=8.65\text{ nm}$, $\mathrm{NA}=0.05$): $R_{\mathrm{eff}} = 4.22$, $T_{\min} = 0.9972$.

3. **Class B exact S-matrix RCWA (`classB_rcwa.py`, `classB_rcwa_results.json`):**
   - **Harmonic truncation convergence** ($a=0.29\,\mu\text{m}$, $\lambda=0.50\,\mu\text{m}$, $\sin\theta=0.2$, 3-layer grating):
     - TE: $N_H=5,9,13,17,21 \to T_0 = 0.580156, 0.579837, 0.579728, 0.579708, 0.579699$ (unitarity $\le 1.4\times 10^{-14}$).
     - TM (Li's rule): $N_H=5,9,13,17,21 \to T_0 = 0.604676, 0.604219, 0.603500, 0.602679, 0.602672$ (unitarity $\le 5.9\times 10^{-14}$).
   - **Narrowband GMR positive control:** 1-layer $\text{a-TiO}_2/\text{air}$ grating ($a=0.28\,\mu\text{m}$, $L=0.16\,\mu\text{m}$, $T>0.5$) reaches peak $R_{\mathrm{eff}} = 60.18$ at $\lambda = 478.0\text{ nm}$.
   - **Broadband $[400,700]\text{ nm}$, $\mathrm{NA}=0.3$ optimization** (3 patterned layers, $a \in \{0.20, 0.26, 0.30\}\,\mu\text{m}$, $L \in \{0.50, 1.00\}\,\mu\text{m}$, TE & TM, verified at $N_H=9$, $31\times 9$ grid, unitarity $\le 1.7\times 10^{-14}$): every optimized grating performed worse than empty air ($\max|\text{err}| = 3.579\text{–}5.776\text{ rad}$ vs. air $3.256$ at $L=0.5\,\mu\text{m}$; $6.901\text{–}8.569$ vs. air $6.512$ at $L=1.0\,\mu\text{m}$) and had $T_{\min} \in [0.0000, 0.4117] < 0.5$.

---

## 6. Exact Scope, Limitations, and What Remains Open

1. **Rigorously proved impossible (Theorems 1–4):** All Class A passive, linear, nonmagnetic, normally dispersive, low-loss transversely invariant dielectric slabs (arbitrary multilayer stacks, coupled FP cavities, graded-index profiles, isotropic or $z$-aligned uniaxial crystals, and deeply subwavelength metamaterials with $a \ll 151\text{ nm}$), for TE, TM, or dual polarization, for $R\ge 10$, $\mathrm{NA}=0.3$, $\lambda\in[400,700]\text{ nm}$, any $\delta\phi < \pi$, any $T_{\min}>0$, and all $L > L_{\max}$ (zero gap at all for $\mathrm{SiO}_2/\text{a-TiO}_2$ when requiring $|\Delta\phi_{\mathrm{target}}| \ge 2\delta\phi$).
2. **Proved delay/causality bounds + bounded numerical search (not an all-$L$ no-go proof):**
   - **Class B diffractive-internal subwavelength-periodic plates** ($151\text{ nm} \lesssim a < 307.7\text{ nm}$, e.g. Huygens' PhC slabs): Theorem 5 and Einstein causality strictly lower-bound group delay, and our 3-layer 1D RCWA optimizations fail badly, but an all-$L$, arbitrary-3D-topology impossibility proof (accounting for internal $m\neq 0$ guided Bloch bands) remains **open**.
   - **Arbitrary tilted-optic-axis uniaxial slabs** (coupled TE–TM $4\times 4$ Berreman system) and **non-translation-invariant macroscopic optics** (e.g., lens-based $4f$ relays such as Sorensen et al. 2023) fall outside our scalar $2\times 2$ proof.
   - **Strong in-band loss / active gain / magnetic ($\mu \neq 1$) / nonlinear media** are outside scope (though for passive low-loss media preserving $T\ge 0.5$, in-band anomalous dispersion is bounded by $O(\lambda/L)$ via Beer–Lambert + Kramers–Kronig).

---

## 7. Reproduction Command

All files live in `submission/PC-004715/` and run fully offline (using bundled `materials_data.json`):

```bash
cd submission/PC-004715 && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 verify_theorems_and_bounds.py && \
python3 -c "import json; d=json.load(open('materials_data.json'))['tabulated_materials']['a_TiO2_Jolivet']['data_w_n_k']; open('../../.tmp/pc4715/a_tio2_tab.csv','w').write(''.join(f'{w} {n}\n' for w,n,k in d))" && \
gcc -O3 -Wall -Wextra classA_opt.c -lm -o ../../.tmp/pc4715/classA_opt && \
../../.tmp/pc4715/classA_opt ../../.tmp/pc4715/a_tio2_tab.csv all > classA_opt_results.txt && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 classB_rcwa.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 generate_figures.py
```

*(Note: to reproduce the 66-row Part 1 + fast Parts 2–4 quickly, run `part1` then `rest` as stored in `classA_opt_results.txt`; `part1` uses 20 restarts and takes ~40 min in single-threaded C, while `rest` takes ~2.5 min, `verify_theorems_and_bounds.py` takes ~24 s, `classB_rcwa.py` takes ~2 min, and `generate_figures.py` takes ~2 s.)*
