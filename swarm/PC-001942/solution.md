# Intrinsic Efficiency Benchmark for Thin Single-Junction Crystalline Silicon Under Multi-Resonant Light Trapping

**Problem ID:** PC-001942  
**Primary Result (300 K, AM1.5G, undoped c-Si, Niewelt et al. 2022 Auger + first-principles Debye–Hückel BGN, Green 2008 optical constants):**  
Under Collin and Giteau's (2024) normal-incidence multi-resonant upper-bound absorptance envelope $A_{\mathrm{ub}}(\lambda, d) = 1 - \exp\!\left[-\frac{8\pi}{\sqrt{3}}\,n(\lambda)^2\,\alpha(\lambda)\,d\right]$:

- **With naive isotropic emittance $A_{\mathrm{em}}(\lambda,\theta)=A_{\mathrm{ub}}(\lambda,d)$ (Model E1):** $\eta_{\max} = \mathbf{30.65\%}$ ($30.647\%$) at $d_{\mathrm{opt}} = \mathbf{17.55\,\mu\mathrm{m}}$ ($J_{\mathrm{sc}} = 43.83\ \mathrm{mA/cm^2}$, $V_{\mathrm{oc}} = 781.20\ \mathrm{mV}$, $\mathrm{FF} = 89.55\%$). *Note:* E1 **violates** the bulk-density-of-states (bulk-DOS) weak-absorption hemispherical sum rule $\bar{A}_{\mathrm{hemi}} \le 4n^2\alpha d$ by a factor of $2\pi/\sqrt{3}\approx 3.628$ as $d\to 0$, yielding unphysical negative effective photon recycling ($f_{\mathrm{PR}} = -1.02$ at $d_{\mathrm{opt}}$; $f_{\mathrm{PR}} < 0$ for all $d < 109.1\,\mu\mathrm{m}$).
- **With bulk-DOS-capped / isotropic-scattering hemispherical emittance $\bar{A}_{\mathrm{hemi}} = 1-\exp(-4n^2\alpha d)$ (Model E2, Collin & Giteau Eq. S109):** $\eta_{\max} = \mathbf{30.78\%}$ ($30.780\%$) at $d_{\mathrm{opt}} = \mathbf{17.66\,\mu\mathrm{m}}$ ($J_{\mathrm{sc}} = 43.83\ \mathrm{mA/cm^2}$, $V_{\mathrm{oc}} = 781.90\ \mathrm{mV}$, $\mathrm{FF} = 89.84\%$, $f_{\mathrm{PR}} = +0.261$). For comparison, the weaker hard energy-conservation + bulk-DOS cap $\bar{A}_{\mathrm{hemi}} = \min(1, 4n^2\alpha d)$ (Model E2b, requiring only $f_{\mathrm{PR}} \ge 0$) gives $\mathbf{30.770\%}$ at $17.37\,\mu\mathrm{m}$ ($f_{\mathrm{PR}} = +0.168$, only $0.010\%_{\mathrm{abs}}$ below E2).
- **Across all reciprocal angular emittance models bounded above by E1 ($\bar{A}_{\mathrm{hemi}} \le A_{\mathrm{ub}}$) down to pure Auger ($J_{\mathrm{rad}}=0$, E0):** $\eta_{\max}$ spans **$30.65\%\text{–}30.86\%$** ($\Delta\eta = 0.216\%_{\mathrm{abs}}$) and $d_{\mathrm{opt}}$ spans **$17.55\text{–}18.48\,\mu\mathrm{m}$**. Although radiative recombination accounts for $0\text{–}26\%$ of total recombination at the maximum-power point (MPP), Auger recombination scales as $n^3 \propto e^{3qV/2k_B T}$ ($n_{\mathrm{id}}=2/3$) and dominates near $V_{\mathrm{oc}}$, so shifting emittance from E1 to E2 raises $V_{\mathrm{oc}}$ by only $\approx 0.70\ \mathrm{mV}$ ($781.20 \to 781.90\ \mathrm{mV}$; E1 to E0: $\le 0.71\ \mathrm{mV}$ across the whole family) and acts predominantly through fill factor ($\mathrm{FF}: 89.55\% \to 90.02\%$). (Extreme LDOS-violating emittance *above* E1—e.g. step blackbody $A_{\mathrm{em}}=1$ for $\lambda\le 1200\ \mathrm{nm}$—drops to $29.95\%$ at $61.0\,\mu\mathrm{m}$ with $f_{\mathrm{PR}}=-3.66$.)
- **Comparison with the Lambertian benchmark (same 300 K, Niewelt 2022 + DH BGN baseline):** Rational Lambertian $A_L^{\mathrm{rat}}$ gives $\mathbf{29.22\%}$ at $114.5\,\mu\mathrm{m}$, and Green (2002) exact diffuse-rear Lambertian $A_{L,\mathrm{diff}}^{\mathrm{exact}}$ gives $\mathbf{29.34\%}$ at $101.1\,\mu\mathrm{m}$. Thus $A_{\mathrm{ub}}$ yields **$+1.31$ to $+1.52\%_{\mathrm{abs}}$** over exact Lambertian (up to $+1.64\%_{\mathrm{abs}}$ vs. rational Lambertian) and a **$5.7\times\text{–}6.5\times$ reduction in optimal silicon thickness** for E1/E2 relative to $A_{L,\mathrm{diff}}^{\mathrm{exact}}$/$A_L^{\mathrm{rat}}$ ($5.5\times\text{–}6.2\times$ for E0 at $18.48\,\mu\mathrm{m}$).
- **Dependence on treating $A_{\mathrm{ub}}$ as attainable:** Under the **isotropic scattering upper bound** ($F=4n^2$), $\eta_{\max} = \mathbf{29.85\%}$ at $60.9\,\mu\mathrm{m}$—**still below $30\%$**. Likewise, all-angle diffraction-free periodic trapping ($F = \frac{2\pi}{\sqrt{3}}n^2$: $29.79\%$), symmetric low-coupling lattices ($29.52\%\text{–}29.69\%$), and fixed-overcoupling $\eta_r = 0.5$ in Collin–Giteau Eq. (5) ($29.31\%$, capped at $1-e^{-\pi}=0.9568$ at short $\lambda$) all fall **below $30\%$**. Exceeding $30\%$ requires achieving normal-incidence multi-resonant enhancement above $4n^2$ across the band edge *while maintaining near-unity short-wavelength absorption* (e.g., hexagonal critical coupling $\langle A\rangle_{cc}=\tanh(F_{\mathrm{ub}}\alpha d/2)$ gives $30.45\%\text{–}30.51\%$ at $26.3\text{–}26.6\,\mu\mathrm{m}$; square-lattice UB $4\pi n^2$ gives $30.56\%\text{–}30.68\%$ at $20.2\,\mu\mathrm{m}$).

---

## 1. Literature Triage & Physical Setup

We read Collin and Giteau (2024), *"Upper bounds on broadband absorption"*, [arXiv:2407.19559v1](https://arxiv.org/abs/2407.19559) (published in *PRX Energy* **5**, 023006, May 2026, DOI `10.1103/1tzg-hgqx`) in full. Key facts verified directly from the paper:

1. **Exact formula and scope (Eqs. 7–12, Table 1, Sec. S.5):** For a slab of thickness $d$ with a perfect rear mirror, bulk refractive index $n(\lambda)$, absorption coefficient $\alpha(\lambda)=4\pi\kappa(\lambda)/\lambda$, a 2D hexagonal periodic texture with at most one perpendicular mirror plane, normal-incidence illumination ($\theta_i=0^\circ$), unrestricted hemispherical escape ($\theta_e=90^\circ$), and the overcoupling limit $\eta_r\to\infty$, the spectrally averaged absorptance upper bound is
   $$A_{\mathrm{ub}}(\lambda, d) = 1 - \exp\!\left(-F_{\mathrm{ub}}\,\alpha(\lambda)\,d\right), \qquad F_{\mathrm{ub}} = \frac{8\pi}{\sqrt{3}}\,n(\lambda)^2 \approx 14.5104\,n(\lambda)^2.$$
   For a single illumination cone half-angle $\theta_i$ and escape half-angle $\theta_e\ge\theta_i$, Eq. (12) / (S100) gives
   $$F_{\mathrm{ub}}(\theta_i, \theta_e) = \frac{8\pi}{\sqrt{3}}\frac{n^2}{(\sin\theta_i + \sin\theta_e)^2}.$$
   In contrast, isotropic scattering yields $F_s = 4n^2$ and $A_s = 1 - e^{-4n^2\alpha d}$ (Eqs. 8, 14, S108–S109).
2. **Assumptions validated for c-Si (Sec. S.9):** Collin & Giteau verify the bulk-DOS approximation for $d\ge 50\ \mathrm{nm}$ (within $10\%$), the Lorentzian TCMT approximation ($Q = n/(4\kappa) > 10$ for $\lambda > 435\ \mathrm{nm}$, while double-pass absorption already exceeds $95\%$ for $\lambda < 435\ \mathrm{nm}$ when $d\ge 400\ \mathrm{nm}$), and slow spectral variation of $\eta_{nr}$ over resonance spacing (Fig. S13).
3. **Open question left by Collin & Giteau (2024):** On p. 7 they state that matching the Lambertian $100\,\mu\mathrm{m}$ $J_{\mathrm{sc}}$ takes $12\,\mu\mathrm{m}$ for $A_{\mathrm{ub}}$ and $42\,\mu\mathrm{m}$ for $A_s$, concluding: *"Hence, the maximum theoretical efficiency of silicon solar cells should be reassessed and is expected to be above 30% for thicknesses of a few tens of $\mu$m."* CrossRef shows `cited=0` for `10.1103/1tzg-hgqx` and OpenAlex (`W4401201792`) shows `cited_by_count=4` (none performing this single-junction c-Si reassessment; the three optics-related papers address guided-mode coupling quantification, disordered hyperspectral uniformity, and colloidal lithography). Prior photonic-crystal simulations exceeding $30\%$ (e.g. Bhattacharya & John 2020, *APL Photonics* **5**, DOI `10.1063/1.5128664`) did not evaluate Collin & Giteau's (2024) envelope or its angular-emittance dependence. (Our equal-$J_{\mathrm{sc}}$ check reproduces $d_{\mathrm{MR}} = 11.45\,\mu\mathrm{m}$ and $d_{\mathrm{iso}} = 41.52\,\mu\mathrm{m}$ matching rational Lambertian at $100\,\mu\mathrm{m}$, where $J_{\mathrm{sc}} = 43.36\ \mathrm{mA/cm^2}$.)

---

## 2. Governing Equations, Data Sources, and Provenance

### 2.1 Detailed-Balance + Auger Current–Voltage Relation

For an undoped (or net-doped $D = N_d - N_a$) c-Si slab of thickness $d$ at $T = 300.00\ \mathrm{K}$ with uniform quasi-Fermi-level splitting $qV$, zero surface/SRH recombination, zero series resistance, ideal anti-reflection in the escape cone, and a perfect rear reflector:
$$J(V) = J_{\mathrm{gen}} - J_{\mathrm{rad,ext}}(V) - J_{\mathrm{Auger}}(V),$$
$$J_{\mathrm{gen}} = q \int_{\lambda_{\min}}^{\lambda_{\max}} A_{\mathrm{abs}}(\lambda, d)\,\Phi_{\mathrm{sun}}(\lambda)\,d\lambda,$$
where $\Phi_{\mathrm{sun}}(\lambda) = E_{\mathrm{AM1.5G}}(\lambda)\,\lambda/(hc)$. By Kirchhoff's law / generalized Planck detailed balance (with zero parasitic absorption, internal reabsorption / photon recycling is included **exactly**):
$$J_{\mathrm{rad,ext}}(V) = q\pi \int_{\lambda_{\min}}^{\lambda_{\max}} \bar{A}_{\mathrm{hemi}}(\lambda, d)\,\left[\phi_{\mathrm{bb}}(\lambda, T, V) - \phi_{\mathrm{bb}}(\lambda, T, 0)\right] d\lambda,$$
with flux-weighted hemispherical emittance
$$\bar{A}_{\mathrm{hemi}}(\lambda, d) = \frac{1}{\pi}\int_0^{2\pi} d\phi \int_0^{\pi/2} d\theta\,\sin\theta\cos\theta\,A_{\mathrm{em}}(\lambda, \theta, \phi, d) = 2\int_0^1 u\,A_{\mathrm{em}}(\lambda, u, d)\,du \quad (u=\sin\theta),$$
and blackbody spectral photon radiance $\phi_{\mathrm{bb}}(\lambda, T, V) = \frac{2c}{\lambda^4}\left[\exp\!\left(\frac{hc/\lambda - qV}{k_B T}\right)-1\right]^{-1}$. We verify that the Boltzmann form $\phi_{\mathrm{bb}}(\lambda,T,0)\,(e^{qV/k_B T}-1)$ agrees with the exact Bose–Einstein expression to $<0.0005\%_{\mathrm{abs}}$ in $\eta_{\max}$ throughout the relevant voltage range ($V_{\mathrm{oc}} < 0.84\ \mathrm{V}$).

The equilibrium bulk spontaneous emission rate (van Roosbroeck–Shockley) is
$$R_{0,\mathrm{bulk}} = \int_{\lambda_{\min}}^{\lambda_{\max}} 4\pi n(\lambda)^2 \alpha(\lambda)\,\phi_{\mathrm{bb}}(\lambda, T, 0)\,d\lambda, \qquad J_{0,\mathrm{noPR}} = q d R_{0,\mathrm{bulk}},$$
so the **effective photon recycling fraction** of any emittance model is
$$f_{\mathrm{PR}}(d) = 1 - \frac{J_{0,\mathrm{rad,ext}}(d)}{J_{0,\mathrm{noPR}}(d)}.$$

### 2.2 Bandgap Narrowing (BGN) and Intrinsic Carrier Density

- **Primary $n_{i,0}(300\ \mathrm{K})$:** $9.65\times 10^9\ \mathrm{cm^{-3}}$ (Altermatt et al. 2003, standard benchmark). **van Roosbroeck–Shockley self-consistency check:** Integrating Green (2008) over $280\text{–}1450\ \mathrm{nm}$ at $T=300\ \mathrm{K}$ yields $R_{0,\mathrm{bulk}} = 4.4244\times 10^5\ \mathrm{cm^{-3}s^{-1}}$; dividing by $B_{\mathrm{low}} = 4.76\times 10^{-15}\ \mathrm{cm^3s^{-1}}$ (Niewelt et al. 2022, Table 2) gives $n_i = \mathbf{9.641\times 10^9\ \mathrm{cm^{-3}}}$ (within $0.09\%$ of $9.65\times 10^9\ \mathrm{cm^{-3}}$!).
- **Primary BGN model (first-principles Debye–Hückel electrostatic screening, zero free parameters):**
  $$\Delta E_g^{\mathrm{DH}}(n, p, T) = \frac{q^2}{4\pi\varepsilon_0\varepsilon_s\lambda_D}, \qquad \lambda_D^{-1} = \sqrt{\frac{q^2(n+p)}{\varepsilon_0\varepsilon_s k_B T}}, \qquad \varepsilon_s = 11.7.$$
  At fixed $V$, carrier concentrations satisfy $n-p = D$ and $np = n_{i,0}^2 \exp\!\left[(qV + \Delta E_g^{\mathrm{DH}})/(k_B T)\right]$, solved by bracketed root-finding in $\ln\sqrt{np}$ (exact, overflow-free), while radiative recombination keeps the Kirchhoff-invariant form $R_{\mathrm{rad,tot}} \propto n_{i,0}^2 e^{qV/k_B T}$ (consistent with Fell et al. 2021, as noted in Quokka3 documentation).  
  *Validation against Schenk (1998) RPA in Quokka3 v2.5.3:* Across $d = 10\text{–}1000\,\mu\mathrm{m}$ ($n_{\mathrm{mpp}} = 3.2\times 10^{15}\text{–}1.3\times 10^{16}\ \mathrm{cm^{-3}}$), Quokka3's full Schenk-1998 BGN gives $\Delta E_g = 2.20\text{–}4.37\ \mathrm{meV}$, which tracks $0.88\times\Delta E_g^{\mathrm{DH}}$ with max residual $0.014\ \mathrm{meV}$. Using parameter-free $\Delta E_g^{\mathrm{DH}}$ ($1.0\times$) therefore overestimates BGN by only $\sim 0.4\text{–}0.5\ \mathrm{meV}$ ($\approx -0.02\%_{\mathrm{abs}}$ in $\eta$, explicitly quantified in Sec. 6).

### 2.3 Intrinsic Auger Recombination (Niewelt et al. 2022)

From the visually verified PDF (p. 5, Eqs. 7–8, Table 2) of Niewelt et al. (2022), valid at $300\ \mathrm{K}$:
$$R_{\mathrm{Auger}} = C_{eeh} g_{eeh}(n^2 p - n_0^2 p_0) + C_{ehh} g_{ehh}(np^2 - n_0 p_0^2), \qquad g_{exh} = 1 + \frac{g_{exh,\max}-1}{1 + \left(\frac{n+p}{N_{\mathrm{ref}}}\right)^{\alpha_{\mathrm{Auger}}}},$$
with $C_{eeh} = 3.41\times 10^{-31}\ \mathrm{cm^6 s^{-1}}$, $C_{ehh} = 1.17\times 10^{-31}\ \mathrm{cm^6 s^{-1}}$, $g_{eeh,\max} = 4.38$, $g_{ehh,\max} = 4.88$, $N_{\mathrm{ref}} = 4\times 10^{17}\ \mathrm{cm^{-3}}$, and $\alpha_{\mathrm{Auger}} = 2$ (reported fit uncertainty $\pm 20\%$, Fig. 2b & Appendix E).

### 2.4 Free-Carrier Absorption (Sensitivity Check)

From the open-access text of Baker-Finch et al. (2014), Table I ($\lambda$ in $\mathrm{cm}$, $\alpha_{\mathrm{FCA}}$ in $\mathrm{cm^{-1}}$; fitted over $\lambda = 1\text{–}1.5\,\mu\mathrm{m}$ and heavy doping $N \approx 10^{18}\text{–}5\times 10^{20}\ \mathrm{cm^{-3}}$, here extrapolated to $n\approx 10^{16}\ \mathrm{cm^{-3}}$ as a conservative sensitivity check):
$$\alpha_{\mathrm{FCA}}(\lambda, n, p) = 1.68\times 10^{-6}\,n\,\lambda_{\mathrm{cm}}^{2.88} + 1.80\times 10^{-9}\,p\,\lambda_{\mathrm{cm}}^{2.18}.$$
With FCA enabled, solar band-to-band absorption is weighted by $\alpha_{\mathrm{bb}}/(\alpha_{\mathrm{bb}}+\alpha_{\mathrm{FCA}})$ applied to $A(\alpha_{\mathrm{bb}}+\alpha_{\mathrm{FCA}})$, and luminescent photons are lost both through escape and internal FCA reabsorption: $f_{\mathrm{FCA}} = (1 - f_{\mathrm{esc}})\frac{\alpha_{\mathrm{FCA}}}{\alpha_{\mathrm{bb}}+\alpha_{\mathrm{FCA}}}$ (in Model E2, $f_{\mathrm{esc}} \le 0.9925 < 1$ everywhere with no clipping).

### 2.5 Self-Contained Open-Access Input Data & SHA-256 Checksums

All input files are stored locally in `submission/PC-001942/data/`:

| File | Source & Version | Temperature / Range | SHA-256 |
|---|---|---|---|
| `ASTMG173.csv` | ASTM G173-03 (SMARTS v2.9.2) via `pvlib/pvlib-python` (`global` integral = $1000.3707\ \mathrm{W/m^2}$, `direct` = $900.1393\ \mathrm{W/m^2}$, diffuse = $100.2313\ \mathrm{W/m^2}$) | 280–4000 nm (2002 rows) | `91964ac23c0ec82dbbda4a7f160a5f5faf551dfe18ffae7e2446d74b57ee7859` |
| `Green-2008.yml` | Green (2008), *Sol. Energy Mater. Sol. Cells* 92, 1305–1310 (CC0, `refractiveindex.info-database`) | 300 K; 250–1450 nm (121 pts) | `4b785ec47ca9a5ac71626dc90194115fba00575689a52c2baf1e78676c752ce4` |
| `Schinke-2015.yml` | Schinke et al. (2015), *AIP Adv.* 5, 067168 (CC0, `refractiveindex.info-database`) | 295 K; 250–1450 nm (121 pts) | `24d4d9e669629b0d0f6ada5fb7ea332cf9199d5c928c74b1b524ca3974fbdcb3` |

---

## 3. Benchmark Validation Against Literature ($T = 298.15\ \mathrm{K}$ & Classic Limits)

Before evaluating $A_{\mathrm{ub}}$, we validate our solver against published single-junction c-Si Lambertian benchmarks (note: Richter 2013 and Niewelt 2022 / Quokka3 use $T = 25\,^\circ\mathrm{C} = 298.15\ \mathrm{K}$, $n_{i,0} = 8.316\times 10^9\ \mathrm{cm^{-3}}$):

| Benchmark Case | $\eta_{\max}$ (%) | $d_{\mathrm{opt}}$ ($\mu\mathrm{m}$) | $J_{\mathrm{sc}}$ ($\mathrm{mA/cm^2}$) | $V_{\mathrm{oc}}$ (mV) | FF (%) | Reference Target |
|---|---:|---:|---:|---:|---:|---|
| Tiedje 1984 Auger ($C=3.88\times 10^{-31}$, $n_i=1.45\times 10^{10}$, $300\ \mathrm{K}$, no FCA) | 29.65 | 110.9 | 43.47 | 765.6 | 89.12 | $\sim 29.8\%$ at $\sim 100\,\mu\mathrm{m}$ (Tiedje et al. 1984, different spectrum/optics) |
| Richter 2012 Auger + $A_L^{\mathrm{rat}}$ + no BGN ($298.15\ \mathrm{K}$, Green 2008) | 29.65 | 105.6 | 43.41 | 767.6 | 89.00 | $29.43\%$ at $110\,\mu\mathrm{m}$ (Richter et al. 2013, incl. BGN+FCA) |
| Richter 2012 Auger + $A_L^{\mathrm{rat}}$ + DH BGN ($298.15\ \mathrm{K}$, Green 2008) | **29.51** | **112.8** | 43.48 | 759.9 | 89.35 | $29.43\%$ at $110\,\mu\mathrm{m}$ (within $0.08\%_{\mathrm{abs}}$, $2.8\,\mu\mathrm{m}$; no FCA) |
| Richter 2012 Auger + $A_{L,\mathrm{diff}}^{\mathrm{exact}}$ + DH BGN ($298.15\ \mathrm{K}$, Green 2008) | **29.64** | **99.5** | 43.53 | 762.0 | 89.38 | $29.57\%$ at $\sim 98\,\mu\mathrm{m}$ (Schäfer & Brendel 2018; within $0.07\%_{\mathrm{abs}}$) |
| Niewelt 2022 + $A_{L,\mathrm{diff}}^{\mathrm{exact}}$ + DH BGN ($298.15\ \mathrm{K}$, Schinke 2015) | **29.46** | **103.1** | 43.52 | 756.2 | 89.54 | **Quokka3 v2.5.3:** $29.41\%$ at $92\text{–}108\,\mu\mathrm{m}$ ($756.2\ \mathrm{mV}$, $43.48\ \mathrm{mA/cm^2}$, $89.45\%$ at $108.3\,\mu\mathrm{m}$) |
| Niewelt 2022 + $A_{L,\mathrm{spec}}^{\mathrm{exact}}$ + DH BGN ($298.15\ \mathrm{K}$, Schinke 2015) | **29.43** | **106.1** | 43.51 | 755.7 | 89.54 | Matches Quokka3 to $+0.02\%_{\mathrm{abs}}$, $-0.5\ \mathrm{mV}$, $+0.09\%_{\mathrm{abs}}$ FF |

Point-by-point comparison against Quokka3 v2.5.3 (`efficiency_limits.zip`, © 2025 A. Fell) gives: for $A_{L,\mathrm{diff}}^{\mathrm{exact}}$, $\max|\Delta\eta| = 0.0502\%_{\mathrm{abs}}$ over $10\text{–}130\,\mu\mathrm{m}$, $0.1179\%_{\mathrm{abs}}$ over $10\text{–}452\,\mu\mathrm{m}$, and $+0.2479\%_{\mathrm{abs}}$ at $1000\,\mu\mathrm{m}$; for $A_{L,\mathrm{spec}}^{\mathrm{exact}}$, $\max|\Delta\eta| = 0.0436\%_{\mathrm{abs}}$ ($10\text{–}130\,\mu\mathrm{m}$), $0.1036\%_{\mathrm{abs}}$ ($10\text{–}452\,\mu\mathrm{m}$), and $+0.2376\%_{\mathrm{abs}}$ at $1000\,\mu\mathrm{m}$. This confirms that our optical integrals, Niewelt-2022 Auger rate, Kirchhoff radiative emission, and Debye–Hückel BGN closely reproduce full 1D drift-diffusion device simulation (the $+0.24\text{–}0.25\%_{\mathrm{abs}}$ difference at $d = 1000\,\mu\mathrm{m}$ reflects Quokka3's 1D bulk transport resistance).

---

## 4. Main Results at 300 K: Light-Trapping Hierarchy & Angular Emittance

All results below use $T = 300.00\ \mathrm{K}$, AM1.5G ($P_{\mathrm{in}} = 1000.3707\ \mathrm{W/m^2}$), Green (2008) optical constants ($280\text{–}1450\ \mathrm{nm}$), $n_{i,0} = 9.65\times 10^9\ \mathrm{cm^{-3}}$, Niewelt et al. (2022) Auger recombination, and first-principles Debye–Hückel BGN ($\Delta E_g^{\mathrm{DH}}$).

### 4.1 Optimal Efficiency and Thickness Across All Models

| Model | $A_{\mathrm{abs}}$ / $A_{\mathrm{em}}$ | $\eta_{\max}$ (%) | $d_{\mathrm{opt}}$ ($\mu\mathrm{m}$) | $J_{\mathrm{sc}}$ ($\mathrm{mA/cm^2}$) | $V_{\mathrm{oc}}$ (mV) | FF (%) | $n_{\mathrm{mpp}}$ ($\mathrm{cm^{-3}}$) | $f_{\mathrm{rad,mpp}}$ | $f_{\mathrm{PR}}(d_{\mathrm{opt}})$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Single-pass planar | $1-e^{-\alpha d}$ (iso) | 27.03 | $\ge 1000^*$ | 42.39 | 716.0 | 89.10 | $3.17\times 10^{15}$ | 0.009 | $+0.986$ |
| Double-pass planar | $1-e^{-2\alpha d}$ (iso) | 27.63 | $\ge 1000^*$ | 43.31 | 716.3 | 89.09 | $3.19\times 10^{15}$ | 0.016 | $+0.975$ |
| Lambertian rational ($4n^2$) | $4n^2\alpha d/(1+4n^2\alpha d)$ | **29.22** | **114.50** | 43.50 | 751.5 | 89.42 | $6.31\times 10^{15}$ | 0.113 | $+0.601$ |
| Lambertian exact, spec. rear | $(1-2E_3(2\alpha d))/(1-R_i 2E_3(2\alpha d))$ | **29.32** | **104.03** | 43.54 | 753.1 | 89.44 | $6.51\times 10^{15}$ | 0.113 | $+0.588$ |
| Lambertian exact, diff. rear | $(1-t^2)/(1-R_i t^2)$, $t=2E_3(\alpha d)$ | **29.34** | **101.08** | 43.54 | 753.5 | 89.45 | $6.57\times 10^{15}$ | 0.114 | $+0.581$ |
| MR hex symmetric low-coupling | $F = \frac{4\pi}{3\sqrt{3}}n^2 \approx 2.42n^2$ (iso) | 29.52 | 98.40 | 43.76 | 754.1 | 89.49 | $6.67\times 10^{15}$ | 0.094 | $+0.657$ |
| MR sq symmetric low-coupling | $F = \pi n^2 \approx 3.14n^2$ (iso) | 29.69 | 76.67 | 43.77 | 758.1 | 89.52 | $7.20\times 10^{15}$ | 0.110 | $+0.556$ |
| MR all-angle no-diffraction | $F = \frac{2\pi}{\sqrt{3}}n^2 \approx 3.63n^2$ (iso) | 29.79 | 66.82 | 43.78 | 760.3 | 89.53 | $7.51\times 10^{15}$ | 0.120 | $+0.488$ |
| Isotropic scattering UB ($4n^2$) | $1-e^{-4n^2\alpha d}$ (iso) | **29.85** | **60.86** | 43.78 | 761.8 | 89.54 | $7.73\times 10^{15}$ | 0.127 | $+0.436$ |
| MR Eq. (5), fixed $\eta_r = 0.5$ | Collin–Giteau Eq. (5) (iso) | 29.31 | 17.04 | 41.93 | 781.0 | 89.55 | $1.11\times 10^{16}$ | 0.259 | $-1.001^\dagger$ |
| MR hex critical coupling (iso em) | $\tanh(F_{\mathrm{ub}}\alpha d/2)$ (iso) | **30.45** | **26.27** | 43.86 | 775.1 | 89.60 | $9.99\times 10^{15}$ | 0.191 | $-0.206^\dagger$ |
| MR hex critical coupling ($4n^2$ em) | $\tanh(F_{\mathrm{ub}}\alpha d/2)$ / $A_s$ | **30.51** | **26.59** | 43.87 | 775.3 | 89.74 | $1.01\times 10^{16}$ | 0.117 | $+0.315$ |
| MR square UB (iso em) | $1-e^{-4\pi n^2\alpha d}$ (iso) | 30.56 | 20.18 | 43.82 | 779.1 | 89.56 | $1.07\times 10^{16}$ | 0.241 | $-0.751^\dagger$ |
| MR square UB ($4n^2$ em) | $1-e^{-4\pi n^2\alpha d}$ / $A_s$ | 30.68 | 20.26 | 43.83 | 779.7 | 89.81 | $1.11\times 10^{16}$ | 0.112 | $+0.278$ |
| **MR hex UB — E1 (iso $A_{\mathrm{ub}}$)** | $A_{\mathrm{ub}}$ / $A_{\mathrm{ub}}$ | **30.647** | **17.547** | 43.83 | 781.20 | 89.55 | $1.12\times 10^{16}$ | 0.260 | $-1.019^\dagger$ |
| **MR hex UB — E4 (Eq. S102 ansatz)** | $A_{\mathrm{ub}}$ / $\langle A_{\mathrm{S102}}\rangle_{\mathrm{hemi}}$ | **30.756** | **17.578** | 43.83 | 781.84 | 89.79 | $1.15\times 10^{16}$ | 0.139 | $+0.037^\ddagger$ |
| **MR hex UB — E7 (no PR)** | $A_{\mathrm{ub}}$ / bulk $R_{0,\mathrm{bulk}}$ | 30.753 | 16.576 | 43.77 | 782.75 | 89.80 | $1.17\times 10^{16}$ | 0.141 | $0.000$ |
| **MR hex UB — E2b (hard bulk-DOS cap)** | $A_{\mathrm{ub}}$ / $\min(1, 4n^2\alpha d)$ | **30.770** | **17.374** | 43.82 | 782.11 | 89.82 | $1.16\times 10^{16}$ | 0.121 | $+0.168$ |
| **MR hex UB — E2 ($4n^2$ iso-bound em.)** | $A_{\mathrm{ub}}$ / $1-e^{-4n^2\alpha d}$ | **30.780** | **17.664** | 43.83 | 781.90 | 89.84 | $1.16\times 10^{16}$ | 0.110 | $+0.261$ |
| **MR hex UB — E3 (exact Lamb.)** | $A_{\mathrm{ub}}$ / $A_{L,\mathrm{diff}}^{\mathrm{exact}}$ | **30.787** | **17.838** | 43.84 | 781.79 | 89.86 | $1.16\times 10^{16}$ | 0.101 | $+0.326$ |
| **MR hex UB — E6 (planar 2-pass)** | $A_{\mathrm{ub}}$ / $\langle A_{2p}\rangle_{\mathrm{hemi}}$ | **30.859** | **18.399** | 43.87 | 781.71 | 90.01 | $1.17\times 10^{16}$ | 0.006 | $+0.960$ |
| **MR hex UB — E0 (pure Auger)** | $A_{\mathrm{ub}}$ / $0$ ($J_{\mathrm{rad}}=0$) | **30.863** | **18.480** | 43.88 | 781.66 | 90.02 | $1.17\times 10^{16}$ | 0.000 | $+1.000$ |
| *Stress test:* $A_{\mathrm{em}}=1$ ($\lambda\le 1200\ \mathrm{nm}$) | $A_{\mathrm{ub}}$ / step blackbody | 29.952 | 61.033 | 44.75 | 758.11 | 88.32 | $6.45\times 10^{15}$ | 0.593 | $-3.660^\dagger$ |

$^*$Clipped at scan upper bound $d_{\max}=1000\,\mu\mathrm{m}$.  
$^\dagger$Negative $f_{\mathrm{PR}}$ violates the bulk-DOS energy-conservation ceiling $\bar{A}_{\mathrm{hemi}} \le \min(1, 4n^2\alpha d)$ (no LDOS enhancement).  
$^\ddagger$Note: Model E4 is an **oblique-angle falloff ansatz** applying Collin–Giteau Eq. (S102) as a function of $\theta$ (in CG24, Eq. S102 actually bounds a lattice whose period is shrunk to suppress diffraction up to $\theta_i$, rather than the angle-resolved emittance of a fixed-period grating). Although $f_{\mathrm{PR}}(17.6\,\mu\mathrm{m}) = +0.037 > 0$ spectrally averaged, in the weak-absorption limit E4 gives $F_{\mathrm{em}}/n^2 = \frac{16\pi}{\sqrt{3}}(\ln 2 - \tfrac{1}{2}) \approx 5.605 > 4$.

### 4.2 Why Isotropic $A_{\mathrm{ub}}$ Emittance Violates the Angle-Integrated Sum Rule

In a homogeneous bulk-DOS slab with no local-density-of-states enhancement ($\rho = \rho_t$, Collin & Giteau Eq. S86), the total spontaneous emission rate per unit area is $d \cdot 4\pi\int n^2\alpha\,\phi_{\mathrm{bb}}\,d\lambda$. By reciprocity, external emission through the full hemisphere ($2\pi\ \mathrm{sr}$) cannot exceed internal emission ($f_{\mathrm{PR}} \ge 0$), and passive absorptance satisfies $A_{\mathrm{em}} \le 1$, so energy conservation alone proves
$$\bar{A}_{\mathrm{hemi}}(\lambda, d) \le \min\!\left(1,\, 4n(\lambda)^2\alpha(\lambda)d\right) \qquad \text{(Model E2b)}.$$
The tighter exponential curve $\bar{A}_{\mathrm{hemi}} \le 1 - e^{-4n^2\alpha d}$ (Model E2) is Collin & Giteau's (2024) isotropic-scattering upper bound (Eq. S109), not a consequence of $f_{\mathrm{PR}}\ge 0$ alone; numerically, E2b ($30.770\%$ at $17.37\,\mu\mathrm{m}$, $f_{\mathrm{PR}}=+0.168$) and E2 ($30.780\%$ at $17.66\,\mu\mathrm{m}$, $f_{\mathrm{PR}}=+0.261$) differ by only $0.010\%_{\mathrm{abs}}$. Setting $A_{\mathrm{em}}(\lambda,\theta) = A_{\mathrm{ub}}(\lambda,d)$ isotropically across all $\theta\in[0,\pi/2]$ gives $\bar{A}_{\mathrm{hemi}} \approx \frac{8\pi}{\sqrt{3}}n^2\alpha d = \frac{2\pi}{\sqrt{3}}\cdot 4n^2\alpha d \approx 3.628 \times (4n^2\alpha d)$ in the optically thin limit, producing $f_{\mathrm{PR}} = -2.58$ at $d = 0.1\,\mu\mathrm{m}$, $-2.26$ at $1\,\mu\mathrm{m}$, $-1.07$ at $16\,\mu\mathrm{m}$, crossing zero only at **$d = 109.11\,\mu\mathrm{m}$**. Physically, a passive hexagonal grating achieving $F_{\mathrm{ub}} = \frac{8\pi}{\sqrt{3}}n^2$ at normal incidence *cannot* simultaneously achieve $F_{\mathrm{ub}}$ at all oblique angles; without LDOS enhancement, its actual hemispherical average $\bar{A}_{\mathrm{hemi}}$ stays bounded by $\min(1, 4n^2\alpha d)$ (and by $1-e^{-4n^2\alpha d}$ under isotropic scattering), making E1 a slightly pessimistic lower bound on $\eta_{\max}$ (by $-0.123\%_{\mathrm{abs}}$ vs. E2b, $-0.133\%_{\mathrm{abs}}$ vs. E2) among models attaining $A_{\mathrm{ub}}$ at normal incidence.

### 4.3 Selected Thickness Scan ($0.5\text{–}500\,\mu\mathrm{m}$, 300 K, Niewelt 2022 + DH BGN)

Full 140-point curves are stored in [`data/curves_summary.csv`](data/curves_summary.csv) and plotted in [`benchmark_plots.png`](benchmark_plots.png).

| $d$ ($\mu\mathrm{m}$) | $A_L^{\mathrm{rat}}$ $\eta$ (%) | $A_{L,\mathrm{diff}}^{\mathrm{exact}}$ $\eta$ (%) | Iso $4n^2$ $\eta$ (%) | MR CC $\eta$ (%) | **E1** $\eta$ (%) ($V_{\mathrm{oc}}$, $J_{\mathrm{sc}}$, FF, $f_{\mathrm{PR}}$) | **E2** $\eta$ (%) ($V_{\mathrm{oc}}$, $J_{\mathrm{sc}}$, FF, $f_{\mathrm{PR}}$) | E0 $\eta$ (%) |
|---:|---:|---:|---:|---:|---|---|---:|
| 0.5 | 22.53 | 22.78 | 25.40 | 27.81 | 28.60 (838.0, 37.82, 90.27, $-2.41$) | 28.66 (838.4, 37.82, 90.43, $+0.02$) | 28.69 |
| 1.0 | 24.54 | 24.84 | 26.98 | 28.70 | 29.36 (826.7, 39.39, 90.18, $-2.26$) | 29.44 (827.3, 39.39, 90.38, $+0.04$) | 29.47 |
| 2.0 | 26.08 | 26.39 | 27.99 | 29.39 | 29.92 (815.6, 40.75, 90.06, $-2.04$) | 30.02 (816.3, 40.75, 90.29, $+0.07$) | 30.07 |
| 5.0 | 27.50 | 27.80 | 28.89 | 30.00 | 30.40 (801.1, 42.26, 89.85, $-1.67$) | 30.52 (801.8, 42.26, 90.12, $+0.13$) | 30.58 |
| 10.0 | 28.24 | 28.49 | 29.36 | 30.28 | 30.60 (790.1, 43.19, 89.68, $-1.33$) | 30.73 (790.9, 43.19, 89.97, $+0.19$) | 30.80 |
| 12.0 | 28.39 | 28.63 | 29.45 | 30.33 | 30.62 (787.2, 43.41, 89.64, $-1.23$) | 30.75 (788.0, 43.41, 89.93, $+0.21$) | 30.83 |
| 17.0 | 28.64 | 28.85 | 29.61 | 30.41 | **30.65** (781.7, 43.79, 89.55, $-1.04$) | **30.78** (782.5, 43.79, 89.85, $+0.26$) | **30.86** |
| 20.0 | 28.74 | 28.94 | 29.66 | 30.43 | 30.64 (779.1, 43.95, 89.52, $-0.94$) | 30.78 (779.9, 43.95, 89.81, $+0.28$) | 30.86 |
| 500.0 | 28.99 | 29.07 | 29.28 | 29.52 | 29.66 (727.7, 45.84, 88.93, $+0.55$) | 29.73 (728.2, 45.84, 89.09, $+0.75$) | 29.82 |

Notice the remarkable **thickness tolerance**: for E2, $\eta > 30.5\%$ spans $d \approx 5\text{–}100\,\mu\mathrm{m}$, and even at $d = 2.0\,\mu\mathrm{m}$ E2 already reaches **$30.02\%$** (exceeding the bulk Lambertian optimum by $+0.68\%_{\mathrm{abs}}$ with $50\times$ less silicon!).

---

## 5. Dependence on Angular Emittance Cone (Model E5)

For an angle-selective reciprocal emitter with $A_{\mathrm{em}}(\lambda,\theta) = A_{\mathrm{ub}}(\lambda,d)$ for $\theta \le \theta_0$ and $A_{\mathrm{em}}=0$ for $\theta > \theta_0$ (so $\bar{A}_{\mathrm{hemi}} = \sin^2\theta_0\,A_{\mathrm{ub}}$; note that restricting $\theta_0 < 90^\circ$ blocks escape outside $\theta_0$ and rejects diffuse sunlight):

| $\theta_0$ (deg) | $\sin^2\theta_0$ | $\eta_{\max}$ (%) | $d_{\mathrm{opt}}$ ($\mu\mathrm{m}$) | $V_{\mathrm{oc}}$ (mV) | FF (%) | $f_{\mathrm{rad,mpp}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.27 (solar disk) | $2.22\times 10^{-5}$ | 30.863 | 18.480 | 781.66 | 90.02 | 0.0000 |
| 5.0 | $7.60\times 10^{-3}$ | 30.862 | 18.472 | 781.66 | 90.02 | 0.0025 |
| 15.0 | $6.70\times 10^{-2}$ | 30.848 | 18.413 | 781.63 | 89.99 | 0.0216 |
| 30.0 | $2.50\times 10^{-1}$ | 30.806 | 18.233 | 781.55 | 89.89 | 0.0769 |
| 45.0 | $5.00\times 10^{-1}$ | 30.751 | 17.995 | 781.44 | 89.77 | 0.1450 |
| 64.8 | $8.19\times 10^{-1}$ | 30.684 | 17.705 | 781.29 | 89.63 | 0.2211 |
| 90.0 (= E1) | $1.000$ | 30.647 | 17.547 | 781.20 | 89.55 | 0.2598 |

---

## 6. Sensitivity Analysis (MR Hexagonal Envelope, E1 & E2)

| Variant (one change from 300 K baseline) | E1 $\eta_{\max}$ (%) / $d_{\mathrm{opt}}$ ($\mu\mathrm{m}$) | E2 $\eta_{\max}$ (%) / $d_{\mathrm{opt}}$ ($\mu\mathrm{m}$) | $\Delta\eta$ vs. E2 baseline |
|---|---:|---:|---:|
| **Baseline (300 K, Niewelt 2022, DH BGN, Green 2008)** | **30.647 / 17.55** | **30.780 / 17.66** | $0.000$ |
| No BGN ($\Delta E_g = 0$) | 30.801 / 16.37 | 30.962 / 16.33 | $+0.182$ |
| $0.88\times\Delta E_g^{\mathrm{DH}}$ (Schenk-1998 match) | 30.666 / 17.40 | 30.802 / 17.50 | $+0.022$ |
| Richter 2012 Auger (with DH BGN) | 30.807 / 16.97 | 30.967 / 17.03 | $+0.187$ |
| Richter 2012 Auger (no BGN) | 30.961 / 15.80 | 31.155 / 15.66 | $+0.375$ |
| Tiedje 1984 Auger ($C=3.88\times 10^{-31}$, DH BGN) | 31.474 / 17.89 | 31.804 / 18.04 | $+1.024$ |
| Niewelt 2022 Auger $-20\%$ (uncertainty band) | 30.773 / 17.64 | 30.926 / 17.76 | $+0.146$ |
| Niewelt 2022 Auger $+20\%$ (uncertainty band) | 30.541 / 17.46 | 30.660 / 17.57 | $-0.120$ |
| FCA (Baker-Finch et al. 2014, Table I) | 30.615 / 16.89 | 30.743 / 16.89 | $-0.037$ |
| Schinke et al. (2015) optical constants (295 K data at 300 K) | 30.636 / 17.46 | 30.759 / 17.50 | $-0.021$ |
| Temperature $T = 298.15\ \mathrm{K}$ ($25\,^\circ\mathrm{C}$, $n_{i,0}=8.316\times 10^9$) | 30.776 / 17.88 | 30.914 / 18.00 | $+0.134$ |
| $n_{i,0} = 9.641\times 10^9\ \mathrm{cm^{-3}}$ (exact Green-2008 VRS) | 30.649 / 17.55 | 30.782 / 17.66 | $+0.002$ |
| Rigid BGN shift $\exp(\Delta E_g^{\mathrm{DH}}/k_B T)$ in $J_{\mathrm{rad}}$ (no $J_{\mathrm{sc}}$ shift) | 30.609 / 17.73 | 30.765 / 17.65 | $-0.016$ |
| $n_{i,0} = 1.00\times 10^{10}\ \mathrm{cm^{-3}}$ | 30.582 / 17.52 | 30.707 / 17.63 | $-0.073$ |
| Irradiance normalized to $1000.00\ \mathrm{W/m^2}$ | 30.647 / 17.55 | 30.780 / 17.66 | $0.000$ |
| Exact Bose–Einstein radiative integral | 30.647 / 17.55 | 30.780 / 17.66 | $0.000$ |
| Spectral cutoff at $1200\ \mathrm{nm}$ (instead of $1450\ \mathrm{nm}$) | 30.655 / 17.57 | 30.780 / 17.54 | $0.000$ |
| AM1.5D direct only ($900.14\ \mathrm{W/m^2}$ norm.) | 30.541 / 19.50 | 30.679 / 19.52 | $-0.101$ |
| Direct ($A_{\mathrm{ub}}$) + diffuse (isotropic $4n^2$) | 30.586 / 18.75 | 30.720 / 18.81 | $-0.060$ |
| Direct ($A_{\mathrm{ub}}$) + diffuse (exact Lambertian) | 30.544 / 19.47 | 30.678 / 19.49 | $-0.102$ |
| Lightly doped p-type, $N_a = 1.0\times 10^{16}\ \mathrm{cm^{-3}}$ | 30.703 / 17.65 | **30.844 / 17.84** | $+0.064$ |
| p-type, $1\,\Omega\mathrm{cm}$ ($N_a = 1.5\times 10^{16}\ \mathrm{cm^{-3}}$) | 30.692 / 16.69 | 30.835 / 16.88 | $+0.055$ |
| n-type, $1\,\Omega\mathrm{cm}$ ($N_d = 4.9\times 10^{15}\ \mathrm{cm^{-3}}$) | 30.577 / 16.19 | 30.705 / 16.27 | $-0.075$ |
| n-type, $N_d = 1.0\times 10^{16}\ \mathrm{cm^{-3}}$ | 30.483 / 14.39 | 30.604 / 14.43 | $-0.176$ |

**Key subtle finding (doping asymmetry):** Because $C_{eeh}g_{eeh} \approx 2.6\times C_{ehh}g_{ehh}$ in Niewelt et al. (2022), AM–GM minimization of $C_{eeh}g_{eeh}n + C_{ehh}g_{ehh}p$ at fixed $np$ occurs at $p/n = \sqrt{C_{eeh}g_{eeh}/(C_{ehh}g_{ehh})} \approx 1.62$. Thus lightly p-doped c-Si ($N_a \approx 10^{16}\ \mathrm{cm^{-3}}$) slightly *exceeds* strictly undoped c-Si by $+0.064\%_{\mathrm{abs}}$ at $d\approx 17.8\,\mu\mathrm{m}$ ($30.84\%$ for E2).

**Key practical caveat (AM1.5G diffuse component):** Treating the 10% diffuse sky component of AM1.5G ($\sim 100.2\ \mathrm{W/m^2}$) as seeing only Lambertian trapping rather than the normal-incidence $A_{\mathrm{ub}}$ reduces $\eta_{\max}$ by only $-0.10\%_{\mathrm{abs}}$ (E2: $30.78\%\to 30.68\%$, shifting $d_{\mathrm{opt}}$ from $17.7$ to $19.5\,\mu\mathrm{m}$), because most diffuse irradiance lies at short wavelengths where absorption is already saturated.

---

## 7. Quadrature and Grid Convergence Study

Tested at fixed $d = 16.5\,\mu\mathrm{m}$ and at the refined optimum ($T = 300\ \mathrm{K}$, Green 2008, Niewelt 2022 + DH BGN):

| Test | Resolution / Scheme | E1 $\eta$ (%) | E1 $J_{\mathrm{sc}}$ ($\mathrm{mA/cm^2}$) | E2 $\eta$ (%) |
|---|---|---:|---:|---:|
| Wavelength trapezoid (log-linear $\alpha$) | $N_\lambda = 500$ | 30.615943 | 43.72107 | 30.749198 |
| Wavelength trapezoid (log-linear $\alpha$) | $N_\lambda = 1000$ | 30.641018 | 43.75603 | 30.774363 |
| Wavelength trapezoid (log-linear $\alpha$) | $N_\lambda = 2000$ | 30.642427 | 43.75799 | 30.775771 |
| Wavelength trapezoid (log-linear $\alpha$) | $N_\lambda = 4000$ | 30.645110 | 43.76173 | 30.778464 |
| **Primary** trapezoid (log-linear $\alpha$) | **$N_\lambda = 8000$** | **30.646208** | **43.76325** | **30.779564** |
| **Finer beyond primary** (log-linear $\alpha$) | **$N_\lambda = 16000$** | **30.646098** | **43.76310** | **30.779454** |
| Simpson rule (uniform $\lambda$, log-linear $\alpha$) | $N_\lambda = 8000$ | 30.646166 | 43.76319 | 30.779522 |
| Uniform energy grid (trapezoid, log-linear $\alpha$) | $N_\lambda = 8000$ | 30.646167 | 43.76320 | 30.779523 |
| Linear $\alpha$ interpolation (biased high on tail) | $N_\lambda = 8000$ | 30.650618 | 43.77403 | 30.786119 |
| Angular Gauss–Legendre (E4) | $N_\theta = 16, 32, 64, 128, 256$ | — | — | all $30.75555679\%$ (8-digit exact) |
| Voltage tolerance (`brentq`/`minimize_scalar`) | $10^{-6}\text{–}10^{-12}\ \mathrm{V}$ | $30.64620825\%$ | — | stable to $10^{-8}\%$ |
| Independent brute-force $V$ grid | $\Delta V = 0.1\ \mathrm{mV}$ | $30.646208\%$ | — | $V_{\mathrm{mpp}}=718.30\ \mathrm{mV}$ (matches to $0.008\ \mathrm{mV}$) |
| Refined optimum ($N_\lambda=8000, N_d=50,100,200,400$) | continuous bounded opt. | $30.646846\%$ at $17.5471\,\mu\mathrm{m}$ | — | $30.780392\%$ at $17.6636\,\mu\mathrm{m}$ |
| **Finer optimum beyond primary** | **$N_\lambda=16000, N_d=280$** | **$30.646736\%$ at $17.5475\,\mu\mathrm{m}$** | — | **$30.780282\%$ at $17.6640\,\mu\mathrm{m}$** |

Discretization error between $N_\lambda = 8000$ and $16000$ is $|\Delta\eta| = 1.1\times 10^{-4}\%_{\mathrm{abs}}$ and $|\Delta d_{\mathrm{opt}}| = 3.8\times 10^{-4}\,\mu\mathrm{m}$—more than three orders of magnitude smaller than the physical uncertainties ($\pm 0.12\text{–}0.15\%_{\mathrm{abs}}$ from Niewelt's $\pm 20\%$ Auger uncertainty and $\sim 0.13\text{–}0.22\%_{\mathrm{abs}}$ from angular emittance).

---

## 8. Limitations and Which Results Depend on Attainability

1. **Attainability of $A_{\mathrm{ub}}$:** Collin & Giteau's $F_{\mathrm{ub}} = \frac{8\pi}{\sqrt{3}}n^2$ is an *ideal upper bound* requiring $\eta_r \to \infty$ (strong overcoupling of all overlapping resonances across the entire band-edge spectrum), a single mirror plane in a hexagonal lattice, period $p \to 2\lambda/\sqrt{3}$ tuned simultaneously across wavelengths (which is impossible for a single fixed period over the broadband 1000–1200 nm edge without higher-order diffraction entering the escape cone!), zero polarization rotation losses, and zero parasitic rear-mirror/contact absorption. Relaxing $A_{\mathrm{ub}}$ to the isotropic $4n^2$ bound drops $\eta_{\max}$ below $30\%$ ($29.85\%$ at $60.9\,\mu\mathrm{m}$), and fixing $\eta_r = 0.5$ drops it to $29.31\%$.
2. **Bandgap narrowing and optical-table precision:** We use parameter-free Debye–Hückel BGN (validated within $0.4\text{–}0.5\ \mathrm{meV}$ / $0.02\%_{\mathrm{abs}}$ of Schenk 1998 in Quokka3 at $10\text{–}100\,\mu\mathrm{m}$). For $d < 1\,\mu\mathrm{m}$ ($n_{\mathrm{mpp}} > 3\times 10^{16}\ \mathrm{cm^{-3}}$), full finite-temperature RPA BGN is recommended over DH. Likewise, Green (2008) has 10-nm knot spacing; interpolation uncertainty in the exponential edge is $\sim 0.004\%_{\mathrm{abs}}$ (linear vs. log-linear $\alpha$).
3. **Excluded extrinsic/transport losses:** Surface recombination ($J_{0,s}=0$), contact resistance, metal shading, rear-reflector loss ($R_b=1$), and carrier diffusion/drift transport losses are excluded, consistent with an intrinsic limit.
4. **Dominant uncertainty budget:** Niewelt et al. (2022) $\pm 20\%$ Auger uncertainty ($\pm 0.12\text{–}0.15\%_{\mathrm{abs}}$) $\approx$ angular emittance ambiguity E1–E0 ($0.22\%_{\mathrm{abs}}$) $\approx$ Richter 2012 vs. Niewelt 2022 Auger ($+0.19\%_{\mathrm{abs}}$) $>$ AM1.5G diffuse handling ($-0.10\%_{\mathrm{abs}}$) $>$ doping optimization ($+0.06\%_{\mathrm{abs}}$) $>$ FCA ($-0.04\%_{\mathrm{abs}}$) $>$ optical dataset Green-2008 vs. Schinke-2015 ($-0.02\%_{\mathrm{abs}}$) $\gg$ numerical discretization ($0.0001\%_{\mathrm{abs}}$).

---

## 9. Visualization & Reproduction

Figure: [`benchmark_plots.png`](benchmark_plots.png) — (a) $\eta_{\max}(d)$ across the full light-trapping hierarchy; (b) $V_{\mathrm{oc}}(d)$; (c) effective photon recycling fraction $f_{\mathrm{PR}}(d)$ demonstrating E1's negative-$f_{\mathrm{PR}}$ violation for $d < 109.1\,\mu\mathrm{m}$; (d) angular emission cone sweep (E5).

Reproduce all numbers, JSON, CSV, and plots from the repository root with:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  <path> submission/PC-001942/compute_benchmark.py
```

---

## 10. References

**Opened primary sources:**
1. S. Collin and M. Giteau, *"Upper bounds on broadband absorption,"* [arXiv:2407.19559v1](https://arxiv.org/abs/2407.19559) (2024); published as *"Upper Bounds on Broadband Absorption and Application to Solar Cells,"* *PRX Energy* **5**, 023006 (2026), DOI: `10.1103/1tzg-hgqx`.
2. T. Niewelt et al., *"Reassessment of the intrinsic bulk recombination in crystalline silicon,"* *Sol. Energy Mater. Sol. Cells* **235**, 111467 (2022), DOI: `10.1016/j.solmat.2021.111467` (open-access PDF/text via ANU Open Research Repository; p. 5 visually verified).
3. S. C. Baker-Finch, K. R. McIntosh, D. Yan, K. C. Fong, and T. C. Kho, *"Near-infrared free carrier absorption in heavily doped silicon,"* *J. Appl. Phys.* **116**, 063106 (2014), DOI: `10.1063/1.4893176` (open-access text via ANU Open Research Repository, Table I).
4. M. A. Green, *"Self-consistent optical parameters of intrinsic silicon at 300K including temperature coefficients,"* *Sol. Energy Mater. Sol. Cells* **92**, 1305–1310 (2008), DOI: `10.1016/j.solmat.2008.06.009` (CC0 table via `polyanskiy/refractiveindex.info-database`).
5. C. Schinke et al., *"Uncertainty analysis for the coefficient of band-to-band absorption of crystalline silicon,"* *AIP Advances* **5**, 067168 (2015), DOI: `10.1063/1.4923379` (CC0 table via `polyanskiy/refractiveindex.info-database`).
6. ASTM G173-03 Reference Solar Spectral Irradiances (`ASTMG173.csv` via `pvlib/pvlib-python`).
7. A. Fell, Quokka3 v2.5.3 efficiency-limit example (`efficiency_limits.zip`, [quokka3.com/examples/efficiency-limit](https://www.quokka3.com/examples/efficiency-limit), © 2025).

**Secondary benchmark references (not opened in full; cited only for standard benchmark values/formulas as cross-referenced above):**
8. A. Richter, S. W. Glunz, F. Werner, J. Schmidt, and A. Cuevas, *Phys. Rev. B* **86**, 165202 (2012) (ANU Open Research Repository record `handle/1885/67379`; direct bitstream curl returned HTTP 401 here; Eqs. 18–19 parameterization verified verbatim by independent auditor `verifier-1`).
9. A. Richter, M. Hermle, and S. W. Glunz, *IEEE J. Photovolt.* **3**, 1184–1191 (2013) ($29.43\%$ benchmark cited in Niewelt 2022 & Collin–Giteau 2024).
10. S. Schäfer and R. Brendel, *IEEE J. Photovolt.* **8**, 1156–1158 (2018) ($29.57\%$ benchmark cited in Niewelt 2022).
11. M. A. Green, *Prog. Photovolt.* **10**, 235–241 (2002) (exact Lambertian model cited in Collin–Giteau Sec. S.1 & Quokka3).
12. P. P. Altermatt et al., *J. Appl. Phys.* **93**, 1598 (2003) ($n_i = 9.65\times 10^9\ \mathrm{cm^{-3}}$ at $300\ \mathrm{K}$).
13. A. Schenk, *J. Appl. Phys.* **84**, 3684–3695 (1998) (BGN model used in Niewelt 2022 / Quokka3).
14. A. Fell, T. Niewelt, B. Steinhauser, F. D. Heinz, M. C. Schubert, and S. W. Glunz, *"Radiative recombination in silicon photovoltaics: Modeling the influence of charge carrier densities and photon recycling,"* *Sol. Energy Mater. Sol. Cells* **230**, 111198 (2021) (cited in Niewelt 2022 & Quokka3 docs for $B_{\mathrm{rad,low}} n_{i,0}^2$ invariance).
15. T. Tiedje, E. Yablonovitch, G. D. Cody, and B. G. Brooks, *IEEE Trans. Electron Devices* **ED-31**, 711 (1984) ($C=3.88\times 10^{-31}\ \mathrm{cm^6s^{-1}}$, $\sim 29.8\%$ benchmark).
16. S. Bhattacharya and S. John, *"Photonic crystal light trapping: Beyond 30% conversion efficiency for silicon photovoltaics,"* *APL Photonics* **5** (2020), DOI: `10.1063/1.5128664` (prior photonic-crystal $>30\%$ simulation metadata verified via CrossRef; does not evaluate CG24's envelope).
