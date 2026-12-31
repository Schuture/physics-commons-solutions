# PC-008167: Multi-Observable Exclusion Analysis of ALP-Induced Optical Supernova Brightening at Fixed $r_d$ and Cepheid-Calibrated $M_B$

**Problem:** Can photon–axion conversion brighten supernovae enough to violate optical distance duality?  
**Verdict:** `partial result` (quantitative multi-observable exclusion of the tested standard $aF\tilde{F}$ ALP class and one kinetic-mixed dark-photon extension across stated astrophysical environments; not an exhaustive proof for all production mechanisms, non-minimal operators, or non-ALP theories)

---

## Summary of Results

Holding the baryon-acoustic sound horizon fixed at Planck 2018 ($r_d = 147.09 \pm 0.26\ \mathrm{Mpc}$) and Type Ia supernova (SN Ia) absolute magnitude fixed at SH0ES ($M_B = -19.253 \pm 0.027\ \mathrm{mag}$), a joint DESI DR2 BAO + Pantheon+ (30-bin GLS) fit to $\eta(z) = \alpha(1+z)^\varepsilon$ gives $\alpha = 0.9425 \pm 0.0140$, $\varepsilon = -0.0291 \pm 0.0167$ ($\Delta\chi^2 = 27.65$ vs. $\eta = 1$), corresponding to an effective $\eta \simeq 0.90\text{--}0.92$ (flux enhancement $R_{\rm rel} \equiv \eta^{-2} \simeq 1.18\text{--}1.23$).

For lossless $U(3)$ photon–ALP propagation of an unpolarized photon beam plus incoherent ALP flux $r_0 = I_a^0/I_\gamma^0$, exact unitarity yields $R(z,\omega) = 1 + P_{a\to\gamma}(z,\omega)(r_0 - 1/2)$, requiring $r_0 \ge 0.70$ (single coherent crossing, $P_{a\gamma}\le 1$) or $r_0 \ge 0.80$ (isotropic multi-domain, $P_{a\gamma}\le 2/3$) for $R \ge 1.20$. Lossless unitary source conversion of unpolarized SN light (Case I) obeys $f \le 1/2 \implies r_0 \le 1$ ($P_{a\gamma} \ge 0.40$; $\le 1/2$ in isotropic multi-domain mixing).

Using exact non-linearized, evolving-density multi-domain propagation over physical domain sizes $s \in (0, D_c(0.05) = 219.9\ \mathrm{Mpc}]$ resolving every plasma resonance band $[\omega_p(0), \omega_p(0.05)]$ with 61 mass points, **propagation + coupling bounds alone do NOT close the narrow plasma-resonance windows in all environments**. Instead, exclusion rests on explicit regime-specific arguments:

### Exact Evolving-Density Optimal-$s$ Limits ($z = 0.05$) and Closing Arguments

| Regime / Environment | Min $g_{\rm req}/g_{\rm lim}$ (all $m_a, s \le D_c$) | Off-resonance margin (lo / hi) | Argument(s) closing any remaining resonant / open window |
|---|---:|---:|---|
| **Primordial IGM $B$ fields** ($z \le 1100$) | — | — | **43-channel COBE/FIRAS:** $g_{a\gamma} < 1.94\times 10^{-14}\ \mathrm{GeV}^{-1}$ ($B_0 = B_\perp = 1\ \mathrm{nG}$, $m_a \le 10^{-14}\ \mathrm{eV}$, LZ+HI; $< 4.12\times 10^{-13}$ at $47\ \mathrm{pG}$; $< 5.43\times 10^{-13}$ plasma-only). |
| **Voids $B_0 = 47\ \mathrm{pG}$** (Jedamzik+19, late-time $B$) | **23.4$\times$** (Case I $P\ge 0.60$), **17.7$\times$** ($P\ge 0.40$), **4.29$\times$** ($^{56}$Ni $r_0\le 7.42$) vs. ICM-free | 141.8 / 181.6 (Case I); 19.8 / 25.3 ($^{56}$Ni) | **Closed $\forall m_a, s \le D_c$ by propagation + ICM-free coupling bounds alone.** |
| **Voids $B_0 = 1\ \mathrm{nG}$, Case I** (late-time $B$) | **1.10$\times$** ($2.5\ \mathrm{eV}$) / **0.996$\times$** ($2.82\ \mathrm{eV}$) for $P\ge 0.60$, and **0.83$\times$** ($0.76\times$ obs-$B$) at unitary ceiling $P\ge 0.40$, vs. ICM-free ($3.6\times 10^{-12}$); **6.29$\times$** ($P\ge 0.60$) / **4.75$\times$** ($P\ge 0.40$) vs. cluster X-ray ($6.3\times 10^{-13}$) | 6.66 / 8.53 vs. ICM-free; 38.1 / 48.8 vs. cluster | **Closed $\forall m_a,s$ vs. cluster X-ray.** Resonance band $[4.70, 5.05]\times 10^{-15}\ \mathrm{eV}$ open vs. ICM-free ($P_{\max} = 0.527\text{--}0.603$, $r_0 = 0.83\text{--}0.88$ gives $+20\%$): closed by **source production** ($P_{\rm prod} \le 3.3\times 10^{-4}$ non-res., $\le 4.4\times 10^{-3}$ CGM res.), **SALT2 colour** ($\Delta c_{B-V} = -0.056\ \mathrm{mag}$), **DESI DR2 + Pantheon+ redshift shape** (2D profile scan $\Delta\chi^2 \ge +74.4$ raw / $+93.2$ SALT2 for $\langle R_{\rm HF}\rangle \ge 1.18$), **redshift-matched $B$-band polarimetry** (Chu+22 + Cikota+19: 18 SNe at $z\in[0.040, 0.073]$ have raw $p_B \le 1.11\%$, ISP-corr $\le 0.77\%$ vs. pred. median $\Pi_B = 17.2\%$, 3D-iso $P = 10^{-28.6}$; cutoff-free 103-SN 2D Stokes likelihood gives $\Delta(-2\ln\mathcal{L})=+564.7$ profiled and $\Delta R_{95}<0.25\%$ at $z_*=0.025$, $<0.42\%$ across $z_*\le 0.050$, closing $z_* \le 0.055$; $z_* > 0.055$ closed by shape/colour/production), and **QSO $r_0=0$ polarization** ($\Pi_{\rm QSO}=32\text{--}43\%$). |
| **Voids $B_0 = 1\ \mathrm{nG}$, Case II** ($^{56}$Ni $r_0\le 7.42$, late-time $B$) | **1.15$\times$** ($2.5\ \mathrm{eV}$) / **1.06$\times$** ($2.82\ \mathrm{eV}$) vs. cluster X-ray ($P_{\max}=0.0219\text{--}0.0258 \Rightarrow +15.1\text{--}17.9\%$ at $z=0.05$, $+11.6\%$ HF-averaged); **0.20$\times$** vs. ICM-free | 5.31 / 6.78 vs. cluster | **Not robustly closed in resonance band by coupling bounds alone** (margin vanishes vs. $\eta=0.92$). Closed by **source production** (Primakoff optical $\le 2.9\times 10^{-24}\,L_{\rm SN}$), **SALT2 colour** ($\Delta c_{B-V} = -0.052$ to $-0.074\ \mathrm{mag}$), **redshift shape** ($\langle R_{\rm HF}\rangle \ge 1.18$ infeasible at $6.3\times 10^{-13}$; $\Delta\chi^2 = +64.2/+71.4$ exact coherent), **redshift-matched $B$-band polarimetry** (18 SNe at $z\ge 0.040$ vs. pred. median $13.5\%$, 3D-iso $P = 10^{-24.2}$; 7 dust-poor ellipticals at $z\in[0.030,0.067]$ with $p_{B,\rm corr}\le 0.28\%$, $P = 10^{-10.4}$; cutoff-free 103-SN 2D Stokes $\Delta(-2\ln\mathcal{L})=+477.4$ profiled, $g_{95}=7.45\times 10^{-14}\ \mathrm{GeV}^{-1}$, closing $z_* \le 0.055$), **sheet quenching** ($65\times$), and **void density-dispersion scatter** ($\sigma_{\Delta m}=0.13\text{--}0.32\ \mathrm{mag}$). |
| **Filaments $50\ \mathrm{nG}$** ($n_{e,0}=10^{-5}\ \mathrm{cm}^{-3}, f=0.05$, late-time $B$) | **Expanding $n_e(z)$:** **4.49$\times$** / **2.80$\times$** (Case I vs. ICM-free), **0.50$\times$** (Case II $r_0=7.42$ vs. ICM-free; 2.85$\times$ vs. cluster). **Collapsed const-$n_e$:** **0.73$\times$** / **0.29$\times$** (Case I vs. ICM-free), **0.084$\times$** (Case II vs. cluster) | 15.4 / 20.6 (expanding); 14.1 / 17.6 (const-$n_e$) | Open resonant bands closed by **source production** (Case I CGM $P_{\rm LZ} \le 4.4\times 10^{-3}$; Case II Primakoff $\le 10^{-27} L_{\rm SN}$), **redshift-matched $B$-band polarization** ($\Pi_B = 10.6\text{--}18.5\%$, $P_{18}(\le 2\%) = 5.0\times 10^{-14}$ to $3.7\times 10^{-3}$; exact 18-SN 2D Stokes MC $\Delta(-2\ln\mathcal{L}) = +11.2$ to $+95.3$), **Poisson sightline scatter / zero-hits** ($\sigma_{\Delta m} = 0.134\text{--}0.247\ \mathrm{mag}$, $19\text{--}73\%$ zero-hits), filament density spread, and **COBE/FIRAS** (if primordial). |
| **Sheets $10\ \mathrm{nG}$** ($n_{e,0}=3\times 10^{-8}\ \mathrm{cm}^{-3}, f=0.40$, late-time $B$) | **0.50$\times$** ($P\ge 0.60$) / **0.25$\times$** ($P\ge 0.40$) Case I vs. ICM-free (**2.84$\times$** vs. cluster); **0.26$\times$** Case II ($r_0=7.42$) vs. cluster | 1.47 / 1.95 vs. ICM-free | Open resonance band $[6.06, 7.25]\times 10^{-15}\ \mathrm{eV}$ closed by **source production** ($P_{\rm nonres}\le 3.3\times 10^{-4}$), **redshift-matched $B$-band polarization** ($\Pi_B = 13.6\text{--}14.4\%$ at $z=0.05$, $P_{18}(\le 2\%) = 2.6\times 10^{-31}$ to $3.1\times 10^{-8}$; exact 18-SN 2D Stokes MC $\Delta(-2\ln\mathcal{L}) = +34.5$ to $+199.7$), **Poisson sightline scatter** ($\sigma_{\Delta m} = 0.209\ \mathrm{mag}$, $38\%$ zero-hits at $6.3\times 10^{-13}$), and **COBE/FIRAS** (if primordial). Non-resonant $m_a=0$ sheets fail redshift shape ($\Delta\chi^2 = +109.3$). |
| **Milky Way reconversion** (L5) | $P_{a\gamma}^{\rm MW} \le 3.25\times 10^{-10}$ at $3.6\times 10^{-12}$ | — | **Energy budget** ($r_0 \ge 6.2\times 10^8$), **polarization** ($\Pi = 16.7\%$), **Pantheon+ Galactic-latitude isotropy** ($\csc|b|$ slope $+0.0039 \pm 0.0054\ \mathrm{mag}$), and **dimming redshift shape** ($\Delta\chi^2 = +69.1$). |
| **Dark-photon–ALP 3-state extension** (L6, Choi+18) | $N P_{a\to\gamma} \le 1.0\times 10^{-9}$ ($B'=10\ \mu\mathrm{G}, \chi=10^{-6}$) | — | **Propagation:** dark $B'$ couples $a\leftrightarrow\gamma'$, not $a\leftrightarrow\gamma$. |

---

## What Remains Open (Scope)

This analysis covers standard dimension-5 ALP–photon mixing $\mathcal{L}_{a\gamma} = -\frac{1}{4} g_{a\gamma} a F\tilde{F}$ (plus the tested kinetic-mixed dark-photon extension) under fixed $r_d$ and Cepheid-calibrated $M_B$. The following remain open outside the tested class:
- Non-ALP mechanisms (e.g., screened fifth-force, chameleon, or non-metric gravity models);
- Redshift- or environment-dependent couplings or masses $g_{a\gamma}(z), m_a(z)$ or non-minimal form factors;
- Hypothetical non-thermal BSM engines channeling $\gtrsim 10^{49}\text{--}10^{50}\ \mathrm{erg}$ exclusively into $1\text{--}5\ \mathrm{eV}$ ALPs with a custom spectral shape engineered to evade colour, redshift-shape, polarization, and scatter bounds;
- Full light-curve-level SALT2/SALT3 retraining of Pantheon+, DES-Dovekie, and Union3.1.

---

## Files and Reproduction

- `solution.md` — Full derivation, tables, literature verification, loophole analyses, redshift-matched polarimetry analysis, and convergence suite.
- `result.json` — Structured claim, scope, literature record, verification summary, and weakest-step assessment.
- `alp_propagation.py` — Exact 3-state unitary propagator, exact non-linearized evolving-density multi-domain propagator, Peebles recombination + neutral-H/CMB dispersion, FIRAS LZ+smooth solver, stratified Kolmogorov GRF, and 3-state dark-photon extension.
- `constraints_analysis.py` — Full DESI DR2 + Pantheon+ likelihoods, Case I/II production tables, optimal-$s$ scan, 6 loopholes, 103-SN redshift-matched polarimetry comparison, and convergence suite $\to$ `results_summary.json`.
- `make_figures.py` — Generates all 5 diagnostic figures in `figures/`:
  - `fig1_parameter_space_nogo.png` — Exact evolving-density optimal-$s$ coupling map ($z=0.05$) & COBE/FIRAS bounds.
  - `fig2_eta_z_and_data.png` — DESI DR2 + Pantheon+ effective $\eta(z)$ and $R(z)$ vs. frequency-dependent ALP profiles.
  - `fig3_color_firas_scatter.png` — L1 chromaticity/SALT2 cancellation, COBE/FIRAS residuals, and L2 sightline scatter.
  - `fig4_convergence.png` — MC, Kolmogorov GRF, ODE vs. evolving TM, and FIRAS $z$-grid convergence.
  - `fig5_polarization_redshift.png` — Redshift-matched $B$-band polarization comparison against 103 VLT/FORS SNe Ia (Chu+22 + Cikota+19), crossing-redshift scan $z_* \in [0.005, 0.065]$, and cutoff-free 103-SN 2D Stokes 95% C.L. brightening cap $\Delta R_{95}(z_*)$.
- `data/` — `desi_dr2_mean.txt`, `desi_dr2_cov.txt`, `firas_monopole_spec_v1.txt`, `pantheon_plus_compressed.npz`, `pantheon_catalog_stats.npz`, `sn_ia_pol_chu2022_cikota2019.csv`.

Reproduce all numbers (`results_summary.json`) and all 5 figures on 1 CPU core (~8.5 min):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 constraints_analysis.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 make_figures.py
```
