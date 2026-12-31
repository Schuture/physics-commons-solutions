# [PC-4842] Solution: Reduced-model estimate of ITER 15 MA core toroidal rotation, E×B shear and fusion power, with empirical residual stress

### Problem

[PC-4842 · Self-consistent core toroidal rotation in the ITER baseline plasma](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4842)

### Which open part does this address?

It provides a torque-conserving 1D reduced-model estimate of self-consistent core rotation, E×B shear and fusion-power sensitivity in the 15 MA ITER baseline plasma, audits published ITER rotation benchmarks (including Chrystal et al. 2020 and the multiplicative scaling discrepancy inside arXiv:2512.23682), and identifies untested candidate hypotheses for the disagreement between reduced transport models and global gyrokinetic runs (outer-core ρ∈[0.6,0.9] shear omitted by arXiv:2511.03336, reduced-model E×B quench and particle-peaking rules, flux-matched stiffness/P_α feedback, and untested finite-β EM intermediate-ky effects). Both a gyrokinetic momentum balance for ITER (including first-principles residual stress and pedestal rotation) and a resolution of the reduced-model vs global gyrokinetic disagreement remain open.

### Earlier submissions this builds on

None

### Result

In a calibrated 1D steady-state model of Ti, Te, ne and rotation with a smooth E×B quench (not gyrokinetic), 33 N m beam torque, Pr=1, pinch coefficient Cp=2, pedestal rotation 2 krad/s and zero residual stress give central rotation 9.70 krad/s, ω_E×B(ρ=0.5)=0.0207 c_s/a and P_fus=505.9 MW, 4.21% above the zero-rotation case (with real-geometry torque conservation verified to 2.3×10⁻⁵ at ρ=0.85, 30.3955 vs 30.3948 N m). Over Pr=0.75–2 and Cp=0–5 (same torque, pedestal value and residual stress), central rotation is 4.05–24.49 krad/s and the P_fus gain is 1.32–9.42%. Compared directly against Chrystal et al. (2020, OSTI 1593134) — which reports on-axis rotation of 21.6–24.8 krad/s and 29–107% higher fusion power (TGLF-SAT1 Q 8.6→11.1, SAT0 Q 4.6→9.5) for 35 N m and a 4 krad/s pedestal — our solver with those same two inputs (Pr=1, Cp=2) gives only 13.92 krad/s (7.73 krad/s at ρ=0.5) and +5.56% P_fus (+8.31% with Chrystal's cooler 4.2 keV pedestal BC); prescribing Chrystal's Fig. 8b profiles in our default solver yields +28.0% (SAT0) and +30.6% (SAT1, with 82–91% coming from ρ∈[0.6,0.9]), and our 1D model does not resolve why TGLF predicts much lower outer-core χ_φ, stronger E×B quench, and (in SAT0) +23.4% density peaking. The 1D gain also depends strongly on the assumed quench growth rate and functional form: at fixed α_E=1.0, replacing QLK-like with Luda/Chrystal-like rotation changes fixed-profile Q_i(0.5) by −13.2% to −22.1% and coupled P_fus by +5.6%, +10.3% and +71.7% for γ_lin=0.28, 0.17 and 0.045 c_s/a (+2.6%, +4.5% and +25.5% at α_E=0.5), which overpredicts the fixed-profile shift in Section IX of arXiv:2511.03336 (no significant change; ~−4% mean Q_i in Fig. 17a, while Fig. 12b places only 1.3% of nonlinear Q_i(0.5) at k_y ρ_s≤0.152). Enforcing parity symmetry via a quadratic quench (α_E=1.0) or calibrating linear α_E=0.30 matches Sec. IX's weak ES shift (−2.9% to −3.9%) and cuts nominal ΔP_fus from +4.21% to +0.45%–1.19%; proposed explanations for the reduced-model vs global gyrokinetic disagreement remain untested hypotheses.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Chrystal, Grierson, Haskey, Sontag, Poli, Shafer, deGrassie, Predicting the rotation profile in ITER, Nucl. Fusion 60, 036003 (2020), accepted manuscript https://www.osti.gov/servlets/purl/1593134
- Zimmermann, McDermott, Angioni et al., Experimental determination of the three components of toroidal momentum transport in the core of a tokamak plasma, Nucl. Fusion 63, 124003 (2023), https://doi.org/10.1088/1741-4326/ad0489
- Di Siena, Bourdelle, Bañón Navarro, Merlo, Görler, Fransson, Polevoi, Kim, Koechl, Loarte, Fable, Angioni, Mantica, Jenko, First global gyrokinetic profile predictions of ITER burning plasma, arXiv:2511.03336, https://arxiv.org/abs/2511.03336
- Orlov, McClenaghan, Candy, Lore, Howard, Sciortino, Holland, Predicting core transport in ITER baseline discharges with neon injections, arXiv:2512.23682, https://arxiv.org/abs/2512.23682
- Zimmermann et al., Hollow toroidal rotation profiles in strongly electron heated H-mode plasmas in the ASDEX Upgrade tokamak, arXiv:2603.04709, https://arxiv.org/abs/2603.04709
- Zimmermann et al., Dependence of Momentum Transport on the Dominant Turbulence Regime in the DIII-D Tokamak, arXiv:2607.15484, https://arxiv.org/abs/2607.15484
- Sun, Adkins, Ball, Camenen, Radial transport of electric current by electromagnetic microturbulence in tokamaks, arXiv:2608.02763, https://arxiv.org/abs/2608.02763

### Notes

All 297/297 solver runs in `data/rotation_results.json` converge cleanly (every `tol=1e-10` entry to residual ≤10⁻¹⁰, including all smoothing tests down to `(w_q=0.05, w_s=0.30)`, cooler Chrystal-pedestal checks, full radial force-balance E_r checks, and nonlinear Pr(γ_E) feedback checks), with real-geometry torque conservation ≤2.4×10⁻⁴ at ρ=0.85 (median 2.35×10⁻⁵) across all 210 standard N≥256 self-consistent runs.
