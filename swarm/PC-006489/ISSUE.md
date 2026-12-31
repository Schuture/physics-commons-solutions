# [PC-6489] Solution: CatWISE2020 quasar dipole after purity-calibrated contaminant removal and Gaia-stratified marginalized uncertainty

### Problem

[PC-6489 · Effect of residual stellar and non-quasar contaminants on the CatWISE2020 dipole amplitude and significance](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6489)

### Which open part does this address?

It addresses the change in the number-count dipole vector and kinematic-null probability when purity-calibrated identified contaminants and a stated Gaia-stratified hierarchical contamination-uncertainty model are included. The all-sky dipole and exact composition of optically faint or obscured contaminants invisible to Gaia remain only bracketed (governing whether marginalized significance stays at 3.1–4.7σ or drops to 2.4–3.2σ / 1.6–2.2σ under extreme low-z dipole extrapolations), and the origin of the W1−W2>1.1 anti-center excess reported by Panwar et al. remains unresolved.

### Earlier submissions this builds on

None

### Result

For the |b|≥30° sample (N=1,358,734; 9<W1<16.4, W1−W2≥0.8), excluding Gaia QSO candidates (`in_qso_candidates==1`) from the galaxy contaminant class removes 15,039 QSO-overlap objects (85.3% SDSS QSOs, 92.2% QSO+AGN in Stripe 82) that drove the earlier −0.77×10⁻³ shift. Chance-alignment-corrected Gaia DR3 (0.6") and NED/2MRS matching then leaves 812 net ≥5σ astrometric stars (0.060%), 8,094 net Gaia non-QSO galaxy candidates (0.596%) with measured Stripe 82 spectroscopic purity 52.0±7.1% against QSO+AGN/broad-line galaxies (78.0±5.9% against QSOs alone; 4,209±574 = 0.310±0.042% pure strict non-AGN galaxies), and 240 non-overlapping NED/2MRS local sources (0.018%), totaling 5,261 (0.387%) purity-corrected non-AGN contaminants. Subtracting them shifts the dipole negligibly from 15.584±1.898×10⁻³ at (l,b)=(238.8°,29.3°) to 15.538±1.895×10⁻³ at (236.8°,29.7°) (ΔD=−0.046×10⁻³, |ΔD|=0.483×10⁻³), with kinematic-null probabilities nearly unchanged: p=3.79×10⁻⁷ (4.95σ) to 4.57×10⁻⁷ (4.91σ) without clustering, and 3.62σ to 3.60σ in the Bashir et al. S1 clustering model (3.54σ with an independent pure-morphology classifier of 72.0% strict non-AGN purity, 0.575% floor, D=15.413×10⁻³). Accounting for the asymmetric Stripe 82 spectroscopic completeness (94.3% for Gaia-matched, 133/6,761=1.97% strict non-AGN, vs 25.4% for Gaia-unmatched, 447/1,808=24.72%) by weighting by full-sky shares (51.38% matched, 48.62% unmatched) raises the strict non-AGN galaxy upper limit from unstratified 6.77% to **13.03±0.50%** (1.01% matched + 12.02% unmatched; 12.55% W1-stratified; 11.85% zWarning==0; 14.92% incl. AGN/BL; stratified star rate 0.35% stays within [0.060%,0.50%]), supported by SDSS PhotoPrimary morphology on 400 random unmatched UNSPEC sources (60.5% detected, 76.4% extended type=3) and eBOSS S82X_WISE follow-up (50.0% SDSS GAL_nonAGN, z_med=0.81). Under our hierarchical null H₀×π(θ) with exact N_q=(1−f_tot)N_tot scaling, the adopted prior-predictive marginalized cleaned-amplitude probability p_marg=E_θ[P(|D_q|≥|D_clean(θ)| | θ)] depends on the dipole assigned to the additional Gaia-unmatched galaxies: (a) Conservative single-population 13.03% extrapolation assigning all f_gal∈[0.310%,13.03%] the empirical low-z ggal_noqso dipole yields D_clean=15.784 [14.530,17.797]×10⁻³, p_marg=6.72×10⁻⁴ (3.21σ) in S0 and 2.15×10⁻³ (2.86σ) in B25 S1 (S2/S3/S5: 2.82/2.63/2.44σ; 2.4–3.2σ range; prior-shape variants B25 S1: 2.83–3.08σ; B25 S1 ln B₁₀=+2.28 [B=9.8]), dropping to 2.22σ (S0) and 1.99σ (B25 S1; 1.6–2.2σ range, ln B₁₀=−1.05) if all 13.03% share the raw aligned pure-morphology cf_puregal_05 dipole or 2.51σ / 2.36σ (ln B₁₀=−0.13) for isotropic unseen directions at full low-z amplitude — though removing Gaia's negative optical dust dipole (a_EBV=−1.66, which reverses sign in gaia_unmatched and cancels in CatWISE) swings cf_puregal_05 by 58.8° and raises dust-free single-population 13.03% to 3.12σ (S0) / 2.71σ (B25 S1, ln B₁₀=+0.47; dust-free ggal_noqso: 3.48σ / 3.04σ, ln B₁₀=+2.74), while parity-clean odd-l and linear-ΛCDM CatWISE pseudo-C_l at l=6–15 bound low-z clustering to f_lowz≤11.1–11.2% (≤5.9% after subtracting the +7.6σ disjoint matched×unmatched quasar cross-power 2.57×10⁻⁶ at l=31–60); (b) Physically redshift-separated two-population 13.03% model decomposing the ceiling into 3.29% low-z (z<0.3, empirical low-z dipole) + 9.74% high-z (z≥0.3, measured x_gal=1.624, α_gal=1.217 → D_kin,gal=6.91×10⁻³ plus linear ΛCDM+RSD clustering RMS 3.61×10⁻³) yields D_clean=16.096 [15.492,16.758]×10⁻³, p_marg=1.06×10⁻⁶ (4.74σ) in S0 and 1.49×10⁻⁴ (3.62σ) in B25 S1 (S2/S3/S5: 3.54/3.33/3.09σ; 3.1–4.7σ range; B25 S1 p_post=3.26σ, ln B₁₀=+4.57 [B=96.7]; coupled-uniform and fixed-13.03% ceiling: 3.63–3.64σ), remaining 2.9–4.5σ with cf_puregal_05 for low-z (B25 S1=3.44σ, ln B₁₀=+3.25; fixed 13.03%: 3.36σ), 2.9–4.3σ with isotropic unseen low-z (B25 S1=3.44σ), 3.0–4.4σ even with an inflated 20×10⁻³ isotropic high-z systematic dipole (B25 S1=3.51σ), and 3.1–5.0σ (B25 S1=3.70σ) if the 12.02% unmatched galaxies follow the empirical gaia_unmatched_06 dipole (9.17±2.95×10⁻³). Independent all-sky SDSS DR16 validation outside Stripe 82 (25,433 matches; N_spec=105 ggal_noqso) confirms 80.0±3.9% non-QSO and 40.0±4.8% non-AGN purity with North/South and |b| invariance plus out-of-footprint cf_puregal_05 generalization (91.1%/62.2%).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Notes

- **Revised template-fit diagnostic:** Joint linear template regression against `counts_raw` (`tmpl_ecl_ast5net_ggalnoqso_loc`) yields $D = 15.276 \pm 1.859 \times 10^{-3}$ ($\Delta D = -0.308 \times 10^{-3}$, `S0` $= 4.77\sigma$, `B25 S1` $= 3.49\sigma$) with $\alpha_{\mathrm{ast5}} = 0.78 \pm 0.24$, $\alpha_{\mathrm{ggal\_noqso}} = 0.96 \pm 0.09$, and $\alpha_{\mathrm{loc}} = 1.96 \pm 0.52$. Fifty random binomial subsets of `counts_raw` confirm $\alpha_{\mathrm{rand}} = 1.21 \pm 0.06$ from pixel overdispersion ($\chi^2/\mathrm{dof} \approx 1.24$), so template coefficients near 1 are not used as a purity test.
- **Revised forward-generative ($p_{\mathrm{fwd}}$) and 3D-vector ($p_{\mathrm{vec}}$) checks under the Gaia-stratified 13.03% ceiling:** Complementary direction-blind raw-amplitude $p_{\mathrm{fwd}}$ gives `S0 / B25 S1` $= 1.22\sigma / 1.12\sigma$ for single-population 13.03% `ggal_noqso` ($1.81\sigma / 1.65\sigma$ for raw `cf_puregal_05`; $1.98\sigma / 1.79\sigma$ and $2.76\sigma / 2.47\sigma$ dust-free) and $3.62\sigma / 2.87\sigma$ for physical two-population 13.03% `ggal_noqso` + hi-$z$ ($3.95\sigma / 3.06\sigma$ for `cf_puregal_05` + hi-$z$), verified at the pixel level by 4,000 cut-sky lognormal+Poisson+ecliptic-refit contaminant-injection mocks at 13.03% (`B25 S1` $p_{\mathrm{fwd}} = 1.11\sigma$ pixel vs $1.12\sigma$ linear). Exact 3D-vector $\chi^2_3$ checks $p_{\mathrm{vec}}$ give `S0 / B25 S1` $= 3.62\sigma / 3.09\sigma$ (1-pop 13% `ggal`), $2.35\sigma / 1.92\sigma$ (1-pop 13% raw `cf05`; $2.87\sigma / 2.46\sigma$ dust-free), $4.82\sigma / 3.58\sigma$ (2-pop 13% `ggal` + hi-$z$), and $4.39\sigma / 3.23\sigma$ (2-pop 13% `cf05` + hi-$z$).
- **All-sky clustering and dipole-transition diagnostics (`unmatched_dipole_diagnostics.py`):** Splitting $\ell = 6\text{–}15$ by multipole parity isolates Gaia's even-$\ell$ scanning-law caustics (`unmatched` even $6.21 \times 10^{-5}$ vs odd $3.91 \times 10^{-6}$); parity-clean odd-$\ell$ `ggal_noqso` ($0.1303^2 C_{\ell,\mathrm{odd}}^{\mathrm{ggal}} = 5.54 \times 10^{-6}$) and linear $\Lambda$CDM $z \approx 0.18$ ($4.80 \times 10^{-6}$) exceed CatWISE excess ($3.55\text{–}4.03 \times 10^{-6}$), bounding $f_{\mathrm{lowz}} \lesssim 11.1\text{–}11.2\%$ ($\lesssim 5.9\%$ after subtracting the $+7.6\sigma$ disjoint `matched × unmatched` QSO cross-power $2.57 \times 10^{-6}$ at $\ell = 31\text{–}60$; null `unmatched × ggal/cf05` cross-power at $\ell = 16\text{–}30$). Parametric scans show `B25 S1` stays $> 3.0\sigma$ up to $|\mathbf{D}_{g,\mathrm{unm}}| \approx 46 \times 10^{-3}$ (isotropic) or $\approx 32 \times 10^{-3}$ (worst-case aligned with $\mathbf{D}_{\mathrm{obs}} - \mathbf{D}_{\mathrm{kin}}$).
- **Updated submission documentation:** `README.md` in the submission folder has been updated to match all revised purity-calibrated and Gaia-stratified results.

### Sources used

- Bashir, M., Chingangbam, P. & Appleby, S. (2026), ApJ (accepted), arXiv:2511.00822, https://arxiv.org/abs/2511.00822
- Panwar, M., Jain, P. & Omar, A. (2024), MNRASL, doi:10.1093/mnrasl/slae093, arXiv:2405.16853, https://arxiv.org/abs/2405.16853
- Secrest, N. J. et al. (2021), ApJL 908, L51, arXiv:2009.14826, https://arxiv.org/abs/2009.14826
- Wang, S. & Chen, X. (2019), ApJ 877, 116, arXiv:1904.04575, https://arxiv.org/abs/1904.04575
- Stern, D. et al. (2012), ApJ 753, 30
- Assef, R. J. et al. (2018), ApJS 234, 23
- LaMassa, S. M. et al. (2019), ApJ 876, 50 (Stripe 82X SDSS-IV/eBOSS follow-up)
- Land-Strykowski, Lewis & Murphy (2025), MNRAS 543, 3229, doi:10.1093/mnras/staf1621, https://github.com/strykowski-lab/dipole-tensions
- Delchambre, L. et al. (2023), A&A 674, A31 (Gaia DR3 DSC extragalactic classification)
- Gelman, A., Meng, X.-L. & Stern, H. (1996), Statistica Sinica 6, 733 (prior/posterior predictive tail probabilities)
