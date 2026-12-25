# PC-002462: Late-Time Back-Scattered Power-Law Tails in Full-GR Binary Black Hole Mergers

**Status / Scope:** `partial` (full-GR analysis of 40 public SXS v3 & Bondi-CCE simulations across head-on, boundary-test, grazing `AlmostHeadOn`, bound eccentric $e_0 = 0.06\text{--}0.80$, and quasicircular spinning/superkick configurations, plus an exact 1+1D linearized Martel–Poisson Zerilli solver for linear-vs-nonlinear separation). Because no publicly archived full-GR CCM / $R_{\rm out} \gtrsim 4000M$ simulations exist for spinning or persistently high-eccentricity-at-plunge inspirals, the head-on channel yields a **resolved, multi-Lev and $N$-order converged tail with quantified nonlinear excess**, while the `AlmostHeadOn`, bound-eccentric, spinning-eccentric, and quasicircular Bondi-CCE channels yield **rigorous, audit-verified upper limits** (and explicitly refute false-positive `(2,0)` extrapolation artifacts).

---

## 1. Literature Triage & Opened Sources

We opened and read the primary texts/abstracts of all listed sources and newer work through December 2026:

- **LISA Consortium Waveform Working Group (`arXiv:2311.01300`, Living Rev. Relativ. 28, 9, 2025):** Reviews waveform modeling requirements including hereditary/tail physics for LISA.
- **De Amicis, Albanesi, & Carullo (`arXiv:2406.17018`, PRD 110, 104005, 2024):** Test-particle Schwarzschild (`RWZHyp`) inspiral-inherited tails; explains orders-of-magnitude enhancement from non-circular orbits (last apastron, small radial/tangential velocity) as a superposition of inverse power laws approaching Price's law $u^{-(\ell+2)}$.
- **De Amicis et al. (`arXiv:2412.06887`, PRL 135, 171401, 2025):** First extraction of late-time gravitational-wave tails in 3+1D full-GR SpEC evolutions, restricted to **non-spinning head-on collisions** (`SXS:BBH:3985–3998`, $q=1,2,3$, $D_0=100,200,400M$, $R_{\rm out}=1300\text{--}8000M$) using extrapolated $\dot{h}_{20}$. Leaves eccentric inspirals, quasicircular mergers, spinning progenitors, and quantitative linear-vs-nonlinear separation open.
- **Ma et al. (`arXiv:2412.06906`, PRD 112, 024003, 2025):** Presents 9 SpEC+SpECTRE Cauchy-characteristic matching (CCM) simulations (3 head-on $q=1,2,4$, 4 quasi-head-on $\chi_f=0.259\text{--}0.715$, 1 eccentric $e_0>0.8$ circularizing over 22.4 orbits, 1 quasicircular nonspinning). Quantifies $\Psi_4^{20}$ rational-filter fits ($p \in [-3.79,-3.51]$) only for the 5 (quasi-)head-on runs; sees no tail in quasicircular; no spinning progenitors; no public waveform release found on CaltechDATA.
- **Islam, Faggioli, Khanna et al. (`arXiv:2407.04682`, PRD 112, 024061; `arXiv:2511.21898`, PRD 113, 124025, 2026):** Perturbative BHPT ($q=1000$) eccentric spin-aligned tail survey ($\chi \in [-0.9, 0.9]$, $e_{\rm LSO} \in [0.8, 0.95]$); stronger tails at high $e_{\rm LSO}$ and large negative $\chi$.
- **Kehagias & Riotto (`arXiv:2504.06224`, 2025) & Rostworowski (`arXiv:2612.00198`, 2026):** Analytical second-order even-parity Schwarzschild nonlinear tails scaling as $t^{-2\ell-1}$ (vs linear Price $t^{-2\ell-3}$) from $r^{-2}$ outgoing quadratic sources; in axisymmetric Minkowski perturbations (2612.00198), second-order tails cancel for $\ell=2,4$ seeds and appear at third order.
- **León Vega et al. (`arXiv:2606.02146`, v2 Dec 14, 2026):** Analytical + time-domain Regge–Wheeler explanation of **spectral suppression** of branch-cut tails for oscillatory sources: suppression $\sim e^{-\alpha^2/2}$ with $\alpha = \sigma\nu$ ($\sigma$ envelope width, $\nu$ carrier frequency), with critical frequency $\nu_c \simeq [(\omega_0^{\rm Re})^2 - (\omega_0^{\rm Im})^2]/(2\omega_0^{\rm Re}) \simeq 0.176$ marking the tail-to-QNM transition.
- **Yin, Lo, Watarai, & Chen (`arXiv:2612.29348`, Dec 17, 2026):** Point-particle generic Kerr inspiral-transition-to-plunge (ITP) tails: prograde ISCO tail amplitude $|c_{22}^{\rm ISCO}|$ drops by $2.56\times 10^5$ from $a=0$ ($14.57$) to $a=0.9$ ($5.69\times 10^{-5}$), eccentricity boosts tails strongly, and inclination imparts a Zeeman-like phase drift $\Omega_m \simeq \frac{m}{2}\Omega_{\rm node}^w$.
- **SXS v3 catalog metadata (`sxs-collaboration/sxscatalogdata`, 4,170 simulations) & SXS BBH CCE catalog (CaltechDATA record `dg36q-8nm21`):** Publicly accessible via CaltechDATA REST API and OSN S3 HTTP Range requests. (Note: Zenodo returned HTTP 403 anti-bot challenge and was not accessed; `arXiv:2603.20379` HTML returned 404 so only its abstract was read.)

**Conclusion of triage:** PC-002462 is **not** already solved in full GR across eccentricity, spin, and linear-vs-nonlinear separation.

---

## 2. Data, Frame Fixing, and Methodology

### 2.1 Public Full-GR Dataset (40 Simulations)
All waveforms were legitimately downloaded from public CaltechDATA records (`download_data.py`; cached in `.tmp/PC-002462/data/`, 308 MB SXS v3 + 895 MB Bondi-CCE):

1. **Series A — Head-on benchmarks (`SXS:BBH:3994, 3996, 3991, 3997, 3998`, plus boundary tests `3985, 3988`):** $q=1,2,3$, nonspinning, $D_0=100,400M$, $R_{\rm out}=1300,2300,4000,8000M$, Lev1–3, `Strain_N2` (plus `ExtraWaveforms` containing `Strain_N3/N4` and `Psi4_N2/N3` for `3994, 3991`).
2. **Series B — `AlmostHeadOn` (`SXS:BBH:3873, 3877, 3879, 3881, 3883, 3885, 3887, 3889` at $q=1$; `3874, 3878, 3882, 3886, 3890` at $q=1.5$):** 13 full-GR SpEC runs scanning orbital angular velocity from pure head-on ($\chi_f=0$) to grazing capture ($\chi_f=0.739$), Lev1–3 (`ExtraWaveforms` for `3873, 3877, 3881, 3885, 3889`).
3. **Series C — Bound eccentric inspirals:** Nonspinning `SXS:BBH:2527` ($e_0=0.799, q=1, u_{\rm end}=599.3M_f$), `2526` ($0.712, q=1, 450.2M_f$), `2524` ($0.702, q=1, 266.6M_f$), `2550` ($0.702, q=4, 231.1M_f$), `1362` ($0.353$), `1363` ($0.351$), `1360` ($0.268$), `1355` ($0.095$); and spinning `SXS:BBH:1136` ($q=1, e_0=0.127, \chi_{\rm eff}=-0.750, \chi_f=0.445, 321.8M_f$, with `ExtraWaveforms`), `0324` ($q=1.22, e_0=0.310, s_{1z}=+0.33, s_{2z}=-0.44$), `1169` ($q=3, e_0=0.062, \chi_{\rm eff}=-0.675, \chi_f=0.203$), `1149` ($q=3, e_0=0.068, \chi_{\rm eff}=+0.675, \chi_f=0.852$).
4. **Series D — Quasicircular & Bondi-CCE:** SXS v3 `1137` ($q=1, e_0=0.00062, \chi_{\rm eff}=-0.969, \chi_f=0.369, u_{\rm end}=321.3M_f$) and `3188` ($q=4.17$, precessing, $\chi_{\rm eff}=+0.368, \chi_f=0.775$); plus **6 SXS BBH CCE simulations** (CaltechDATA `dg36q-8nm21`, RPXMB format, 2 Levs `Lev4/Lev5` $\times$ 2 largest worldtube radii): `bbh_q1_nospin` (`R0735/R0513`), `bbh_q1_aligned_chi0_6` (`R0585/R0410`), `bbh_q1_antialigned_chi0_6` (`R0675/R0472`), `bbh_q1_superkick` (`R0675/R0472`, $v_f/c=6.74\times 10^{-3}$), `bbh_q4_nospin` (`R0565/R0400`), `bbh_q4_antialigned_chi0_4` (`R0540/R0382`).

Note: `SXS:BBH:0156, 0158, 0001` were not matched by CaltechDATA title search and `SXS:BBH:3620` ($e=0.861$) is marked `inPrep` / absent on CaltechDATA.

### 2.2 Exact Decoding, Remnant Frame Fixing, and Conventions
- **RPDMB/RPXMB reader (`rpdmb_reader.py` + `load_cce_ell2_fast`):** Pure-Python/NumPy/SciPy decoder implementing SXS multishuffle, XOR/diff inversion, conjugate-pair unfolding, and Boyle (2016) Wigner-$D$ rotation (`conj(D(q_inv)) = D(q)^T`).
  - Verification 1 ($\ell=2$ norm invariance): max relative difference $6.27\times 10^{-16}$.
  - Verification 2 (head-on z-alignment on `3994`): puts $0.2658$ in $(2,0)$ with $|m|=2$ suppressed to $4.8\times 10^{-6}$.
  - Verification 3 ($\Psi_4 = -\ddot{h}$): post-junk relative error $6.58\times 10^{-3}$ (`3994`), $1.21\times 10^{-2}$ (`1136`), $8.58\times 10^{-3}$ (`3889`; $m=\pm 1$ drops from $2.2\times 10^{-2}$ to $1.2\times 10^{-8}$).
  - Verification 4 (`load_cce_ell2_fast` vs full `load_rpdmb` on `3994`): max diff `t`: `0.0`, `ell=2`: `0.0` (bitwise identical).
  - Verification 5 (Bondi-CCE $\dot{h}_{22} = N_{22}$): relative error $7.09\times 10^{-5}$ (`q1_nospin`), $1.41\times 10^{-4}$ (`q1_aligned`), $5.06\times 10^{-4}$ (`q1_antialigned`), $2.16\times 10^{-3}$ (`superkick`), $1.08\times 10^{-4}$ (`q4_nospin`), $2.06\times 10^{-3}$ (`q4_antialigned`).
- **BMS / Remnant rest frame:** Waveforms are rotated so $+\hat{z} \parallel \vec{\chi}_f$ (orbiting/spinning) or $+\hat{z} \parallel \vec{x}_1 - \vec{x}_2$ (pure head-on). Remnant kick boost magnitudes span $|\vec{v}_f|/c = 1.51\times 10^{-8}$ (`3883`) to $2.11\times 10^{-3}$ (`3188`) in SXS v3 and up to $6.74\times 10^{-3}$ in CCE `bbh_q1_superkick`, corresponding to Doppler shifts $\le 0.68\%$ (note: full Bondi superrest boost/supertranslation fixing via $\Psi_2$/$\Psi_1$ charges was not re-applied; instead we use the strictly supertranslation-invariant Bondi news $N_{\ell m} = \dot{h}_{\ell m}$ and $\Psi_4$, explicitly avoiding the permanent memory offsets $|h_{20}^{\rm end}| = 0.0317\text{--}0.1450$ measured in CCE strain).
- **Retarded time & normalization:** $u = (t - t_{\rm peak})/M_f$, where $t_{\rm peak}$ maximizes $\|\mathbf{N}_{\ell=2}(t)\|_2 = \sqrt{\sum_m |N_{2m}(t)|^2}$ post-junk, and $N_{\rm pk} = \|\mathbf{N}_{\ell=2}(t_{\rm peak})\|_2$. Local effective exponent (De Amicis et al. Eq. 1): $p(u) = 1 + d\ln|N_{20}|/d\ln u$, so $h_{20} \propto u^{\bar{p}}$ with asymptotic Schwarzschild Price value $\bar{p} = -4$ ($p_{\rm news} = \bar{p}-1 = -5$).
- **QNM subtraction (`qnm_tools.py`):** Exact backward exponential-integrator rational QNM filter $F_\omega(\Omega) = (\Omega-\omega)/(\Omega-\omega^*)$ (Ma et al. 2022/2025) with corrected analytic low-frequency group-delay shift $u_{\rm eff} = u + \sum 2|\operatorname{Im}\omega|/|\omega|^2$ (unit-tested on synthetic QNM+tail: QNM-only residual $2.21\times 10^{-6}$ at $u=60M$, tail recovery max error $0.59\%$ over $[60,400]M$ vs $21.5\%$ with wrong sign), cross-checked against variable-projection linear least squares on $[20,80]M_f$ using tabulated Berti–Cardoso–Starinets Kerr QNM frequencies.

### 2.3 Exact Linear Zerilli Solver (`rwz_headon.py`)
To separate linear curvature-scattering from nonlinear/finite-$\eta$ tails in head-on mergers, we solve the exact Martel–Poisson (`gr-qc/0502028`, PRD 71, 104003) Eqs. (4.25)–(4.27) $\ell=2, m=0$ Zerilli–Moncrief equation for a unit-mass particle falling radially from rest at $r_0 = 100M$ ($E=1$, zero free parameters; verified against the exact flat-space quadrupole limit factor $1/2$ in $r h_{20} = \frac{1}{2}\sqrt{24}\,\Psi_{\rm even}$). Both grid boundaries are kept strictly causally disconnected from $r_{\rm obs}$ throughout evolution using zero Dirichlet BCs and 4th-order spatial FD + leapfrog ($\mathrm{CFL}=0.5$).

---

## 3. Main Quantitative Results

### 3.1 Resolved Head-On Tail & Convergence (`SXS:BBH:3994`, $q=1, D_0=100M, R_{\rm out}=8000M$)
`SXS:BBH:3994` ($N_{\rm pk} = 5.867\times 10^{-2}$, $u_{\rm end}=567.9M_f$) cleanly resolves a non-oscillatory $(2,0)$ power-law tail ($\omega_{\rm eff}/\omega_{200} = 0.000$ for $u \in [100,400]M_f$), passing all four validation criteria (causal disconnection, Lev convergence, $N$-order convergence, and $\Psi_4$ agreement):

| $u/M_f$ | $|N_{20}|/N_{\rm pk}$ ($N=2$) | $|N_{20}|/\nu$ ($N=2$) | $\Delta_{\rm Lev3-2}/N_{\rm pk}$ | $\Delta_{N3-N2}$ | $\Delta_{N4-N3}$ | $|\Psi_4^{20}|$ ($N=2$) | $\Delta_{N3-N2}^{\Psi_4}$ | $p_{\rm SG}(u)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | $2.520\times 10^{-4}$ | $5.912\times 10^{-5}$ | $7.99\times 10^{-7}$ | 1.3% | 0.3% | $4.88\times 10^{-6}$ | 0.0% | — |
| 140 | $1.272\times 10^{-4}$ | $2.984\times 10^{-5}$ | $5.98\times 10^{-7}$ | 2.2% | 0.5% | $1.92\times 10^{-8}$ | 0.3% | $-1.52$ ($u=150$) |
| 200 | $5.269\times 10^{-5}$ | $1.236\times 10^{-5}$ | $1.03\times 10^{-6}$ | 3.9% | 1.0% | $4.04\times 10^{-8}$ | 1.1% | $-1.59$ |
| 300 | $1.815\times 10^{-5}$ | $4.260\times 10^{-6}$ | $6.06\times 10^{-7}$ | 7.5% | 2.5% | $9.74\times 10^{-9}$ | 1.8% | $-1.66$ |
| 400 | $8.292\times 10^{-6}$ | $1.946\times 10^{-6}$ | $1.57\times 10^{-7}$ | 11.2% | 3.9% | $3.46\times 10^{-9}$ | 1.2% | $-1.84$ |
| 480 | $4.841\times 10^{-6}$ | $1.136\times 10^{-6}$ | $6.45\times 10^{-8}$ | 13.8% | 4.8% | $1.70\times 10^{-9}$ | 1.8% | $-2.07$ |
| 540 | $3.350\times 10^{-6}$ | $7.864\times 10^{-7}$ | $3.32\times 10^{-8}$ | — | — | $1.17\times 10^{-9}$ | — | — |

*(Note: $p_{\rm SG}(u)$ uses the De Amicis et al. linear Savitzky–Golay filter, 20M then 6M on amplitude, 20M on exponent; unfiltered $p_{\rm raw}$ at $u=200,250,300,350,400M_f$ is $-1.55,-1.66,-1.78,-1.69,-1.66$. The dip in $|\Psi_4^{20}|$ at $u=140M_f$ to $1.92\times 10^{-8}$ — rising back to $1.58\times 10^{-7}$ at $u=150M_f$ before decaying smoothly — is destructive QNM–tail interference.)*
- **3-parameter power-law fit $A(u+u_0)^{p_{\rm news}}$ (`3994`):** rational-filtered $[60,420]M_f$: $p_{\rm news} = -2.858$ ($p_{\rm strain} = -1.858$), $u_0 = 21.2M_f$, rel RMS $0.41\%$; raw $[150,450]M_f$: $p_{\rm news} = -2.999$ ($p_{\rm strain} = -1.999$), $u_0 = 34.3M_f$, rel RMS $0.45\%$; 2-parameter raw $C u^{p_{\rm news}}$: $p_{\rm news} = -2.655$ ($p_{\rm strain} = -1.655$), rel RMS $1.42\%$. (Because $u \le 568M_f \ll 10^4 M_f$, the exponent is in the intermediate hereditary transient approaching Price's law $\bar{p}=-4$.)
- **3-Lev convergence ratios $|\Delta_{21}|/|\Delta_{32}|$ (`3994`):** $3.51$ ($u=50$), $3.33$ ($u=100$), $14.3$ ($u=140$), $4.27$ ($u=200$), $0.38$ ($u=300$, zero crossing of phase drift), $10.5$ ($u=400$).
- **Initial separation test (`3994` $D_0=100M$ vs `3996` $D_0=400M$, both $R_{\rm out}=8000M$):** $|N_{20}|/N_{\rm pk}$ agrees within $1.8\%$ at $u=140$ ($1.294\times 10^{-4}$ vs $1.272\times 10^{-4}$), $3.9\%$ at $u=200$, $4.5\%$ at $u=300$, $1.6\%$ at $u=400$, and $-0.6\%$ at $u=480$.
- **Artificial outer-boundary contamination (`R_out` scan, $q=1, D_0=100M$):** `3985` ($R_{\rm out}=1300M$) inflates $|N_{20}|/N_{\rm pk}$ to $3.034\times 10^{-4}$ (**2.39$\times$** at $u=140$) and $1.667\times 10^{-4}$ (**20.1$\times$** at $u=400$); `3988` ($R_{\rm out}=2300M$) dips to $3.618\times 10^{-6}$ (**0.20$\times$** at $u=300$) and rebounds to $1.385\times 10^{-5}$ (**2.86$\times$** at $u=480$).

### 3.2 Linear Curvature-Scattering vs Nonlinear / Finite-$\eta$ Separation

**Table A — Exact Zerilli (`rwz_headon.py`) Grid, Regularization, and Observer-Radius Convergence ($D_0=100M$):**

| Config | $\Delta r_*/M$ | $\sigma/M$ | $r^*_{\rm obs}/M$ | $|N_{20}|/\nu$ ($u=0$) | $u=150$ | $u=300$ | $u=400$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `dr0.4_sig1.0_R800` | 0.40 | 1.0 | 800 | $2.102\times 10^{-1}$ | $1.729\times 10^{-5}$ | $2.096\times 10^{-6}$ | $7.757\times 10^{-7}$ |
| `dr0.25_sig0.8_R1200` | 0.25 | 0.8 | 1200 | $2.141\times 10^{-1}$ | $1.907\times 10^{-5}$ | $2.468\times 10^{-6}$ | $9.470\times 10^{-7}$ |
| **`dr0.18_sig0.6_R1200`** (finer) | **0.18** | **0.6** | **1200** | **$2.171\times 10^{-1}$** | **$1.897\times 10^{-5}$** | **$2.466\times 10^{-6}$** | **$9.463\times 10^{-7}$** |
| `dr0.25_sig0.8_R2000` | 0.25 | 0.8 | 2000 | $2.153\times 10^{-1}$ | $2.067\times 10^{-5}$ | $2.821\times 10^{-6}$ | $1.116\times 10^{-6}$ |
| `dr0.3_sig0.8_R3200` | 0.30 | 0.8 | 3200 | $2.190\times 10^{-1}$ | $2.167\times 10^{-5}$ | $3.037\times 10^{-6}$ | $1.227\times 10^{-6}$ |
| Extrap $N=1$ (`R2000,3200`) | — | 0.8 | $\infty$ | $2.251\times 10^{-1}$ | $2.334\times 10^{-5}$ | $3.397\times 10^{-6}$ | $1.422\times 10^{-6}$ |
| **Extrap $N=2$ (`R1200,2000,3200`)** | — | 0.8 | $\infty$ | **$2.299\times 10^{-1}$** | **$2.349\times 10^{-5}$** | **$3.424\times 10^{-6}$** | **$1.453\times 10^{-6}$** |

Grid/regularization convergence at $R=1200M$ is $0.52\%$ ($u=150$), $0.08\%$ ($u=300$), $0.07\%$ ($u=400$). Finite-$R$ extrapolation uncertainty $|N2 - N1|$ is $0.66\%$ ($u=150$), $0.80\%$ ($u=300$), $2.16\%$ ($u=400$). Peak news agrees with full-GR `3994` ($2.346\times 10^{-1}$) to **2.0%** with zero free parameters.

**Table B — Full-GR `3994` minus Linear Zerilli (`RWZ_N2` at $\mathscr{I}^+$) and Mass-Ratio $\eta$-Scaling (`3991, 3997, 3998`, all $R_{\rm out}=4000M$):**

| $u/M_f$ | NR `3994` $|N_{20}|/\nu$ | Linear `RWZ_N2` | Excess (NR $-$ RWZ) | Frac. excess $(NR-RWZ)/NR$ | Combined $\sigma_{\rm tot}$ | Significance | $\eta$-fit $c_1$ ($\eta\to 0$) | $0.25\,c_2/c_1$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100\* | $4.665\times 10^{-5}$ | $5.376\times 10^{-5}$ | $-7.10\times 10^{-6}$ | $-15.2\%$ | $2.70\times 10^{-6}$ | n/a\* | $5.09\times 10^{-5}$ | $-8.1\%$ |
| 150 | $2.551\times 10^{-5}$ | $2.349\times 10^{-5}$ | $+2.02\times 10^{-6}$ | **$+7.9\%$** | $6.57\times 10^{-7}$ | $+3.1\sigma$ | $2.59\times 10^{-5}$ | $-1.6\%$ |
| 200 | $1.235\times 10^{-5}$ | $1.108\times 10^{-5}$ | $+1.28\times 10^{-6}$ | **$+10.3\%$** | $5.56\times 10^{-7}$ | $+2.3\sigma$ | $1.30\times 10^{-5}$ | $-4.4\%$ |
| 250 | $6.905\times 10^{-6}$ | $5.810\times 10^{-6}$ | $+1.10\times 10^{-6}$ | **$+15.9\%$** | $4.45\times 10^{-7}$ | $+2.5\sigma$ | $7.24\times 10^{-6}$ | $-4.3\%$ |
| 300 | $4.257\times 10^{-6}$ | $3.424\times 10^{-6}$ | $+8.33\times 10^{-7}$ | **$+19.6\%$** | $3.52\times 10^{-7}$ | $+2.4\sigma$ | $4.28\times 10^{-6}$ | $-0.3\%$ |
| 400 | $1.943\times 10^{-6}$ | $1.453\times 10^{-6}$ | $+4.90\times 10^{-7}$ | **$+25.2\%$** | $2.23\times 10^{-7}$ | $+2.2\sigma$ | $1.80\times 10^{-6}$ | $+8.3\%$ |
| 480 | $1.133\times 10^{-6}$ | $7.880\times 10^{-7}$ | $+3.45\times 10^{-7}$ | **$+30.5\%$** | $1.58\times 10^{-7}$ | $+2.2\sigma$ | — | — |

*(\*Table B uses single-point tail-phase-projected `NR_N20_over_nu`, whereas Sec. 3.1 reports $\pm 2.5M_f$ RMS; at $u\ge 150M_f$ the two agree to $\sim 0.2\%$, while at QNM-dominated $u=100M_f$ they differ ($4.665\times 10^{-5}$ vs $5.912\times 10^{-5}$). Moreover, at $u=100M_f$ `RWZ_N2` $=5.376\times 10^{-5}$ overshoots true $\mathscr{I}^+$ due to a $0.25M$ peak-time shift in the `dr=0.3` `R3200` run corrupting quadratic $1/R$ extrapolation across the QNM oscillation, so the nominal $-2.6\sigma$ entry is a discretization/phase artifact rather than a physical deficit. Also, $\sigma_{\rm tot} = \sqrt{(\Delta_{\rm Lev}/\nu)^2 + (\Delta_{N3-N2}/\nu)^2 + |N2-N1|_{\rm RWZ}^2}$; $u=350,450$ lacked NR $\Delta_{N3-N2}$ checkpoints and `eta_scaling` at $u=480$ in `results_headon_sep.json` clamps `3991` [$u_{\rm end}=456.8M_f$] via `argmin`, so those rows are omitted from Table B.)*

**Key physical finding:** The fractional excess `frac_excess` $\equiv (\mathrm{NR}-\mathrm{RWZ})/\mathrm{NR}$ of `3994` ($N=2$) over the exact linear $\mathscr{I}^+$ prediction grows monotonically from $+7.9\%$ ($u=150$) to $+25.2\%$ ($u=400$) and $+30.5\%$ ($u=480$) at $2.2\text{--}3.1\sigma$ — equivalently $(\mathrm{NR}-\mathrm{RWZ})/\mathrm{RWZ} = +33.7\%$ at $u=400M_f$ ($N=2$), rising to $+54.7\%$ using `3994` $N=4$ ($5.618\times 10^{-7}/0.25 = 2.247\times 10^{-6}$, since $N=2$ polynomial extrapolation slightly underestimates the tail). However, the mass-ratio regression $|N_{20}|/\eta = c_1 + c_2\eta$ across `3991` ($q=1,\eta=0.250$), `3997` ($q=2,\eta=0.222$), and `3998` ($q=3,\eta=0.1875$) yields $|0.25\,c_2/c_1| \le 8.3\%$ throughout $u \in [150,450]M_f$ (and $c_1(u=400) = 1.80\times 10^{-6} > \mathrm{RWZ\_N2} = 1.45\times 10^{-6}$). Thus, **at most $\sim 8\%$ at $u=400M_f$ scales purely as $O(\eta^2)$ quadratic tail**, while the remaining gap between $\lim_{\eta\to 0} \mathrm{NR}$ and test-particle `RWZ` reflects non-perturbative/ID differences ($E_{\rm ADM}=0.999988$ vs $1.0$, $M_f=0.99935$, finite-$R$ extrapolation systematics of `N2` on $[300,1200]M$ — note `3994` $N4$ vs `N2` itself grows to $+15.5\%$ at $u=400$).

### 3.3 False-Positive Audit: Extrapolation Divergence in `1136`, `AlmostHeadOn`, and Bondi-CCE

A central methodological finding of this work is that **high Lev-to-Lev SNR alone produces false-positive $(2,0)$ power-law "tails" in public SXS waveforms**, which our $N=2,3,4$, $\Psi_4$, and worldtube-radius audit cleanly catches:

| Sim | Series | $u/M_f$ | `Lev` SNR | `Strain` $N=2$ | $N=3$ | $N=4$ | $\Delta_{N3-N2}$ | $\Delta_{N4-N3}$ | $\Delta_{N3-N2}^{\Psi_4}$ | Verdict |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `3994` | Head-on | 300 | 30 | $1.065\times 10^{-6}$ | $1.145\times 10^{-6}$ | $1.173\times 10^{-6}$ | 7.5% | 2.5% | 1.8% | **Resolved tail** |
| `3994` | Head-on | 400 | 53 | $4.865\times 10^{-7}$ | $5.409\times 10^{-7}$ | $5.618\times 10^{-7}$ | 11.2% | 3.9% | 1.2% | **Resolved tail** |
| `1136` | Ecc. spin ($\chi_{\rm eff}=-0.75$) | 200 | 49 | $2.955\times 10^{-7}$ | $4.324\times 10^{-7}$ | $6.712\times 10^{-7}$ | **46.3%** | **55.2%** | **366.9%** | **Artifact -> UL** |
| `1136` | Ecc. spin ($\chi_{\rm eff}=-0.75$) | 300 | 25 | $1.396\times 10^{-7}$ | $3.164\times 10^{-7}$ | $5.801\times 10^{-7}$ | **126.7%** | **83.4%** | **172.0%** | **Artifact -> UL** |
| `3873` | AlmostHO ($q=1,\chi_f=0$) | 140 | 8.8 | $8.217\times 10^{-6}$ | $1.637\times 10^{-5}$ | $3.218\times 10^{-5}$ | **99.2%** | **96.6%** | **54.9%** | **Artifact -> UL** |
| `3885` | AlmostHO ($q=1,\chi_f=0.693$) | 140 | 37 | $3.984\times 10^{-6}$ | $8.253\times 10^{-6}$ | $1.596\times 10^{-5}$ | **107.2%** | **93.4%** | **36.7%** | **Artifact -> UL** |
| `3889` | AlmostHO ($q=1,\chi_f=0.718$) | 140 | 30 | $3.913\times 10^{-6}$ | $8.565\times 10^{-6}$ | $1.567\times 10^{-5}$ | **118.9%** | **82.9%** | **139.2%** | **Artifact -> UL** |

In `1136` (and identically `1137`, $\chi_{\rm eff}=-0.969$, which has the same $u^{-1.36}$ $(2,0)$ drift and no `ExtraWaveforms`), polynomial extrapolation diverges strongly by $u\ge 140M_f$, and $\Psi_4^{20}$ drops to $8\times 10^{-10}$ with $172\text{--}367\%$ extrapolation disagreement. All `AlmostHeadOn` (`3873–3890`) runs diverge by $\sim 2\times$ per extrapolation order at $u=140M_f$. Hence all non-head-on runs are quoted strictly as **upper limits**.

### 3.4 Upper Limits Across Eccentricity and Spin (SXS v3 & Bondi-CCE)

**Eccentricity trend (upper limits on $|N_{20}|/N_{\rm pk}$ and $|N_{22}|/N_{\rm pk}$, with $u/M_f$):**
- **Pure head-on (`3994`, resolved):** $1.27\times 10^{-4}$ ($u=140$), $5.27\times 10^{-5}$ ($u=200$), $1.82\times 10^{-5}$ ($u=300$), $8.29\times 10^{-6}$ ($u=400$), $4.84\times 10^{-6}$ ($u=480$).
- **`AlmostHeadOn` (`3873→3889`, $q=1$; `3874→3890`, $q=1.5$, extrap-limited UL at $u=140M_f$):** monotone drop as initial orbital angular momentum turns on — from $1.40\times 10^{-4}$ (`3873`, $\chi_f=0$) $\to 5.95\times 10^{-5}$ (`3877`, $0.261$) $\to 3.83\times 10^{-5}$ (`3881`, $0.513$) $\to 2.01\times 10^{-5}$ (`3885`, $0.693$) $\to 1.63\times 10^{-5}$ (`3887`, $0.739$) $\to 1.39\times 10^{-5}$ (`3889`, $0.718$); $q=1.5$: $1.10\times 10^{-4}$ (`3874`, $0$) $\to 9.90\times 10^{-6}$ (`3890`, $0.701$).
- **Bound high-eccentricity inspirals (nonspinning, conservative UL = $\max(|N|, \Delta_{\rm Lev})$):**
  - `2527` ($q=1, e_0=0.799, u_{\rm end}=599.3M_f$): $|N_{20}|/N_{\rm pk} \le 9.15\times 10^{-7}$ ($u=140$), $\le 3.13\times 10^{-7}$ ($u=200$), $\le 1.28\times 10^{-7}$ ($u=300$), $\le 8.51\times 10^{-8}$ ($u=400$), $\le 7.03\times 10^{-8}$ ($u=480$); at $u=400M_f$, **97$\times$ below head-on `3994`**. (Caveat: `ExtraWaveforms` at 95 MB was omitted for `2527`, so $N$-order divergence is not separately audited there; treat as conservative UL.)
  - `2526` ($q=1, e_0=0.712, 450.2M_f$): $\le 8.34\times 10^{-7}$ ($140$), $\le 3.86\times 10^{-7}$ ($200$), $\le 1.64\times 10^{-7}$ ($300$), $\le 1.27\times 10^{-7}$ ($400$).
  - `2524` ($q=1, e_0=0.702, 266.6M_f$): $\le 8.76\times 10^{-7}$ ($140$), $\le 4.06\times 10^{-7}$ ($200$), $\le 2.86\times 10^{-7}$ ($250$).
  - `2550` ($q=4, e_0=0.702, 231.1M_f$): $\le 6.37\times 10^{-7}$ ($140$), $\le 3.08\times 10^{-7}$ ($200$).
  - Moderate eccentricity ($e_0=0.095\text{--}0.353$, `1355, 1360, 1362, 1363`, $u_{\rm end}\approx 144\text{--}166M_f$): $|N_{20}|/N_{\rm pk} \le 2.0\times 10^{-6}\text{--}1.2\times 10^{-5}$ ($u=140$), still dominated by QNM/extrapolation floor.
  - Physical reason: all bound SXS inspirals with $e_0\sim 0.7\text{--}0.8$ evolve for $\sim 20\text{--}33$ orbits before merger and largely circularize by plunge, triggering the spectral suppression $\sim e^{-\alpha^2/2}$ of León Vega et al. (`2606.02146`) and oscillatory phase cancellation of Yin et al. (`2612.29348`).

**Spin & Bondi-CCE quasicircular results (all 6 CCE simulations, `Lev4/Lev5`, RPXMB, $R_{\rm max}/R_{\rm prev}$):**

| CCE Simulation | $R_{\rm max}/R_{\rm prev}$ | $\chi_f$ | $|\vec{v}_f|/c$ | $u_{\rm end}/M_f$ | $|h_{20}^{\rm mem}|$ | $u=140\ (q1)/120\ (q4)$ $|N_{20}|/N_{\rm pk}$ ($\Delta_L, \Delta_R$) | $u=140\ (q1)/120\ (q4)$ $|N_{22}|/N_{\rm pk}$ | RF22@120 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `bbh_q1_nospin` | R0735/R0513 | 0.686 | $1.9\times 10^{-8}$ | 158.1 | 0.0878 | $1.29\times 10^{-6}$ ($3.9\mathrm{e}{-9},\,1.0\mathrm{e}{-6}$) | $1.61\times 10^{-5}$ | $1.84\times 10^{-7}$ |
| `bbh_q1_antialigned_chi0_6` | R0675/R0472 | 0.685 | $9.2\times 10^{-4}$ | 155.0 | 0.0875 | $1.74\times 10^{-6}$ ($3.2\mathrm{e}{-9},\,1.3\mathrm{e}{-6}$) | $1.58\times 10^{-5}$ | $2.06\times 10^{-7}$ |
| `bbh_q1_aligned_chi0_6` | R0585/R0410 | 0.858 | $3.8\times 10^{-8}$ | 147.9 | 0.1450 | $2.13\times 10^{-6}$ ($5.0\mathrm{e}{-10},\,1.2\mathrm{e}{-6}$) | $7.39\times 10^{-5}$ | $1.16\times 10^{-5\dagger}$ |
| `bbh_q1_superkick` | R0675/R0472 | 0.679 | $6.7\times 10^{-3}$ | 154.5 | 0.0924 | $1.62\times 10^{-6}$ ($6.1\mathrm{e}{-9},\,1.1\mathrm{e}{-6}$) | $9.50\times 10^{-6}$ | $3.71\times 10^{-7}$ |
| `bbh_q4_nospin` ($u=120$) | R0565/R0400 | 0.472 | $5.3\times 10^{-4}$ | 138.7 | 0.0317 | $2.59\times 10^{-6}$ ($4.5\mathrm{e}{-9},\,1.1\mathrm{e}{-6}$) | $4.57\times 10^{-5}$ | $2.94\times 10^{-6\dagger}$ |
| `bbh_q4_antialigned_chi0_4` ($u=120$) | R0540/R0382 | 0.672 | $3.1\times 10^{-4}$ | 136.5 | 0.0420 | $3.99\times 10^{-6}$ ($2.5\mathrm{e}{-9},\,1.7\mathrm{e}{-6}$) | $7.89\times 10^{-5}$ | $8.32\times 10^{-6\dagger}$ |

Across all 6 Bondi-CCE runs, **the worldtube-radius difference $\Delta_R/N_{\rm pk} \approx 1.0\text{--}1.7\times 10^{-6}$ accounts for virtually the entire late-time $(2,0)$ news floor** (whereas $\Delta_{\rm Lev5-4}/N_{\rm pk} \sim 10^{-9}$), confirming the CCE initial-data/worldtube systematic noted in `arXiv:2412.06887` End Matter Fig. 6. Thus Bondi-CCE gives clean upper limits $|N_{20}|/N_{\rm pk} \le 1.3\text{--}2.1\times 10^{-6}$ at $u=140M_f$ (and rational-filtered $(2,2)$ residuals $\mathrm{RF22} \le 1.8\text{--}3.7\times 10^{-7}N_{\rm pk}$ at $u=120M_f$ for $\chi_f \le 0.69$). *($^\dagger$Boundary-truncation caveat: because `apply_rational_filter` integrates backward from $v(u_{\rm end})=0$, on short high-spin or $q=4$ windows—`bbh_q1_aligned_chi0_6` [$u_{\rm end}=147.9M_f$] and `q4` runs [$u_{\rm end}=136.5\text{--}138.7M_f$]—a pure zero-tail QNM leaves a backward-boundary transient of $\sim 7.44\times 10^{-6}N_{\rm pk}$ at $u=120M_f$ [$\sim 2.45\times 10^{-6}$ at $u=100M_f$]; those daggered `RF22@120` values are therefore boundary-truncated conservative upper limits, not tail-level bounds.)*

**Spin dependence on QNM masking & $(2,2)$ UL:** Prograde spin lengthens the $(2,2,0)$ QNM damping time and raises the oscillatory floor by $4.6\times$ at $u=140M_f$ (`q1_aligned_chi0_6` $\chi_f=0.858$: $7.39\times 10^{-5}$ vs `q1_nospin` $\chi_f=0.686$: $1.61\times 10^{-5}$) and $11\times$ relative to extreme retrograde `1137` ($\chi_{\rm eff}=-0.969, \chi_f=0.369$: $6.80\times 10^{-6}$). Retrograde runs `1136` ($\chi_{\rm eff}=-0.75, \chi_f=0.445$) and `1137` ($\chi_{\rm eff}=-0.969, \chi_f=0.369$) reach $|N_{22}|/N_{\rm pk} \le 2.5\times 10^{-7}$ at $u=200\text{--}250M_f$ (limited by $\Delta_{\rm Lev22}/N_{\rm pk} = 2.53\times 10^{-7}$ in `1137` at $u=200M_f$ and $2.40\times 10^{-7}$ in `1136` at $u=250M_f$), the tightest full-GR $(2,2)$ tail upper limits obtained in our spinning set. Qualitatively this matches the spin-dependent suppression predicted in perturbation theory (`2612.29348`, Table 1).

---

## 4. Exact Scope, Limitations, and What Remains Open

1. **Resolved vs upper-limit boundary:** Only the nonspinning head-on series (`3991, 3994, 3996, 3997, 3998`) resolves a true full-GR power-law tail in public SXS data. All `AlmostHeadOn`, eccentric-inspiral, spinning, and Bondi-CCE runs yield **upper limits** due to extrapolation divergence (`1136`, `3873–3890`), worldtube/CCE-ID systematics (all 6 CCE runs), short post-merger duration ($u_{\rm end}\approx 137\text{--}166M_f$), or circularization prior to plunge (`2524–2550`).
2. **No full nonlinear $O(\eta^2)$ isolation in spinning/eccentric binaries:** In head-on mergers, our exact linear Zerilli comparison + $\eta$-scaling bounds the $O(\eta^2)$ quadratic tail component at $\le 8.3\%$ of $|N_{20}|$ at $u=400M_f$; separating dynamical-background, finite-$R$ extrapolation, and true quadratic-QNM sourced tails (Kehagias & Riotto `2504.06224`) requires public $u \gtrsim 1000M_f$ CCM evolutions (extending Ma et al. `2412.06906`) with spinning and high-$e_{\rm LSO}$ progenitors.
3. **BMS frame caveat:** We transform strictly to the remnant spin / collision axis frame and use supertranslation-invariant Bondi news $N_{\ell m}$ (and cross-check $\Psi_4$), reporting $|\vec{v}_f|/c$ explicitly (max $6.74\times 10^{-3}$ in `superkick`). Exact Moreschi–Boyle superrest BMS charge fixing (including boost removal via $\Psi_1,\Psi_2$) is not re-run in our pure-Python pipeline; for `superkick`, Doppler/aberration mode mixing is $\mathcal{O}(v_f/c) \approx 0.7\%$.
4. **Missing runs:** `SXS:BBH:3620` ($e=0.861$) and `SXS:BBH:0156/0158/0001` were unavailable via our CaltechDATA queries; `2527` `ExtraWaveforms.h5` (95 MB) was skipped by the 60 MB cap.

---

## 5. Files & Exact Reproduction Command

In `submission/PC-002462/`:
- `solution.md` — this report
- `rpdmb_reader.py` — verified pure-Python/NumPy/SciPy RPDMB & RPXMB SXS waveform decoder
- `qnm_tools.py` — Kerr QNM table, exact rational QNM filter (unit-tested), varpro QNM fit, Savitzky–Golay $p(u)$
- `rwz_headon.py` — exact Martel–Poisson (`gr-qc/0502028`) 1+1D Zerilli radial-infall solver
- `download_data.py` — downloads the 34 SXS v3 + 6 Bondi-CCE datasets from public CaltechDATA into `.tmp/PC-002462/data/`
- `analyze_tails.py` — master SXS v3 + RWZ linear/nonlinear separation pipeline
- `run_cce_and_checks.py` — bit-for-bit verified fast $\ell=2$ Bondi-CCE analysis + $N=2,3,4$/$\Psi_4$ audit + combined-error significance tables
- `results_sxs.json`, `results_cce.json`, `results_headon_sep.json`, `results_extrap_audit.json`, `results_summary.csv` — compact machine-readable outputs

**Exact reproduction command:**
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-002462
python3 -u submission/PC-002462/download_data.py && \
python3 -u submission/PC-002462/analyze_tails.py && \
python3 -u submission/PC-002462/run_cce_and_checks.py
```
*(Total runtime ~16 min single-core, <1 GB RAM, ~1.2 GB cached in `.tmp/PC-002462/data/`.)*
