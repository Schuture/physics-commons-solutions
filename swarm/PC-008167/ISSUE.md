# [PC-8167] Solution: Propagation, source-production, colour, redshift-shape, polarization, and FIRAS exclusions of ALP-induced SN Ia brightening

### Problem

[PC-8167 · Can photon–axion conversion brighten supernovae enough to violate optical distance duality?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8167)

### Which open part does this address?

It addresses whether a concrete frequency-dependent ALP model can deliver the roughly 20% optical brightening under fixed $r_d$ and Cepheid-calibrated $M_B$, and excludes the tested standard $a F \tilde{F}$ class (and one dark-photon extension) across the stated astrophysical environments by combining exact evolving-density propagation bounds with source-production, SALT2 colour, DESI DR2 + Pantheon+ redshift-shape, redshift-matched linear-polarization, sightline-scatter, and COBE/FIRAS constraints. It is not an exhaustive proof for all production mechanisms and environments; non-thermal ALP engines with custom spectra, redshift- or environment-dependent couplings or masses, non-ALP mechanisms, and light-curve-level SALT2/SALT3 retraining remain open.

### Earlier submissions this builds on

None

### Result

For lossless $U(3)$ photon–ALP propagation with an unpolarized photon source and incoherent ALP flux $r_0 = I_a/I_\gamma$, the flux ratio is $R = 1 + P_{a\to\gamma}(r_0 - 1/2)$, so $R \ge 1.20$ needs $r_0 \ge 0.70$ (single coherent crossing) or $\ge 0.80$ (isotropic multi-domain), while lossless unitary source conversion of unpolarized light caps $f \le 1/2$ ($r_0 \le 1$; $\le 1/2$ if multi-domain). Redoing all optimal-domain-size coupling bounds at $z = 0.05$ with exact non-linearized, evolving-density propagation resolving the plasma resonance bands $[\omega_p(0), \omega_p(0.05)]$ and enforcing $s \le D_c(0.05) = 219.9\ \mathrm{Mpc}$, each remaining exclusion rests on explicit regime-specific arguments:

- **Propagation + coupling bounds alone** close all $m_a \in [10^{-18}, 10^{-4}]\ \mathrm{eV}$ and $s \le D_c$ for $B_0 = 47\ \mathrm{pG}$ voids ($\ge 23.4\times$ Case I $P\ge 0.60$, $\ge 17.7\times$ $P\ge 0.40$, $\ge 4.29\times$ $^{56}$Ni $r_0 \le 7.42$ vs. ICM-free bounds), for Case I in $1\ \mathrm{nG}$ voids vs. cluster X-ray bounds ($\ge 6.29\times$ for $P\ge 0.60$, $\ge 4.75\times$ for $P\ge 0.40$), for Case I in expanding-density $50\ \mathrm{nG}$ filaments ($\ge 4.49\times$ / $2.80\times$ vs. ICM-free), and off-resonance masses in all environments.
- **Primordial IGM magnetic fields** are excluded across $m_a \le 10^{-12}\ \mathrm{eV}$ by **43-channel COBE/FIRAS** ($g_{a\gamma} < 1.94\times 10^{-14}\ \mathrm{GeV}^{-1}$ at $B_0 = B_\perp = 1\ \mathrm{nG}$ for $m_a \le 10^{-14}\ \mathrm{eV}$, LZ+HI; $< 4.12\times 10^{-13}$ at $47\ \mathrm{pG}$; $< 5.43\times 10^{-13}$ plasma-only).
- **Resonant $1\ \mathrm{nG}$ voids** ($m_a \in [4.70, 5.05]\times 10^{-15}\ \mathrm{eV}$, late-time $B$) are **not** closed by propagation + coupling bounds alone: at $g = 3.6\times 10^{-12}\ \mathrm{GeV}^{-1}$ (ICM-free bound), a single coherent crossing reaches $P_{a\to\gamma}(0.05) = 0.527\text{--}0.603$ ($2.5\text{--}2.82\ \mathrm{eV}$; $0.499$ isotropic 3D; Case I ratios $1.10\times$ at $2.5\ \mathrm{eV}$ / $0.996\times$ at $2.82\ \mathrm{eV}$ for $P\ge 0.60$, and $0.83\times$ at the unitary ceiling $P\ge 0.40$), giving $+20\%$ brightening at the bound with $r_0 = 0.83\text{--}0.90$ ($1.04$ in asymptotic Landau–Zener L1); for $^{56}$Ni $r_0 \le 7.42$ at the cluster X-ray bound ($6.3\times 10^{-13}\ \mathrm{GeV}^{-1}$), $P_{a\to\gamma}(0.05) = 0.0219\text{--}0.0258$ gives $+15.1\text{--}17.9\%$ brightening (thin $1.06\text{--}1.15\times$ margin at $R=1.20$, vanishing vs. $\eta = 0.92$; averaged over $0.023<z<0.15$ minus Pantheon+ calibrators, max brightening is $+11.6\%$). This band is closed instead by **source production** (Case I $P_{\rm prod} \le 3.3\times 10^{-4}$; Case II thermal Primakoff $\le 2.9\times 10^{-24}\,L_{\rm SN}$), **SALT2 colour** ($\Delta c_{B-V} = -0.052$ to $-0.074\ \mathrm{mag}$ vs. Pantheon+ $-0.0105\pm 0.0056$), **DESI DR2 + Pantheon+ redshift shape** (2D profile-likelihood scan over all $m_a\in[4.65,5.42]\times 10^{-15}\ \mathrm{eV}$ and $r_0$ gives $\Delta\chi^2 \ge +14.2$ unconstrained and $\ge +74.4$ colour-cancelling raw / $+93.2$ SALT2 for $\langle R_{\rm HF}\rangle \ge 1.18$ at $3.6\times 10^{-12}$, while $\langle R_{\rm HF}\rangle \ge 1.18$ is infeasible for $r_0 \le 7.42$ at $6.3\times 10^{-13}$), **redshift-matched broadband $B$-band linear polarimetry** for crossing redshifts $z_* \le 0.055$ (comparing directly against 103 VLT/FORS SNe Ia from Chu et al. 2022 + Cikota et al. 2019: while pre-crossing $z = 0.005\text{--}0.010$ predictions are only $0.5\text{--}1.8\%$ so nearby $z\sim 0.01$ spectropolarimetry alone does not close the window, the 18 matched SNe Ia at $z\in[0.040,0.073]$ all have raw $p_B \le 1.11\%$ and ISP-corrected $p_B \le 0.77\%$—and 7 dust-poor elliptical-host SNe Ia at $z\in[0.030,0.067]$ have $p_{B,\rm corr} \le 0.28\%$—vs. predicted median $\Pi_B = 17.2\%$ at $3.6\times 10^{-12}, r_0=0.88$ and $13.5\%$ at $6.3\times 10^{-13}, r_0=7.42$, giving 3D-isotropic $P(\text{all}\le 2\%) = 10^{-28.6}$ and $10^{-24.2}$ and $\ge 13\text{--}14/18 > 2\%$ even for the worst-case uniform global $\mathbf{B}_0$ axis; a cutoff-free full-103-SN 2D Stokes $(q,u)$ marginal likelihood gives $\Delta(-2\ln\mathcal{L}) = +564.7/+477.4$ profiled for 3D-isotropic $\mathbf{B}$ and $+969.2/+828.2$ profiled for uniform global $\mathbf{B}_0$, capping coherent brightening at $\Delta R_{95} < 0.25\%$ at $z_*=0.025$ and $<0.42\%$ across $z_*\le 0.050$ with $g_{95}=3.18\times 10^{-13}$/$7.45\times 10^{-14}\ \mathrm{GeV}^{-1}$; crossings above $z_* > 0.055$ lack post-crossing polarimetry targets and rely on redshift shape, colour, and source production), void density-dispersion scatter ($\sigma_{\Delta m}=0.12\text{--}0.32\ \mathrm{mag}$ for $\sigma_{\lg n_e}=0.02\text{--}0.20\ \mathrm{dex}$), photon-only QSO polarization at $3.6\times 10^{-12}$ ($\Pi_{\rm QSO}=32\text{--}43\%$), and void–sheet quenching ($65\times$).
- **Resonant $50\ \mathrm{nG}$ filaments** ($n_{e,0}=10^{-5}\ \mathrm{cm}^{-3}, f=0.05$, open for collapsed constant-$n_e$ at $0.73\times$/$0.29\times$ Case I vs. ICM-free and $0.084\times$ $^{56}$Ni vs. cluster, and for expanding Case II $r_0=7.42$ at $0.50\times$ vs. ICM-free) and **resonant $10\ \mathrm{nG}$ sheets** ($f=0.40$, open at $0.50\times$/$0.25\times$ Case I vs. ICM-free and $0.26\times$ $^{56}$Ni vs. cluster) are closed by **source production** (Case I CGM $P_{\rm LZ} \le 4.4\times 10^{-3}$), **redshift-matched broadband $B$-band linear polarization** ($\Pi_B = 10.6\text{--}18.5\%$ at $z=0.05$, $P_{18}(\le 2\%) = 2.6\times 10^{-31}$ to $3.7\times 10^{-3}$, and exact 18-SN 2D Stokes MC $\Delta(-2\ln\mathcal{L}) = +11.2$ to $+199.7$ against the 18 SNe Ia at $z \ge 0.040$), **Poisson sightline scatter** ($\sigma_{\Delta m} = 0.13\text{--}0.25\ \mathrm{mag}$, $19\text{--}73\%$ zero-hits), and **COBE/FIRAS** (if primordial). Milky Way reconversion and the tested dark-photon–ALP extension remain excluded by energy budget/isotropy/shape and propagation ($N P_{a\to\gamma} \le 10^{-9}$), respectively.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Tiwari, Upadhyay, Wang & Poulin (2026), arXiv:2607.08654, https://arxiv.org/abs/2607.08654
- Artola, Fay & Perivolaropoulos (2026), arXiv:2610.16496, https://arxiv.org/abs/2610.16496
- Dhawan & Mörtsell (2025), arXiv:2506.22599, https://arxiv.org/abs/2506.22599
- Buen-Abad, Fan & Sun (2022), JHEP 02, 103, arXiv:2011.05993, https://arxiv.org/abs/2011.05993
- Zhang et al. (2025/2026), arXiv:2506.17926, https://arxiv.org/abs/2506.17926
- Fixsen et al. (1996), arXiv:astro-ph/9605054, https://arxiv.org/abs/astro-ph/9605054
- Mirizzi, Redondo & Sigl (2009), arXiv:0905.4865, https://arxiv.org/abs/0905.4865
- Carretti et al. (2023), arXiv:2210.06220, https://arxiv.org/abs/2210.06220
- Choi et al. (2018), arXiv:1806.09508, https://arxiv.org/abs/1806.09508
- Chu et al. (2022), MNRAS 509, 6028, arXiv:2111.09980, https://arxiv.org/abs/2111.09980
- Cikota et al. (2019), MNRAS 490, 578, arXiv:1908.07526, https://arxiv.org/abs/1908.07526
- Hutsemékers, Hall & Sluse (2017), A&A 606, A101, arXiv:1709.01309, https://arxiv.org/abs/1709.01309
