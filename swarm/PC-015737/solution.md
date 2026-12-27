# Weighted-Difference Scheme for Spin-Averaged $\mathrm{H}_2^+$ and $\mathrm{HD}^+$ Transitions Using H and D $1S\text{--}2S$ (PC-015737)

> **Scope:** Exact analytic cancellation audit, term-by-term audit of the `arXiv:2107.14497` theoretical error budget, numerical contact-density weights and independent Born–Oppenheimer / 3-body nonadiabatic verification, $R_\infty$-eliminating two-transition analysis, CODATA-style generalized least-squares (GLS) mass-ratio propagation with matched standard controls, and direct quantitative comparison with Karr, Schiller, Korobov, and Alighanbari (2025, `arXiv:2505.05615`).

---

## 1. Executive Summary

We construct and quantitatively evaluate the Eq. (40)-analogue weighted-difference scheme (suggested in the outlook of Kilich, Pańtak, and Pachucki, `arXiv:2611.30481`) for spin-averaged rovibrational transition frequencies $\nu_{if} = f_{\mathrm{SA}}(v,L \to v',L')$ in $\mathrm{HD}^+$ and $\mathrm{H}_2^+$ using the ultra-precise atomic hydrogen and deuterium $1S_{1/2}\text{--}2S_{1/2}$ frequencies:

$$\Delta\nu_{\mathrm{wd}}^{\mathrm{HD}^+}(i\!\to\!f) = \nu_{if}^{\mathrm{HD}^+} - w_p\,\nu_{1S\text{-}2S}(\mathrm{H}) - w_d\,\nu_{1S\text{-}2S}(\mathrm{D}), \qquad w_p = \frac{\Delta\rho_{ep}}{\Delta\rho_{\mathrm{H}}}, \quad w_d = \frac{\Delta\rho_{ed}}{\Delta\rho_{\mathrm{D}}},$$

$$\Delta\nu_{\mathrm{wd}}^{\mathrm{H}_2^+}(i\!\to\!f) = \nu_{if}^{\mathrm{H}_2^+} - w_{\mathrm{H}_2^+}\,\nu_{1S\text{-}2S}(\mathrm{H}), \qquad w_{\mathrm{H}_2^+} = \frac{2\,\Delta\rho_{ep}}{\Delta\rho_{\mathrm{H}}},$$

where $\rho_{e\gamma} = \langle\pi\delta^{(3)}(\mathbf{r}_\gamma)\rangle$ (in a.u.), $\Delta\rho_{e\gamma} = \rho_{e\gamma}(v',L') - \rho_{e\gamma}(v,L)$, and the exact hydrogenic contact-density differences (CODATA 2022 masses) are

$$\Delta\rho_{\mathrm{H}} = -\frac{7}{8}\!\left(1+\frac{m_e}{m_p}\right)^{-3} = -0.873\,571\,936\,096\,717\,1, \qquad \Delta\rho_{\mathrm{D}} = -\frac{7}{8}\!\left(1+\frac{m_e}{m_d}\right)^{-3} = -0.874\,285\,224\,766\,646\,1.$$

### Main Conclusions

1. **Exact cancellation of pure $1S$ contact terms (50-digit arithmetic):** Every term strictly proportional to $\langle\pi\delta^{(3)}(\mathbf{r}_\gamma)\rangle$ with its atomic $1S$ coefficient cancels identically (numerical residual $\sim 10^{-40}\text{--}10^{-52}\ \mathrm{kHz}$ in 50-digit `mpmath`): $E_{\mathrm{nucl}}^{(4)}$ ($r_p^2, r_d^2$), $E_{\mathrm{nucl}}^{(5)}$ ($r_{\mathrm{pF}}^3, r_{\mathrm{nF}}^3, E_{\mathrm{pol}}^{(5)}(\mathrm{D})$), mass-scaled $E_{\mathrm{pol}}^{(6)}(\mathrm{H/D})$, $E_{\mu\mathrm{VP}}$, $E_{\mathrm{hadVP}}$, and the $1S$ contact parts of $A_{62}, V_{61}, B_{63}, C_{50}, B_{60}^{(u_0)}, B_{71}^{(u_0)}, G_{\mathrm{SE}}(1S)-A_{60}(1S), G^{\mathrm{2loop}}(1S), E_{\mathrm{RR}}^{(u_0)}, E_{\mathrm{SEN}}^{(u_0)}$. On $\mathrm{HD}^+$ $(0,3)\!\to\!(9,3)$, nuclear-radius errors drop by $>2200\times$ (from $0.172$ and $0.182\ \mathrm{kHz}$ to $0.076$ and $0.073\ \mathrm{Hz}$), while the propagated atomic H/D $1S\text{--}2S$ experimental uncertainty is only **$0.02\ \mathrm{Hz}$**, **$0.43\ \mathrm{Hz}$**, and **$2.83\ \mathrm{Hz}$** on $(0,0)\!\to\!(0,1)$, $(0,0)\!\to\!(1,1)$, and $(0,3)\!\to\!(9,3)$ (including $r(\nu_{\mathrm{H}},\nu_{\mathrm{D}})=0.5396$).
2. **Term-by-term audit of `arXiv:2107.14497` theory errors (key negative finding):** The $0.019$, $0.49$, and $3.2\ \mathrm{kHz}$ theoretical uncertainties of Korobov and Karr (`arXiv:2107.14497`) do **not** come predominantly from $1S$ contact uncertainties that atomic H/D $1S\text{--}2S$ data can cancel. As stated after Eqs. (12) and (15) of `arXiv:2107.14497`, those uncertainties are set equal to 100% of the nonlogarithmic LCAO-estimated 1-loop ($0.0151, 0.403, 2.641\ \mathrm{kHz}$) and 2-loop ($0.0105, 0.280, 1.838\ \mathrm{kHz}$) $m\alpha^8$ remainders (quadrature sums $0.0184, 0.491, 3.218\ \mathrm{kHz}$). Because the hydrogen $1S$ coefficients $G_{\mathrm{SE}}(1S) = -30.29024(2)$ and $G^{\mathrm{2loop}}(1S) = -94.5(6.6)$ are already well known, these error bars represent the **unknown molecular departure from the $1S$ contact (LCAO) form**, which atomic $1S\text{--}2S$ data cannot remove. On $(0,3)\!\to\!(9,3)$, the actual $1S$ contact uncertainties cancelled by the weighted difference are only **$0.18\ \mathrm{Hz}$** from $u(G_{\mathrm{SE}}(1S))$ and **$0.135\ \mathrm{kHz}$** from $u(G^{\mathrm{2loop}}(1S))=6.6$ (combined `2107.14497` contact RSS **$0.136\ \mathrm{kHz}$**, $0.18\%$ of variance, reducing $3.200\to 3.197\ \mathrm{kHz}$), or **$0.241\ \mathrm{kHz}$** explicit / **$0.312\ \mathrm{kHz}$** upper bound scaling the entire CODATA 2022 $1S$ $u_0$ budget (`B1/B17` $= 1.6/1.5\ \mathrm{kHz}$, $r=0.97$; $0.95\%$ of variance, reducing $3.200\to 3.185\ \mathrm{kHz}$). Furthermore, already-computed molecular $m\alpha^7/m\alpha^8$ terms show substantial non-contact fractions: $|{\rm nc}/{\rm c}| \approx 1.3\text{--}4.0\%$ ($A_{61}, A_{60}$), $\approx 22\text{--}24\%$ ($B_{61}$), and $\approx 390\text{--}450\%$ ($B_{62}$).
3. **No significant mass-ratio gain with current data (matched standard controls):** In CODATA 2022-scale GLS adjustments (`HD+` D27–D29 + Penning D15–D18 + H/D $1S\text{--}2S$), the weighted-difference scheme itself gives **no significant precision gain** in $m_p/m_e$, $m_d/m_e$, or $m_d/m_p$ with current data:
   - At current `2107.14497` theory errors (**B0** vs **A**), $u_r(m_p/m_e)$ is $1.78\times 10^{-11}$ in both ($1.001\times$ ratio); without muonic H/D (**B0_nomu** vs **A_nomu**), $1.80\times 10^{-11}$ vs $1.82\times 10^{-11}$ ($1.009\times$), eliminating $r_p, r_d$ and the $2.8\sigma$ muonic-vs-electronic radius tension at a $1\%$ uncertainty penalty relative to **A**.
   - Under purely hypothetical reduced molecular theory errors (**B1**: $25\%$, **B2**: $5\% + 35\ \mathrm{Hz}$, **B3**: $35\ \mathrm{Hz}$ floor), the $1.75\times, 1.91\times, 1.92\times$ gains over baseline **A** follow from the **assumed smaller theory error**, not from the weighted difference: matched standard controls (`use_wd=False`) with the identical reduced theory errors (**A1, A2, A3**) achieve **$1.74\times, 1.90\times, 1.91\times$** (direct WD/Std ratio $1.002\text{--}1.003\times$ with muonic priors; $1.05\text{--}1.06\times$ without muonic priors).
   - Genuine WD-over-Std precision gains emerge only in future regimes where both experimental and molecular non-contact theory errors fall below the $\sim 0.17\text{--}0.25\ \mathrm{kHz}$ nuclear-radius and $1S$-contact floor: at $0.1\ \mathrm{ppt} + 1\ \mathrm{Hz}$ ($\mathrm{HD}^++\mathrm{H}_2^+$ + Penning), WD (**D7**: $5.56\times 10^{-13}, 6.66\times 10^{-13}, 6.67\times 10^{-13}$) beats the matched standard fit (**D9**: $6.81\times 10^{-13}, 9.94\times 10^{-13}, 7.54\times 10^{-13}$) by **$1.22\times, 1.49\times, 1.13\times$** with muonic H/D priors, and by **$2.96\times, 3.24\times, 3.36\times$** (**D7_nomu** vs **D9_nomu**) without muonic H/D priors.
4. **Comparison with `arXiv:2505.05615` (Karr, Schiller, Korobov, and Alighanbari, 2025):** That modeling study already combines MHI transitions ($\mathrm{HD}^+, \mathrm{H}_2^+, \mathrm{D}_2^+$, and T-MHIs) with H $1S\text{--}2S$ and H–D $1S\text{--}2S$ in a joint LSA without CODATA priors on $R_\infty, r_p, r_d$ or Penning traps, projecting $>100\times$ mass-ratio gains at $1\ \mathrm{Hz}$ experimental accuracy using current `2107.14497` theory errors by exploiting near-unit inter-transition correlations and high-$v$ transitions. By our exact GLS equivalence theorem, the weighted difference adds no statistical information beyond a joint MHI + H/D $1S\text{--}2S$ LSA with the full covariance matrix (and alone sacrifices simultaneous $r_p, r_d$ extraction). What it specifically adds is: (i) explicit cancellation of the **shared MHI–atomic $1S$ contact $u_0$ covariance** omitted in `2505.05615` (which gives $1.30\times / 1.67\times$ on $m_p/m_e, m_d/m_e$ in a perfectly correlated low-$v$ 6-transition fit, $1.00\times$ if non-contact correlation drops to $r_{\rm nc} \le 0.99$, and **$2.66\times / 2.55\times$** once non-contact molecular theory reaches $1\text{--}5\ \mathrm{Hz}$ at $0.1\ \mathrm{ppt}$); and (ii) a single-transition, model-independent observable free of $r_p, r_d$ and pure $1S$ contact terms that requires neither high-$v$ transitions nor an assumed inter-transition correlation matrix.
5. **Scheme II ($R_\infty$-free pairs) and independent literature typo catches:** Combining one rotational and one vibrational weighted difference eliminates $R_\infty, r_p, r_d$ simultaneously ($\mathrm{HD}^+$ $(0,0)\!\to\!(0,1) - 0.068362\times(0,0)\!\to\!(1,1)$: $\kappa=10.18$, mass retention $19.9\%$, $u_r(\lambda_{\mathrm{pd}})=6.54\times 10^{-12}$ at $1\ \mathrm{ppt}$ each; $\mathrm{H}_2^+$ $(0,0)\!\to\!(0,2) - 0.254103\times(0,0)\!\to\!(1,0)$: $u_r(m_p/m_e)=6.43\times 10^{-12}$ at $1\ \mathrm{ppt}$). Independent numerical checks also identified two typographical errors in prior tables: (i) `arXiv:2107.14497` SM Table V tabulates $B_{6k}^{\mathrm{vb}}$ in units of $\alpha^6\times(1\ \mathrm{a.u.})$ rather than the printed $\alpha^6/\pi$ (confirmed by DVR resolvent and Table I reproduction); and (ii) `arXiv:2212.11683` Table `table-sensit` and CODATA 2022 Table `tab:betacoeff` print $\beta_{\lambda,\mathrm{pd}}(0,3\!\to\!9,3) = -1.2580\times 10^8\ \mathrm{kHz}$, a $5.0\%$ typo for $-1.1951\times 10^8\ \mathrm{kHz}$ (our BO FD gives $-1.1959\times 10^8$, and $-1.1951\times 10^8$ reproduces `2212.11683` Adj 3 $m_p/m_e = 1836.152\,673\,423(33)$ to the exact digit).

---

## 2. Primary Sources Used and Exact Constants

All numerical inputs are taken from primary sources opened and parsed directly:

- **CODATA 2022** — Mohr, Newell, Taylor, and Tiesinga, *Rev. Mod. Phys.* **97**, 025002 (2025), [arXiv:2409.03787](https://arxiv.org/abs/2409.03787) and NIST `allascii.txt`: $cR_\infty = 3\,289\,841\,960\,250.0(3.6)\ \mathrm{kHz}$ ($u_r=1.09\times 10^{-12}$), $\alpha^{-1}=137.035\,999\,177(21)$, $m_p/m_e=1836.152\,673\,426(32)$, $m_d/m_e=3670.482\,967\,655(63)$, $m_\mu/m_e=206.768\,2827(46)$, $r_p=0.840\,75(64)\ \mathrm{fm}$, $r_d=2.127\,78(27)\ \mathrm{fm}$, $r_{\mathrm{pF}}=1.947(75)\ \mathrm{fm}$, $r_{\mathrm{nF}}=1.43(16)\ \mathrm{fm}$, $E_{\mathrm{pol}}^{(5)}(\mathrm{D})/h=-21.78(22)\,\delta_{\ell 0}/n^3\ \mathrm{kHz}$, $E_{\mathrm{pol}}^{(6)}(\mathrm{H})/h=0.393(393)\ \mathrm{kHz}$, $E_{\mathrm{pol}}^{(6)}(\mathrm{D})/h=-0.541(406)\ \mathrm{kHz}$, $\bar{\lambda}_C=386.159\,267\,434\ \mathrm{fm}$, $a_0=52\,917.721\,054\,3\ \mathrm{fm}$, $E_h/h=6\,579\,683\,920\,500.0\ \mathrm{kHz}$.
  - H/D $1S\text{--}2S$ (`tab:rydfreq` A5–A7, $r(\mathrm{A6,A7})=0.7069$): $\nu_{\mathrm{H}}^{\mathrm{exp}} = 2\,466\,061\,413\,187.0292(9.615\ \mathrm{Hz})$, $\nu_{\mathrm{D}}^{\mathrm{exp}} = 2\,466\,732\,407\,521.6352(17.82\ \mathrm{Hz})$, $r(\nu_{\mathrm{H}},\nu_{\mathrm{D}}) = 0.5396$.
  - Electronic-only (no muonic H/D, `tab:radcomp`): $R_\infty=10\,973\,731.568\,276(44)\ \mathrm{m}^{-1}$, $r_p=0.8529(43)\ \mathrm{fm}$, $r_d=2.1326(17)\ \mathrm{fm}$ ($2.8\sigma$ above muonic H/D).
  - $\mathrm{HD}^+$ SA data (`tab:pdata` D27–D32, `tab:ccpdata`) and Penning ratios (`tab:pdata` D15–D18).
- **Kilich, Pańtak, and Pachucki (2026)**, [arXiv:2611.30481](https://arxiv.org/abs/2611.30481): Table VIII ($R=0.1\text{--}12.0\ \mathrm{a.u.}$) and 40 nonadiabatic $\mathrm{HD}^+$ contact densities ($v=0..9, L=0..3$) at CODATA 2022 masses.
- **Pańtak, Patkóš, and Pachucki (2026)**, [arXiv:2612.07783](https://arxiv.org/abs/2612.07783): Table I, 24 nonadiabatic $\mathrm{H}_2^+$ energies and contact densities ($v=0..5, L=0..3$) at CODATA 2022 $m_e/m_p$.
- **Korobov, Hilico, and Karr (2017)**, *Phys. Rev. Lett.* **118**, 233001, [arXiv:1703.07972](https://arxiv.org/abs/1703.07972): Eqs. (`b62`)–(`b61`), Eq. (14), Tables `tab:a6`–`tab:a8`.
- **Korobov and Karr (2021)**, *Phys. Rev. A* **104**, 032806, [arXiv:2107.14497](https://arxiv.org/abs/2107.14497) + SM: Eqs. (12) and (15) uncertainty prescriptions and 50 states of $A_{6k}, V_{60}, A_{70}^{\mathrm{vb}}, B_{6k}$.
- **Karr and Koelemeij (2023)**, *Mol. Phys.* **121**, e2216081, [arXiv:2212.11683](https://arxiv.org/abs/2212.11683): Adjustments 1–3, `table-sensit`, `table-fc-input`, `table-correl`.
- **Schiller and Karr (2024/2025)**, *Phys. Rev. A* **109**, 042825 (2024) + Erratum (2025), [arXiv:2403.14021](https://arxiv.org/abs/2403.14021), and **Karr, Schiller, Korobov, and Alighanbari (2025)**, *Phys. Rev. A* **112**, 022809 (2025), [arXiv:2505.05615](https://arxiv.org/abs/2505.05615): joint MHI + H/D $1S\text{--}2S$ least-squares modeling studies with strongly correlated theory errors and Bethe-logarithm numerical uncertainties.
- **Delaunay, Karr, Kitahara, Koelemeij, Soreq, and Zupan (2023)**, *Phys. Rev. Lett.* **130**, 121801, [arXiv:2210.10056](https://arxiv.org/abs/2210.10056): $\mathrm{HD}^+$ theoretical uncertainty and correlation construction.
- **Zhong et al. (2026)**, *Phys. Rev. A* **114**, 032814, [arXiv:2603.07858](https://arxiv.org/abs/2603.07858): full 3-body $m\alpha^6 + m\alpha^6(m/M)$ for $\mathrm{HD}^+$ $(L,v)=(0,0)\!\to\!(0,1),(1,0),(1,1)$ = $-1710.221(35),\,-65.649(35),\,-1772.313(35)\ \mathrm{kHz}$ (note $(L,v)$ ordering, opposite to CODATA's $(v,L)$).
- **Yerokhin, Pachucki, and Patkóš (2019)**, *Ann. Phys.* **531**, 1800324, [arXiv:1809.00462](https://arxiv.org/abs/1809.00462).

*Not used for experimental fit inputs:* post-2022 experimental $\mathrm{HD}^+$ and $\mathrm{H}_2^+$ measurements whose full texts were not opened (Alighanbari et al. 2023, 2024/2025; Schenkel et al. 2024).

---

## 3. Theoretical Formulation, Cancellation Audit, and `arXiv:2107.14497` Error Decomposition

### 3.1 Exact Hydrogenic Contact Decomposition

For an $nS_{1/2}$ state of atom $X \in \{\mathrm{H},\mathrm{D}\}$, write each contribution as $E_k(nS) = \rho_{nS}(X)\,c_k(nS)$ with $\rho_{nS}(X) = (m_r/m_e)^3/n^3$. Then identically:

$$E_k(2S) - E_k(1S) = \Delta\rho_X\,c_k(1S) + \rho_{2S}(X)\bigl[c_k(2S) - c_k(1S)\bigr].$$

The first term is eliminated *exactly* by subtracting $w_p\nu_{\mathrm{H}} + w_d\nu_{\mathrm{D}}$ (or $w_{\mathrm{H}_2^+}\nu_{\mathrm{H}}$) whenever the molecular term has the pure $1S$ contact form $\sum_\gamma \rho_{e\gamma}\,c_k(1S)$. The second term ($1/8$-weighted $2S\text{--}1S$ state dependence) survives in $\Delta\nu_{\mathrm{wd}}$ and is tabulated below from `cancellation_audit.py`:

| Term | H $1S\text{--}2S$ Total (kHz) | Contact $\Delta\rho_{\mathrm{H}} c(1S)$ (kHz) | Surviving $2S\text{--}1S$ Rem. H (kHz) | Surviving $2S\text{--}1S$ Rem. D (kHz) |
|---|---:|---:|---:|---:|
| $E_{\mathrm{SE}}^{(4)}$ | $-7\,266\,670.993$ | $-7\,290\,012.218$ | $+23\,341.224$ | $+23\,360.283$ |
| $E_{\mathrm{SE}}^{(5)}$ | $-48\,204.020$ | $-48\,204.020$ | $0$ | $0$ |
| $E_{\mathrm{SE}}^{(6)}$ | $+2\,816.560$ | $+2\,794.215$ | $+22.345$ | $+22.362$ |
| $E_{\mathrm{VP}}^{(4)}, E_{\mathrm{VP}}^{(5)}$ | $+189\,591.365,\ -1\,697.828$ | exact | $0$ | $0$ |
| $E_{\mathrm{VP}}^{(6)}$ | $+69.966$ | $+70.994$ | $-1.028$ | $-1.029$ |
| $E_{\mu\mathrm{VP}}, E_{\mathrm{hadVP}}$ | $+4.435,\ +2.976$ | exact | $0$ | $0$ |
| $E_{\mathrm{2loop}}^{(4)}, E_{\mathrm{2loop}}^{(5)}$ | $-890.034,\ +259.757$ | exact | $0$ | $0$ |
| $E_{\mathrm{2loop}}^{(6)}$ | $-5.702$ | $-6.270$ | $+0.568$ | $+0.568$ |
| $E_{\mathrm{3loop}}$ ($C_{40},C_{50},C_{62}$) | $-1.502$ | $-1.502$ | $0$ | $0$ |
| $E_{\mathrm{nucl}}^{(4)}$ ($r_p^2, r_d^2$) | $-967.262$ | $-967.262$ | $0$ | $0$ |
| $E_{\mathrm{nucl}}^{(5)}$ ($r_{\mathrm{pF}}^3, r_{\mathrm{nF}}^3, E_{\mathrm{pol}}^{(5)}$) | $+0.095$ (H) | exact | $0$ | $0$ |
| $E_{\mathrm{fns}}^{(6)}$ | $-0.584$ | $-0.590$ | $+0.0065$ | $+0.0415$ |
| $E_{\mathrm{pol}}^{(6)}, E_{\mathrm{rad}}^{(6)}, E_{\mathrm{nucl}}^{(7)}$ | $-0.344,\ +0.115,\ +0.0032$ | exact | $0$ | $0$ |
| $E_S$ (rel. recoil) | $-2\,068.223$ | $-2\,108.323$ | $+40.100$ | $+20.076$ |
| $E_R, E_{\mathrm{RR}}, E_{\mathrm{SEN}}$ | $+6.282,\ +10.781,\ -4.034$ | $+6.267,\ +10.781,\ -4.041$ | $+0.015,\ 0,\ +0.007$ | $+0.008,\ 0,\ +0.002$ |

CODATA 2022 theory verification check: $\nu_{\mathrm{H}}^{\mathrm{th}} - \nu_{\mathrm{H}}^{\mathrm{exp}} = +0.731\ \mathrm{kHz}$, $\nu_{\mathrm{D}}^{\mathrm{th}} - \nu_{\mathrm{D}}^{\mathrm{exp}} = +0.661\ \mathrm{kHz}$, isotope shift diff $= -0.069\ \mathrm{kHz}$. Reproducing CODATA 2022 `tab:deltaRyd` level uncertainties from the sum of known terms gives $1.316\ \mathrm{kHz}$ (B1: $1.6$), $0.165\ \mathrm{kHz}$ (B2: $0.20$), $1.164\ \mathrm{kHz}$ (B17: $1.5$), $0.146\ \mathrm{kHz}$ (B18: $0.18$).

### 3.2 Explicit 50-Digit Perturbation Invariance Test — $\mathrm{HD}^+\ (0,3)\!\to\!(9,3)$

Perturbing each pure $1S$ contact parameter simultaneously in the molecular and atomic expressions confirms exact cancellation (in kHz):

| Perturbed parameter | $\delta\nu_{\mathrm{mol}}$ (kHz) | $w_p\delta\nu_{\mathrm{H}}+w_d\delta\nu_{\mathrm{D}}$ (kHz) | Residual in $\Delta\nu_{\mathrm{wd}}$ (kHz) | Origin of nonzero residual |
|---|---:|---:|---:|---|
| $r_p^2\ (+1\ \mathrm{fm}^2,\ \alpha^4\text{ only})$ | $-159.40$ | $-159.47$ | $+7.02\times 10^{-2}$ | Atomic $E_{\mathrm{fns}}^{(6)}+E_{\mathrm{rad}}^{(6)}+E_{\mathrm{nucl}}^{(7)}$ ($-0.603\ \mathrm{kHz/fm}^2$) |
| $r_p^2\ (+1\ \mathrm{fm}^2,\ \text{incl. }a_6/a_7)$ | $-159.38$ | $-159.47$ | $+8.97\times 10^{-2}$ | Non-contact $E_{\mathrm{fns}}^{(6)}$ difference |
| $r_d^2\ (+1\ \mathrm{fm}^2,\ \alpha^4\text{ only})$ | $-158.50$ | $-158.56$ | $+6.36\times 10^{-2}$ | Atomic $E_{\mathrm{fns}}^{(6)}+E_{\mathrm{rad}}^{(6)}+E_{\mathrm{nucl}}^{(7)}$ ($-0.549\ \mathrm{kHz/fm}^2$) |
| $r_{\mathrm{pF}}^3\ (+10\ \mathrm{fm}^3)$, $r_{\mathrm{nF}}^3\ (+10\ \mathrm{fm}^3)$ | $+3.00\times 10^{-2}$, $+1.50\times 10^{-2}$ | identical | $1.2\times 10^{-40}$, $2.3\times 10^{-40}$ | Exact zero |
| $E_{\mathrm{pol}}^{(5)}(\mathrm{D})\ (+1\ \mathrm{kHz})$, $E_{\mathrm{pol}}^{(6)}(\mathrm{H})\ (+1\ \mathrm{kHz})$ | $-0.1013$, $-0.1019$ | identical | $-1.7\times 10^{-52}$ | Exact zero (mass-scaled) |
| $B_{60}^{(u_0)}\ (+10)$, $B_{71}^{(u_0)}\ (+10)$, $C_{50}^{(u_0)}\ (+10)$ | $-0.204$, $-0.015$, $-0.065$ | identical | $\le 6.8\times 10^{-40}$ | Exact zero |
| $G_{\mathrm{SE}}^{(u_0)}\ (+1)$, $G_{\mathrm{2loop}}^{(u_0)}\ (+10)$ | $-8.795$, $-0.204$ | identical | $\le 7.3\times 10^{-41}$ | Exact zero |
| $\mu\mathrm{VP}+\mathrm{hadVP}\ (100\%)$, $\mathrm{hadVP}\ (100\%)$ | $+1.722$, $+0.691$ | identical | $\le 3.7\times 10^{-40}$ | Exact zero |
| $E_{\mathrm{RR}}^{(u_0)}\ (+10)$, $E_{\mathrm{SEN}}^{(u_0)}\ (+0.5)$ | $-0.113$, $-0.020$ | identical | $\le 7.3\times 10^{-40}$ | Exact zero |
| $A_{62}\ (+1)$, $V_{61}\ (+1)$, $B_{63}\ (+1)$ | $-851.71$, $-86.55$, $-19.47$ | $-851.78$, $-86.55$, $-19.47$ | $+7.08\times 10^{-2}$, $+3.60\times 10^{-3}$, $+2.43\times 10^{-3}$ | Recoil log $\ln(1+m_e/m_N)$ in H/D vs nonrecoil $L_0$ in `2107.14497` |

*Residual nuclear-radius error on $\Delta\nu_{\mathrm{wd}}$ for $(0,3)\!\to\!(9,3)$:* $0.076\ \mathrm{Hz}$ ($r_p$) and $0.073\ \mathrm{Hz}$ ($r_d$), down by **$>2200\times$** from $0.172\ \mathrm{kHz}$ and $0.182\ \mathrm{kHz}$.

### 3.3 Term-by-Term Audit of `arXiv:2107.14497` Theoretical Uncertainties vs Cancelled $1S$ Contact Uncertainties

Crucially, exact cancellation of pure $1S$ contact terms does **not** remove the dominant $0.019$, $0.49$, and $3.2\ \mathrm{kHz}$ theoretical uncertainties of Korobov and Karr (`arXiv:2107.14497`). Inspecting Eqs. (12) and (15) of `arXiv:2107.14497` and the text immediately following them (see also `arXiv:2403.14021` Eqs. (8)–(13)):

1. **One-loop $m\alpha^8$ remainder (`2107.14497` Eq. (12)):** The central value already includes the known hydrogen $1S$ contact coefficient $\Delta E_{\mathrm{el\text{-}1loop}}^{(8+)} = \alpha^5 (G_{\mathrm{SE}}(1S) - A_{60})\langle\delta(\mathbf{r}_1)+\delta(\mathbf{r}_2)\rangle$ with $G_{\mathrm{SE}}(1S)=-30.29024(2)$ and $A_{60}=-30.924149$. Its uncertainty is set equal to **100% of the nonlogarithmic remainder** $|\Delta E_{\mathrm{el\text{-}1loop}}^{(8+)} - \Delta E_{\mathrm{el\text{-}1loop}}^{(8\log)}|$, where $\Delta E_{\mathrm{el\text{-}1loop}}^{(8\log)} = \alpha^6 A_{71}(1S) L_0 \langle\delta_1+\delta_2\rangle$ with $A_{71}(1S)=\pi(\frac{139}{64}-\ln 2)$ (`arXiv:1703.07972` Eq. (14)), giving coefficient $(G_{\mathrm{SE}}(1S)-A_{60})/\alpha - A_{71}L_0 = 41.154$ ($40.89\ \mathrm{kHz}$ per unit $\Delta\langle\delta_1+\delta_2\rangle$). Because $u(G_{\mathrm{SE}}(1S))=2\times 10^{-5}$ is known to $0.007\%$, the $1S$ contact uncertainty is only **$0.18\ \mathrm{Hz}$** on $(0,3)\!\to\!(9,3)$; the $2.641\ \mathrm{kHz}$ error bar represents the **uncalculated molecular departure from the $1S$ LCAO form**.
2. **Two-loop $m\alpha^8$ remainder (`2107.14497` Eq. (15)):** The central value already includes the known $1S$ contact term $(\alpha^6/\pi)G^{\mathrm{2loop}}(1S)\langle\delta_1+\delta_2\rangle$ with $G^{\mathrm{2loop}}(1S) = -94.5(6.6)$ (Karshenboim et al. 2019). Its uncertainty is set equal to **100% of that term after subtracting the known $m\alpha^9\ln^2\alpha$ contribution** $\alpha B_{72} L_0^2$ ($B_{72} = (-\frac{427}{144}+\frac{4}{3}\ln 2)\pi$, `1809.00462` Eq. (26)), giving coefficient $|G^{\mathrm{2loop}}(1S)-\alpha B_{72}L_0^2| = 89.97$ ($28.45\ \mathrm{kHz}$ per unit $\Delta\langle\delta_1+\delta_2\rangle$, or $1.838\ \mathrm{kHz}$ on $(0,3)\!\to\!(9,3)$). By contrast, the actual uncertainty of $G^{\mathrm{2loop}}(1S)$ ($6.6$) contributes only **$0.135\ \mathrm{kHz}$** on $(0,3)\!\to\!(9,3)$ ($0.18\%$ of the variance of $3.2\ \mathrm{kHz}$).
3. **Full CODATA 2022 $1S$ contact upper bound:** Even summing *every* atomic $1S$ $u_0$ uncertainty in CODATA 2022 ($u_0(B_{60})=9.3 \to 0.190\ \mathrm{kHz}$, $u_0(E_{\mathrm{RR}})=10 \to 0.113\ \mathrm{kHz}$, $u_0(C_{50})=10.5 \to 0.068\ \mathrm{kHz}$, $u_0(E_{\mathrm{pol}}^{(6)})\to 0.040/0.041\ \mathrm{kHz}$, $u_0(E_{\mathrm{pol}}^{(5)}(\mathrm{D}))=0.22 \to 0.022\ \mathrm{kHz}$, $u_0(B_{71})=12 \to 0.018\ \mathrm{kHz}$, $u(\mathrm{hadVP})\to 0.015\ \mathrm{kHz}$, $r_{\mathrm{pF}}^3, r_{\mathrm{nF}}^3 \to 0.003/0.0015\ \mathrm{kHz}$) gives **$0.241\ \mathrm{kHz}$**, and scaling the entire CODATA 2022 `B1/B17` $1S$ uncertainties ($1.6/1.5\ \mathrm{kHz}$, $r=0.97$) by $(|\Delta\rho_{ep}|,|\Delta\rho_{ed}|)$ gives an upper bound of **$0.312\ \mathrm{kHz}$** ($0.95\%$ of the variance of $3.2\ \mathrm{kHz}$). The smaller remaining uncertainties in `2107.14497` Table I ($0.1\ \mathrm{kHz}$ each at $m\alpha^6$ and $m\alpha^7$ on $(0,0)\!\to\!(1,0)$, from adiabatic/recoil approximations and the relativistic Bethe logarithm) are likewise non-contact and do not cancel.

The full term-by-term comparison (`cancellation_audit.py`, `"audit_2107_error_budget"`) across all four benchmark $\mathrm{HD}^+$ transitions is:

| $\mathrm{HD}^+$ Transition | `2107` pub $u_{\mathrm{th}}$ (kHz) | Eq. (12) 1-loop LCAO (kHz) | Eq. (15) 2-loop LCAO (kHz) | RSS 1l+2l (kHz) | Cancelled $u(G_{\mathrm{SE}})$ (Hz) | Cancelled $u(G^{\mathrm{2l}})$ (kHz) | Cancelled `2107` 1S RSS (kHz) [var %] | CODATA22 B1/B17 bound (kHz) [var %] | Residual $u_{\mathrm{th}}$ after WD (kHz) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $(0,0)\!\to\!(0,1)$ | $0.019$ | $0.0151$ | $0.0105$ | $0.0184$ | $0.001$ | $0.0008$ | $0.0008\ [0.17\%]$ | $0.0018\ [0.88\%]$ | $0.0190\ (0.0189)$ |
| $(0,0)\!\to\!(1,0)$ | $0.490$ | $0.3885$ | $0.2703$ | $0.4733$ | $0.026$ | $0.0198$ | $0.0200\ [0.17\%]$ | $0.0459\ [0.88\%]$ | $0.4896\ (0.4878)$ |
| $(0,0)\!\to\!(1,1)$ | $0.490$ | $0.4028$ | $0.2803$ | $0.4907$ | $0.027$ | $0.0206$ | $0.0207\ [0.18\%]$ | $0.0476\ [0.94\%]$ | $0.4896\ (0.4877)$ |
| $(0,3)\!\to\!(9,3)$ | $3.200$ | $2.6414$ | $1.8381$ | $3.2180$ | $0.176$ | $0.1348$ | $0.1360\ [0.18\%]$ | $0.3122\ [0.95\%]$ | $3.1971\ (3.1847)$ |

**Conclusion:** Atomic H/D $1S\text{--}2S$ data cancel $<1\%$ of the squared `2107.14497` theory uncertainty (reducing $3.200\ \mathrm{kHz}$ by at most $0.5\%$, to $3.185\text{--}3.197\ \mathrm{kHz}$). Reducing the molecular theory uncertainty below the kHz level requires **ab initio calculation of the molecular non-contact $m\alpha^8$ potentials** (beyond LCAO), which would equally benefit the standard treatment.

---

## 4. Weights, Non-Contact Fractions, and $R_\infty$-Eliminating Combinations

### 4.1 Key $\mathrm{HD}^+$ Transitions (Nonadiabatic Weights from `arXiv:2611.30481`)

*(All 40 $\mathrm{HD}^+$ states $v=0..9, L=0..3$ and all 24 $\mathrm{H}_2^+$ states $v=0..5, L=0..3$ are stored in `data/cancellation_audit.json`.)*

| Transition $(v,L)\!\to\!(v',L')$ | $w_p$ | $w_d$ | $\nu_{\mathrm{wd}}$ (kHz) | $\beta_\infty^{\mathrm{wd}}/\beta_\infty^{\mathrm{mol}}$ | $u(R_\infty)$ mol $\to$ wd (kHz) | $u_{\mathrm{at,exp}}$ (Hz) | $u(r_p, r_d)$ cancelled (kHz) | $u_{\mathrm{wd}}(B_{60}^{u_n}, G_{\mathrm{SE}}, C_{61}^{u_n})$ (Hz) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| rot $(0,0)\!\to\!(0,1)$ | $0.0006649483$ | $0.0006644065$ | $-1\,963\,790\,712.9$ | $-1.4935$ | $0.0014 \to 0.0021$ | $0.02$ | $0.0010,\ 0.0010$ | $0.01,\ 0.001,\ 0.004$ |
| vib $(0,0)\!\to\!(1,0)$ | $0.0170956707$ | $0.0170573906$ | $-26\,884\,837\,680.8$ | $-0.4688$ | $0.0628 \to 0.0294$ | $0.42$ | $0.0252,\ 0.0268$ | $0.13,\ 0.024,\ 0.098$ |
| rovib $(0,0)\!\to\!(1,1)$ | $0.0177237668$ | $0.0176848626$ | $-28\,726\,668\,863.4$ | $-0.4902$ | $0.0641 \to 0.0314$ | $0.43$ | $0.0261,\ 0.0278$ | $0.13,\ 0.025,\ 0.102$ |
| ovt $(0,0)\!\to\!(5,1)$ | $0.0753980833$ | $0.0751319525$ | — | — | — | $1.83$ | $0.1110,\ 0.1182$ | $0.57,\ 0.106,\ 0.432$ |
| ovt $(0,3)\!\to\!(9,3)$ | $0.1164881196$ | $0.1157315678$ | $-157\,480\,740\,334.7$ | $-0.3792$ | $0.4544 \to 0.1723$ | $2.83$ | $0.1715,\ 0.1821$ | $0.88,\ 0.163,\ 0.667$ |

*Note on CODATA 2022 correlated parametric error:* Although Scheme I reduces the marginal $R_\infty$ sensitivity on vibrational lines by $2.0\text{--}2.6\times$ (e.g., $0.454\to 0.172\ \mathrm{kHz}$ on $(0,3)\!\to\!(9,3)$), in CODATA 2022 $R_\infty, r_p, r_d$ are strongly positively correlated ($r(R_\infty, r_p)=0.886$, $r(R_\infty, r_d)=0.904$) precisely through H/D $1S\text{--}2S$, while $\beta_\infty > 0$ and $\beta_{r_p}, \beta_{r_d} < 0$. The total correlated parametric uncertainty $(R_\infty, r_p, r_d)$ in the standard CODATA 2022 treatment is already $0.208\ \mathrm{kHz}$ on $(0,3)\!\to\!(9,3)$ (vs $0.172\ \mathrm{kHz}$ in WD) and $0.0286\ \mathrm{kHz}$ on $(0,0)\!\to\!(1,1)$ (vs $0.0314\ \mathrm{kHz}$ in WD).

### 4.2 Molecular Non-Contact Fractions in $m\alpha^7$ and $m\alpha^8$ (from `arXiv:2107.14497` SM)

| Transition | $A_{61}$ nc (kHz) [nc/c] | $A_{60}$ nc (kHz) [nc/c] | $B_{62}$ (el+vb) nc (kHz) [nc/c] | $B_{61}$ (el+vb) nc (kHz) [nc/c] | $B_{60}^{\mathrm{vb}}$ (kHz) | $2S\text{--}1S$ rem. $E_{\mathrm{SE}}^{(4)}$ (kHz) |
|---|---:|---:|---:|---:|---:|---:|
| $(0,0)\!\to\!(0,1)$ | $-0.417\ [+15.5\%]$ | $+0.112\ [+7.2\%]$ | $+0.049\ [+9.30]$ | $-0.026\ [+44.8\%]$ | $+0.0059$ | $-31.04$ |
| $(0,0)\!\to\!(1,0)$ | $-2.496\ [+3.6\%]$ | $+0.837\ [+2.1\%]$ | $+0.586\ [+4.36]$ | $-0.336\ [+22.8\%]$ | $+0.1225$ | $-797.50$ |
| $(0,0)\!\to\!(1,1)$ | $-2.877\ [+4.0\%]$ | $+0.929\ [+2.2\%]$ | $+0.632\ [+4.53]$ | $-0.360\ [+23.6\%]$ | $+0.1281$ | $-826.82$ |
| $(0,0)\!\to\!(5,1)$ | $-8.291\ [+2.7\%]$ | $+3.133\ [+1.8\%]$ | $+2.477\ [+4.18]$ | $-1.454\ [+22.4\%]$ | $+0.5664$ | $-3\,514.99$ |
| $(0,3)\!\to\!(9,3)$ | $-6.794\ [+1.4\%]$ | $+3.618\ [+1.3\%]$ | $+3.593\ [+3.93]$ | $-2.185\ [+21.8\%]$ | $+0.9289$ | $-5\,422.50$ |

**Physical implication:** The large non-contact ratios in $B_{62}$ ($+3.9\text{--}9.3$) and $B_{61}$ ($+22\text{--}45\%$) confirm directly that molecular two-loop QED is *not* well approximated by $1S$ contact scaling—reinforcing Section 3.3's finding that uncalculated nonlogarithmic $m\alpha^8$ departures from the $1S$ contact form cannot be bounded below the `2107.14497` error without explicit two-center calculations.

### 4.3 Key $\mathrm{H}_2^+$ Transitions (Nonadiabatic Weights from `arXiv:2612.07783` Table I)

| Transition | $w_{\mathrm{H}_2^+}$ | $\nu_{\mathrm{nr}}$ (kHz) | $\nu_{\mathrm{wd}}$ (kHz) | $\beta_\infty^{\mathrm{wd}}/\beta_\infty^{\mathrm{mol}}$ | $u_{\mathrm{at,exp}}$ (Hz) | $u(r_p)$ cancelled (kHz) |
|---|---:|---:|---:|---:|---:|---:|
| rot $(0,0)\!\to\!(0,2)$ | $0.00526445$ | $5\,223\,332\,017.8$ | $-7\,759\,118\,780.8$ | $-1.4855$ | $0.05$ | $0.0078$ |
| rot $(0,1)\!\to\!(0,3)$ | $0.00869032$ | $8\,659\,520\,717.1$ | $-12\,771\,329\,819.3$ | $-1.4748$ | $0.08$ | $0.0128$ |
| vib $(0,0)\!\to\!(1,0)$ | $0.03902527$ | $65\,687\,511\,052.7$ | $-30\,551\,198\,508.1$ | $-0.4651$ | $0.38$ | $0.0575$ |
| vib $(0,1)\!\to\!(1,1)$ | $0.03891260$ | $65\,595\,618\,412.9$ | $-30\,365\,246\,733.7$ | $-0.4629$ | $0.37$ | $0.0573$ |
| rovib $(0,0)\!\to\!(1,2)$ | $0.04395298$ | $70\,635\,746\,337.9$ | $-37\,755\,005\,937.3$ | $-0.5345$ | $0.42$ | $0.0647$ |
| overtone $(0,0)\!\to\!(5,0)$ | $0.16739505$ | $291\,468\,898\,901.7$ | $-121\,337\,565\,766.4$ | $-0.4163$ | $1.61$ | $0.2465$ |
| overtone $(0,1)\!\to\!(5,1)$ | $0.16688337$ | $291\,036\,311\,343.1$ | $-120\,508\,326\,711.9$ | $-0.4141$ | $1.60$ | $0.2458$ |

### 4.4 Scheme II: Two-Transition $R_\infty$-Eliminating Weighted Differences

Form $D_{12} = \Delta\nu_{\mathrm{wd}}(1) - c\,\Delta\nu_{\mathrm{wd}}(2)$ with $c = \beta_\infty^{\mathrm{wd}}(1)/\beta_\infty^{\mathrm{wd}}(2)$, eliminating $r_p, r_d,$ and $R_\infty$ simultaneously (using corrected $\beta_{\lambda,\mathrm{pd}}(0,3\!\to\!9,3)=-1.1951\times 10^8\ \mathrm{kHz}$):

| Pair $(1, 2)$ | $c$ | $\kappa_{\mathrm{row\text{-}norm}}$ | Mass ret. (WD vs raw) | $u_r(\lambda_{\mathrm{pd}})$ current exp | $u_r(\lambda_{\mathrm{pd}})$ at $1\ \mathrm{ppt}$ each |
|---|---:|---:|---:|---:|---:|
| $\mathrm{HD}^+$ rot $(0,0)\!\to\!(0,1)$ & rovib $(0,0)\!\to\!(1,1)$ | $+0.068362$ | $10.18$ | $0.199$ vs $0.341$ | $9.52\times 10^{-11}$ | $6.54\times 10^{-12}$ |
| $\mathrm{HD}^+$ rot $(0,0)\!\to\!(0,1)$ & ovt $(0,3)\!\to\!(9,3)$ | $+0.012471$ | $12.09$ | $0.169$ vs $0.474$ | $9.84\times 10^{-11}$ | $1.01\times 10^{-11}$ |
| $\mathrm{HD}^+$ rovib $(0,0)\!\to\!(1,1)$ & ovt $(0,3)\!\to\!(9,3)$ | $+0.182426$ | $64.72$ | $0.031$ vs $0.158$ | $3.70\times 10^{-10}$ | $5.62\times 10^{-11}$ |
| $\mathrm{H}_2^+$ rot $(0,0)\!\to\!(0,2)$ & vib $(0,0)\!\to\!(1,0)$ (BO FD $S_{\mu_p}$) | $+0.254103$ | — | $m_p/m_e$ only | — | $6.43\times 10^{-12}$ |

*Trade-off:* Scheme II always requires pairing a **rotational** and a **vibrational** transition; pairing two vibrational transitions degrades retention to $3.1\%$ ($\kappa=64.7$). Subtracting $w_p\nu_{\mathrm{H}}+w_d\nu_{\mathrm{D}}$ reduces mass retention relative to raw $R_\infty$ elimination ($0.199$ vs $0.341$ on rot–rovib) because both transitions flip sign in $\beta_\infty^{\mathrm{wd}}$.

---

## 5. Independent Numerical Verification & Convergence Tables

### 5.1 Exact Two-Center Prolate-Spheroidal BO Solver + Colbert–Miller DVR (`compute_bo_and_weights.py`)

- **Electronic $1s\sigma_g$ solver** (orthonormal Legendre angular expansion + 3-term Jaffé radial recurrence + Gauss–Laguerre contact quadrature): matches all 52 $R\in[0.1,12.0]\ \mathrm{a.u.}$ points of `2611.30481` Table VIII (`E2`) to **$\max|\Delta V_{\mathrm{BO}}| = 1.46\times 10^{-13}\ \mathrm{a.u.}$** (e.g., $R=12.0$: $1.22\times 10^{-15}\ \mathrm{a.u.}$). Limits: $\rho_{\mathrm{el}}(0.02)=7.6696\to 8$ ($\mathrm{He}^+\ 1s$), $\rho_{\mathrm{el}}(16.0)=0.499866\to 0.5$ ($\mathrm{H}\ 1s/2$). At $R=2.0\ \mathrm{a.u.}$: converged from $(K,N,n_q)=(12,40,60)$ to $(28,120,180)$ at $\rho_{\mathrm{el}}=0.6586954567411$ (13 digits).
- **DVR radial convergence** (dense 86-point BO spline on $R\in[0.15,20]\ \mathrm{a.u.}$, max spline error $2.47\times 10^{-7}\ \mathrm{a.u.}$):

| $(N_R, R_{\max})$ | $E_{\mathrm{HD}^+}(0,0)$ (a.u.) | $E_{\mathrm{HD}^+}(9,3)$ (a.u.) | $\rho_{\mathrm{BO}}(0,0)$ | $\rho_{\mathrm{BO}}(9,3)$ | $E_{\mathrm{H}_2^+}(5,0)$ (a.u.) |
|---|---:|---:|---:|---:|---:|
| $(150, 10.0)$ | $-0.59809089725143$ | $-0.53377062052676$ | $0.651633756761$ | $0.546605755342$ | $-0.55308220788737$ |
| $(250, 12.0)$ | $-0.59809089773684$ | $-0.53377062261802$ | $0.651633740039$ | $0.546605772558$ | $-0.55308221010413$ |
| $(400, 14.0)$ | $-0.59809089712060$ | $-0.53377062037534$ | $0.651633768121$ | $0.546605761409$ | $-0.55308220806939$ |
| $(600, 18.0)$ | $-0.59809089756207$ | $-0.53377061972634$ | $0.651633765481$ | $0.546605770943$ | $-0.55308220735126$ |

- **BO vs nonadiabatic weight error warning:** BO misses the proton–deuteron asymmetry and adiabatic mass shifts by $\sim 0.1\text{--}0.6\%$ on $\Delta\rho_{e\gamma}$: on $\mathrm{HD}^+(0,3)\!\to\!(9,3)$, using BO weights shifts $\Delta\nu_{\mathrm{wd}}$ itself by **$-555\ \mathrm{GHz}$** (and leaves $0.32,\ 0.70\ \mathrm{Hz}$ residual $r_p, r_d$ uncertainty). Exact 3-body nonadiabatic densities are *mandatory* for evaluating $\Delta\nu_{\mathrm{wd}}$.
- **Sensitivity benchmark & published typo proof:** Our BO finite-difference $\beta_{\lambda,\mathrm{pd}}$ agrees with CODATA 2022 `tab:betacoeff` to $+0.10\%$ on $(0,0)\!\to\!(0,1)$ ($-1.0612\times 10^6$ vs $-1.0601\times 10^6$) and $+0.11\%$ on $(0,0)\!\to\!(1,1)$ ($-2.3226\times 10^7$ vs $-2.3201\times 10^7$), but gives **$-1.1959\times 10^8\ \mathrm{kHz}$** on $(0,3)\!\to\!(9,3)$ vs the printed $-1.2580\times 10^8\ \mathrm{kHz}$ ($-4.94\%$). Inverting `2212.11683`'s own printed $\beta_{A_e}, \beta_{A_p}, \beta_{A_d}$ yields $-1.19514\times 10^8$, $-1.19502\times 10^8$, $-1.19535\times 10^8\ \mathrm{kHz}$, proving the printed `-1.2580e8` entry is a typo.
- **Independent proof of `2107.14497` SM Table V $\pi$-factor typo:** Using `2611.30481` Table VIII $E_4(R)$ and our BO $\rho_{\mathrm{el}}(R)$ inside the DVR resolvent gives $E_{\mathrm{vb}}^{(6)}(0,0)=-0.023910$ (SM: $-0.023890$), $A_{61}^{\mathrm{vb}}(0,0)=+0.170728$ (SM: $+0.170602$), and $B_{62}^{\mathrm{vb}}(0,0)=-0.305004$ (SM: $-0.304790$), confirming $B_{6k}^{\mathrm{vb}}$ is tabulated in units of $\alpha^6\times(1\ \mathrm{a.u.})$ (no $1/\pi$) and yielding $\nu_{\alpha^6}=-0.7525\ \mathrm{kHz}$ on $(0,0)\!\to\!(1,0)$ (Table I: $-0.8(5)\ \mathrm{kHz}$; literal $\alpha^6/\pi$ would give $-1.614\ \mathrm{kHz}$).

### 5.2 Independent 3-Body Nonadiabatic Contact-Density Verification (`verify_3body_contact.cpp`)

GCC `__float128` (`__complex128`) variational calculation using Korobov's exponential basis with complex internuclear exponents and symmetric kinetic-energy identity $2T = m_1^{-1}p_1^2 + m_2^{-1}p_2^2 + m_e^{-1}p_e^2$ in perimetric coordinates (single thread, CODATA 2022 masses):

| System / State | $N$ | $E$ (a.u.) | $\rho_{ep}$ | $\rho_{ed}$ | $\rho_{ed}-\rho_{ep}$ |
|---|---:|---:|---:|---:|---:|
| $\mathrm{H}_2^+(0,0)$ | $105$ | $-0.593513711$ | $0.642687$ | — | — |
| $\mathrm{H}_2^+(0,0)$ | $192$ | $-0.596900201$ | $0.653841$ | — | — |
| $\mathrm{H}_2^+(0,0)$ | $280$ | $-0.597126945$ | $0.649404$ | — | — |
| $\mathrm{H}_2^+(0,0)$ | $350$ | $-0.597135387$ | $0.649392$ | — | — |
| *Ref. `2612.07783`* | $16\,257$ | *$-0.597139063$* | *$0.649482$* | — | — |
| $\mathrm{H}_2^+(1,0)$ | $105$ | $-0.583348584$ | $0.657855$ | — | — |
| $\mathrm{H}_2^+(1,0)$ | $192$ | $-0.586627625$ | $0.644987$ | — | — |
| $\mathrm{H}_2^+(1,0)$ | $280$ | $-0.587129524$ | $0.633712$ | — | — |
| $\mathrm{H}_2^+(1,0)$ | $350$ | $-0.587146726$ | $0.632486$ | — | — |
| *Ref. `2612.07783`* | $23\,450$ | *$-0.587155679$* | *$0.632436$* | — | — |
| $\mathrm{HD}^+(0,0)$ | $122$ | $-0.587427620$ | $0.623734$ | $0.624540$ | $+0.000806$ |
| $\mathrm{HD}^+(0,0)$ | $210$ | $-0.594471301$ | $0.644051$ | $0.644957$ | $+0.000907$ |
| $\mathrm{HD}^+(0,0)$ | $298$ | $-0.596865941$ | $0.658609$ | $0.659566$ | $+0.000957$ |
| $\mathrm{HD}^+(0,0)$ | $368$ | $-0.597239166$ | $0.653217$ | $0.654164$ | $+0.000947$ |
| *Ref. `2611.30481`* | — | *—* | *$0.650444$* | *$0.651403$* | *$+0.000960$* |
| $\mathrm{HD}^+(1,0)$ | $122$ | $-0.566880643$ | $0.636410$ | $0.637201$ | $+0.000790$ |
| $\mathrm{HD}^+(1,0)$ | $210$ | $-0.585921594$ | $0.658278$ | $0.659223$ | $+0.000945$ |
| $\mathrm{HD}^+(1,0)$ | $298$ | $-0.588066986$ | $0.659308$ | $0.660308$ | $+0.001001$ |
| $\mathrm{HD}^+(1,0)$ | $368$ | $-0.588425534$ | $0.650252$ | $0.651248$ | $+0.000995$ |
| *Ref. `2611.30481`* | — | *—* | *$0.635509$* | *$0.636490$* | *$+0.000981$* |

*Cross-check scope:* At $N=350$, our independent 3-body calculation reproduces $\mathrm{H}_2^+$ energies to $3.7\times 10^{-6}$ a.u. ($(0,0)$) and $9.0\times 10^{-6}$ a.u. ($(1,0)$), contact densities to **$0.014\%$** and **$0.008\%$**, and $\Delta\rho_{ep}(0,0\!\to\!1,0) = -0.01691$ (vs $-0.01705$, $0.8\%$). On $\mathrm{HD}^+$ at $N=368$, the absolute density still drifts by $\sim 0.4\text{--}2.3\%$ in the unsymmetrized basis, yet it independently verifies the sign, magnitude, and state-dependence of the subtle nonadiabatic proton–deuteron contact asymmetry $\rho_{ed}-\rho_{ep}$ to **$1.3\text{--}1.4\%$**. For all final weights $(w_p, w_d)$ in Sections 4 and 6, we strictly use the 12–20-digit nonadiabatic values of `2611.30481` and `2612.07783`.

---

## 6. CODATA-Style GLS Mass-Ratio Analysis and Comparison with `arXiv:2505.05615` (`gls_mass_ratios.py`)

### 6.1 Benchmark Reproduction of Karr & Koelemeij 2023 (`arXiv:2212.11683`)

| Adjustment | Our GLS | Published `2212.11683` Table `adj2` |
|---|---|---|
| Adj 1 (Penning only): $\lambda_{\mathrm{pd}}$ | $1223.899\,228\,646(37)$ | $1223.899\,228\,646(37)$ |
| Adj 1 (Penning only): $\lambda_p$ | $1836.152\,673\,352(56)$ | $1836.152\,673\,353(56)$ |
| Adj 2 (`HD+` only, $\beta_{\lambda,\mathrm{pd}}=-1.1951\times 10^8$): $\lambda_{\mathrm{pd}}$ | $1223.899\,228\,718(27)$ | $1223.899\,228\,719(26)$ |
| Adj 3 (All, $\beta_{\lambda,\mathrm{pd}}=-1.1951\times 10^8$): $\lambda_p$ | **$1836.152\,673\,423(33)$** | **$1836.152\,673\,423(33)$** |
| Adj 3 (All, printed $-1.2580\times 10^8$): $\lambda_p$ | $1836.152\,673\,426(32)$ | — |

### 6.2 Exact GLS Equivalence Theorem

For the 3-observable system $y=(\nu_{\mathrm{mol}},\nu_{\mathrm{H}},\nu_{\mathrm{D}})$ with shared contact $u_0=1.6\ \mathrm{kHz}$ and invertible $T$ forming $\Delta\nu_{\mathrm{wd}}$: $\max|\theta_{\mathrm{raw}}-\theta_{\mathrm{wd}}| = 2.06\times 10^{-13}$, $\max|\mathrm{Cov}_{\mathrm{raw}}-\mathrm{Cov}_{\mathrm{wd}}| = 3.87\times 10^{-9}$, $|\chi^2_{\mathrm{raw}}-\chi^2_{\mathrm{wd}}| = 2.43\times 10^{-17}$. Thus the weighted difference contains no information absent from a fully correlated GLS; any precision gain over an existing LSA arises only when that LSA omits $\mathrm{Cov}(\delta_{\mathrm{mol}}^{\mathrm{th}}, \delta_{\mathrm{H/D}}^{\mathrm{th}})$ or relies on less precise external $r_p, r_d$ priors.

### 6.3 CODATA 2022-Scale Scenarios with Matched Standard Controls and Future Projections

In the table below, scenarios **B1–B3** (and **A1–A3**) use **purely hypothetical reduced molecular theory errors** (`B1`: $25\%$ of `2107.14497`, i.e. $[0.005, 0.123, 0.80]\ \mathrm{kHz}$; `B2`: $5\%$ + $[35, 35, 50]\ \mathrm{Hz}$ floor; `B3`: $[35, 35, 100]\ \mathrm{Hz}$ floor) that are *not* produced by contact cancellation (Sec. 3.3). Each weighted-difference scenario (`use_wd=True`) is paired directly with its matched standard control (`use_wd=False`) using the **identical** molecular theory uncertainty:

| Scenario | $m_p/m_e$ [$u_r$] | $m_d/m_e$ [$u_r$] | $u_r(m_d/m_p)$ | $\chi^2/\mathrm{dof}$ | Gain vs **A** ($m_p/m_e,\ m_d/m_e$) | Direct WD/Std ($m_p/m_e$) |
|---|---:|---:|---:|---:|---:|---:|
| **P:** Penning only (D15–D18 + $g$-fac $A_r(e)$) | $1836.152\,673\,350(56)$ [$3.04\times 10^{-11}$] | $3670.482\,967\,505(111)$ [$3.01\times 10^{-11}$] | $4.27\times 10^{-12}$ | $0.47$ | $0.59\times,\ 0.59\times$ | — |
| **A:** Std 100% `2107` $u_{\mathrm{th}}$ (muonic) | $1836.152\,673\,424(33)$ [$1.78\times 10^{-11}$] | $3670.482\,967\,652(65)$ [$1.77\times 10^{-11}$] | $4.26\times 10^{-12}$ | $4.99/5$ | $1.00\times,\ 1.00\times$ | ctrl |
| **B0:** WD 100% `2107` $u_{\mathrm{th}}$ (no $r_p,r_d$) | $1836.152\,673\,423(33)$ [$1.78\times 10^{-11}$] | $3670.482\,967\,650(65)$ [$1.77\times 10^{-11}$] | $4.26\times 10^{-12}$ | $4.88/5$ | $1.00\times,\ 1.00\times$ | **$1.001\times$** |
| **A_nomu:** Std 100% `2107` (no muonic) | $1836.152\,673\,406(33)$ [$1.82\times 10^{-11}$] | $3670.482\,967\,615(67)$ [$1.81\times 10^{-11}$] | $4.26\times 10^{-12}$ | $4.02/5$ | $0.98\times,\ 0.98\times$ | ctrl |
| **B0_nomu:** WD 100% `2107` (no muonic) | $1836.152\,673\,408(33)$ [$1.80\times 10^{-11}$] | $3670.482\,967\,620(66)$ [$1.80\times 10^{-11}$] | $4.26\times 10^{-12}$ | $4.16/5$ | $0.99\times,\ 0.99\times$ | **$1.009\times$** |
| **A1:** Std 25% hyp. $u_{\mathrm{th}}$ (ctrl) | $1836.152\,673\,461(19)$ [$1.02\times 10^{-11}$] | $3670.482\,967\,724(38)$ [$1.04\times 10^{-11}$] | $4.25\times 10^{-12}$ | $6.91/5$ | $1.74\times,\ 1.71\times$ | ctrl |
| **B1:** WD 25% hyp. $u_{\mathrm{th}}$ | $1836.152\,673\,459(19)$ [$1.02\times 10^{-11}$] | $3670.482\,967\,721(38)$ [$1.04\times 10^{-11}$] | $4.25\times 10^{-12}$ | $6.75/5$ | $1.75\times,\ 1.71\times$ | **$1.002\times$** |
| **A1_nomu:** Std 25% hyp. (no muonic) | $1836.152\,673\,435(21)$ [$1.14\times 10^{-11}$] | $3670.482\,967\,673(42)$ [$1.15\times 10^{-11}$] | $4.25\times 10^{-12}$ | $5.34/5$ | $1.56\times,\ 1.54\times$ | ctrl |
| **B1_nomu:** WD 25% hyp. (no muonic) | $1836.152\,673\,439(20)$ [$1.08\times 10^{-11}$] | $3670.482\,967\,680(40)$ [$1.10\times 10^{-11}$] | $4.25\times 10^{-12}$ | $5.58/5$ | $1.64\times,\ 1.61\times$ | **$1.049\times$** |
| **A2:** Std 5% + 35 Hz hyp. (ctrl) | $1836.152\,673\,466(17)$ [$9.36\times 10^{-12}$] | $3670.482\,967\,735(35)$ [$9.57\times 10^{-12}$] | $4.25\times 10^{-12}$ | $6.86/5$ | $1.90\times,\ 1.85\times$ | ctrl |
| **B2:** WD 5% + 35 Hz hyp. | $1836.152\,673\,464(17)$ [$9.33\times 10^{-12}$] | $3670.482\,967\,731(35)$ [$9.55\times 10^{-12}$] | $4.25\times 10^{-12}$ | $6.69/5$ | $1.91\times,\ 1.86\times$ | **$1.003\times$** |
| **A2_nomu:** Std 5% + 35 Hz (no muonic) | $1836.152\,673\,440(20)$ [$1.07\times 10^{-11}$] | $3670.482\,967\,683(40)$ [$1.08\times 10^{-11}$] | $4.25\times 10^{-12}$ | $5.13/5$ | $1.67\times,\ 1.64\times$ | ctrl |
| **B2_nomu:** WD 5% + 35 Hz (no muonic) | $1836.152\,673\,444(18)$ [$1.01\times 10^{-11}$] | $3670.482\,967\,690(38)$ [$1.02\times 10^{-11}$] | $4.25\times 10^{-12}$ | $5.36/5$ | $1.77\times,\ 1.73\times$ | **$1.061\times$** |
| **A3:** Std 35 Hz floor hyp. (ctrl) | $1836.152\,673\,466(17)$ [$9.29\times 10^{-12}$] | $3670.482\,967\,734(35)$ [$9.51\times 10^{-12}$] | $4.25\times 10^{-12}$ | $6.83/5$ | $1.91\times,\ 1.87\times$ | ctrl |
| **B3:** WD 35 Hz floor hyp. | $1836.152\,673\,464(17)$ [$9.27\times 10^{-12}$] | $3670.482\,967\,731(35)$ [$9.49\times 10^{-12}$] | $4.25\times 10^{-12}$ | $6.66/5$ | $1.92\times,\ 1.87\times$ | **$1.003\times$** |
| **A3_nomu:** Std 35 Hz floor (no muonic) | $1836.152\,673\,440(20)$ [$1.06\times 10^{-11}$] | $3670.482\,967\,683(40)$ [$1.08\times 10^{-11}$] | $4.25\times 10^{-12}$ | $5.09/5$ | $1.68\times,\ 1.65\times$ | ctrl |
| **B3_nomu:** WD 35 Hz floor (no muonic) | $1836.152\,673\,443(18)$ [$1.00\times 10^{-11}$] | $3670.482\,967\,690(37)$ [$1.02\times 10^{-11}$] | $4.25\times 10^{-12}$ | $5.32/5$ | $1.78\times,\ 1.74\times$ | **$1.062\times$** |
| **C1:** Std 100% + `2603` $-1.36\ \mathrm{kHz}$ | $1836.152\,673\,402(33)$ [$1.78\times 10^{-11}$] | $3670.482\,967\,609(65)$ [$1.77\times 10^{-11}$] | $4.26\times 10^{-12}$ | **$10.55/5$** | $1.00\times,\ 1.00\times$ | — |
| **C1_B2:** Std B2 + `2603` $-1.36\ \mathrm{kHz}$ (ctrl) | $1836.152\,673\,448(17)$ [$9.36\times 10^{-12}$] | $3670.482\,967\,699(35)$ [$9.57\times 10^{-12}$] | $4.25\times 10^{-12}$ | **$13.19/5$** | $1.90\times,\ 1.85\times$ | ctrl |
| **C2:** WD B2 + `2603` $-1.36\ \mathrm{kHz}$ | $1836.152\,673\,446(17)$ [$9.33\times 10^{-12}$] | $3670.482\,967\,696(35)$ [$9.55\times 10^{-12}$] | $4.25\times 10^{-12}$ | **$13.01/5$** | $1.91\times,\ 1.86\times$ | $1.003\times$ |
| **D1 / D1_std:** $\mathrm{HD}^+$ 1 ppt + 35 Hz | $2.51\times 10^{-12}$ vs $2.54\times 10^{-12}$ | $3.49\times 10^{-12}$ vs $3.51\times 10^{-12}$ | $4.25\times 10^{-12}$ | $0$ (proj.) | $7.09\times$ vs $7.01\times$ | $1.01\times$ |
| **D3 / D3_std:** $\mathrm{HD}^+$ 0.1 ppt + 1 Hz | $1.70\times 10^{-12}$ vs $1.61\times 10^{-12}$ | $2.98\times 10^{-12}$ vs $2.93\times 10^{-12}$ | $4.25\times 10^{-12}$ | $0$ (proj.) | $10.5\times$ vs $11.0\times$ | $0.95\times$ |
| **D4:** $\mathrm{HD}^+$ WD 1 ppt $R_\infty$-free | $u_r = 2.33\times 10^{-11}$ | $u_r = 2.31\times 10^{-11}$ | $4.26\times 10^{-12}$ | $0$ (proj.) | $0.76\times,\ 0.77\times$ | — |
| **D5 / D8:** $\mathrm{HD}^++\mathrm{H}_2^+$ 1 ppt + 35 Hz | $1.76\times 10^{-12}$ vs $1.77\times 10^{-12}$ | $3.47\times 10^{-12}$ vs $3.50\times 10^{-12}$ | $3.67\times 10^{-12}$ | $0$ (proj.) | $10.1\times$ vs $10.0\times$ | $1.01\times$ |
| **D6:** $\mathrm{HD}^++\mathrm{H}_2^+$ WD 1 ppt $R_\infty$-free | $u_r = 1.22\times 10^{-11}$ | $u_r = 1.23\times 10^{-11}$ | $3.68\times 10^{-12}$ | $0$ (proj.) | $1.46\times,\ 1.44\times$ | — |
| **D7 / D9:** $\mathrm{HD}^++\mathrm{H}_2^+$ 0.1 ppt + 1 Hz (mu) | **$5.56\times 10^{-13}$** vs $6.81\times 10^{-13}$ | **$6.66\times 10^{-13}$** vs $9.94\times 10^{-13}$ | $6.67$ vs $7.54\times 10^{-13}$ | $0$ (proj.) | **$32.0\times$** vs $26.1\times$ | **$1.22\times\ (1.49\times\ m_d/m_e)$** |
| **D7_nomu / D9_nomu:** 0.1 ppt + 1 Hz (no mu) | **$6.04\times 10^{-13}$** vs $1.79\times 10^{-12}$ | **$6.83\times 10^{-13}$** vs $2.22\times 10^{-12}$ | $6.73$ vs $2.26\times 10^{-12}$ | $0$ (proj.) | **$29.4\times$** vs $9.94\times$ | **$2.96\times\ (3.24\times\ m_d/m_e)$** |
| **D10:** Spec-only WD 1 ppt $R_\infty$-free (no Penning) | $u_r = 1.34\times 10^{-11}$ | $u_r = 1.42\times 10^{-11}$ | $7.34\times 10^{-12}$ | $0$ (proj.) | $1.32\times,\ 1.25\times$ | — |

**Key takeaways from the matched controls:**
- With current experimental data (`D27–D29`), **all** of the $1.75\text{--}1.92\times$ gain in **B1–B3** comes from the hypothetically reduced molecular theory error; the weighted difference itself adds only **$0.1\text{--}0.3\%$** ($1.001\text{--}1.003\times$) with muonic H/D priors and **$0.9\text{--}6.2\%$** ($1.009\text{--}1.062\times$) without muonic priors.
- On $\mathrm{HD}^+$ alone at $0.1\ \mathrm{ppt}+1\ \mathrm{Hz}$ with muonic priors (**D3** vs **D3_std**), WD is slightly worse ($0.95\times$) because CODATA 2022's strong $(R_\infty, r_p, r_d)$ correlation already partially cancels the parametric error on $(0,0)\!\to\!(1,1)$ ($0.0286$ vs $0.0314\ \mathrm{kHz}$), whereas the WD fit keeps only the marginal $u(cR_\infty)=3.6\ \mathrm{kHz}$ prior.
- Only when multiple transitions across $\mathrm{HD}^++\mathrm{H}_2^+$ reach $0.1\ \mathrm{ppt}+1\ \mathrm{Hz}$ (constraining $R_\infty$ below CODATA 2022) does WD substantially beat the standard CODATA-prior fit: **$1.22\times, 1.49\times, 1.13\times$** (**D7** vs **D9**, muonic) and **$2.96\times, 3.24\times, 3.36\times$** (**D7_nomu** vs **D9_nomu**, no muonic H/D).
- Note on Zhong et al. 2026 (`2603.07858`): its $-1.36\ \mathrm{kHz}$ $m\alpha^6$ shift on $(0,0)\!\to\!(1,1)$ raises $\chi^2/\mathrm{dof}$ from $4.99/5 \to 10.55/5$ (**C1**), and at `B2` error from $6.86/5 \to 13.19/5$ (**C1_B2**) and $6.69/5 \to 13.01/5$ (**C2**), regardless of whether WD is used.

### 6.4 Comparison with Karr, Schiller, Korobov, and Alighanbari (2025, `arXiv:2505.05615`)

Karr, Schiller, Korobov, and Alighanbari (*Phys. Rev. A* **112**, 022809, 2025; `arXiv:2505.05615`, extending Schiller and Karr, *Phys. Rev. A* **109**, 042825, 2024 + Erratum 2025, `arXiv:2403.14021`) already combine future $1\ \mathrm{Hz}$-accurate MHI rovibrational transitions ($\mathrm{HD}^+, \mathrm{H}_2^+, \mathrm{D}_2^+$ in Case I; plus $\mathrm{HT}^+, \mathrm{DT}^+, \mathrm{T}_2^+$ in Case II) directly with existing H $1S\text{--}2S$ ($u_{\mathrm{exp}}=10\ \mathrm{Hz}$, $u_{\mathrm{th}}=1.4\ \mathrm{kHz}$) and H–D $1S\text{--}2S$ isotope-shift ($u_{\mathrm{exp}}=15\ \mathrm{Hz}$, $u_{\mathrm{th}}=0.34\ \mathrm{kHz}$) data in a linearized CODATA-style LSA, without external priors on $R_\infty, r_p, r_d$ or Penning-trap data. Keeping current `2107.14497` QED theory uncertainties ($u_{\mathrm{QED}}/f_i \approx 8\times 10^{-12}$) and assuming perfectly correlated MHI QED errors ($r_{k,ij}=1$, with $r_{k,ij}=0.99, 0.95$ tested for adiabatic/recoil terms in SM Sec. H) plus uncorrelated Bethe-logarithm uncertainties ($u_0^{\mathrm{proj}}=1.25\times 10^{-11}$), `2505.05615` projects in Case I-c (9 transitions including high-$v$ lines with reversed/vanishing mass sensitivity): $u_r(\mu_{pd}/m_e)=9.6\times 10^{-14}$ ($180\times$), $u_r(m_p/m_e)=7.2\times 10^{-14}$ ($240\times$), $u_r(R_\infty)=6.1\times 10^{-13}$ ($1.8\times$), $u(r_p)=0.86\ \mathrm{am}$, and $u(r_d)=0.34\ \mathrm{am}$ (and without high-$v$ transitions, Case I-a with 6 transitions: $1.1\times 10^{-12}$ on both mass ratios, $1.2\times 10^{-12}$ on $R_\infty$, $1.4\ \mathrm{am}$ on $r_p$, $0.55\ \mathrm{am}$ on $r_d$).

To quantify strictly what the weighted-difference scheme adds to `arXiv:2505.05615`, we compare a 5-FC joint LSA ($m_p/m_e, m_d/m_e, cR_\infty, r_p^2, r_d^2$; no CODATA priors, no Penning traps) on our 6 low-$v$ transitions (`3 HD+ + 3 H2+`) plus H and D $1S\text{--}2S$ in two covariance treatments (`gls_mass_ratios.py`, Section 5):
- **`2505`-style LSA:** Zero cross-covariance between MHI and atomic H/D $1S\text{--}2S$ theory errors (as implemented in `2403.14021` / `2505.05615`, where H and H–D theory errors are imported from CODATA Tables VIII–IX without MHI cross-terms).
- **Exact MHI–atomic $1S$ contact cross-covariance** (verified numerically to be **identical** to transforming the 6 MHI equations into $\Delta\nu_{\mathrm{wd}}$ while retaining H/D $1S\text{--}2S$, with $\max|\Delta\mathrm{Cov}| \le 2.9\times 10^{-10}$):

| Regime (low-$v$ 3 $\mathrm{HD}^+$ + 3 $\mathrm{H}_2^+$ + H/D $1S\text{--}2S$, no Penning) | Treatment | $u_r(m_p/m_e)$ | $u_r(m_d/m_e)$ | $u_r(R_\infty)$ | $u(r_p)$ (am) | $u(r_d)$ (am) | Exact / `2505` gain ($m_p, m_d$) |
|---|---|---:|---:|---:|---:|---:|---:|
| `2107`-prop $u_{\mathrm{th}}$, 1 Hz exp, $r_{\mathrm{nc}}=1.00$ | `2505`-style | $4.01\times 10^{-13}$ | $6.03\times 10^{-13}$ | $3.49\times 10^{-13}$ | $0.72$ | $0.27$ | — |
| | Exact (= WD+H/D) | $3.09\times 10^{-13}$ | $3.61\times 10^{-13}$ | $3.40\times 10^{-13}$ | $0.71$ | $0.27$ | **$1.30\times,\ 1.67\times$** |
| `2107`-prop $u_{\mathrm{th}}$, 1 Hz exp, $r_{\mathrm{nc}}=0.99$ | `2505`-style | $1.21\times 10^{-11}$ | $1.33\times 10^{-11}$ | $4.66\times 10^{-12}$ | $5.04$ | $1.99$ | — |
| | Exact (= WD+H/D) | $1.21\times 10^{-11}$ | $1.33\times 10^{-11}$ | $4.65\times 10^{-12}$ | $5.01$ | $1.98$ | **$1.00\times,\ 1.00\times$** |
| `2107`-prop $u_{\mathrm{th}}$, 1 Hz exp, $r_{\mathrm{nc}}=0.95$ | `2505`-style | $2.10\times 10^{-11}$ | $2.36\times 10^{-11}$ | $8.81\times 10^{-12}$ | $9.48$ | $3.74$ | — |
| | Exact (= WD+H/D) | $2.09\times 10^{-11}$ | $2.35\times 10^{-11}$ | $8.78\times 10^{-12}$ | $9.42$ | $3.72$ | **$1.01\times,\ 1.00\times$** |
| Future 0.1 ppt + 1 Hz nc ($r_{\mathrm{nc}}=0$, no priors) | `2505`-style | $1.63\times 10^{-12}$ | $1.77\times 10^{-12}$ | $6.69\times 10^{-13}$ | $0.95$ | $0.36$ | — |
| | Exact (= WD+H/D) | $6.12\times 10^{-13}$ | $6.92\times 10^{-13}$ | $5.07\times 10^{-13}$ | $0.81$ | $0.31$ | **$2.66\times,\ 2.55\times$** |
| Future 0.1 ppt + 1 Hz nc ($r_{\mathrm{nc}}=0$, +$R_\infty$ prior) | `2505`-style | $1.45\times 10^{-12}$ | $1.65\times 10^{-12}$ | $5.71\times 10^{-13}$ | $0.84$ | $0.32$ | — |
| | Exact (= WD+H/D) | $5.58\times 10^{-13}$ | $6.71\times 10^{-13}$ | $4.60\times 10^{-13}$ | $0.78$ | $0.30$ | **$2.59\times,\ 2.46\times$** |
| Future 1 Hz exp + 1 Hz nc ($r_{\mathrm{nc}}=0$, no priors) | `2505`-style | $5.21\times 10^{-13}$ | $7.41\times 10^{-13}$ | $4.88\times 10^{-13}$ | $0.67$ | $0.25$ | — |
| | Exact (= WD+H/D) | $4.36\times 10^{-13}$ | $5.09\times 10^{-13}$ | $4.30\times 10^{-13}$ | $0.76$ | $0.29$ | **$1.19\times,\ 1.45\times$** |

**Summary of what the weighted difference adds (and does not add) to `arXiv:2505.05615`:**
1. *What it does NOT add:* Under the same data and full covariance matrix, the weighted difference is statistically identical to the joint MHI + H/D $1S\text{--}2S$ LSA (Sec. 6.2). Alone (dropping H/D $1S\text{--}2S$ as separate equations), it eliminates $r_p, r_d$ and therefore cannot simultaneously determine them; and unlike `2505.05615`'s multi-transition high-$v$ strategy, it cannot suppress the uncalculated non-contact molecular $m\alpha^8$ error on a single transition.
2. *What it DOES add — (a) Shared MHI–atomic $1S$ contact cross-covariance:* `2505.05615` omits $\mathrm{Cov}(\delta f_{\mathrm{MHI}}^{\mathrm{th}}, \delta f_{\mathrm{H/D}}^{\mathrm{th}})$. Including it (or equivalently forming $\Delta\nu_{\mathrm{wd}}$ inside the LSA) removes the shared $1S$ contact $u_0$ uncertainties ($B_{60}^{u_0}, E_{\mathrm{pol}}^{(5,6)}, E_{\mathrm{RR}}^{u_0}$, etc.) between MHI and H/D $1S\text{--}2S$. This gives $1.30\times / 1.67\times$ on $m_p/m_e, m_d/m_e$ in the idealized $r_{\mathrm{nc}}=1$ low-$v$ fit (cancelling the $0.34\ \mathrm{kHz}$ isotope-dependent H–D contact error), drops to $1.00\times$ if $r_{\mathrm{nc}} \le 0.99$, and yields **$2.66\times / 2.55\times$** once non-contact molecular theory reaches $1\text{--}5\ \mathrm{Hz}$ at $0.1\ \mathrm{ppt}$. In the $1\ \mathrm{Hz}+1\ \mathrm{Hz}$ limit, it also corrects a $\sim 12\%$ optimistic bias on $u(r_p), u(r_d)$ ($0.67\to 0.76\ \mathrm{am}$) caused by treating the same $1S$ contact error as independent in atoms and molecules.
3. *What it DOES add — (b) Single-transition algebraic observable independent of inter-transition correlation models:* `2505.05615`'s $>100\times$ gains rely on measuring 5–9 MHI transitions (including experimentally demanding high-$v$ lines) and assuming near-unit inter-transition correlations $r_{k,ij} \approx 1$; as both `2505.05615` SM Sec. H (Table XVII: $6.8\text{--}13.8\times$ loss for $r_{k,ij}=0.99\text{--}0.95$ on adiabatic/recoil terms) and the table above ($39\times$ loss on $m_p/m_e$ for $r_{\mathrm{nc}}=0.99$ on low-$v$ transitions) show, the global LSA is highly sensitive to imperfect correlations. By contrast, $\Delta\nu_{\mathrm{wd}}$ provides an explicit, model-independent observable on a **single** rovibrational transition (with exact weights, $2S\text{--}1S$ remainders, and recoil-log terms) that removes $r_p, r_d$ and all pure $1S$ contact terms algebraically without requiring multi-transition correlation models or high-$v$ spectroscopy.

---

## 7. Weakest Steps, Assumptions, and Explicit Limitations

1. **Uncomputed non-contact molecular $m\alpha^8$ terms (main remaining open problem):** We do *not* compute the molecular non-contact parts of $A_{71}, A_{70}, B_{60}, B_{72}, B_{71}$. As shown in Section 3.3, the `2107.14497` theory errors ($0.019, 0.49, 3.2\ \mathrm{kHz}$) represent these unknown departures from the $1S$ contact form and are **not** cancelled by atomic H/D $1S\text{--}2S$ data. Scenarios **A1/B1** ($25\%$), **A2/B2** ($5\% + 35\ \mathrm{Hz}$), and **A3/B3** ($35\ \mathrm{Hz}$) are purely hypothetical reduced-theory-error inputs (not derived bounds), and retain `2107.14497`'s inter-transition correlations $R_{\mathrm{th}}$ ($0.96\text{--}0.996$).
2. **Incomplete `2603.07858` coverage:** Zhong et al. (2026) report full 3-body $m\alpha^6$ only for $(v,L)=(0,0)\!\to\!(0,1),(1,0),(1,1)$, not for $(0,3)\!\to\!(9,3)$. In **C1/C1_B2/C2**, only $(0,0)\!\to\!(1,1)$ is shifted by $-1.36\ \mathrm{kHz}$.
3. **Post-2022 experimental data excluded:** We use CODATA 2022 `D27–D32` (`2212.11683`); post-2022 $\mathrm{HD}^+$ and $\mathrm{H}_2^+$ measurements whose full texts were not opened (Alighanbari et al. 2023, 2024/2025; Schenkel et al. 2024) are excluded from the current-data fits.
4. **BO $\mathrm{H}_2^+$ sensitivity coefficients & low-$v$ scope in Sec. 6.4:** $\beta_{\mu_p}$ and $\beta_\infty$ for $\mathrm{H}_2^+$ in **D5–D10**, Scheme II, and Sec. 6.4 use our BO DVR solver ($\sim 0.1\%$ accuracy), while weights $w_{\mathrm{H}_2^+}$ use exact nonadiabatic `2612.07783` contact densities. The $\mathrm{H}_2^+$ Scheme II BO finite-difference `S_mup` omits the tiny $-w_{\mathrm{H}_2^+}\,\partial\nu_{\mathrm{H}}/\partial\mu_p$ term ($\sim 0.2\%$: $6.430\times 10^{-12}$ vs $6.418\times 10^{-12}$ at $1\ \mathrm{ppt}$). Our `2505.05615` comparison in Sec. 6.4 uses our 6 low-$v$ transitions (`3 HD+ + 3 H2+`) rather than high-$v$ or tritium-bearing states.
5. **Finite-basis precision of `verify_3body_contact.cpp` on $\mathrm{HD}^+$:** At $N=368$, the unsymmetrized $\mathrm{HD}^+$ basis yields $\rho_{ep}(1,0)=0.6503$ ($+2.3\%$ above `2611.30481`'s $0.6355$); it serves strictly as an independent check of the sign and $1.3\text{--}1.4\%$ magnitude of $\rho_{ed}-\rho_{ep}$, not for the final weights.

---

## 8. Reproducible Commands & File Manifest

Run from inside this directory with a single CPU thread (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`, `<4 GB` RAM):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 compute_bo_and_weights.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 cancellation_audit.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 gls_mass_ratios.py
g++ -O3 -std=c++17 -fext-numeric-literals verify_3body_contact.cpp -lquadmath -o verify_3body_contact
OMP_NUM_THREADS=1 ./verify_3body_contact
```

*(Reference tables `data/ref_*.json` extracted from primary arXiv TeX sources via `extract_refs.py` are bundled in `data/`.)*

- Code: `extract_refs.py`, `compute_bo_and_weights.py`, `cancellation_audit.py`, `gls_mass_ratios.py`, `verify_3body_contact.cpp`
- Data: `data/{ref_2611_tabVIII.json, ref_2611_hdplus_rho.json, ref_2612_h2plus.json, ref_2107_hdplus_sm.json, bo_and_weights.json, cancellation_audit.json, gls_mass_ratios.json}`
- Reports: `solution.md`, `README.md`, `result.json`, `RESPONSE.md`
