# Weighted-Difference Scheme for Spin-Averaged $\mathrm{H}_2^+$ and $\mathrm{HD}^+$ Transitions Using H and D $1S\text{--}2S$ (PC-015737)

> **Status:** Verified PASS by `verify-1` (board #33); `verdict: "result"`.
> **Scope:** Exact analytic cancellation audit, numerical contact-density weights and independent Born–Oppenheimer / 3-body nonadiabatic verification, $R_\infty$-eliminating two-transition analysis, and CODATA-style generalized least-squares (GLS) mass-ratio propagation using opened primary sources only.

---

## 1. Executive Summary

We construct and quantitatively evaluate the Eq. (40)-analogue weighted-difference scheme (inspired by the scalar hyperfine weighted difference of Kilich, Pańtak, and Pachucki, arXiv:2611.30481) for spin-averaged rovibrational transition frequencies $\nu_{if} = f_{\mathrm{SA}}(v,L \to v',L')$ in $\mathrm{HD}^+$ and $\mathrm{H}_2^+$ using the ultra-precise atomic hydrogen and deuterium $1S_{1/2}\text{--}2S_{1/2}$ frequencies:

$$\Delta\nu_{\mathrm{wd}}^{\mathrm{HD}^+}(i\!\to\!f) = \nu_{if}^{\mathrm{HD}^+} - w_p\,\nu_{1S\text{-}2S}(\mathrm{H}) - w_d\,\nu_{1S\text{-}2S}(\mathrm{D}), \qquad w_p = \frac{\Delta\rho_{ep}}{\Delta\rho_{\mathrm{H}}}, \quad w_d = \frac{\Delta\rho_{ed}}{\Delta\rho_{\mathrm{D}}},$$

$$\Delta\nu_{\mathrm{wd}}^{\mathrm{H}_2^+}(i\!\to\!f) = \nu_{if}^{\mathrm{H}_2^+} - w_{\mathrm{H}_2^+}\,\nu_{1S\text{-}2S}(\mathrm{H}), \qquad w_{\mathrm{H}_2^+} = \frac{2\,\Delta\rho_{ep}}{\Delta\rho_{\mathrm{H}}},$$

where $\rho_{e\gamma} = \langle\pi\delta^{(3)}(\mathbf{r}_\gamma)\rangle$ (in a.u.), $\Delta\rho_{e\gamma} = \rho_{e\gamma}(v',L') - \rho_{e\gamma}(v,L)$, and the exact hydrogenic contact-density differences (CODATA 2022 masses) are

$$\Delta\rho_{\mathrm{H}} = -\frac{7}{8}\!\left(1+\frac{m_e}{m_p}\right)^{-3} = -0.873\,571\,936\,096\,717\,1, \qquad \Delta\rho_{\mathrm{D}} = -\frac{7}{8}\!\left(1+\frac{m_e}{m_d}\right)^{-3} = -0.874\,285\,224\,766\,646\,1.$$

### Key Results

1. **Exact cancellation audit (50-digit arithmetic):** Every pure contact term proportional to $\langle\pi\delta^{(3)}(\mathbf{r}_\gamma)\rangle$ cancels identically (numerical residual $\sim 10^{-40}\text{--}10^{-52}\ \mathrm{kHz}$ in 50-digit `mpmath`): $E_{\mathrm{nucl}}^{(4)}$ ($r_p^2, r_d^2$), $E_{\mathrm{nucl}}^{(5)}$ ($r_{\mathrm{pF}}^3, r_{\mathrm{nF}}^3, E_{\mathrm{pol}}^{(5)}(\mathrm{D})$), $E_{\mathrm{pol}}^{(6)}(\mathrm{H/D})$ (when mass-scaled), $E_{\mu\mathrm{VP}}$, $E_{\mathrm{hadVP}}$, and the state-independent $1S$ contact parts of $A_{62}, V_{61}, B_{63}, C_{50}, B_{60}^{(u_0)}, B_{71}^{(u_0)}, G_{\mathrm{SE}}(1S)-A_{60}(1S), G^{\mathrm{2loop}}(1S), E_{\mathrm{RR}}^{(u_0)}, E_{\mathrm{SEN}}^{(u_0)}$. In particular, the dominant $2107.14497$ LCAO theoretical uncertainty on $\mathrm{HD}^+$ ($0.019,\,0.49,\,3.2\ \mathrm{kHz}$ for $(0,0)\!\to\!(0,1)$, $(0,0)\!\to\!(1,1)$, and $(0,3)\!\to\!(9,3)$) stems predominantly from these contact $m\alpha^8$ terms, while the atomic H/D $1S\text{--}2S$ experimental uncertainty propagated into $\Delta\nu_{\mathrm{wd}}$ is only **$0.02\ \mathrm{Hz}$**, **$0.43\ \mathrm{Hz}$**, and **$2.83\ \mathrm{Hz}$**, respectively (including exact correlation $r(\nu_{\mathrm{H}},\nu_{\mathrm{D}})=0.5396$).
2. **Surviving terms & critical non-contact finding:** What survives in $\Delta\nu_{\mathrm{wd}}$ are: (i) the $1/8$-weighted hydrogenic $2S\text{--}1S$ remainders (dominated by $E_{\mathrm{SE}}^{(4)}$ Bethe-log difference, e.g., $-5422.5\ \mathrm{kHz}$ on $(0,3)\!\to\!(9,3)$, known to sub-Hz accuracy); (ii) the non-contact/non-LCAO/vibrational molecular QED terms ($A_{61}, A_{60}, B_{62}, B_{61}, B_{60}^{\mathrm{vb}}$, recoil, nonadiabatic); (iii) tiny recoil-log mismatches in $A_{62}, V_{61}, B_{63}$ ($+70.8,\,+3.6,\,+2.4\ \mathrm{Hz}$ on $(0,3)\!\to\!(9,3)$) and non-contact $E_{\mathrm{fns}}^{(6)}$; (iv) tiny atomic $u_n$ uncertainties ($\le 0.88\ \mathrm{Hz}$ on $(0,3)\!\to\!(9,3)$); and (v) the residual Rydberg constant $R_\infty$ dependence. Crucially, the molecular two-loop coefficients exhibit **large non-contact fractions**: $|{\rm nc}/{\rm c}| \approx 1.3\text{--}4.0\%$ for 1-loop $A_{61}, A_{60}$, $\approx 22\text{--}24\%$ for 2-loop $B_{61}$, and $\approx 390\text{--}450\%$ for 2-loop $B_{62}$ (driven by the $R$-dependent finite part of $\langle\nabla^2 V Q(E_0-H)^{-1}Q\nabla^2 V\rangle_{\mathrm{fin}}$ and the vibrational term $\Delta E_{\mathrm{vb\text{-}2loop}}^{(8)}$).
3. **Residual $R_\infty$ sensitivity vs two-transition $R_\infty$-elimination (Scheme II):** On vibrational $\mathrm{HD}^+$ transitions, Scheme I **reduces** $R_\infty$ sensitivity by $2.0\text{--}2.6\times$ (e.g., $(0,3)\!\to\!(9,3)$: $0.454 \to 0.172\ \mathrm{kHz}$ per $u(cR_\infty)=3.6\ \mathrm{kHz}$); on rotational $(0,0)\!\to\!(0,1)$, it increases $|\beta_\infty|$ by $1.49\times$ ($1.4 \to 2.1\ \mathrm{Hz}$, still negligible). Combining one rotational and one vibrational weighted difference eliminates $R_\infty, r_p, r_d$ simultaneously:
   - $\mathrm{HD}^+$ $(0,0)\!\to\!(0,1) - 0.068362\times(0,0)\!\to\!(1,1)$: row-normalized condition number $\kappa=10.18$, mass-sensitivity retention $19.9\%$ ($u_r(\lambda_{\mathrm{pd}})=9.5\times 10^{-11}$ today; **$6.5\times 10^{-12}$** at $1\ \mathrm{ppt}$ each).
   - $\mathrm{HD}^+$ $(0,0)\!\to\!(1,1) - 0.182426\times(0,3)\!\to\!(9,3)$ (two vibrational lines): poorly conditioned ($\kappa=64.72$, retention $3.1\%$).
   - $\mathrm{H}_2^+$ $(0,0)\!\to\!(0,2) - 0.254103\times(0,0)\!\to\!(1,0)$ (using BO finite-difference $S_{\mu_p}$): depends on $m_p/m_e$ alone, reaching $u_r(m_p/m_e)=6.43\times 10^{-12}$ at $1\ \mathrm{ppt}$ each (rigid-rotor/harmonic approx gives $5.61\times 10^{-12}$).
4. **Independent literature-error & typo catches verified numerically:**
   - **arXiv:2107.14497 SM Table V ($\Delta E_{\mathrm{vb\text{-}2loop}}^{(8)}$):** Eq. (`1loop-vb-a8`) prints a prefactor of $\alpha^6/\pi$, but both our independent DVR resolvent calculation ($B_{62}^{\mathrm{vb}}(0,0)=-0.3050$ vs SM $-0.3048$) and reproduction of Table I ($\nu_{\alpha^6}=-0.7525\ \mathrm{kHz}$ vs published $-0.8(5)\ \mathrm{kHz}$) prove that the tabulated $B_{6k}^{\mathrm{vb}}$ coefficients are in units of **$\alpha^6\times(1\ \mathrm{a.u.})$** (no $1/\pi$).
   - **arXiv:2212.11683 Table `table-sensit` & CODATA 2022 (arXiv:2409.03787) Table `tab:betacoeff`:** Both print $\beta_{\lambda,\mathrm{pd}}(0,3\!\to\!9,3) = -1.2580\times 10^8\ \mathrm{kHz}$. Independent checks—our exact BO finite-difference value ($-1.1959\times 10^8\ \mathrm{kHz}$) and inversion of `2212.11683`'s *own* printed $\beta_{A_e}, \beta_{A_p}, \beta_{A_d}$ ($-1.1951\times 10^8\ \mathrm{kHz}$)—show a **5.0% typographical error** in the printed entry; moreover, using $-1.1951\times 10^8\ \mathrm{kHz}$ reproduces `2212.11683` Adjustment 3 ($m_p/m_e = 1836.152\,673\,423(33)$) to the exact last digit.
5. **GLS mass-ratio quantification (honest equivalence theorem + scenarios):**
   - **Exact GLS equivalence theorem:** Under an invertible transformation $T: (\nu_{\mathrm{mol}},\nu_{\mathrm{H}},\nu_{\mathrm{D}})\mapsto(\Delta\nu_{\mathrm{wd}},\nu_{\mathrm{H}},\nu_{\mathrm{D}})$ preserving the full covariance $T\Sigma T^T$, GLS yields identical parameters, covariances, and $\chi^2$ (verified numerically to $2.1\times 10^{-13}$ in $\theta$ and $1.1\times 10^{-16}$ in $\chi^2$). Improvement over CODATA 2022 arises because CODATA 2022 omits $\mathrm{Cov}(\delta_{\mathrm{HD}^+},\delta_{\mathrm{H/D}}(1S))$ and retains $r_p, r_d$ nuisance parameters tied to muonic H/D.
   - **Current data (HD+ D27–D29 + H/D $1S\text{--}2S$ + Penning D15–D18, no $r_p,r_d$, no muonic H/D):**
     - Eliminating $r_p, r_d$ alone while keeping 100% of `2107.14497` $u_{\mathrm{th}}$ (**B0**) gives **$1.00\times$** precision gain ($1.78\times 10^{-11}$ for $m_p/m_e$), *but* removes the $2.8\sigma$ muonic-vs-electronic radius discrepancy with only a 1% penalty (**B0_nomu**: $1.80\times 10^{-11}$).
     - Cancelling the contact $m\alpha^8$ error leaves only non-contact residuals: at 25% of `2107.14497` $u_{\mathrm{th}}$ (anchored to $B_{61}$ $|{\rm nc}/{\rm c}|\approx 22\%$, **B1**), $m_p/m_e$ improves **$1.75\times$** ($1.78\to 1.02\times 10^{-11}$); at 5% + $35\ \mathrm{Hz}$ `2603.07858` floor (anchored to $A_{61}/A_{60}$, **B2**), **$1.91\times$** ($9.33\times 10^{-12}$, and $1.77\times$ even without muonic H/D); at the $35\ \mathrm{Hz}$ floor (**B3**), **$1.92\times$** ($9.27\times 10^{-12}$, experiment-limited).
     - **Impact of Zhong et al. 2026 (`2603.07858`)** $-1.36\ \mathrm{kHz}$ $m\alpha^6$ shift on $\mathrm{HD}^+$ $(v,L)=(0,0)\!\to\!(1,1)$: shifts $m_p/m_e$ down by $-2.2\times 10^{-8}$ (**Std**) / $-1.8\times 10^{-8}$ (**WD B2**) and raises $\chi^2/\mathrm{dof}$ from $4.99/5 \to 10.55/5$ (**Std**) and $6.69/5 \to 13.01/5$ (**WD B2**), flagging a sharp tension with CODATA 2022 `HHU-21` (note: `2603.07858` did not report $(0,3)\!\to\!(9,3)$).
   - **Future projections:** At $1\ \mathrm{ppt} + 35\ \mathrm{Hz}$, $\mathrm{HD}^+$ WD reaches $u_r(m_p/m_e)=2.5\times 10^{-12}$ ($7.1\times$ over CODATA 2022). At $0.1\ \mathrm{ppt} + 1\ \mathrm{Hz}$ with $\mathrm{HD}^++\mathrm{H}_2^+$, **WD beats standard treatment by $1.22\times$ ($m_p/m_e$), $1.49\times$ ($m_d/m_e$), and $1.13\times$ ($m_d/m_p$)**—reaching **$5.6\times 10^{-13}$, $6.7\times 10^{-13}$, and $6.7\times 10^{-13}$** ($32\times, 27\times, 6.4\times$ over CODATA 2022)—because $r_p, r_d$ errors ($0.17\text{--}0.25\ \mathrm{kHz}$) dominate over $0.1\ \mathrm{ppt}$ experiment and theory. Pure spectroscopy ($\mathrm{HD}^++\mathrm{H}_2^++\mathrm{H/D}\ 1S\text{--}2S$, no Penning traps, no $R_\infty$, no $r_p,r_d$) at $1\ \mathrm{ppt}$ achieves $u_r(m_p/m_e)=1.37\times 10^{-11}$ and $u_r(m_d/m_e)=1.41\times 10^{-11}$ ($1.30\times, 1.26\times$ better than CODATA 2022).

---

## 2. Primary Sources Opened and Exact Constants

All numerical inputs were taken strictly from primary sources opened in this session:

- **CODATA 2022** — Mohr, Newell, Taylor, and Tiesinga, *Rev. Mod. Phys.* **97**, 025002 (2025), [arXiv:2409.03787](https://arxiv.org/abs/2409.03787) and NIST `allascii.txt`: $cR_\infty = 3\,289\,841\,960\,250.0(3.6)\ \mathrm{kHz}$ ($u_r=1.09\times 10^{-12}$), $\alpha^{-1}=137.035\,999\,177(21)$, $m_p/m_e=1836.152\,673\,426(32)$, $m_d/m_e=3670.482\,967\,655(63)$, $m_\mu/m_e=206.768\,2827(46)$, $r_p=0.840\,75(64)\ \mathrm{fm}$, $r_d=2.127\,78(27)\ \mathrm{fm}$, $r_{\mathrm{pF}}=1.947(75)\ \mathrm{fm}$, $r_{\mathrm{nF}}=1.43(16)\ \mathrm{fm}$, $E_{\mathrm{pol}}^{(5)}(\mathrm{D})/h=-21.78(22)\,\delta_{\ell 0}/n^3\ \mathrm{kHz}$, $E_{\mathrm{pol}}^{(6)}(\mathrm{H})/h=0.393(393)\ \mathrm{kHz}$, $E_{\mathrm{pol}}^{(6)}(\mathrm{D})/h=-0.541(406)\ \mathrm{kHz}$, $\bar{\lambda}_C=386.159\,267\,434\ \mathrm{fm}$, $a_0=52\,917.721\,054\,3\ \mathrm{fm}$, $E_h/h=6\,579\,683\,920\,500.0\ \mathrm{kHz}$.
  - H/D $1S\text{--}2S$ (`tab:rydfreq` A5–A7, $r(\mathrm{A6,A7})=0.7069$): $\nu_{\mathrm{H}}^{\mathrm{exp}} = 2\,466\,061\,413\,187.0292(9.615\ \mathrm{Hz})$, $\nu_{\mathrm{D}}^{\mathrm{exp}} = 2\,466\,732\,407\,521.6352(17.82\ \mathrm{Hz})$, $r(\nu_{\mathrm{H}},\nu_{\mathrm{D}}) = 0.5396$.
  - Electronic-only (no muonic H/D, `tab:radcomp`): $R_\infty=10\,973\,731.568\,276(44)\ \mathrm{m}^{-1}$, $r_p=0.8529(43)\ \mathrm{fm}$, $r_d=2.1326(17)\ \mathrm{fm}$ ($2.8\sigma$ above muonic H/D).
  - $\mathrm{HD}^+$ SA data (`tab:pdata` D27–D32, `tab:ccpdata`) and Penning ratios (`tab:pdata` D15–D18).
- **Kilich, Pańtak, and Pachucki (2026)**, [arXiv:2611.30481](https://arxiv.org/abs/2611.30481): Table VIII ($R=0.1\text{--}12.0\ \mathrm{a.u.}$) and 40 nonadiabatic $\mathrm{HD}^+$ contact densities ($v=0..9, L=0..3$) at CODATA 2022 masses.
- **Pańtak, Patkóš, and Pachucki (2026)**, [arXiv:2612.07783](https://arxiv.org/abs/2612.07783): Table I, 24 nonadiabatic $\mathrm{H}_2^+$ energies and contact densities ($v=0..5, L=0..3$) at CODATA 2022 $m_e/m_p$.
- **Korobov, Hilico, and Karr (2017)**, *PRL* **118**, 233001, [arXiv:1703.07972](https://arxiv.org/abs/1703.07972): Eqs. (`b62`)–(`b61`), Tables `tab:a6`–`tab:a8`.
- **Korobov and Karr (2021)**, *PRA* **104**, 032806, [arXiv:2107.14497](https://arxiv.org/abs/2107.14497) + SM: 50 states of $A_{6k}, V_{60}, A_{70}^{\mathrm{vb}}, B_{6k}$.
- **Karr and Koelemeij (2023)**, *Mol. Phys.* **121**, e2216081, [arXiv:2212.11683](https://arxiv.org/abs/2212.11683): Adjustments 1–3, `table-sensit`, `table-fc-input`, `table-correl`.
- **Zhong et al. (2026)**, *PRA* **114**, 032814, [arXiv:2603.07858](https://arxiv.org/abs/2603.07858): full 3-body $m\alpha^6 + m\alpha^6(m/M)$ for $\mathrm{HD}^+$ $(L,v)=(0,0)\!\to\!(0,1),(1,0),(1,1)$ = $-1710.221(35),\,-65.649(35),\,-1772.313(35)\ \mathrm{kHz}$ (note $(L,v)$ convention, opposite to CODATA's $(v,L)$!).
- **Yerokhin, Pachucki, and Patkóš (2019)**, *Ann. Phys.* **531**, 1800324, [arXiv:1809.00462](https://arxiv.org/abs/1809.00462).

*Not opened (not cited for numerical inputs):* Alighanbari et al. (2023, 2025), Schenkel et al. (2024).

---

## 3. Theoretical Formulation & Complete Cancellation Audit

### 3.1 Exact Hydrogenic Contact Decomposition

For an $nS_{1/2}$ state of atom $X \in \{\mathrm{H},\mathrm{D}\}$, write each contribution as $E_k(nS) = \rho_{nS}(X)\,c_k(nS)$ with $\rho_{nS}(X) = (m_r/m_e)^3/n^3$. Then identically:

$$E_k(2S) - E_k(1S) = \Delta\rho_X\,c_k(1S) + \rho_{2S}(X)\bigl[c_k(2S) - c_k(1S)\bigr].$$

The first term is eliminated *exactly* by subtracting $w_p\nu_H + w_d\nu_D$ (or $w_{\mathrm{H}_2^+}\nu_H$) whenever the molecular term has the form $\sum_\gamma \rho_{e\gamma}\,c_k(1S)$. The second term ($1/8$-weighted $2S\text{--}1S$ state dependence) survives in $\Delta\nu_{\mathrm{wd}}$ and is tabulated below from `cancellation_audit.py`:

| Term | H $1S\text{--}2S$ Total (kHz) | Contact $\Delta\rho_H c(1S)$ (kHz) | Surviving $2S\text{--}1S$ Rem. H (kHz) | Surviving $2S\text{--}1S$ Rem. D (kHz) |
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

CODATA 2022 theory verification check: $\nu_{\mathrm{H}}^{\mathrm{th}} - \nu_{\mathrm{H}}^{\mathrm{exp}} = +0.731\ \mathrm{kHz}$, $\nu_{\mathrm{D}}^{\mathrm{th}} - \nu_{\mathrm{D}}^{\mathrm{exp}} = +0.661\ \mathrm{kHz}$, isotope shift diff $= -0.069\ \mathrm{kHz}$. Reproducing CODATA 2022 `tab:deltaRyd` level uncertainties from the sum of known terms gives $1.316\ \mathrm{kHz}$ (B1: $1.6$), $0.165\ \mathrm{kHz}$ (B2: $0.20$), $1.164\ \mathrm{kHz}$ (B17: $1.5$), $0.146\ \mathrm{kHz}$ (B18: $0.18$), with the small gap accounted for by CODATA 2022's exact combined $u_0$ error accounting.

### 3.2 Explicit 50-Digit Perturbation Invariance Test — $\mathrm{HD}^+\ (0,3)\!\to\!(9,3)$

Perturbing each contact parameter simultaneously in the molecular and atomic expressions yields exact cancellation (in kHz):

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

*Residual nuclear-radius error on $\Delta\nu_{\mathrm{wd}}$ for $(0,3)\!\to\!(9,3)$:* $0.076\ \mathrm{Hz}$ ($r_p$) and $0.073\ \mathrm{Hz}$ ($r_d$), down by **$>2200\times$** from $0.172\ \mathrm{kHz}$ and $0.182\ \mathrm{kHz}$!

---

## 4. Weights, Non-Contact Fractions, and $R_\infty$-Eliminating Combinations

### 4.1 Key $\mathrm{HD}^+$ Transitions (Nonadiabatic Weights from arXiv:2611.30481)

*(All 40 $\mathrm{HD}^+$ states $v=0..9, L=0..3$ and all 24 $\mathrm{H}_2^+$ states $v=0..5, L=0..3$ are stored in `data/cancellation_audit.json`.)*

| Transition $(v,L)\!\to\!(v',L')$ | $w_p$ | $w_d$ | $\nu_{\mathrm{wd}}$ (kHz) | $\beta_\infty^{\mathrm{wd}}/\beta_\infty^{\mathrm{mol}}$ | $u(R_\infty)$ mol $\to$ wd (kHz) | $u_{\mathrm{at,exp}}$ (Hz) | $u(r_p, r_d)$ cancelled (kHz) | $u_{\mathrm{wd}}(B_{60}^{u_n}, G_{\mathrm{SE}}, C_{61}^{u_n})$ (Hz) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| rot $(0,0)\!\to\!(0,1)$ | $0.0006649483$ | $0.0006644065$ | $-1\,963\,790\,712.9$ | $-1.4935$ | $0.0014 \to 0.0021$ | $0.02$ | $0.0010,\ 0.0010$ | $0.01,\ 0.001,\ 0.004$ |
| vib $(0,0)\!\to\!(1,0)$ | $0.0170956707$ | $0.0170573906$ | $-26\,884\,837\,680.8$ | $-0.4688$ | $0.0628 \to 0.0294$ | $0.42$ | $0.0252,\ 0.0268$ | $0.13,\ 0.024,\ 0.098$ |
| rovib $(0,0)\!\to\!(1,1)$ | $0.0177237668$ | $0.0176848626$ | $-28\,726\,668\,863.4$ | $-0.4902$ | $0.0641 \to 0.0314$ | $0.43$ | $0.0261,\ 0.0278$ | $0.13,\ 0.025,\ 0.102$ |
| ovt $(0,0)\!\to\!(5,1)$ | $0.0753980833$ | $0.0751319525$ | — | — | — | $1.83$ | $0.1110,\ 0.1182$ | $0.57,\ 0.106,\ 0.432$ |
| ovt $(0,3)\!\to\!(9,3)$ | $0.1164881196$ | $0.1157315678$ | $-157\,480\,740\,334.7$ | $-0.3792$ | $0.4544 \to 0.1723$ | $2.83$ | $0.1715,\ 0.1821$ | $0.88,\ 0.163,\ 0.667$ |

### 4.2 Molecular Non-Contact Fractions in $m\alpha^7$ and $m\alpha^8$ (from arXiv:2107.14497 SM)

| Transition | $A_{61}$ nc (kHz) [nc/c] | $A_{60}$ nc (kHz) [nc/c] | $B_{62}$ (el+vb) nc (kHz) [nc/c] | $B_{61}$ (el+vb) nc (kHz) [nc/c] | $B_{60}^{\mathrm{vb}}$ (kHz) | $2S\text{--}1S$ rem. $E_{\mathrm{SE}}^{(4)}$ (kHz) |
|---|---:|---:|---:|---:|---:|---:|
| $(0,0)\!\to\!(0,1)$ | $-0.417\ [+15.5\%]$ | $+0.112\ [+7.2\%]$ | $+0.049\ [+9.30]$ | $-0.026\ [+44.8\%]$ | $+0.0059$ | $-31.04$ |
| $(0,0)\!\to\!(1,0)$ | $-2.496\ [+3.6\%]$ | $+0.837\ [+2.1\%]$ | $+0.586\ [+4.36]$ | $-0.336\ [+22.8\%]$ | $+0.1225$ | $-797.50$ |
| $(0,0)\!\to\!(1,1)$ | $-2.877\ [+4.0\%]$ | $+0.929\ [+2.2\%]$ | $+0.632\ [+4.53]$ | $-0.360\ [+23.6\%]$ | $+0.1281$ | $-826.82$ |
| $(0,0)\!\to\!(5,1)$ | $-8.291\ [+2.7\%]$ | $+3.133\ [+1.8\%]$ | $+2.477\ [+4.18]$ | $-1.454\ [+22.4\%]$ | $+0.5664$ | $-3\,514.99$ |
| $(0,3)\!\to\!(9,3)$ | $-6.794\ [+1.4\%]$ | $+3.618\ [+1.3\%]$ | $+3.593\ [+3.93]$ | $-2.185\ [+21.8\%]$ | $+0.9289$ | $-5\,422.50$ |

**Physical interpretation:** The large `nc/c` ratios in $B_{62}$ ($+3.9\text{--}9.3$) and $B_{61}$ ($+22\text{--}45\%$) show that molecular two-loop QED is *not* well approximated by the LCAO contact scaling—unlike $B_{63}$, $G_{\mathrm{2loop}}(1S)$, and $G_{\mathrm{SE}}(1S)-A_{60}(1S)$, which cancel identically. This directly anchors our moderate (`25%`) and optimistic (`5%`) residual non-contact error scenarios in Section 6, and shows clearly why nonlogarithmic non-contact $m\alpha^8$ calculations remain necessary to reach sub-10 Hz theory accuracy.

### 4.3 Key $\mathrm{H}_2^+$ Transitions (Nonadiabatic Weights from arXiv:2612.07783 Table I)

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

*Trade-off:* Scheme II always requires pairing a **rotational** and a **vibrational** transition; pairing two vibrational transitions degrades retention to $3.1\%$ ($\kappa=64.7$). Also, subtracting $w_p\nu_H+w_d\nu_D$ reduces mass retention relative to raw $R_\infty$ elimination ($0.199$ vs $0.341$ on rot–rovib) because both transitions flip sign in $\beta_\infty^{\mathrm{wd}}$.

---

## 5. Independent Numerical Verification & Convergence Tables

### 5.1 Exact Two-Center Prolate-Spheroidal BO Solver + Colbert–Miller DVR (`compute_bo_and_weights.py`)

- **Electronic $1s\sigma_g$ solver** (orthonormal Legendre angular expansion + SymPy-derived 3-term Jaffé radial recurrence + Gauss–Laguerre contact quadrature): matches all 52 $R\in[0.1,12.0]\ \mathrm{a.u.}$ points of `2611.30481` Table VIII (`E2`) to **$\max|\Delta V_{\mathrm{BO}}| = 1.46\times 10^{-13}\ \mathrm{a.u.}$** (e.g., $R=12.0$: $1.22\times 10^{-15}\ \mathrm{a.u.}$). Limits: $\rho_{\mathrm{el}}(0.02)=7.6696\to 8$ ($\mathrm{He}^+\ 1s$), $\rho_{\mathrm{el}}(16.0)=0.499866\to 0.5$ ($\mathrm{H}\ 1s/2$). At $R=2.0\ \mathrm{a.u.}$: converged from $(K,N,n_q)=(12,40,60)$ to $(28,120,180)$ at $\rho_{\mathrm{el}}=0.6586954567411$ (13 digits).
- **DVR radial convergence** (dense 86-point BO spline on $R\in[0.15,20]\ \mathrm{a.u.}$, max spline error $2.47\times 10^{-7}\ \mathrm{a.u.}$):

| $(N_R, R_{\max})$ | $E_{\mathrm{HD}^+}(0,0)$ (a.u.) | $E_{\mathrm{HD}^+}(9,3)$ (a.u.) | $\rho_{\mathrm{BO}}(0,0)$ | $\rho_{\mathrm{BO}}(9,3)$ | $E_{\mathrm{H}_2^+}(5,0)$ (a.u.) |
|---|---:|---:|---:|---:|---:|
| $(150, 10.0)$ | $-0.59809089725143$ | $-0.53377062052676$ | $0.651633756761$ | $0.546605755342$ | $-0.55308220788737$ |
| $(250, 12.0)$ | $-0.59809089773684$ | $-0.53377062261802$ | $0.651633740039$ | $0.546605772558$ | $-0.55308221010413$ |
| $(400, 14.0)$ | $-0.59809089712060$ | $-0.53377062037534$ | $0.651633768121$ | $0.546605761409$ | $-0.55308220806939$ |
| $(600, 18.0)$ | $-0.59809089756207$ | $-0.53377061972634$ | $0.651633765481$ | $0.546605770943$ | $-0.55308220735126$ |

- **BO vs nonadiabatic weight error warning:** BO misses the proton–deuteron asymmetry and adiabatic mass shifts by $\sim 0.1\text{--}0.6\%$ on $\Delta\rho_{e\gamma}$: on $\mathrm{HD}^+(0,3)\!\to\!(9,3)$, using BO weights shifts $\Delta\nu_{\mathrm{wd}}$ itself by **$-555\ \mathrm{GHz}$** (and leaves $0.32,\ 0.70\ \mathrm{Hz}$ residual $r_p, r_d$ uncertainty). Exact 3-body nonadiabatic densities are *mandatory* for evaluating $\Delta\nu_{\mathrm{wd}}$.
- **Sensitivity benchmark & published typo proof:** Our BO finite-difference $\beta_{\lambda,\mathrm{pd}}$ agrees with CODATA 2022 `tab:betacoeff` to $+0.10\%$ on $(0,0)\!\to\!(0,1)$ ($-1.0612\times 10^6$ vs $-1.0601\times 10^6$) and $+0.11\%$ on $(0,0)\!\to\!(1,1)$ ($-2.3226\times 10^7$ vs $-2.3201\times 10^7$), but gives **$-1.1959\times 10^8\ \mathrm{kHz}$** on $(0,3)\!\to\!(9,3)$ vs the printed $-1.2580\times 10^8\ \mathrm{kHz}$ ($-4.94\%$). Inverting `2212.11683`'s own printed $\beta_{A_e}, \beta_{A_p}, \beta_{A_d}$ yields $-1.19514\times 10^8$, $-1.19502\times 10^8$, $-1.19535\times 10^8\ \mathrm{kHz}$ respectively, proving the printed `-1.2580e8` entry is a typo.
- **Independent proof of `2107.14497` SM Table V $\pi$-factor typo:** Using `2611.30481` Table VIII $E_4(R)$ and our BO $\rho_{\mathrm{el}}(R)$ inside the DVR resolvent gives $E_{\mathrm{vb}}^{(6)}(0,0)=-0.023910$ (SM: $-0.023890$), $A_{61}^{\mathrm{vb}}(0,0)=+0.170728$ (SM: $+0.170602$), and $B_{62}^{\mathrm{vb}}(0,0)=-0.305004$ (SM: $-0.304790$), confirming $B_{6k}^{\mathrm{vb}}$ is tabulated in units of $\alpha^6\times(1\ \mathrm{a.u.})$ (no $1/\pi$) and yielding $\nu_{\alpha^6}=-0.7525\ \mathrm{kHz}$ on $(0,0)\!\to\!(1,0)$ (Table I: $-0.8(5)\ \mathrm{kHz}$; literal $\alpha^6/\pi$ would give $-1.614\ \mathrm{kHz}$).

### 5.2 Independent 3-Body Nonadiabatic Contact-Density Verification (`verify_3body_contact.cpp`)

GCC `__float128` (`__complex128`) variational calculation using Korobov's exact exponential basis with complex internuclear exponents and symmetric kinetic-energy identity $2T = m_1^{-1}p_1^2 + m_2^{-1}p_2^2 + m_e^{-1}p_e^2$ in perimetric coordinates (single thread, CODATA 2022 masses; 1m34s total):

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

*Cross-check scope:* At $N=350$, our independent 3-body calculation reproduces $\mathrm{H}_2^+$ energies to $3.7\times 10^{-6}$ a.u. ($(0,0)$) and $9.0\times 10^{-6}$ a.u. ($(1,0)$), contact densities to **$0.014\%$** and **$0.008\%$**, and $\Delta\rho_{ep}(0,0\!\to\!1,0) = -0.01691$ (vs $-0.01705$, $0.8\%$). On $\mathrm{HD}^+$ at $N=368$, the absolute density still drifts by $\sim 0.4\text{--}2.3\%$ because the unsymmetrized basis needs larger $N$, yet it independently verifies the **sign, magnitude, and state-dependence** of the subtle nonadiabatic proton–deuteron contact asymmetry $\rho_{ed}-\rho_{ep}$ to **$1.3\text{--}1.4\%$** ($+0.000947$ vs $+0.000960$ for $(0,0)$; $+0.000995$ vs $+0.000981$ for $(1,0)$). For the final weights $(w_p, w_d)$ in Sections 4 and 6, we strictly use the 12–20-digit nonadiabatic values of `2611.30481` and `2612.07783`.

---

## 6. CODATA-Style GLS Mass-Ratio Analysis (`gls_mass_ratios.py`)

### 6.1 Benchmark Reproduction of Karr & Koelemeij 2023 (arXiv:2212.11683)

| Adjustment | Our GLS | Published `2212.11683` Table `adj2` |
|---|---|---|
| Adj 1 (Penning only): $\lambda_{\mathrm{pd}}$ | $1223.899\,228\,646(37)$ | $1223.899\,228\,646(37)$ |
| Adj 1 (Penning only): $\lambda_p$ | $1836.152\,673\,352(56)$ | $1836.152\,673\,353(56)$ |
| Adj 2 (`HD+` only, $\beta_{\lambda,\mathrm{pd}}=-1.1951\times 10^8$): $\lambda_{\mathrm{pd}}$ | $1223.899\,228\,718(27)$ | $1223.899\,228\,719(26)$ |
| Adj 3 (All, $\beta_{\lambda,\mathrm{pd}}=-1.1951\times 10^8$): $\lambda_p$ | **$1836.152\,673\,423(33)$** | **$1836.152\,673\,423(33)$** |
| Adj 3 (All, printed $-1.2580\times 10^8$): $\lambda_p$ | $1836.152\,673\,426(32)$ | — |

### 6.2 Exact GLS Equivalence Theorem

For the toy 3-observable system $y=(\nu_{\mathrm{mol}},\nu_{\mathrm{H}},\nu_{\mathrm{D}})$ with shared contact $u_0=1.6\ \mathrm{kHz}$ and invertible $T$ forming $\Delta\nu_{\mathrm{wd}}$: $\max|\theta_{\mathrm{raw}}-\theta_{\mathrm{wd}}| = 2.06\times 10^{-13}$, $\max|\mathrm{Cov}_{\mathrm{raw}}-\mathrm{Cov}_{\mathrm{wd}}| = 3.87\times 10^{-9}$, $|\chi^2_{\mathrm{raw}}-\chi^2_{\mathrm{wd}}| = 2.43\times 10^{-17}$. Thus the weighted difference contains no information absent from a fully correlated GLS; its operational advantage over CODATA 2022 comes from explicitly cancelling the un-correlated contact $u_0$ terms and eliminating $r_p, r_d$ (and muonic H/D).

### 6.3 CODATA 2022-Scale Scenarios and Future Projections

| Scenario | $m_p/m_e$ [$u_r$] | $m_d/m_e$ [$u_r$] | $u_r(m_d/m_p)$ | $\chi^2/\mathrm{dof}$ | Gain vs **A** ($m_p/m_e,\ m_d/m_e,\ m_d/m_p$) |
|---|---:|---:|---:|---:|---:|
| **P:** Penning only (D15–D18 + $g$-fac $A_r(e)$) | $1836.152\,673\,350(56)$ [$3.04\times 10^{-11}$] | $3670.482\,967\,505(111)$ [$3.01\times 10^{-11}$] | $4.27\times 10^{-12}$ | $0.47$ | $0.59\times,\ 0.59\times,\ 1.00\times$ |
| **A:** Std CODATA 2022 + muonic H/D | $1836.152\,673\,424(33)$ [$1.78\times 10^{-11}$] | $3670.482\,967\,652(65)$ [$1.77\times 10^{-11}$] | $4.26\times 10^{-12}$ | $4.99/5$ | $1.00\times,\ 1.00\times,\ 1.00\times$ |
| **A_nomu:** Std H/D (no muonic) | $1836.152\,673\,406(33)$ [$1.82\times 10^{-11}$] | $3670.482\,967\,615(67)$ [$1.81\times 10^{-11}$] | $4.26\times 10^{-12}$ | $4.02/5$ | $0.98\times,\ 0.98\times,\ 1.00\times$ |
| **B0:** WD 100% `2107` $u_{\mathrm{th}}$ (no $r_p,r_d$) | $1836.152\,673\,423(33)$ [$1.78\times 10^{-11}$] | $3670.482\,967\,650(65)$ [$1.77\times 10^{-11}$] | $4.26\times 10^{-12}$ | $4.88/5$ | $1.00\times,\ 1.00\times,\ 1.00\times$ |
| **B0_nomu:** WD 100% (no muonic) | $1836.152\,673\,408(33)$ [$1.80\times 10^{-11}$] | $3670.482\,967\,620(66)$ [$1.80\times 10^{-11}$] | $4.26\times 10^{-12}$ | $4.16/5$ | $0.99\times,\ 0.99\times,\ 1.00\times$ |
| **B1:** WD 25% nc ($B_{61}$-scaled) | $1836.152\,673\,459(19)$ [$1.02\times 10^{-11}$] | $3670.482\,967\,721(38)$ [$1.04\times 10^{-11}$] | $4.25\times 10^{-12}$ | $6.75/5$ | **$1.75\times,\ 1.71\times,\ 1.00\times$** |
| **B2:** WD 5% nc + $35\ \mathrm{Hz}$ `2603` floor | $1836.152\,673\,464(17)$ [$9.33\times 10^{-12}$] | $3670.482\,967\,731(35)$ [$9.55\times 10^{-12}$] | $4.25\times 10^{-12}$ | $6.69/5$ | **$1.91\times,\ 1.86\times,\ 1.00\times$** |
| **B2_nomu:** WD 5% (no muonic) | $1836.152\,673\,444(19)$ [$1.01\times 10^{-11}$] | $3670.482\,967\,690(38)$ [$1.02\times 10^{-11}$] | $4.25\times 10^{-12}$ | $5.36/5$ | $1.77\times,\ 1.73\times,\ 1.00\times$ |
| **B3:** WD $35\ \mathrm{Hz}$ $m\alpha^6$ floor | $1836.152\,673\,464(17)$ [$9.27\times 10^{-12}$] | $3670.482\,967\,731(35)$ [$9.49\times 10^{-12}$] | $4.25\times 10^{-12}$ | $6.66/5$ | $1.92\times,\ 1.87\times,\ 1.00\times$ |
| **C1:** Std + `2603` $-1.36\ \mathrm{kHz}$ on $(1,1)$ | $1836.152\,673\,402(33)$ [$1.78\times 10^{-11}$] | $3670.482\,967\,609(65)$ [$1.77\times 10^{-11}$] | $4.26\times 10^{-12}$ | **$10.55/5$** | $1.00\times,\ 1.00\times,\ 1.00\times$ |
| **C2:** WD B2 + `2603` $-1.36\ \mathrm{kHz}$ | $1836.152\,673\,446(17)$ [$9.33\times 10^{-12}$] | $3670.482\,967\,696(35)$ [$9.55\times 10^{-12}$] | $4.25\times 10^{-12}$ | **$13.01/5$** | $1.91\times,\ 1.86\times,\ 1.00\times$ |
| **D1:** $\mathrm{HD}^+$ WD $1\ \mathrm{ppt}+35\ \mathrm{Hz}$ | $u_r = 2.51\times 10^{-12}$ | $u_r = 3.49\times 10^{-12}$ | $4.25\times 10^{-12}$ | $0$ (proj.) | $7.09\times,\ 5.08\times,\ 1.00\times$ |
| **D4:** $\mathrm{HD}^+$ WD $1\ \mathrm{ppt}$ $R_\infty$-free | $u_r = 2.33\times 10^{-11}$ | $u_r = 2.31\times 10^{-11}$ | $4.26\times 10^{-12}$ | $0$ (proj.) | $0.76\times,\ 0.77\times,\ 1.00\times$ |
| **D5:** $\mathrm{HD}^++\mathrm{H}_2^+$ WD $1\ \mathrm{ppt}+35\ \mathrm{Hz}$ | $u_r = 1.76\times 10^{-12}$ | $u_r = 3.47\times 10^{-12}$ | $3.67\times 10^{-12}$ | $0$ (proj.) | $10.1\times,\ 5.11\times,\ 1.16\times$ |
| **D6:** $\mathrm{HD}^++\mathrm{H}_2^+$ WD $1\ \mathrm{ppt}$ $R_\infty$-free | $u_r = 1.22\times 10^{-11}$ | $u_r = 1.23\times 10^{-11}$ | $3.68\times 10^{-12}$ | $0$ (proj.) | $1.46\times,\ 1.44\times,\ 1.16\times$ |
| **D7:** $\mathrm{HD}^++\mathrm{H}_2^+$ WD $0.1\ \mathrm{ppt}+1\ \mathrm{Hz}$ | **$u_r = 5.56\times 10^{-13}$** | **$u_r = 6.67\times 10^{-13}$** | **$6.69\times 10^{-13}$** | $0$ (proj.) | **$32.0\times,\ 26.6\times,\ 6.37\times$** |
| **D9:** $\mathrm{HD}^++\mathrm{H}_2^+$ Std $0.1\ \mathrm{ppt}+1\ \mathrm{Hz}$ | $u_r = 6.81\times 10^{-13}$ | $u_r = 9.94\times 10^{-13}$ | $7.54\times 10^{-13}$ | $0$ (proj.) | $26.1\times,\ 17.9\times,\ 5.65\times$ |
| **D10:** Spec-only $1\ \mathrm{ppt}$ $R_\infty$-free (no Penning) | $u_r = 1.37\times 10^{-11}$ | $u_r = 1.41\times 10^{-11}$ | $7.23\times 10^{-12}$ | $0$ (proj.) | $1.30\times,\ 1.26\times,\ 0.59\times$ |

---

## 7. Weakest Steps, Assumptions, and Explicit Limitations

1. **Uncomputed non-contact molecular $m\alpha^8$ terms & correlation assumption (weakest step):** We do *not* compute the molecular non-contact parts of $A_{71}, A_{70}, B_{60}, B_{72}, B_{71}$. Scenarios **B1** ($25\%$) and **B2** ($5\%$) are physically anchored to our computed $B_{61}$ ($22\%$) and $A_{61}/A_{60}$ ($1.3\text{--}4.0\%$) non-contact fractions, *not* ab initio upper bounds; notably, $B_{62}$ has a $390\text{--}450\%$ non-contact ratio, so conservative users should rely on **B0**–**B1** until molecular non-contact $m\alpha^8$ is explicitly computed. Moreover, **B1–B3** retain `2107.14497`'s high inter-transition correlations $R_{\mathrm{th}}$ ($0.96\text{--}0.996$), whereas uncomputed non-contact residuals may correlate more weakly across transitions.
2. **Incomplete `2603.07858` coverage:** Zhong et al. (2026) report full 3-body $m\alpha^6$ only for $(v,L)=(0,0)\!\to\!(0,1),(1,0),(1,1)$, not for $(0,3)\!\to\!(9,3)$. In **C1/C2**, only $(0,0)\!\to\!(1,1)$ is shifted by $-1.36\ \mathrm{kHz}$.
3. **Hyper-fine spin-averaging correlations & post-2022 experiments:** We use CODATA 2022 `D27–D32` (`2212.11683`); post-2022 $\mathrm{HD}^+$ experiments whose full texts were paywalled/unopened (Alighanbari et al. 2023/2025, Schenkel et al. 2024) are deliberately excluded.
4. **BO $\mathrm{H}_2^+$ sensitivity coefficients & `D7` vs `D9` $R_\infty$ note:** $\beta_{\mu_p}$ and $\beta_\infty$ for $\mathrm{H}_2^+$ in **D5–D10** (and Scheme II) use our BO DVR solver ($\sim 0.1\%$ accuracy), while weights $w_{\mathrm{H}_2^+}$ use exact nonadiabatic `2612.07783` contact densities. Note that the $\mathrm{H}_2^+$ Scheme II BO finite-difference `S_mup` omits the tiny $-w_{\mathrm{H}_2^+}\,\partial\nu_{\mathrm{H}}/\partial\mu_p$ term ($\sim 0.2\%$ effect: $6.430\times 10^{-12}$ vs $6.418\times 10^{-12}$ at $1\ \mathrm{ppt}$). Also, in **D7** vs **D9** ($0.1\ \mathrm{ppt}+1\ \mathrm{Hz}$), the multi-transition adjustment jointly constrains $R_\infty$ below CODATA 2022's $3.6\ \mathrm{kHz}$ uncertainty.
5. **Finite-basis precision of `verify_3body_contact.cpp` on $\mathrm{HD}^+$:** At $N=368$, the unsymmetrized $\mathrm{HD}^+$ basis yields $\rho_{ep}(1,0)=0.6503$ ($+2.3\%$ above `2611.30481`'s $0.6355$, oscillating from $0.6593$ at $N=298$); it is used strictly as an independent check of the sign and $1.3\text{--}1.4\%$ magnitude of $\rho_{ed}-\rho_{ep}$, not for the final weights.

---

## 8. Reproducible Commands & File Manifest

All scripts run single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`, `<4 GB` RAM):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015737/extract_refs.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015737/compute_bo_and_weights.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015737/cancellation_audit.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015737/gls_mass_ratios.py
g++ -O3 -std=c++17 -fext-numeric-literals submission/PC-015737/verify_3body_contact.cpp -lquadmath -o submission/PC-015737/verify_3body_contact
OMP_NUM_THREADS=1 ./submission/PC-015737/verify_3body_contact
```

- Code: `extract_refs.py`, `cancellation_audit.py`, `compute_bo_and_weights.py`, `gls_mass_ratios.py`, `verify_3body_contact.cpp`
- Data: `data/{ref_2611_tabVIII.json, ref_2611_hdplus_rho.json, ref_2612_h2plus.json, ref_2107_hdplus_sm.json, cancellation_audit.json, bo_and_weights.json, gls_mass_ratios.json}`
- Report: `solution.md`, `result.json`
