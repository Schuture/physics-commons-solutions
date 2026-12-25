# PC-002826: Complementary Experimental and Astrophysical Bounds on Photon Couplings of Symmetrons and $n \neq 1$ Chameleons

## 1. Summary of Results

We compute complementary laboratory and astrophysical exclusion regions on the photon-coupling scale $M_\gamma$ for (A) viable $n \neq 1$ inverse-power-law chameleons ($n \in \{1/2, 2/3, 2, 3, 4, 6, 10, 50, 200, -4\}$, compared against $n=1$) and (B) $\mathbb{Z}_2$-symmetric symmetrons ($\mu \in \{0.1\,\mathrm{meV}, 1\,\mathrm{meV}, 1\,\mathrm{eV}, 1\,\mathrm{keV}, 1\,\mathrm{MeV}, 1\,\mathrm{GeV}\}$), explicitly mapping and breaking the photon–electron detection degeneracy ($M_\gamma$ vs. $M_e$).

In doing so from first principles against the public AGSS09 solar model, Chluba et al. (2019) Gaunt factors, and XENONnT PRL 2022 (1.16 tonne·yr) dataset, we also identify and correct **four concrete errors** in the published literature we opened (documented in Section 3):

1. **Yuan et al. (arXiv:2511.01655, PRD 113, 123024, 2026):** their public code `solar_chameleon.py` (line 198) multiplies the solar rate by `eV2s = 6.582119569e-16` ($\hbar$ in $\mathrm{eV\cdot s}$) instead of dividing by $\hbar$, suppressing the flux entering `events_betaeff.pdf` and their XENONnT limit by $\hbar^2 = 4.33\times 10^{-31}$ and weakening their quoted bound $\log_{10}\beta_{\mathrm{eff}} < -6.9$ by $\log_{10}(1/\hbar) = 15.18\,\mathrm{dex}$ (and `2609.33198` reports $\log_{10}\beta_{\mathrm{eff}} < -3.64$ vs. $-6.91$, exhibiting the same scale). Corrected: **$\log_{10}\beta_{\mathrm{eff}} < -22.00$** (for $n \in \{1/2, 2/3, 1, 2, 3, 4, 6, 10, 50, 200, -4\}$ at $\Lambda = 2.4\,\mathrm{meV}$, $\beta_m = 10^2$).
2. **O'Shea et al. (arXiv:2406.01691, PRD 110, 063027, 2024) and Yuan et al. (arXiv:2511.01655):** both use the Primakoff prefactor $\alpha/(8\pi M_{\mathrm{Pl}}^2)$ (missing a factor of 2 for the two transverse photon polarizations) and `K2 = 8 pi alpha nbar / T` (double-counting Debye screening $\kappa^2$, because `AGSS09/nbar.dat` already equals $\sum_{\mathrm{all}} Z_i^2 n_i$ including electrons, verified against `kappa.dat`). Combined flux underestimate: **$3.33\times$**. Corrected solar $3\%\,L_\odot$ bound: **$\beta_\gamma < 1.004\times 10^9$ ($M_\gamma > 2.425\times 10^9\,\mathrm{GeV}$)** (vs. $\beta_\gamma < 10^{10}$ quoted in arXiv:2406.01691).
3. **Banks, Davis, Visinelli (arXiv:2604.09283, PRD 2026):** (i) omits Primakoff and radiative-zone magnetic production—including them tightens the $3\%\,L_\odot$ bound by **$3.70\,\mathrm{dex}$ ($5{,}055\times$)** at $\mu = 1\,\mathrm{meV}, \beta_m = 10^{15}$ (and by **$1.70\,\mathrm{dex}$ ($50\times$)** even at $\rho_* = 1.5\rho_t$, where $L_P/L_B = 1{,}124$); (ii) states that $\rho_* > \rho_t \approx 0.2\,\mathrm{g\,cm^{-3}}$ guarantees the detector lies in the broken phase, whereas Gran Sasso rock ($\rho_{\mathrm{rock}} \approx 2.7\,\mathrm{g\,cm^{-3}}$) and liquid xenon ($\rho_{\mathrm{Xe}} \approx 2.94\,\mathrm{g\,cm^{-3}}$) are $\sim 14\text{--}15\times$ denser than the tachocline, so for $0.2 < \rho_* < 2.94\,\mathrm{g\,cm^{-3}}$ conformal absorption vanishes ($\phi_0^{\mathrm{Xe}} = 0$) and heavy symmetrons ($\mu \gtrsim \mathrm{keV}$) face a kinematic overburden barrier $m_s(\rho_{\mathrm{rock/Xe}}) = \mu\sqrt{\rho/\rho_* - 1}$; (iii) contains a factor-of-4 normalization mismatch between Eq. (9) and Eq. (17) (Eq. (9) gives $4\times$ the vertex / $16\times$ the rate of Eq. (17); standardized below); (iv) omits the $m_s(\rho_t) < \omega$ threshold/$\mu$-scaling in its high-$\mu$ panels (`keV.pdf`–`GeV.pdf` show the same dashed line $\sim 43$ as `meV.pdf`).
4. **Elder & Sakstein (arXiv:2305.15638, PRD 109, 124007, 2024):** Table I gives $\langle 2s|r^{-2}|2s\rangle = 4/a_0^2$ instead of the exact $1/(4a_0^2)$ (factor 16), and Eq. (24) omits the factor $1/2$ in $\delta V$, replacing $+7/8$ by $+2$ (factor $16/7 = 2.29$). Verified with SymPy: the pure-EM hydrogen $1s$–$2s$ bound shifts from $622.0\,\mathrm{GeV}$ to **$411.4\,\mathrm{GeV}$** ($f = 3/5$, unscreened proton).

*(Note: All observations above concern equations/code in papers we opened and verified directly; they are reported neutrally for reproducibility.)*

---

## 2. Exact Lagrangians, Conventions, and Operator Mapping

Natural units $\hbar = c = k_B = 1$, mostly-plus metric, reduced Planck mass $M_{\mathrm{Pl}} = (8\pi G)^{-1/2} = 2.43536\times 10^{18}\,\mathrm{GeV}$.

*Mapping to the literal problem-statement operators without the conventional $1/4$:* For $\mathcal{L}_{\mathrm{int}} \supset (M_\gamma^{\mathrm{lit}})^{-1}\phi F_{\mu\nu}F^{\mu\nu}$ (chameleon) and $(M_\gamma^{\mathrm{lit}})^{-2}\phi^2 F_{\mu\nu}F^{\mu\nu}$ (symmetron), one simply rescales
$$M_\gamma^{\mathrm{lit}} = 4\, M_\gamma^{\mathrm{soln}} \quad (\text{chameleon}), \qquad M_\gamma^{\mathrm{lit}} = 2\, M_\gamma^{\mathrm{soln}} \quad (\text{symmetron}).$$

### 2.1 Chameleon (inverse power-law, viable $n \neq 1$)
$$\mathcal{L}_{\mathrm{cham}} = -\frac{1}{2}(\partial\phi)^2 - V(\phi) - \frac{\beta_m}{M_{\mathrm{Pl}}}\rho_m\phi - \frac{1}{4}F_{\mu\nu}F^{\mu\nu} - \frac{1}{4 M_\gamma}\phi F_{\mu\nu}F^{\mu\nu} + \frac{1}{M_e^4}\partial_\mu\phi\partial_\nu\phi\, T_e^{\mu\nu},$$
with $M_\gamma \equiv M_{\mathrm{Pl}}/\beta_\gamma$ and $V(\phi) = \Lambda^4 + \Lambda^{4+n}/\phi^n$ (for $n > 0$, $\phi > 0$, $\beta_m > 0$):
$$\phi_{\min}(\rho) = \left(\frac{n M_{\mathrm{Pl}}\Lambda^{4+n}}{\beta_m\rho}\right)^{\frac{1}{n+1}}, \qquad m_{\mathrm{eff}}^2(\rho) = n(n+1)\Lambda^{4+n}\left(\frac{\beta_m\rho}{n M_{\mathrm{Pl}}\Lambda^{4+n}}\right)^{\frac{n+2}{n+1}}.$$

**Viable chameleon powers $n$:**
- **$n > 0$** (any positive real, e.g. $n = 1/2, 2/3, 1, 2, 3, 4, 6, 10, 50, 200$): $V' < 0$, $V'' > 0$, and $m_{\mathrm{eff}}^2 \propto \rho^{(n+2)/(n+1)}$ increases strictly with $\rho$.
- **$n = -p$ with even integer $p \ge 4$** (e.g. $n = -4$, quartic chameleon $V = \frac{\lambda}{4}\phi^4$, where $\lambda = 4$ matches $\Lambda^{4-4}/\phi^{-4} = \phi^4$): bounded below on $\mathbb{R}$, minimum at $\phi_{\min} = -(\beta_m\rho/(p M_{\mathrm{Pl}}\Lambda^{4-p}))^{1/(p-1)} < 0$ for $\beta_m > 0$, and $m_{\mathrm{eff}}^2 \propto \rho^{(p-2)/(p-1)}$ increases strictly with $\rho$.
- Non-viable powers excluded: $n = 0$ (constant), $n = -1$ (linear, no minimum), $n = -2$ (constant mass $2\Lambda^2$, no density dependence), $n \in (-2, 0)$ (either $V'' < 0$ or mass decreases with $\rho$), odd negative $n = -3, -5, \dots$ (unbounded below for $\phi < 0$).

### 2.2 $\mathbb{Z}_2$-Symmetric Symmetron
$$\mathcal{L}_{\mathrm{sym}} = -\frac{1}{2}(\partial\phi)^2 - \left(-\frac{1}{2}\mu^2\phi^2 + \frac{1}{4}\lambda\phi^4\right) - \frac{\beta_m}{2 M_{\mathrm{Pl}}^2}\rho_m\phi^2 - \frac{1}{4}F_{\mu\nu}F^{\mu\nu} - \frac{1}{4 M_\gamma^2}\phi^2 F_{\mu\nu}F^{\mu\nu} + \frac{1}{M_e^4}\partial_\mu\phi\partial_\nu\phi\, T_e^{\mu\nu}.$$
With $\rho_* = \mu^2 M_{\mathrm{Pl}}^2 / \beta_m$, the classical background VEV and mass are
$$\phi_0(\rho) = \frac{\mu}{\sqrt{\lambda}}\sqrt{1 - \frac{\rho}{\rho_*}}\,\Theta(\rho_* - \rho), \qquad m_s^2(\rho) = \begin{cases} 2\mu^2(1 - \rho/\rho_*), & \rho < \rho_*,\\ \mu^2(\rho/\rho_* - 1), & \rho > \rho_*.\end{cases}$$
Expanding $\phi = \phi_0 + \delta\phi$ gives the linearized photon operator $-\frac{\phi_0}{2 M_\gamma^2}\delta\phi F^2$, so the exact correspondence to the chameleon coupling is
$$\frac{1}{M_\gamma^{\mathrm{eff}}(\rho)} = \frac{2\phi_0(\rho)}{M_\gamma^2}, \qquad \beta_\gamma^{\mathrm{cham,eff}}(\rho) = \frac{2 M_{\mathrm{Pl}}\phi_0(\rho)}{M_\gamma^2}.$$
**Mapping to Banks, Davis, Visinelli (arXiv:2604.09283, BDV):** Eq. (17) of BDV uses the interaction vertex $(\beta_\gamma^{\mathrm{BDV}}\phi_0/M_{\mathrm{Pl}}^2)\mathbf{B}\cdot(\nabla\phi\times\mathbf{A})$, which matches our canonical $-\frac{1}{4 M_\gamma^2}\phi^2 F^2$ under
$$\beta_\gamma^{\mathrm{BDV}} = \frac{2 M_{\mathrm{Pl}}^2}{M_\gamma^2} \quad \Longleftrightarrow \quad M_\gamma = \frac{M_{\mathrm{Pl}}}{\sqrt{\tfrac{1}{2}(\beta_\gamma^{\mathrm{BDV}}/\sqrt{\lambda})\sqrt{\lambda}}}.$$
(Note: BDV Eq. (9) writes $+\frac{\beta_\gamma\phi^2}{2 M_{\mathrm{Pl}}^2}F^2$, whose expansion would produce a factor of $4$ larger vertex than Eq. (17), i.e. $16\times$ larger rate; we anchor to Eq. (17) for direct comparison with BDV's plots and report $M_\gamma$ in GeV using our canonical $-\frac{1}{4 M_\gamma^2}\phi^2 F^2$.)

---

## 3. Validation Against Published Benchmarks

| Benchmark | Published / Analytic | Our `chameleon_bounds.py` / `symmetron_bounds.py` | Agreement / Finding |
|---|---|---|---|
| Solar axion ($g_{a\gamma}=10^{-10}\,\mathrm{GeV}^{-1}$, $m=0$) | $L_a/L_\odot \simeq 1.85\times 10^{-3}$, $\Phi \simeq 3.75\times 10^{11}\,\mathrm{cm^{-2}s^{-1}}$ | $L/L_\odot = 1.754\times 10^{-3}$, $\Phi = 3.578\times 10^{11}\,\mathrm{cm^{-2}s^{-1}}$ | 5% (AGSS09 vs. newer solar models / heavy elements) |
| Yuan+ 2511.01655 XENONnT ($n=1$, $\Lambda=2.4\,\mathrm{meV}$, $\beta_e=10$) | $\log_{10}\beta_{\mathrm{eff}} < -6.9$ | Buggy $P$ + $\times\hbar$: $-6.578$; Buggy $P$ + $/\hbar$: $-21.759$; **Exact: $-22.002$** | Reproduces $\hbar$-bugged value within $0.32\,\mathrm{dex}$; exact Primakoff is $3.3345\times$ larger than buggy $P$ |
| HB star cooling (Ayala+ 2014, $m=0$) | $g_{a\gamma} < 6.6\times 10^{-11}\,\mathrm{GeV}^{-1}$ | Central $\epsilon<10\,\mathrm{erg\,g^{-1}s^{-1}}$: $3.41\times 10^{-11}$; at $6.6\times 10^{-11}$: $\epsilon_{\mathrm{core}} = 37.39\,\mathrm{erg\,g^{-1}s^{-1}}$ | Core-profile calibration factor anchored to Ayala+ 2014 |
| RG tip suppression ($\rho=10^6\,\mathrm{g\,cm^{-3}}, T=8.6\,\mathrm{keV}, \omega_p=18.0\,\mathrm{keV}$) | Strongly suppressed vs. HB | $\epsilon_{\mathrm{RG}}/\epsilon_{\mathrm{HB}} = 2.743\times 10^{-2}$ | Confirms HB dominates over RG tip |
| Hydrogen $1s$–$2s$ ($n=1$, $\Lambda=2.4\,\mathrm{meV}$, $\beta_m=10^3$) | Elder & Sakstein (2305.15638) Fig. 1: $M_\gamma/M_{\mathrm{Pl}} \approx 10^{-15.6}$ ($\sim 612\,\mathrm{GeV}$) | With ES coeff. $+2$: $622.0\,\mathrm{GeV}$; **Corrected $+7/8$: $411.4\,\mathrm{GeV}$** | Exact SymPy check: $\langle 2s\|r^{-2}\|2s\rangle = 1/(4a_0^2)$ |
| Symmetron tachocline $3\%\,L_\odot$ ($\mu=1\,\mathrm{meV}, \beta_m=10^{15}$) | BDV (2604.09283) `meV.pdf`: $\log_{10}(\beta_\gamma^{\mathrm{BDV}}/\sqrt{\lambda}) \approx 43.0$ | BDV tachocline mode: $43.092$ | Matches BDV within $0.1\,\mathrm{dex}$ |
| Symmetron $\gamma\gamma\to\phi\phi$ ($T=1\,\mathrm{keV}, \omega_p=m_s=0$, MB) | Analytic $Q_{\mathrm{MB}} M_\gamma^4 = \frac{6}{\pi^5}T^9 = 1.960658\times 10^{25}\,\mathrm{eV}^9$ | Numeric Laguerre-Legendre: $1.960658\times 10^{25}$ | Rel. error $2.18\times 10^{-13}$ (BE/MB = $1.1223$) |

Also verified: for $n=1$ vs. `2103.15834` (Paper I, Vagnozzi et al. 2021), their tachocline-only XENON1T best fit is $\log_{10}(\beta_\gamma(\mathrm{keV}/M_e)^4) \simeq -4.5$, i.e. $\log_{10}\beta_{\mathrm{eff}} \simeq -16.5$ in eV units. Upgrading from tachocline to full-Sun Primakoff raises the keV flux by $\sim 10^{10}$, moving $\log_{10}\beta_{\mathrm{eff}}$ *down* from $-16.5$ to **$-22.00$**, completely consistent with our independent derivation.

---

## 4. Part A: Viable $n \neq 1$ Inverse-Power-Law Chameleons

### 4.1 Production, Detection, and Auxiliary Bounds
- **Solar luminosity ($L_\phi/L_\odot \le 0.03$):** Corrected transverse Primakoff ($\alpha/(4\pi M_{\mathrm{Pl}}^2)$, exact `kappa.dat`, 64-pt Gauss-Legendre $\mathcal{I}(u,v)$) plus full quadrupolar bulk magnetic field (`mid` profile: $B_{\mathrm{rad}}=1600\,\mathrm{T}, B_{\mathrm{tach}}=27\,\mathrm{T}, B_{\mathrm{conv}}=3.5\,\mathrm{T}$, exact angular average $\langle 9\cos^2\vartheta\sin^2\vartheta\rangle\langle\sin^2(\mathbf{k},\mathbf{B})\rangle = 4/5$).
- **XENONnT electron recoil (PRL 129, 161805, 2022):** 29 bins ($1.5\text{--}29.5\,\mathrm{keV}$, 1.16 tonne·yr), one-sided 95% C.L. profile likelihood ($\Delta\chi^2 = 2.7055$, cross-checked with binned Poisson deviance and skew-Gaussian resolution).
- **HB star cooling:** $\rho_{\mathrm{HB}} = 10^4\,\mathrm{g\,cm^{-3}}, T_{\mathrm{HB}} = 8.6\,\mathrm{keV}, Y = 1$ ($\omega_p = 2.04\,\mathrm{keV}, \kappa = 27.20\,\mathrm{keV}$), profile-calibrated to Ayala et al. (2014) $g_{a\gamma} < 6.6\times 10^{-11}\,\mathrm{GeV}^{-1}$ ($\epsilon_{\mathrm{core}} = 37.39\,\mathrm{erg\,g^{-1}s^{-1}}$; uncalibrated central $\epsilon < 10\,\mathrm{erg\,g^{-1}s^{-1}}$ gives $M_\gamma > 2.93\times 10^{10}\,\mathrm{GeV}$, nearly $2\times$ tighter).
- **CAST 2018 GridPix recast (arXiv:1808.00066):** flux-and-coherence-reweighted recast over $0.2\text{--}10\,\mathrm{keV}$ anchored to CAST's published tachocline limit $\beta_\gamma < 5.7\times 10^{10}$ ($B_{\mathrm{tach}}=10\,\mathrm{T}, \Delta r=0.01 R_\odot$), including $\operatorname{sinc}^2(m_{\mathrm{vac}}^2 L/(4\omega))$ with $L=9.26\,\mathrm{m}$ and cavity floor $m_{\mathrm{vac}} \ge (\xi R_{\mathrm{bore}})^{-1}$ ($R_{\mathrm{bore}}=2.15\,\mathrm{cm}$), plus $m_{\mathrm{core}} < T_{\mathrm{core}}$ and $m_{\mathrm{Pb}} < 5\,\mathrm{keV}$.
- **Hydrogen $1s$–$2s$ spectroscopy:** corrected formula $\Delta E_{2s}-\Delta E_{1s} = (\frac{3}{4}\frac{m_e}{M a_0} + \frac{7}{8}\frac{\alpha}{M_\gamma a_0^2})\frac{1}{4\pi}(\lambda_s\frac{m_p}{M} - f(\lambda_s)\frac{\alpha}{M_\gamma R_p})$, $|\Delta E_{1-2}|/E_{1-2} < 4.2\times 10^{-15}$, $R_{\mathrm{vac}}=1\,\mathrm{mm}, \rho_{\mathrm{vac}}=10^{-18}\,\mathrm{g\,cm^{-3}}$.
- **Electron $g-2$**, **GammeV-CHASE** ($M_\gamma > 2\times 10^{-12} M_{\mathrm{Pl}} = 4.87\times 10^6\,\mathrm{GeV}$ when $m_{\mathrm{vac}} < 2.33\,\mathrm{eV} < m_{\mathrm{wall}}$), and **starlight polarization** ($M_\gamma > 1.1\times 10^9\,\mathrm{GeV}$ when $m_{\mathrm{MW}} < 1.3\times 10^{-11}\,\mathrm{eV}$, environment-dependent).

### 4.2 Benchmark Exclusion Table ($\beta_m = 10^2$; $n=-4$ uses $\lambda=4$, $V=\phi^4$)

Note on fifth-force windows: for $n=1, \Lambda=2.4\,\mathrm{meV}$, `data/AI_n.csv`, `TP_n.csv`, `LFS_n.csv` give AI $\beta_m \lesssim 343$, TB $\beta_m \gtrsim 16.5$, and LFS excluding up to $529$; for $n=4$, AI relaxes to $\beta_m \lesssim 2{,}728$, TB to $\beta_m \gtrsim 11.6$, and LFS does not apply, so $\beta_m = 10^2$ lies squarely inside the $n=4$ allowed fifth-force window.

| $\Lambda$ | $n$ | $m_{\mathrm{core}}$ [eV] | Solar $3\%\,L_\odot$ $M_\gamma>$ [GeV] | HB cooling $M_\gamma>$ [GeV] | CAST recast $M_\gamma>$ [GeV] | XENONnT $\log_{10}\beta_{\mathrm{eff}}<$ | H $1s$–$2s$ $M_\gamma>$ [GeV] | GammeV active |
|---|---|---|---|---|---|---|---|---|
| $2.4\,\mathrm{meV}$ | $1/2$ | $2.02$ | $2.425\times 10^9$ | $1.515\times 10^{10}$ | $3.177\times 10^9$ | $-22.002$ | $411.4$ | No |
| $2.4\,\mathrm{meV}$ | $2/3$ | $1.49$ | $2.425\times 10^9$ | $1.515\times 10^{10}$ | $3.177\times 10^9$ | $-22.002$ | $411.4$ | No |
| $2.4\,\mathrm{meV}$ | $1$ | $0.987$ | $2.425\times 10^9$ | $1.515\times 10^{10}$ | $3.177\times 10^9$ | $-22.002$ | $411.4$ | No |
| $2.4\,\mathrm{meV}$ | $2$ | $0.573$ | $2.425\times 10^9$ | $1.515\times 10^{10}$ | $3.177\times 10^9$ | $-22.002$ | $411.4$ | No |
| $2.4\,\mathrm{meV}$ | $3$ | $0.473$ | $2.425\times 10^9$ | $1.515\times 10^{10}$ | $3.177\times 10^9$ | $-22.002$ | $411.4$ | No |
| $2.4\,\mathrm{meV}$ | $4$ | $0.437$ | $2.425\times 10^9$ | $1.515\times 10^{10}$ | $3.177\times 10^9$ | $-22.002$ | $411.4$ | No |
| $2.4\,\mathrm{meV}$ | $6$ | $0.421$ | $2.425\times 10^9$ | $1.515\times 10^{10}$ | $3.177\times 10^9$ | $-22.002$ | $411.4$ | No |
| $2.4\,\mathrm{meV}$ | $10$ | $0.444$ | $2.425\times 10^9$ | $1.515\times 10^{10}$ | $3.177\times 10^9$ | $-22.002$ | $411.4$ | No |
| $2.4\,\mathrm{meV}$ | $50$ | $0.780$ | $2.425\times 10^9$ | $1.515\times 10^{10}$ | $3.177\times 10^9$ | $-22.002$ | $411.4$ | No |
| $2.4\,\mathrm{meV}$ | $200$ | $1.50$ | $2.425\times 10^9$ | $1.515\times 10^{10}$ | $3.177\times 10^9$ | $-22.002$ | $411.4$ | No |
| any ($V=\phi^4$) | $-4$ | $0.0652$ | $2.425\times 10^9$ | $1.515\times 10^{10}$ | $3.177\times 10^9$ | $-22.002$ | $411.4$ | No |
| $1\,\mu\mathrm{eV}$ | $1/2, 2/3, 1$ | $\ge 1.66\times 10^4$ | trapped | trapped | trapped | — | $411.4$ | **Yes** ($4.87\times 10^6$) |
| $1\,\mu\mathrm{eV}$ | $2$ | $1.38\times 10^3$ | trapped | $1.115\times 10^{10}$ | trapped | — | $411.4$ | **Yes** ($4.87\times 10^6$) |
| $1\,\mu\mathrm{eV}$ | $3$ | $429$ | $8.606\times 10^9$ (res.) | $1.489\times 10^{10}$ | $7.722\times 10^9$ | $-22.153$ | $411.4$ | **Yes** ($4.87\times 10^6$) |
| $1\,\mu\mathrm{eV}$ | $4$ | $221$ | $2.432\times 10^9$ | $1.510\times 10^{10}$ | $3.191\times 10^9$ | $-22.002$ | $411.4$ | **Yes** ($4.87\times 10^6$) |
| $1\,\mu\mathrm{eV}$ | $6$ | $109$ | $2.426\times 10^9$ | $1.514\times 10^{10}$ | $3.179\times 10^9$ | $-22.002$ | $411.4$ | **Yes** ($4.87\times 10^6$) |
| $1\,\mu\mathrm{eV}$ | $10$ | $62.8$ | $2.426\times 10^9$ | $1.515\times 10^{10}$ | $3.177\times 10^9$ | $-22.002$ | $411.4$ | **Yes** ($4.87\times 10^6$) |

*(Omitted rows at $\Lambda = 1\,\mu\mathrm{eV}, \beta_m = 10^2$: $n=50, 200$ are trapped in both Sun and HB core; see `results/chameleon_results.json`.)*

For $n=-4$, $V = (\lambda/4)\phi^4$ at $\beta_m=10^2$ stays in the massless plateau across $\lambda \in [10^{-16}, 4]$ ($m_{\mathrm{core}} = 1.11\times 10^{-4}\text{--}6.52\times 10^{-2}\,\mathrm{eV}$, $m_{\mathrm{HB}} = 4.51\times 10^{-4}\text{--}0.264\,\mathrm{eV}$).

**Escape cutoffs in $\beta_m$ (showing complementarity between HB, Sun, GammeV, and H $1s$–$2s$):**
- $\Lambda = 2.4\,\mathrm{meV}$: HB / Sun cut off at $\beta_m \sim (1.0\times 10^5, 3.2\times 10^5)$ for $n=1/2$, $(3.2\times 10^5, 3.2\times 10^6)$ for $n=1$, $(3.2\times 10^6, 3.2\times 10^7)$ for $n=2$, $(3.2\times 10^7, 1.0\times 10^8)$ for $n=4$, and never in $[1, 10^{14}]$ for $n=-4$. (Between $\beta_m^{\mathrm{HB}}$ and $\beta_m^{\mathrm{Sun}}$, the Sun/CAST constrain $M_\gamma$ where HB is screened!)
- $\Lambda = 1\,\mu\mathrm{eV}$: $n$-independence breaks sharply—$n=1/2$ is trapped even at $\beta_m=1$; $n=2$ cuts off at $\beta_m \sim (32, 100)$; $n=4$ at $\beta_m \sim (10^3, 3.2\times 10^3)$—leaving **GammeV-CHASE** ($M_\gamma > 4.87\times 10^6\,\mathrm{GeV}$) and **H $1s$–$2s$** ($M_\gamma > 411\,\mathrm{GeV}$, rising to $\sim 5\times 10^4\,\mathrm{GeV}$ at $\beta_m=10^{14}$) covering the high-$\beta_m$ regime!
- **Resonance spikes:** When $m_{\mathrm{core}} \sim 416\text{--}640\,\mathrm{eV}$, $m_{\mathrm{eff}}(r_{\mathrm{res}}) = \omega_p(r_{\mathrm{res}})$ causes resonant magnetic conversion (e.g. $M_\gamma^{\mathrm{sol}}$ spikes to $7.2\times 10^9$ at $n=1/2$, $6.5\times 10^9$ at $n=4$, $8.6\times 10^9$ at $1\,\mu\mathrm{eV}, n=3$). Because these spikes depend on the radiative-zone magnetic field ($B_{\mathrm{rad}} \in [200, 3000]\,\mathrm{T}$), we quote the Primakoff-only baseline $M_\gamma > 2.42\times 10^9\,\mathrm{GeV}$ as the robust, $B$-independent bound.
- **Note on H $1s$–$2s$ matter dominance:** at $\beta_m = 10^3$ and $M_\gamma \sim 411\,\mathrm{GeV}$, $M_\gamma/M \ll 10^{-4}$ (`valid_matter_dom = False`), meaning the photon $F^2$ term dominates the proton core effective potential (a full coupled nonlinear BVP solution inside the proton is flagged as a caveat, matching Elder & Sakstein's regime).

### 4.3 Breaking the $M_\gamma$–$M_e$ Degeneracy and Trapping Ceilings
XENONnT electron recoil constrains $\beta_{\mathrm{eff}} = \beta_\gamma (\mathrm{eV}/M_e)^4 < 10^{-22.002}$ ($M_\gamma M_e^4 > 2.446\times 10^{40}\,\mathrm{GeV\cdot eV^4}$ for $n=2, 4, -4$, $\Lambda = 2.4\,\mathrm{meV}$, $\beta_m = 10^2$). Breaking this degeneracy with $M_e$-independent bounds yields:
- **XENONnT + HB cooling** ($\beta_\gamma < 1.61\times 10^8$): **$M_e > 35.6\,\mathrm{MeV}$**
- **XENONnT + CAST 2018 recast** ($\beta_\gamma < 7.67\times 10^8$): **$M_e > 52.7\,\mathrm{MeV}$**
- **XENONnT + Solar $3\%\,L_\odot$** ($\beta_\gamma < 1.004\times 10^9$): **$M_e > 56.4\,\mathrm{MeV}$**
- **XENONnT + CAST 2018 published** ($\beta_\gamma < 5.7\times 10^{10}$): **$M_e > 155\,\mathrm{MeV}$** (vs. $25.1\,\mathrm{keV}$ in arXiv:2511.01655)
- **XENONnT + LHC ($M_e > 650\,\mathrm{GeV}$):** $\beta_\gamma < 1.78\times 10^{25}$ (**invalid** as a free-streaming bound because it exceeds the solar Primakoff trapping ceiling!).
- **Self-contained conformal breaking in XENONnT ($M_e \to \infty$):** for $n=4, \Lambda=2.4\,\mathrm{meV}$, conformal absorption alone gives $M_\gamma > 219\,\mathrm{GeV}$ at $\beta_e = 10^2$ and $M_\gamma > 2.19\times 10^4\,\mathrm{GeV}$ at $\beta_e = 10^4$ (while $\beta_e \ge 10^8$ is trapped in the solar core).

**Trapping ceilings ($\tau = 1$) & backreaction:**
- Solar Primakoff back-conversion ($\omega = 3\,\mathrm{keV}$): $\beta_\gamma = 4.03\times 10^{15}$ ($M_\gamma = 604\,\mathrm{GeV}$).
- HB Primakoff back-conversion ($\omega = 3 T_{\mathrm{HB}} = 25.8\,\mathrm{keV}$): $\beta_\gamma = 5.70\times 10^{14}$ ($M_\gamma = 4.27\,\mathrm{TeV}$).
- Disformal absorption ($\omega = 3\,\mathrm{keV}$): $M_e = 1.70\,\mathrm{MeV}$ (Sun), $M_e = 242\,\mathrm{keV}$ ($1.4\,\mathrm{km}$ Gran Sasso rock). All three combined $M_e$ lower limits above ($35.6\text{--}155\,\mathrm{MeV}$) are safely free-streaming.
- Magnetic backreaction ($\beta_\gamma B_{\mathrm{rad}}^2/2 = \beta_m \rho$ at $r=0.3 R_\odot, B_{\mathrm{rad}}=3000\,\mathrm{T}$): $\beta_\gamma = 3.03\times 10^8$ at $\beta_m = 1$ (marginally below $1.004\times 10^9$ for extreme $B_{\mathrm{rad}}$, but $6.8\times 10^{10}$ for $B_{\mathrm{low}}=200\,\mathrm{T}$ and $3.03\times 10^{10}$ at $\beta_m = 100$).

See [chameleon_Mgamma_vs_betam.png](figures/chameleon_Mgamma_vs_betam.png) and [chameleon_degeneracy_Mgamma_Me.png](figures/chameleon_degeneracy_Mgamma_Me.png).

---

## 5. Part B: $\mathbb{Z}_2$-Symmetric Symmetrons

### 5.1 Broken-Phase Linear Bounds ($\beta_\gamma^{\mathrm{BDV}}/\sqrt{\lambda} = 2 M_{\mathrm{Pl}}^2 / (\sqrt{\lambda} M_\gamma^2)$)

| $\mu$ | $\beta_m$ | $\rho_*/\rho_t$ | BDV tach. $3\%\,L_\odot$ | **Full-Sun $3\%\,L_\odot$** | **HB Primakoff** | **CAST recast** | **H $1s$–$2s$** | **XENONnT ($M_e=1\,\mathrm{MeV}$)** | $M_\gamma$ [GeV] ($\lambda=1$, full-Sun) | SN1987A $\gamma\gamma\to\phi\phi$ $M_\gamma>$ [GeV] |
|---|---|---|---|---|---|---|---|---|---|---|
| $0.1\,\mathrm{meV}$ | $9.1\times 10^{21}$ | $7.6\times 10^6$ | $44.09$ | **$40.39$** | **$39.59$** | $40.27$ | cavity off | $33.38$ | $0.022$ | $2.59\times 10^3$ |
| $0.1\,\mathrm{meV}$ | $4.6\times 10^{28}$ | $1.5$ | $44.33$ | **$42.63$** | screened | $41.21$ | cavity off | $36.52$ | $0.002$ | $2.59\times 10^3$ |
| $1\,\mathrm{meV}$ | $9.1\times 10^{23}$ | $7.6\times 10^6$ | $43.09$ | **$39.39$** | **$38.59$** | $39.27$ | $46.16$ | $32.38$ | $0.070$ | $2.59\times 10^3$ |
| $1\,\mathrm{meV}$ | $4.6\times 10^{30}$ | $1.5$ | $43.33$ | **$41.63$** | screened | $40.21$ | $46.16$ | $35.52$ | $0.005$ | $2.59\times 10^3$ |
| $1\,\mathrm{eV}$ | $9.1\times 10^{29}$ | $7.6\times 10^6$ | $40.09$ | **$36.39$** | **$35.59$** | $38.20$ | $43.16$ | $29.38$ | $2.202$ | $2.59\times 10^3$ |
| $1\,\mathrm{eV}$ | $4.6\times 10^{36}$ | $1.5$ | $40.33$ | **$38.63$** | screened | $39.48$ | $43.16$ | $32.52$ | $0.167$ | $2.53\times 10^3$ |
| $1\,\mathrm{keV}$ | $9.1\times 10^{35}$ | $7.6\times 10^6$ | $42.25$ | **$33.42$** | **$32.59$** | $38.21$ | $40.16$ | $26.39$ | $66.77$ | $2.58\times 10^3$ |
| $1\,\mathrm{keV}$ | $4.6\times 10^{42}$ | $1.5$ | $41.56$ | **$35.92$** | screened | blocked | $40.35$ | $30.59$ | $3.776$ | blocked |
| $1\,\mathrm{MeV}$ | $9.1\times 10^{41}$ | $7.6\times 10^6$ | kinematic off | kinematic off | $63.47$ | blocked | **$37.35$** | blocked | — | blocked |
| $1\,\mathrm{GeV}$ | $9.1\times 10^{47}$ | $7.6\times 10^6$ | kinematic off | kinematic off | screened | blocked | **$34.35$** | blocked | — | blocked |

Columns `BDV tach.` through `XENONnT` report $\log_{10}(\beta_\gamma^{\mathrm{BDV}}/\sqrt{\lambda})$ upper limits.

**Key findings for symmetrons:**
1. **Primakoff dominates everywhere in the broken Sun:** even when $\rho_* = 1.5\rho_t$ (so only the tachocline and outer convective zone are in the broken phase), Primakoff exceeds magnetic conversion by $L_P/L_B = 1{,}124$, tightening the solar $3\%\,L_\odot$ bound by $1.70\,\mathrm{dex}$ ($50\times$). When $\rho_* \gg \rho_{\mathrm{core}}$, the gain is **$3.70\,\mathrm{dex}$ ($5{,}055\times$)**.
2. **Detector/overburden screening correction:** for $\rho_t \approx 0.2 < \rho_* < \rho_{\mathrm{Xe}} \approx 2.94\,\mathrm{g\,cm^{-3}}$ (highlighted gray band in [symmetron_bounds_vs_betam.png](figures/symmetron_bounds_vs_betam.png)), liquid xenon and Gran Sasso rock restore $\mathbb{Z}_2$ symmetry ($\phi_0^{\mathrm{Xe}} = 0$), killing conformal absorption completely (only disformal absorption survives) and blocking heavy symmetrons ($\mu \gtrsim \mathrm{keV}$) kinematically whenever $m_s(\rho_{\mathrm{rock/Xe}}) > \omega$.
3. **Unbroken-phase pair production ($\gamma\gamma \to \phi\phi$):** scales as $M_\gamma^{-4}$, completely **independent of $\lambda$ and $\beta_m$** (requiring only $m_s(\rho) \ll T$; vertex $(-2i/M_\gamma^2)[(k_1\cdot k_2)g^{\mu\nu}-k_2^\mu k_1^\nu]$, giving $\sum_{\mathrm{pol}}|\mathcal{M}|^2 = 2s^2/M_\gamma^4$ in the massless limit, with a CM-frame transverse-polarization approximation for $\omega_p \neq 0$). At $\mu = 1\,\mathrm{meV}$ (and up to $\mu \lesssim 1\,\mathrm{keV}$ in core-broken regions):
   - Solar $3\%\,L_\odot$: $M_\gamma > 31.0\,\mathrm{GeV}$
   - HB cooling ($\epsilon < 10\,\mathrm{erg\,g^{-1}s^{-1}}$): $M_\gamma > 365\,\mathrm{GeV}$
   - SN1987A ($\epsilon < 10^{19}\,\mathrm{erg\,g^{-1}s^{-1}}$ at $\rho=3\times 10^{14}\,\mathrm{g\,cm^{-3}}, T=30\,\mathrm{MeV}, \omega_p=9\,\mathrm{MeV}$): free-streaming excluded window **$M_\gamma \in [413\,\mathrm{GeV},\, 2.59\,\mathrm{TeV}]$** (trapping edge $\tau_{\mathrm{SN}} = 1$ at $413\,\mathrm{GeV}$ from Compton-like scattering $\phi\gamma\to\phi\gamma$, $\sigma = s/(48\pi M_\gamma^4)$, dominating over $\phi\phi\to\gamma\gamma$ since $n_\phi \ll n_\gamma$; $M_\gamma \gg T_{\mathrm{SN}}$, so the EFT is valid!).
   For $\lambda = 1$ and $\mu \le 1\,\mathrm{keV}$, this $\gamma\gamma \to \phi\phi$ bound **beats** the linear broken-phase solar/HB bounds by $1.6\text{--}5.1$ orders of magnitude in $M_\gamma$!
4. **Photon–electron degeneracy breaking** ($\mu = 1\,\mathrm{meV}$; both $\beta_m = 10^{15}$ and $\beta_m = 9.1\times 10^{23}$ lie deep in the core-broken plateau $\rho_*/\rho_{\mathrm{core}} \gg 1$ and agree to 4 significant digits; full-Sun XENONnT gives $\log_{10}[(\beta_\gamma^{\mathrm{BDV}}/\sqrt{\lambda})(\mathrm{eV}/M_e)^4] < 8.385$):
   - Full-Sun XENONnT + Full-Sun $3\%\,L_\odot$: $M_e > 56.4\,\mathrm{MeV}$, $M_\gamma(\lambda=1) > 0.070\,\mathrm{GeV}$
   - Full-Sun XENONnT + CAST recast: $M_e > 52.7\,\mathrm{MeV}$, $M_\gamma(\lambda=1) > 0.080\,\mathrm{GeV}$
   - Full-Sun XENONnT + HB Primakoff: $M_e > 35.7\,\mathrm{MeV}$, $M_\gamma(\lambda=1) > 0.174\,\mathrm{GeV}$
   - Exact physical cross-check: in the massless core-broken limit, all three $M_e$ lower limits match the chameleon values ($56.36, 52.68, 35.65\,\mathrm{MeV}$) to $<0.1\%$!
5. **Radiative stability** (BDV Eq. (30): $\beta_m/\sqrt{\lambda} \lesssim 10^{43}$ in the solar core): $\mu = 1\,\mathrm{meV}$ ($\beta_m^{\max}=6.9\times 10^{30}$) is stable for $\lambda \ge 10^{-24}$; $\mu = 1\,\mathrm{eV}$ ($\beta_m^{\max}=6.9\times 10^{36}$) for $\lambda \ge 10^{-12}$; $\mu = 1\,\mathrm{keV}$ ($\beta_m^{\max}=6.9\times 10^{42}$) requires $\lambda \gtrsim 10^{-1}$; $\mu = 1\,\mathrm{MeV}$ ($\beta_m^{\max}=6.9\times 10^{48}$) requires tuning near $\beta_m^{\max}$.

See [symmetron_bounds_vs_betam.png](figures/symmetron_bounds_vs_betam.png) and [symmetron_degeneracy_Mgamma_Me.png](figures/symmetron_degeneracy_Mgamma_Me.png).

---

## 6. Convergence and Sensitivity Tables

### 6.1 Numerical Grid Convergence (including one finer resolution beyond relied-upon)

| Grid $(N_r, N_\omega, n_{\mathrm{GL}}, N_{E_{\mathrm{true}}})$ | Cham. $n=2$ $\beta_\gamma^{\mathrm{sol}}$ | Cham. $n=2$ $M_\gamma^{\mathrm{sol}}$ [GeV] | Cham. $\log_{10}\beta_{\mathrm{eff}}$ | Sym. $1\,\mathrm{meV}$ $\log_{10}(\beta_\gamma^{\mathrm{BDV}}/\sqrt{\lambda})$ |
|---|---|---|---|---|
| $(100, 150, 64, 200)$ | $1.003589\times 10^9$ | $2.426650\times 10^9$ | $-22.00216$ | $39.38813$ |
| $(200, 200, 64, 300)$ | $1.004207\times 10^9$ | $2.425157\times 10^9$ | $-22.00185$ | $39.38839$ |
| **$(400, 300, 64, 400)$ (relied)** | **$1.004201\times 10^9$** | **$2.425173\times 10^9$** | **$-22.00191$** | **$39.38839$** |
| $(800, 500, 64, 600)$ | $1.004315\times 10^9$ | $2.424897\times 10^9$ | $-22.00187$ | $39.38843$ |
| $(1968_{\mathrm{raw}}, 800, 128, 800)$ (finer) | $1.004322\times 10^9$ | $2.424880\times 10^9$ | $-22.00187$ | $39.38844$ |

Relative shift from relied-upon $(400, 300, 64, 400)$ to finest $(1968, 800, 128, 800)$: **$0.012\%$** in $M_\gamma^{\mathrm{sol}}$, **$0.00004\,\mathrm{dex}$** in $\log_{10}\beta_{\mathrm{eff}}$, and **$0.00005\,\mathrm{dex}$** in symmetron $\log_{10}(\beta_\gamma^{\mathrm{BDV}}/\sqrt{\lambda})$.

### 6.2 Systematic Sensitivity ($n=2, \Lambda=2.4\,\mathrm{meV}, \beta_m=10^2$)
- **Solar $B$-field profile** ($L_B/L_P = 9.04\times 10^{-5}$ low, $5.79\times 10^{-3}$ mid, $2.04\times 10^{-2}$ high): $M_\gamma^{\mathrm{sol}}$ moves from $2.418\times 10^9\,\mathrm{GeV}$ ($B=0$/low) to $2.425\times 10^9$ (mid) to $2.443\times 10^9$ (high)—only $1.0\%$.
- **Solar luminosity fraction:** $1\%$ gives $\beta_\gamma < 5.798\times 10^8$, $3\%$ gives $1.004\times 10^9$, $10\%$ gives $1.833\times 10^9$ (mid $B$).
- **XENONnT likelihood & resolution:** Gaussian $\chi^2$ gives $-22.0019$ ($\chi^2_{\min}=24.06$, 29 bins), skew-Gaussian $\chi^2$ gives $-22.0098$, binned Poisson deviance gives $-21.8764$ ($\Delta = 0.13\,\mathrm{dex}$); $B=0$ vs. $B_{\mathrm{high}}$ moves it by $0.0005\,\mathrm{dex}$.

---

## 7. Exact Scope, Caveats, and Remaining Open Items

- **Disformal detection kinematics caveat:** following Vagnozzi et al. (2103.15834 Appendix C, Eq. (694)), Yuan et al. (2511.01655), and BDV (2604.09283), we use $\sigma_{\phi e,\mathrm{dis}} = m_e^2\omega^4/(8\pi^2 M_e^8)$ and identify $E_R \simeq \omega$. In reality, $\phi(k) + e(p) \to \phi(k') + e(p')$ with $k' \approx k$ transfers $E_R \le 2\omega^2/m_e \approx 0.035\,\mathrm{keV}$ to a free electron at rest; keV transfers rely on the high-momentum tail of bound xenon electrons. A dedicated atomic ionization form-factor calculation of $\partial_\mu\phi\partial_\nu\phi T_e^{\mu\nu}$ remains open and would weaken the $M_e$ limits relative to the published formula.
- **Longitudinal plasmons:** omitted here (as in 2406.01691, 2511.01655, 2609.33198, and 2604.09283). Including them would strictly add positive production flux and tighten the bounds.
- **CAST recast:** anchored to CAST 2018's published tachocline limit rather than an unbinned refit of raw GridPix events/efficiency arrays.
- **SN1987A pair production:** single-zone core estimate ($T=30\,\mathrm{MeV}, \rho=3\times 10^{14}\,\mathrm{g\,cm^{-3}}, \omega_p=9\,\mathrm{MeV}, R=10\,\mathrm{km}$); full radial profile and scalar-sphere cooling below $413\,\mathrm{GeV}$ remain open.
- **Hydrogen $1s$–$2s$ nonlinear regime:** at $M_\gamma/M \ll 10^{-4}$ the photon term dominates the proton interior potential; solving the full nonlinear coupled chameleon/symmetron ODE inside the proton (with realistic Skyrmion/charge distributions) remains open.
- **Solar model & $B$-field uncertainties:** uses static AGSS09; switching solar models shifts Primakoff fluxes by $\sim 5\text{--}15\%$. Resonant spikes near $m_{\mathrm{core}} \sim 0.4\text{--}0.6\,\mathrm{keV}$ depend on the poorly known radiative-zone field.
- **XENONnT ionization-only (S2-only):** we did not re-analyze the 2026 S2-only dataset (2609.33198) at response-matrix level; we only note its reported $-3.64$ vs. $-6.91$ offset mirrors the $\hbar$-inversion scale in 2511.01655.
- **Not claimed:** fifth-force/Eöt-Wash/levitated/Casimir curves are not recomputed for arbitrary $n$ beyond quoting the public CSVs for $n=1$–$5$; GW170817 and magnetar X-ray polarization bounds are not included because we did not open a primary magnetar-chameleon conversion paper.

---

## 8. Reproduction Command and Files

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 submission/PC-002826/chameleon_bounds.py && \
python3 submission/PC-002826/symmetron_bounds.py && \
python3 submission/PC-002826/make_plots.py
```

Total runtime: ~2 min on 1 CPU core (<200 MB RAM).
Files in `submission/PC-002826/`:
- `chameleon_bounds.py`, `symmetron_bounds.py`, `make_plots.py`
- `data/` (`agss09.npz`, XENONnT 2022 data, `AI_n.csv`, `LFS_n.csv`, `TP_n.csv`, `SOURCES.md`)
- `results/` (`chameleon_results.json`, `symmetron_results.json`)
- `figures/` (`chameleon_Mgamma_vs_betam.{png,pdf}`, `chameleon_degeneracy_Mgamma_Me.{png,pdf}`, `symmetron_bounds_vs_betam.{png,pdf}`, `symmetron_degeneracy_Mgamma_Me.{png,pdf}`)
- `solution.md`

## 9. References (All Opened)
1. C. Burrage and J. Sakstein, *Tests of chameleon gravity*, Living Rev. Relativ. **21**, 1 (2018), arXiv:1709.09071 (abstract).
2. V. Anastassopoulos et al. (CAST), *Improved Search for Solar Chameleons with a GridPix Detector at CAST*, arXiv:1808.00066 (abstract).
3. S. Vagnozzi, L. Visinelli, P. Brax, A.-C. Davis, and J. Sakstein, *Direct detection of dark energy: the XENON1T excess and future prospects*, Phys. Rev. D **104**, 063023 (2021), arXiv:2103.15834 (source).
4. B. Elder and J. Sakstein, *Constraining the chameleon-photon coupling with atomic spectroscopy*, Phys. Rev. D **109**, 124007 (2024), arXiv:2305.15638 (source).
5. T. O'Shea, A.-C. Davis, M. Giannotti, S. Vagnozzi, L. Visinelli, and J. K. Vogel, *Solar chameleons: novel channels*, Phys. Rev. D **110**, 063027 (2024), arXiv:2406.01691 (source).
6. G.-W. Yuan, A.-C. Davis, M. Giannotti, S. Vagnozzi, L. Visinelli, and J. K. Vogel, *Direct detection of solar chameleons with electron recoil data from XENONnT*, Phys. Rev. D **113**, 123024 (2026), arXiv:2511.01655v2 (source + GitHub `yuanguanwen/Chameleon_Detection`).
7. H. Banks, A.-C. Davis, and L. Visinelli, *Probing Solar Symmetrons with Direct Detection*, Phys. Rev. D **114**, 055029 (2026), arXiv:2604.09283 (source).
8. G.-W. Yuan, *Probing Solar Chameleons with XENONnT Ionization-Only Data*, arXiv:2609.33198 (2026) (source).
9. A. Dvorak, K. Obigane, H. Lemmel, T. Jenke, and S. Sponar, *Experimental test of symmetron-field based dark energy model using neutron interferometry*, arXiv:2606.03440 (2026) (abstract).
