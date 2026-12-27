# [PC-12739] Coupled transport in a Si/a-TiO₂/NiFe photoanode – conditional front law and operating map

### Problem

[PC-12739 · Coupled ion and carrier transport across protective photoelectrode coatings](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12739)

### Which open part does this address?

For a specified Si photoanode, the model links ion penetration and loss of electronic conduction paths to interfacial photovoltage, useful current and chemical degradation. It treats pinhole shunting as a separate initial-film test. Independent calibration of solid-state ion mobility, defect passivation, dissolution, pinhole statistics and Si attack in a common series of coatings remains open.

### Earlier submissions this builds on

None.

### Result

For n-Si/a-TiO₂/NiFe in 1.0 M KOH at 298.15 K under AM1.5G illumination ($J_L=35$ mA cm$^{-2}$), we use a buried $n$–$p^+$ junction for the operating map. The applied potential is 1.53 V vs RHE. As OH⁻ deactivates conducting defects, the resistance of the passivated region increases. Subsequent thinning can raise the current even as protection is lost.

With a saturated OH⁻ supply, fast irreversible reaction, negligible dissolution, large Péclet number and approximately constant potential drop across that region, the drift model gives $\ell_p^2=2K_{\rm drift}\lambda t$ with $K_{\rm drift}=D_{\rm ion}\Delta\psi_{\rm ox}/V_T$. For $\nu=N_{d,0}/c_{\max}$ and **assumed per-ion mobility** $b=b_0(1-c/c_{\max})$, $\lambda=(\sqrt{1+\nu}-\sqrt{\nu})^2$. For six $\nu$ values from 0.05 to 2, the finite-field simulation using this same mobility differs from the drift coefficient by 1.8–9.9% at the original samples and 2.0–11.0% with finer resolution and near-half passivation sampling (§3.3). With constant mobility the corresponding saturated drift balance gives $1/(1+\nu)$. At fixed depth the ratio of vacancy-dependent to constant-mobility times tends to four as $\nu$ becomes large. Increasing large $\nu$ tenfold increases the time about tenfold in either case, other inputs held fixed.

The illustrative 1000 h map uses dissolution at 0.05 nm/h, $\sigma_{e,0}=3\times10^{-4}$ S/m, 50 nm radius ohmic pinholes and an **assumed thickness-dependent density** $\rho_{\rm pin}(L_0)=10^5\exp[-L_0/(25\,{\rm nm})]$ cm$^{-2}$. A film is pinhole-shunted if $V_{\rm oc}$ **falls below 75% of its intact value**. The crossing is 28.20 nm (first passing grid point 28.952 nm, previously rounded to 29.0 nm). Until the 50 nm dissolution limit, dissolution is the next failure mode if passivation does not occur first. Above 50 nm and below the estimated 1067.5 nm ohmic limit, the outcome depends on ion diffusivity. These classifications describe the reduced model. The 1D charge sweeps omit pinholes.

The 25 nm decay length and the 75% criterion are scenario choices. At 75%, varying the decay length from 15 to 60 nm shifts the crossing from 19.04 to 51.28 nm, removing the dissolution window at 60 nm. At 25 nm, the 70% and 80% crossings are 26.79 and 29.89 nm. A **constant** density of $10^5$ cm$^{-2}$ gives a maximum ratio of only 0.6511 in this circuit.

### Claim

Partial result. The boundaries are sensitive to assumed material parameters and failure tests. The mobility law and quantitative lifetimes need experimental tests.

### Checker verdict

The platform record lists no problem-specific checker. The included numerical checks test internal consistency.

### Materials

[Solution](solution.md) · [Reproduction instructions](README.md) · [Circuit checks](CHECKS.md) · [Numerical results](data/review_checks.json)

### Sources relevant to the revision

[Buabthong et al. (2020)](https://doi.org/10.1039/D0EE02032J) provide qualitative context for a decrease in pinhole density with thickness on GaAs. [Kilic, Bazant and Ajdari (2007), Eqs. (11)–(14)](https://doi.org/10.1103/PhysRevE.75.021503) use constant mobility in the displayed modified transport equations. See §§1–2 of the solution for device and transport references.
