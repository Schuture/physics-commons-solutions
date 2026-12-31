# [PC-14710] Solution: Bounce-averaged electron collision operator for Coulomb, whistler, firehose and mirror effects, with numerical heat-flux results

### Problem

[PC-14710 · An electron heat-transport collision operator for coexisting kinetic instabilities](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14710)

### Which open part does this address?

Addresses the construction of a joint effective electron collision operator and its prediction of parallel heat flux in the bounce-averaged, weak-forcing regime, separating imposed-amplitude operator responses from self-consistent local-trough flux-threshold whistler saturation (audited with local hot-plasma Vlasov–Maxwell linear oblique-whistler stability). Open: validation against self-consistent kinetic simulations with coexisting instabilities (including whether nonlinear HWI saturation in a mirrored field follows the local-trough flux threshold or a lower passing-cone kinetic marginality), field-line tangling and cross-field transport, time-varying mirrors, the trapped-region even perturbation, finite λ_eff/l_B, and the regime β_eρ_e/L_T≳1.

### Earlier submissions this builds on

None

### Result

A flux-tube bounce-averaged Fokker-Planck operator is constructed combining linearized Coulomb collisions, heat-flux whistler scattering, oblique firehose scattering, trough-localized whistlers and static periodic mirrors (hydrogen, β_e≫1, ρ_e≪l_B≪λ_eff≪L_T, β_eρ_e/L_T≪1, wave spectra and marginal thresholds from published scalings), and solved numerically: Coulomb plus mirror conductivity suppression is 0.2214 (sin⁴ profile, R=2.87) and 0.3467 (sin², R=2.57). With Coulomb and firehose off (β_e=100) and an imposed whistler amplitude (c_B=1, not a saturated-flux prediction), pure-quasilinear theory has no finite uniform-field solution for any spectral cutoff k_max ρ_e ≤ 40 (below the dispersion-validity bound k_∥ρ_e ≪ √β_e = 10, or under the cold-plasma dispersion relation), whereas mirrors yield a finite, cutoff-insensitive pure-quasilinear to semi-empirical flux ratio of 2.30 (R=2.57, sin²) and 2.28 (R=2.87, sin⁴). Because q_∥∝B and β_{e,loc}∝1/B² make local β_{e,loc}q_∥/q_fs = (⟨1/b⟩_s/b)β_e⟨q_∥⟩_V/q_fs peak at the mirror trough (b=1), enforcing the local-trough flux threshold β_{e,min}q_{∥,min}/q_fs ≤ 2.12 yields collisionless saturated flux β_e⟨q_∥⟩_V/q_fs = 3.40 (R=2.57) and 3.10 (R=2.87) with reduced whistler amplitudes c_B^sat = 0.167 (semi-empirical) and 0.382 (quasilinear, k_max ρ_e = 15) at R=2.57, and 0.092 / 0.208 at R=2.87, raises the pure Coulomb+mirror HWI flux-threshold onset from β_eΛ_c = 1.33 to 6.13 (R=2.57) and 8.74 (R=2.87), and quenches HWI (c_B^sat = 0) in 82 of 90 combined 5-mechanism cases. A local 3×3 hot-plasma Vlasov-Maxwell linear stability audit of the mirrored distributions shows that oblique HWI is driven strictly in low-B troughs (and strongly damped in mirror peaks b≥1.4): under the exact full-3×3 complex dispersion (θ=40°–45°, without weak-growth polarization approximations; <3% β_e-invariant across β_e∈[100,400] and <2.6% invariant under trough-confined HWI), collisionless linear marginality directly brackets the local-trough quasilinear amplitudes (c_B^lin = 0.220–0.418 at R=2.57 and 0.134–0.247 at R=2.87, while the flux-averaged quasilinear amplitudes are linearly stable for θ≥40°) and straddles the semi-empirical local-trough/flux-averaged range (0.211–0.381 and 0.134–0.235), while passing-cone steepening lowers the pure-Coulomb linear trough onset to β_eΛ_c = 0.74–1.47 (sensitive to boundary-layer smoothing) and strong firehose (Q=0.9) and lion roars (α_LR≥0.5) remain linearly stable. Over 180 imposed-amplitude (c_B=1, non-saturated) combined cases, the fit-free operator closure S_imp has RMS error factor 1.085 (semi-empirical) and 2.064 (quasilinear); combined with the local-trough flux threshold, the updated self-consistent closure min(S_imp(w_non-HWI), S_crit^trough) with S_crit^trough = 2 q_crit*/(⟨1/b⟩_s γ_T(1) β_e Λ_c) has RMS error factor 1.039 across all 90 combined parameter combinations (range 0.909–1.123).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Komarov, S. V., Churazov, E. M., Kunz, M. W. & Schekochihin, A. A., Suppression of thermal conduction in a mirror-unstable plasma, arXiv:1603.00524, https://arxiv.org/abs/1603.00524
- Komarov, S., Schekochihin, A. A., Churazov, E. & Spitkovsky, A., Self-inhibiting thermal conduction in a high-β, whistler-unstable plasma, J. Plasma Phys. 84, arXiv:1711.11462, https://arxiv.org/abs/1711.11462
- Drake, J. F. et al., Whistler-regulated MHD: Transport equations for electron thermal conduction in the high β intracluster medium of galaxy clusters, ApJ 923, 245, arXiv:2007.07931, https://arxiv.org/abs/2007.07931
- Ley, F., Zweibel, E. G., Miller, D. & Riquelme, M., Secondary Whistler and Ion-cyclotron Instabilities driven by Mirror Modes in Galaxy Clusters, arXiv:2309.16751, https://arxiv.org/abs/2309.16751
- Perrone, L. M., Berlok, T. & Pfrommer, C., Thermal conductivity with bells and whistlers: Suppression of the magnetothermal instability in galaxy clusters, A&A, arXiv:2402.06718, https://arxiv.org/abs/2402.06718
- Yerger, E. L., Kunz, M. W., Bott, A. F. A. & Spitkovsky, A., Collisionless conduction in a high-beta plasma: a collision operator for whistler turbulence, J. Plasma Phys. 91, E20, arXiv:2405.06481, https://arxiv.org/abs/2405.06481
- Choudhury, P. P. & Bott, A. F. A., Modeling transport in weakly collisional plasmas using thermodynamic forcing, Phys. Rev. E 113, 065212, arXiv:2504.14000, https://arxiv.org/abs/2504.14000
- Verscharen, D. et al., Transport of electrons in tangled magnetic fields, arXiv:2605.04293, https://arxiv.org/abs/2605.04293
- Davies, R., Choudhury, P. P. & Bott, A. F. A., Collisionless whistler heat-flux instability in ultra-high-β plasmas, arXiv:2607.11761, https://arxiv.org/abs/2607.11761
- Stix, T. H., Waves in Plasmas, AIP, New York (1992), Ch. 10 Eq. (10-57)
