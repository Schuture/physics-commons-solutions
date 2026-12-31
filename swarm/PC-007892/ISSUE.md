# [PC-7892] Solution: Source electron thermal/nonthermal energy-gain partition in flares: a reduced Fokker-Planck model with guide field and collisional reprocessing

### Problem

[PC-7892 · Thermal and nonthermal electron energy partition in impulsive solar flares](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7892)

### Which open part does this address?

It addresses how guide field, escape-to-merger time ratio, direct bulk heating, parallel electric field and a firehose/energy-budget cap affect the source electron energy-gain partition, and separates this from later collisional heating, within a model that takes these as inputs. Still open is determining them self-consistently as functions of β_e and guide field with 2D/3D electron-proton kinetic or macroscale simulations, including ion coupling, relativistic effects and 3D field-line chaos.

### Earlier submissions this builds on

None

### Result

In a reduced nonrelativistic Fokker-Planck model with prescribed reconnection parameters, the collisionless steady state with constant escape, Fermi acceleration only and Maxwellian injection recovers the known high-energy power-law index F(W) ∝ W^-p, p = 1 + (τ_r/τ_esc0)(1 + 2b_g²), of Arnold et al. (2021, arXiv:2011.01147, Eq. 3)—a known prior formula recovered as a limiting benchmark rather than a new finding—where b_g = B_g/B_x, τ_r is the merger time and τ_esc0 the escape time. Defining the dual Maxwellian+κ decomposition via the grid-independent, window-free, energy-conserving continuum energy-density Hellinger distance H²(p_E, q_E) = (1/2)∫_0^∞ (√p_E − √q_E)² dW (p_E = W F/W_tot, E_tot,fit ≡ W_tot identically, invariant to W_min/T_inj ∈ [10⁻⁶, 10⁻²] to ≤ 0.01 pp at b_g = 0, β_e ≤ 0.30 and < 0.001 pp for W_min ≤ 10⁻⁴ T_inj everywhere) and evaluating all collisionless pure-Fermi headline fractions from exact continuum spectra with τ_r/τ_esc0 = 2.2 and direct bulk heating 0.05 m_i C_A0²: over the energetically allowed, geometry-limited range β_e = 0.005–0.30 (exact electron gain ΔW_e ≤ 0.279 m_i C_A0², below both the firehose threshold β_e,crit(0) = 1/3 and the reconnecting magnetic free energy 0.50 m_i C_A0²), the headline pinned-core energy-gain fraction f_nt,gain^pin rises from 50.7% to 75.0% at b_g = 0 (free dual M+κ: 37.9–56.2%) and from 1.2% to 3.5% at b_g = 1.5 (free: 1.7–4.7%), as fixed direct heating falls from 52.7% to 17.9% of total gain at b_g = 0 (while uncapped total-energy f_nt,E^pin is strictly scale-invariant in β_e at 49.4% for b_g = 0 [free 36.9%] and 1.2% for b_g = 1.5 [free 1.6%]). Above β_e,crit(0) = 1/3, uncapped exact b_g = 0 gains exceed both the firehose and magnetic free-energy budgets (0.717 m_i C_A0² at β_e = 1.0, 1.967 m_i C_A0² at β_e = 3.0); with the firehose cap ΔW_cap = 0.25(1 + b_g²) m_i C_A0², the b_g = 0 gain saturates at 0.300 m_i C_A0² (p_eff = 5.20, 11.20), f_nt,gain^pin turns over to 39.4% at β_e = 1.0 and 10.5% at β_e = 3.0 (free: 33.5% and 13.3%), and capped total-energy f_nt,E^pin drops to 14.9% and 1.8% (free: 12.9% and 2.3%), while at b_g = 1.5 the cap stays inactive (f_nt,gain^pin = 5.9% at β_e = 1.0, 7.9% at β_e = 3.0; free: 7.9% and 10.5%; f_nt,E^pin = 1.2%). For b_g = 0.10, β_e = 0.125, converged in-situ Coulomb thermalization is at most 0.74% of the energy gain for ν_c τ_esc0 ≤ 0.1 (0.736% in both N_E = 1600 2nd-order TVD+CC and the independent 2nd-order-ξ coupled PDE), while post-release propagation from the exact collisionless source with ν_c t_prop = 10–50 (converged N_E = 1600, Δt = 0.025) turns 36.5–60.0% of the source energy gain into bulk heat (reducing the remaining pinned tail gain from 65.5% to 36.5–6.7% of the source gain).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Arnold, H., Drake, J. F., Swisdak, M., et al., PRL 126, 135101, arXiv:2011.01147, https://arxiv.org/abs/2011.01147
- Da, H., Drake, J. F., & Swisdak, M., ApJL, arXiv:2609.12215, https://arxiv.org/abs/2609.12215
- Yin, Z., Drake, J. F., & Swisdak, M., arXiv:2508.00119, https://arxiv.org/abs/2508.00119
- Allred, J. C., Kerr, G. S., Guidoni, S. E., et al., arXiv:2610.02149, https://arxiv.org/abs/2610.02149
- Hoshino, M., ApJ, arXiv:2302.13517, https://arxiv.org/abs/2302.13517
- Li, X., Guo, F., Li, H., Stanier, A., & Kilian, P., ApJ 884, 118, arXiv:1909.01911, https://arxiv.org/abs/1909.01911
- Zhang, Q., Guo, F., Daughton, W., Li, H., & Li, X., PRL, arXiv:2105.04521, https://arxiv.org/abs/2105.04521
- Luo, Y., Kontar, E. P., & Bhattacharjee, D., ApJ 996:58, arXiv:2511.14077, https://arxiv.org/abs/2511.14077
- Sharykin, I. N., et al., arXiv:2607.10048, https://arxiv.org/abs/2607.10048
