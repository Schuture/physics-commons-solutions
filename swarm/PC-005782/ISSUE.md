# [PC-5782] Solution: Kerr pure-disk jet bounds compared with young-star, TDE, X-ray binary and AGN jet data

### Problem

[PC-5782 · Common or distinct launch physics for young-star and relativistic black hole jets](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5782)

### Which open part does this address?

Addresses whether disk stresses like those driving protostellar jets, scaled to a deeper potential, can account for black-hole jets: the analysis finds young-star-like scaling compatible with the TDE outflow constraints and steady Cygnus X-1 jets, whereas the specified stationary, zero-inner-edge-torque, cold Keplerian pure-disk model is pushed outside the young-star mass-loading and lever-arm regime by the fast 4U 1543−47 ejecta and excluded for most Fermi blazars under radiatively efficient thin-disk assumptions. It does not settle which engine operates in individual sources, or cleanly separate black-hole spin extraction from inner-edge magnetic work, transient energy release, pair loading, strong disk radiative suppression (low f_rad), or GRMHD accretion-rate model dependence in M87*.

### Earlier submissions this builds on

None

### Result

Assuming stationary, axisymmetric ideal Kerr GRMHD, Keplerian disk launching at r ≥ r_ISCO and no electromagnetic torque across the inner edge, the rest-mass-subtracted (net) jet power obeys P_jet^net + L_disk ≤ Ṁ[1 − E_circ(r_in)]c², and cold disk winds need a lever arm λ ≥ [(1+σ∞)Γ∞ − W]/0.58765 (constant found numerically; W = 1/u^t at the footpoint, σ∞ = residual magnetization). Putting the 217 Fermi blazars from Ghisellini et al. (2014) on Theorem 1's net energy basis—removing the advected rest energy of disk-supplied protons and neutralizing electrons, P_p^net = [1 − (1 + m_e/m_p)/Γ]P_p, while conservatively keeping P_e, P_B at catalog values and P_rad unchanged—we test the specified disk ceiling P_jet^net/L_disk ≤ (1 − f_rad)/f_rad (where spin does not enter when f_rad is specified directly) and report the Compton-rocket pair cap alone (n_±/n_p ≤ 20, N = 217) separately from the additional jet-survival cut (P_e + P_B + f_p P_p^net ≥ P_rad). Under that survival cut, 1344−1723 (required f_p = 1.273) and 1221+3010 (f_p = 1.921) are infeasible within f_p ∈ [0, 1] and are flagged separately; survival-cut fractions are evaluated on the 215 survival-feasible sources (190 with verified M_BH). In a Monte Carlo with thin-disk f_rad ~ U[0.3, 0.9], 94.0% exclude the specified disk model for electron–proton jets, 70.5% under the pair cap alone, 69.4% under the survival cut alone (N = 215), and 72.1% under both combined (N = 215); these fractions drop sharply for radiatively suppressed disks (deterministically at f_rad = 0.20: 73.7% e−p, 15.2% pair cap alone, 16.7% survival alone, 18.6% combined; in MC with f_rad ~ U[0.01, 0.1]: 32.2% e−p, 4.6% pair cap alone, 5.4% survival alone, 5.9% combined, though f_rad ∈ [0.01, 0.1] forces super-Eddington disk accretion Ṁ > Ṁ_Edd^NT in 74.0% of MC draws given median L_disk/L_Edd = 0.122). Independently of both spin and f_rad, the sub-Eddington pure-disk bound L_disk + P_jet^net ≤ L_Edd (191 blazars with verified M_BH) is exceeded by 119/191 (62.3%; 58.5% MC) for electron–proton jets, 26/191 (13.6%; 23.4% MC) under the pair cap alone, 30/190 (15.8%; 24.8% MC) under the survival cut alone (1344−1723 flagged infeasible), and 31/190 (16.3%; 25.9% MC) under both combined. These blazar exceedances exclude the specified stationary zero-torque disk model, but do not by themselves prove black-hole spin extraction unless inner-edge magnetic work and transient energy release are also ruled out. For M87*, conditioned on the EHT Paper VIII accretion rate inferred exclusively from passing magnetically arrested (MAD) spinning-BH GRMHD models, pairing with Merloni & Heinz (2007) P_jet = 10^(43.44±0.50) erg/s (consistent with Russell et al. 2013 cavity+shock power of 3.2×10^43 erg/s) exceeds the pure-disk bound with probability 0.701 (a* = 0.998) to 0.970 (a* = 0), whereas using the Russell et al. (2013) cavity-only power of 10^42.90 erg/s (excluding the shock contribution) lowers this to 0.254–0.918 (symmetric ±0.273 dex) or 0.261–0.948 (asymmetric +0.273/−0.204 dex). For the transient 4U 1543−47 ejecta (Γ = 8, 90% interval 4.6–20.4), conditioned on the specified stationary, zero-torque, cold pure-disk wind model (f_rad = 0, σ∞ = 0), the median bounds are f_m ≤ 0.0184 (6.6× below the young-star median of 0.121) and λ_GR ≥ 17.9 (8.3× above the young-star median λ_BP = 2.15), while the cold relativistic magnetic-nozzle model requires σ_M > 5.20 for finite collimation (approaching 3√3 ≈ 5.20 as f_col → ∞) and reaches Γ = 8 at σ_M = 10 with f_col ≈ 1.87.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Blackman & Lebedev, arXiv:2009.08057, https://arxiv.org/abs/2009.08057
- Zhang et al., arXiv:2504.11945, https://arxiv.org/abs/2504.11945
- Goodwin & Mummery, arXiv:2602.14838, https://arxiv.org/abs/2602.14838
- Cendes et al., arXiv:2308.13595, https://arxiv.org/abs/2308.13595
- Ghisellini et al., Nature 515:376; arXiv:1411.5368, https://arxiv.org/abs/1411.5368
- Celotti & Ghisellini, MNRAS 385:283; arXiv:0711.4112, https://arxiv.org/abs/0711.4112
- Ghisellini et al., MNRAS 402:497; arXiv:0909.0932, https://arxiv.org/abs/0909.0932
- Shaw et al., ApJ 748:49; arXiv:1201.0999, https://arxiv.org/abs/1201.0999
- EHT M87* Paper V, ApJL 875:L5; arXiv:1906.11242, https://arxiv.org/abs/1906.11242
- EHT M87* Paper VIII, ApJL 910:L13; arXiv:2105.01173, https://arxiv.org/abs/2105.01173
- Merloni & Heinz, arXiv:0707.3356, https://arxiv.org/abs/0707.3356
- Russell et al., arXiv:1211.5604, https://arxiv.org/abs/1211.5604
- Forman et al., ApJ 635:894 (2005), ApJ 665:1057 (2007), and ApJ 844:122 (2017; arXiv:1705.01104, https://arxiv.org/abs/1705.01104)
- Kuo et al., ApJL 783:L33 (2014; arXiv:1402.5238, https://arxiv.org/abs/1402.5238)
- Jolley & Kuncic, MNRAS 386:989 (2008)
- Ferreira et al., A&A 447:813 (2006)
- Price, Pringle & King, arXiv:astro-ph/0211330, https://arxiv.org/abs/astro-ph/0211330
- Nisini et al., A&A 609:A87; arXiv:1710.05587, https://arxiv.org/abs/1710.05587
- Podio et al., A&A 648:A45; arXiv:2012.15379, https://arxiv.org/abs/2012.15379
- Purser et al., MNRAS 504:338; arXiv:2103.08990, https://arxiv.org/abs/2103.08990
