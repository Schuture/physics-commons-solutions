# [PC-8098] Solution: Monopole-core axion strings: numerical core tensions, a w=2 fission barrier and single-reconnection simulations

### Problem

[PC-8098 · Scaling density and axion radiation of monopole-core strings](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8098)

### Which open part does this address?

It supplies numerical inputs on core tension and reconnection for monopole-core strings. The scaling-regime string density, the axion emission spectrum, non-axion energy losses and the resulting relic abundance from a full network simulation remain open.

### Earlier submissions this builds on

None

### Result

For 5D SU(2) with an adjoint Higgs (m_W = v_5 = g_5 = 1, β = m_ρ/m_W), static isolated-monopole calculations give tension factors B_1 = 1.000–1.587 for β in [0, 8] and charge-2 factors B_2 = 2.310–3.539 for β in [0.25, 4] (confirming the earlier charge-1 and charge-2 monopole energies and like-charge repulsion of Kleihaus, Kunz & Tchrakian 1998). Relative to the interval midpoint on S^1/Z_2 of length ℓ, periodic images lower the w=2 coalescence barrier to 4π(B_2/2 − B_1) − 4π ln 2/ℓ + O(e^{−m_W ℓ}), approaching 1.97 as ℓ → ∞ at β = 1 and giving 0.52, 0.88 and 1.24 asymptotically (0.45, 0.86 and 1.23 from direct 2D static PDEs) at ℓ = 6, 8 and 12; relaxed-midpoint 3+1D z-invariant fission runs at β = 1 give dynamical kinetic thresholds K_crit in (0.61, 0.71], (0.97, 1.10] and (1.28, 1.43] at ℓ = 6, 8 and 12 (vs. (0.007, 0.030] at BPS β = 0, ℓ = 6), tracking this finite-ℓ barrier scaling, together with compactified S^1 and S^1/Z_2 2D static string matching constants. In finite-box 4+1D single-collision simulations at β = 1 using excess-free antipodal-cut S^1 initialization, the head-on 90° orbifold runs reconnect for same-plane strings, opposite-plane strings pass through in the three runs tested (m_Wℓ = 4 and 6), and on S^1 at 90° and nominal speed 0.6 (20×20×18 box, a = 0.5) slice-verified reconnection is confirmed up to 5D impact parameters m_W b_5 = 1.5, 2.0 and 1.5 for m_WL = 4, 6 and 8 (including late-time t = 20 and t = 26 runs); matched-box finer-spacing runs (a = 0.333) confirm late-time reconnection at m_WL = 4 (m_W b_5 = 1.5) and m_WL = 6 (m_W b_5 = 1.0 and 1.5), while the remaining maximal scan endpoints m_W b_5 = 2.0 (m_WL = 6) and 1.5 (m_WL = 8) are observed at a = 0.5 only.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Rudin Petrossian-Byrne and Giovanni Villadoro, Axiverse Strings Resolved, arXiv:2606.15957v1, https://arxiv.org/abs/2606.15957
- Nathaniel Craig and Amalia Madden, High-quality Axion Strings from Monopole Strings, arXiv:2606.16445v1, https://arxiv.org/abs/2606.16445
- Joshua N. Benabou, Quentin Bonnefoy, Malte Buschmann, Soubhik Kumar, and Benjamin R. Safdi, The Cosmological Dynamics of String Theory Axion Strings, arXiv:2312.08425v1, https://arxiv.org/abs/2312.08425
- Burkhard Kleihaus, Jutta Kunz, and D. H. Tchrakian, Interaction Energy of 't Hooft-Polyakov Monopoles, Mod. Phys. Lett. A 13 (1998) 2523-2530, arXiv:hep-th/9804192, https://arxiv.org/abs/hep-th/9804192
