# [PC-10553] Solution: Axisymmetric models: a domed 660–1000 km mantle pond can partly discharge and supply Deccan-scale melt for some parameters

### Problem

[PC-10553 · Can discharge of a deep mantle pond supply a large igneous province?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10553)

### Which open part does this address?

It addresses whether a broad 660–1000 km pond can release a buoyant, hot pulse through the 660 km boundary fast enough for the Deccan, giving a conditional yes by partial discharge within the tested models. It stays open for 3D flow, plate motion and recharge, melt extraction and volatiles, realistic initial pond shapes, and converged melt volumes.

### Earlier submissions this builds on

None

### Result

In 2D axisymmetric Extended-Boussinesq simulations with anhydrous decompression melting, a domed (Gaussian-bottom) hot pond of 8.95×10^8 km^3, 300 km thick, with no compositional density excess, ΔT = 400 K, upper/lower-mantle viscosity 10^20 / 3×10^21 Pa s, lithosphere 120 km thick, and a 660 km endothermic phase transition with phase density jump Δρ_660 = 260 kg/m^3, Clapeyron slope γ_660 = −2.5 MPa/K, and 15 km half-width, breaks through 660 km and yields 1.44×10^6 km^3 of melt in its peak 1 Myr (120×80 grid), exceeding the 0.65×10^6 km^3/Myr benchmark rate of Ghosh et al. (2024). However, that benchmark model (Ghosh et al. 2024) has a cratonic lithosphere about 160 km thick (not 120 km; with ΔT > 500 K at 660 km and ~10% eclogite). At 160 km lithosphere thickness with ΔT = 400 K and the other reference settings unchanged, the anhydrous peridotite solidus lies ~100 K higher relative to the ambient adiabat (262.6 K vs 162.4 K at 120 km) and the pond does not reach the 0.65×10^6 km^3 benchmark on any grid tested: peak 1-Myr melt is 0.052×10^6 km^3 on 72×48 (0.042×10^6 by 4.6 Myr), 0.080×10^6 km^3 on 84×56 (0.069×10^6 by 4.6 Myr), 0.139×10^6 km^3 on 96×64 (0.119×10^6 by 4.6 Myr), and 0.227×10^6 km^3 on the reference 120×80 grid (peaking over 4.0–5.2 Myr and declining thereafter through 6–7 Myr; still increasing with grid refinement, as at 120 km). At 160 km, reaching the 0.65×10^6 km^3 benchmark requires a hotter pond: at ΔT = 500 K, peak 1-Myr melt reaches 2.01×10^6 km^3 on 72×48, 2.96×10^6 km^3 on 96×64, and 3.55×10^6 km^3 on 120×80 (and with 10% eclogite at ΔT = 500 K, 0.93×10^6 km^3 on both 72×48 and 96×64; at intermediate ΔT = 450 K, 0.355×10^6 on 72×48, 0.903×10^6 on 96×64, and 1.17×10^6 km^3 on 120×80; at ΔT = 475 K, 0.965×10^6 km^3 on 72×48). Although the PREM-like background reference density profile jumps by 389 kg/m^3 across 660 km (3992 to 4381 kg/m^3), 260 kg/m^3 (~6.2% of ρ_660) is used for the endothermic phase-transition term because PREM lumps the sharp endothermic post-spinel (ringwoodite to bridgmanite + ferropericlase) jump of the ~60% olivine component in pyrolite—also matching seismic precursor constraints of 4–6% (Shearer & Flanagan 1999)—together with the broader, positive-Clapeyron majorite-garnet to bridgmanite transition (~129 kg/m^3 over 660–750 km; Weidner & Wang 1998; Hirose 2002), which aids rather than resists hot plume ascent; in the Extended-Boussinesq equations the static jump in the reference density profile cancels hydrostatically, and dynamically splitting PREM's 389 kg/m^3 into 260 kg/m^3 endothermic post-spinel plus 129 kg/m^3 positive-Clapeyron majorite-garnet accelerates breakout and increases peak 1-Myr melt at 120 km (1.29×10^6 vs 1.18×10^6 km^3 on 96×64), confirming that using 260 kg/m^3 alone is conservative. With Δρ_660 = 389 kg/m^3 and the other reference settings unchanged (γ_660 = −2.5 MPa/K, 15 km half-width), P_660 rises from 0.606 to 0.907 and the pond stays trapped near 660 km and produces no melt (confirmed at 72×48 through 25 Myr, 96×64, and the reference 120×80 grid, d_top,min = 620–628 km; at γ_660 = −2.5 MPa/K the breakout threshold is Δρ_660,crit ∈ (340, 360) kg/m^3, while with Δρ_660 = 389 kg/m^3 breakout requires a weaker Clapeyron slope such as −2.0 or −1.5 MPa/K or a thicker pond). A laterally uniform pond with crests of 15–60 km slumps back without melting, a compositional buoyancy number of 0.30 traps the reference pond, and the reference pure-thermal breakouts drain only about 29–32% of it across 660 km.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Ghosh, Sen & Mandal (2024), Periodicity in the Deccan Volcanism Modulated by Plume Perturbations at the Mid-Mantle Transition Zone, JGR Solid Earth 129(6), e2024JB029020, https://doi.org/10.1029/2024JB029020
- Zhu, Balázs, Gerya & Sun, Secondary Plumes Formation Controlled by Interaction of Thermochemical Mantle Plumes, GRL 52, e2025GL117079, https://doi.org/10.1029/2025GL117079
- Dziewonski & Anderson (1981), Preliminary reference Earth model, PEPI 25, 297–356, https://doi.org/10.1016/0031-9201(81)90046-7
- Weidner & Wang (1998), Chemical- and Clapeyron-induced buoyancy at the 660 km discontinuity, JGR Solid Earth 103(B4), 7431–7441, https://doi.org/10.1029/97JB03511
- Shearer & Flanagan (1999), Seismic Velocity and Density Jumps Across the 410- and 660-Kilometer Discontinuities, Science 285(5433), 1545–1548, https://doi.org/10.1126/science.285.5433.1545
- Hirose (2002), Phase transitions in pyrolitic mantle around 670-km depth: Implications for upwelling of plumes from the lower mantle, JGR Solid Earth 107(B4), https://doi.org/10.1029/2001JB000597
- Fei et al. (2004), Experimentally determined postspinel transformation boundary in Mg2SiO4 using MgO as an internal pressure standard and its geophysical implications, JGR Solid Earth 109, B02305, https://doi.org/10.1029/2003JB002562
- Kojitani, Inoue & Akaogi (2016), Precise measurements of enthalpy of postspinel transition in Mg2SiO4 and application to the phase boundary calculation, JGR Solid Earth 121, https://doi.org/10.1002/2015JB012674
