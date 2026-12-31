# [PC-3440] Solution: Model of first microcrack initiation by localized slip in Ni and Ni alloys: slip-band, boundary and no-slip competition

### Problem

[PC-3440 · How hydrogen-localized plastic deformation initiates cracks in bulk metals](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3440)

### Which open part does this address?

It addresses when initiation occurs inside a grain versus at a boundary or interface under localized slip, for the modelled FCC Ni and Ni-based alloys only (with Alloy 725 polycrystal shares evaluated cumulatively up to a specified cracked-boundary cutoff and conditional on an assumed H-induced channel friction drop, and Alloy 718 intragranular initiation conditional on assumed local triaxiality and flaw size). BCC steels, cyclic loading, 3D dislocation behaviour, 3D crystal-plasticity determination of local triaxiality at slip-band intersections, dislocation-dragged H, first-principles CTB-channel hardening, boundary-specific cohesive energies and crack propagation beyond first initiation remain open.

### Earlier submissions this builds on

None

### Result

A 2D plane-strain, isotropic edge-dislocation pileup model coupled to stress-driven H diffusion and trapping (room-temperature monotonic tension, with chosen mesoscale closure parameters) has three initiation modes compete: boundary decohesion at arrested slip, void coalescence inside the slip band, and decohesion at pre-existing flaws without slip. For Alloy 725, all reported polycrystal shares are **cumulative fractions up to a specified cracked-boundary cutoff** (baseline 8% of boundaries, not the first cracks, approximating the pooled PMC466962 FOV average 21/278 = 7.6% GB / 23/278 = 8.3% total cracks per n_GB5) and are **conditional on an assumed H-induced CTB-channel friction drop from 310 to 110 MPa** (an idealized proxy for Liu et al.'s unverified Argon-East cross-slip-hardening hypothesis, whereas Liu et al. report no tendency for H to enhance localized slip). At the baseline 8% cutoff and 110 MPa channel friction, slip-boundary / intragranular / no-slip shares are 83.3/12.7/4.0% at 1451 appm H, 79.0/1.4/19.6% at 2824 appm, and 54.9/0.3/44.8% at 3972 appm. In PMC466962 (Fig. 4A-E, Table 2), measured crack counts rise 0 (H-free) -> 5 (Low: 5/100 = 5.0% of n_GB5, 4.1% of n_GB) -> 9 (Med: 8/102 = 7.8% GB, 4.7% of n_GB) -> 9 (High: 8/76 = 10.5% GB, 7.2% of n_GB); evaluating the model at those rising measured GB/n_GB5 cutoffs gives 88.0/6.9/5.1% (Low), 78.5/1.4/20.0% (Med), and 62.4/1.2/36.4% (High) [GB/n_GB: 88.8/5.3/5.9%, 69.4/0.4/30.2%, 51.0/0.2/48.7%]. Across cutoffs 0.5-24%, High-H no-slip spans 100.0% (0.5-2%) -> 44.8% (8%) -> 23.8% (24%), and Low-H no-slip spans 28.9% (0.5%; 26.8% at 80k) -> 4.0% (8%). Removing the assumed 310->110 MPa channel friction drop shifts Low-H shares to 59.6/21.4/19.0% (with only 2.88% of boundaries cracked by the 14% strain cap), Med-H to 56.0/14.8/29.3%, and High-H to 37.1/6.0/56.9% (43.0/8.5/48.5% at 10.5%). For High-H no-slip, 10-parameter one-at-a-time (OAT) sweeps at fixed 8% cutoff and 110 MPa friction span 21.5-72.0% (flaw root radius 200-350 nm: 72.0-21.5%; median flaw size 2.0-3.0 um: 25.9-62.5%; clean boundary strength 14-17 GPa: 64.6-29.4%; vs 26.7-61.4% with flaw geometry and clean strength fixed; 10D LHS 5-95%: 11.3-81.5%; joint flaw-radius/clean-strength corners: 12.3-96.8%); including the cracked-boundary cutoff and channel friction stress widens 12-parameter OAT to 21.5-75.1% (measured FOV cutoff 4-12%) and 21.5-100.0% (0.5-24%), and 12D LHS 5-95% intervals to 15.4-99.1% ([4-12%], 61.7% variance from flaw geometry + clean strength, 12.3% from cutoff, 3.4% from channel friction) and 13.1-100.0% ([0.5-24%], 49.4% variance from cutoff), retaining a monotonic Low-to-High H rise in 128/128 draws in every ensemble. For delta-free Alloy 718 parameters at 1500-3000 appm (Alloy 945X is not classified as intragranular because Zhang et al. 2020 report twin-boundary-related cracking) using the same boundary and void laws, uniaxial triaxiality (T=1/3) gives boundary initiation (or no-slip at 3000 appm with Alloy 725's 4.5 um flaw size); intragranular slip-band initiation at 3.0-3.2% strain is conditional on assuming elevated local triaxiality (T=0.85, above crossover thresholds T_crit=0.75 at 1500 appm and 0.83 at 3000 appm; 0.45/0.49 without the channel friction drop, still >1/3) and a smaller flaw size (3.5 um, below the 3.87 um no-slip threshold at 3000 appm).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- M. Liu, L. Jiang and M. J. Demkowicz, Science Advances 10(29), eado2118 (2024), https://pmc.ncbi.nlm.nih.gov/articles/PMC466962/
- S. Quan et al., arXiv:2512.02979, https://arxiv.org/abs/2512.02979
- H. Yu et al., Chem. Rev. 124, 6271 (2024), https://pmc.ncbi.nlm.nih.gov/articles/PMC11117190/
- Z. Zhang, G. Obasi, R. Morana and M. Preuss, Acta Mater. 113, 272-283 (2016), https://doi.org/10.1016/j.actamat.2016.05.003
- Zhang et al., Nat. Commun. (2020), https://pmc.ncbi.nlm.nih.gov/articles/PMC7524752/
- Hanson et al., Nat. Commun. (2018), https://pmc.ncbi.nlm.nih.gov/articles/PMC6107512/
- D. Yang et al., Adv. Mater. (2025), arXiv:2501.12364, https://arxiv.org/abs/2501.12364
- G. F. Bouobda-Moladje et al., arXiv:2606.12238, https://arxiv.org/abs/2606.12238
