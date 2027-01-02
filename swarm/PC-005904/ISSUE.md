# [PC-5904] Solution: Turbulence vs giant CCN for drizzle in idealized stratocumulus: regime- and efficiency-dependent effects from parcel and 1D-column simulations

### Problem

[PC-5904 · Turbulent coalescence versus giant aerosol nuclei in shallow warm-cloud drizzle](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5904)

### Which open part does this address?

Addresses how turbulence and giant nuclei change drizzle onset, first-collector abundance and rain, alone and together, for specified LWP and aerosol distributions in idealized parcels and kinematic columns, and quantifies how sensitive those comparisons are to turbulent collision-efficiency parameterizations. It remains open for 3D cloud circulation with entrainment and supersaturation fluctuations, and for reliable collision efficiencies resolved across near-equal size ratios (a2/a1 in [0.9, 1.0]) at weak-to-moderate dissipation (1-50 cm^2 s^-3) and cloud-scale Reynolds numbers.

### Earlier submissions this builds on

None

### Result

In idealized 400 m 1D super-droplet columns (T=300 K, 1000 hPa, kappa=0.7, LWP 385 g m^-2), the 1 h rainfall comparison between turbulence at 50 cm^2 s^-3 without giant CCN and 10 ug m^-3 of giant CCN without turbulence remains conditional on the turbulent collision-efficiency scheme—specifically on near-equal-size (a2/a1 in (0.9, 1.0]) efficiencies—rather than overturning Mifsud et al. (2026). With linearly interpolated Wang-Grabowski enhancement, turbulent 1 h rain is 0.184 +/- 0.005 mm at Na=50 cm^-3 (n=15: 0.175 +/- 0.005 mm) and 0.0265 +/- 0.0065 mm at Na=100 cm^-3 (n=15: 0.0304 +/- 0.0036 mm) versus 0.076 +/- 0.014 mm (n=15: 0.0684 +/- 0.0069 mm) and 0.0129 +/- 0.0018 mm (n=15: 0.0127 +/- 0.0009 mm) for giant CCN; however, replacing the equal-size (a2/a1=1) enhancement row by the a2/a1=0.9 row lowers turbulent rain to 0.122 +/- 0.013 mm (n=15: 0.104 +/- 0.008 mm) at Na=50 and 0.0075 +/- 0.0017 mm (n=15: 0.0090 +/- 0.0014 mm, p=0.035 vs giant CCN) at Na=100, reversing the Na=100 ranking back to giant CCN. The same replacement collapses the sqrt-epsilon variant (0.202 to 0.118 mm at Na=50; 0.0377 to 0.0074 mm at Na=100); geometric-only Ayala+Hall (0.088 and 0.0066 mm) and 1D Hall-Pinsky stratocumulus tables (0.078 and 0.0064 mm with native gravitational sweep; 0.081 and 0.0056 mm paired with Ayala at 50 cm^2 s^-3, n=15 at Na=100: 0.0052 mm, p=3.5e-7 below giant CCN) likewise show no Na=100 turbulent advantage, whereas convective 1D Hall-Pinsky cumulonimbus tables give 0.165 / 0.057 mm (grav) and 0.194 / 0.080 mm (Ayala). Moreover, at Na=50, 10 ug m^-3 of giant CCN halves drizzle onset time (1972 to 990 s) but its 1 h rain is indistinguishable from the no-giant-CCN control (0.076 vs 0.071 mm at n=5; 0.0684 vs 0.0683 mm at n=15, p=0.992). Robust across all tested schemes: at Na=50 and LWP 100 g m^-2, giant CCN dominates even up to 400 cm^2 s^-3 (0.0008-0.0011 vs 0.0000 mm); in 0D clean thick cloud, crossover dissipation rates remain decoupled between onset time and early collector abundance (by >10x at 0.5-10 ug m^-3 under baseline WG09 and 40x at 0.5 ug m^-3 under the capped-0.9 variant, while absolute crossovers shift 3-4x higher without the equal-size jump; note that the 0D collector crossovers and ratios are grid-dependent estimates, shifting from 25.8 to 20.1 cm^2 s^-3 exact [25.5 to 17.9 grid-interpolated] at Na=50, 10 ug m^-3 when doubling the bin count from 240 to 480 while onset crossover changes by ~1%); and at fixed nominal giant-CCN input (5 ug m^-3 on [2 um, inf), truncated at 40 um dry diameter so retained dry mass drops from 5.000 to 3.675 ug m^-3 [100.0% to 73.5%] across De_dry=2-8 um, gravitational), varying De_dry from 2 to 8 um shifts onset within +/-5.4% of the midpoint (1051-1171 s) while changing collector abundance 11.4x (or -13% in onset and 8.8x in collector abundance when represented mass below 40 um is normalized to 5 ug m^-3).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Mifsud, K., Barr, J., Wood, R., et al., Coarse-mode sea spray aerosols enhance warm rain formation in marine low clouds, Atmos. Chem. Phys. 26, 14881-14903 (2026), https://acp.copernicus.org/articles/26/14881/2026/acp-26-14881-2026.pdf
- Ayala, O., Rosa, B., & Wang, L.-P., Effects of turbulence on the geometric collision rate of sedimenting droplets. Part 2. Theory and parameterization, New J. Phys. 10, 075016 (2008), https://iopscience.iop.org/article/10.1088/1367-2630/10/7/075016/pdf
- Ayala, O., Rosa, B., Wang, L.-P., & Grabowski, W. W., Effects of turbulence on the geometric collision rate of sedimenting droplets. Part 1. Results from direct numerical simulation, New J. Phys. 10, 075015 (2008), https://iopscience.iop.org/article/10.1088/1367-2630/10/7/075015/pdf
- Wyszogrodzki, A. A., Grabowski, W. W., Wang, L.-P., & Ayala, O., Turbulent collision–coalescence in maritime shallow convection, Atmos. Chem. Phys. 13, 8471-8487 (2013), https://acp.copernicus.org/articles/13/8471/2013/acp-13-8471-2013.pdf
- Chandrakar, K. K., Morrison, H., Grabowski, W. W., & Lawson, R. P., Are turbulence effects on droplet collision–coalescence a key to understanding observed rain formation in clouds?, PNAS 121(27), e2319664121 (2024), https://pmc.ncbi.nlm.nih.gov/articles/PMC11228503/
- Barr, J., SDM_GCCN (2026), https://github.com/jbarr444/SDM_GCCN
- libcloudph++ (igfuw/libcloudphxx), https://github.com/igfuw/libcloudphxx
