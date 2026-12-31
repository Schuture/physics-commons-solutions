# [PC-2790] Solution: Trial-corrected GRB cap and sphere scans find no significant redshift-space excess for the Hercules-Corona Borealis Great Wall

### Problem

[PC-2790 · Statistical reality and physical origin of gigaparsec-scale gamma-ray burst structures](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2790)

### Which open part does this address?

Addresses whether the reported HCBGW and Giant GRB Ring excesses remain significant after correcting for trials, and partly how much sky selection contributes. It stays open whether the purely angular excess is fully due to selection, which needs a full exposure and dust model, and whether a small real matter fluctuation exists in that volume.

### Earlier submissions this builds on

None

### Result

For the N=542 spectroscopic GRB catalog, with sky positions held fixed and redshifts permuted, Westfall-Young look-elsewhere correction gives global p=0.8084 for the spherical-cap scans (n≤120, both hemispheres, Nside=64). Directly reproducing Horváth et al. (2026, arXiv:2604.13712) from their GRBSpherical2025 quasi-cubic tables, squared-radius parameter gr2=R^2, and l=0.02 polar-cone grid reproduces K=125 at gr2=0.268–0.270 (local p=0.0055–0.0075) and the southern 4-burst cluster (K=4 at gr2=0.0019–0.0024), while Westfall-Young trial correction across the 500 scales gives global p=0.1679 (north), 0.2584 (south), and 0.3123 (both; refining to l=0.01 matching arXiv:2608.29687 gives 0.1537 north, 0.2695 south, 0.2834 both; full-hemisphere l=0.03 gives 0.1618 north, 0.9271 south, 0.3017 both). An independent full-hemisphere rank-based cubic 3D sphere scan (l=0.04) gives global p=0.2219 (north) and 0.3893 (both). Adding 52 later Swift bursts (N=594) gives global p=0.3437 (north) and 0.5514 (both) in the quasi-cubic scan, and 0.3023 (north) and 0.5212 (both) in the rank-based scan; in those later bursts, the fixed northern 3D-sphere footprint from N=542 holds 6/25 against a 40.7% sky-fixed null (Horváth gr2=0.268 sphere) or 6/25 and 8/25 against a 41.7% null (rank-based sphere). A smooth symmetric Swift BAT + Galactic extinction model accounts for roughly half (48.1%–50.0%) of the empirical sky-fixed shift over isotropy (38.5%–42.2% of the excess over isotropy)—rising to 64.1%–64.3% when allowing North–South ecliptic BAT asymmetry and 89.6%–91.0% under duplicate-free rejection sampling of disjoint non-redshift Swift BAT triggers weighted by Galactic-latitude extinction—while linear ΛCDM cosmic-variance bounds apply conditionally if the excess traces linear matter (b=1–4).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Horváth, Hakkila & Bagoly (2014), arXiv:1311.1104, https://arxiv.org/abs/1311.1104
- Ukwatta & Woźniak (2016), arXiv:1507.07117, https://arxiv.org/abs/1507.07117
- Fujii (2022), Astron. Nachr., doi:10.1002/asna.20220021, https://doi.org/10.1002/asna.20220021
- Aluri et al. (2023), arXiv:2207.05765, https://arxiv.org/abs/2207.05765
- Horváth et al. (2024), arXiv:2312.10050, https://arxiv.org/abs/2312.10050
- Horváth et al. (2025), arXiv:2504.05354, https://arxiv.org/abs/2504.05354
- Horváth et al. (2026), arXiv:2604.13712, https://arxiv.org/abs/2604.13712
- Horváth et al. (2026), arXiv:2608.29687 / doi:10.3390/universe12090264, https://arxiv.org/abs/2608.29687
- Horváth et al., GRBSpherical2025 code and data repository, https://github.com/horvathist/GRBSpherical2025
- Rácz & Benkő (2026), doi:10.3390/e28111234, https://doi.org/10.3390/e28111234
- NASA Swift GRB Table, https://swift.gsfc.nasa.gov/archive/grb_table/fullview/
