# [PC-3809] Solution: HMXB L_X/SFR turns down below Z~1e-4 to 5e-4 in well-sampled SEVN/PARSEC curves; Pop III supernova channels are subdominant at fiducial f_b=0.28 and n_H=1 cm^-3

### Problem

[PC-3809 · Soft X-ray emissivity of extremely metal-poor binaries and Population III supernova remnants](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3809)

### Which open part does this address?

Addresses the low-metallicity HMXB (M_donor>=5 Msun) trend down to Z=1e-11 across well-sampled metallicity curves, its dependence on IMF, pairing, binary physics and star-formation window (with total-XRB values for all donors>=2 Msun labelled separately), and the ranking of the three Pop III soft X-ray channels after host absorption. Still open: agreement between codes (the 35.2x HMXB-only IMF spread in 0.5-2 keV slim [33.7x in 0.20-95.65 keV, vs 8.24x total XRB] still differs from 259x in binary_c results, arXiv:2502.18098), full multi-metallicity grids for the other Pop III IMFs (run at <=2 Z values) and higher-N Kroupa random-pairing runs, Pop III donors below 2 Msun over long times, 3D non-equilibrium remnant modelling, and constraints on f_b, eps_e, B, beta_e and N_H.

### Earlier submissions this builds on

None

### Result

In SEVN v2.17.5/PARSEC population synthesis (donor-track models with M_ZAMS>=2 Msun, f_b=0.28, 1 Gyr constant SFR, slim-disk + exact photon-conserving SIMPL spectra), restricting to high-mass X-ray binaries (HMXBs, instantaneous donor mass M_donor>=5 Msun, which saturate by t_SFH=100 Myr) yields rest-frame 0.5-2 keV L_HMXB/SFR for Int-1 with random pairing peaking at 8.64e41 erg s^-1 (Msun/yr)^-1 at Z=1e-4 and falling to 5.24e41 at Z=1e-11 (-39.3%, 7.58 sigma; total XRB including 2-5 Msun donors: 1.39e42 -> 8.94e41). The same peak near Z=1e-4 to 5e-4 and downturn at Z=1e-11 appear in the other well-sampled multi-metallicity curves (Int-1 sana_qflat: 8.29e41 -> 5.59e41; Kroupa sana_qflat, 87-187 HMXBs/point: 1.37e41 -> 2.58e40 in 0.5-2 keV and 2.25e41 -> 3.75e40 in 0-100 Myr 0.5-8 keV pure MCD; Salpeter random_imf: 2.92e40 -> 1.49e40; and 3-point Salpeter sana_qflat: 1.81e41 -> 1.18e41). Under-sampled Kroupa random_imf (6-16 total XRBs / 6-8 HMXBs per point, peaking at Z=1e-6 due to shot noise) cannot test the trend and is excluded; the other Pop III IMFs were run at at most two metallicities (int2, int05, int0, top at Z=1e-11 and 5e-4, HMXB Z0/0.025 Z_sun = 0.425-0.780; logflat5 at Z=1e-11 only). Across all seven Pop III IMFs at Z=1e-11, HMXB-only 0.5-2 keV spans 1.49e40 (Salpeter) to 5.24e41 (Int-1), a 35.2x spread in slim (34.2x cap, 41.7x uncap Top/Sal; vs 8.24x for total XRBs: 1.08e41-8.94e41). With parameterized 1D PISN-included thermal SNR and CMB inverse-Compton models at z=20, n_H=1 cm^-3, beta_e=1, eps_e=2e-3, p=2.2, thermal remnants give 2.96e38-3.00e39 and inverse Compton 7.05e37-3.87e38 in the same units. At f_b=0.28 and n_H=1 cm^-3, HMXBs still supply the most 0.5-2 keV power across 100% of all tested (z, N_H) maps over z=6-30 and N_H=1e19-1e23 cm^-2 (equal-N_H, differential 0.1*N_H/0, and optimistic SN); however, in dense gas (n_H=100 cm^-3) with differential absorption and Eddington-capped disks, thermal SNR overtakes Salpeter HMXBs across 20% of the plane (N_H>=2.15e22 cm^-2) even at f_b=0.28. At z=20 and differential N_H=1e22 cm^-2, recomputed HMXB-only critical binary fractions are f_b,crit = 0.0009-0.0077 at n_H=1 (slim; cap 0.0014-0.0122), 0.0268 (cap 0.0423) for Salpeter optimistic IC-CMB, and 0.0174-0.1558 (slim) or 0.0283-0.2462 (cap) at n_H=100 cm^-3, with Salpeter setting the upper end (~7-9x higher than total-XRB values).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Klessen & Glover, The First Stars: Formation, Properties, and Impact, arXiv:2303.12500, https://arxiv.org/abs/2303.12500
- Sartorio et al., Population III X-ray binaries, arXiv:2303.03435, https://arxiv.org/abs/2303.03435
- Lehmer et al., Empirical Characterization of the Metallicity Dependence of High-Mass X-Ray Binary Emission, arXiv:2410.19901, https://arxiv.org/abs/2410.19901
- Gessey-Jones et al., Population III X-ray binaries and the 21-cm signal, arXiv:2502.18098, https://arxiv.org/abs/2502.18098
