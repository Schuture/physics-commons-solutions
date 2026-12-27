# PC-2792: Planck CMB Betti-number anomalies under mask-floor, discrete-tail, 2-point-spectrum and pipeline tests (temperature only)

Against isotropic Gaussian ΛCDM simulations, Planck PR3 SMICA's N_side=32, ν=-2.5 loop count b1=24 (16 from the mask-island floor) has z=+2.57 and empirical upper-tail p=2.21%, or 7.14% when conditioned on the observed low map RMS. At N_side=128 the 56-bin multi-scale look-elsewhere p is 5.00% (SMICA), 10.45% (Commander) and 34.65-47.10% (SMICA-noSZ, NILC, SEVEM, PR4 SEVEM); under Gaussian models of the measured Northern spectrum, the Northern b0(0.5) excess in the last four falls to 1.45-1.82σ.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-2792

Limits: Null ensembles are Gaussian CMB skies with half-mission noise checks, not end-to-end FFP10/NPIPE simulations; several nulls are conditioned on or built from the observed data, and PR4 coverage is SEVEM only. The Southern-hemisphere normalization explanation does not cover NILC, whose locally normalized b1(-2.5) at N_side=32 is already high (z=+4.03, p=0.10%). SMICA and Commander retain an extra Northern excess at N_side=128, attributed to pipeline/tSZ differences but not demonstrated by a dedicated foreground simulation.
