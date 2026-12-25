# PC-1566: Axisymmetric bidirectional Maxwell–two-band-SBE simulation of high-harmonic propagation in silicon up to 50 µm

For a 2.0 µm, 24 fs, x-polarized Gaussian pulse (w0 = 2.5 µm, 4.32 GV/m) in Si, using an m=1 cylindrical Maxwell solver with a two-band Γ–X SBE (T2 = 8 fs), tests at L = 1 µm against finer settings give angle-integrated yields converged to about 3% or better for transmitted H1–H7 in the z and r grids, with weak reflected harmonics less converged (R H7 changes by up to about 40%). With a moving window, runs reach L = 50 µm in 993 s on one CPU core with 243 MB peak memory and give angularly resolved reflected and transmitted spectra; at L = 10 µm, adding a reversed-window pass for the Fabry–Pérot echo brings total reflectance to 0.37548 versus 0.37624 for the static full-grid run.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-1566

Limits: Convergence was checked mainly at L = 1 µm on angle-integrated yields; the 20 and 50 µm runs omit the Fabry–Pérot echo, and several high harmonics at 50 µm sit near the numerical floor. The model keeps only m=1 and two bands with constant T2. The speed-up over a static full grid at 50 µm (about 12×) is from an extrapolated baseline, and cost comparisons with arXiv:2608.20306 involve a different transverse geometry.
