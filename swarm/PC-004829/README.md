# PC-4829: Viscous heating can exceed Ohmic heating at low beta in 3D null, separator and QSL reconnection: resistive-viscous MHD runs

In compressible resistive-viscous MHD relaxation runs (48^3, closed line-tied walls, uniform eta=0.005 and isotropic Newtonian viscosity nu, t=2), at beta=0.05 and Pr_m=nu/eta=10 the viscous share of viscous plus Ohmic heating is 70.4% for a single null, 63.1% for a QSL (guide field 1) and 56.3% for a separator (55.9% at 64^3). Across 11 separator runs (beta 0.05-4, Pr_m 0.25-10) a fit gives H_visc/H_ohm = 0.409 Pr_m^0.460 beta^-0.057; at Pr_m=1 and beta=0.1, with matched core rms field, the viscous share is 38.9% (null), 33.8% (separator) and 30.9-35.1% (QSL, guide field 0.3-3).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-4829

Limits: Lundquist numbers are only about 50-400, and total-energy residuals of 1.2-10.7% in the 48^3/64^3 runs (up to 17.4% at 32^3) are comparable to some differences between geometries. Boundary-driven runs give viscous shares of 50-75%, but these shift by 6-9 points from 32^3 to 48^3 with no 64^3 check, so the near-50% values at Pr_m=1 do not establish viscous dominance. The fit overpredicts the ratio at beta=4, Pr_m=10 (measured 0.94, below unity), and the setup differs from that of Stevenson & Parnell in initial state and resistivity.
