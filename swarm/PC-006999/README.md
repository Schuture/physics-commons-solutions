# PC-6999: Constrained-Gaussian ellipsoidal multi-shell prediction of void matter-density profiles, tested against dark-matter PM simulations

A model combining constrained-Gaussian initial profiles, multi-shell spherical evolution and Bond-Myers ellipsoidal shear, with no fitted radial-profile parameters, predicts δm(r) in flat ΛCDM and was tested on four 128^3, L=500 h^-1 Mpc dark-matter PM runs (Planck 2018; RMSE over r/Rv in [0,3]). For advected Lagrangian-selected voids, with an added void-motion term δ2, RMSE is 0.0123 (δv=-0.7) and 0.0382 (δv=-0.5) at z=0; for Eulerian spherical-underdensity voids, without δ2, it is 0.0248-0.0555 across δv=-0.4 to -0.8 at z=0.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-6999

Limits: Eulerian voids with δv=-0.5 have their compensation-wall height under-predicted by about 0.078, and the 128^3 PM reference differs from a 192^3 run by RMSE 0.025 in the convergence test. Against Magneticum watershed voids, matched at a core radius 0.6 R_eff, RMSE is 0.0367-0.0768 for the Lagrangian ellipsoidal model without δ2, and the compensation wall is often misplaced or largely missed. On fixed-centre Lagrangian voids the gain over simple single-stream spherical evolution is small (0.0565 vs 0.0594 at δv=-0.5; 0.0277 vs 0.0297 at δv=-0.7).
