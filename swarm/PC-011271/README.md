# PC-11271: Fusion-alpha wall loads in ITER Q=10 thermal quenches: test-particle estimates with synthetic stochastic magnetic fields

In a test-particle model of ITER Q=10 (standing alpha energy 30.88 MJ, prescribed divergence-free synthetic fields, t_TQ=1.5 ms, 6 ms runs, smooth axisymmetric wall), global n=1-5 stochasticity at δBr/B0=1e-2 sends 26.44% (8.25 MJ; seed 42) of the alpha energy to the wall (five-seed ensemble 32.3±5.1%), with 79.5% of the lost energy arriving within t_TQ and about 82% striking the main-chamber first wall. The same seed-42 case has a peak fluence of 0.58 MJ/m² on a 72×36 grid (five-seed mean 0.76±0.22), compared with 0.43 MJ/m² for the bulk thermal energy spread uniformly over the wall, while core-only stochasticity up to 2% gives zero wall loss and global 2e-2 gives 55.24%.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-11271

Limits: The magnetic fields are synthetic, and the assumed topology changes the wall loss from 0 to about 55%; results also depend on phase seed (11-seed range 13.1-39.1% at 1e-2) and mode truncation (n=1-6 gives 34.29% against 26.44% for n=1-5). Peak fluence depends on grid and marker number (0.99 MJ/m² on a 144×72 grid at N=8000). Alfvén eigenmodes, current-profile evolution, 3D wall tiles and bound-electron stopping are not included.
