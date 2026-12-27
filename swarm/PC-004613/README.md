# PC-4613: Planar Waleffe flow: barotropic drag screening, RG power counting and coarse-grained noise measurements near turbulence onset

In the wall-normal-projected Waleffe model, baroclinic elimination linearised about laminar shear gives a barotropic vorticity source proportional to k_x k_z A(k) at leading order; Gaussian power counting in d=2 then gives the advective coupling dimension -1 (irrelevant) for drag alpha_0>0 and +1 (relevant) for alpha_0=0, for an assumed stochastic activity equation. In 4-mode simulations (L=80, Re=74, alpha_0=0.01), coarse-grained turbulent energy has noise variance scaling as q^alpha with alpha=1.968±0.020 (cell size 6, lag 2) rather than the demographic alpha=1, and isolated-patch extinction rates fall from 2.58e-2 at Re=60 to 3.40e-3 at Re=84 (55 runs).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-4613

Limits: The stochastic activity equation is posited, and demographic noise is inferred from a small patch ensemble plus power counting; simulation domains (L<=128) are well below asymptotic critical-scaling sizes. The separate field-theory simulations use time step 0.2 for the critical fit, their bare critical point shifts when the step is halved, and in the strongly coupled runs a velocity clamp activates frequently, so those comparisons are qualitative.
