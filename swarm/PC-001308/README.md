# PC-1308: Reduced 4-ODE model of flux-rope coalescence, tested on 2D resistive, Hall-MHD and 10-moment simulations (no PIC)

For 2D Fadeev island coalescence (eps=0.4, n_b=0.2, beta_0=1, no guide field), a 4-ODE model for separation, velocity, reconnected flux and sheet thickness, with 6 scalars fitted on 3 runs and each test run's measured local rate as input, gives on three held-out resolved Hall-MHD/resistive runs RMSEs of 0.040 t_A in peak time, 0.022 and 0.032 in mean global rate over 1.0 and 1.5 t_A, 0.055 B_0 in peak pileup, 0.079 lambda in rebound and 0.194 in peak rate. In the simulated Hall-MHD sweep (Lambda=lambda/d_i from 2.5 to 20, the upper values under-resolved), the fitted exponent of mean global rate versus Lambda changes from -0.823 for a 0.8 t_A averaging window to -0.003 for 2.5 t_A.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-1308

Limits: Fitted parameters are not identifiable from the 3 training runs, the model gets the sign of the peak-rate change with smaller initial perturbation wrong, and it overestimates 10-moment pileup (RMSE 0.192 B_0). Several high-Lambda and high-S runs are grid-limited. The solver also has a disclosed extra density factor in a small electron-inertia term and omits one related term.
