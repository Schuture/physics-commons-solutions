# PC-7917: Rate jumps and twin minor strain loops for partial intracycle stress separation in simulated frictional suspensions near jamming

For overdamped, non-Brownian soft spheres with Cundall-Strack friction, an instantaneous rate jump at fixed configuration splits the shear stress exactly into a pure hydrodynamic part and a residual equal to the contact stress plus a contact-driven hydrodynamic recoil term, and fast twin minor strain loops plus regularized nonnegative least squares then estimate its elastic and sliding parts. In six 12-phase 2D simulated cycles (N=128), measured against virtual-work projections of the contact forces, mean relative RMS error is 0.105 (elastic) and 0.942 (sliding) with the penalty unbiased in loading ratio, or 0.054 and 0.381 with a mildly biased weighting.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-7917

Limits: Sliding stress is regularized rather than uniquely identified, and errors from the loop-based analysis grow in some below-jamming cases, where one case is also sensitive to the loop substep. The evidence is simulation only: full-cycle reconstruction is 2D only, 3D checks cover the exact identities on a few snapshots, and no experiment, inertia or Brownian stress is treated.
