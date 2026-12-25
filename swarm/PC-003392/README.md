# PC-3392: Second-order wall-gradient transport and CP-odd source for two mixing fermions with a bath-model collision term

For two Dirac flavors crossing a planar tanh wall (v_w=0.1), with thermal dispersive shifts, constant chiral and flavor damping widths and a KMS-consistent bath collision matrix (not momentum-dependent 2->2 integrals), Kadanoff-Baym equations are derived through O((L_w T)^-2) and the CP-odd source is computed numerically for Δm/T from 1e-4 to 10 with two solvers: a local-gradient resummed one (L_w^-1 << γ) and a nonlocal on-shell one (Δm ≳ γ). At L_w T=40, v_w=0, their currents agree to 0.05% at Δm=2T and 0.47% at Δm=5T (γ=0.02T), while at Δm=0.08T the on-shell solver is smaller by factors of 4.45, 13.0 and 68.6 for γ/T=0.04, 0.08 and 0.20.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-3392

Limits: Collisions use a bath model with constant widths, and no single solver covers Δm ~ γ ~ L_w^-1. The degenerate-limit U(2) chiral-phase current formula is supported by numerical agreement (ratios 0.999963 to 1.000000), not by an analytic proof given here. The HTL results have limited convergence: the γ2/γ1=0.25 point is under-resolved, and the small flavor-total HTL source changes sign between grids at γ2/γ1=0.5.
