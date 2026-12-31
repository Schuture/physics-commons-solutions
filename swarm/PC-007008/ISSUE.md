# [PC-7008] Solution: Small-box 3D fluid-only runs: acoustic GW suppression factor S changes by at most 11% for α = 0.16–0.50 when δa/a rises from 0.0059 to 0.059–0.100

### Problem

[PC-7008 · Acoustic gravitational-wave suppression with a large change in plasma degrees of freedom](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7008)

### Which open part does this address?

Addresses how the acoustic (fluid-sourced) suppression factor S changes when δa/a is raised to about 0.06–0.10 at fixed α and v_w, at the five strong subsonic points listed (α_N = 0.16, 0.34, 0.50). Still open: weak transitions (α_N = 0.05 at δa/a = 0.059 and 0.10) in boxes large enough for walls to reach v_w before colliding (L ≳ 640/T_c), large scale separation (e.g. R_* = 480/T_c), multi-seed ensembles across all points, other α at v_w = 0.24 in 3D, v_w = 0.56, exponential nucleation, and a thinner-wall potential.

### Earlier submissions this builds on

None

### Result

In five headline matched pairs of 3D scalar-fluid simulations using a fluid-only GW source w_f γ² v_i v_j (8 simultaneous bubbles, primary seed 42, mean separation 48–72/T_c, bag-type potential with fixed M² and wall width, friction re-tuned using isolated bubbles, every headline pair strictly subsonic with midpoint wall speed < c_s = 0.577 throughout the transition), S(δa/a)/S(0.0059) is 0.919–1.017 at δa/a = 0.059 for (v_w, α_N) = (0.24, 0.34) and (0.44, 0.16, 0.34, 0.50), and 0.893 at δa/a = 0.100 for (0.24, 0.34). Specifically, (v_w = 0.44, α_N = 0.16) has been rerun in a larger N = 96, L = 144/T_c (R_* = 72/T_c, f_sym(0) = 0.9560) box to t_fin = 360, where walls stay strictly subsonic near 0.44 and give S_late/S_0 = 0.935 (S_last/S_0 = 0.989; 0.931 on a second seed 101). Both supersonic/mismatched L = 96 pairs — the superseded (0.44, 0.16) run (1.034, wall speeds 0.62–0.72) and the weak (0.44, 0.05) run (1.327, 21% initial bubble volume and mismatched wall speeds 0.78 vs 0.56) — are excluded from the headline result and retained only as small-box diagnostics. These are numerical measurements at small scale separation for α_N = 0.16–0.50, not a demonstration for weak transitions, all subsonic walls, or large bubble separations.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- See solution.md
