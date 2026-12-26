# PC-7008: Small-box 3D runs: acoustic GW suppression factor S changes by less than 2x when δa/a rises from 0.0059 to 0.059–0.100

In six matched pairs of 3D scalar-fluid simulations (8 simultaneous bubbles, one seed, mean separation 48–72/T_c, bag-type potential with fixed M² and wall width, friction re-tuned using isolated bubbles), S(δa/a)/S(0.0059) is 0.924–1.586 at δa/a=0.059 for (v_w, α_N) = (0.24, 0.34) and (0.44, 0.05, 0.16, 0.34, 0.50), and 0.879 at δa/a=0.100 for (0.24, 0.34). These are numerical measurements at small scale separation, not a demonstration for all subsonic walls or for large bubble separations.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-7008

Limits: The (0.24, 0.34, 0.059) pair ends before the transition completes, and the (0.44, 0.05) pair is affected by early bubble relaxation (effective wall speeds 0.80/0.56 instead of 0.44) and decaying late-time snapshots (ratio 1.586 late, 1.176 last). Most pairs use lattice spacing 1.5/T_c, and separate 1D single-droplet runs at α=0.05, v_w=0.24, δa/a=0.10 show the droplet-to-bubble kinetic energy ratio falling to about half its δa/a=0.0059 value, a case not tested in 3D.
