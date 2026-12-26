# PC-1347: Crystals below reported amorphous ground-state energies in the 2D ternary Kob–Andersen mixture (5:3:3, density 1.19)

For the stated model (ratio 5:3:3, ρ = 1.19), a coexistence of four numerically computed phonon- and Born-stable crystals at P* = 0.7211933296 has energy per particle −3.0783985223, which by an explicit domain construction in square periodic boxes is an upper bound on limsup e_gs(N) as N → ∞ (N = 11m). This lies about 0.048–0.054 per particle below the plot-read amorphous ground-state energies at N = 44, 66, 77 (Jung et al.), and a single N = 22 crystal with e/N = −3.0324308 at the exact composition and density also lies below those values.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-1347

Limits: The bound rests on floating-point crystal energies and stability checks, not interval arithmetic, and the search for lower-energy competitors is heuristic, so lower crystals, quasicrystals or other structures are not excluded. The reference energies for N = 44, 66, 77 are digitized from plots (uncertainty about 0.001 per particle), and the N = 22 crystal's margin over the N = 66 plot value is only about 0.0017.
