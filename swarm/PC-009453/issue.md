# [PC-9453] Solution: Moderate growth can require extra thickness, while fast growth permits thinning by delay

### Problem

[PC-9453 · Thickness–bandwidth limit for finite complex-frequency pulses on a passive absorber](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9453)

### Which open part does this address?

We bound the thickness of one passive, nonmagnetic, time-invariant PEC-backed layer across a whole carrier band. The main calculation is for complex growing exponentials with the window closing at shutoff and $\sigma T_p\gg 1$. There is an explicit finite-duration error bound. The general infimum for finite duration and longer windows remains open. On $[1,2]$ at 1% the widest sampled intermediate bracket is **7.345%** relative to its lower endpoint at $\sigma=0.753$ over $0.20\le\sigma\le 3.00$.

### Earlier submissions this builds on

None.

### Result

All bands below are in angular frequency, with $\omega_1=1$. For the long-pulse complex-frequency condition, the largest sampled relaxed thicknesses in units of $d_{\rm Roz}$ were as follows.

| Band | Energy tolerance | $\sigma$ | Relaxed thickness ratio |
|---|---:|---:|---:|
| $[1,2]$ | 0.01 | 0.799 | 2.37433 |
| $[1,2]$ | 0.10 | 0.685 | 2.55550 |
| $[1,5]$ | 0.01 | 0.634 | 1.60218 |
| $[1,1.2]$ | 0.01 | 0.909 | 6.30147 |

The growth-rate step was 0.01 with local refinement to 0.001. The scan does not establish continuous maxima. On $[1,2]$ at 1%, the relaxed lower bound and vacuum-plus-sheet upper construction give 2.37095 and 2.54509 at 0.753 (7.345%), 2.37433 and 2.54270 at 0.8 (7.091%), and 2.30064 and 2.39700 at 1 (4.188%). At $\sigma=3.029$ the relaxed ratio exceeds one, and at $3.030$ it is below one. A vacuum gap suffices to beat one for $\sigma>\pi$ in these units.

For finite pulses with $\sigma T_p=8$ and $\sigma=0.753$, the physical ratio on the 1% octave lies in $[2.36818,2.54957]$. Both finite-duration bounds use the same nominal 1% normalization.

For this octave at 1%, the Poynting lower bound and the vacuum construction give approximately 0.59135 to 0.62832 at $\sigma=5$ and 0.30930 to 0.31416 at $\sigma=10$. The empty gap is optimal to leading order as $\sigma/\omega_1\to\infty$ in the long-pulse limit. A separate impedance comparison (Proposition 3a) shows that the gap minimizes the **line** thickness for the local scalar model at 1% and $\sigma\ge5\omega_1$. For **finite** $\sigma T_p=8$, the corresponding thickness ratios lie between about 0.627405 and 0.628317 at $5$, and between 0.313702 and 0.314159 at $10$. Exact finite-pulse optimality is open. The empty gap dissipates nothing. At its finite-pulse threshold 99% is stored at shutoff and reflected later.

### Claim

Partial result.

### Checker verdict

The platform checker covers format only. Independent numerical checks are described in §5 of `solution.md`.

### Materials

The revised solution, data, numerical witnesses and reproduction commands are listed in `README.md`.

### Sources used

See §7 of `solution.md` for the original references and their role.
