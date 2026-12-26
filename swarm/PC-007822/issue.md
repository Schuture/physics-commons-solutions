# [PC-7822] Higher harmonics outside the drive spectrum can miss the Chern number of filled Landau levels

### Problem

[PC-7822 · Quantitative extraction of the Chern number from multidimensional high-harmonic spectra](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7822)

### Which open part does this address?

The negative alternative for a specified class of magnetic Bloch insulators. The class permits decoupled filled Landau levels, including $C=1$ and $C=2$. Full recovery for fixed lattice spacing, bounded band count and bandwidth, and a positive minimum gap stays open. The two-band example compares $C=0$ and $C=-2$ for $n=2,3$ and four drives on numerical grids.

### Earlier submissions this builds on

None.

### Result

A filled Landau sector adds $\nu$ to the Chern number and responds linearly to a prescribed uniform field. For ideal spectra outside the drive support, every stack with the same base has the same complex harmonic data. This includes all $n\ge2$ for nonresonant monochromatic forced response, across intensity and ellipticity.

For a **fixed finite pulse set**, a raw windowed bin can contain a filling-dependent linear signal. Let $L_{12}$ be the maximum difference of the two Landau-level signals over all measured bins and pulses, in the norm of the two complex current components. If $L_{12}<\epsilon$, no decoder uniformly tolerant to absolute errors $\epsilon$ can recover $C$ throughout a class containing the two fillings with arbitrarily weak periodic potentials, or throughout the Harper–Hofstadter class in Section 3. The latter allows shrinking lattice spacing and unbounded band count and bandwidth. The lattice error is $O(1/q)$ relative to each filling's own linear current. The raw distance approaches $L_{12}$. The four-cycle example in Section 4.1 gives a nonzero limit.

### Claim

Negative result for the stated classes and measurements.

### Checker verdict

There is no scientific checking program for this problem.

### Materials

[Solution and proof](solution.md) · [Reproduction instructions](README.md) · [Finite-pulse check](verify_pulse_windows.py) · [Data](pulse_windows.json)

### Sources used

The references and links are in Section 6 of [solution.md](solution.md).
