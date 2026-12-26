# [PC-1566] Partial result for focused, bidirectional Maxwell–SBE propagation through 50 µm of model silicon

### Problem

[PC-1566 · Multiscale three-dimensional Maxwell-microscopic modeling of bulk solid-state high-harmonic propagation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1566)

### Which open part does this address?

A moving window reduces the field and material grid needed to follow a focused pulse through many driving wavelengths. The model retains the radial variation of a single vector azimuthal mode and both propagation directions within the window. The thick-slab calculations record prompt reflection and first transmission. The model uses a two-band current along Γ–X in silicon.

### Result

For a 2.0 µm, 24 fs, linearly polarized pulse with 2.5 µm waist and peak field 4.32 GV/m, the archived 50 µm run took 992.9 s on one CPU thread with 243 MiB peak resident memory. **Only H1 and H3 form clear transmitted peaks at 50 µm. H5, H7 and H9 are not clearly distinguishable from the background.**

**The 20 and 50 µm transmitted spectra are not shown to be converged.** At 10 µm, relative to the static stride-2 calculation, the stride-4 echo calculation changes transmitted H7 yield by −16.76% and on-axis band fluence by +80.52%. The stride-2 moving window without an echo changes them by −1.12% and +0.74%. The total reflectance of 0.37548 with an echo versus 0.37624 on the static grid tests a different observable.

At 20 µm, increasing the axial step from 10 to 20 nm at stride 4 lowers transmitted H3 energy by 2.37%. On the 20 nm grid, reducing the stride from 4 to 2 raises that energy by 4.46%. Coarsening from 10 to 40 nm at stride 4 lowers H3 energy by 26.69% at 20 µm and 28.36% at 50 µm. These tests hold the time step fixed. Neither thickness has a stride-2 comparison on the original 10 nm grid.

At 1 µm the transmitted H1, H3, H5 and H7 band yields change by at most 2.92% against the finer axial grid with a smaller time step and 0.19% against the finer radial grid. Reflected H7 is more sensitive. Convergence of thick-slab angular spectra, delayed echoes at 20 and 50 µm, and a matched quantitative comparison with an independent thin-sample solver remain open.

### Claim

Partial result.

### Materials

[Solution and reproduction instructions](solution.md) · [Numerical data guide](data/README.md)
