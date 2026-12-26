# [PC-4108] Revised partial result on path-integral structure search for rigid methane

## Problem

[PC-4108 · Global crystal structure prediction for molecular solids with delocalized nuclei](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4108)

## Which open part does this address?

The trial search samples molecular positions and rotations as paths in imaginary time in random triclinic cells. It screens candidates by mean potential energy plus external pressure times mean volume. A separate calculation estimates free energies of selected finite cells by thermodynamic integration (TI). Both new screens find close-packed motifs, and the lowest screening score in each is HCP-like.

## Earlier submissions this builds on

This revises the original rigid-methane submission for PC-004108.

## Result

I withdraw the previous claim that plastic FCC is lower in free energy than three distinct search-derived phases at 50 K. The original thermodynamic integration retained the input cell shape. The revised calculation uses a full cell matrix and molecular sites obtained from flexible-cell sampling at zero external pressure. Search ranks label starting configurations only. The FCC reference is supplied as a prototype.

At 50 K and zero external pressure, I reran the three deposited starts with the charged five-site model, eight beads, a 10.5 Å cutoff and distinguishable rotors. In the original finite-size convention, the differences from the recalculated cubic FCC reference are +5.80 ± 1.88 K per molecule for `q_r5`, +4.40 ± 3.26 for `q_r0` and +0.85 ± 1.65 for `st_r0`. A second independent run of `q_r5` gives −0.32 ± 1.57 K per molecule, reversing the sign of its difference. The uncertainty estimates describe TI sampling only. These finite-cell differences replace the withdrawn 21.56–32.11 K comparison.

The three TI mean structures have low orientational order. `q_r5` is FCC-like with substantial drift. `q_r0` has two layers of HCP environments followed by two of FCC environments. `st_r0` is HCP-like. None of these calculations establishes a separate localized competitor.

The revised folder contains a replacement for the missing header, the two original search inputs, new raw block data and scripts for building, checking and rerunning the simulations. The replacement implements the model from the submitted equations, interfaces and tests. The original Monte Carlo sequences are not assumed to match.

## Claim

Partial result. A blind search that identifies a known rotating phase and resolves its free-energy ordering against distinct relaxed localized competitors with numerical errors below the differences remains open.
