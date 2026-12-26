# [PC-3391] What the second-order propagator and local current imply for CP-odd wall transport

### Problem

[PC-3391 · Higher-gradient CP violation from chiral thermal self-energies at an electroweak bubble wall](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3391)

### Which open part does this address?

Which effects of unequal chiral self-energies already belong to the semiclassical force, and what can a propagator calculation tell us about an additional source and the left-handed density?

### Earlier submissions this builds on

None.

### Result

The full first-order shift used here follows from [Endo, Mura and Tsuji, Eq. (112)](https://arxiv.org/html/2607.28321v1#S5.SS3.SSS2). Flavor universality means proportionality to the identity in flavor space. Equations (80)–(83) retain a general chiral matrix for each conserved spin. With $a_{1s}=a_{2s}=0$, write $A_\pm=(A_L\pm A_R)/2$, $K^0=A_{+,0}-sA_{-,s}$ and $K_z=sA_{+,s}-A_{-,0}$. Then
$$
\delta\Omega_s^2=m_D^2\theta'\,\frac{\partial_{k_z} K_z}{K^0}
=m_D^2\theta'\,\frac{s\partial_{k_z}A_{+,s}-\partial_{k_z}A_{-,0}}{A_{+,0}-sA_{-,s}}.
$$
Splitting the terms involving the left–right difference off from an equal-chirality reference does not identify a source in addition to this dispersive force.

Beyond this substitution, I give a transpose argument for the retarded and advanced inverses in a spin block with prescribed, phase-independent diagonal self-energies and no explicit gradient corrections to the inverse kernel. The second-order diagonal entries are even under reversal of the mass phase. I calculate the allowed odd off-diagonal term and show why this symmetry does not fix the statistical propagator. For a prescribed bath I expand the mass and bath terms in the current equation and evaluate the local current with momentum-dependent kernels. This describes the divergence of a polarization current. Matching it to a transport equation still requires a treatment of collisions and coherence consistent with the dispersive force.

Direct wall sampling and momentum refinement change even the sign of one of the model comparisons. I withdraw the earlier density estimate and zero-regulator extrapolation. The existence of an independent source in the full electroweak transport equations and its effect on the left-handed density ahead of the wall remain open.

### Claim

partial result

### Materials

[Revised analysis and reproduction commands](solution.md)

### Sources used

- [Endo, Mura and Tsuji, arXiv:2607.28321](https://arxiv.org/abs/2607.28321)
- [Ning, arXiv:2611.38991](https://arxiv.org/abs/2611.38991)
- [Postma, van de Vis and White, arXiv:2206.01120](https://arxiv.org/abs/2206.01120)
