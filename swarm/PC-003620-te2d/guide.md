# Where the exponent comes from

**Guide to the proved estimates.** This is a map of the argument. All comparisons below refer to the results with explicit hypotheses in [NOTES.md](NOTES.md) and its appendices. The two appearances of \(4/3\) have quite different proofs.

## 1. Lower bound

Choose \(2N\) directions at angular spacing \(h=\pi/N\), with \(N\equiv1\bmod4\). The target energy is 1 after normalization. In the following size relations all constants are fixed and contrast is sufficiently small.

| Quantity | Size | Reason |
|---|---|---|
| Angular spacing | \(h\) | Regular polygon |
| Target energy detuning | \(h^2\) | Curvature of the unit circle |
| Size of the polynomial \(Q\) | \(O(\sqrt N)\) | Bounded product |
| Required contrast | \(O(h^2\sqrt N)=O(N^{-3/2})\) | Use mass \(1-h^2 Q\) |
| Simultaneously excluded width | \(\gtrsim h^2\asymp\delta^{4/3}\) | Choose \(N\asymp\delta^{-2/3}\) |

To get a gap, there must be control in **every direction** and for **every offset** from the polygon. Write the momentum as \(p=v_j+\xi\). One Fourier term transfers \(p\) to \(p-v_j-v_k=-v_k+\xi\). The sum of the terms sharing the index \(j\) makes one prescribed matrix in the angular variable. The transfer by \(v_{j+i}+v_{j+l}\), \(i,l\ne0\), generally changes the offset too. For low energies the extra edges have a specific relation between the two energies. This is what makes a uniform comparison possible in the presence of many such edges.

The TE representation using a vector mass pencil is crucial here. Its parallel direction at each nonzero \(p\) is the unit vector pointing along \(p\). The perpendicular block is far from the energy of interest. Eliminating it costs \(O(\delta^2)\) in normalized energy. For the shared terms the angular matrix entries for TE thus have an extra factor \(-\cos((k-j)h)\) at the ideal vertices. This operation takes an angular Fourier list to its neighboring average. The relevant four entries are exceptional because of the two joins in an alternating sign pattern. Correcting the TM list at just four entries repairs both problems. The corrected coupling changes by only \(O(1/N)\) at each vertex pair, but its effect on those four angular modes is of order one in units of \(h^2\).

The lower proof has three finite checks. The two determinant inequalities at a modified join are proved by signs of polynomial coefficients. A transfer matrix formula for the unmodified reference uses a rational bound on short intervals. Finally the extra edges are dominated by a positive supersolution of a one-variable inequality. Its compact range is checked by integer upper bounds, with an analytic estimate on its unbounded tail. [angles.md](angles.md) and [chords.md](chords.md) specify the checks. For readability [lower.md](lower.md) can first be read assuming the angular Lemma A. The last step [product.md](product.md) changes the physical amplitude with negligible error in a weighted Fourier norm. This step keeps the amplitude \(O(\sqrt N)\) without a logarithmic loss.

### 1.1. Shortening the period

The polygon initially uses a reciprocal mesh of order \(h^2\) to put every vertex close enough to the target circle in radial distance. This is expensive in period length. [warped.md](warped.md) takes a coarser reciprocal mesh and widens the angular spacing near directions where rounding poses a problem. It estimates the singular angular kernel under this change and uses the small mass of each of the four modified modes on the exceptional arcs. Theorem W gives a small positive power improvement, with the width law preserved.

## 2. Upper bound

At a proposed gap midpoint normalize the free characteristic circle to radius one. Use a strip of transverse momenta \(|p|\le b\) and take the two signs of the axial momentum \(z\). Each sign on its own, with **all** of its same-sign interaction, has an exact integrated count proportional to \(t\) in an energy window of size \(t\). The shared axial coordinate translates its entire spectrum. Coupling the signs can disrupt this count.

The key quantity is the number of singular values larger than \(1/8\) of the coupling between signs with spectral weights \((|L|+t)^{-1/2}\) on both sides. The integrated mean count is at most
\[
                       C\epsilon^2/\sqrt t .
\]
Here \(\epsilon=\delta/(2+\delta)\). Thus taking \(t=C'\epsilon^{4/3}\) makes the cost smaller than the available mass of order \(t\). The proof in [strip.md](strip.md) works with a time average. The touching part of the two circles has transverse length of order \(T^{-1/2}\) at time \(T\), so it costs \(O(T^{3/2})\) in squared norm. In the remaining parts separated velocities give a bound summed over dyadic scales. A trace-norm estimate on the error is what permits the long-time comparisons.

The last step in [NOTES.md](NOTES.md) §§4–5 uses a choice of sign for the parallel directions of TE. On both arcs, point them into the positive axial half-plane. For nearly opposite waves this makes the two orientations close, as for nearly coincident waves. The discrepancy and the chance of leaving the random centered strip are bounded in terms of the energy errors and the determinant of the input and output momenta. The determinant is exactly one quarter of the absolute Jacobian of the map to the two energy variables. Thus the apparent singularities of that map do not cost a power. Transfers at right angles have zero projected TE coupling. They lie where the Jacobian is nonsingular, so their entire scalar contribution can be charged to the error. The bound is independent of lattice shape and cell size. [variance.md](variance.md) extends it to root-mean-square contrast by discarding exceptional directions at a translated momentum. [dilute.md](dilute.md) gives a bound in mean absolute variation and the free leading term of the state count above the critical scale. Comparing with two boundary strips gives the count also on finite squares and proves the upper exponent without periodicity.

## 3. Scope of the transfer

[raw.md](raw.md) connects the change of inertia in the uncorrected angular matrix to actual TE spectrum in the TM window for two ensembles. A product of vertex phases along a path of extra chords records its displacement exactly. [discrete.md](discrete.md) characterizes when averaging these products works for independent identically distributed mean-zero phases. [rotation.md](rotation.md) gives quantitative bounds. On fine grids one can rotate offsets into the frame of their vertex. A shared step becomes an angular multiplier after a change of variables, and a nonshared step becomes a perturbed planar isometry. This gives a power estimate uniform in the phases. On the original grid, Theorem V′ uses resampling of independent phases.

For prescribed phases, [clipping.md](clipping.md) implements the four changes by a bounded adjustment to the input dielectric, of the order of the gap itself. The formal adjustment involves squares of trigonometric polynomials that can develop high peaks. For two transverse arcs the product can be clipped with small error by exploiting their two different directions of slow variation. Local Fourier windows keep the estimates uniform as the lattice varies.

[switch.md](switch.md) and [packet.md](packet.md) show that the roles can also be reversed. The product rule in the TE form makes a perturbation \(R\) contribute through \((2+\Delta)R\) to leading order at energy 1. A perturbation with frequencies concentrated near \(\pm(1,1)\) can therefore have a very small TE effect. In TM, the same perturbation couples two short arcs of the polygon with one extra positive level at zero offset. That produces spectrum in the original window. A bounded product on individual vertices makes both changes, from a TM gap to a common one and then to a TE gap in the window, cost only \(O(\delta^{4/3})\) in supremum norm.

[flow.md](flow.md) uses a fixed number of transfers and an adjustable amplitude. [tangent.md](tangent.md) controls the displacement of TE by a cancellation in the mixed term involving that change and the background medium.

[disks.md](disks.md) matches low Fourier coefficients with disks. [multigap.md](multigap.md) superposes polygons to prescribe several gaps. [lattice.md](lattice.md) also fixes the lattice and filling.

## 4. Necessary conditions and counting gaps

A gap requires many large singular values of the interaction between facing strips. Localizing their contributions gives necessary conditions on Fourier mass, periods and the number of gaps.

* [directional.md](directional.md) sums propagation errors over moving strips. A reciprocal-mass inequality forces limiting measures on the backscattering circle to dominate arclength in the sense of absolute continuity. Theorem D′ treats disjoint arcs of different lengths together.
* [area.md](area.md) keeps the slowly varying harmonics while replacing the dispersions locally by affine functions. Counting Fourier modes connecting the two arcs gives an area bound.
* [energies.md](energies.md) compares gap centers in a short energy interval on one space of transverse matrix entries. A pencil with definite derivative gives a global count.
* [arcs.md](arcs.md) tests from directions of low excitation at resolution \(O(\epsilon^{2/3})\). A Lipschitz angular cutoff nearly commutes with one-sign propagation on this scale in a mean squared estimate. This forces substantial mass in many disjoint packets.
* [blocks.md](blocks.md) uses random angular blocks to allow spectral averaging in a transverse translation. Near opposite momenta one instead averages over energies.
* [transmission.md](transmission.md) bounds propagation across an angular cutoff using determinants. [count.md](count.md) uses that bound with damping to get the inverse cube up to logarithms of the threshold. Its §6 also gives a second proof of the sharp upper exponent.
* [sectors.md](sectors.md) changes coordinates between sectors on the entire circle, extending the global count to smaller gaps. [velocity.md](velocity.md) uses determinants and a second trace variation to count gaps in a fixed octave without a lower cutoff on widths.
