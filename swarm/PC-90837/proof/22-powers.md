# XXII. Which information about the Hamiltonian is essential?

**Refuted implication, with a proof.** Uniform positivity of the right side of (XXI.8) at fixed integer spin does not follow from the following conditions on the input vectors, even with the exact sign and multiplicity tests of XIX and XXI. Here we require

* the real signed singlet and spin-one data \(F,G_-\) of XXI with the stated symmetries, normalization and strictly positive coefficients in their two slices,
* stability of \(F+aG_-\) for every real \(a\), hence all the resulting covariance, matrix and probability restrictions (XXI.1)–(XXI.3), (XXI.5)–(XXI.7),
* (XIX.1) for \(F/\|F\|\) and (XXI.9) for \(F\).

For these data use \(\widehat\gamma\) for the right side of (XXI.8), equivalently the sum on the right side of (XXI.4), by Fourier inversion. These conditions can hold with
\[
         \frac1n<\widehat\gamma<\frac{\pi^2+1}{n},
         \qquad P_{ij}>\frac1{8b}\quad(i\sim j).              \tag{XXII.1}
\]
In addition \(P_{2\pi/n}(1)\) can be made arbitrarily small at each fixed even \(n\). We do **not** require the two eigenvector equations. In particular (XXII.1) is not a counterexample for the spectral gap. The point is that one can impose the strict signs that were obtained using both eigenvector equations and still need further use of those equations.

## XXII.1 Interior times

**Proved.** The sign conclusions for the singlet hold also at positive time under \(e^{-tH_n}\) from any real stable, signed-positive singlet with the ground vector's symmetries. Here signed-positive means strictly positive on the middle slice in the signed basis. The heat preserves positivity, stability and the symmetries. Use the vectors without normalization during this argument.

To see what replaces the eigenvector equations, consider a real zero of order \(r\ge2\) at \(u=0\) of either of the one-variable functions \(f(u)\) used in XIX.3 and XXI.4. Vary the time on the ket side alone in an open interval about its current value \(t_0>0\), keeping the bra fixed. All zeros stay real by XIX.1 (angular stability). On a small circle enclosing only this original zero the function stays nonzero for times near \(t_0\). The integral
\[
       \frac1{2\pi i}\oint u^2\frac{\partial_u f(u,t)}{f(u,t)}\,du
\]
is the sum of the squares of the enclosed zeros, is nonnegative, and vanishes at \(t_0\). Its derivative there is zero. By integration by parts this derivative equals
\(-2\operatorname{Res}_{u=0}\big(u\,\partial_t f(u,t_0)/f(u,t_0)\big)\).
The time derivative is a scalar times \(f\) plus \(1/2\) times the sum over \(B_{ij}\) insertions. Each insertion vanishes through degrees less than \(r-2\) by the root rescaling of XIX.3, also valid with the Néel bra. Thus the sum of their degree \(r-2\) coefficients vanishes. Every coefficient vanishes separately by the same common-sign test. With two evolved singlets do this also on the bra side. The rest of XIX.3 and XIX.4 now applies without change. With the Néel bra use (XXI.10) and the final argument of XXI.4, which require only the ket side.

## XXII.2 A construction on the homogeneous ring

**Proved.** At spin \(1/2\) take \(F_*,G_*\) from XXI.1 (with \(G_*\) the lowest weight). Take \(b=2S\) independent copies and project onto the symmetric subspace at each site. Use \(F(0)\) from \(F_*^{\otimes b}\) and \(G(0)\) from the sum of the \(b\) products in which one \(F_*\) is replaced by \(G_*\). Each projection commutes with the physical rotations. These are nonzero with the required normalization and spin, since the Néel coefficient is 1 for the singlet and each single added down flip has coefficient 1 for the triplet. All coefficients on their respective slices are positive. Indeed, distribute the down strands of the specified site counts consecutively in a cyclic list of the \(b\) layers. Each site uses each layer at most once, and every layer has \(n/2\) down strands, except one with \(n/2+1\) for the triplet case. At least one positive term therefore occurs in each symmetric average. The symmetries follow from those of the factors. In particular cyclic translation and site reflection act as permutations in the signed variables up to the same fixed-slice phases as in XXI.

Before projection the polynomial product using one \(F_*+baG_*\) and \(b-1\) factors \(F_*\) on disjoint layers is stable by XXI.1. After projection this gives \(F(0)+aG(0)\) for all real \(a\), since the layers are equivalent under the projection. This remains stable by XIII.1. Now evolve both vectors for the same \(t\ge0\) by the spin-\(S\) heat, and restore their two normalizations separately using positive scalars. All the initial conditions except possibly the strict sign tests hold at every such time. For \(t>0\) the tests hold too by XXII.1.

Identifying variables at each site commutes with projection on the polynomial side. In these variables \(F(0)=F_*^b,\ G(0)=bG_* F_*^{b-1}\), and \(H(0)=bH_* F_*^{b-1}\) with the notation of XXI for the weight-zero vector, since the raising operator kills every \(F_*\). Thus
\[
 P_q^{(0)}=P_{q,*}^{\,b},\qquad
 Q_q^{(0)}=bQ_{q,*}P_{q,*}^{\,b-1}.
\]
All normalized ratios in (XXI.7) agree exactly with the spin-\(1/2\) ratios at \(t=0\). In particular \(P_{2\pi/n}^{(0)}(1)=0\) by (XXI.9) at spin \(1/2\), and \(\widehat\gamma(0)=\gamma_n(1/2)\) by (XXI.8). This lies between \(2/n\) and \(\pi^2/n\) by (XIII.1), (XIX.4), \(-E_0(n)\le3n/4\) and \(1-\cos(2\pi/n)\le2\pi^2/n^2\).

Finally the strand coefficient \(P_{ij}\) for \(i\sim j\) at time zero equals the half-spin coefficient divided by \(b\), by reading the one-pair term with site variables. The half-spin coefficient is \(-2E_0(n)/n-1/2\) by the Néel eigenvector equation. It is at least \(1/4\), since a product of singlets on alternate bonds has energy \(-3n/8\). Continuity gives (XXII.1) and the remaining assertion for sufficiently small positive \(t\) depending on \(b,n\) and the desired smallness. See the numerical checks in `diagnostics/power_checks.py`.
