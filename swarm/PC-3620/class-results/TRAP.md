# A sharp obstruction to a spectral-weight proof of the square law

**Refuted (a proposed intermediate estimate, not the square law).** Replacing the free spectral weight in the phase-space heuristic by the exact weight of a slow background does not give a bound of order \(\delta^2\) up to logarithms on the normalized number of large singular values of the weighted fast interaction. This fails even for scalar media, with just two pairs of nonconstant Fourier modes in the slow profile, and even after using the angular decomposition from Theorem 11. The example is a slow axial trap with a family of planar backscattering waves. Its actual gap widths obey the square bound by Theorem 22. Theorem 21 below gives both the failure and a matching exponent for this counting method on an explicit class.

**Theorem 21 (proved, upper estimate).** Use all the notation and hypotheses of Theorem 20 in [AXIAL.md](AXIAL.md) **except** the power assumption (A1). Put
\[
            Z^2=\sum_{|4-Q^2|\le d_0^2,\ |q_z|\le4d_0}|v_q|^2 .
\]
Then for \(0<\delta\le1/2\), in both three-dimensional problems
\[
 w\le [B(1+K)]^{1200}Y^{110}
                 (\delta^2+\delta^{11/6} Z^{4/3}).                 \tag{T1}
\]
In particular (A1) can be relaxed to \(Z^2\le K\delta^{1/4}\) with a factor \(1+K^{2/3}\) on the right of (A2). For the cylindrical operator of A.1 and \(W\) there the number
\[
  \mathcal N(t)=\int_{\mathcal B} n(\delta R_c J^* W_{\mathcal D} J R_c)\,dk,
       \qquad n(L)=\sum_j\min(1,\sigma_j(L)^2)
\]
obeys the right side of (T1) with exponents \(150,15\) in place of \(1200,110\) as long as \(64\delta^2\le t\le\delta/64,\ d_0<h/100\), and \(\delta<4[B(1+K)]^{-1200}\). In this count one can use any \(W\) satisfying (A3) with \(|\widehat W(q)|\le |v_q|\). The scalar case has \(J=1\). We use ordinary \(dk\), so that for a mode mask its integrated trace is the volume of the mask in momentum space.

**Theorem 21 (proved, counterexample to a stronger count).** There are scalar profiles with an axial low part \(U\) of bandwidth below \(\sqrt\delta\) and a planar part \(W_0\) supported at frequencies of length at least \(1/4\) such that, at the trial energy 1, the following holds. Take
\[
 0<\delta\le e^{-10000},\quad
 Y=\log(2/\delta),\quad \delta^{1/8}\le\beta\le1,\qquad
 N=\lceil(\beta\delta)^{-2/3}\rceil,\quad
 \mu=10^{-6},\qquad g=\frac{\mu\beta\delta}{64\sqrt N}.
\]
Let \(W\) be the Fourier restriction of \(W_0\) to \(|\mathbf Q|=2\). For every \(1000\delta^2\le t\le g\),
\[
 \begin{split}
    \mathcal N(t)&\ge 10^{-25}\delta^{11/6}\beta^{4/3}/Y ,\\
    \int_{\mathcal B}\|\delta R_c W_{\mathcal D} R_c\|_{\rm HS}^2\,dk
        &\ge 10^{-28}\delta^{5/2}\beta^2/(Y\sqrt t).
 \end{split}                                                        \tag{T2}
\]
The first estimate even holds for the number of singular values at least one. These lower estimates also hold with \(W_0\) in place of \(W\), with the full axial operator instead of the cylinder, and with \(X=R(H-D)R\) and the measure \(\mathcal A\) of C.1–C.6 of [CURVED.md](CURVED.md) at \(h=1/8\), at the indicated \(t\) treated as a trial width parameter. In the last case \(D\) uses the whole profile. The example has
\[
           \mu^2\beta^2/4\le Z^2\le\mu^2\beta^2
\]
for \(K=1\), and the same bounds on the squared Fourier mass at length 2. Thus the first power in (T2) matches the second term of (T1) in the count up to logarithms and constants. In particular \(\beta=1\) rules out a uniform square estimate with any fixed logarithmic loss for this count. The second estimate at \(t=1000\delta^2\) is of order at least \(\delta^{3/2}/Y\) then.

No claim of an actual gap near the trial energy is needed in the counterexample. We give the cell sizes below in wavelengths at this energy. The detailed proof, through T.5, is **proved**.

## T.1. Rank estimate in the equatorial region

Use the proof of Theorem 20. In the proof of (T1), assuming its failure gives all the same smallness conditions there. Just one term in (A4) needs to be treated differently. Split off the lifts defining \(Z\), calling this part of \(W\) the core. Use this split only for the cylindrical count, so no separate sup norm on the pieces is needed in (A5). The complement has the full bound (A4), since the only use of (A1) was for the separated lifts in A.2. The same argument applies to the count independently of the gap. In particular (A4) for the complement needs just the specified range of \(t,\delta,d_0\).

Use (L7)–(L12) of [LAYERED.md](LAYERED.md) as in A.2 on the core. Write \(a=u^2+E-1,\ b=|\mathbf u+\mathbf Q|^2+F-1\) for the two full spectral detunings, and \(E,F\) for the axial energies. The part with \(|\Psi|>4\delta\) has integrated squared Hilbert–Schmidt norm, including the contrast factors, at most \(10^{25}\delta^2 Y^5\) as in A.2. This splitting means masking entries in the two axial eigenbases. In the other part we have
\[
                -3\delta\le E,F\le 10 d_0^2
\]
by the formula for \(\Psi\) and \(|4-Q^2|\le d_0^2\). Put
\[
                   r=\delta^{4/3}\max(Z,\delta^{1/8})^{4/3}.
\]
The entries with \(\min(|a|,|b|)\le r\) have integrated rank at most \(10^4 d_0 r\). Indeed count all available rows with \(|b|\le r\) and columns with \(|a|\le r\) and the indicated axial energies, independently of the transfers. Each axial level contributes planar area at most \(2\pi r\) by unfolding. The integrated number of axial levels on one string is at most \(8d_0\) by the variational principle and unfolding the free condition \(z^2\le 10d_0^2+3\delta\). This argument sums the rank **once** across all transverse displacements, with both copies included for Maxwell.

On the remaining entries replace \(t\) by \(r\) in the two squared weights at cost at most 4, since both detunings exceed \(r\) in modulus. Here \(64\delta^2\le r\le\delta\) in the small range. By (L8) the integrated transverse cost is at most \(35000 Y^3/\sqrt r\) before that factor. By (L12) at \(s=4\delta\) the integrated axial cost summed over lifts, for each of the four possible axial matrices, is at most \(10^9 Y\sqrt\delta\,Z^2\). In particular the integrated squared Hilbert–Schmidt norm for this piece costs at most
\[
                       10^{20}Y^4\delta^2 \sqrt{\delta/r}\, Z^2 .
\]
Combining a rank part and a squared Hilbert–Schmidt part as in (M8) of [MULTISCALE.md](MULTISCALE.md), and using \(\sqrt\delta\, r+\delta^2 Z^2\sqrt{\delta/r}\le 2(\delta^2+\delta^{11/6} Z^{4/3})\), proves the stated upper count.

For (T1), apply (A5) and the two frame replacements of A.1 before using this count. Multiplication on either side by matrices of norm at most \(D_*^4\sqrt Y\), \(D_*=B(1+K)\), increases \(n\) by a factor at most \(D_*^{16}Y^2\) for both sides together, by singular value comparison. Thus in F.7 of [CONES.md](CONES.md) the equatorial term now has integrated \(n\) at most
\[
       D_*^{170}Y^{17}(\delta^2+\delta^{11/6}Z^{4/3})
\]
apart from the same operator error \(A^{-4}\). The other terms are unchanged. Combine them by (M8) and use F.7's inertia comparison. Even multiplying this last bound by \(10^4 A^4\) for the number of pieces and comparison leaves the required contradiction to (T1).

## T.2. The trap

For the lower bound set
\[
 C=8Y,\qquad \kappa=\sqrt\delta/(20Y),\qquad
 a(z)=C\kappa\sin(\kappa z),\qquad
                    -\delta U(z)=a(z)^2-a'(z).
\]
Here \(z\) is axial position. Thus \(\|U\|_\infty\le .2\). The one-dimensional Schrödinger operator \(H_z=-\partial_z^2-\delta U\) is a nonnegative square \((\partial_z+a)^*(\partial_z+a)\) in every quasi-periodic fibre. It has the periodic null solution \(v=\exp(C\cos(\kappa z))\). Every fibre has a normalized eigenvector \(f\) with eigenvalue between 0 and \(\delta^4\). Indeed use the trial function \(v\chi\) on \(|\kappa z|\le\pi\), where \(\chi\) is one up to \(\pi/3\) in absolute argument and decreases linearly to zero at \(2\pi/3\), staying zero beyond. The quotient is \(\int v^2|\chi'|^2/\int v^2\chi^2\le10\kappa^2 e^{-C/2}\) by restricting the denominator to \(|\kappa z|\le\pi/6\) and using \(\cos(\pi/6)>.8\). This suffices. Existence of the lowest eigenvalue follows directly by Fourier truncation compactness of the form unit ball with bounded \(L^2\) norm, since the tails have squared norm \(O(R^{-2})\) beyond frequency \(R\), or by compactness of the free resolvent and bounded perturbation.

We can truncate \(f\) to axial momenta of modulus at most \(\delta^{1/4}\), then renormalize to a vector \(f_*\) satisfying
\[
                           \|H_z f_*\|\le 2\delta^4 .               \tag{T3}
\]
In fact on momenta above \(s\) in absolute value the eigenvector equation gives a tail norm bound \(.2\delta/(s^2-\delta^4)\) times the tail norm above \(s-2\kappa\). For \(s\) from \(\delta^{1/4}-2\kappa\) down through 20 more such steps the factor is at most \(\sqrt\delta\). Thus the tail above the first cutoff here has norm below \(\delta^{9}\). The truncation error in the equation is a commutator with \(-\delta U\), using only this tail at the two sides of the boundary. This proves (T3).

## T.3. A bounded family of gratings

Choose planar unit vectors \(e_j,\ 0\le j<N\), of rational coordinates, within \(.01/N\) of the equally spaced directions at angles \(j\pi/N\). For example set \(s=1000N,\ r=\operatorname{round}(s\tan((j\pi/N-\pi/2)/2))\) and take
\[
                 e_j=(-2rs,s^2-r^2)/(s^2+r^2).
\]
The angle error is bounded by the derivative of twice the arctangent, and the denominators are at most \(2\cdot10^6 N^2\). Let \(L\) be the product of these \(N\) denominators. The period cell in trial wavelengths has sides \(L,L,1/\kappa\), with \(L\le(2\cdot10^6 N^2)^N\). Put
\[
       W_{\rm lin}(x)=\frac{\mu\beta}{\sqrt N}
                   \sum_{j=0}^{N-1}\epsilon_j\cos(2e_j\cdot x),
                  \qquad x\in\mathbb R^2.
\]
For independent fair signs the two-sided tail at each point is at most \(2\exp(-u^2/(2\mu^2\beta^2))\) at level \(u>0\), by the exponential moment estimate using \(\cosh t\le e^{t^2/2}\). Clip at \(\pm\beta/100\). The expected squared \(L^2\) error in cell average is less than \(10^{-40}\mu^2\beta^2\), by integrating the tail \(2v\Pr\{|W_{\rm lin}|\ge v+\beta/100\}\) over \(v>0\). Choose signs with at most this error.

Apply a planar high frequency cutoff to the clipped profile. Take identity minus the product in the two coordinates of the triangular-combination multipliers of A.1, with \(n=\lceil L/4\rceil\) in each. This kills all modes of length below \(1/4\), preserves all modes of length 2, has sup norm as an operator at most 10 and contracts the \(L^2\) norm since the multiplier is in \([0,1]\). Call the result \(W_0\). Then
\[
 \|W_0\|_\infty\le\beta/10,\qquad
 \|W_0-W_{\rm lin}\|_2^2\le 10^{-40}\mu^2\beta^2 .
\]
Consequently \(V=U+W_0\) is admissible. The error bound holds also for the Fourier restriction \(W\) to length 2, since \(W_{\rm lin}\) is supported there. By orthogonality \(\|W_{\rm lin}\|_2^2=\mu^2\beta^2/2\), which proves both power claims. For the trial count we do not need an \(L^\infty\) bound on \(W\), which has finite support for the fixed lattice. By Theorem 22 the widths of **all** actual gaps of \(V\) are bounded by \(2\cdot10^5\delta^2\).

## T.4. The compressed interaction

Fix \(1000\delta^2\le t\le s\le g\). This range is nonempty since
\(g\ge\mu(\beta\delta)^{4/3}/(64\sqrt2)\). Use the \(2N\) directions consisting of the \(e_j\)'s and their negatives. For each such \(e\) take the planar rectangle
\[
       \mathcal P_e=\{e+u e+v e^\perp: |u|\le s/10,\
                                       |v|\le\sqrt s/10\}.
\]
The perpendicular sign choice does not affect the set. It has area \(s^{3/2}/25\), \(\big||p|^2-1\big|\le s/4\) on it, and \(\mathcal P_e-2e=\mathcal P_{-e}\). No other signed transfer \(2e'\) takes any point of it into \(\big||p|^2-1\big|\le s\). Indeed \(\ell=|e-e'|\ge 1/N\) by the angles and the chord formula, and
\[
        |p-2e'|^2-|p-2e|^2
             =4p\cdot(e-e')\ge 2\ell^2-4|p-e|\ell>s+s/4 ,
\]
using \(N^2g\le 10^{-7}\) from the ceiling in \(N\). The rectangles are mutually disjoint by the same separation.

In a quasi-periodic fibre select all planar momenta \(p\) of this union. For each use the unit vector \(v_p\) with that momentum and axial factor \(f_*\) of (T3) at the common axial phase. Let \(R\) be the exact reference weight \(R_c\) on the cylinder or its full-space counterpart \((|-\Delta-1-\delta U|+t)^{-1/2}\) on the fibre. On the selected vectors
\[
                    \|R^{-1}v_p\|^2\le 2s ,
\]
by (T3) and \(\langle v,|H|v\rangle\le\|Hv\|\) for a unit vector. The vectors \(R^{-1}v_p\) for distinct \(p\) are orthogonal by planarity of the momentum decomposition for the reference. Thus the matrix between the \(v_p\)'s of multiplication by \(\delta W\), or by \(\delta W_0\), is a compression of the corresponding weighted interaction by maps of norm at most \(\sqrt{2s}\) on the two sides. The same assertion holds for the ideal \(W_{\rm lin}\) with the same maps.

For \(W_{\rm lin}\) this compressed matrix is a permutation with signs times \(\mu\beta\delta/(2\sqrt N)=32g\). Its dimension integrated over quasi-momenta is \(2\kappa N s^{3/2}/25\) by unfolding the planar labels. The difference for the actual planar part has integrated squared Hilbert–Schmidt norm at most
\[
                100\kappa s^{3/2}\delta^2\,10^{-40}\mu^2\beta^2 .     \tag{T4}
\]
For each possible error transfer \(q\) the two planar momenta must both lie in the annulus of squared half-width \(s\) at radius 1. Since \(|q|\ge1/4\), their coordinate along \(q\) lies, for the input, in an interval of length \(2s/|q|\) by subtracting the squared radii. At each such coordinate the remaining coordinate has length at most \(4\sqrt s\) by the single annulus restriction. This bounds the area by \(100s^{3/2}\). Multiply by \(\kappa\) and sum squared coefficients to get (T4). This argument uses only occupied transfers in a finite box.

Remove right singular directions of this difference at singular values \(>16g\), of integrated count at most (T4) divided by \((16g)^2\), less than \(\kappa N s^{3/2}/1000\). The ideal matrix still acts with norm \(32g\) on every unit vector in the remaining space. By the triangle inequality and the variational characterization of singular values, the original weighted matrix has at least \(\kappa N s^{3/2}/100\) integrated singular values \(\ge 8g/s\). Here we used the two factors of \(\sqrt{2s}\) for the compression. The full-space version is compact on each fibre by compactness of the scalar resolvent there, or the argument can be made directly on the indicated finite-dimensional subspaces.

Take \(s=g\) for the count. For the squared Hilbert–Schmidt norm take \(s=t\) and multiply the count by \((8g/t)^2\). These give (T2), since
\[
   \kappa N g^{3/2}/100 \ge
              10^{-25}\delta^{11/6}\beta^{4/3}/Y,\qquad
   64\kappa N g^2/100 \ge 10^{-28}\delta^{5/2}\beta^2/Y .
\]
Here \(N^{1/4}\ge(\beta\delta)^{-1/6}\) suffices in the first estimate.

## T.5. Angular references

For clarity, the same failure persists when using the angular cuts of Theorem 11. Apply C.1–C.6 with \(h=1/8\), the trial \(t\) and \(V=U+W_0\), without assuming a gap. No crossing or gap inequality is used in this part. Fix both displacements, call them \(s_1,y\) to avoid conflict with \(s\), and use physical momenta \((p,z)\) as in T.4, changing the quasi-momentum by the sum of displacements. Thus the shell tests and the angular directions use \((p,z)-s_1-y\). The kinetic detuning is \(|p|^2+z^2-1-|y|^2\). Every \(v_p\) above lies in the retained shell because \(|z|\le\delta^{1/4}\) on its support, \(s\le g,\ |s_1|\le A^{-12},\ |y|\le10\delta,\ A=8\cdot10^5\). Within each angular cell the only possible interactions are from \(U\), since a planar transfer from \(W_0\) has length at least \(1/4\), greater than the diameter of the cell with the radial shell included. Hence \(D\) preserves each planar momentum.

Keep a matched pair of rectangles' momenta \(p,p-2e\) if at **both** of them all directions for \(|z|\le\delta^{1/4}\) stay in one good cell per momentum. Each pair is kept with probability at least \(1/2\) in the rotation average. Indeed either direction differs from its value at \(z=0\) by at most \(4\delta^{1/4}\). By (C6) the union of the two collar and exceptional probabilities is at most
\[
          10^8 A^{10}Y^{70}\delta^{1/4}<1/2
\]
in the indicated range, by taking logs starting at \(Y=10000\) and noting the decrease thereafter. This uses no independence. On a kept label \(D v_p\) is the projection to its cell of the action with \(U\) alone and the indicated kinetic detuning. Thus \(\|R^{-1}v_p\|^2\le t+s/4+100\delta^2+2\delta^4\le2s\) for the actual angular weight \(R\). Orthogonality at different \(p\) still holds. Between these vectors \(H-D\) is exactly minus the interaction from \(\delta W_0\). The axial part gives zero also on diagonal entries because the whole support at a selected \(p\) is in a single cell. The matched pairs retained are invariant under the ideal permutation. The integrated ideal dimension in T.4 loses at most a factor two. Bound (T4) is unchanged for the restricted matrices. Thus the lower bound \(\kappa N s^{3/2}/100\) on the integrated number of singular values at least \(8g/s\) still holds, also allowing for the \(y\)-measure of total mass \(4\pi/3\). This proves the last assertion.

## T.6. Tests and meaning of the counterexample

**Numerical.** See the scripts and matching outputs with the following stems. Parameters are enlarged for the finite tests.

* trap_pilot used four planar transfers on the circle of radius 2 with a slow trigonometric axial trap. The sampled lowest axial band ended near \(6.43348\cdot10^{-6}\) at both cutoffs 14 and 22. In one sampled fibre the nearest sum with the bottom axial level had distance .070 from the test energy, while axial level index 10 (zero based) gave distance .00139. A 637-dimensional generalized plane-wave calculation and the separated test at 1 both counted 208 eigenvalues below 1. The weighted Bragg entry for one pair was above 9 at exact incidence. This illustrates the difference between a large weighted interaction and a complete gap.
* trap_geometry tests the rational directions, separated rectangles, compressed counts, axial factorization and cutoff, annulus overlap, clipping and the exponents. The tests include \(\delta=10^{-5}\) for the axial operator in scaled units. Its computed energy is at numerical noise level. The tiny theoretical tail there is justified only by the proof. The random clipping test clips at two standard-deviation scales for visible errors, much earlier than the estimate.
* axial_rank checks the decomposition into a rank part and weighted Hilbert–Schmidt part with finite axial eigenbases and tests the optimization in T.1. Tests from AXIAL.md and LAYERED.md also apply.

**Limitation.** The counting comparison from an assumed gap is one way. These data give many singular values large enough to meet a necessary condition for a gap, yet the class of examples obeys a log-free square upper bound by a different argument. A general obstruction at exponent two would need to account for the concentrations of the large singular values, or use different quantities.
