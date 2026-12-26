# How far the two upper error bounds in the seed can go

## B1. Statement

**Proved.** Use [NOTES.md](NOTES.md) Sections 1 and 5, including the convention S for the supplied `Solution.lean`. In this part write \(W,M,N\) for \(W_c,M_c,N_c\), \(\kappa\) for \(\kappa_0\), \(b\) for `step`, and \(D_b\) for `binCount`. Thus \(N\) is a cutoff in a local trial, unrelated to the number of electrons in the physical box. A design consists of **any** inputs to S 57971–57987, `physical_comparison`, satisfying all its hypotheses, including `Regular` and `Control` at **every** shift. The two scalar allowances \(D,E\) there can be chosen arbitrarily large. For each such design put
\[
 \delta=\max\left\{
   \frac{k^2}{\nu} E_{\rm quad},
   \frac{k^2d^3}{\nu}\max_{\text{shifts}}\mathcal R
 \right\}.
\]
Here \(E_{\rm quad}\) and \(\mathcal R\) are precisely `continuumError` and `energyResidual` in S 57868 and 56547, before any asymptotic bounding of the number of modes. All quantities inside this maximum are nonnegative. Denote the infimum of \(\delta\) at \(g=1/k\) by \(D_*(g)\), and by \(D_=(g)\) if we impose the additional constraint \(\kappa=b\) as in the first design in Section 5. There are absolute positive upper and lower comparison constants for
\[
 \boxed{\displaystyle
 D_*(g)\asymp (g z^{7302})^{1/6652},\qquad
 D_=(g)\asymp (g z^{8378})^{1/8804},\qquad z=\log(1/g).} \tag{B1}
\]
These comparisons remain true on including \(\max_{\text{shifts}}\delta_H\) and \(|X_z-X|\) in the maximum. This gives the same orders on the upper side of milestone 1 via (U). In particular no choice of the cutoffs alone can make **both** these nonnegative errors \(O(g^{1/6652})\), even with independent \(\kappa,b\). The result concerns specific error bounds, and allows for improvement by changing the estimates or the trial. It gives no lower bound on the error of the physical energy, or even of the energy of a particular trial.

## B2. Necessary inequalities

**Proved.** It suffices to consider \(\delta\le g^{1/9000}\). Otherwise \(\delta\) dominates both targets for sufficiently small \(g\). In particular \(\log(1/\delta)\gtrsim z\). We will use this one-sided inequality without initially assuming an upper bound on the growth of any of the parameters. From `integratedFee` (S 57226), `innerFee` through `ultravioletFee` (S 57862–66), `bulkPrice` (S 57341) and `bulkLoss` and `slopeLoss` (S 57286–87) we obtain
\[
 \frac1R+\frac{a^2}g+
 R\left(\frac{s_{\rm skin}+d^3\nu_cD_b}{a}
 +\log(R/a)\left[\kappa^2+\frac WM+b+
 \frac{\zeta+\gamma}{\kappa a}\right]\right)\lesssim\delta . \tag{B2}
\]
Indeed, `sparseLoss` is S 56017 and both `hardFactor` and `quadratureFactor` are at least `priceFactor`, since the weight is at least one. Subtracting one from S 52887 bounds \(b+2(\zeta+\gamma)/(\kappa a)\) from above by this difference, by \(e^b\ge1+b\). Here \(\zeta\) is the padding, which by `Admissible` (S 52195) and `Comparison` (S 57329) is at least \(50 R d M\). All terms of the residual are nonnegative by inspection of S 56547–51, 56450–59, 56242–46, 55340–43, 54150, 14208, 11880 and the hypotheses (in particular \(a\le Q\le1/2\le R\) and \(\nu_c>0\)). We can therefore take single summands.

Since \(a\lesssim\sqrt{g\delta}\) and \(R\gtrsim1/\delta\), both \(\log(R/a)\) and \(\log(R/Q)\) are \(\gtrsim z\). Define \(b_*=\delta^2/z\). Then
\[
 \kappa^2,\ W/M,\ b\lesssim\frac{\delta}{Rz}\lesssim b_*,
 \qquad
 d\lesssim\frac{\delta\kappa a}{R^2 M z},
 \qquad D_b\gtrsim z^2/b_*^2 . \tag{B3}
\]
For the last bound, S 34141, 36066, 51918 give \(D_b=(1+\lfloor\log(C_{\rm gap}/\gamma)/b\rfloor)^2\) with \(C_{\rm gap}\ge1,\ \gamma\le a\). S 55593 gives \(W\ge1\), so \(\log M\gtrsim z\) too.

Write \(\Lambda=d^3/(\nu g^2)\) as in Section 5. The S 56303 mass constraint
\[
 (D_m+1)e^{1-\theta N/2}\le1/2
\]
gives \(N\ge1\), where \(D_m\) counts modes at the shift in question. The last term in S 55340–43, `fieldRemainder`, gives a lower bound on the residual by a constant times \(v_a(\mathcal B y_0)^2\), where \(\mathcal B=3(4N+5)^3\). S 55243–44, 55621–25 and 56243–46 give
\[
 v_a\ge2\mathcal B v_{\rm low},\qquad
 v_{\rm low}\gtrsim g\sqrt{Q/d^3},\qquad
 y_0^2\gtrsim\frac{g^2 z}{\kappa^2 Q d^3}.
\]
Here the divided price contains \(1+\log(R/Q)/\log 2\), and the coefficient in the low norm is at least \(5c\). Thus
\[
 \delta\gtrsim \frac{g N^9 z}{\kappa^2\sqrt{d^3 Q}},
 \qquad
 Q\gtrsim\frac{g^2 N^{18} z^2}{\kappa^4 d^3\delta^2}. \tag{B4}
\]
Already \(d\le a\lesssim\sqrt{g\delta}\), \(\kappa\le1\) imply \(Q/a\gtrsim\delta^{-4}\). This excludes even a very thin soft annulus. It follows that \(\log(Q/a)\gtrsim z\).

The product \(\Lambda\eta B_C\) from `softPenalty` gives
\[
 \delta\gtrsim
 \frac{1+\log(Q/a)}{\kappa}\frac{z^3}{\sqrt W},
 \qquad W\gtrsim \frac{z^8}{\kappa^2\delta^2}. \tag{B5}
\]
Here the profile error in S 50164 contains the **cube** of \(1+\log(M+1)\), \(\eta\) is at least the profile error by S 53465, and \(B_C\) uses `scaleCharge` and `logSize` from S 54938, 55687, 55738–41.

### The number of modes

**Proved.** We need a lower bound on the actual count, since the seed's upper estimates for the count, even optimized, would give no obstruction. We claim
\[
 \max_{\text{shifts}} D_m \gtrsim \frac{Q^3}{d^3}\frac{z^2}{b_*^2}. \tag{B6}
\]
For a lattice transfer \(q\in d\mathbb Z^3\) with \(r=|q|\in[Q/2,Q]\), one orientation of \(\{q,-q\}\) occurs in the half-annulus (S 52001–42, 53112–25). There are \(\gtrsim Q^3/d^3\) such pairs by covering a slightly smaller shell by cubes of side \(d\), since \(d/Q\lesssim\delta^4\). Fix an orientation. We count lattice points \(p\) with gap coordinates
\[
 x=(1-|p|^2)/2\in[r l,2r l],\qquad
 y=(|p+q|^2-1)/2\in[r l',2r l']
\]
for dyadic \(l,l'\in[\delta^{1/4},1/16]\). Use half-open intervals at shared endpoints. There are \(\gtrsim z^2\) rectangles. With axis \(q/r\), the longitudinal coordinate is \(t=(x+y)/r-r/2\), the squared transverse radius is \(1-2x-t^2\) and integration over azimuth gives \(dp=(2\pi/r)\,dx\,dy\). The squared radius stays uniformly positive on each rectangle and even on enlargement by a factor \(5/4\) about its center, since \(r\le1/2\). Hence the number of points in a rectangle times \(d^3\) is \(\gtrsim r l l'\). Indeed take its middle halves and cover their inverse image by cubes centered at lattice points. Both gaps change by at most \(C d\) in each cube near the unit sphere, and \(d\lesssim r\delta^4\).

These are all possible edges of the local basis by `full_lune` (S 53121). The conditions `eligible` of S 51922–26 are automatic except for `cellGood`. In fact \(s_{\rm skin}\lesssim a\delta/R\) by (B2), the outer radius is at least \(R/2+2\), and \(x+y\ge2r\delta^{1/4}\ge\kappa r\). At each point the proportion of shifts failing one of the two good-cell conditions is at most \(24W/M=o(1)\) by S 50337–50 and a union bound. For each shift the mode count is twice the number of retained bins summed over the chosen orientations (S 53126–33 and 55852–67). By S 51460, 51490–51504 and 51948–85 a bin has population twice the spatial count of eligible lattice points and is retained at population at least \(\nu_c\). The discarded volume in a rectangle is therefore at most
\[
 d^3\nu_c D_b\lesssim \delta a/R=o(r l l').
\]
This bound holds even if we charge all the discarded points at that transfer to one rectangle. Consequently the retained lattice volume averaged over shifts is \(\gtrsim r l l'\) in each rectangle.

A bin meeting the rectangle permits variation at most \(C b_* r l\) in \(x\), and \(C b_* r l'\) in \(y\) there. Indeed each index is the integer part of the logarithm of the padded gap divided by \(\gamma\) inside the logarithm and by \(b\) outside (S 34141 and 51918–19). The cap and lower truncation do not interfere there, since \(C_{\rm gap}\ge1\), and \(\gamma+\zeta\lesssim\delta\kappa a/(Rz)\) by (B2). The ratio of padded gaps of equal index is at most \(e^b\le1+C b_*\). Thickening lattice points by their cubes preserves the two width estimates since \(d\lesssim r\delta^4=o(r b_*\delta^{1/4})\). The change of variables above now gives volume at most \(C b_*^2 r l l'\) per bin in the rectangle. A single bin can meet only a bounded number of the rectangles, by the same ratio bound. Dividing, summing over the rectangles and transfers, and taking the maximum at least as large as the average proves (B6). No shift needs to work pointwise for every rectangle.

### Elimination

**Proved.** Take a shift giving (B6). The mass constraint gives \(\theta N\gtrsim z\) because \(\log D_m\gtrsim z\). The mean constraint in `Control` (S 56493) and the formula for `meanBudget` give
\[
 N\gtrsim z B_{\rm mean}\gtrsim
 \frac{g^2 z^2}{\kappa^2 d^3 a}. \tag{B7}
\]
S 52988 gives \(e_P\gtrsim N^2 D_m/\nu_c\) by dropping the factor \((1+u_P)^{2N}\ge1\) before subtracting one. Hence `kineticError` (S 56305) costs
\[
 \delta\gtrsim\Lambda e_P D_m^2 D_b Q N
 \gtrsim\frac{N^3 Q^{10} z^8}{g^2d^6\nu_c b_*^8}.
 \tag{B8}
\]
Write \(x=d/\sqrt g,\ h=a/\sqrt g,\ q=Q/\sqrt g\). Combining (B8) with the sparse constraint \(\nu_c\lesssim\delta a b_*^2/(R d^3 z^2)\) gives
\[
 g\lesssim\frac{\delta^2 h x^3 b_*^{10}}{R N^3 q^{10} z^{10}} . \tag{B9}
\]
To maximize this last upper estimate, use successively
\[
 \begin{gathered}
 R\gtrsim\delta^{-1},\qquad h\lesssim\sqrt\delta,\qquad
 \kappa\lesssim\sqrt{b_*}\quad(\text{or } b_*\text{ if tied}),\\
 W\gtrsim z^8/(\kappa^2\delta^2),\qquad M\gtrsim WRz/\delta,\qquad
 x\lesssim \delta\kappa h/(R^2 M z),\\
 N\gtrsim z^2/(\kappa^2 x^3 h),\qquad
 q\gtrsim N^{18}z^2/(\kappa^4 x^3\delta^2).
 \end{gathered} \tag{B10}
\]
In the independent case these imply
\[
 x\lesssim\delta^{21/2}z^{-23/2},\quad
 N\gtrsim\delta^{-34}z^{75/2},\quad q\gtrsim\delta^{-1299/2}z^{1427/2},
\]
and in the tied case
\[
 x\lesssim\delta^{27/2}z^{-13},\quad
 N\gtrsim\delta^{-45}z^{43},\quad q\gtrsim\delta^{-1721/2}z^{819}.
\]
Thus \(g\lesssim\delta^{6652}z^{-7302}\) or \(g\lesssim\delta^{8804}z^{-8378}\), as claimed. In particular these are uniform lower bounds for the two infima.

**Computer-assisted (certified), algebra only.** [PriceLimit.lean](lean/PriceLimit.lean) verifies this elimination directly with additive slack in logarithmic variables. The variables \(G,L,Z,R,A,S,W,M,X,J,Q,n\) there are respectively the logarithms of \(g^{-1},\delta^{-1},z,R,h^{-1},\kappa^{-1},W,M,x^{-1},N,q,\nu_c\). There are separate inequalities for sparsity and kinetic cost. The two implications and the equality schedules at zero slack are checked by `trial.sh`.

## B3. Matching designs

**Proved.** For either case use a new small parameter \(\sigma=(g z^T)^{1/G}\), where \((G,T)=(6652,7302)\) or \((8804,8378)\). Set
\[
 \begin{split}
 &R=8+\sigma^{-1},\quad a=\sqrt{g\sigma},\quad b=\sigma^2/z,\quad
 \kappa=\sigma/\sqrt z\quad\text{or}\quad\kappa=b,\\
 &W=\frac{z^8}{\kappa^2\sigma^2},\qquad M=\frac{Wz}{\sigma^2},
 \qquad d=\frac{\sigma\kappa a}{R^2 M z},\qquad
 \gamma=\mathrm{fee}=\frac{\sigma\kappa a}{R z},\\
 &N=C_0\frac{z^2 g^2}{\kappa^2 d^3 a},\qquad
 \theta=\frac{100z}{N},\qquad Q=\frac{g^2 N^{18}z^2}{\kappa^4 d^3\sigma^2},
 \qquad \nu_c=\frac{\sigma a b^2}{R d^3 z^2},\\
 &U=\sqrt g\,\sigma^{-u},\qquad\epsilon=\sigma^u,\qquad
 u=4\ \text{or}\ 5
 \end{split} \tag{B11}
\]
in the same respective order. Round \(W,M,N,\nu_c\) up as they are defined, using the next odd integer for \(M\) when needed. All four unrounded values diverge. Use Section 5 for \(r_o,\Delta,s_{\rm skin},\zeta,C_{\rm gap}\) and the other definitions. \(C_0\) is sufficiently large and fixed. The ratios inside the logarithms in Section 5 are at most powers of \(1/g\) up to fixed factors, with exponents independent of \(C_0\). Thus each logarithm is \(O(z)\) with implied constant independent of \(C_0\) for sufficiently small \(g\) depending on \(C_0\). In particular \(\theta B_{\rm mean}\lesssim1/C_0\) gives the mean constraint, and \(T_{\rm tail}=e g^{50}\).

Here are the checks using the formulas of Sections 5.1–5.3. All entries \([p,l]\) now denote bounds \(O(\sigma^p z^l)\). In products the indices add, and in sums smaller \(p\) takes precedence and then larger \(l\). Reciprocals below use only the parameters of (B11) with two-sided comparability. In particular the powers for \(d/\sqrt{g}, N,Q/\sqrt{g}\) are exactly those following (B10) with \(\sigma\) for \(\delta\). For \(\nu_c\) we have \([-6677,14665/2]\) or \([-8838,8413]\). These show \(d/a,\Delta/a,W/M,(\zeta+\gamma)/a,(G_d+3\kappa d)/(\kappa a),a/Q,Q,U,\theta\to0\), so the geometric and support inequalities of Section 5.1 follow unchanged. Since \(D_b\lesssim z^2/b^2\), elementary cube counting gives **uniformly** \(D_m\lesssim Q^3d^{-3}z^2/b^2\), saving a logarithm compared with replacing \(D_m\) by S `countBudget`. Use this bound also in the Pauli estimates and probes.

|Quantity|Independent|Tied|
|---|---:|---:|
|\(\eta\)|\([2,-3/2]\)|\([3,-2]\)|
|\(L_{\rm slope}\)|\([2,-1]\)|\([2,-1]\)|
|\(R L_{\rm bulk}/a\)|\([1,0]\)|\([1,0]\)|
|\(R d/(Q-4d)\)|\([659,-725]\)|\([873,-832]\)|
|\(D_m\)|\([-1984,2179]\)|\([-2626,2500]\)|
|\(B_{\rm mean}\)|\([-34,73/2]\)|\([-45,42]\)|
|\(N u_P\)|\([4625,-10157/2]\)|\([6122,-5827]\)|
|\(\eta_{\rm pr}\)|\([4591/2,-5041/2]\)|\([6077/2,-2892]\)|
|\(\delta_H\)|\([412,-452]\)|\([546,-519]\)|

This proves `Regular`, `Comparison` and `Control`, including the tail constraint since \(g^{50}D_m=o(1)\). The nonnegative charges of (B2) are all \(O(\sigma)\), as are the seam and full continuum price. For example \(R d^3\nu_c D_b/a=O(\sigma)\) by construction, \(\zeta+\gamma=O(\sigma\kappa a/(Rz))\), and \(\log(R/a)=O(z)\). Also \(|X_z-X|=O(\sigma)\) by (E+).

For the remaining substitution, here are the contributions to \(\Lambda\mathcal R\), hence **including** \(\Lambda\) in both columns. Entries showing only a power \(p\) mean \(O(\sigma^p z^C)\) for some fixed \(C\) and are used only when \(p>1\).

|Contribution before scaling|Independent|Tied|
|---|---:|---:|
|\(\delta_H(B_C+B_D)\)|411|544|
|\(\eta(B_C+B_D)\)|\([1,0]\)|\([1,0]\)|
|\(E_{\rm kin}\)|\([1,0]\)|\([1,0]\)|
|\(\epsilon B_C\)|3|3|
|\(c A_P S_0(Q+12\Delta)\)|\(1857/2\)|\(2455/2\)|
|\(c N_P S_0(U)\)|\(4439/2\)|\(5877/2\)|
|\(T_{\rm energy}\)|330579|437524|
|\(v_{\rm hi}\)|\(5851/2\)|3872|
|\(\mathcal F\) except last term|85|\(223/2\)|
|\(v_a(\mathcal B y_0)^2\)|\([1,0]\)|\([1,0]\)|
|\((1+\epsilon^{-1})c S_0(U)(N^2\mathcal B y_0)^2\)|264|351|
|\(c L_0(K_s+4B_D+\mathcal F)\)|6|6|
|\(c M_0\)|\(6441/2\)|\(8523/2\)|

In particular the three borderline bounds reduce respectively to
\[
 \frac{z\eta}{\kappa},\qquad
 \frac{N^3 Q^{10}z^8}{g^2 d^6 \nu_c b^8},\qquad
 \frac{g N^9 z}{\kappa^2\sqrt{d^3Q}}
   = O(\sigma)
\]
where the equality of order applies to each expression. For the last one, \(v_{\rm hi}=O(\mathcal B v_{\rm low})\) by the probes of Section 5.3 (the upper powers for \(v_{\rm hi}\) are \(6220,16467/2\) while \(\mathcal B v_{\rm low}\) has powers \(5767/2,7633/2\)). For the first one, \(\eta=O(\sigma\kappa/z)\) by the choice of \(W\), and \(\Delta/a\lesssim\sigma\kappa/(R^2z)\). For the second one, substitution of \(\nu_c\) and then \(g=\sigma^G z^{-T}\) gives \([1,0]\), equivalently equality of powers in (B9). This proves the matching upper bounds in (B1) including the optional costs.

**Numerical and exact arithmetic checks.** [scales.py](audit/scales.py) tests the angular moment estimate, the gap-coordinate count and bounds on bin and shift losses in small examples. [price_terms.py](audit/price_terms.py) repeats the substitutions of this section with rational powers and prints the intermediate rates, including all eleven terms in the field remainder. Outputs are [scales.out](audit/scales.out) and [price_terms.out](audit/price_terms.out). The geometric and analytic estimates above are written proofs.

