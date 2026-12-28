# Direct numerical check of the flow

**Status.** Numerical with mesh, cutoff, and residual checks. The refinement errors here are empirical. The proofs of sign and onset and the certificates in this directory are independent of this computation. Run

    python3 flow.py > flow.txt

with NumPy and SciPy, or use e.g. `python3 flow.py 3 1.0986122886681098 12 64 12 debug` to inspect a single solve. [Stored output](flow.txt) retains extra digits for comparing runs.

* The code computes the unbiased and shifted log odds from the positive series of [De Nardis et al. (28)](https://arxiv.org/pdf/1308.4310). It integrates the current in (22) directly. The independent variable is \(t=\beta/\lambda\) with \(\lambda>0\). Instead of placing a fixed rapidity grid across a moving discontinuity, use the two tails and the crossing-time parametrization in §5 of [stationary.md](../stationary.md). The tails use composite Gauss quadrature. The moving zero \(\kappa(t)\), dressed charge and velocity numerator are iterated together. Each update uses frozen fillings to solve two linear dressing problems, then updates each zero by the dressed numerator divided by its rapidity derivative.
* Lobatto nodes \(t_i\) of the Chebyshev polynomial of degree \(N\) are used for interpolation in the counting field. With \(L_j\) the Lagrange cardinal polynomials, \(I_{ij}=\int_0^{t_i} L_j(t)\,dt\) is constructed in a Legendre basis. Let \(A_i(k)=\lambda\sum_j I_{ij}h_j(k)\) and \(k_j=\kappa(t_j)\). The switched continuation of the filling on the swept strip uses log odds \(\ell_R(k_j)+A_i(k_j)-2A_j(k_j)\), the unswitched one uses \(\ell_R(k_j)-A_i(k_j)\). Their weights in a rapidity integral at \(t_i\) are \(-\kappa'(t_j) I_{ij}\) and \(-\kappa'(t_j)(I_{Nj}-I_{ij})\), respectively. This splits the kink at \(t=t_i\) before quadrature.
* The paired answer and two comparisons are computed independently through a fixed-sign log-pressure equation, with separate breakpoints for the reservoir and the logarithm. These are \((0,0),(\kappa(0),0),(\kappa(0),\kappa(0))\) for \(g\), \(f_{\rm fixed}\) and \(J(0)\) in (G2) respectively. All values are in units of \(d^2\). Each gap column is the corresponding prediction minus the paired answer. The column for \(g\) includes the leading tail term from [finite.md](finite.md). The gaps are direct differences with the same cutoff.
* The outer fixed-point changes and zero updates are required below \(2\,10^{-13}\), the inner linear dressing changes below \(5\,10^{-14}\), and the fixed-sign iteration changes below \(2\,10^{-14}\). The files show the effect of raising the time and panel orders at cutoff 32, doubling the rapidity cutoff at fixed order and then increasing both again. For \(c/d=3,\lambda=\log 3\) the BFT gap is about \(0.00105455\). Raising orders 8 to 12 at cutoff 32 changes it by less than \(6\,10^{-11}\). Going from 32 to 64 changes it by less than \(2.1\,10^{-9}\), and going to 96 at order 16 by less than \(1.2\,10^{-10}\). The computed \(g\) at the last resolution lies in the independently certified interval. The gap exceeds the rigorous lower bound. The flowing zero starts near \(0.20828c\) and passes through zero, ending near \(-0.0000894c\).
* As a small-field check at \(c/d=3\), \(720(f_{\rm dyn}-g)/(d^2\lambda^6)\) is about \(0.24471,0.23307,0.22760\) at fields \(0.2,0.1,0.05\), moving toward the certified \(0.222355\). The fixed-sign counterpart is about \(0.28044,0.27312,0.26985\) versus the predicted \(0.266826\). At field \(0.05\) the last two resolutions differ by less than \(10^{-6}\) in these scaled values on this run. Smaller fields risk subtractive loss of precision. No coefficient is determined by fitting this sequence.

## Centered check of the nonanalyticity and the final zero

Run the following with the same dependencies.

    python3 centered.py > centered.txt

The [results](centered.txt) are numerical, with the same mesh sensitivity checks. Here the left density is \(d_m e^{-\lambda/2}\), \(c/d_m=3\). The two slope columns give
\[
 \frac{1}{\lambda}\left[\frac{720(f-g)}{d_m^2\lambda^6}-
             \frac{b{\cal C}(c,d_m)}{d_m^2}\right],\quad
 b=300\ \text{or}\ 360 .
\]
This uses the change from left-density units by \(e^{-\lambda}\), and the rounded center of the certified enclosure. By (P1) the limits are about \(-0.11855,-0.20746\). The corresponding numbers at field \(0.05\) are \(-0.11297,-0.19740\) at the finest mesh, with changes under \(3\,10^{-6}\) from the preceding mesh. At \(0.025\) the errors from subtracting almost equal quantities grow appreciably. The BFT value changes by about \(0.00049\) between the last two meshes there. The retained precision of the input certified midpoint contributes at most \(5\,10^{-8}\) to either column at these fields.

The column KappaFinalScaled reports \(\kappa(1)/(c\lambda^5)\). For comparison the last three lines give a direct quadrature of \(-4E_F/(5cM)\) in (U5) at the mean density, using the dimensionless conventions of [certification.md](certification.md). The result is about \(-0.00005491\), with changes below \(3\,10^{-12}\) on the last refinement. The actual scaled zero at field \(0.05\) is about \(-0.00005248\), changing by about \(2.1\,10^{-7}\) on that refinement. Its smallness makes the subtraction of the two large-rapidity tails sensitive to the cutoff at smaller fields. Even the sign is wrong with cutoff 32 at field \(0.025\). These comparisons test the asymptotic formulas independently of their derivation. Mesh differences are diagnostics. They give no rigorous error enclosures.
