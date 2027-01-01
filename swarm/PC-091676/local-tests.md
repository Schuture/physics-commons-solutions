# A local window containing one realization of the wave

**Numerical check of proved distributional formulas.** [The local theorem](local-law.md) gives a stationary complex field at fixed physical offsets from an observation point, including all the interference terms. Its random inputs are Poisson marks subject to the subset inequalities (L2). [Normalization](normalization.md) computes the probability of that event. Here we compare three calculations which use very different amounts of information.

* Continuum integration uses only the local target. It predicts the acceptance probability, mean intensity and fourth moment.
* Local simulation uses only the local target and fresh Poisson draws. It predicts a distribution of complex amplitudes at the physical offsets \(x=0,0.5,1.25\).
* Finite-field simulation generates the entire train's discrete data and uses the values of the resulting field at those three points. It uses no Poisson approximation.

Both observation points are at the center of the launch, \(X=T=0\). State 0 is A of the [three-stream test](certificate/README.md). State 1 is B of the [two-height test](shell-cert/README.md). The latter is denser and has an especially strong effect from conditioning. See [local.py](code/local.py), [feasible.cpp](code/feasible.cpp), [local_analytic.json](results/local_analytic.json) and [local_stats.json](results/local_stats.json).

## 1. Continuum and random inputs

Use the radial measures of the respective targets, with masses \(\rho_j(0)\) on their patches. Write \(c=1-K f\) using the exact radial log potential, \(p=f/c\) and \(a=p/\eta\). Approximate the operator \(\sqrt a\,G\sqrt a\) with symmetric quadrature weights on the two sides of the kernel. Each node's self term uses the correction for constant data on that patch, as in the prediction code. Compute the log determinant of identity plus this matrix by Cholesky, subtract its trace (that of the matrix *before* adding identity), and exponentiate. This is a numerical discretization of (N1). For the fourth moment, solve the speed equation on the same mesh with residual below \(10^{-12}\), then integrate (L5). The table shows convergence diagnostics. There is no interval enclosure of these quadratures.

| Radial, angular order per patch | Acceptance 0 | Acceptance 1 |
|---|---:|---:|
| 6, 24 | .612060 | .151064 |
| 10, 40 | .612029 | .151008 |
| 16, 64 | .612020 | .150994 |
| 20, 96 | .612018 | .150990 |
| Local simulation at cutoff 48 | .612183 ± .001346 | .152321 ± .000993 |

In the independent sampler use maximum margin 48 and first generate a Poisson process of intensity \(B f(z)\,dA\,dd\) for both signs together. Retain poles independently with probability \(1/(B\eta c)\), then choose independent fair signs and uniform phases. One can take \(B=5,11\) respectively, since the primary certificate gives \(\eta\ge .8,\ K f\le .75\) and the secondary gives \(\eta\ge .7,\ Kf<.859\). The code also checks each retention probability. From the resulting process, ordered by increasing \(d\), test prefixes with cutoffs 8, 16, 32 and 48. At each cutoff solve (L3) for the realized configuration with a complex double-precision linear solve after eliminating the first list. For the first scalar component this gives
\[
 v=(I+\bar B_0 B_0)^{-1}\sqrt{\bar c_{\rm res}},\qquad
 q=-2i\sum_j\sqrt{\bar c_{{\rm res},j}}v_j,
\]
where \(B_0,c_{\rm res}\) are the matrix and complex residues in (L3), and the bar is entrywise. The same method recovers the unconditioned control by retaining failed configurations too.

## 2. Checking every subset

The code uses a tree search for the first violating prefix. Here is the lower bound behind its pruning. It uses the same Green identity as the theorem. Give each label a disk of radius the smaller of half its height and one third of its nearest-neighbor distance. For an isolated label use half its height. Use \(h_i=\log(2\eta_i/r_i)+10^{-10}\) as diagonal self energies. Together with off-diagonal \(G_{ij}\) they give a positive semidefinite matrix by uniform circle smearing. For a subset \(E\) let \(v_E\) have entries \(s_i 1_{i\in E}\), write \(\|\cdot\|_G\) for this matrix norm, and put
\[
  l_E=\sum_{i\in E}(d_i-h_i),\quad C_E=l_E+\|v_E\|_G^2,\quad
  a_j=d_j+2\sum_{i\in E}s_i s_j G_{ij}\quad(j\notin E).
\]
Thus \(C_E\) is exactly (L2). It has no diagonal term after cancellation. For every extension by a disjoint set \(U\), each expression below is a lower bound on its cost,
\[
 \begin{array}{l}
  l_E+\sum_U(d_j-h_j),\\
  C_E+\sum_U(a_j-h_j),\\
  \tfrac14l_E+\tfrac34 C_E+\sum_U((d_j+a_j)/2-h_j).
 \end{array}
\]
The omitted nonnegative terms are respectively \(\|v_E+v_U\|_G^2,\ \|v_U\|_G^2,\ \|v_E/2+v_U\|_G^2\). Bound an unrestricted added sum below by the sum of its negative terms over all remaining indices. To exclude all extensions involving some index from a suffix, add to the first such bound the smallest \(d\) minus the largest \(h\) in that suffix. If this improved bound is positive, the extra term was positive and any required suffix label costs at least that much. Otherwise it cannot cause incorrect pruning. This is used to shorten loops and with the next label required. After testing a subset, extend only by larger indices. A violation anywhere can shorten the search to indices strictly smaller than the last one in that violation. Feasibility is hereditary under deletion, so this gives all prefix answers. A separate test counts failures detectable by looking only at pairs.

This justification of the bounds is analytic. Their implementation uses long doubles for Green sums, a \(10^{-9}\) guard for pruning and no tolerance on the actual sign test in production. No visited pair or subset cost was within \(10^{-9}\) of zero. The maximum visited search-node counts were 4,610 and 175,645. In the test mode on a separate seeded batch of 256 proposals per state, shifting the sign threshold to either \(\pm10^{-9}\) must preserve the prefix answers. The same mode uses exhaustive subsets on prefixes of up to twelve labels, and reverses (L7) to compare the local solve against direct sequential dressing on those prefixes with tolerance \(5\,10^{-8}\). The floating implementation is a numerical test, not a feasibility certificate.

## 3. Finite ensembles and errors

Each state uses 131,072 independent Poisson proposals. At cutoff 48 the all-subset test accepts 80,240 and 19,965 respectively. A pairs-only approximation accepts 80,286 and 20,010, so the extra constraints are active. These are small changes here. The corresponding pairs-only mean intensities are \(1.0095\pm.0051\) and \(1.6487\pm.0212\). Increasing cutoff 8 to 48 rejects an additional 201 and 499 proposals. At 16 and 32 there were zero additional rejections on extending to 48 in these samples. Conditioning on acceptance at 48, the largest RMS change of the complex field over the three offsets was .064 and .179 at cutoff 8, .00040 and .00174 at cutoff 16, and below \(9\,10^{-10}\) at cutoff 32 compared with 48. The worst individual change at 32 was below \(2.5\,10^{-7}\). These are empirical cutoff diagnostics.

The full-list calculation at \(N=128,512,1024\) uses 16,384, 16,384 and 8,192 independent trains per state respectively. Each finite draw uses (1),(2) and the same oriented residue solver used in the transport tests. No mean is estimated by treating the three offsets within a single draw as independent. All ± values here are estimated standard errors of means over independent configurations (accepted configurations for the conditioned rows). We write \(I=|q(0)|^2\), \(C_h=\bar q(0)q(h)\).

| State | Sample | Mean \(I\) | Mean \(I^2\) | \(\Pr(I>1)\) | Mean \(\Re C_{0.5}\) |
|---|---|---:|---:|---:|---:|
| 0 | Continuum | 0.99991 | 3.03068 | | |
| 0 | Unconditioned | 1.0048 ± .0041 | 3.183 ± .026 | .3127 ± .0013 | .7549 ± .0028 |
| 0 | Conditioned | 1.0085 ± .0051 | 3.086 ± .028 | .3222 ± .0016 | .7543 ± .0036 |
| 0 | 128 | 1.0121 ± .0111 | 3.054 ± .059 | .3287 ± .0037 | .7541 ± .0079 |
| 0 | 512 | .9993 ± .0110 | 2.996 ± .055 | .3218 ± .0036 | .7558 ± .0079 |
| 0 | 1,024 | .9950 ± .0157 | 3.006 ± .086 | .3157 ± .0051 | .7495 ± .0111 |
| 1 | Continuum | 1.62000 | 11.33590 | | |
| 1 | Unconditioned | 1.4802 ± .0087 | 12.083 ± .142 | .2924 ± .0013 | .9910 ± .0044 |
| 1 | Conditioned | 1.6462 ± .0212 | 11.677 ± .337 | .3695 ± .0034 | 1.1327 ± .0113 |
| 1 | 128 | 1.6212 ± .0230 | 11.269 ± .349 | .3691 ± .0038 | 1.1183 ± .0123 |
| 1 | 512 | 1.6314 ± .0235 | 11.698 ± .378 | .3700 ± .0038 | 1.1022 ± .0122 |
| 1 | 1,024 | 1.6288 ± .0332 | 11.690 ± .544 | .3676 ± .0053 | 1.1264 ± .0175 |

A check involving interference in state 0 is \(\mathbb E|C_{1.25}|^2\). The unconditioned result is .7649 ± .0054, the conditioned one .6095 ± .0059, and the three finite ones .6086 ± .0130, .6112 ± .0127 and .6498 ± .0200. For transparency, comparing all ten recorded statistics with the conditioned sample, the largest absolute discrepancies in units of the quadrature sum of the two independent standard errors are 2.71, 1.46, 2.36 for state 0, and 2.05, 1.84, 1.40 for state 1, rounded up. The diagnostics include the real and imaginary parts and squared moduli of the correlations at both positive offsets, \(\exp(-I)\), the two moments and the threshold probability. They are correlated and do not imply a simultaneous confidence band or a rate in \(N\).

Recompute the tables from the saved draws with `python3 submission/code/local.py stats`. Use the test, theory and draw modes to repeat the numerical checks and generate fresh copies of the archived samples with the recorded seeds.

