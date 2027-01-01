# Certificate for a nonlinear intensity signal with a null free prediction

**Status.** The cancellation identities are analytic. The strict bound for the kinetic equation is computer-assisted. The verifier takes integer trial coefficients. It makes no accuracy assumption about their source. The field-level consequence uses the theorem in [proof.md](../proof.md). All numbers specifying the examples below are exact decimals.

## An isospectral pair

Label the three species \(j=0,1,2\), with centers \(c_j=(j-1)/2+i\), radius \(a=1/5\), \(\omega=(z-c_j)/a\), and
\[
 g_j(z)=\frac{3}{\pi a^2}(1-|\omega|^2)_+^2 .
\]
They have disjoint support, unit mass and mean imaginary part 1. Each contains a continuum of bare velocities. Define the even cap \(b_{d,w}(x)\) as 1 for \(|x|\le d\), as 0 for \(|x|\ge d+w\), and as \(1-10t^3+15t^4-6t^5\) in between for \(t=(|x|-d)/w\). Put \(b=b_{0,.5}\), \(B=b_{1.65,.7}\). With row and column indices starting at 0 take
\[
 C=\begin{pmatrix}-1&1&0\\1&0&-1\\0&-1&1\end{pmatrix},\quad
 a_j^0=(.082,.088,.076)_j,\quad a_j^1=(.011,.013,.014)_j,
 \quad d_j=(.57,-.48,.31)_j .
\]
The targets A and B have signs \(+\) and \(-\), respectively, in
\[
 f_0(X,z)=\sum_j g_j(z)\rho_j(X),\qquad
 \rho_j(X)=a_j^0 B(X)+a_j^1 b(X-d_j)
 \ \pm\ .066\sum_k C_{jk} b(X-(k-1)).
\]
These are \(C^2\) in position and at least \(C^1\) in spectrum, positive in the interiors where \(B>0\) since the cycle bumps have disjoint interiors and lie on the flat part of \(B\). Each \(\rho_j\le .167\), and \(|\rho'_j|\le .628\) by \(\max|db/dt|=1.875\) in the normalized coordinate. Write \(R_j\) for their primitives from \(-\infty\). The cap integral is \(2d+w\), giving masses \((.3335,.3585,.311)\) and total \(M=1.003\). The launch formula needs only
\[
 G[g_j](z)=\log|z-\bar c_j|-
 \begin{cases}
 \log|z-c_j|,& |\omega|\ge1,\\
 \log a+\tfrac32(t-1)-\tfrac34(t^2-1)+\tfrac16(t^3-1),& t=|\omega|^2\le1.
 \end{cases}                                                            \tag{1}
\]
This follows from the circle mean of the logarithm, or the computation below.

Each row of \(C\) sums to zero, so the global spectral measures agree. Each column sums to zero, so the launch intensity profiles agree. Under free propagation to \(T=1/2\) the centers of the bumps go to \(k-j\), plus the same internal displacement \(-2a\Re\omega\) in every disk. The coefficients on each diagonal \(k-j=\mathrm{const}\) sum to zero. Thus the freely propagated intensity profiles agree pointwise, including the finite velocity spreads. No equality of individual realizations' instantaneous intensities is implied.

For each sign define \(I(X)=4\int \eta F(X,1/2,z)dA(z)\) using (3) of the proof. The statistic is
\[
 \mathcal C= [2 I(0)-I(-1)-I(1)]_{\rm A}
             -[2 I(0)-I(-1)-I(1)]_{\rm B}.
\]
It compares the mean intensity difference of the unit cells left and right of the origin. It is exactly zero at launch and under free streaming at the test time. The file [bounds.txt](bounds.txt) gives the enclosure under kinetic evolution.

## Why the residual certifies the nonlinear integral equation

For \(X=-1,0,1\), take trial real polynomials \(u,P\) separately on each disk, and write \(\widehat F=g_jP\) on disk \(j\) and zero elsewhere. Define
\[
 Q=\eta(u+v/2-X)+G\widehat F-\sum_k (Gg_k) R_k(u).
\]
With \(\widehat h=X-K(\widehat F-m/2)\), this is \(\eta[h_0(u)+v/2-\widehat h]\). Set
\(e=\widehat F-H(\widehat h-v/2,z)\).
The verifier checks \(K f_0\le 3/4\) everywhere on the disks for every position. Indeed it bounds \(\sum_k(a_k^0+a_k^1)Gg_k+.066(\max_k Gg_k-\min_k Gg_k)\) divided by \(\eta\) on each square using (1) and the disjoint spatial cycle bumps. Therefore \(0\le H_y\le 4\cdot.167\,g_j\) on each disk and
\[
 \eta |e|\le g_j\big(\eta|P-R_j(u)|+.668 |Q|\big).
\]
In the last inequality the inverse map need never be computed in interval arithmetic.

The true error \(d=\widehat F-F\) satisfies \(d+p Kd=e\), where \(p\ge0\) is the bounded secant slope of \(H\) between the two arguments. Solve \(w+K(pw)=1\). Section 2 of the proof gives \(0<w\le1\), using only boundedness and nonnegativity of \(p\). Since \(K\) is symmetric in \(\eta\,dA\),
\[
 \left|\int\eta d\right|=\left|\int\eta w e\right|\le\int\eta|e|.
\]
All integrals here use \(dA\). The mass error thus needs neither a Lipschitz contraction nor a residual amplified by the number of quadrature nodes. In each normalized square of side \(2/N_g\), the integrated weight is at most \((1-r_{\min}^2)^2 4/N_g^2\) for \(r_{\min}<1\), since \(3/\pi<1\). Only its intersection with the unit disk is relevant. The code applies the inside polynomial throughout such a square when bounding the self term. The extension need only agree on the intersection.

## Exact integration of the trial functions

Each trial is a sum of \(\Re(c_{mk}\omega^m)t^k\) with \(m+2k\le12\). Multiply \(P\) by \(3(1-t)^2\) and call the resulting coefficients \(p_{mk}\). Its normalized area moments against \(\omega^m\) are
\[
 M_m=\sum_k \frac{\bar p_{mk}}{(1+1_{m>0})(m+k+1)}.
\]
The contribution to \(\int\eta\widehat F\) is \(M_0+a\Im M_1\). At exterior offset \(s=z-c_j\) the log potential is
\[
 M_0\log|s|-\Re\sum_{m=1}^{12}\frac{M_m}m(a/s)^m ,
\]
by expanding the logarithm and integrating out angles. For the image use \(z-\bar c_j\) and conjugate moments. Inside the source disk the log potential is \(M_0\log a\) plus the sum over \(m,k\) of
\[
 \Re(p_{mk}\omega^m)
 \left(\frac{t^{k+1}}{2(k+1)(m+k+1)}
       -\frac{1}{2(k+1)\,b_m}\right),
 \quad b_m=\begin{cases}m&m>0,\\k+1&m=0.\end{cases}
\]
In normalized coordinates applying the Laplacian gives twice the weighted polynomial, since \(\Delta(\omega^m t^{k+1})=4(k+1)(m+k+1)\omega^m t^k\). On the boundary the expression matches the exterior expansion by substitution. The true log potential is continuous and solves the same Poisson equation, so equality follows by uniqueness. In particular (1) is the constant polynomial case. The Green potential is image minus direct log potential.

## Reproduction and arithmetic

From the run directory, using GNU C++ on a 64-bit machine, run

```sh
mkdir -p .tmp
g++ -std=c++17 -O3 -ftrapv submission/certificate/verify.cpp -o .tmp/verify
.tmp/verify 256 < submission/certificate/trial.txt > .tmp/verified
diff -u submission/certificate/bounds.txt .tmp/verified
```

The verifier reads the degree then integer coefficients divided by \(10^{12}\) in the order A/B, cuts −1, 0, 1, disk index, \(u/P\), ascending \(m\), ascending \(k\), real and (only if \(m>0\)) negative imaginary part. To generate trial data independently see [fit.py](fit.py). This optional least-squares approximation to a numerical solution only supplies a candidate function for the residual test. It is not a fit to NLS data. Different roundoff in its generation has no bearing on verification of the given integers.

The verifier uses endpoint integers divided by \(2^{42}\), checked range, signed 128-bit products, and floor and ceiling rounding. Every interval multiplication uses all endpoint products. To evaluate \(\log\), reduce to \([1,2]\) by powers of two and use the first 18 odd terms of \(2\operatorname{atanh}((x-1)/(x+1))\), including for \(\log 2\). The omitted geometric bound is less than one last unit. Each object J encloses \(A+B s+C t\) plus an absolute remainder \(E\) on local coordinates \(|s|,|t|\le1\). Write \(r=|B|+|C|+E\) with absolute upper bounds. The product remainder is bounded by \(|A_1|E_2+|A_2|E_1+r_1 r_2\), and for unary \(f\) by \(|f'(A)|E+\tfrac12\sup|f''|r^2\). The latter rule uses the reciprocal, half logarithm and \(R_j\) with the derivative bound above. The integer routine checks the sign of the final bounds before reporting PASS. No floating-point value is used for a verification decision.

## A second prediction from the same certificate

**Computer-assisted spectral contrast.** Let \(n_j[a,b]\) be the target integral of the species-\(j\) DOS on a unit spatial cell, at \(T=1/2\). Consider
\[
 \mathcal S=[n_2[-1,0]-n_0[0,1]]_{\rm A}
             -[n_2[-1,0]-n_0[0,1]]_{\rm B}.
\]
Its free value is exactly zero. In the first cell the two opposite signed bumps in species 2 have moved to the two endpoints, up to the same symmetric velocity spread. Each contributes equally to the integral. The same holds for species 0 in the second cell. Unlike the primary intensity statistic, this is an additional contrast chosen from the predicted spectral pattern during the run.

For each sign use three cumulative tests. At \(X=-1\) keep only disk 2, at 0 keep disks 0 and 2, at 1 keep only disk 0. Subtract the two outer terms from the middle one. For the corresponding weights \(0\le\psi\le1\) solve \(w+K(pw)=\psi/\eta\). With \(V=2\pi p/\eta\) the potential \(v=G(pw)\) solves \((-\Delta+V)v=V\psi\). The barriers 0 and \(5\eta/4\) give \(0\le v\le5\eta/4\) since \(\eta\ge4/5\) on the support of \(p\), with zero boundary data and \(v/\eta\to0\) at infinity. Thus \(|w|\le5/4\) on the disks, and \(|\int\psi d|=|\int\eta we|\le(5/4)\int\eta|e|\). This explains the extra population lines, with trial value the sum of \(M_0\) over kept disks. The field measurement uses compact spectral weights equal to the disk indicators on the occupied spectrum, so that no exact classification of marginal poles on a cut is necessary.

## Resolving the prediction on the scale of the sampling errors

**Computer-assisted refinement.** [Precise.cpp](precise.cpp) takes the *same* [trial coefficients](trial.txt). It differs in two steps. The changes are useful because neither the error of \(P\) relative to \(R_j(u)\) nor the error of the approximate inverse \(u\) alone need be small on the scale of the final residual.

**Signed residual.** Fix a point in disk \(i\) and set \(u_*=h_0^{-1}(\widehat h-v/2,z)\). Then \(|u-u_*|\le 4|Q|/\eta\). Cauchy's mean-value theorem applied to \(R_i,h_0\) gives, at some \(s\) between the two arguments,
\[
 \frac{\eta e}{g_i}
   =\eta(P-R_i(u))+
    Q\,\frac{\rho_i(s)}
                 {1-\sum_j (G g_j)(z)\rho_j(s)/\eta}.
\]
Use the right hand side at the disk edge as well, multiplying back by \(g_i\) for integration. The denominator is in \([1/4,1]\). In each square the code encloses all \(\rho_j(s)\) using their values at the central \(u\), their Lipschitz bounds, the variation of \(u\) and the displayed estimate of inverse error. Thus the quotient is enclosed in one interval. It is valid to use this interval as a degree-zero coefficient in the following rule, even though its true value can change with position. All evaluations are pointwise enclosures, and no derivative of the quotient is taken. We add the two signed terms **before** bounding the absolute value.

**Quadratic enclosures.** The verifier carries the six interval coefficients of \(A+\ell+q\) in the same two local variables, where \(\ell,q\) are linear and quadratic homogeneous, plus a uniform absolute error \(E\). Write \(l\) for the sum of absolute bounds of the linear coefficients, \(b\) for that of the quadratic coefficients plus \(E\), and \(r=l+b\). Multiply and truncate through degree two. In addition to the two constant times error bounds, the product remainder is at most \(b_1 r_2+l_1 b_2\), by grouping the terms of order at least three and terms involving errors. For a scalar function \(f\) use
\[
 f(A)+f'(A)(\ell+q)+\tfrac12 f''(A)\ell^2,\quad
 E_{\rm new}\le |f'(A)|E+
      \tfrac12 |f''(A)|b(r+l)+\tfrac16\sup |f'''|r^3 .
\]
For the reciprocal and half logarithm the last multiplier of \(r^3\) is bounded by \(m^{-4}\) and \(1/(6m^3)\) respectively, with \(m\) a positive lower bound of the argument. For \(R_j\) it is bounded by 1. Indeed the cap's second derivative has normalized absolute maximum \(10/\sqrt3<6\), the narrowest transition has width \(1/2\), and the sum of active absolute amplitudes is at most .167. The caps are \(C^2\), including the join at the center. Each derivative in the polynomial part is evaluated at the interval center coefficient.

All retained endpoints, radii and stored errors have magnitude at most \(2^{60}\) in integer units by checked bounds. Before checking, sums of at most four such nonnegative terms fit signed 64 bits. The temporary \(r+l\) fits too. Products including unsigned magnitude bounds use signed 128 bits with magnitude at most \(2^{121}\) before rounding, leaving room for the rounding addition. Input coefficients are range checked before negation, grid indices are at most 2048 and all fixed degrees are small. The optimized build uses `-fwrapv`, with no wrap needed. Range reduction, the logarithm bound, disk integration, dual estimates and final integer endpoints are as in the first verifier.

~~~sh
mkdir -p .tmp
g++ -O3 -fwrapv -std=c++17 submission/certificate/precise.cpp -o .tmp/precise
.tmp/precise 256 < submission/certificate/trial.txt > .tmp/precise_bounds
diff -u submission/certificate/precise_bounds.txt .tmp/precise_bounds
~~~


### Main numerical bounds and comparison protocol

The [output](precise_bounds.txt) gives strict enclosures in units of \(2^{-42}\). Divide the printed endpoints before rounding. In particular
\[
 \frac{[1946364293768,1953282278400]}{4398046511104}
                           \subset [.442552,.444125],\qquad
 \frac{[365713196917,367509299886]}{4398046511104}
                           \subset [.083153,.083562].
\]
The first is \(\mathcal C\), the second \(\mathcal S\). The shorter display strings in the program are deliberately coarser. The maximum filling bound here is \(3162153150531/4398046511104<.719\).

[Compare.py](compare.py) uses the unrounded integers and the independently verified tables of [large-pairs.md](../large-pairs.md). Run the continuum verifier and the ensemble verifier before interpreting the comparison as certified. Each stored charge is an exact binary64 midpoint with absolute uncertainty at most \(10^{-10}\), so a contrast has uncertainty at most \(r=4\cdot10^{-10}\). The mean has this same guaranteed error. For \(n\) contrasts with midpoint vector \(x\), the reported standard error is the norm of the orthogonal projection away from the constant vector divided by \(\sqrt{n(n-1)}\). The uncertainty in this statistic is at most \(r/\sqrt{n-1}\) by nonexpansion of the projection. The comparison program uses exact fractions, an integer square root and division by \(\lfloor\sqrt{n-1}\rfloor\) in the latter error bound. In [comparison.json](../results/comparison.json) interval endpoints are in units of \(10^{-12}\), including for distances in standard errors. The single free-distance lower bounds are in **whole** standard errors. Each inequality is arithmetic on two fixed inputs, the continuum enclosure and the recorded finite list.

~~~sh
python3 submission/certificate/compare.py > .tmp/comparison.json
diff -u submission/results/comparison.json .tmp/comparison.json
~~~

