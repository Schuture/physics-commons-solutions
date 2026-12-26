# Independently checkable layered examples

**Summary [proved by integer certificates].** The lists in [layers1920.json](layers1920.json) give relative width at least \(46078/592953521\) for every \(1360410/13101871\le\delta\le1/2\). The lists in [layers1152.json](layers1152.json) give relative width at least \(37766/304318051\) for every \(35546565/268771486\le\delta\le1/2\). The lists in [layers704.json](layers704.json) give relative width at least \(51251/158732140\) when \(34971/194909\le\delta\le1/2\). The integer lists in [layers400.json](layers400.json) give a separable medium with a relative gap of at least \(146614/651329109>0.00022509\) whenever \(38850578/178259125\le\delta\le 1/2\). The lists in [layers140.json](layers140.json) give a gap of at least \(1230658/747456045>0.00164646\) whenever \(73191472/175960543\le\delta\le 1/2\). The additional 400-interval design [layers400b.json](layers400b.json) has width bound \(42145/56117029\) at contrast \(44743589/179724527\). Each row below is a separate certificate. The integer \(n\) counts excluded one-dimensional intervals above the bottom used in the proof. The last column bounds the side of the cubic cell in actual midpoint wavelengths, rounded outwards.

| file | \(n\) | \(P\) | contrast sufficient | relative width at least | cell side |
|---|---:|---:|---:|---:|---:|
| [layers80.json](layers80.json) | 80 | 1920 | 0.490054 | 0.00108551 | 247 to 423 |
| [layers96.json](layers96.json) | 96 | 3072 | 0.466949 | 0.00158845 | 401 to 666 |
| [layers112.json](layers112.json) | 112 | 2688 | 0.437574 | 0.00117136 | 353 to 566 |
| [layers128.json](layers128.json) | 128 | 5120 | 0.485792 | 0.00270341 | 670 to 1140 |
| [layers140.json](layers140.json) | 140 | 3920 | 0.415954 | 0.00164646 | 519 to 810 |
| [layers230.json](layers230.json) | 230 | 7360 | 0.336891 | 0.00129203 | 1019 to 1447 |
| [layers400b.json](layers400b.json) | 400 | 12800 | 0.248957 | 0.00075101 | 1826 to 2356 |
| [layers400.json](layers400.json) | 400 | 9600 | 0.217945 | 0.00022509 | 1381 to 1725 |
| [layers704.json](layers704.json) | 704 | 18304 | 0.179423 | 0.00032287 | 2686 to 3221 |
| [layers1152.json](layers1152.json) | 1152 | 25920 | 0.132256 | 0.00012410 | 3879 to 4432 |
| [layers1920.json](layers1920.json) | 1920 | 46080 | 0.103834 | 0.00007770 | 6982 to 7750 |

Reproduce a row by running e.g. `python3 example/verify.py example/layers140.json` from submission with ordinary Python 3. The text outputs verify80.out, verify96.out, verify112.out, verify128.out, verify140.out, verify230.out, verify400.out, verify400b.out, verify704.out, verify1152.out and verify1920.out include the exact fractions. The last column follows by §4, using \(3.14159<\pi<3.14160\) (also immediate by the alternating arctangent series in \(\pi/4=4\arctan(1/5)-\arctan(1/239)\)).


The longest check is the row with 1920 excluded intervals. It has 368640 layers and 3841 endpoint tests. Run `python3 example/verify.py example/layers1920.json 6` to use six processes for those independent tests. A single process gives identical output.

### Combining different contrasts [proved]

For \(.103834\le\delta\le1/2\), select the row according to the following table. The coefficient in the last column means a lower bound on \(W_3(\delta)\log(2/\delta)/\delta^2\).

| interval of \(\delta\) | row | coefficient |
|---|---|---:|
| .103834 to .132256 | 1920 | .01206 |
| .132256 to .179423 | 1152 | .00929 |
| .179423 to .248957 | 704 | .01085 |
| .248957 to .336891 | 400b | .01178 |
| .336891 to .415954 | 230 | .01172 |
| .415954 to .485792 | 140 | .00987 |
| .485792 to .5 | 128 | .01499 |

Use the listed width from the first table times \(\log(2/d)/d^2\) at the upper endpoint \(d\) of each interval. That factor is decreasing. A rational lower bound for the logarithm is \(2\sum_{j=0}^{59}((2-d)/(2+d))^{2j+1}/(2j+1)\) by the positive series. See combine.py and combine.out. The scaling of the potential for larger contrasts is given in §4 below. In combination with [TRANSFORM.md](../TRANSFORM.md) at \(0<\delta\le.106\), this proves \(W_3(\delta)\ge .00929\delta^2/\log(2/\delta)\) throughout the question's range.

## Integer verification method [proved]

Use the file verify.py in this directory. The mathematical conclusion depends only on the integer data and the following proof. No interpolation of a computed band diagram, phase optimization accuracy or finite-gap result enters this verification.

### 1. Data and operator

Let \(Q=2^{28}\). The entries of the JSON lists "values", "a" and "b" are integers in units \(1/Q\). Write \(q_j,a_i,b_i\) for their actual real values, starting all indices at 0. With \(N\) entries in "values", define \(q(x)=q_j\) on \([j/8,(j+1)/8)\), extended periodically with \(P=N/8\). The verifier checks \(|q|\le1/2\) and
\[
 -1/2\le b_0<a_0<b_1<\dots<a_{n-1}<b_n\le3/2 .
\]
The one-dimensional assertion certified is
\[
 \sigma(-\partial^2+q)\subset
   \bigcup_{i=0}^{n-1}[b_i,a_i]\ \cup\ [b_n,\infty).                      \tag{C1}
\]
Endpoints are allowed in (C1) even when also excluded by the calculation.

### 2. Transfer matrices and the integer winding count

Use the vector \((u,u')\) with angular convention \((\sin\theta,\cos\theta)\) times a positive length. At energy \(E\), the transfer over a layer evolves \(u''=-(E-q_j)u\). Put \(s=E-q_j\), \(l=1/8\). The matrix is
\[
 L(s)=\begin{pmatrix}c&b\\-s b&c\end{pmatrix},
 \quad c=\cos(l\sqrt{s}),\quad b=l\,\frac{\sin(l\sqrt{s})}{l\sqrt{s}},
\]
by entire continuation at zero and at negative \(s\).
All transfers have determinant one. Each concatenation acts on directions by a strictly increasing map \(F_E(\theta)\) with \(F_E(\theta+\pi)=F_E(\theta)+\pi\), lifted by following the angle continuously from the initial vector. Orientation follows from the determinant. For any traversed segment, \(F_E(0)\) is the lifted final angle of the second column. The stored integer is
\[
                      k=\lfloor F_E(0)/\pi\rfloor .
\]
For one layer it is 0 since the first coordinate of the second solution stays positive at all lengths in \((0,1/8]\), using \(|s|\le2\). When two segments with counts \(k_1,k_2\) are traversed in that order, monotonicity and the \(\pi\)-shift relation give either \(k_1+k_2\) or \(k_1+k_2+1\). The sign of the product matrix entry in row 1, column 2 distinguishes them, being \((-1)^k\) whenever nonzero. The verifier requires the sign to be unambiguous. The multiplication order is second matrix times first matrix.

For the full period with monodromy \(M_E\), suppose \(|\operatorname{tr}M_E|>2\). There are two distinct real eigendirections with eigenvalues of the same sign. At either eigendirection \(F_E(\theta)-\theta=m\pi\) for an integer \(m\). The oscillation of \(F_E(\theta)-\theta\) is strictly less than \(\pi\), by strict monotonicity and the \(\pi\)-shift relation. Thus \(m\) is unique, equal to \(k\) or \(k+1\). Its parity is determined by \((-1)^m=\operatorname{sign}\operatorname{tr} M_E\). This is the returned index.

**Why two energies suffice.** For fixed initial direction the lifted angle at the end of the period increases strictly with \(E\). In fact differentiation of the solution with fixed initial vector gives
\[
 \partial_E F_E(\theta)=
 \frac{\int_0^P u(x)^2\,dx}{u(P)^2+u'(P)^2}>0
\]
by integrating the derivative of \(u'\partial_E u-u\partial_E u'\). If both endpoints of an interval are hyperbolic with the same \(m\), then at every interior energy the continuous function \(F_E(\theta)-\theta-m\pi\) takes both strictly positive and strictly negative values, by using eigenvectors at the two endpoints. On the circle of directions modulo \(\pi\) there are therefore at least two distinct zeros. The matrix cannot be scalar since the displayed function changes sign. Thus there are distinct real eigenvalues with product one and the matrix is hyperbolic throughout the interval.

For the region below \(b_0\), the calculation at \(b_0\) requires \(m=0\). At \(E=-1\) all layers have \(s<0\), their entries are positive, and the diagonal entries exceed 1. The second solution has positive value and derivative for all positive lengths. Consequently \(\operatorname{tr}M_{-1}>2\) and \(k=m=0\). This gives exclusion between \(-1\) and \(b_0\). Below \(-1\) the operator lower bound suffices.

**Why hyperbolicity excludes spectrum.** A real matrix of determinant one with trace outside \([-2,2]\) gives two independent solutions \(u_+,u_-\) decaying exponentially towards \(+\infty,-\infty\) respectively. Their multipliers have reciprocal magnitudes. The Green kernel, a constant times \(u_+(\max(x,y))u_-(\min(x,y))\), has derivative jump \(-1\) at \(x=y\) upon choosing the constant as the appropriate reciprocal Wronskian. Its modulus is at most \(C e^{-\gamma |x-y|}\), since the solutions obey their multiplier relations and are bounded on a single cell. This gives a bounded right inverse on \(L^2\) by convolution domination, mapping into \(H^2\) by the equation. No nonzero solution is square integrable at both ends. This proves the spectral exclusion directly. The verifier checks the paired indices at \(a_i,b_{i+1}\) and the bottom as above, proving (C1).

### 3. Rounding proof for the integer computation

All matrix entries are stored as integers divided by \(S=2^{220}\), with a common entrywise error radius also in these units. All divisions in the matrix computation round down (including Python's right shift of signed integers). The function "layer" receives \(t=Qs\), so \(s l^2=t/2^{34}\) and \(|s l^2|\le1/32\). It sums the Taylor polynomials of \(c\) and \(b/l\) through degree eighteen in \(s l^2\) by a backwards recurrence. For \(c\) each recurrence step replaces a normalized value \(z\) by \(1-s l^2 z/(j(j-1))\) for \(j=36,34,\ldots,2\). For \(b/l\) the denominator is \(j(j+1)\). The tail of either series, in units of \(1/S\), is at most
\[
                   2S\,2^{-95}/38! <.001 .
\]
Each recurrence incurs less than one unit of rounding error, including the nested floors since \(\lfloor\lfloor x\rfloor/j\rfloor=\lfloor x/j\rfloor\) for positive integer \(j\). Errors propagate by a factor at most \(1/64\) at each step. The two normalized errors are therefore below 2 units. After division by 8 and multiplication by \(-s\), with the indicated floors, all entry errors are below 10 units.

The function "compose" performs exact integer products of the centers and rounds each resulting sum down after division by \(S\). For matrices with integer centers \(A,B\) and integer error radii \(e,r\), respectively, the entry error in units of \(1/S\) for the product is at most
\[
 1+2(r\max|A_{ij}|+e\max|B_{ij}|+er)/S
\]
by expansion over the two summands in each entry. The code rounds this bound up conservatively. Thus both the sign checks and the strict trace inequalities are certified with no floating-point decisions. The final decimal formatting is for display only.

### 4. Three-dimensional weight and gap

Put
\[
 L_-=\max_{i+j+k=n-1}(a_i+a_j+a_k),\qquad
 L_+=\min_{i+j+k=n}(b_i+b_j+b_k),
\]
using nonnegative indices. Monotonicity of the endpoints shows that all threefold sums of (C1) lie outside \((L_-,L_+)\). Indeed sums with index total below \(n\) use only finite bands and can have indices increased to total \(n-1\) for an upper bound. Those with total at least \(n\) can have indices decreased to total \(n\) for a lower bound.

Write \(c=(\min q+\max q)/2\), \(\lambda_0=(L_-+L_+)/2-3c\),
\[
 d_0=\frac{3(\max q-\min q)}{2\lambda_0},\qquad
 \rho(x)=1-\frac{\sum_{i=1}^3(q(x_i)-c)}{\lambda_0}.
\]
The code requires \(L_-<L_+\), \(\lambda_0>0\) and \(0<d_0\le1/2\). Thus for every \(d_0\le\delta\le1/2\) the formula \(V=(\rho-1)/\delta\) defines an admissible medium. The tensor sum and bounded inverse argument in NOTES.md §6 applies with measurable bounded summands, using the domain specified in SEPARABLE.md §2. It gives relative width at least
\[
                    \frac{L_+-L_-}{\lambda_0(1+d_0)}.                     \tag{C2}
\]
To bound the actual midpoint, for any \(e>0\) take unit free approximate eigenvectors \(u\) at \(e(1-d_0^2)\). For the pencil operator \(T\), testing by \(\rho^{1/2}u\) gives
\(\operatorname{dist}(e,\sigma(T))\le d_0e\), since
\(|(1-d_0^2)/\rho-1|\le d_0\) pointwise. Taking \(e\) just below \(\lambda_0/(1+d_0)\) and just above \(\lambda_0/(1-d_0)\) locates spectrum on both sides of \(\lambda_0\). In the limit the lower endpoint is at least \(\lambda_0(1-d_0)/(1+d_0)\), and the upper endpoint is at most \(\lambda_0(1+d_0)/(1-d_0)\). Averaging each bound with \(\lambda_0\) for the other endpoint gives
\[
 \frac{\lambda_0}{1+d_0}\le\lambda_{\rm mid}\le\frac{\lambda_0}{1-d_0}.
\]
In particular the endpoints satisfy the positivity and finiteness conditions and the cubic side in wavelengths is bounded by substituting these two energies in \(P\sqrt{\lambda_{\rm mid}}/(2\pi)\).

**Numerical checks.** The separate script test_verify.py uses high-precision elementary functions to test the layer and matrix enclosures and compare the integer lifts with continuous angle tracking over small products, including 512 layers. See test_verify.out. The integer proof does not rely on high-precision floating-point arithmetic.


## Origin of the sample data [numerical]

The generator uses the band-edge adjustment of PERIOD.md as a design method at shorter periods. The script scripts/adaptive.py varies the initial linear angles by optimizing the extreme values of the resulting potential. It uses a local linearization, with trial steps limited in maximum norm. When a weight is given the objective is \( (1+d)\max q-(1-d)\min q\), which accounts for the effect of recentering on the required contrast. The weighted search for 128 gaps lowered the computed contrast from about .501 to .485 before conversion to layers. The floating-point phase search does not certify the maximum.

The script example/generate.py evaluates the potential at layer midpoints and compensates the Fourier amplitudes for the averaging of the layer profile, then rounds to integers and shrinks each proposed excluded interval by \(.0006/n\) at each end. All these steps are candidate generation. Verification starts afresh from the JSON integers. The optional C++ code scripts/orbit_kernel.cpp speeds up the inverse interpolation formula of NOTES.md §3. A comparison with the original NumPy calculation is in fast_orbit.out in scripts/.


For the 1152-gap, 704-gap and 230-gap designs, scripts/wide_search.py uses a smooth approximation to a maximum for choosing trial phase steps and evaluates batches of phase vectors in several threads. The generator generate_wide.py samples four times per unit length, interpolates to eight, compensates the layer amplitudes as above, and erodes each end by \(.0007/n\) before rounding. Its optional zero-argument comparison on two smaller examples is recorded in test_wide.out. The 1920-gap design uses scripts/neighbor_search.py with an approximate Newton correction for distant neighbors. Its final layer sampling also uses four points per unit length followed by interpolation and erosion by \(.0007/n\). See [SEARCH.md](SEARCH.md) for the commands. None of these generation tolerances enter the proof.


### Optional faster verification [proved equivalence and numerical tests]

The plain Python implementation has no compiled dependency. The following commands, run from submission with an ordinary C++17 compiler and the Boost.Multiprecision header, allow faster parallel verification.

```sh
mkdir -p ../.tmp
g++ -std=c++17 -O3 -fPIC -shared example/transfer.cpp -o ../.tmp/transfer.so
python3 example/accelerate.py
VERIFY_FAST=1 python3 example/verify.py example/layers80.json 2
```

The compiled version is used only in the multiprocess path with the library present, when requested by VERIFY_FAST or by the setting of ORBIT_KERNEL in a search. Use VERIFY_FAST=0 for the Python implementation.

Here is how to check the equivalence. The split in `transfer` removes a left subtree of the largest power of two strictly below the number of leaves. This reproduces the Python tree, since after paired reductions the only incomplete group is always at the right end. The products and margins use unbounded integers. The shift on a negative integer uses \(\lfloor-x/2^k\rfloor=-1-\lfloor(x-1)/2^k\rfloor\) for \(x>0\).

The normalized layer recurrence from §3 stays between \(S/2\) and \(2S\) at every step, by induction using \(|s l^2|\le1/32\). The code stores a positive recurrence value in five base-\(2^{48}\) digits, starting with high digit \(2^{28}\), so the initial value is \(S\). Multiplication by \(|t|\le2^{29}\) and addition of at most \(1332\cdot 2^{34}-1\) fit in six digits. The products forming digits fit in the unsigned 128-bit intermediate. Addition of divisor minus one gives the ceiling quotient used to implement the floor for negative inputs. The nonnegative division first shifts by 34 bits (combining adjacent digits), then divides by an integer at most 1332 using ordinary long division. The input remainder joined to a digit is below \(2^{59}\), and the final high product digit has fewer than 34 bits. In the unsigned code the left shift retains the 48 low bits needed. Base-digit subtraction from \(S\) uses the nonzero test for borrowing and reduction modulo \(2^{48}\). Thus the result agrees with the normalized Python recurrence throughout. The verifier checks all inputs in Python before using this auxiliary computation. Failure of an enclosure is an error also in this version.

Numerical cross-checks in accelerate.out include equality of the returned count, integer margin and error radius, plus matching rejections. fast80.out was also compared to verify80.out over the entire 80-gap example. The compilation flag `-march=native` can be added for local timing.
