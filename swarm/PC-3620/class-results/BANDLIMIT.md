# A fixed bandwidth for the near-square examples

**Theorem 60 (proved).** The lower bound of [Theorem 6](LADDER.md) holds in both scalar dimensions with **trigonometric polynomials** of uniformly bounded frequency. More precisely for \(0<\delta\le1/2\) set
\[
      Y=\log(2/\delta),\quad M=\lceil10^5\delta^{-2}Y\rceil,\quad T=2\cdot10^{13}M .
\]
One can realize
\[
                  w\ge10^{-7}\delta^2/Y
\]
using identical one-dimensional trigonometric polynomials on all axes. A cubic or square cell of side at most \(T\) mid-gap wavelengths suffices, with at most \(10^7 T\) nonconstant Fourier modes in total, counting both signs. All frequencies in the mid-gap coordinates have length at most \(2\cdot10^7\). These constants are only sufficient. The power of \(1/\delta\) in the upper bound on mode count is two, with a single logarithm. In comparison [Theorem 59](REVERSAL.md) forces exponent at least one on that count within the separable class at this width, up to logarithms.

A uniform strip of analyticity with bounded potential would suffice for a cutoff growing logarithmically. Here a strip of width proportional to \(Y\) is used. It comes from smallness at negative spectral parameters and a quantitative analytic continuation to a circle. The proof uses only [LADDER](LADDER.md) together with the equation in [MAXWELL V.1](MAXWELL.md), which we derive again. All arguments through §3 are **proved**.

## 1. A function near the identity

Take \(Q,F,\mu_j,a_j,b_j\) of LADDER L.1–L.7 with its small closed orbit. In particular \(M\ge500000\), \(\sum(b_j-a_j)\le1\), the endpoints lie in \([0,2]\), and
\[
             3\|Q\|_\infty\le66\sqrt{11/10^5}\ \delta<.7\delta .
\]
For spectral parameter \(z\) with \(|z|\ge4\) write
\[
 J(z,x)=\exp\!\left(\frac12\sum_j
   \left[\log(1-\mu_j/z)-\frac12\log(1-a_j/z)-\frac12\log(1-b_j/z)\right]\right).
\]
Use logarithms defined by their power series. Then \(J=1+Q/(4z)+O(z^{-2})\) and \(|\log J|\le1/(4(|z|-2))\) on the real \(x\) axis. Indeed compare each \(\mu_j\) with both endpoints, using the derivative bound \(1/(|z|-2)\) for the logarithms in that variable. In particular \(|J-1|<.005\) on \(|z|=64\). Substituting \(F=J^2\sqrt{\prod_j(z-a_j)(z-b_j)}\) into (L4) gives
\[
 J_{xx}=QJ-z(J-J^{-3}),\qquad
 Q(x)=4\int_0^{2\pi} z(J-1)\,\frac{d\theta}{2\pi},
                       \qquad z=64 e^{i\theta}                     \tag{F60}
\]
where the second identity uses the Laurent coefficient.

For real \(z\in[-64,-32]\) the periodic function \(J\) is positive. At a maximum (F60) gives \(J^4\le |z|/(|z|-\delta)\), and at a minimum \(J^4\ge |z|/(|z|+\delta)\). Hence \(|J-1|\le\delta\) there.

To pass to the circle, put \(w=1/z\). At fixed real \(x\), \(f(w)=J(1/w,x)-1\) is holomorphic for \(|w|\le1/4\), with the value at zero given by the series, and has modulus at most one there. Interpolate at \(n+1\) equally spaced points of \([-1/32,-1/64]\), with \(n=\lceil Y/4.5\rceil\). At \(|w|=1/64\), the sum of absolute Lagrange weights is at most
\[
          (3 n)^n\sum_{j=0}^n\frac1{j!(n-j)!}\le (6e)^n .
\]
The numerator distances are at most \(3/64\) and spacing is \(1/(64n)\). For the factorial bound integrate \(\log s\) from 1 to \(n\). The error is at most \(3(3/14)^{n+1}\), by integrating \(f(u)/(u-w)\) times the product of \((w-w_j)/(u-w_j)\) on \(|u|=1/4\) with factor \(1/(2\pi i)\). The simple poles give the difference from the interpolant, and every denominator distance to an interpolation point is at least \(14/64\). Thus uniformly
\[
        \sup_{|z|=64,\,x\ \mathrm{real}}|J-1|
                 \le\delta(6e)^n+3(3/14)^{n+1}\le50e^{-Y/3}.      \tag{F61}
\]
For the last inequality use \(\log(6e)<3,\ \log(14/3)>1.5\).

## 2. Analytic continuation in space

View \(A=J-1,\ B=J_x/16\) on that circle as a pair of continuous functions with maximum norm. On the real axis
\[
         \max(\|A\|,\|B\|)\le\min(.04,500e^{-Y/3}).
\]
Indeed let \(m\) be the supremum of \(|A|\) over the circle and real axis. The equation gives \(\|J_{xx}\|\le1.005\delta+320m\) by integrating the derivative of \(J-J^{-3}\) on the segment from 1 to \(J\). Taylor's formula over a real interval of length .05 gives
\(\|J_x\|\le40m+.025(1.005\delta+320m)\). Apply both bounds on \(m\).

For this pair (F60) is an autonomous analytic ordinary differential equation with zero vector field at the origin. In the ball of pair norm \(\le .12\) its right side is Lipschitz with constant 100. Indeed \(Q=4\int zA\,d\theta/(2\pi)\) has operator norm at most 256, and the derivative of \(J-J^{-3}\) has norm at most \(1+3/.88^4\). The derivative for \(B\) divides the resulting bound \(256(1+2\cdot .12)+64(1+3/.88^4)\) by 16. The other equation has coefficient 16.

Solutions continue in complex \(x\) to disks of radius \(Y/50000\) about each real point with pair norm below .12. Here are details. In radial integral iteration starting from the constant initial value, successive differences after step \(k\ge1\) are bounded by that initial norm times \((100|x-x_0|)^k/k!\), inductively by the Lipschitz bound. All iterates stay in the ball because
\[
              e^{100Y/50000}\min(.04,500e^{-Y/3})<.12 .
\]
Use the first term for \(Y\le100\), the second above. Integration preserves analyticity by integrating convergent local power series, and uniform convergence gives the analytic solution. Uniqueness on real intervals follows from the same iterated bound, so the disks agree on overlaps by the identity on the common real interval. The periodicity likewise extends. This proves \(|Q|\le100\) on the resulting strip, by (F60).

## 3. Truncation and gap

For \(q\in(2\pi/T)\mathbb Z\) shift the Fourier integral by imaginary part \(-\operatorname{sgn}(q)Y/10^5\), using the periodic analytic extension. Thus
\[
                |\widehat Q(q)|\le100 e^{-Y|q|/10^5}.
\]
Let \(Q^\#\) retain just \(|q|\le10^7\). Then
\[
     \|Q^\#-Q\|_\infty\le 200\,T\,10^5 e^{-100Y}<10^{-5}/M .
\]
For the geometric tail use \(1/(1-e^{-u})\le1+1/u\) at \(u=2\pi Y/(10^5 T)\). For the last inequality substitute \(T=2\cdot10^{13}M,\ \log M\le11Y,\ Y\ge\log4\).

Set \(V(x)=-\delta^{-1}\sum_{j=1}^d Q^\#(x_j)\), still bounded in modulus by 1 by the slack in §1. The self-adjoint additive operator at 1 in L.7 had distance at least \(.011/(M-3/2)\) from zero. Its change in operator norm is below \(3\cdot10^{-5}/M\). Hence the distance for the new additive operator is at least \(.010/M\), by the triangle inequality for the least residual. As in L.7, this gives a gap of relative width at least \(.020/((1+\delta)M)\ge10^{-7}\delta^2/Y\). Its centre in these coordinates lies between \(1/2\) and 3 by the same plane-wave tests. This proves the bandwidth and cell bounds after normalization. The number of signed nonconstant modes is at most \(6\lfloor10^7 T/(2\pi)\rfloor<10^7 T\), proving Theorem 60.

## 4. Tests and limitations

**Numerical.** [bandlimited_ladder.py](scripts/bandlimited_ladder.py) tested hard frequency cutoffs on a four-gap example with the endpoints of L.1 adjusted to period 1853.74. Using 2539 plane waves, the distance of the threefold interval sums from 1 in units of \(g\) was about .01245 with cutoff 4 and .01375 with cutoff 7. With cutoff 2.2 the sums overlapped 1. This pilot is outside weak contrast and has no certification of band edges. It illustrates the cost of pushing the cutoff too low. In the same example the Lagrange errors decreased to below \(2\cdot10^{-9}\) at degree 5. The Laurent coefficient and the real-axis differential equation were checked by circle and Fourier calculations. The script also checks the strip, exponential and mode count estimates. See the matching [output](output/bandlimited_ladder.txt).

**Limitation.** The argument gives fixed bandwidth, with no claim of an optimal bandwidth constant or sparsity on the reciprocal grid. The number of nonzero modes between the obstruction of Theorem 59 and the construction of Theorem 60 remains an open issue.
