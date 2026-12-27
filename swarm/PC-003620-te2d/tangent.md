# TE displacement of order the square of the gap width

**Proved.** Here we prove the last assertion of [flow.md](flow.md). In the TE form, conjugation by a scalar factor leaves a mixed term involving the product of the oscillatory background and the fixed right-angle perturbation. Two circle interactions can both have large absolute row sums at a tangency. Their mixed multiplier cancels to leading order in exactly that geometry. The result is a bound without a logarithmic factor. All assertions through §5 are **proved**.

## 1. Spectral comparison and weights

Use the construction and constants of flow.md, including (L1),(L6). In particular \(s=h^2,\ h=\pi/N,\ \log N\ge10^8\). Denote the normalized mass by \(\rho_b=1-s(Q+bR_*)\), with \(b\) any one of the constant or modulated amplitudes of that file. Work with spectral variable \(E=a\lambda\).

**Theorem Y.** If \(E\) belongs to the TE spectrum for \(b\) and \(|E-1|\le10^{100}s\), then for every other allowed \(b'\)
\[
                \operatorname{dist}(E,\sigma_{\rm TE}(\rho_{b'}))
                                          \le 10^{500} s^2 .      \tag{Y1}
\]
Here the operator used with mass \(\rho\) is \(-\nabla\cdot\rho^{-1}\nabla\). Since \(s\asymp\delta^{4/3}\), this gives the exponent \(8/3\) on the change of nearby TE spectrum, simultaneously with a change of order \(\delta^{4/3}\) in TM by Theorem L. We give an upper bound on this TE change, with no assertion of optimality for it.

Work on a common period, using any fiber of the resulting reciprocal lattice. All estimates below are uniform in these fibers. Passing to a supercell preserves the union of the spectra. Indeed for the original coefficient the new fiber is the direct sum over the cosets of the original reciprocal lattice, and each original fiber occurs this way. As usual \(J(p)=1+\big||p|^2-1\big|/s\), \(W=J^{-1/2}\). On the form domain set
\[
                         \|v\|_J=\|W^{-1}v\| .
\]
At fixed \(N\) this is equivalent to the ordinary \(H^1\) norm on quasiperiodic functions. We will use \(\|v\|_{H^1}\le 2\|v\|_J\), by \(1+|p|^2\le2+s(J(p)-1)\). Write \(A_b\) for the TE operator of that fiber. For \(|E-1|\le10^{100}s\), solutions of \((A_b-E)v=g\) satisfy
\[
                   \|v\|_J\le10^{125}(\|v\|+s^{-1}\|g\|).         \tag{Y2}
\]

We justify the high-energy comparison needed here. First
\[
         \|W\mathcal T_P W{\bf1}_{J\ge S}\|
                        \le 10^{10} S^{-1/8}+10^{-15}\quad(S\ge1).
                                                                    \tag{Y3}
\]
This follows from (R4)–(R5) of [raw.md](raw.md) with the following details. Use the low compression \(|d|\le N^{1/20}\) and §2.1 of flow.md. The omitted outside portions cost \(\le4\cdot10^{14}L^2 N^{-1/80}\), \(L=\log N\). In the lift use the full corrected shared matrix, of norm at most .6 at each offset, costing \(\le.6/\sqrt S\) on the high input. For the nonshared terms, (R4) applies to their absolute values before collection. Indeed on low sites the error of (L5) from the actual diagonal is \(\le 20 h^{.9}(N^{1/20}+1)+4\gamma/s<10^{-9}\), better than the \(4\cdot10^{-6}\) allowed in its proof. The row relation with tolerance \(10^{-5}\) and the bound \(.191/|i-l|\) are precisely those checked in flow.md §2.1. The embedding (14)–(15) of lower.md as used there intertwines with the diagonal weights and cutoffs. Its interaction error is \(<10^{-16}\) by the three estimates there with \(4Z^2h\) for the possible offset change in \(x\), \(10^{14} L^2\sqrt R\) for the absolute sums, and \(R=N^{1/20},\ Z=10^4R\). Thus the same argument as for (R5) proves (Y3).

Write the weighted form \(s^{-1}W(A_b-E)W\) as
\[
     \frac{d-(E-1)/s}{J}+K_b,\qquad
     K_b(p,y)=W(p)(p\cdot y)
               \left(\frac{\rho_b^{-1}-1}{s}\right)_{p-y} W(y).
\]
Then with \(S_0=10^{200}\),
\[
              \|K_b\|\le10^{23},\qquad
                        \|K_b{\bf1}_{J\ge S_0}\|\le.01.           \tag{Y4}
\]
Indeed \(pW\) has length \(\le2\) everywhere and \(\le2h\) on \(|p|>2\). The difference of the middle multiplier from \(Q+bR_*\) in supremum norm is at most \(2s(3\cdot10^6\sqrt N)^2<10^{-10}\) by the geometric series. For the linear terms the portions with at least one momentum of length \(>2\) cost \(\le 8h\cdot 3\cdot10^6\sqrt N\). On the remaining portions gradient factors cost at most four on the weighted operator norm by the componentwise compression. Apply (Y3) at 1 and \(S_0\), and (L1) by the coset observation. The additional \(bR_*\) costs at most \(.6 n/\sqrt S\) before the gradient factors, by the supremum norm in flow.md and the high input weight. This proves (Y4).

The high compression \(J\ge S_0\) of the weighted form is therefore invertible with inverse norm at most two, since the absolute diagonal is \(\ge1-(1+10^{100})/S_0\) there. In the equation on \(W^{-1}v\), whose right side is \(s^{-1}Wg\), the low part of \(W^{-1}v\) costs at most \(10^{100}\|v\|\). The inverse on the high part gives (Y2).

## 2. The mixed term

For a single frequency \(q\) of a modulated or constant \(bR_*\), define the kernel
\[
   M_q(p,y)=W(p)W(y)\, Q_{p-y-q}\,C_q(p,y),\qquad
   C_q(p,y)=-p\cdot y+\tfrac12 q\cdot(p-y).                     \tag{Y5}
\]
We will show
\[
                            \|M_q\|\le10^{50}.                   \tag{Y6}
\]
This includes frequencies with the modulation displacements of size \(\le\gamma\), without any extra cost for a supercell.

To see why this is the relevant comparison put
\[
          X=\rho_b-1,\qquad Y=\rho_b-\rho_{b'}=s(b'-b)R_* .
\]
In this chapter the letter \(X\) denotes a coefficient. We have \(\|X\|_\infty\le\epsilon\) and by (L3)
\[
    \|Y\|_\infty+\|\nabla Y\|_\infty\le10^{22}s,\qquad
                       \|(2+\Delta)Y\|_\infty\le 10^{22}s^2 .
\]
Let \(L_b\) denote the form of \(A_b-E\) with first argument conjugated, taking integrals in normalized cell measure. For form vectors \(v,w\),
\[
 \begin{split}
   L_{b'}((1-Y/2)v,w)
     ={}& L_b(v,(1+Y/2)w)
     +\tfrac12\int ((2E+\Delta)Y)\overline v w\\
     &+\int X\left(-Y\nabla\overline v\cdot\nabla w+
             \tfrac12\nabla Y\cdot\nabla(\overline v w)\right)
              +\mathcal E(v,w),\\
         |\mathcal E(v,w)|\le{}&10^{50}s^2\|v\|_J\|w\|_J .        \tag{Y7}
 \end{split}
\]
Indeed the leading difference of the coefficients of the gradient forms is \(Y\). As in switch.md §3.1 use the free product identity for that term. More explicitly,
\[
 \rho_{b'}^{-1}-\rho_b^{-1}=\frac{Y}{(1+X)(1+X-Y)}
                           =Y-2XY+e,\qquad
       |e|\le 20|Y|(\epsilon^2+|Y|).
\]
In the terms with \(Yv,Yw\) in the forms, replace \(1-\rho_i^{-1}\) by \(X\) at cost \(\le 4(\epsilon^2+|Y|)\) for each coefficient. The two product rules give \(XY\nabla\overline v\cdot\nabla w\) in addition to the term with \(\nabla Y\). Together with \(-2XY\) this gives the mixed line of (Y7). The stated error bound follows from \(\epsilon^2\le s\) and the bounds for \(Y\) and the \(H^1\) norm.

In that mixed integral the part of \(X=-s(Q+b R_*)\) from \(b R_*\) costs \(\le10^{50}s^2\|v\|_J\|w\|_J\) the same way. The rest is a sum with coefficient factor \(-sY_q\) of the forms of (Y5) on \(W^{-1}v,W^{-1}w\). This follows by differentiation of the Fourier factors at \(p,y,q\), since \(\nabla(\overline v w)\) has frequency \(y-p\) for the two terms concerned. Thus (Y6) gives a total bound \(10^{130} s^2\|v\|_J\|w\|_J\) for all terms in (Y7) after the first on the right, using \(\sum |Y_q|\le10^{21}s\) and \(|E-1|\le10^{100}s\).

Before proving (Y6), finish the spectral comparison assuming it. Use a fiber containing the spectral point \(E\) for \(b\). Take unit approximate eigenvectors \(v\) in the operator domain there with \(\|(A_b-E)v\|\to0\), and write \(v'=(1-Y/2)v\), so \(.9\le\|v'\|\le2\). If the distance in (Y1) is \(d_*>0\), take \(w=(A_{b'}-E)^{-1}v'\) in the same fiber. By (Y2),
\[
       \|v\|_J\le 2\cdot10^{125}\quad\text{eventually},\qquad
       \|w\|_J\le 4\cdot10^{125}/\min(d_*,s).
\]
In (Y7) the left side is \(\|v'\|^2\) and the first term on the right tends to zero for fixed \(N,d_*\). Therefore \(\min(d_*,s)\le10^{390}s^2<s\), proving (Y1). The product formulas follow first on Fourier polynomials and then by \(H^1\) density as in switch.md.


## 3. Counting a dyadic group of lags

We now prove (Y6). Throughout, \(q\) satisfies (L3), including the estimate \(\big||q|^2-2\big|\le2s\). We first reduce to the exact polygon. All the terms with one momentum \(|p|>2\) or \(|y|>2\) cost at most \(100h\|Q\|_\infty\) by the estimates for \(p W(p)\), using the full \(Q\) there. On \(|p|,|y|\le2\), (L6) allows us to change \(Q\) to \(P\) with error \(<10^{-5}\). To justify this for a shifted frequency \(q=q_0+u\), \(q_0=\pm q_j,\ |u|\le\gamma\), drop \(u\) by translating the output momentum back by \(u\). On the supercell lattice this is a permutation. The two outside weights at output differ by a ratio bounded by 2, by the calculation at the end of product.md. With no \(u\), (L6) applies on every coset. The gradient factors in \(C_q\) use only bounded diagonal multipliers on these momenta. Finally for this shifted \(P\) the parts with one \(J>N^{.002}\) cost at most \(10^{17} L^2 N^{-.0005}\) on the bounded momenta. This follows from the absolute estimate in flow.md §2.1 item 1, whose row count is uniform over **all** planar centers, now \(p-q\) and \(y+q\). The proof by weighted positive vectors is unchanged. These estimates allow us to impose \(J(p),J(y)\le N^{.002}\) below. The constant and repeated-index terms of \(P\) have absolute coefficient sum \(<4\) and cost \(<100\) directly.

For a lag group take shorter separations \(m\le l<2m,\ l<N\), \(m\) a power of 2, and write the shifts \(Q'=v_i+v_{i+l}\), \(0\le i<2N\), keeping individual terms. In this section \(Q'\) denotes a vector. For any center \(z\) let
\[
         B_m(z,T)=\frac2m\,\#\left\{(i,l):
                \big||z-Q'|^2-1\big|\le T h^2\right\}.
\]
This bounds the absolute coefficient cost on the indicated set by (2),(4) of angles.md. Taking the negative list of shifts gives the same bound since the list is antipodally symmetric. Put
\[
       v_m=\min(1,\max(1/m,mh)),\qquad \sigma_m=v_m^{1/32}.
\]
We prove two row bounds:
\[
 \begin{array}{ll}
  B_m(z,T)\le10^{15}\sqrt T\log(2T)
       & (T\ge1,\ z\in\mathbb R^2),\\
  B_m(z,T)\le10^{15} v_m^{.9}
       & (v_m<10^{-512},\ 1\le T\le v_m^{-1/16},\
          |z|\le2.5,\ \operatorname{dist}(|z|^2,\{1,5\})\ge\sigma_m).
 \end{array}                                                       \tag{Y8}
\]

### 3.1. All centers

Use the proof of (W14) in [warped.md](warped.md) §4 with \(H=h,\ B=1,\ T'=T+1\) as in flow.md §2.1. We give the change removing the \(\log N\) there. For \(T' h^2\ge10^{-4}\) the \(2Nm\) pairs suffice. For \(m\ge1/(100h)\) the count before multiplication by \(2/m\) from that proof is \(\le 4m+2\cdot10^5 N\sqrt{T'}\). For \(m<1/(100h)\) there are \(\le10^4(\sqrt{T'}+m)\) candidate first indices by the cosine bound on the sum of the two vertices. If \(m\le\sqrt{T'}\), use at most \(4m\) second indices. Otherwise the cost **before** multiplication for each first index is \(\le500\sqrt{T'}\) when \(r_i=|z-v_i|\ge.1\), and \(\le2000(1+T'h/r_i)\) for \(0<r_i<.1\), with the \(4m\) bound for the nearest index. In summing \(1/r_i\) we now take just the candidate first indices. By the disk count there, the \(j\)-th smallest such distance after omitting the nearest is \(\ge jh/20\) while it is \(<.1\). Thus the sum in that range is at most \(10^3 h^{-1}\log(2m)\) by the harmonic sum over \(\le2\cdot10^4 m\) candidates. The extra cost after multiplying by \(2/m\) is at most
\[
      4\cdot10^6(T'/m)\log(2m)
                           \le 10^8\sqrt T\log(2T).
\]
For the inequality write \(m=y\sqrt{T'}\), \(y>1\), and use \((\log y)/y\le1\). This gives the first estimate.

### 3.2. A midpoint and a lag as separate variables

For the second estimate abbreviate \(v=v_m,\ \sigma=\sigma_m,\ k=|z|^2\), so \(h\le v^2,\ m h\le v,\ m\ge1/v\). In angular variables put
\[
      \theta=(i+l/2)h,\quad d=l h/2,\qquad
      \alpha=\tfrac12(f(\theta+d)+f(\theta-d)),\quad
      \beta=\tfrac12(f(\theta+d)-f(\theta-d)).
\]
Before rounding the shift is \(\rho\mathrm e(\alpha)\), \(\rho=2r\cos\beta\), of direction within \(10 h^{.8} d^2\) of \(f(\theta)\) by (L4) and its integrated derivative bound. Thus for a contributing pair
\[
 \left|\ |z-2\mathrm e(f(\theta))|^2-1\right|
                         \le200\big((mh)^2+T h^2\big).             \tag{Y9}
\]
Indeed \(|\rho-2|\le3(h^2+d^2)\), and rounding costs \(\le2\gamma\) in shift. A hit requires \(|z|\ge1-10((mh)^2+T h^2)\), so \(k\ge1+\sigma\) by the separation assumption. The target cosine for (Y9) is \((k+3)/(4\sqrt k)\), and
\[
           1-\frac{(k+3)^2}{16k}=\frac{(k-1)(9-k)}{16 k}
                                                   \ge\sigma/40
\]
since \(k\le6.25\). The tolerance in (Y9) is \(<\sigma/1000\). The modulus of the sine is thus \(\ge\sqrt{\sigma}/10\) on the allowed arcs. Counting the grid of midpoints, of spacing \(h/2\) before \(f\), using \(f'\ge.9\), gives at most
\[
             10^4\left(1+\frac{T h+m^2 h}{\sqrt\sigma}\right)
\]
choices of \(\theta\bmod2\pi\).

For a fixed midpoint with a hit the derivative in the variable \(d^2\), throughout \(mh/2\le d\le mh\), satisfies
\[
 \left|\partial_{d^2}|z-\rho\mathrm e(\alpha)|^2-\tfrac12(k-5)\right|
           \le 10^4(h^{.8}+(mh)^2+T h^2) <\sigma/4 .             \tag{Y10}
\]
For detail, \(|\partial_{d^2}\alpha|\le10h^{.8}\) by the difference of the two derivatives in (L4) divided by \(4d\). Also
\(\partial_{d^2}\rho=-r(\sin\beta/d)\partial_d\beta\)
differs from \(-1\) by \(\le20(h^{.9}+d^2)\) since both \(\beta/d\) and \(\partial_d\beta\) differ from one by at most \(2h^{.9}\). Differentiating the squared distance, these give a difference of at most \(10^3(h^{.8}+d^2)\) from \(-2(2-z\cdot\mathrm e(f(\theta)))\). Now use (Y9) at the fixed midpoint. This proves (Y10), including the last inequality by \(v<10^{-512}\).

The derivative therefore has a fixed sign and magnitude at least \(\sigma/4\). The tolerance before rounding in the original squared distance test at the variable radius is \(\le2T h^2\). Since distinct \(d^2\) are separated by at least \(mh^2/2\), this permits at most \(1+40 T/(m\sigma)\) choices of lag. Each lag and midpoint determine the first index. Multiplying the two counts by \(2/m\) proves (Y8), since
\[
   T/(m\sigma)\le v^{1-1/16-1/32},\qquad
  1/m+(T h/m+mh)/\sqrt\sigma \le 4v^{.9}.
\]


## 4. What happens at the two exceptional radii

Take \(J(p)\in[T_1,2T_1),\ J(y)\in[T_2,2T_2)\), \(T_i=1,2,4,\ldots\), and \(T=2\max(T_1,T_2)\). In estimating the matrix in (Y5) with \(Q\) replaced by \(P\), retain the given lag group, so that \(p-y=q+Q'\). For the row centered at \(p\) and column centered at \(y\) the squared lengths used in (Y8) are respectively
\[
                      k=|p-q|^2,\qquad k'=|y+q|^2 .
\]
Both lengths before squaring are at most \(2.5\) by our low cut \(J\le N^{.002}\). At a term where both are exceptional, namely
\[
 v_m<10^{-512},\qquad T\le v_m^{-1/16},\qquad
        \operatorname{dist}(k,\{1,5\}),\
        \operatorname{dist}(k',\{1,5\})<\sigma_m ,
\]
we claim \(|C_q(p,y)|\le 100\sigma_m\).

In fact there are the identities
\[
 \begin{split}
     |p-y|^2&=|Q'|^2+|q|^2+|p|^2+|y|^2-k-k',\\
         C_q(p,y)&=\tfrac12 |Q'|^2+|q|^2+
                        \tfrac14(|p|^2+|y|^2)-\tfrac34(k+k').
 \end{split}                                                       \tag{Y11}
\]
Expand the two squares and use \(p-y=q+Q'\). Also \(\big||Q'|^2-4\big|\le100((mh)^2+s)\) by the angle bound of §3.2 and rounding. The first line is therefore within \(1000((mh)^2+Ts)\) of \(8-k-k'\). This excludes both \(k,k'\) near 1 by \(|p-y|^2\le4(1+Ts)\), and both near 5 by nonnegativity. Thus \(|k+k'-6|\le2\sigma_m\). In the second line of (Y11), \(\tfrac12\cdot4+2+\tfrac14\cdot2-\tfrac34\cdot6=0\). Using (L3) proves the claim. This cancellation enters on precisely the block where neither of the two regular counts of §3.2 can be used.

## 5. Summation in norm

The contribution of each group of lags and pair of energy ranges has operator norm
\[
               \le10^{36}\,v_m^{1/512}\,(T_1 T_2)^{-1/8}.         \tag{Y12}
\]
First the bound \(|C_q|\le20\) on the bounded momenta and the first line of (Y8) give the elementary estimate
\[
                10^{18}(T_1 T_2)^{-1/4}\log(4T_1 T_2).
\]
Use \(2T_2\) in the row count, \(2T_1\) in the column count, take the geometric mean as in lower.md §2, and multiply by the two exterior weights \(\le(T_1T_2)^{-1/2}\) in product. This also works for any submatrix. It suffices for (Y12) when \(v_m\ge10^{-512}\) or \(T>v_m^{-1/16}\). For the second case use \(v_m^{1/512}>T^{-1/32}\ge(2T_1T_2)^{-1/32}\). In either case \(\log(4x)\le100 x^{1/16}\) for \(x\ge1\).

In the remaining case partition rows and columns according to distance from the exceptional squared radii. A block with regular rows or regular columns gains at least the factor \(v_m^{.45}\) on that elementary bound by using the second line of (Y8) on the regular side, with the same numerical constants as above. For the doubly exceptional block use the claim of §4 to gain a factor \(5v_m^{1/32}\). Sum the four bounds. This proves (Y12).

The sum of \(v_m^{1/512}\) over the dyadic \(m<N\) is less than \(10^4\), by two geometric series with ratio \(2^{-1/512}\), since \(mh<\pi\). The two sums of \(T_i^{-1/8}\) cost less than \(200\) together in product. Thus (Y12) gives (Y6) with room for all the errors and exceptional terms of §3. This completes the proof of Theorem Y.

## 6. Tests and limitations

**Numerical.** [tangent.py](scripts/tangent.py) verifies (Y5),(Y7),(Y11) on finite sums, the high inverse comparison and summability, midpoint geometry and derivatives, and the two counts of (Y8) with relaxed separation conditions in small examples ([output](output/tangent.txt)). Exact angular derivative formulas are used in the tests. None of the numerical tests assumes the validity of the estimate when extrapolated to tiny \(h\).

**Earlier estimate and scope.** Using (S10) alone gives \(O(\delta^{7/3})\) for these perturbations. Absolute row bounds without the mixed multiplier and the separation in (Y8) give logarithmic losses in the next-order estimate. The square-width bound (Y1) is local to the displayed energy range and the construction (L6). For an arbitrary measurable background (S10) remains available.

