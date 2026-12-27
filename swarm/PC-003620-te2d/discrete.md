# Which independent phase laws give the resolvent estimate?

**Proved criterion and refuted direct extension.** For the original nearest grid, among independent identically distributed vertex phases of mean zero, the inverse estimate (R9) of [raw.md](raw.md) holds for every fixed cutoff exactly when every fixed positive Fourier moment of the phase law tends to zero. In particular it fails for independent uniform fourth roots and for independent signs. The proof uses the **full** finite matrix of (R9). It identifies a surviving eighth moment for fourth roots and a fourth moment for signs. This is a limitation of a sufficient step in the transfer argument. The physical TE spectrum with both the original grid and a particular fourth-root phase list is left open. This appendix is independent of the proof of the width laws.

## 1. Statement (proved)

Use the notation and construction of raw.md §4 with \(c=\sigma_N=10^{-6}\), \(N\to\infty\) through \(1\bmod4\), and the nearest rounding of variant 1. Allow the common phase law \(\mu_N\) on the unit circle to depend on \(N\). Take independent samples on the first semicircle and use conjugacy on antipodes. Assume \(a_1(N)=0\), where
\[
                       a_k(N)=\int z^k\,d\mu_N(z).
\]
For negative indices use conjugacy and put \(a_0(N)=1\). Define, as in (R9),
\[
 R_N(M,s,\omega)=
     \left(\sum_{0\ne\ell\in\mathcal D_M}
       \|F_\ell^*A^{-1}F_0\|_{\rm HS}^2\right)^{1/2}.
\]
The deterministic norm and inverse bounds of raw.md §4 hold unchanged.

**Proposition.** For every fixed \(M\ge10Y\), \(\sup_{s\in[0,Y],\,\omega\in I}R_N(M,s,\omega)\to0\) in probability if all \(a_k(N)\to0\) for fixed \(k>0\). Conversely, suppose \(m\ge2\) is the first positive index for which convergence to zero fails. Pass to a subsequence on which \(a_1(N),\ldots,a_{2m}(N)\) converge to \(a_1,\ldots,a_{2m}\) with \(a_m\ne0\), and set \(\beta=|a_m|^4\). For **each** fixed \(M\ge10^{20m}\) and any closed subinterval \(J_0\subset I\) of positive length there is \(d_*>0\) such that on this subsequence
\[
       \Pr\left\{\sup_{\omega\in J_0}R_N(M,0,\omega)\ge d_*\right\}
                       \longrightarrow1.                          \tag{F1}
\]
We give an explicit rule for \(d_*\) in §3, given a positive lower bound on \(\beta\). No lower bound independent of \(M\) is claimed.

For uniform laws on the \(m_N\)-th roots of unity with \(m_N\ge2\), the criterion is just \(m_N\to\infty\), by summing a geometric series. For any fixed order \(m_N=m\), (F1) holds on the full sequence with \(\beta=1\). In particular (R9) cannot be recovered on the original grid with independent uniform fourth roots by finding cancellations among paths at the level of the exact inverse.

## 2. Sufficiency and a continuity observation (proved)

We use expectations of polynomials in the vertex phases and their conjugates, with total degree bounded independently of \(N\). Such an expectation is a polynomial of bounded degree in the real and imaginary parts of the first finitely many moments \(a_k(N)\), say \(1\le k\le p\). This follows by expanding and using independence.

Whenever the original polynomial is bounded in absolute value by a fixed constant for **every** phase vector, the coefficients of this moment polynomial are bounded independently of \(N\). Indeed all moment vectors in the cube \([-1/(8p),1/(8p)]^{2p}\) occur. For desired complex moments \(b_j\) in that cube take the density
\[
              1+2\Re\sum_{j=1}^p b_j e^{-ij\theta}
\]
with respect to normalized angular measure. It is positive since \(2\sum|b_j|<1\). Interpolate in each real variable on a fixed grid in the cube, taking one more point than the degree bound. The coefficients are fixed linear combinations of the grid values. This proves the assertion even when we seek a conclusion only for laws of mean zero. Consequently replacing these moments by their limits, when they exist, costs \(o(1)\) in the expectation, uniformly in any auxiliary parameters for which the stated bound holds.

For the forward implication replace \(A^{-1}\) by the fixed polynomial approximants of raw.md §5. For a power \(A^j\) in place of \(A^{-1}\), the square of \(R_N\) is a polynomial as above of degree at most \(8j\), bounded by \(4D_M^{2j}\) by disjoint supports. Under the hypothesis on the moments, its expectation differs by \(o(1)\) from that for independent uniform circle phases. The latter tends to zero by (R11)–(R12). The finite mesh, Lipschitz estimate and polynomial approximation of raw.md §5 apply without change. This proves sufficiency.

**Physical consequence.** Variant 1 of Theorem R also works for laws symmetric under \(z\mapsto-z\) satisfying this moment condition, in particular for independent uniform choices from the even \(m_N\)-th roots with \(m_N\to\infty\) arbitrarily slowly. Indeed the product and amplitude estimates only require independent signs after conditioning as in raw.md §2, supplied by the sign symmetry. The remaining use of the law is (R9).

## 3. Reduction of necessity to one moment (proved)

Use the subsequence in the proposition, with \(M\) fixed as in (F1) and \(s=0\). Let \(\Phi_\ell\) be the **unweighted** matrix of the four Fourier columns, so \(F_\ell=W\Phi_\ell\). Put
\[
    H=d+\bigoplus_\ell G(t^{\rm ref})+B,\qquad
    A=W(H-\omega)W .
\]
Here \(H\) is just a finite matrix. For any \(\omega\in I\),
\[
 \begin{split}
   F_\ell^* A^{-1}F_0&=\Phi_\ell^*(H-\omega)^{-1}\Phi_0,\\
   \|H\|&\le D_M=10(2Z_M+1)^2,\qquad
   \operatorname{dist}(\sigma(H),I)\ge b_0=3\cdot10^{-5}.          \tag{F2}
 \end{split}
\]
Indeed the unweighted diagonal is at most \(4(M+1)\) in modulus for large \(N\), the shared norm at most .3 and the absolute sums of nonshared terms at most \((2Z_M+1)^2\) per row. The inverse of \(H-\omega\) equals \(W A^{-1}W\).

Select the column \(\varphi_\ell\) with \(K=(N-1)/2\), one of the four sites where the average differs from the reference in (R3). Its entries on that offset are \((2N)^{-1/2}\exp(i K jh)\). For functions \(f\) on the spectrum form
\[
  \mathcal S=\{\ell\in\mathcal D_M: \big||\ell|-2m\big|\le .01m\},
  \qquad
  L_N(f)=\sum_{\ell\in\mathcal S}\varphi_0^* f(H)\varphi_\ell .
\]
Then \(|L_N(f)|\le C_M\|f\|_\infty\) for \(C_M=1+2M/c\), by disjoint supports. We prove
\[
                   \Pr\{(-1)^m\Re L_N(t^{2m})>\beta\}
                           \longrightarrow1,                     \tag{F3}
\]
where \(t^{2m}\) denotes the monomial. Here is why it suffices.

Choose rationals \(\omega_*\) and \(r_*>0\) with \([\omega_*-r_*,\omega_*+r_*]\subset J_0\), and a rational \(0<\beta_0\le\beta\). For \(t\in\sigma(H)\) write \(z=1/(t-\omega_*)\). Put
\[
 P(z)=\left[(1+\omega_*z)b_0^2z
                  \sum_{k=0}^n(1-b_0^2z^2)^k\right]^{2m}
             =\sum_{j=1}^{n'}p_j z^j .
\]
Choose the least \(n\ge0\) with
\[
  2mD_M^{2m}\left(1-\frac{b_0^2}{(D_M+1)^2}\right)^{n+1}
                                              \le\beta_0/(8C_M).
\]
The left side bounds \(|t^{2m}-P(z)|\) by summing the geometric series and using \((D_M+1)^{-1}\le |z|\le b_0^{-1}\). There is no constant term in \(P\). Now set
\[
 \alpha=\min\left(\frac{r_*}{n'},
      \frac{\beta_0}{8 C_M\sum_{j=1}^{n'} |p_j|j^2 b_0^{-j-1}}\right),
 \qquad D'=\sum_{j=1}^{n'} |p_j|\frac{(2/\alpha)^{j-1}}{(j-1)!}.
\]
Replace each \(z^j\) by \(\prod_{l=0}^{j-1}(t-\omega_*-l\alpha)^{-1}\). Telescoping costs at most \(\alpha j^2 b_0^{-j-1}\) per product by (F2), hence at most \(\beta_0/(8C_M)\) more in uniform error. The partial fraction coefficients of that product have absolute values \(1/(\alpha^{j-1}l!(j-1-l)!)\), by evaluation after removing each simple pole. Thus we have approximated \(t^{2m}\) to \(\beta_0/(4C_M)\) by a finite linear combination of resolvents in \(J_0\), with sum of absolute coefficients at most \(D'\).

On the event in (F3) this forces \(\sup_{\omega\in J_0}|L_N((t-\omega)^{-1})|\ge\beta_0/(2D')\). By Hermitian symmetry, (F2) and Cauchy–Schwarz over \(\mathcal S\) this proves (F1) with \(d_*=\beta_0/(2D'C_M)\). The rule may use integer upper bounds on \(M\) in \(D_M,C_M\).

## 4. The paths that can contribute to the mean (proved)

Expand the monomial in (F3) as paths of \(2m\) steps from row offset zero to a column offset in \(\mathcal S\). A step is a diagonal entry, an entry of the shared matrix \(G=G(t^{\rm ref})\), or one unordered pair of a nonshared entry \(B\) from (R6). Keep all summands separate.

Use signed coordinate vectors \(E_j\), the standard basis for \(0\le j<N\) with \(E_{j+N}=-E_j\). In the vertex gauge of (R6), only \(B\) steps have phase factors. The exponent vector of a step with row \(j\), indices \(i,l\) and destination \(j'=j+N+i+l\) is
\[
            -E_j+E_{j+i}+E_{j+l}+E_{j'} .                        \tag{F4}
\]
The four indices are distinct modulo \(N\) since \(i,l\ne0\), \(i-l\) and \(i+l\) are odd and \(2Z_M<N\) eventually. Write \(\nu\) for the sum along the path. By (R10), \(h^2\ell=-\sum_{j<N}\nu_j v_j\). Thus \(\nu\ne0\) for an endpoint in \(\mathcal S\).

### 4.1. Concentration at fixed degree

The variance of \(L_N(t^{2m})\) tends to zero. Use the same absolute path bounds as in (R11), but with \(H_N'=2D_M+10\log N\) for the step sum since the matrix is unweighted. For fixed relative choices the path ends at a single offset, and the two Fourier endpoints cost \(1/(2N)\). The sum of all path bounds is at most \((H_N')^{2m}\). For any given phase index the sum over paths using it is at most \(16m(H_N')^{2m}/(2N)\), since some label in (F4) must give it, leaving at most \(16m\) starts for any sequence of relative choices. Two phase characters using disjoint sets of phase indices are independent. Since a path uses at most \(8m\) indices and any covariance has modulus at most 2, the variance is at most
\[
                 128m^2(H_N')^{4m}/N\longrightarrow0 .
\]

Each \(|\nu_j|\le2m\) by the distinctness in (F4). By §2 the expectation can be evaluated up to \(o(1)\) with the **limiting** moments \(a_k\) for \(|k|\le2m\). Indeed the polynomial has bounded degree, each individual phase exponent has the stated bound, and \(|L_N(t^{2m})|\le C_M D_M^{2m}\). Thus each path gets the factor \(\prod_j a_{\nu_j}\) in this evaluation. In particular every nonzero charge at a site must have magnitude at least \(m\) in any path that remains.

### 4.2. Charge and displacement

Delete diagonal steps. Suppose there are \(q\) deleted steps, \(k\) steps of type \(B\), and \(r\) runs of consecutive \(B\)'s in the remaining word, separated by steps of type \(G\). At successive steps of a run the common endpoint cancels in (F4). Each run with \(n\) steps thus leaves \(2n+2\) signed occurrences, its first and last endpoints and two middle indices for each step. Call these the exposed occurrences. We have
\[
                \|\nu\|_{\ell^1}\le 2(k+r)\le2(2m+1-q).          \tag{F5}
\]

Group the \(B\) steps into connected components by shared indices modulo \(N\) among the four labels of (F4). Every run stays in one component. All labels of a component can be represented in an integer interval of length at most \(4m Z_M\). Indeed the four indices in one step have span at most \(2Z_M\) upon lifting modulo \(N\). Attach at most \(2m\) such intervals successively by their common labels. The representation is consistent for large \(N\), as the total span is much less than \(N\). Using \(E_j\) at those integer representatives as the basis absorbs the possible sign from changing a representative by \(N\). In this basis a step with row at position \(u\) and orientation \(\sigma\) has exponents
\[
            \sigma(-E_u+E_v+E_w-E_{v+w-u}),\qquad
                       v=u+i,\quad w=u+l .                       \tag{F6}
\]
Positions here may be translated by a common origin. The orientation is \(+1\) at the specified lift and \(-1\) at its antipode. The output position is \(v+w-u\) with opposite orientation. In particular both total charge and first moment of charge vanish in each component.

A component with nonzero charge has \(\ell^1\) norm at least \(4m\). In fact the positive and negative masses are equal. At least one of them must be spread over two or more indices by the vanishing first moment. Each of those carries mass at least \(m\). Thus by (F5) exactly one component is nonzero and its norm is \(4m\) or \(4m+2\). There is no other component, as it would cost at least four more exposed occurrences. All \(B\) steps consequently lie in one chart of the indicated size.

Let \(\nu'_j\) denote the charges in this chart with any one label chosen as origin \(a\) and \(j\) the position relative to it. Then \(\sum_j\nu'_j v_{a+j}=\sum_{j<N}\nu_j v_j\). Expanding \(r e_{a+j}\) on the circle to second order and using the two cancellations gives
\[
      \left|\ell-\tfrac12 e_a \sum_j j^2\nu'_j\right|
                         \le (4m+2)c+o(1).                        \tag{F7}
\]
Here the circle radius \(r\) of lower.md tends to one. The remainder after division by \(h^2\) is \(O_{M,m}(h)\), uniformly in the origin angle.

The norm \(4m+2\) is impossible for a contribution to this annulus. Otherwise the two masses are \(2m+1\) each. Each site carries at most \(2m\), and \(3m>2m+1\), so the two positive charges are \(m,m+1\) at distinct sites \(u,v\), with negative counterparts at two other sites \(u',v'\). From the first moment
\[
              u-u'=(m+1)z,\qquad v-v'=-mz
\]
for a nonzero integer \(z\). The second moment equals \(m(m+1)z(u+u'-v-v')\). By (F7) its modulus is within \(.03m\) of \(4m\) for large \(N\), hence equals \(4m\) by divisibility by \(m\). Thus \(m+1\) divides 4, leaving only \(m=3\), with \(|z|=1\) and \(|u+u'-v-v'|=1\). Exchanging the two signs and translating if needed gives \(u'=0,\ u=4\). Then \(v'=v+3\) and \(v=0\) or 1, contradicting distinctness of the four sites.

In the norm \(4m\) case, after division by \(m\) there are two positive and two negative indices counted with multiplicity. They have the same sum. Thus the extremes have the same sign. Translate the origin to the first extreme and if needed choose its antipodal lift to make that sign negative. This gives
\[
  \nu=m(-E_a+E_{a+i}+E_{a+l}-E_{a+i+l}),\qquad
                          1\le i\le l,\quad i+l\le4m Z_M.
\]
The origin \(a\bmod 2N\) is unique, since the support lies on a short arc modulo \(N\) and the sign fixes the lift. By (F7) the displacement is within \((4m+2)c+o(1)\) of \(-mil e_a\). The annulus forces \(il=2\), hence \(i=1,l=2\). Conversely this choice yields a displacement in the annulus. In the chart relative to \(a\), the required charges are now negative at \(0,3\), positive at \(1,2\), with modulus \(m\) at each.

Except for at most six origins \(a\) where these four sites cross a semicircle cut, the moment factor \(\prod_j a_{\nu_j}\) is exactly \(\beta\). For fixed \(M,m\) each such exceptional origin will contribute \(o(1)\) in total. Indeed, as detailed below, the number of choices after any surplus shared steps are collapsed is bounded in terms of \(M,m\) and the normalization is \(1/(2N)\).

## 5. The surviving sum (proved)

We estimate the real part with sign \((-1)^m\), factoring out the common \(\beta\). For each \(a\) a path carries endpoint factor
\[
           (2N)^{-1}\exp(iK(j_{\rm end}-j_{\rm start})h).
\]
In estimates uniform in \(a\) we cancel \(1/(2N)\) against the \(2N\) choices of \(a\), incurring \(o(1)\) for the exceptional origins. Constants in \(o(1)\) may depend on fixed \(M,m\).

### 5.1. Terms with \(k+r=2m\)

In this case there are either \(2m-1\) nondiagonal steps and one diagonal, or \(2m\) nondiagonal steps including a surplus \(G\). Consider first \(2m-1\) steps, with or without a diagonal inserted. They start and end with \(B\) and have just one \(G\) between consecutive runs. All vertices are in the chart of §4, with finitely many choices per \(a\) bounded independently of \(N\). The diagonal has real bounded entries. Every \(B\) changes orientation and shifts the chart position by an odd number since \(i+l\) is odd. A \(G\) joining the same orientation has size \(O_{M,m}(1/N)\), because its coefficient comes from lag at least \(N-4m Z_M\). A nonzero \(G\) changing orientation has odd chart displacement by the parity rule in (1) of angles.md. Its coefficient is real up to a phase tending to \(-1\), since shifting the angular list by one conjugates \(G(t)\) by the diagonal with entries \(\exp(-ijh)\). The \(B\) coefficients are real after removal of the vertex characters.

In the absence of the \(O_{M,m}(1/N)\) factors the total chart displacement \(j_*\) is therefore odd. Changing a vertex label by \(N\) has no effect on its endpoint phase because \(K\) is even. Thus \(\exp(iKj_* h)\) tends to \(i^{j_*}\), purely imaginary. The total real part in this case tends to zero.

If there are \(2m\) nondiagonal steps and \(k+r=2m\), the surplus \(G\) occurs at an end or doubles a separator. In the first case collapse it by the Fourier eigenvector at that end, giving a real scalar. In the second case use \(G^2=.09 I\). These operations are exact because every offset has the full angular block. We have just handled \(2m-1\) steps, and \(2m-2\) steps cannot give the required norm \(4m\) by the exposed occurrence count. All these collapses preserve the vertex character. Thus this case too has real part \(o(1)\).

### 5.2. Terms with \(k+r=2m+1\)

These are \(2m\) nondiagonal steps, starting and ending with \(B\), with exactly one \(G\) between runs. There are \(4m+2\) exposed occurrences. Besides the required \(4m\) there is one canceling pair with a common chart position \(x\), \(|x|\le4m Z_M\). For fixed \(a,x\) the number of paths is at most
\[
                          C_m'=2^{4m}5^{4m+2}=25\cdot10^{4m}.
\]
Indeed choose the word, the starting orientation for each run, and the positions of the exposed occurrences in \(\{0,1,2,3,x\}\). The two middle positions may be listed in increasing order. Successive steps are then determined by (F6), including their angular endpoints. The offset is fixed by the start at zero and (R6). The condition of staying inside \(\mathcal D_M\) can only reduce this count.

All step magnitudes are at most one. Hence \(|x|\le10\) costs at most \(21 C_m'\) in absolute value. For \(|x|>10\) consider two cases.

* An occurrence at \(x\) is a middle index. The other middle index in the same step must be among \(0,1,2,3\), since the two are distinct and have the same sign. The factor has magnitude at most \(.3/(|x|-3)\le 1/|x|\).
* An occurrence at \(x\) is an endpoint next to \(G\). The other position at this \(G\) lies in \(0,1,2,3\) or is also \(x\). In the former case the lag up to reflection is the absolute position difference or \(N\) minus it. In the latter case the coefficient is zero or \(g_N\) up to a unit phase. Again the factor has magnitude at most \(1/|x|\) for large \(N\).

All such terms together cost at most \(2 C_m'(1+\log(4m Z_M))\). We now account for **all remaining** terms. Both occurrences at \(x\) are endpoints of the whole word. The middle positions at every \(B\) must be \(1,2\) for positive orientation, \(0,3\) for negative orientation, by the signs of the required charges and (F6). Each step of the first run thus sends \(u\) to \(3-u\), reversing orientation. That run ends at \(x\) or \(3-x\), both outside the four sites. It must reach the end of the word, since any earlier run endpoint is exposed next to a \(G\). All \(2m\) steps are consequently of type \(B\).

Every such path has **sign \((-1)^m\)** after taking out its moment factor, for large \(N\). It ends at the starting angular vertex, and its coefficient before endpoint normalization is \(g_1^m g_3^m\) times \(2m\) negative scalar products tending uniformly to \(-1\). Its modulus exceeds \(10^{-3m}\) since \(g_1\to .6/\pi\) and \(g_3\to-.2/\pi\).

For each \(a\) and each integer \(11\le x\le\sqrt M/(10m)\) at least one such path exists. Start in positive orientation at \(x\). Choose middle positions \(1,2\), then \(0,3\) at the resulting negative orientation at \(3-x\), and repeat this pair of steps \(m\) times in all. All indices are allowed, and the charge summed over each two steps is \(-E_a+E_{a+1}+E_{a+2}-E_{a+3}\). Each offset step has length at most \(2x^2\) by (11) of lower.md using the product bound \(r|il|+4c\) in units of \(h^2\). Hence the path stays inside \(\mathcal D_M\). Its final offset belongs to \(\mathcal S\) by (F7).

It follows that the signed real part of the expectation is at least
\[
   \beta\left(10^{-3m}\frac{\sqrt M}{20m}
       -C_m'\big(23+2\log(4m Z_M)\big)\right)-o(1).
\]
The parentheses exceed four. Indeed at \(M=10^{20m}\), \(23+2\log(4m Z_M)\le124m\) by \(m\ge2\) and \(Z_M=10^6(M+1)\). Use \(10^{7m}/(20m)-3100m\,10^{4m}>4\). For larger \(M\) the ratio of the log expression to \(\sqrt M\) decreases. Concentration from §4.1 now proves (F3) and hence (F1).

## 6. Scope and tests

**Proved limitation.** The argument concerns a high moment on a large fixed set. The constant in the passage back to an inverse may be very small. The criterion does not give a lower bound on the residual of every possible crossing vector, or a spectral gap conclusion when (R9) fails.

**Numerical.** [discrete.py](scripts/discrete.py) enumerates examples of the \(4m+2\) exposed occurrences and tests the displacement alternatives, the positive signed paths in actual rounding with both orientations and across the semicircle cuts, the phase moments and the resolvent approximation. The [output](output/discrete.txt) shows that other terms can have either sign. We used the uniform counting bound and growth in \(M\) in place of a sign assumption. The enumeration uses the leading coefficients in a fixed angular chart and is separate from the proof.

