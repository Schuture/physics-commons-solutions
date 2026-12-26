# Reduction of the unrestricted Maxwell supremum to two materials

**Theorem 55 (proved).** For every \(0<\delta\le1/2\), \(W_{\rm M}(\delta)\) is unchanged if the real scalar dielectric must take its values in \(\{1,1+\delta\}\). In fact, given any admissible dielectric and a closed interval strictly inside a positive bounded gap, such a two-material dielectric on the **same period lattice** has a gap containing the interval. Consequently the lower bound \(e^{-101000}\delta^4/\log(2/\delta)\) of [Theorem 19](MIXED.md) on the supremum holds also over two-material media. To retain at least half that width one may keep the physical periods of Theorem 19 and use the closed inner half of its gap. The number of fine repetitions used here is not bounded quantitatively.

**Idea.** In [Theorem 54](LAMELLA.md) the fine binary layers for the scalar problem only have to match low frequency coefficients. For Maxwell the high longitudinal part has to be eliminated even at a very fine scale. We use cubic symmetry in the fast variables and vary the volume fraction to realize any scalar effective value. We give the proof for measurable coefficients on an arbitrary lattice. It is a variant of the operator comparison in [MAXWELL.md](MAXWELL.md) V.5, including a justification of averaging a discontinuous mixture. It is independent of the Maxwell lower constructions. All statements through §5 are **proved**.

## 1. Eliminating longitudinal vectors

Use the full electric operator as in [NOTES §2](NOTES.md). Let \(\Pi\) be the orthogonal longitudinal projection on \(L^2(\mathbb R^3;\mathbb C^3)\), with symbol \(\xi\xi^{\mathsf T}/|\xi|^2\) off zero, and let \(P=I-\Pi\). Values at a single point do not matter. Write \(A\) for multiplication by a scalar dielectric, \(1\le A\le 1+\delta\), and set
\[
         J_A=(I+\Pi(A-I))^{-1},\qquad M_A=P A J_A P .
\]
The inverse has norm at most 2 by the geometric series. For transverse \(v=Pv\), \(E=J_Av\) is the unique vector with \(PE=v,\ \Pi A E=0\). It minimizes \(\langle E,A E\rangle\) subject to \(PE=v\), by expanding about that solution. Thus
\[
     M_A=(J_A P)^* A J_A P,\qquad P\le M_A\le(1+\delta)P .
\]
Indeed \(A J_A P\) is transverse so the extra factor on the left does not change its pairing. For transverse \(v\in H^2\), \(E\) is in the domain of \(\operatorname{curl}^2\) since its longitudinal part has zero curl. We have
\[
        (\operatorname{curl}^2-\lambda A)J_A v
                     =(-\Delta-\lambda M_A)v=:H_A(\lambda)v.       \tag{C55}
\]
In this file \(H_A\) acts on transverse fields.

Suppose \(I_0=[s_1,s_2]\subset (0,\infty)\) is strictly inside a gap of \(A\), with distance \(\eta>0\) to the electric spectrum. Then uniformly for \(\lambda\in I_0\),
\[
              \|H_A(\lambda)v\|\ge\eta\|v\| .
\]
In fact (L55) in LAMELLA or the same conjugation by \(A^{-1/2}\) bounds the norm on the left of (C55) below by \(\eta\|J_A v\|\). The spectral distance concerns the full electric operator including zero.

Let \(P_R\) cut to transverse frequencies \(|\xi|\le R\). It suffices to construct binary \(A_n\) so that for each fixed finite \(R\)
\[
                 \|P_R(M_{A_n}-M_A)P_R\|\longrightarrow0 .          \tag{C56}
\]
Indeed choose \(R\) so large that \(8s_2^2/R^2<\eta/4,\ 2s_2/R^2<1/4\). For a unit low transverse vector \(w\), add
\[
          w'=\lambda(-\Delta)^{-1}(P-P_R)M_A w .
\]
Then \(\|w'\|\le2s_2/R^2\), and the residual of \(w+w'\) under \(H_A\) differs from \(P_R H_A w\) by \(-\lambda M_A w'\) of norm at most \(4s_2^2/R^2\). Consequently
\[
                        \|P_R H_A w\|\ge\eta-4s_2^2/R^2 .           \tag{C57}
\]

If some \(\lambda\in I_0\) belongs to the electric spectrum for \(A_n\), take unit vectors \(E\) with \(f=(\operatorname{curl}^2-\lambda A_n)E\to0\) in norm, by the spectral theorem and bounded conjugation. Then
\[
   E=J_{A_n}(v-\lambda^{-1}\Pi f),\qquad
     v=PE,\quad \|v\|\ge1/2-o(1),\qquad
                     \|H_{A_n}(\lambda)v\|\le4\|f\|.
\]
For the last bound \(E-J_{A_n}v\) is longitudinal with norm at most \(2\|f\|/\lambda\), so use (C55). Also \(v\in H^2\) and \(\|(P-P_R)v\|\le (2s_2+4\|f\|)/R^2\). It follows that \(\|P_R v\|\ge1/4-o(1)\) and
\[
 \|P_R H_{A_n}(\lambda)P_R v\|\le 4s_2^2/R^2+o(1).
\]
Combining with (C57) and letting \(\|f\|\to0\) gives
\[
       \tfrac14\big(\eta-4s_2^2/R^2
                -s_2\|P_R(M_{A_n}-M_A)P_R\|\big)
                                       \le 4s_2^2/R^2 .
\]
This is impossible for large \(n\), since \(s_2^2/R^2<\eta/32\). The choice of sufficiently large \(n\) is uniform over \(I_0\).

## 2. A scalar curve of fast cells

Use the probability torus \(y\in[-\pi,\pi)^3\), with opposite faces identified. For \(0\le s\le1\) set
\[
          a_s(y)=1+\delta\mathbf1_{\{|y|_\infty<\pi s\}} .
\]
Let \(\Pi_f\) be the longitudinal projection in \(y\) on all nonzero Fourier indices, equal to zero at the constant index. For a constant vector \(v\) define
\[
        Z_s(v)=(I+\Pi_f(a_s-1))^{-1}v,\qquad
        C_s v=\langle a_s Z_s(v)\rangle_y .
\]
As in §1 the mean of \(Z_s(v)\) is \(v\), its remaining part belongs to \(\operatorname{ran}\Pi_f\), and \(\Pi_f a_s Z_s(v)=0\). Its energy is the minimum among fields with this mean and remaining part in that range. In particular \(I\le C_s\le(1+\delta)I\). Reflections of the three coordinate axes and permutations of the coordinates preserve both the multiplication operator and the projection when acting simultaneously on space and components. By uniqueness \(C_s\) commutes with each of these component matrices, so is diagonal with equal entries. Write \(C_s=\alpha(s)I\).

The function \(\alpha\) is nondecreasing by the minimum formula, and continuous. Indeed the multipliers \(a_s\) vary strongly continuously on \(L^2\) by dominated convergence, as the faces have measure zero. The inverse formula with norm at most 2 gives continuity on constant vectors as well, by the difference of inverses. The endpoint values are 1 and \(1+\delta\). Choose the least \(s\in[0,1]\) with \(\alpha(s)=A(x)\) and denote it by \(s(x)\). This is measurable and periodic by monotonicity and continuity. Use
\[
                a(x,y)=a_{s(x)}(y),\qquad U(x,y)=a(x,y)-1 .
\]
All profiles are taken with periodic representatives. Only the displayed indicator convention is used on fast faces.

## 3. The evaluation of a fast variable

Let \(\Gamma\) be the given period lattice. For every large integer \(n\) choose a real matrix \(K_n\) whose \(j\)-th row belongs to \(\Gamma^*\) and differs from \(n e_j\) by \(O_\Gamma(1)\), by rounding in a fixed reciprocal basis. Then \(K_n/n\to I\), and \(K_nx\) defines a periodic fast phase modulo \(2\pi\). Use
\[
                A_n(x)=a(x,K_nx),\qquad U_n=A_n-1 .
\]
These are binary and have the required periods. In particular
\[
                 K_n^{\mathsf T} m/n\ \longrightarrow\ m
                         \quad(m\in\mathbb Z^3).
\]
The normalizations of \(L^2\) in this section are probability measure on each period cell.

We need one fact about evaluating \(U\) on the graph. For every trigonometric polynomial \(B(x,y)\) on the product of the original period torus with the fast torus,
\[
           \|U_n-B(x,K_nx)\|_{L^2(\text{cell})}
                            \longrightarrow \|U-B\|_{L^2(x,y)}.     \tag{C58}
\]
First, the integral average of a continuous function on the product torus evaluated along the graph converges to its product average. For characters this follows by orthogonality and \(K_n^{\mathsf T}m\to\infty\) in norm for nonzero \(m\). Uniform approximation by trigonometric polynomials follows by convolution with products of the kernels of LAMELLA §3, whose mass outside each neighborhood of zero tends to zero by their geometric sum formula. The averaging also holds for a product of a bounded measurable function of \(x\) and a bounded function of \(y\) continuous except on finitely many planes, such as a box indicator times a character. Approximate the first in cell \(L^1\) by bounded trigonometric polynomials and the second in torus \(L^1\) by bounded continuous functions. For the errors note that the marginal law of \(K_nx\) for uniform \(x\) in the cell is exactly uniform on the fast torus for large \(n\), since \(K_n\) has full rank and every nonconstant character has zero mean. The approximation of bounded measurable functions also follows from the \(L^2\) Fourier expansion and the same convolution kernels.

For fixed \(l\), round \(s(x)\) down to multiples of \(1/l\), and also up, clamping at 1. The two resulting step profiles bound \(U\) on the product and on every graph. Their mean difference tends on the graphs to the product mean difference, at most \(3\delta/l\) since the volume fraction is \(s^3\). Thus by the squared norm expansion (or by the Lipschitz bound for \(|u-B|^2\) on \(0\le u\le\delta\)), the result for these step profiles implies (C58) upon sending \(l\to\infty\). This reasoning avoids an unjustified use of representative values of a general product \(L^2\) function on a graph.

## 4. Compression of the effective dielectric

Use the product space \(L^2(\mathbb R^3_x\times\mathbb T^3_y;\mathbb C^3)\), with ordinary \(x\) measure and probability \(y\) measure here. Denote constant insertion in \(y\) by \(J\), averaging by \(J^*\). Define \(\boldsymbol\Pi\) by the longitudinal projection \(\Pi(m)\) on each fast index \(m\ne0\) and by \(\Pi\) in \(x\) on index 0. For a transverse \(v(x)\) take
\[
                        Z=(I+\boldsymbol\Pi U)^{-1}Jv .
\]
Set \(v_0=J^*Z\). The nonzero fast modes of the equation give \(Z(x,\cdot)=Z_{s(x)}(v_0(x))\) by the definition in §2 and the bound \(\delta<1\). Thus
\[
               J^*(a Z)=A v_0,\qquad
         v_0+\Pi(A-I)v_0=v,\qquad v_0=J_A v.
\]
In particular
\[
              M_A=P J^* a(I+\boldsymbol\Pi U)^{-1} J P .           \tag{C59}
\]

To verify (C56) it remains to pass from the physical geometric series to this one. Both converge in operator norm with tails bounded by \(3\delta^j\) when retaining terms of order less than \(j\) in the inverse. Fix the input and test cutoff \(R\). For a fixed finite word of multiplications by \(U_n\) and projections \(\Pi\) between cutoffs, its limit in operator norm is the corresponding product-space word between \(J P_R\) and \(P_R J^*\), with \(U,\boldsymbol\Pi\) in their places. We give details since uniform approximation of the binary multiplier by polynomials is unavailable.

First consider a finite word in which each multiplication is already by a trigonometric polynomial evaluated on the graph, with possibly different polynomials at different positions. Starting from a low input, each partial product is a finite sum of vectors
\[
                     e^{i K_n^{\mathsf T}m\cdot x} u_{m,n}(x).
\]
Each \(u_{m,n}\) has ordinary Fourier support in a fixed bounded ball determined by the slow frequencies of the preceding polynomials and \(R\). The sum of their \(L^2(\mathbb R^3)\) norms is bounded by a fixed constant times the input norm, by multiplying sums of absolute coefficients and using contraction of projections. For \(\Pi\), the action on the bounded Fourier ball of the \(m\)-th term is the multiplier \(\Pi(\xi+K_n^{\mathsf T}m)\). This converges uniformly there to \(\Pi(m)\) if \(m\ne0\), and equals \(\Pi(\xi)\) if \(m=0\). Nonzero total fast shifts are removed by the final cutoff for all large \(n\). These facts give the stated word limit in operator norm for polynomials.

For the approximation, a periodic multiplier \(f\) and a function \(u\) supported in a fixed frequency ball of radius \(B\) satisfy
\[
 \|f u\|_{L^2(\mathbb R^3)}\le
        \sqrt{N_B}\|f\|_{L^2(\text{cell})}\|u\|_{L^2(\mathbb R^3)},\quad
 N_B=\sup_\xi\#\{q\in\Gamma^*:|\xi+q|\le B\}<\infty .
\]
For a polynomial \(f\) use Cauchy–Schwarz with at most \(N_B\) terms at each frequency and then integrate and sum the squares. Approximate in cell \(L^2\) to get the general bound, with almost everywhere identification by a subsequence. Multiplication of \(u\) by any unit-modulus exponential outside this inequality does not change the norm. On the product space one may use the estimate at each \(y\) on a single term \(e^{im\cdot y}u_m(x)\), integrate the squares in \(y\), then sum the finitely many norms.

Replace the multiplications by polynomials successively **starting at the input**. At each replacement the input to that multiplication is the finite sum just described, in the physical case or with a bounded slow frequency ball on each of finitely many fast modes in the product case. The norm and bandwidth constants depend only on previously fixed polynomials. Subsequent unreplaced operators have norms at most one. Approximate \(U\) to arbitrary precision in product-cell \(L^2\) by a polynomial \(B\). The preceding estimate and (C58) bound the change in operator norm at this replacement by a fixed constant times that precision in the product space and in the limit superior for physical space. The choice of precision may depend on **previous** constants. This proves the finite word limit by summing arbitrarily small errors. The prefactor \(a=1+U\) in (C59) can be split into two such words. Removing the geometric truncation proves (C56).

## 5. Conclusion

By §1, all sufficiently large \(n\) have no electric spectral point in \(I_0\), hence no magnetic point there by the nonzero spectral equivalence of NOTES §2. The positive points on both sides follow by (L55)'s plane-wave argument. Let the inner intervals increase to the original gap. By monotonicity and continuity of relative width the binary supremum is at least the width of that gap. The reverse comparison is inclusion. This proves Theorem 55 without requiring an optimal medium, a rationally oriented original lattice, or an infinite sequence of scales within a single example. Each \(A_n\) uses a finite \(n\). A cell with physical basis \(B\) has basis \(\sqrt{\lambda_{\rm mid}}B/(2\pi)\) in the requested units with the new gap centre.

## 6. Checks

**Numerical.** In [cubic_binary.py](scripts/cubic_binary.py) the electrostatic cell calculation used three Fourier cutoffs for cube inclusions at eleven side fractions and \(\delta=.43\). It tested the split field, minimum energy, scalar tensor and endpoint bounds. At half side length the last diagonal coefficient was about 1.04955. A transverse spectral comparison with fixed fast Fourier cutoff and oblique frequency rounding reduced the low eigenvalue error from about .00118 at separation 4 to .0000091 at 170. A two-variable Fourier model with a slowly varying volume fraction reduced the projected error to .00000182 at separation 1024. This tests the word argument at fixed finite truncation. The script also checks a graph average and the norm of a multiplier on low inputs. The transfer and lift inequalities were checked in shell_comparison.py. See also maxwell_mixture.py. These are numerical comparisons of operators and eigenvalues, with no numerical certificate of a complete gap.

**Limitation.** The cubic-cell reduction establishes equality of suprema at fixed contrast. It gives neither an unrestricted upper exponent nor a bound on the number of microscopic cells in terms of contrast alone. A one-direction binary layering would generally give unequal longitudinal and transverse effective values.
