# A local count at every width

**Proved.** In a fixed energy octave the number of gaps of relative width \(\ge w\) is \(O(\epsilon^2/w^2)\), without a logarithm. Combining this with the global estimate of [sectors.md](sectors.md) gives an \(O(\epsilon^2\log\log(2/\epsilon))\) bound for the sum of the squared widths in that octave. The local estimate uses the finite compression and second trace variation ideas of the supplied `wg2-upper/quadratic.md`. In place of its approximation at complex infinity we apply the determinant argument of [transmission.md](transmission.md) on a fixed disk. For TE the original scalar form gives a quadratic family on a fixed finite list of momenta. All assertions through §5 are **proved**.

## 1. Statement

For any \(0<\delta\le1/2\), put \(\epsilon=\delta/(2+\delta)\), \(\ell=\log_2(2/\epsilon)\). Use one medium and choose one of the spectra TM, TE or the union. Take the relative widths \(w_i\) for gaps with midpoints in \([E_0,2E_0]\) for any \(E_0>0\).

**Theorem Q.** We have
\[
         \#\{i:w_i\ge w\}\le 2^{220}\epsilon^2/w^2
             \quad(w>0),\qquad
         \sum_i w_i^2\le 2^{3000}\epsilon^2\log_2\ell .
                                                                    \tag{Q1}
\]
The local count has no width threshold. In the range of (K1) one can take the smaller of the two counting estimates.

## 2. A determinant estimate for a quadratic pencil

Let \(D,V_0\) be real diagonal matrices of size \(m\), with entries \(v_i\) of \(V_0\) satisfying \(|v_i|\le4\). Use Hermitian \(B_j\) of norm \(\le\kappa\), and put
\[
    A(x)=D+2xV_0+x^2 I+B(x),\qquad B(x)=B_0+xB_1+x^2 B_2.
\]
Write \(\|\cdot\|_2\) for the ordinary Hilbert–Schmidt norm. For every \(S\ge0\),
\[
       \int_{-1/2}^{1/2}\|[V_0,\exp(-iSA(x))]\|_2^2\,dx
                                   \le 2^{54}\kappa^2 S m .     \tag{Q2}
\]
The case \(\kappa=0\) is immediate. Drop \(x^2 I\) as it only affects the evolution by a scalar phase. At a cut \(\mu\in[-4,4]\) take \(P\) selecting \(v_i>\mu\), \(Q=1-P\), and write \(L_i=|v_i-\mu|\). First remove from each \(B_j\) the rows and columns with \(L_i<g=2^{24}\kappa\). If there are \(n_g\) such indices, the trace norm cost for \(B(x)\) is at most \(6\kappa n_g\) on the real interval, since deleting the rows and then the remaining columns costs at most \(\kappa n_g\) each per coefficient. The change of the evolution \(U\) costs at most \(6\kappa S n_g\) in trace norm by variation of constants between unitaries. Thus
\(\|QUP\|_2^2+\|PUQ\|_2^2\) changes by at most \(24\kappa S n_g\), by pairing each difference with contractions. After integrating over \(\mu\) this error is at most \(48\kappa Sgm\).

For the remaining indices apply the argument of transmission.md §2 with
\[
    R=1,\quad A(\zeta)=D+2\zeta V_0+B(\zeta),\quad
    b_{ij}=\kappa^{-1}\sum_{j'=0}^2 |(B_{j'})_{ij}|,\qquad
    \Omega=\sum_{i\in Q,j\in P}\frac{b_{ij}^2}{v_j-v_i}.
\]
Here the letter \(R\) denotes the radius of the half disk and \(\kappa\) takes the place of \(\epsilon\) in that proof. For \(\zeta=x+iy\) with \(|\zeta|\le1,\ y\ge0\) we have
\[
        \|B(\zeta)\|\le3\kappa,\quad
        \operatorname{Im}B(\zeta)=y(B_1+2x B_2),\qquad
        |(\operatorname{Im}B(\zeta))_{ij}|\le3y\kappa b_{ij}.
\]
Thus (T3) holds with scalar \(2y\mu\), with \(yL\) in place of \(yL/4\), and with \(b_{ij}\) in place of \(|V_{ij}|\). The cross blocks of \(A(\zeta)\) have norm \(\le3\kappa\), entries bounded by \(\kappa b_{ij}\). These are all the bounds used to prove (T4)–(T6), since \(y\le1\) and now \(a_0=R/8=1/8\) in (T5). In particular no norm bound on the matrix of absolute values \(b_{ij}\) is needed. The same harmonic measure estimate on the rescaled half disk gives
\[
   \int_{-1/2}^{1/2}(\|QUP\|_2^2+\|PUQ\|_2^2)\,dx
                         \le2^{42}\kappa^2 S\,\Omega
\]
after the deletion, since the deleted labels are decoupled. Integrating the right side in \(\mu\) cancels the denominator for each pair, with a possible reduction from the deletion. In particular \(\int\Omega\,d\mu\le9m\) by Cauchy–Schwarz on the coefficients. For the full evolution the integrated crossing counts each squared entry \(|U_{ij}|^2\) with weight \(|v_i-v_j|\). Use \(|v_i-v_j|^2\le8|v_i-v_j|\) and add back the deletion cost to obtain (Q2).

## 3. The two physical compressions

Use [NOTES.md](NOTES.md) §2 with \(\lambda_0=E_0\). We work with normalized energies \(E\) and normalized spectrum \(\Sigma\). Assume \(\epsilon<2^{-50}\). Fix the momentum list \(p=k+q,\ q\in\Gamma,\ |p|\le4\) at each \(k\) in a reciprocal cell. Its cardinality \(m=m(k)\) satisfies \(\int m\,dk=16\pi\). At real shifts \(|x|\le1/2\) let \(\xi=p+x{\bf e}_1\), let \(D_x\) be diagonal with entries \(|\xi|^2\) and let \(J_x\) multiply a scalar by the column \(\xi\) on the list. Denote compression by a subscript \(c\). Use the matrices
\[
 A(x)=
 \begin{cases}
     \rho_c^{-1/2}D_x\rho_c^{-1/2}, &\mathrm{TM},\\
     J_x^*(\rho^{-1})_c J_x, &\mathrm{TE},
 \end{cases}
 \qquad \rho=1+\epsilon V .
\]
In the second line the inverse is taken before compression. These have the form of (Q2) with \(D=D_0,\ V_0=\operatorname{diag}(p_1)\), and \(\kappa=2^{10}\epsilon\). Indeed \(\|\rho_c^{-1/2}-I\|,\ \|\rho^{-1}-I\|\le2\epsilon\). The coefficients of \(D_x\) have norms at most \(16,8,1\), and those of \(J_x\) at most \(4,1\). In particular
\[
       \|A-D_x\|\le3\kappa,\qquad
         \|A'-D_x'\|,\ \|A''-2I\|\le 2\kappa .                    \tag{Q3}
\]

For \(t\ge2^{50}\epsilon^2\) set
\[
          G_t=\{E\in[1/2,4]:\operatorname{dist}(E,\Sigma)>8t\}.
\]
For any \(E\in G_t\), either applicable compression at any \(k,x\) has distance at least \(t\) from \(E\) in spectrum.

* In TM the full mass pencil at \(E\) has lower norm bound \(8(1-\epsilon)t\), as in (3) of NOTES.md. On the complementary labels \(|\xi|\ge3.5\), so the diagonal compression of the pencil there has inverse norm \(\le1\). The off-diagonal block costs at most \(4\epsilon\). Extend a test vector by the high vector canceling the residual on that block. The feedback costs at most \(16\epsilon^2\), so the lower bound on the compressed pencil is at least \(8(1-\epsilon)t-16\epsilon^2\). The congruence costs at most a factor \(1+\epsilon\) in the denominator.
* In TE use the form on scalar functions before reversing the product. On the high labels change variables by writing the scalar as \(|\xi|^{-1}v\), \(v\) in ordinary square-summable coordinates. This parametrizes the full high form domain. With \(J\) the isometry there given by \(\xi/|\xi|\), the high block of the form minus \(E\) is
\[
                  J^*\rho^{-1}J-E|\xi|^{-2}\ge\tfrac12 I .
\]
  The cross block has norm at most \(4.5\cdot2\epsilon\) since the identity part vanishes. Extend the low vector by canceling the high form output as above. This gives feedback of norm at most \(200\epsilon^2\). The extended vector is in the operator domain since the residual form is now represented by an \(L^2\) vector on the low list. Its norm before applying the operator is at least that of the low vector, which proves the claim by the spectral distance bound.

In the union case we can use either matrix. It suffices to use one choice throughout.


## 4. The second trace variation

At \(E\in G_t\) let \(P={\bf1}_{(-\infty,E)}(A(x))\), and put
\[
      p_E(x)=\operatorname{tr} P(A(x)-E),\qquad n=\operatorname{tr} P .
\]
The dependence on \(k\) is suppressed. In an orthonormal eigenbasis of \(A(x)\) with eigenvalues \(\lambda_j\), write \(j\sim l\) if the eigenvalues strictly straddle \(E\), counting both orders. Then
\[
      p_E'=\operatorname{tr} P A',\qquad
      p_E''=\operatorname{tr}P A''-
              \sum_{j\sim l}\frac{|A'_{jl}|^2}{|\lambda_j-\lambda_l|}.
                                                                    \tag{Q4}
\]
For instance \(P\) is smooth in \(x\) by integrating the matrix \((z-A(x))^{-1}\) around the circle with diameter \([-1,E]\) and dividing by \(2\pi i\). The formula follows by diagonalizing and using the geometric series for the scalar integral on either side of the circle. Differentiation of \(P^2=P\) makes \(P'\) off-diagonal relative to \(P\), and differentiation of \(AP=PA\) gives \(P'_{jl}= -A'_{jl}/|\lambda_j-\lambda_l|\) for \(j\sim l\). This proves (Q4) including for repeated eigenvalues. The spectral sums are basis independent and measurable. In particular one can order the eigenvalues by the finite variational principle and construct eigenspaces by elimination with measurable pivot choices.

Define
\[
            \mathcal F(k,x,E)=\sum_{j\sim l}
                         \frac{|(V_0)_{jl}|^2}{|\lambda_j-\lambda_l|}.
\]
By \(D_x'=2(V_0+xI)\), (Q3) and the separation \(\ge2t\) in every summand,
\[
         p_E''\ge2n-2\kappa m-8\mathcal F-4\kappa^2 m/t .        \tag{Q5}
\]
We have the two integral bounds at each \(x\),
\[
        \int n\,dk\ge\pi/4,\qquad
        \left|\int p_E'\,dk\right|\le 2^{10}\pi\kappa .           \tag{Q6}
\]
Indeed the subspace of free labels with \(|\xi|\le1/2\) lies in the list and has Rayleigh quotients below \(E\) by (Q3). For the derivative, first replace \(A'\) by \(D_x'\) at cost \(2\kappa m\). The diagonal of \(P\) in the original basis at each \(\xi\) differs from \({\bf1}_{|\xi|^2<E}\) by at most
\[
                     \min\{1,9\kappa^2/(|\xi|^2-E)^2\}.
\]
To see this, expand that basis vector in the eigenbasis and use the squared residual bound \(9\kappa^2\) at its free energy. The error multiplied by \(\|D_x'\|\le9\) integrates in \(k\) and the sum of labels to at most \(9\pi\cdot12\kappa\), by radial integration and extending the integral in \(|\xi|^2-E\) to the whole line. The free derivative trace integrates to zero by oddness since all \(|\xi|^2<E\) occur in the list. This proves (Q6).

Integrate (Q5) over \(k\) and \([-1/2,1/2]\) in \(x\). The error plus the two boundary terms are bounded by
\[
                 \pi(2^{11}\kappa+32\kappa+64\kappa^2/t)<\pi/4 .
\]
In particular
\[
                   \iint\mathcal F(k,x,E)\,dk\,dx\ge\pi/32.       \tag{Q7}
\]

## 5. Counting and summing

Integrating in \(E\) over \(G_t\), the straddling indicator divided by the separation has integral at most one and vanishes if the separation is less than \(2t\). For \(|z|\ge2t\),
\[
            t\int_0^{1/t} 2(1-\cos(Sz))\,dS\ge1 .
\]
Thus the integral of \(\mathcal F\) in \(E\) is bounded by the same time average, with normalized measure \(t\,dS\), of \(\|[V_0,e^{-iSA(x)}]\|_2^2\) by expanding in the eigenbasis. Use (Q2), \(\int m\,dk=16\pi\), and (Q7) to get
\[
                         |G_t|\le2^{160}\epsilon^2/t .            \tag{Q8}
\]
This holds also when \(t<2^{50}\epsilon^2\) by the length of the interval. For \(\epsilon\ge2^{-50}\) it follows by that same bound for \(t\le1\) and by emptiness for \(t>1\), since \(0\in\Sigma\).

Take \(t=w/64\). If \(w_i\ge w\), the middle half of the scaled gap lies in \(G_t\) and has length \(\ge w/2\), since its scaled midpoint belongs to \([1,2]\). All such gaps lie in \([1/2,4]\) by (3) of NOTES.md. Disjointness and (Q8) prove the first estimate in (Q1).

For the second estimate, \(\sum w_i\le4\) by this same interval bound. The contribution of \(w_i<\epsilon^2\) is therefore \(\le4\epsilon^2\). For the rest use dyadic groups \(u\le w_i<2u\), \(u=2^j\epsilon^2,\ j=0,1,\ldots\). Each costs at most \(2^{222}\epsilon^2\) by the first estimate. For \(\epsilon>2^{-2000000}\) there are at most \(4000001\) nonempty groups since \(w_i\le\delta\). For smaller \(\epsilon\) put \(J=\lceil2200+4\log_2\ell\rceil\). Use the group bound for \(j<J\), with \(J\le2240\log_2\ell\). For \(j\ge J\) use (K1) at \(t=2^{-14}u\), which is in range whenever the group is occupied, since \(u\le\delta\le3\epsilon\). The total for these groups is at most
\[
                    2^{1844}\epsilon^2\ell^4
                              \sum_{j\ge J} 2^{-j}\le\epsilon^2 .
\]
This proves (Q1).

## 6. Checks and scope

**Numerical.** [velocity.py](scripts/velocity.py) tests complex and real shifts in small quadratic pencils, including cut summation, trace norm deletion and the normalized determinant. It also tests the compressed TM and TE pencils against a high block, both trace variations, separated phases, the integral estimate and the dyadic sizes ([output](output/velocity.txt)). See also the determinant tests in transmission.md.

**Limitation.** Summing the first part of (Q1) alone would lose a logarithm of contrast. Invoking (K1) leaves only a logarithm of that logarithm. Neither bound by itself gives a finite count for arbitrarily small positive widths over the full positive axis.

