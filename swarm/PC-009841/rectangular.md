# A harmonic expansion after fixing one direction

**Proved analytically, including the evaluation algorithm.** We give exact finite identities for the next extension of [continuation.md](continuation.md). The estimate on the error from dropping high harmonics is in [secondstep.md](secondstep.md).

Use $h$ spatial modes split into a top line $y$ and its complex orthogonal complement of dimension $B=h-1\ge2$. In an $n$-photon density matrix or observable $M$ let $M_{rs}$ be its block from $s$ to $r$ bulk photons. Its leading-mode ket and bra counts are $n-r,n-s$. In this file the word bulk refers to the $B$-dimensional complement. Use the usual symmetric-power normalization, with $D_r(B)=\binom{r+B-1}r$.

## 1. Orthogonal decomposition of unequal blocks

Write $\mathcal L_{ab}=\operatorname{Hom}(\operatorname{Sym}^b\mathbb C^B,\operatorname{Sym}^a\mathbb C^B)$ with its Hilbert–Schmidt inner product. Define a lift $E:\mathcal L_{ab}\to\mathcal L_{a+1,b+1}$ by
\[
            E X=\frac{\sum_i a_i^\dagger X a_i}{\sqrt{(a+1)(b+1)}}
\]
where $a_i$ with a subscript is a bulk annihilator. Use $E^l$ for the successive lifts, $(E^*)^l$ for their adjoint in the reverse order. Each lift is an operator-norm contraction since $v\mapsto (a_i v)_i/\sqrt j$ on the $j$-particle sector is an isometry. The adjoint is a trace-norm contraction. Let $\mathcal H_{ab}=\ker E^*$ at level $a,b$, taking the full space if either index is zero. These are the harmonic tensors. For $X\in\mathcal H_{ab}$,
\[
       (E^*)^l E^l X=\lambda_{ab}(l)X,\qquad
       \lambda_{ab}(l)=\frac{l!\,(B+a+b)_l}{(a+1)_l(b+1)_l},       \tag{1}
\]
with rising factorials. To verify this, omit the square-root normalizations and use the commutator of lowering with raising equal to $B+a+b$ on level $a,b$, by the canonical commutation relations. Lowering once after $l$ unnormalized lifts multiplies the $(l-1)$-fold lift by $l(B+a+b+l-1)$. Restoring normalizations and iterating gives (1). The lift is injective by the same commutator since $B+a+b>0$.

Thus $\mathcal L_{rs}$ splits orthogonally into $E^{r-a}\mathcal H_{ab}$ with $r-a=s-b\ge0$, by iterating image plus kernel and using (1). These are inequivalent irreducibles indexed by the pair $a,b$, with highest weight $(a,0,\ldots,0,-b)$, by the harmonic polynomial proof in Section 2 of [adaptive.md](adaptive.md) or Section 1 of harmonics.md. In particular only swapped labels can pair in an invariant bilinear functional. Here the equivalence with polynomials follows by the coherent kernel in two vectors, setting the two vectors equal and treating the coordinates and their conjugates as formal independent variables. The unnormalized lift is multiplication by squared norm in the factorial normalization.

For an integer $d_0\ge0$, use $M^\sharp$ for the matrix with each block projected onto labels $a+b\le d_0$. In each one the contribution for $l=r-a=s-b$ is
\[
    \lambda_{ab}(l)^{-1} E^l
          \operatorname{proj}_{\mathcal H_{ab}}(E^*)^l M_{rs}.   \tag{2}
\]
This is a single common harmonic cutoff on $U(B)$, irrespective of bulk number. In particular for a density matrix $\tau$ set
\[
    L(V)=D_n(h)\operatorname{tr}(M V\tau V^\dagger),\qquad
    L^\sharp(V)=D_n(h)\operatorname{tr}(M^\sharp V\tau V^\dagger)
\]
where $V$ acts on the bulk through its Fock representation, fixing the leading mode. When $M$ is a positive observable, $L\ge0$. Then
\[
          |L^\sharp(V)|\le C_{d_0} m^{2d_0+2}\int L(W)\,dW        \tag{3}
\]
for $B\le m$. Indeed projection onto a label is convolution against its character times its dimension by Schur orthogonality, for example by averaging the conjugation representation on each matrix block. The absolute character is at most the dimension, at most $D_a(B)D_b(B)$ for that pair. Summing the squares over the finite labels proves (3). This controls exceptional data with the correct first-moment weighting, even when the projected observable is signed.

A second bound will be useful. Suppose $M$ is positive and
\[
               \operatorname{tr} M_{rr}\le C_0 D_r(B)/D_n(h)
                                      \qquad(0\le r\le n).
\]
For $n\le m^2$ we have
\[
                    \|M^\sharp\|_{\rm op}\le
                          m^{O_{d_0}(1)} C_0/D_n(h).             \tag{4}
\]
Positivity gives $\|M_{rs}\|_1\le(\operatorname{tr}M_{rr}\operatorname{tr}M_{ss})^{1/2}$ by factoring through $M^{1/2}$. In (2) take the trace-norm bound after adjoint lifts, then the Hilbert–Schmidt projection and operator-norm bound after lifts. The divisor $\lambda_{ab}(l)$ differs from $\sqrt{D_r(B)D_s(B)}$ by factors at most polynomial in $m$ in both directions, by cancellation of factorials with fixed shifts. Summing over labels and blocks gives (4).

## 2. The color transform in a fixed pair of blocks

Group two copies into colors as in [residual.md](residual.md). Let $r+s=r'+s'=2N$ with all four numbers between zero and $n$. Define $F_{rr'}(T)$ as the trace against $M^{\otimes2}$ with top ket counts $n-r,n-s$, bra counts $n-r',n-s'$, and bulk operator $\Gamma_{2N}(T)$, where $T$ is a two by two color matrix. Thus the trace uses $M_{r'r}\otimes M_{s's}$ and the bulk component from $(r',s')$ to $(r,s)$. Write $F^\sharp_{rr'}$ for the same construction with $M^\sharp$. These definitions do not sum or weight the top counts.

For $T=\left(\begin{smallmatrix}1&u\\v&1\end{smallmatrix}\right)$ the transform has the exact expansion
\[
 \begin{split}
 F_{rr'}(T)
    &=\sum_{\substack{a-b=r-r'\\ a\le r,\ b\le s\\ a,b\ge0}}
             c_{ab} u^a v^b\,
                      G_{r-a,s-b,B+a+b}(uv),\\
 G_{x,y,B'}(t)
    &=\sum_{l\ge0}\frac{x^{\underline l} y^{\underline l}}
                              {l!(B')_l}\,t^l.                   \tag{5}
 \end{split}
\]
The underlined powers are falling factorials. The expansion for $F^\sharp_{rr'}$ retains **exactly** the terms $a+b\le d_0$. Thus the Taylor coefficients of the difference vanish through total degree $d_0$. On arbitrary matrices multiply by $T_{11}^r T_{22}^s$ and take $u=T_{12}/T_{11}$ and $v=T_{21}/T_{22}$, extending polynomially at zeros. Cross terms between retained and omitted labels are identically zero.

To verify (5), the coefficient of $u^i v^j$ with $i-j=r-r'$ is
\[
       \sqrt{\binom r i\binom{s'}i\binom s j\binom{r'}j}
      \operatorname{tr}\left[((E^*)^{r-i}M_{r'r})
                                 ((E^*)^{s-j}M_{s's})\right].     \tag{6}
\]
This follows by selecting how many particles change colors. More explicitly on coherent outer products in each block, adjoint lift contracts one ket and one bra index with the corresponding scalar inner product. The remaining $i,j$ indices are contracted across the copies. The same expressions result from the kernel of $\Gamma(T)$ by expanding the four exponentials of the source pairings and multiplying by $\sqrt{r!s!r'!s'!}$. Coherent outer products span both block spaces, proving (6).

Only $\mathcal H_{ba}$ in the first and $\mathcal H_{ab}$ in the second can pair at any given matching labels by the orthogonality of Section 1. Their first possible entry is $i=a,j=b$. At $i=a+l,j=b+l$ the trace factor relative to this first entry is $1/\lambda_{ab}(l)$. Indeed each reduced tensor is its level-zero projection in that ladder lifted $l$ times and divided by $\lambda_{ab}(l)$, because applying $(E^*)^l$ to it gives the level-zero tensor. Their paired lifts add a single factor $\lambda_{ab}(l)$. The ratio of the binomial prefactors in (6) is
\[
         \frac{(r-a)^{\underline l}(s-b)^{\underline l}}
                     {(a+1)_l(b+1)_l}.
\]
Multiplying proves (5) with $c_{ab}$ the first entry from those two labels. This computation also applies if that entry vanishes, by linearity. The special function $G$ is the **flat two-color trace** on $B'$ modes with counts $x,y$, divided by $D_x(B')D_y(B')$. This is (6) at equal blocks and flat marginals, since $l$-particle reductions of a normalized flat state are flat by invariance and have paired trace $1/D_l(B')$.

## 3. A uniform estimate on the flat trace

Suppose $x,y,B'$ are all comparable to $m$. Uniformly for complex $t$ in a fixed small disk,
\[
           G_{x,y,B'}(t)=d(t)\exp[(xy/B')t+O(m|t|^2)]             \tag{7}
\]
with $d$ analytic, $d(0)=1$ and uniformly bounded with bounded derivatives on a smaller disk. One can take an analytic remainder in the exponent. Indeed the unnormalized series is the coefficient of $z_1^x z_2^y$ in
\[
            [(1-z_1)(1-z_2)-t z_1z_2]^{-B'} .
\]
The saddle at zero tilt has $z_1=x/(B'+x),z_2=y/(B'+y)$ with independent geometric occupations. The analytic saddle argument of (3) of harmonics.md applies verbatim with these possibly unequal means and tilt variable $t$. The linear term in the optimized exponent is its explicit partial derivative, $B'z_1 z_2/((1-z_1)(1-z_2))=xy/B'$, proving (7).

We will also use a bound away from diagonal color matrices. Suppose $x-y=O(m^{0.74})$, and $T$ differs in norm by $O(m^{-0.26})$ from a unitary color matrix $U_0$ with off-diagonal modulus at least $(\log m)^{-20}$. Then
\[
        |T_{11}^x T_{22}^y G_{x,y,B'}(T_{12}T_{21}/(T_{11}T_{22}))|
                            \le \exp(-c m/(\log m)^{40})           \tag{8}
\]
with polynomial interpretation at zero. In coefficient extraction use both radii $z=(x+y)/(2B'+x+y)$. At one site the trace of $\Gamma(z\,\operatorname{diag}(e^{i\phi_i})U_0)$ is bounded in modulus by $(1-z)^{-2}$ with a relative loss at least $c(\log m)^{-40}$. In fact for the number-one state $(1,0)$ its diagonal matrix element loses at least a constant times the squared off-diagonal modulus, and all other diagonal contributions satisfy the triangle bound. The perturbation is smaller by the uniform trace derivative bound at fixed radius below one. Raise to the power $B'$. The equal-radius cost after normalization is $e^{O(\log m+(x-y)^2/m)}$ by Stirling and Taylor expansion, proving (8).


## 4. Evaluating the projected weight in polynomial time

Use this construction within the clicked $h$-plane at fixed even total $n\le m^2$. Take $M$ equal to the all-click projector divided by $\binom{n-1}{h-1}$ in the $n$ sector. Take $\tau$ the unnormalized pair projector in that sector with pair matrix $D_S=(RR^t)_{SS}$ in the observed basis. Its trace is $g_{n/2}$. For a specified leading line we want
\[
                 \frac{D_n(h)}{G_{n/2}}\operatorname{tr}
                                      (M^\sharp \tau) .          \tag{9}
\]
So this is the approximation to the whole likelihood, already including the plane weighting. The same operation works in arbitrary coordinates in the bulk. It depends on the leading line only, since every lift and trace is equivariant. A number-state phase from a change of the top phase cancels between the two operators.

By (2), pair the reductions of the two blocks after projecting in dimensions with $a+b\le d_0$, and divide by $\lambda_{ab}(l)$. Each small projection is a fixed-degree matrix operation. To compute the individual entries of $(E^*)^l M_{rs}$ at occupations $\gamma,\delta$ of totals $a,b$, remove $a$ ket and $b$ bra particles by the monomials $a^\gamma$ and $(a^\dagger)^\delta$ and trace the remaining equal sector. The factor relating this trace to the desired entry is
\[
           \sqrt{\frac{r!\,s!\,\gamma!\,\delta!}
                              {(l!)^2 a!\,b!}}
\]
in the sense that **the trace equals this factor times the entry**. Indeed the entry in the adjoint lift uses $l!/\nu!$ ordered contraction counts for each remaining occupation $\nu$ of total $l$, divided by $\sqrt{(r!/a!)(s!/b!)}$. The two ladder factors in that sum are $\sqrt{(\nu+\gamma)!/\gamma!}$ and $\sqrt{(\nu+\delta)!/\delta!}$. The trace with removed particles uses $\sqrt{(\nu+\gamma)!(\nu+\delta)!}/\nu!$. This proves the factor, with factorials of multi-indices interpreted as products. The same formula applies to $\tau$.

Such traces in both cases require at most a polynomial number of derivatives of **fixed** order. Here are details of inserting the leading number matrix unit. In a trace of the full $n$-sector state, one needs the operator $|n-s\rangle\langle n-r|$ on the leading mode times the normally ordered monomial $(a^\dagger)^\delta a^\gamma$ on the bulk. To realize the top unit choose nonnegative $c,e$ with $c-e=r-s$ and $\min(c,e)=0$. Insert $(a_y^\dagger)^c\, u^{N_y}\, a_y^e$ and take the coefficient at $u^{n-r-e}$. This gives exactly that unit times the explicit factor $\sqrt{(n-r)!(n-s)!}/(n-r-e)!$. Both exponents $c,e$ are at most $d_0$, and the remaining exponent is nonnegative. Thus the two monomials together have equal numbers of creations and annihilations, of bounded total degree.

The needed generating operator is obtained from
\[
                  \Gamma\left(t I+(u-t)yy^\dagger+
                                \sum_{j=1}^b v_j x_j z_j^\dagger\right)
                                                                    \tag{10}
\]
where $b$ here is the number of paired insertions, at most $2d_0$, and $x_j,z_j$ are the desired creation and annihilation directions. Differentiate once in each $v_j$ at zero. The coherent kernel shows that this gives the product of all creations on the left and annihilations on the right of the unperturbed operator. Extract the coefficient of $u^{n-r-e} t^l$, and take the trace. This enforces the prescribed numbers automatically. Powers of $t,u$ and all $v_j$ together have total degree $n$ in the resulting term.

For $\tau$, the trace with $\Gamma(A)$ is
\[
                  [z^{n/2}]\det(I-z D_S^\dagger A D_S A^t)^{-1/2}
\]
by the pair exponential overlap, since $\Gamma(A)$ maps its ket pair matrix to $A D_S A^t$. For $M$ use the all-positive trace and divide by the composition count. A useful formula for $A=tI+X\,\operatorname{diag}(b_j)\,Z^\dagger$ of rank update $l_1\le 2d_0+1$, including the leading direction with $b_1=u-t$, is
\[
     \operatorname{tr} P_{\rm click}\Gamma(A)
        =\mathcal W\prod_{i=1}^h
         \left(\frac{1}{1-t}
             \exp\left[\frac{(Xw)_i(\bar w Z^\dagger)_i}{1-t}\right]-1\right).
                                                                    \tag{11}
\]
Here $\mathcal W$ takes $w^\gamma\bar w^\nu$ to $\mathbf1_{\gamma=\nu}\gamma!\prod b_j^{\gamma_j}$ as a formal polynomial rule. To prove this, the coherent kernel of $\Gamma(A)$ is that of $e^{a^\dagger Xw}\Gamma(tI)e^{\bar w Z^\dagger a}$ averaged by this rule. The site trace in positive numbers gives the individual factors by the geometric sum, equivalently by (4) of displacement.md with independent creation and annihilation sources. The degree-$n$ part selects the $n$ sector, so the all-click projector without a specified number in (11) is sufficient.

The number of variables in (10)–(11) is bounded at fixed $d_0$, and we need order through $n$ (through $2n$ in formal Wick variables). The truncated polynomial arithmetic therefore costs polynomial time. To be explicit about precision, arbitrary occupations up to $n$ enter only through factorials, elementary square roots and series with denominators cleared by fixed polynomial powers of $(2n+2h)!$ and of input denominators. The number of summands before cancellation is at most exponential in a polynomial by the power and trace formulas. Absolute values of coefficients and their first derivatives on a bounded input ball are at most $2^{\operatorname{poly}(m)}$; the degree of the entry polynomials is $O(n+d_0)$ apart from the choice of coordinates. The fixed-degree harmonic projector can, for instance, be formed by iterating (1)–(2) from the lower labels and subtracting from the identity. This uses only the explicit rational normalization factors and square roots of positive factorials. These facts give polynomial bit precision for any specified inverse exponential additive accuracy. For a crude uniform implementation at fixed $d_0$ and $n\le m^2$ one can use $m^{100(d_0+1)}$ fractional bits for intermediate sums and roots at large sizes. The estimates follow also in orthonormal coordinates chosen after the leading direction is computed. A nearby unit direction admits a whole nearby orthonormal frame by rotating inside the span of the two directions. Equivariance permits this choice in the comparison, regardless of the initial choice of bulk basis.

