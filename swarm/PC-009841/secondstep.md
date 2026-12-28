# Polynomial sampling up to the fifth-order scale with power slack

**Proved with the first integer sign certificate via [window.md](window.md).** In (1) of [continuation.md](continuation.md) we can replace $1/4$ by **$1/5$**. More precisely, near any positive critical point, at
\[
                         (\Delta_m)_+=O(m^{-1/5-\xi}),\qquad \xi>0,
                                                                    \tag{1}
\]
there is a polynomial algorithm with Haar mean TV error tending to zero. For any such fixed sequence and fixed tolerances this gives the all-size existence statement by finite fallback. Here the proof of the large-size guarantee is asymptotic. The numerical cutoff for switching from a finite fallback in this second extension is not furnished by the shorter finite test in continuation.md.

The method keeps the full leading Takagi direction in the clicked coordinates, then uses a bounded number of harmonic degrees on the complement. We prove inverse polynomial accuracy of this evaluation in mean absolute error, and use the path and the local chain of [mixing.md](mixing.md). The proof is independent of the explicit shift calculation in Section 4 of [fifth.md](fifth.md). It uses the saddle bounds of [displacement.md](displacement.md), without needing the precise leading constant in the linear field.

## 1. Estimates on the retained data

It is enough to cover
\[
               m^{-0.255}\le \Delta_m\le C m^{-1/5-\xi},
                                                                    \tag{2}
\]
using continuation.md for smaller values. We can assume $0<\xi\le 1/100$ by decreasing it. Work on counts with $|n-k_{\rm act}s_{\rm phys}|+|h-m p_m|\le C'\sqrt{m\log m}$ as in that file. Any fixed inverse polynomial exceptional probability can be obtained by increasing $C'$. Use the notation of [residual.md](residual.md), in particular
\[
   D=D_n(h),\quad B=h-1,\quad d=D_1,\quad H=D_1+D_2,\qquad
      l_0=n-d,\quad H_N=N(1+N/B).
\]
The curvature $\eta$ there is comparable to $\Delta_m$. Now use
\[
          R=\lfloor m^{0.105}\sqrt H\rfloor,\qquad
          t=\xi/10,\quad R_c=m^t\sqrt H,\quad
                              \delta=m^{2t}\sqrt H/m.             \tag{3}
\]
In this file $t$ is a small fixed exponent outside generating functions.

For every fixed $A_0$ we can impose, at cost $O(m^{-A_0})$ in tilted plane probability,
\[
 \begin{split}
     \lambda_1-\lambda_2&\ge c\eta^2,\qquad l_0\asymp m\eta,\\
          H&\asymp m/\eta,\qquad \max_{i\ge2} b_i\le C\eta^{-2}.
 \end{split}                                                       \tag{4}
\]
We give the probability and range details for this slight strengthening of Section 1 of fifth.md. The estimates (5),(7),(11) of window.md hold with arbitrary polynomial accuracy since $\eta\gg(\log m/m)^{1/3}$. The Haar edge upper bound of Section 1 of [crossover.md](crossover.md) has the same accuracy, since it uses (5) there in window.md. Before transferring from a Haar $(h-1)$-plane to the tilted spectrum, use (4) of fifth.md on that **unweighted** plane. The entire coefficient proof of that formula uses just the preceding estimates with $m\eta^3/\log m\to\infty$. It requires no second-edge result for the tilted plane. In particular for each fixed $u>0$, at spectral argument $b_*e^{u\eta^2}$ the sum of the corresponding $b_i(1+b_i)$ is $O(m/\eta)$ with arbitrary polynomial accuracy. For the derivative squeeze in that proof, a fixed upper bound only uses a fixed finite number of nearby points, and the limiting derivative equivalents have the same probability bounds at each fixed tolerance. This argument applies also to the Haar planes with the bounded dimension shifts in the Schur calculation, since shifts of $O(1/m)$ in the limiting edge formulas are $o(\eta^2)$.

Now at the Schur cutoff $\sqrt{b_*+\epsilon\eta^2}$ of Section 1 of crossover.md, the squared inverse trace $\operatorname{tr}H_0^{-2}$ in that calculation is $O(m/\eta)$, by this unweighted estimate and the bounded singular values above and below of the Gaussian frame. In fact positive near-edge eigenvalues of the real compression have inverse gaps comparable with the squared-singular-value resolvent, and all other real eigenvalues contribute $O(m)$. Congruence by the frame changes the bounds by a constant by the variational characterization. Thus $\operatorname{tr}H_0^{-2}/m^2=O(1/(m\eta))$ even for $\eta$ slightly smaller than $m^{-1/4}$. The six-dimensional conditional Gaussian quadratic forms in crossover.md concentrate with arbitrary polynomial accuracy at any fixed tolerance. Diagonalize the real quadratic form and expand any even centered moment $2j$. Each index occurs at least twice and the result is at most $C_j(\operatorname{tr}H_0^{-2}/m^2)^j$ by the Gaussian moments, also for mixed entries by polarization. The frame norm event and the fixed-tolerance pilot norm and overlap events of Section 3 of [spectrum.md](spectrum.md) have exponential probability bounds by the Gaussian net and beta tails in that proof. Consequently the same uniform-pilot comparison and fixed strict inequality for the rotated tilted pilot in the Schur form give $\lambda_2\le b_*+\epsilon\eta^2$ with arbitrary polynomial accuracy. The top estimate and transfer by interlacing in fifth.md now give (4). All these uses can take fixed strictly separated constants, by taking finitely many tolerances in the proofs there.

It follows that
\[
 \begin{split}
   &R=O(m^{0.733}),\qquad R=o(m\eta),\qquad
            R^2/H\gg m\eta^4+\log m,\\
   &m\eta^3\delta=o(1),\quad
       m\eta^2\delta^2\log^C m=o(1),\quad
                       m\delta^3\log^{12}m=o(1).                 \tag{5}
 \end{split}
\]
For instance $m\eta^3\delta=O(m^{2t}\sqrt{m\eta^5})$ and $m\delta^3=O(m^{-1/2+6t}\eta^{-3/2})$. All estimates are uniform at the endpoints in (2).

Use $L_y$ for the density of the leading direction as in residual.md, and $L_\ell$ for its density at particular leading population $\ell$. Introduce the envelope
\[
       W_y=1+\sum_{\ell=0}^n L_\ell,\qquad
                         \int W_y\,dy=n+2                         \tag{6}
\]
for uniform sphere measure. This polynomial integral bound will be used in weighted Cauchy–Schwarz. With any fixed requested inverse polynomial exceptional probability in the true law of $y$, impose (1) of displacement.md, allowing $O(\eta^2+m^{-1/2}\log^{12}m)$ in the bound for $P_2-2$. Its canonical comparison proof applies without change because (4) implies the true leading population lies in $[l_0-R,l_0+R]$ with superpolynomial accuracy by the product count bound (3) of residual.md. The canonical proof uses $r=n/h$ in the scalar saddle notation of displacement.md. We need neither the slope condition (10) there nor a precise equivalent for $L_\ell$ in terms of $L_y$.

## 2. Reduction to coefficients at fixed magnetic weights

At fixed plane and $y$, use $M$ and $M^\sharp$ of [rectangular.md](rectangular.md) for the normalized positive-composition projector at number $n$. Write
\[
              E=M-M^\sharp,\qquad
                 L_{\rm err}=L_{\rm in}-L^\sharp
\]
where $L^\sharp$ is defined for the normalized pre-orientation state. By (3) and (4) of rectangular.md, respectively,
\[
          |L^\sharp|\le m^{O_{d_0}(1)} L_y,\qquad
          \|M^\sharp\|_{\rm op}
                  \le m^{O_{d_0}(1)} W_y/D                   \tag{7}
\]
both everywhere, using the trace identity (5) of layers.md for the second. Here $d_0$ is the fixed harmonic cutoff, to be chosen. The first estimate is used for disposing of exceptions. In applying it we must choose exceptional probabilities also depending on $d_0$. This costs no powers in the principal estimates because (6) holds everywhere.

As in (5) of residual.md, the conditional second moment of $L_{\rm err}$ has the same formula with the trace against $E^{\otimes2}$. By (5)–(6) of rectangular.md, the traces against $E^{\otimes2}$ equal those against $M^{\otimes2}$ minus those against $(M^\sharp)^{\otimes2}$ for every color transform, hence also for every individual spin matrix unit tensored with spatial identity by Schur orthogonality. In particular for the invariant spin lines this is an exact difference. The terms are possibly signed. The squared norm over bulk rotations is the nonnegative sum after weighting and adding all spins, equivalently by the orthogonal projection property. 

For $|N-d|>R$ or $J>R$, the contribution with $M^{\otimes2}$, including $D^2/Z^2$, has superpolynomially small integral over uniform $y$, on good planes. This is the tail proof following (5) of residual.md, since (5) above gives $R/H=o(\eta^2)$ and $R^2/H\gg m\eta^4+\log m$. Use also the good planes in (13)–(16) of window.md with arbitrary polynomial failure probability. For the terms with $(M^\sharp)^{\otimes2}$, the projector in each trace has rank $d_{N,J}$ and (7) bounds the operator norm. Thus after division by $W_y^2$ their absolute sum is superpolynomially small by the same input tail bound $\sum_{\rm outside}a_{N,J}\le m^{O(1)}e^{-c R^2/H}$. The first integral bound also suffices after dividing the conditional second moment by $W_y$ and integrating over the good $y$, by (6).

For the rest, write $k,k'$ for magnetic weights of the bulk, $|k|,|k'|\le J$. Put
\[
  r=N+k,\quad s=N-k,\quad r'=N+k',\quad s'=N-k',\qquad
              K=(k+k')/2,\qquad j=k-k'.
\]
Only $k,k'\equiv l=n-N\bmod2$ enter by (4) of residual.md. Use the transforms $F_{rr'},F^\sharp_{rr'}$ of rectangular.md, and let $p_J,p_J^\sharp$ denote their respective spin-$J$ coefficients. More explicitly on $T\in SU(2)$,
\[
       F_{rr'}(T)=\sum_{J\ge\max(|k|,|k'|)}p_J
                                \mathscr D^J_{kk'}(T),            \tag{8}
\]
where $\mathscr D^J$ is the color spin matrix in normalized magnetic basis. Its coefficient is the trace against the spatial identity at that spin times the prescribed matrix unit. This holds also for determinant-one complex matrices by the same Schur decomposition. The invariant-line and top coefficients multiplying these traces in (5) of residual.md have modulus at most one. It suffices to estimate $D^2 |p_J-p_J^\sharp|/(d_{N,J} W_y^2)$ up to polynomial losses, since there are at most polynomially many indices and $1/Z^2=O(m)$.

Use the following useful bound for a transform $F$ in (8) with coefficients $p_J$, including differences. For $\lambda\ge0$ and $T_\lambda=\operatorname{diag}(e^{\lambda/2},e^{-\lambda/2})$,
\[
        |p_J|\le(2J+1)^2 e^{-\lambda J}
                      \sup_{U,V\in SU(2)}|F(U T_\lambda V)| .     \tag{9}
\]
Indeed integrate twice against the conjugated unitary matrix entries $\mathscr D^J_{kJ}(U),\mathscr D^J_{Jk'}(V)$. The two orthogonality factors leave precisely the highest weight $e^{\lambda J}$. We take $\lambda=2J/H_N$. The polynomial losses in (9) are acceptable, while its exponent must be kept exactly.


## 3. Bounding the analytic remainder on a small disk

For fixed magnetic indices in the retained ranges write
\[
       \Lambda=\frac{D_N(B)^2 W_y^2}{D^2},\qquad
              Q=\frac{N^2-K^2}{B},\qquad
         S=\begin{pmatrix}1&u\\v&1\end{pmatrix}.
\]
For $|u|+|v|=\omega_0\le C(\log m)^{-20}$ we have
\[
 \begin{split}
     |F_{rr'}(S)e^{-Q uv}|
     &\le C\Lambda e^{-K^2/H_N-|j|/2}
             \exp\left[C\left(m\eta^3\omega_0+
                 m\eta^2\log^C m\,\omega_0^2+
                        m\log^{12}m\,\omega_0^3\right)\right] .   \tag{10}
 \end{split}
\]
Here the constants can depend on the fixed tolerances of the empirical moments of $y$, without any corresponding powers of $m$. We spell out the application of displacement.md. The coefficient saddles there use $\ell_1=n-N-K,\ \ell_2=n-N+K$ within $2R$ of $l_0$. Use (7) and (11) there with the same radii. On $w_1$ take modulus $e^{-\operatorname{sign}(j)}$ to extract $[w_1^{-j}]$ with cost $e^{-|j|}$. The factorial ratio costs $\exp(O(j^2/l_0))$ by the formula before (15) there. The mixed quadratic term is exactly $Q uv$. After removing it, the phase errors in the exponent cost $O(m\omega_0^4)$ after integration by the sharpened bound in Section 4 of displacement.md. For the phases farther than $(\log m)^{-4}$ one can use the same far-angle argument there since $S-I=O((\log m)^{-20})$. This yields (10) by (15) there and $L_{\ell_i}\le W_y$. The only uses of $\eta$ in this argument are $\ell_i\asymp m\eta$, $R=o(m\eta)$, $\sqrt m\,\eta^{3/2}$ growing faster than any logarithm, and smallness of $\eta$ even multiplied by any fixed log power. In particular (9)–(10) of displacement.md for the likelihood slope are unnecessary. The far-angle error is negligible on this normalization since $W_y\ge1$ and $D_N(B)/D\ge e^{-O(m\eta+\log m)}$.

By (5), the left side of (10) is at most $C\Lambda e^{-K^2/H_N-|j|/2}$ on $|u|,|v|\le 2\delta$. We claim that for $|u|,|v|\le\delta$,
\[
 \left|(F_{rr'}-F^\sharp_{rr'})(S)e^{-Q uv}\right|
         \le C_{d_0}\Lambda e^{-K^2/H_N-|j|/2}
                \left(\frac{|u|+|v|}{\delta}\right)^{d_0+1}.    \tag{11}
\]
To see this, scale $u,v$ by $\delta$ in (5) of rectangular.md. For each fixed $a+b\le d_0$ occurring there, $r-a=N+K-(a+b)/2$ and $s-b=N-K-(a+b)/2$. The ratio
\[
         e^{-Q uv}G_{r-a,s-b,B+a+b}(uv)
\]
is uniformly bounded on the double disk of radius $2\delta$, and has constant term one, by (7) there since the linear exponents differ by $O_{d_0}(1)uv$ and $m\delta^4=o(1)$. Taylor matching is triangular in $a+b$, with diagonal one. Thus Cauchy's bound and induction give
\[
           |c_{ab}|\delta^{a+b}\le
                      C_{d_0}\Lambda e^{-K^2/H_N-|j|/2},
                               \qquad a+b\le d_0.                \tag{12}
\]
For $|j|>d_0$ the retained sum is empty. In all cases the residual analytic function is bounded on the double disk and vanishes through degree $d_0$, proving (11) by scalar dilation and Cauchy. This argument needs no cancellation between approximate values of exponentially large Fourier coefficients.

For use outside the double disk with $\omega_0\le C(\log m)^{-20}$ we have the analogue of (10) for $F^\sharp$, with an extra polynomial factor $m^{O_{d_0}(1)}$. Indeed use (12) and (7) of rectangular.md again, at cost at most $\exp(O(m\omega_0^4+\omega_0^2))$ times the polynomial factor from the powers of $1/\delta$. The linear-in-$\omega_0$ term in the upper bound can be kept.

## 4. Spin inversion

Any $T=U T_\lambda V$ in (9) can be written
\[
 T=\exp\left(\frac{\lambda}{2}
                 \begin{pmatrix}a&c\\\bar c&-a\end{pmatrix}\right)U_0,
       \qquad a\in\mathbb R,\quad a^2+|c|^2=1,\quad U_0\in SU(2).
\]
A diagonal phase on the right only multiplies a fixed block by a factor of modulus one. Thus take $U_0$ of the form
\[
             \begin{pmatrix}\cos\omega&b\sin\omega\\
                          -\bar b\sin\omega&\cos\omega\end{pmatrix},
                        \quad |b|=1,\quad 0\le\omega\le\pi/2.
\]
If $\omega\ge(\log m)^{-20}$ the transforms $F,F^\sharp$ in (8) are both bounded by $\Lambda e^{-c' m/(\log m)^{42}}$. For $F$ use the first, far-rotation bound in Section 4 of displacement.md. Its proof applies to complex unitary colors directly by (3) there, even after multiplying rows by extraction phases, since the off-diagonal modulus stays above a constant times $(\log m)^{-20}$. For $F^\sharp$ use (12), the general-matrix convention of rectangular.md and (8) there on each term. The leftover factors are just powers of $T_{12},T_{21}$ of total bounded degree. The hypotheses hold by (5) since $\lambda=O(R/m)$ and $|K|\le R$. All subsequent constants in exponents may decrease to accommodate fixed factors in the angular cutoffs.

For smaller angles factor out $T_{11}^r T_{22}^s$, using $u=T_{12}/T_{11}$ and $v=T_{21}/T_{22}$. For $D_*=\lambda+\omega$,
\[
 \begin{split}
 \log|T_{11}^r T_{22}^s|&=ka\lambda+
       N(|c|^2\lambda^2/4-\omega^2)+O(R D_*^2+mD_*^3),\\
      \operatorname{Re}(uv)&=|c|^2\lambda^2/4-\omega^2+O(D_*^3),
        \qquad |u|+|v|=O(D_*).
 \end{split}
\]
In fact the mixed term in $(\lambda c/2+b\omega)(\lambda\bar c/2-\bar b\omega)$ is imaginary. The two mixed terms in the logs of the diagonal entries have opposite real parts at second order, hence cost $O(RD_*^2)$. Combining with $e^{Q uv-K^2/H_N-|j|/2}$ gives, as in (16) of displacement.md, upper exponent
\[
      H_N\lambda^2/4 - (K-H_N a\lambda/2)^2/H_N
         -H_N\omega^2-|j|/3+O(RD_*^2+mD_*^3),                  \tag{13}
\]
absorbing $(k-K)a\lambda$ into the $j$ term. The $K^2/B$ part of $Q$ is absorbed in the error as well.

On the whole retained range the additional costs in (10) and (13) are at most
\[
                      O(1)+o(1)(J^2/H+m\omega^2).
\]
Indeed $R\log^{12}m=o(m\eta)$, $\eta^2\log^C m=o(\eta)$ and $m\eta^3\lambda=O(m^{-5\xi/2})J/\sqrt H$ by (2), with the corresponding angular term bounded by $O(1)+o(1)m\omega^2$. The cubic angular error is absorbed since $\omega\le(\log m)^{-20}$. Therefore for $R_c<J\le R$, by (9), (10) and the polynomial version for $F^\sharp$,
\[
   \frac{D^2 |p_J-p_J^\sharp|}{d_{N,J} W_y^2}
             \le m^{O_{d_0}(1)} \exp(o(1) J^2/H).               \tag{14}
\]
In fact the exponential $e^{-\lambda J+H_N\lambda^2/4}=e^{-J^2/H_N}$ cancels the one from the spatial dimension in (11) of residual.md, which has $o(1)$ log error through $R$ because $R^4=o(m^3)$. This cancellation is the reason for preserving the exact mixed quadratic coefficient in (10).

For $J\le R_c$ and $\omega\le m^{-t/2}\delta$ we have $|u|+|v|\le C m^{-t/2}\delta$, so (11) gains a factor $C_{d_0}m^{-t(d_0+1)/2}$ in (13). There is no other polynomial loss depending on $d_0$ in this range. The positive errors in (13) are bounded by $O(1)+o(1)m\omega^2$, directly by (5) and $J\le R_c$. For larger $\omega$ use the preceding bounds including $-c'm\omega^2$, which is superpolynomial suppression since $m^{1-t}\delta^2=m^{3t}H/m$ grows as a power. Thus
\[
      \frac{D^2 |p_J-p_J^\sharp|}{d_{N,J}W_y^2}
                     \le C_{d_0} m^{5-t(d_0+1)/2}               \tag{15}
\]
on the central range. Here a factor $m^5$ more than covers $(2J+1)^2$ in (9) and $D_N(B)^2 e^{-J^2/H_N}/d_{N,J}=O(m)$ on these counts. These estimates need no local limit theorem for the input weights.


## 5. Summation and the algorithm

For $R_c<J\le R$, (6) of residual.md and (3) of twocopy.md imply
\[
                  \sum_N a_{N,J}\le m^{O(1)}e^{-cJ^2/H} .
\]
Take a small multiple of $J/H$ for the tilt, which is $o(\eta^2)$, and use the quadratic log bound on the product. This absorbs the exponent in (14) and all polynomial factors since $R_c/\sqrt H=m^t$. On the central part use (15), sum $a_{N,J}$ by its total mass bound one and count at most $(2n+1)^2$ magnetic pairs. Including $D^2/Z^2$ in (5) of residual.md and using (3) there, on integrating over uniform $y$ in our good sets we obtain
\[
       \int_{\rm good}\frac{\mathbb E_{V\mid y}|L_{\rm err}|^2}{W_y}\,dy
                   \le C_{d_0}m^{10-t(d_0+1)/2}+O(m^{-A_1})       \tag{16}
\]
for any fixed power $A_1$ from tail terms. The polynomial cost includes $\int W_y=n+2$ from (6). This bound holds on the good planes specified above. The proof of the high-spin estimate in Section 2 integrated over all $y$ for the unprojected nonnegative part, which bounds that part on any restricted set since $W_y\ge1$.

Given any desired $A>0$, choose a fixed $d_0$ with $t(d_0+1)/2>2A+20$ and $A_1>2A+20$. Cauchy–Schwarz with weight $W_y$ makes the mean absolute error on these sets $o(m^{-A})$. On their complement use the first estimate of (7) and the unit conditional mean of $L_{\rm in}/L_y$. The resulting cost is at most a fixed polynomial depending on $d_0$ times their true probability. Choose the constants in the good events and counts for sufficiently small exceptional probabilities **after** fixing $d_0$. The empirical-moment constants enter (10) only in constant factors and terms tending to zero at power rates, so this order of choices is valid. Averaging the resulting bound over the tilted planes, and over the reference counts and masks, proves (2) of continuation.md with the new evaluator (9) of rectangular.md. This step uses $\mathbb E_U T_{n/2}=1$ separately for each mask and total. For outlying counts one can simply take the estimator zero.

Here are details about implementing the leading line. Use the dominant singular line of $D_S$, equivalently the leading spectral projection of $D_S D_S^\dagger$. At squared gap less than $m^{-2}$ one can take zero score, since (4) gives an arbitrarily high inverse polynomial bound on this loss. In finite precision put the cutoff at $2m^{-2}$ and approximate the gap with error $<m^{-2}/2$. In the ambiguous band either rule incurs negligible mean error. Indeed the flag can only be wrong at small **true** gap, an event depending on the plane. On that event the bound for the exact-direction output in (3) of rectangular.md controls the cost after multiplying by $T_{n/2}$ even on any subset. At all retained gaps the approximate line can have inverse exponential error using polynomially many operations and bits. For example isolate the largest two eigenvalues by bisection using inertia of the finite rational Hermitian input to polynomially many bits (rational symmetric elimination with one- or two-dimensional pivots, or its realification with doubled multiplicities). In the retained case the normalized adjugate at the top root gives the rank-one projection, dividing by the trace of modulus at least $(m^{-2})^{h-1}$ with slack by the gap test. One of its columns has squared norm at least $1/h$. Perturbing the matrix shifts its eigenvalues by at most the operator norm error and the eigenline by at most twice that error divided by the gap by the eigenvector equation. Complete the unit vector to a frame, for example by a complex Householder transformation using a phase with nonnegative real overlap and reflecting through the normalized **sum**, followed by a sign change. The phase can be taken from a component of size at least $1/(2\sqrt h)$ by permutation. These operations are stable to polynomially many guard bits.

Apply the precision estimates after (11) of rectangular.md to (9) at this computed direction. The denominator $G_{n/2}$ costs at most $2^{\operatorname{poly}(m)}$ by its explicit positive formula. Thus even $m^{-A-2}$ additive precision in each normalized likelihood requires only polynomial bits, and the reference masses sum to at most one. The algorithm does not evaluate any empirical-moment, resolvent or spin test on its actual mask, apart from the described leading-gap safeguard and the ordinary count cutoffs. The exceptional events above are for the **analysis**.

Finally use Section 2 of continuation.md with $A=12$, switching to the first estimator in that file when $\Delta_m<m^{-0.255}$. There is slack in the constants in (2), so a rational threshold with relative error $o(1)$ suffices at the switch. The uniformity argument applies to all points on the path, using the two estimates on their respective portions. For an asymptotic version one can start the path with the critical containment sampler alone, using vanishing timeout and precision errors as in Section 5 of containment.md. The proof of (1) there gives vanishing Haar mean TV on this initial law. The count window cutoffs can also use $\sqrt m\log m$ in place of $C'\sqrt{m\log m}$ for a superpolynomial tail and the same estimates. The path cost (4) of continuation.md then tends to zero. All operations are polynomial at fixed $\xi$ and fixed limiting parameters. This proves the stated sampler. The all-size assertion along any fixed parameter sequence follows by choosing a finite cutoff for each fixed tolerance and using the enumeration fallback below it. In contrast to the first extension, the second extension uses the eventual asymptotic bound to justify existence of this finite cutoff.

The power slack is used in (5) and (11). At $m\Delta_m^5$ of order one the field coupling is no longer small. Formula (1) of residual.md describes the new leading factor there, with an $o(1)$ error. That error has not been shown small enough to insert directly in the polynomial mixing reduction.

