# A lower bound for the Maxwell problem by nested one-dimensional structures

**Proved.** There is an absolute \(c>0\) such that
\[
      W_{\rm M}(\delta)\ge c\,\delta^{12}(\ln(2/\delta))^{-3500}
                   \qquad(0<\delta\le1/2).                       \tag{M1}
\]
One can use a cubic cell of side \(O(\delta^{-8}(\ln(2/\delta))^{3100})\) in midgap wavelengths. The constants here are existential. The proof is independent of the upper bounds. It uses the tensor and separation equations of attempt B. We get a better power in the lower estimate by resolving small one-dimensional couplings on a sequence of length scales. The full period can be much longer than the length that counts levels at a given coupling. Our construction keeps the number of different pieces seen at each scale small, while still forcing large transfer matrices simultaneously over a continuum of parameters.

All assertions through §10 are **proved**. Logarithms in this file are natural unless the base is indicated. We work for all sufficiently small positive \(\delta\), and allow absolute constants \(c,C\) to change between estimates. The final extension to all \(\delta\) is by nesting the admissible dielectric classes. No claim of a sharp lower power or logarithm is intended.

## 1. The one-dimensional goal

Use
\[
 a=\delta^2/512,\qquad R=a^{-2},\quad L=\ln R,\quad
 \omega_*=(R L^{300})^{-1},\quad \tau=R^{-7}.
\]
The variable \(\omega\) used in §§1–8 is the square root of a one-dimensional coupling, not the physical frequency. For a smooth real periodic function \(\beta\), \(|\beta|\le a\), study
\[
    -\psi''=\omega^2(\xi+\sigma\beta)\psi,\qquad
    \sigma\in\{-1,1\},\quad |\xi|\le2,\quad
                       \omega_*\le\omega\le3.                    \tag{M2}
\]
A quasi-periodic solution has \(\psi(x+p)=e^{i\kappa p}\psi(x)\) for the period \(p\), with real \(\kappa\), and is nonzero. Put \(\mu=\omega^2\).

We will construct a single \(\beta\), of period at most \(R^2 L^{3002}\), with the following property. If (M2) has such a solution, then
\[
                |\xi-f(\mu)|\le\tau                              \tag{M3}
\]
for one of at most \(R L^{2740}\) functions \(f\). For \(\omega\ge1/2\) the number needed is at most \(R L^{238}\). The lists may include both signs. Each \(f\) is a periodic eigenvalue, in increasing order with multiplicity, of a fixed operator family
\[
                         -\mu^{-1}\partial_x^2-q(x),
                         \qquad |q|\le a,
\]
on a fixed interval. In particular \(f\) is nonincreasing, and for \(\mu_2\ge\mu_1>0\),
\[
 f(\mu_1)-f(\mu_2)\ge
                  (1-\mu_1/\mu_2)(f(\mu_1)-a).                  \tag{M4}
\]
Indeed use the form bound obtained by multiplying the kinetic part by \(\mu_1/\mu_2\). The variational rule used here follows by taking the span of the first \(n\) eigenvectors for one inequality, and intersecting any \(n\)-dimensional test space with the orthogonal complement of the first \(n-1\) for the other. The interval resolvent is compact by Fourier series and bounded perturbation. For a compact self-adjoint resolvent the ordered eigenbasis also follows from the spectral theorem, since the spectral projection outside any neighborhood of zero has finite rank by compactness.

Write \(T_\beta(y,x)\) for transfer of the state \((\psi,\psi'/\omega)^t\), with the other parameters understood. It has determinant one by constancy of the Wronskian. The equation for the state has matrix
\[
                 \omega\begin{pmatrix}0&1\\
                               -\xi-\sigma\beta&0\end{pmatrix}.
\]
We use the Euclidean operator norm for transfers. Each real determinant-one matrix and its inverse have the same norm by their two singular values. Basic facts on transfer used below follow by iterating the two-component integral equation. In particular a coefficient perturbation \(D\) around a fundamental matrix \(F\) gives an interaction matrix with generator \(F^{-1}D F\). Starting from the identity, its difference from the identity is bounded by
\(\exp(\int\|F^{-1}D F\|)-1\), by the ordered integral series. This also gives existence, uniqueness and continuity in parameters on bounded intervals.

## 2. Structure of the period

The pieces on intervals will be called words, and concatenation is written from left to right in order of increasing \(x\). Each word vanishes smoothly near both ends. Each list \(\mathcal W_j\) consists of words of the same length with a designated baseline \(W_j^0\). A common word \(M_j\) is to be used twice before a variable word of that list. Let
\[
 \begin{split}
   T&=\lceil L^{1400}\rceil,\qquad
   J=\min\{j:T^j\ge R L^{1400}\},\quad
   m=\lceil T/L^2\rceil,\qquad m_0=\lceil L^{200}\rceil,\\
   P_j(W)&=M_j M_j W,\qquad W\in\mathcal W_j.
 \end{split}                                                     \tag{M5}
\]
In particular \(J\le L\) for sufficiently large \(R\). At level zero the baseline \(W_0^0\) is a blank interval of length \(R\). The word \(M_0\) consists of \(W_0^0\) followed by \(m_0\) words from \(\mathcal W_0\). At level \(j\ge1\), each member of \(\mathcal W_j\) is a concatenation of \(T\) pieces \(P_{j-1}(W)\). The baseline uses \(W=W_{j-1}^0\) throughout. The word \(M_j\) consists of \(P_{j-1}(W_{j-1}^0)\) followed by \(m\) pieces \(P_{j-1}(W)\) with choices from \(\mathcal W_{j-1}\). The end result is the periodic repetition of \(P_J(W_J^0)\). The lengths \(p_j=|P_j(W)|\) satisfy
\[
  p_0=(2m_0+3)R,\qquad p_j=(T+2(m+1))p_{j-1}
              \le8 R L^{200}T^j,\qquad p_J\le R^2 L^{3002}.       \tag{M6}
\]
Here \((1+4/L^2)^J\le2\) eventually and \(T^J<T R L^{1400}\). The upper estimate for \(p_j\) includes the cumulative product of all the factors. At **each** level \(j\) the final period is a concatenation of pieces \(P_j(W)\), by downward induction.

For each sign and all \(|\xi|\le2\), we arrange a subinterval with transfer norm at least \(R^{100}\) inside \(M_j\) whenever
\[
 \begin{cases}
       1/2\le\omega\le3,&j=0,\\
       \omega_*\le\omega\le3,\quad \omega\ge L^{1100}/T^j,
                                    &1\le j\le J .
 \end{cases}                                                     \tag{M7}
\]
The subinterval may depend on the parameters. In particular \(M_J\) works on the whole range of (M2). The order of construction is \(\mathcal W_0,M_0,\mathcal W_1,M_1,\ldots\). In fact \(M_j\) for \(j\ge1\) only requires the preceding level. Each list has at most \(L^{34}\) entries including the baseline. §§3–7 prove these assertions, and §8 derives (M3).

## 3. The allowed perturbations

Cover \([\omega_*,3]\) by the \(O(L)\) dyadic intervals \([b,2b]\) starting at \(b=\omega_*\) and doubling until 3 is covered. On the blank level-zero interval, for a fixed \(b\), put
\[
                   d=\min(1/64,bR/16).
\]
In the coordinate \(b x\) place pairs of pulses in the successive full intervals of length \(4d\), with centers at \(d,2d\) from the left endpoint. Each pulse is a translate and rescaling of a fixed smooth function compactly supported in the open unit interval, between 0 and 1 with integral at least \(1/2\). Use support intervals of length \(d/1000\) centered as specified. Use the same pulse locations in every active copy of this interval. At level \(j\) there are \(T^j\) active copies, those reached recursively through the variable \(W\)'s, never through a common word \(M_i\). The baseline is zero there. Only these pulses can vary in the list at this level. Previously fixed \(M_i\)'s remain unchanged.

For each \(b\) select \(K=\lceil L^{30}\rceil\) sign patterns on the active pulses, with sign \(s_l\) on pulse \(g_l\). At level zero all individual signs are sampled independently and uniformly. At level \(j\ge1\), for each of the \(T\) children in a pattern, independently take a uniform pattern from the previous list of \(K\) for the same \(b\), and multiply all its **active** signs by a common independent uniform sign. The \(K\) new draws are independent. Write \(\beta_0\) for the baseline at the level being considered. The actual list consists of \(\beta_0\) and, for each pattern, \(b\), and strength \(z\), the words
\[
  \beta_0+z\sum_l s_l g_l,\qquad
     z=\pm a 2^{-r},\quad 0\le r\le\lceil3000\log_2 R\rceil
           \quad(r\text{ an integer}).                          \tag{M8}
\]
Thus pattern sign changes are available at each level and all words have the stipulated form in §2. Repetitions as list entries are harmless. The list length is \(O(K L^2)\le L^{34}\), and all functions have absolute value at most \(a\).

For given parameters use an arbitrary real frame
\[
         F(x)=T_{\beta_0}(x,0)B,\qquad \det B=1,\qquad
                           \sup_x\|F(x)\|\le R^{500}.            \tag{M9}
\]
All estimates on this frame are required only under this bound, on the full baseline interval at the level in use. In particular it holds for each restriction to a child with the corresponding initial frame. For \(v=(1,0)^t\) put
\[
 X_l=\omega\int g_l(x)F(x)^t vv^t F(x)\,dx,\qquad
 \lambda^2=\sum_l(\operatorname{tr} X_l)^2,\qquad
                   D_s=\sum_l s_l X_l.                          \tag{M10}
\]
The scale \(\lambda\) here is local to §§3–7. Write \(|C|_F\) for the Frobenius norm. Then \(\sum_l |X_l|_F^2\le\lambda^2\) by positivity. For brevity \(\sum_l\) for a frame and \(b\) is always over the indicated active pulses for that \(b\).

Here are the nondegeneracy bounds, uniform in \(\omega\in[b,2b]\) in the range of (M2):
\[
 \begin{split}
   &\lambda^2\ge c T^j R\omega\,\min(1,R\omega)^3,\qquad
                     R^{-1}\le\lambda\le R^{1005},\\
   &\sum_l\det X_l\le .01\lambda^2.                              \tag{M11}
 \end{split}
\]
For detail, use \(t=\omega x\) locally. On a pair the baseline is zero. The determinant of the two row vectors \(v^t F\) at times differing by \(h\) equals the 12 entry of free transfer through \(h\), up to sign. For \(|h|\le1/16\) its modulus lies between \(|h|/2\) and \(2|h|\) by expanding the exponential, since the generator has norm at most 2. For a sum or integral of row outer products, the determinant is half the double sum or double integral of the squared row determinants, by expansion of the two-by-two determinant. A single pulse has mass between \(d/2000\) and \(2d/1000\) in this time coordinate. Thus
\[
          \det X_l\le10^{-10}d^4,\qquad
                \det(X_l+X_{l'})\ge10^{-8}d^4
\]
for the paired pulses. Indeed in the latter cross term the time separation is at least \(.99d\). The sum of their squared traces is at least \(2\det(X_l+X_{l'})\). Also their combined trace is at least \(c d^3\|F(x_0)\|^2\) for the start \(x_0\) of that short interval of length \(4d/b\). With the starting frame replaced by identity, the combined matrix has norm at most \(C d\) by the exponential bound. Its least eigenvalue is at least \(c d^3\) by the determinant, proving the claim by congruence. There are \(\lfloor bR/(4d)\rfloor\) pairs per active interval, comparable to \(\max(1,R\omega)\), and \(d\) is comparable to \(\min(1,R\omega)\). This proves the lower and anisotropy estimates of (M11). For the two crude bounds on \(\lambda\), use \(R\omega\ge L^{-300}\), (M9), \(p_J\le R^3\), and the disjoint support of the pulses.

## 4. Uniform approximation by finitely many patterns

Use \(J_0=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\). For a chosen word with pattern \(s\) and strength \(z\), the transfer in the frame \(F\) is
\[
 U_s(z,x)=F(x)^{-1}T_{\beta_0+z\sum s_l g_l}(x,0)B .
\]
It starts at the identity and its generator is
\(\sigma z J_0\omega\sum_l s_l g_l(x) F(x)^t vv^t F(x)\), by \(F^{-1}J_0=J_0F^t\). Denote the final value by \(U_s(z)\). Use \(\mathbb E_s\) for uniform average over the selected \(K\) patterns for a fixed \(b\).

At every level we can select the patterns so that for **all** parameters in (M2), \(b\) with \(\omega\in[b,2b]\), and frames (M9) we have
\[
 \begin{split}
 &|D_s|_F\le L^2\lambda,\\
 &\left|\mathbb E_s D_s\otimes D_s-\sum_l X_l\otimes X_l\right|_F
                   \le (j+1)L^{-3}\lambda^2.                    \tag{M12}
 \end{split}
\]
The tensor is the outer product after viewing a matrix as a Euclidean vector. For all the nonzero strengths (M8) satisfying \(|z|\lambda\le L^{-30}\) we require also
\[
 \begin{split}
    &\|U_s(z)-I-\sigma z J_0 D_s\|
               \le (j+1)L^{12}|z|^2\lambda^2,\qquad
       \sup_x\|U_s(z,x)\|\le 8^{j+1}.                           \tag{M13}
 \end{split}
\]
We prove this statement by induction. In the probability argument at level \(j\), all previous lists and common words are fixed. We first treat fixed parameters, then show simultaneous validity.

### 4.1. Spread of the weights on repeated blocks

At \(j>0\), let \(\lambda_i\) be the scale (M10) in the \(i\)-th child with the frame restricted to it. Then
\[
    \sum_{i=1}^T\lambda_i^2=\lambda^2,\qquad
             \max_i\lambda_i^2\le C L\lambda^2/T .              \tag{M14}
\]
The first identity is by grouping pulses. For the second, let \(A\) be the baseline transfer over one repeated piece \(P_{j-1}(W_{j-1}^0)\). From (M9), \(\|A^T\|\le R^{1000}\), where the superscript \(T\) is the integer power. The two eigenvalues are reciprocal, so \(|\operatorname{tr} A^r|\le3\) for \(1\le r\le H=\lfloor T/(10^4 L)\rfloor\). At matched points of consecutive repeats, \(F_i\) is of the form \(C A^{i-1}B\) with \(C\) fixed at that relative position. Cayley–Hamilton gives
\[
 F_i=(\operatorname{tr}A^r) F_{i\pm r}- F_{i\pm 2r}.
\]
Choose the sign with more available repeats and use it for all these \(r\). By the triangle inequality for the weighted \(L^2\) norm of a row over each pulse, the fourth power of this norm at \(i\) is at most \(648\) times the sum of the corresponding powers at \(i\pm r,i\pm2r\), since \((3x+y)^4\le 8(81x^4+y^4)\). These fourth powers are the squared traces. Summing in the pulses and in \(r\) gives \(H\lambda_i^2\le1296\lambda^2\), proving (M14). This argument allows poorly conditioned eigenvectors and a repeated eigenvalue.

### 4.2. Linear terms and second moments

For a new random pattern, the units indexed by \(i\) are the above children, or individual pulses at level zero. At level zero set \(\lambda_i=\operatorname{tr}X_i,\ D_i=X_i\). At higher levels let \(D_i\) be the independently selected child matrices before the additional signs. Thus \(D_s=\sum_i \epsilon_i D_i\) with fresh independent fair signs \(\epsilon_i\).

We recall the finite probability bounds to fix the details. For independent real random variables with interval lengths \(c_i\), the centered sum has tail at \(u>0\) bounded on either side by \(\exp(-2u^2/\sum c_i^2)\). Indeed the second derivative of the log moment generating function is a variance under exponential weighting, at most \(c_i^2/4\) by comparison with the midpoint. Integrate twice and optimize the exponential Markov bound. For a sum of fair signs times real coefficients known before their respective signs, bounded by deterministic \(b_i\) in modulus, the same argument holds with \(c_i=2b_i\), by successive conditioning. This includes the case with coefficients set to zero after a stopping rule. We apply these scalar estimates to the finitely many matrix entries.

At positive levels (M12) for the children gives
\(\mathbb E\sum_i |D_i|_F^2\le (1+2jL^{-3})\lambda^2\), by taking the trace of the covariance on the four-dimensional space. Each summand is at most \(L^4\lambda_i^2\). By (M14), except on an event of probability at most \(\exp(-c T/L^9)\), the sum is at most \(4\lambda^2\). At level zero it is always at most \(\lambda^2\). Conditional on these matrices, the fresh signs give \(|D_s|_F\le L^2\lambda/2\) except with additional probability \(C\exp(-cL^4)\). Here and below \(c,C\) are fixed, independent of the level.

Before sampling the \(K\) new patterns, the mean outer product is
\(\sum_i\mathbb E D_i\otimes D_i\), by the signs. It differs from the target in (M12) by at most \(jL^{-3}\lambda^2\) by the induction hypothesis and the grouping identity, zero at level zero. In taking its empirical mean, replace an individual sample by zero on \(|D_s|_F>L^2\lambda/2\). This changes its expectation by \(o(L^{-4}\lambda^2)\), since even deterministically \(|D_s|_F\le\sqrt T L^2\lambda\) at positive levels, and \(|D_s|_F\le R^2\lambda\) at level zero by the number of pulses. Each truncated outer product is bounded by \(L^4\lambda^2\), so except with probability \(C\exp(-c K/L^{14})\) the empirical tensor differs from its truncated mean by at most \(L^{-3}\lambda^2/4\). With failure probability at most \(C K\exp(-cL^4)\) none of the samples required truncation. This proves (M12) at the fixed parameters, with an error increment at most \(L^{-3}\lambda^2/2\).

### 4.3. Nonlinear terms

Condition again on the child choices before the fresh signs, on \(\sum_i|D_i|_F^2\le4\lambda^2\). In the same frame along the entire baseline, transfer through a unit \(i\) equals
\[
        I+\epsilon_i \sigma z J_0D_i+E_i,\qquad
        \|E_i\|\le c_j |z|^2\lambda_i^2,
         \quad c_0=2,\quad c_j=j L^{12}\ \ (j\ge1).
\]
For a pulse this follows from the ordered integral series with integrated generator norm \(|z|\operatorname{tr}X_i\), also bounding the transfer through a partial pulse by 2. In a child it follows from (M13) at either sign of \(z\), since \(\lambda_i\le\lambda\). Baseline intervals between units contribute identity in this frame.

Put \(r=|z|\lambda\), let \(U_i\) denote the product through unit \(i\), with \(U_0=I\), and stop after the first \(i\) with \(\|U_i-I\|>L^5 r\). The difference \(U_i-I\) before or at that stop is a sum of \(\epsilon_k \sigma z J_0D_k U_{k-1}\) plus \(\sum E_k U_{k-1}\) through \(i\). The latter has norm at most \((1+L^5r)c_j r^2\), since at each input used here \(\|U_{k-1}-I\|\le L^5r\). The former, with summands disabled after stopping, has norm at most \(L^2 r\) except with probability \(C\exp(-c L^4)\) for any fixed prefix, by the predictable sign bound and \(\sum |D_k|_F^2\le4\lambda^2\). Taking all prefixes adds at most a factor \(R^4\). Since \(r\le L^{-30}\), this precludes a stop on that event's complement. The same estimate with \(U_{k-1}-I\) in place of \(U_{k-1}\) bounds the corresponding stopped sign sum by \(L^7 r^2\) with the same probability estimate. Consequently the final nonlinear error is at most
\[
             \big(L^7+(1+L^5r)c_j\big)r^2
                            \le (j+1/2)L^{12} r^2 .
\]
At a partial unit the prefix norm is at most \(2(1+L^5 r)\) at level zero and \(8^j(1+L^5r)\) at higher levels, by the preceding induction and the bounds at completed units. This proves (M13) at fixed parameters with room in both inequalities.

### 4.4. Continuum of parameters

Here are quantitative details ensuring the net argument above does not depend on exponentially fine resolution. At each step and fixed \(b,\sigma\), take a net in the entries of \(B\), \(\omega,\xi\) for the parameters satisfying (M9), at mesh \(R^{-50000}\). For (M13) use separate nets within the sets satisfying also \(|z|\lambda\le L^{-30}\), one per strength. In each case take one point of the set from each occupied mesh box. The sets depend only on the baseline, so may be used before drawing the new patterns. There are at most \(R^C\) net points overall, since the number of real coordinates is fixed and each is bounded by \(R^{500}\). Thus the failure probabilities of §§4.2–4.3, summed over the nets, strengths, dyads, signs, patterns and prefixes, tend to zero. We may fix a successful list.

To pass to any other parameters in the same box, the state coefficient matrices for the same word differ by at most \(C R^{-50000}\) in sup norm, since the sign and strength are fixed. Over lengths \(\le R^3\) the baseline fundamental matrix and its inverse from the identity at the net point have norms at most \(R^{1000}\), by (M9). For the perturbed word in (M13) they have norms at most \(R^{1000}8^{j+1}\le R^{1004}\), by the prefix estimates and \(j\le L\). The interaction-series bound of §1 thus gives differences in these fundamental matrices below \(R^{-46000}\) uniformly over the length. Multiplying by the frames, using determinant one for the inverse formula, and using (M10) with disjoint support and total length \(\le R^3\), changes each side of (M12)–(M13), including the covariance, by at most \(R^{-20000}\). For example the frame changes by at most \(R^{-45000}\), and the sum of norms of changes of the \(X_l\)'s is below \(R^{-44000}\). The inequalities have larger margins since \(\lambda\ge R^{-1}\) and \(|z|\ge R^{-3002}\) when used. The bound \(8^{j+1}\) has slack by the partial-unit estimate in §4.3. This proves the induction for the full continuum. It is enough to have positive probability at each stage, since each stage is fixed before the next one.

## 5. An average contraction for each list

Assume for fixed (M2) parameters that the baseline \(W_j^0\) has no subinterval of transfer norm \(\ge R^{100}\). We show that the uniform list average of a suitable unitary representation of its perturbed transfers has norm at most
\[
 1-L^{-150}\min(1,T^j\omega)\min(1,R\omega)^3 .                 \tag{M15}
\]
First choose \(b\) as in §3. Minimize \(\lambda^2=\sum(\operatorname{tr}X_l)^2\) over unrestricted real \(B\) of determinant one. At identity \(\lambda\le R^{205}\), by the assumption on the baseline. By the paired trace estimate in §3, the sum of the traces on even the first pair is at least
\(c d^3 R^{-200}\|B\|^2\), since the inverse baseline transfer at its start has norm at most \(R^{100}\). Hence the minimum is attained and the minimizing \(B\) satisfies \(\|B\|\le R^{210}\). In particular (M9) holds. Varying \(B\) on the right by exponentials of symmetric traceless matrices gives
\[
               \sum_l (\operatorname{tr}X_l)X_l
                                =(\lambda^2/2)I .               \tag{M16}
\]
Indeed the derivative in such a direction \(S\) is \(4\sum_l \operatorname{tr}(X_l)\operatorname{tr}(S X_l)\), and the trace fixes the scalar multiple.

We use an elementary fact about probability measures \(\nu\) on the circle with unit vector \(u=(\cos\theta,\sin\theta)^t\). For the four functions \(h=\cos2\theta,\sin2\theta,\cos4\theta,\sin4\theta\), put
\[
                 A_h=\int h(\theta)u u^t\,d\nu .
\]
Uniformly in \(\nu\),
\[
        \max_h \left(\sum_l(\operatorname{tr} A_h X_l)^2\right)^{1/2}
                                            \ge\lambda/20.       \tag{M17}
\]
Suppose all roots are smaller. By (M16) and Cauchy–Schwarz all \(|\int h\,d\nu|\) are then at most \(1/10\). Write \(u^t X_l u=c_l+b_l\cos2\theta+d_l'\sin2\theta\), so \(c_l=\operatorname{tr}X_l/2\), \(b_l^2+(d_l')^2=c_l^2-\det X_l\). Thus the stacked pair of vectors \(b,d'\) has Euclidean norm at least \(\sqrt{.24}\lambda\) by (M11). The two vectors \((\operatorname{tr} A_h X_l)_l\) for the second harmonics equal the product of the two-by-two moment matrix of \((\cos2\theta,\sin2\theta)\) with that pair, plus two multiples of \(c\) of size at most \(1/10\) each. The matrix has least eigenvalue at least \((1-\sqrt2/10)/2\) by the two fourth harmonics. The stacked output norm is at least
\((1-\sqrt2/10)\sqrt{.24}\lambda/2-\sqrt2\,\lambda/20>\sqrt2\,\lambda/20\), a contradiction. By (M12) and \(|A_h|_F\le1\), for large \(R\) there are therefore a pattern and one of the four \(h\)'s with
\[
                     |\operatorname{tr} A_h D_s|\ge \lambda/25. \tag{M18}
\]

For \(A\in{\rm SL}(2,\mathbb R)\) use \(\pi(A)f(v')=f(A^{-1}v')\) on complex functions homogeneous by \(f(t v')=|t|^{-1}f(v')\) for \(t\ne0\), with normalized circle \(L^2\) norm. This is a unitary representation. Indeed the angular map \(u\mapsto A u/|Au|\) has derivative \(1/|Au|^2\) by determinant one. Thus the probability measure \(|f|^2d\theta/(2\pi)\) of a unit vector is pushed forward by that angular map for \(\pi(A)f\). The difference of integrals of any test of modulus at most 1 is then bounded by \(2\|\pi(A)f-f\|\), by Cauchy–Schwarz.

Take this probability for \(\nu\). Choose \(z>0\) in (M8) so that
\[
      \tfrac12\min(a\lambda,L^{-30})
                 \le r=z\lambda\le\min(a\lambda,L^{-30}),
\]
possible by (M11). Use (M18) and a periodic primitive \(\gamma\) of \(h\), chosen with \(\|\gamma\|_\infty\le1\). Under \(U_s(z)\) the change of this test at angle \(\theta\) is
\[
     -\sigma z h(\theta)u^t D_s u+O(L^{14}r^2)
\]
uniformly. In fact the change of angle for \(u\mapsto u+w\) is \((-J_0u)^t w+O(|w|^2)\) when \(|w|\le1/2\), by writing the argument in the basis \(u,-J_0u\) and expanding arctangent. Now apply (M12)–(M13), using \(\|\gamma''\|_\infty\le4\). Hence \(\|\pi(U_s(z))f-f\|\ge c r\). This holds for every unit \(f\), allowing \(s\) to depend on it.

For the actual transfers each relative matrix to the baseline, taking the baseline inverse on the left, is \(B U_s(z) B^{-1}\). The common conjugation is unitary in this representation. Thus in the list of vectors \(\pi(T_W)f\), with \(T_W\) the full transfer of word \(W\), there are two a distance \(\ge c r\) apart, one coming from the baseline. For \(n\) unit vectors \(f_i\) the identity
\[
              1-\left\|n^{-1}\sum_i f_i\right\|^2
                   =(2n^2)^{-1}\sum_{i,l}\|f_i-f_l\|^2
\]
gives a loss of at least \(c r^2/L^{68}\) in norm of the average, since \(n\le L^{34}\). As \(a^2=R^{-1}\), (M11) implies (M15), absorbing constants into the excess powers of \(L\). Fixed transfer factors on either side of all the words do not affect the estimate.

## 6. Producing the large transfers

At level zero use the random suffix of \(M_0\) in (M5), choosing each word independently and uniformly from \(\mathcal W_0\). At positive level \(j\) use the random suffix of \(M_j\), independently choosing \(W\) in each \(P_{j-1}(W)\) from the preceding list. At given parameters, if the relevant baseline has a subinterval with norm \(\ge R^{100}\), the fixed first piece of the mirror already contains one. Otherwise apply (M15) to each independent piece.

More precisely, for the probability and net argument use success at the net points with norm **at least \(2R^{100}\)**. In the baseline test here we may replace \(R^{100}\) by \(2R^{100}\). Every use of this condition in §5 still holds with a factor 2 in the bounds for the baseline and its inverse, absorbed by the stated \(R^{205},R^{210}\) bounds and the absolute constants. Thus for a net point not covered by the fixed piece, the norm of the expected representation of transfer on the random suffix is bounded by \(\exp(-L^{20})\). Indeed independence multiplies the expectations in transfer order, including the fixed factors. At level zero the loss in (M15) is at least \(L^{-150}/2\) over at least \(L^{200}\) pieces. At positive levels the loss per piece is at least
\[
           L^{-1050}\min(1,L^{1100}/T)
\]
by (M7), \(R\omega\ge L^{-300}\), and use of (M15) at level \(j-1\). There are at least \(T/L^2\) pieces.

For \(f_0(v')=1/|v'|\) the matrix coefficient with the unit vector \(f_0\) is \(\int |A^{-1}u|^{-1}\,d\theta/(2\pi)\ge1/\|A\|\). Thus the probability of norm below \(2R^{100}\) on the suffix is at most \(2R^{100}\exp(-L^{20})\). Take nets of \((\omega,\xi)\) in the ranges (M7) of mesh \(R^{-1000}\), and both signs. Their sizes are polynomial in \(R\). We can therefore fix a realization with the stated success at every net point. If all subintervals at some parameters had norm below \(R^{100}\), the interaction-series estimate of §1 on each such subinterval, of length at most \(R^3\), would give norm below \(2R^{100}\) on all of them at the nearest net point. The exponent in that estimate is at most \(C R^3 R^{200}R^{-1000}\). This proves (M7). The induction only uses the list already constructed at the step in question, so the choices are consistent through \(J\).

## 7. Converting a large transfer into a periodic trial

We include the conversion because a large transfer through a general block need not give a small value of every solution in its interior. Fix the parameters of (M2) with a solution for the final period and an applicable \(j\) in (M7). Write \(M=M_j\) and \(A=T_\beta(|M|,0)\) on a copy of \(M\). Some transfer from its start to a point in it has norm at least \(R^{50}\), since a segment transfer is the product of one prefix transfer and the inverse of another.

The following elementary interval bounds suffice. On any unit interval of a solution, the endpoint bounds are
\[
    |\psi(x)|+|\psi'(x)|\le C\|\psi\|_{L^2(\text{interval})},
       \quad \|(\psi,\psi'/\omega)(x)\|\le C R^2
                                      \|\psi\|_{L^2(\text{interval})}.
                                                                    \tag{M19}
\]
Indeed \(\|\psi''\|_2\le 20\|\psi\|_2\) by (M2), and integration twice from an endpoint leaves an affine function with both coefficients bounded by \(C(\|\psi\|_2+\|\psi''\|_2)\), by the positive Gram matrix of \(1,x\) on \([0,1]\). Use \(\omega^{-1}\le R^2\). In the interior the same bound follows from an adjacent unit interval on one side. A mismatch of the state between the two ends of an interval of length at least 2 can be patched to give periodic data with an \(H^2\) correction of norm at most \(C\) times the mismatch. Use the cubic polynomials \(1-3x^2+2x^3,x-2x^2+x^3\) at the left over one unit interval and extend by zero, with data the differences in value and derivative. The derivative difference costs at most 3 times the state mismatch. The resulting residual in \(-\omega^{-2}\partial_x^2-\sigma\beta-\xi\) has norm at most \(C R^4\) times the mismatch.

There are three cases.

* If \(|\operatorname{tr} A|\ge R^{20}\), cut the period between the two copies of \(M\) in each \(P_j\). For the state \(y\) at a cut, the two adjacent outer ends have states \(A^{-1}y,Ay\). Hence \((\operatorname{tr}A)y=A^{-1}y+Ay\). Take an interval between cuts with maximal solution \(L^2\) norm, using periodicity of its modulus. At **both** ends of this interval the cut state has norm at most \(C R^{-18}\) times that maximal norm, by (M19) on the respective sides and the trace identity. Patching gives a periodic trial on an interval of type \(M W M\) with relative residual \(\le C R^{-14}\).
* If \(|\operatorname{tr} A|<R^{20}\) and \(\|A\|\ge R^{34}\), the least singular value of \(A-I\) is at most \((2+R^{20})/(\|A\|-1)\), since \(\det(A-I)=2-\operatorname{tr}A\). Take the corresponding unit initial state on \(M\) itself. The mismatch is at most \(C R^{-14}\) and the solution norm is at least \(c R^{-2}\) by (M19). The patched trial has relative residual \(\le C R^{-8}\).
* Otherwise \(\|A\|<R^{34}\). Take a unit starting state stretched by a factor at least \(R^{50}\) by the large prefix. Its solution norm on \(M\) is at least \(c R^{48}\). The mismatch is at most \(1+R^{34}\), so the patched trial has relative residual \(\le C R^{-10}\).

In each case the correction has norm \(o(1)\) relative to the original solution on the trial interval. The spectral theorem now gives (M3), with an eigenvalue of one of these periodic intervals.

## 8. Counting these trials

Use level zero if \(\omega\ge1/2\), otherwise take the first \(j\ge1\) to which (M7) applies. A periodic trial on length \(p\le p_j\) can use only the first \(C(1+p_j\omega)\) eigenvalues, by comparing with the free periodic eigenvalues \((2\pi k/p)^2/\omega^2\) and the sup bound on \(\beta\). Each label specifies the level, the sign, the chosen interval type and the index. There are at most \(1+L^{34}\) interval types per level. Thus there are at most \(R L^{238}\) labels at level zero by (M6). At level \(j\ge1\), \(\omega\le L^{1100}/T^{j-1}\), also valid for \(j=1\). The count is bounded by \(C L^{34} R L^{200+1100}T\) there. Summing over \(J\le L\) proves the bound \(R L^{2740}\) in §1. This finishes the one-dimensional construction.

## 9. From the count to a tensor Maxwell gap

The remaining reduction uses the mechanism of attempt B, §§3.1, 3.2 and 3.9. We give details with the present level counts so that the proof is checkable without assuming the seed statements.

### 9.1. Periodic spectral and separation facts

In a positive compact interval, every spectral value for periodic bounded uniformly positive matrix permittivity is an eigenvalue on some quasi-periodic cell. Here we need only this direction. The full magnetic form on all fields is the sum of the divergence-free part and zero on longitudinal fields, as in §1 of [NOTES.md](NOTES.md). For a positive spectral value take unit vectors in its operator domain on the divergence-free part with residual tending to zero. By the Fourier grouping of those notes we can select cell sections with ratio of residual norm to input norm tending to zero, since the squared norms integrate. To see the section equations, take the three fields \(H,\ E=\varepsilon^{-1}\operatorname{curl}H,\ \operatorname{curl}E\) on the whole space. In the cells their relations are preserved by the diagonal Fourier multipliers and bounded multiplication. In particular one can select normalized cell inputs satisfying all the equations up to just the last residual, including exact divergence zero.

Quasi-momenta can be taken convergent along a subsequence. Factoring out each Bloch exponential gives periodic fields with derivatives shifted by \(i\kappa\). The \(L^2\) norm of \(\operatorname{curl}H\) on the cell is bounded by the energy identity and the upper coefficient bound. With divergence zero this bounds the periodic representatives in \(H^1\) by Fourier series. Thus they converge along a subsequence strongly in \(L^2\) by finite-frequency truncation and weakly in \(H^1\) by boundedness and diagonal extraction. Passing to the equations in distributions gives an actual solution of norm one at the limiting quasi-momentum. The argument works with any fixed period and requires no uniform bound for the size of the cell.

Take \(\beta\) just constructed, let \(\beta_i=\beta(x_i)\), and use the diagonal tensor
\[
       \widehat\varepsilon=
     \operatorname{diag}(1-\beta_2+2\beta_3,\ 1+\beta_1+\beta_3,\
                                           1+2\beta_1+\beta_2).
                                                                    \tag{M20}
\]
Each entry is independent of its own coordinate. For a positive eigenvalue \(\lambda\) (now always the Maxwell spectral parameter), the electric field \(E=\widehat\varepsilon^{-1}\operatorname{curl}H\) is nonzero and solves
\[
      \operatorname{curl}\operatorname{curl} E
           =\lambda\widehat\varepsilon E,\qquad
                      \operatorname{div}(\widehat\varepsilon E)=0 .
\]
The space of electric solutions at given \(\lambda,\kappa\) is finite dimensional. Indeed it injects by curl into the magnetic eigenspace, whose unit ball is compact by the preceding Fourier argument. All electric solutions are smooth. For details, take the longitudinal Fourier projection \(Q\), zero at momentum zero. If \(E\) is in \(H^k\) on the cell with its Bloch phase removed, \((1-Q)E\) is in \(H^{k+2}\) by the double curl equation in Fourier variables, since (M20) is smooth. Also \((1+Q(\widehat\varepsilon-I))E=(1-Q)E\). The inverse series on the left preserves each integer \(H^m\). At power \(l\ge m\) the Leibniz rule distributes the derivatives on the input and at most \(m\) factors, with total norm bounded by \(C_m(1+l)^m(3a)^{l-m}\) on \(H^m\), since \(Q\) commutes with the derivatives. This series converges. Induct and use Fourier Cauchy–Schwarz with arbitrary powers for smoothness.

Put \(g=\operatorname{diag}(-1,0,1)\), with entries \(g_i\), and
\[
        \alpha=(-\beta_1,-\beta_2,\beta_3),\qquad
        S=\sum_i g_i\alpha_i,\quad D=\sum_i\alpha_i .
\]
Then \(\widehat\varepsilon_i=1+S-g_i D\). Since \(\partial_i S=g_i\partial_iD\), the divergence equation gives
\[
  \operatorname{div}(gE)=-\lambda(1+S)\Psi,\qquad
  \operatorname{div}E=-\lambda D\Psi,
\]
where the first equality defines \(\Psi\). The map \(E\mapsto gE-\nabla\Psi\) preserves the solution space. Indeed the \(i\)-th component of double curl of \(gE\) is
\[
    \partial_i(\operatorname{div}(gE)-g_i\operatorname{div}E)
       +\lambda\widehat\varepsilon_i g_i E_i
      =\lambda\widehat\varepsilon_i(g_i E_i-\partial_i\Psi).
\]
The map is symmetric in the \(\widehat\varepsilon\)-weighted inner product and has Rayleigh quotients in \([-1,1]\), since gradients are orthogonal to the solution space by integration by parts and the weighted divergence condition. Choose an eigenvector, with eigenvalue \(\nu\). Then
\[
             (g_i-\nu) E_i=\partial_i\Psi,\qquad
             \Delta\Psi=-\lambda(1+S-\nu D)\Psi .
\]
If \(\nu=g_j\), a nonzero \(\Psi\) gives the two-dimensional equation
\[
                     -\Delta u=\lambda\widehat\varepsilon_j u    \tag{M21}
\]
in the other two coordinates, with their prescribed quasi-periodic data. When \(\Psi=0\) only \(E_j\) can be nonzero and \(\partial_j E_j=0\), giving (M21) as well.

Otherwise \(\Psi\ne0\), and the separated differential operators
\[
                  A_i=-(g_i-\nu)^{-1}\partial_i^2-\lambda\alpha_i
\]
satisfy \(\sum A_i\Psi=0,\ \sum g_i A_i\Psi=\lambda\Psi\). They have simultaneous orthonormal product eigenfunctions on the cell. Indeed each factor has a complete eigenbasis by compact resolvent, also when the leading coefficient has the opposite sign by taking the negative operator. Completeness of products follows by successive expansion. Choose a product with nonzero coefficient of \(\Psi\). Integrating against it, the three eigenvalues are \(\lambda(-s,2s-1,1-s)\) for some real \(s\). Its factors solve
\[
 \begin{split}
    -\psi_1''&=\theta_1(s+\beta_1)\psi_1,      &\theta_1&=\lambda(1+\nu),\\
    -\psi_2''&=\theta_2(1-2s+\beta_2)\psi_2,   &\theta_2&=\lambda\nu,\\
    -\psi_3''&=\theta_3(1-s+\beta_3)\psi_3,    &\theta_3&=\lambda(1-\nu).
 \end{split}                                                     \tag{M22}
\]
Here \(-1<\nu<1,\ \nu\ne0\).

### 9.2. Two or three factors

Restrict now to \(\lambda\in[1,2]\). We cover the possible values by short closed intervals. First consider (M21), and also the case of (M22) with one \(|\theta_j|<\omega_*^2\). These give in the remaining two coordinates an eigenvalue of \(-\Delta-\lambda\widehat\varepsilon_j\) of modulus at most \(2\omega_*^2\). Indeed for (M22), by the energy identities in each coordinate, \(s\ge-a,\ 1-s\ge-a,\ \operatorname{sgn}(\nu)(1-2s)\ge-a\). Apply the two-dimensional operator to the product of the two remaining factors. The multipliers of the products, in order of omitted index \(1,2,3\), are
\[
 -\theta_1(s-\beta_2+\beta_3),\quad
  \theta_2(2s-1+\beta_1-\beta_3),\quad
 -\theta_3(1-s+\beta_1+\beta_2).
\]
This proves the eigenvalue assertion by the spectral theorem on the cell.

The two-dimensional operator separates by products as above. Each near-zero eigenvalue implies
\[
      |c_1 \xi_1+c_2\xi_2-1|\le 2\omega_*^2 ,
\]
where \((c_1,c_2)\) is \((1,2),(1,1)\) or \((2,1)\) from (M20), \(\mu_i=c_i\lambda\) and the signs in (M2) are those of the associated coefficients of \(\beta_i\). Each \(\xi_i\ge-a\), so \(|\xi_i|\le2\). Replacing them by labels from (M3) gives an error of at most \(2\omega_*^2+3\tau\). For any label pair the resulting sum at the smaller of two admissible \(\lambda\)'s is at least \(1-2\omega_*^2-3\tau\), and its decrease is at least the sum less \(3a\), multiplied by the difference of \(\lambda\)'s divided by the larger \(\lambda\), by (M4). Hence the admissible set per pair has diameter \(O(\omega_*^2+\tau)\). There are at most \(3(R L^{238})^2\) pairs. The total length of their covers tends to zero by the choice of \(\omega_*\).

In the remaining case put \(A=\theta_1,\ B=\theta_3,\ C=|\theta_2|\). For \(\nu<0\) interchange indices 1 and 3 and replace \(s\) by \(1-s\), retaining the negative sign of the second potential in (M2). In this notation
\[
       A+B=2\lambda,\qquad A-B=2C,\qquad
       f_1(A)=s+O(\tau),\quad f_3(B)=1-s+O(\tau),\quad
       f_2(C)=1-2s+O(\tau).                                    \tag{M23}
\]
The errors are each bounded by \(\tau\) by (M3). In fact each unperturbed right side is at least \(-a\) by the one-dimensional energy identity, and at most \(1+2a\), with \(s\le(1+a)/2\). The three arguments are in \([\omega_*^2,4]\), and at most one is below \(1/4\), since \(A\ge1\) and \(B+C=\lambda\). Thus the number of labels including the sign and the small index is at most
\[
                 8(R L^{238})^2 R L^{2740}.
\]

For completeness the diameter per triple is at most \(200\tau\). Take two solutions with the same label and \(A'\ge A\). Put \(h=f_1(A)-f_1(A')\ge0\). Then \(f_3(B')-f_3(B)=h\) up to \(4\tau\), and \(f_2(C')-f_2(C)=2h\) up to \(6\tau\). If \(h>4\tau\), monotonicity forces \(B'<B\) and \(C'<C\), contradicting \(A-B=2C\) and its primed equality. Thus \(h\le4\tau\). The other two changes have moduli at most \(8\tau,14\tau\). Since \(f_3(B),f_3(B')\ge.45\), (M4) gives \(|B'-B|\le80\tau\). If \(f_1(A)\ge1/4\), (M4) gives \(A'-A\le100\tau\). Otherwise \(f_2(C)\ge.45\) and (M4), \(C,C'\le2\), give \(|C'-C|\le75\tau\) (also \(f_2(C')\ge .45\) by (M23) for small contrast). Hence \(A'-A\le230\tau\). This proves the diameter estimate.

These last triples also cost \(o(1)\) total length since \(\tau=R^{-7}\). The number of intervals in both covers is at most \(R^3 L^{3250}\) for sufficiently large \(R\). Their complement in \([1,2]\) contains an open interval of length at least \(c R^{-3} L^{-3250}\). By §9.1 this interval has no spectrum of the tensor magnetic problem.

## 10. Passage to an admissible scalar dielectric

Set \(\bar b=(1-\delta/8)^{-3}\), \(m'=\bar b(1-.001\delta^2)/(1+3a)\). The tensor \(\varepsilon^*=m'\widehat\varepsilon\) satisfies
\[
         \bar b(1-\delta^2/64)\le\varepsilon_j^*<\bar b .
\]
Indeed \(6/512+.001<1/64\). Also \(m'\to1\). All spectra scale by \(1/m'\). Write \(\rho_j=(1-\varepsilon_j^*/\bar b)^{1/2}\le\delta/8\), smooth and independent of \(x_j\). Let \(s_N(t)\) be the square wave of period \(p_J/N\), with values \(1,-1\) on successive equal halves of that period. For integer \(N\to\infty\) use
\[
              \varepsilon_N(x)=\bar b\prod_j(1+\rho_j(x)s_N(x_j)).
\]
It is \(p_J\)-periodic in each variable and scalar, with \(1\le\varepsilon_N\le1+\delta\) for small \(\delta\), by \(((1+\delta/8)/(1-\delta/8))^3=1+(3/4)\delta+O(\delta^2)\).

We show the middle closed half of the scaled interval is free of spectrum for all sufficiently large \(N\), with \(\delta\) fixed. Otherwise take normalized quasi-periodic magnetic eigenfields along a subsequence with positive eigenvalues tending to a point \(\lambda\) of this closed interval and quasi-momenta tending to a limit. As in §9.1 take \(H_N\to H\) strongly in cell \(L^2\) after removing the Bloch factors, also weakly in \(H^1\). Thus \(H\ne0\). The bounded fields \(D_N=\operatorname{curl}H_N,\ E_N=\varepsilon_N^{-1}D_N\) have weak limits \(D=\operatorname{curl}H,\ E\), using the limiting Bloch data. The equations pass to \(\operatorname{div}H=0,\ \operatorname{curl}E=\lambda H\).

Here are details identifying the constitutive relation. In the formulas for products below we use the periodic representatives after removal of the Bloch factor. Ordinary divergence of \(D_N\) and ordinary curl of \(E_N\) are bounded in \(L^2\) because of the equations with bounded quasi-momenta. Take periodic correctors
\[
       w_N={\bf e}_j\,\frac{1-\rho_j^2}{1+\rho_j s_N(x_j)}
                ={\bf e}_j(1-\rho_j s_N(x_j)).
\]
They converge weakly to \({\bf e}_j\) and have bounded curl. The fields \(\varepsilon_N w_N=\varepsilon_j^*{\bf e}_j\prod_{i\ne j}(1+\rho_i s_N(x_i))\) converge weakly to \(\varepsilon_j^*{\bf e}_j\) and have bounded divergence. The derivative bounds follow since derivatives in question do not hit the rapidly varying coordinate of any square wave. The weak limits follow by testing the products of waves against polynomials in the Fourier exponentials and approximating the \(L^2\) tests, absorbing the fixed smooth factors. Every nonconstant product has its nonzero Fourier support escaping to infinity.

For two weakly converging cell \(L^2\) sequences with respectively bounded divergence and curl, their scalar products converge in distributions to the product of the weak limits. Indeed absorb a smooth test in the first sequence, preserving bounded divergence. Its longitudinal projection then converges strongly in \(L^2\) by Fourier truncation, and the transverse projection of the second likewise, since the derivatives bound these respective high-frequency tails. Orthogonality and strong times weak convergence give the assertion, using conjugation if needed. Applying this to \(D_N\cdot w_N=(\varepsilon_N w_N)\cdot E_N\) gives \(D_j=\varepsilon_j^* E_j\). This yields a tensor eigenfield in the excluded interval, a contradiction.

Thus the scalar dielectric has a spectrum-free interval of length at least \(c R^{-3}L^{-3250}\) in \([1/2,3]\). It lies in a gap as defined in the question. To check endpoints and units directly, the full-space electric form operator \(\varepsilon_N^{-1/2}\operatorname{curl}\operatorname{curl}\varepsilon_N^{-1/2}\) has a spectral point within \(\delta s\) of \(s\) for every \(s>0\). Test it on \(\varepsilon_N^{1/2}v\) using a unit transverse packet \(v\) supported in Fourier space arbitrarily close to \(|p|^2=s\), as in (1) of NOTES.md. Positive spectra agree with the magnetic problem by the same argument there. Taking \(s=1/4,8\) gives both required endpoints of the enclosing component and a bounded midpoint. This proves (M1) for sufficiently small \(\delta\), with the claimed cell size by (M6). For the remaining range use a fixed example at some sufficiently small contrast and decrease the absolute lower constant, increasing the cell-size constant if needed. The coefficient may be merely measurable, as permitted.

## 11. Checks and limitations

**Numerical.** The scripts check_mirrors.py and check_maxwell.py and the corresponding output files check the frame identities, deterministic pulse and recurrence inequalities, the sign covariance and nonlinear remainder, projective motion and unitarity, the three cut estimates, parameter scales, separation, laminate identities and counting. They use small transfers, including exhaustive signs for eight subintervals. These tests do not construct or diagonalize the full large period. In the frame test, an initial minimization by objective tolerance was refined by solving the balance equation for the last digits. A proposed stronger bound \(20/T\) on the peak fraction in the repeated-block test failed on a hyperbolic example. The proof uses (M14) with its growth-dependent length \(H\).

**Heuristic / limitation.** There are still three essentially independent labels in (M23), and the construction pays two powers of contrast in the tensor variation. The argument gives no indication that the lower power 12 is the best possible.

**Sources.** The diagonal tensor, separation and product lamination, use of the unitary representation and the last diameter argument follow the supplied attempt B, §§3.1–3.2, 3.5 and 3.9. The supplied citation check §2.1 [U] also attributes the separation idea to the earlier user8485720/maxwell-bethe-sommerfeld manuscript. I have rederived these arguments here. The new parts are the nested word construction, its uniform response estimate with a finite number of choices, and the use of a general large transfer for the local counts. The operator background is as listed in §6 of NOTES.md. No external separation, probability, div–curl or homogenization theorem is assumed.
