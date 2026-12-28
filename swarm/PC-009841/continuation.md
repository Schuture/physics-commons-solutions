# Polynomial TV sampling beyond the independent-proposal window

**Proved using the first integer sign certificate.** Fix $\xi>0$. For sequences approaching a positive critical point as in [window.md](window.md) the full polynomial-time TV theorem holds whenever
\[
                         (\Delta_m)_+=O(m^{-1/4-\xi}).             \tag{1}
\]
The degree of the polynomial may depend on $\xi$. In particular for $\Delta_m\asymp m^{-a}$ with $1/4<a<1/3$ this is a polynomial sampler in a regime where **every** selection from polynomially many circuit-independent candidates fails with TV tending to one. This result adds a shrinking region on the side $\beta>1$. It does not resolve a fixed parameter strictly on that side.

The proof combines the clicked-space harmonic approximation of [harmonics.md](harmonics.md) with the polynomial relaxation bound of [mixing.md](mixing.md). The estimator has arbitrarily high inverse polynomial accuracy, allowing generous bounds on the number of steps. We include finite tests to obtain a single algorithm. The active count is given, and the same finite precision and efficient parameter conventions as in containment.md apply.

## 1. A certified evaluation error

For now use $s$ for the **pair count** $n/2$, and $k$ for the harmonic degree, with $k_{\rm act}$ active inputs. Fix any requested accuracy exponent $A>0$. We prove that at a sufficiently large fixed degree in the regime (1), signed weights $w_U(S)$ computable in polynomial time satisfy
\[
                 \mathbb E_U\sum_S |w_U(S)-P_U(S)|\le m^{-A}      \tag{2}
\]
for all sufficiently large $m$. We can always take positive parts without increasing the error. All estimates are uniform along sequences with the stated limits and bound (1).

Use the notation $T_s,p_W,B_J,R_J,G_i$ of [containment.md](containment.md). In a fixed sector and mask the likelihood against the independent reference is $L=T_s L_{\rm in}$. Approximate it by $L^{[k]}$ of Section 4 of harmonics.md. For a finite test put $P_J=B_J^{[k]}$ locally, and $P_*=\max_J|P_J|$. Put $M=m^B$ for a fixed positive integer $B$ to be selected. Call a plane good when $g_i/g_s\le M G_i/G_s$ for $0\le i\le 2s$ as in Section 3 of window.md. Take $A_J$ of (17) there with this $M$ in (13), using its rational grid and $D_0$. All its estimates (13)–(15) hold for every fixed $B$, with constants depending on $B$.

For any cutoffs $0\le J_0\le J_1\le n$ the mean absolute error at this mask under Haar is at most
\[
 \begin{split}
  e_{n,h}={}&(1+\sqrt{P_*})(2s+1)/M\\
  &+\left[
       \max_{J\le J_0}|B_J-P_J|
       +\sum_{J_0<J\le J_1}(B_J+|P_J|) A_J
       +\sum_{J>J_1}|P_J| A_J
    \right]^{1/2}
       +\left[\sum_{J>J_1}R_J\right]^{1/2}.                       \tag{3}
 \end{split}
\]
Indeed bad planes have probability at most $(2s+1)/M$ under $T_s$, by Markov applied to each ratio. Conditional on a plane with nonzero mass, $L_{\rm in}$ has mean one, and the projected internal score has second moment bounded by $P_*$ by twirling. This gives the first term. On good planes apply (2) of harmonics.md and use $p_W(J)\le A_J$. For the high spins multiply the square root of $\sum_{J>J_1} p_W(J) B_J$ by $T_s$ and apply Cauchy–Schwarz under the unweighted Haar plane law with (2) of containment.md. This proves (3).

In all sectors take the better of the projected estimator with the best certified cutoffs and the zero estimator with error one. Use zero when the indicated formulas are unavailable, for example for $h<2$, $k>n$ or $k_{\rm act}<2$, except in the vacuum with exact weight. The choice depends on $m,n,h,k,k_{\rm act},B$ only. Keep $n\le m^2$. Weight the sector errors by the reference count probabilities of Section 5 of containment.md, adding the omitted mass. This certifies (2) after summing signed sector estimates weighted by the physical total probabilities and reference mask masses. The data used for this test never depend on the particular circuit. All formulas are finite. Only rational arithmetic and square roots are needed at rational physical means. Use upper rounding with overall slack at most, for example, $m^{-A-3}$.

To see that the bound works, restrict to $|n-k_{\rm act}s_{\rm phys}|+|h-m p_m|\le C\sqrt{m\log m}$ with $s_{\rm phys}=\sinh^2r_{\rm phys}$ and $p_m$ the click fraction at the current physical mean. Its complement costs at most $m^{-A-3}$ for a sufficiently large fixed $C$ by Section 4 of window.md. On these counts $\eta_+=O((\Delta_m)_++\sqrt{\log m/m})$ by (18) there. Take
\[
         0<\sigma<\min(\xi,1/12),\qquad
           J_0=\lfloor m^{3/4-\sigma}\rfloor,\quad
           J_1=\lfloor c_0 m\rfloor .
\]
The central maximum in (3) is $O_k(m^{-2\sigma(k+1)})$ by (1) of harmonics.md. Choose $\sigma(k+1)>A+3$. Throughout the spin range $P_*=O_k(m^{k/2})$ by that same polynomial formula. Choose $B>A+k+10$. On the remaining range $J>J_0$ we have $A_J\le e^{-cJ^3/m^2}$ by (15) of window.md since $J_0\gg m(\eta_++t_m)$. Also $B_J\le C'e^{C'J^4/m^3}$ up to $J_1$ by (16) there, so for sufficiently small fixed $c_0>0$ the two intermediate sums are smaller than any inverse polynomial. Finally the last sum in (3) is exponentially small by the strict rate inequality away from zero at the limiting critical point, (13) of twocopy.md, which uses the sign certificate. This proves (2).

In particular the procedure in (2) can be implemented by scanning fixed pairs $(k,B)$ in order of increasing $k+B$ until the finite test passes. One can cap the scan at $k+B\le m$ and use a finite fallback. The amount of work at fixed $k,B$ is polynomial by harmonics.md and Section 5 of window.md, including looking over both cutoffs. Along the sequences in (1) only a bounded initial segment of the scan will be needed for large sizes.

## 2. From weights to a sampler

We use a path from the critical point **downwards in squeezing** at fixed active count. Starting instead at zero squeezing could make the path traverse a fixed portion of the regime outside this particular estimate. Work with positive rational $x=s_{\rm phys}$ after rounding and $a=k_{\rm act}/m$. At $a(3+a x)\ge 2$ one can use the fixed test of containment.md in the region at fixed positive distance above the boundary, and the adaptive test of window.md near it. At the rounded boundary and throughout the approach from above, the latter passes eventually since $(\Delta_m)_+=0$ there. For $a(3+a x)<2$, put
\[
            x_c=(2-3a)/a^2,\qquad J=m^2,\qquad
                      x_i=x_c+(x-x_c)i/J,\quad 0\le i\le J.
\]
Near a positive critical point, $a$ stays in a compact subinterval of $(0,2/3)$ and $x_c-x=O((\Delta_m)_+)$ by the explicit formula for $\beta_m$. All the intermediate parameters therefore satisfy (1) with the same uniformity. Use the polynomial sampler of window.md at $x_c$ with sufficiently small fixed TV and Haar tolerances, then at each $x_i$ for $1\le i\le J$ run the chain $K$ of mixing.md for $L=m^2$ steps using the local probabilities from the positive part of the estimates in Section 1. If all weights vanish at an auxiliary observation take any fallback distribution there. Use a common unnormalized evaluator for the $m+1$ weights.

We give explicit error bookkeeping with a finite test. Denote the exact law at $x_i$ given the network by $\pi_i$. For the ideal chain in a stage, start at $\pi_{i-1}$. In that initial law discard the contribution from $n>m^2$. The remaining subprobability is dominated by $B_i\pi_i$ where
\[
          B_i=\max_{n\ {\rm even},\,0\le n\le m^2}
                          \frac{\Pr_{x_{i-1}}(n)}{\Pr_{x_i}(n)}.
\]
This follows since the conditional state at fixed $n$ is identical at all the positive means. Let $u_i=\Pr_{x_{i-1}}(n>m^2)$ and $b_i=\max(1,B_i)$, using upward bounds as needed. Through the ideal chain the dominated part remains dominated by $b_i\pi_i$. By (3) of mixing.md its terminal distance from the corresponding multiple of $\pi_i$ in half the $\ell^1$ norm is at most $b_i(1-1/(2Cm))^L$, where $C$ is a common upper constant of (2) there, taken at least one. The other part can cost at most $u_i$ in TV.

At stationarity the mean TV cost of one approximate step is at most $\sum_s |w_U(s)-\pi_i(s)|$. Indeed weight both joint laws of the true and auxiliary mask by these two different first-mask weights before normalization. For each auxiliary pattern the conditional TV times its true mass is bounded by the $\ell^1$ difference on that fiber, by first adjusting the mass, including in the zero case. Sum over the auxiliary patterns. Under the dominated part of the initial law this costs at most $b_i$ times the stationary bound at each **ideal** step by domination. Apply the Markov kernel telescoping identity with the ideal steps first. The mass $u_i$ of the discarded part is counted just once by bounding its final TV contribution trivially. If $e_i$ bounds the Haar mean of the $\ell^1$ error for the implemented weights, the resulting stage TV bound in Haar mean is
\[
                    u_i+b_i(1-1/(2Cm))^L+ L b_i e_i .            \tag{4}
\]
By TV contraction the bounds add over stages. This is a separate simple path estimate from (5) of mixing.md.

All terms in (4) can be bounded before sampling. At fixed limiting positive parameters, $u_i$ is smaller than every inverse polynomial uniformly by the total-count tail. Also $b_i$ stays bounded by the pair probabilities, since on $n\le m^2$ their log derivative in $x$ is $O(m+n)$ and adjacent $x_i$ differ by $O(m^{-2})$. The constant $C$ from (1)–(2) of mixing.md can use a rational upper bound on $e^{2r_c}=(\sqrt{1+x_c}+\sqrt{x_c})^2$ and grows at most by a fixed constant here. For example in its Section 1 take an integer $L_0>2C_1 e^{2 C_1+2}$ for the conditional tail cutoff and $C_r=2L_0$ by integrating that bound. Thus $J=m^2$ times the middle term in (4) tends to zero. Taking $A=12$ in Section 1 suffices with substantial slack for the last term. A common fixed pair $k,B$ works throughout the path for large $m$, by compactness or the uniform estimates in Section 1.


## 3. Precision and termination

Choose rational $\tau<\epsilon\delta/20$. Round $x$ to positive rational with TV cost at most $\tau$ as in Section 5 of containment.md, using error $O(\tau/m)$ or better. Take initial-sampler tolerances with mean TV cost at most $2\tau$ by bounding TV by one on its exceptional circuits. In the path test allow $e_i\le 2m^{-12}$ including weight error. Require the sum of (4) to be at most $\tau$, with outward rounding. Allocate an additional $\tau$ in TV over all the discrete auxiliary and conditional draws by ordinary dyadic rounding, for example to error $\tau/(2JL)$ per draw. These are finite tests. If the error or degree tests fail use the enumeration fallback at the target parameter in Section 5 of containment.md with budget $\tau$. Its use, including any initial-sampler fallback, occurs only at finitely many sizes along (1). Markov on total Haar-mean TV proves the requested guarantee for each size.

We detail why the $m^{-12}$ rounding allowance for (2) is feasible. Before taking positive parts, the projected likelihood in harmonics.md equals the physical sector's expected $F_k$ of the occupations in $S$, with zero on any photons outside, divided by $D_n(h)/D_n(m)$. Use the sum of the absolute binomial expansion coefficients times $(1+n)^k$ as a rational upper bound $C_k'$ on $\|F_k\|_\infty$, computed from the finite projections in that file. For operator norm input error $u\le (1+m^2)^{-1}$ the change of the expected value is at most $12 C_k' n u$, by telescoping the tensor powers and bounding their norms by $(1+u)^n$. Thus one may impose
\[
        12 \max(1,\max C_k')\, m^2 2^{m+m^2} u\le m^{-12}
\]
using the maximum over all retained sectors and path points. This controls the $\ell^1$ cost because the sector likelihoods are weighted by reference masses summing to at most one. The projection coefficient bit lengths are polynomial at each fixed degree. Dyadic entry precision giving this operator norm guarantee costs polynomial bits. In weights from a given $x_i$ a single common square root $(1+x_i)^{-k_{\rm act}/2}$ cancels in the local conditional, so exact rational relative weights suffice after the input rounding. Upper bounds on the initial and fallback sampler precision can be imposed as well. All tests depend only on size and physical parameters. The actual number of path stages, steps and local evaluations per step is polynomial. No implementation of this extension is needed for the narrower [reference executable](classical_sampler.py), which only implements the original containment test.

The two ingredients in this theorem play different roles. The harmonic estimate gives inverse polynomial mean error without capping the exponentially large scores on likely masks. The mixing inequality avoids a polynomial bound on that cap. For evaluation after resolving further directions, see [recursive.md](recursive.md).

