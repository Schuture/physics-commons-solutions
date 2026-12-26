**Summary — proved.** Choose a nonzero eigenvalue of the block density with probability equal to that eigenvalue, counting multiplicities. Its negative natural logarithm has a central limit theorem with variance scale $\tfrac13\log n$. This determines the leading and square-root terms in the log rank required to keep any fixed proportion of the Schmidt weight. The proof uses local bounded approximations to increments of the logarithm acting on the ground vector, obtained by smearing and clipping the lattice energy.

# Appendix W. A Gaussian limit for the Schmidt weights

## W.1. Statement and reduction to a vector estimate — proved

Use the notation of [VARIANCE.md](VARIANCE.md), including $X$, $n\le N/2$ and the even circumference $N$. In addition to the inputs there we need the compressed energy density estimate and classification of [FIELDS.md](FIELDS.md) I.1–I.5. Write $m=\tfrac13\log n$, and let $\Phi$ be the standard normal distribution function. Uniformly over the rings as $n\to\infty$,
\[
       \Pr\{X\le S_N(n)+x\sqrt m\}\longrightarrow\Phi(x)
                                  \qquad (x\in\mathbb R).              \tag{W1}
\]
For fixed $0<\varepsilon<1$ let $r_\varepsilon$ be the least number of Schmidt weights summing to at least $1-\varepsilon$. These weights are the squares of the Schmidt coefficients. Then
\[
       \log r_\varepsilon=m+\sqrt m\,\Phi^{-1}(1-\varepsilon)
                                                   +o(\sqrt m).       \tag{W2}
\]
This uses the bounded error of milestone 2(a) to replace $S_N(n)$ by $m$ at this precision. For comparison, see the prediction for the spectrum in [Calabrese and Lefevre, (2),(6),(7),(9)](https://arxiv.org/pdf/0806.3059v2). We need no estimates on the Rényi moments at orders different from one. Our argument concerns a central window under the probability weighting and does not give the maximum Schmidt weight.

Let $A=-\log\rho_I-S_N(n)$ act on the block $I$ of $n$ sites. Give the logarithm any finite real value on the kernel. Then $A\Omega_N=\widehat z_I$. For **any** selfadjoint $B$ on the block and $u\in\mathbb R$,
\[
        \|(e^{iuA}-e^{iuB})\Omega_N\|
                            \le |u|\|(A-B)\Omega_N\|.                \tag{W3}
\]
Indeed a Duhamel integrand, up to a phase factor of modulus one, is
$e^{i(u-t)B}(A-B)e^{itA}\Omega_N$. In the last exponential acting on the vacuum replace $A$ by the corresponding operator on the complement using the Schmidt expansion. It then commutes past $A-B$ and drops out of the norm. Thus a mean-square estimate on the vacuum alone suffices for comparison of characteristic functions.

We use the decomposition (V17) at both ends. Write $u_s=E_s-E_{\lfloor s/2\rfloor}$ for a term of scale $s$, dropping the top term if necessary for the rounding convention. We construct, for all sufficiently small $0<\delta<1/10$, selfadjoints $Y_s$ with zero vacuum mean. Measured from the corresponding endpoint, they have support in $[\delta s/4,s]$ and satisfy
\[
 \begin{split}
    \|Y_s\| &\le C\delta^{-C},\\
    \|u_s-Y_s\Omega_N\|&\le C\delta^\alpha ,\\
    \|1_{\{D_H> v/r\}}Y_s\Omega_N\|&\le C\delta^{-C}(r/s)^\alpha
                                   &&(1\le r\le s),\\
    \|1_{\{D_H\le v/r\}}Y_s\Omega_N\|&\le C\delta^{-C}(s/r)^\alpha
                                   &&(s\le r\le N).                 \tag{W4}
 \end{split}
\]
Here $\alpha>0$ is absolute. We require only $s\ge s_\delta$ and $N/s\ge R_\delta$ with finite thresholds depending on $\delta$. For any fixed $\delta$ only a bounded number of terms are then lost on either side. We can also require $s\le n/8$. Rounding supports within these bounds is understood.

## W.2. Energy smearing on comparable circles — proved

Use the energy density $\bar h$ of (I1) averaged over a fixed number of sites. With the notation of (I9) the point limit on finite energy corners is
\[
          N^2(\bar h-e_\infty)\ \longrightarrow\
             -\pi v/6+\tfrac{2\pi v}{3}(T_++T_-) .                \tag{W5}
\]
Indeed use I.4 and the four diagonal tests of I.5. In the unit vector proportional to $J_{+,-1}^z\Omega$ the expectation of $T_+$ is $3$. The zero modes have spin one by (I8), giving $2$, and $2\sum_{a,n>0}\|J_{+,n}^a\psi\|^2=1$ by the same bracket. This fixes that coefficient since the energy excess is $2\pi v$ in these units. The other chirality is identical. In the $k=1,j=0$ test the two zero modes have spins $1/2$ each, since the raising and lowering must stay within the minimal energy space of (I6) with charges $\pm1/2$ on each side. Every positive mode kills this vector by energy. Thus the two expectations are $3/4$ each, accounting for the full excess $\pi v$. The nonzero expectation $1/4$ of $M$ forces its coefficient to vanish. The vacuum value was calculated in I.5. This identifies all subsequential limits by the compactness there. Translation gives the corresponding limits for the density at any macroscopic location, with uniform convergence on finite corners using I.2 and suppression of momentum near $\pi$ by averaging.

On a line in units of $s$, use
\[
 W_{[a,b]}(x)=1_{[a,b]}(x)\frac{(x-a)(b-x)}{b-a},\qquad
 F_l=\tfrac12\big(W_{[0,l/2]}+W_{[0,l]}-W_{[l/2,l]}\big),
 \qquad f=F_1-F_{1/2}.
\]
The function $f$ has compact support in $[0,1]$ and a continuous first derivative, vanishing with its derivative at both ends. Its second weak derivative is bounded. Choose smooth $f_\delta$ supported inside $[\delta,1-\delta]$ with
\[
       \|f_\delta-f\|_{H^1(\mathbb R)}\le C\delta,\qquad
       \|f_\delta\|_{H^2(\mathbb R)}\le C.
\]
For example, cut off at distance $2\delta$ from the ends with transitions of width $\delta$ and mollify with a probability kernel of radius $\delta/2$. On the transition layers the initial function is $O(\delta^2)$ and its derivative $O(\delta)$, proving the two bounds for the cutoff. Translation by a distance $t$ changes the $H^1$ norm of a difference from the original function by at most $|t|$ times the $H^2$ norm, which gives the mollification bound.

Take a fixed smooth even probability density $b$ supported on $[-1,1]$. Average the selfadjoint
\[
                \frac{2\pi}{v}\sum_j s f_\delta(j/s)(\bar h_j-e_\infty)
                                                                    \tag{W6}
\]
under the physical dynamics at times $c\delta s t/v$, with density $b(t)\,dt$ and small fixed $c>0$. Coordinates increase into the block. At a right endpoint use the reflected density. First take the full dynamics, writing $Z_s$ for this average. Its operator norm is $O(s^2)$. Cutting the dynamics to the interval $[\delta s/2,s-\delta s/2]$ gives $Z_s^0$ with
\[
                \|Z_s-Z_s^0\|\le C s^2 e^{-c'\delta s}
\]
for $s\ge C/\delta$, by (14) applied to each fixed support, taking $c$ small enough.

We need two properties of this regularization. Let $P_i$ be the projection on $[i,i+1)$ for $sD_H/v$, $i\ge0$. For each fixed integer $p\ge1$ we have
\[
 \|P_i Z_s P_j\|\le C_p\delta^{-p}(1+i+j)^2(1+|i-j|)^{-p}.             \tag{W7}
\]
Before averaging use (I1) at scale $s/(1+i+j)$, rounding down, or the ordinary norm bound for small scales. The sum of absolute weights is $O(s^2)$. In the integral take out the phase $\exp(ic\delta(i-j)t)$. Each differentiation of the remaining evolution uses only the two bin deviations of norm at most one and a factor $c\delta$. Integrating by parts $p$ times gives (W7), using the unintegrated bound on the diagonal. In particular $\|Z_s^2\Omega_N\|\le C\delta^{-C}$ by inserting the bins twice. Explicitly one sums $(1+i+j)^2(1+|i-j|)^{-p}(1+j)^{2-p}$ over $i,j\ge0$, finite for $p>5$. The same bound for $(Z_s^0)^2$ follows from the cut estimate and the $O(s^2)$ norms.


Second, fix $B>4$ and take even comparison rings $M\sim Bs$ as $s\to\infty$. On this sequence the centered vector
\[
       (Z_s^0-\omega_M(Z_s^0))\Omega_M
                             \longrightarrow T(g_{B,\delta})\Omega            \tag{W8}
\]
in norm in the matched Hilbert space. Here $T$ uses the $z$ currents and includes $4\pi^2$ as in (V11), and
\[
          g_{B,\delta}(x)=B^{-1}\int b(t) f_\delta(Bx+c\delta t)\,dt
\]
with periodic extension from the scaled support. Indeed the time average of (W6) on finite corners converges by (W5), the Riemann sum and the rescaled energy evolution in (I6). The factor in front of $T_++T_-$ in circle coordinates is $4\pi^2/3$ times $s/M$, and each chirality translates by its signed time. Evenness of $b$ gives the same smearing for both signs. On the vacuum the three axes in (I9) give the same vector by the calculation of $v_n^a$ in V.5. Centering removes the scalar. To pass to norm convergence use (W7) with $j=0$ and summable decay in $i$ at fixed $\delta$. At fixed $B$ finitely many bins lie in a fixed energy cutoff in circle units. The cut error tends to zero. This proves (W8).

On the same sequence, $u_s$ converges in norm to $T(e_{1/B}-e_{1/(2B)})\Omega$ by (V12),(V17) and the complement convention of (V18). Here $e_l$ uses circle weights. On rescaling $x=y/B$ and multiplying by $B$, this difference of functions is within $O(B^{-2})$ of $f(y)$ in $H^2(\mathbb R)$, using zero extension from $[0,1]$ in $y$. Indeed on each fixed piece substitute the sine expansion in V.4, with the same bound through two derivatives, and the value and first derivative match across the pieces. The corresponding rescaling of $g_{B,\delta}$ has bounded $H^2$ norm and differs from $f$ in $H^1$ by $O(\delta)$, by the translation estimate above. In circle coordinates the squared $L^2$ norms of the first and second derivatives of the difference of the two profiles are thus bounded by $CB^{-1}(\delta+B^{-2})^2$ and $CB$ respectively. Interpolating in (V11) by Cauchy–Schwarz between the weights $k^2$ and $k^4$ proves
\[
 \limsup_{s\to\infty}
       \|u_s-(Z_s^0-\omega_M(Z_s^0))\Omega_M\|
                    \le C(\sqrt\delta+B^{-1})                       \tag{W9}
\]
with an absolute constant.

## W.3. Bounded local operators on all larger rings — proved

Clip $Z_s^0$ spectrally at $\pm K$, applying the function $\max(-K,\min(K,x))$, with $K=C\delta^{-C}$ sufficiently large. Write $Y_s^0$ for the result **before** centering. On any ring the change on the vacuum is bounded by
\[
               K^{-1}\|(Z_s^0)^2\Omega_N\|\le\delta
\]
by (W7). Subtracting the mean amounts to an orthogonal projection on the resulting vectors and cannot increase this error. The operator $Y_s^0$ depends only on the short arc, the choice of end and the parameters $s,\delta$.

To compare the errors on rings $N\ge M$ use the canonical purifications on the arc of length $s$ as in item 1 of V.6. By (66) and (J3), $u_s$ on the two purifications differs by at most $C(s/M)^\kappa$ for some $\kappa>0$. The centered $Y_s^0$ vectors differ by at most $C K(s/M)^\kappa$ after possibly decreasing the exponent. Indeed this follows from the distance of the purifications, the norm bound and the difference of the means. The norms of the errors are the same as in the original systems since both expressions are preserved under the purifying isometries. Fix $\delta$ first, then $B$ large enough to make $(1+K)B^{-\kappa}+B^{-1}\le\sqrt\delta$. By (W9) this gives
\[
            \|u_s-(Y_s^0-\omega_N(Y_s^0))\Omega_N\|
                       \le C\sqrt\delta
\]
for all $s$ sufficiently large and $N/s$ sufficiently large depending on $\delta$.

Average $Y_s^0$ once more in time, with the same type of bump at a sufficiently small constant times $\delta s/v$, this time cutting to $[\delta s/4,s]$, and center the result to give $Y_s$. Under full evolution the preceding vector approximation persists with error $C\delta^\alpha$, $\alpha>0$. Indeed by stationarity it suffices to bound the change of $u_s$ under times of this size. This follows from V.3, or by splitting at $r=\sqrt\delta\,s$ in (V5) and using the elementary phase bound on the lower part. The cut error is at most $C K s\exp(-c'\delta s)$ by (14), which can be absorbed in the desired approximation. The norm is at most $2K$. The centered low-energy estimate of (W4) is now (J4) applied to $Y_s$. For the high-energy estimate the full time average on the vacuum has multiplier bounded by $C\min(1,r/(\delta s))$ above $v/r$, by a single integration by parts. The cut error satisfies the required bound as well, using $r\ge1$ and the exponential. This proves (W4), keeping all losses in the two spectral estimates polynomial in $\delta^{-1}$.

Let $B_\delta$ denote the sum of $Y_s$ over both ends and the retained scales. Then for some $\alpha_1>0$
\[
 \limsup_{n\to\infty}\ \sup_{N\ge2n}
       m^{-1/2}\|(A-B_\delta)\Omega_N\|\le C\delta^{\alpha_1}.      \tag{W10}
\]
Indeed the discarded terms have total norm $O_\delta(1)$. Each pair of retained errors at $s'\le s$ has inner product bounded by both $C\delta^{2\alpha}$ and $C\delta^{-C}(s'/s)^{\alpha_2}$ for some $\alpha_2>0$, by (W4),(V5) and the splitting in (V8). Take the geometric interpolation with sufficiently small fixed positive weight on the latter bound to retain a positive power of $\delta$ and a positive power of $s'/s$. For each larger scale the sum of the latter powers is bounded, including over the two ends. There are $O(m)$ possible larger terms. This proves (W10).


## W.4. Summable correlations between scales — proved

We spell out the mixing estimate needed here because terms from nearby scales may fail to commute. For a contraction $P$ on an arc of length $a$ and any contraction $Q$ supported at distance at least $d$ from that arc, $a\le d\le N/2$, we have
\[
       |\omega_N(PQ)-\omega_N(P)\omega_N(Q)|
                                    \le C(a/d)^\gamma               \tag{W11}
\]
for some fixed $\gamma>0$. Repeat the proof in item 2 of V.6 with $d$ for the time scale and $R=\sqrt{d/a}$. The commutator bound (14) uses only the initial support of $P$, even for an arbitrary union supporting $Q$. The low-energy parts of both $P\Omega_N$ and $P^*\Omega_N$, with the vacuum removed, have norm $O((aR/d)^{\gamma'})$ by (J4). In (16) this factor on just one side suffices by Cauchy–Schwarz, since both vectors from $Q,Q^*$ have norm at most one. The part above $R$ and the error are bounded as before. This proves (W11).

Fix $\delta$ and take any ordered list $Y_1,\ldots,Y_p$ of retained summands, allowing repetitions, labelled here by their place in the list. Write $l_i=\lfloor\log_2 s_i\rfloor$. For a subset $J$ of places let $\mu(J)$ be the vacuum expectation of their product in the given order, with empty product one. Define
\[
       \kappa(1,\ldots,p)=
           \sum_{\mathcal P} (-1)^{|\mathcal P|-1}(|\mathcal P|-1)!
                                 \prod_{J\in\mathcal P}\mu(J),      \tag{W12}
\]
the sum over partitions of the places. In the commutative algebra of formal variables $z_i$ with $z_i^2=0$ this is the coefficient of $z_1\cdots z_p$ in $\log\sum_J\mu(J)\prod_{i\in J}z_i$, by expansion at one. In particular it vanishes for $p\ge2$ if the moments factor across a fixed split into two nonempty groups for all subsets.

Let $g$ be the largest gap between successive sorted $l_i$ for $p\ge2$. Split across such a gap into the smaller and larger scales. Then
\[
                        |\kappa(1,\ldots,p)|
                                      \le C_{\delta,p}\,2^{-\gamma g}.         \tag{W13}
\]
It suffices to prove this for $g$ larger than a constant depending on $\delta$, since all norms are bounded for fixed $\delta$. If $a$ is the largest small scale, the smallest large scale is at least $2^{g-1}a$. The small supports are in two end arcs of length at most $a$ and all large supports stay at distance at least $c\delta\,2^g a$ from both of them by (W4), $s_i\le n/8$ and $N\ge2n$. The two small arcs are at least this far from one another as well. Products within groups at the two ends can be taken separately because of disjoint supports. For each subset move all its small factors to the front without changing their relative order, separate its small ends, and apply (W11) first to one small end against everything else, then to the other against the remaining large product. Apply it also to just the two small ends. Restoring the norms, each moment differs from the product across the split by at most $C_{\delta,p}2^{-\gamma g}$. The exact factorization gives zero in (W12), and the expression is a polynomial of fixed degree in bounded entries. This proves (W13).

By multilinearity the ordinary cumulant of order $p$ of the spectral law of $B_\delta$ in the vacuum is the sum of (W12) over all ordered lists. This is also seen by expanding the powers of the sum in each factor in the usual formal series for the logarithm of its moment generating function. There are $O(m)$ choices of minimum index $l$, a bounded number of terms at each index, and for each $g$ at most $C_p(1+g)^{p-1}$ choices for all remaining indices and their ordering at a fixed minimum. Indeed their span is at most $(p-1)g$. Summing (W13) gives an absolute bound $C_{\delta,p}m$ for the cumulant for every $p\ge2$. The first cumulant vanishes.

## W.5. Limits and ranks — proved

Along any sequence $n\to\infty$ pass at fixed $\delta$ to a subsequence for which $\omega_N(B_\delta^2)/m$ tends to $\sigma^2$, possible by W.4. By (W10) and (V1),
\[
                 |\sigma-1|\le C\delta^{\alpha_1}\qquad (\sigma\ge0).
\]
All higher cumulants of $B_\delta/\sqrt m$ tend to zero. Thus all moments converge to the Gaussian moments with variance $\sigma^2$, by exponentiating the formal series. For clarity this implies convergence of characteristic functions at every real $t$. The Taylor remainder after degree $2k-1$ is bounded in absolute mean by the $2k$-th moment times $|t|^{2k}/(2k)!$, with limsup $(t^2\sigma^2/2)^k/k!$. This tends to zero. By (W3),(W10) the characteristic function of $A/\sqrt m$ differs from that of $B_\delta/\sqrt m$ in limsup by at most $C|t|\delta^{\alpha_1}$. As every subsequence has the indicated further subsequence, letting $\delta\downarrow0$ proves convergence to $\exp(-t^2/2)$ on every sequence. This gives (W1), for example by Fourier inversion against smooth compactly supported tests, tightness from (V1) and continuity of the Gaussian law. Monotonicity and a finite mesh of Gaussian quantiles give uniformity also in $x$.

Write $P_r$ for the sum of the $r$ largest weights, taking all of them if there are fewer. Then for $a>0$,
\[
       \Pr(X\le\log r)\le P_r
                    \le\Pr(X\le\log r+a)+e^{-a}.                  \tag{W14}
\]
There are at most $r$ weights at least $1/r$, and among any $r$ weights the ones below $e^{-a}/r$ have total at most $e^{-a}$. Choose $r$ by rounding $\exp(S_N(n)+x\sqrt m)$ up to an integer and take $a=m^{1/4}$. By the main result $S_N(n)=m+O(1)$ uniformly. Thus $P_r\to\Phi(x)$ by (W1). Bracketing $\Phi^{-1}(1-\varepsilon)$ by two arbitrary strict neighbors proves (W2).

**Numerical.** See `tests/gaussian.py` and `output/gaussian.txt`. The tests include the coefficient in (W5), the time filter and clipping estimate, (W3),(W14) in ground states up to fourteen spins, and (W12) for two independent groups with noncommuting matrices within each group. The finite checks do not establish a limit theorem.

