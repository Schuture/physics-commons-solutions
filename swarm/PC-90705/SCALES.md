**Summary — proved.** We sharpen the error in Appendix P to $O(1/\log n)$ in the uniform entropy formula and in the scaled first difference in block length. The change of entropy in passing from $N$ to $N+2$ is estimated even for arbitrarily large ratios $N/n$. Two points matter here. In estimating a local response we control the state after spectral truncation of the local operator, so that its large operator norm is harmless. In the circumference increment we subtract the two kernels before estimating the large scales.

# Rates retaining the separation of scales

## Q.1. Result — proved

Use the notation of [WIDTH.md](WIDTH.md), [RESPONSES.md](RESPONSES.md) and [DILATION.md](DILATION.md). Put $L_0(n)=\log(2+n)$ and $\theta=\pi n/N$. For a constant $\nu>0$, uniformly over all even $N$ and $n\le N/2+1$ as $n\to\infty$,
\[
 S_{N+2}(n)-S_N(n)=\frac{2}{3N}(1-\theta\cot\theta)
              +O\!\left(\frac{(n/N)^\nu}{N L_0(n)^2}\right).        \tag{Q1}
\]
In particular, uniformly for even $N\ge2n$, with $S(n)$ and $s_*$ as in P,
\[
 \begin{split}
 S_N(n)&=\tfrac13\log\!\left(\tfrac N\pi\sin\theta\right)+s_*+
                                           O(1/L_0(n)),\\
 S_N(n)-S(n)&=\tfrac13\log(\sin\theta/\theta)
                            +O\!\left((n/N)^\nu/L_0(n)^2\right),\\
 n(S_N(n)-S_N(n-1))&=\tfrac13\theta\cot\theta+O(1/L_0(n)).
 \end{split}                                                       \tag{Q2}
\]
We use P through (P11), with the estimates in J–K and M, and give the changes needed to obtain these bounds. The following proof can replace (P12) and P.6.

## Q.2. Uniformity of a local variation — proved

Here and below all powers of a logarithm with unspecified exponent are fixed finite powers. Suppose the selfadjoint $Y$ is supported within $C_0 r$ of the right cut, $1\le r\le c n$ and $n\le N/2$. Take $c$ as small as in J.5. Assume
\[
 \|Y\Omega_N\|+\|Y^2\Omega_N\|\le C,\qquad
 Y\Omega_N\ \text{satisfies (J6) at scale }r .
\]
For a vector of bounded norm (J6) denotes the same tail bounds. We claim the following version of (J13) with $m$ as there, for some $\kappa>0$:
\[
       |R_I(Y)-4i\omega_N([Y,K_{\rm tent}])|\le C(r/n)^\kappa .    \tag{Q3}
\]
In particular the constant has no dependence on $\|Y\|$ or $\log N$. Use the curve $\xi(u)$ of (J9), $|u|\le1$. Its first two norm derivatives are uniformly bounded since $\|Y\Omega_N\|$ is bounded and the denominator is at least one.

**Large quartets.** The fourth moment bounds in J.3 hold with constant independent of $N$ at *all* scales for this curve. We only need to prove this for $s$ above a sufficiently large multiple of $r$. As in J.3 take either pair and choose a short interval and its buffered exterior covering the pair, with the support of $Y$ absorbed on one side. Explicitly, for a short member of the pair, of length $O(s)$, if the support is within a small fixed fraction of $s$ of it, enlarge that interval to include the support while keeping both buffers of sizes $\gtrsim s$. Otherwise take the buffered exterior including the support. By §4.2 the vacuum satisfies (20) on this enlarged pair, using smaller buffers of equal lengths if needed. When the circumference is comparable to $s$, (15) applies directly.

Clip the spectrum of $Y$ to $[-K,K]$, $K\ge1$, obtaining $Y_K$. Then
\[
           \|(Y-Y_K)\Omega_N\|\le K^{-1}\|Y^2\Omega_N\|\le C/K .
\]
Use the filter $(1-iuY_K)/\|(1-iuY)\Omega_N\|$, keeping the original normalization. The resulting reduced state differs from that of $\xi(u)$ by $O(1/K)$ in trace norm and the filter has norm at most $1+K$. Write the original unfiltered vacuum density on the enlarged pair as bounded above by $L$ times its product of marginals plus a positive operator of trace $\le C L^{-\eta}$, using (20) for $L\ge1$. Filtering on one side and discarding extra sites gives for the clipped output the same upper bound with a product density multiplied by $C K^2 L$, and positive error of trace at most $C K^2 L^{-\eta}$. The argument of (22) thus gives for the pair $P$ at $\xi(u)$, $Q$ its product of marginals,
\[
           E_{C K^6 L}(P,Q)\le C(K^{-1}+K^2 L^{-\eta}).
\]
Indeed use $u=K^2$ as the clipping parameter of (22), unrelated to the curve parameter, bounding the trace of the filtered positive error by its original trace. Taking $L=K^{4/\eta}$ proves (20), hence the assertion by (J1).

**Small quartets.** For each of the scalar functions $F(u)$ equal to one of the two informations at scale $s$ in (J5) we have a uniform $1/4$-Hölder bound on $F'$ by (J1),(J3), the fourth moment bound above and the derivative formulas. The same holds for entropies of the terminal intervals of bounded size in J.4, using the single-power argument there. For $s\le r$ we have in addition
\[
                  |F(u)-F(0)|\le C(s/r)^{\gamma_2}                 \tag{Q4}
\]
for some $\gamma_2>0$. We may assume $s/r$ sufficiently small. Project $\xi(u)$ onto $P^{(N)}(r')$ with $r'=\sqrt{rs}$, normalizing the result. The vector changes by at most $C_p(s/r)^{p/2}$ for every fixed $p$ by (J6). On the normalized linear interpolation between the two vectors (J6) holds uniformly at scale $r$, since the projection commutes with the energy, the projected norm exceeds $1/2$ and the interpolating norms are bounded below. Its speed is at most a constant times the change in vector. The gradient of the information is bounded there by (J1) and the small-scale argument of J.3. Thus the cost of the projection in the information is at most $C_p(s/r)^{p/2}$. For the normalized projected vector use (J4) at scale $r'$ on the three-short-arc restriction, which therefore differs from that of the vacuum by $O((s/r)^{\gamma/2})$ in trace norm. The sharp-window version of (20) in J.3, purification as in §4.2 for the pair containing the long arc, and the power modulus following (66) prove (Q4). For the terminal intervals one can use bounded dimension directly as in J.4 with $s$ of order one.

Taking a difference quotient of step $c'(s/r)^{\gamma_2/2}$ in (Q4) on $|u|\le1/2$, using the Hölder bound on $F'$, gives $|F'(u)|\le C(s/r)^{\gamma_3}$ with $\gamma_3>0$. Use the geometric mean of the resulting bound on $|F'(u)-F'(0)|$ and its $1/4$-Hölder bound to get
\[
          |F'(u)-F'(0)|\le C(s/r)^{\gamma_3/2}|u|^{1/8},\quad s\le r .
\]
This is summable over dyadic $s\le r$. For $s>r$ there are at most $C(1+\log_+(n/r))$ terms in J.4 and we can use the uniform Hölder bound. The algebraic decomposition of J.4 applies also to entropy derivatives at each $u$, by pairing its vector identity with $2\xi'(u)$ and taking real parts. Integrating now gives
\[
 S_{\xi(u)}(I)=S_N(n)+uR_I(Y)
        +O\big((1+\log_+(n/r)) |u|^{9/8}\big),\qquad |u|\le1/2.     \tag{Q5}
\]
It holds for any interval of comparable shorter length. Apply the argument of J.5 with (Q5) and the same energy estimate. Using $u=\pm(r/n)^{1/2}$ gives (Q3), for instance with $\kappa=1/32$ after absorbing the logarithm of $n/r$.

For later use, if the support radius is $O(\log(2+n))$ and the **operator norm** is at most a power of $L_0(n)$, (Q3) holds with right side $C L_0(n)^C n^{-1/32}$ for tents of size comparable to a sufficiently large multiple of $L_0(n)$, with no vector assumptions. In fact for quartets at scales up to a suitable multiple of $L_0(n)$ use the small-party dimension bound in J.3, giving fourth moments at most a power of $L_0(n)$. Above that use the large-quartet argument with the original filter, whose norm is at most a power of $L_0(n)$. This gives fourth moments with the same kind of bound by (J1), as do terminal intervals. There are $O(L_0(n))$ terms, and the first two norm derivatives and the energy cost are also bounded by powers of $L_0(n)$ by ordinary operator norms. Use the argument of (J12)–(J13) with $u=\pm n^{-1/2}$, giving the stated estimate.


## Q.3. The sum at frequency zero — proved

We first sharpen the estimate of $R_I(Y_{\rm tot})$ from P.5. Take $n\le N/2$. We show
\[
                   R_I(Y_{\rm tot})=8M_*+O(L_0(n)^{-2})           \tag{Q6}
\]
without any upper restriction on $N$. Write $Y_{\rm tot}$ as the sum with the zero-frequency kernels $k_{0,r}$ in K.3, from the initial difference through the last scale $N$ as in P.5. In this section take
\[
                      D_r=\lceil C_1(r+L_0(n))\rceil
\]
for sufficiently large fixed $C_1$.

We give details on uniformity when $N$ is arbitrarily large. In the locality truncation of K.3, the number of bonds at any fixed distance $l$ from the nearer cut is at most four. For a single bond at $l>D_r$ cut its evolution to the same side of the bipartition at cost $C(1+r)^C e^{-c l}$ in norm including the integral, by (14). Its cut response is zero. The error on restoring the original term is at most this bound times $C L_0(n)$ by (J11). For the $O(D_r)$ retained terms cut to radius $D_r$ if desired at total norm cost $C(1+D_r)^C e^{-c D_r}$. Thus the summed errors over all scales are $\le C n^{-10}$ by increasing $C_1$. These bounds also hold with a bounded spatial weight and any of the bounded kernels of K.3.

For $r\ge c_0 n$ with $c_0>0$ fixed small, use the large-scale estimate
\[
 |R_I(Y)|\le \frac{C U}{r L_0(r)^2}
 \begin{cases}
  1+\log(n/r),& r\le n,\\
  (n/r)^{\gamma_0},& r\ge n,
 \end{cases}                                                     \tag{Q7}
\]
for $Y$ as in (K5), with $U$ there. This is (K6) with the extra factor of (J11) for $n\le r$, decreasing $\gamma_0$ if necessary. In bin $j$ it gives that factor with cost at most a polynomial in $1+j$, even if $r/(j+1)<n$, by $1+\log_+(x)\le C_\gamma x^\gamma$ for $x\ge1$. This cost is absorbed by the rapid decrease in (K5). Apply (Q7) to the retained bonds, with full evolutions and $U\le C r$. The sum for $r\ge c_0 n$ is $O(L_0(n)^{-2})$ by geometric summation. This includes the final incomplete step.

Below $c_0 n$ use (Q3) on the retained terms at a single cut. Choose $c_0$ small enough that the two retained sets are disjoint and the tents in (Q3) fit, also taking $c_0<c_2$ of (K11). For $r<L_0(n)$ all operator norms are at most powers of $L_0(n)$ by direct summation, so the last paragraph of Q.2 applies. This covers the initial difference as well.

At $L_0(n)\le r<c_0 n$, $D_r\le C r$. Use the cut operator $Y_r$ of K.4 on the retained terms of this end and multiply it by $L_0(r)^2$. We verify the vector hypotheses for this normalized operator. For the uncut version $Y_r^0$ of $Y_r$, let $P_j$ project onto bin $[j,j+1)$ for $rD_H/v$, $j\ge0$. Then for every fixed $m$,
\[
       L_0(r)^2\|P_l Y_r^0 P_j\|
              \le C_m(1+l+j)^4(1+|l-j|)^{-m}.                    \tag{Q8}
\]
Indeed (K4) bounds each compressed bond and the factors from the sites and the integration are $O(r^2)$ in total. In scaled time $\tau/r$ factor out $e^{iv(l-j)\tau/r}$ on this pair of bins. Derivatives of the remaining two unitary factors at either end of a compressed bond cost just fixed powers of $v$ since the bin width is one. Repeated integration by parts with the scaled smooth kernel gives (Q8). Hence on the vacuum the normalized operator has rapid tails as in (J6). Applying the bin bound again gives bounded norm after two applications, by summing the rapid decrease in the first bin and in the bin difference. The cut version retains these estimates. As in K.3 the cutting error after any fixed number of commutations with $H_N$ is bounded by $C_m(1+r)^{C_m} e^{-c r}$, by telescoping in radius. The norm error also stays exponentially small after a second application since the unprojected norms are bounded by a polynomial in $r$.

The error in replacing $R_I(Y_r)$ by the tent commutator at this end is therefore at most
\[
                     C L_0(r)^{-2}(r/n)^\kappa .
\]
It sums to $O(L_0(n)^{-2})$, splitting below and above $\sqrt n$ and using geometric summation. In restoring the full evolutions to the commutator, the norm of the tent is $O(D_r^2)$, and the distance tails of the weighted bond sum in K.4 are bounded by a fixed polynomial in $D_r$ times $e^{-cD_r}$, by summing over distances. Thus all errors in that argument can be made $\le C n^{-8}$ in total with this choice of $D_r$. It gives the same $8m_N(r)$ from the two ends as in (K10) at frequency zero with spatial weights one. Finally (K11) applies as stated, since $N\ge2n$. The replacement by infinite-size moments up to $n^\sigma$ costs a negative power of $n$, and the two tails above $n^\sigma$ cost $O(L_0(n)^{-3})$ as in K.5. This proves (Q6).


## Q.4. Cancellation in the width increment — proved

For $n\le N/2$ let $\nu>0$ be fixed smaller than $\min(\gamma_0,1/5)$. We have
\[
  R_I(F)-\cos\theta\,R_I(Y_{\rm tot})
                  =O\!\left((n/N)^\nu L_0(n)^{-2}\right).          \tag{Q9}
\]
First (K7) improves to $|R_I(A_N)|\le C(n/N)^{\gamma_0} L_0(N)^{-2}$ by using the extra factor in (J11) as in (Q7). The same holds for the term with $\phi(ND_H)$ paired with $z_I$ at the end of P.5. In each case the bin estimates there decrease faster than any power, and only the orthogonal part of $z_I$ is needed.

Match the scales of the remaining sums in K.3 and Q.3. The kernel at bond $i$ in the difference is
\[
  (g_i-\cos\theta)\,k_{\omega,r}
               +\cos\theta\,(k_{\omega,r}-k_{0,r}).
\]
Writing $l$ for the distance to the nearer cut as above,
\[
  |g_i-\cos\theta|\le C(l+1)/N,\qquad
  k_{\omega,r}-k_{0,r}=O((r/N)^2)
\]
in the scaled bounds of K.3, including the stated convention for the initial term. Thus when discarding the bonds $l>D_r$ the exponential estimates of Q.3 have the additional factor $C(l+1)/N$ since $r\le N$ and $l>r$. The summed error is $O(n^{-8}/N)$ by geometric tails. For $r<L_0(n)$ the retained terms cost $O(L_0(n)^C/N)$ in all by the norm bound and (J11).

For $r\ge L_0(n)$ there are at most $C r$ retained bonds. In (Q7) we can use total weight $U\le C r^2/N$, absorbing the small kernel factor in the weights for the second term. The cost through $r\le n$ is bounded by
\[
          \frac C N\sum_{r\le n}\frac{r(1+\log(n/r))}{L_0(r)^2}
                          \le C\frac{n/N}{L_0(n)^2}
\]
on dyadic scales, by splitting at $\sqrt n$. Above $n$ the bound is
\[
            \frac C{L_0(n)^2}\sum_{n<r\le N}\frac rN(n/r)^{\gamma_0}
                      \le C\frac{(n/N)^\nu}{L_0(n)^2}.
\]
Indeed $(r/N)^{1-\nu}\le1$ and the remaining $(n/r)^{\gamma_0-\nu}$ sums geometrically. This proves (Q9).

Use $b_{n,N}=b_*+O(n^{-\gamma'})$ with some $\gamma'>0$ now **uniformly** in $N\ge2n$. For this repeat K.1 with (Q3) on the finitely many fixed local operators, satisfying the hypotheses by bounded norm and local commutators. The local expectations again use (66). Set $\beta_\theta=\theta/\sin\theta$. By (P11),(K2), and the estimate on the term with $\phi$ above,
\[
 \begin{split}
 N d_{\rm out}/4
    &=-R_I(Y_{\rm tot})+\beta_\theta R_I(F)
          +2(1-\beta_\theta\cos\theta)b_{n,N}
          +O\big((n/N)^\nu L_0(n)^{-2}\big)\\
    &=(\theta\cot\theta-1)\big(R_I(Y_{\rm tot})-2b_{n,N}\big)
          +O\big((n/N)^\nu L_0(n)^{-2}\big)\\
    &=(\theta\cot\theta-1)a_*+O\big((n/N)^\nu L_0(n)^{-2}\big).
 \end{split}
\]
Here the first line absorbs the Taylor error $O(L_0(n)/N)$ of (K2). The second uses (Q9). The third uses (Q6) and $|\theta\cot\theta-1|\le C(n/N)^2$.

For $n=N/2+1$ the factor $(n/N)^\nu$ is comparable to one. Apply (Q6),(Q9),(K2) to $N-n$ to obtain the first two lines of (P12) there with $O(L_0(n)^{-2})$ error. The third holds with this error too by (Q6) and P.5. Transfer by purity as in P.5, proving the last displayed formula for this $n$ as well. With $a_*=-\pi^2/12$ by M.3, (P10) implies (Q1), since $N^{-1/5}\le C(n/N)^\nu L_0(n)^{-2}$.

Finally (P13) now holds with $\delta(n)$ replaced by $(n/N)^\nu L_0(n)^{-2}$ for all the widths. Repeat the first paragraph of P.6 at the midpoint to get $g(n)=s_*+O(1/L_0(n))$ and (P14) with $L_0(n)^{-2}$. At fixed $n$ sum the improved (P13) from any even $N\ge2n$ to infinity. The sum of $(n/m)^\nu/m$ over $m\ge N$ is at most $C(n/N)^\nu$. This proves the second line of (Q2), and summing from $2n$ gives the first line as well. For the last line use the same comparable-length argument and secants of P.6 with $h=\lceil n/L_0(n)\rceil$. This completes the proof of (Q2).


## Q.5. Checks

**Numerical.** The tests in `tests/scales.py` with output `output/scales.txt` check the energy-bin estimate on two applications, the spectral clipping bound, the subtraction of the kernels, and first variations. These numerical tests use smooth frequency multipliers and finite matrices. They do not supply the uniform constants. See also the tests in J, K and P.

**Refuted and corrected.** In looking for a stronger continuity estimate in (J3) I tested the single-power map $v\mapsto\rho_A(v)^{it}v$ with a proposed Lipschitz constant $\sqrt{1+4t^2}$ in vector norm. This constant failed in the small-ring test. There is a two-qubit counterexample. Represent the vector by its diagonal coefficient matrix with entries $\sqrt{1/2+s}\,e^{is},\sqrt{1/2-s}\,e^{-is}$. At $s=0$ its squared speed is $2$. On applying the single-power map the squared speed becomes $1+(1+2t)^2$ since the logarithmic derivatives of the probabilities are $2,-2$. For $0<t<1$ this gives a squared ratio exceeding $1+4t^2$. The constant $\sqrt{2(1+4t^2)}$ does hold. Apply $x\mapsto x|x|^{2it}$, defined as zero at zero, to the Hermitian matrix with the coefficient matrix and its adjoint as off-diagonal blocks. The scalar function is $\sqrt{1+4t^2}$-Lipschitz on the real axis, by differentiation on the two open halves and continuity. The same holds in Hilbert–Schmidt norm by expanding in two eigenbases. The desired output is the upper right block by singular value decomposition, and the input Hilbert–Schmidt distance includes both off-diagonal blocks. This explains the safe factor $\sqrt2$. The response argument above uses the original (J3), independently of this check.

