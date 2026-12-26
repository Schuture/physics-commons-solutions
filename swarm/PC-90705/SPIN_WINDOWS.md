**Summary — proved.** For the antiferromagnetic chains of S.1, the classical mutual information of the two strings of $S^z$ outcomes on a block and its complement is at least $c_m'\log n-O_m(1)$ with an explicit $c_m'>0$. Thus the entropy is of logarithmic order for every fixed spin, uniformly in the ring size. I use the spin stiffness, a momentum bound from complex rows and a family of rotations covering a short interval with a cost tending to zero on low energies. No continuum limit of the observables, transfer-matrix gap estimate or counting of states is needed for the lower bound.

# Appendix Y. Information in spin measurements on many scales

## Y.1. Statement and a spectral restriction — proved

Keep $m=2s$ and use the physical Hamiltonian and singlet $\Omega$ of [FUSION.md](FUSION.md). Write $\omega=\langle\Omega,\,\cdot\,\Omega\rangle$, $H_+=H-N e_N$, and $P_E=1_{[0,E]}(H_+)$. Let $I_z(n,N)$ be the Shannon mutual information in nats when every spin is measured in its usual weight basis, between the string on $[1,n]$ and that on the rest of the ring. Then, for every fixed $m\ge1$,
\[
 c_m'\log n-O_m(1)\ \le\ I_z(n,N)\ \le\ S_N(n)\
            \le C_m'\log(1+n) \qquad (N\ge 2n,\ N\ge4\text{ even}).       \tag{Y1}
\]
The positive constant is specified in Y.5. It is very small. This result includes the spin-one polynomial (18) of [K] and the **negative** of the polynomial in (20), as explained in §11 of [NOTES.md](NOTES.md). The last inequality is (S1). The middle one follows by first measuring the whole block, producing an ensemble of pure states on the complement. The joint classical-quantum entropy then equals the classical entropy of the outcomes, by block diagonalization, so the mutual information at this stage is exactly $S_N(n)$. Measuring the exterior can only decrease it, by (19).

We need a momentum restriction for **every** joint level of $H$ and translation. Let $p$ denote the phase of translation relative to the vacuum, modulo $2\pi$, and $\epsilon$ the excitation energy in the units of S.1. For sufficiently small $\epsilon$, uniformly in all sufficiently large rings,
\[
            \operatorname{dist}(p,\pi\mathbb Z)\le\epsilon .              \tag{Y2}
\]
Indeed use the commuting physical rows, with $T_N(0)$ the one-step shift. Put $g,D$ as in (S7), so $D\to0$ along any sequence with $\epsilon\to0$, $N\to\infty$. Put $a=\max(D,1/N)$. The proof of (8) in §2.2, using (S4) for inversion, applies to $g/a$ in place of $Ng_N$ since $1/a\le N$ and $D/a$ is bounded. In particular every sequence has a subsequence converging with first derivatives up to the edges on compact sets, with limit
\[
       \sin(\pi x)(A e^{\pi y}+B e^{-\pi y}),\quad A,B\ge0,\qquad z=x+iy .
\]
This uses only the compactness argument (9)–(10), positivity and the two endpoints of the strip. Thus $\epsilon/a\to\pi(A+B)$ and $D/a\to A+B$. The eigenvalue ratio at $1/2$ is real, by (S4) and the adjoint identity in S.3. By Cauchy–Riemann the argument change from $0$ to $1/2$, divided by $a$, tends up to sign to $A-B$ by integration of $\partial_y g/a$. There are no zeros on this segment for large widths by the same argument. If (Y2) failed, the distance on the left would be nonzero, hence at least $2\pi/N$ since $N$ is even. Along a subsequence with $a=1/N$ this contradicts $|A-B|\le1$. Along one with $a=D$ we have $A+B=1$, so the limiting ratio of the distance to $\epsilon$ is at most $1/\pi$, again a contradiction. This proves (Y2) without any bound separating distinct energies at zero relative momentum.

## Y.2. A lower bound for the structure factor — proved

For a lattice frequency $p\in(2\pi/N)\mathbb Z$ represented in $[-\pi,\pi)$, put
\[
 Z(p)=\frac1{\sqrt N}\sum_j e^{ipj}S_j^z,\qquad
 I(p)=\frac1{\sqrt N}\sum_j e^{ipj}I_j,\qquad
 I_j=i[h_{j,j+1},S_{j+1}^z],\qquad \sigma_p=2\sin(p/2).
\]
Define constants
\[
 J=8(m+1)^3,\quad A_0=10^6(m+1)^6,\quad c_0=1/(256 A_0).
\]
For all sufficiently large $N$ and $0<|p|$ sufficiently small, uniformly,
\[
         c_0 |p|\le \|Z(p)\Omega\|^2\le J|p| .                       \tag{Y3}
\]

Write $C_N=\omega([S_2^z,[h_{1,2},S_2^z]])$. Then $|C_N|\le J$ by $\|h\|\le2m$ and $\|S^z\|=m/2$. With inverse zero on the vacuum, we have
\[
\begin{split}
 2\langle Z(p)\Omega,H_+Z(p)\Omega\rangle &=C_N\sigma_p^2,\\
 M(p):=2\langle I(p)\Omega,H_+^{-1}I(p)\Omega\rangle
                         &=C_N-1_{\{p=0\}}D_N .                      \tag{Y4}
\end{split}
\]
For the first line take the double commutator with $Z(-p), Z(p)$ and use reflection symmetry of the vacuum to equate the two spectral terms. Each bond commutes with its total spin, giving the factor $\sigma_p^2/N$ per bond. The continuity identity $i[H,Z(p)]=(e^{ip}-1)I(p)$ gives the second line away from zero, since the current has mean zero by spin rotation. This also proves the upper bound in (Y3) by (Y2) at small $p$, since all energies on $Z(p)\Omega$ are at least $|p|$.

At zero use the seam of [STIFFNESS.md](STIFFNESS.md). By conjugating with on-site rotations of angles in arithmetic progression, the twist can be spread as $\alpha/N$ on each oriented bond. Indeed conjugation changes the bond twist by a difference of neighboring angles, and any sequence of zero sum is such a difference. In this gauge the derivatives of the Hamiltonian at zero are $I(0)/\sqrt N$ and $N^{-2}\sum_j[S_{j+1}^z,[h_{j,j+1},S_{j+1}^z]]$. Differentiate the simple ground eigenvector equation. Its first derivative on the orthogonal complement is $-H_+^{-1}I(0)\Omega/\sqrt N$. Differentiating the energy expectation derivative now gives the second line of (Y4) at zero. In particular $D_N\ge m/4$ for large $N$ by (X1).

For $r\ge1$, let $\varphi(u)=(\sin(u/2)/(u/2))^2$ with value one at zero. Define $M_r$ as $M$ with the multiplier $1-\varphi(r H_+)$ inserted. We have $0\le M_r\le J$ on the whole grid for large $N$. Moreover, with the physical dynamics $\tau_t$,
\[
 M_r(p)=\int_0^r (1-t/r)^2 i\omega([\tau_t(I(-p)),I(p)])\,dt .        \tag{Y5}
\]
Indeed reflection identifies the spectral measures of the currents at opposite momenta, reversing their bond orientation up to phase. The commutator thus gives twice the sine transform, and the integral of the sine at energy $\epsilon>0$ with this weight is $(1-\varphi(r\epsilon))/\epsilon$.

In the Fourier expansion of (Y5) by bond separation discard distances beyond $K=\lceil100(m+1)r\rceil$, assuming $K/N\le 1/100$. This gives a trigonometric polynomial $F$ of degree at most $K$ with error $o_m(1)$ on the grid as $r\to\infty$, uniformly in $N$. In fact translation invariance removes the average over the first bond, and (14) with bond norm $2m$ in place of one bounds the tail by $C_m r\exp(12emr-K)$ using $\mu=1$ there. Here $e$ is the exponential base. On the full real line $\|F'\|_\infty\le 3K\|F\|_\infty$. To see this, continue to complex angles, where $|F(x+iy)|\le e^{K|y|}\|F\|_\infty$ by multiplying by the extreme frequency and using the maximum principle in the unit disc in either half-plane. Use Cauchy's estimate at radius $1/K$. The nearest grid point is within $\pi/N$, so $\|F\|_\infty\le 2(J+1)$ for large $r$.

Choose $r=1/(A_0|p|)$. For small enough $|p|\ne0$ this meets the size condition since $N|p|\ge2\pi$. We obtain
\[
           |M_r(p)-M_r(0)|\le6K(J+1)|p|+o_m(1)\le1/8 .
\]
The last inequality follows by $K\le101(m+1)r$ and the choice of $A_0$. Thus
\[
    \tfrac18\le M(p)-M_r(p)
       =\frac{2}{\sigma_p^2}\langle Z(p)\Omega,H_+\varphi(rH_+) Z(p)\Omega\rangle
       \le\frac4{r\sigma_p^2}\|Z(p)\Omega\|^2 .
\]
We used $M_r(0)\le C_N-D_N$ and $u\varphi(u)\le2$ for $u\ge0$. Since $|\sigma_p|\ge |p|/2$, (Y3) follows. This argument uses the full response at exactly zero spatial frequency. The first line of (Y4) alone would not give this lower bound.


## Y.3. A rotation with small generator on an energy window — proved

For real $f$ on the ring set $Q_f^a=\sum_j f(j)S_j^a$, and omit the axis for $z$. Norms of sequences are for counting measure. Use $\nabla$ for one forward difference. Put the origin at a cut so site coordinates $x$ are half-integers in $(-N/2,N/2)$. For positive integers $t\le N/16$ define
\[
                \eta_t(x)=\min(1,(2-|x|/t)_+),\qquad B_0=10^8 J .
\]
We will use the following two bounds, also valid on any spin axis.
* For $1/N\le E$ sufficiently small, $t$ sufficiently large, $B\ge1$,
\[
 \|Q_f P_E\|\le B_0 B(1+tE)
 \quad\text{if}\quad
       \|f\|_1\le4t,\qquad\|\nabla^2 f\|_1\le8B/t.                    \tag{Y6}
\]
* If $t_j=2^j a$ for $0\le j<b$, $a$ a sufficiently large integer and $t_{b-1}\le\min(1/E,N/16)$, then
\[
       F=\frac1b\sum_{j=0}^{b-1}\eta_{t_j},\qquad
                \|Q_F P_E\|\le B_0/\sqrt b .                         \tag{Y7}
\]
The thresholds here may depend on $m$. In particular $F=1$ throughout $|x|\le a$.

We prove both bounds. On the lattice grid use $\hat f(p)=\sum_j e^{-ipj}f(j)$ with inverse normalized by $1/N$, using integer site labels. For a real smear $g$,
\[
     \|[Q_g,[H,Q_g]]\|\le J\|\nabla g\|_2^2.                         \tag{Y8}
\]
This is the bond calculation of (Y4), now in operator norm. Test on a unit eigenvector in $P_E$ for the maximal eigenvalue $M^2$ of $P_E Q_g^2 P_E$ on that space. The two terms with $H_+$ on an outside leg of the double commutator each give at most $E M^2$ in modulus. Therefore
\[
\begin{split}
 (\lambda-E)\|Q_gP_E\|^2&\le J\|\nabla g\|_2^2/2
      &&\text{if the range of }Q_gP_E\text{ has energies }\ge\lambda,\\
 \|Q_gP_E\|^2&\le 2\|P_{2E}Q_gP_E\|^2+J\|\nabla g\|_2^2/(2E).
                                                                    \tag{Y9}
\end{split}
\]
For the second use $H_+\ge2E(1-P_{2E})$ in the middle term. The first estimate can be applied to real and imaginary parts separately when a complex smear has Fourier support in an indicated symmetric band.

Fix $0<p_*<\pi/8$ small enough that (Y2) holds up to energy $2p_*$. Use a real even smooth cutoff $\chi$ supported in $|p|\le p_*$, equal to one on $|p|\le p_*/2$, with values in $[0,1]$. For the part with multiplier $1-\chi$ the operator norm is at most $C_m\|\nabla^2 f\|_1$. Indeed $(1-\chi(p))/(e^{ip}-1)^2$ is smooth periodic and has absolutely summable Fourier coefficients by two integrations by parts. The resulting grid convolution has $\ell^1$ norm at most that sum by periodization. In (Y6) this contribution is at most $B$ for large $t$. For the unaveraged sum in (Y7) it is at most one when $a$ is large, by $\|\nabla^2\eta_t\|_1\le4/t$. The latter follows by total variation of the piecewise constant slope, averaging it over unit cells.

**Lowest band.** First keep only frequencies $|p|\le 8E$ of $f$, calling this part $g$. Take $E$ sufficiently small below a fixed constant depending on $p_*$. We show
\[
            \|Q_gP_E\|\le 3\cdot10^5 J E\|f\|_1.                    \tag{Y10}
\]
To control the compression to $P_{2E}$, put $d=\lceil10EN/(2\pi)\rceil$ and
\[
 D_j(l)=\frac1N\sum_{|k|\le j} e^{2\pi i k l/N},\qquad
 K(l)=\frac N{2d+1} D_d(l)D_{2d}(l).
\]
Its transform is one on $|k|\le d$ and zero for $|k|>3d$ by counting summands. We have $d\le3 EN$ since $EN\ge1$. By (Y2) the momentum differences in $P_{2E}$ are within $4E$ of $0$ or $\pi$. Thus
\[
                  P_{2E}Q_gP_{2E}=P_{2E}Q_{K*f}P_{2E}.
\]
Here the convolution uses counting measure. Indeed both multipliers equal one near zero on those differences and vanish near $\pi$.

Factor the product defining $K$ by giving $D_d$ and $D_{2d}$ opposite modulations at index $4d$. Call these modulated sequences $u,v$. Their Fourier supports and the reflected supports are within $20E\le|p|\le132E$, with no wrap for small enough $E$. Each of $Q_u,Q_v$ on $P_{2E}$ lands at energy at least $18E$ by (Y2), because the momentum shift is in that band up to sign. The same holds for the adjoints. For either sequence,
\[
          \|\nabla u\|_2^2\le(132E)^2(4d+1)/N\le230000 E^3 .
\]
Hence $\|Q_u P_{2E}\|,\|Q_v P_{2E}\|$ and the corresponding norms with conjugated smears are at most $200\sqrt J E$ by (Y9), splitting into real and imaginary parts. Since $[Q_u^x,Q_v^y]=i Q_{uv}^z$ and $N/(2d+1)\le1/E$, this gives
\[
             \|P_{2E} Q_K P_{2E}\|\le 8\cdot10^4 J E .
\]
The bound on $P_{2E}Q_gP_{2E}$ follows by summing translates with weights $f(l)$. Finally $\|\nabla g\|_2^2\le256 E^3\|f\|_1^2$ by the number of frequencies and $|\hat f|\le\|f\|_1$. Apply the second line of (Y9) to obtain (Y10). This use of the spin commutator handles even transitions of extremely small energy and zero momentum.

**Remaining bands.** Split the rest of $\chi\hat f$ into $q<|p|\le 2q$, $q=8E\,2^k$, $k\ge0$, denoting each part after inversion by $g_q$. On $Q_{g_q}P_E$ the distance of the output momentum from $\pi\mathbb Z$ is in $[q-E,2q+E]$. This is by (Y2) on the input, with $|p|\le p_*$. The output energy is at least $q-E$. At every momentum at most three of these bands overlap. For a sequence as in (Y6) we have
\[
 \|Q_{g_q}P_E\|\le
        100 B\sqrt J \min(qt,(qt)^{-1}).                             \tag{Y11}
\]
Indeed $|\hat f(p)|\le\min(4t,20B/(t q^2))$ there by the second difference and $|\sigma_p|\ge 2|p|/\pi$. There are at most $2Nq$ frequencies, so $\|\nabla g_q\|_2^2$ is at most $8q^3$ times the square of the last Fourier bound. Apply the first line of (Y9).

Summing (Y11), (Y10) and the large-frequency estimate proves (Y6), since the geometric sum of the minima is at most four. For (Y7) first omit $1/b$. Each $\eta_{t_j}$ satisfies the hypotheses with $B=1$ since its support has at most $4t_j$ sites. The lowest band now costs at most $24\cdot10^5 J$ by $\sum_j E t_j\le2$. In (Y11) the sum of minima over $j$ is at most four for each $q$, and the sum over all $q,j$ is at most $4b$. The sum over $q$ of the squares of these sums over $j$ is therefore at most $16b$. By overlap at most three on the **output** the remaining bands cost at most $100\sqrt{48Jb}$ in norm. Indeed decompose the output into orthogonal translation eigenspaces and use Cauchy–Schwarz on at most three terms in each. Adding the high frequencies and dividing by $b$ proves (Y7).

## Y.4. A pair of correlated measurements — proved

Use the following explicit numbers, rounded to integers as indicated:
\[
 B=2^{\lceil 10^6 B_0^2/c_0\rceil},\qquad M=2 B_0 B,\qquad
 \lambda=(10^4 M)^4,\qquad K=(10^4 M\lambda)^4 .
\]
In this section $K$ denotes the clipping threshold. Let $u$ be a sufficiently large integer, $t=B u$, $N\ge16t$. Consider the two weights
\[
        f_\pm(x)=1_{\{\pm x>0\}}(\eta_t(x)-\eta_u(x)),
               \qquad X=Q_{f_+},\quad Y=Q_{f_-}.
\]
They vanish on $|x|\le u$ and outside $|x|<2t$. They have equal variance by reflection and zero mean by spin rotation. Both have $\ell^1$ norm of the weight at most $4t$, $\|\nabla^2 f_\pm\|_1\le8B/t$ by the slope variation, and $\|\nabla f_\pm\|_2^2\le 2B/t$ by the integral of the squared slope. Consequently
\[
       \|X\Omega\|,\|Y\Omega\|\le M,\qquad
       \|(X+Y)\Omega\|\le4B_0 .                                    \tag{Y12}
\]
Use (Y6) at $E=1/t$, using $B=1$ for the two full trapezoids.

In contrast the variance of $X$ is large. In fact
\[
   |\widehat f_+(p)|\ge \frac1{2p}\qquad(16/t\le p\le1/(16u)).
\]
For the positive half of $\eta_t$ alone take a first difference. There is a step of size one at the origin, then a downward ramp whose discrete derivative consists of $t-1$ entries $-1/t$ and two end entries $-1/(2t)$. Its Fourier modulus is at most $2/(t|\sigma_p|)$ by averaging two translates of a box of length $t$. On the stated band this is at most $\pi/16$. Subtracting the positive half of $\eta_u$ costs at most $2u$ **before** differencing. Use $|\sigma_p|\le p$ to get the estimate.

Translation invariance and (Y3) now give
\[
    \omega(X^2)=N^{-1}\sum_p|\widehat f_+(p)|^2\|Z(p)\Omega\|^2
      \ \ge\ (c_0/1000)\log B .
\]
For the last inequality each half-open octave $[v,2v)$ in the indicated band from $v=16/t$ upwards has at least $Nv/(4\pi)$ frequencies since $N\ge16t$, so contributes at least $c_0/(32\pi)$. There are $\log_2 B-8$ such octaves and $u$ can be taken sufficiently large for (Y3). From (Y12),
\[
                         \omega(XY)\le -4 .                         \tag{Y13}
\]

Clipping a real outcome to $[-K,K]$ will be denoted by a tilde. We claim
\[
            \|(X-\widetilde X)\Omega\|,\ 
            \|(Y-\widetilde Y)\Omega\|\ \le 1/(100M).                \tag{Y14}
\]
By (Y8) on the vacuum, for $\gamma\ge1$,
\[
       \|(1-P_{\gamma/t})X\Omega\|^2
                   \le JB/\gamma                                    \tag{Y15}
\]
and likewise for $Y$. Let $R_X=1_{\{|X|>K\}}$. Since
$\|R_X P_{\lambda/t}\|\le\|X P_{\lambda/t}\|/K$, we have
\[
 \|(X-\widetilde X)\Omega\|\le\|R_X X\Omega\|
       \le \sqrt{JB/\lambda}+B_0 B(1+\lambda)M/K
\]
by (Y6),(Y12). This gives (Y14) for large $u$ and the other side follows by reflection. The argument requires only the stated two energy estimates.

## Y.5. The past at one end and conditional information — proved

Choose
\[
 b=\lceil(10^4 K M B_0)^2\rceil,\qquad
 \gamma=(10^4 K M)^4,\qquad R=2^{b+3}\gamma B,\qquad
                   c_m'=\frac{1}{2 K^4\log R}>0 .                  \tag{Y16}
\]
For integer widths $t=t_0 R^j$, $j=0,1,\ldots$, take $t_0$ a sufficiently large fixed multiple of $BR$, and retain those $t\le n/8$. At a cut adjacent to the block put the positive sites inside the block. Then $N\ge16t$. All the pairs $X_t,Y_t$ of Y.4 use disjoint supports, since $2t/R<t/B$. They are functions of the measured strings.

For this paragraph drop the subscript $t$ for the current pair. The past $\mathcal P$ consists of $X_{t'}$ with $t'<t$. For any contraction $A$ depending on that past we show
\[
                         |\omega(A X)|\le 1/(10K).                  \tag{Y17}
\]
In fact $A$ is supported inside $|x|\le a=2t/R$. Use (Y7) with this $a$, $E=\gamma/t$ and the $b$ of (Y16). The largest radius is $2^{b-1}a\le t/\gamma$, and all the size conditions hold for large fixed $t_0$. Since $F=1$ on that support, $[A,Q_F^x]=[A,S_{\rm tot}^x]$. Write $\xi=P_E Q_{f_+}^y\Omega$. Spin invariance gives
\[
 \langle\Omega,A P_E X\Omega\rangle
           =-i\langle\Omega,[A,Q_F^x]\xi\rangle .
\]
Indeed $[S_{\rm tot}^x,Q_{f_+}^y]=i X$, $P_E$ commutes with total spin, and the vacuum is a singlet. Thus the absolute value is at most $2M B_0/\sqrt b$ by (Y7),(Y12). The rest is at most $\sqrt{JB/\gamma}$ by (Y15). This proves (Y17). It also holds for the empty past.

For each scale compare the true joint law $P$ of $(\mathcal P,X,Y)$ with the law $Q$ keeping the past and taking the two conditional marginals of $X,Y$ independently given that past. For both laws the individual marginals are unchanged. By (Y14),(Y12) the expectation of $XY$ changes under clipping both variables by at most $2/100$ under either law, by Cauchy–Schwarz. In addition
\[
         |\mathbb E_Q X\widetilde Y|
          =|\mathbb E_P X\,\mathbb E_P(\widetilde Y\mid\mathcal P)|
                     \le 1/10
\]
by (Y17), since the conditional expectation divided by $K$ is a contraction depending on the past. Clipping $X$ in this expression costs at most $1/100$. By (Y13) the expectations of $\widetilde X\widetilde Y$ under $P,Q$ thus differ by at least one. Therefore
\[
       I(X:Y\mid\mathcal P)=D(P\|Q)
                \ge \tfrac12\|P-Q\|_1^2\ge \frac{1}{2K^4}.
\]
For the first inequality group outcomes according to the sign of $P-Q$ by the log-sum inequality. For binary relative entropy the second derivative in the first probability is at least four and the first derivative vanishes at equality, giving the displayed bound.

By the classical chain rule in increasing order of width,
\[
 I_z(n,N)\ge I((X_t)_t:(Y_t)_t)
      =\sum_t I(X_t:(Y_{t'})_{t'}\mid X_{<t})
      \ge\sum_t I(X_t:Y_t\mid X_{<t}).
\]
There are at least $(\log n)/\log R-O_m(1)$ scales, including the trivial lower bound zero for small $n$. This proves (Y1).

**Numerical.** [tests/spin_windows.py](tests/spin_windows.py) checks the momentum ratios, stiffness and current identities, the frequency filter, the projection and clipping estimates, the spin commutator and the conditional information estimate on finite matrices. It also tests the Fourier cutoffs, trapezoids and overlap mechanism on a grid, using the model covariance $|p|$ for the latter diagnostics. A dash marks a band with no tested frequency. See [output/spin_windows.txt](output/spin_windows.txt). The large constants in (Y16) are analytic choices for the inequalities, with no optimization or extrapolation from small rings.

**Limitation.** For $m>1$ this proof controls the order of growth. The constant from conditional spin measurements is not sharp, and the proof supplies no value for a limiting entropy coefficient at higher antiferromagnetic spin.

