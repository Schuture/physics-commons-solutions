# How many arriving photons must be processed together?

**Proved at the specified tolerance.** Consider $m=2k\to\infty$ and $\tau=1/10$ in the ideal model, uniformly for $0<\Delta\le1/4$. Write $s_j=s_j(\Delta)$. Allow measurements of consecutive groups of at most $b$ incoming photons, with classical feedforward between groups and arbitrary joint operations inside a group. The group size can be chosen from past classical data before processing that group. No quantum state passes from one group to the next. Denote the photon threshold by $n_b$. Thus $n_1$ is the individual threshold of [COLLECTIVE.md](COLLECTIVE.md).

We obtain a strict fixed-error advantage and a group-size threshold,
$$
 \begin{aligned}
 \liminf\,2\pi s_k^2 n_b &\ge1271 &&(b s_{k-1}^2\to0),\\
 \limsup\,2\pi s_k^2 n_b &\le1151 &&(b s_{k-1}^2\to\infty),\\
 \liminf\,n_1/n_Q&\ge1271/1151>1.10 .
 \end{aligned}\tag{G1}
$$
For example, at $n=\lceil1200/(2\pi s_k^2)\rceil$, the **minimum** allowed maximum group size for risk at most $0.01$ satisfies
$$
 b_{\min}\asymp s_{k-1}^{-2}=[(k-1)!(4/\Delta)^{k-1}]^2 .
 \tag{G2}
$$
This is a scale for grouping the *incoming* photons. It need not be the number of photons stored. The joint receiver below retains only selected two-mode systems. Retaining even a selected system across a group boundary would change the class.

The reason for (G2) is that the order-$k$ field is tested against the adjacent order, with photon probability of order $s_{k-1}^2$ in the relevant lower mode. In groups much shorter than its inverse, the sensitivity to the two parameters still competes exactly as for individual measurements. A spin measurement on groups large enough to accumulate many such events can recover both types of information.

## 1. Two parameters with a fixed, positive range

Use the moment geometry of [TRANSITION §2](TRANSITION.md). Fix the moments $\eta_j$ through $2k-2$ equal to zero except $\eta_0=1$ and $\eta_{2k-2}=a=1/8$. Then
$$
 Y=T_{k-1},\quad X=T_k-aT_{k-2},\quad
 d=9/16,\quad e=7/16,\quad r=63/64,\quad h=0.
$$
Write $x=\mathbb E XY$, $y=\mathbb E X^2$. Use coordinates $(x,z)$ where $y=z^2+x^2/d$, on the fixed box
$$
 |x|\le1/8,\qquad 67/120\le z\le23/24 .
$$
Indeed these lie in the strict feasible region since
$$
 (23/24)^2+(1/8)^2(1/d+1/e)=63/64-5/2016<63/64 .
$$
The enclosing rectangle in $(x,y)$ with $|x|\le1/8$, $(67/120)^2\le y\le(23/24)^2+(1/8)^2/d$ is also strictly feasible, including its lower edge since $(67/120)^2>(1/8)^2/d$. Enlarge the rectangle slightly while preserving both strict inequalities.

Choose representing measures at the four corners with a common component $\zeta\nu$, $\zeta>0$ fixed and independent of $k$, by the Gram lower bound and construction of TRANSITION §§3,6. This case uses only a single nonzero reflection coefficient in the lower pattern. Bilinear interpolation in the enlarged rectangle gives all required measures $\mu_{x,z}$, since $x,y$ are affine in the two free moments. The weights stay bounded below by a positive constant and their first derivatives in the indicated coordinates are uniformly bounded. Thus each derivative measure has total variation measure bounded by a constant times the current measure.

Apply the lower-moment adjustment of TRANSITION §6 relative to a fixed member. This linear operation on moment differences applies also to the two derivatives. The lower coefficients of each derivative adjustment have absolute sum $O(1/k)$, since the first parameter derivatives of $\eta_j$ at all higher polynomial indices are uniformly bounded. The adjusted family still dominates $\zeta\nu/2$ and the variation measures of its derivatives are still dominated by constant multiples of the current family. For the two final targets, the respective derivatives are
$$
 \partial_x\beta_{2k-1}=2c+o(1),\qquad
 \partial_z\beta_{2k}=4c z+o(1),\qquad c=2\sqrt{2/\pi}.
 \tag{G3}
$$
This uses (C2), the leading term of $XY$ or $X^2$, and (8) for the effect of the adjustment. The finite atomic part causes no issue by clipping and approximation as in COLLECTIVE §5.

## 2. Information in a group

With $V=L\operatorname{diag}(g_j)R$ the real purification in COLLECTIVE §6 of an adjusted member, put $g=g_k\sim\sqrt{2\pi}s_k$. In Hilbert–Schmidt norm, uniformly on the box,
$$
 \sqrt d\,\partial_x V/g=e_k e_{k-1}^\mathsf T+o(1),\qquad
 \partial_z V/g=e_k e_k^\mathsf T+o(1).
 \tag{G4}
$$
Here $e_i$ are coordinate vectors in the phased pupil and purification bases. We spell out the derivative argument for a parameter range of fixed size. The two estimates (T7) apply to each derivative Gram matrix $J$ since its high moment entries are bounded and the adjustments cancel derivatives of the same balanced products. As in (T9) the rows of $\operatorname{diag}(g_j)\partial R$ before $k$ cost $o(s_k)$ in norm. Rows past $k$ also cost $o(s_k)$. Indeed the domination of derivative measures gives $\|R_{[j]}^{-1} J_{[j]} R_{[j]}^{-\mathsf T}\|\le C$ in operator norm for every section. Thus the derivative of row $j$ of $R$ has norm $O(\sqrt{j+1})$ by the triangular derivative formula and the bounded original row norms. This proves the tail estimate by summation and justifies differentiation.

The trailing Cholesky entries through row $k$ are $\sqrt d,x/\sqrt d,z$ up to $o(1)$ by (T8). In the differentiated row equations of COLLECTIVE §6 the vector of Gram derivatives between row $k$ and the preceding rows is $(\partial x)e_{k-1}+o(1)$, and the diagonal derivative is $\partial y+o(1)$. In fact (T7) handles all but the last two entries. For those use $F_{k-1},F_k$ within $o(1)$ of the respective cosines, and the bounded variation of the derivative measures. The subtracted lower terms in $XY,X^2$ have fixed expectations before adjustment and derivatives $o(1)$ afterwards. The preceding Cholesky factor has derivative $o(1)$ in norm as in (T9). Solving therefore gives row $k$ derivatives $1/\sqrt d$ in column $k-1$ for $x$ and 1 in column $k$ for $z$, up to $o(1)$ in the row norm. Multiplication by $L$ gives (G4).

For a group of size $j\le b$ put $W=V(1-P)$, where $P$ projects the purification coordinate onto the last pair $k-1,k$. Then
$$
 \|VP\|_{\rm HS}^2\lesssim s_{k-1}^2,\qquad
 |V_{k,i}|\lesssim s_k\quad(i=k-1,k).
$$
This follows by triangularity and bounded row norms of $R$, (7) and parity of $L$. Define for $i=k-1,k$
$$
 A_i=\sum_{p=1}^j W^{\otimes(p-1)}
 \otimes(e_k e_i^\mathsf T)\otimes W^{\otimes(j-p)} .
$$
We claim that the two normalized derivatives in (G4) for the tensor power $V^{\otimes j}$ are $A_{k-1},A_k$ respectively to root squared norm error $o(\sqrt j)$ whenever $b s_{k-1}^2\to0$. To see this, first use $V$ rather than $W$ in the displayed formula. The remainder at one site has norm $o(1)$ by (G4), and inner product with $V$ of size $O(s_k)$ since each real derivative is orthogonal to $V$. The sum of its insertions has squared norm at most $j\,o(1)+Cj^2s_k^2=o(j)$. Next restrict the other sites to $W$. This is orthogonal projection on the purification indices with exactly one occurrence of the last pair. The unprojected squared norm of the displayed sum with $V$ is $j+j(j-1)|V_{k,i}|^2$ by tensor products. Its projection has squared norm $j\|W\|_{\rm HS}^{2(j-1)}$. The difference is at most $Cj^2s_{k-1}^2=o(j)$ as claimed.

For any group effect $M$, the two matrices $M^{1/2}A_i$ are orthogonal with the same squared norm. Indeed their column supports use distinct occurrences of the two labels. Cross terms from different slots vanish even after the multiplication on the left, and the two column labels leave identical row factors. Summing this common squared norm over a partition of effects gives at most $j$. Thus the Bessel argument in (C10), with its Cauchy–Schwarz bound on remainders, gives
$$
 \frac d4 I_x+\frac14 I_z\le n g^2(1+o(1))
 \tag{G5}
$$
for the whole data record. Here $I_x,I_z$ are its classical Fisher informations. The single-group bound is proportional to $j$ with a uniform relative error, so conditional score addition and the total photon budget prove (G5) also for adaptive choices of group sizes. One can pad the history by deterministic outcomes after the last group.

## 3. A fixed-error lower bound

Use independent polynomial priors. Let $T$ have density proportional to $t^2(1-t)^2$ and $S$ have density proportional to $s^2(1-s)^7$, both on $[0,1]$. Take
$$
 x=T/4-1/8,\qquad z=23/24-2S/5 .
$$
For a density $p$ proportional to $t^{a-1}(1-t)^{b-1}$ on that interval with integers $a,b\ge3$, the mean is $a/(a+b)$ and the Fisher integral is
$$
 \int (p')^2/p=-\int p(\log p)''
 =(a+b-1)(a+b-2)\left(\frac1{a-2}+\frac1{b-2}\right).
$$
This follows by integrating by parts with $p'=0$ at both ends and using $\int_0^1 t^j(1-t)^l dt=j!l!/(j+l+1)!$. Rescaling divides the information by the squared interval length. Hence the prior informations for $x,z$ are respectively $40\cdot16=640$ and $105\cdot25/4=2625/4$, and $\mathbb E z=23/24-6/55=1121/1320$.

Apply the integration by parts lower bound as in COLLECTIVE §6 to (G3), with (G5). The lower bounds for the two risks have numerators $(2c+o(1))^2,(4c\,\mathbb E z+o(1))^2$ and denominators $\mathbb E I_x+640,\mathbb E I_z+2625/4$. Multiply the respective numerators and denominators by $d/4,1/4$. Cauchy–Schwarz on the scaled denominators implies that at risk at most $0.01$,
$$
 0.01\left(n g^2(1+o(1))+
       \frac{9}{16}\frac{640}{4}+\frac{2625}{16}\right)
 \ge 4c^2\left(\frac{\sqrt d}{2}+\mathbb E z\right)^2+o(1).
$$
Here $\sqrt d/2+\mathbb E z=3/8+1121/1320=202/165$. Inserting $\pi<22/7$ gives
$$
 \liminf\,2\pi s_k^2 n_b\ \ge\
 \frac{3200\cdot7}{22}\left(\frac{202}{165}\right)^2-
 \left(\frac9{16}\frac{640}4+\frac{2625}{16}\right)
 =\frac{243788437}{191664}>1271 .
$$
The elementary bounds $157/50<\pi<22/7$ used here and below follow for instance from $\pi/4=4\arctan(1/5)-\arctan(1/239)$ by the tangent addition rule and the alternating arctangent series through the terms of degree 7, with error bounded by each next term.

## 4. Joint receiver for sufficiently large groups

Take $n=\lceil N/(2\pi s_k^2)\rceil$ with fixed $N>0$. Use the first $\lceil n/k\rceil$ photons for the estimates in COLLECTIVE §2, of root total error $o(1)$. On the remaining $n'$ photons use (C4) with $a=1/16$, now independent of the choice in the lower bound. Split into groups of size $b$ with a possible shorter last group. Select the two-mode system of (C4) and make the replacement on rejected photons as in COLLECTIVE §3, this time with probability $\gamma^2 \delta$ at rejection for a fixed small $\delta>0$. Using that section's notation,
$$
 D=d'+(1-\gamma^2d'-\lambda^2 y')\delta,\qquad
 s=\lambda/(\gamma\sqrt D),\quad \alpha=x'/\sqrt D,\quad
 \beta=y'-{x'}^2/D .
$$
Here $d',x',y'$ are the three actual response integrals in that receiver. We have $D\ge\delta/2$ for all sufficiently large orders. The selected block is (T5) with $u_0=\gamma\sqrt D$ and $g=\lambda$.

Within each group $j$ decompose the $M_j$ selected two-level systems as in TRANSITION §4. Record the determinant index $l_j$ and measure the spin $J_x$ on the remaining symmetric power of degree $M_j-2l_j$. Let $J$ be the sum of the indices, $U$ the sum of the spin outcomes, and $M=\sum M_j$. Store only these classical data between groups. For $M>0$ output
$$
 \widehat x=\frac{U}{n'\gamma\lambda},\qquad
 \widehat y=\frac{U^2/M-1/4+J}{n'\lambda^2}.
$$
Set these to zero at $M=0$ and clip both to $[-4,4]$, which contains the true $x,y$ for this receiver.

We verify the limiting law even when the number of groups grows. By the binomial calculation in TRANSITION §4, $M s^2\to N$ in probability, and $M\to\infty$. The smaller selected eigenvalue is $p=s^2\beta+O(s^4)$ and the leading angle is $\phi=s\alpha+O(s^3)$. The number of groups $K\le 1+n'/b$ satisfies $K s^2\to0$ because $b s_{k-1}^2\to\infty$, at fixed $\delta$. Conditional on the selected counts, the total index $J$ differs in TV from a binomial $(M,p)$ by at most $C Kp$. Indeed in each block the number of down spins in the eigenbasis has the distribution of $l_j$ plus the symmetric excitation index in that basis, by the determinant factor decomposition, or just by reading the weights in TRANSITION §4. The excitation index is nonzero with probability at most $C p$ uniformly in the block length by the geometric ratio. The eigenbasis count is binomial and its sum is binomial. This is an argument about the distribution, with no need for the receiver to know the eigenbasis.

Conditional on the block indices, the total error in replacing the symmetric states by pure tensors of the leading eigenvector is also $O(Kp)$ in trace norm by the same geometric bound. For the pure tensors, given the indices, $U$ has the law of a sum of $M-2J$ independent half signs, each of mean $\sin(2\phi)/2$ and variance $\cos^2(2\phi)/4$, by the marginal spin measurement. Since $J$ is tight and $M s^2\to N$, the binomial limit and central limit theorem give the independent limiting observations
$$
 J\ \longrightarrow\ \mathrm{Poisson}(N\beta),\qquad
 U/\sqrt M\ \longrightarrow\ \mathcal N(\sqrt N\alpha,1/4).
$$
This notation means convergence along any subsequence with convergent parameters on the right. It is uniform for evaluating bounded continuous functions by taking such subsequences, since the parameters are bounded at fixed $\delta$.

Before clipping, the corresponding limiting estimates are $\sqrt D Z$ and $Z^2-1/(4N)+J/N$ for $Z$ normal with mean $\alpha$ and variance $1/(4N)$. They have the limiting means $x',y'$ and variances $D/(4N)$ and $y'/N+1/(8N^2)$, respectively. The clipping cannot increase the limiting squared errors and ensures boundedness for passage to the limit. Thus (C3), (C2) and the lower target estimates give limiting worst risk at most
$$
 \frac{32}{\pi}\left(\frac{289/256+\delta/4}{N}+\frac{1}{8N^2}\right).
$$
In particular use $N=1151$ and $\delta=1/1000$. Replacing $\pi$ by $157/50$ gives $41593083/4159875140<0.01$. This proves the upper assertion of (G1) and hence the fixed-tolerance gap.

For (G2), any subsequence with $b_{\min}s_{k-1}^2\to0$ would contradict the lower assertion. Along any subsequence with $b_{\min}s_{k-1}^2\to\infty$ the same upper construction with groups of size $\lfloor b_{\min}/2\rfloor$ and $N=1200$ would contradict minimality. The unrestricted budget is feasible eventually by using one group for the nonpilot photons. This proves the two uniform bounds in (G2).

