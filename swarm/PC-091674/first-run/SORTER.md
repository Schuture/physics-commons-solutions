# The cost of the conventional sorter

**Proved.** Keep the model, loss, tolerance and uniformity of [NOTES.md](NOTES.md). A conventional point-spread-function-adapted (PAD) sorter uses the pupil modes
$$
 |p\rangle=(-i)^p a_p,\qquad p=0,1,\ldots .
$$
Take the alternating adjacent-pair interferometers of [Tsang, Fig. 2 and Eqs. 33–36](https://arxiv.org/pdf/2010.11084v4#page=5), with arbitrary postprocessing. Denote the photon threshold by $n_{\rm adj}$. In a larger class, let $n_{\rm par}$ optimize over sequential single-photon measurements with classical feedforward for which **each effect has zero matrix elements between distinct PAD indices of the same parity**. Opposite-parity matrix elements can have any separation. Then, with $k=\lceil m/2\rceil$,
$$
 n_{\rm par}\asymp_\tau n_{\rm adj}\asymp_\tau
 \left[2^m k!\left(\frac{2}{\Delta}\right)^k\right]^2
 \asymp_\tau 4^{\lfloor m/2\rfloor} n_Q . \tag{S1}
$$
We prove an upper bound with the usual two pairing settings, which can stop at PAD index $k$. The lower bound even allows all PAD indices. The powers of object width agree with the unrestricted receiver at each order. Their ratio is exponential in order. In the optimal construction of the main proof, superposing modes of the same parity shapes a monomial response into a bounded oscillating response and reduces the shot noise.

## Exact response and a scaled matrix

Use $C_j,\nu,\kappa_j^\lambda,\kappa_j^\nu,A_{ij}$ from the main proof. In particular $\kappa_0^\nu=1$. Define
$$
 \begin{aligned}
 g_p(u)&=\langle p|\psi_u\rangle
   =\gamma_p u^p \sum_{h\ge0}
   \frac{(-\Delta^2u^2/4)^h}{h!(p+3/2)_h},
 &\gamma_p&=\frac{\Delta^p}{p!\kappa_p^\lambda}
   \asymp\frac{(\Delta/2)^p}{p!},\\
 R_{pq}(u)&=\frac{g_p(u)g_q(u)}{\gamma_p\gamma_q}
    =u^{p+q}\sum_{h\ge0} c_{pq,h}u^{2h}.
 \end{aligned}
$$
This is the Taylor expansion with the moment integrals from §1 of the main proof. In particular $|g_p(u)|\lesssim\gamma_p$ uniformly and $|g_p(1)|\gtrsim\gamma_p$ because the nonconstant sum in the amplitude series is bounded in modulus by $e^{\Delta^2/6}-1$. The product coefficient has sign $(-1)^h$ and magnitude
$$
 |c_{pq,h}|=(\Delta^2/4)^h
 \sum_{r+s=h}\frac{1}{r!s!(p+3/2)_r(q+3/2)_s}.
$$

For each degree $l\ge0$ put $a=\lfloor l/2\rfloor$, $b=\lceil l/2\rceil$ and set
$$
 t_l=\frac{(\Delta/2)^b}{b!},\quad v_l=\frac{t_l}{\kappa_l^\nu},
 \qquad t_l R_{ab}(u)=\sum_{j\ge0} E_{lj}v_j C_j(u).
$$
Use the maximum of the absolute row and column sum bounds as matrix norm, denoted by $\|\cdot\|_*$. It is submultiplicative and dominates the $\ell^2$ operator norm by Cauchy–Schwarz. Then
$$
 \|E-I\|_*<0.84,\qquad
 E_{lj}=0\ \text{for opposite parities}. \tag{S2}
$$

In fact, with $M_{jl}=\int C_j(u)u^l\,d\nu(u)$, we have $E=YZ$ for triangular matrices
$$
 Y_{l,l+2h}=\frac{t_l}{t_{l+2h}}c_{ab,h},\qquad
 Z_{l,j}=\frac{t_l}{t_j}\kappa_j^\nu M_{jl}\quad(l\ge j)
$$
and zeros outside the indicated triangles and parities. The diagonals are 1. To bound $Y$, observe
$$
 \frac{(b+1)_h}{(a+3/2)_r(b+3/2)_s}
 \le (4/3)^h\frac{(b+1)_h}{(b+1)_r(b+1)_s}
 \le (4/3)^h {h\choose r}.
$$
The first inequality uses $a=b$ or $a=b-1$ with $b\ge1$ in the second case. The middle ratio after $(4/3)^h$ decreases in $b$. Since $t_l/t_{l+2h}=(2/\Delta)^h(b+1)_h$, it follows using $\binom{h}{r}\le 2^h$ that
$$
 |Y_{l,l+2h}|\le (8\Delta/3)^h/h! .
$$
For $h=1$ the bound can be halved since both binomials equal 1. For $Z$ use $l=j+2h$ and $B=\lceil j/2\rceil$ to get
$$
 Z_{j+2h,j}=
 \frac{(\Delta/8)^h}{h!}\prod_{r=1}^h\frac{j+h+r}{B+r}
 \le\frac{(\Delta/2)^h}{h!}.
$$
Each factor is at most $(h+r)/r$ because $r\le h$, so the product is at most $\binom{2h}{h}$. Combining gives
$$
 \|E-I\|_*\le(e^{8\Delta/3}-4\Delta/3)e^{\Delta/2}-1<0.84
$$
for $\Delta\le1/4$. For example $e^{2/3}<1.948$ and $e^{1/8}<1.134$ by summing through degree six and bounding the tails geometrically. Thus (S2) holds and every finite principal section has inverse bounded in this norm by $1/(1-0.84)$.


## Upper bound using two settings

Pair the indices $(0,1),(2,3),\ldots$ in one setting and $(1,2),(3,4),\ldots$ in the other. Use normalized plus and minus superpositions in each pair and pass unpaired modes through. Choose the setting with probability $1/2$ for each photon.

For each $0\le p<k$, report $+1$ or $-1$ for a detection in the corresponding output of pair $(p,p+1)$, zero otherwise. The mean is $\int g_p g_{p+1}\,d\mu$ and the second moment is at most $C\gamma_p^2$. Also twice the indicator of either output has mean $\int(g_p^2+g_{p+1}^2)d\mu$ and second moment at most $C\gamma_p^2$. If pairing stops at $k$, twice the indicator of the unpaired $k$ in its passthrough setting estimates $\int g_k^2\,d\mu$. Recursively subtract the estimate for $p+1$ from the estimate of the sum to estimate $\int g_p^2\,d\mu$. Its root second moment is at most $C\sum_{q\ge p}\gamma_q\lesssim\gamma_p$ by the triangle inequality. With untruncated pairing use the convergent alternating sum of the pair indicators starting at $p$, which has the same property.

Thus all $t_l\int R_{ab}\,d\mu$ for $1\le l\le m$ have simultaneous unbiased per-photon estimates of uniformly bounded second moments. Indeed multiply the corresponding product estimate by $t_l/(\gamma_a\gamma_b)\lesssim1/\gamma_a$. With $I=\{1,\ldots,m\}$, subtract the known column $E_{I0}v_0$, average over photons, and multiply by $E_{II}^{-1}$. Each coordinate of the resulting vector has standard deviation at most $C/\sqrt n$ by the row sum bound. It estimates $v_j\eta_j$ where $\eta_j=\int C_j\,d\mu$. Divide by $v_j$ and convert to the Legendre target by (8) of the main proof. The total root variance is bounded by
$$
 \frac{C}{\sqrt n}\sum_{j\le m,\ j\ge1}\sqrt{m-j+1}\,v_j^{-1}
 \lesssim \frac{1}{v_m\sqrt n},
$$
since $v_m/v_j\le 2^{j-m}$. This argument allows arbitrary dependence between coordinates of each observation.

For bias, split $I$ into its two parities. If $d$ is the last degree of one parity, the omitted input on that parity has sup norm at most $\sqrt2\,v_{d+2}$ by $|\eta_j|\le\sqrt2$. The row sums in (S2) and the inverse row sums bound the resulting bias before division by $v_j$ by $C v_{d+2}$. After division and conversion, the bias norm for that parity is bounded by $C v_{d+2}/v_d\lesssim\Delta/m$ since $d\ge m-1$. This proves sufficiency of $O_\tau(v_m^{-2})$ photons.

## Lower bound for every allowed effect

First use the midpoint object
$$
 \mu_*=\tfrac12\nu+\tfrac14(\delta_{-1}+\delta_1),\qquad
 \mu_\pm=\mu_*\pm\tfrac12 T_m\nu .
$$
These are probabilities. We remove the atoms below. As in the main proof, the last target separation is at least $1/\sqrt2$. Let $\rho_*$ be the midpoint state and let $D$ now denote the diagonal matrix of its PAD probabilities. For every allowed effect $M$, symmetry gives
$$
 \operatorname{tr}(M\rho_*)=\operatorname{tr}(MD),\qquad
 D_{pp}\gtrsim\gamma_p^2.
$$
This uses the absence of distinct same-parity entries in $M$, absence of opposite-parity entries in $\rho_*$, and the endpoint masses. Write $B=\rho_{\mu_+}-\rho_{\mu_-}$. We show
$$
 \sum_{p,q\ge0}\frac{|B_{pq}|^2}{D_{pp}+D_{qq}}\lesssim v_m^2 .\tag{S3}
$$
Only this estimate uses the endpoint masses. They ensure that the sorter sees substantial shot noise even at very high orders.

Fix $p\le q$, $l=p+q$, $a=\lfloor l/2\rfloor$, $b=\lceil l/2\rceil$, $p=a-d$, $q=b+d$. Let $Z$ be as before and define $\widetilde Y_{l,l+2h}=2^h|Y_{l,l+2h}|$. Its row and column sums are bounded by the exponential series. We have
$$
 \begin{aligned}
 |c_{pq,h}|&\le 2^{h+d}|c_{ab,h}|,\\
 \gamma_q&\lesssim t_l\,(\Delta/2)^d/d!.
 \end{aligned}
$$
For the first bound, increasing $b$ only increases the rising factorial in the denominator. Replacing $a$ by $p$ costs a ratio
$$
 \frac{(a+3/2)_r}{(p+3/2)_r}
 =\frac{(p+3/2+r)_d}{(p+3/2)_d}
 \le\binom{r+d}{d}\le 2^{h+d}.
$$
Now $B_{pq}=\gamma_p\gamma_q\int R_{pq} T_m\,d\nu$. Expanding into powers with nonnegative $M_{mj}$ gives
$$
 \frac{|B_{pq}|}{\gamma_p}
 \lesssim \frac{\Delta^d}{d!}\,v_m(\widetilde Y Z)_{lm}.
$$
Square and sum over $l,d$. The indicated column has bounded $\ell^2$ norm, proving (S3).

For completeness, (S3) implies a one-photon chi-squared bound relative to the midpoint of $C v_m^2$. In a finite truncation set $L_{pq}=2 B_{pq}/(D_{pp}+D_{qq})$, so $B=(DL+LD)/2$. For an outcome effect $M$, Cauchy–Schwarz gives
$$
 |\operatorname{tr} MB|^2
   \le \operatorname{tr}(MD)\operatorname{tr}(MLDL).
$$
Summing the second factor gives $\operatorname{tr} DL^2=2\sum |B_{pq}|^2/(D_{pp}+D_{qq})$. One may apply this first to any finite partition of the outcomes with all matrices compressed to finitely many modes. Pass to the limit for that partition using trace-norm convergence of the compressed states, then take the supremum over partitions (the squared $L^2$ norm of a likelihood ratio is the supremum over simple-function projections). The probability difference relative to the midpoint uses $B/2$, so the bound follows for either sign.

For adaptive settings the same bound holds at each history. Successive conditional expectations bound the second moment of each joint likelihood ratio under the midpoint by $(1+C v_m^2)^n$. TV from each alternative to the midpoint is at most half the square root of this bound minus 1 inside the root. Thus TV between alternatives is at most $1/2$ when $n\le c v_m^{-2}$ for sufficiently small $c$. The testing inequality of the main proof applies.

Finally, replace each endpoint atom in all objects by a uniform density on a shrinking one-sided interval in the support. At each fixed $n,m,\Delta$, the target separation is unchanged and the one-photon states converge in trace norm by norm continuity of $\psi_u$. The $n$-copy states also converge in trace norm by telescoping. This implies convergence in TV of the data under any such protocol, uniformly in the protocol by contraction under measurement. The same minimax lower bound follows for densities. Since $v_m^{-2}=2^{2m-1}(k!)^2(2/\Delta)^{2k}$, this finishes (S1).


## How many PAD modes must one output combine?

**Proved.** Consider sequential single-photon measurements with arbitrary classical feedforward. Suppose each conditional measurement can be refined into rank-one effects each supported on at most $s$ PAD basis vectors. Any indices can be chosen. Define $n_s$ as the threshold for this class. Also consider the class with all effects banded in the PAD basis, with entries vanishing for $|i-j|\ge s$. The conclusions below hold for its threshold too. Then for $2\le s=o(m)$, uniformly in $0<\Delta\le1/4$ at the prescribed tolerance,
$$
 \log(n_s/n_Q)=m\log 2+o(m). \tag{S4}
$$
Consequently, avoiding an exponential loss requires some output superpositions with support growing at least linearly in $m$ in these models. The requirement concerns the overall superpositions. A network of two-port gates can realize a dense superposition, so this is not a lower bound on the number of ports in a single gate.

For the lower bound we first give a convenient identity for the exact amplitude, including all orders. The linear operator
$$
 (\mathcal T P)(u)=P(u)+
 \sum_{h\ge1}\frac{(-\Delta^2u^2/4)^h}{h!(h-1)!}
 \int_0^1 t^{1/2}(1-t)^{h-1} P(tu)\,dt
$$
takes $u^p$ to $g_p/\gamma_p$ by the beta integral. Since $\|P(t\,\cdot)\|_{L^2(\lambda)}\le t^{-1/2}\|P\|_{L^2(\lambda)}$,
$$
 \|\mathcal T-I\|_{L^2(\lambda)\to L^2(\lambda)}
 \le \sum_{h\ge1}\frac{(\Delta^2/4)^h}{(h!)^2}<1/2.
$$
As $d\nu\ge (2/\pi)d\lambda$, this means that to bound the shot noise under the midpoint $\nu$ from below we can work with ordinary monomials. Specifically for a vector $v$ of finite support $J$,
$$
 \langle v,\rho_\nu v\rangle
 =\int\left|\sum_{p\in J}\bar v_p g_p\right|^2d\nu
 \gtrsim\int\left|\sum_{p\in J}\bar v_p \gamma_p u^p\right|^2d\lambda .
$$


Within one parity, the monomial Gram matrix has entries $1/(p+q+1)$. The diagonal of its inverse at $p$ equals
$$
 (2p+1)\prod_{\substack{q\in J,\ q\ne p\\q\equiv p\ (2)}}
 \left(\frac{p+q+1}{p-q}\right)^2 .
$$
For example, take the ratio of the determinant with $p$ deleted to the full determinant, using the Cauchy determinant $\prod_{i<j}(x_i-x_j)^2/\prod_{i,j}(x_i+x_j)$ at $x_i=i+1/2$ over that index set. The determinant identity also follows by bringing to a common denominator, alternating in the two index lists before setting them equal, and determining the constant by successively taking residues at a zero denominator.

When $|J|\le s$, the product above is at most $[C(1+p/s)]^{4s}$. In fact the absolute unsquared ratio at distance $d$ is at most $1+(2p+1)/d$. There are at most two indices at each positive distance, and $\prod_{d=1}^s(1+(2p+1)/d)\le(s+2p+1)^s/s!$. By the Gram inverse bound on each coefficient separately, then averaging at most $s$ such bounds, it follows that
$$
 \langle v,\rho_\nu v\rangle\ge\sum_p D_p |v_p|^2,\qquad
 D_p=\frac{c\,\gamma_p^2}{s(2p+1)[C(1+p/s)]^{4s}}. \tag{S5}
$$
This holds for vectors with the specified support limit. In particular $\operatorname{tr} M\rho_\nu\ge \operatorname{tr} M D$ for each allowed effect, where $D$ is the diagonal with entries $D_p$. The inequality passes to sums and integrals of rank-one effects by positivity. For a banded positive semidefinite effect, first compress to finitely many modes. Its Cholesky columns have at most $s$ entries since elimination in order preserves the band (use an added $\epsilon I$ and a limit if singular). Apply the same estimate and pass to the limit by trace-class continuity.

Return to the pair $(1\pm T_m/2)\,\nu$ from the main proof, with midpoint $\nu$, and again let $B$ be the state difference. The estimate before (S3) for $|B_{pq}|/\gamma_p$ is unchanged because the difference object is unchanged. For $p\le q$ we incur the extra factor $s(2p+1)[C(1+p/s)]^{4s}$ in the squared sum. For $l=p+q$,
$$
 (1+p/s)^{4s}\le (1+m/s)^{4s}\exp(4(l-m)_+).
$$
The entries of $\widetilde Y Z$ are bounded by $C' e^{-4|l-m|}$ at $(l,m)$, since even after multiplying the entries of each factor by $\exp(4|i-j|)$ their absolute row and column sums are bounded by the factorial estimates used for (S2)–(S3). The triangle inequality on index distances gives the product bound. Thus
$$
 \sum_{p,q}\frac{|B_{pq}|^2}{D_p+D_q}
 \lesssim v_m^2\,s(m+1)[C(1+m/s)]^{4s}.
$$
The chi-squared proof following (S3) only needs the inequality between midpoint and diagonal probabilities in (S5). The same testing argument therefore gives
$$
 n_s\gtrsim
 \frac{v_m^{-2}}{s(m+1)[C(1+m/s)]^{4s}} .
$$
In each class the adjacent-pair upper bound works for $s\ge2$. Since $s\log(C(1+m/s))=o(m)$ for $s=o(m)$, (S1) gives (S4). The conclusion is also uniform as $\tau$ decreases through $(0,1/10]$ by the rescaling and unbiased adjacent-sorter construction in [PRECISION.md](PRECISION.md).

