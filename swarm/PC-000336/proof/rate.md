# How far the spatial correlations extend

**Theorem M (proved).** Consider [the nonperiodic construction N](nonperiodic.md). For a fixed observation radius $w$, set
$$
 b_w(r)=\sup_{|x|\ge r}\ \sup_{|F|,|G|\le 1}
           |\operatorname{Cov}(F,G)|.
$$
Use arbitrary measurable real observables of the packing in balls of radius $w$ at zero and $x$, respectively. The estimates apply to both the centers and the dielectric, including joint observations. Distances here are physical, in conventional units, and the law is on all space. Constants in this appendix can depend on the design and on $w$.

1. In N as stated, $b_w(r)=O((\log r)^{-1/2})$. For every fixed $m$ at sufficiently small allowance, this order is **attained** for some finite $w$ by products of $m$ point readings in each window. Thus there really is long-range information in those probabilities, even though all the lower correlations agree with the unmodulated law.
2. There is an alternative explicit choice of the three stationary label strings and the independent displacements of the phase map (28), **with all the conclusions of N, O, I and Y and the same powers in contrast**, for which
$$
            b_w(r)\le C_{w,\eta}(1+r)^{-2+\eta}
          \quad\text{for every fixed } w<\infty,\quad \eta>0 .        \tag{M1}
$$
The law is a single law for all $w,\eta$. It still has the obstruction (N2) to a strained periodic approximation. The modification does not use deterministic periodic placement of any centers.
3. The exponent in (M1) is **sharp for this law**. For a fixed finite $w$,
$$
               \lim_{r\to\infty}\frac{\log b_w(r)}{\log r}=-2,
           \qquad b_w(r)\ \text{is not }O(r^{-2}).                \tag{M8}
$$
The lower test uses a product of $2m$ point readings in each window. Also J, N and this modification match an unmodulated isotropic law through order $2m-1$, with the transport comparison of Y. For the modified law the first distinguishing order is exactly $2m$. See Sections 7–8.
4. There is a restriction on a whole class of phase constructions including ours. A stationary mixing circle-valued $C^1$ field on $\mathbb R^3$ with a lift of bounded gradient and **nonzero mean gradient** cannot have covariances of all gradient components decaying as $O((1+r)^{-2-\eta})$ for any $\eta>0$. In particular the generating phase cannot have finite range of dependence. This assertion about a latent variable gives no impossibility theorem for a different construction or for the observed packing.

Part 2 uses binary sequences with very small fluctuations of local word frequencies, for which independent random integer shifts are particularly effective. The sequences still contain arbitrarily long constant runs. We give the construction and estimates here. [Numerical checks](../code/rate.py) and [output](../data/rate.log) include short words, the finite difference estimates and the exponents in the phase argument.

## 1. Reduction to two windows in the environment

We will use only the derivative bound
$\|D\Phi_0-I\|_\infty\le12 U^{-400}$
and the laws in (28) or Section 4 below. We use the word *environment* here for the phase map and the three independent strings, which generate the bias function
$$
                    B(x)=\mathfrak s(\Phi_0(x)).
$$
Before drawing the independent microscopic Poisson inputs, this is the only field needed to implement the packing rule. For observations within a fixed ball of radius $w$ we need $B$ only at candidate anchors in the concentric enlarged ball of radius $W=w+1$, since $10Rh<1$ for $R=4mS$ in P. This includes possible parent and group decisions even for spheres touching that window. For either construction, the covariance up to $O_A((1+|x|)^{-A})$ for every $A$ is the covariance of the two **conditional means given the environment**, uniformly for the indicated observables. Indeed truncate the raw parent process in the two enlarged balls at stage $n$ maximal with $2^{6n}\le |x|/(4096 h)$. By (P2) and the rule for local approximation in (P8), these errors decay faster than any power, and the truncated inputs are independent, conditional on the environment. This comparison can use the exact conditional means afterward since their errors are bounded by the same coupling probabilities.

A single conditional mean at $x$ uses the fractional phase there, the local increments
$$
            u_x(z)=\Phi_0(x+z)-\Phi_0(x)-z,\qquad |z|\le W,
$$
and a bounded length of each label string starting at a shift given by the integer parts of $\Phi_0(x)$, with a possible fixed negative offset. Indeed $|u_x|\le12 W U^{-400}$. A common integer length $l=\lceil10(W+2)\rceil$ works. Use a uniformly random phase and the stationary string laws independently for this window, leaving its increments fixed. The resulting averaged mean $A_x(u_x)$ is bounded by one and is Lipschitz in the uniform norm of its argument, with a constant **uniform over the observables**. To check this, couple all the raw data, strings and phase. At a given anchor the two values of the bias agree unless one of three phase coordinates is within the increment error of a voxel face. This has conditional probability at most $6M_c$ times that error, by the uniform phase and independence of raw data. Use a union bound in expectation over the anchor proposals, which have finite mean count in the enlargement. On agreement the entire window agrees, including for discontinuous observables. In each model the unconditional one-window mean is $\mathbb E A_x(u_x)$ by stationarity of the strings and the uniform additive phase.

Here is a useful estimate once the two averages have been separated. Suppose the sum of derivative bounds for the phase layers at radii larger than $|x|/16$ is at most $e(|x|)$, and smaller-layer increments in the two windows are independent, as holds for sufficiently large $|x|$ by (28). Given all the larger layers, $A_0(u_0),A_x(u_x)$ are independent. Each conditional mean is within $C_w W e(|x|)$ of the deterministic value obtained by dropping the larger increments. Thus
$$
      |\operatorname{Cov}(A_0(u_0),A_x(u_x))|
                              \le C'_w e(|x|)^2 .                 \tag{M2}
$$
Bounding just the one-window error would lose one power.

## 2. Detecting the slow correlations of N

First keep the independent fair axis bits in N and the original map (28). Write $t=|x|$. In each window the labels can be averaged separately unless the index lists on some axis intersect. This latter probability is $O_w((\log t)^{-1/2})$. Here is the quantitative version of the escape argument in N, Section 5. In the layers with $6R_j<t$, except for a fixed initial segment if desired, the event of a uniform component at $x$ in (28) has independent trials of fixed positive probability. It leaves the origin unaffected by that mark. There are order $\log t$ trials. By the variance bound the probability of fewer than half the mean number of successes is $O(1/\log t)$. Condition on the locations and all except these successful marks. On the remaining event the bound by the integral of the absolute sinc power in N, Section 5, bounds each coordinate density by $C/\sqrt{\log t}$. Intersecting lists require the increment to fall in a fixed interval. This proves the assertion. Since the labels are independent, the two local averages over the strings given the map thus factor with the stated error.

The two phases modulo one can also be averaged independently, up to $O_w(t^{-a})$ for some $a>0$. In the layers $4W<R_j<t/16$ test for exactly one point within $R_j/4$ of $x$ and no others within $3R_j$ of $x$. This event has probability
$$
                  p_*=(\pi/1536)\exp(-36\pi/32)>0.                \tag{M3}
$$
The mark at that point is constant on the entire second window, and affects nothing in the first. Failure of all trials has the stated power bound by independence. On success select the first such layer by positions alone. Conditional on the other data the mark supplies an independent uniform phase at $x$, without changing either local increment field. The independent $\Theta$ supplies the phase at zero. These two phases are jointly independent of both increments, conditionally on success. After this averaging, remove the success restriction with the same error bound. Estimate (M2) applies with $e(t)=O(1/t)$. These comparisons can be made on the product expectation, since both one-window means have already been identified. This proves the upper bound of part 1.

**Lower bound.** Use the $m$ points $u_i=iSh e_1$ for $0\le i<m$, with $S=10^4m$ from P. Let $F$ be the product of the indicators of dielectric occupancy at them. Conditional on the environment its mean has the exact form
$$
             c+\int B(v)\,\mu(dv)                                \tag{M4}
$$
for a positive, nonzero finite measure $\mu$ supported in $|v|\le1/8$. Indeed given the unmarked geometry, orientations and jitters of the potential pairs, the occupancy at each point depends on at most one bit. The only dependence on the biases comes when all points belong to potential pairs of the $m$ different members of **one** group. The extra contribution from (T1) is then $2^{-m-1}$ times that anchor's bias. This gives $\mu$ by averaging the location of that anchor. It lies within $m S h+3h$ of the first point. The event has positive probability. For example prescribe the isolated oriented anchor near zero pointing very close to $e_1$, and in the first proposal layer prescribe isolated parents very close to $u_i-h e_1/16$, with no competitors near the targets. These parents are then nearest, since all later parents must stay at distance $>h$. Choose the first columns of the orientations close to $e_1$ and the jitters near their midpoints. These are strict finite conditions of positive probability. At the translated window use the same observable so the conditional mean uses the same $\mu$ shifted by $x$.

The change in $\mathfrak s$ on switching the third label from zero to one is uniformly positive at a fixed local voxel for sufficiently small allowance, with a lower bound $c_m>0$ possibly depending on $m$. Indeed the difference in $c_s$ at the two assigned biases is at least $\rho/9$ by N, Section 6. As proved there the order-$m$ coefficient in (P4) is affine in $s$ with slope of magnitude at most one, and its slope is positive by (P5)–(P6) and (Q2)'s leading-order proof. The higher terms in the difference cost at most $2D^{m+1}/(1-D)=o(\rho)$, and $\rho=\Theta_m(D^m)$. This gives a positive bias difference at least $\rho/(20D^m)$.

Take $x=(t/\sqrt2,t/\sqrt2,0)$. For any $v,v'$ in the support of $\mu$, the first and second axis labels at $v,x+v'$ are distinct between the two windows, by the derivative bound for large $t$. Given the phase map, the covariance over the labels of $B(v)$ and $B(x+v')$ is zero if the third label indices are also distinct. Otherwise it is at least $c_m^2/4$, by conditioning on that shared fair bit and using independent first and second labels. The covariance of the label-averaged biases costs $O(t^{-a})$ in absolute value. Each is a bounded function only of a **single phase** modulo one, so the separating mark argument of (M3) applies directly.

We show that the shared-index probability is at least $c'/\sqrt{\log t}$ uniformly in $v,v'$. The uniform phase gives probability at least $1/2$ on the event that the third coordinate difference has magnitude at most $1/2$. The deterministic third-coordinate difference is at most $1/4$. Among the layers with $6R_j<|x+v'-v|$, reserve the first 256, available for all sufficiently large $t$. Require independent uniform components at **both** points in each reserved layer, with fixed positive probability by (28). Their sum of differences in the third coordinate has density bounded below by a fixed positive constant on $[-100,100]$. For example each difference has triangular density positive on $(-1,1)$, so the convolution is continuous and positive in the interior of its support, by integration over small boxes around equal summands. The tail over layers with $6R_j\ge |x+v'-v|$ has magnitude at most 72 by summing the Lipschitz bounds $6/R_j$. The intervening layers give a difference of two independent identically distributed sums, each of variance $O(\log t)$. With probability at least $c''/\sqrt{\log t}$ their difference has magnitude at most one. Indeed at least half the probability of one sum lies in an interval of length $O(\sqrt{\log t})$ by Chebyshev. Partition this interval into intervals of length at most one and use Cauchy–Schwarz on the sum of squared probabilities. Independence between these three collections and integration against the reserved density prove the assertion. The small variance and large distance statements concern $t\to\infty$ for fixed design.

Integrate the covariance bounds against the two copies of $\mu$ in (M4), then use the microscopic error estimate of Section 1. This proves the claimed lower bound for N. Its sign is not inferred merely from a positive effective permittivity contrast.

## 3. Binary strings with controlled averages under random shifts

We give an explicit elementary construction on an odometer, i.e. a random coherent residue modulo a nested sequence of periods $P_s$ with $P_s\mid P_{s+1}$. Each residue is uniform, and one passes from one to the next by selecting a uniform lift. Write $T$ for addition of one, also for its action $f\mapsto f\circ T$ on functions. This is an invertible probability-preserving action. It is ergodic because conditioning an invariant function on any one residue gives a constant by transitivity, and the finite-residue functions are dense.

We construct a binary function $b$ so that its string $b(T^n\theta)$ has arbitrarily long constant runs of both colors almost surely. For every indicator $f$ of a prescribed word on $l$ consecutive indices and every integer $k\ge1$ it will satisfy
$$
           f-\mathbb E f=(I-T)^k g,\qquad
           \|g\|_2\le C_{k,l},\qquad
           C_{k,l}=(4P_{\max(k,8l,1)})^{k+1}.                    \tag{M5}
$$
In particular, averaging $k$ independent shifts uniform in $\{0,\ldots,N-1\}$ gives an $L^2$ error at most $(2/N)^k C_{k,l}$ from the mean. Indeed
$(I+T+\cdots+T^{N-1})(I-T)=I-T^N$. Shifts of the index at which the word begins do not change this norm. We detail how arbitrarily high powers in (M5) are compatible with unbounded runs.

**A finite list.** For any positive period $P$ and $K\ge1$ choose a finite list of positive integers $n$ separated by at least three, each with a sign $a_n\in\{1,-1\}$, satisfying
$$
   \sum_n a_n(Pn-1_{\{a_n=-1\}})^j=0,\qquad 0\le j<K.               \tag{M6}
$$
For a proof, at step $r$ have two lists with moments of orders below $r$ zero and moments of order $r$ strictly positive and strictly negative respectively. Start at $r=0$ with the two separate one-term choices at 2. Translate a list by adding an integer to each index. This preserves the vanishings and the order-$r$ moment, and adds $(r+1)$ times the translation times $P$ times that order-$r$ moment to the order-$(r+1)$ moment. Combine positive integer numbers of copies of the two lists to cancel order $r$, possible since the moments are integers. Place the copies disjointly in two groups with sufficient separation. Moving the whole positive group sufficiently far to the right gives a strictly positive order-$(r+1)$ moment, and moving the negative group to the right instead gives a negative one. This proves the induction. For a deterministic choice one may enumerate lists by increasing maximum index, then lexicographically, imposing minimum index at least two.

**A step of the word construction.** Start with $P_0=128$, a word of 64 zeros followed by 64 ones, repeated. At stage $s$ take the current word of period $P=P_s$ with runs of length at least $64+s$ of both colors. For each of the two colors choose a cut $c$ at the middle of such a run (for definiteness the least residue with at least $\lfloor(64+s)/2\rfloor$ of that color on each side). Take one copy of a list (M6) for $K=s+1$ per color. Use a sufficiently large positive translation of the second list so that the selected segments
$$
          [c+Pn,c+P(n+1))\cap\mathbb Z
$$
are disjoint with at least two full periods of space between them, also between the two lists. Such a translation does not change (M6). Use the least nonnegative translation giving this separation with the second group to the right. In each selected segment rotate the word by **one index**, to the right for sign $+1$ and left for $-1$. This grows one of the two adjoining runs of that color by one, shrinking the other. Indeed the middle pattern is translated by one, and the two cuts and their immediate neighborhoods inside and outside the segment have that color. Both colors occur in the word so the two affected runs really are distinct. Within a list the required spacing holds by the separation of indices. Thus both colors have runs of length at least $64+s+1$ somewhere after the changes.

Let $H_s$ be the least integer at least $100P_s$ containing all the segments within $[P_s,H_s-P_s]$, meaning the least such right endpoint. Set
$$
 P_{s+1}=\text{least multiple of }P_s
         \text{ that is at least } (2^{s+10}H_s)^{4s+20}.
$$
Apply just these changes in the first $H_s$ sites of the repeated old word of this new period. Denote the successive functions of the residues by $b_s$. The changed fraction at step $s$ is at most $H_s/P_{s+1}\le 2^{-s-20}P_s^{-3}$. The series is summable, so these binary functions stabilize almost surely, also at every integer translate by a countable intersection. Let $b$ be the limit. An occurrence of a prescribed run of length $64+s$ in $b_s$ has probability at least $1/P_s$ at the origin, and later losses to this probability cost at most
$(64+s)\sum_{j\ge s}2^{-j-20}P_j^{-3}<1/(2P_s)$.
Thus the run occurs somewhere almost surely by ergodicity, giving the assertion for all lengths and both colors. The tail bounds also give effective cylinder probabilities. A finite restriction of the string can be sampled by comparing a uniform draw to these computable cumulative probabilities, almost surely avoiding equality. Sampling successive unspecified sites by such conditional probabilities gives the same law.

**Proof of (M5).** Fix $k,l$ and consider the difference between the two word indicators at stages $s+1$ and $s$ for $s\ge s_0=\max(k,8l,1)$. Use the starting index as argument of the indicator. In a segment for one color the original indicator, minus its value on the constant string of that color, has support strictly inside the segment even allowing the one-index translation. The $l$-word cannot see a change across either cut, since the cut has margins of the same color of length at least $l+2$ on both sides. Thus the new indicator within the segment is exactly the translated old one with the constant background restored. Represent finite coefficient lists by polynomials in $z$ with exponent the starting index. If $A_c(z)$ is this background-subtracted list for an unshifted segment starting at $c$, the total difference from that color has polynomial
$$
             A_c(z)(z-1)\sum_n a_n z^{Pn-1_{\{a_n=-1\}}}.
$$
The minus sign corresponds to $z^{-1}-1=-(z-1)z^{-1}$. By (M6) the sum has a zero of order at least $s+1$ at one, since falling factorials are polynomials of the corresponding degrees. This works for each color separately. Hence the difference is a $k$th difference of a sequence supported within the first $H_s$ sites. In detail, take successive cumulative sums, which vanish beyond the support at each step because of the zero at one remaining before that summation. Their supremum is at most $H_s^k$. This gives the backward differences $I-T^{-1}$ on the cyclic word. Extra shifts and signs give $I-T$ with the same norm. In the probability norm the primitive costs at most
$$
         H_s^{k+1/2}/\sqrt{P_{s+1}}\le 2^{-s-1}.
$$
These differences have zero mean. The centered starting indicator at period $P_{s_0}$ has a $k$th primitive of norm at most $(2P_{s_0})^k$ by cumulative sums and subtraction of the mean each time. Sum the primitives in $L^2$ and take the limit of the indicators. This proves (M5), with a uniform constant for the word length.

## 4. The modified environment

Take the three strings to be independent copies of Section 3. They replace the three independent-bit strings of N. For the phase field keep the independent uniform $\Theta$ of (28), and replace its layers by the following. At index $j=0,1,\ldots$ take $2^{20}$ independent copies of a layer as in (28) of radius
$$
                  L_j=2^{40}2^j U^{400}.
$$
The point intensity, retention rule and spatial cutoff within each copy are the same functions of its radius as before. Choose $k_j$ to be the largest integer $64\le k\le j$ for which
$$
                     3\cdot 2^{3k}2^k C_{k,k}\le 2^j .
$$
If none qualifies take $k_j=0$. Then $k_j\to\infty$ since each fixed $k\ge64$ eventually qualifies. For $k_j>0$ put $N_j=2^{\lceil8j/k_j\rceil}$, and take $N_j=1$ otherwise. A vector mark has independent coordinates, each the sum of a uniform on $[0,1)$ and $k_j$ independent discrete uniforms on $\{0,\ldots,N_j-1\}$. All assigned marks are independent. Use the sum over all indices and copies of the resulting vector fields minus their values at zero in (28).

The fields are still locally well defined, continuously differentiable with locally Lipschitz derivatives, and satisfy
$$
   \|D\Phi_0-I\|_\infty
   \le \frac{6\cdot2^{-20}}{U^{400}}\sum_{j\ge0}
                    (1+j\,2^{1+j/8})2^{-j}
   \le 12 U^{-400}.
$$
Indeed each coordinate of the mark is at most $1+j\,2^{1+j/8}$ and the remaining factors are as in (28). The same argument with an extra inverse radius controls second derivatives on each smooth piece and the Lipschitz constants of the first derivatives. The anchored series converges on compact sets by the derivative bound. Its increments are stationary. Also the derivative sum over $L_j>t/16$ is
$$
             e(t)= O_\epsilon((1+t)^{-1+\epsilon})                 \tag{M7}
$$
for every $\epsilon>0$, since $k_j\to\infty$. This follows by summing a geometric bound for $j$ large with $1+jN_j\le 2^{\epsilon j}$.

Conditional on the phase data, simultaneous integer shifts preserve the string law. The centering and Haar-phase argument of N, Section 5 proves stationarity in physical space. All phase derivative, distortion and accuracy requirements of J, Q and O hold with the same $U$. All needed bias evaluations can be made almost surely by the tail bounds on the phase series, the Haar shift avoiding the voxel faces, and the finite string sampling just described. All deterministic tests in N apply to arbitrary strings. Its obstruction (N2) uses only arbitrarily long constant runs of both types in each string, which we proved. The multiscale, resolvent, dynamical and finite-size estimates condition on all these data and are uniform. So is (Y7). The unmodulated law and all lower marginal arguments are unchanged. This verifies the inheritance of conclusions subject only to the mixing assertion proved next. These modifications add a fixed factor in the first phase-layer radius and change no powers in $\delta$.

## 5. Decorrelation with the modified environment

Again put $t=|x|$ and take $t$ sufficiently large at fixed design and $w$. Among layers with
$$
                         \sqrt t\le L_j<t/16
$$
look for a success of (M3) at $x$, in the fixed order of indices and copies. The failure probability is $O(t^{-10})$ since $2^{20}p_*>40$ per octave and the number of octaves is $\tfrac12\log_2 t+O(1)$. The event and the selected layer use positions alone. Its mark is constant throughout the enlarged window and invisible to the first one. It affects neither increment field. Write the mark as fractional plus integer parts, the latter sums of $k_j$ uniforms per coordinate.

Condition on the layer positions, the choice of success, and all phase marks except this one. For now fix also $\Theta$ and the fractional part of this mark. The local conditional mean in the first window is a bounded function of the three odometer residues. The mean in the second is a bounded function of three words of length $l$ in those same strings, with fixed shifts and the additional independent random integer shifts. Here the carry from adding the fractional phase is included in the fixed shifts. For all sufficiently large $t$, $k_j\ge l$. Average over the integer shifts on the second function alone. Its $L^2$ error as a function of the residues from its independent string average is at most
$$
       3\cdot 2^{3l}(2/N_j)^{k_j} C_{k_j,l}
            \le 2^{-7j}=O(t^{-7/2}).
$$
Indeed expand in the at most $2^{3l}$ products of word indicators. In a product each factor is bounded by one after averaging. Telescope the difference from the product of means, using (M5) for each replaced factor. The last inequality uses the defining condition for $k_j$ and $N_j^{k_j}\ge2^{8j}$. The bound is uniform over the conditional functions. Cauchy–Schwarz with the first bounded function proves that the product expectation can use independent string averages at this cost, despite the overlap of the underlying residues.

We can now average the fractional part of the selected mark and $\Theta$, giving the independent uniform phases as in Section 2. Thus the product expectation of the original observables differs from $\mathbb E A_0(u_0) A_x(u_x)$ by $O_w(t^{-7/2})$, including the raw-input approximation and the removal of the success restriction. By (M2) and (M7), using $\epsilon<\eta/2$, this proves (M1) and hence mixing, also for $L^2$ observables by approximation with bounded local ones.

## 6. Why the generating phase cannot have finite range

Here is the proof of part 4, independent of the sphere law. Write the stationary circle field as $\varphi(x)\bmod1$ with a real lift on all space and put $v=\mathbb E\nabla\varphi$. Its gradient is an observable of the circle field by local lifting or difference quotients. Use $u(x)=\varphi(x)-v\cdot x$, $g=\nabla u$ and allow any integer choice of lift. Suppose all covariances of the components of $g$ are bounded by $C(1+|x|)^{-p}$ for some $2<p<3$, which suffices by decreasing any larger exponent. Write $A_s u(x)$ for the average on the cube of side $s$ centered at $x$.

For $R\ge1$ the following bounds hold in the probability $L^2$ norm:
$$
 \|A_{2R}u(x)-A_Ru(x)\|_2\le C' R^{1-p/2},\qquad
 \|A_R u(x)-A_R u(0)\|_2\le C' |x| R^{-p/2}.
$$
For the first write $A_Ru(x)=\int_{[-1/2,1/2]^3}u(x+Rz)\,dz$ and differentiate in $R$. The integral of $z\cdot g(x+Rz)$ has second moment bounded by a constant times
$\iint (1+R|z-z'|)^{-p}\,dz\,dz'\le C''R^{-p}$
since $p<3$. Integrate in $R$. The second estimate uses differentiation in the center with the same covariance bound. All differences used here are lift independent, and the differentiations follow by the bounded gradient.

Use the lift with $\varphi(0)\in[0,1)$. The first estimate summed over dyadic radii gives an $L^2$ limit $a$ of $A_{2^j}u(0)$. By the second estimate it is the same limit at every fixed $x$. The unit random variable $Z=\exp(2\pi i a)$ is a measurable function of the circle field, since the lift is determined up to integers by integrating the observable gradient. On translating the field by $x$, the new centered lift is $u(\cdot+x)+v\cdot x$ up to a constant integer. Thus the corresponding variable is $e^{2\pi i v\cdot x}Z$ almost surely for each fixed $x$. If $v\ne0$ stationarity forces $\mathbb E Z=0$, but its correlation with its translate has modulus one, contradicting mixing. Finite dependence would imply mixing and the required covariance bounds. This proves part 4.

In the new construction the phase alone is mixing too, by the separating fractional mark and the truncated-increment argument of N. Its gradient covariance is bounded by $O_\eta((1+|x|)^{-2+\eta})$ by (M7) and independence of all sufficiently small layers at the two points. This phase argument alone does not give a lower bound on $b_w$ for the new packing, since the phase is hidden. We now give a separate test using only physical readings.

## 7. A strain measurement with $2m$ local readings

Keep $F$ from (M4), and use subscripts for its translation. On the modified packing take
$$
           A(y)=F_y F_{y+a},\qquad a=(1,1,1)/(8 M_c).
$$
The indicator $A(y)$ uses readings within radius one of $y$. Any possible contributing group in the first factor is disjoint from all groups involved in the second, since $mSh\ll M_c^{-1}$ by (Q9). More explicitly $U\ge 2^{10000}$, $4mS<U$, $h\le U^{-324}$ and $M_c\le U^7$. Condition on the potential parent and anchor data and local displacements and orientations, before the visibility bits. Each conditional mean at a probe is a constant or a constant plus $2^{-m-1}B(v)$ for a single qualifying anchor $v$, by the argument of (M4). The product expectation is the product of these conditional means by independence of the distinct groups given the environment. The event that **both** have a qualifying anchor has a fixed probability $p_2>0$, independent of $y$ and of the environment. Use the finite first-layer and anchor prescriptions of (M4) in the two disjoint enlarged neighborhoods. This does not require a factorization assumption on the final parent process.

Average over $\Theta$ and all label data, keeping the increment layers fixed. Every single-bias term gives the same constant as at zero. On the double event let $v,v'$ be the two anchors, $u=\Phi_0(v')-\Phi_0(v)$ and $z=M_c u$. The extra term is $2^{-2m-2}$ times a function $C(z)$, the autocorrelation of the undeformed bias with a uniform shift and the given stationary strings. It only uses $u$ because taking integer parts simply reindexes those strings. We have $z_i\in[.10,.15]$ for all components, by the anchor bound $mSh+3h$ and the uniform distortion. For $d'\in\{0,1\}^3$ write $C_{d'}=C(d')$. On this unit cube,
$$
 \begin{split}
 C_0-C(z)&=\sum_{d'\ne0}(C_0-C_{d'})\,P_{d'}(z),\\
 P_{d'}(z)&=\prod_{i:d'_i=1}z_i\prod_{i:d'_i=0}(1-z_i).
 \end{split}                                                       \tag{M9}
$$
Indeed the fractional parts within the first voxel are independent uniform under the shift and do not affect the voxel values. They determine which neighbor is sampled. Each loss $C_0-C_{d'}$ is nonnegative by Cauchy–Schwarz and stationarity. At least one is strictly positive. Otherwise the stationary voxel field would agree almost surely with every coordinate neighbor, by expanding the squared differences, hence be constant over all voxels. This contradicts the two types of runs in N, Section 6, and the strictly different effective values assigned to them.

For a direction $h'$ with positive components and $\max h'_i\le2\min h'_i$, the logarithmic directional derivative of every displayed $P_{d'}$ is at least
$$
                  (1/.15-4/.85)\min h'_i>\min h'_i .
$$
There is at least one positive term, and at most two negative ones. Since $P_{d'}\ge.10^3$ here, $C_0-C(z)$ increases with derivative at least $c\min h'_i$ for some $c>0$ depending on the fixed bias rule. This is a sensitivity estimate for an actual short-distance correlation.

Fix a sufficiently large qualified index $j$ and put $L=L_j$. Consider the spatial average $\overline A_L$ of this observable on $[-L/100,L/100]^3$. On the first copy of layer $j$, prescribe exactly one point in the ball of radius $L/1000$ about $(.75L,0,0)$ and no other point within $4L$ of zero. This has constant positive probability independent of $j$. The point is retained and its cutoff is the only nonzero one in this copy in all the windows considered. Denote that scalar cutoff by $\chi_z$ with the subscript now its center. At every pair of qualifying anchors there we have
$$
                 M_c\big(\chi_z(v')-\chi_z(v)\big)\ge .1/L .       \tag{M10}
$$
For verification, the anchor separation multiplied by $M_c$ has components in $[.12,.13]$. Relative to the cutoff center, points on the segment divided by $L$ have first coordinate in $[-.77,-.73]$ and other coordinates of magnitude at most $.02$. Their radial unit vector dotted into $M_c(v'-v)$ is below $-.09$. The derivative of the cubic in (28) on these radii has magnitude at least two with negative sign. Integration along the segment proves (M10).

Leave one independent **discrete uniform summand per coordinate** of that point's mark unexposed, conditioning on all other layer data. We continue to average over $\Theta$, labels and all microscopic variables. Compare the two events that all three remaining summands are in the lowest eighth or all in the highest eighth of $\{0,\ldots,N_j-1\}$. For sufficiently large $j$, $N_j\ge8$ since $k_j\le j$, and both events have probability $8^{-3}$. For every low-to-high pair of choices, the changes in the three components of $z=M_c u$ in (M9) are each the same positive factor from (M10) times the corresponding change of the mark. Their ratio is at most $4/3$, and each is at least $.075 N_j/L$. The whole line segment between these two $z$'s stays within the indicated bounds. Hence the conditional expectations of $\overline A_L$ on the two events differ by at least $c' N_j/L$, since the single-bias terms are constant and the double event has probability $p_2$ at every point of the averaging cube. The sign is uniform, so integration over the microscopic law and averaging over the cube do not dilute this bound. By the variance of conditional means,
$$
                   \operatorname{Var}\overline A_L
                             \ge c'' N_j^2/L^2 .                   \tag{M11}
$$
For example use half the mean squared difference of two independent draws of the conditional mean over the unexposed summands, then multiply by the fixed probability of the specified layer event. This lower estimate does not refer to hypothetical access to those marks in a measurement.

By stationarity the same variance is at most
$C L^{-3}\int_0^{L} r^2 b_1(r)\,dr$
by expansion of the square and the diameter bound. An $O((1+r)^{-2})$ upper bound is impossible since $N_j$ is unbounded. Indeed $k_j\to\infty$ and $j/k_j\ge\log_2 P_{8 k_j}$ by the defining inequality. For any small $\xi>0$ and large $r$ choose $L_j$ between $r^{1+\xi}$ and $2r^{1+\xi}$. Use (M1) with $\eta=\xi/2$ in the integral through $r$. Its contribution is $O(L_j^{-3}r^{1+\xi/2})=o(L_j^{-2})$. The remaining contribution is at most a constant times $b_1(r)$ by monotonicity. Thus $b_1(r)\ge c_\xi r^{-2-2\xi}$. Together with (M1) this proves (M8) with $w=1$. In particular the faster version still has no finite range of dependence.

## 8. A stronger comparison with a homogeneous law

This last observation applies to J, N, and the modified law of this appendix. Let
$\bar s=\mathbb E B(0)$
under the independent environment in each case. It is specified by the mean over the voxel array, also averaging the three stationary single-index label marginals where applicable. These marginals are computable by Section 3. Use the **constant** $\bar s$ in (T1) throughout the comparison packing. The resulting process is stationary isotropic and mixing as in P. It uses no phase or label field.

For any at most $2m-1$ dielectric readings, condition on the potential geometry, orientations and jitters. The selected parents depend on none of the environment or bits. Every joint probability as a function of the bias values involves at most one fully observed group. Indeed the other groups only use proper subsets whose joint probabilities are independent of bias. A full group's probability is affine in its bias, and the expectation at that anchor is $\bar s$ by stationarity and independence. This proves exact equality of all such joint laws. The same argument for terms in factorial counts on the potential centers proves equality of the point factorial moment measures through order $2m-1$.

The quantitative transport comparison of [Y](packet.md) also holds against this homogeneous law, replacing the scalar $c$ in (Y1) by the stopped-law $c_{\bar s}$. Indeed Section 1 of Y uses (Q5) and the independent raw-input tile bound, both uniform over constant biases. The packet calculation uses only $1\le c\le1+D$ and the two test bounds. Neither the $J$ side of the transfer proof nor spectral occupation changes. Thus one may use this stronger match of correlations at the cost of allowing a constant correlation in the group law of the comparison. If independent fair bits in the comparison are desired, the original match through order $m-1$ always holds.

The homogeneous law has covariance error $O_A((1+r)^{-A})$ for every $A$ on fixed windows by Section 1 with constant environment. In particular the slow correlation in Section 2 really distinguishes the original N at total order $2m$ despite the stronger match below that order. For the modified law, an even simpler distinction in mean follows from (M9). The centered correlations $C_{d'}-\bar s^2$ are bounded in absolute value by $V=C_0-\bar s^2>0$ by Cauchy–Schwarz. The weight at zero is at least $.85^3>1/2$, hence $C(z)-\bar s^2\ge(2\cdot.85^3-1)V>0$ at the probes. The expectation of $A(0)$ in Section 7 therefore exceeds the constant-bias value by at least $2^{-2m-2}p_2(2\cdot.85^3-1)V$. This also works in the original N. These are sharp order statements about joint dielectric readings.

## 9. Single-parent modulation with the same powers as the weak crystal

**Corollary (proved).** For an example with a wider sufficient window at weak contrast, take $m=1$ throughout the **J/N construction** with the following rules and exceptions. There is a stationary mixing packing of identical nonoverlapping balls in vacuum with no periodic subset of centers, with (N2), (I1), (I13), and with the faster choice of this appendix, (M1) and (M8). At sufficiently small allowance the relative window has width $\Theta(\delta^{200})$ with amplitude and dynamical length bounds $O(\delta^{-200})$ wavelengths. The exponents of Q use $j=1$. Individual ball displacements are still conditionally independent. The higher-order statistical agreement is reduced to order one.

Keep $S=10^4$, $R=4S$ and put just one target at the anchor. Choose the nearest parent as in P. Conditional on the bias $s$ at this anchor, keep the parent with probability $1/2+s/4$. Independently do this for each anchor given the environment and geometry. Keep every unassigned parent. Use (J1) as before. In (Q1) with $v_*=10^{-4}$ use
$$
            b_*=\frac{2^{-16}\,10^{-4}}{60R^3}
$$
and require additionally $D_0\le2^{-120}$ before taking the largest eligible power of two. Run the rest of Q using the eight arrays of N and $m=1$. Use the phase map and strings of Sections 3–4 here for the faster rate.

To check (Q2), the first-order coefficient in (P4) is simply the expected occupied volume fraction. For the two extreme homogeneous biases its difference is at least $b_*$ for **every stopping stage**. Indeed the usable anchor intensity is at least $2^{-16}/(20R^3)$ by the first-layer test of Q, Part I, and each contributes a difference of $1/2$ in keep probability. Even one ball has half-volume $(4\pi/3)(1/20)^3/2>10^{-4}$ in microscopic units. This bypasses the product of traceless matrices in (P5). The absolute higher-order tail costs at most $2D^2/(1-D)$ by contraction, so $c_+-c_-\ge b_*D/2$. The coefficient of $D$ is affine in the single bias with positive slope. Continuity, computability, (Q4)–(Q5), voxel selection, (Q6)–(Q12) all apply with the same bounds. In particular $\rho\le D/1024$, $U\ge 2^{10000}$, $R<U$, and (J2) follows from the extra cap and (Q9).

Any two possible deletions are still separated by at least $(R-4)h$, so the kept cover argument is unchanged. Every prescribed finite visibility assignment at the selected parents has conditional probability at least $4^{-K}$ for $K$ such parents (for a single desired bit the probability is at least $1/4$). Thus occupation, the two-density obstruction, and the patch tests of O and I still hold. The entire response argument uses only the conditional jitters and geometric bounds, which are unchanged. No proper-subset visibility marginal is needed. The article's constant-volume-fraction assertion in J is replaced here by uniform positive upper and lower bounds from separation and cover, since the mean keep probability can depend on the design. All powers follow from $z=\Theta(\delta)$, and the random transverse and longitudinal constraints are exactly the same as in J.

For (M1)–(M11) use a single dielectric reading in (M4). The coefficient of the anchor term is $1/4$, the double event still has positive probability, and the argument for (N2) uses only the affine leading dependence and the strict contrast of the labels. Section 8 and Y apply with the mean bias as comparison. In particular mean density is matched and a two-point observation can distinguish the laws. In contrast, larger $m$ can hide the design to arbitrarily high prescribed order. For $m\ge3$ the effective scalar difference starts with a longitudinal interaction. For $m=1$ the occupied volume fraction itself suffices.
