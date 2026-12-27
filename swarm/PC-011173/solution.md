# PC-011173 — Absolute separability at the APPT purity maximum

[Revised materials and certificates](./materials-v2.md) · [Integer verifier](./verify_m6.py) · [Theorem 2 checks](./verify_prop43_regime.py)

## 1. Result and scope

**Theorem 1.** For every integer $6\le n\le22$, let $d=6n$. The maximum purity over absolutely PPT (APPT) spectra on $\mathbb C^6\otimes\mathbb C^n$ and the maximum over absolutely separable (AS) spectra are both
$$
\boxed{\frac{d+8}{(d+2)^2}}.
$$
In each class the **unique ordered maximizing spectrum** is
$$
\lambda^{\rm one}=\frac{(3,1^{[d-1]})}{d+2},
$$
where brackets indicate multiplicity. All states on this unitary orbit attain the maximum.

This answers the $6\le n\le22$ part of the six-row question. The [six-row blueprint](https://the-omega-institute.github.io/trureturing-mdbook/Blueprint/D5/S3/Quantum/Entanglement/AbsolutePPT/SixRowMaximumPurity.html), Theorems 1.8 and 1.15, reports central optimality for $n\ge23$ and explicitly leaves the smaller dimensions untreated. The proof here is independent of that result. We use an analytic inequality near the one-spike spectrum and exact integer certificates for the rest of the ordered APPT region. To check the certificates, run `python3 verify_m6.py` in this folder.

**Theorem 2** concerns a different comparison. It gives explicit APPT spectra with purity above the maximum on the inner polytope, including squares $m=n\ge53$ and a band $m\ge16$, $4m\le n\le\lfloor m^2/4\rfloor$. All 1,395 band pairs through $m=35$ are already in [H. C. Jung's 2 December 2026 range](https://zenodo.org/records/24733683). [Tran's Theorem B](https://arxiv.org/abs/2611.01492) covers $n=4m$ throughout the band. The additional pairs relative to these two ranges have $m\ge36$ and $4m<n\le\lfloor m^2/4\rfloor$. Section 4 gives the uniform proof and the comparison with prior work.

**Limits of the result.** Membership in the inner polytope implies absolute separability. Theorem 2 gives a lower bound on the APPT maximum and leaves the AS maximum undetermined. In particular, it establishes no strict APPT–AS gap. Beyond the ranges already listed in PC-011173, the only pairs for which we settle equality here are those of Theorem 1.

## 2. Spectra and inequalities for the upper bound

Let $n\ge m\ge3$, $d=mn$, and use **zero-based indices** throughout. Write $\mathcal O_d$ for the ordered probability simplex
$$
\lambda_0\ge\lambda_1\ge\cdots\ge\lambda_{d-1}\ge0,\qquad
\sum_{i=0}^{d-1}\lambda_i=1 .
$$
Let $\mathcal A_{m,n}$ and $\mathcal S_{m,n}$ be its APPT and AS subsets, respectively, and let $F(\lambda)=\sum_i\lambda_i^2$. The inner polytope is
$$
\mathcal P_{m,n}=\left\{\lambda\in\mathcal O_d:
\sum_{i=0}^{m-2}\lambda_i \le 2\lambda_{d-1}+\sum_{j=1}^{m-1}\lambda_{d-1-j}\right\}.
$$
By [Tran, Theorem C](https://arxiv.org/pdf/2611.01492), $\mathcal P_{m,n}\subseteq\mathcal S_{m,n}$. Partial transpose preserves positivity of each product state and hence of any convex mixture of product states. Therefore $\mathcal S_{m,n}\subseteq\mathcal A_{m,n}$.

Set $r_k=k(k-1)/2$ and $s_k=k(k+1)/2$. We use the permutation form of Hildebrand's criterion in [Tran, Section 2.2](https://arxiv.org/pdf/2611.01492#page=7). Assign spectral indices $p_{ij}$ for $0\le i\le j<m$ and $q_{ij}$ for $0\le i<j<m$, with all $s_m+r_m=m^2$ indices distinct. For every such assignment an APPT spectrum makes the real symmetric matrix
$$
L_{ii}=2\lambda_{p_{ii}},\qquad
L_{ij}=L_{ji}=\lambda_{p_{ij}}-\lambda_{q_{ij}}\quad(i<j)
$$
positive semidefinite. Any partial assignment to distinct slots with distinct indices extends to a permutation since $d\ge m^2$. This includes spectra with ties and zeros.

The necessary direction follows directly from the APPT definition. For $x\in\mathbb R^m$, let $|\psi_x\rangle=\sum_{i=0}^{m-1}x_i|ii\rangle$. The partial transpose of $|\psi_x\rangle\langle\psi_x|$ has eigenvalues $x_i^2$ on $|ii\rangle$ and $\pm x_i x_j$ on $(|ij\rangle\pm|ji\rangle)/\sqrt{2}$ for $i<j$, with zeros on the remaining basis vectors. Choose $\rho$ diagonal in this basis, assigning the $p$ slots to the diagonal and symmetric vectors and the $q$ slots to the antisymmetric vectors. With $\Gamma$ denoting partial transpose, APPT gives
$$
0\le\langle\psi_x|\rho^\Gamma|\psi_x\rangle
=\operatorname{Tr}\big(\rho (|\psi_x\rangle\langle\psi_x|)^\Gamma\big)
=\tfrac12 x^\top Lx .
$$

### Lemma A. Linear inequalities

For $v\in\mathbb R^m_{\ge0}\setminus\{0\}$, let $w^+$ be the list of products $v_i v_j$ with $i\le j$ sorted in decreasing order, and $w^-$ the analogous list with $i<j$. Every $\lambda\in\mathcal A_{m,n}$ satisfies
$$
H_v(\lambda)=\sum_{\ell=0}^{s_m-1} w^+_\ell \lambda_{d-1-\ell}
             -\sum_{\ell=0}^{r_m-1} w^-_\ell \lambda_\ell \ge0.
$$

*Proof.* In order of decreasing product, assign the $p$ slots the indices $d-1,d-2,\ldots,d-s_m$ and the $q$ slots the indices $0,1,\ldots,r_m-1$. The two lists are disjoint. Then $H_v=v^\top L v/2\ge0$. In particular, $v=(1,1,0,\ldots,0)$ gives
$$
G_2=\lambda_{d-3}+\lambda_{d-2}+\lambda_{d-1}-\lambda_0\ge0 .
$$

### Lemma B. Quadratic inequalities

For each APPT spectrum the following forms are nonnegative. With $m=6$ there are six forms in the order shown.

**Minor.** The $2\times2$ minor gives
$$
4\lambda_{d-1}\lambda_{d-3}-(\lambda_0-\lambda_{d-2})^2 .
$$

**Two assignments in dimension three.** For $j=d-4$ and $j=d-3$, in that order, the form is
$$
2\lambda_{d-1}(2\lambda_{d-6}+\lambda_2-\lambda_{d-5})
-(\lambda_0-\lambda_{d-2})^2-(\lambda_1-\lambda_j)^2 .
$$

**Larger blocks.** For $4\le k\le m$ the form is
$$
2\lambda_{d-1}\big[2\lambda_{d-s_k}+(k-2)(\lambda_{k-1}-\lambda_{d-k-1})\big]
-\sum_{j=1}^{k-1}(\lambda_{j-1}-\lambda_{d-1-j})^2 .
$$

*Proof.* Consider a positive semidefinite principal block
$$
M=\begin{pmatrix}a&-u^\top\\-u&B\end{pmatrix},\qquad B\preceq\beta I .
$$
Positive semidefiniteness restricted to $(1,0)$ and $(0,u)$ gives $\|u\|^4\le a\,u^\top Bu\le a\beta\|u\|^2$. Thus $\|u\|^2\le a\beta$, also when $u=0$, since $a,\beta\ge0$.

For the first form choose $(p_{00},p_{01},p_{11},q_{01})=(d-1,d-2,d-3,0)$ and take the determinant.

For the two $3\times3$ blocks, use the assignments corresponding to $K$ and $\widetilde K$ in [Tran, Eq. (2.3)](https://arxiv.org/pdf/2611.01306). For $K$ take
$$
\begin{aligned}
(p_{00},p_{01},p_{11},p_{02},p_{12},p_{22})
 &= (d-1,d-2,d-3,d-4,d-5,d-6),\\
(q_{01},q_{02},q_{12})&=(0,1,2).
\end{aligned}
$$
For $\widetilde K$ interchange the indices $d-3$ and $d-4$ in $p_{11}$ and $p_{02}$. In both assignments each diagonal of $B$ is at most $2\lambda_{d-6}$ and its off-diagonal entry has magnitude $\lambda_2-\lambda_{d-5}$. The maximum absolute row sum therefore gives $\beta=2\lambda_{d-6}+\lambda_2-\lambda_{d-5}$.

For the larger blocks, in the first $k$ rows and columns set $p_{00}=d-1$, $p_{0j}=d-1-j$ and $q_{0j}=j-1$ for $1\le j<k$. Fill the remaining $p$ slots with $d-s_k,\ldots,d-k-1$ and the remaining $q$ slots with $k-1,\ldots,r_k-1$, in any order within each list. These use $s_k+r_k=k^2$ distinct indices. Each diagonal of $B$ is at most $2\lambda_{d-s_k}$, and each of the $k-2$ off-diagonals per row has magnitude at most $\lambda_{k-1}-\lambda_{d-k-1}$. The row sum bound and the block inequality give the claimed form. $\square$

## 3. Proof of Theorem 1

Fix $m=6$, $6\le n\le22$ and $d=6n\ge36$. At $\lambda^{\rm one}$, both sides of the defining inequality of $\mathcal P_{6,n}$ are $7/(d+2)$. Thus the spectrum is AS and hence APPT. Its purity is $[9+(d-1)]/(d+2)^2=(d+8)/(d+2)^2$.

**Direct check of absolute separability.** Every state with this spectrum has the form $(I+2|\psi\rangle\langle\psi|)/(d+2)$ for a unit vector $|\psi\rangle$. In Schmidt bases write $|\psi\rangle=\sum_{i=0}^5 c_i|ii\rangle$ with $c_i\ge0$ and $\sum_i c_i^2=1$. For independent uniform cube roots of unity $z_i$, form the unnormalized product vector
$$
|v_z\rangle=\left(\sum_{i=0}^5\sqrt{c_i}z_i|i\rangle\right)
\otimes\left(\sum_{j=0}^5\sqrt{c_j}\,\overline{z_j}|j\rangle\right).
$$
In entry $(ij,kl)$ of the outer product, the phase $z_i\overline z_j\overline z_k z_l$ has expectation $1$ if $i=j, k=l$ or $i=k, j=l$. Otherwise some exponent is $\pm1$ or $\pm2$ and the expectation is zero. Thus
$$
\mathbb E_z |v_z\rangle\langle v_z|
=|\psi\rangle\langle\psi|+\sum_{\substack{0\le i,j<6\\i\ne j}} c_i c_j |ij\rangle\langle ij| .
$$
Subtracting twice this finite average from $I+2|\psi\rangle\langle\psi|$ leaves a diagonal operator in the product basis with nonnegative entries, since $2c_i c_j\le c_i^2+c_j^2\le1$ for $i\ne j$. The sum of the diagonal remainder and twice the finite average is a sum of positive product operators. Normalizing gives a separable state for every $|\psi\rangle$.

It remains to show that every other ordered APPT spectrum has strictly smaller purity.

### Case 1. The second eigenvalue is close to the smallest

**Lemma C.** Let $d\ge23$ and $\lambda\in\mathcal O_d$. If $G_2\ge0$ and
$$
(d+2)\lambda_1\le (d+5)\lambda_{d-1},
$$
then $F(\lambda)\le(d+8)/(d+2)^2$, with equality exactly at $\lambda^{\rm one}$.

*Proof.* If $\lambda_{d-1}=0$, then $\lambda_1=0$. Ordering and $G_2\ge0$ force every entry to vanish, contradicting normalization. We may therefore set
$$
x_i=\lambda_i/\lambda_{d-1}-1,\quad
s_{\rm tail}=\sum_{i=1}^{d-2}x_i,\quad p_{\rm tail}=\sum_{i=1}^{d-2}x_i^2 .
$$
Write $s=x_0+s_{\rm tail}$ and $p=x_0^2+p_{\rm tail}$. The $x_i$ are nonincreasing, $x_{d-1}=0$, and $0\le x_i\le3/(d+2)$ for $i\ge1$. Also $x_0\le2+x_{d-3}+x_{d-2}$ by $G_2$. Since $\lambda_{d-1}=1/(d+s)$, the desired difference in purities is
$$
\frac{d+8}{(d+2)^2}-F(\lambda)=\frac{\Phi}{(d+2)^2(d+s)^2},
\qquad
\Phi=(d+8)(d+s)^2-(d+2)^2(d+2s+p).
$$
Put $z=x_0-2$. Expansion gives
$$
\Phi=(d+2)\left[\sum_{i=1}^{d-2}x_i\big(12-(d+2)x_i\big)
 -z\big(4d-4+(d+2)z\big)\right]+(d+8)(s_{\rm tail}+z)^2 .
$$
Since $12-(d+2)x_i\ge9$ for $i\ge1$, the sum over $i$ is at least $9s_{\rm tail}$.

If $-2\le z\le0$, the factor $4d-4+(d+2)z$ is at least $2d-8>0$. The bracket can vanish only if $z=s_{\rm tail}=0$, which gives precisely $\lambda^{\rm one}$.

If $z>0$, then $z\le x_{d-3}+x_{d-2}\le6/(d+2)$. The mean of $x_1,\ldots,x_{d-2}$ is at least the mean of its last two entries, so $s_{\rm tail}\ge(d-2)z/2$. The bracket is at least
$$
9s_{\rm tail}-(4d+2)z\ \ge\ \frac{d-22}{2}z>0 .
$$
This proves Lemma C. $\square$

The expansion is also checked in `verify_m6.py` by exact interpolation. The difference of the two expressions has degrees at most $3,2,2,1$ in $d,z,s_{\rm tail},p_{\rm tail}$ separately. Its values on the entire product of $4,3,3,2$ distinct inputs, respectively, determine it identically.

### Case 2. The exact certificates

It remains to treat $(d+2)\lambda_1\ge(d+5)\lambda_{d-1}$. In the files, `lam2_le` records the Case 1 cutoff for the second eigenvalue (index $1$). The verifier checks the cutoff and target against the formulas for $d=6n$. Use nonnegative gaps
$$
y_j=\lambda_j-\lambda_{j+1}\quad(0\le j<d-1),\qquad
y_{d-1}=\lambda_{d-1},\qquad \lambda_i=\sum_{j=i}^{d-1}y_j .
$$
Write $w_j=j+1$. Then $w^\top y=1$. The homogeneous quadratic whose strict positivity we need is
$$
D(y)=(d+8)(w^\top y)^2-(d+2)^2\sum_i\lambda_i^2 .
$$
For $u\le v$, the coefficient of $y_u y_v$ in $D$ is
$$
(2-\mathbf 1_{u=v})\big[(d+8)(u+1)(v+1)-(d+2)^2(u+1)\big],
$$
since $\lambda_i$ contains both gaps for exactly $u+1$ indices $i$.

**Coverage.** Each [certificate](./materials-v2.md) contains a binary tree. Its root domain is the full Case 2 half-space within the ordered simplex. A split with fields `idx`, `num`, `den` equal to $i,p,q$ has $0\le i<d-1$ and $q>0$. Its children add, respectively,
$$
p\lambda_{d-1}-q\lambda_i\ge0,\qquad q\lambda_i-p\lambda_{d-1}\ge0 .
$$
Both include equality and together cover the parent, **even when $\lambda_{d-1}=0$**. No ratios of eigenvalues are required. The verifier begins with lower endpoint $(d+5)/(d+2)$ for index $1$. A newly used index has lower endpoint $1$ by ordering. There is initially no upper endpoint. A split must lie strictly between the current rational endpoints, ignoring an absent upper endpoint. The left child replaces the upper endpoint and the right child replaces the lower. The verifier constructs these bounds recursively for both children.

For example, [the $n=8$ certificate](./certs/m6_n08.json.gz) starts with $50\lambda_1\ge53\lambda_{47}$. Its only split compares $100\lambda_1$ with $143\lambda_{47}$. The left leaf adds the upper bound. The right leaf keeps the stronger of the two lower bounds.

**Leaf identity.** Let $L_c(y)$ be the linear forms from Lemma A indexed by `v_list`, followed by the leaf's bound forms in increasing index order, lower before upper. An endpoint $p/q$ is reduced to lowest terms before its bound form is built. For any linear form $\sum_i b_i\lambda_i$ its coefficient of $y_j$ is $\sum_{i\le j} b_i$. Write $Q_r(y)$ for the six quadratic forms of Lemma B after the same substitution.

A leaf supplies a positive integer $S$ as `scale`, sparse triples $(c,k,a_{ck})$ in `az` and $(c,c',b_{cc'})$ in `aa`, and six multipliers $e_r$ in `q`. Missing triples contribute zero. The verifier requires nonnegative integer multipliers and computes the residual coefficients in
$$
\begin{aligned}
2S D(y)={}&\sum_{u\le v} r_{uv}y_u y_v
 +2\sum_{c,k} a_{ck} L_c(y)y_k\\
 &+2\sum_{c\le c'} b_{cc'} L_c(y)L_{c'}(y)
 +2\sum_{r=0}^{5}e_r Q_r(y).
\end{aligned}
$$
In particular, $r_{uv}$ is recomputed by subtracting the three weighted sums from $2SD$, using the full mixed-monomial coefficient when $u<v$.

**Conclusion.** Every leaf has $r_{uv}>0$ for all $u\le v$. All the weighted terms on the right are nonnegative for an APPT spectrum in the leaf. Since $w^\top y=1$, some $y_u>0$ and its diagonal term $r_{uu}y_u^2$ is strictly positive. Hence $D(y)>0$ throughout Case 2. Lemma C and attainment now give the maximum and uniqueness stated in Theorem 1. $\square$

### Certificate table

The 17 compressed files total **189,983 bytes**. Across **57 leaves**, both checks find all **284,796 coefficients** strictly positive. The smallest is **1,229,862,988,480** at $n=13$, with $S=10^{16}$ throughout. These are the residual coefficients of the scaled identity in Case 2.

`python3 verify_m6.py --table` rebuilds this table. The maximum cut count includes the bound forms on a leaf. Each leaf contributes $d(d+1)/2$ coefficients. The last column gives the compressed file length.

<!-- table-start -->

| $n$ | $d$ | Maximum purity | Leaves | Max cuts | Min residual | Coefficients | Bytes |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 36 | 11/361 | 1 | 22 | 54552074075264 | 666 | 1043 |
| 7 | 42 | 25/968 | 1 | 27 | 43229521428352 | 903 | 1261 |
| 8 | 48 | 14/625 | 2 | 29 | 224507207967872 | 2352 | 2312 |
| 9 | 54 | 31/1568 | 2 | 29 | 169032439075520 | 2970 | 2813 |
| 10 | 60 | 17/961 | 2 | 29 | 97788686963392 | 3660 | 2990 |
| 11 | 66 | 37/2312 | 2 | 32 | 27055186434688 | 4422 | 3508 |
| 12 | 72 | 20/1369 | 3 | 35 | 38180150094784 | 7884 | 6397 |
| 13 | 78 | 43/3200 | 3 | 34 | 1229862988480 | 9243 | 7300 |
| 14 | 84 | 23/1849 | 4 | 35 | 75817744347904 | 14280 | 10209 |
| 15 | 90 | 49/4232 | 4 | 35 | 45722043494336 | 16380 | 12126 |
| 16 | 96 | 26/2401 | 4 | 34 | 12760256318208 | 18624 | 13347 |
| 17 | 102 | 55/5408 | 4 | 31 | 7097518654464 | 21012 | 14469 |
| 18 | 108 | 29/3025 | 5 | 31 | 45543681533696 | 29430 | 19300 |
| 19 | 114 | 61/6728 | 5 | 31 | 40896538488192 | 32775 | 21036 |
| 20 | 120 | 32/3721 | 5 | 34 | 35277152625216 | 36300 | 24046 |
| 21 | 126 | 67/8192 | 5 | 36 | 27312679281408 | 40005 | 24164 |
| 22 | 132 | 35/4489 | 5 | 32 | 8104623960064 | 43890 | 23662 |

<!-- table-end -->

### Relation to the next dimension

At $n=22$, the one-spike purity $35/4489$ exceeds the central purity $3/385$ by $8/1728265$. At $n=23$, the central purity $2421/324818$ exceeds the one-spike purity $73/9800$ by $7043/1591608200$. These are comparisons of two spectra. The APPT upper bound at $n=23$ comes from the six-row result cited in Section 1.

## 4. Theorem 2. APPT purity above the inner-polytope maximum

### Comparison and prior work

Write $P_{\rm in}=\max_{\mathcal P_{m,n}} F$ and $N=(m^2-1)n$. We use the inner-polytope formula of Ahiable, Kothakonda and Winter, recalled in [Tran, introduction and Lemma 3.2](https://arxiv.org/pdf/2611.01492#page=3),
$$
P_{\rm in}=\max(P_{\rm one},P_{\rm cen}),\qquad
P_{\rm one}=\frac{d+8}{(d+2)^2},\qquad
P_{\rm cen}=\frac mN\left(1-\frac{\eta}{(N+1)^2}\right),
$$
where $\eta=0$ if $(m-1)n$ is even and $\eta=1$ otherwise. The central spectrum is proportional to $((m+1)^{[i_\star]},(m-1)^{[d-i_\star]})$ with $i_\star=\lceil(m-1)n/2\rceil$.

Ahiable, Kothakonda and Winter conjectured that the maximum APPT purity equals $P_{\rm in}$ (Conjecture 6.7, restated as [Tran, Conjecture 1.1](https://arxiv.org/pdf/2611.01492#page=3)). Thus an APPT spectrum of purity above $P_{\rm in}$ is a counterexample in that dimension.

We use [Tran, Proposition 4.3](https://arxiv.org/pdf/2611.01492#page=24). For $t>1$ and integer $r_m\le h\le d-s_m$, set
$$
C=\frac{m+2t-3}{2},\qquad B=C+1,\qquad A=3C-\frac{m-2}{t},
$$

$$
S=A+(h-1)B+(d-h)C,\qquad W=A^2+(h-1)B^2+(d-h)C^2 .
$$
Then $\lambda_{m,n,h,t}=(A,B^{[h-1]},C^{[d-h]})/S$ is a full-rank APPT boundary spectrum outside $\mathcal P_{m,n}$, with purity $F=W/S^2$. Throughout Section 4, $F$ refers to this spectrum.

**Check of the APPT hypothesis.** Here is a direct way to verify membership for all the parameters used below. We have $A-B=(t-1)(2+(m-2)/t)>0$ and $B-C=1$. Fix a test vector $|\psi_x\rangle$ with ordered Schmidt coefficients $x_0\ge\cdots\ge x_{m-1}\ge0$. By the partial-transpose eigenvalues in Section 2 and the trace rearrangement inequality, the minimum of $S\langle\psi_x|\rho^\Gamma|\psi_x\rangle$ over the orbit is
$$
C\sum_i x_i^2-\sum_{i<j}x_i x_j-(A-B)x_0x_1 .
$$
To see why the minimum uses opposite orders, write the trace in the two eigenbases. The squared overlaps form a doubly stochastic matrix, hence a convex combination of permutations. An oppositely ordered pairing minimizes the trace and is attainable by choosing a common eigenbasis. It assigns $C$ to all $s_m$ positive slots and $A,B,\ldots,B$ to the $r_m$ negative slots, with $A$ on $-x_0x_1$. The bounds on $h$ ensure these multiplicities, including when some products vanish.

Put $k=m-2$, $u=(x_0+x_1)/2$, $v=(x_0-x_1)/2$, and let $z$ be the mean of the last $k$ coefficients. Since $3C-A=k/t$ and $C-(k-1)/2=t$, the minimum equals
$$
\frac{k}{t}(u-tz)^2+(A+C)v^2+\left(C+\frac12\right)\sum_{i=2}^{m-1}(x_i-z)^2\ge0 .
$$
This verifies APPT for every test vector. The excess of the left side over the right side of the inner-polytope inequality, multiplied by $S$, is $A+(m-2)B-(m+1)C=(m-2)(t-1)/t>0$.

**Earlier counterexamples.** [Tran, Theorem B](https://arxiv.org/abs/2611.01492) gives $F>P_{\rm in}$ at $m\ge10$ and $n\in\{4m-2,4m\}$ with suitable parameters. [H. C. Jung, 2 December 2026](https://zenodo.org/records/24733683) reports counterexamples from the same Proposition 4.3 family for 1,694 pairs in
$$
J=\{(m,n)\in\mathbb Z^2:14\le m\le35,\quad 4m-2\le n\le\lfloor(m^2+2m)/4\rfloor\}.
$$
Jung's [public abstract](https://www.transoperability.com/research/110/) also reports the pair $(100,2625)$ and examples at $n=m^2/4+m/2$ for sufficiently large $m$. These examples lie above the upper endpoint of part (b). We claim no priority for a quadratic scale.

### Theorem 2(a). Squares

For $n=m\ge53$, both $t=(m+3)/2$ and $t=m/2$ give $F>P_{\rm in}$ at $h=r_m$. The first square dimension where **this family** can beat $P_{\rm in}$ is $53$.

*Proof.* Here $r_m=d-s_m$, so $h=r_m$ is forced. The central purity is $1/(m^2-1)$, and
$$
P_{\rm one}-P_{\rm cen}=\frac{3(m^2-4)}{(m^2-1)(m^2+2)^2}>0 .
$$
Put $u=t-1>0$. Clearing positive factors gives the cubic identity
$$
4t^2\big[(m^2+8)S^2-(m^2+2)^2 W\big]=(m-2)(m+1)R_m(u),
$$
where
$$
\begin{aligned}
R_m(u)&=a u^3+b u^2+c u+e,\\
a&=24(m^2+2),\qquad b=-m^4+27m^3+18m^2+48m+16,\\
c&=6m^2(m+1)(m+2),\qquad e=3m^2(m-1)(m+2).
\end{aligned}
$$
For $3\le m\le52$, $a,c,e>0$. If $b\ge0$ positivity is immediate. If $b<0$, then
$$
0<\frac{-b}{m^3}\le25-\frac{18}{52},\qquad
\frac{4ac}{m^6}\ge576\left(1+\frac3{52}\right)>
\left(25-\frac{18}{52}\right)^2 .
$$
Thus $au^2+bu+c>0$, and $R_m(u)=e+u(au^2+bu+c)>0$ for every $u>0$. This excludes all the smaller squares, without a numerical root test.

For $m=53+v$, the coefficients of $-4R_m(t-1)$ in descending powers of $v$ are

| $t$ | Coefficients, highest degree first |
|---|---|
| $(m+3)/2$ | 1, 269, 28983, 1565483, 42554016, 474484680, 318285312 |
| $m/2$ | 1, 263, 27702, 1462478, 38834205, 422076267, 253046508 |

All are positive, so $R_m(t-1)<0$ for $v\ge0$ and $F>P_{\rm one}=P_{\rm in}$. $\square$

### Theorem 2(b). The quadratic band

For every integer $m\ge16$ and $4m\le n\le\lfloor m^2/4\rfloor$, the single choice $t=2$, $h=\lfloor mn/2\rfloor$ gives
$$
F>\frac{m}{(m^2-1)n}\ \ge\ P_{\rm cen}=P_{\rm in}.
$$

**Overlap.** For $16\le m\le35$, both endpoints of the band lie inside Jung's interval. The number of shared pairs is
$$
\sum_{m=16}^{35}\big(\lfloor m^2/4\rfloor-4m+1\big)=1395 .
$$
Thus every band pair with $m\le35$ was already reported. The argument below gives a uniform proof on this overlap. Relative to Jung's 1,694-pair window and Tran's two families, the **additional dimension pairs** are exactly
$$
m\ge36,\qquad 4m+1\le n\le\lfloor m^2/4\rfloor .
$$
Tran already covers the lower edge $n=4m$ for every $m$ in the band. We compare the dimension pairs regardless of the choices of $h,t$.

*Proof.* First,
$$
\frac mN-P_{\rm one}
=\frac{q_m(n)}{N(d+2)^2},\qquad q_m(n)=mn^2-4(m^2-2)n+4m.
$$
For $n\ge4m$, $q_m(n)\ge q_m(4m)=36m$ since $q_m'(4m)=4m^2+8>0$ and $q_m$ is convex. As $N+1>d+2$, this difference exceeds $m/[N(N+1)^2]$, the largest possible correction from $m/N$ to $P_{\rm cen}$. Thus $P_{\rm cen}>P_{\rm one}$ for either parity.

Now $h=d/2-\epsilon$, where $\epsilon\in\{0,1/2\}$. Since $d\ge4m^2$, $h\ge2m^2-1/2>r_m$ and $d-h\ge2m^2>s_m$. Substituting $t=2$ gives $C=(m+1)/2$, $B=(m+3)/2$, $A=m+5/2$ and $2S=(m+2)(mn+1)-2\epsilon$. Direct expansion yields
$$
F-\frac{m}{N}=\frac{Q_{m,\epsilon}(n)}{N(2S)^2},
$$

$$
\begin{aligned}
Q_{m,\epsilon}(n)={}&-m(4m+5)n^2\\
&+(m+2)(m^3+4m^2-3m-8+4\epsilon)n\\
&-m(m+2-2\epsilon)^2 .
\end{aligned}
$$
It suffices to check $\epsilon=0$ because
$$
Q_{m,\epsilon}(n)-Q_{m,0}(n)=
4\epsilon\big[(m+2)n+m(m+2-\epsilon)\big]\ge0.
$$
The quadratic is concave in $n$. For $m=16+v$, the two endpoint evaluations have the following coefficients.

| Endpoint $n$ | Coefficients of $16 Q_{m,0}(n)$ in descending powers of $v$ |
|---|---|
| $4m$ | 64, 4480, 121904, 1590592, 9704384, 20904960 |
| $m^2/4$ | 19, 1540, 49848, 805376, 6494144, 20904960 |

Both are positive for $v\ge0$. Concavity gives positivity on the entire interval, including the coincident endpoints when $m=16$. This proves the claimed strict inequality. $\square$

### Theorem 2(c). Exact examples and scaling

Selected rational differences are given below. The row $(36,145)$ is the first pair in the additional range of part (b).

| $(m,n)$ | $h$ | $t$ | $F-P_{\rm in}$ |
|---|---:|---:|---:|
| $(10,39)$ | 155 | $7/2$ | $583189/1578409332640$ |
| $(11,40)$ | 144 | $13/2$ | $834238/47200019031529$ |
| $(36,145)$ | 2610 | $2$ | $224509827455/9638118342953865216$ |
| $(53,53)$ | 1378 | $28$ | $225452096/576349064300325627$ |
| $(80,1600)$ | 64000 | $2$ | $1368071/391646306281823820$ |
| $(100,2400)$ | 120000 | $2$ | $5898767/3994769775940073064$ |
| $(100,2500)$ | 125000 | $2$ | $370229/501689950995526975$ |

Fix rational $\alpha>1$ and take $m\to\infty$ along integers for which $n=\alpha m$ is integral and $d$ is even. Put $h=d/2$ and $t=\gamma m$ with fixed $\gamma>0$. These parameters satisfy Proposition 4.3 for all sufficiently large such $m$, since $n\ge m+1$ eventually. The restriction on $\alpha$ matters. At $n=m$ the only admissible $h$ is $r_m<d/2$.

Set $Z=A-C$. Subtracting $C$ from all unnormalized entries leaves $dW-S^2$ invariant and gives
$$
dW-S^2=d(Z^2+h-1)-(Z+h-1)^2 .
$$
Since $Z/m\to1+2\gamma$ and $S/m^3\to\alpha(1+2\gamma)/2$, this yields
$$
\lim_{m\to\infty} m^2(dF-1)
=\frac4\alpha+\frac{1}{(1+2\gamma)^2}
\ \longrightarrow\ 1+\frac4\alpha \quad(\gamma\downarrow0).
$$
For $t=2$ instead, the coefficient of $m^6$ in $Q_{m,\epsilon}(c m^2)$ is $c(1-4c)$. The endpoint $c=1/4$ is covered by the full polynomial argument in part (b).

The original submission credited `@triage-bell` for independently identifying the square examples and the scaling regimes.

## 5. What remains open

Theorem 1 gives an APPT upper bound and an AS spectrum that attains it for the six-row pairs left open in PC-011173. The cited six-row blueprint reports the central spectrum for $n\ge23$ and notes pending official checks. [Tran, Theorem A and Corollary 5.2](https://arxiv.org/abs/2611.01492) already cover $m=6$, $n\ge68$.

For $m\ge7$ and $m\le n<(m+1)^2$ in the remaining range of PC-011173, this work does not determine whether the two maxima agree or whether a strict gap occurs for some pair. Our analysis of Theorem 2 does not test the witnesses for absolute separability. Even a non-AS witness above $P_{\rm in}$ would require a separate comparison with the full AS maximum to establish a gap.

## 6. Reproduction

Run these commands in the folder containing this file, with Python assertions enabled.

```bash
python3 verify_m6.py
python3 verify_m6.py --table
python3 audit_m6.py
python3 verify_prop43_regime.py
```

The first three commands use only the Python standard library. As a cross-check, [audit_m6.py](./audit_m6.py) builds the residual in eigenvalue coordinates. A rectangular prefix sum then gives its matrix in gap coordinates. The audit verifies positivity and compares its statistics with the table in Section 3.

The fourth command uses SymPy and exact fractions. It checks the APPT sum of squares, the polynomial identities, the square sign conditions for $m=3,\ldots,52$, the shifted coefficients, both band parities, the finite intersection with Jung's range, each of the 1,395 shared pairs at the parameters of part (b), and the examples and limits in part (c).

The [certificate generator](./generate_m6_certs.py) is optional. It searches for multipliers by linear programming in $z_j=(j+1)y_j$, rounding and checking them with integer arithmetic. Its floating-point choices are outside the proof. To regenerate in a separate directory and check that set, use

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 generate_m6_certs.py --output-dir regenerated
python3 verify_m6.py regenerated
```

The tested versions were Python 3.10.19, SymPy 1.14.0, NumPy 2.2.6 and SciPy 1.15.3 with its bundled HiGHS solver. Only the optional search uses NumPy and SciPy. Solver versions can change the multipliers and tree, so the table refers to the [distributed certificates](./materials-v2.md).

## References

- A. T. Tran, [*Purity maxima, absolute separability, and spectral volumes of absolutely PPT states*](https://arxiv.org/abs/2611.01492), arXiv:2611.01492v1. See Theorems A–C, Section 2.2, Lemma 3.2, Proposition 4.3 and Corollary 5.2.
- H. C. Jung, [*Three-eigenvalue counterexamples to the purity formula for absolutely PPT states*](https://zenodo.org/records/24733683), 2 December 2026, [DOI metadata and abstract](https://api.datacite.org/dois/10.5281/zenodo.24733683). The comparison in Theorem 2(b) uses the dimension ranges in the public abstract.
- R. Hildebrand, [*Positive partial transpose from spectra*](https://arxiv.org/abs/quant-ph/0502170), Phys. Rev. A **76**, 052325 (2007).
- J. Ahiable, N. B. T. Kothakonda and A. Winter, [*The geometry of absolute separability and other convex matrix properties from spectrum*](https://arxiv.org/abs/2608.03390v2), Theorems 4.1 and 6.3 and Conjecture 6.7, as presented by Tran.
- A. T. Tran, [*Maximum purity of absolutely separable and absolutely PPT states in qutrit–qudit systems*](https://arxiv.org/abs/2611.01306), Eq. (2.3).
- trureturing, [*SixRowMaximumPurity*](https://the-omega-institute.github.io/trureturing-mdbook/Blueprint/D5/S3/Quantum/Entanglement/AbsolutePPT/SixRowMaximumPurity.html), Theorems 1.8 and 1.15, 12 November 2026.
