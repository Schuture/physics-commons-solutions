# PC-014081: Unbinding of Higher Rényi Domain Walls at the Haar Circuit Butterfly Speed

## Summary

This is a **partial result** on the conjecture of Zhou & Nahum (arXiv:1804.09737) that the annealed and quenched higher-Rényi line tensions of the Haar brickwork circuit equal the $n=2$ tension for all $v\ge v_B=\frac{q^2-1}{q^2+1}$ and all $n\ge3$. We use their exact finite-$q$ triangular-lattice model (Sec. III.1 and App. G, Eq. 159).

**For the annealed model, $n=3$ is exactly critical at $v_B$ for all $q$, with unbinding above $v_B$ certified against real bound states at $q=2,3,4,5,10$. For $n=4$ the conjectured equality above $v_B$ fails, shown by converged numerics at small $q$ and a large-$q$ expansion. The quenched statement remains open.**

1. **Annealed $n=3$ (Theorem 1).**
   - *Proved for every integer $q\ge2$:* the secular function of the two-wall problem vanishes at $v_B$, $F_3(1,q)=0$. The proof uses a quasi-stochastic gauge identity, a block decomposition of the $S_3$ transfer operator, and a contraction estimate on the remaining block. A truncation that drops the negative weight $w_2=J(I,(123);(132))$ would give a different, larger unbinding speed.
   - *Certified for $q=2,3,4,5,10$:* $F_3'(1,q)<0$ and $F_3(1,z)<0$ for all real $z>q$, so there is no real bound state above $v_B$. For large $q$ we give an asymptotic estimate with the same sign.
   - *Numerical only:* positivity of $F_3(1,z)$ on the whole range below $v_B$. Complex roots are not excluded.

2. **Annealed $n=4$ (Sections 3 and 4).**
   - *Commuting pair $(12)(34)$:* its secular function also vanishes at $v_B$ but is positive on both sides, so this pair of walls is bound above $v_B$. The evidence is a truncated expansion in $1/q$ and resolvent numerics at $q=2,3,4,10$; it is not a proof for every $q$. That this bound pair contributes to $Z_{4,1}$ with nonzero amplitude for $v$ between $v_B$ and $v_*$ is also not proved.
   - *Pinned partition function $Z_{4,1}(x_t;t)$:* at $q=3$ it becomes negative at velocities between $v_B$ and 1 and its modulus grows faster than $Z_2^3$; at $q=2$ it is negative at $v_B$ and has growing modulus near $v=1$. The limit defining the annealed tension is therefore not real there, and the modulus grows faster than the free-wall value.

3. **Quenched limit $k\to0$.** Not addressed, for $n=3$ as well as for $n\ge4$. The two-replica result does not decide it.

**Reproduction commands (symbolic identities, rational certificates, $q=2$ interval bounds, exact contractions, and MPO-MPS tables):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_pc014081.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_pc014081_q2_ext.py
```
Both self-contained scripts run deterministically on 1 CPU thread (`verify_pc014081.py` in ~4.1 min outputting [`results_data.json`](./results_data.json); `verify_pc014081_q2_ext.py` in ~63 s outputting [`q2_full_proof_results.json`](./q2_full_proof_results.json)).

---

## 1. Exact Setup, Weingarten Weights, and Universal Identities

### 1.1 Lattice Model and Exact Triangle Weights

On the $t$-layer triangular lattice obtained by exact Haar averaging of a 1D brickwork $U(q^2)$ circuit over $N = nk$ replicas (Zhou & Nahum, *Phys. Rev. B* **99**, 174205 (2019), arXiv:1804.09737, Sec. III.1 and App. G Eq. 159), each down-pointing triangle $(\sigma_b, \sigma_c; \sigma_a)$ carries weight
$$J(\sigma_b, \sigma_c; \sigma_a) = \sum_{\tau \in S_N} \mathrm{Wg}(q^2, \tau^{-1} \sigma_a)\, q^{2N - |\sigma_b^{-1}\tau| - |\tau^{-1}\sigma_c|},$$
where $|\pi| = N - \#\mathrm{cycles}(\pi)$ is the Cayley transposition distance $d(I, \pi)$ and $\mathrm{Wg}(D, \cdot)$ is the $U(D)$ Weingarten function satisfying $\sum_{\sigma \in S_N} D^{N - |\pi^{-1}\sigma|} \mathrm{Wg}(D, \sigma^{-1}\tau) = \delta_{\pi,\tau}$ whenever $D = q^2 \ge N$ (and the canonical Collins–Matsumoto Moore–Penrose pseudoinverse when $q^2 < N$). For $N \le 4$ and all finite integers $q \ge 2$, $q^2 \ge 4 \ge N$, so the Gram matrix is strictly invertible with no pseudoinverse ambiguity.

Exact symbolic inversion of the class-sum Gram matrix (verified in `section1` of [`verify_pc014081.py`](./verify_pc014081.py)) yields:

- **For $S_3$ ($n = 3, k = 1$):** Every pair $(\sigma_b, \sigma_c)$ depends only on $d(\sigma_b, \sigma_c) \in \{0, 1, 2\}$:
  - $d = 0$: $J(\sigma, \sigma; \sigma_a) = \delta_{\sigma_a, \sigma}$.
  - $d = 1$: $J(\sigma_b, \sigma_c; \sigma_a) = K (\delta_{\sigma_a, \sigma_b} + \delta_{\sigma_a, \sigma_c})$, with $K = \frac{q}{q^2 + 1}$.
  - $d = 2$ (e.g. $\sigma_b = I$, $\sigma_c = c_0 = (123)$):
    $$w_0 := J(I, c_0; I) = J(I, c_0; c_0) = \frac{q^4 - 2q^2 - 2}{(q^2 + 1)(q^4 - 4)},$$
    $$w_1 := J(I, c_0; \tau) = \frac{q^2(q^2 - 1)}{(q^2 + 1)(q^4 - 4)} \quad (\text{each of the 3 transpositions } \tau),$$
    $$w_2 := J(I, c_0; c_0^{-1}) = \frac{-2(q^2 - 1)}{(q^2 + 1)(q^4 - 4)} < 0.$$
  Note that $w_0 - K^2 = -\frac{q^4 + 2}{(q^2+1)^2(q^4 - 4)} < 0$ for all $q \ge 2$ (at $q = 2$: $K = 2/5$, $K^2 = 4/25 = 0.16$, $w_0 = 1/10$, $w_1 = 1/5$, $w_2 = -1/10$).

- **For $S_4$ ($N = 4$: both $\tau_{2,2} = (12)(34)$ and $\tau_{4,1} = (1234)$):**
  - For $\tau_{2,2} = (12)(34)$ (Cayley length $2$; 2 geodesic transpositions $(12), (34)$):
    $$w_{0,22} := J(I, (12)(34); I) = K^2 + \frac{2(q^4 + 11)}{(q^2-3)(q^2-2)(q^2+1)^2(q^2+2)(q^2+3)} > K^2 \quad \forall q \ge 2,$$
    $$w_{1,22} := J(I, (12)(34); (12)) = \frac{(q^2 - 1)(q^8 - 12q^4 + 12)}{q^2(q^2-3)(q^2-2)(q^2+1)(q^2+2)(q^2+3)} < K^2 \quad \forall q \ge 2,$$
    $$w_{\mathrm{hex}} := J(I, (12)(34); (13)(24)) = \frac{q^2 - 1}{(q^2 - 3)(q^2 + 1)(q^2 + 3)} > 0 \quad (\text{same for } (14)(23)),$$
    $$w_{\mathrm{neg}} := J(I, (12)(34); (13)) = -\frac{(q^2 - 1)(q^4 + 6)}{q^2(q^2-3)(q^2-2)(q^2+1)(q^2+2)(q^2+3)} < 0 \quad (\text{4 off-geodesic transpositions}).$$
  - For $\tau_{4,1} = (1234)$ (Cayley length $3$; 14 geodesic elements including 2 opposite transpositions $(13),(24)$, 4 adjacent transpositions $(12),(23),(34),(14)$, and 2 non-crossing double transpositions $(12)(34),(14)(23)$):
    $$J(I, (1234); I) = \frac{q^4 - 4q^2 - 1}{q(q^2 - 2)(q^2 + 1)(q^2 + 3)} \qquad \Big(\text{at } q = 2:\ -\frac{1}{140} < 0!\Big),$$
    $$J(I, (1234); (13)) = J(I, (1234); (12)(34)) = \frac{(q^2 - 1)(q^4 + 2q^2 + 2)}{q(q^2 - 2)(q^2 + 1)(q^2 + 2)(q^2 + 3)} > 0,$$
    $$J(I, (1234); (12)) = \frac{(q^2 - 1)(q^4 + q^2 - 1)}{q(q^2 - 2)(q^2 + 1)(q^2 + 2)(q^2 + 3)} > 0.$$

### 1.2 Universal Quasi-Stochastic Gauge Identity and Exact Subgroup Closure

**Lemma 1 (Universal Quasi-Stochastic Gauge Identity).** *For every integer $N \ge 2$, every finite integer $q \ge 2$ (with $q^2 \ge N$, or for all $N$ via Haar unitarity), and every pair $(\sigma_b, \sigma_c) \in S_N^2$, define the tilted triangle weight*
$$J_z(\sigma_b, \sigma_c; \sigma_a) := J(\sigma_b, \sigma_c; \sigma_a)\, z^{|\sigma_b| + |\sigma_c| - 2|\sigma_a|}.$$
*Then at $z = q$ (corresponding to slope $v = \frac{z^2-1}{z^2+1} = v_B$ and $K(q + q^{-1}) = 1$),*
$$\sum_{\sigma_a \in S_N} J_q(\sigma_b, \sigma_c; \sigma_a) = 1 \qquad \forall\, \sigma_b, \sigma_c \in S_N.$$
*Moreover, for any target boundary permutation $\tau \in S_N$, the tilted generating function telescopes exactly:*
$$G_\tau(z; t) := \sum_{\substack{x = -t \\ x \equiv t \pmod 2}}^{t} Z_\tau(x; t)\, z^{|\tau| x} = \bra{()} \mathcal{T}_\tau(z)^t \ket{()},$$
*where $\mathcal{T}_\tau(z)$ is the single-layer transfer operator built from $J_z$ on canonical finite strings $s = (s_1, \dots, s_m) \in S_N^*$ stripped of leading $I$'s and trailing $\tau$'s, and $\ket{()}$ is the empty string.*

*Proof.* Using the Weingarten orthogonality relation $\sum_{\sigma_a \in S_N} \mathrm{Wg}(q^2, \tau^{-1}\sigma_a) q^{2(N - |\sigma_a|)} = \delta_{\tau, I}$ (which follows directly from contracting $\mathbb{E}_U[U^{\otimes N} \otimes U^{*\otimes N}]$ with $\ket{I, I}$ and using $U \mathbb{I} U^\dagger = \mathbb{I}$):
$$\sum_{\sigma_a \in S_N} J(\sigma_b, \sigma_c; \sigma_a)\, q^{-2|\sigma_a|} = \sum_{\tau \in S_N} q^{-|\sigma_b^{-1}\tau| - |\tau^{-1}\sigma_c|} \underbrace{\sum_{\sigma_a \in S_N} \mathrm{Wg}(q^2, \tau^{-1}\sigma_a)\, q^{2N - 2|\sigma_a|}}_{\delta_{\tau, I}} = q^{-|\sigma_b| - |\sigma_c|}.$$
Multiplying by $q^{|\sigma_b| + |\sigma_c|}$ yields $\sum_{\sigma_a} J_q(\sigma_b, \sigma_c; \sigma_a) = 1$. For telescoping, each interior spin $\sigma$ at layer $r \in \{1, \dots, t-1\}$ enters one triangle as $\sigma_a$ (exponent $-2|\sigma|$) and two triangles at layer $r+1$ as $\sigma_b, \sigma_c$ (exponent $+|\sigma| + |\sigma|$), cancelling identically. The bottom boundary contributes $0$ (left of $0$) and $|\tau|$ per layer along the right lightcone (total $t |\tau|$), while the pinned top boundary $I^k \tau^{t-k}$ ($k = \frac{t+x}{2}$) contributes $-2(t-k)|\tau|$, leaving net exponent $[t - 2(t-k)]|\tau| = (2k-t)|\tau| = |\tau| x$. $\square$

**Lemma 2 (Exact Subgroup Closure).** *Let $m < N$ and $q^2 \ge N$. If $\sigma_b, \sigma_c \in S_m \subset S_N$ fix all replicas $r \in \{m+1, \dots, N\}$, then $J_{S_N}(\sigma_b, \sigma_c; \sigma_a) = J_{S_m}(\sigma_b|_{[m]}, \sigma_c|_{[m]}; \sigma_a|_{[m]})$ if $\sigma_a \in S_m$ and $0$ otherwise.*

*Proof.* Under $U \in U(q^2)$, each fixed-point replica $r > m$ contributes $(U \otimes U^*)\ket{\mathbb{I}}_r = \ket{\mathbb{I}}_r$ identically, so the Haar average factorizes onto the first $m$ replicas times $\bigotimes_{r=m+1}^N \ket{I}_r$. Because $q^2 \ge N$, the permutation operators on $(\mathbb{C}^{q^2})^{\otimes N}$ are linearly independent and the Weingarten expansion is unique, forcing all coefficients outside $S_m$ to vanish identically. (Verified numerically in `section1` for $S_4 \hookrightarrow S_5$ at $q = 3$ to error $\le 8.3\times 10^{-17}$. When $q^2 < N$, e.g. $q = 2, N = 5$, the Moore–Penrose pseudoinverse projects orthogonal to the vanishing 5-fold antisymmetrizer, producing an $O(1/N!)$ shift for even permutations like $(12)(34)$; however, for $N = 4$ we have $q^2 \ge 4$ for every finite $q \ge 2$, so Lemma 2 applies unconditionally to $S_3 \hookrightarrow S_4$ for all $q \ge 2$ and to $S_4 \hookrightarrow S_n$ for all $q^2 \ge n$.) $\square$

For comparison, the single-wall ($n = 2$) partition function is $Z_2(x; t) = K^t \binom{t}{(t+x)/2}$ with generating function $\sum_x Z_2(x; t) z^x = [K(z + z^{-1})]^t$, saddle-point velocity $v(z) = \frac{z^2 - 1}{z^2 + 1}$, and $\lambda_{\mathrm{free}}(z) := [K(z + z^{-1})]^{|\tau|}$. At $z = q$, $v(q) = v_B$ and $\lambda_{\mathrm{free}}(q) = 1$.

---

## 2. Theorem 1: Annealed $n = 3$ Is Critical at $v_B$ for All Integer $q \ge 2$

### 2.1 Failure of the Naive Two-Wall Truncation

If one omits the single negative triangle weight $w_2 = J(I, c_0; c_0^{-1}) < 0$ (restricting spins to the geodesic $\{I, (12), (23), (13), (123)\}$), the active states reduce to $\ket{()}$ and the $\mathbb{Z}_3$-symmetric two-wall states $\ket{r} = \frac{1}{\sqrt{3}}\sum_{\tau} \ket{\tau^r}$ ($r \ge 1$). In this sector, $\mathcal{T}^{(2\text{w})}(z)$ acts as a half-line hopping matrix with bulk continuum $\lambda(\mu, z) = K^2(z^2 + z^{-2} + \mu + \mu^{-1})$ ($|\mu| = 1$, upper edge $\lambda_{\mathrm{cont}}(z) = K^2(z+z^{-1})^2$) and exact bound-state condition ($\mu \in (0, 1)$):
$$(K^2 - w_0)(z^2 + z^{-2}) + K^2(\mu + \mu^{-1}) - 3 w_1 \mu = 0.$$
Setting $\mu = 1$ gives the exact naive unbinding threshold $S_c^{(2\text{w})} := z_c^2 + z_c^{-2}$ and velocity $v_c^{(2\text{w})}$:
$$S_c^{(2\text{w})} = \frac{3 w_1 - 2 K^2}{K^2 - w_0} = \frac{q^2(q^4 + 5)}{q^4 + 2} > q^2 + q^{-2} = S(v_B), \qquad v_c^{(2\text{w})} = \sqrt{\frac{(q^2 - 1)(q^4 - q^2 + 4)}{(q^2 + 1)(q^4 + q^2 + 4)}} > v_B.$$
Since $(v_c^{(2\text{w})})^2 - v_B^2 > 0$ for all $q \ge 2$ (verified symbolically via positivity in $t = q - 2 \ge 0$; e.g. $q = 2: v_c^{(2\text{w})} = \sqrt{2/5} = 0.632456 > 0.6$, $q = 3: 0.804244 > 0.8$), the naive two-wall truncation **strictly overestimates** the unbinding speed and violates $\tilde{\mathcal{E}}_3(v_B) \ge v_B$. The negative weight $w_2 < 0$ and the full $S_3$ state space are needed.

### 2.2 Exact Infinite-Dimensional Block Decomposition and Secular Equation

Decompose the space of all canonical strings $s = (s_1, \dots, s_m) \in S_3^*$ (no leading $I$, no trailing $c_0$) by total Cayley wall length $L_{\mathrm{wall}}(s) = \sum_{j=0}^m d(s_j, s_{j+1})$ (with $s_0 = I, s_{m+1} = c_0$):
- $\mathcal{H}_0 = \operatorname{span}\{\ket{()}\}$ ($L_{\mathrm{wall}} = 2, m = 0$);
- $\mathcal{H}_{2\text{w}} = \operatorname{span}\{\ket{\tau^r} : r \ge 1,\ \tau \in \{(12),(23),(13)\}\}$ ($L_{\mathrm{wall}} = 2, m = r \ge 1$);
- $\mathcal{B} = \{s \in S_3^* : L_{\mathrm{wall}}(s) \ge 4\}$.

**Exact Structural Zero:** Because $J(b, c; a) = 0$ whenever $d(b, c) \le 1$ and $a \notin \{b, c\}$, every triangle acting on a state $\ket{\tau^r} \in \mathcal{H}_{2\text{w}}$ outputs only elements of $\{I, \tau, c_0\}$ in monotone order $I \to \tau \to c_0$, never leaving $\mathcal{H}_0 \oplus \mathcal{H}_{2\text{w}}$. Therefore
$$T_{\mathcal{B}, 2\text{w}}(z) = \mathbf{0} \qquad \text{identically for all } z.$$
Furthermore, from $\ket{()}$ the sole transition into $\mathcal{B}$ is $\ket{()} \to \ket{c_0^{-1}}$ with weight $w_2 z^{-2}$. Working in the $\mathbb{Z}_3$-orbit-summed basis (where $Y_r = \sum_\tau \psi_{\tau^r}$), the half-line Green's function $[(\lambda I - T_{2\text{w},2\text{w}})^{-1}]_{1,r} = \mu^r / K^2$ for $\lambda(\mu, z) = K^2(z^2 + z^{-2} + \mu + \mu^{-1})$ ($|\mu| < 1$) yields by exact Schur complement that every eigenvalue $\lambda(\mu, z) \notin \sigma(T_{\mathcal{B},\mathcal{B}}(z))$ with $|\mu| < 1$ is a root of $F_3(\mu, z) = 0$, where
$$F_3(\mu, z) := w_0(z^2 + z^{-2}) + 3 w_1 \mu + \Sigma_3(\mu, z) - \lambda(\mu, z),$$
$$\Sigma_3(\mu, z) := w_2 z^{-2} \bra{b(\mu, z)} \bigl(\lambda(\mu, z) I - T_{\mathcal{B},\mathcal{B}}(z)\bigr)^{-1} \ket{c_0^{-1}},$$
and $\bra{b(\mu, z)} := T_{0,\mathcal{B}}(z) + \sum_{r=1}^\infty \mu^r T_{2\text{w},\mathcal{B}}^{(r)}(z)$ is the exit functional from $\mathcal{B}$ into $\mathcal{H}_0 \oplus \mathcal{H}_{2\text{w}}$.

### 2.3 Rigorous Infinite-Dimensional Lyapunov Contraction on $\mathcal{B}$ (All $q \ge 2$)

Every canonical string $s \in \mathcal{B}$ admits a unique decomposition $s = u_1 \cdots u_k \tau^D$ with $k \ge 1$, $u_1 \neq I$, $D \ge 0$, where $\tau^D$ is the maximal trailing constant-transposition block ($u_k \in \{I, c_0^{-1}\}$ if $D = 0$; $u_k \neq \tau$ if $D \ge 1$). Because all interior bonds $(\tau, \tau)$ output $\tau$ deterministically and the right boundary $(\tau, c_0)$ outputs only $\{\tau, c_0\}$, **the trailing $\tau^D$ block can never generate a core spin to its right**.

**Lemma 3 (Infinite-Dimensional Contraction of $T_{\mathcal{B},\mathcal{B}}$).** *For every finite integer $q \ge 2$, there exists an explicit positive weight $V_z : \mathcal{B} \to [1, \infty)$ such that in the weighted $\ell_1$ space $\ell_1(\mathcal{B}, V_z)$ (for which $\bra{\mathbf{1}_{\mathcal{B}}} \in \ell_1(\mathcal{B}, V_z)^*$ with norm $\le 1$):*
1. *(All $q \ge 3$, all $z \ge q$):* Defining $V_z(u_1 \cdots u_k \tau^D) := \prod_{j=1}^k w_z(u_j)$ with
   $$w_z(I) = 1, \qquad w_z(\tau) = \frac{z^2}{q}, \qquad w_z(c_0) = w_z(c_0^{-1}) = \frac{z^4}{q},$$
   we have $\|T_{\mathcal{B},\mathcal{B}}(z)\|_{\ell_1(V_z)} \le \rho(q)\,\lambda_{\mathrm{cont}}(z) < \lambda_{\mathrm{cont}}(z)$ for **all $z \in [q, \infty)$** and **all integers $q \ge 3$**, with $\rho(3) \le 0.8568$, $\rho(4) \le 0.6050$, $\rho(5) \le 0.5237$, $\rho(10) \le 0.3451$.
2. *($q = 2$, ALL real $z \in [2, \infty)$ AND the closed complex disk $D\!\left(\frac{101}{50}, \frac{1}{10}\right)$):*
   - At $z = 2$, the symmetric bond-product weight $V(u_1 \cdots u_k \tau^D) := \left[\prod_{j=0}^{k-1} M(u_j, u_{j+1})\right] M(u_k, R)$ ($u_0 = I$; $R = c_0$ if $D = 0$, $R = \tau$ if $D \ge 1$) with the 10-parameter quarter-integer matrix $M \ge 1$ ($M_{II}=1$, $M_{tt}=2$, $M_{cc}=\frac{21}{2}$, $M_{CC}=\frac{25}{4}$, $M_{It}=\frac{3}{2}$, $M_{Ic}=3$, $M_{IC}=\frac{15}{4}$, $M_{tc}=4$, $M_{tC}=\frac{9}{2}$, $M_{cC}=13$, $M_{t_1t_2}=\frac{19}{4}$) gives $\|T_{\mathcal{B},\mathcal{B}}(2)\|_{\ell_1(V)} \le \frac{863}{875} = 0.986286 < 1$.
   - More generally, for ANY complex $z \in \mathbb{C}\setminus\{0\}$ with $\alpha = |z|/2$ and **asymmetric** bond weight $M(b, c) \neq M(c, b)$ (17 $\mathbb{Z}_3$-orbit entries, $M \ge 1$, $M_{II} = 1$), defining
     $$V_\alpha(u_1 \cdots u_k \tau^D) := \left[\prod_{j=0}^{k-1} M(u_j, u_{j+1})\right] M(u_k, R)\cdot \alpha^{2\sum_{j=1}^k d(I, u_j)},$$
     two explicit exact `fractions.Fraction` asymmetric certificates (`M_ray`, `M_disk` in [`verify_pc014081_q2_ext.py`](./verify_pc014081_q2_ext.py)) certify uniformly:
     $$\|T_{\mathcal{B},\mathcal{B}}(z)\|_{\ell_1(V_\alpha)} \le \frac{2208851}{2225000}\,\lambda_{\mathrm{cont}}(z) \approx 0.992742\,\lambda_{\mathrm{cont}}(z) \quad \forall\,\text{real } z \in [2, \infty),$$
     $$\|T_{\mathcal{B},\mathcal{B}}(z)\|_{\ell_1(V_\alpha)} \le \frac{2976}{3125}\,|\lambda_{\mathrm{cont}}(z)| = 0.952320\,|\lambda_{\mathrm{cont}}(z)| \quad \forall\, z \in D\!\left(\frac{101}{50}, \frac{1}{10}\right).$$

*Proof.*
- **Case $q \ge 3$, $z \ge q$:** For any core string $u_1 \cdots u_k$ ($u_0 = I$), splitting $V_z(s) = \prod_{j=0}^k \sqrt{w_z(u_j) w_z(u_{j+1})}$ (with $w_z(u_{k+1}) = 1$) bounds the column sum ratio $\frac{1}{\lambda_{\mathrm{cont}}(z) V_z(s)}\sum_{s'} |T_{s',s}(z)| V_z(s')$ by the product $F(I, u_1) \bigl[\prod_{j=1}^{k-1} F(u_j, u_{j+1})\bigr] F_R(u_k, R; z)$ of local bond factors, where $F(b, c) := \sum_a |J_z(b, c; a)| w_z(a) / \sqrt{w_z(b) w_z(c)}$. Crucially, since $w_z(\sigma) = w_q(\sigma)(z/q)^{2|\sigma|}$, **all powers of $z$ cancel identically in every interior and left-boundary bond factor**:
  $$|J_z(b,c;a)| \frac{w_z(a)}{\sqrt{w_z(b)w_z(c)}} = |J_q(b,c;a)| \frac{w_q(a)}{\sqrt{w_q(b)w_q(c)}}.$$
  For $w_q = (1, q, q^3, q^3)$, the 5 distinct non-trivial interior bond factors are $F_{It} = \frac{\sqrt{q}(q+1)}{q^2+1}$, $F_{tc} = F_{tC} = \frac{2q}{q^2+1}$, $F_{Ic} = F_{IC}$, $F_{cC}$, and $F_{t_1 t_2}$, while $F(b,b) = 1$. At the right boundary, for $D \ge 1$ the trailing bond $(\tau, c_0)$ consumes $\sqrt{\lambda_{\mathrm{cont}}(z)} = K(z+z^{-1})$ (and for $D=1$ the stripped output weight satisfies $w_{\mathrm{outR0}}(a) \le w_{\mathrm{outR1}}(a)$ for every $a \in S_3$ whenever $z^2 \ge q$), leaving the right-boundary factors $R_{0,Ic}(z), R_{0,Cc}(z)$ (for $D=0$) and $R_{1,ct}(z), R_{1,tt}(z), R_{1,It}(z)=1$ (for $D\ge 1$). Substituting $q = 3 + t$ ($t \ge 0$) and $z^2 = (3 + t)^2 + u$ ($u \ge 0$), SymPy verifies in `section2b` of [`verify_pc014081.py`](./verify_pc014081.py) that: (i) all 10 univariate rational numerators of $1 - F_{\mathrm{int}}^2$, $1 - F_{cC}$, $1 - F_{tt}$, $F_{It}^2 - F_{Ic}^2$ (proving $F_L = F_{It}$ identically for all $q \ge 3$), and $1 - (F_{It} R(q))^2$ have **strictly positive integer coefficients in $t \ge 0$**; and (ii) all 4 **bivariate** rational numerators of $1 - (F_{It} R(z))^2$ have **strictly positive integer coefficients in $(t \ge 0, u \ge 0)$** (with no endpoint-monotonicity assumption). Since every $s \in \mathcal{B}$ has a non-trivial left bond $(I, u_1)$ with $F(I, u_1) \le F_{It}$ and all interior bonds are $\le 1$, $\|T_{\mathcal{B},\mathcal{B}}(z)\|_{\ell_1(V_z)}/\lambda_{\mathrm{cont}}(z) \le F_{It} \max R(z) < 1$ uniformly for all $q \ge 3$ and all $z \ge q$.
- **Case $q = 2$ (ALL real $z \in [2, \infty)$ AND complex disk $D(101/50, 1/10)$):** Because $M(x, y) \ge 1$ and $M(I, I) = 1$ (without requiring $M(x, y) = M(y, x)$), left stripping of $I$ is exact, and for $\alpha = |z|/2 > 0$ the core weight scaling $\alpha^{2\sum d(u_j)}$ cancels $|z|^{d(b)+d(c)-2d(a)}$ **identically on every interior and left-boundary triangle** so $B(b, c)_{a',a} := M(a', a)|J_2(b, c; a)| / M(b, c)$ is **independent of $z$**. On the right boundary, stripping $m_c \ge 1$ spins $c_0$ or merging $m_\tau \ge 1$ spins $\tau$ yields exact factors $\alpha^{-4} = u^2$ and $\alpha^{-2} = u$ (with $u := (2/|z|)^2$) whenever $M(\tau,\tau)\alpha^2 \ge 1$, $M(\tau, c_0)\alpha^2 \ge 1$, and $M(c_0, c_0)\alpha^4 \ge 1$ (automatic for $z \ge 2$ since $\alpha \ge 1$, and explicitly checked in exact `Fraction` on $D(101/50, 1/10)$ where $u \le u_{\max} = 625/576$).
  - At $z = 2$, the symmetric certificate (`section2c` of [`verify_pc014081.py`](./verify_pc014081.py)) passes 408 exact `Fraction` checks with $\rho_L = 863/875 < 1$.
  - On ALL real $z \in [2, \infty)$ ($u \in [0, 1]$), `Part I` of [`verify_pc014081_q2_ext.py`](./verify_pc014081_q2_ext.py) checks all 216 interior inequalities, exact linear endpoints ($u = 0, 1$) for $D \ge 2$, and exact Bernstein / de Casteljau non-positivity on $u \in [0, 1]$ for the $D = 0$ quadratics and $D = 1$ cubics (**408 exact `Fraction` checks**, zero grid), giving $\rho_{\mathrm{ray}} = 2208851/2225000 < 1$.
  - On the ENTIRE closed disk $D(101/50, 1/10)$ ($|z| \in [1.92, 2.12]$), `Part II` verifies in exact `Fraction` via a single quadratic Bernstein check in $c = \cos\theta \in [-1, 1]$ (and the Minimum Modulus Principle, since $R_{\min} = 1.92 > 1$ excludes $z = 0, \pm i$) that $|1 + z^{-2}|^2 \ge \frac{1493}{1000}$ everywhere on the disk, plus the stripping bounds and all 408 Bellman inequalities (**409 exact `Fraction` checks**), giving $\rho_{\mathrm{disk}} = 2976/3125 < 1$. Both asymmetric bounds are cross-checked (`Part III`) by brute-force enumeration over all $\mathcal{B}$-strings of length $1..4$ at $z \in \{2, 5, 20, 1.92, 2.02+0.10i, 2.12\}$. $\square$

### 2.4 Telescoping at $v_B$ and Crossing Slope

**Theorem 1 (Annealed $n = 3$ at $v_B$).**
1. *(Exact criticality at $v_B$):* for every finite integer $q\ge2$, $F_3(1, q) = 0$.
2. *(Strict crossing and absence of real bound states for ALL $z > q$, certified at $q \in \{2, 3, 4, 5, 10\}$, with an asymptotic estimate for large $q$):* For $q \in \{2, 3, 4, 5, 10\}$, $F_3'(1, q) < 0$ and $F_3(1, z) < 0$ for **all $z > q$**, while $F_3(1, z) > 0$ immediately below $z = q$ (so a real bound state $\mu^*(z) \in (0, 1)$ with $\lambda_{\mathrm{bound}}(z) > \lambda_{\mathrm{cont}}(z)$ emerges strictly at $z = q^-$).

*Proof.*
1. By Lemma 1, every column of $\mathcal{T}_{c_0}(q)$ sums to $1$, so on $\mathcal{B}$ we have $\bra{b(1, q)} + \bra{\mathbf{1}_{\mathcal{B}}} T_{\mathcal{B},\mathcal{B}}(q) = \bra{\mathbf{1}_{\mathcal{B}}}$, i.e., $\bra{b(1, q)} = \bra{\mathbf{1}_{\mathcal{B}}}(I - T_{\mathcal{B},\mathcal{B}}(q))$. By Lemma 3, $\|T_{\mathcal{B},\mathcal{B}}(q)\|_{\ell_1(V_q)} < 1$ and $\bra{\mathbf{1}_{\mathcal{B}}} \in \ell_1(V_q)^*$, so $(I - T_{\mathcal{B},\mathcal{B}}(q))^{-1}$ exists as a bounded operator on $\ell_1(V_q)$ and the resolvent telescopes identically:
   $$\Sigma_3(1, q) = q^{-2} w_2 \bra{\mathbf{1}_{\mathcal{B}}}(I - T_{\mathcal{B},\mathcal{B}}(q))(I - T_{\mathcal{B},\mathcal{B}}(q))^{-1} \ket{c_0^{-1}} = q^{-2} w_2 \braket{\mathbf{1}_{\mathcal{B}}}{c_0^{-1}} = q^{-2} w_2.$$
   Therefore $F_3(1, q) = w_0(q^2 + q^{-2}) + 3 w_1 + q^{-2} w_2 - 1 = 1 - 1 = 0$ identically for all $q \ge 2$.
2. Because $V_z(s') = 1$ on $\mathcal{H}_0 \oplus \mathcal{H}_{2\text{w}}$, Lemma 3 actually bounds the **total** column sum $|b(1, z)_s| + \sum_{s' \in \mathcal{B}} |T_{s',s}(z)| V_z(s') \le \rho(z)|\lambda_{\mathrm{cont}}(z)| V_z(s)$ on every complex $z$ where $\rho(z) < 1$. Writing $A(z) := T_{\mathcal{B},\mathcal{B}}(z)/\lambda_{\mathrm{cont}}(z)$, for **any** finite-support trial vector $x(z) \in \mathcal{H}_{\mathcal{B}}$ with exact residual $r(z) := \ket{c_0^{-1}} - (I - A(z)) x(z)$, the exact operator identity $(I - A(z))^{-1}\ket{c_0^{-1}} = x(z) + (I - A(z))^{-1} r(z)$ combined with the telescoping inequality $\bra{|b|} |A|^k |r| / |\lambda_{\mathrm{cont}}| \le \rho \|A^k r\|_{\ell_1(V)} - \|A^{k+1} r\|_{\ell_1(V)}$ yields (with **no $\frac{1}{1-\rho}$ loss** and zero reliance on linear-solver accuracy):
   $$\left|\Sigma_3(1, z) - \frac{w_2}{z^2 \lambda_{\mathrm{cont}}(z)} \braket{b(1, z)}{x(z)}\right| \le \frac{|w_2|}{|z|^2}\,\rho(z)\,\|r(z)\|_{\ell_1(V_z)}.$$
   - **For $q \in \{3, 4, 5, 10\}$ (1-step subtraction $x = \ket{c_0^{-1}}$, `section2d` of [`verify_pc014081.py`](./verify_pc014081.py)):** Across the entire outer ray $z \in [z_{\mathrm{cross}}(q), \infty)$ ($z_{\mathrm{cross}}/q = 1.0995, 1.0249, 1.0100, 1.0100$), $(F_3^{(1)}(1, z) + E_1(z))/z^2 < 0$ across $[z_{\mathrm{cross}}, 1000q]$ and in the $z \to \infty$ asymptote. On $[q, z_{\mathrm{cross}}(q)]$, the closed disk $|z - x_{\mathrm{mid}}| \le R_{\mathrm{disk}}$ satisfies $\max \rho(z) < 1$ ($\le 0.9515, 0.7411, 0.5489, 0.3498$), so Cauchy's estimate gives $F_3'(1, x) \le \max F_3^{(1)\prime}(1, x) + M_{\mathrm{disk}}/r_c < 0$ everywhere on $[q, z_{\mathrm{cross}}]$ ($\le -0.0225, -0.0248, -0.0142, -0.00196$; asymptotically $O(q^{-5})$ vs $-O(q^{-1})$ for large $q$).
   - **For $q = 2$ (exact $W_B = 4$ resolvent defect + 18-digit directed-rounding `mpmath.iv` continuous proof, `Parts IV–V` of [`verify_pc014081_q2_ext.py`](./verify_pc014081_q2_ext.py)):** Taking $x(z)$ supported on the 391 $\mathbb{Z}_3$-orbits of width $\le 4$ (so $r(z)$ is supported only on those 391 orbits plus 1,871 leaked length-5 orbits):
     - *Infinite ray $z \in [2.06, \infty) \iff u = (2/z)^2 \in [0, \frac{10000}{10609}]$ (`Part IV`):* Conjugating by $D_\alpha = \operatorname{diag}(\alpha^{2\sum d(u_j)})$ makes $\widetilde{A}(u) = D_\alpha A(z) D_\alpha^{-1}$ and $\widetilde{b}(u)$ pure exact rational polynomials in $u$ divided by $(4+u)^2$ (all powers of $u$ verified $\ge 0$, completely regular at $u = 0 \iff z = \infty$). Covering $[0, \frac{10000}{10609}]$ with 6 piecewise-linear trial vectors in 18-digit directed-rounding `mpmath.iv` (zero grid gaps, including $z = \infty$) certifies $\sup_{z \in [2.06, \infty)} F_3(1, z)/z^2 \le -0.0003460 < 0$.
     - *Near-critical interval $x \in [2, 2.06]$ (`Part V`):* Choosing one explicit degree-5 real polynomial approximant $x_{\mathrm{poly}}(z) = \sum_{j=0}^5 c_j (z - \frac{101}{50})^j$ defines a single rational function $F_{\mathrm{approx}}(z)$ whose defect $\Delta(z) = F_3(1, z) - F_{\mathrm{approx}}(z)$ is holomorphic on the closed disk $D(\frac{101}{50}, \frac{1}{10})$ (clearance $r_c = \frac{3}{50} = 0.06$ from $[2, 2.06]$). Exact analytic differentiation in `mpmath.iv` certifies $\sup_{x \in [2, 2.06]} F_{\mathrm{approx}}'(x) \le -0.1757481$, while a 12-arc continuous centered-Taylor `mpmath.iv` enclosure in $w = z - \frac{101}{50}$ over the upper semicircle $\theta \in [0, \pi]$ (extending to $[\pi, 2\pi]$ by conjugate symmetry $\Delta(\bar{z}) = \overline{\Delta(z)}$) certifies $\sup_{\partial D} |\Delta(z)| \le 0.0078697$. By Cauchy's derivative estimate on $|\zeta - x| = r_c \subseteq D(\frac{101}{50}, \frac{1}{10})$ and the Maximum Modulus Principle,
       $$\sup_{x \in [2, 2.06]} F_3'(1, x) \le -0.1757481 + \frac{0.0078697}{0.06} = -0.0445856 < 0.$$
     Together with $F_3(1, 2) = 0$, this gives $F_3'(1, 2) < 0$ and $F_3(1, z) < 0$ for all real $z > 2$ at $q = 2$. $\square$

**Exact Critical Quadratic Amplitude $A_3(q)$ and Match to Zhou & Nahum (arXiv:1804.09737):** Expanding $F_3(\mu, z) = 0$ near $(1, q)$ gives $1 - \mu^*(z) \simeq \frac{|F_z|}{F_\mu}(q - z)$ and $\ln \lambda_3(z) - \ln \lambda_{\mathrm{cont}}(z) \simeq c_{\mathrm{naive}} (v_B - v_0(z))^2$, where $v_0(z) = \frac{z^2-1}{z^2+1}$ and $c_{\mathrm{naive}} = 2\ln q\, A_3^{\mathrm{naive}}(q) = K^2\bigl[\frac{|F_z|}{F_\mu}\frac{(q^2+1)^2}{4q}\bigr]^2$. Accounting for the exact Legendre-transform shift $v^*(z) \neq v_0(z)$ in $\max_v [sv - g_0(v) + c(v_B - v)^2] - g_0^*(s) = \frac{c\kappa_2}{\kappa_2 - 2c}(v_B - v_0)^2$, where $g_0(v) = 2\ln q\,\tilde{\mathcal{E}}_2(v)$ and $\kappa_2 = g_0''(v_B) = \frac{2}{1 - v_B^2} = \frac{(q^2+1)^2}{2q^2}$, yields the quadratic contact coefficient $\tilde{\mathcal{E}}_2(v) - \tilde{\mathcal{E}}_3(v) \simeq A_3(q)(v_B - v)^2$ as $v \to v_B^-$:
$$A_3(q) = \frac{A_3^{\mathrm{naive}}(q)}{1 + \frac{4\ln q}{\kappa_2} A_3^{\mathrm{naive}}(q)}.$$
At large $q$, $A_3^{\mathrm{naive}}(q) \sim \frac{1}{72}\frac{q^2}{\ln q}$ and $\frac{4\ln q}{\kappa_2} A_3^{\mathrm{naive}}(q) \to \frac{1}{9}$, giving $A_3(q) \sim \frac{9}{10}\cdot\frac{1}{72}\frac{q^2}{\ln q} = \frac{1}{80}\frac{q^2}{\ln q}$ — matching the Taylor expansion of Zhou & Nahum's large-$q$ lightcone formula (arXiv:1804.09737, Eq. `eq:A3formula`: $A_2(\alpha) - A_3(\alpha) = \frac{1}{80}(\alpha - 2)^2 + O((\alpha-2)^3)$) **exactly** (verified symbolically in `section2e` and numerically via direct Legendre transform of the $W_B = 4$ resolvent to $< 1\%$).

| $q$ | $v_B$ | $v_c^{(2\text{w})}$ | $F_3(1, q)$ ($W_B=4$) | $F_3'(1, q)$ | $\tilde{\mathcal{E}}_3(0)$ | $\tilde{\mathcal{E}}_2(0)$ | $A_3(q)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $2$ | $0.600000$ | $0.632456$ | $-7.11\times 10^{-5}$ | $-0.178716$ | $0.3135272$ | $0.3219281$ | $0.11316$ |
| $3$ | $0.800000$ | $0.804244$ | $-3.84\times 10^{-7}$ | $-0.060857$ | $0.4561365$ | $0.4649735$ | $0.12643$ |
| $4$ | $0.882353$ | $0.883205$ | $-5.78\times 10^{-9}$ | $-0.027795$ | $0.5353104$ | $0.5437314$ | $0.16287$ |

*Table 1: Exact $S_3$ ($n = 3$ annealed) parameters from the $\mathbb{Z}_3$-symmetrized $W_B = 4$ (391-orbit) resolvent (`results_data.json["section2"]["S3_resolvent_WB4"]`). At $q = 2$, $F_3(1, 2)$ converges exponentially to $0$ with $W_B$, $F_3(1, z) > 0$ for all $z \in [1, 2)$ (numerical), and $F_3(1, z) < 0$ for all $z > 2$ (with $F_3(1, 20)/\lambda_{\mathrm{cont}} = -0.2848$). $S_3$ MPO-MPS evolution at $q = 2$ (`chi = 48`, `err <= 2.4e-5`) gives: at $z = 1$ ($v = 0$), $G_3/\lambda_{\mathrm{free}}^t$ turns upward ($0.21448 \to 0.21467$ from $t=15 \to 20$, bound state); at $z = 2$ ($v = v_B$), critical $1/\sqrt{t}$ decay ($0.1843, 0.1319, 0.1081, 0.0938$ for $t = 5, 10, 15, 20$, with $\sqrt{t}\,G_3 \approx 0.42$); at $z = 3, 5$ ($v > v_B$), rapid unbound decay ($0.0462$ and $0.0195$ at $t = 20$).*

---

## 3. The Commuting Pair $\tau_{2,2} = (12)(34)$: Binding Above $v_B$ (Expansion and Numerics)

### 3.1 Block Decomposition and Double Zero at $v_B$

**Status.** The secular equation is exact. The sign of $F_{(12)(34)}$ away from $z=q$ rests on a truncated $1/q$ expansion and on resolvent numerics at $q=2,3,4,10$; it is not proved for every $q$.

For the two-replica commuting domain wall $\tau_{2,2} = (12)(34) \in S_4$ ($|\tau_{2,2}| = 2$, two geodesic transpositions $(12)$ and $(34)$), the exact same block decomposition $\mathcal{H}_0 \oplus \mathcal{H}_{2\text{w}} \oplus \mathcal{B}$ holds with exact structural zero $T_{\mathcal{B}, 2\text{w}}(z) = \mathbf{0}$. The exact secular equation for $\lambda(\mu, z) = K^2(z^2 + z^{-2} + \mu + \mu^{-1})$ is
$$F_{(12)(34)}(\mu, z) = w_{0,22}(z^2 + z^{-2}) + 2 w_{1,22} \mu + \Sigma_{(12)(34)}(\mu, z) - \lambda(\mu, z) = 0.$$
By Lemma 1 (exact column-sum-1 telescoping at $z = q$, where $F_{(12)(34)}(1, q)$ vanishes identically when $\rho(T_{\mathcal{B},\mathcal{B}}^{(2,2)}(q)) < 1$; indeed at $W_B = 2$ the residual drops from $3.0\times 10^{-4}$ at $q=2$ to $4.8\times 10^{-6}$ at $q=3$ to $3.9\times 10^{-12}$ at $q=10$), the secular function vanishes at $z = q$ ($v = v_B$).

Unlike $S_3$, we find that $F_{(12)(34)}(1, z)$ does not change sign at $z = q$. Setting $z = \alpha q$ ($\alpha > 0$) and expanding in $u = 1/q$:
- At $O(1/q^6)$, the positive bare attraction $(w_{0,22} - K^2) z^2 \sim +2\alpha^2 / q^6$ is cancelled identically by the $B$-sector self-energy ($-4\alpha^2 / q^6$ from the 4 off-geodesic transpositions plus $+2\alpha^2 / q^6$ from the 2 hexagon double transpositions).
- At $O(1/q^8)$ and $O(1/q^{10})$, the surviving expansion (requiring $W_B \ge 2$ for the $O(1/q^{10})$ coefficient, verified to $0.09\%$ relative error at $q = 10$ across $\alpha = 2, 3, 4$ in `section3a` of [`verify_pc014081.py`](./verify_pc014081.py)) is:
$$\frac{F_{(12)(34)}(1, \alpha q)}{\lambda_{\mathrm{cont}}(\alpha q)} = \frac{2}{q^8}\!\left(1 - \frac{1}{\alpha^2}\right)^2 + \frac{2}{q^{10}}\!\left(1 - \frac{1}{\alpha^2}\right)^2\!\left(1 - \frac{4}{\alpha^2}\right) + O\!\left(\frac{1}{q^{12}}\right),$$
whose leading term is positive for $\alpha \neq 1$.
At this order $F_{(12)(34)}(1, z)$ has a double zero at $z = q$ and is positive on both sides, in agreement with the values in Table 2. Because $F_{(12)(34)}(\mu, z) \to -\infty$ as $\mu \to 0^+$, positivity of $F_{(12)(34)}(1, z)$ implies a real bound-state root $\mu^*(z) \in (0, 1)$ with
$$\lambda_{(12)(34)}(z) = K^2\bigl(z^2 + z^{-2} + \mu^*(z) + \mu^*(z)^{-1}\bigr) > \lambda_{\mathrm{cont}}(z) = [K(z + z^{-1})]^2$$
wherever that positivity holds.

| $q$ | $z = 1$ ($v=0$) | $z = q$ ($v=v_B$) | $z = 2q$ | $z = 5q$ | $z = 20q$ | $\lambda_{\mathrm{bound}}/\lambda_{\mathrm{cont}}$ ($z=20q$) |
|---:|---:|---:|---:|---:|---:|---:|
| $2$ | $+7.221\times 10^{-3}$ | $+3.000\times 10^{-4}$ | $+9.733\times 10^{-3}$ | $+1.983\times 10^{-2}$ | $+2.231\times 10^{-2}$ | $1.0253079$ |
| $3$ | $+1.189\times 10^{-3}$ | $+4.799\times 10^{-6}$ | $+1.889\times 10^{-4}$ | $+3.419\times 10^{-4}$ | $+3.760\times 10^{-4}$ | $1.0001166$ |
| $4$ | $+4.085\times 10^{-4}$ | $+1.943\times 10^{-7}$ | $+1.771\times 10^{-5}$ | $+3.064\times 10^{-5}$ | $+3.341\times 10^{-5}$ | $1.0000018$ |
| $10$ | $+1.208\times 10^{-5}$ | $+3.925\times 10^{-12}$ | $+1.126\times 10^{-8}$ | $+1.860\times 10^{-8}$ | $+2.012\times 10^{-8}$ | $> 1$ (binding $\sim O(q^{-16})$) |

*Table 2: $D_4$-symmetrized $W_B = 2$ (93-orbit) values of $F_{(12)(34)}(1, z)/\lambda_{\mathrm{cont}}(z)$ and bound-state enhancement $\lambda_{\mathrm{bound}}/\lambda_{\mathrm{cont}}$ (`results_data.json["section3"]["tau22_resolvent_WB2"]`). The residual at $z = q$ comes from the truncation; the tabulated values on both sides are positive.*

**MPO-MPS check ($q = 2, z = 10$):** $S_4$ MPO-MPS evolution of $Z_{2,2}(x; t)$ at $q = 2, z = 10$ (`chi = 32`, cumulative SVD error $1.4\times 10^{-8}$ at $t = 25$, `section3c`) shows exponential growth ahead of $v_B$:
- $G_{2,2}(10; t)/\lambda_{\mathrm{free}}(10)^t$: $1.21435$ ($t=5$), $1.26052$ ($t=10$), $1.31321$ ($t=15$), $1.37211$ ($t=20$), $1.43619$ ($t=25$) — effective per-step growth rate $1.00917 > 1$ (converging toward the $W_B = 2$ bound-state eigenvalue $1.0123$).
- $Z_{2,2}(t; t)/K^{2t}$ ($v = 1$): $1.33840$ ($t=5$), $1.52552$ ($t=10$), $1.73961$ ($t=15$), $1.98411$ ($t=20$), $2.26310$ ($t=25$) — effective per-step growth rate $1.02666 > 1$ (matching the $W_B = 2$ $v = 1$ eigenvalue $1.0266$).

### 3.2 Consequence for $n = 4$

The 4-cycle admits the geodesic factorization $(1234) = (12)(34)\cdot(24)$. By Lemma 2 the left domain wall $(I \mid (12)(34))$ evolves with the $S_4$ transfer operator while it is separated from the remaining elementary wall by a wide domain of $(12)(34)$, and the splitting weight $J(I, (1234); (12)(34))$ is positive. Where the pair is bound above $v_B$, the spectrum of the $(I \mid (1234))$ transfer operator then contains the threshold
$$\lambda_{(12)(34)}(z)\,K(z + z^{-1}) > [K(z + z^{-1})]^{3} = \lambda_{\mathrm{free}}(z).$$
This indicates that the free-wall value is exceeded above $v_B$. We have not proved that this channel contributes to $Z_{4,1}$ with nonzero amplitude for $v$ between $v_B$ and $v_*$ (defined in Section 4). For $n\ge5$ the same argument needs $q^2\ge n$ and a nonzero amplitude, so it does not cover small $q$.

---

## 4. Negative and Growing $Z_{4,1}(x_t; t)$ at $n = 4$

The pinned $n = 4$ partition function $Z_{4,1}(x_t; t)$ shows a stronger effect than the pair binding of Section 3. The evidence is converged numerics at $q=2$ and $q=3$ together with a large-$q$ analysis of the $v=1$ transfer matrix; it is not a proof for every $q$.

### 4.1 Finite-$t$ Contractions and $S_4$ MPO-MPS

Exact brute-force contractions for $t = 1..5$ (`section4a`) already show negative values:
- At $q = 2$: $Z_{4,1}(1; 1)/K^3 = -0.111607 < 0$ (from $J(I,(1234);I) = -1/140 < 0$), and by $t = 5$ at $v = 3/5 = v_B$, $Z_{4,1}(3; 5) / Z_2(3; 5)^3 = -0.194669 < 0$ (while $x = 5$ gives $-0.857853$).
- At $q = 3$: $Z_{4,1}(t; t)/K^{3t}$ starts positive at $t = 1..4$ ($+0.646678, +0.398483, +0.213157, +0.069157$) and **flips strictly negative at $t = 5$** ($-0.046813$).

Full-$S_4$ MPO-MPS evolution (`section4b`, `chi = 48`) tracks $Z_{4,1}(x; t)$ up to $t = 25$ (with $z = 3$ vs $z = 6$ cross-check agreeing to $3.4\times 10^{-4}$ across $t = 10, 15, 20$ at $q = 3$, and exact agreement with brute force at $t = 5$):

| $t$ | $q = 3, z = 6$ ($v_{\mathrm{sad}}=0.946$): $G_4/\lambda_{\mathrm{free}}^t$ | $q = 3$: $Z_{4,1}(t; t)/K^{3t}$ | $q = 3$: $Z_{4,1}(t-2; t)/Z_2^3$ | $q = 3$: $Z_{4,1}(0.8t; t)/Z_2^3$ | $q = 2, z = 2$: $Z_{4,1}(0.6t; t)/Z_2^3$ | $q = 2$: $Z_{4,1}(t; t)/K^{3t}$ |
|---:|---:|---:|---:|---:|---:|---:|
| $5$ | $-0.029173$ | $-0.04681$ | $+1.04935$ ($v=0.60$) | — | $-0.19466$ | $-0.85787$ |
| $10$ | $-0.202256$ | $-0.46597$ | $+0.27010$ ($v=0.80$) | $+0.27010$ | $-0.33060$ | $-0.35187$ |
| $15$ | $-0.291662$ | $-0.99240$ | $-0.11983$ ($v=0.867$) | — | $-0.37101$ | $+2.45695$ |
| $20$ | $-0.407273$ | $-2.04214$ | $-0.38502$ ($v=0.900$) | $+0.09367$ | $-0.38652$ | $+14.61044$ |
| $25$ | $-0.582053$ | $-4.31348$ | $-0.68122$ ($v=0.920$) | — | — | — |

*Table 3: Converged full-$S_4$ MPO-MPS values (`results_data.json["section4"]`, cumulative SVD error $6.4\times 10^{-6}$ at $q = 3, t = 25$; $z = 3$ vs $z = 6$ max diff $3.4\times 10^{-4}$). At $q = 3, z = 6$, $|G_4/\lambda_{\mathrm{free}}^t|$ grows exponentially at effective rate $1.0740$ ($t = 20 \to 25$) and $|Z_{4,1}(t; t)/K^{3t}|$ grows exponentially negative at effective rate $1.1613$ (compared with the rate $1.1784$ of Section 4.2 at $W=8$).*

Key observations from Table 3:
1. At $q = 3$: $G_4(6; t)/\lambda_{\mathrm{free}}(6)^t$ is negative and its modulus grows at per-step rate $1.0740$ between $t=20$ and $t=25$. Because $G_4(z; t) = \sum_x Z_{4,1}(x; t) z^{3x}$ has only $t + 1$ terms while $\max_x Z_2(x; t)^3 z^{3x} \le \lambda_{\mathrm{free}}(z)^t$, exponential growth $|G_4(z; t)| \sim \Lambda(z)^t$ with $\Lambda(z) > \lambda_{\mathrm{free}}(z)$ would force $\max_x |Z_{4,1}(x; t)|/Z_2(x; t)^3$ to grow exponentially. Interior velocities $v \in (v_B, 1)$ ($v = 0.867, 0.900, 0.920$, and $v = 0.840$ at $t=25$: $-0.1656$) are already negative and growing in magnitude.
2. At $q = 2$: at $v = v_B = 0.6$, $Z_{4,1}(0.6t; t)/Z_2(0.6t; t)^3$ decreases monotonically to about $-0.39$ at $t=20$, while at $v = 1$, $Z_{4,1}(t; t)/K^{3t}$ turns positive at $t = 12$ and grows rapidly ($+2.46$ at $t = 15$, $+14.61$ at $t = 20$).

### 4.2 Large-$q$ Mechanism at $v = 1$

To see the origin of this mode at large $q$, consider the exact $v = 1$ ($x = t$) transfer matrix $M$ on canonical strings $s \in S_4^*$ with no leading $I$ and right boundary $T = (1234)$, for which $Z_{4,1}(t; t) = \bra{()} M^t \ket{()}$ identically.

Among the 6 geodesic transpositions $\tau$ on $[I, T]$:
- The 4 **adjacent** transpositions $\tau \in \{(12), (23), (34), (14)\}$ have relative permutation $\tau^{-1} T$ equal to a **3-cycle** (fixing one replica). By Lemma 2 ($S_3 \subset S_4$ subgroup closure), $J(\tau, T; \cdot)$ vanishes identically outside that $S_3$ coset: in particular $J(\tau, T; I) = 0$ and the diagonal retention weight is $w_{0, S_3} = K^2(1 - q^{-2} + O(q^{-4}))$, suffering a **negative $-1/q^2$ diagonal shift** with no positive tunneling.
- The 2 **opposite** transpositions $a = (13)$ and $b = (24)$ have relative permutation $a^{-1} T = (12)(34)$ and $a^{-1} b = (13)(24)$. Consequently:
  1. $J(a, T; a) = w_{0,22} = K^2(1 + O(q^{-4}))$ has **zero $O(1/q^2)$ diagonal shift**, making every pure string $a^r, b^r$ ($r \ge 1$) sit on an infinitely degenerate $\lambda = K^3$ Jordan-block manifold at $O(1)$ after diagonal similarity rescaling $D(s) = q^{-2\#\{s_k \neq I\}}$.
  2. At $O(1/q^2)$, $a^r$ undergoes growth $a^r \to a^{r+1}$ ($+q^{-2}$), negative annihilation $a^r \to a^{r-1} I \xrightarrow{O(1)} a^{r-1}$ ($-q^{-2}$, from $J(a, T; I) = w_{\mathrm{neg}} \sim -K^2 q^{-4}$), and **positive special-hexagon tunneling** $a^r \to a^{r-1} b$ ($+q^{-2}$, from $J(a, T; b) = w_{\mathrm{hex}} \sim +K^2 q^{-2}$), followed by the $O(1)$ contraction cascade $a^{r-1} b \to a^{r-2} I b \to \cdots \to b$ (since $J(a, b; I) = w_{1,22} \sim K^2$ and $\Delta N_{\neq I} = -1$ cancels $K^2 = q^{-2}$).

This positive two-step amplification cycle splits the degenerate $\lambda = K^3$ manifold at $O(1/q^2)$ into a leading $\mathbb{Z}_2$-even mode with $|\Lambda_1(q)| > K^3$ (`section4c` of [`verify_pc014081.py`](./verify_pc014081.py)):
- **At $q = 3, 10, 100$ (real leading eigenvalue; negative residue in $Z_{4,1}(t; t)$ at $q=10$ for $W=2,4$):**
  $$\frac{\Lambda_1(q)}{K^3} = 1 + \frac{c_\infty}{q^2} + O(q^{-4}),$$
  where at $q = 100$, $c_W = q^2(\lambda_W / K^3 - 1)$ converges monotonically with maximum core width $W$ to $c_2 = 0.99998$, $c_4 = 1.40666$, $c_6 = 1.50947$, $c_8 = 1.54224$ (zero imaginary part; $c_\infty \approx 1.56$); at $q = 10$, $c_2 = 0.99792$ (residue $-0.19869$), $c_4 = 1.40859$ (residue $-0.14102$), $c_6 = 1.51328$, $c_8 = 1.54682$; and at $q = 3$, $\lambda_8 / K^3 = 1.178373$ ($c_8 = 1.60536$), close to the full-$S_4$ MPS $v = 1$ growth rate ($1.1613$ at $t = 20 \to 25$).
- **For $q = 2$ (leading complex conjugate pair):** The leading $\mathbb{Z}_2$-even mode at $q = 2$ is a complex conjugate pair whose imaginary part shrinks with $W$: $W = 2$: $1.2208 \pm 0.1634i$ ($|\lambda|/K^3 = 1.2317$), $W = 4$: $1.3475 \pm 0.1376i$ ($1.3545$), $W = 6$: $1.3913 \pm 0.0972i$ ($1.3947$), $W = 8$: $1.4111 \pm 0.0655i$ ($|\lambda_8|/K^3 = 1.4126$), matching the sign reversal of $Z_{4,1}(t; t)$ at $t = 12$ and rapid growth thereafter.

By Legendre-transform / tangent-line dominance, the $v = 1$ anomalous mode $|\Lambda_1(q)| z^3$ exceeds $\lambda_{\mathrm{free}}(z) = K^3(z + z^{-1})^3$ whenever $\gamma_1(q) := |\Lambda_1(q)|/K^3 > (1 + z^{-2})^3$, i.e., for all $v \in (v_*(q), 1]$ where
$$z_*(q)^2 = \frac{1}{\gamma_1(q)^{1/3} - 1}, \qquad v_*(q) = \frac{z_*(q)^2 - 1}{z_*(q)^2 + 1}.$$
Because $c_\infty \approx 1.56 < 3$, we have $1 - v_*(q) \simeq \frac{2 c_\infty}{3 q^2} < \frac{2}{q^2} \simeq 1 - v_B(q)$, so $v_B(q) < v_*(q) < 1$ at large $q$. The values computed from $W = 8$ in `section4c` are:
- $q = 2$: $v_B = 0.60000$, $v_*(2) = 0.78247$ ($\gamma_1 = 1.412621$);
- $q = 3$: $v_B = 0.80000$, $v_*(3) = 0.89352$ ($\gamma_1 = 1.178373$);
- $q = 10$: $v_B = 0.98020$, $v_*(10) = 0.98979$ ($\gamma_1 = 1.015468$).

In the cases computed ($q=2,3$), $Z_{4,1}(x_t; t)$ is negative or changes sign close to $v=1$, so the annealed tension as defined, $-\lim_{t\to\infty}\frac{\ln Z_{4,1}(x_t; t)}{3 t \ln q}$, is not real there. The statement we make is that the limit is not real and that the modulus $|Z_{4,1}|$ grows faster than the free-wall value $Z_2^3$, so the conjectured equality of tensions fails for $n=4$ above $v_B$.

### 4.3 Pinned $Z_{n,1}$ and the Purity $\overline{\operatorname{Tr}(\rho_A^n)}$

The pinned $Z_{4,1}(x_t; t)$ can be negative although $\overline{\operatorname{Tr}(\rho_A^4)} \ge 0$. The physical Rényi purity $\overline{\operatorname{Tr}(\rho_A^n)}$ contracts the $t$-layer lattice with the positive-semidefinite bottom/top Gram boundary vectors $\braket{\sigma}{\tau} = q^{N - |\sigma^{-1}\tau|}$ rather than hard-pinning single permutations $(I \mid \tau_{n,1})$. In the physical purity, for $v > v_B$ the horizontal cut $q^{-(n-1)vt}$ dominates, whereas hard-pinning $(I \mid \tau_{n,1})$ isolates the subleading domain-wall sector defined in PC-014081 and exposes signed Weingarten interference (such as $J(I,(1234);I) = -1/140 < 0$ at $q = 2$ and $w_{\mathrm{neg}} < 0$ for all $q \ge 2$).

---

## 5. Relation to Prior Literature and Open Directions

- **Zhou & Nahum, *Phys. Rev. B* **99**, 174205 (2019) [arXiv:1804.09737]:** Derived the exact triangular-lattice weights (Sec. III.1, App. G Eq. 159) and computed $\tilde{\mathcal{E}}_3(v)$ only to leading order in large $q$ near the lightcone ($v = 1 - \alpha/q^2$), finding $v_c = 1 - 2/q^2 + \dots$ matching $v_B$ to $O(1/q^2)$ and conjecturing exact unbinding at $v_B$ for all $q$ and $n \ge 3$. They also assumed that commuting walls decouple at $v_B$. Theorem 1 gives exact $n=3$ criticality at $v_B$ for all integer $q\ge2$ and certified signs above $v_B$ at $q=2,3,4,5,10$; Sections 3–4 give strong evidence that the annealed statement fails for $n=4$ above $v_B$.
- **Zhou & Nahum, *Phys. Rev. X* **10**, 031066 (2020) [arXiv:1912.12311]** and **Rampp, Rather & Claeys (2024) [arXiv:2312.12509]:** Analyze entanglement membranes in chaotic/solvable models, without resolving finite-$q$ higher-Rényi unbinding in Haar brickwork circuits.
- **Vardhan & Moudgalya, *Phys. Rev. B* **113**, 014308 (2026) [arXiv:2407.16763]:** Studied a continuous-time Brownian local GUE model via variational and conjectured scattering states for $n = 3$, finding two transitions $v_1^* < v_2^* < v_B$ in that model; the discrete-time Haar brickwork circuit treated here is a different model, in which the annealed $n = 3$ problem is critical at $v_B$.
- **Swann & Nahum (2026) [arXiv:2601.21134]:** Studied continuum purity/OTOC unbinding at $v_B$ for $n = 2$ in weakly interacting noisy Majorana chains, not higher Rényi $n \ge 3$ Haar brickwork circuits.

### Remaining Open Questions
1. **Quenched limit $k \to 0$.** Whether $\mathcal{E}_n(v) = \mathcal{E}_2(v)$ for $v \ge v_B$ is open for $n=3$ and for $n\ge4$. The two-replica ($k=2$) calculation does not decide it.
2. **$n = 3$ for every $q$.** The strict sign $F_3(1,z)<0$ for $z>q$ is certified only at $q=2,3,4,5,10$, with an asymptotic estimate at large $q$. Complex roots $|\mu|<1$ with $|\lambda(\mu,z)|\ge\lambda_{\mathrm{cont}}(z)$ are not excluded, and $F_3(1,z)>0$ on the whole range $1\le z<q$ is numerical (width $W_B=4$ resolvent and $S_3$ MPO-MPS evolution up to $t=20$).
3. **$n \ge 4$.** Open: a proof for every $q$ that the $(12)(34)$ pair is bound above $v_B$; a proof that it contributes to $Z_{4,1}$ with nonzero amplitude between $v_B$ and $v_*$; the exact value of $c_\infty\approx1.56$; and $n\ge5$ at small $q$ ($q^2<n$).
