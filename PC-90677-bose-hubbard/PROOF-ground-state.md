# Ground-state condensation in the 3D Bose-Hubbard model at unit filling and small U/t

## 1. Result

Let $\Lambda=(\mathbb Z/L\mathbb Z)^3$, $V=L^3$, $L\ge2$, and let $c_x,c_x^\dagger$ be boson operators, $n_x=c_x^\dagger c_x$. For $t,U>0$ put

$$H=-t\sum_{\langle xy\rangle}(c_x^\dagger c_y+c_y^\dagger c_x)+\frac U2\sum_x n_x(n_x-1),\qquad b_0=V^{-1/2}\sum_x c_x .$$

$N$ is fixed and there is no bound on $n_x$. We use $\tilde H=H+6tN=t\sum_{\langle xy\rangle}(c_x-c_y)^\dagger(c_x-c_y)+\frac U2\sum_xn_x(n_x-1)\ge0$. Let $\tilde H_N$ be its restriction to $N$ particles, $E_N$ its lowest eigenvalue ($E_0=0$), $\psi_N$ the ground state and $\mu_N=E_N-E_{N-1}$.

**Theorem.** Let $C=2592$ and $4UC\le t$, i.e. $t/U\ge10368$. For every $N\ge1$ and every $0<c\le\min(t/2C,\ \mu_N)$,

$$c\,V\ \le\ t\,\bigl(1+\langle\psi_N,b_0^\dagger b_0\psi_N\rangle\bigr).\tag{1}$$

For $N=V$ one has $\mu_N\ge 3\min(t/2,U/36)$, so

$$\frac{\langle b_0^\dagger b_0\rangle}{V}\ \ge\ \min\Bigl(\frac1{5184},\frac32,\frac U{12t}\Bigr)-\frac1V .$$

The bound is positive uniformly in $L$. The ratio $t/U$ is fixed and $L\to\infty$.

The proof uses the $(N+1)$-particle vector $\Phi=\sum_xc_x^\dagger\psi_N$. Its norm is $\|\Phi\|^2=V(1+\langle b_0^\dagger b_0\rangle)$. If $\Phi$ were small there would be no condensate, so we need a lower bound on $\|\Phi\|$. It comes from a second-moment (Cauchy-Schwarz) argument for the position of the added particle.

**Notation.** Write $\psi(n)=f(n)/\sqrt{n!}$ with $n!=\prod_xn_x!$, and let $\delta_x$ be the configuration with one particle at $x$. Then $\langle\psi,\varphi\rangle=\sum_{|n|=N}f(n)g(n)/n!$, $(c_xf)(k)=f(k+\delta_x)$ and $(c_x^\dagger f)(n)=n_xf(n-\delta_x)$. The basic identity is
$$\sum_{|n|=N}\frac{n_xg(n)}{n!}=\sum_{|k|=N-1}\frac{g(k+\delta_x)}{k!}.\tag{2}$$
Let $J$ be the set of directed bonds $j=(z\to w)$ and $\kappa=6tN$ on $N$ particles. Then
$$(\tilde H_Nf)(n)=\Bigl(\tfrac U2\textstyle\sum_x n_x(n_x-1)+\kappa\Bigr)f(n)-t\sum_{j\in J}n_z\,f(n-\delta_z+\delta_w).$$
All off-diagonal entries are $\le0$, so $f_N\ge0$ can be chosen, and the ground state is unique up to a phase.

## 2. Convexity of $E_N$

**Lemma 1.** $2E_N\le E_{N-1}+E_{N+1}$. This holds on every finite graph and for all $t,U\ge0$.

*Proof.* Take two independent copies with operators $a_x,b_x$, Hamiltonian $\mathcal H=\tilde H(a)+\tilde H(b)$ and $2N$ particles in total. Choose $(i,j)$, $i+j=2N$, minimising $E_i+E_j=:\mathcal E$. Since $\mathcal H$ conserves both numbers, $\mathcal E$ is the lowest energy of $\mathcal H$ on $2N$ particles. Put $p=(a+b)/\sqrt2$ and $m=(a-b)/\sqrt2$. The hopping has the same form in $p,m$, and
$$\sum_{\text{copies}}\bigl(\|a_x^2\Psi\|^2+\|b_x^2\Psi\|^2\bigr)=\tfrac12\|(p_x^2+m_x^2)\Psi\|^2+2\|p_xm_x\Psi\|^2 .$$
Let $M$ be the number of $m$-particles and $\sigma=(-1)^{\lfloor M/2\rfloor}$. Replace the amplitudes $\Phi(k)$ of a state in the $(p,m)$ basis by $\sigma(k)|\Phi(k)|$. Hopping conserves $M$, so its energy does not increase. In $(p_x^2+m_x^2)\Psi$ the two terms now have opposite signs, and $\bigl||A|-|B|\bigr|\le|A+B|$. The last term is unchanged. Hence the energy does not increase.

Start from $\psi_i\otimes\psi_j$ with nonnegative amplitudes. Its amplitude at some configuration with all particles in $p$-modes is positive, because $p$ is a positive combination of $a$ and $b$. After the replacement we have a minimiser $\Psi'$ with $\sigma\Phi'\ge0$. Now
$$a_xb_y+a_yb_x=p_xp_y-m_xm_y .$$
Removing two $m$-particles flips $\sigma$, so this operator preserves the property $\sigma\Phi'\ge0$ and adds nonnegative terms without cancellation. Applying it $N$ times along a configuration where $\Phi'(k)>0$ with no $m$-particle gives a positive multiple of the vacuum. The same product removes exactly $N$ particles from each copy. So $\Psi'$ has a nonzero component in the sector $(N,N)$. A minimiser has weight only in sectors with $E_{i'}+E_{j'}=\mathcal E$. Therefore $2E_N=\mathcal E\le E_{N-1}+E_{N+1}$. ∎

**Consequence.** $\mu_N$ is nondecreasing, so $E_N=\sum_{k\le N}\mu_k\le N\mu_N$.

## 3. Two elementary estimates

**Lemma 2 (three-dimensional Sobolev-type inequality).** For $g:\Lambda\to\mathbb R$ and every $x$,
$$g(x)^2\le C\sum_{\langle yz\rangle}(g(y)-g(z))^2+\frac CV\sum_yg(y)^2,\qquad C=2592 .\tag{3}$$
*Proof.* Let $P_mg(x)$ be the average over a cube of side $m$ with corner $x$ and $\mathcal D=\sum(\nabla g)^2$. Cauchy-Schwarz gives $|P_mg(x)-P_mg(x+e_i)|\le m^{-3/2}\sqrt{\mathcal D}$, hence $|P_mg-P_{2m}g|\le 9m\cdot m^{-3/2}\sqrt{\mathcal D}=9m^{-1/2}\sqrt{\mathcal D}$. The sum over $m=1,2,4,\dots$ converges and is $\le36\sqrt{\mathcal D}$. For the largest $2^k\le L$, $|P_{2^k}g|^2\le 2^{-3k}\sum g^2\le\frac8V\sum g^2$. Then $g^2\le2\cdot36^2\mathcal D+\frac{16}V\sum g^2$. ∎

This is the only place where the dimension enters. The series is $\sum m^{(2-d)/2}$, so the constant is uniform in $L$ only for $d\ge3$.

**Lemma 3.** $E_N\ge\min(t/2,U/36)\,(6N-3V)$.

*Proof.* For a bond $xy$ and $s=n_x+n_y\ge1$, $s-1=\frac{1}{s}\,[n_x(n_x-1)+n_y(n_y-1)+2n_xn_y]$. For $r=f(k+\delta_x+\delta_y)$, $p=f(k+2\delta_x)$, $q=f(k+2\delta_y)$ we have $r^2\le p^2+q^2+(p-r)^2+(r-q)^2$. Apply (2) twice to the term $n_xn_y/s$, use this inequality, and shift back. The factors $1/s\le1$ and $(k_x+k_y)/(k_x+k_y+1)\le1$ can be dropped, which gives
$$\langle n_x+n_y-1\rangle\le3\langle n_x(n_x-1)+n_y(n_y-1)\rangle+2\|(c_x-c_y)\psi\|^2 .$$
Sum over the $3V$ bonds; every site lies on six of them. ∎

For $N=V$ Lemmas 1 and 3 give $\mu_V\ge E_V/V\ge3\min(t/2,U/36)$.

## 4. Two tags on one path

Fix $N$, $f=f_N\ge0$ and a large number $\Gamma$. Put $X=\Gamma-E_N$. For $|n|=N+1$ let
$$D(n)=\Gamma-\tfrac U2\sum_xn_x(n_x-1)-\kappa,\qquad D_x(n)=D(n)+U(n_x-1).$$
$D_x$ is the same quantity without the interaction of one particle at $x$. All are positive for large $\Gamma$. Set $a(n,x)=f(n-\delta_x)$ and $G_0(n)=\sum_xn_xa(n,x)$, which represents $\Phi$.

**One tag.** Write the eigenvalue equation $Xf=(\Gamma-\tilde H_N)f$ at $n-\delta_x$. With $n^j=n-\delta_z+\delta_w$,
$$X\,a(n,x)=D_x(n)\,a(n,x)+t\sum_{j}n_z\,\mathbb E\,a(n^j,x^j),\tag{4}$$
where $x^j=w$ with probability $1/n_z$ if $x=z$, and $x^j=x$ otherwise. A tagged particle at the start of a jump is the one that jumps with probability $1/n_z$.

**Two tags.** Let $Q_0(n,x,y)=\mathbf 1_{x=y}\,a(n,x)/n_x$, $Q_{k+1}=MQ_k$ and
$$(MQ)(n,x,y)=\frac{D_xD_y}{D}Q(n,x,y)+t\sum_jn_z\,\mathbb E\,Q(n^j,x^j,y^j),$$
where the two tags choose independently. Let $G_{k}=(\Gamma-\tilde H_{N+1})^kG_0$. All these functions are nonnegative.

**Lemma 4.** For all $k$, $n$ and real $(m_x)$,
$$\Bigl(X^k\sum_xn_xm_xa(n,x)\Bigr)^2\le G_k(n)\,\sum_{x,y}n_xm_x\,n_ym_y\,Q_k(n,x,y).$$
*Proof.* For $k=0$ this is Cauchy-Schwarz with weights $n_xa(n,x)$. Denote the sum on the left (without $X^k$) by $\ell(n,m)$ and the quadratic form by $q_k(n,m)$. Define $m^j$ by $n^j_xm^j_x=(n_x-\mathbf 1_{x=z})m_x+\mathbf 1_{x=w}m_z$. Equation (4) and the definition of $M$ give
$$X\ell(n,m)=D\,\ell\bigl(n,mD_\cdot/D\bigr)+t\sum_jn_z\,\ell(n^j,m^j),\quad q_{k+1}(n,m)=D\,q_k\bigl(n,mD_\cdot/D\bigr)+t\sum_jn_z\,q_k(n^j,m^j),$$
and $G_{k+1}=DG_k+t\sum_jn_zG_k(n^j)$. The weights are the same in all three, so Cauchy-Schwarz over the terms gives the induction step. ∎

Use the inner product $\langle Q,R\rangle=\sum_{|n|=N+1}\frac1{n!}\sum_{x,y}n_xn_yQR$ on two-tag functions. By (2), $V=\sum_n\frac1{n!}\sum_xn_xa(n,x)^2$. Lemma 4 with $m=\mathbf 1_x$ and Cauchy-Schwarz over $(n,x)$ give
$$X^{2k}V^2\le\langle G_0,G_k\rangle\,\langle Q_0,Q_k\rangle,\qquad \langle G_0,G_k\rangle\le(\Gamma-E_{N+1})^k\,V(1+n_0),\tag{5}$$
with $n_0=\langle b_0^\dagger b_0\rangle$. The second bound holds because $\Gamma-\tilde H_{N+1}$ has nonnegative entries and norm $\Gamma-E_{N+1}$.

## 5. The two-tag operator

**Lemma 5.** Let $4UC\le t$, $0<c\le\min(t/2C,\mu_N)$ and $\delta>0$. For $\Gamma\ge\Gamma_0(L,N,t,U,\delta)$ and every $q$,
$$\langle q,Mq\rangle\le\theta\langle q,q\rangle-c\,\mathrm{Diag}(q),\quad\theta=\Gamma-E_{N-1}+\frac tV+\delta,\quad \mathrm{Diag}(q)=\sum_n\frac1{n!}\sum_xn_x^2q(n,x,x)^2 .$$

*Proof.* Split $n_xn_y=n_x(n_y-\delta_{xy})+\delta_{xy}n_x$. By (2) the tags are either on two different particles or on one particle:
$$A_{xy}(k)=q(k+\delta_x+\delta_y,x,y),\ |k|=N-1;\qquad F_x(k)=q(k+\delta_x,x,x),\ |k|=N .$$
Then $\langle q,q\rangle=\sum_{xy}\|A_{xy}\|^2+\sum_x\|F_x\|^2$ and $\mathrm{Diag}(q)=\sum_x\|A_{xx}\|^2+\sum_x\|F_x\|^2$.

*Diagonal part.* For large $\Gamma$, $D_xD_y/D\le D+U(n_x-1)+U(n_y-1)+\delta$. So the potential in $\langle q,(\Gamma+\delta-M)q\rangle$ is at least $\frac U2\sum_vn_v(n_v-1)-U(n_x-1)-U(n_y-1)$. Let $W(k)=\frac U2\sum_v k_v(k_v-1)$.
- On $A_{xy}$ this equals $W(k)-U\mathbf 1_{x=y}$.
- On $F_x$ it equals $W(k)-Uk_x$. By (2), $\sum_k\frac{k_x}{k!}F_x(k)^2=\|A_{xx}\|^2$, since $F_x(k+\delta_x)=A_{xx}(k)$.

The two negative contributions add up to $-2U\sum_x\|A_{xx}\|^2$.

*Jumps.* Apply $ab=\frac12a^2+\frac12b^2-\frac12(a-b)^2$ to each term. The squares cancel $\kappa$. The differences in which no tag moves give the kinetic energies of $A_{xy}$ and $F_x$ as functions of $k$. The differences in which only one tag moves give $t\sum_x\sum_k\frac1{k!}\sum_{\langle yy'\rangle}(A_{xy}(k)-A_{xy'}(k))^2$ for that tag. We keep one of the two tags and drop the other squares.

Together, with $\nabla_y$ acting on the tag,
$$\langle q,Mq\rangle\le(\Gamma+\delta)\langle q,q\rangle-\sum_{xy}\langle A_{xy},\tilde H_{N-1}A_{xy}\rangle-\sum_x\langle F_x,\tilde H_NF_x\rangle+2U\sum_x\|A_{xx}\|^2-t\sum_x\|\nabla_yA_{x\cdot}\|^2 .$$
Inequality (3) at the point $y=x$, for fixed $x$ and $k$, gives $t\sum_x\|\nabla_yA_{x\cdot}\|^2\ge\frac tC\sum_x\|A_{xx}\|^2-\frac tV\sum_{xy}\|A_{xy}\|^2$. Since $2U\le t/2C$, the terms on the diagonal are at most $-\frac t{2C}\sum_x\|A_{xx}\|^2$. Use $\tilde H_{N-1}\ge E_{N-1}$ on $A$ and $\tilde H_N\ge E_{N-1}+\mu_N$ on $F$. ∎

The two tags move freely with respect to each other, except for an on-site attraction of strength $2U$. In three dimensions a weak attraction does not bind, and this is what (3) and $4UC\le t$ express.

**Lemma 6.** $\sum_{k<K}\theta^{-k}\langle Q_0,Q_k\rangle\le V\theta/c$ for every $K$.

*Proof.* Let $w=\sum_{k<K}\theta^{-k}Q_k\ge0$ and $s=\langle Q_0,w\rangle$. Then $w\le Q_0+\theta^{-1}Mw$ pointwise, so $\langle w,w\rangle\le s+\theta^{-1}\langle w,Mw\rangle\le s+\langle w,w\rangle-\frac c\theta\mathrm{Diag}(w)$ and $\mathrm{Diag}(w)\le\theta s/c$. Also $s=\sum_n\frac1{n!}\sum_xn_xa(n,x)w(n,x,x)\le\sqrt{V\,\mathrm{Diag}(w)}$, because $n_x\le n_x^2$. Hence $s^2\le V\theta s/c$. ∎

## 6. Conclusion

Let $\lambda=\Gamma-E_{N+1}$. Divide (5) by $(\lambda\theta)^k$, sum over $k<K$ and use Lemma 6:
$$\sum_{k<K}\Bigl(\frac{X^2}{\lambda\theta}\Bigr)^k\le(1+n_0)\frac\theta c\quad\text{for all }K .$$
So $X^2<\lambda\theta$ and $c\lambda\le(1+n_0)(\lambda\theta-X^2)$. Expanding,
$$\lambda\theta-X^2=\Gamma\bigl(2E_N-E_{N+1}-E_{N-1}\bigr)+\Gamma\Bigl(\frac tV+\delta\Bigr)+O(1)\le\Gamma\Bigl(\frac tV+\delta\Bigr)+O(1)$$
by Lemma 1. Divide by $\Gamma$, let $\Gamma\to\infty$ at fixed $L$, then $\delta\to0$. The result is $c\le(1+n_0)\,t/V$, which is (1). ∎

## 7. Discussion

**Dimension.** For $d\le2$ the constant in (3) grows with $L$ (like $\log L$ for $d=2$, like $L$ for $d=1$), so $4UC\le t$ fails for large $L$ at fixed $U/t$. In $d=1$ this must happen, since there is no condensation. In $d=2$ it is a limit of the method: ground-state condensation is expected there.

**Mott phase and $U=0$.** At small $t/U$ the hypothesis $4UC\le t$ fails, and the attraction $2U$ is too strong for Lemma 5. There is no conflict with $n_0=O(1)$ in the insulator. At $U=0$ all $\mu_N$ vanish and (1) is empty, although the free gas is fully condensed. For small $U/t$ the bound on the density is only $U/12t$.

**Comparison with reflection positivity.** The proofs of Dyson, Lieb and Simon and of Kennedy, Lieb and Shastry need reflection positivity, which is available for hard-core bosons at half filling through particle-hole symmetry. They bound all modes $k\ne0$ from above and use a sum rule. Here there is no infrared bound, no sum rule and no symmetry between particles and holes. The condensate is bounded from below directly, by adding a particle and estimating a second moment over its position. The ingredients are positivity of the path weights, convexity of $E_N$, and absence of a bound state for a weak attraction in three dimensions. Second-moment comparisons of path measures also occur in recent preprints on dilute gases (OpenAI, September 2026; Goel, hexagon preprint 2612.04104). What appears different here is the exact quadratic form of the two-tag operator and its use together with Lemma 1. This comparison rests on the descriptions in the project files; no literature search was made for this text.

**What an expert would ask.**
1. Lemma 1 for all $U\ge0$ and on every graph: is it known, and is the sign argument complete? (It is written out above and proved in Lean.)
2. Order of limits: $\Gamma\to\infty$ is taken at fixed $L$, and (1) has no remainder that depends on $L$.
3. Why the density bound is so small, of order $U/t$ and at most $8\cdot10^{-6}$ in the range covered. Bogoliubov theory predicts a fraction close to 1.
4. Relation to the older claim by Sankovich for the same regime (arXiv:1806.01241).
5. The result concerns $\langle b_0^\dagger b_0\rangle/V$ in canonical ground states. Symmetry breaking with a source field, superfluidity and positive temperature are not treated.

**Constant (paper remark, not in Lean).** Keeping the gradients of both tags and using the lattice Green function $G(0)=0.2527$ in (3), with a separate constant for the zero mode, replaces the condition by $U/t<1/G(0)$, i.e. $t/U>0.253$. Monte Carlo puts the transition at $0.034$.

**Extensions.**
- *Other fillings.* (1) holds for every $N\ge1$. Lemmas 1 and 3 give $\mu_N\ge\min(t/2,U/36)(6-3V/N)$, so the same proof covers any fixed filling above $1/2$ with the same condition on $t/U$. Lower fillings need another lower bound on $E_N/N$. The Lean statement is for filling 1.
- *Other lattices (conjecture).* The argument should work on periodic lattices in $d\ge3$ with positive symmetric hopping, since it uses the graph only through (3) and the energy bound.
- *Continuum or longer range (conjecture, not immediate).* The term $-Uk_x$ on $F_x$ was absorbed through the on-site exchange identity $F_x(k+\delta_x)=A_{xx}(k)$. This has no direct analogue for a potential of positive range, so a new idea is needed there.
