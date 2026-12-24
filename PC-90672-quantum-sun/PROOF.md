# Poisson level statistics of the Quantum Sun model for every coupling below $1/\sqrt2$

Names in `code` are lemmas in `Solution.lean` (namespace `QS`). Constants are not optimised.

## 1. Result

The bath has $n_B\ge1$ spins and a fixed Hermitian $H_B$ on $\mathbb C^{2^{n_B}}$. With $n=n_B+m$,
$$H_m=H_B+\sum_{i=1}^m\bigl(h_iZ_i+\alpha^ig_iX_1X_i\bigr),\qquad h_i,g_i\ \text{i.i.d. uniform on }[-\tfrac12,\tfrac12],\qquad w_n=2^{-n}\sqrt{2\pi n/12}.$$
$X_1$ acts on the first bath spin. $H_B$ is *admissible* if its eigenvalues $e_a$ are distinct and $e_a+e_b\ne0$ for all $a,b$, including $a=b$.

**Theorem** (`poisson_of_lt`, `target`). If $\alpha\ge0$, $2\alpha^2<1$ and $H_B$ is admissible, then for every continuous $\varphi\ge0$ with compact support
$$\lim_{m\to\infty}\mathbb E\,e^{-\sum_j\varphi(E_j/w_n)}=\exp\Bigl(-\int(1-e^{-\varphi(x)})dx\Bigr).$$
This is the Laplace functional of the Poisson process of intensity 1, so the eigenvalue process at energy zero converges to it in law.

**Notation.** Cut the chain as $m=r+K$. $H_r$ has levels $E_a$, $a\in\iota$, $|\iota|=2^{n_B+r}$. The last $K$ fields are $h=(h_s)$, and $S_\sigma(h)=\sum_s\sigma_sh_s$ for $\sigma\in\{\pm1\}^K$. The *decoupled levels* are $E_a+S_\sigma(h)$, obtained by setting the last $K$ couplings to zero. In the eigenbasis of $H_r$,
$$H_m\cong D+M,\quad D=\operatorname{diag}(E_a+S_\sigma),\quad M_{(a,\sigma),(b,\tau)}=\tilde X_{ab}\,v_s\ \text{if }\tau=\sigma\text{ flipped at }s,\ \text{else }0,\tag{1}$$
where $|v_s|\le\delta:=\alpha^r$ and $\tilde X$ is a Hermitian involution, so $\sum_b|\tilde X_{ab}|^2=1$ (`hamiltonian_split`, `blockH_diagonal`, `eig_transfer`, `row_sum_sq`). Nothing else about the matrix elements of $\tilde X$ is used. For $0<\eta\le1$ put $L(\eta)=3+2\log(1/\eta)$. Then $\int du/\max(|x+cu|,\eta)\le L(\eta)$ for $u$ uniform and $|c|\ge1$ (`lintegral_gk_le`).

**Plan.** (I) At a fixed energy the outer couplings do not change the number of levels below it. (II) Few pairs of levels of $H_r$ are much closer than the mean spacing. (III, IV) The decoupled levels are Poisson. (V) Transfer.

## 2. Part I: decoupling at a fixed energy

**Lemma 1** (`card_eigenvalues_lt_eq`). Let $D$ be real diagonal, $D+M$ Hermitian and $D_i\neq e$. If $\sum_{ij}\frac{|M_{ij}|^2}{|D_i-e||D_j-e|}<1$, then $D$ and $D+M$ have the same number of eigenvalues below $e$.

*Proof.* Take $e=0$. Then $D+M=|D|^{1/2}(\operatorname{sgn}D+N)|D|^{1/2}$ with $N=|D|^{-1/2}M|D|^{-1/2}$, and $\|N\|\le\|N\|_{HS}<1$. So $\operatorname{sgn}D+tN$ is invertible for $t\in[0,1]$, and its inertia is constant. Use Sylvester's law. ∎

**Proposition 2** (`decouple`). For $K\ge2$, fixed $E_a$, fixed $|v_s|\le\delta$, fixed $e$ and $\mathcal N=2^K|\iota|$,
$$P_h\bigl(\#\{\text{levels of }D+M<e\}\ne\#\{\text{levels of }D<e\}\bigr)\le\mathcal N\bigl(2\eta+2K\delta^2L(\eta)^2\bigr).$$

*Proof.* Each $D_p$ has a density at most 1, so $P(\exists p:|D_p-e|<\eta)\le2\eta\mathcal N$. Otherwise, by Lemma 1 and Markov's inequality, the probability is at most
$$\sum_{p}\sum_{b,s}|\tilde X_{ab}|^2\delta^2\;\mathbb E\frac1{\max(|D_{a\sigma}-e|,\eta)\max(|D_{b,\sigma^{(s)}}-e|,\eta)}.$$
The two entries depend on $h_s$ with opposite signs and on some $h_t$, $t\ne s$, with the same sign. They are independent enough for the mean to be at most $2L(\eta)^2$ (`pair_bound`). The sum over $b$ gives 1. ∎

**Why $1/\sqrt2$.** Here $\mathcal N=2^n$, $\delta=\alpha^r$, $\eta=4^{-n}$, so the bound is of order $2^n\alpha^{2r}n^3=(2\alpha^2)^r2^Kn^3$ up to a constant. If $K=\lfloor m/q\rfloor$ with $2(2\alpha^2)^{q-1}<1$ it tends to 0 (`bad_small`). A norm bound (Weyl) would need $\alpha^r\ll2^{-n}$, i.e. $\alpha<\frac12$. The gain is that the coupling enters through a sum of squares, and each row of $\tilde X$ has square sum 1 spread over $2^r$ possible partners.

## 3. Part II: close pairs are rare

This is the main step. For $\kappa>0$ put $d_\kappa(x)=\sqrt{x^2+\kappa^2}$. For a Hermitian $N\times N$ matrix $A$ with levels $L_j$ define the **deficit**
$$\mathcal D_\kappa(A)=\sum_{j\ne k}\log\frac{d_\kappa(L_j-L_k)}{|L_j-L_k|}\in[0,\infty].$$
Pairs much closer than $\kappa$ contribute a large logarithm and distant pairs almost nothing. $\mathcal D_\kappa$ is increasing in $\kappa$ and finite iff the spectrum is simple.

**3.1 A polynomial.** Let $\operatorname{ad}_A=A\otimes1-1\otimes A$, whose eigenvalues are $L_j-L_k$. The coefficient $q(A)$ of $w^N$ in $\det(w+\operatorname{ad}_A)=\prod_{j,k}(w+L_j-L_k)$ is $\prod_{j\ne k}(L_j-L_k)$. So $q(z):=q(L+zW)$ is a polynomial in $z$ (`exists_coeff_poly`, `Dd_diagonal`, `Dd_hermitian`).

**3.2 Determinant bound** (`norm_det_diagonal_add_le`). If $M_{ii}=0$ and $d_i>0$, then
$$|\det(D+M)|\le\prod_id_i\exp\Bigl(\tfrac12\sum_i\bigl(\tfrac{|D_i|^2}{d_i^2}-1\bigr)+\tfrac12\sum_{ij}\tfrac{|M_{ij}|^2}{d_id_j}\Bigr).$$
Proof: for $Y=d^{-1/2}(D+M)d^{-1/2}$ the AM-GM inequality gives $|\det Y|^2\le(\|Y\|_{HS}^2/n)^n\le e^{\|Y\|_{HS}^2-n}$.

**3.3 Growth** (`coeff_growth`). Let $W$ have zero diagonal and $S_\kappa=\sum_{J,J'}\frac{|(\operatorname{ad}_W)_{JJ'}|^2}{d_\kappa(L_J)d_\kappa(L_{J'})}$, with $L_J=L_j-L_k$. Then for all $z\in\mathbb C$
$$|q(z)|\le\Bigl(\prod_{j\ne k}d_\kappa(L_j-L_k)\Bigr)e^{|z|^2S_\kappa/2}=|q(0)|\,e^{\mathcal D_\kappa(L)+|z|^2S_\kappa/2}.\tag{2}$$
Proof: use 3.2 with $D_J=w+L_J$, $|w|=\kappa$, $d_J=d_\kappa(L_J)$. The first sum is $\sum_J2L_J\operatorname{Re}w/d_J^2=0$, since $J=(j,k)$ and $(k,j)$ cancel. Cauchy's estimate on $|w|=\kappa$ divides by $\kappa^N$, which removes the $N$ diagonal factors $d_\kappa(0)=\kappa$. The degree of $q$, of order $4^r$, does not appear in (2).

The same bound at $w=i\kappa$ controls the numerator of the new deficit, because $\prod_Jd_\kappa(L'_J)=|\det(i\kappa+\operatorname{ad}_{L+W})|$ (`step_pointwise`):
$$\mathcal D_\kappa(L+W)\le\mathcal D_\kappa(L)+\tfrac12S_\kappa+\log^+\frac{|q(0)|}{|q(1)|}.\tag{3}$$

**3.4 Polynomials are rarely small** (`lemmaJ`). If $|q(z)|\le e^\Gamma|q(0)|$ for $|z|\le\rho$, $\rho\ge16$, $\Gamma>0$, then
$$K\int_1^{1+1/K}\log^+\frac{|q(0)|}{|q(s)|}\,ds\le\frac{32(1+\log K)}{\log\rho}\,\Gamma .$$
Proof: write $q(z)/q(0)=\prod(1-z/\zeta)$ and split the zeros at $|\zeta|=R=\sqrt\rho$. On $|z|=\rho$ each near factor is at least $R-1$ in modulus, so the far product is at most $e^\Gamma$ there and, by the maximum principle, inside. It equals 1 at 0, so the number of near zeros is at most $\Gamma/\log(R-1)\le4\Gamma/\log\rho$. For the far product, Borel-Carathéodory gives $\log^+$ at most $4\Gamma/(R-2)$ for $|s|\le2$. A near zero costs on average at most $\log4+\log K+2$. ∎

**3.5 From rays to the cube** (`cube_avg`). For $F\ge0$ on $[-\frac12,\frac12]^K$, $\mathbb E F(g)\le e\,\mathbb E_g\,K\int_1^{1+1/K}F(sg)ds$, because $g\mapsto sg$ maps the cube onto a larger cube with Jacobian at most $(1+1/K)^K\le e$.

By (2) and 3.4 with $\Gamma=\mathcal D_\kappa(L)+\frac12\rho^2\bar S+1$, then (3) and 3.5 (`step_g`),
$$\mathbb E_g\mathcal D_\kappa(L+W_g)\le(1+\varepsilon)\mathcal D_\kappa(L)+(1+\varepsilon\rho^2)\bar S+\varepsilon,\qquad\varepsilon=\frac{32e(1+\log K)}{\log\rho},\tag{4}$$
where $\bar S\ge S_\kappa$ is a bound uniform in the couplings. **The factor multiplying the old deficit is $1+\varepsilon$ and does not depend on $r$.**

**3.6 Averages over the new fields.** For $L=\{E_a+S_\sigma(h)\}$ and $\mathcal N=2^K|\iota|$:
- `lintegral_Dd_free`: $\mathbb E_h\mathcal D_\kappa(L)\le2^K\mathcal D_\kappa(E)+2\kappa\mathcal N^2$. Pairs with equal $\sigma$ keep their distance. For the others the distance contains $\pm2h_s$, and $\int\log\frac{d_\kappa(y)}{|y|}dy=\pi\kappa\le4\kappa$.
- `lintegral_Sbar`: $\mathbb E_h\bar S\le2K\delta^2\bigl(\mathcal N^2L(\kappa)^2+2\cdot2^KL(\kappa)\sum_{a,c}\frac1{\max(|E_a-E_c|,\kappa)}\bigr)$. The last sum comes from third levels with the same signs as one of the two coupled levels, where no new field helps.
- `sum_Gs_le`: at $\kappa=2^{-I}$ that sum is at most $|\iota|2^I+|\iota|^2+\sum_{i<I}8\cdot2^i\mathcal D_{2^{-i}}(E)$. So it is controlled by the deficits of $H_r$ at **larger** scales, and the recursion closes.

**3.7 Recursion** (`chain_step`, `Pcl_step`). Let $c_0$ be the dimension of the bath space, $N_r=c_02^r$, and
$$P(r,Q):\quad\mathbb E\,\mathcal D_{2^{-i}}(H_r)\le N_r\bigl(Q+4N_r2^{-i}\bigr)\ \text{ for all }i\ge0 .$$
Take $\rho=2^K$ in (4), $K\ge4$ and $\varepsilon\le\frac12$. For $i\le r+2K$ insert 3.6. The term with $\bar S$, divided by $N_{r+K}$, is at most a constant times $c_0K(1+r+2K)^2\alpha^{2r}2^r16^K(1+Q)$. For $i>r+2K$ use monotonicity in $\kappa$. Hence $P(r,Q)$ implies $P\bigl(r+K,(1+Q)(1+\theta)-1\bigr)$ with
$$\theta=\frac{32e(1+\log K)}{K\log2}+980\,c_0K(1+r+2K)^2(2\alpha^2)^r16^K+4c_02^{-K}.$$

**3.8 One $Q$ for all $r$** (`theta_small`, `deficit_bound`). Choose $q$ with $(2\alpha^2)^q<1/32$. To reach $R$, start from $R-K$ with $K=\lfloor R/(q+1)\rfloor$, so $r\ge qK$. The middle term is at most a polynomial in $K$ times $2^{-K}$, the first is $O(\log R/R)$, and $\theta\le1/\sqrt R$ for $R\ge R_1$. The lengths decrease geometrically, so $\sum1/\sqrt{R_i}$ converges with a bound independent of $R$. In Lean the induction hypothesis is $1+Q_R=Me^{-B/\sqrt R}$ with $B=8(q+1)$. The finitely many $R<R_1$ need only $\mathbb E\mathcal D_1(H_R)<\infty$, which follows from one application of (4) if $H_B$ has simple spectrum (`aD_ne_top`). **So $P(r,Q)$ holds for all $r$ with one $Q=Q(\alpha,H_B)$.**

Adding one spin at a time would give $\theta\sim C/r$ and a power of $r$. Blocks proportional to $r$ are needed.

**3.9 Sums as well as differences** (`chainH_dbl`, `near_chain`, `near_small`). Part IV also needs that $E_a+E_b$ is rarely small. In the second copy of $H_r\oplus(-H_r)$ flip all chain spins. Then $-h_iZ_i$ becomes $h_iZ_i$, and the operator is the same chain with bath $H_B\oplus(-H_B)$ and coupling operator $X_1\oplus(-X_1)$, still an involution. Its bath has simple spectrum exactly when $H_B$ is admissible. So 3.8 applies to the set $\{\pm E_a\}$. A pair at distance at most $2^{-(i+j)}$ adds at least $j/2$ to $\mathcal D_{2^{-i}}$. With $i=r$ and $j\to\infty$: for all $\rho',\epsilon>0$, if $K\ge cn$ and $n$ is large,
$$\mathbb E\,\#\{\text{pairs of }\{\pm E_a\}\text{ at distance}\le\rho'w_n\}\le\epsilon\,2^{n_B+r}.\tag{5}$$

## 4. Part III: density of states and pairs

Keep the last $j+1$ fields aside, $j$ fixed, and let $K_1=K-j-1$.

**Density** (`chE_chain`, `mean_dens`, `tendsto_dos`). By Weyl's inequality $\bigl|2^{-(n_B+r)}\sum_ae^{itE_a}-\prod_{s\le r}\cos(th_s)\bigr|\le C_0|t|$. Let $\varrho_\gamma(y)$ be the density of the levels $E_a+S_\rho(h')$, $\rho\in\{\pm1\}^{K_1}$, smoothed by a Gaussian of fixed width $\gamma$ and divided by its predicted value $2^{n_B+r+K_1}/\sqrt{2\pi n/12}$. Fourier inversion with $t=\tau/\sqrt n$, $\mathbb E\cos^2(th)=\frac12(1+\frac{\sin t}t)$ and $\mathbb E\cos(th)=\frac{\sin(t/2)}{t/2}$ show that the product of cosines tends to $e^{-\tau^2/24}$ in mean square. The bound $\mathbb E|\cos(th)|\le e^{-\min(t^2,4)/40}$ and the Gaussian factor give domination. So $\mathbb E|\varrho_\gamma(y)-1|\to0$ uniformly for $|y|\le j+2$. The smoothing width is macroscopic compared with $w_n$.

**Pairs** (`pair_anti`, `sum_choose_gp`, `pair_total`, `pl_pair`). If $\sigma,\tau$ differ at $M$ sites and agree at $M'$, both $\ge1$, then $S_\sigma\pm S_\tau$ are independent and $P(|x+S_\sigma|\le d,|y+S_\tau|\le d)\le C^2d^2/\sqrt{MM'}$. Summation over $M$ costs $\sum_M\binom{K_1}M(M(K_1-M+1))^{-1/2}\le3\cdot2^{K_1}/(K_1+1)$. Pairs with equal signs are counted by (5) and $P(|x+S_\sigma|\le d)\le Cd/\sqrt K$. For $d=Rw_n$ the mean number of pairs of levels of one group (defined below) in the window is at most $C/4^j$.

## 5. Part IV: Poisson limit of the decoupled levels

Let $f=1-e^{-\varphi}$, $\lambda=\int f$. Group the levels by the pair $\{\sigma,-\sigma\}$ of signs of the last $j+1$ fields. There are $2^j$ groups. The group of $\sigma$ has levels $e+S_\sigma(h)$ and $e-S_\sigma(h)$, with $e$ running over the remaining levels. With
$$B(x)=1-\prod_e\bigl(1-f(\tfrac{e+x}{w_n})\bigr)\bigl(1-f(\tfrac{e-x}{w_n})\bigr)\in[0,1],\qquad \text{Laplace functional}=\mathbb E\prod_\sigma(1-B(S_\sigma(h))).$$

1. *Bonferroni* (`bonferroni`, `bonf_int`). Truncating $\sum_k(-1)^k\Sigma_k$, $\Sigma_k=\sum_{|T|=k}\mathbb E\prod_{\sigma\in T}B(S_\sigma)$, at order $p$ costs at most $\Sigma_p$.
2. *Independent $T$* (`exists_dual`, `cube_shift`, `smooth_compare`). If the sign vectors in $T$ are linearly independent, choose dual vectors $\vartheta_\sigma$, $\vartheta_\sigma\cdot\tau=\delta_{\sigma\tau}$. The shift $h\to h+\sum x_\sigma\vartheta_\sigma$ moves each $S_\sigma$ by $x_\sigma$ alone and changes the mean of a $[0,1]$-valued function by at most the $\ell^1$ norm of the shift. So $B$ may be replaced by its Gaussian smoothing $B_\gamma$ at cost $D_j\gamma$.
3. *One group* (`smooth_Ff`, `pdata`). $B$ is at most the smooth count $\sum f$, and at least this count minus the number of pairs. By Part III, $\mathbb E(B_\gamma-\lambda2^{-j})^+\le e$ and $\mathbb E(\lambda2^{-j}-B_\gamma)^+\le C4^{-j}$, with $e\to0$ as first $n\to\infty$, then $\gamma\to0$ at fixed $j$. So for independent $T$ the correlation is $(\lambda2^{-j})^{|T|}$ up to these errors. After summation over $\binom{2^j}k$ sets the pair error is $O(2^{-j})$.
4. *Dependent $T$* (`gen_span`, `exists_core`, `card_nongen`, `card_Fn`). Call $T$ generic if every pattern in $\{\pm1\}^T$ occurs as a column. Generic sets are independent. Let $R$ be a basis of a nongeneric $T$. If $R$ were generic, a sign vector $\tau=\sum c_\sigma\sigma$ in its span would satisfy $\sum c_\sigma x_\sigma=\pm1$ for all $x\in\{\pm1\}^R$, so only one $c_\sigma\neq0$ and $\tau=\pm\sigma$, hence $T=R$, a contradiction. So $R$ is independent and nongeneric. There are at most $2^r(2^r-1)^{j+1}$ such $R$ with $r$ elements and a bounded number of $T$ for each. Since $B\le1$, their total is $O\bigl((2^r-1)^{j+1}2^{-jr}\bigr)\to0$.
5. *Limit* (`poisson_abs`, `PL`, `decoupled_poisson`). $\Sigma_k\to\lambda^k/k!$ and the functional tends to $\sum(-\lambda)^k/k!=e^{-\lambda}$. The order of choices is $p$, then $j$, then $\gamma$, then $n$.

## 6. Part V: assembly

Cut the support of $\varphi$ by a grid $x_0<\dots<x_M$ on which $\varphi$ varies by at most $\epsilon$ (`exists_grid`). If the counting functions of the coupled and decoupled levels agree at the $M+1$ energies $x_iw_n$, the two sums $\sum\varphi(\cdot/w_n)$ differ by at most $2\epsilon$ times the number of decoupled levels in the window (`grid_sum`). Its mean is bounded by $CR/\sqrt c$ (`window_numbers`). By Proposition 2 the exceptional probability is $M+1$ times a quantity tending to 0. So the Laplace functionals differ by $o(1)+C\epsilon$ (`compare_fixed`, `compare_laplace`). With $K=\lfloor m/q\rfloor$ and Section 5 the theorem follows. ∎

## 7. What appears new in the method

Novelty is being checked separately. The proof differs from De Roeck and Hannani (arXiv:2506.13511) as follows.
- **Second-order comparison of counting functions at a fixed energy** in place of Weyl's inequality and spectral patches. This gives the exponent $2\alpha^2$. No eigenvector is followed.
- **The global discriminant as an analytic object.** Bound (2) gives a growth rate that contains the deficit itself and not the degree, so a Cartan-type estimate is useful for all $4^r$ pairs at once and is not restricted to well-separated groups of levels.
- **A linear recursion for the mean deficit over all dyadic scales**, with blocks proportional to the length.
- **The doubled chain**, which gives the anti-degeneracy assumption a direct meaning.

Shared with the paper: comparison with a process in which the last fraction of couplings is removed, the use of the randomness of $g$ through a Cartan-type inequality, anticoncentration and combinatorics of sign vectors. The solver read the paper's outline of these ideas, so a write-up must cite it for them.

## 8. What an expert would question

1. *Is a mean bound on close pairs enough?* Yes. (5) is used only after summation, in 5.3. No bound on the smallest gap is obtained.
2. *Does it use thermalisation or matrix-element estimates?* No, only $\sum_b|\tilde X_{ab}|^2=1$. So it cannot distinguish baths.
3. *Finite size.* $q\sim\log32/\log(1/2\alpha^2)$ diverges at the threshold and the constants are very large. The theorem says nothing about sizes reached in numerics.
4. *Is $1/\sqrt2$ sharp?* Not shown, and it cannot hold for all admissible baths. If $H_B=c+bX_1$ with $n_B=1$ the model is a sum of commuting single-spin terms, and no transition is expected there.
5. *Role of the uniform law.* It enters in 3.5, in the shift in 5.2, and in explicit integrals. Other bounded smooth densities look routine but are not proved. Couplings $V_bV_i$ other than $X_1X_i$ are also not covered.

**Not shown.**
- Localization of eigenvectors for $\alpha\ge\frac12$. Poisson statistics at one energy does not imply it.
- Anything for $\alpha\ge1/\sqrt2$: no level repulsion, delocalization or failure of Poisson statistics.
- Energies that grow with $n$, for instance $E\sim\sqrt n$, joint statistics at several energies, almost sure statements and rates of convergence.

**Fixed nonzero energies.** $H_m-E$ is the same model with bath $H_B-E$. So the theorem holds at every fixed $E$ outside the finite set $\{(e_a+e_b)/2\}$, with the same $w_n$. This remark is ours and is not in the submission. See `VERIFY.md` for its Lean check.
