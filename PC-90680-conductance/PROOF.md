# Universal conductance fluctuations for the disordered-wire diffusion of an Anderson strip

This is a human-readable version of the Lean proof `ucf_strip_both`. Lean names are in brackets. The Lean text works with products of $n$ random slabs and with $2N\times2N$ matrices. Here we use the stochastic differential equation and $N\times N$ matrices, and Section 8 gives the dictionary.

## 1. Result

Fix $E\ne0$, $h_1,h_2>0$ with $|E|+2h_1+2h_2<2$. Channel $\nu\in\{0,\dots,N-1\}$ has phase $\theta_\nu=\gamma+2\pi\nu/N$, speed $|v_\nu|$ with $v_\nu^2=4(1+h_2^2+2h_2\cos\theta_\nu)-(E-2h_1\cos\theta_\nu)^2>0$, and weight $w_\nu=1/|v_\nu|$. The transfer matrix solves the Itô equation

$$dM=dL\,M,\quad M(0)=1,\qquad dL=\begin{pmatrix}da&db\\db^*&da'\end{pmatrix},\qquad \mathbb E|da_{\mu\nu}|^2=\mathbb E|da'_{\mu\nu}|^2=\mathbb E|db_{\mu\nu}|^2=\frac{w_\mu w_\nu}N\,ds ,$$

with $a,a'$ anti-Hermitian and one common real Brownian motion on their diagonals.

* **Zero field** ($\beta=1$, $\gamma=0$): $a'=\bar a$ and $b=b^T$.
* **Field** ($\beta=2$, $\gamma=\pi/2N$): $a,a',b$ are independent apart from the common diagonal, which has opposite signs in $a$ and $a'$.

The conductance is $g=\mathrm{Tr}(M_{++}M_{++}^*)^{-1}$.

**Theorem.** For every $s>0$ the limit $F(s)=\lim_{N\to\infty}\mathrm{Var}\,g(s)$ exists, and $\lim_{s\to\infty}F(s)=\dfrac{2}{15\beta}$.

This is Conjecture 2 of Bachmann, Butz and De Roeck (arXiv:1204.0823), read for their fixed-hopping process of Proposition 9.

**Notation.** $\langle A\rangle=\frac1N\mathrm{Tr}A$; $W=\mathrm{diag}(w_\nu)$; $\bar w=\langle W\rangle$. Real functions $a,b,d,\dots$ on the circle also denote the diagonal matrices of their values at $\theta_\nu$. Channel averages converge to integrals over $\theta$ [`riemann_angle`], also with the shift $\gamma=\pi/2N$. There are constants $0<w_0\le w\le w_1$ [`wt_bounds`]. A rescaling of $s$ gives $w_1=1$.

## 2. The reflection matrix

Let $R=M_{-+}M_{++}^{-1}$ and $T=1-R^*R$. Flux conservation gives $\|R\|\le1$, $T=(M_{++}M_{++}^*)^{-1}$ and

$$g=N-\mathrm{Tr}\,RR^* .\tag{1}$$

Itô's formula for $R$ gives a closed equation with $R(0)=0$:

$$dR=db^*+da'R-R\,da-R\,db\,R-\bar w(WR+RW)\,ds .\tag{2}$$

For $\beta=2$ the drift is exact up to terms of relative size $1/N$ from the common diagonal. For $\beta=1$ the time-reversed pairings add further terms of the same size. For $\beta=1$, $R$ is symmetric. [`conductance_eq`, `Gen`, `gen_stripOrthogonal`, `gen_stripUnitary`]

The leading covariances are $\mathbb E[db\,A\,db^*]=W\langle WA\rangle ds$ and $\mathbb E[da\,A\,da]=-W\langle WA\rangle ds$.

**The observables.** For functions $a,b$ on the circle put

$$f_{a,b}=\mathrm{Tr}(a\,R\,b\,R^*),\qquad g=N-f_{1,1}.$$

By (2), with $\kappa(a)=\langle wa\rangle+\langle aRWR^*\rangle$ (and the mirror expression for the other slot),

$$\mathcal Lf_{a,b}=N\,\kappa(a)\,\kappa(b)-2\bar w\,\bigl(f_{wa,b}+f_{a,wb}\bigr)+\text{err}.\tag{3}$$

Indeed $\mathbb E[dR\,b\,dR^*]=(W+RWR^*)(\langle wb\rangle+\langle WRbR^*\rangle)\,ds$, from the four terms with $db^*,\,da',\,da,\,R\,db\,R$.

**This is the key point.** The first term of (3) is a product of two functionals of the same family, because $N\kappa(a)=N\langle wa\rangle+f_{a,w}$. No longer words appear. This uses no isotropy.

## 3. Law of large numbers

Consider words $u=\frac1N\mathrm{Tr}(d_1R\,d_2R^*d_3R\cdots)$ with diagonal decorations $\|d_i\|\le1$.

**Generator** [`LW_eq`, `errW_norm_le`]. $\mathcal L(Nu)=N\,G(\text{normalised words})+\text{err}(u)$. Here $G$ is quadratic and involves only words with at most as many letters $R,R^*$ as $u$. The error is bounded by a constant that depends only on the number of letters.

**Fourth moments** [`FM`]. For all $m,s$ there is $C$ such that for all $N$, $t\le s$ and words with at most $m$ letters, $\mathbb E|Nu-\mathbb E Nu|^4\le C$.

*Proof.* Let $V(t)$ be the supremum of the left side over these words. Write $\delta A=A-\mathbb EA$. Itô's formula produces $4\,\mathbb E[|\delta(Nu)|^3|\delta\mathcal L(Nu)|]$ and $C\,\mathbb E[|\delta (Nu)|^2\,\Gamma(Nu)]$. In $\mathcal L(Nu)$ a product $N\,xy$ of bounded normalised words fluctuates by at most $C(|\delta(Nx)|+|\delta(Ny)|)$ plus an expectation of the same type. The carré du champ $\Gamma(Nu)$ is $O(1)$: the noise covariance is $O(1/N)$ and the gradient is a matrix of norm $O(1)$, with squared Hilbert-Schmidt norm $O(N)$. Hence $V'\le AV+B$ with $A,B$ independent of $N$, and $V(0)=0$. Gronwall's lemma closes the bound, because $G$ does not increase the number of letters. $\square$

So normalised words have variance $O(N^{-2})$ and expectations of products factorise. Along any subsequence the expectations converge to functionals $\varphi_t$ with $\varphi_t'=G(\varphi_t)$. $G$ is Lipschitz on bounded families with at most $m$ letters, so the solution with the given initial data is unique, and the limit exists [`Model.limState`, `Model.phi_indep`]. The exchange of the two halves of the channels (that is, $R\leftrightarrow R^*$) preserves equation and data, so $\varphi_t$ is symmetric [`LimState.swap`].

**Limit equations** [`LimState.sys2`]. Put

$$\ell_t(d)=\varphi_t(dT),\quad \kappa_t(d)=\langle wd\rangle+\varphi_t(wRdR^*),\quad \Theta_t(d,e)=\varphi_t(dTeT),\quad \mathcal K_td=w\,(\kappa_t(d)-2\bar w\,d).$$

Write $x=\ell(w)$, $y=\ell(1)$, $y_2=\Theta(1,1)$, $y_3=\varphi(T^3)$, $x_2=\Theta(w,1)$, $x_3=\varphi(wT^3)$. Then $\kappa_t(1)=2\bar w-x$ and

$$\ell'(d)=x\,\kappa(d)-2\bar w\,\ell(wd),\qquad y'=-x^2,\tag{4}$$
$$\Theta'(d,e)=\Theta(\mathcal Kd,e)+\Theta(d,\mathcal Ke)+\rho(d,e),\qquad|\rho(d,e)|\le C\|d\|\|e\|\,y^2,\tag{5}$$
$$y_2'=2x^2-4x\,x_2,\qquad y_3'=6x\,x_2-6x\,x_3-3x_2^2 .\tag{6}$$

Explicitly $\rho=x\,[2\ell(wde)+\varphi(dR^*WReT)+\varphi(dTeR^*WR)]-2\ell(wd)\ell(we)$. It is quadratic in $T$ because $T\ge0$ gives $|\varphi(AT)|\le\|A\|y$.

## 4. The covariance solves a closed linear equation

Let $c_t(a,b;d,e)=\lim_N\mathrm{Cov}(f_{a,b},f_{d,e})$ at length $t$. By (1), $F(s)=c_s(1,1;1,1)$.

**Proposition** [`Model.sys3`, `Sys3.unique`, `Model.covL_indep`]. The limit exists, $c_0=0$, and

$$c_t'=c_t(\mathcal K_ta,b;d,e)+c_t(a,\mathcal K_tb;d,e)+c_t(a,b;\mathcal K_td,e)+c_t(a,b;d,\mathcal K_te)+\gamma_t(a,b;d,e),\tag{7}$$

where $\gamma_t$ is the limit of the carré du champ $\Gamma(f_{a,b},f_{d,e})$, a combination of the functionals $\varphi_t$ on words with at most six letters.

*Proof.* Itô's product rule gives $\frac{d}{dt}\mathrm{Cov}(f,f')=\mathrm{Cov}(\mathcal Lf,f')+\mathrm{Cov}(f,\mathcal Lf')+\mathbb E\,\Gamma(f,f')$. Insert (3).

*Main term.* $N\kappa(a)\kappa(b)$ with $\kappa=\bar\kappa+\delta\kappa$ gives $\bar\kappa(a)\,\delta f_{w,b}+\bar\kappa(b)\,\delta f_{a,w}+N\,\delta\kappa(a)\,\delta\kappa(b)$. The last term is $N^{-1}$ times a product of two fluctuations of size $O(1)$. By the fourth-moment bound its covariance with $f'$ is $O(1/N)$. The linear terms and the term with $-2\bar w$ in (3) give $c(\mathcal Ka,b;\cdot)+c(a,\mathcal Kb;\cdot)$.

*Error term.* We need $\mathrm{Var}(\text{err})\to0$, not only boundedness. The error consists of [`errW_var`]:

1. normalised words, whose variance is $O(N^{-2})$. For $\beta=1$ the time-reversed pairing produces $\frac1N\sum_{ij}w_iw_jA_{ji'}B_{j'i}$, where $i'$ is the time-reversed channel. Since $R=R^T$, a transposed word is again a word (read backwards), and this is $\frac1N\mathrm{Tr}$ of one word;
2. diagonal sums $\frac1N\sum_iw_i^2A_{ii}B_{ii}$. Averaging over random signs $\varepsilon$ gives $\sum_i\mathrm{Var}A_{ii}=\mathbb E_\varepsilon\mathrm{Var}\,\mathrm{Tr}(\varepsilon A)\le C$ [`diag_bound`], so the variance is $O(1/N)$;
3. for $\beta=1$, sums over entries $A_{ii'}$ linking time-reversed channels. A second-moment Gronwall estimate gives $\mathbb E\sum_i|A_{ii'}|^2\le C$ [`J_moment`, `cross_bound`].

Hence $\mathrm{Var}(\text{err})\le C/N$ and $|\mathrm{Cov}(\text{err},f')|\le CN^{-1/2}$ [`cov_LW`]. The products in $\mathbb E\,\Gamma$ converge by Section 3. Equation (7) is linear with bounded coefficients, so its bounded solution is unique, and the limit does not depend on the subsequence. $\square$

**The source.** The $da,da'$ terms cancel in $df_{1,1}$, and (2) gives $df_{1,1}=2\,\mathrm{Re}\,\mathrm{Tr}(db\,RT)+(\cdots)ds$. For $\beta=2$, $\mathbb E|\mathrm{Tr}(bA)|^2=\langle wAwA^*\rangle$. For $\beta=1$, $b$ and $RT$ are symmetric, which doubles this. Hence [`gam0_one_one`, `gam_ones`]

$$\gamma_t(1,1;1,1)=\tfrac4\beta\,q_t,\qquad q_t=\varphi_t(wRTwTR^*).\tag{8}$$

In general $\gamma^{\beta=1}(a,b;d,e)=\gamma^{\beta=2}(a,b;d,e)+\gamma^{\beta=2}(a,b;e,d)$ [`gamma_two_letter`], which reflects $f_{d,e}=f_{e,d}$ for symmetric $R$. We also need $|\gamma(a,b;1,1)|\le C\|a\|\|b\|y$, true because the factor $RT$ contains $T$, and $|\gamma|\le C\|a\|\|b\|\|d\|\|e\|$.

**Duhamel formula.** Let $p$ solve backwards $p_t'=-\mathcal K_tp_t$, $p_s=1$. Then

$$F(s)=\int_0^s\gamma_t(p_t,p_t;p_t,p_t)\,dt .\tag{9}$$

For $\beta=1$ the source with four equal arguments is twice that for $\beta=2$, while $\varphi_t$ and $p_t$ are the same. So $F^{\beta=1}(s)=2F^{\beta=2}(s)$ for every $s$. (This remark is not stated in Lean.)

## 5. Long wires: the channel is forgotten

By (4) and $w_0y\le x\le w_1y$, the function $\theta_t:=1/y_t$ satisfies $\theta'=\omega_t^2$ with $\omega_t=x_t/y_t\in[w_0,w_1]$. So $\theta_t$ grows linearly.

**Conservation.** (4) gives $\frac d{dt}\ell_t(p_t)=0$, so $\ell_t(p_t)=y_s$. If $p_t$ were constant in the channel, it would equal $\pi_t=\theta_t/\theta_s$.

**Lemma 1** [`Ana.contraction_one`]. $\|p_t-\pi_t\|_\infty\le C/\theta_s$ for all $t\le s$, with $C=C(w_0,w_1)$.

*Proof.* In reversed time, $p$ relaxes at each channel with rate $2\bar w\,w\ge2w_0^2$ towards one common number $\kappa_t(p)/2\bar w$. This number is an average of $p$ up to a relative defect $x_t/2\bar w=O(y_t)$, since $\kappa_t(1)=2\bar w-x_t$. So the oscillation contracts exponentially with source $O(y_t\,\pi_t)=O(1/\theta_s)$. The feedback $O(y_t)\,\mathrm{osc}$ matters only on a bounded initial interval. Finally $\ell_t(p_t-\pi_t)=0$ turns the oscillation bound into the claim. $\square$

**Lemma 2** [`main_iso`, `main_step2`]. For every $\varepsilon>0$ there is $A$ such that, for all $t$,
$$|x_2-\omega y_2|,\quad|x_3-\omega y_3|,\quad|q-\omega^2(y_2-y_3)|\ \le\ \varepsilon y+Ay^2 .$$

*Proof.* Apply (5) on $[t-L,t]$ to $u=w-\omega_t$, transported backwards. Since $\ell_t(u)=0$, the contraction makes the transported function at most $Ce^{-\lambda L}+Cy$ in size, so $\Theta_t(u,u)\le Ce^{-2\lambda L}y+C_Ly^2$. Take $L$ large; for $t<L$, $y$ is bounded below and the claim is trivial. Cauchy-Schwarz for the positive form $\Theta$ and for $\varphi$ gives $|x_2-\omega y_2|^2\le\Theta(u,u)\,y$, $|x_3-\omega y_3|^2\le\Theta(u,u)\,y$ and $|q-\omega^2(y_2-y_3)|\le2\omega\sqrt{\Theta(u,u)\,y}+\Theta(u,u)$. $\square$

## 6. The constant

Use $\theta$ as time, $d\theta=\omega^2dt$. By (6) and Lemma 2, up to errors that vanish relative to $1/\theta^2$,

$$\frac{dy_2}{d\theta}=\frac2{\theta^2}-\frac4\theta y_2,\qquad \frac{dy_3}{d\theta}=\frac6\theta y_2-\frac6\theta y_3-3y_2^2 .$$

Hence $(\theta^4y_2)'\simeq2\theta^2$ and $y_2\simeq\frac2{3\theta}$. Then $(\theta^6y_3)'\simeq(4-\frac43)\theta^4$ and $y_3\simeq\frac8{15\theta}$ [`main_y2`, `main_y3`]. These are the moments of the classical bimodal density of transmission eigenvalues, $\int T^k\frac{dT}{2T\sqrt{1-T}}=1,\frac23,\frac8{15}$. Therefore [`main_q`]

$$q_t\simeq\omega_t^2\,\Bigl(\frac23-\frac8{15}\Bigr)\frac1{\theta_t}=\frac2{15}\,\frac{\omega_t^2}{\theta_t}.$$

Expand (9) around $p_t=\pi_t$. By Lemma 1 and the bounds on $\gamma$, the terms linear in $p_t-\pi_t$ contribute at most $C\theta_s^{-1}\int\pi_t^3y_t\,dt=O(1/\theta_s)$, and the others at most $C\theta_s^{-2}s=O(1/\theta_s)$. What remains is [`main_gam_expand`, `main_final_step`, `Ana.main`]

$$F(s)=\frac4\beta\int_0^s\pi_t^4\,q_t\,dt+o(1)=\frac4\beta\cdot\frac2{15}\int_0^1x^4\,\frac{dx}x+o(1)=\frac4\beta\cdot\frac2{15}\cdot\frac14=\frac{2}{15\beta}.\qquad\blacksquare$$

The velocities enter only through $\omega_t^2$, which disappears with the change of variable $x=\theta_t/\theta_s$. This is why the constant is universal.

## 7. Checks

**Constant weight.** For $w\equiv1$ all functions stay constant and (4)-(9) can be solved with $u=1+t$:

$$y=\frac1u,\quad y_2=\frac2{3u}+\frac1{3u^4},\quad y_3=\frac8{15u}+\frac1{3u^4}+\frac1{3u^7}-\frac1{5u^6},\quad F(s)=\frac{2}{15\beta}\Bigl(1-\frac{1+6s}{(1+s)^6}\Bigr).$$

This is the Mello-Stone formula ($\beta=1$; Beenakker's review, Eqs. 3.27-3.35) and the theorem of Wang and Wolfs ($\beta=2$, arXiv:2610.27532). Here it follows for the strip process with equal speeds, on paper only. The ideal ensemble differs from this process by $1/N$ corrections in some variances and in the diagonal of $a$, so it is not literally covered.

**Numerical solution for the strip** (floating point, evidence only; `work/num/limit.py`, written by the verifier from the formulas above). Length $s$ is in mean free paths, so the raw length is $s/\bar w^2$. The table gives $F(s)$ for $\beta=1$; the value for $\beta=2$ is half of it. The circle is replaced by 3 or 4 Gauss nodes (4 nodes for $s\le4$, 3 for larger $s$), which changes values at $s=4$ by at most $3\cdot10^{-4}$.

| $(E,h_1,h_2)$ | $s=1$ | $2$ | $4$ | $8$ | $16$ | $48$ |
| --- | --- | --- | --- | --- | --- | --- |
| (0.7, 0.35, 0.2) | 0.1072 | 0.1236 | 0.1308 | 0.13284 | 0.13325 | 0.133330 |
| (0.1, 0.6, 0.3) | 0.1031 | 0.1217 | 0.1303 | 0.13280 | 0.13325 | 0.133330 |
| (1.2, 0.05, 0.3) | 0.1008 | 0.1193 | 0.1292 | 0.13250 | 0.13319 | 0.133327 |
| $w\equiv1$ (exact) | 0.1188 | 0.1310 | 0.1331 | 0.13332 | 0.13333 | 0.133333 |

The profile depends on the parameters and the limit $2/15=0.133333$ does not. The distance to the limit falls roughly like $s^{-3}$ (observed, not proved). At $s=4$ the prediction 0.1308 agrees with the Monte Carlo extrapolation $0.1284\pm0.0021$.

## 8. Dictionary and discretisation

Lean uses the Hermitian contraction $Q=1-2(1+MM^*)^{-1}=\begin{pmatrix}0&R^*\\R&0\end{pmatrix}$ [`Qm`]. Then $g=N-\frac12\mathrm{Tr}\,Q^2$, $T\oplus\tilde T=1-Q^2$ with $\tilde T=1-RR^*$, and words are lists of letters $Q$ and diagonal matrices.

The wire is $\prod_j\exp(\sqrt{s/n}\,X_j)$ with independent Gaussian $X_j$. One slab changes $\mathbb Ef$ by $\frac sn\mathbb E\mathcal Lf+O((s/n)^{3/2})$ with a constant depending on $N$ [`EV_step`]. Since $n\to\infty$ first, the sum of these errors vanishes at fixed $N$. All limits are taken along an ultrafilter finer than "$N$ large, then $n$ large depending on $N$", and independence of the ultrafilter gives the iterated limit [`iter_lim_of_ultrafilter`, `Model.universal`].

## 9. What is new, and what is not shown

**Ingredients that are standard.** Riccati equation for $R$, moment generators, Gronwall bounds, the drift of $g$, and the constant $\frac2{15\beta}$ with the bimodal density.

**The new steps** (as far as this verification can judge; the literature search is separate).
1. The covariance of the quadratic functionals $f_{a,b}$ closes by itself. Its source needs only the law of large numbers. No hierarchy of fluctuation equations and no expansion in $1/N$ with remainder appears.
2. This works without isotropy, where the transmission eigenvalues satisfy no closed equation.
3. The large-$s$ analysis reduces to a scattering process with killing whose memory of the channel is lost at a uniform rate.

**Questions an expert would ask.**
* *Is this the Anderson model?* The theorem concerns the limit $\lambda\to0$ of the strip Hamiltonian at fixed $N$. That limit is Proposition 9 of Bachmann, Butz and De Roeck, for non-resonant wave numbers. The combination gives the conjecture for the Hamiltonian in the order $\lambda\to0$, $N\to\infty$, $s\to\infty$, for parameters that are non-resonant for all large $N$. Resonant parameters exist: if $E=2h_1\cos\theta_\nu$ for some channel, then $k_\nu^+-k_\nu^-=\pm\pi$ and $2(k_\nu^+-k_\nu^-)=0$ modulo $2\pi$. For $E=2h_1$, $\gamma=0$ this happens at every $N$. The theorem on the diffusion covers these parameters, but Proposition 9 does not apply there. The combination is not in Lean.
* *Exponential products or an SDE?* $\mathbb E[X^2]=0$ for both ensembles, so Itô and Stratonovich forms agree and the products converge in law to the SDE (Stroock-Varadhan). $g$ is bounded and continuous on the group, so its variance converges. This step is on paper.
* *Why does the time-reversed channel not spoil the closure at $\beta=1$?* It changes the drift of $f$ only by $O(1)$ with variance $O(1/N)$. This moves $\mathbb Eg$ by $O(1)$ (weak localisation) but not the leading covariance.
* *Why is there no localisation?* $N\to\infty$ at fixed $s$, so $s/N\to0$.

**Not shown.** A joint limit such as $1\ll s\ll N$; any rate in $N$ or $s$; the localised regime $s\gtrsim N$; higher cumulants or a Gaussian limit law; the weak-localisation correction to the mean; the ideal orthogonal ensemble in Lean; fixed disorder $\lambda>0$ or a direct theorem for the Hamiltonian; other transverse geometries.
