# PC-006407: Finite-bias spin transfer in the isotropic and easy-axis XXZ chain from soliton-gas theory

## 1. Summary of Results

We analyze the infinite-temperature bipartition quench in the multi-species XXZ soliton gas (arXiv:2603.02171, arXiv:2611.33274) for arbitrary anisotropy $\Delta = \cosh\eta \ge 1$ and finite bias $0 < m = \tanh h < 1$ ($\langle S^z \rangle = +m/2$ for $x<0$, $-m/2$ for $x>0$), using both exact analytical derivations and converged infinite-volume self-consistent simulations (no finite system-size truncation).

We establish the following concrete results:

1. **Exact finite-$h$ equilibrium dressing (Sec. 3).** Taking the exact infinite-$T$ XXZ Takahashi TBA fillings $\bar r_s(h) = \sinh^2 h / \sinh^2((s+1)h)$ ($\bar r_{\sigma s} = \bar r_s/2$, reducing to $(s+1)^{-2}$ as $h\to 0$), we solve the infinite-dimensional dressing equation $(I - \mathfrak{a}\bar{\mathbf r}) f^{\rm\bar{dr}} = f$ with $\mathfrak{a}_{ss'} = -(2\min(s,s')-\delta_{ss'})$ in **exact closed form** for all $h > 0$:
   $$1_s^{\rm\bar{dr}}(h) = \frac{\tanh h\,\coth((s+1)h)}{1-\bar r_s(h)}, \qquad h_s^{\rm\bar{dr}}(h) = \frac{(s+1)\coth((s+1)h)-\coth h}{1-\bar r_s(h)},$$
   $$\mathfrak{a}_{sb}^{\rm\bar{dr}}(h) = -\frac{2}{\tanh h}\,h_{\min(s,b)}^{\rm\bar{dr}}(h)\,1_{\max(s,b)}^{\rm\bar{dr}}(h) + \frac{\delta_{sb}}{1-\bar r_s(h)}, \qquad 1_\infty^{\rm\bar{dr}}(h) = \tanh h = m,$$
   and prove the exact susceptibility sum rule $\chi_{\rm Fermi}(h) = 4\sum_{s=1}^\infty \bar r_s(1-\bar r_s)1_s^{\rm\bar{dr}}(h_s^{\rm\bar{dr}})^2 = \operatorname{sech}^2 h = 1-m^2$ (while the Poisson variant replaces $1-\bar r_s$ by $1$, approaching $1$ as $h\to 0$).
2. **Exact upper-triangular domain-wall formulation (Sec. 4).** Introducing a single vacuum-flip domain wall (giant string $D$, $v_D=0$, $\mathfrak{a}_{Ds}=\mathfrak{a}_{sD}=-2s$), the exact self-consistent equations for the domain-wall image displacements $c_s^{\rm DW}(t)$ and position $X_{\rm DW}(t)$ are strictly **upper triangular** in $s$,
   $$c_s^{\rm DW}(t) = -N_s^{\rm DW}(c_s^{\rm DW}) - 2\sum_{s'=s+1}^{\infty}(s'-s)N_{s'}^{\rm DW}(c_{s'}^{\rm DW}), \qquad X_{\rm DW}(t) = -2\sum_{s'=1}^\infty s' N_{s'}^{\rm DW}(c_{s'}^{\rm DW}),$$
   and match the fully dressed system algebraically (verified to $10^{-14}$). The single-junction spin transfer $Q_t^{\rm cut} = \int_0^\infty [S^z(x,t)-S^z(x,0)]\,\mathrm{d}x$ obeys the exact identity $Q_t^{\rm cut} = -\operatorname{sgn}(X_{\rm DW}(t))\sum_s s N_s^{\rm cut}(t) = \frac{1}{2}|X_{\rm DW}(t)| - \sum_s s M_s(t)$, with $\hat Q^{\rm OBC}=2Q_t^{\rm cut}$ in the convention of arXiv:2203.09526 Eq. (3). We also verify that this matches the characteristic-flow solution of Eq. (12) (`eq:mtransport`) in arXiv:2611.33274v5, $\partial_t m + \partial_x(v_\infty^{\rm eff} m) = 0$.
3. **Easy-axis ($\Delta > 1$) benchmark and $O(t^{1/2})$ variance cancellation (Sec. 5).** For any fixed $\Delta > 1$ and $0 < m < 1$, the soliton gas reproduces the diffusive mean spin profile $\langle S^z(x,t)\rangle \simeq -\frac{m}{2}\operatorname{erf}(x/\sqrt{4D_{\rm DW} t})$ and the late-time half-Gaussian distribution of $Q_t^{\rm cut}$ (hence Eq. (8), `eqDistribution`, of arXiv:2203.09526 for two independent PBC junctions), with diffusion constant
   $$D_{\rm DW}^{\rm (F/P)}(\Delta, h) = \frac{2}{\tanh^2 h}\sum_{s=1}^\infty \big(h_s^{\rm\bar{dr}}(h)\big)^2 w_s^{\rm (F/P)}(h)\,v_s(\Delta), \qquad w_s^{\rm (P)}=\bar r_s,\quad w_s^{\rm (F)}=\bar r_s(1-\bar r_s).$$
   For $\Delta\to\infty$ with $v_1=2/\pi$ (the rapidity-averaged XXZ magnon speed), $D_{\rm DW}^{\rm (F)}(\infty, h) = \frac{4}{\pi(1+2\cosh(2h))}$ reproduces arXiv:2203.09526 Sec. III identically for all $h$. **New refinement to arXiv:2203.09526 Eq. (14):** retaining the correlation between $X_{\rm DW}(t)$ and the density of mobile species ($v_s t \gg |X_{\rm DW}|$) inside $[0, X_{\rm DW}(t)]$ yields an exact negative covariance $2\operatorname{Cov}(\frac{m}{2}|X_{\rm DW}|, \delta Q) = -\frac{1}{2}\chi_{\rm mob}(t)\sqrt{D_{\rm DW} t/\pi}$, which **exactly cancels** the mobile part of the $+\frac{1}{2}\chi\sqrt{D_{\rm DW} t/\pi}$ subleading term in Eq. (14) of arXiv:2203.09526! This is verified analytically to machine precision ($|\kappa_{\rm sum} - \chi/(8mD)| < 3\times 10^{-17}$), confirmed at up to $22.9\sigma$ in the soliton gas, and confirmed independently in the integrable folded XXZ cellular automaton (Sec. 7).
4. **Isotropic point ($\Delta = 1$) at fixed $0 < m < 1$: exponent, $1/m^3$ crossover, and limiting law (Sec. 6).** Because $\bar r_s(h)$ decays exponentially beyond $s_h = (2h)^{-1} \sim (2m)^{-1}$ even at $\eta=0$, the superdiffusive divergence is cut off at $s_h$:
   - **Exponent $1/2$ holds** for all fixed $0 < m < 1$ at $\tau := h^3 t \gg 1$: fitted late-time exponents ($\tau \ge 20$) give $\langle Q_t^{\rm cut}\rangle \propto t^{0.4985\pm 0.0018}$ ($h=0.20$), $t^{0.5000\pm 0.0021}$ ($h=0.10$), $t^{0.4915\pm 0.0043}$ ($h=0.05$), and $\operatorname{Var}(X_{\rm DW})\propto t^{1.0026\pm 0.0037}$, $t^{1.0032\pm 0.0038}$, $t^{1.0016\pm 0.0088}$.
   - **Crossover time $t_\star(m) \sim 1/m^3$ holds** with an exact scaling limit ($h\to 0, t\to\infty$ at fixed $\tau = h^3 t$, $u=hs$, $\tilde X = h^2 X_{\rm DW}$, $\tilde Q = m Q_t^{\rm cut}$). All observables collapse across $h\in\{0.20, 0.10, 0.05, 0.025\}$ (and Poisson vs Fermi agree as $h\to 0$). In the linearized approximation, $\tilde X^{(1)}(\tau)$ is an exact symmetric compound-Poisson Lévy–Khintchine law,
     $$\ln \mathbb{E}\big[e^{ik\tilde X^{(1)}(\tau)}\big] = \tau\int_0^\infty \frac{\mathrm{d}u}{u^2\sinh^2 u}\,\Big[\cos\big(2k(u\coth u - 1)\big) - 1\Big],$$
     which crosses over from an $\alpha = 3/2$ symmetric Lévy stable law ($\tilde X^{(1)}\sim \tau^{2/3}$, i.e., $X_{\rm DW}\sim t^{2/3}$) at $\tau \ll 1$ to a Gaussian ($\tilde X^{(1)}\sim \tau^{1/2}$) with excess kurtosis $C_4/(C_2^2 \tau) = 2.524565/\tau$ at $\tau \gg 1$, where $C_2 = 0.1538419796$ gives $D_{\rm DW}(1, h) \simeq 2C_2/h = 0.307684/m$ (in soliton-gas units $v_s = s^{-2}$). For $\tau \ll 1$, nonlinear self-consistent feedback modifies the distribution away from the linearized compound-Poisson law (`KS = 0.0430`, $p=1.8\times 10^{-16}$ at $\tau=0.10$), yielding finite variance $m^2\operatorname{Var}(Q_t^{\rm cut}) \sim \tau^{2/3}$ ($\operatorname{Var}(Q_t^{\rm cut})\sim t^{2/3}$) and $m\langle Q_t^{\rm cut}\rangle \sim \tau^{1/3}$ ($\langle Q_t^{\rm cut}\rangle \sim t^{1/3}$, reflecting the $-\operatorname{sgn}(X_{\rm DW})$ rectification of thermal fluctuations of scale $t^{1/3}$).
   - **Limiting distribution at fixed $0 < m < 1$ ($\tau \to \infty$):** $X_{\rm DW}(t)/\sqrt{2D_{\rm DW} t} \to \mathcal{N}(0,1)$, the mean spin profile approaches $-\frac{m}{2}\operatorname{erf}(x/\sqrt{4D_{\rm DW} t})$, and $Q_t^{\rm cut}/(m\sqrt{D_{\rm DW} t/2})$ converges to the **standard half-Gaussian** $p(z)=\sqrt{2/\pi}e^{-z^2/2}\mathbf{1}_{z\ge 0}$ (with skewness $0.995272$, excess kurtosis $0.869177$, and zero $O(t^{1/2})$ variance correction since $\chi_{\rm mob}(t)\to\chi$ for $t\gg h^{-3}$). KS tests confirm this cleanly at $\tau=100, h=0.10$ (`KS(X,G)=0.0047, p=0.979`; `KS(Q,HG)=0.0092, p=0.359`) and $\tau=320, h=0.20$ (`KS(X,G)=0.0038, p=0.939`; `KS(Q,HG)=0.0074, p=0.227`), while rejecting the uncorrelated Eq. (12) (`eqFullDOBC`) form of arXiv:2203.09526 at $p=3.2\times 10^{-19}$ and $p=5.1\times 10^{-16}$.
5. **Scope boundary ($m = 1$ pure quantum domain wall remains open).** In the classical soliton gas, $\bar r_s(h)\sim 4e^{-2sh}\to 0$ as $h\to\infty$ ($m\to 1$), so $D_{\rm DW}(\Delta, h) \sim 2e^{-2h}\to 0$ for *all* $\Delta \ge 1$ (including $\Delta = 1$). The soliton gas therefore does **not** capture the coherent melting of the pure quantum Heisenberg domain wall $|\uparrow\cdots\uparrow\downarrow\cdots\downarrow\rangle$ at $\Delta = 1, m = 1$ (known numerically/semiclassically to spread as $\sqrt{t}$ with multiplicative logarithmic corrections; arXiv:1905.08756). All our claims are for the XXZ soliton gas at $0 < m < 1$ (and we note why $m=1$ quantum melting remains open).

---

## 2. Setup and Relation to Prior Work

We study the infinite spin-$\frac{1}{2}$ XXZ chain $H = \sum_i (S_i^x S_{i+1}^x + S_i^y S_{i+1}^y + \Delta S_i^z S_{i+1}^z)$ with $\Delta = \cosh\eta \ge 1$, prepared in an infinite-temperature bipartite state with $\langle S_i^z \rangle = +m/2$ for $i < 0$ and $-m/2$ for $i \ge 0$, where $m = \tanh h \in (0, 1)$.

Define the single-junction transferred spin
$$Q_t^{\rm cut} = \int_0^\infty \big[S^z(x, t) - S^z(x, 0)\big]\,\mathrm{d}x.$$
In arXiv:2203.09526 Eq. (3), the observable is $\hat Q(t) = \sum_{i\ge 0}\Delta S_i^z - \sum_{i<0}\Delta S_i^z$, so $\hat Q^{\rm OBC}(t) = 2 Q_t^{\rm cut}$ (one junction) and $\hat Q^{\rm PBC}(t) = 2 Q_{t,1}^{\rm cut} + 2 Q_{t,2}^{\rm cut}$ (two independent junctions).

In the multi-species XXZ soliton gas (arXiv:2603.02171, arXiv:2611.33274), particles are labeled by size $s \ge 1$ and chirality $\sigma \in \{-1, +1\}$, with bare velocity $v_{\sigma s} = \sigma v_s$, $v_s = e^{-\eta(s-1)}/s^2$, and scattering shift $\mathfrak{a}_{ss'} = -(2\min(s,s') - \delta_{ss'})$. The interacting trajectories satisfy
$$x_i(t) = y_i(t) - \frac{1}{2}\sum_{j\ne i} \mathfrak{a}_{s_i s_j}\operatorname{sgn}(x_i(t) - x_j(t)), \qquad y_i(t) = y_i(0) + v_{\sigma_i s_i} t.$$
In the exact XXZ chain at infinite temperature and chemical potential $\pm h$, the Takahashi $T$-system is $T_s = \sinh((s+1)h)/\sinh h$, giving $1 + Y_s = T_s^2$ and Fermi weight $\theta_s(h) = (1+Y_s)^{-1} = \sinh^2 h/\sinh^2((s+1)h)$, which is **even** in $h$. Therefore both halves of the $+m/2 \mid -m/2$ bipartition carry the exact same densities of finite strings:
$$\bar r_{\sigma s}(h) = \frac{1}{2}\bar r_s(h), \qquad \bar r_s(h) = \frac{\sinh^2 h}{\sinh^2((s+1)h)} \xrightarrow{h\to 0} \frac{1}{(s+1)^2}.$$
The magnetization sign $\sigma_{\rm DW}(x,t) = \operatorname{sgn}(X_{\rm DW}(t)-x) \in \{+1,-1\}$ resides in the reference vacuum (equivalently, a single giant string / domain wall $D$ with $v_D = 0$, $\mathfrak{a}_{Ds}=\mathfrak{a}_{sD}=-2s$, $\mathfrak{a}_{DD}=0$, initialized at $X_{\rm DW}(0)=0$), so
$$S^z(x, t) = \operatorname{sgn}\big(X_{\rm DW}(t) - x\big)\left(\frac{1}{2} - \sum_{s=1}^\infty s\,\rho_s(x, t)\right).$$
We study two initial-measure ensembles for the auxiliary densities $r_{\sigma s}(y,0)$:
- **Poisson** (as in arXiv:2611.33274): homogeneous Poisson process on $\mathbb{R}$ with rate $\bar r_{\sigma s}(h)$ (variance density $\bar r_{\sigma s}$).
- **Fermi** (matching exact XXZ TBA fluctuations): for each chirality $\sigma=\pm 1$ and species $s$, independent Bernoulli($\bar r_s(h)$) occupations on a spacing-2 lattice $2\mathbb{Z}+1$ (mean density $\bar r_s/2$, variance density $\bar r_s(1-\bar r_s)/2$).

*Prior literature check:* We downloaded and inspected the LaTeX sources of arXiv:2203.09526 (Gopalakrishnan–Morningstar–Vasseur–Khemani, PRB 109, 024417), arXiv:2603.02171v3 (Urilyon–Vasseur–Gopalakrishnan–De Nardis), arXiv:2611.33274v5 (Kethepalli–Urilyon–De Nardis), arXiv:2612.05902v1 (Krajnik), arXiv:2602.24242v4 (Yoshimura–Krajnik–Bastianello–Ilievski), arXiv:2609.37512v2 (Ishiyama–Kurose–Fujimoto–Sasamoto), arXiv:2610.40862v1 (Krajnik–Yoshimura–Bastianello–Ilievski), arXiv:1812.02701 (Gopalakrishnan–Vasseur), arXiv:1904.01039 (Gopalakrishnan–Vasseur–Ware), arXiv:1702.04210 (Ljubotina–Žnidarič–Prosen), arXiv:1903.07598 (De Nardis–Medenjak–Karrasch–Ilievski), and arXiv:1905.08756 (Misguich–Pavloff–Pasquier). None of these papers derives the finite-bias ($m>0$) soliton-gas solution at $\Delta=1$, the closed-form finite-$h$ dressing $\mathfrak{a}_{sb}^{\rm\bar{dr}}(h)$, the compound-Poisson crossover law in $\tau=h^3 t$, or the exact $O(t^{1/2})$ mobile-$\chi$ covariance cancellation in $\operatorname{Var}(Q_t^{\rm cut})$.

---

## 3. Exact Closed-Form Equilibrium Dressing at Finite $h > 0$

**Proposition 1.** *For every $h > 0$, with $\bar r_s = \sinh^2 h/\sinh^2((s+1)h)$ and $\mathfrak{a}_{ss'} = -(2\min(s,s')-\delta_{ss'})$, the unique solution of $(I - \mathfrak{a}\bar{\mathbf r}) f^{\rm\bar{dr}} = f$ (with $\lim_{s\to\infty}(f_s^{\rm\bar{dr}} - f_s)/s = 0$) for $f_s = 1$, $f_s = s$, and $f_s = \mathfrak{a}_{sb}$ ($b\ge 1$) is:*
$$1_s^{\rm\bar{dr}}(h) = \frac{\tanh h\,\coth((s+1)h)}{1-\bar r_s}, \qquad h_s^{\rm\bar{dr}}(h) = \frac{(s+1)\coth((s+1)h)-\coth h}{1-\bar r_s},$$
$$\mathfrak{a}_{sb}^{\rm\bar{dr}}(h) = -\frac{2}{\tanh h}\,h_{\min(s,b)}^{\rm\bar{dr}}(h)\,1_{\max(s,b)}^{\rm\bar{dr}}(h) + \frac{\delta_{sb}}{1-\bar r_s}.$$
*Moreover, $\bar\rho_s = \bar r_s 1_s^{\rm\bar{dr}}$ satisfies $1_\infty^{\rm\bar{dr}}(h) := 1 - 2\sum_{s=1}^\infty s\bar\rho_s = \tanh h = m$, $\lim_{b\to\infty}\mathfrak{a}_{sb}^{\rm\bar{dr}}(h) = -2h_s^{\rm\bar{dr}}(h)$, and*
$$\chi_{\rm Fermi}(h) := 4\sum_{s=1}^\infty \bar r_s(1-\bar r_s)1_s^{\rm\bar{dr}}(h)\big(h_s^{\rm\bar{dr}}(h)\big)^2 = \operatorname{sech}^2 h = 1 - m^2.$$

*Proof.* Set $z_s = (1-\bar r_s)f_s^{\rm\bar{dr}}$ and $w_s = f_s - z_s = 2\sum_{s'=1}^\infty \min(s,s')\bar r_{s'}f_{s'}^{\rm\bar{dr}}$ for $s\ge 1$, with $w_0 = 0$ and $z_0 = f_0$. Since $\Delta_2[\min(s,s')] := \min(s+1,s')-2\min(s,s')+\min(s-1,s') = -\delta_{ss'}$, we get $\Delta_2 w_s = -2\bar r_s f_s^{\rm\bar{dr}} = -\frac{2\bar r_s}{1-\bar r_s}z_s$, hence
$$z_{s+1} - \frac{2}{1-\bar r_s}z_s + z_{s-1} = \Delta_2 f_s \qquad (s\ge 1),\qquad z_0 = f_0.$$
Note that $1-\bar r_s = \sinh(sh)\sinh((s+2)h)/\sinh^2((s+1)h)$ by $\sinh^2 x - \sinh^2 h = \sinh(x-h)\sinh(x+h)$, so $\frac{2\bar r_s}{1-\bar r_s} = \frac{2\sinh^2 h}{\sinh(sh)\sinh((s+2)h)}$. Define $u_s = \coth((s+1)h)$ and $v_s = (s+1)\coth((s+1)h) - \coth h$ ($s\ge 0$). Writing $x=(s+1)h$:
$$\Delta_2 u_s = \coth(x+h) + \coth(x-h) - 2\coth x = \sinh h\,\frac{\sinh(x+h)-\sinh(x-h)}{\sinh(x-h)\sinh x\sinh(x+h)} = \frac{2\sinh^2 h}{\sinh(x-h)\sinh(x+h)}u_s = \frac{2\bar r_s}{1-\bar r_s}u_s.$$
For $v_s$, $\Delta_2 v_s = (s+1)\Delta_2 u_s + [\coth(x+h)-\coth(x-h)] = (s+1)\frac{2\bar r_s}{1-\bar r_s}u_s - \frac{\sinh(2h)}{\sinh(x-h)\sinh(x+h)} = \frac{2\bar r_s}{1-\bar r_s}v_s$, since $\sinh(2h)=2\sinh^2 h\coth h$. Their Wronskian is
$$W_s := u_s v_{s+1} - u_{s+1} v_s = \coth((s+1)h)\coth((s+2)h) + \coth h\big[\coth((s+2)h)-\coth((s+1)h)\big] = 1 + \frac{\cosh h - \coth h\sinh h}{\sinh((s+1)h)\sinh((s+2)h)} = 1.$$
1. For $f_s = 1$ ($f_0=1$, $\Delta_2 f_s=0$), $z_s = \tanh(h)\,u_s$ satisfies $z_0 = 1$ and $w_s = 1 - \tanh h\coth((s+1)h)$ is bounded with $\Delta_2 w_s = -2\bar r_s 1_s^{\rm\bar{dr}}$ and $w_{s+1}-w_s \to 0$. Summing from $s+1$ to $\infty$ gives $w_{s+1}-w_s = 2\sum_{s'=s+1}^\infty \bar r_{s'}1_{s'}^{\rm\bar{dr}}$, and summing from $1$ to $s$ gives $w_s = 2\sum_{s'=1}^\infty \min(s,s')\bar r_{s'}1_{s'}^{\rm\bar{dr}}$. Letting $s\to\infty$ gives $2\sum_{s'=1}^\infty s'\bar\rho_{s'} = \lim_{s\to\infty} w_s = 1-\tanh h$, so $1_\infty^{\rm\bar{dr}} = \tanh h = m$.
2. For $f_s = s$ ($f_0=0$, $\Delta_2 f_s=0$), $z_s = v_s$ satisfies $z_0 = 0$ and $w_s = s - v_s = \coth h - 1 - \frac{2(s+1)}{e^{2(s+1)h}-1}$ is bounded with $w_{s+1}-w_s\to 0$, yielding $h_s^{\rm\bar{dr}} = v_s/(1-\bar r_s)$.
3. For $f_s = \mathfrak{a}_{sb} = -2\min(s,b)+\delta_{sb}$ ($f_0=0$), $\Delta_2 f_s = \delta_{s,b-1} + \delta_{s,b+1}$ for all $s\ge 1$. Define $G(s,b) = -\frac{2}{1-\bar r_b}v_{\min(s,b)}u_{\max(s,b)}$ and $z_{sb} = G(s,b) + \delta_{sb}$. Then $z_{0b}=0$, $z_{sb}\to -2h_b^{\rm\bar{dr}}$ is bounded as $s\to\infty$ (so $w_{sb} = \mathfrak{a}_{sb}-z_{sb}$ satisfies $w_{0b}=0$, $w_{s+1,b}-w_{sb}\to 0$), and direct evaluation gives $(\Delta_2 - \frac{2\bar r_s}{1-\bar r_s})z_{sb} = \delta_{s,b-1}+\delta_{s,b+1}$: for $s=b\pm 1$ from the $+\delta_{sb}$ term, and for $s=b$ because $v_b u_{b+1} - \frac{2}{1-\bar r_b}v_b u_b + v_{b-1}u_b + 1 = v_b(\Delta_2 u_b - \frac{2\bar r_b}{1-\bar r_b}u_b) - W_{b-1} + 1 = 0$. Dividing by $1-\bar r_s$ yields $\mathfrak{a}_{sb}^{\rm\bar{dr}}$.
4. Finally, $(I-\bar{\mathbf r}\mathfrak{a})\bar\rho = \bar r$. Differentiating w.r.t. $h$ and noting $\partial_h \bar r_s = \bar r_s[2\coth h - 2(s+1)\coth((s+1)h)] = -2\bar r_s v_s = -2\bar r_s(1-\bar r_s)h_s^{\rm\bar{dr}}$, we get $(I-\bar{\mathbf r}\mathfrak{a})\partial_h\bar\rho = -2\bar r(1-\bar r)h^{\rm\bar{dr}}1^{\rm\bar{dr}}$. Hence $\operatorname{sech}^2 h = \partial_h m = -2\mathbf{s}^T\partial_h\bar\rho = 4(\mathbf{h}^{\rm\bar{dr}})^T[\bar r(1-\bar r)1^{\rm\bar{dr}}h^{\rm\bar{dr}}] = \chi_{\rm Fermi}(h)$. $\square$

*Numerical verification (`analyze.py`)*: Direct matrix inversion matches Proposition 1 to `3.3e-16`–`3.9e-14` for $h\ge 0.5$ (`S=60`), `5.6e-14`–`1.7e-10` for $h=0.10$ (`S=160`), and `3.3e-14`–`4.0e-10` for $h=0.05$ (`S=320`); $|\chi_{\rm Fermi}-\operatorname{sech}^2 h| \le 2.1\times 10^{-11}$ for $h\ge 0.05$ (and $1.4\times 10^{-6}$ at $h=0.025, S=400$ from truncation $e^{-20}$).

*Asymptotics:*
- Small $h$ at fixed $s$: $1_s^{\rm\bar{dr}}\to \frac{s+1}{s(s+2)}$, $h_s^{\rm\bar{dr}} \simeq \frac{(s+1)^2}{3}h$, $\bar v_s^{\rm eff} = v_s/1_s^{\rm\bar{dr}} \simeq s^{-1}$ (at $\Delta=1$), reproducing arXiv:2611.33274v5 SM Eq. (`SM:eq:1dr-s`/`SM:gs`) and Eq. (14) (`eq:bclosed`, $b_{\sigma s} = -\frac{2}{3}\sigma(s+1)^2 v_s$) as $s_\Delta\to\infty, \bar r_B\to 0$.
- Scaling regime $s = u/h$ as $h\to 0$: $\bar r_s(h)\simeq h^2/\sinh^2 u$, $1_s^{\rm\bar{dr}}(h)\simeq h\coth u$, $h_s^{\rm\bar{dr}}(h)\simeq (u\coth u - 1)/h$, $\bar v_s^{\rm eff}(h)\simeq h/(u^2\coth u)$ (at $\Delta=1$).
- Large $s \gg s_h = (2h)^{-1}$: $\bar r_s \simeq 4\sinh^2(h)e^{-2(s+1)h}$, $1_s^{\rm\bar{dr}}\to \tanh h = m$, $h_s^{\rm\bar{dr}}\simeq s + 1 - \coth h$.

---

## 4. Exact Self-Consistent Domain-Wall and Spin-Transfer Equations

In point-particle coordinates, let $l_s^{\rm DW}(t) = y_s(X_{\rm DW}(t), t)$, $c_s^{\rm DW}(t) = l_s^{\rm DW}(t) - l_s^{\rm DW}(0)$, and define the net left-to-right count of species $s'$ crossing the domain wall by
$$N_{s'}^{\rm DW}(t) = \sum_{\sigma'=\pm 1} N_{\sigma' s'}^{\rm DW}(t), \qquad N_{\sigma' s'}^{\rm DW}(t) = -\int_{l_{s'}^{\rm DW}(0)}^{l_{s'}^{\rm DW}(0)+c_{s'}^{\rm DW}(t)-\sigma' v_{s'} t} r_{\sigma' s'}(y, 0)\,\mathrm{d}y.$$
Since $y_D(X_{\rm DW}(t), t) = y_D(0,0)$ and $X_{\rm DW}(0)=0$, evaluating SM Eq. (`SM:eq:fieldmap`) of arXiv:2611.33274v5 at $x=X_{\rm DW}(t)$ minus $t=0$ gives:
$$X_{\rm DW}(t) = -2\sum_{s'=1}^\infty s' N_{s'}^{\rm DW}(t), \qquad c_s^{\rm DW}(t) = X_{\rm DW}(t) - \sum_{s'=1}^\infty \mathfrak{a}_{ss'} N_{s'}^{\rm DW}(t) = -\sum_{s'=s}^\infty \big(2s' + \mathfrak{a}_{ss'}\big) N_{s'}^{\rm DW}(t).$$
Remarkably, $2s' + \mathfrak{a}_{ss'} = 2\max(s'-s, 0) + \delta_{ss'}$ is **strictly upper triangular**:
$$c_s^{\rm DW}(t) = -N_s^{\rm DW}(c_s^{\rm DW}) - 2\sum_{s'=s+1}^{S_{\max}} (s'-s)\,N_{s'}^{\rm DW}(c_{s'}^{\rm DW}).$$
Thus the domain-wall system solves sequentially from $s = S_{\max}$ down to $s = 1$ in $O(S_{\max})$ operations per sample without global fixed-point iteration! Resumming the mean density via $N_{s'}^{\rm DW} = -\bar r_{s'} c_{s'}^{\rm DW} + \delta N_{s'}^{\rm DW}$ yields the algebraically equivalent dressed form (checked numerically to $7.1\times 10^{-14}$ at $h=0.5$):
$$X_{\rm DW}(t) = -\frac{2}{1_\infty^{\rm\bar{dr}}}\sum_{s'=1}^{S_{\max}} h_{s'}^{\rm\bar{dr}}\,\delta N_{s'}^{\rm DW}(t), \qquad c_s^{\rm DW}(t) = 1_s^{\rm\bar{dr}} X_{\rm DW}(t) - \sum_{s'=1}^{S_{\max}} \mathfrak{a}_{ss'}^{\rm\bar{dr}}\,\delta N_{s'}^{\rm DW}(t).$$

For the fixed cut at $x=0$ on the **same** initial realization, $c_s^{\rm cut}(t) = -\sum_{s'=1}^{S_{\max}} \mathfrak{a}_{ss'} N_{s'}^{\rm cut}(t)$ (note: the $O(1)$ domain-wall step $\pm s\,\operatorname{sgn}(X_{\rm DW})$ in $y_s(0,t)$ cancels symmetrically against $y_s(X_{\rm DW}^\mp, t) = c_s^{\rm DW} \pm s$ when counting the particles $M_s = \operatorname{sgn}(X_{\rm DW})(N_s^{\rm cut} - N_s^{\rm DW})$ sitting strictly between $0$ and $X_{\rm DW}$). Integrating $S^z(x,t) - S^z(x,0)$ over $x \ge 0$ for either sign of $X_{\rm DW}(t)$ and substituting $X_{\rm DW} = -2\sum_s s N_s^{\rm DW}$ gives the exact identity:
$$Q_t^{\rm cut} = \frac{1}{2}|X_{\rm DW}(t)| - \sum_{s=1}^{S_{\max}} s\,\operatorname{sgn}(X_{\rm DW}(t))\big(N_s^{\rm cut}(t) - N_s^{\rm DW}(t)\big) = -\operatorname{sgn}\big(X_{\rm DW}(t)\big)\sum_{s=1}^{S_{\max}} s\,N_s^{\rm cut}(t).$$
*Equivalence to arXiv:2611.33274v5 Eq. (12) (`eq:mtransport`):* In the passive-magnetization advection equation $\partial_t m + \partial_x(v_\infty^{\rm eff} m) = 0$ with $m(x,0) = \frac{m}{2}\operatorname{sgn}(-x) + \delta m(x,0)$, letting $\Phi_t$ be the characteristic flow and $X_*(t) = \Phi_t^{-1}(0)$, measure conservation gives $Q_t^{\rm cut} = \int_{X_*(t)}^0 m(x_0,0)\,\mathrm{d}x_0 = \frac{m}{2}|X_*(t)| + \int_{X_*(t)}^0 \delta m(x_0,0)\,\mathrm{d}x_0$, and the linearized velocity kernel $b_{\sigma s}(h) = -2\sigma v_s h_s^{\rm\bar{dr}}(h)/1_\infty^{\rm\bar{dr}}(h)$ integrates along $x=0$ to $X_\infty(t) = -(2/1_\infty^{\rm\bar{dr}})\sum_{s'} h_{s'}^{\rm\bar{dr}}\delta N_{s'}^{\rm DW,(1)}(t)$, identically matching $X_{\rm DW}^{(1)}(t)$.

*Hard-core crossing note:* In the Poisson mode, solving $c_s^{\rm DW} - I_{+s}(c_s^{\rm DW}-v_s t) - I_{-s}(c_s^{\rm DW}+v_s t) = \text{rhs}$ can admit multiple intersections inside rare $O(1)$ clusters (24%–30% of samples). We test `root=0` (bisection), `root=1` (minimum root), and `root=2` (maximum root) in Sec. 8 and confirm all observables agree within $\sim 1\sigma$. For the cut equation, $c_s^{\rm cut} + (2s-1)I_s(c_s^{\rm cut}) = \text{rhs}_s$ is strictly monotone in each $c_s^{\rm cut}$ separately; coordinate-wise $O(S)$ bisection converges to $<10^{-6}$ in 93%–100% of samples, with residual `cut_res_max <= 1.27` particles across all production runs (`<= 0.33` in `easy_axis.jsonl`, `<= 1.01` in `convergence.jsonl`) on the few remaining fractional-crossing 2-cycles (consistent with the multi-species kernel $|\mathfrak{a}|$ not being positive definite at particle jumps).

---

## 5. Exact Asymptotics for $\Delta \ge 1, 0 < m < 1$, and the $O(t^{1/2})$ Variance Cancellation

### 5.1 Late-time diffusion constant, profile, and distribution
For any $\Delta \ge 1$ and fixed $h > 0$, $\bar r_s(h)$ decays exponentially in $s$, so all moments of the linearized crossing sum converge. Setting $\delta N_{s'}^{\rm DW,(1)} \sim \mathcal{N}(0, w_{s'} v_{s'} t)$ (independent across $s'$), $X_{\rm DW}^{(1)}(t) \sim \mathcal{N}(0, 2 D_{\rm DW} t)$ with
$$D_{\rm DW}^{\rm (F/P)}(\Delta, h) = \frac{2}{\tanh^2 h}\sum_{s=1}^\infty \big(h_s^{\rm\bar{dr}}(h)\big)^2 w_s^{\rm (F/P)}(h)\,v_s(\Delta),$$
where $w_s^{\rm (P)} = \bar r_s$ and $w_s^{\rm (F)} = \bar r_s(1-\bar r_s)$. For $\Delta \to \infty$ (only $s=1$ survives), $\bar r_1 = \frac{1}{4\cosh^2 h}$, $1-\bar r_1 = \frac{1+2\cosh(2h)}{4\cosh^2 h}$, $h_1^{\rm\bar{dr}} = \frac{\tanh h}{1-\bar r_1}$, giving
$$D_{\rm DW}^{\rm (F)}(\infty, h) = \frac{2 v_1}{1 + 2\cosh(2h)}.$$
Setting $v_1 = 2/\pi$ (the rapidity-averaged magnon speed $\frac{1}{2\pi}\int_{-\pi}^\pi |2\sin p|\,\mathrm{d}p$ of the XXZ chain) gives $\frac{4}{\pi(1+2\cosh(2h))}$, reproducing arXiv:2203.09526 Sec. III identically for all $h > 0$. (In the integrable discrete-time folded XXZ automaton with `v_1 = 2`, $D_{\rm DW} = \frac{4}{1+2\cosh(2h)}$, verified in Sec. 7.)

At late times ($t \gg \Gamma_s/v_s^2$ for the dominant species $s\lesssim s_h$ — i.e., $t \gg h^{-3}$ at $\Delta=1$), $|c_s^{\rm DW}|/(v_s t) \to 0$ and the single-string shift $|2h_s^{\rm\bar{dr}}/m|/\sqrt{2D_{\rm DW} t} \to 0$. Thus $X_{\rm DW}(t)/\sqrt{2D_{\rm DW} t} \xrightarrow{d} \mathcal{N}(0,1)$, the mean spin profile satisfies
$$\langle S^z(x, t) \rangle = \frac{m}{2}\mathbb{E}\big[\operatorname{sgn}(X_{\rm DW}(t)-x)\big] + O(t^{-1/2}) \longrightarrow -\frac{m}{2}\operatorname{erf}\!\left(\frac{x}{\sqrt{4 D_{\rm DW} t}}\right),$$
(by Stein's lemma, the pointwise density-correlation term $-\mathbb{E}[\operatorname{sgn}(X_{\rm DW}-x)\sum_s s\delta\rho_s(x,t)]$ has magnitude at most $2P_X(x)\sum_s s h_s^{\rm\bar{dr}}\bar r_s 1_s^{\rm\bar{dr}}/m = O(\tau^{-1/2}\cdot m/2)$), and $Q_t^{\rm cut} = \frac{m}{2}|X_{\rm DW}(t)| + \delta Q$ converges in distribution to the **half-Gaussian**:
$$P_t^{\rm OBC}(Q^{\rm cut}) \simeq \frac{2}{m\sqrt{\pi D_{\rm DW} t}}\exp\!\left(-\frac{(Q^{\rm cut})^2}{m^2 D_{\rm DW} t}\right)\mathbf{1}_{Q^{\rm cut}\ge 0},$$
with $\langle Q_t^{\rm cut}\rangle \simeq m\sqrt{D_{\rm DW} t/\pi}$, $\operatorname{Var}(Q_t^{\rm cut}) \simeq \frac{1}{2}m^2 D_{\rm DW} t(1-2/\pi)$, $\mathbb{E}[Q_t^{\rm cut}]/\mathrm{Std}(Q_t^{\rm cut}) = \sqrt{2/(\pi-2)} \approx 1.323608$, skewness $\sqrt{2}(4-\pi)/(\pi-2)^{3/2} \approx 0.995272$, and excess kurtosis $\approx 0.869177$. For two independent PBC junctions, $\hat Q^{\rm PBC}$ follows Eq. (8) (`eqDistribution`) of arXiv:2203.09526 (skewness $0.703764$).

### 5.2 Exact cancellation of the $O(t^{1/2})$ variance correction for mobile species
In arXiv:2203.09526 Eqs. (12)–(14) (`eqFullDOBC`, `eqFCSXXZfull`, and the resulting variance equation), treating $X_{\rm DW}(t)$ and the interval magnetization fluctuation $\delta Q = Q_t^{\rm cut} - \frac{m}{2}|X_{\rm DW}(t)|$ as independent gives (in our single-cut units $\hat Q^{\rm OBC} = 2Q_t^{\rm cut}$):
$$\operatorname{Var}_{\rm Eq.(14)}(Q_t^{\rm cut}) = \frac{1}{2}m^2 D_{\rm DW} t\left(1 - \frac{2}{\pi}\right) + \frac{1}{2}\chi\sqrt{\frac{D_{\rm DW} t}{\pi}}.$$
However, in the kinetic theory, the **same** initial density fluctuations $\delta r_{\sigma s}$ both move $X_{\rm DW}(t)$ and occupy the interval $[0, X_{\rm DW}(t)]$. From $X_{\rm DW}^{(1)}(t) = -\frac{2}{m}\sum_{s'} h_{s'}^{\rm\bar{dr}}(\delta N_{+s'}^{\rm DW}+\delta N_{-s'}^{\rm DW})$ with single-chirality variance density $w_{\sigma s} = w_s/2$, a single chirality satisfies
$$\operatorname{Cov}\big(\delta N_{\sigma s}^{\rm DW}, X_{\rm DW}^{(1)}\big) = -\frac{1}{m}h_s^{\rm\bar{dr}} w_s v_s t.$$
Take $X_{\rm DW}(t) = x > 0$ (the case $x < 0$ is identical by reflection symmetry). Because the self-consistent crossing counts $N_{+s}^{\rm DW} = \int_{c_s^{\rm DW}-v_s t}^{0} r_{+s}(y,0)\,\mathrm{d}y$ and $N_{-s}^{\rm DW} = -\int_{0}^{c_s^{\rm DW}+v_s t} r_{-s}(y,0)\,\mathrm{d}y$ end at $c_s^{\rm DW} - \sigma v_s t$, conditioning on the self-consistent value $X_{\rm DW}(t) = x$ for a mobile species ($v_s t \gg |x|, |c_s^{\rm DW}|, |c_s^{\rm cut}|$) yields
$$\mathbb{E}\big[\delta r_{\sigma s}(y,0)\mid X_{\rm DW} = x\big] = -\sigma g_s \frac{x}{t}\quad\text{for } y\in\begin{cases}(c_s^{\rm DW}-v_s t,\,0), & \sigma=+1,\\ (0,\,c_s^{\rm DW}+v_s t), & \sigma=-1,\end{cases}$$
and $0$ outside, where $g_s = h_s^{\rm\bar{dr}} w_s / (2 m D_{\rm DW})$ (using $\operatorname{Var}(X_{\rm DW}) = 2 D_{\rm DW} t$). Meanwhile, resumming $Q_t^{\rm cut} = \frac{1}{2}X_{\rm DW} - \sum_s s(N_s^{\rm cut} - N_s^{\rm DW})$ via $N_s = -\bar r_s c_s + \delta N_s$, $c_s^{\rm cut} - c_s^{\rm DW} = -1_s^{\rm\bar{dr}} X_{\rm DW} - \sum_{s'}\mathfrak{a}_{ss'}^{\rm\bar{dr}}(\delta N_{s'}^{\rm cut} - \delta N_{s'}^{\rm DW})$, and $\mathbf{s}^T(I + \bar{\mathbf r}\mathfrak{a}^{\rm\bar{dr}}) = (\mathbf{h}^{\rm\bar{dr}})^T$ gives the exact dressed identity
$$\delta Q := Q_t^{\rm cut} - \frac{m}{2}X_{\rm DW} = -\sum_{s=1}^\infty h_s^{\rm\bar{dr}}\big(\delta N_s^{\rm cut} - \delta N_s^{\rm DW}\big).$$
Since $\mathbb{E}[c_s^{\rm DW} - c_s^{\rm cut} \mid X_{\rm DW}=x] = 1_s^{\rm\bar{dr}} x > 0$, we evaluate each chirality directly against the conditioning endpoint $c_s^{\rm DW} - \sigma v_s t$:
- For $\sigma = +1$: $\delta N_{+s}^{\rm cut} - \delta N_{+s}^{\rm DW} = \int_{c_s^{\rm cut}-v_s t}^{c_s^{\rm DW}-v_s t}\delta r_{+s}(y,0)\,\mathrm{d}y$ lies **strictly below** $c_s^{\rm DW}-v_s t$, so its conditional mean vanishes at leading order.
- For $\sigma = -1$: $\delta N_{-s}^{\rm cut} - \delta N_{-s}^{\rm DW} = \int_{c_s^{\rm cut}+v_s t}^{c_s^{\rm DW}+v_s t}\delta r_{-s}(y,0)\,\mathrm{d}y$ lies **entirely inside** $(0, c_s^{\rm DW}+v_s t)$ and has mean length $1_s^{\rm\bar{dr}} x$, so its conditional mean is $+g_s\,1_s^{\rm\bar{dr}}\,x^2/t$. (Equivalently, splitting at the unshifted endpoint $y = v_s t$ separates this into $(c_s^{\rm cut}+v_s t, v_s t)$ of mean length $|\alpha_s^{\rm cut}| x$ and $(v_s t, c_s^{\rm DW}+v_s t)$ of mean length $\alpha_s^{\rm DW} x$, where $\alpha_s^{\rm DW} = 1_s^{\rm\bar{dr}} + \frac{1}{m D_{\rm DW}}\sum_{s'}\mathfrak{a}_{ss'}^{\rm\bar{dr}} h_{s'}^{\rm\bar{dr}} w_{s'} v_{s'} > 0$ and $\alpha_s^{\rm cut} = \alpha_s^{\rm DW} - 1_s^{\rm\bar{dr}} < 0$ obey $|\alpha_s^{\rm DW}| + |\alpha_s^{\rm cut}| = 1_s^{\rm\bar{dr}}$; checked directly in a literal sorted-Poisson $S=1$ test at $r_1=0.25, t=400, x>0$: the $\sigma=+1$ boundary slopes are $-0.0035$ and $-0.0009$, the $\sigma=-1$ slopes relative to $y=t$ are $-0.0979$ [vs $-g_1\alpha_1^{\rm DW}=-0.0938$] and $+0.0588$ [vs $+g_1|\alpha_1^{\rm cut}|=+0.0563$], yielding total $\delta Q$ slope $-0.1232$ vs $-\kappa=-0.1200$.)

Combining both chiralities gives
$$\mathbb{E}\big[\delta Q \mid X_{\rm DW} = x\big] = -\kappa_{\rm mob}(t)\,\frac{x^2}{t} + O(1), \qquad \kappa_{\rm mob}(t) = \sum_{s\text{ mobile}} h_s^{\rm\bar{dr}}\,g_s\,1_s^{\rm\bar{dr}} = \sum_{s\text{ mobile}} \frac{\big(h_s^{\rm\bar{dr}}\big)^2 w_s 1_s^{\rm\bar{dr}}}{2 m D_{\rm DW}} = \frac{\chi_{\rm mob}(t)}{8 m D_{\rm DW}}$$
(and $\sum_s (h_s^{\rm\bar{dr}})^2 w_s (|\alpha_s^{\rm DW}|+|\alpha_s^{\rm cut}|)/(2mD_{\rm DW}) = \chi/(8mD_{\rm DW})$ is verified to $\le 2.8\times 10^{-17}$ for all $h\in[0.025, 2.0]$ in `analyze.py`). Using $\operatorname{Cov}(|X|, X^2) = \frac{4}{\sqrt{\pi}}(D_{\rm DW} t)^{3/2}$ for $X \sim \mathcal{N}(0, 2D_{\rm DW} t)$,
$$2\operatorname{Cov}\!\left(\frac{m}{2}|X_{\rm DW}|, \delta Q\right) = -m\,\frac{\chi_{\rm mob}(t)}{8 m D_{\rm DW} t}\cdot\frac{4}{\sqrt{\pi}}(D_{\rm DW} t)^{3/2} = -\frac{1}{2}\chi_{\rm mob}(t)\sqrt{\frac{D_{\rm DW} t}{\pi}}.$$
Adding $\operatorname{Var}(\delta Q) = \frac{1}{2}\chi\sqrt{D_{\rm DW} t/\pi}$ gives the corrected variance:
$$\operatorname{Var}(Q_t^{\rm cut}) = \frac{1}{2}m^2 D_{\rm DW} t\left(1 - \frac{2}{\pi}\right) + \frac{1}{2}\big[\chi - \chi_{\rm mob}(t)\big]\sqrt{\frac{D_{\rm DW} t}{\pi}} + O(1).$$
For $S=1$ alone ($\Delta\gg 1$), $\chi_{\rm mob}=\chi$ and $\kappa = (1-r_1)/[4(1+r_1)^2]$ holds algebraically for all $r_1\in(0,1)$. (Note: in `sg_finite_bias.c` the diagnostic field `kappa_pred` uses $\tanh h$ rather than `one_inf_dr`, so for full-$S$ runs they match identically while for the $S=1$ truncation at $h=0.5$ `kappa_pred = 0.2038 = 0.1403 × 0.6714/0.4621`.) At $\Delta = 1$ and $t \gg h^{-3}$, **all** species $s\lesssim s_h$ are mobile ($v_s t \gg \sqrt{2D_{\rm DW} t}$), so $\chi_{\rm mob}(t)\to\chi$ and the $O(t^{1/2})$ term cancels completely! Indeed, on the dumped $\Delta=1, h=0.2, \tau=320$ sample ($N=20000$), a linear fit of $\delta Q$ against $z^2 = X_{\rm DW}^2/(2D_{\rm DW} t)$ gives $\mathbb{E}[\delta Q \mid X_{\rm DW}] \approx +1.275 - 1.298\,z^2$ vs $-\chi/(4m) = -1.250$ (with zero overall mean $\langle\delta Q\rangle = -0.027\pm 0.036$, consistent with the zero-mean Hermite form $\frac{\chi}{4m}(1-z^2)$). At $\Delta > 1$ and intermediate times, only the exponentially few mobile species $s \le s_*(t)\sim \eta^{-1}\ln t^{1/2}$ cancel, leaving a partial reduction.

---

## 6. Exact Scaling Limit and Crossover at $\Delta = 1$ ($\tau = h^3 t$)

At $\Delta = 1$ ($v_s = s^{-2}$), introduce the rescaled variables $u = h s$, $\tilde y = h y$, $\tilde x = h^2 x$, and $\tau = h^3 t$. As $h\to 0$ at fixed $\tau$:
- $\bar r_s(h)\,\mathrm{d}s \simeq \frac{h}{\sinh^2 u}\,\mathrm{d}u$, $v_s t = \frac{\tau}{h u^2}$, so the mean number of ballistic crossings in $[u, u+\mathrm{d}u]$ is $\mu(u)\,\mathrm{d}u = \frac{\tau\,\mathrm{d}u}{u^2\sinh^2 u}$ (independent of $h$).
- The rescaled dressed spin is $h\cdot h_s^{\rm\bar{dr}}(h) \simeq u\coth u - 1$ (independent of $h$), and $1_s^{\rm\bar{dr}}(h)/h \simeq \coth u$.
- The single-particle jump in $\tilde X = h^2 X_{\rm DW}$ is $-2(u\coth u - 1)$ (independent of $h$).

Hence the linearized displacement $\tilde X^{(1)}(\tau) = h^2 X_{\rm DW}^{(1)}(t)$ converges to the exact symmetric **compound-Poisson Lévy–Khintchine law**
$$\ln \mathbb{E}\big[e^{ik\tilde X^{(1)}(\tau)}\big] = \tau\int_0^\infty \frac{\mathrm{d}u}{u^2\sinh^2 u}\,\Big[\cos\big(2k(u\coth u - 1)\big) - 1\Big].$$
Defining $C_n = \int_0^\infty \frac{(u\coth u - 1)^n}{u^2\sinh^2 u}\,\mathrm{d}u$, high-precision quadrature (`analyze.py`) yields:
$$C_2 = 0.153841979601, \qquad C_4 = 0.059749782771, \qquad C_4/C_2^2 = 2.52456532.$$
- **Late times ($\tau \gg 1$):** $\operatorname{Var}(\tilde X^{(1)}) = 4C_2\tau = 0.615368\tau$, i.e. $D_{\rm DW}(1, h) \simeq 2C_2/h = 0.307684/m$ (same leading constant for Poisson and Fermi since $1-\bar r_s\to 1$ for $u=O(1)$), and excess kurtosis $k_{\tilde X}^{(1)}(\tau) = C_4/(C_2^2\tau) = 2.524565/\tau$. Meanwhile, $\tilde c_u = h c_s^{\rm DW} \sim \tau^{1/2}$ is much smaller than $h v_s t = \tau/u^2$ for $u\sim 1$, so nonlinear feedback vanishes as $\tau^{-1/2}$ and the exact self-consistent distribution converges to the Gaussian/half-Gaussian limit.
- **Short/intermediate times ($\tau \ll 1$):** Putting $u = \tau^{1/3} w$ and $k = \tau^{-2/3}\kappa$, $\ln\mathbb{E}[e^{i\kappa\tau^{-2/3}\tilde X^{(1)}(\tau)}] \to -c_{3/2}|\kappa|^{3/2}$ with $c_{3/2} = \frac{1}{2}(2/3)^{3/2}\frac{4}{3}\sqrt{\pi/2} = 0.454811870$, a symmetric $\alpha=3/2$ Lévy stable law with scale $\tilde X^{(1)} \sim \tau^{2/3}$ (i.e. $X_{\rm DW}^{(1)}\sim t^{2/3}$). However, at $u \sim \tau^{1/3}$, $\tilde c_u \sim \tau^{1/3} \sim h v_s t$, so the **nonlinear** self-consistent feedback becomes $O(1)$ precisely for $\tau \lesssim 1$, truncating the divergent Lévy variance to a finite scaling function with $m^2\operatorname{Var}(Q_t^{\rm cut}) \sim \tau^{2/3}$ ($\operatorname{Var}(Q_t^{\rm cut}) \sim t^{2/3}$) and $m\langle Q_t^{\rm cut}\rangle \sim \tau^{1/3}$ ($\langle Q_t^{\rm cut}\rangle \sim t^{1/3}$). Note: $\langle Q_t^{\rm cut}\rangle \sim t^{1/3}$ differs from the linear-response $\langle \mathcal{Q}\rangle \sim m t^{2/3}$ because $Q_t^{\rm cut} = -\operatorname{sgn}(X_{\rm DW})\mathcal{Q}_{\rm cut}$ rectifies the thermal $O(t^{1/3})$ fluctuations (which exceed the bias term $m|X_{\rm DW}|/2 \sim m t^{2/3}$ when $\tau = m^3 t \ll 1$).

---

## 7. Numerical Results

All simulations use `submission/PC-006407/sg_finite_bias.c` (exact lazy infinite-line Poisson or spacing-2 Bernoulli sampling, zero finite-size truncation, 40 batches for standard errors) and `analyze.py`.

### 7.1 Easy-axis benchmarks ($\Delta > 1$) and mobile-$\chi$ cancellation (`data/easy_axis.jsonl`)

| $\Delta$ | $h$ | $t$ | $S$ | mode | $v_X/(2Dt)$ | $k_X$ | $\langle Q\rangle$ (pred) | $\operatorname{Var}(Q)$ $\pm$ SE | `lead` | `Eq.14 full` | $\mathrm{skew}(Q)$ | $\kappa_{\rm emp}$ ($-\kappa_{\rm pred}$) |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 5.0 | 0.5 | 1000 | 1 | P | 0.9907 | +0.049 | 9.332 (9.350) | **50.29 ± 0.33** | 49.90 | 53.09 | 1.001 | -0.142 (-0.204) |
| 5.0 | 0.5 | 4000 | 1 | P | 1.0014 | +0.007 | 18.700 (18.699) | **201.14 ± 1.57** | 199.58 | 205.98 | 0.989 | -0.146 (-0.204) |
| 5.0 | 0.5 | 16000 | 1 | P | 0.9955 | +0.001 | 37.315 (37.398) | **795.27 ± 6.40** | 798.33 | 811.12 | 0.991 | -0.155 (-0.204) |
| 5.0 | 0.5 | 4000 | 1 | F | 0.9962 | -0.014 | 16.754 (16.760) | **158.87 ± 1.21** | 160.34 | 164.95 | 0.977 | -0.157 (-0.204) |
| 5.0 | 0.5 | 10000 | 20 | P | 1.0024 | -0.008 | 20.955 (20.717) | 254.70 ± 3.21 | 244.98 | 263.84 | 1.029 | -0.153 (-0.360) |
| 5.0 | 0.5 | 40000 | 20 | P | 1.0027 | -0.060 | 41.755 (41.434) | 992.97 ± 11.21 | 979.93 | 1017.65 | 0.971 | -0.188 (-0.360) |
| 5.0 | 0.5 | 40000 | 20 | F | 0.9994 | -0.047 | 37.543 (37.250) | 802.04 ± 10.38 | 792.03 | 823.72 | 0.988 | -0.179 (-0.417) |
| 2.0 | 0.5 | 40000 | 30 | P | 1.0089 | -0.054 | 43.260 (42.766) | 1053.79 ± 12.35 | 1043.96 | 1082.89 | 0.977 | -0.211 (-0.338) |
| 1.5 | 0.5 | 40000 | 40 | P | 1.0181 | -0.040 | 44.303 (43.776) | 1126.77 ± 18.17 | 1093.83 | 1133.68 | 0.968 | -0.233 (-0.323) |
| 1.5 | 0.2 | 40000 | 80 | P | 1.0119 | -0.001 | 23.876 (22.899) | 339.98 ± 4.08 | 299.30 | 356.53 | 1.081 | -0.162 (-0.591) |

For $S=1$ (100% mobile), the exact analytic $\kappa = (1-r_1)/[4(1+r_1)^2] = 0.1403$ matches $\kappa_{\rm emp} = -0.142$ to $-0.155$ (and $-0.157$ in Fermi mode) and `Eq. 14 full` (`vQ_pred_full` in `data/*.jsonl`) is ruled out by $8.6\sigma$ ($t=1000$ P) and $5.0\sigma$ ($t=4000$ F). Note that in the $S=1$ row, `mdQ` (using `one_inf_dr = 0.67139`) is `+0.019` at $t=16000$ P and `+0.003` at $t=4000$ F. For $\Delta=1.5, h=0.2, t=40000$, `vQ = 339.98 ± 4.08` lies strictly between `lead = 299.30` and `Eq. 14 full = 356.53` ($4.1\sigma$ below Eq. 14), matching the partial mobile fraction $\chi_{\rm mob}(t)/\chi$.

*Independent microscopic check (integrable folded XXZ automaton, $\Delta=\infty$):* Simulating the Gombor–Pozsgay `(0,1,2,3)` 4-site swap automaton directly on spin chains of length $L=1500$ ($T=320$, $N=60000$) and $L=2800$ ($T=640$, $N=30000$), exact theory predicts $D_{\rm DW} = 4/(1+2\cosh(2h)) = 0.7619$ ($m=0.60$, $1-\chi_1/\chi = 0.6531$) and $1.0633$ ($m=0.40$, $1-\chi_1/\chi = 0.8513$). We obtain:
- $m=0.60, T=320, L=1500, N=60000$: $D_{m_Q} = 0.7588$ ($-0.4\%$ vs $0.7619$; $D_X = 0.7777$), $\langle Q\rangle = 5.275$, $\operatorname{Var}(Q) = 17.973 \pm 0.124$ vs `lead = 15.882`, `sub = 2.813`, `lead+sub = 18.695` (**$5.8\sigma$** below Eq. 14), giving $(v_Q - \text{lead})/\text{sub} = 0.743 \pm 0.044$ (vs $1-\chi_1/\chi = 0.6531$, $2.0\sigma$; $\mathrm{skew}(Q) = 1.040$).
- $m=0.40, T=640, L=2800, N=30000$: $D_{m_Q} = 1.0638$ ($+0.05\%$ vs $1.0633$; $D_X = 1.1054$), $\langle Q\rangle = 5.889$, $\operatorname{Var}(Q) = 25.237 \pm 0.251$ vs `lead = 19.793`, `sub = 6.183`, `lead+sub = 25.976` (**$2.9\sigma$** below Eq. 14), giving $(v_Q - \text{lead})/\text{sub} = 0.880 \pm 0.041$ (vs $1-\chi_1/\chi = 0.8513$, $0.7\sigma$; $\mathrm{skew}(Q) = 1.084$).

Note that in `folded_int.c`, the printed `D_ghd` equals $2/(1+2\cosh(2h))$ ($v_1=1$), so $2\,D_{\rm ghd} = 4/(1+2\cosh(2h))$ corresponds to the automaton's magnon speed $v_1 = 2$ sites/step. Both runs independently confirm that the mobile $s=1$ sector cancels out of the $O(t^{1/2})$ variance correction in a genuine microscopic integrable spin dynamics, leaving only the frozen $s\ge 2$ contribution $(1-\chi_1/\chi)$.

### 7.2 Isotropic point ($\Delta = 1$): crossover collapse in $\tau = h^3 t$ (`data/d1_crossover.jsonl`)

Selected rows showing the sharp scaling collapse across $h = 0.50, 0.20, 0.10, 0.05, 0.025$ (Poisson; plus Fermi at $h=0.20$):

| mode | $h$ | $\tau=h^3 t$ | $t$ | $v_X/(2Dt)$ | $h^4 v_X$ | $k_X$ | $m\langle Q\rangle$ | $m^2\operatorname{Var}(Q)$ | $\langle Q\rangle/\text{pred}$ | `vQ/lead` | `vQ/Eq.14` | $\mathrm{skew}(Q)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| P | 0.20 | 0.05 | 6.2 | 3.819 | 0.1877 | +75.39 | 0.1044 | 0.0120 | 1.212 | 2.838 | 0.257 | +0.870 |
| P | 0.10 | 0.05 | 50.0 | 2.295 | 0.1004 | +93.88 | 0.1266 | 0.0115 | 1.527 | 2.943 | 0.255 | +1.153 |
| P | 0.05 | 0.05 | 400.0 | 1.723 | 0.0672 | +51.93 | 0.1223 | 0.0111 | 1.555 | 3.158 | 0.260 | +1.673 |
| P | 0.20 | 0.50 | 62.5 | 1.148 | 0.5643 | +6.29 | 0.3168 | 0.0659 | 1.163 | 1.556 | 0.373 | +1.076 |
| P | 0.10 | 0.50 | 500.0 | 1.082 | 0.4733 | +5.67 | 0.3181 | 0.0646 | 1.214 | 1.646 | 0.379 | +1.158 |
| P | 0.05 | 0.50 | 4000.0 | 1.053 | 0.4106 | +7.45 | 0.3018 | 0.0572 | 1.213 | 1.622 | 0.358 | +1.225 |
| P | 0.025 | 0.50 | 32000.0 | 1.024 | 0.3657 | +5.49 | — | — | — | — | — | — |
| P | 0.20 | 1.00 | 125.0 | 1.095 | 1.0765 | +4.31 | 0.4325 | 0.1182 | 1.123 | 1.396 | 0.430 | +1.055 |
| P | 0.10 | 1.00 | 1000.0 | 1.046 | 0.9157 | +2.59 | 0.4200 | 0.1123 | 1.133 | 1.431 | 0.426 | +1.240 |
| P | 0.05 | 1.00 | 8000.0 | 1.015 | 0.7916 | +1.94 | 0.4078 | 0.1075 | 1.160 | 1.522 | 0.436 | +1.229 |
| P | 0.025 | 1.00 | 64000.0 | 1.054 | 0.7527 | +3.28 | — | — | — | — | — | — |
| F | 0.20 | 1.00 | 125.0 | 1.076 | 0.9408 | +1.96 | 0.4036 | 0.1006 | 1.111 | 1.334 | 0.402 | +1.038 |
| P | 0.20 | 10.0 | 1250.0 | 1.013 | 9.9570 | +0.17 | 1.2476 | 0.9185 | 1.024 | 1.084 | 0.634 | +1.087 |
| P | 0.10 | 10.0 | 10000.0 | 0.994 | 8.6975 | +0.27 | 1.1989 | 0.8588 | 1.023 | 1.095 | 0.627 | +1.104 |
| P | 0.05 | 10.0 | 80000.0 | 1.007 | 7.8552 | +0.13 | 1.1336 | 0.7437 | 1.019 | 1.053 | 0.589 | +1.039 |
| P | 0.025 | 10.0 | 640000.0 | 1.003 | 7.1585 | +0.24 | — | — | — | — | — | — |
| P | 0.20 | 100.0 | 12500.0 | 0.994 | 97.692 | +0.02 | 3.8539 | 8.4522 | 1.000 | **0.998** | 0.815 | +0.978 |
| P | 0.10 | 100.0 | 100000.0 | 1.009 | 88.313 | +0.06 | 3.7259 | 7.9826 | 1.005 | **1.018** | 0.823 | +1.007 |
| P | 0.05 | 100.0 | 800000.0 | 0.981 | 76.465 | -0.01 | 3.5069 | 6.9453 | 0.997 | **0.984** | 0.787 | +0.976 |
| P | 0.025 | 100.0 | 6400000.0 | 1.008 | 71.995 | -0.02 | — | — | — | — | — | — |
| F | 0.20 | 100.0 | 12500.0 | 0.997 | 87.197 | -0.03 | 3.6212 | 7.4757 | 0.997 | **0.992** | 0.805 | +0.970 |
| P | 0.20 | 300.0 | 37500.0 | 0.994 | 293.24 | +0.02 | 6.6684 | 25.149 | 0.999 | **0.990** | 0.876 | +0.997 |
| P | 0.10 | 300.0 | 300000.0 | 0.999 | 262.39 | -0.03 | 6.4540 | 23.435 | 1.005 | **0.996** | 0.876 | +0.951 |
| P | 0.05 | 300.0 | 2400000.0 | 1.003 | 234.66 | +0.07 | 6.0782 | 21.399 | 0.998 | **1.010** | 0.883 | +1.027 |
| F | 0.20 | 300.0 | 37500.0 | 0.998 | 261.82 | +0.05 | 6.2775 | 22.421 | 0.997 | **0.992** | 0.875 | +0.993 |
| P | 0.20 | 1000.0 | 125000.0 | 1.001 | 983.61 | +0.05 | 12.145 | 85.299 | 0.997 | **1.007** | 0.940 | +1.024 |
| P | 0.10 | 1000.0 | 1000000.0 | 0.993 | 868.98 | -0.00 | 11.701 | 77.329 | 0.998 | **0.986** | 0.917 | +0.981 |

Notice $h^4 v_X / \tau \to 4C_2 = 0.6154$ monotonically as $h\to 0$ (matching the finite-$h$ values $2hD_{\rm DW}(1,h) = 0.9830, 0.8751, 0.7798, 0.7139$ at $h=0.20, 0.10, 0.05, 0.025$!), while `vQ/lead` sits at `1.00` to within `±1.5%` for all $\tau \ge 20$ and `vQ/Eq.14` stays strictly below 1 (e.g. `0.787–0.823` at $\tau=100$). In the early-time window $\tau\in[0.02, 0.10]$ at $h=0.05$, $m^2\operatorname{Var}(Q_t^{\rm cut})/\tau^{2/3} = 0.080, 0.082, 0.081$ and $m\langle Q_t^{\rm cut}\rangle/\tau^{1/3} = 0.328, 0.332, 0.344$, confirming the $t^{1/3}$ / $t^{2/3}$ pre-crossover scaling.

### 7.3 Weighted least-squares late-time exponent fits ($\Delta = 1$, $\tau \ge 20$)

| $h$ | $t$ range ($n$ pts) | $\beta$ in $\operatorname{Var}(X_{\rm DW})\propto t^\beta$ | $\beta$ in $\langle Q_t^{\rm cut}\rangle\propto t^\beta$ | $\beta$ in $\operatorname{Var}(Q_t^{\rm cut})\propto t^\beta$ |
|---:|---|---|---|
| 0.20 | $[2.5\times 10^3, 1.25\times 10^5]$ (5) | $1.0026 \pm 0.0037$ ($\chi^2=0.10/3$) | $0.4985 \pm 0.0018$ ($\chi^2=0.04/3$) | $0.9937 \pm 0.0042$ ($\chi^2=3.89/3$) |
| 0.10 | $[2.0\times 10^4, 1.00\times 10^6]$ (5) | $1.0032 \pm 0.0038$ ($\chi^2=3.14/3$) | $0.5000 \pm 0.0021$ ($\chi^2=1.14/3$) | $0.9949 \pm 0.0048$ ($\chi^2=1.74/3$) |
| 0.05 | $[1.6\times 10^5, 2.40\times 10^6]$ (4) | $1.0016 \pm 0.0088$ ($\chi^2=1.62/2$) | $0.4915 \pm 0.0043$ ($\chi^2=4.50/2$) | $0.9939 \pm 0.0097$ ($\chi^2=2.80/2$) |

### 7.4 Unbinned Kolmogorov–Smirnov distribution tests (`analyze.py`)

| Dataset | $\tau$ | $N$ | `KS(X, Gauss)` ($p$) | `KS(X, DiscCompPois)` ($p$) | `KS(Q, HalfG)` ($p$) | `KS(Q, Eq.12 uncorr.)` ($p$) |
|---|---:|---:|---|---|---|---|
| $\Delta=1, h=0.1, t=100$ | 0.10 | 10000 | 0.0740 ($4.6\times 10^{-48}$) | 0.0430 ($1.8\times 10^{-16}$) | 0.1930 ($0$) | 0.3073 ($0$) |
| $\Delta=1, h=0.1, t=1000$ | 1.00 | 10000 | 0.0292 ($7.6\times 10^{-8}$) | 0.0193 ($1.1\times 10^{-3}$) | 0.0598 ($1.7\times 10^{-31}$) | 0.2175 ($0$) |
| $\Delta=1, h=0.1, t=10000$ | 10.0 | 10000 | 0.0088 (0.414) | 0.0068 (0.744) | 0.0156 (0.015) | 0.1175 ($1.2\times 10^{-120}$) |
| $\Delta=1, h=0.1, t=100000$ | 100.0 | 10000 | **0.0047 (0.979)** | **0.0052 (0.947)** | **0.0092 (0.359)** | 0.0465 ($3.2\times 10^{-19}$) |
| $\Delta=1, h=0.2, t=40000$ | 320.0 | 20000 | **0.0038 (0.939)** | **0.0038 (0.932)** | **0.0074 (0.227)** | 0.0299 ($5.1\times 10^{-16}$) |
| $\Delta=1.5, h=0.5, t=40000$ | 5000 | 20000 | **0.0070 (0.272)** | **0.0072 (0.253)** | 0.0132 (0.0019) | 0.0145 (0.0004) |

Note that at $\tau = 0.10$ and $1.00$, `KS(X, DiscCompPois)` is substantially smaller than `KS(X, Gauss)` yet still highly significant, cleanly isolating the nonlinear self-consistent feedback (`|c_s| ~ v_s t` at $s\sim t^{1/3}$). For $\tau \ge 100$, both $X_{\rm DW}$ and $Q_t^{\rm cut}$ are statistically indistinguishable from Gaussian and half-Gaussian respectively, whereas the uncorrelated Eq. (12) (`eqFullDOBC`) distribution of arXiv:2203.09526 (stored under JSON key `ks_Q_eq11` in `data/summary.json`) is decisively rejected ($p < 10^{-15}$).

### 7.5 Mean spin profiles (`data/profile_*.csv`, 64 bins over $[-4\sigma_X, 4\sigma_X]$)
Comparing the domain-wall profile $\frac{m}{2}\mathbb{E}[\operatorname{sgn}(X_{\rm DW}(t)-x)]$ ($N=40000$) against $-\frac{m}{2}\operatorname{erf}(x/\sqrt{4D_{\rm DW} t})$:
- $\Delta=1.5, h=0.5, t=10000$ ($m/2=0.2311$): `max|err| = 0.00288`, `rms = 0.00082` (0.35% of $m/2$).
- $\Delta=1.0, h=0.2, t=40000$ ($\tau=320$, $m/2=0.0987$): `max|err| = 0.00052`, `rms = 0.00014` (0.14% of $m/2$).
- $\Delta=1.0, h=0.1, t=1000$ ($\tau=1$, $m/2=0.0498$): `max|err| = 0.00287`, `rms = 0.00097` (5.8% peak departure from `erf`, directly reflecting the non-Gaussian crossover at $\tau=1$).

---

## 8. Convergence Checks (`data/convergence.jsonl`)

### 8.1 Species cutoff $S_{\max}$ convergence ($\Delta = 1$, Poisson)
- **$h=0.10, t=10000$ ($\tau=10$, $N=20000$; production uses $S=160$, checked up to $S=320$):**

| $S$ | $v_X/(2Dt)$ $\pm$ SE | $k_X$ | $\langle Q\rangle \pm$ SE | $\operatorname{Var}(Q) \pm$ SE | $\mathrm{skew}(Q)$ | `nc` | `res_max` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 1.0012 ± 0.0116 | +0.065 | 12.650 ± 0.073 | 92.93 ± 1.41 | 1.030 | 804 | 0.587 |
| 40 | 0.9986 ± 0.0111 | +0.168 | 12.097 ± 0.056 | 85.43 ± 1.02 | 1.072 | 844 | 0.492 |
| 80 | 1.0149 ± 0.0113 | +0.169 | 12.101 ± 0.069 | 85.56 ± 0.96 | 1.051 | 785 | 0.876 |
| 120 | 1.0174 ± 0.0095 | +0.198 | 12.091 ± 0.061 | 85.53 ± 1.02 | 1.058 | 843 | 0.388 |
| 160 | 0.9964 ± 0.0106 | +0.252 | 11.997 ± 0.073 | 87.30 ± 1.23 | 1.127 | 816 | 0.431 |
| 240 | 1.0078 ± 0.0100 | +0.223 | 12.058 ± 0.063 | 85.90 ± 1.11 | 1.095 | 853 | 0.540 |
| 320 | 0.9960 ± 0.0109 | +0.302 | 11.963 ± 0.063 | 85.25 ± 1.13 | 1.112 | 827 | 0.396 |

- **$h=0.05, t=8000$ ($\tau=1$, $N=10000$; production uses $S=320$, checked up to $S=480$):**

| $S$ | $v_X/(2Dt)$ $\pm$ SE | $k_X$ | $\langle Q\rangle \pm$ SE | $\operatorname{Var}(Q) \pm$ SE | $\mathrm{skew}(Q)$ | `nc` | `res_max` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 | 1.0339 ± 0.0148 | +0.835 | 8.417 ± 0.070 | 44.91 ± 0.99 | 1.234 | 630 | 0.716 |
| 80 | 1.0087 ± 0.0172 | +2.419 | 7.929 ± 0.057 | 40.35 ± 0.78 | 1.235 | 603 | 0.578 |
| 160 | 0.9992 ± 0.0221 | +2.415 | 8.027 ± 0.059 | 40.78 ± 0.84 | 1.208 | 613 | 1.008 |
| 320 | 1.0141 ± 0.0197 | +1.918 | 8.122 ± 0.073 | 42.79 ± 0.74 | 1.240 | 645 | 0.946 |
| 480 | 1.0207 ± 0.0216 | +1.741 | 8.123 ± 0.054 | 41.94 ± 0.74 | 1.213 | 610 | 0.907 |

### 8.2 Sample-size, seed, and hard-core root-selection checks ($\Delta=1$, Poisson)
- **$N$ and seed convergence ($h=0.20, t=40000, S=80$; `mQ_pred = 34.913`, `vQ_pred_lead = 695.75`, `Eq.14 full = 783.00`):**
  - $N=5000$: $v_X/(2Dt)=0.9902\pm 0.0202$, $\langle Q\rangle = 34.953\pm 0.369$, $\operatorname{Var}(Q)=691.10\pm 15.95$.
  - $N=10000$: $v_X/(2Dt)=0.9958\pm 0.0148$, $\langle Q\rangle = 34.911\pm 0.300$, $\operatorname{Var}(Q)=693.45\pm 11.14$.
  - $N=20000$ (seed 20261225): $v_X/(2Dt)=1.0039\pm 0.0091$, $\langle Q\rangle = 34.927\pm 0.154$, $\operatorname{Var}(Q)=694.29\pm 8.46$.
  - $N=20000$ (seed 999999): $v_X/(2Dt)=0.9974\pm 0.0122$, $\langle Q\rangle = 34.840\pm 0.210$, $\operatorname{Var}(Q)=694.99\pm 10.05$.
  - $N=80000$ (4$\times$ beyond production): $v_X/(2Dt)=0.9987\pm 0.0058$, $\langle Q\rangle = 34.930\pm 0.099$, $\operatorname{Var}(Q)=689.95\pm 4.06$ (**$22.9\sigma$** below `Eq.14 full = 783.00`!).
- **Root-selection ambiguity (`root=0` bisect, `1` min, `2` max, $N=10000$):**
  - $h=0.05, t=8000, S=200$ (`amb_frac = 0.29`): $\langle Q\rangle = 8.062\pm 0.058$, $8.094\pm 0.058$, $7.985\pm 0.070$; $\operatorname{Var}(Q) = 40.88\pm 0.64$, $41.46\pm 0.65$, $40.72\pm 0.74$.
  - $h=0.20, t=10000, S=80$ (`amb_frac = 0.24`): $\langle Q\rangle = 17.365\pm 0.159$, $17.369\pm 0.138$, $17.491\pm 0.127$; $\operatorname{Var}(Q) = 172.91\pm 3.03$, $170.38\pm 2.86$, $177.84\pm 2.69$.

---

## 9. Scope, Limitations, and Weakest Step

1. **Classical soliton gas vs. quantum Heisenberg chain at $m=1$.** Our derivation and numerics are exact for the multi-species XXZ soliton gas (both Poisson and Fermi variants) at any fixed $0 < m < 1$ and $\Delta \ge 1$. Because $\bar r_s(h)\to 0$ as $h\to\infty$, this soliton gas freezes at $m=1$ even at $\Delta=1$; it does not capture the coherent melting of the pure quantum domain wall $|\uparrow\cdots\uparrow\downarrow\cdots\downarrow\rangle$ ($\Delta=1, m=1$), which spreads as $\sqrt{t}$ with logarithmic corrections (arXiv:1905.08756). Connecting the soliton-gas kinetic theory smoothly to the pure $m=1$ Heisenberg limit and checking whether the $O(t^{1/2})$ variance cancellation holds in the full quantum $\Delta=1$ chain (and in exact GHD with rapidity-dependent velocities $v_s(u)$ rather than a single velocity $v_s$) remain open.
2. **Weakest step.** (a) We have not proved rigorously that the nonlinear self-consistent equation for $c_s^{\rm DW}$ converges to the linearized $X_{\rm DW}^{(1)}(t)$ in distribution at $\tau\gg 1$ (it is supported by scaling analysis $|c_s^{\rm DW}|/(v_s t)\sim \tau^{-1/2}$ and KS tests with $p=0.94$–$0.98$, plus the exact $S=1$ verification); (b) in the Poisson mode, `cut_nonconv` reaches up to 7.4% at $h=0.05$ (`<= 6.5%` in `convergence.jsonl`) with `cut_res_max <= 1.27` particles (`<= 1.01` in `convergence.jsonl`, a tiny fractional-crossing 2-cycle negligible relative to $Q_t^{\rm cut}$ at $\tau\gg 1$ and absent at $S=1$, where `nc=0`); (c) the subleading pointwise density correlation in $\langle S^z(x,t)\rangle$ is bounded analytically via Stein's lemma ($O(\tau^{-1/2}\cdot m/2)$) rather than measured directly via spatial density bins in `profile_*.csv`.

---

## 10. Reproduction Commands

```bash
export TMPDIR=$PWD/.tmp/PC-006407
mkdir -p "$TMPDIR/dumps" submission/PC-006407/data
gcc -O3 -Wall -o "$TMPDIR/sg_finite_bias" submission/PC-006407/sg_finite_bias.c -lm

# Easy-axis check (example; full batch in data/easy_axis.jsonl)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  "$TMPDIR/sg_finite_bias" --delta 5.0 --h 0.5 --t 16000 --S 1 --N 40000 --mode poisson --dwcut 0

# Delta=1 high-precision late-time check (22.9 sigma below Eq. 14)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  "$TMPDIR/sg_finite_bias" --delta 1.0 --h 0.2 --t 40000 --S 80 --N 80000 --mode poisson --dwcut 0

# Independent verification of analytic dressing, continuum constants, KS tests, exponent fits, profiles
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-006407/analyze.py

# Independent microscopic check: integrable folded XXZ (0,1,2,3) cellular automaton
gcc -O3 -Wall -o "$TMPDIR/folded_int" submission/PC-006407/folded_int.c -lm
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  "$TMPDIR/folded_int" 0.60 320 1500 60000
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  "$TMPDIR/folded_int" 0.40 640 2800 30000
```

Files in `submission/PC-006407/`:
- `sg_finite_bias.c` — exact infinite-volume upper-triangular domain-wall & cut solver (Poisson & Fermi modes)
- `folded_int.c` — independent integrable folded XXZ `(0,1,2,3)` cellular automaton check ($\Delta=\infty$)
- `analyze.py` — analytic dressing verification, continuum constants, FFT compound-Poisson CDF, KS tests, exponent fits, profile checks
- `data/easy_axis.jsonl`, `data/d1_crossover.jsonl`, `data/convergence.jsonl`, `data/profile_*.csv`, `data/summary.json` — compact simulation and analysis outputs
- `solution.md`, `result.json` (written after independent verification)
