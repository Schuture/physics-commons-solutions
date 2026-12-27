# Passage to limits and a strict thermal inequality

**Proved as an implication of [A1–A6](lattice-inputs.md) for existence and the exponent formulas.** The explicit inequalities below also use (A1+). Let
\[
  p=-\lim_{k\to\infty}\frac{\log g_{2^k}}{k\log 2},\qquad
  Y=\lim_{k\to\infty}\frac{\log v_{2^k}}{k\log 2},\qquad E=3-Y .
\]
We prove existence and
\[
 \begin{gathered}
 1+10^{-11}\le p\le 3/2-10^{-9},\qquad p\le Y<3-p,\\
 \eta=p-1,\qquad
 \nu=\nu_2=1/Y,\qquad
 \beta_{\rm mag}=p/(2Y),\qquad \gamma=(3-p)/Y>1 .
 \end{gathered} \tag{X1}
\]
Here the disordered lengths have the conventions of [layers.md](layers.md), and $\gamma$ uses the disordered susceptibility. The magnetization is at zero field in the plus phase. These are logarithmic limits. For example $\log m_+(\beta_c+t)/\log t\to\beta_{\rm mag}$ as $t\downarrow0$. In this argument $E$ is defined by the lattice bond response, with no spectral identification required.

## X1. Fixed increments

For $p$ apply Cesàro averaging to the logarithms of the spin ratios of A6. For $Y$ we recall the NERV-WMY argument ([EXPONENT.md](https://github.com/NERV-WMY/ising-cubic-critical-lean/blob/74685f88775d08567d51a38a58a4c99a93553831/EXPONENT.md), `Beta/Growth.lean`, `volume_limit`). Set $u_k=\log v_{2^k}$. By A1 and monotonicity of $d$, every fixed-length increment is bounded, uniformly in $k$, and $\liminf u_k/(k\log 2)\ge\ell>1$. For all sufficiently large fixed $j$, A1 and (A6) give a positive lower bound for $8^j L_{k,j}$ as $k\to\infty$. Thus $c_j=\log\lim_k 8^j L_{k,j}$ is finite and
\[
        |u_{k+j}-u_k-c_j|\le 1+\log C=:D
            \quad(k\ge k_0(j)) .
\]
Summing on each residue class modulo $j$ traps the upper and lower limiting slopes per step between $(c_j-D)/j$ and $(c_j+D)/j$. Since $j$ is arbitrarily large the slopes coincide and $|c_j-jY\log 2|\le D$. The same summation, now between arbitrary indices, gives for every $\rho>0$ a constant $C_\rho$ with
\[
 C_\rho^{-1}(R/r)^{Y-\rho}\le v_R/v_r\le C_\rho(R/r)^{Y+\rho}
                  \qquad(1\le r\le R). \tag{X2}
\]
Indeed choose $2D/(j\log 2)<\rho$, absorb the initial segment up to $k_0(j)$ and the last incomplete block into the constant, then round by A1. The spin ratio has the analogous bounds with $Y$ replaced by $-p$ by its consecutive ratio limit and monotonicity. In particular $\log G_{\beta_c}(x)/\log|x|\to-p$ by axial comparison, uniformly in direction.

## X2. The two sides at a common radius

Take a fixed $\epsilon$ covered by both (C1) of [cooling.md](cooling.md) and (A5). Given small positive $t$ choose the **first** dyadic radius $r=r(t)$ with $tv_r\ge\epsilon$. It tends to infinity and satisfies
\[
                  \epsilon\le t v_r\le 8\epsilon.
\]
This uses monotonicity of $d$, allowing $v$ to have downward steps. The offsets $\epsilon/v_r$ and $\epsilon/v_{r/2}$ bracket $t$. Apply the two comparisons at $r$ and $r/2$ and use monotonicity in the coupling, including that of $\xi$ by the axial mass definition. The second-moment length is handled by (W4) without any monotonicity assumption on it. We obtain
\[
 \begin{split}
 m_+(\beta_c+t)^2&\asymp g_r,\\
 \chi(\beta_c-t)&\asymp r^3 g_r,\qquad
 \xi(\beta_c-t)\asymp \xi_2(\beta_c-t)\asymp r .
 \end{split} \tag{X3}
\]
Consequently $m_+(\beta_c+t)^2\,\xi(\beta_c-t)^3\asymp\chi(\beta_c-t)$, an estimate even at the level of multiplicative constants. Since $\log(1/t)=Y\log r+o(\log r)$, this proves the formulas in (X1). Working with offsets in temperature instead changes the offsets by asymptotically constant factors and leaves the logarithmic limits unchanged. The upper and lower limits on $p$ are given by [sharper.md](sharper.md) and [onesided.md](onesided.md). By [Duminil-Copin–Tassion, Theorem 2.1 part 1](https://arxiv.org/pdf/1502.03050) $m_+(\beta_c+t)^2\ge c t$ for small $t$, so $Y\ge p$.

The existence proof ends here. [The local cubic inequality](thermal.md) gives the stronger restriction $Y\le 2-p/3$, in particular $Y<3-p$ and $\gamma>1$ using (A1+). The next proof illustrates where strictness enters in terms of disjoint current clusters.

## X3. Why the upper bound on $Y$ is strict

Here is an argument using [Huang (H) Theorem 7.1, (7.4)](https://hexagonmath.org/pdf/2612.02399v2). We give the needed proof, which uses [finite.md](finite.md) and the critical power bounds. All sites in this section are at criticality. Let $x,y$ have distance $s>0$, and let $a,b$ be at least distance $R\ge 4s$ from $x$. Put $m=G(x,a)G(y,b)$. Then
\[
  0\le m-J(x,a,y,b)\le \frac{Cm}{1+\log(R/s)} . \tag{X4}
\]
The analogous estimate interchanging $a,b$ yields the same upper bound up to a factor for $\operatorname{Cov}(\sigma_x\sigma_y,\sigma_a\sigma_b)$ by (F1).

We use the bound $G(u,v')/G(u,v)=1+O(h/d)$ for $d=\|u-v\|_\infty$, $h=\|v'-v\|_\infty\le d/2$. This follows from the single-step transfer estimate in [profiles.md, P2](profiles.md), applied in finitely many patches of directions, and (P2) there. More explicitly, an axial step in any direction is at most two signed steps in a basis consisting of the dominant coordinate and the two diagonals selected there. Provided $d$ is large, the transfer bound for both steps is $C g_d/d$. Along a coordinate path of $O(h)$ steps every separation is comparable to $d$. Bounded distances follow by increasing the constant. This proves the bound in max norm.

For $R/s$ large take shells $W_l=\{l\le\|u-x\|_\infty<2l\}$ starting at $l=4s$ in ratio eight up to $R/8$, their number denoted by $N$. Put
\[
 w_l(u)=1_{W_l}(u)/\sum_{v\in W_l}G(x,v)^2,\qquad
          w=N^{-1}\sum_l w_l .
\]
Each $w_l$ has mass comparable to $g_l^{-2}$. With $\rho_l=s/l+l/R$, on $W_l$ each of $G(y,u)/G(x,u),G(a,u)/G(a,x),G(b,u)/G(b,y)$ is $1+O(\rho_l)$. The unsquared left side in (F9) with these weights is therefore $m(1+O(1/N))$.

Use the two groupings $xa|yb,xy|ab$ on the right. Write $D_{lt}$ for the double sum with weights $w_l,w_t$, including both groupings but omitting $J$. For $l=t$ the bracket $H_{xa}H_{yb}+H_{xy}H_{ab}$ is at most $C m g_l^2$, and $\sum_{v\in W_l}G(u,v)^2\le C l^3g_l^2$ on this shell by (A1+). Thus $D_{ll}\le C m$. For $l<t$ put $\zeta=l/t+\rho_l+\rho_t$. Uniformly on the ordered shells $G(u,v)=G(x,v)(1+O(l/t))$. Also
\[
 H_{xa}H_{yb}=m G(x,u)^2(1+O(\zeta)),\qquad
 H_{xy}H_{ab}\le C m g_l g_t .
\]
Indeed the leading terms use $x,y$ at $u$ and $a,b$ at $v$. Each swapped term costs a relative $O(g_t/g_l)=O(l/t)$. By the **exact** normalization of $w_l,w_t$, $D_{lt}=m(1+O(\zeta))$. Symmetry, $\sum_l\rho_l\le C$ and $\sum_{l<t}l/t\le C N$ give $N^{-2}\sum_{l,t}D_{lt}\le m(1+C/N)$. Inequality (F9) now gives (X4), using $J\le m$ and treating bounded $R/s$ separately by that inequality.

Apply this to the nested pairs of A6. With $r=2^k$, $b=2^j$, their covariance is at most $C g_{br}^2/j$. Consequently for every sufficiently large $j$ and all sufficiently large $k$ depending on $j$,
\[
  \frac{v_{br}}{v_r}\le \frac{C b^3 g_{br}}{j g_r},
       \qquad \frac{d_{br}}{g_{br}}\le \frac{C}{j}\frac{d_r}{g_r}.
\]
Choose a single $j$ with $C/j<1/2$ and iterate in $k$. This yields $Y<3-p$, and even a uniform power saving for the relative ratio. No quantitatively effective $j$ is claimed for this last step. In particular $1/(3-p)<\nu\le 1/p$ and $1/4<\beta_{\rm mag}\le1/2$.

**Computer-assisted (certified, finite examples only).** [Cycle calculations](tests/nested.py) with [output](tests/nested.txt) check the weighted (F9) with both groupings and the shell normalization. They are checks of finite algebra, without any asymptotic inference from cycles.

