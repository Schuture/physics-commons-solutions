# A large loss of correlations on most annuli

**Proved.** This is one of two main steps in the proof of the strict inequality $Y>p$. The analogue for *volume* is [Huang, Theorem 12.3](https://hexagonmath.org/pdf/2612.02399v2). A large volume need not by itself supply a large loss of spin correlations. Here the test is a magnetic field. The component exposed at each step is the one at the auxiliary spin representing this field. We use a different field on each annulus and control the partition functions in the change of order. This avoids needing an estimate for the capacity of a single current.

Use the notation, grid and bounds of [perforated.md](perforated.md), (A4), and $W_l=l^3\sqrt{g_l}$. Let $R=|y|\ge2$ and $C$ be the marked component in the critical $0y,\varnothing$ law. For some fixed dyadic $B>1$ take
\[
 \mathcal R=\{r=B^k:k\ge0,\ r\le R^{1/4}\},\qquad n=|\mathcal R|.
\]
For arbitrary $N>0$ and $0<\theta<1$ there is a $\delta>0$ such that, except with probability at most $C_{N,\theta}R^{-N}$, at least $(1-\theta)n$ of the scales satisfy
\[
             (G-G_{F-C})(V_r,V_r)\ge\delta g_r .\tag{G1}
\]
The power $1/4$ just reserves room for later uses. In particular $B$ will be fixed **before** the field strength in scale units.

## G1. The two orders of exposure

For a finite zero-field graph $H$ and a nonnegative field $h$ use the notation of (F3), $\Phi_H(h)=\langle e^{h\cdot X}\rangle_H$. Put a new spin $g$ (the ghost) with couplings $h_i$ to the sites and call the augmented graph $H^h$. The letter $g$ used with a length subscript continues to mean the axial pair. In two independent zero-source currents on $H^h$ let $A$ be the component of $g$ with $g$ omitted. For a deterministic site set $D$ put
\[
       r_H(D;h)=\Phi_{H-D}(h)/\Phi_H(h).
\]
Always use only the fields on surviving sites. Write $d\mu_H^{ij}(D)$ for the $ij,\varnothing$ component law in units of the spin pair, as in (PZ3), including for tests $i,j$. For any nonnegative function $f$,
\[
 \mathbb E_{H^h}\int f(A,D)\,d\mu_{H-A}^{ij}(D)
   =\int r_H(D;h)^2\,\mathbb E_{(H-D)^h} f(A,D)\,d\mu_H^{ij}(D).
 \tag{G2}
\]
This counts the two currents on the augmented graph with sources $ij,\varnothing$ and the marked component missing $g$. Expose $A$ or $D$ first and use the two vacant cuts. The partition function of the augmented graph relative to $H$ is $\Phi_H(h)$, and both currents require this normalization. With $f=1$ either side equals the truncated spin pair $K_h^H(i,j)$ by (I2).

We use
\[
        1\ge r_H(D;h)^2\ge
          \exp\big(-(G_H-G_{H-D})(h,h)\big).
        \tag{G3}
\]
To prove the lower bound, use the bond derivative of $m_H(a;h)$ after (F3). Each term in it is bounded by replacing the squared ratio by one, by Griffiths, and the mean at $v$ on the complement by the zero-field row there against $h$, by (I2). The resulting sum is precisely $\partial_{K_{ij}}G_H(a,h)$, by differentiating the same identity at zero field. Integrate first in the couplings that isolate $D$. Removing the isolated spins keeps the mean-loss bound because $\tanh h_i\le h_i$. Integrate the difference of the means in direction $h$ from zero to obtain (G3).

### Wiring estimates

Some uniform bounds used with (G2) are detailed here. All hold also on arbitrary subgraphs of $F$. In any finite graph write $m_H(z\mid P)$ for a zero-field plus pin. For a set $P$, in the augmented graph
\[
   \Pr_{H^h}(A\cap P\ne\varnothing)\le m_{H^h}(g\mid P)^2 .
   \tag{G4}
\]
Join $P$ to another ghost by edges of strength $k$ and let $k\to\infty$. The probability of a miss can only decrease. For each possible component of $g$ missing $P$ the connected weight is unchanged and the two complementary partition ratios decrease by Griffiths, as in (F5). All sites in $P$ connect to the second ghost in the limit since, conditional on edge parities, an added edge has probability at most $1/\cosh k$ of having zero count. Apply (F1) to the two ghosts. This is the wiring argument of [Goel, disordered paper Lemma 5.3](https://hexagonmath.org/pdf/2612.03280v1).

If one ghost is wired to $Q_s$ and the other has arbitrary nonnegative couplings to sites outside the open cube of radius $t\ge C_0s$, their pair is at most
\[
                    C\sqrt{g_t/g_s} .\tag{G5}
\]
Increase both couplings and the graph up to the full critical lattice with the two pins, using finite boxes first. The second ghost is exterior to the intact neighbourhood of $Q_s$ in the graph **before** the inner pin. Apply (A4) to bound its mean under this pin by its pair with the centre divided by $\sqrt{g_s}$ up to a constant. Bound the latter pair by $C\sqrt{g_t}$ by (A2) or comparison with an exterior plus shell. A single site at distance $t$ in place of the outer ghost gives the sharper bound $C g_t/\sqrt{g_s}$, by the critical pair bound. These statements apply equally with the roles of the two ghosts exchanged. Deleting sites or bonds before applying the bounds does not increase the ghost pair.

We also use a log odds form. For sets $P,U$ that are disjoint, the maximum absolute log cross ratio of probabilities of two assignments on each set, at **any** fixed real fields, is bounded by $4\operatorname{arctanh} q$, where $q$ is the zero-field pair with the two sets separately wired. See H Lemma 14.5. Here is the proof. At the given field the largest cross ratio is attained by the two constant assignments on each set. Indeed flipping individual signs on one set gives log odds increasing in the pins on the other set, by monotone coupling. For any intermediate assignment the log ratio to the minus assignment increases in the other pins, and its difference from the log ratio of plus to minus decreases. For two intermediate assignments bound the two log increments by going from the second set's lower extreme to one of the two assignments and from there to the upper extreme. In formulas let $L_i(j)$ be the log ratio for $i$ to minus on $P$ at $j$ on $U$. Then
\[
 L_i(j)-L_i(j')\le L_+(+)-L_+(j'),\qquad
 L_{i'}(j')-L_{i'}(j)\le L_+(j')-L_+(-).
\]
For the constant assignments attach two ghosts with large couplings. Their two-spin marginal has weight proportional to $\exp(Jab+v a+w b)$ on $a,b=\pm1$, with $4J$ its log cross ratio. Balance with fields $-v,-w$ on the ghosts. Their covariance becomes $\tanh J$, bounded by the pair with all fields removed by [DSS Corollary 1.3](https://arxiv.org/pdf/2107.09243). Take limits. The argument permits common pins by field limits. Thus bounds for several subsets of $P$ add by changing assignments successively, also when other spins are already pinned. A log cross ratio bound $D_*$ implies that the conditional probability of any assignment on $U$ given any assignment on $P$ is within factors $e^{\pm D_*}$ of its marginal. Clear denominators and sum over the other assignments.

In particular fix a large dyadic $L$. Let $h$ be supported in $E_r$, and let all changes from $F$ to $H$ be in $Q_{\lfloor r/L\rfloor}$ or outside $Q_{Lr}$, allowing incident edges. In finite boxes these are changes from the same full box. For arbitrary $D$,
\[
              r_H(D;h)\ge c\,r_F(D;h).
              \tag{G6}
\]
Use Griffiths for $\Phi_H\le\Phi_F$ in the denominator. In the numerator condition on the spins remaining on two separating layers at radii about $2r/L$ and $Lr/2$. In $H-D$ their joint log cross ratio with $E_r$ is bounded by a constant independent of $h,D$, using (G5) twice and the additive bound just proved. The middle conditional law is the same in $F-D$. Thus averaging with any new distribution on the layers increases $\Phi_{H-D}(h)$ by at most a constant factor. We use only $r$ larger than a fixed multiple of $L$. By (G4) and (G5), for sufficiently large fixed $L$, in $(H-D)^h$ the probability that
\[
                 A\subset\{r/L<|z|< Lr\} \tag{G7}
\]
is at least $1/2$, uniformly even for very large fields on $E_r$. Indeed for an inner hit bound the second ghost by wiring all sites at distances at least $2r$, and for an outer hit bound the first ghost by wiring $Q_{6r}$.


## G2. A single field

We prove the following estimate on a graph $H\subset F$ that agrees with $F$ at least on the band $[r,7r]$. Use $1\le l\le r$ and $h=1_{E_r}/W_l$. Take single sites $i$ inside $Q_r$ and $j$ outside $Q_{8r-1}$. Then for some $b>0$,
\[
        \mathbb E_{H^h} G_{H-A}(i,j)=K_h^H(i,j)
                     \le C(l/r)^b g_r .\tag{G8}
\]
We use (PZ6) as in the random flag method of H §12.2. The bound on a visit to a small cube below is for the component of a field ghost and will be used with an **arbitrary** marked component already deleted.

First, in any $J\subset F$, the positive mean at any site under fields bounded by $1/W_l$ is at most $C\sqrt{g_l}$. Compare with the full critical lattice, impose a plus shell of radius $l$, use (A2) at zero field and integrate the susceptibility bound (I2) in the interior, at cost $C l^3g_l/W_l$. At $i$ the stronger bound $m_H(i;h)\le C\sqrt{g_r}$ follows by separation. By concavity along the ray $h$ from (I2) we get
\[
                \sum_{z\in E_r} K_h^H(i,z)
                 \le W_l m_H(i;h)\le C W_l\sqrt{g_r} .
                 \tag{G9}
\]

For the ghost component $A$ in two vacua on $J^h$, any cube $P=Q_d(z)$ satisfies
\[
               \Pr(A\cap P\ne\varnothing)\le C g_l/g_d .
               \tag{G10}
\]
It suffices to consider $d\le l/M$ with $M$ large fixed. First exclude occupied field edges at sites within $Md$ of $z$. Their expected total count in the two currents is $2\sum h_u m_J(u;h)\le C(d/l)^3$ in that cube by differentiation, at most $C g_l/g_d$. Conditional on all those edges being empty we have the vacuum pair for the remaining field $\tilde h$. Use (G4). With
\[
 F_P(k)=\tfrac12\log\frac{\Phi_J(k\mid P+)}{\Phi_J(k\mid P-)}
       =\operatorname{arctanh} m_{J^k}(g\mid P)
\]
where the two $\Phi$'s are conditional moment generating functions, the part of $\tilde h$ at distances at least $l$ gives $F_P\le C\sqrt{g_l/g_d}$ by (G5). Add the rest. At any fields the derivative in $k_u$ is at most $m_J(u\mid P)$ by [DSS Theorem 1.1](https://arxiv.org/pdf/2107.09243), applied to opposite pins with the remaining fields common. By the single-site version of (G5), the increase in $F_P$ is at most
\[
    \frac C{W_l\sqrt{g_d}}\sum_{Md\lesssim t\lesssim l} t^3g_t
           \le C\sqrt{g_l/g_d}
\]
on dyadic shells, taking $M$ large for (A4). Square this bound on the total using $\tanh u\le u$ to prove (G10). Empty pins have zero effect.

Take a uniform integer layer $S$ at radii in $[7r/2,4r]$ and apply (PZ6) to $H-A$ with $m=r$ and top side the largest dyadic side at most $\tau r$. We can reduce $\tau$ by an absolute factor. A first failure of a cube $B$ of side $s$ requires $A$ within
\[
                   d=\lceil C_1 s(r/s)^{2\alpha}\rceil
\]
of its corner. Indeed choose $C_1$ sufficiently large, then $\tau$ small, so $d<r/4$. If no such visit occurs, a full cube around $B$ is intact and (PZ2) gives $d_{H-A}(B)\le C g_d\le(s/r)^\alpha g_s$.

Use $I_B$ for the indicator of a visit to that $d$-cube, and one for a top cube. By (G2),
\[
    \mathbb E_{H^h}\big[I_B G_{H-A}(i,V_B)\big]
      \le C(g_l/g_d) K_h^H(i,V_B).
      \tag{G11}
\]
Indeed after exposing the new mark first, the graph for the ghost is $(H-D)^h$, so (G10) applies, and (G2) with no indicator supplies the remaining integral. For a top cube use $d\asymp_\tau r$, allowing a constant depending on $\tau$. This bound retains the small row sum in (G9) as well as the low probability of a visit.

Use $q=Cg_r$ in (PZ6), and the probability at most $Cs/r$ of a layer meeting a given cube. At a fixed side $s$ the expected contribution to $p_S(i)^2/g_r$ is at most
\[
 \begin{split}
 \frac{C s}{r g_s}\frac{g_l}{g_d}\frac1{s^3}
       W_l\sqrt{g_r}
  &=C(r/s)^2 \frac{g_r}{g_s}\frac{g_l}{g_d}\frac{W_l}{W_r}\\
  &\le C(s/r)^{2p_--2-2\alpha p_+}(l/r)^{3-3p_+/2}.
 \end{split}
\]
Here (A1+) gives $g_s/g_d\le C(r/s)^{2\alpha p_+}$ and $g_l/g_r\le C(r/l)^{p_+}$. Both exponents in the last line are positive. Sum and apply (PZ2) with $p_S(j)\le C\sqrt{g_r}$, using Cauchy–Schwarz. This proves (G8) with $b=(3-3p_+/2)/2$. Bounded radii cost only an absolute constant.

## G3. Several annuli

Choose the dyadic ratio $B$ much larger than $(100L)^2$. Use only $r$ with $r/(16L)$ a large integer and $1000Lr<R$. Of the radii in $\mathcal R$ these restrictions cost at most a fixed number for large $R$. Choose a small constant $\eta>0$ later, take $l_r=\lfloor\eta r\rfloor$ and discard the fixed number of radii with $\eta r<2$. Let $\mathcal S$ be any deterministic subset of the retained radii of size $m$. Give each of them its own field $h_r=1_{E_r}/W_{l_r}$.

Start with $F$, or a free box sufficiently large to contain the marks and all the annuli and cuts. For each $r\in\mathcal S$ in increasing order, on the graph $H$ then remaining, draw two vacua on $H^{h_r}$, delete the ghost component and discard the ghost. Require (G7) at every step, stopping with weight zero on failure. Denote success by $\mathcal E$ and the final graph by $J$. On every successful history the graph before each step has all its previous deletions inside $Q_{\lfloor r/L\rfloor}$. Repeated (G2), then (G6) and (G7) in the other order, give
\[
   \mathbb E[1_{\mathcal E}G_J(0,y)]
       \ge (c^2/2)^m\int\prod_{r\in\mathcal S} r_F(D;h_r)^2\,d\mu_F^{0y}(D).
       \tag{G12}
\]
More explicitly, in the new integral, after drawing $D$ the next ghost component has law on $(H-D)^{h_r}$. Its weight is multiplied by $r_H(D;h_r)^2$. The graph $H$ for this weight is obtained from the starting graph by deleting only the earlier ghost components, so it still contains $D$. Identity (G2) for arbitrary functions of the history gives this description by induction backwards from the last step. Each weight is bounded below on preceding successes by (G6), and each further conditional success probability is at least $1/2$.

For the reverse estimate set $I_r=V_{r/(16L)}$ and $O_r=V_{16Lr}$. In the final graph, on success, both bands required by (PZ4) for each pair of cuts are intact. Apply (PZ4) at each cut in order to obtain
\[
        G_J(0,y)\le C G(0,y)
             \prod_{r\in\mathcal S} C_L\,G_J(I_r,O_r)/g_r .
\]
Indeed each cut divides by its own $g$ up to an absolute constant. Each link ending at the next inner test is bounded by the full pair at that inner scale up to a constant, and the last link to $y$ costs $C g_R$. We have used the infinite $G$ for these upper bounds. For the factor at $r$ increase the graph to the one just **after** that step by Griffiths. Its conditional mean given the previous successful history is bounded, after division by $g_r$, by $C\eta^b$ by (G8), even dropping the success requirement at that step. Integrate backwards in the original order of exposure. Thus in infinite volume
\[
          \mathbb E^{0y,0}\prod_{r\in\mathcal S} r_F(C;h_r)^2
                    \le C (C_L'\eta^b)^m .\tag{G13}
\]
The constants in this display are independent of $\eta$. If starting with boxes, (G12) has the box measure on its right, which passes to the full lattice at each fixed $R$ by (F7) and finite-support convergence.

By (A1+), $|E_r|^2g_r/W_{l_r}^2\le C_\eta$. Choose $\delta$ so that $C_\eta\delta\le1$. On the event of failure of (G1) for every $r\in\mathcal S$, the product in (G13) is at least $e^{-m}$ by (G3). For large enough $R$ a failure of the claimed count supplies a subset of size at least $\theta n/2$, even after the discarded scales. There are at most $2^n$ choices. Since $n\ge(\log R)/(4\log B)$, we can first fix $B$, next take $\eta$ small in terms of $N,\theta,B$, then take $\delta$ as indicated. This proves (G1), with bounded $R$ covered by increasing the constant.

**Computer-assisted (certified for the finite examples).** [Ghost enumeration](tests/ghost.py), [output](tests/ghost.txt), checks (G2) component by component, (G4), the log odds comparison for removal, the field-edge estimate, concavity, and (G12) with two steps. The test of (G3) for all deletion sets on two other graphs is in [pin.py](tests/pin.py), [output](tests/pin.txt).

