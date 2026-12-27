# Tilted plane sums and the renewal equation

**Proved.** We now extend [the axial argument](axial.md) to every direction. This file establishes the real exponential estimates needed to repeat the renewal construction uniformly on a large disk of tilts. [The following file](all.md) proves the asymptotic formula. A uniform bound for the *tilted* kernel must be proved afresh. The small radius in (V9) need not accommodate these tilts.

Write $H_\lambda(n)=\sum_u G(n,u)e^{\lambda\cdot u/\xi}$, with $\lambda\in\mathbb R^2$ and Euclidean norm $|\lambda|\le9/10$. As before $H(0)=H_0(0)$. Put
\[
    \psi_\beta(\lambda)=\inf_{w\in\mathbb R^2}
                    \big(\xi\rho_\beta(1,w)-\lambda\cdot w\big).
\]
By (N8), uniformly in these tilts,
\[
     \psi_\beta(\lambda)=\sqrt{1-|\lambda|^2}+o(1).                    \tag{O1}
\]
Indeed $\xi\rho_\beta$ approaches Euclidean length in relative error, so the infima can be taken over a fixed compact set and one can minimize the limit explicitly. In particular $c\le\psi_\beta\le 1$. In bounds below write $\psi=\psi_\beta(\lambda)$.

## O1. Normalization at every distance

We have
\[
        H_\lambda(n)\asymp H(0)e^{-\psi n/\xi}
                                  \qquad(n\ge0).                      \tag{O2}
\]
Here are details of the extension of [Z1, tilted planes](spread.md). First at $n=jR$ set $M_j=e^{\mu jR}H_\lambda(jR)/H(0)$. Its log rate exists and is $(1-\psi)R/\xi$. In fact at fixed $\beta$ one summand at each fixed slope gives the lower rate by the definition of $\rho$. For the upper bound use (N7), keeping $|u|\le D jR$ first, where only polynomially many terms occur at fixed $\beta$. Outside, use
\[
      G(n,u)\le C A
              e^{-(1-\epsilon)\sqrt{n^2+|u|^2}/\xi}
          \quad(\max(n,|u|_\infty)\ge R)                              \tag{O3}
\]
from (N7)–(N8), with e.g. $\epsilon=1/50$. Thus the omitted contribution to $M_j$, even with a factor $(1+|u|/R)^2$, is at most $Ce^{-cj}$ for $D$ sufficiently large, uniformly by $H(0)\asymp R^2 A$. For $j=0$ also use the critical plane bound inside $Q_R$. For bounded $j$ the $M_j$ are uniformly bounded above, and everywhere they are at least $1/2$ by evenness and (W2).

The plane cut (Z3) gives $M_{j+k}\le C M_j M_k$ for $j,k\ge4$ since the weight factors exactly. Equation (Z4), $\sum_{i=0}^j M_i M_{j-i}\le C(1+j)M_j$, still holds. The only place its proof used a small tilt was in controlling the factor $|u|/R$ outside $D jR$, just justified using (O3). Thus the series argument after (Z4) proves (O2) at multiples of $R$. It extends to all $n\ge R$ by comparing to $\lfloor n/R\rfloor R$ pointwise via (N9) and using $\psi R/\xi\le C$. For smaller $n$ use $H_\lambda(n)\ge H(n)$ and (O3) outside $Q_R$ with the critical plane sum inside. This proves (O2). In particular, at bounded $n/R$ the estimate is uniform.

For $s$ in the countable state space of [V1](receding.md), we have
\[
        \sum_u G_s(0,(n,u))e^{\lambda\cdot u/\xi}
                     \asymp a_s H_\lambda(n)\qquad(n\ge N R).         \tag{O4}
\]
Increase the fixed integer $N$ if necessary. Use (U1) pointwise for the upper bound. For the lower bound use (U5) with the fixed intermediate position $M R e_1$ for $M$ large. For the loss there, multiply the pointwise convolution bound of U2 by the tilt and sum. This gives
\[
 \frac{C H_\lambda(MR)H_\lambda(n)}{R^2 A}
               \le C e^{-2\psi M R/\xi}H_\lambda(n-MR).
\]
Take $M$ large and then $N\ge M+4$, and use the first line of (U5).

## O2. A patch in the chosen direction

There is a useful fixed-distance consequence of rotation. For $R\le |y|\le D R$, where $D$ is **any fixed** constant, for temperatures sufficiently close to criticality depending on $D$,
\[
                  G(y)\asymp A\,\frac R{|y|}e^{-|y|/\xi} .             \tag{O5}
\]
The comparison constants can be chosen independently of $D$. One proof uses radiality in (Q3) and (U9) on an axis, since the error need only be taken to zero at fixed $D$. Here is another that does not need (U9) or a spectral gap. Take a sequence towards criticality. Along a subsequence $R/\xi$ has a positive finite limit bounded above and below. In units $\xi^2/H(0)$ the scaled disordered pair has a continuous radial limit away from zero by Q1 of [the supplement](scaling/README.md), or subsequentially by the compactness argument there. By (W2) the normalized limiting plane measure in V11 of [axial.md](axial.md) is supported on $[1,\infty)$ with mass **at least** $1/2$ at one. This last lower bound uses only the lower estimate on its Laplace transform for all positive times and dominated convergence after multiplying by the exponential of time. Differentiating the radial plane integral as in V11 shows that the scaled pair is the mixture of $m e^{-mr}/(2\pi r)$ from that section. At $r\ge1$, $m e^{-mr}\le e^{-r}$ for $m\ge1$, and at $c\le r\le1$ the same holds with a constant depending only on $c$. This proves (O5) by compactness on each fixed annulus, using $\xi\asymp R$ and $H(0)\asymp R^2 A$.

Let $L$ be large and fixed and $d$ any integer in $[L,2L]$. Put
\[
   w_\lambda=\lambda/\sqrt{1-|\lambda|^2},\qquad
    v_d=\lfloor dR w_\lambda\rfloor .
\]
Use the same patch and random translate as in V5 of [renewal.md](renewal.md), now in the plane at $dR$, centred transversely at $v_d+v_0$ with $v_0$ uniform on the square of radius $\lfloor\sqrt L R\rfloor$. For each patch site $z=(dR,u)$ we claim
\[
  c A/L\le \frac{\exp((\psi dR+\lambda\cdot u)/\xi)}{a_s}
                         G_s(0,z)\le C A/L                            \tag{O6}
\]
with absolute constants for all such $s,\lambda,L$ once the temperature is close enough depending on $L$.

In the full graph this follows from (O5). The gap
\[
       \sqrt{1+|v|^2}-\lambda\cdot v-\sqrt{1-|\lambda|^2}
\]
lies between zero and $|v-w_\lambda|^2/2$, by the Hessian bound for Euclidean length at first coordinate one. For $v=u/(dR)$ this is $O(1/L)$. By (O1) take $|\psi-\sqrt{1-|\lambda|^2}|\le 1/L$. For the upper bound in $s$ apply (U1). For the lower use (U5) with intermediate point $M R e_1$, now taking $L\ge 10 M^2$ for a large fixed $M$. The full estimate applies also to $(dR-MR,u)$ in the form
\[
     G((d-M)R,u)e^{\lambda\cdot u/\xi}
                    \ge c (A/L)e^{-\psi(d-M)R/\xi},
\]
with constant independent of $M$ by the same Taylor estimate. For the loss we need the upper estimate
\[
              \sup_y G(dR,y)e^{\lambda\cdot y/\xi}
                         \le C (A/L)e^{-\psi dR/\xi}.
\]
Up to $|y|\le C_0 dR$ use (O5) and the nonnegative gap. Above, use (O3) taking $C_0$ large. Consequently the tilted loss from $M R e_1$ to $z$ is at most
\[
    C\,\frac{H_\lambda(MR)}{R^2 A}\,(A/L)e^{-\psi dR/\xi}.
\]
Choose $M$ large by (O2). As in (V13), (U5) gives (O6).

## O3. Renewal with real tilt and a remainder of less than one step

Take $0\le a<R$ integer and in place of (V1) use
\[
 n=jR+a,\qquad
 X_s^{\lambda,a}(j,u)=
        \frac{\exp((\psi n+\lambda\cdot u)/\xi)}{a_s H(0)}
                 G_s(0,(n,u))\quad(j\ge N)
\]
with zero below $N$. We claim (V7)–(V9) with this vector, an error depending on $a$, and kernels independent of $a$. We need two choices.

* With $d=L$ fixed use exactly the delay $K=2L$ for the common part.
* Choose $d$ uniformly from the integers $L,\dots,2L$. Now for a given $d$ the main delay is $K_d=d+L$ and the exponential tail bound on other delays in (V8) applies to $k>K_d$ before averaging. The common kernel averaged over these choices, in generating functions as in V8 of [pole.md](pole.md), has the form
\[
 B(z,\theta)=B_0(\theta)\,S_L(\theta)
        \frac1{L+1}\sum_{d=L}^{2L}
               z^{d+L}e^{\mathrm i\theta\cdot v_d/R},                 \tag{O7}
\]
where $B_0$ transforms a nonnegative displacement kernel to a scalar functional and $S_L$ is the characteristic function of $v_0/R$. At $z=1,\theta=0$, in both choices $\sum B\asymp\delta/L$ and the negative mass of $A_s$ is at most $C\delta^2/L+C e^{-cL}$, uniformly in the tilt.

For precision we give the changes in the proof of (V7).

1. The analogue of (V1) follows from (O4) for the mass, then (U1) and (O3) for the small extra exponential displacement weight, by interpolation as in (V1). In (V2) multiply $q_I(\gamma)a_r/a_s$ by $\exp((\psi kR+\lambda\cdot v)/\xi)$. This is exact since both axial and transverse weights are multiplicative, with the same $a$ left in the terminal plane. Changing $v$ by at most $C R$ costs a bounded factor. Thus the proof of (V3) works by the corresponding tilted bound at $k+1$ with $a=0$.
2. The backward excursion in (V4) with backward distance $b'R$ now costs at most $C a_s H_\lambda(b'R)H_\lambda(n+b'R)/(R^2 A)$. The sign of the backward displacement does not change the transverse tilt. This is at most $C a_s e^{-c b'} H_\lambda(n)$ by (O2). This proves (V5) in the new normalization by the very same cuts and comparison (V6), using (O4) for the lower mass. In the proof of the coefficient bounds one can always take $a=0$ at the test plane. The dyadic dependence of $R$ has no effect on the exact number of lattice steps cut.
3. Use (V11) in the patch of (O6). Its second-row coefficient in (V15) now uses $\exp((\psi dR+\lambda\cdot u)/\xi)$ for the site $z=(dR,u)$. The loss (V14) holds in these units by (V12) and (O6), since for two sites of the same patch their relative tilt is bounded by a constant. Equivalently the middle plane sum costs at most $H_\lambda(0)\le C H(0)$. The probabilities of the vacuum events are unmodified. Good sets are measured in the same box of radius $\lfloor LR/4\rfloor$, about the new centre. The comparison of their probabilities still costs $O(e^{-cL})$ because their axial distance from the old deletions is at least $3LR/4-1$.
4. Use $K_d$ in the cut $k(D)$ for the miss term and bad sets. For $k>K_d$ the forward excursion beyond the patch required here has length at least $(k-d-2)R$ which is at least $kR/4$ for $L$ large. The sum of tilted second-row coefficients is at most $C\delta/L$ by (O6). The common good deletions are before the cut and the old deletions at least $LR$ behind the new source. Use the tilted (V5) with $l=L$ to replace the remaining graph. The displacement $z_\perp$ now costs $e^{C\alpha L}$ in the extra weight, which is allowed by (V9). This argument gives the signed tail, including exponential smallness of its total variation with just the tilt $\lambda$ defining $X_s^{\lambda,a}$.
5. Extract $B$ with coefficient $c_0 A/L$ in the **new** units, choosing $c_0$ small uniformly by (O6). For good sets the projection starts at $z$ in the full graph with the earlier components deleted, and advances exactly $LR$ from there, independent of $d$. Its mass lower bound follows from (V12) summed on the tilted residual plane, at cost $\vartheta H_\lambda(0)\le C\delta$ times its ordinary tilted mass. The changes of $v_d,v_0$ enter only as total translations in the final displacement since all the other weights are measured relative to the new origin. This gives precisely (O7). For bounded times before $K_d+N$ assign the initial row to the error as before. Averaging preserves all bounds.

All constants in the mass estimates here are independent of $L,\delta$ in the stated order of choices. For fixed $L,\delta$ the exponential moment bounds need only be uniform in $a,s,\lambda,\beta$ with $\beta$ sufficiently near $\beta_c$. We use only finitely many choices of these constructions to obtain [the global result](all.md).

**Numerical.** [tilt.py](tests/tilt.py) and its [output](tests/tilt.txt) test the patch exponent, radial exponential integrals and the time average including the rounding of $v_d$. The finite exact tests of the earlier cuts apply to the same coefficients before multiplication by the exponential weights.
