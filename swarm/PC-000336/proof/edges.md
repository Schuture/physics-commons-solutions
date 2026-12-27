# Uniform disorder all the way to the two random band edges

**Theorem E (proved).** We obtain two occupied localization windows at the *actual* opposite edges of a residual gap. The random variables can have uniform density up to the endpoints. The device here is spatial averaging on the entire low spectral subspace. We give the quantitative conditions, including a version with open holes in the support of the disorder. See [numerical checks](../code/edge.py) and [output](../data/edge.log).

## 1. Dielectric and conclusion

Use the units, spaces and theorem of [Theorem L](localization.md). Let $\sigma_0$ be unit-periodic, $1\le\sigma_0\le S\le6$, with a complete gap containing $[f_c-4d_0,f_c+4d_0]$. Suppose
$$
 0<d_0\le 1/16,\qquad 1\le F\le160 f_c,\qquad \sqrt S f_c+4d_0\le F,
 \qquad f_c>4d_0 .
$$
For the gap input in the [power theorem](power.md), take its $d$ as $d_0$, with $S=1+D_0/4$. Both examples in [Section 2 here](examples.md) also work, taking $F=2$ and their respective center and clearance. Set
$$
 g=d_0/F,\quad d=2^{-27}d_0,\quad R=F/d,\quad
 q=\lceil512 F\rceil,\quad m=\left\lceil(2^{14}\lceil\log_2 R\rceil)^{1/3}\right\rceil.
 \tag{E1}
$$
Divide every unit cell equally into $q^3$ blocks, each divided into $m^3$ small cubes. On small cube $i$ take
$$
     \varepsilon=\sigma_0(1+g\,\chi\, t_i),\qquad t_i\text{ independent uniform on }[0,1]. \tag{E2}
$$
Take $\chi=1$ throughout. Alternatively when $S\le5/4$, let $\chi$ be the indicator of the centered ball of radius $.45$ times the small cube side in each small cube. The random regions are then non-overlapping balls, with exactly the host material outside. For the power construction $g\le D_0/4$ by (C2) and $\rho\le D_0/1024$, so the whole permittivity lies in $[1,1+D_0]$.

Write $a(s),b(s)$ for the upper endpoint of the spectrum below $f_c$ and the lower endpoint above $f_c$ for the periodic material given by all $t_i=s$. Put $a=a(0)$ and $b=b(1)$. With probability one,
$$
 \begin{aligned}
 &(a,b)\text{ is a spectral gap with both endpoints in the spectrum},\\
 &[a-d,a]\ \cup\ [b,b+d]\ \subset\ \operatorname{spec} T.             \tag{E3}
 \end{aligned}
$$
Almost surely we have spectral localization, exponential tails with maximum-norm rate $\ge d/16$, and (7) on **both closed windows** in (E3). The finite-torus twist conclusion of [the phase estimate](twist.md) applies too. No effective-mass or simplicity assumption on any band is required.

## 2. Location of the edges

Use [the band conventions, continuity and Bloch decomposition](packing.md#1-starting-a-gap-and-changing-the-material) with two zero polarizations retained at zero phase. Ordered frequencies for $\sigma_0$ lie between the corresponding vacuum frequency divided by $\sqrt S$ and that frequency. Vacuum phases and ranks attain every nonnegative frequency, by a single plane wave. At the rank and phase for vacuum frequency $f_c$ we get a host frequency below $f_c$ and at least $f_c/\sqrt S$. At a vacuum frequency $\sqrt S f_c$ we get one above $f_c$ and at most $\sqrt S f_c$. An actual gap excludes equality at its center. Thus
$$
   f_c/\sqrt S\le a(0)<f_c-4d_0<f_c+4d_0<b(0)\le\sqrt S f_c.
$$
The two bounding ranks are constant in phase by continuity, and their extrema are attained. At any $s$ comparison puts every frequency between $(1+g)^{-1/2}$ times its old value and its old value. Hence both ranks remain on the same sides, since $b(0)-b(0)/\sqrt{1+g}\le Fg/2=d_0/2$. All four endpoints are in $[F/512,F-4d_0]$. Here $160\sqrt{6(17/16)}<512$. They depend continuously and nonincreasingly on $s$. For full cubes $a(s)=a(0)/\sqrt{1+sg}$ and similarly for $b(s)$. The definitions specify usable locations even for the balls. With a voxel host, one can enclose either extremum to arbitrary accuracy by the phase net and two-sided tests (26) of the packing proof, integrating the additional ball indicators by inner and outer subdivisions.

On an integer torus, by the same comparison between the two extreme materials in (E2), every realization excludes $(a,b)$. In detail the ranks through the last low band of each folded phase stay $\le a$, all higher ones stay $\ge b$. The finite kernel convention at zero ignores two identical zero entries on both sides of the comparison. The static subspace causes no additional positive frequencies. In infinite volume test any compactly supported smooth field at $f\in(a,b)$ on increasingly large tori. The weighted lower norm bound $\|(T-f)u\|_W\ge\operatorname{dist}(f,\{a,b\})\|u\|_W$ passes to the graph core and hence the domain, proving exclusion by self-adjointness.


## 3. A deterministic sampling bound

On an integer torus or a Bloch cell say the marks are good if in every block, at most $1/8$ of the cubes have $t_i<1/32$ and at most $1/8$ have $1-t_i<1/32$. Use this condition with either $\tau=t$ or $\tau=1-t$. Let $H$ be any vector in the magnetic spectral subspace through $F$ for **any** scalar $e$ in $[1,C_*]$, where $C_*=7$ in the full case and $C_*=4/3$ for balls. These bounds include all our materials. Then
$$
              \int\chi\tau |C H|^2\ge 2^{-9}\|C H\|^2.                \tag{E4}
$$
Here $C=\operatorname{curl}/(2\pi)$ with the indicated boundary condition. To prove this, take $Y=CH$ of norm one, $Z=e^{-1}Y$ and $Z_T$ its ordinary divergence-free projection. By the spectral theorem for the magnetic form,
$$
 \|C Z\|^2=\|C e^{-1} C H\|^2\le F^2\langle Y,e^{-1}Y\rangle\le F^2.
$$
Thus $\|\nabla Z_T\|\le 2\pi F$ by the Fourier identity. Since $Y$ is divergence free and $c=2C_* /(1+C_*)$, we have $\|Y-c Z_T\|\le\|(1-c/e)Y\|\le(C_*-1)/(C_*+1)$. For the orthogonal projection $A$ onto blockwise constants the one-dimensional fundamental theorem of calculus followed by Cauchy–Schwarz in each direction gives
$$
   \|(1-A)Y\|\le r:=\frac{C_*-1}{C_*+1}+\frac{2\sqrt3\,2\pi F}{q}.
$$
In fact apply the contraction $1-A$ to the difference and use the three successive coordinate averages on $c Z_T$ with $c\le2$. Thus $\|AY\|\ge\sqrt{1-r^2}$.

For full cubes let $G=\{\tau\ge1/32\}$. Blockwise Cauchy–Schwarz gives $\|A1_{G^c}Y\|\le\sqrt{1/8}$. Hence $\|1_G Y\|\ge\sqrt{1-r^2}-\sqrt{1/8}>1/4$ using $r<.793$. For balls put $G=\{\tau\ge1/32,\chi=1\}$. Then $\|1_G AY\|\ge\sqrt{(7/8)(4\pi/3)(.45)^3}\|AY\|$. Thus $\|1_G Y\|>1/4$ also in this case by subtracting $r<.293$. This proves (E4) using only weighted curl regularity. In particular $Y$ itself need not have a square-integrable gradient.

## 4. Moving both sets of levels

Let $Q_v(H)=\int v^{-1}|CH|^2$, and write $v_s$ for the periodic material with all marks $s$. For good marks,
$$
 Q_\varepsilon\le (1-2^{-12}g)Q_{v_0}\quad\text{on the low subspace of }v_0,
 \qquad
 Q_\varepsilon\ge (1+2^{-12}g)Q_{v_1}\quad\text{on the low subspace of }\varepsilon.
 \tag{E5}
$$
Here low means through $F$. Indeed the differences of the inverse coefficients in the two comparisons are bounded below by $g\chi t/8$ and $g\chi(1-t)/8$, respectively, since $6(17/16)^2<8$. Use (E4) and $Q_{v_s}\le\|CH\|^2$. For each frequency index on the lower side of the gap use the first inequality on the span of the first such number of eigenvectors for $v_0$. For the first upper index use the second on the span of the corresponding number of eigenvectors for $\varepsilon$, if its top frequency is at most $F$. Otherwise there is already the needed separation. The largest quotient for $v_1$ on this latter span is at least $b^2$ by min–max. Hence all lower frequencies are $\le a(1-2^{-14}g)$ and all upper ones are $\ge b(1+2^{-14}g)$, or exceed $F$. We used $\sqrt{1-x}\le1-x/2$ and $\sqrt{1+x}\ge1+x/4$ for $0\le x\le1$.


Since $2^{-14}g F/512=16d$, there is clearance at least $16d$ from either extreme edge for this test. In particular the deterministic half-mark material, which is good, satisfies
$$
                    a(1/2)\le a-16d,\qquad b(1/2)\ge b+16d .
$$
It follows by continuity that all of $[a-16d,a]$ and $[b,b+16d]$ are traversed by Bloch frequencies as the common mark varies. Almost surely these intervals are in the spectrum of (E2). To see this, take the corresponding Bloch eigenfield, use arbitrarily large patches with marks uniformly close to that common value, and apply the cutoff argument of [Section 3 of the examples](examples.md). Independence on disjoint patches holds despite their possibly very large numbers of cubes. Take a countable dense subset and close. This proves (E3).

## 5. Probability and powers

In (3)–(6) take $\sigma=v_{1/2}$, $s_i=1/2$, $v_i=g\sigma_0\chi$ on small cube $i$ and zero elsewhere (the $v_i$ here are the additive profiles of (4)), $Q=I$, $M=(qm)^3$, $\rho=1$ in (5), and $J=[a-2d,a+2d]$ or $[b-2d,b+2d]$. The clearance of the half-mark material on all phases gives (3). The parameter and weight bounds are immediate from (E1)–(E2) and the edge location estimates. The good event yields (6) deterministically on that event, in the sense that no level in $J_{3d}$ can occur.

For a specific tail in one block, the number $X$ of marks in the tail is binomial with parameters $m^3,1/32$. By averaging $2^X$ the chance to fail that test is at most
$$
  ((1+1/32)2^{-1/8})^{m^3}\le 2^{-m^3/16}\le R^{-1024}.
$$
Here $R\ge 2^{31}$, $q\le513F$, $M\le R^8$, $B\le 10^{24} R^{16}$ in (5), and $L_0\le R^4$ directly. For example $m\le R$ and $q\le R$, $\lceil1/d\rceil\le R+1$ and $\lceil\log_2 B\rceil\le 81+16\log_2 R\le R$. Union bounding over the two tails and all blocks costs at most $54 L_0^3 q^3 R^{-1024}\le L_0^{-100}$. This proves (6) and the localization assertions by Theorem L. Enlarging the two windows in (E3) to the interiors of these $J$ covers the endpoints too.

**Quantitative weak limit (proved).** With the power theorem input, each occupied window in (E3) has width $2^{-51}\rho^{103}$, where $\rho$ now denotes the returned contrast parameter in (C2). Its squared-frequency width is $\Theta(\delta^{6})$. Each edge lies between $F/512$ and $F$ and thus the period is $\Theta(\delta^{-97})$ vacuum wavelengths. A sufficient Euclidean amplitude length is $16\sqrt3 f/d=O(\delta^{-200})$ wavelengths. The relative fluctuation amplitude is $g=2^{-28}\rho^{200}$ on the support, with permittivity standard deviation $g\sigma_0/\sqrt{12}$. The randomness pitch in wavelengths is $f/(qm)=\Theta((\log(1/\delta))^{-1/3})$ even though the prescribed periodic background may require much finer subdivisions. These orders describe our sufficient construction. They are not threshold estimates. The smooth finite-contrast inputs with full cubes yield exact edge relations $a=a(0)$ and $b=b(0)/\sqrt{1+g}$ in terms of their actual static band endpoints. In particular one must **not** insert the inner endpoints of a gap certificate in place of the actual extrema.

