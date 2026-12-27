# Polynomial contrast bounds, II. Placing the resonances

**Proved.** Use the notation of [Part I](power-layers.md). We work first with (A3), before replacing that expression by physical layers. All counts below are for fibers, in radian coordinates. In particular the variables entering the horizontal operators are angular wavevectors.

**Credit.** The use of a quarter-wave pair, a large trace, two material offsets at the longitudinal crossing, a common one-dimensional profile and a final scalar offset is due to Krutikov. See [Solution.lean](https://github.com/maxkrut/physics-commons-pc-3620/blob/abc83be31eb6169f7dbd7b666506ee64c40a0257/submission/Solution.lean), `trace_escape` (12908), `offset_separation` (13224), `finite_choices` (13719), `vertical_bound` (14015), `choose_offset` (14534) and `wave_test` (17645). Here we give a continuous proof using a grid of tuned quarter waves with a shared adjustable material shift. This bypasses the trace recurrence. We also group the horizontal barriers by dyadic scale and count only a thin shell of two-dimensional lattice points. These changes reduce the powers needed for the periods. The inputs to the proof are tested in [power_channels.py](../code/power_channels.py), with [log](../data/power_channels.log).

## 1. Target estimate and the two polarizations

Fix
$$
 h=2\pi/n,\quad n=\lceil2\pi \rho^{-20}\rceil,\quad
 b=h^2\rho^7,\quad g=\rho^{199},\quad L_*=(\log(1/\rho))^2.                  \tag{B1}
$$
We will choose a vertical period $Z$, a multiple of $h$, and a common horizontal period $L$, with
$$
 Z\asymp \rho^{-4}L_*,\quad
 \rho^{-97}\le L\le 2\rho^{-97},
 \qquad L/Z\in\mathbb N,\qquad L/(2\pi D_0)\in\mathbb N.             \tag{B2}
$$
Here $D_0$ is the fixed frequency denominator in Part I. The vertical design is a list of values of $t$ on steps of length $h$, common to all phases. The horizontal weight will be
$$
 w(x,y)=(1+b(s-V(x)-V(y)))^{-1},\qquad 0\le s\le1.                   \tag{B3}
$$
$V$ is real, smooth, periodic of period $L$, bounded by one, with bounds on each derivative independent of all the parameters. Thus $v=(w-1)/b$ is admissible in Part I.

Use the orthogonal splitting of plane fields into gradients and rotated gradients, with the two constant directions added at zero twist. It follows directly from plane Fourier series with the chosen twists. $P(w)$ acts on the first and $Q(w)$ on the second with identical positive spectra, the other operator vanishing in each case. The positive numbers $p$ in either spectrum are exactly the positive eigenvalues of
$$
                      -\Delta\phi=p w^{-1}\phi.                     \tag{B4}
$$
Indeed the gradient of a solution is an eigenvector, and a nonzero eigenvalue of $P(w)$ gives the gradient form with scalar potential $-w\operatorname{div}X/p$ by the operator equation. One can use the form closure on the gradient subspace, where mass plus the squared divergence norm controls $H^1$ by Fourier series. The embedding is compact and its form eigenbasis is complete. Rotation gives the other assertion. Alternatively the nonzero spectrum is that of $-\sqrt w\Delta\sqrt w$ by factoring (B4). With smooth $w$, smooth eigenfields follow by repeatedly using (B4) and the Fourier estimate for two derivatives. Zero modes are handled by $p=0$.

In each channel the ideal evolution of the two amplitudes, written as a pair $x,y$, has the form
$$
         x'=u(t,p)y,\qquad y'=r(t,p)x .                              \tag{B5}
$$
For the rotated-gradient channel use the two entries of the state of (A3) in their original order. For the gradient channel use the second entry and the negative of the first. Thus, respectively, the leading $(u,r)$ pairs are
$$
            (1,p-t),\qquad (t,p/t-1) .                               \tag{B6}
$$
The corrections in each entry and its derivative in $p$ are bounded by $C h^2(1+|p|)^5$ by (A2). In particular the coefficients are real and **do not depend on the horizontal profile**, except through $p$. Either channel convention at $p=0$ is valid.

**Channel lemma.** There are choices as above such that for every horizontal and vertical twist and each resulting $0\le p\le h^{-1/10}$, every quasiperiodic pair with square-integrable first derivatives on the vertical interval satisfies
$$
        \|(x,y)\|_2\le C g^{-1}
                   \|(x'-uy,y'-rx)\|_2.                            \tag{B7}
$$
All norms use one period. We first obtain a list of possible vertical resonances independent of the horizontal weight, then choose the weight to avoid that list.

## 2. Facts about the vertical equation

For the vertical construction always $|t-2|\le2\rho$. On $-1\le p\le4$, $u$ is uniformly positive and bounded, $r$ bounded,
$|\partial_p(1/u)|\le C h^2$, $\partial_p r\ge 1/4$. Use the scalar form
$$
        B_p[x]=\int_0^Z |x'|^2/u+r|x|^2
$$
on $H^1$ with the chosen twist, in ordinary $L^2$. It has compact resolvent, with $B_p+C_0$ uniformly equivalent to the $H^1$ norm squared for a sufficiently large fixed shift $C_0$. For example closedness follows by the equivalence, compactness by the Fourier tail in the twisted basis. A zero eigenvalue is equivalent to a solution of (B5) with that twist. The weak equation puts $y=x'/u$ in $H^1$ with the same twist, including the interface and endpoint conditions. The ordered eigenvalues $\lambda_j$ are continuous by relative form comparison. For any $p'=p+\Delta>p$ in this interval,
$$
   \lambda_j(p')\ge (1-C h^2\Delta)\lambda_j(p)+\Delta/8.              \tag{B8}
$$
In the form difference, absorb the change of the gradient coefficient by $C h^2\Delta/u$ and use bounded $r$ to pay its zeroth-order part, followed by min–max. Thus every level can have at most one root. Only $C Z$ levels can meet zero, since $B_p\ge c\int |x'|^2-C\int |x|^2$ and comparison with the twisted Fourier frequencies bounds the count, uniformly for $Z\ge1$. From $p=3$ to $h^{-1/10}$ one has $r\ge c>0$ and $c\le u\le C$ by (B6) and the correction bound. There the form is uniformly coercive.

If $\mu=\min(1,\operatorname{dist}(0,\sigma(B_p)))>0$ for $p\le3$, the inverse as a map from the dual of the twisted $H^1$ space to that space costs $C/\mu$. Indeed in the shifted form norm the required bound is $\sup_j (\lambda_j+C_0)/|\lambda_j|$, by expansion in the form eigenbasis. In particular if $F_1=x'-uy$, $F_2=y'-rx$, then
$$
    -(x'/u)'+rx=-(F_1/u)'-F_2
$$
as a weak equation. The right hand side has dual norm bounded by $C\|(F_1,F_2)\|_2$. Recovering $y$ gives (B7) with $\mu$ in place of $g$. Above three use coercivity directly with a constant. Conversely a pair with $\|x\|_2\ge1/2$ and residual norm $\le\zeta\ll1$ implies $\mu\le C\zeta$. For $p\in[0,3]$ and $\mu$ sufficiently small there is then a root for that same twist within $16\mu$ of $p$. Apply (B8) on either side to the level nearest zero (the extension to $-1$ allows this at zero). These statements also apply to the untwisted equations.

We will use one elementary barrier observation. For a repeated word with two-by-two transfer $F$ of determinant one, the states $v_0,v_M,v_{2M}$ at its start, middle and end after $2M$ copies obey
$$
                   v_0+v_{2M}=\operatorname{tr}(F^M) v_M              \tag{B9}
$$
by Cayley–Hamilton. Thus a large trace forces smallness at the middle given bounded endpoint values. A quasiperiodic solution normalized by $\|x\|_2=1$ at a vertical root has a uniform bound on both entries everywhere. Use the scalar energy identity for $\|x'\|_2$, recover $y$, then use (B5) for $\|y'\|_2$. The pointwise estimate follows on intervals of length one by integrating from a point with value no greater than the local root mean square. The same argument applies to a scalar Schrödinger eigenfunction and its derivative at bounded energies in a bounded potential.

## 3. The vertical period

Use a shared shift $0\le\theta\le\rho/4$ of all material values, chosen below. All thicknesses stay fixed as it varies. We first ensure that for **every** $\theta$ and $-1/4\le p\le3$ at least one repeated word gives a trace larger than $h^{-30}$ in magnitude over half its repetitions. This will put each twisted root close to an untwisted one. The shift is then used to clear a neighborhood of $p=0$.

Put $M=\lceil \rho^{-2} L_*\rceil$. If $p-\theta\ge2$, a flat piece with $t=2-\rho+\theta$ has $ur\ge\rho/2$ by (B6). Include $2M$ successive copies of it, each of length one rounded to the nearest multiple of $h$. The hyperbolic cosine formula proves the desired trace bound in this case.

For $q=p-\theta\in[-1,2]$ take a uniform grid on $[-1,2]$ with endpoints and $\lceil3/(\nu\rho^2)\rceil$ subintervals, for a sufficiently small **fixed** $\nu>0$. At each $q_0$ on the grid use both pairs of values
$$
        x=2+\rho+\theta,\qquad y=2+c\rho+\theta,\quad c=1/3,2/3 .
$$
For each pair put the two plateaux successively, repeating this pair $2M$ times. The length for $t=x$ or $y$ is $\pi/(2\sqrt{t-\theta-q_0})$ rounded to the nearest multiple of $h$. This completes the list. Its length $Z$ satisfies (B2). Indeed summing $(2+\rho/3-q_0)^{-1/2}$ over the grid costs $O(\rho^{-2})$ by comparison with its bounded integral, plus the single endpoint cost $O(\rho^{-1/2})$. All lengths are bounded below by a fixed positive constant.

For every $p$ under consideration, in each channel at least one pair gives
$$
        |u(x,p) r(y,p)-u(y,p)r(x,p)|\ge\rho^2/200 .                    \tag{B10}
$$
In the first channel (B6) gives $|x-y|\ge\rho/3$ before the corrections. The second gives the modulus of $(x-y)[p(1/x+1/y)-1]$. If $d_1,d_2$ are the two values of $1/x+1/y$, they differ by at least $\rho/27$ and sum to at most two. Since $d_2(pd_1-1)-d_1(pd_2-1)=d_1-d_2$, one of the two bracketed factors has absolute value at least $\rho/54$. The correction cost $O(h^2)$ is negligible. A single pair could give a vanishing leading reflection at the longitudinal Brewster condition.

Choose this pair and the nearest grid point to $q$. Write $A=2+\rho-q$, $k_t=\sqrt{-u(t,p)r(t,p)}$, $z_t=u(t,p)/k_t$, and $\alpha_t$ for $k_t$ times the rounded length. We have $k_t^2=t-\theta-q+O(h^2)\asymp A$, so $z=z_x/z_y$ and its inverse are bounded independently of all parameters. Directly from (B10),
$$
  |z-z^{-1}|\ge c_1\rho^2/A,\qquad
  z+z^{-1}-2\ge c_2\rho^4/A^2,\qquad
  |\alpha_t-\pi/2|\le C(\nu\rho^2/A+h^2/A+h).
$$
Here $c_i>0$. Use the common denominator $k_xk_y$ for the first inequality, then divide its square by $z+z^{-1}+2$. For the last, compare the ratio of the two square roots and bound the rounding by $h k_t$. The constants can be chosen uniformly for $0<\nu\le1$ because $A\ge\rho$.

The transfer of a plateau has diagonal $\cos\alpha_t$ and off-diagonals $z_t\sin\alpha_t,-\sin\alpha_t/z_t$. Its determinant is one. For the product $F$ of a pair this gives
$$
 \begin{split}
 -\operatorname{tr}F-2
 &=(z+z^{-1}-2)\sin\alpha_x\sin\alpha_y
                  -4\cos^2((\alpha_x+\alpha_y)/2)\\
 &\ge c_3\rho^4/A^2\ \ge c_4\rho^4 .                                \tag{B11}
 \end{split}
$$
Take $\nu$ small enough and then $\rho$ small. In particular the eigenvalue of larger modulus has modulus at least $1+\sqrt{c_4}\rho^2$, by the quadratic formula. Hence $|\operatorname{tr}(F^M)|>h^{-30}$ because $L_*$ dominates $|\log h|$. All these pieces are in one fixed period, regardless of $\theta$ or which channel, phase and $p$ selected the useful pair.

**Choosing the shift.** At $p=0$ in the untwisted scalar equations, omit the corrections in (B6). The two forms are then
$$
   \int |x'|^2-t |x|^2,\qquad \int |x'|^2/t-|x|^2 .
$$
Let $\mu_j(\theta)$ denote their ordered eigenvalues in the respective channels. In the first channel changing $\theta$ by $s>0$ changes every level by $-s$. In the second,
$$
      \mu_j(\theta+s)+1\le(1-s/3)(\mu_j(\theta)+1)
$$
within the shift range, by relative form comparison, since $t+s\le3$. If an actual untwisted root occurs at $|p|\le a$ with $h^2\le a\ll\rho$, one of these levels satisfies $|\mu_j(\theta)|\le C a$. Indeed the forms including corrections differ from the displayed ones by $O(a+h^2)$ times the $H^1$ norm squared. Sandwich by the displayed form plus or minus $C(a+h^2)$ times its fixed positive shift, and apply min–max to the rank of that root. The set of such shifts for any fixed rank has length at most $C'a$ by the two level inequalities above. Only $O(1+\rho Z)$ ranks need be considered. Comparing the displayed forms to the constant $t=2$ versions by the same argument, their free squared momenta $(2\pi n/Z)^2$ must be within $C''\rho$ of two. This gives the count by counting integers in two intervals. Thus with $a=c_5/Z$ for sufficiently small fixed $c_5>0$, the bad shifts cover length less than $\rho/4$. Fix a remaining shift. In particular no exact correction term or simple-eigenvalue condition is needed in this choice.

Let $\mathcal T$ consist of the untwisted vertical roots in $[-a,4]$ in both channels, now including all corrections. Then $\mathcal T\subset(a,3)$, $\#\mathcal T\le C Z$. At any twisted root in $[-a/2,3]$ the trace bound and (B9) supply a cut where both entries of its normalized state are $O(h^{30})$. Start the period at this cut and correct the mismatch to periodic boundary values by adding a pair of size $O(h^{30})$ in $H^1$ supported in the last unit of length, using a linear ramp. The residual in (B5) is $O(h^{30})$ in $L^2$. The scalar $x$ component retains norm $\ge1/2$. The untwisted spectrum is invariant under shifting the cut. Section 2 gives an untwisted root within $O(h^{30})$, necessarily in $\mathcal T$ since $h^{30}=o(a)$. In particular
$$
        \operatorname{dist}(p,\mathcal T)\ge g
        \quad\Longrightarrow\quad \text{(B7) for every twist}
        \quad (0\le p\le h^{-1/10}).                                 \tag{B12}
$$
Indeed if $p\le3$ and $\mu<g/100$ in Section 2, a twisted root would be within $16\mu$, hence in $[-a/2,3]$ by coercivity above three. This gives a contradiction as $h^{30}=o(g)$. The remaining high values use coercivity directly.

## 4. One horizontal profile for the entire list

Write $Z=N_z h$. Choose $L$ to be the first multiple of $2\pi D_0 N_z$ at least $\rho^{-97}$. This satisfies (B2) since $N_z=O(\rho^{-24}L_*)$ and $Z=2\pi N_z/n$.

For $T\in\mathcal T$ write $t=Tb$ in this section only. We need one real periodic $V$, $|V|\le1$, with all fixed derivatives uniformly bounded, such that the spectrum of
$$
                 -d^2/dx^2+tV(x)                                     \tag{B13}
$$
on length $L$ with **any twist**, up to energy $2T$, lies within $C h^{30}$ of its untwisted spectrum. Group $T$ into dyadic ranges $T_0\le T\le2T_0$ with $T_0=2^j a\le3$, $j\ge0$. Use one part of the interval for each range.

Here are the barriers. Put a flat piece $V=1$ of length $2L_*/\sqrt{T_0 b}$ in the part for this range. For every energy $-t\le E\le T_0 b/2$, the magnitude of the half-length transfer trace exceeds $h^{-30}$ by the hyperbolic cosine formula. For $T_0 b/2\le E\le6T_0$ choose a grid of $O(1/b)$ values $E_0$ in this interval of mesh at most $\kappa T_0 b/16$, $\kappa=10^{-4}$, including the ends. For each grid value use
$$
        V(x)=\kappa\cos(2\sqrt{E_0}(x-x_0)),\qquad
        \xi=\kappa t/E_0,\qquad
        M=\lceil L_* E_0/(\kappa T_0 b)\rceil
$$
for $2M$ periods starting at $x_0$. The design of the piece is independent of $T$ in this range. Its length is $\le C L_* /(b\sqrt{T_0})$ since $E_0\le6T_0$. Off the specified pieces, cut their defining formulas smoothly to zero within one more unit at each end and separate different extensions by a unit gap. For example use a fixed smooth cutoff via $q(s)=e^{-1/s}$ for $s>0$, zero otherwise, and $q(s)/(q(s)+q(1-s))$. Since $E_0\le18$, this gives the uniform derivative bounds. Summing the geometric series, the total length is at most
$$
     C L_* b^{-2} a^{-1/2}\le C' \rho^{-96} L_*^{3/2}=o(L).
$$
Put zero in the unused portion. All pieces for all ranges are put in the **same** $V$.

For $|E-E_0|\le\kappa t/16$ set $d=(E-E_0)/E_0$. In the variable $s'=\sqrt{E_0}(x-x_0)$ the scalar equation is
$$
              u''+(1+d-\xi\cos(2s'))u=0,\qquad |d|\le\xi/16 .
$$
Pass to the frame rotating by the free transfer
$R(s')=\left(\begin{smallmatrix}\cos s'&\sin s'\\-\sin s'&\cos s'\end{smallmatrix}\right)$,
that is, apply $R(-s')$ to $(u,u')$. The remaining coefficient is
$$
  (\xi\cos(2s')-d) R(-s')\begin{pmatrix}0&0\\1&0\end{pmatrix} R(s').
$$
Its integrated norm over $[0,\pi]$ is at most $4\xi$. The transfer in this frame is
$$
  I+\pi\begin{pmatrix}0&\xi/4+d/2\\\xi/4-d/2&0\end{pmatrix}+R_2,
       \qquad \|R_2\|\le (4\xi)^2 e^{4\xi}/2<10\xi^2.                \tag{B14}
$$
The displayed linear term is the integral. The iterated integrals of order $k$ are bounded by $(4\xi)^k/k!$ since the scalar norm products are symmetric on the cube of integration. With $\xi\le 4\kappa$ both off-diagonals of the whole matrix are $>.6\xi$. The quadratic formula gives a real eigenvalue $>1+\xi/2$ since both diagonals are within $10\xi^2$ of one. The physical one-period transfer differs by a minus sign and a fixed basis change for the derivative. Its determinant is one, so again the $M$-period trace has magnitude at least $(1+\xi/2)^M>h^{-30}$. In this last estimate use $\xi M\ge L_*$, which dominates $|\log h|$ asymptotically.

For any normalized eigenfunction of (B13) in the stated range use (B9) in the unscaled basis of field and derivative. Both entries are $O(h^{30})$ at the midpoint of the appropriate barrier. Cut there and correct the field and derivative mismatch by a cubic on the last unit of the period, with zero value and derivative at the beginning of this unit and the prescribed differences at the end. This changes the $H^2$ norm by $O(h^{30})$. The periodic operator therefore has a normalized trial with residual $O(h^{30})$, and the scalar spectral theorem proves the claim.

## 5. Choosing the offset by a shell count

Suppose (B4) holds for some $p$ within $g$ of $T\in\mathcal T$. By (B3),
$$
       (-\Delta+pb(V(x)+V(y)))\phi=p(1+bs)\phi .
$$
Changing $p$ to $T$ on both sides gives a residual bounded by $2g\|\phi\|$ for small $\rho$. The new operator separates at **fixed** $T$, with the tensor products of the two one-dimensional twisted eigenbases as a full eigenbasis. This follows by direct application on products and density of finite sums of products. Hence $T(1+bs)$ is within $2g$ of a sum of two eigenvalues of (B13), each below $2T$ since the other is at least $-Tb$ and $g=o(T)$ uniformly. By Section 4 it is within $3g$ of a sum of **untwisted** eigenvalues $E_i+E_j$.

For fixed $T$, count ordered pairs of these periodic eigenvalues that could matter for **some** $s\in[0,1]$, with multiplicity. By min–max each ordered level is within $Tb$ of the corresponding ordered free level, the latter being the squares $(2\pi n/L)^2$, $n\in\mathbb Z$. Thus for each candidate pair we can assign a distinct integer pair with
$$
             \big|(2\pi/L)^2(n_1^2+n_2^2)-T\big|\le 10 T b.
$$
The count is at most $C(TbL^2+L)\le C' T b L^2$. Place disjoint squares of side $2\pi/L$ at the points in physical wavevector coordinates. The squared radial coordinate changes by $O(1/L)$ over each square since $T\le3$. The area between squared radii differing by $O(Tb+1/L)$ is $O(Tb+1/L)$, also for a disk touching zero. Use $TbL\ge abL\to\infty$. This shell count saves a factor $b$ over counting a full disk of bounded radius.

Each candidate excludes a subset of $[0,1]$ of length at most $6g/(Tb)$ by the preceding sum test. Thus the total length excluded over all $T$ is at most
$$
          C Z g L^2
       \le C'\rho L_*\to0,                               \tag{B15}
$$
by (B1)–(B2). Choose $s$ outside the closed excluded intervals. Now every horizontal eigenvalue for every phase satisfies the premise of (B12), and so do the zero modes. This proves (B7). No Bloch phase was used to choose a profile, a word, a length or the offset.
