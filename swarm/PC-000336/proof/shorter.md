# A stronger contrast dependence

**Theorem L′ (proved).** For every fixed positive integer $M_0$ set
$$
                 \alpha=\frac1{32M_0},\qquad \beta=22+\frac1{M_0}.
$$
There are versions of [Example 1](examples.md), [C](cores.md) including the single-parent variant, and [C′](jitter.md) in which the powers of the window and the tail lengths improve as follows. In this table take $j=1$ in Example 1, $j=m$ in C and $j=m+q$ in C′, with the same ranges of these parameters as in those results. Constants may depend on the fixed integers. The powers are for small dielectric contrast $\delta$.

| Quantity | Order |
|:---|:---|
| Conventional side in vacuum wavelengths | $\Theta(\delta^{-97\beta j/200})$ |
| Width in frequency $f$ | $\Theta(\delta^{103\beta j/200})$ |
| Width in $\lambda=f^2$ | $\Theta(\delta^{3\beta j/100})$ |
| Relative width in frequency | $\Theta(\delta^{\beta j})$ |
| Amplitude and dynamical exponential length bounds, in vacuum wavelengths | $O(\delta^{-\beta j})$ |
| Mark spacing in Example 1, in wavelengths | $\Theta(\delta^{-\beta}\log(1/\delta))$ |
| Core block side in the packing, in wavelengths | $\Theta(\delta^{-\beta j}\log^{10}(1/\delta))$ |

The conclusions are for the **same randomizations** on different backgrounds or arrays, with the parameter substitutions below. This includes the exponential decay, occupation, density bounds, count and pulse statements in C and C′, the matching property and the finite physical sample result [P′](drive.md). The single-parent model has the specific qualifications of [M, Section 9](rate.md). In Example 1 use the first law there, with rms of order $\delta$ on its random cubes. Already $M_0=1$ gives exponent 23 in place of 200. A shorter conventional side is possible in Example 1 as detailed in Section 5. These are powers for achievable intervals. No lower bound on the best possible exponent is asserted.

The proof uses [the all-order construction](all-orders.md), [Part II](power-channels.md), [Part III](power.md) and the cuts in [N](nonperiodic.md). Numerical checks including the adaptive mesh are [here](../code/sharp_layers.py) with [output](../data/sharp_layers.log). As in the earlier proof we use a finite search with a halting test to avoid needing an effective onset for the asymptotic estimates. The all-order path and other constants of the existence proof can be very large.

## 1. Design parameters

Use a dyadic allowance $z$ (a power of two), $D_0$ of Example 1 for its crystal or the specific $z$ of the respective packing. Try $\rho=\min(2^{-500},z/1024)$, then halve on failure. Use
$$
 \begin{gathered}
  U=2^{200\lceil (\beta/200)\log_2(1/\rho)\rceil},\qquad
  d_0=2^{-24}U^{-103/200},\qquad F=16U^{97/200}, \\
  f_c\in[U^{97/200}/10,12 U^{97/200}],\qquad f_c/d_0\in\mathbb N.
                                                                    \tag{LA6}
 \end{gathered}
$$
Use $M_c\le U^{1298/200}$ voxels per axis, values multiples of $\rho^{25}$ and the inequalities (N1) including distinctness of the arrays and the common grid. The target is again an exclusion of radius $5d_0$ at $f_c$, **for all three axis strings**, including arbitrary twisted cyclic tori. Use exactly the candidate test of N, Section 4, with these parameter bounds. All grids, trial values and frequencies in this search are rational and the ranges finite. It suffices to prove existence with clearance $10d_0$ for sufficiently small $\rho$.

Set
$$
 \begin{split}
  H=\rho^\alpha,\quad b=\rho^{4+3\alpha},\quad L_*=(\log(1/\rho))^2,\qquad
   R_s=19/2+7\alpha,\\
  g=\rho^{22+16\alpha},\qquad \tau=\rho^{22+18\alpha}.
 \end{split}                                                        \tag{LA7}
$$
Use step lengths $h\in[H/2,H]$ individually adjustable to fit each plateau. A plateau of length $l_0\ge H$ is divided into $\lceil l_0/H\rceil$ equal steps. Its length is fixed before varying the common material shift $\theta$ of Part II. The horizontal weight (B3) with **common** $b$ therefore works for every step by taking $\eta=b/h^2$ there. The dispersion corrections to (B6) and their $p$ derivatives for $|p|\le4$ are $O(H^2\rho^4)$, uniformly, by the $O(e^2)$ coefficient bounds. They may vary between plateaux of the same $t$ but are identical on repeated copies of a given plateau. For the high-$p$ cutoff use $p\le H^{-1/(2J_0)}$, $J_0=24/\alpha$. Throughout it, the correction magnitude is at most $C H^2 \rho^4(1+p)^{J_0}=o(1)$. In particular (B7) above three uses the same coercivity. In (B8) the small coefficient error may be replaced by $C H^2\rho^4\Delta$. Nothing requires differentiability of the correction in the shift.

## 2. Fewer pieces away from the Brewster condition

The new vertical barrier list $B$ has length $Z_b\asymp \rho^{-3} L_*$ instead of order $\rho^{-4} L_*$. Take all its individual plateau lengths, including the flat piece, rounded to the nearest multiple of
$$
                   2\pi \rho^4/1024 .                               \tag{LA8}
$$
These are positive and bounded below uniformly. Use the same flat piece as in Part II, Section 3, for $p-\theta\ge2$ with $2\lceil\rho^{-2}L_*\rceil$ copies. Its $ur\ge\rho/2$ still holds, and its half-trace in absolute value (the trace over half the repetitions) exceeds $\rho^{-60}$.

Write $q_v=p-\theta$ on $[-1,2]$. Divide this interval into the central range $|q_v-1|\le 2\rho$ with parameter $s_0=\rho$, and the remaining dyadic ranges $s_0\le |q_v-1|\le 2s_0$, $s_0=2^l\rho$, $l\ge1$, intersected with $[-1,2]$. Omit empty parts. On each component of a range take an equally spaced grid including its endpoints with step at most $\nu\rho s_0$, using the smallest possible number of intervals, and one point for a singleton. Use a sufficiently small fixed $\nu>0$. For each grid point $q_0$ put both quarter-wave pairs as in Part II,
$$
         x=2+\rho+\theta,\quad y=2+c\rho+\theta,\quad c=1/3,2/3 ,
$$
with their lengths for $q_0$ rounded as in (LA8). Use $2M$ copies of each pair with $M=\lceil L_*/(\rho s_0)\rceil$.

For either channel there is a choice of pair at the nearest grid point with
$$
                |u(x,p)r(y,p)-u(y,p)r(x,p)|\ge c_1\rho s_0           \tag{LA9}
$$
for an absolute $c_1>0$ at sufficiently small $\rho$. For rotated gradients the leading value is $\ge\rho/3$. For gradients use the formula in (B10). If $s_0\le16\rho$, its two choices give (LA9) by the same determinant argument as there. Otherwise $d_1=1/x+1/y$ satisfies $0\le1-d_1\le\rho$ since $x-2,y-2\le5\rho/4$ and each reciprocal differs from $1/2$ by at most $5\rho/16$. Thus
$|p d_1-1|\ge |q_v-1|-|\theta|-3\rho\ge s_0/2$.
The corrections cost $O(H^2\rho^4)=o(\rho^2)$. This proves (LA9).

Put $A_0=2+\rho-q_v$. The quantities $k_x^2,k_y^2$ of (B11) are comparable to $A_0\ge\rho$ as before. With $z_0=(u(x,p)/k_x)/(u(y,p)/k_y)$, the bounds used in (B11) become
$$
 |z_0-z_0^{-1}|\ge c_2\rho s_0/A_0,\qquad
 |\alpha_t-\pi/2|\le C(\nu\rho s_0/A_0+H^2\rho^4/A_0+\rho^4).
$$
In the first inequality divide (LA9) by $k_x k_y$. In the second, the derivative of the square root on these comparable squared momenta gives the ratio error, and the rounding error in length is times $k_t\le C$. To see comparability with the grid values choose $\nu$ small so $|q_0-q_v|\le 2\nu\rho\le 2\nu A_0$. Thus the same trace identity gives
$$
             -\operatorname{tr}F_{\rm pair}-2
                           \ge c_3(\rho s_0/A_0)^2 .
$$
First fix $\nu$ small and then use $H^2\rho^4+\rho^4 A_0=o(\rho s_0)$ uniformly. Consequently the absolute trace for $M$ copies exceeds $\rho^{-60}$. Allowing different step lengths inside different plateaux has left the ideal **plateau** transfer constant-coefficient, with the prescribed total length. A thickness rounding only to the step size $H$ would have spoiled this estimate.

For $s_0\le1/4$ there are $O(1/\rho)$ grid points with bounded plateau length. The sum of all their contributions is bounded by
$$
                C L_* \sum_{s_0}\frac{1}{\rho^2 s_0}
                             \le C' L_*\rho^{-3}.
$$
The central range gives the matching lower order by its length and grid spacing. For $s_0>1/4$ there are only a bounded number of components. The sum of the unreplicated lengths per component is $O(\rho^{-1}+\rho^{-1/2})$, by integration of $(2+\rho/3-q_0)^{-1/2}$ as in Part II, since a grid with at least two intervals has spacing at least $\nu\rho s_0/2$ and single endpoints cost $O(\rho^{-1/2})$. The repeat count here is $O(L_*/\rho)$. This proves the asserted $Z_b$ estimate.

Use the two types $BD_-,D_+B$ with $D_\pm$ of length $Z_b$ as in N, and the four comparison words (N3). Put $Z=2Z_b$ and $a=c_5/Z$ for sufficiently small fixed $c_5>0$. Now
$$
        H^2\rho^4=o(a),\qquad a\asymp\rho^3/L_*\ll\rho .
$$
The shift argument at $p=0$ therefore still costs $O((1+\rho Z)a)<\rho/4$ in excluded length. The corrections at $|p|\le a$ in the scalar form comparison there cost $O(a+H^2\rho^4)$ times the squared $H^1$ norm. We obtain $O(Z)$ untwisted roots $\mathcal T\subset(a,3)$. The vertical cuts of N, Section 2, put every twisted root in $[-a/2,3]$ for an arbitrary cyclic sequence within $C\rho^{60}$ of $\mathcal T$. One uses the same barrier with the same step lengths in every $B$. In (B9) and the squared-sum cutoff estimates of N substitute $\rho^{60}$ throughout for $h^{30}$. It is $o(g)$, so (B12) holds with (LA7).

## 3. Horizontal shell count, and validity for physical layers

Let $Z=N_z 2\pi\rho^4/1024$. This gives an integer $N_z=O(\rho^{-7} L_*)$. Choose the short side $L$ to be the first multiple of $2\pi D_0 N_z$ above or equal to $\rho^{-R_s}$, using the **frequency denominator** $D_0$ of the all-order construction here. Thus $L\sim\rho^{-R_s}$, and both $L/Z$ and $L/(2\pi D_0)$ are integers. Horizontal tiling and the fixed probe frequencies are compatible. Use Part II, Sections 4–5 and N, Section 3 with this $L,b$ and the new $\mathcal T$. To check all power requirements,
$$
 \begin{split}
      L_* b^{-2} a^{-1/2}&=O(\rho^{-19/2-6\alpha}L_*^{3/2})=o(L),\\
      a b L&\longrightarrow\infty,\qquad g=o(ab),\\
      Z g L^2&=O(\rho^{2\alpha} L_*)=o(1).
 \end{split}                                                        \tag{LA10}
$$
Consequently the list fits into the common half, the two horizontal types use identical cuts with trace $>\rho^{-60}$ in modulus, and the four sums of single-type spectra per vertical root still exclude a total length $o(1)$ of horizontal offsets. This leaves a single offset independent of the three words, their lengths and the twists. We have (B7) on the retained modes as in N.

Implement the all-order physical layers on these tiles. They depend only on each triple of bits and coordinates within a tile by locality. We give details of the changes needed in Part III, Section 2. Suppose $|\omega-1|\le\tau$ at a twisted eigenfield. The estimates (C4) hold at every fixed order since the horizontal derivatives in the all-order lemma are bounded. For unequal steps $h_j$ use the norm $\sum h_j\|v_j\|^2$ under the square root. Left samples approximate the field with error $\le H\|V'\|$, and the same step suprema estimate holds as for equal steps. Expand through $J_0$ using $J_0+1$ integrations, then use the all-order lemma at $\eta_j=b/h_j^2$. All horizontal derivatives needed for these operations have the uniform bounds (C4). The common plane decomposition still works, since $w$ is common, even though the ideal polynomial coefficients multiplying its powers can vary by plateau. Each matrix on a retained mode has norm $\le C(1+p)$, so the exponential truncation costs $C h_j^{J_0+1}(1+p)^{J_0+1}$ per unit input. Thus on the retained modes the errors $e_j$ of (C6) satisfy
$$
 \left(\sum h_j\|e_j/h_j\|_2^2\right)^{1/2}
                 \le C(H^{J_0}+\tau).
$$
Indeed the integrated remainder and the layer lemma give the first term, and replacing the physical $\omega$ by one costs $C h_j\tau$ times a fixed-order sample bound before division by $h_j$. The sum with the extra power of $1+p$ is bounded by the horizontal derivative argument of Part III. The discarded modal norm tends to zero since $H^{-1/(2J_0)}\to\infty$. Interpolation as in (C6) on each actual step costs a bounded factor in this residual norm and preserves a positive lower bound for the norm of the interpolated states. Applying (B7) gives an upper bound $C(\rho^{24}+\tau)/g=o(1)$, a contradiction. These uniform estimates work on all twisted cyclic cubes, without an error proportional to the number of tiles.

## 4. Scalar cubes and the finite search

Use (C7) with $\gamma$ fixed small enough for the $.005$ estimate in N, Section 3. In each short tile take
$$
       l=L/\lceil L/\rho^{48}\rceil,\qquad
       \lambda=l/\lceil \rho^{-48}\rceil .
$$
Make the bad cubes **common to the eight arrays** by taking the union over both vertical types of all cubes meeting a sublayer interface in their interior. Interfaces need not coincide for the two types. In any height interval of length $H$ there are only boundedly many such planes, since all step lengths are at least $H/2$ and the number of sublayers per step is fixed. On bad cubes use the vertical $t$ at cube center with the right-hand convention. The putative scalar eigenfield at $|\omega-1|\le\tau/2$ gives the same bound on $E^*$ as in Part III, Section 4. In an interval of length comparable to $H$ its bad strips have combined width $O(l)$, so the integrated squared cost bound there is $O(l/H)$ by the one-dimensional estimate on $U$ in that proof. Thus the bound in (C8), including the additional $\lambda$ for the magnetic potential, becomes
$$
                  C(l+\sqrt{l/H}+\sqrt{\lambda/l}+\lambda)=o(\tau)
$$
by $48-\alpha>2(22+18\alpha)$. This again contradicts the layered spectral exclusion. The ordering of vertical types and the unnormalized separation by $.5\rho$ follow as in N because every corresponding point of the two types uses the same good or bad classification.

Use $\lceil\rho^{-24}\rceil$ subdivisions per microscopic cell axis. Divide by $2-13\rho$, sample and round down to multiples of $\rho^{25}$. Use the distinctness adjustment of N, Section 3 with this grid unit. The relative form error $O(\rho^{24})=o(\tau)$ still leaves an excluded relative radius $\tau/4$ on every twisted cyclic cube. The materials meet (N1).

For the conventional period of (LA6), put $k=\lceil U^{97/200}/L\rceil$ and use a tile of side $kL$ composed of $k^3$ copies of a single short tile, for each of the eight types. This is allowed because **arbitrary** cyclic strings of short types were covered. This enlargement is done *after* the shell count. In particular there is no larger set of sums to exclude in (LA10). Since $97\beta/200>R_s$, $kL\sim U^{97/200}$. The number of voxels per axis is at most
$$
             C kL\,\rho^{-120}\le U^{1298/200}
$$
for small $\rho$, since $120+97\beta/200<1298\beta/200$. Rescale to unit side. Then $f_0=kL\sqrt{2-13\rho}/(2\pi)$ lies between $.12 U^{97/200}$ and $.5 U^{97/200}$ and $f_0\tau/d_0\to\infty$ by $22+18\alpha<\beta$. Thus a multiple $f_c$ of $d_0$ in the indicated range has clearance at least $10d_0$ even after rounding its center. This completes the existence proof for the search in Section 1.

## 5. Randomization and parameter checks

For Example 1 take a single array, say $\sigma_{000}$, repeated periodically and use $d=d_0$, $F,f_c$ from (LA6). Use its construction of $A,w$ and $v_i$, with the actual $D_0$ of the input. This gives (3) and every hypothesis of [Theorem D](fractional.md), since the checks there apply to every such background. All the first-law estimates in Example 1 hold with these substitutions. If desired omit the enlargement by $k$ and in the **crystal** selection put
$B_0=2^{\lceil R_s\log_2(1/\rho)\rceil}$ in place of $U^{97/200}$, with $F=16B_0$ and $d_0=2^{-24}B_0/U$. One may use $k=\lceil B_0/L\rceil$ in the last paragraph to ensure its numerical center bounds, so $1\le k\le2$ for sufficiently small $\rho$. Then $B_0\le kL\le B_0+L\le(2+o(1))B_0$ and the same center clearance holds. This gives a conventional period of order $\delta^{-19/2-7\alpha}$ wavelengths, frequency width of order $\delta^{\beta-R_s}$, squared-frequency width of order $\delta^{\beta-2R_s}$ and the same relative and length powers. The period is a conventional period in both versions.

For the packing use (LA6) for the arrays, with the $z$ of [J](pairs.md) (or M, Section 9) for C and that of (DC5)–(DC6) of [C′](jitter.md) for C′. Keep the actual contrast $D$ and all physical rules, measuring $F,d=d_0/4$ and every other parameter depending on $U,M_c$ with the **new** $U,M_c$. The crossing, activation, displacement and pulse calculations need no assertion about the path at large contrast. Here is a check of the substitution, distinguishing the two roles of the old $\rho$.

* All powers in $U$ in the proofs are unchanged, including $d/F=2^{-30}/U$, the integrality conventions in C, $M_c\le U^7$, $U\ge2^{10000}$ and (Q9). The center interval and clearances of Q, Section 2, use only (LA6) and the $\sqrt{c_-}$ or $\sqrt\lambda$ scalar factor. In checks that used $U^{-1}=\rho^{200}$ for smallness relative to **material** parameters we have instead $U^{-1}\le\rho^{22}$, $\rho\le z/1024$. For J, M and C′, $z\le D$ and $z$ is smaller than $1/R$ for group radius $R$ by their $b_*$ formulas. Hence $R<U$, $U^{-1}\le D^{22}$, $d=2^{-26}U^{-103/200}\le D/1024$, $hF\le U^{-323}$, and $1200U^{-400}\le D^6$ with the much stronger powers required in (J2). The physical pitch $h$ here has the meaning of (Q9). The finite-stage dependence and all tests (Q6)–(Q12), (O4), (I10), (CA5)–(CA11) therefore have their original bounds. In the small-$D$ gluing argument [D″](implant.md) one still has $U^{-1}\le D^{22}$ and the core scales of C.
* In the lookup, separation and nonperiodicity proofs use **the actual $\rho$** throughout (N1)–(N2) and (DC6). The common material test tolerance $\eta=U^{-12}$ in Q is $o(\rho)$ since $U^{-1}\le\rho^{22}$. The upper bound $1+20\rho$, vertical separation $\rho/8$, and separation from the homogeneous endpoints in (DC6) are the same. For sufficiently small $\delta$, the first finite search succeeds and $\rho=\Theta(z)$, giving the same fixed lower bounds on the spread of the bias. Thus the statistical arguments in N, M, C and C′ are unchanged.
* One intermediate inequality in [D″](implant.md) needs a change. Replace the last bound $U^{-1/32}$ in (DB3) by $U^{-1/6}$, since $b_{\rm DB}D^3\ge U^{-1/6}$ at sufficiently small allowance by $U^{-1}\le D^{22}$ and $22/6>3$. Here $b_{\rm DB}>0$ is the fixed coefficient in (DB3). This bound is used only to dominate the relative error $O(U^{-1/4}+U^{-11/8}+1/(BF))=o(U^{-1/6})$ in (DB9), so (DB6) still holds. The remainder of the gluing proof and (DB1) are unchanged. For (CA2), (DA1) the response and induction bounds use $U$ and the fixed material parameters as above. For the finite pulse statements the scales $U^{5/4},A,\sigma$ of (CB8)–(CB10) and [P′](drive.md) retain exactly their expressions in $U,d$. In particular the logarithmic factor is a cost in block size even when the tail length is shorter.

Finally $z=\Theta(\delta^j)$, so $U=\Theta(\delta^{-\beta j})$, with a bounded dyadic factor, and the table follows. This proof gives each fixed exponent separately, with no control uniform in $M_0$ and no claim of the endpoint 22.

