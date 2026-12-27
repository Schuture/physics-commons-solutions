# Same low-order correlations, different transport over a specified distance

**Theorem Y (proved).** There is a finite-scale consequence for a packing whose law uses **no periodic template at any order**. It is a propagation result, with no assertion of absolutely continuous spectrum. It also gives a test of how much the designed high-order correlations in [Theorem J](pairs.md) matter. We compare the following two stationary mixing laws of identical nonoverlapping spherical particles of the same dielectric material, with the same pitch parameter $h$, radius $h/20$, orientation and displacement laws.

* $\mathbb P_1$ is the packing of J.
* $\mathbb P_0$ uses exactly the same potential parents and groups but sets the bias to zero everywhere. In each group every visibility bit is now an independent fair coin. All ungrouped parents are kept, as in J. No crystal, mask, phase map or scale-dependent rotation is used to place the particles. Equivalently, up to the uniform length scale $h$ the **law of the centers** here depends only on $m$.

Both Maxwell spectra contain $(0,F]$ almost surely by the patch argument of J. For every chosen $m\ge3$ the two laws have the same dielectric joint laws and the same point factorial moments at all orders below $m$. This includes identical density, two-point function and the same two-point scattering information. Only the second law is asserted to be isotropic at all orders.

Use the scales of [Theorem Q](power-packing.md) as specified in J. Put $f=f'$ at the center of the localized window, $I=(f-d/2,f+d/2)$. In physical coordinates let $T$ be the operator of (1), with weight $W_e=\operatorname{diag}(I_3,e I_3)$ for the actual permittivity $e$. Measure time in units $a_{\rm cell}/c_0$ so that the evolution in our sign convention is $e^{2\pi i t T}$. For
$$
            2^{60}d^{-2}\le R\le U^4,\qquad w=\sqrt R,
$$
take source and receiver cubes $X_R,Y_R$ of radius $w$ in maximum norm centered at zero and $R e_1$, respectively. As usual their symbols can mean restriction by multiplication. All the following transfer norms use field energy.

1. With $\mathbb P_0$ probability at least $1-U^{-400}$, **simultaneously** for these distances,
$$
         \|Y_R e^{2\pi i n R T}1_I(T) X_R\|\ge .99,                 \tag{Y1}
$$
where $n=\sqrt c$ and $c$ is the deterministic homogeneous effective scalar of the stopped model at zero bias in Part I of Q. In fact a deterministic input with a smooth interior envelope, specified below, suffices up to energy normalization.
2. With $\mathbb P_1$ probability at least $1-U^{-30}$, simultaneously for these distances,
$$
         \sup_{|g|\le1}\|Y_R g(T)1_I(T) X_R\|\le U^{-20}.            \tag{Y2}
$$
3. For the expectation in (7) at $x=0$ with interval $I$, call the value $M_{60}$, allowing infinity. Then $M_{60}\le U^{190}$ under $\mathbb P_1$ and $M_{60}\ge U^{233}$ under $\mathbb P_0$.

These are finite-parameter comparisons. They do not exclude a very large eventual localization scale in the second, unmodulated medium. We do not renormalize a filtered source by dividing by its spectral mass. In particular (Y2) can include a small local excitation probability. The pure point, occupation and eigenfield tail assertions are proved separately in J. See the [numerical checks](../code/packet.py) and [output](../data/packet.log).

## 1. A single event for the unmodulated medium

All the powers below have substantial slack since $U\ge2^{10000}$, $D\le 2^{-40}$, $d=2^{-26}U^{-103/200}$ and $U^{2/5}\le f\le F\le U$ by (C2) and (Q9). In particular the range of distances is nonempty.

In the cube of side $8U^4$ centered at zero, tile by the mesoscopic cubes $B$ of side $l$ as in (Q6). Use their fixed grid only for the proof. With $\mathbb P_0$ probability at least $1-U^{-400}$, (Q6) holds with $\sigma_0=c$ on **every** such cube. Here is the verification with the enlarged volume. No coordinate changes or bias boundaries occur. Couple to the stopped law through the same stage as in (Q9), in the physical cube enlarged by $10Rh$ with $R$ here denoting the **anchor separation parameter** in Theorem P. In microscopic units the needed side is at most $200 U^{335}$. By (P2) and the estimates preceding (Q11), the failure probability is below $U^{-500}$, since $2^{-16}\sqrt U>5000\log U$. Test on the full tiles of side $b_1 h$ under the homogeneous stopped law. Apply (Q5) at side $b_1$ in microscopic units and the variance estimate of Section 3 of Q, now with $\le 8^3 U^{129}$ mesoscopic cubes. The union bound costs at most
$$
    8^3 U^{129}\,18\cdot9\cdot27\cdot4\, U^{24-768}<U^{-500}.
$$
Pasting gives the asserted event. All scales are those of the original packing. In particular this proof does not truncate the physical model.

Here are convenient linear operations on this event, for complex electric fields $E$ supported strictly inside the large cube. On each mesoscopic cube use the minimizing added gradient $g$ and curl $s$ in (21) for the arithmetic mean $p$ of $E$ and for $cp$, respectively. They are linear in $p$ by orthogonal projection in the respective weighted norms. Extend by zero to all space and write the resulting maps as $g[E],s[E]$. The two fields have zero mean on each cube, $\operatorname{curl}g[E]=0$ and $\operatorname{div}s[E]=0$ by closure of compactly supported tests. The proof of (Q8) using the ordinary cube average inequality gives
$$
 \begin{split}
  \|g[E]\|&\le D\|E\|,\qquad \|s[E]\|\le4\|E\|,\\
  \|e(E+g[E])-c E-s[E]\|&\le
     15 U^{-6}\|E\|+4l\|\nabla E\| .                               \tag{Y3}
 \end{split}
$$
Indeed for the first estimate test the minimizing equation against $g$, using $e\ge1$, $|e-1|\le D$ and the zero mean. For the second and third use the same square expansion as after (Q8), with $\|E-p\|\le l\|\nabla E\|$ when $E\in H^1$. There is a linear $W[E]$ with
$$
            C W[E]=s[E],\qquad \|W[E]\|\le 2\pi l\|s[E]\| ,
 \qquad C=(2\pi)^{-1}\operatorname{curl}.
$$
Use the potential argument of (Q7) with the whole-space Fourier transform. In detail, $|\langle s[E],u\rangle|\le l\|s[E]\|\|\nabla u\|$ on $H^1$ by the zero cube means. Taking the Fourier transform of the test to be that of $s[E]$ divided by squared radian momentum on expanding annuli proves the required inverse derivative bound. Invert curl on the transverse plane. There is no need to localize $W[E]$ spatially.

## 2. Translation of a frequency-filtered packet

Write $T_c$ for the constant-medium operator and $V_j$ for its symbol at wavevector $e_j$ in cycles, acting by
$$
               V_j(H,E)=(-e_j\times E,e_j\times H/c).
$$
In the energy metric of $c$ we have $\|V_j\|\le1$. For $k=-nf e_1$ set
$$
           p=(e_3,e_2/n)/\sqrt2,\qquad q_j=V_jp/f\quad(j=2,3).
$$
The constant vector $p$ has unit $c$-norm. We have $V_1p=-p/n$, and each $q_j$ has both components parallel to $e_1$ or zero, so $V_1q_j=0$. The sign of $k$ here makes the packet travel to the right.

Let $\phi(x)=\prod_{i=1}^3 a(x_i)$ with $a(u)=(2/\sqrt3)\cos^2(\pi u/2)$ for $|u|\le1$, zero outside. The first derivative vanishes at the ends before extension, and the one-dimensional $L^2$ norms of $a,a',a''$ are $1,\pi/\sqrt3,\pi^2/\sqrt3$. Use
$$
 A(t,x)=w^{-3/2}\phi((x-t e_1/n)/w),\qquad
 \Psi=(H,E)=e^{2\pi i(k\cdot x+f t)}
          \left(p A+\sum_{j=2,3}\frac{q_j}{2\pi i}\partial_j A\right).
                                                                         \tag{Y4}
$$
Denote its leading term by $\Psi_0$. All supports through $0\le t\le n R$ are well inside the tested large cube. For a field norm with subscript $c$ or $e$ use the corresponding energy metric.

By direct substitution the terms with zero and one derivative on $A$ vanish in $(T_c+i\partial_t/(2\pi))\Psi$. Indeed $-\!nf V_1p=fp$, $(V_1+I_6/n)p=0$, and $(-nf V_1-f I_6)q_j=-V_jp$. This gives
$$
 \|\Psi-\Psi_0\|_c\le1/(fw),\qquad
 \| (T_c+i\partial_t/(2\pi))\Psi\|_c\le100/(f w^2).                  \tag{Y5}
$$
For the second bound sum six second-derivative terms, each bounded by $12/((2\pi)^2 f w^2)$. The following loose estimates follow from the same product rule, using $f\ge1$,
$$
 \|E\|\le2,\quad \|\dot E\|\le20 F,\qquad
 \|\nabla\dot E\|+\|\ddot E\|\le10^3 F^2,\qquad
 \|\dot\Psi-2\pi i f\Psi\|_c\le3/w .
$$
For example the carrier costs at most $2\pi F$ per time derivative and $2\pi\sqrt2 F$ per spatial derivative. At most two derivatives on any single factor of $\phi$ are needed even for $\partial_i\partial_t\partial_j A$ since $j=2,3$. Thus these bounds hold in the indicated strong or weak derivative senses, with the time derivatives continuous in $L^2$ by translation.

Use the field in the **actual medium**
$$
       \widetilde\Psi=
          \left(H+\frac1{2\pi}W[\dot E],\, E+g[E]\right).
$$
Both components are in the curl domain and differentiable in time in $L^2$. The new electric term contributes zero curl. The magnetic correction in the second equation contributes $-i s[\dot E]/(2\pi)$ in the pencil residual, canceling the flux correction in (Y3). The extra term in the first equation is $i W[\ddot E]/(2\pi)^2$. Hence
$$
 \begin{split}
 \|(T+i\partial_t/(2\pi))\widetilde\Psi\|_e
    &\le 200/(f R)+10^6 U^{-5},\\
 \|\widetilde\Psi-\Psi_0\|_e
    &\le 2/(fw)+80 l F+4D<10^{-8},\\
 \|(T-f)\widetilde\Psi\|_e&\le 10/w .                               \tag{Y6}
 \end{split}
$$
For the first estimate use (Y3) on $\dot E$, $F\le U$, $l\le U^{-32}$ and the uniform weight comparisons. For the last use the first estimate and bound $\|\partial_t\widetilde\Psi-2\pi i f\widetilde\Psi\|_e$ by $10/w+10^5 l F^2$, by the linear correction bounds and the preceding estimates. In particular $w\le U^2$.

Integrating the derivative after applying $e^{-2\pi i t T}$ bounds the propagated initial error through time $n R$ by $2\pi n(200/f+10^6/U)<10^{-8}$. By the spectral theorem the cost of filtering the initial corrected field to $I$ is at most $20/(d w)\le20/2^{30}$. Return to the initial and final leading terms by the second bound of (Y6). We have
$$
 \| e^{2\pi i n R T}1_I(T)\Psi_0(0)-\Psi_0(n R)\|_e<10^{-6}.
$$
Each leading term has actual energy norm within $2D$ of one, since $c,e\in[1,1+D]$. These two fields are supported on precisely the source and receiver sides required in (Y1). This proves (Y1) on the common event of Section 1. The same estimate through intermediate times holds with the receiver translated to the intermediate center.

## 3. Uniform suppression in the designed law

Under $\mathbb P_1$, condition on $\Phi_0$. In reference coordinates define
$$
 B(x,y)=\sup_{|g|\le1}\|P_y g(T)1_I(T)P_x\| .
$$
By [Theorem L, (18)–(19)](localization.md) and the conditional induction in P and J, at index distance $a\ge3L_0$, with $3\ell\le a<3L_{k+1}$, $\ell=L_k$,
$$
           \mathbb E(B(x,y)^2\mid\Phi_0)
               \le 2\ell^{-100}\le 2(6/a)^{200/3}.                 \tag{Y7}
$$
Indeed $C_F\le U^4$, $\ell\ge L_0\ge U$ and $d\ell\ge4096\sqrt\ell$, so the square of (19) is smaller than $\ell^{-100}$. Moreover
$$
                 2^{24}/d^2\le L_0\le2^{26}/d^2\le U^3,
$$
by (5) and (Q10), since $1+\lceil1010\log_2 U\rceil\le1/d$.

Physical projections are taken to the corresponding image sets by the energy isometry for $\Phi$. These sets may depend on the random parents. To use deterministic lists given $\Phi_0$, enlarge the images by the bound $|\Phi-\Phi_0|\le h$ from the local flattening. All reference unit cells needed for all $R$ lie within distance $10U^4$ of $\Phi_0(0)$, and the two ends of every relevant pair have index distance at least $R/2$ by the distortion bounds in (28) and $w=\sqrt R$. This exceeds $3L_0$. The common list of all such possible pairs with distance at least $2^{59}/d^2$ has at most $(22U^4)^6\le U^{25}$ entries. The squared norm between any two unions of pieces of cells is at most the sum of squared block norms over the associated pairs, by Cauchy–Schwarz. Thus for every $R$ simultaneously the square on the left of (Y2) is bounded by the sum of $B(x,y)^2$ over the common list. Its conditional expectation is at most $2U^{25-100}$. Markov proves (Y2).

For the moment bound, keep physical unit cells at distance $a$ in the definition of $M_{60}$. For $a<12 L_0$ use one for the squared norm. Beyond this range the corresponding reference cell lists around the two centers have at most $10^3$ members each and separations at least $a/3$. Their lists can again be chosen before sampling the parents. Thus (Y7) bounds the expected squared supremum by $2\cdot10^6(18/a)^{200/3}$. Summing over at most $24a^2+2$ cells per shell with the specified weight gives $M_{60}\le U^{190}$, since the short sum is at most $(30L_0)^{63}$, $L_0\le U^3$ and the far sum is at most $10^{120}$ by integral comparison.

Finally use (Y1) under $\mathbb P_0$ at $R=U^4$, $w=U^2$. Cover $X_R$ by at most $(3w)^3$ unit cells, likewise $Y_R$. All the index separations exceed $R/2$. The expectation of the sum of the squared block suprema exceeds $.9$ by (Y1) and the same Cauchy–Schwarz bound. By stationarity and the definition of $M_{60}$ this sum in expectation is at most $(3w)^3(2/R)^{60} M_{60}$. Therefore $M_{60}\ge .9(R/2)^{60}/(3w)^3\ge U^{233}$.

**Interpretation.** Finite-order structural agreement does not control the quantitative transport response in this class. The test compares absolute transfer of energy through a bulk frequency filter on a prescribed, very long scale. It gives no universal infinite-volume transport classification of the homogeneous comparison packing. The deterministic packet is an input to a spectral filter. The output has the Maxwell divergence constraints, as proved for (1). The unfiltered input is not required to satisfy them.

