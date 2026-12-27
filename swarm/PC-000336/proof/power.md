# Polynomial contrast bounds, III. A scalar Maxwell gap

**Proved**, using [Part I](power-layers.md) and [Part II](power-channels.md). These three parts give an independent quantitative version of the weak-gap input. They are not needed for the alternative computable selection based directly on PC-3620 in [the packing proof](packing.md). The powers are deliberately large. We give them to specify the dependence on contrast, with no pretense of useful fabrication scales. [Small-case tests](../code/power_medium.py) and [output](../data/power_medium.log) check the transfer, scalar mixture and power bookkeeping.

## 1. Precise statement

Let $0<D_0\le1$ be dyadic, an allowance for **permittivity** contrast. Here $D_0$ again means the allowance, not the absolute integer in (B2). The following procedure is total. Try $\rho=D_0/1024$, then halve it on each failed attempt as in Section 6. The first attempt works for every sufficiently small $D_0$. Define
$$
    R=97,\qquad S=103,\qquad
    d=2^{-24}\rho^S,\qquad F=16\rho^{-R}.                            \tag{C2}
$$

**Power theorem.** The procedure returns a unit-period scalar voxel dielectric $1\le\sigma\le1+D_0/4$ and a rational $f_c\in[\rho^{-R}/10,12\rho^{-R}]$. With $J=[f_c-d,f_c+d]$ the comparison gap (3) in [Theorem L](localization.md) holds. The number of equal voxels **per axis** can be taken at most $\rho^{-1298}$. Thus in conventional frequency units the returned inner width $2d$ is of order $D_0^{103}$ and in squared frequency the width $4f_c d$ is of order $D_0^{6}$. The relative width is of order $D_0^{200}$. The conventional period in vacuum wavelengths at these frequencies is of order $D_0^{-97}$. The unit period need not be primitive. See [examples](examples.md) for the randomization and localization lengths.

This is a guarantee for particular constructions and subintervals. It estimates neither the supremal gap nor the smallest band index allowing one. The proof gives powers with an unspecified asymptotic onset and a separate terminating algorithm for every input, including above the onset.

## 2. A gap for the layered tensor

Continue in the temporary radian coordinates of Parts I–II. Let $\mathcal E=\operatorname{diag}(M,1/v_0)$ be the physical tensor in (A1), using the ordered real layers in every thickness-$h$ step for its specified value $t$. The weight in (B3) is common, with the choice of Part II. The number of sublayers per step is bounded by an absolute constant. The coefficients are $2I+O(\rho)$ with bounded derivatives of every fixed **horizontal** order. More precisely in each sublayer they are $tI+O(\gamma\rho^2)$, with $|t-2|\le2\rho$ and the zeroth-order constant independent of the fixed $\gamma$ for sufficiently small $\rho$. This follows from Part I for the vertical entry too since $v_0$ stays bounded away from zero. No regularity in the vertical variable is required at an interface. We prove exclusion at every twist for
$$
                         |\omega-1|\le h^{10}.                        \tag{C3}
$$
Here $\omega$ is the radian frequency with vacuum speed one. Consider a hypothetical Bloch eigenfield on the $L,L,Z$ box at such a frequency. It satisfies
$$
  \operatorname{curl}\operatorname{curl}E=\omega^2\mathcal E E,
                \qquad \operatorname{div}(\mathcal E E)=0,
                \qquad \|E\|_2=1.
$$
We use (1)–(2) of Theorem L, with the Fourier factor removed and with electric weight matrix $\mathcal E$. The same argument for the magnetic form applies directly since $\mathcal E$ is uniformly positive and bounded. Thus excluding eigenfields suffices. Inner products below integrate over a period with the chosen twists.

**Horizontal derivative estimate.** Write $C=\operatorname{curl}E$ in this paragraph. It has bounded $L^2$ norm by testing the equation and bounded first derivatives since $\operatorname{div}C=0$ and $\operatorname{curl}C$ is bounded. These derivative bounds use the Fourier identity for curl and divergence, which holds for every twist with the same constant. We claim that for every fixed horizontal derivative $D^\alpha$, $D^\alpha E$ is bounded in $L^2$ and $D^\alpha C$ in $H^1$, independently of all periods and twists. Induct from order zero. To increase the order from $m$ to $m+1$, take $U$ to be a product of $m+1$ horizontal difference quotients applied to $E$. Its Fourier transverse part, including the entire zero momentum if present, has norm at most $\|D^\beta C\|_2$ for the product $D^\beta$ of the first $m$ indicated derivatives. Indeed the remaining quotient symbol is bounded by momentum length, and the constant mode vanishes. For the longitudinal projection $\Pi$ at nonzero momentum, the divergence constraint yields
$$
             2\|\Pi U\|_2\le C_1\rho\|U\|_2+C_m .
$$
Apply the differences to $(2I+(\mathcal E-2I))E$ and project. All product terms with a difference on the coefficient use only previously bounded derivatives of $E$, since translated lower difference quotients obey the same Fourier bounds. The coefficient on $U$ is a translate of $\mathcal E-2I$. Absorb for small $\rho$ and take increments to zero by Fourier truncation or Fatou. Differentiating $\operatorname{curl}C=\omega^2\mathcal E E$ now gives the next bound on $C$ by its divergence-free condition. This proves the claim. Constants named $C_i$ throughout this proof are finite constants for fixed orders and may change between estimates.

Put $X=E_{1,2}$ and $Y=(C_2,-C_1)$, with the subscripts here denoting components of the curl. Write $V=(X,Y)$. Distributionally,
$$
 Y=\partial_z X-\nabla E_3,\qquad
 \operatorname{div}_{\rm hor}Y=\omega^2 E_3/v_0,qquad
 \partial_z Y=Q X-\omega^2 M X .
$$
Consequently $V'=A_i(\omega)V$ inside a sublayer with the generator (A1) after $v_0\mapsto v_0/\omega^2$, $M\mapsto\omega^2 M$. This proves the physical sign and tensor conventions. It also shows the state has no jump across layers. More precisely for every fixed $m$,
$$
 \int_0^Z\big(\|V\|_{H^m_{\rm hor}}^2+\|V'\|_{H^m_{\rm hor}}^2\big)dz\le C_m,
             \qquad \int_0^Z\|V\|_2^2 dz\ge c>0.                      \tag{C4}
$$
The upper bounds follow from the horizontal estimates and the displayed equations. For the lower bound $\|E\|_2\le C\|V\|_{L_z^2 H^1_{\rm hor}}$, and the square of this last norm is at most the product of the $L^2$ and $L_z^2 H^2_{\rm hor}$ norms by Fourier Cauchy–Schwarz.

**Sampling without a horizontal cutoff in the material.** Denote the states at step starts by $V_j=V(jh)$ with the twisted endpoint convention. For a sequence of plane fields use
$\|u\|_h^2=h\sum_{j=0}^{Z/h-1}\|u_j\|_2^2$.
The piecewise constant left samples approximate the field to within $h\|V'\|_{L_z^2 H^m_{\rm hor}}$ in the corresponding integral norm by the fundamental theorem of calculus. The same bound on each step applies to the difference from **any** point there, so the sequence of suprema of the $H^m_{\rm hor}$ norms is bounded in this weighted square sum. In particular $\|V_j\|_h\ge c'>0$.

On a step use the integral equation for $V$ eleven times. The terms with up to ten factors acting on $V_j$ are precisely the chronological truncated product, since a simplex with $r$ points inside one sublayer has volume $(h s_i)^r/r!$. The remainder uses eleven factors on the field inside the step. It is bounded by $C h^{11}$ times the step supremum in $H^{22}_{\rm hor}$, since each letter costs two horizontal derivatives at most with uniform coefficient bounds. These integrations are legitimate in the indicated Sobolev spaces by (C4). Replacing $A_i(\omega)$ by $A_i(1)$ in the finite terms costs at most $C h|\omega-1|$ times the same bound by a telescoping product. Applying (A4) and summing gives
$$
       \left\| V_{j+1}-\sum_{k=0}^{10}
          \frac{h^k}{k!}(A^{\rm id}_{t_j})^k V_j\right\|_h\le C h^{11}.
                                                                         \tag{C5}
$$
All estimates use a fixed finite number of derivative bounds. The large number of steps has not been estimated by an exponentially growing transfer product.

Project the plane fields onto the common orthonormal modes in Section 1 of Part II. For each fixed $k$ the weighted norm of the samples with additional modal factors $(1+p)^k$ is bounded by (C4) and the sampling estimate. Indeed $(I+P(w)+Q(w))^k$ is a differential expression of order $2k$ with bounded coefficients. Thus the part at $p>h^{-1/10}$ has norm tending to zero. On the retained modes write $A_j$ for the two-by-two matrix in (B5), using the unitary swap of the two amplitudes where needed. It has norm $\le C(1+p)$ there. Since $h(1+p)$ tends uniformly to zero, the degree-ten exponential truncation costs $C h^{11}(1+p)^{11}$ per unit input. Orthogonality and the preceding weighted bounds give for the retained samples $v_j$
$$
         e_j=v_{j+1}-e^{h A_j}v_j,\qquad
         \|e_j\|_h\le C h^{11},\qquad \|v_j\|_h\ge c''>0.               \tag{C6}
$$
Here each equation is read in every retained channel and the norms sum all those channels.

On $0\le t'\le h$ within step $j$ interpolate by
$$
          u(jh+t')= e^{t'A_j}v_j+(t'/h)e^{(t'-h)A_j}e_j.
$$
The ends agree with the samples, including across the twist, and the residual is $h^{-1}e^{(t'-h)A_j}e_j$. Since both exponentials differ from the identity by $o(1)$ in norm uniformly, $\|u\|_{L_z^2}$ summed in squares across modes is bounded below and the residual norm is $O(h^{10})$. Now (B7) gives an upper bound $C h^{10}/g\le C\rho\to0$, a contradiction. This proves (C3). Since $L/Z$ is integral, the same exclusion holds on the cube of side $L$ with every twist. Split into the eigenspaces of translation by $Z$ on the vertical circle, using its finite set of phase roots.

## 3. A scalar microstructure for a nearly constant tensor

We next prove a quantitative version of the static realization step. On a unit torus take the nine vectors
$$
       k_j\in\{e_i:1\le i\le3\}\ \cup\ \{e_i+e_l,e_i-e_l:1\le i<l\le3\},
                       \qquad n_j=k_j/|k_j|.
$$
For positive $\alpha_j$ near one let
$$
 e(y)=c+\rho f(y),\quad c=t+3\rho^2/(2t),\quad
 f(y)=\sum_j\sqrt{\alpha_j}\cos(2\pi k_j\cdot y).
$$
For a constant vector $p$ solve for a periodic mean-zero gradient $u_p$ such that $e(p+u_p)$ is divergence free. With $\Pi$ the orthogonal projection onto mean-zero gradients,
$$
                u_p=-(\rho/c)\Pi f(p+u_p).
$$
In this expression $\Pi f$ means projecting after multiplication. Its norm is bounded by $\|f\|_\infty$, so the geometric series converges for small $\rho$. The mean flux $A p=\int e(p+u_p)$ defines a real symmetric positive matrix, since its pairing with a second constant vector is unchanged by adding that vector's corrector. The series gives
$$
            A=cI-\frac{\rho^2}{2c}\sum_j\alpha_j n_j n_j^T+O(\rho^3).
                                                                         \tag{C7}
$$
Indeed the linear mean vanishes and the quadratic term follows by projecting the separate cosine modes. The remainder is $O(\rho^3)$ also in each first derivative in $\alpha_j$ by differentiating the norm-convergent series, bounded by a differentiated geometric majorant on, say, $[.9,1.1]^9$.

At all ones the dyads sum to $3I$, so $A=tI+O(\rho^3)$ uniformly for the $t$ in Section 2. The six directions given by the axes and the three sums have linearly independent dyads spanning symmetric matrices, by looking first at off-diagonals. Keep the difference directions fixed. For **every** prescribed $\|A_*-tI\|\le C_*\gamma\rho^2$ with the uniform zeroth-order constant of Section 2, there is a choice $|\alpha_j-1|\le .1$ giving exactly $A_*$ if $\gamma$ is fixed sufficiently small. Indeed invert the linear term of (C7) on the six variables and move the remainder to the right. Its inverse costs $O(\rho^{-2})$, giving a fixed point map of Lipschitz constant $O(\rho)$ and displacement at the center $\le C(\gamma+\rho)$, with $C$ independent of $\gamma$ by the bound on $C_*$. Fix $\gamma$ small enough that $C\gamma<.02$, then take $\rho$ sufficiently small. This is a contraction on the closed ball of radius $.1$ in the maximum norm about all ones. Iteration is Cauchy by the geometric bound and gives the specified solution. In particular
$$
                   2-13\rho\le e\le 2+13\rho.
$$

Writing $u_p=\nabla\phi_p$ and $e(p+u_p)=A_*p+\operatorname{curl}\psi_p$, both periodic potentials can be taken in $H^1$ with norms $\le C|p|$. This follows mode by mode by inverting the derivative on the mean-zero parts, with the flux remainder solenoidal. All statements extend complex linearly. The quadratic term of (C7) uses the **longitudinal** Fourier projection.

## 4. Quantitative comparison on all phases

It is useful to keep a rate even though the material has sharp layer interfaces. Tile the $L$ cube by equal cubes of side $l=L/\lceil L/h^{24}\rceil$. In each that lies entirely within one sublayer, up to faces, sample $A_*=\mathcal E$ at its center. Fill that cube by the periodic material from Section 3 scaled to microperiod
$$
                     \lambda=l/\lceil h^{-24}\rceil .
$$
Call these cubes good. On all other cubes put constant two. Call the resulting scalar $e_h$. We show that its spectrum avoids $|\omega-1|\le h^{10}/2$ at every twist.

Suppose to the contrary that there is an eigenfield normalized by $\|E\|=1$, with equations
$$
       \operatorname{curl}E=-i\omega H,\qquad
       \operatorname{curl}H=i\omega e_h E.
$$
In particular $\|H\|^2=\int e_h|E|^2$ is bounded above and below. Split $E$ into the transverse part $E_T$ (including zero momentum if present) and the gradient part for this twist on the whole cube. Then $\|E_T\|_{H^1}\le C$ by the curl bound. Choose $E^*=E_T+u$ with $u$ in the gradient space so that $\operatorname{div}(\mathcal E E^*)=0$. This is the unique weighted orthogonal choice by coercivity, with norm $\le C$. Its curl is exactly that of $E$.

The horizontal first derivatives of $E^*$ have norms $\le C$, since the transverse derivatives have this bound and the longitudinal difference quotients are controlled by projecting the equation for $\mathcal E E^*$ as in Section 2. The first two components of $E^*$ have bounded vertical first derivatives by the curl equation, and $(\mathcal E E^*)_3$ does by the divergence equation using the horizontal bounds. Thus the vector
$U=(E^*_1,E^*_2,(\mathcal E E^*)_3)$
is globally bounded in $H^1$. Its norm is pointwise comparable to that of $E^*$ because $\mathcal E$ has no horizontal-vertical cross entries. Inside sublayers $\mathcal E$ is independent of height. Hence the sum of squared $H^1$ norms of $E^*$ **inside** sublayers is bounded too.

Bad cubes lie within distance $l$ in height of a layer boundary. In each step there are boundedly many such boundaries. The one-dimensional bound on an interval of length $h$,
$$
        h\sup |U|^2\le 2\int |U|^2+2h^2\int|\partial_z U|^2,
$$
follows by the fundamental theorem and Cauchy–Schwarz. Integrating horizontally and summing in steps therefore gives $\|E^*\|_{\rm bad}\le C\sqrt{l/h}$. On good cubes $B$, with $p_B$ the cube average of $E^*$, we have
$$
    \sum_B\big(\|E^*-p_B\|_{L^2(B)}^2+l^3|p_B|^2\, l^2\big)\le C l^2.
$$
The first part is the elementary cube average bound by the squared gradient integral times $C l^2$, from successive one-dimensional averaging and Cauchy–Schwarz. Also $\|\mathcal E-A_*\|_{L^\infty(B)}\le C l$.

On each good cube let $\chi_B$ equal one except within distance $\lambda$ of its faces, and vanish on the boundary, using the minimum of one and distance divided by $\lambda$. Take the potentials from Section 3 for $p_B$ in local microscopic coordinates $y=(x-x_B)/\lambda$, with $x_B$ the lower corner. Set
$$
   \phi=\sum_B\lambda\chi_B\phi_{p_B}(y),\qquad
   W=\sum_B\lambda\chi_B\psi_{p_B}(y),\qquad
   E'=E^*+\nabla\phi,\qquad D'=\mathcal E E^*+\operatorname{curl}W,
$$
extending potentials by zero. These are legitimate twisted potentials since their traces vanish at cube faces. We have $\|W\|_2\le C\lambda$ and
$$
       \|e_h E'-D'\|_2\le C\big(l+\sqrt{l/h}+\sqrt{\lambda/l}\big).
                                                                         \tag{C8}
$$
Indeed the uncut cell identity cancels exactly the terms at $p_B,A_*$. Changing to $E^*,\mathcal E$ costs $C l$ in total by the preceding estimates. The boundary strips occupy at most $6\lambda/l$ of the good cubes in whole microscopic cells. The squared integrals of the unit-cell potentials and their first derivatives over these strips after rescaling are at most $C(\lambda/l)l^3|p_B|^2$. This also bounds the contributions of cutoff derivatives since $\lambda|\nabla\chi_B|\le1$. The bad cubes cost $C\sqrt{l/h}$. This proves (C8).

The difference $E-E'$ is a gradient and both $e_h E$ and $D'$ are divergence free. Pairing with that difference gives $\|E-E'\|_2\le\|D'-e_h E'\|_2$ by $e_h\ge1$. Thus the right side of (C8) also bounds $\|e_h E-D'\|_2$ up to a constant. The field
$$
                         (H-i\omega W,E^*)
$$
has norm bounded below and Maxwell residual for $\mathcal E$ bounded by $C(l+\sqrt{l/h}+\sqrt{\lambda/l}+\lambda)=O(h^{23/2})$. In fact in the magnetic curl equation the term $i\omega\operatorname{curl} W$ cancels, and in the electric curl equation the error is $\omega^2 W$. The norm lower bound follows from that on $H$. By uniform ellipticity these estimates also hold for the weighted operator residual. They contradict the spectral distance at least $h^{10}/2$ in (C3). This proves the claimed comparison with a scalar dielectric.

## 5. Scaling, rounding and powers

Divide the material by $c_-=2-13\rho$. It now lies in $[1,1+D_0/4]$ with slack at the upper bound. Rescale the cube to unit side and restore the factor $1/(2\pi)$ of (1). Frequencies multiply by
$$
               f_0= L\sqrt{c_-}/(2\pi).
$$
On every microscopic cell, including subdivisions of the constant bad cubes, use $\lceil h^{-12}\rceil$ equal subdivisions per axis and replace the normalized material by its center value rounded **down** to a multiple of $\rho^{241}$. Here $D_0$ is a dyadic power of two, so one is a grid value. The coefficient error in supremum norm is $O(h^{12})$ by the uniform first derivative bound in unit microscopic coordinates. No rounding across an interface is needed. Relative form comparison in (2) now gives a scalar voxel gap containing
$$
                   f_0[1-h^{10}/4,1+h^{10}/4].
$$
Indeed the ordered squared frequencies are changed by a relative factor $1+O(h^{12})$ uniformly in phase and rank. The number of subdivisions per axis is at most $C L h^{-60}=O(\rho^{-1297})$, below the asserted bound for small $\rho$. The permissible $ρ$ is not determined by these power counts alone, as the constants from Part I could be very large.

By (B1)–(B2), for sufficiently small $\rho$,
$$
     .12\rho^{-R}< f_0<.5\rho^{-R},\qquad
     f_0 h^{10}/4> 16 d .
$$
For example $2\sqrt2/(2\pi)<.5$ and $.12/(2^{10}\cdot4)>16/2^{24}$. Thus some integer multiple $f_c$ of $d$ in the range of Section 1 has a gap of radius at least $10d$. We retain only the smaller clearance needed by (3).

## 6. Effective selection without an onset constant

In the statement and algorithm, dyadic allowances are powers of two, as in [the packing proof](packing.md). For any positive input allowance one may always round down to the largest such power at most its minimum with one. At each $\rho$ the lists of candidate integers $m\le\rho^{-1298}$, patterns with values multiples of $\rho^{241}$ in the prescribed range on the uniform $m^3$ grid, and permitted centers $f_c$ multiples of $d$ are finite. Iterate in lexicographic order, using the following halting test for each candidate. It is important for the asserted powers to be able to **finish a failed attempt**. Dovetailing all smaller contrasts with no priority guarantee would not suffice.

1. Seek a certificate of exclusion of the closed interval $[f_c-5d,f_c+5d]$ over the whole Bloch cube, using the expanding finite phase net and the strict Fourier tests of [Section 6, (26)](packing.md). Here one uses constant voxel integrals for $e,e^{-1}$, i.e. products of the one-axis sinc integrals and a center phase. Compare counts at the two thresholds as in that proof, using two zero polarizations. At success accept.
2. Concurrently seek a **witness frequency** in $(f_c-9d,f_c+9d)$ at any rational phase. Use the same two forms at a single phase. Certify for some ordered rank a strict lower bound greater than the left endpoint and a strict upper bound less than the right endpoint. At success skip the candidate. For definiteness increase grid denominators, Fourier cutoff and precision limits in integer stages from two, testing all parameters bounded by the stage, breaking simultaneous success in favor of acceptance.

For a fixed phase the finite upper and lower bounds converge for every fixed rank by the proof of (26). If the closed smaller interval meets a band, its frequency continuity from Section 1 of the packing proof gives a witness at a rational phase in the larger open interval. Otherwise compactness of the phase cube, continuity and the elementary uniform bound on the number of relevant ranks give strict separation and the first test succeeds. Thus every candidate test halts. At a good candidate with radius $10d$ the second test cannot succeed. When an entire list has failed, halve $\rho$ and start a new list. Sections 2–5 guarantee success with no halving for all sufficiently small $D_0$, hence termination for every positive allowance. This completes the proof of the power theorem.
