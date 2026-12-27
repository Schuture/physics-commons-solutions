# 4R. A single exceptional contrast, down to zero frequency

**Proved.** Fix a layer width $0<b\le1/100$ and any target $\lambda_*>-1$ other than zero. There is a stationary ergodic exactly stealthy law of positions on the line with the following properties, **keeping this one law and the width fixed**.

* At $\lambda_*$ an interval $0<k<k_*$ has uniformly bounded transfers, a uniform lower bound on power and purely absolutely continuous spectrum.
* At **every other** fixed $\lambda>-1$ except zero, the layers localize on a whole interval $0<k<k_\lambda$, with
$$
   \boxed{\displaystyle
      \gamma(k^2;\lambda)=
           \frac{g^4(g-g_*)^2}{2}\,\mathcal S_T(0)\,p^{10}
                               +o(p^{10}),\quad
      p=k\sqrt{1+4b\lambda},\quad g=\frac{b\lambda}{1+4b\lambda}.}
                                                               \tag{4R.1}
$$
  Here $g_*$ is $g$ at $\lambda_*$, and $T_j$ is the explicitly specified third-order single-cell coefficient in R2, with $\mathcal S_T(0)>0$ independent of the measurement contrast. The pointwise rate uses infinite length first. The localization and mean transmission bounds of Q2 hold there with scale $\varepsilon=p^5$, with constants allowed to depend on the fixed contrast. The size of the frequency interval can also depend on the contrast.
* At weak contrast the actual first nonzero order is four at **each** sufficiently small fixed $k>0$ on this law. Thus an exact interval at the designed nonzero contrast need not come from order-by-order cancellation in the expansion at zero contrast.

The construction has four layers per cell. It retains a lattice reference. Here transparency refers to transfer and power, with the same distinction about phase as in 4H. At $\lambda=0$ the host itself is transparent.

## R1. Geometry and the controlled transfer

Use independent inputs $A_j$ uniform on $[-h,h]$, with sufficiently small fixed $h>0$. The four centers relative to $j+1/2+c_j$ are
$$
              -y_j,\ -x_j,\ x_j,\ y_j,\qquad
        x_j=x_0+A_j,\quad y_j=y_0+B_j,\quad
                      x_0=1/20,\quad y_0=1/4 .                \tag{4R.2}
$$
In this display $x_0,y_0$ on the right denote reference constants, also written $x_{\rm ref},y_{\rm ref}$ below, rather than values at cell index zero. Use the small-gap equation of I1 for the common centers $c$, at a sufficiently small fixed $K>0$. In particular the four offsets have mean zero before adding $c$. The common correction is zero for all constant sequences. For small $K$ and small inputs and controls all centers stay away from the cuts by a fixed margin and the layers stay separated. The exact gap is $|q|<K$ in the sense of F1, for every choice of these controls. Translate by an independent uniform origin modulo one. The groups are recognized by their longer exterior gaps, and $A_j$ from the distances within the group. This gives genuine independent continuous parameters at positive density, and once the shift-equivariant rule below is used, stationarity, ergodicity and aperiodicity as in Section 1.

Use the first change (2.4)–(2.6) for $m=4$, $W=-g p^2$, with the four-position moment formula as in J3 at fixed $K$. Write $M_j(g,p)$ for the transfer after that change in traveling coordinates. In particular
$$
 \begin{split}
 M_j(g,p)&=D(2p)\left(1+g^2 p^3 L_j(p)
                         +g^3 p^5 H_j(p)+O(g^4 p^7)\right),\\
 L_j(0)&=i d_j N,\qquad
       N=\begin{pmatrix}1&1\\-1&-1\end{pmatrix},\qquad
       d_j=\tfrac12\int_0^1 F_j^2 ,
 \end{split}                                                   \tag{4R.3}
$$
where the primitive subtracts $4\,dx$ as in (4J.4). $D(t)$ is the matrix in G1. All expansions below apply also in the rapid derivative bounds (4Q.1), with any fixed number of derivatives in the inputs, at fixed construction parameters. The verification of (4R.3) through its higher coefficient is given in R2.

For the target $g_*$ at zero inputs and controls, diagonalize the constant transfer by $S(p)=1+O(p^2)$ to $D(t)$ with $t=2p+O(p^3)$ smooth, odd and invertible near zero, exactly as in H2. This uses $P/\sin p=J+O(p^2)$ there in the real basis, without any need for mirror symmetry after gauging. Use the single-cell family $S^{-1}M_j(g_*,p)S$ of (4G.3), with factor $\rho=i t^3$. The derivative symbol at zero frequency is
$$
                  (g_*^2/8)\,\partial_y d_{\rm ref}\ne0.
$$
In fact (4J.4) at constant inputs gives
$$
        \partial_x(2d_{\rm ref})=4(4x_{\rm ref}-1/2)=-6/5,\qquad
        \partial_y(2d_{\rm ref})=4(4y_{\rm ref}-3/2)=-2 .      \tag{4R.4}
$$
The center correction has zero derivative effect on $d$ there by symmetry. Thus the symbol is nonzero on a symmetric interval about zero. Apply G1–G4 and M1 on a sufficiently small such interval to specify $B(A)$ and a diagonalizing gauge $Q_j$ with normalized off-diagonal $Q_{j,12}/\rho$ smooth and bounded. The smoothness, symmetry and sequence hypotheses follow from the moment formula as in J3, here at fixed $K$, with the raw rapid derivatives as in Q2. The combined change $S Q_j$ is normalized by a further right diagonal rotation to have positive diagonal entries. It has the form
$$
                \exp(g_*^2 X_j(p)),\qquad
                     X_j=\begin{pmatrix}0&z_j\\\bar z_j&0\end{pmatrix}.
$$
Indeed the log near identity of a transfer with positive diagonal entries has this off-diagonal form, directly by the exponential formula in G4 or using the smooth inverse factor $\operatorname{arsinh}|\beta|/|\beta|$ on its upper entry $\beta$. Right rotations preserve the diagonalization. The rule gives bounded products and H4 at the target. It is now frozen for the rest of the argument.

The estimates on $S,Q$ and conjugation at $-p$ imply that for a **constant real** $q$ and real stationary $v_j$,
$$
                 z_j=p^2 q+i p^3 v_j+O(p^4).                  \tag{4R.5}
$$
Indeed $Q_j$ in the normalization of M1 has upper entry $O(p^3)$ and diagonal $1+O(p^6)$. The $p^2$ coefficient comes from the constant $S$ alone. All fixed-order smooth estimates used here for the limiting gauges follow from M1 and Q2. In particular $v_j$ is rapidly local including its label derivatives.

## R2. The reflected term at another contrast

For (4R.3), apply the $W$ expansion at fixed $p$ after $e^{W U_j}$ in (2.6), with the mean subtraction appropriate to four layers. The first coefficient is zero. Define $L_j$ as $p$ times the second coefficient inside $D(-2p)M_j$, and $H_j$ as **minus** $p$ times the third coefficient there, before substituting $W=-g p^2$. This fixes the random variables unambiguously using just cell formulas and the smooth multiplier (2.5). The raw coefficients times $p$ at orders two and above are smooth by (2.2), uniformly in an analytic series in $W$ by (15.1) or by differentiating the physical cell matrices before scaling. This proves (4R.3) with its smooth remainder for bounded $g$. Here $-b/(1-4b)<g<1/4$.

We have
$$
       H_j(0)=i T_j N,\qquad
       (L_j(p))_{11}=i(d_j+p^2 e_j+O(p^4))                   \tag{4R.6}
$$
with real $T_j,e_j$, defining the coefficient $T$ in (4R.1). To verify these identities, before gauging, at the limit $p=0$ each coefficient times $p$ of order at least two can only come from the lower left physical entry by the derivative scaling. Its traveling matrix is a real multiple of $N/(2i)$. For the second order this gives $i d_jN$ by (15.2), unchanged by the gauging since the first coefficient and $U$ are bounded. At the third order there are also products of this second-order limit with one $U$ at either end. At $p=0$ each $U$ has real off-diagonal entries of equal value and zero diagonal by (2.5) and the symmetry at negative $p$. Multiplication on either side therefore preserves the span of $N$. This proves the first identity. The diagonal at order two is purely imaginary by the transfer identity and vanishing of the linear coefficient. After extraction of the odd power $p^3$ in (4R.3) its imaginary part is even by the same symmetry. This proves (4R.6).

For any fixed measurement $g$ now conjugate $M_j(g,p)$ by $\exp(g^2 X_j(p))$ including the shifted endpoint, with **the same** $X$ as (4R.5). Put $X^-=D(-2p)X_{j+1}D(2p)$, $\Delta=X_j-X^-$. Then $\Delta=O(p^3)$. On removing the initial $D(2p)$ the resulting transfer through order five is
$$
 \begin{split}
 1&+g^2(p^3 L_j+\Delta)+g^3p^5 H_j(0)\\
  &+g^4\left(p^3[L_j(0),X_j]-\tfrac12[X_j,\Delta]\right)
                                      +O(g^2 p^6).
 \end{split}                                                   \tag{4R.7}
$$
Expand the exponentials on the two sides. The pure quadratic gauge terms are $(\Delta^2+[X_j,X^-])/2$ before multiplying by $g^4$. The mixed products have the commutator shown up to $O(p^6)$ since $X^- - X_j=O(p^3)$. These estimates are uniform for bounded $g$.

At $g=g_*$ the reflected entry is **identically zero**. Its coefficient at degree three implies
$$
        d_j+2q+v_j-v_{j+1}=0,\qquad
            q=-d_{\rm ref}/2,\qquad
               d_j-d_{\rm ref}=v_{j+1}-v_j .                 \tag{4R.8}
$$
Here $d_{\rm ref}$ denotes $d$ at the zero input. For the second identity use that all controls and data are constant there and $B=0$. In particular the order-three part of $\Delta$ is $-p^3$ times the off-diagonal part of $L_j(0)$. Thus the commutator line of (4R.7) divided by $g^4 p^5$ has leading diagonal entry $i q d_j$ and upper entry $2i q d_j$. For example the commutator of the off-diagonal part of $L_j(0)$ with the matrix of off-diagonal entries $q$ has diagonal $(2i q d_j,-2i q d_j)$, and the second commutator removes half of it.

Subtract the zero target upper entry after division by $g_*^2$ from the general upper entry divided by $g^2$ in (4R.7). This cancels the entire term from $p^3 L_j+\Delta$. In the diagonal term use an additional change $\operatorname{diag}(\exp(i g^2 p^3 v_j),\exp(-i g^2 p^3 v_j))$ to remove the difference in (4R.8). We obtain (4Q.2), explicitly
$$
 \begin{split}
   \theta&=p+g^2p^3d_{\rm ref},\qquad \varepsilon=p^5,\\
   g_j&=g^2(e_j+g T_j+g^2 q d_j),\\
   b_j&=i g^2(g-g_*)\big(T_j+2q(g+g_*)d_j\big).
 \end{split}                                                   \tag{4R.9}
$$
The error in the matrix is $O(g^2p^6)$. The use of $g_j$ here for the diagonal fluctuation follows (4Q.2), distinct from the contrast parameter $g$. All operations took place at real energy, and preserve the transfer identity. By (4R.8) the centered $d$ has spectral density zero at frequency zero, since the difference of a bounded stationary process gives a bounded telescoping sum. All the spectra here have continuous densities by rapid locality. Taking mean squared sums and using Cauchy–Schwarz for cross terms gives
$$
                 \mathcal S_{b}(0)=g^4(g-g_*)^2 \mathcal S_T(0).
                                                               \tag{4R.10}
$$
The two remaining checks are positivity of this last random spectrum and the sign of the angular derivative for the real-energy limit.

## R3. A periodic calculation of the two derivatives

Use constant inputs $A_j=A$ with controls given by the same rule. Then $B$ is constant, $c=0$, and (4R.8) keeps $d$ constant at $d_{\rm ref}$. Hence the tangent at zero in $(x,y)$ is $(1,-3/5)$ by (4R.4). Write a dot for the derivative in this direction at the reference, or the derivative in all $A_j$ simultaneously at a general environment. We claim that at the constant reference
$$
                    \dot e=4/125,\qquad \dot T=-12/125 .       \tag{4R.11}
$$

Here is an independent way to compute them from the periodic Bloch eigenvalue. On the unit circle use the bounded real potential $V=\nu_b-4$ in density notation, of zero mean, and let $P=(-\partial_x^2)^{-1} V$ with zero mean. Define
$$
          D=\int V P,\qquad R=\int P^2,\qquad S=\int V P^2,
                       \qquad D=2d .
$$
Indeed $P'=-F$ since $\int F=0$ for the constant geometry by symmetry. In this calculation $S$ is a scalar. The periodic eigenvalue near zero of $(-i\partial_x+\vartheta)^2+W V$ is
$$
  \vartheta^2-W^2\{D+4\vartheta^2 R+O(\vartheta^4)\}
                  +W^3\{S+O(\vartheta)\}+O(W^4).             \tag{4R.12}
$$
For verification normalize the mean of the eigenfunction to one, write it as $1+f$ with $f$ of mean zero, and let $\delta$ be the eigenvalue minus $\vartheta^2$. With $\Pi$ the mean-zero projection and $G_\vartheta$ the mean-zero multiplier $1/(\xi^2+2\vartheta\xi)$ at $\xi\in 2\pi\mathbb Z\setminus\{0\}$,
$$
       f=G_\vartheta(\delta f-W\Pi V(1+f)),\qquad
                    \delta=W\int V f .
$$
Here $\Pi V(1+f)$ means projection of the product. These equations are a contraction on a small $L^2$ ball at small $W,\vartheta$ after substitution of $\delta$, using bounded $V$ and the spectral gap of the nonconstant Fourier modes. In particular they give $f=-W G_\vartheta V+W^2G_\vartheta\Pi (V G_\vartheta V)+O(W^3)$. Pair opposite frequencies in $\int V G_\vartheta V$, expanding the rational denominators, to obtain (4R.12). At zero angle the cubic term follows by self-adjointness. Only fixed positions are needed in this expansion.

Set $W=-g p^2$ and the eigenvalue equal to $p^2$. Multiplication of the periodic eigenfunction by $e^{i\vartheta x}$ gives the Bloch solution of the centered physical problem. Solving through degree five for the positive angle near $p$ gives
$$
  \vartheta=p+g^2p^3 D/2+
             p^5\left(2g^2 R+g^3 S/2-g^4D^2/8\right)+O(p^6).
                                                               \tag{4R.13}
$$
The local root exists for small positive $p$ by dividing the equation by $p^2$ and solving near $\vartheta/p=1$ (the contraction is analytic there by its convergent iteration). On the other hand (4R.9) in the same constant environment gives angle $\theta+p^5 g_j+O(p^6)$. The reflected entry is $O(p^5)$ and changes the angle relative to the phase of the diagonal by at most $O(p^{10}/p)$, by determinant one and the trace argument in Q3. Since $q=-D/4$ at these constant inputs, the two expressions agree in the $g^4$ term. Comparing the other coefficients as $g$ varies gives $e=2R$, $T=S/2$ on the entire constant-input curve. Thus no differentiation of a discontinuous multiplication operator is required.

We give the finite calculation of the geometric derivatives. Use $\ell_i=1/2+(-y,-x,x,y)_i$ for $i=0,\ldots,3$ in the indicated order. On $[0,1]$ let
$$
  G(t)=(t^2-t+1/6)/2,\qquad
  J(t)=-(t^4-2t^3+t^2-1/30)/24
$$
extended periodically. These are the kernels for the two mean-zero inverses $(-\partial_x^2)^{-1},(-\partial_x^2)^{-2}$, by differentiation including the jump of $G'$ and zero means. Use subscript $0$ here for zero width. With $H_i=\sum_j G(\ell_i-\ell_j)$ set
$$
           D_0=\sum_i H_i,\qquad
           R_0=\sum_{i,j}J(\ell_i-\ell_j),\qquad
           S_0=\sum_i H_i^2-4R_0 .
$$
These are the static expressions at zero width by convolution. For example on $0<x<y<1/2$,
$$
 \begin{split}
 R_0&=4J(0)+2\big(2J(y-x)+2J(y+x)+J(2x)+J(2y)\big),\\
 H_{\rm outer}&=G(0)+G(y-x)+G(y+x)+G(2y),\\
 H_{\rm inner}&=G(0)+G(y-x)+G(y+x)+G(2x).
 \end{split}
$$
There are two of each $H$. At the reference substitution gives
$$
   D_0=19/75,\quad R_0=17/3600,\quad S_0=4/1125,\qquad
    \dot D_0=0,\quad \dot R_0=2/125,\quad \dot S_0=-24/125 .
$$

These last three derivatives are unchanged by the finite width. In fact $D-D_0$ is constant in the positions by (4J.4). In $R$ average $J$ over independent displacements of both arguments uniform on $[-b/2,b/2]$. Self terms are constant. On distinct pairs this changes $J$ by $-b^2 G/12$ plus a constant, by $J''=-G$ and the quartic formula away from coincidence. Thus $\dot R=\dot R_0$. For $P$ inside the layer at $\ell_i+s$ one has
$$
       P(\ell_i+s)=H_i+d'_i s+4b^2/24-b/8+(4-1/b)s^2/2,\qquad
                     d'_i=4\ell_i-i-1/2 .
$$
Use the linear and quadratic terms of $G$ on the other separated layers. On its own layer average $|s-s'|$ to $s^2/b+b/4$. Summing the linear coefficients on the other layers gives the stated $d'_i$. When averaging the square and summing over $i$, the terms beyond $\sum H_i^2$ consist only of constants and multiples of $\sum H_i$ and $\sum (d'_i)^2$. Both sums have derivative zero by the $D_0$ identity and (4J.4). Thus $\dot S=\dot S_0$ and (4R.11) follows.

## R4. Spectral averaging, and weak contrast for this fixed law

At the reference the derivative of $g_j/g^2$ in (4R.9) under the all-label shift is
$$
                      (4-12g)/125\ \ge\ 1/125
                       \qquad(-b/(1-4b)<g<1/4).
$$
Reverse the shift for the sign in Q2. The derivative of $b_j/g^2$ is common at this input. By (4Q.1) the derivative sums for all three fields $d,e,T$ vary uniformly little throughout the input cube for $h$ small enough, also on a small symmetric enlargement. Thus the margin and the reflected error condition of Q2 hold for **one** sufficiently small $h$ independent of the measurement contrast, factoring out $g^2$ from both. To check positivity in (4R.10), the derivative of $T$ at the reference has summable coefficients whose sum is $-12/125$ by (4R.11). Throughout the cube they differ from these by a kernel of mass $O(h)$ by (4Q.1). Projecting onto the independent inputs exactly as in Section 2.4 gives, for small enough fixed $h$,
$$
                    \mathcal S_T(0)\ \ge\ (6/125)^2 h^2/3>0 .
                                                               \tag{4R.14}
$$
The same bound holds for the symmetric enlargements. In particular the spectral lower bound persists for small $p$ by uniform rapid covariance decay, at each fixed $g\ne0,g_*$.

All other hypotheses of Q2 hold with $\varepsilon=p^5$. The gauge derivatives are $O(p^2)$ including the rapid majorants, from $W=-g p^2$ in the initial change and (4R.5), (4R.8) thereafter. The scaled raw position derivatives are $O(p)$ by (2.2). These estimates include the position derivatives through (4Q.1). The scaled cells and partial cells are bounded with bounded inverses since the uncentered physical equation has coefficient $O(p^2)$ at fixed contrast, and $k/p$ is a fixed positive number. The constant environment has a strict passband by (4R.13). The nonresonance bound follows from $\theta\sim p$, and energy changes of size $O(p^{10})$ preserve the estimates with slack. Hence (4Q.3) and (4R.10) prove (4R.1), including the indicated localization and mean bounds.

For the last assertion of this section take instead $\varepsilon=g^2 p^5$, dividing the two fluctuation coefficients of (4R.9) by $g^2$. For $g$ near zero the positivity and derivative estimates just proved are then uniform by $g_*\ne0$. Use (4R.7)–(4R.9) with the **exact** transformed step after the diagonal change. Its entries after removing the rotation and subtracting identity, divided by $\varepsilon$, extend smoothly to $g=0$ for each small fixed $p>0$, with rapid bounds. Their difference from the coefficients of (4R.9) divided by $g^2$ is $O(p)$ uniformly for small $p$ by (4R.7), including the derivative bounds. Use for (4Q.2) the actual upper entry and the imaginary part of the upper diagonal entry of this normalized difference. Its real diagonal part is $O(\varepsilon)$ by determinant one, with the same derivative estimate. Thus the strict margins, and a positive spectral lower bound at $2\theta$, persist for all sufficiently small $p$. For the latter use the uniform summable covariance tails, controlling a fixed number of lags first. The gauge derivative cost is $O(|g|p^2)=o(\varepsilon^{1/3})$, the raw cost is $O(|g|p)$, and the energy and nonresonance bounds still apply. This proves (4Q.3) also as $g\to0$ at each fixed small $k>0$. By continuity of the exact normalized coefficients at $g=0$, $p\to k$ and $g/\lambda\to b$, the coefficient of $\lambda^4$ exists and is strictly positive. Its own low-$k$ asymptotic is
$$
                \tfrac12 b^4 g_*^2 \mathcal S_T(0)\, k^{10}
                            +o(k^{10})                       \tag{4R.15}
$$
by the same normalized comparison with (4R.9). This also explains why seeing a positive weak-contrast coefficient by itself cannot settle the question for a given finite contrast.

**Numerical.** [check_low_switch.py](../scripts/check_low_switch.py) tests (4R.6) with a nonsymmetric four-layer cell, the gauge expansion and telescoping on an auxiliary varying family, and the periodic derivatives by two independent computations, the Green polynomials and the monodromy at small frequency. See [output](../data/check_low_switch.txt). The tests cover both signs of the contrast parameter. The positive infinite-volume rate, including its power of frequency, is proved by the analytic estimates. No simulation of a length on the $k^{-10}$ scale is claimed.
