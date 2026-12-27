# 7B. Oblique Maxwell waves and both transmission channels

**Proved.** Sections 7B–7C extend the fixed-contrast stack result to arbitrary crossing angles and all input polarizations. The extension includes coupling of the two propagating polarizations in 3D. It uses the same structure gap and the same one bit of disorder per layer as Section 5. In 2D the fixed-small-contrast existence result for TE at all angles was established by Titov [equation (1)](https://github.com/DTitovAI/physics-commons-research/blob/d1ca6ff0335ab8d21f741bb3a25c419cb82e315c/pc-1333-stealthy-disk-stack/proof.md). Our proof gives quantitative scale bounds, including at large positive contrast.

## B1. Statement

In (5.1)–(5.2) fix **any** $0<\lambda<\infty$. Let $ks$ be the incident transverse momentum with $s\in\mathbb R^{d-1}$, $|s|<1$, $\tau=\sqrt{1-|s|^2}$. Let $t_N$ be the $d-1$ dimensional transmission matrix in power-normalized lead channels. At all sufficiently small positive $k$,
$$
 \boxed{\displaystyle
     \|\mathbb E t_N\|^2\le\mathbb E\|t_N\|^2
             \le C\tau^{-q} e^{-c k^2 N},\qquad 0<q<1.}         \tag{7B.1}
$$
Constants and the small-frequency threshold are independent of the angle. At each fixed crossing parameter the almost sure amplitude exponents for **every transmission singular value** exist and lie in $[c_1 k^2,C_1 k^2]$. The largest transmitted power is $\|t_N\|^2$. The rate for its expectation has matching order also in the other direction by Jensen's inequality. At negative $-1<\lambda<0$ the statements hold on any set where the effective coefficients in (7B.6) stay uniformly positive. In particular this includes an angular neighborhood of normal incidence. In the two-dimensional scalar polarization use (6.5) and (7.1), with its own scale $k^6$ in the exponent.

Thus one may also randomize the entire frame uniformly under rotations and consider a fixed laboratory incident plane wave, with faces following the planes of each drawn frame. Choose the incident side accordingly. This gives a statistically isotropic law. Equation (7B.1) still bounds mean power, with the angular prefactor integrated to a constant since $\tau^{-q}$ is integrable under uniform orientation for $q<1$. Unitary choices of incident and outgoing polarization frames do not affect this bound. Cauchy–Schwarz then controls coherent amplitude. The random frame mixture has a translation-invariant frame variable. The ergodic result is for fixed frame. No attenuation claim for transport parallel to the layers is made.

## B2. Real transfers and the flux form

Write $m_0=d-1$ and denote the last coordinate by $y$. In the transverse series use frequencies $G+ks$ with $G\in2\pi\mathbb Z^{m_0}$. Remove the common phase and write $\pi$ for transverse mean. Set
$$
 U=\pi F_t,\qquad V=(U'-ik s\pi F_y)/k,\qquad Z=(U,V)^T .
$$
The subscript $t$ means tangential. Use the operator $K_k$ of (5.5) with $G$ replaced by $G+ks$ for $G\ne0$, and mean multiplier minus the projection onto the $y$ component. Then
$$
 \begin{split}
 F&=(U,i s^T V)^T+\lambda K_k I F ,\\
 U'&=k[(\mathbf1-ss^T)V-i\lambda s\,\pi(IF_y)],\\
 V'&=-k[(\tau^2\mathbf1+ss^T) U+\lambda\pi(IF_t)] .
 \end{split}                                                     \tag{7B.2}
$$
Indeed the normal mean Maxwell equation gives $\pi((1+\lambda I)F_y)=i s^T V$. In the tangential mean equation the curl-curl terms are $-kV'+k^2(|s|^2\mathbf1-ss^T)U$. This also verifies the normalizations. The closed-order resolvent is obtained as in (5.5). In particular all the estimates of Section 5.3 hold uniformly through $|s|=1$ since the nonzero transverse orders stay uniformly separated from their thresholds for small $k$. At $k=0$ the weighted inverse is the same as before. The primitive then solves the finite-dimensional anchored problem by contraction. Thus the transfers $M_j$ in $Z$ are real analytic in $k$ at zero with uniform exponential locality of Taylor coefficients and normalized remainders. They are real for real data because the transverse Fourier coefficients of $I$ are real, and the subspace with $F_{t,G}$ real and $F_{y,G}$ purely imaginary is preserved in (7B.2).

Use the skew matrix $J=\left(\begin{smallmatrix}0&\mathbf1\\-\mathbf1&0\end{smallmatrix}\right)$ in these coordinates. For physical solutions 1 and 2 the conserved form, evaluated at a cut in a host gap, equals
$$
   \sum_G \big(U_{1,G}^* V_{2,G}-V_{1,G}^* U_{2,G}\big),\qquad
   U_G=F_{t,G},\qquad
   V_G=(\partial_y F_{t,G}-i(G+ks) F_{y,G})/k .                 \tag{7B.3}
$$
For the mean this coincides with $U_1^*V_2-V_1^* U_2$. To check conservation, integrate the weak curl-curl equations against one another with a real cutoff of $y$ and subtract the adjoint identity. The derivative of the cutoff multiplies the difference of the tangential field paired with $\partial_y F_t-\nabla_t F_y$ and its adjoint, giving (7B.3) by Fourier orthogonality after division by $k$. Approximation to steps at host cuts is permitted by smoothness there. This is the polarized flux identity of Section 5.4.

At a cut $j$, the form (7B.3) equals $Z_1^* J_j Z_2$ with
$$
              J_j=J+O(k),\qquad J_j^T=-J_j,\qquad
                       M_j^T J_{j+1} M_j=J_j .
$$
In fact $U_G$ for $G\ne0$ is exponentially small in $|G|$ at a cut for unit data, whereas $V_G$ has the additional factor $k$. The $k^{-1}$ in (7B.3) leaves this factor because the gradient part of (5.5) cancels in $\partial_y F_t-\nabla_t F_y$. These estimates follow from the fixed positive distance from the cut to $IF$, (5.5), and the weighted $L^2$ bound, absorbing any fixed powers of $|G|$ into the exponential. The same estimates hold on the small complex $k$ disk. For the analytic extension of the skew form use transpose on the real-coordinate matrices for $U_G,V_G$, which are real for real $k$. This gives uniform exponential locality also of $(J_j-J)/k$ by the two-weight comparison of Section 5.3. At the **outer cuts of a slab with vacuum tails** $J_j=J$ exactly. The closed-order flux tends to zero in the corresponding lead and the mean flux is constant there.

Put
$$
      D_j=(J^{-1}J_j)^{1/2},\qquad
                   A_j=D_{j+1} M_j D_j^{-1}.                  \tag{7B.4}
$$
Take the matrix series at identity. Since $(J^{-1}J_j)^T J=J(J^{-1}J_j)$, this gives $D_j^T J D_j=J_j$. Thus $A_j$ are exactly real symplectic. The product across the vacuum-ended slab is unchanged. They are identity plus $O(k)$ with the same locality of the normalized deviations. Section 5.4's ratio proof applies without change in size four: for two continuations of a common word the products differ by uniformly bounded left and right factors with uniformly bounded inverses. It compares each singular value via the variational characterization, or by minimizing the norm of a restriction to a subspace of fixed codimension.

## B3. Static signs for the two polarizations

At $k=0$ let $F_e=(1-\lambda K_0 I)^{-1}e$ for a constant physical vector $e$. Define $C_{t,j}$ by (6.2), and define $C_{n,j}$ by the analogous formula with $e_y$ in place of $e_1$. The matrix $\lambda\int_{\rm cell} I F_e$ as a function of $e$ has diagonal $C_{t,j}\mathbf1$ in the tangential space and $C_{n,j}$ in the normal component. Indeed the static geometry for each sequence is invariant under every transverse reflection and permutation. Both quantities are bounded and exponentially local.

For a periodic sequence define $B$ as the minimum of (6.4) with $e_y$ in place of $e_1$, i.e. for prescribed unit average **field** in the normal direction. Then
$$
                   \operatorname{avg}_j C_{n,j}=1-B^{-1}.
                                                               \tag{7B.5}
$$
Indeed in the static inverse the normal displacement $\pi((1+\lambda I)F_{e_y,y})$ equals one by its mean multiplier, where $F_{e_y,y}$ denotes the last component of $F_{e_y}$. In all nonconstant modes this field is curl-free with divergence-free displacement, and its average tangential part is zero. The minimizer for the prescribed unit mean therefore gives this solution upon division by $B$, since its average normal displacement equals its energy $B$ by orthogonality to gradients. Uniqueness also follows directly from the weighted inverse or strict positivity of the energy. Subtracting the mean normal field from the mean displacement proves (7B.5). For $\lambda>0$ both $B$ and the tangential minimum in (6.4) are at least $1+f\lambda/(1+\lambda)$. Subtract one, use the zero integral of a gradient, and minimize $|\nabla\phi|^2+\lambda I|e+\nabla\phi|^2$ pointwise. Consequently $\mathbb E C_{n,0}$ and $\mathbb E C_{t,0}$ are bounded below by positive constants, by periodic approximation.

The alternating word has a **strictly smaller** $B$ than the aligned word. For the aligned minimizer the normal-field potential correction with mean zero is odd across the horizontal faces, by reflection and uniqueness. It vanishes at both faces. Consequently one may glue the aligned correction and its transverse translate as a trial function in the alternating medium. Equality of energies would give a minimizer, forcing equality of the normal derivatives at the glue plane. The two corrections would then agree with equal normal derivatives near that plane by harmonic continuation. The disjoint-ball argument of Section 6.2 extends the correction harmonically to the whole torus, leading to the same impossible flux condition for the uniform field $e_y$. This proves strict inequality, also for negative admissible contrast. By (7B.5) the alternating word has strictly smaller average $C_n$. Section 6.2 gave strictly larger average $C_t$. In particular **every** combination $u C_{t,j}-v C_{n,j}$ with $u>0$, $v\ge0$ has strictly positive covariance sum at zero by the variance argument of that section.

Resolve the tangential space along $s$ and perpendicular to it, with any choice at $s=0$. In dimension two keep only the parallel channel. By (7B.2) the order $k$ term of the raw transfer on each channel has matrix $\left(\begin{smallmatrix}0&a_{i,j}\\-b_{i,j}&0\end{smallmatrix}\right)$ in $U_i,V_i$, where
$$
 \begin{array}{c|cc}
 i & a_{i,j} & b_{i,j}\\ \hline
 \parallel &\tau^2+|s|^2 C_{n,j}&1+C_{t,j}\\
 \perp     &1&\tau^2+C_{t,j}
 \end{array}
 \quad
 \bar a_i=\mathbb E a_{i,0},\quad \bar b_i=\mathbb E b_{i,0},
       \qquad m_i=\sqrt{\bar a_i\bar b_i}.
                                                               \tag{7B.6}
$$
Assume $\bar a_i,\bar b_i$ bounded below by a fixed positive constant. For positive contrast this holds including grazing, by the preceding bounds. All these coefficients are uniformly bounded above. Multiply $U_i$ by $\sqrt{m_i/\bar a_i}$ and $V_i$ by $\sqrt{\bar a_i/m_i}$ in a constant symplectic change, writing the new paired variables as $x_i,y_i$ and $z_i=x_i-i y_i$. The mean generator is then rotation with speed $m_i$ in each complex channel. The centered generator on that channel is
$$
       z_i\longmapsto i d_{i,j} z_i+i b'_{i,j}\bar z_i ,
 \qquad
 b'_{i,j}=\frac12\left(\sqrt{\frac{\bar a_i}{\bar b_i}}(b_{i,j}-\bar b_i)
                     -\sqrt{\frac{\bar b_i}{\bar a_i}}(a_{i,j}-\bar a_i)\right).
                                                               \tag{7B.7}
$$
For $d_{i,j}$ use a plus instead of the minus. The first-order changes due to (7B.4) are additional differences of consecutive bounded local matrices, treated in Section 7C. The covariance sums $S_i=\mathcal S_{b'_i}(0)$ are bounded above and bounded **strictly away from zero uniformly**, by the static comparison and continuity on the compact set of allowed angles including the limiting grazing parameters when applicable. No assumption that the two channels fluctuate independently is warranted. At normal incidence they fluctuate identically.

## B4. Transmission and singular values

In an empty lead use the same channel change as above with $\bar a_\parallel=\tau^2,\bar b_\parallel=1$, $\bar a_\perp=1,\bar b_\perp=\tau^2$, and both speeds $\tau$. This scaling and its inverse have norm at most $\tau^{-1/2}$. The two traveling subspaces in complexified real coordinates have $y=\pm i x$, with power proportional to $|x|^2$ by (7B.3). In the corresponding unitary traveling basis with columns $2^{-1/2}(\mathbf1,\pm i\mathbf1)^T$, a real symplectic transfer $P$ in lead coordinates has blocks
$$
               \begin{pmatrix}\alpha&\beta\\
                               \bar\beta&\bar\alpha\end{pmatrix}.
$$
It preserves the form with diagonal blocks $\mathbf1,-\mathbf1$. Thus $\alpha^*\alpha\ge\mathbf1$, and solving for the outgoing wave with no incidence from the right gives $t=(\alpha^*)^{-1}$ up to a common unit phase. This proves existence and uniqueness of the plane scattering solution: the weighted transfer includes all closed orders decaying in the leads, and the matching equations are invertible.

If $s_1(P)\ge\cdots\ge s_{m_0}(P)\ge1$ are its top half of singular values, the singular values of $t$ in increasing order are
$$
                       \frac{2}{s_i(P)+s_i(P)^{-1}}.           \tag{7B.8}
$$
Indeed $P^T P$ is positive symplectic. The orthogonal map $J$ takes eigenvectors to eigenvectors with reciprocal eigenvalue, and acts as a complex structure on the eigenspace at one. Choose orthonormal reciprocal pairs $v,-Jv$, using successive orthogonal complements also at one. They give an orthogonal symplectic basis. Applying $P$ and normalizing gives another such basis. Thus up to orthogonal symplectic left and right factors $P$ is diagonal with entries $s_i,s_i^{-1}$. Orthogonal symplectic factors commute with $J$ and act unitarily in each traveling subspace. For the diagonal one the block $\alpha$ has entries $(s_i+s_i^{-1})/2$, proving (7B.8).

Accordingly it suffices to estimate a negative moment of $s_{m_0}$ for the symplectic product in an infinite occupied sequence. The only additional nonuniform factor in returning to leads is at most $\tau^{-1}$ in the inverse singular value. The estimate for $m_0=2$ requires control of the **second** singular value, since growth of just the largest leaves another transmission channel.

**Numerical.** [oblique.py](../scripts/oblique.py) checks flux at interior and lead sections in the full transverse Fourier-Galerkin system in [eight oblique cases](../data/oblique.txt). [check_channels.py](../scripts/check_channels.py) tests (7B.4), (7B.8), and the product algebra in Section 7C.
