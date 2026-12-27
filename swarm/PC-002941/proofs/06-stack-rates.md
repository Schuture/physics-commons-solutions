# 6. Strictly positive rates in the stack

**Proved.** In (5.1) write $\gamma=-\lim_{N\to\infty} N^{-1}\log |t_N|$ almost surely for each fixed choice of parameters in the regimes below. The coherent amplitude also decays exponentially, by [Section 7](07-mean.md). We give the leading terms for the almost sure rate here. The statements do not identify the spectral type of the full-space operator.

## 6.1 A general small-rotation calculation

Apply (4.9)–(4.11) to the real normalized transfers (5.6). For clarity, if the mean of a real family in appropriate fixed coordinates is a small perturbation of a rotation it is made a scalar times a rotation by the explicit constant conjugation in Section 4.3. When $A=1+k mJ+O(k^2)$ in mean with $m>0$, the change is $1+O(k)$ and $\theta=km+O(k^2)$. The determinant of the mean differs from one by at most a constant times the square of the size of centered fluctuations. After conjugating, these fluctuations give the centered $b_j,h_j$ of (4.9) upon dividing by their scale $\epsilon$ and removing the rotation. In the limits below $\epsilon$ is $k$, $k^3$ or $\lambda^2$.

Here the matrices in the rotating basis are exponentially local, with the dependence bound $C\epsilon e^{-\delta l}$ for agreement to distance $l$ in the occupied sequence. This follows by subtracting the common deterministic Taylor terms before applying Section 5.3 to the remainder. The direction hypothesis for (4.10) follows even at real frequency. For a real ray initialized at a fixed time, changing labels to the right of time $j-\lceil3L/4\rceil$ changes the direction at $j-L$ by at most
$$
 C\epsilon\sum_{r\ge0} (1+C\epsilon)^{2r}e^{-\delta(L/4-2+r)} .
 \tag{6.1}
$$
Indeed the one-step angular change due to replacing a matrix is bounded by a constant times its norm change, since inverse norms are bounded. The angular derivative of a real unimodular matrix at a unit vector is its inverse squared stretch by the area formula, giving the displayed product bound. The travel-coordinate circle is the double-angle parametrization of real projective directions. Formula (6.1) is $O(\epsilon^5)$ with the length in Section 4.2. Thus (4.10) computes the norm exponent. Convergence of the centered entries with uniform exponential locality implies convergence of the series (2.11) by dominated convergence.

## 6.2 Maxwell field with in-plane electric polarization in 2D, or either polarization in 3D

Fix any $\lambda\in(-1,\infty)\setminus\{0\}$. Define the bounded local-in-mean static field and its polarization per cell by
$$
 F_*=(1-\lambda K_0 I)^{-1}e_1,\qquad
 C_j=\lambda\int_{\mathbb T^{d-1}\times[j,j+1]} I\, e_1\cdot F_*,
 \qquad m^2=1+\mathbb E C_0 .
 \tag{6.2}
$$
The inverse on the constant source uses the weighted construction at $k=0$ in Section 5 and produces the same field at every anchor. We will prove $m^2>0$ and $\mathcal S_C(0)>0$. Then the all-orders fixed-contrast result is
$$
 \boxed{\displaystyle \gamma=\frac{k^2}{8m^2}\mathcal S_C(0)+o(k^2)
                  \quad(k\downarrow0).}
 \tag{6.3}
$$
In fact (5.4) at zero frequency has $Z$ constant, $F=Z_1 F_*$, so
$$
 M_j=1+k\begin{pmatrix}0&1\\-1-C_j&0\end{pmatrix}+O(k^2).
$$
The first-order correction is traceless and unchanged by determinant normalization. Conjugate first by the basis $\operatorname{diag}(m^{-1/2},m^{1/2})$ then normalize the mean as above. With $\epsilon=k$ one gets $b_j=i(C_j-\mathbb E C_j)/(2m)+O(k)$ and the nonresonance bound in (4.9) holds. This gives (6.3).

### Strict positivity by static comparison

For any periodic bit word of length $n$, $F_*$ is periodic and is $e_1+\nabla\phi$ with $\phi$ periodic. Indeed (5.5) at zero is minus the longitudinal projection at each nonzero Fourier frequency. The transverse average of the last field component is zero by reflection in $x_1$ (this component is odd), so there is no constant longitudinal offset. The weighted inverse agrees with the periodic solution by uniqueness. Thus $\operatorname{div}((1+\lambda I)F_*)=0$. By integrating by parts, the minimum over periodic $\phi$ of
$$
       \frac1n\int_{\mathbb T^{d-1}\times[0,n]}(1+\lambda I)|e_1+\nabla\phi|^2
 \tag{6.4}
$$
equals $1+n^{-1}\sum C_j$. The cross term with $\nabla\phi$ integrates to zero at the minimizer, and strict positivity of the integrand weight gives uniqueness of the gradient. This minimum is at least $\min(1,1+\lambda)$ by the mean constraint. Averaging over long independently generated periodically repeated words, exponential locality yields the same bound on $m^2$.

The minimum for the alternating stack $01$ is **strictly larger** than that for the aligned stack $00$. To prove this, cut at each cell boundary and minimize separately on each row, with transverse periodicity and free top and bottom traces. The free minimizer on a row is just the aligned periodic one restricted to that row. The aligned solution is symmetric at the faces by reflection and uniqueness of the gradient, hence has zero normal derivative there. It solves the free variational problem, and the two traces of the periodic correction coincide. All statements can also be obtained by even reflection across the horizontal faces.

Let $\phi$ denote the aligned one-row correction. The minimizer in a shifted row is its translate, up to an additive constant. Equality for the alternating stack would require $\phi(x,0)-\phi(x-v,0)$ to be constant, thus zero by integration. We show this is impossible. Near this host plane both corrections are harmonic, with equal traces and zero normal derivative. They agree on the host component outside both sets of balls, by uniqueness of harmonic continuation. For the local step, tangential derivatives and the Laplace equation inductively give equality of all derivatives at the plane. Harmonic functions are analytic, as also follows by expanding the Poisson kernel in a smaller concentric ball. The complement of the two periodic families of closed balls is connected since their radii are less than $1/4$ and their centers in the union are separated by at least $1/2$ (paths can detour in thin disjoint collars). Near each unshifted ball the shifted correction is harmonic across it. This gives a harmonic extension of the exterior correction to the entire torus, which must be constant by integrating the gradient square. With constant correction on the sphere boundary the harmonic interior correction is constant as well. A globally constant correction cannot satisfy normal flux continuity for $e_1$ through a ball with $\lambda\ne0$, as the normal component is not identically zero. This contradiction proves strict inequality.

We use an elementary variance observation, also useful for higher-dimensional random arrays. Suppose a bounded real variable $Y_j$ is sampled by translation of a rapidly local function of independent, fully supported labels in $\mathbb Z^d$. If the sum of its covariances is zero, **every periodic word has average $\mathbb E Y_0$**. Here is a proof. For a bounded centered function $g$ of finitely many labels, the sum of cross covariances of $Y$ with translates of $g$ is zero. Indeed take normalized covariance of sums over large cubes, divide by volume and use Cauchy–Schwarz. The variance per volume of the $Y$ sum tends to zero, the other remains bounded, and the cross series converges absolutely by locality. In particular conditioning a finite block of labels to an event of positive probability changes the *sum over the entire lattice* of expected $Y_j$ by zero, by taking the normalized centered indicator for $g$. Condition a large cube to a specified periodic word. For continuous labels use small neighborhoods and then shrink them, by continuity and the summable bounds on the outside influence of the fixed cube. The error from replacing inside observations by their periodic values is $O(\text{surface area})$ by summing the locality bounds in distance to the boundary. The change in the exterior has the same bound by summing over layers outside. Divide by volume and pass to the limit. This proves the observation. In particular for the bits in (6.2), the two different periodic averages prove $\mathcal S_C(0)>0$ at every allowed contrast. This step avoids any small-contrast assumption in (6.3).

## 6.3 Scalar or longitudinal elastic channel at fixed contrast

Fix $\lambda>-1$, $\lambda\ne0$ and $|s|<1$ with $m^2=1-|s|^2+\lambda f>0$. In particular take **any** fixed crossing angle for positive contrast. Define
$$
 \mathcal O=\{G=2\pi m':\, m'\in\mathbb Z^{d-1},\ \textstyle\sum m'_i\text{ odd}\},
 \qquad H_l=f^2\sum_{G\in\mathcal O}\frac{e^{-|G|l}}{2|G|},\quad l=1,2,\ldots
$$
Then
$$
 \boxed{\displaystyle \gamma=\frac{\lambda^4 k^6}{2m^2}\sum_{l\ge1}H_l^2+o(k^6)
                   \quad(k\downarrow0).}
 \tag{6.5}
$$
The estimates are uniform with $m$ bounded below, including the transfer calculation in the limit of grazing for $\lambda>0$.

Indeed now $K_k=k^2 K^{(2)}+O(k^3)$ where the closed kernels of $K^{(2)}$ are $e^{-|G||y|}/(2|G|)$. In the absence of the $K_k$ term, (5.4) has only the transverse area profile, identical for every bit, and gives a deterministic transfer. The random part starts at order $k^3$. The variable term of that order in $M_j$ is
$$
              -k^3\lambda^2 N\, U_j,\qquad
 U_j=\sum_{l\ne0} H_{|l|}\,\sigma_j\sigma_{j+l}
 \tag{6.6}
$$
where $N$ here is the elementary matrix $N_{21}=1$ of Section 2. To see this, at the first occurrence of $K^{(2)}$ use the constant zeroth-order $u$ and integrate the second equation of (5.4) across cell $j$. All remaining insertions of order $k^3$ are deterministic. A same-row interaction has no phase dependence, and even transverse modes also carry no relative shift. Each odd mode connecting different rows gives the product of the two signs. The kernel then separates across the two balls with factors $e^{\pm iG\cdot x\pm |G|y}$ in local coordinates. The average of each factor is one because it is harmonic with value one at the center (integrate the Laplacian over concentric balls). This proves (6.6). Absolute convergence follows from the separation. The random coefficient is traceless and unaffected at this order by determinant normalization.

The leading mean transfer has lower left entry $-km^2$ and upper right entry $k$. Use the same initial scaling and normalization as in Section 6.2. With $\epsilon=k^3$ we obtain $b_j=i\lambda^2 U_j/(2m)+O(k)$. Independence of the signs gives $\mathcal S_U(0)=4\sum_{l>0}H_l^2$, since distinct unordered pairs have orthogonal products and each pair occurs twice. Equations (4.10) and (6.1) finish the proof.

## 6.4 Explicit fourth-order coefficients at fixed frequency

For normal incidence and each fixed $0<k<\pi=K/2$, both problems have
$$
 \boxed{\displaystyle
        \gamma=\frac{\lambda^4 k^2}{2}\sum_{l\ge1} \Gamma_l(k)^2
                         +o(\lambda^4)
        \quad(\lambda\to0).}
 \tag{6.7}
$$
Use $\alpha_G=(|G|^2-k^2)^{1/2}$ and define
$$
 \begin{split}
 F_G&=\int_{B_R}e^{iG\cdot x+(\alpha_G-ik)y}\,dx\,dy,\\
 \Gamma_l(k)&=\sum_{G\in\mathcal O}
       \frac{e^{-\alpha_G l}}{2\alpha_G}\, |F_G|^2
       \begin{cases}
       k^2-G_1^2&\text{in (5.2)},\\
       k^2&\text{in (5.3)} .
       \end{cases}
 \end{split}
 \tag{6.8}
$$
The sums converge exponentially since $2R<1$. In (5.2) symmetry allows $G_1^2$ to be replaced in the sum by $|G|^2/(d-1)$, so the sign is strictly negative. In (5.3) it is positive. For nonvanishing of $F_G$ one can average the exponential over a variable-radius ball divided by its volume. Writing this average as $u(r)$, it satisfies
$$
 u''+(d+1)u'/r+(2k^2+2i\alpha_G k)u=0,\qquad u(0)=1,\quad u'(0)=0 .
$$
Indeed its spherical average is $u+ru'/d$, whose derivative follows by the divergence theorem for the exponential with Laplacian eigenvalue $-2k^2-2i\alpha_G k$. A zero at $R$ would make this nonreal spectral parameter real by integrating against $r^{d+1}\bar u$. This proves strict signs and a positive coefficient in (6.7).

For a direct derivation, start (5.4) from the section $j$. The zeroth-order wave is the host one. At order $\lambda$ the transfer depends only on the common area profile. At order $\lambda^2$ the random part comes from one insertion of $K_k$ between two indicator factors, all propagating-order iterations still being deterministic. Remove the left rotation $R(k)$ from the cell. The upper off-diagonal entry in traveling coordinates of the centered second coefficient is
$$
       b^{(2)}_j=\frac{ik}2 e^{-ik}
           \sum_{l\ne0}\Gamma_{|l|}(k)e^{-ikl}\sigma_j\sigma_{j+l}.
 \tag{6.9}
$$
In fact Duhamel integration gives $ik/2$ from the lower component of the forcing and a factor $e^{-ik(y-j)}$ from undoing the rotation. The incident negative-traveling mode in the source row has factor $e^{-ik(y'-j)}$. The two row centers give $e^{-ik(1+l)}$. In (5.5) only entry $11$ occurs in this coefficient, so its multiplier is $k^2-G_1^2$. The two ball integrals give $F_G$ and its conjugate by reversal and the symmetry of the ball. Odd shifts give the two signs as in (6.6). Scalar normalization of the determinant can change only the diagonal at the random order after removing the rotation.

The mean is put into rotational form by a constant conjugation tending to identity. Its angle is
$$
                      \theta=k+\lambda k f/2+O(\lambda^2).
$$
Indeed its first trace correction is $-k f\sin k$ by the first Duhamel integral of the common profile, with zero determinant correction relative to the host. Thus even for $k=\pi/2$ the bound $\min_{m=1,2}|1-e^{2im\theta}|\gtrsim\lambda^2$ holds for small nonzero contrast. Taking $\epsilon=\lambda^2$ gives $b_j=b_j^{(2)}+O(|\lambda|)$ with exponential locality. In (2.11) the zero-lag term is $(k^2/2)\sum\Gamma_l^2$. For $l>0$ the covariance $\mathbb E[\bar b_0^{(2)}b_{-l}^{(2)}]$ is $(k^2/4)e^{-2ikl}\Gamma_l^2$ by the shared pair only. Therefore $\mathcal S_{b^{(2)}}(2k)=k^2\sum\Gamma_l^2$ and (4.10) proves (6.7). This is a pointwise statement at fixed $k$ as contrast tends to zero. It is separate from (6.3) and (6.5), where the contrast stays fixed and can be large.

**Numerical.** [Two independent calculations](../data/check_stack.txt) compare (6.8) to both quadrature and the small-contrast reflection difference for two actual rows. The [static comparison](../data/refine_static.txt) illustrates the size and discretization sensitivity of the strict variational inequality.
