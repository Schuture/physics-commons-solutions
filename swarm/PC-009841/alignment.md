# Aligning the residual count on the realized network

**Proved analytically for fixed parameters sufficiently close to each positive transition point on the side $\beta>1$.** We prove that the records needed by [packet.md](packet.md), including (3) there, are available by polynomial-time operations on true masks. We use a grid with only polynomially many choices of the additional scalar. All field probabilities below refer to the true joint experiment.

## 1. The slope to be checked

Let $a$ be the limiting parameter of recenter.md. For $v=a e^\sigma$ near $a$ consider the same nonlinear equation with parameter $v$. Use **unscaled** fields $A$ and $M_v(A)$,
\[
 \mathcal K M_v=v M_v+(1-v)A,\qquad
 F_v(A)=A-H_v(M_v-c A)=0,\qquad
 H_v=\frac{\mathcal K-v I}{(1-v)I-c(\mathcal K-v I)}.           \tag{1}
\]
Here $c=1-z$ is fixed. The two equations are equivalent by multiplication. At $v=a$ this is precisely (1) of field.md divided by $\sqrt d$, since $\mathcal C=d(I-\mathcal K)^{-1}$ and $d/\gamma=1-a$. The inverse in the definition is bounded uniformly, since $\|\mathcal K\|\le\lambda<1$. In input coordinates the multipliers of $H_v$ are the corresponding three scalar functions on $\lambda,-\lambda,0$. Real derivatives in $A$ use $D=M'_v-cI$, $J=I-H_vD$.

On the local branch of solutions of (1) put $x(\sigma)=[n_i]$ using (1) of packet.md with $a$ replaced by $v$. Brackets mean normalized sum over sites. Write
\[
    f(y)=\tfrac12 D(\alpha,y)-D(1,y)+y\log\lambda,\qquad
    T(\sigma)=\log v-f'(x(\sigma)).
\]
The target is $T(\sigma)=O(m^{-1})$. At the limiting field $T(0)=0$ by the input equation. The needed transversality at typical solutions is
\[
                   T'(0)=1-f''(x)x'(0)\ \ge c_6>0 .             \tag{2}
\]
The fixed bound here may decrease to zero as the fixed point tends to criticality. Section 2 proves the strict inequality for the limiting conditional calculation and Section 3 justifies its use at the actual fitted field.

## 2. Computing the slope in three modes

Take the conditional setting of Sections 2–4 in [field.md](field.md) with $v=a$. Here use the letter $P_0$ for the matched three-space and $Q$ for its complement as in packet.md. The derivative at zero, with a dot for the explicit $\sigma$ derivative, obeys
\[
            J A'=\dot H_a(M_a-cA)+H_a\dot M_a .                  \tag{3}
\]
In this display $A'$ is the total field derivative along (1). Consider first the finite-dimensional model obtained by keeping $A$ in $P_0$, and replacing $M_v(A)$ on the right of the filter by $P_0 M_v(A)$. The scalar count is still computed on the full list of sites. At an exact root $A,M_a$ are in $P_0$. In the limiting conditional data this is the case even if the matching starts with vanishing errors. The reduced derivative uses $P_0JP_0$ on $P_0$, which is invertible at the limit by (6)–(9) of field.md.

There is a useful real variational calculation of this reduced derivative. For complex $g=(g_1,g_2)$ and $h\in P_0$, put
\[
    \zeta=\sqrt m(Z_1g_1+Z_2g_2),\qquad
                 \Psi=\Phi(v,\zeta,h)-\operatorname{Re}\sum_j g_j^2
\]
using (4), (7)–(8) of packet.md. Use normalized coordinates $h/\sqrt m$ in the three basis vectors. At $\sigma=0$ use $g=(\sqrt\mu,0)$ and $h=M$. The stationary equations in $h,g$ are
\[
         h=P_0 M_v(\widetilde A),\qquad
         g_j=M_v(\widetilde A)^\dagger Z_j/\sqrt m,\qquad
                \widetilde A=(\zeta-vh)/(1-v).                   \tag{4}
\]
These follow by real differentiation. They give exactly the reduced field equation since $\zeta=P_0\mathcal K P_0 M_v(\widetilde A)$ with the real-linear convention. At a stationary point the derivative of $\Psi$ in $\sigma$ is
\[
             [n_i(v,\widetilde A)]+
                      v\,\|M_v(\widetilde A)-h\|_m^2,
\]
by the input number identity of packet.md for the shifted states. The extra square has zero derivative at the reference. Thus the second derivative of the stationary value is the required reduced $x'(0)$.

Here is a bound on this second derivative. The Hessian in $h,\operatorname{Im}g$ is strictly positive in the critical limit, hence also for the parameters under consideration. At zero amplitude the quadratic is the one in Section 1 of radial.md with $a>0$, plus $|\operatorname{Im}g|^2$ when varying only these variables. The Hessian converges by the limiting moment formulas and the bounded second derivatives of the log correction there. Minimize the quadratic Taylor form in these variables, retaining $\sigma,\operatorname{Re}g$. As an upper bound take $\operatorname{Im}g=0$ and $h$ linear in the two real coordinates exactly as in (10) of packet.md with $\varphi=0$ and $H_2$ of radial.md. This trial passes through the stationary point. Its real $g$ Hessian is strictly negative by $F_{bb}=-K_1<0$ in (4) of radial.md for changes of the first amplitude, and by the strict angular bound there for the second, with vanishing mixed terms. The radius $b$ is the squared length of $g$ divided by $\mu$, a nonsingular change together with angle near the reference since $\mu>0$. Mixed angle derivatives with $\sigma$ vanish as well by Section 1 of radial.md.

Consequently the minimized form is strictly concave in the real coordinates of $g$. Its maximum there gives the stationary second derivative (set the $\sigma$ increment equal to one and use the Hessian form without the factor $1/2$). It is bounded above by the maximum of the trial form, namely
\[
                    V= F_{\sigma\sigma}+F_{\sigma b}^2/K_1 .
\]
By (5) of radial.md we have $1-f''(x)V>0$ for all the sufficiently close fixed points, and $f''(x)>0$. This proves (2) with slack in the reduced calculation. The use of complex $g$ with the real part of the **square** in $\Psi$ is important here. Maximization over only the original real angular contour suffices for the upper bound, whereas the stationary equations use the imaginary variations too.

## 3. Transfer of the derivative

We detail how the preceding computation applies to an actually estimated field. The conditional calculation before (5) of field.md also proves the following two estimates with any fixed small error, outside conditional probability $e^{-\Omega(m)}$, uniformly at sufficiently small empirical and match tolerances.

1. In (3), the projection onto $P_0$ of $A'$ differs in normalized norm by arbitrarily little from the reduced calculation. The contribution of $Q A'$ to the derivative of $x$ is arbitrarily small. Thus (2) holds with slack, also defining $A'$ by (3) at an approximate match.
2. The derivative $A'$ has arbitrarily small normalized norm on every small enough fractional subset of the coordinates. The additional unit direction completing the first two constraints has, together with the field and bit, the empirical law required in packet.md up to any prescribed fixed error.

For the first assertions, in the proof of Section 4 of field.md augment every space in the small compression test for $R_*$ by the projections onto $Q$ of $\dot M_a$ and of the Euclidean gradient of $x$ in $A$. These vectors are deterministic before the last rotation, of norms at most $C\sqrt m$ and $C/\sqrt m$, respectively. The gradient estimate follows directly from the bounded first derivatives of (7) of recenter.md. The first forcing term in (3) lies entirely in $P_0$ since $\dot H_a$ is a three-sector multiplier. The solution on $Q$ is
\[
          Q A'= R_* Q(\dot M_a+D P_0 A').
\]
Thus its pairing with the gradient is small, and likewise the contribution to the equation in $P_0$ after division by $\sqrt m$. This proves the first assertion using the bounded inverse. The finite blocks have the required limiting entries by (4) of field.md, typicality and sphere concentration for the third image. All products with a deterministic vector test of bounded normalized norm have the same concentration, by the uniform sphere estimate in Section 4 there. The second assertion about $A'$ follows from the coordinate compression estimates for this same formula and the small masses on $P_0$. For the empirical assertion one can generate the third unit column by a standard circular Gaussian projected off two given complex modes and normalized. For each bounded Lipschitz test of the joint empirical law its average has the independent limiting value by taking expectation and applying concentration. More explicitly the two projected coordinates and norm fluctuation affect the normalized Euclidean distance by less than any fixed tolerance except on exponentially small probability, by Gaussian tails. On the sphere the average is bounded Lipschitz in the unscaled unit vector, giving exponential concentration. A finite net on a compact box, using the bounded second moments for tightness, suffices for bounded Lipschitz distance. Second moments hold by normalization. These statements apply with a choice of the extra phase determined in input coordinates, uniform conditional on the first two images.

These additional properties transfer through Section 6 of field.md. To check robustness, the approximate record depends continuously, in normalized Euclidean distance for long vectors, on the field and network near these data. Indeed the Gram and component lengths used for the matched bases have fixed lower bounds at the given parameters, by (4) there. The extra column can be taken by orthogonalizing a fixed input combination in the remaining one-dimensional space of the three modes with a pivot bounded below, or checked up to a phase. All choices of phase give the same limiting empirical law since the extra Gaussian is circular. The right side of (3) changes by a small normalized norm under small changes of field, unitary, $\sigma$ and a sufficiently small fraction of labels. This uses the uniform linear bounds in the field, its small masses on small site subsets and the bounded first derivatives of $\dot M_v$. The change of $J$ applied to the original $A'$ is small in normalized norm by property 2 and the decomposition into a small norm and a sparse change from Section 4 of field.md. Invert with the uniform inverse bound to get continuity of the new $A'$ in normalized norm. This also gives continuity of the slope, by (1) of packet.md and its bounded site derivatives. All comparisons can first use stronger estimates and smaller tolerances, allowing a fixed slack in each conclusion. Thus a failure at an approximate root entails failure with stronger thresholds throughout the small ellipsoid in (12) of field.md, and the volume proof applies unchanged. The same estimates transfer through the high-probability amplification in Section 7 there.

## 4. A finite list of scalar choices

Fix the stability and slope constants with the preceding slack at the original fixed $a$. Throughout a sufficiently small fixed neighborhood of the fitted root in normalized field distance and $\sigma$, the inverse remains bounded and (2) persists at solutions. This follows from the uniform robustness just proved, comparing (3) directly to its value at the starting root. The local branch continues over $|\sigma|\le\sigma_0$ for sufficiently small fixed $\sigma_0>0$ by the implicit equation and the bound on $\|A'\|_m$. Indeed it remains strictly inside the given field neighborhood by integrating the derivative, so an endpoint inside this interval has a limit with invertible derivative. All these roots can be found by the same starting field of Section 7 of field.md, since the starting residual changes by $O(|\sigma|)$ in normalized norm. Shrink the interval so all their empirical errors satisfy the desired tolerances.

Now make the initial root typical enough that $|T(0)|<c_6\sigma_0/4$. This only requires closer initial tolerances after the uniform constants have been fixed. The derivative stays between $c_6/2$ and a fixed upper bound on the interval. On a grid of mesh $m^{-2}$ in a fixed sufficiently small interval of values of $v$ containing $a$ in its interior we can thus achieve $|T|\le m^{-1}$ with slack for large $m$. Equivalently test (3) of packet.md with slack, using $k/m$ if desired. There are polynomially many values. Retain the original fixed field specification, including choice of prefix, depth and pilot spectral gap cutoff. By (13) of field.md all these assertions hold outside probability smaller than every inverse polynomial for any prescribed sufficiently small fixed empirical tolerances. In particular the algorithm can use an **exactly prescribed grid independent of the circuit**. The scalar does not have to be differentiated in the subsequent change of variables over solutions.

