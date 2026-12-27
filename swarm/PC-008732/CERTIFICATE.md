# Checks on the two substitutions in the original entropy argument

These examples concern the stated models. They make no assertion that a gravitational radiation algebra is impossible. Throughout, $\beta_H$ refers to background Killing time and the clock is at $r_c>r_s$.

## 1. A unitary strictly outside the cut

In the thermal 2D CFT on the infinite line, let $u=2\pi y/\beta_H$ and $T=2\pi L/\beta_H$. The normalized interval weight from [Cardy and Tonni, Eq. (32)](https://arxiv.org/abs/1608.01283) for $K=-\log\rho$ can be written
$$
w_T(u)=\frac{(1-e^{-u})(1-e^{u-T})}{1-e^{-T}}.
$$
At fixed $u>0$ the limit is $1-e^{-u}$. This derivation applies with a new origin of the tortoise coordinate at **any** finite cut in this model.

For a centered free scalar, translate the field by a multiple of $\sin^2(\pi(u-a))$ on $a<u<a+1$ and zero elsewhere, at zero initial velocity. Take $a=1/10$. This can be implemented with the conjugate momentum smeared inside the region. The displacement adds the classical gradient energy. With $\beta_H\Delta E_R=1$, its normalized energy measure is $(1-\cos(4\pi(u-a)))\,du$ on that interval. The unitary leaves the regulated matter entropy invariant. The excess in the proposed Killing estimate of relative entropy is therefore
$$
D=\int_a^{a+1}e^{-u}(1-\cos(4\pi(u-a)))\,du
=e^{-1/10}(1-e^{-1})\frac{16\pi^2}{1+16\pi^2}>\frac12 .
$$
The inequality already follows from $e^{-1/10}>9/10$, $e>5/2$ and $\pi>3$. Smooth compact displacements approximating this profile in the gradient norm have converging energy measures in $L^1$ by Cauchy–Schwarz. The strict inequality persists after sufficiently small smoothing and renormalization. There is no energy change in the annulus.

## 2. An annular shell at fixed outer mass

Put a single shell at $r_s<r_a<r_c$ and hold the mass $M$ outside it fixed. Define $N_a=\sqrt{1-2G_4 M/r_a}$, $\beta_H=8\pi G_4 M$ and proper mass $m=\lambda/(\beta_H N_a)$. On the ordinary branch the junction gives the mass $M_B$ interior to the shell via
$$
\sqrt{1-2G_4M_B/r_a}=N_a+G_4m/r_a,\qquad
M_B=M-N_a m-\frac{G_4m^2}{2r_a}.
$$
For sufficiently small positive $\lambda$ the shell is timelike and $M_B>0$. The geometry between the shell and the clock still has mass $M$, so $E_{\rm BY}(\Gamma^-)$ is unchanged. Differentiating $S_B=4\pi G_4M_B^2$ at $\lambda=0$ gives $-1$. This is exactly the unit of $\beta_H\,dE_A/d\lambda$ missing from the vacuum first-law substitution.

## 3. A correlation change invisible to both marginals

The diagonal states $(4,2,2,1)/9$ and $(5,1,1,2)/9$ of two binary registers both have marginals $(2,1)/3$. For any additive register energy the mean therefore stays fixed. The entropy difference of the pair is
$$
\frac{12\log 2-(5\log 5+2\log 2)}{9}=\frac59\log(4/5)<0.
$$
Consequently the marginal entropy outside the clock cannot in general replace the joint entropy, even with no change in either marginal. This finite example assumes a regulator admitting two registers.

[verify_revision.py](verify_revision.py) checks the numerical values in [wedge_results.json](wedge_results.json) without importing the generator. The root counts for the separate assumed island functionals follow from the extrema and sign arguments in [§§4.1–4.3](solution.md).
