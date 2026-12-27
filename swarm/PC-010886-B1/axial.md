# A uniform Ornstein–Zernike equivalent near the axes

**Proved.** Let $H(0)=\sum_u G_\beta(0,u)$ as in [layers.md](layers.md). Write $\xi$ for the exponential correlation length along an axis, and $\rho_\beta$ for the mass norm of [directional.md](directional.md). For some $w_0>0$ and $1/2\le h_*\le1$, in the joint limit
\[
  \beta\uparrow\beta_c,\qquad n/\xi\longrightarrow\infty,
               \qquad |u|\le w_0 n,\qquad x=(n,u)
\]
we have, with Euclidean norms,
\[
 \boxed{\displaystyle
                G_\beta(x)\sim
          \frac{h_* H(0)}{2\pi \xi |x|}\exp(-\rho_\beta(x)).}            \tag{V21}
\]
The same holds at every coordinate axis by symmetry. [The extension using real tilts](all.md) gives (V21) in all directions. The actual lattice mass must be retained in the exponential in this result. On the smaller scale $|u|=O(\sqrt{n\xi})$ the equivalent simplifies to
\[
           \frac{h_* H(0)}{2\pi \xi n}
                \exp\!\left(-n/\xi-|u|^2/(2 n\xi)\right).             \tag{V22}
\]
The limit is uniform on each fixed range of the indicated scaled displacement. The probability proportional to $G_\beta(n,u)$ on that plane, rescaled by $\sqrt{n\xi}$, thus tends to the standard two-dimensional normal law, with convergence of all moments by Z4. The limit $h_*$ is the weight of the lowest atom in a specified limiting plane measure. The [loss from deleting a plane](residue.md) subsequently gives the strict bounds $1/2<h_*<1$. In particular the axial amplitude $a(\beta)=\lim_n n e^{n/\xi}G_\beta(ne_1)$ exists, and $a(\beta)\sim h_* H(0)/(2\pi\xi)$ is regularly varying at zero offset with index $(p-1)/Y$ for the **spin exponent** $p$ of the main theorem.

For comparison, [Campanino, Ioffe and Velenik, Theorems A and B](https://arxiv.org/pdf/math/0111274) treat fixed subcritical temperature in every direction. [Goel, Theorem 1.1(c)](https://hexagonmath.org/pdf/2612.07015v1) treats the leading decay of the continuum two-point function. Here we take the two limits jointly on the disordered lattice with no bound on the number of correlation lengths traversed. We first isolate the spin pole on the lattice by the following chain of estimates.

1. [Finite-distance comparison](directional.md), [a current size bound](curvature.md) and [tilted plane sums](spread.md) give upper control of the transverse variance.
2. [Forward comparisons](front.md), [a signed first moment](bias.md) and [stopped paths](diffusion.md) give both sides of the Gaussian-order bounds. The rough powers in [path.md](path.md) are not needed here, only (N13)–(N15).
3. [A receding cut](receding.md) expresses the influence of extra deletions far behind a mark by signed coefficients with exponentially small total variation. [Marking a patch](renewal.md) gives a common part for all forward states with a smaller cost in negative coefficients. [The pole argument](pole.md) uses this even for the real frequencies outside the small-momentum region.
4. We now compute the asymptotics using (V16). To identify the constants uniquely as $\beta\uparrow\beta_c$ we use (Q3) of [the scaling supplement](scaling/README.md).

## V11. Limits of the pole and of the dispersion relation

Continue to use $p$ for dimensionless momentum locally. The scaled disordered pair
\[
        \frac{\xi^2}{H(0)} G_\beta(\lfloor \xi x\rfloor)
                            \longrightarrow K(|x|)
\]
has a unique radial limit off zero by (Q3) at the all-integer crossing of (Q1). Indeed $\xi$ divided by this crossing has a positive limit, and dividing $H(0)$ by the square of the crossing times the critical pair there gives the transverse integral of the corresponding scaled pair. The bounds at zero and infinity in Q1 allow the same passage to plane integrals at every scaled time. In particular $H(0)$ is regularly varying with index $-(2-p)/Y$ in the notation for **critical exponents**. For $s>0$,
\[
    D(s)=\lim_{\beta\uparrow\beta_c}
                H(\lfloor s\xi\rfloor)/H(0)=2\pi\int_s^\infty rK(r)\,dr
         =\int e^{-s m}\,d\lambda(m).
\]
Here $\lambda$ is the limit of the probabilities on the plane decay parameters $m=1-\xi\log q$ obtained from $\pi_0$ of (V16), allowing $q=0$ to give infinity. To see convergence, take subsequences on the compactified interval $[1,\infty]$ and use uniform convergence of the exponentials with parameter $\lfloor s\xi\rfloor/\xi\to s$. The moments of $e^{-m}$ determine the law by polynomial approximation, and $D(0+)=1$ excludes mass at infinity. By (V16), $\lambda$ has an atom of mass $h_*=\lim h_\beta(0)\ge1/2$ at 1, the rest being supported at $m\ge1+c$. For this last assertion use the **uniform** empty interval above 1.

For $r>0$ differentiation gives
\[
                    K(r)=\int\frac{m e^{-mr}}{2\pi r}\,d\lambda(m).
\]
Consequently for real $p$ the transverse Fourier transform at time $s>0$ equals
\[
  \int_{\mathbb R^2} K\big(\sqrt{s^2+|v|^2}\big)e^{\mathrm i p\cdot v}\,dv
     =\int \frac{m}{\sqrt{m^2+|p|^2}}\,
                     e^{-s\sqrt{m^2+|p|^2}}\,d\lambda(m).             \tag{V23}
\]
Indeed for a single $m$ the radial integrand before transformation satisfies $\Delta f=m^2 f$ off zero by differentiation. After integration by parts the transform satisfies $f''=(m^2+|p|^2)f$ in $s>0$ and decays. The integral of the transform over all real $s$ is $2m/(m^2+|p|^2)$ by spherical integration using the angular mean $\sin(|p|r)/(|p|r)$. This gives the coefficient. Absolute integrability justifies the mixing.

Uniform holomorphic bounds in (V16) allow subsequences of the two functions there converging with all derivatives on smaller complex neighbourhoods. This follows directly by Cauchy estimates, equicontinuity and diagonal extraction. At small real $p$, take $\beta\uparrow\beta_c$ first with $n=\lfloor s\xi\rfloor$ in $e^{-n/\xi}T_n(p)$. Its limit is (V23). By (V16) the limit equals the leading exponential given by the two subsequential functions with error $O(e^{-(1+c)s})$. For $p$ sufficiently small the exponents of both leading terms lie strictly below $1+c$, decreasing $c$ for the error if necessary, and the weights are positive. Letting $s\to\infty$ identifies the exponent and then the weight. By uniqueness of analytic functions, after shrinking the neighbourhood the limits on it are
\[
     1+d_\beta(p)\longrightarrow\sqrt{1+p\cdot p},\qquad
         h_\beta(p)\longrightarrow \frac{h_*}{\sqrt{1+p\cdot p}} .    \tag{V24}
\]
Use the complex bilinear product without conjugation. Uniqueness on a real square follows by continuing one coordinate at a time. This argument gives the same result for every convergent subsequence.

## V12. Inversion and the lattice mass

Write $s=n/\xi$, $w=u/n$, $\mathcal E(p)=1+d_\beta(p)$. With a sufficiently small fixed $r>0$, lattice Fourier inversion and (V16) give
\[
  \frac{\xi^2 G_\beta(n,u)}{H(0)}
   =\frac1{(2\pi)^2}\int_{[-r,r]^2}
          h_\beta(p)e^{-s(\mathcal E(p)+\mathrm i p\cdot w)}\,dp
                                   + O(e^{-(1+c_2)s}).                \tag{V25}
\]
Shrinking the initial square in (V16) is legitimate by its quadratic lower bound. For the large real frequencies the pointwise exponential bound times the area of the fundamental square would lose $\xi^2$. Instead for $n\ge n_0=\lfloor\xi\rfloor$, positivity of the measure and the high-frequency support bound give $T_n(p)\le e^{-c(n-n_0)/\xi} T_{n_0}(p)$ there. Over the **whole** square the integral of the nonnegative $T_{n_0}$ equals
\[
              (2\pi\xi)^2 e^{n_0/\xi}G_\beta(n_0 e_1)/H(0)\le C
\]
by I2 and $H(0)\asymp R^2 A$. This proves the uniform remainder.

Set $f(\lambda)=1-\mathcal E(-\mathrm i\lambda)$ for real $\lambda$ near zero, a real function by symmetry. Its Hessian near zero is uniformly positive definite. For small $|w|$ there is a unique small $\lambda=\lambda_\beta(w)$ with $\nabla f(\lambda)=w$ and $|\lambda|\le C|w|$, by strict convexity and minimization on a small closed ball. The Hessian
\[
     D_\beta(w)=\mathcal E''(-\mathrm i\lambda)=f''(\lambda)
\]
is real and the scalar
\[
           m_\beta(w)=\mathcal E(-\mathrm i\lambda)+\lambda\cdot w
\]
lies between 1 and $1+C |w|^2$. Move the square in (V25) by $-\mathrm i\lambda$ using rectangles in the two complex coordinates. On all side faces the real part of $\mathcal E(p)+\mathrm i p\cdot w$ is at least $1+c_3 r^2$ for $|w|$ sufficiently small, by the real quadratic lower bound and uniform continuity, with $r$ fixed first. Choose $w_0$ small enough that both error exponents exceed $m_\beta(w)$ by a uniform positive amount.

On the shifted square at $p=v-\mathrm i\lambda$ the gradient vanishes at $v=0$. The phase has real part at least $m_\beta(w)+c|v|^2$, by the Hessian and a uniform Taylor remainder, taking the original square small enough. Gaussian integration gives, uniformly for $|w|\le w_0$ as $s\to\infty$,
\[
 G_\beta(n,u)=\frac{H(0)}{2\pi n\xi}
      \frac{h_\beta(-\mathrm i\lambda)}{\sqrt{\det D_\beta(w)}}
                  e^{-s m_\beta(w)}(1+O(1/s)).                       \tag{V26}
\]
For details, put $v=y/\sqrt s$. Outside $|y|\le s^{1/12}$ the rescaled integral has an exponentially small Gaussian tail. Inside, subtract the constant amplitude times the quadratic Gaussian and the first corrections of order $s^{-1/2}$ from the linear amplitude and cubic phase. Those corrections are odd and integrate to zero. The remaining integrand is bounded by $C s^{-1}(1+|y|^6)e^{-c|y|^2}$ by the derivative bounds, expanding the exponential to first order with its quadratic remainder. The leading coefficient is bounded below by (V16) and continuity. This proves the relative estimate.

Take the exponential rate first at fixed sufficiently small $t$, with integer transverse coordinate $\lfloor nw\rfloor$. Continuity identifies
\[
                        \rho_\beta(1,w)=m_\beta(w)/\xi                 \tag{V27}
\]
throughout the cone, by first staying in its interior. Homogeneity gives the exact exponential in (V21). By (V24), $\lambda_\beta(w)\to w/\sqrt{1+|w|^2}$ uniformly there and the limiting determinant equals $(1-|\lambda|^2)^{-2}$ at this limiting $\lambda$. Thus the quotient in (V26) tends to $h_*/\sqrt{1+|w|^2}$. This gives (V21). At $|w|=O(s^{-1/2})$ use evenness and (V24) to get $s m_\beta(w)=s+s|w|^2/2+o(1)$, proving (V22). The amplitude claim follows by (V26) first with $w=0$, then (V24) and regular variation of $H(0),\xi$. In particular the limiting critical index of this amplitude is strictly positive.

**Numerical.** [pole.py](tests/pole.py) with [output](tests/pole.txt) tests (V23), the displacement maximizer and the determinant of the limiting amplitude. The singularity and inversion arguments are analytic. No value of $h_*$ or of the cone angle is inferred numerically.

## V13. Shorter route if only the axial equivalent is needed

**Proved.** The disordered scaling limit (Q3) is already used in V11. With it one can skip the transverse moment and diffusion estimates in steps 1 and 2 above for (V21) in the axial cone. Here are the substitutions in dependency order. This also separates the uniform gap argument from the use of Gaussian bounds.

1. Use (Q3), (W2) and the argument in V11 only through the Laplace representation and its radial derivative. Without a uniform spectral gap, the measure $\lambda$ is still supported on $[1,\infty)$ by (W2), with mass at least $1/2$ at one by the same inequality and dominated convergence at large time. The argument for (O5) of [tilt.md](tilt.md) now gives the pointwise estimates over any **fixed** range of scaled radii, with constants independent of the range and threshold for $t$ depending on it.
2. Keep the local comparisons, parity path, and the forward comparison (U1)–(U5). In (V1) and (V3) use the exponential tail (I5) with (W2) and interpolation as detailed after (V3). For the full plane, summing (I5) gives an exponential moment with some fixed small positive parameter bounded by $C e^{Cj}$ in the normalization of (V1). The parameter zero bound is uniform. For the transfer measure in [pole.md](pole.md) use the reflection-positive plane test in [layers.md](layers.md) with coefficients $\exp(\mathrm i p\cdot u/\xi)$ in the tangent square. The overlap argument is unchanged. After the exponential rescaling a positive measure giving bounded moments must be supported on $[0,1]$.
3. For (V13) in [renewal.md](renewal.md), take $L$ fixed first. On the patch $|u|\le C\sqrt L R$, so for $n=LR$ or $n=(L-M)R$ with $L\ge2M+10$ the difference $\sqrt{n^2+|u|^2}-n$ is at most $C' R$. Thus (O5) gives the full-graph upper and lower estimates with the required factor $1/L$. The loss in passing to the damaged graph uses the convolution in U2. Bound the factor with axial separation $LR$ by its axial value by reflection comparison and (O5), and sum the other factor by (W2). This costs at most $C A e^{-\mu(L+M)R}/L$ against the full lower bound $c A e^{-\mu(L-M)R}/L$. Take $M$ large and fixed. All constants are uniform in the large $L$ used to choose the kernel. The proof only uses finitely many such choices after fixing a desired momentum neighbourhood, so one can then take $t$ sufficiently small.
4. First prove the pole and support assertions in (V16), postponing the Hessian lower bound at the end of V9. The identification (V23)–(V24) uses only the separated pole with positive weight and the uniform holomorphic bounds. Consequently $d_\beta''(0)$ tends to the identity by Cauchy's formula. This proves the needed lower bound. V10 can use a second fixed $L$ exactly as there. Thus V12 gives the equivalent.
5. For convergence of all transverse moments, (V26) bounds the normalized probabilities in the cone by $C(n\xi)^{-1}\exp(-c|u|^2/(n\xi))$, since $m_\beta(w)\ge1+c|w|^2$ by its uniformly positive Hessian. Outside the cone use (N7)–(N8) with relative mass error small compared with $w_0^2$. Then $\rho_\beta(n,u)-n/\xi\ge c(w_0)(n+|u|)/\xi$ there. After division by $H(n)$ the bound is $C\xi^{-2}\exp(-c(w_0)(n+|u|)/\xi)$. This proves uniform integrability of every fixed power in the joint limit.

This route still uses the radiality input on bounded sets of scaled separations. It does not recover the independent estimates that precede the pole argument without that input.

