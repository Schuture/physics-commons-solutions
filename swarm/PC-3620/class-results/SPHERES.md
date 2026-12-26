# Equal-length gratings with a slow background

**Proved.** Theorems 46–48 give square upper bounds up to logs on three families that use many carriers of exactly the same length. The first result is deterministic and allows arbitrary phases and a binary threshold. The second allows a random choice of about \(\delta^{-2}\) carriers, one in each of that many angular regions for instance. In the third, directions are fixed, amplitudes Gaussian, and a binary threshold is again allowed. A single realization is used on a period cell and repeated on the entire space. In particular the probabilistic assertions are about complete gaps of individual periodic media. We make no lower bound claim for them.

## 1. Statements

Use either 3D equation, \(0<\delta\le1/2,\ Y=\log(2/\delta),\ K\ge1,\ A=10^{10}K\). Here we use **fixed physical units** and put no restriction on the common lattice \(\Gamma\). As always \(V\) denotes the normalized profile, \((\varepsilon-1)/\delta\) in Maxwell. Take real measurable \(\Gamma\)-periodic \(U,D\) such that \(U\pm |D|\) take admissible values, in particular \(|U|,|D|\le1\). We will use
\[
                  V(x)=U(x)+D(x)F(x),\qquad |F|\le1 .
\]
Allow arbitrary slow structure in \(U\). A hypothesis on \(U\) sufficient throughout is
\[
                   \widehat U(q)=0\qquad(7/4\le |q|\le9\sqrt2/4).
                                                                    \tag{S46}
\]
More generally in every rescaling at \(\lambda\in[1,2]\) one can assume \(B(U)\le K\) as in [Theorem 42](TILTED.md) with \(h=1/4\). There is no such restriction on \(D\).

Fix a radius \(1\le R\le3\). All carriers \(q_j\in\Gamma^*\) have \(|q_j|=R\). We use the condition on a probability measure \(\mu\) on this sphere
\[
             \sup_{z\in\mathbb R^3}\mu\{|q-z|\le\delta^2\}
                                      \le K\delta^4.                 \tag{S47}
\]
This bounds the mass of one small cap. It requires no decay of the Fourier transform of the measure and allows part of the sphere to be empty. The common conclusion on the specified event is that **every** gap with centre in \([1,2]\) satisfies
\[
                    w\le A^{1000}Y^{150}\delta^2 .                  \tag{S48}
\]

**Theorem 46 (proved, deterministic threshold).** Suppose \(U,D\) are periodic also for \(\Lambda\supset\Gamma\). Take \(m\ge1\) carriers with equal-weight empirical measure satisfying (S47). Put \(N=\lceil20\log(2m)\rceil\). Assume
\[
    n\in\mathbb Z^m,\quad \max_j|n_j|\le2N,\quad
                  \sum_j n_j q_j\in\Lambda^*
                     \quad\Longrightarrow\quad n=0.               \tag{S49}
\]
Then (S48) holds for **every** choice of phases \(\phi_j\) in
\[
                  F(x)=\operatorname{sgn}\sum_{j=1}^m
                                          \cos(q_j\cdot x+\phi_j).
                                                                    \tag{S50}
\]
Any fixed value in \([-1,1]\) at zero is allowed. For constant \(D\), the sign function in (S50) itself has squared Fourier power at least \(1/3\) in the \(2m\) signed carriers, as proved below. Thus one may take \(R=2\) and have order-one power on the exact backscattering sphere at the candidate centre 1. See §6 for constructions of the data and a simpler linear version.

**Theorem 47 (proved, random directions).** Let \(m\ge\lceil\delta^{-2}\rceil\). Draw \(q_j\) independently, with possibly different laws on the finite set \(\Gamma^*\cap\{|q|=R\}\), such that their **average law** satisfies (S47). Take independent uniform phases \(\theta_j\) in \([0,2\pi]\), independent of the \(q_j\). Let
\[
 F(x)=\psi\left(m^{-1/2}\sum_{j=1}^m\cos(q_j\cdot x+\theta_j)\right)
\]
where \(\psi\) is odd and twice continuously differentiable, \(|\psi|\le1,\ |\psi'|,|\psi''|\le K\). Then (S48) holds with probability \(\ge1-\delta^{10}\). In particular \(\psi=\sin\) and \(\psi=\tanh\) are available with \(K=2\) or larger. This assertion and the next use neither (S49) nor any extra periodicity of \(U,D\). The number of carriers used by a realization can be much smaller than the number of directions in its sampling law.

**Theorem 48 (proved, Gaussian amplitudes and binary threshold).** For fixed carriers take weights \(a_j\ge0\), \(\sum a_j=1\), with \(\sum a_j\mathbf1_{q_j\in\,\cdot\,}\) satisfying (S47). With all \(g_j,h_j\) independent standard real Gaussians set
\[
        F(x)=\operatorname{sgn}\sum_{j=1}^m\sqrt{a_j}
                      [g_j\cos(q_j\cdot x)+h_j\sin(q_j\cdot x)] .
\]
Then (S48) holds with probability \(\ge1-\delta^{10}\).

**Idea.** The weight for the background in [COMPACT.md](COMPACT.md) can be shifted to any nearby momentum in a positive upper estimate. This lets us smooth the singular measure on carriers along their sphere. Uniform surface measure gives an inverse-distance bound in physical space. The estimate works for a carrier multiplied by **any** bounded envelope and shifted by **any** common frequency. In Theorem 46, one first harmonic among the phase variables gives exactly such a carrier. The main issue is bounding the power missed by this procedure for the binary profile. In Theorem 47 we expose the carriers in random order, and in Theorem 48 we add independent parts of the Gaussian field with geometrically decreasing variances. Everything through §6 below is **proved**.

## 2. A deterministic quadratic estimate

We use [DECORRELATION.md](DECORRELATION.md) D.1 and [COMPACT.md](COMPACT.md) §§1–2, which in turn use the angular argument and [RAYS.md](RAYS.md) R.1 for trace per volume. The propagator estimates of that file are not used.

If \(A^{1000}Y^{150}\delta^2\ge4\delta\) there is nothing to prove by (4) of NOTES. Otherwise \(\delta<4A^{-1000},\ Y>100\). Take
\[
    t=A^{700}Y^{140}\delta^2<\delta/1024,\qquad n=\lceil\delta^{-2}\rceil.
\]
Consider the \(n+1\) test energies \(\lambda=1+i/n\) including endpoints. A gap violating (S48) has a nearest test energy with spectral distance after division by \(\lambda\) at least \(w/8>100t\). Indeed the original half-width is at least \(w/2\) and the distance to the nearest test is at most \(\delta^2/2\). Use \(x_{\rm new}=\sqrt\lambda\,x\) at each test, scaling reciprocal vectors by \(1/\sqrt\lambda\) and preserving phases. We use lower-case \(q\) for rescaled vectors inside the proof when in these variables.

Use \(K=1,\ h=1/4,\ \epsilon=\delta\) in D.1, retaining our larger \(A\) as an upper bound on constants. With the background \(U\) let \(G\) denote the averaged inner weight defined there. On periodic multipliers let \(\mathcal T\) be the linear map
\[
          \mathcal T(f)=G^{1/2} f G^{1/2},\qquad
          \|\mathcal T(f)\|^2=\tau(G\bar f G f),
\]
with the norm of the Hilbert space of Hilbert–Schmidt matrices per unit volume, as in R.1. A complex Hilbert space can also be viewed as a real one here. The argument of (D4) gives at a test with the stated spectral distance
\[
       10^{-6}t\le A^{500}Y^{125}\delta^2+
                        10^7Y^2\delta^2\|\mathcal T(D F)\|^2 .      \tag{S51}
\]
Indeed \(t>(4\cdot10^5)^{998}Y^{120}\delta^2\), and the spectral test in D.1 uses only the distance to 1. Its outside residual is at most \(4t+2\delta^2\), giving distance at most twice this by the cutoff and the lower density bound \(1/2\). This supplies the same exclusion in the large shell. None of the reference weights depend on \(F\) or the random choices. Under (S46) this is exactly (D4) with enlarged constants. For the general \(B(U)\) version, in the third line of (D3) use (T58) from TILTED with no clusters and \(B\le K\), only on the inner cross-cell terms. Its bound is at most \(A^{355}Y^{120}\delta^2\) since \(t>\delta^2 K\). The remaining errors there are the same, so (D3) holds with \(A^{370}Y^{120}\delta^2\) on that line. The single application of (M9) and the two inertia comparisons of D.1 give (S51).

By (J47), positivity and \(\|G\|\le1/t\), for every bounded periodic \(f\)
\[
                \|\mathcal T(f)\|^2
                    \le A^{30}Y\, t^{-1}\|f\|_2^2 .                \tag{S52}
\]
Here and below the \(L^2\) norm is root mean square. We will show, simultaneously at the tests,
\[
                      \|\mathcal T(D F)\|^2\le A^{300}Y^{20}.       \tag{S53}
\]
This contradicts (S51) for any putative violation.

### A shifted sphere and an arbitrary envelope

Let \(\nu\) be the rescaling of any measure \(\mu\) as in (S47). For every bounded complex periodic \(b\), and any vector \(v\), we have
\[
     \int \tau\big(G^{v+q} b G\bar b\big)\,d\nu(q)
                                   \le A^{100}Y^3\|b\|_\infty^2,
          \qquad G^\xi=e^{-i\xi\cdot x}G e^{i\xi\cdot x}.            \tag{S54}
\]
If \(v+q\) is reciprocal the integrand is \(\|\mathcal T(b e^{i(v+q)\cdot x})\|^2\). Indeed cyclic permutation of the trace gives the equality. For any real vector the conjugated operator remains periodic. All these traces are nonnegative by positivity. The reflected law satisfies the same estimate.

Normalize \(|b|\le1\) and write \(G'\) for the doubled displacement average of COMPACT, \(\Pi\) for its Fourier ball projection of radius 3 in (J48). That comparison gives
\[
 \tau(G^{v+q} b G\bar b)\le
         10^{12}\left(\tau((G')^{v+z} b G\bar b)+t\tau G\right)
                       \quad (|z-q|\le \delta^2/2).
\]
In fact shift (J48) by \(v+q\), use \(z-q\) as its displacement, and \(\Pi^{v+q}\le I\). Average over the spherical cap of radius \(\delta^2/2\) about \(q\) on the rescaled sphere. For the probability surface measure \(\sigma\) there, each cap has mass \(\delta^4/(16R'^2)\) where \(R'=R/\sqrt\lambda\in[1/\sqrt2,3]\), by the spherical area formula. After integrating \(q\), the resulting density relative to \(\sigma\) is at most \(144K\) by (S47).

Now integrate the nonnegative trace with respect to \(\sigma\). By (R3) this uses the kernel product of \(G'\) and \(G\), the two factors of \(b\) and a unit complex phase from \(v\), multiplied by
\[
                 \frac{\sin(R'|x-y|)}{R'|x-y|}.
\]
The latter is the elementary spherical average in polar coordinates. The absolute value of the resulting integral is at most
\[
    \left\langle\int_{\mathbb R^3}
       \frac{4}{1+|x-y|}\frac{|G'(x,y)|^2+|G(x,y)|^2}{2}\,dy\right\rangle_x
                    \le A^{65}Y^3 .                                \tag{S55}
\]
Use (J47) in the unit ball, then on dyadic shells out to \(1/t\), at most \(5Y\) shells. Beyond \(1/t\) use \(\tau G^2,\tau (G')^2\le A^{30}Y/t\) by the norm and diagonal bounds. These finite integrals justify the kernel averaging by absolute integrability as well. This proves (S54).

## 3. Deterministic binary profiles

Work first on the independent phase torus \([0,2\pi]^m\) of probability measure one. Write \(S=\sum_j\cos z_j\), \(z_j\) the phase coordinates. We will evaluate functions at \(z_j=q_j\cdot x+\phi_j\). The average over translations by \(\Lambda/\Gamma\) at fixed \(x\) agrees with the independent integral for every trigonometric polynomial of degree at most \(2N\) in each variable. This follows from (S49) and character cancellation. For a nontrivial character multiply the sum by a character value different from 1 and translate the index.

Here \(m\ge (K\delta^4)^{-1}\) by (S47), so we may assume \(m>100\) in our parameter range. We need a concentration estimate under the translation average. For \(0\le u\le 1\) put
\[
     H(u,z)=\prod_{j=1}^m e^{iu\cos z_j},\qquad
 H_N(u,z)=\prod_{j=1}^m \sum_{k=0}^N\frac{(iu\cos z_j)^k}{k!}.
\]
The uniform difference is at most \(4m u^{N+1}/(N+1)!\le m^{-4}u^{N+1}\), by the exponential Taylor bound, telescoping the product using factor norms at most \(1+2u^{N+1}/(N+1)!\), and \((N+1)!\ge2^N\). The independent average of \(H\) has modulus at most \(\exp(-m u^2/8)\) since the one-variable average is real positive and \(\cos x\le1-x^2/4\) for \(|x|\le1\). The translated average therefore has modulus at most \(\exp(-m u^2/8)+2m^{-4}\), uniformly in \(x\) and the phases. The same holds at negative \(u\). Any interval of length 2 about \(c\) now has translated probability at most \(40/\sqrt m\). Indeed on it
\[
     \int_{-1}^1 (1-|u|) e^{iu(S-c)}du
                        =\left(\frac{\sin((S-c)/2)}{(S-c)/2}\right)^2
                        \ge1/2 ,
\]
and the kernel is nonnegative everywhere. Integrate the characteristic function bound.

Use the real trigonometric polynomial
\[
        P_N(z)=\frac2\pi\int_0^{1/4}\operatorname{Im}H_N(u,z)\,\frac{du}{u}
\]
and write \(P\) for the same expression with \(H\). One has \(|P_N-P|\le m^{-4}\), and
\[
       |\operatorname{sgn}S-P|\le \min(4,10/|S|),\qquad |P|\le3 .
\]
Indeed \(\int_0^\infty \sin x\,dx/x=\pi/2\) by inserting \(e^{-\epsilon x}\), differentiating the integral in the sine frequency to get the arctangent, and taking \(\epsilon\downarrow0\). The tail from \(s>0\) is bounded by \(2/s\) by integration by parts for either integral. The initial integral up to 1 is bounded by 1. This proves the estimates, using 4 for the error at zero. By the concentration estimate on the consecutive unit intervals on both sides of zero, the translated mean square error for \(P_N\) is at most \(10^5/\sqrt m\), using \(\sum_{k\ge1} k^{-2}\le2\). Hence this is also true of the cell mean square. Its contribution to the squared norm in (S53) is at most \(10^5 A^{30}Y/(t\sqrt m)\) by (S52).

### Fourier indices missed by a first harmonic

Write \(P_N=\sum_n c_n e^{in\cdot z}\). We show on the independent torus
\[
    \sum_{n:\ \#\operatorname{supp} n>m/2\ {\rm or}\
                         |n_j|\ne1\ \forall j}|c_n|^2\le10^6/m .    \tag{S56}
\]
For the first condition apply the orthogonal projection onto that set to \(H\). Each nonconstant part of \(e^{iu\cos z_j}\) has norm at most \(u\), by comparison with 1. By expanding into constant and nonconstant factors, the squared norm is at most \(2^m u^m\), by orthogonality. The same bound applies to its imaginary part, since the projection respects complex conjugation. Integrate the norm against \(2\,du/(\pi u)\) through \(1/4\), at cost at most \(2(1/2)^{m/2}/m\).

For the other condition apply in every variable the projection deleting harmonics \(1,-1\). The remaining cosine part \(\cos(u\cos z_j)\) and projected sine part of the exponential are real and orthogonal by the change \(z_j\mapsto z_j+\pi\). Call their squared norms \(\alpha,\beta\). We have
\[
                  \beta\le u^6/36,\qquad
                  \alpha+\beta\le1-u^2/10 .
\]
Indeed \(u\cos z_j\) is deleted from the sine, leaving an error of modulus at most \(u^3/6\). The deleted norm is at least \(u/\sqrt2-u^3/6\). Only terms with an odd number of sine factors contribute to the projected imaginary part. Thus its squared norm is at most \(m\beta(\alpha+\beta)^{m-1}\), by the product expansion and orthogonality. Integrating the norm costs at most
\[
             \frac{\sqrt m}{6}\int_0^{1/4} u^2 e^{-(m-1)u^2/20}du
                                           \le 100/m
\]
by rescaling and the Gaussian integral. These bounds for \(P\) and the uniform approximation by \(P_N\) prove (S56).

Upon evaluation on the cell, the terms of \(P_N\) remain orthogonal by (S49). The error (S56) therefore contributes at most \(10^6 A^{30}Y/(tm)\) in squared norm. Both errors are harmless since \(1/\sqrt m\le\sqrt K\delta^2\).

### The terms with a first harmonic

The images \(\mathcal T(D e^{i\sum n_j q_j\cdot x})\) are mutually orthogonal for these indices. Indeed \(D,G\) commute with translations by \(\Lambda\), the latter by the Fourier block construction in D.2. Thus the images transform by distinct characters under simultaneous translation of both kernel variables, by (S49). Such translations preserve the inner product by (R3). Consequently the desired squared norm on the retained terms is
\[
         \sum_{n\ {\rm retained}} |c_n|^2
                \|\mathcal T(D e^{i\sum n_j q_j\cdot x})\|^2 .      \tag{S57}
\]
The coefficients are invariant under permutation of their indices, by symmetry of \(P_N\). We may average each norm in this sum over a uniform permutation of the \(q_j\). Fix a coordinate with \(|n_j|=1\). Given the carriers assigned to the other nonzero coordinates, at least \(m/2\) choices remain for this one. Its conditional distribution is dominated by twice the original empirical distribution. The other terms give a fixed common shift \(v\). Apply (S54) with \(b=D\) and, if necessary, the reflected distribution. Since \(\sum |c_n|^2\le16\), (S57) is at most \(32 A^{100}Y^3\). Summing with both errors by the squared sum bound proves (S53) for every test, proving Theorem 46.

For the power assertion the second and fourth cell moments of \(S\) equal their independent values \(m/2\) and \(3m/8+3m(m-1)/4\le 3m^2/4\), by (S49). By Hölder,
\[
    \langle F S\rangle=\langle |S|\rangle
              \ge\langle S^2\rangle^{3/2}/\langle S^4\rangle^{1/2}
              \ge\sqrt{m/6}.
\]
Since \(S\) is supported on the signed carriers, Cauchy–Schwarz with \(\|S\|_2^2=m/2\) proves the claimed \(1/3\).

## 4. Random directions, with a smooth bounded response

Fix a test energy. Expose the \(m\) independent pairs of carrier and phase in a uniform random order, revealing each next index together with its pair. Set \(a=m^{-1/2}\). If \(r\) pairs remain unexposed and the current sum is \(S(x)\) including the factor \(a\), then
\[
  \mathbb E[\mathcal T(D F)\mid\text{past}]=\mathcal T(D\,\psi_r(S)),\qquad
  \psi_r(s)=\mathbb E \psi\left(s+a\sum_{i=1}^r\cos\theta_i\right).
\]
Indeed at any fixed point every new phase shifted by its carrier has the uniform distribution. The derivative bounds of \(\psi\) pass to \(\psi_r\) and the initial conditional expectation is zero by oddness. The interchange of conditional expectation and \(\mathcal T\) follows from (S52).

Denote one step of this Hilbert space martingale by the increment \(Z\). Given the past, \(q\) has the average law of the \(r\) remaining carriers, and \(\theta\) is uniform. Taylor's formula gives
\[
 Z=a\,\mathcal T(b\cos(q\cdot x+\theta))+\mathcal T(f),
       \quad b=D\,\psi_{r-1}'(S),\quad
             \|b\|_\infty\le K,\quad\|f\|_\infty\le K/m .
\]
For the error include the Taylor remainder and the average remainder subtracted in the conditional mean. No dependence of \(b\) on the next index occurs. As \(mt\ge1\), (S52) gives
\[
              \|Z\|\le 2K(A^{30}Y/(mt))^{1/2}.
\]
By (S54) the conditional second moment of the leading term is at most \(A^{100}Y^3 K^2/r\), using domination of the remaining law by \(m/r\) times the total law and the two complex exponentials. Thus a deterministic upper bound on the conditional second moment of \(Z\) is
\[
 V_r=A^{110}Y^3
        \left[\min\left(\frac1r,\frac1{mt}\right)+\frac1{m^2t}\right],
       \qquad \sum_{r=1}^m V_r\le A^{115}Y^4.                       \tag{S58}
\]
Indeed the sum of the minima is at most \(2+\log(1/t)\) by splitting at \(mt\) and integrating \(1/x\). This step prevents a logarithm of cell size or number of carriers in the conclusion.

We give the elementary tail argument. For \(s>0\) use \(f_s(z)=\cosh(s\|z\|)\) on the real Hilbert space. Along any segment from \(z\) to \(z+Z\) the second derivative with segment parameter in \([0,1]\) is bounded above by
\[
                  s^2\|Z\|^2 e^{s\|Z\|} f_s(z).
\]
This follows by differentiation, since the radial Hessian eigenvalue \(s^2\cosh(su)\) dominates the tangential one \(s\sinh(su)/u\), also in the limit at \(u=0\). Take \(s=A^{-60}Y^{-3}\). Then \(s\|Z\|\le1\). Taylor expansion, the zero conditional mean and (S58) bound the conditional expectation of \(f_s\) after this step by its current value times \(\exp(2s^2 V_r)\). Starting at zero and iterating gives \(\mathbb E f_s(\mathcal T(D F))\le e\). Since \(\cosh x\ge e^x/2\), the probability that the norm exceeds \(50Y/s\) is at most \(2e^{-40Y}\). The square of this threshold is below (S53). Taking a union over the \(n+1\le 2\delta^{-2}\) tests proves Theorem 47.

## 5. Gaussian amplitudes with a binary response

Write
\[
             X(g)(x)=\sum_{j}\sqrt{a_j}
                 [g_{j,1}\cos(q_j\cdot x)+g_{j,2}\sin(q_j\cdot x)] .
\]
For a standard real Gaussian vector in \(2m\) coordinates this field has variance 1 at every point. Represent that vector as a sum of independent Gaussians with variances per coordinate \(2^{-1},\ldots,2^{-J}\), then one last independent vector of variance \(2^{-J}\), where \(J=\lceil48Y/\log 2\rceil\le71Y\). This gives the same law by multiplication of the Gaussian characteristic functions. Before each of the first \(J\) steps, write \(S\) for the field already revealed and \(s\) for the remaining variance, initially 1. With \(\xi\) a scalar standard Gaussian let
\[
          h_s(u)=\mathbb E\operatorname{sgn}(u+\sqrt s\,\xi),\qquad
                         |h_s'(u)|\le 1/\sqrt s .
\]
The inequality follows by differentiation of the Gaussian integral. As in §4, the conditional expectation of the target vector is \(\mathcal T(D h_s(S))\), initially zero. Given the past, after the step the vector is the function of a fresh standard Gaussian \(g\)
\[
                     L(g)=\mathcal T(D h_{s/2}(S+\sqrt{s/2}X(g))).
\]
The derivative in direction \(u\) is \(\mathcal T(b X(u))\) for one common real multiplier with \(|b|\le1\), independent of \(u\). This derivative exists in the Hilbert space by (S52), or by Taylor expansion for fixed \(s\). In the Euclidean coordinate basis \(e_i\), the sum of squared derivative norms satisfies
\[
       \sum_i\|\partial_i L(g)\|^2
          =\sum_j a_j\|\mathcal T(b e^{iq_j\cdot x})\|^2
                                     \le A^{100}Y^3=:C .            \tag{S59}
\]
For the equality the cosine and sine images are Hermitian with real inner product. The inequality is (S54). Its uniformity in the envelope allows \(b\) to depend on all the current \(g\)'s.

For integral \(p\ge1\) a function with this derivative bound satisfies
\[
              \mathbb E\|L(g)-\mathbb E L(g)\|^{2p}
                                  \le(\pi/2)^{2p}(2p C)^p .        \tag{S60}
\]
Use an independent copy \(g'\) and Jensen's inequality to replace the inner expectation by \(L(g')\). Connect the two vectors by \(z(\theta)=g\cos\theta+g'\sin\theta\) on \([0,\pi/2]\). At fixed \(\theta\), \(z,z'\) are independent standard Gaussian vectors by orthogonal invariance of their joint density. Integrate the derivative, using Jensen with normalized angle measure. Given \(z\), the squared norm of \(L'(z)z'\) is a nonnegative quadratic form in a standard Gaussian, of trace at most \(C\). Diagonalize it and use convexity of the \(p\)-th power with the normalized eigenvalues as weights. The resulting one-coordinate moment is \((2p-1)(2p-3)\cdots1\le(2p)^p\) by integration by parts. This proves (S60) and needs no concentration theorem.

Choose \(p=\lceil40Y\rceil\). The probability of norm increase in the sense of **norm of the increment** exceeding \(\sqrt{32p C}\) is at most \(4^{-p}\) conditionally at each step. Sum over the \(J\) steps and use the triangle inequality. For the terminal remainder with \(s=2^{-J}\le\delta^{48}\), the squared \(L^2\) error before \(\mathcal T\) has expectation at most \(8\sqrt s\). Indeed at any point \(S\) is normal of variance \(1-s\ge1/2\), independent of the remaining \(\sqrt s\,\xi\). Its density is at most 1. Conditional expectation minimizes mean squared error, so one may compare instead with \(\operatorname{sgn} S\), which can differ only on \(|S|\le\sqrt s|\xi|\), of probability at most \(2\sqrt s\). Integrate in the cell. By (S52), \(t\ge A^{30}Y\delta^2\), the probability that the terminal norm exceeds 1 is at most \(8\delta^{22}\).

Now \((1+J\sqrt{32p C})^2\le A^{300}Y^{20}\). The total failure probability for (S53) is bounded by
\[
                 2\delta^{-2}(71Y\,4^{-40Y}+8\delta^{22})
                                                   \le \delta^{10}.
\]
This proves Theorem 48.

## 6. Data and variants

**Directional lists and laws.** At \(R=2\) a finite rational dictionary satisfying (S47) with an absolute \(K\) can be made as follows. Divide each face of a cube \([-1,1]^3\) into \(M^2\) equal squares with \(M=\lceil100/\delta^2\rceil\), and project the face centres of these squares radially to the radius-2 sphere. Perturb each projected direction by less than \(\delta^2/10\) on the sphere. Each projected point of the generating square lies within \(\delta^2\) of the perturbed centre by the Lipschitz estimate of CURVED C.2. Its projected area is at least \(4(2/M)^2/6\). Thus the number of centres in any ball of radius \(\delta^2\) is at most the area of a spherical cap of chordal radius \(4\delta^2\) divided by this lower bound. For the cap use one of the covered points as its centre and the triangle inequality. Dividing by \(6M^2\) proves (S47) with \(K=10\). The list has \(O(\delta^{-4})\) members. The law in Theorem 47 can sample with replacement from such a list, or sample independently from equal-size disjoint groups in a partition of a list. In the latter case their average law is still the empirical measure.

Take rational perturbations using the formula of DECORRELATION D.5. For Theorem 46 and any initial lattice \(2\pi L\mathbb Z^3=\Lambda\) with integer \(L>0\), take the orders \(d_j\) of \(L q_j\) modulo \(\mathbb Z^3\) pairwise coprime with \(d_j>2N\). In the construction there, include all primes \(\le2N\) in the modulus used in choosing the next rational triple. The denominator is then coprime to all of them and to the previous orders. Avoid the axes so it is nontrivial. A relation in (S49) multiplied by all orders except one forces divisibility of the corresponding coefficient by that remaining order. Hence (S49) holds. One cell for all data has side \(2\pi L\prod_j d_j\) in the fixed units, or \(\sqrt{\lambda_{\rm mid}}L\prod_j d_j\) mid-gap wavelengths. No minimization of the orders or cell size is needed. For the other two theorems a common denominator suffices for the dictionary, and the deterministic background may use that entire cell.

**Simpler deterministic variant.** Under the hypotheses of §1, suppose
\[
                  F(x)=\sum_j c_j e^{i q_j\cdot x}
\]
is real with \(|F|\le1\), and the \(q_j\)'s are distinct modulo \(\Lambda^*\), where \(U,D\) are \(\Lambda\)-periodic. For \(\sum |c_j|^2>0\) use (S47) for the probability weights \(|c_j|^2/\sum |c_i|^2\). Then (S48) holds without (S49). Indeed the orthogonality of (S57) already holds by the distinctness, and \(\sum|c_j|^2\le1\). Apply (S54) directly. This version permits even several spheres or common translates if the weighted distribution is a convex mixture of such laws, since (S54) is uniform in \(v\).

## 7. Tests and limitations

**Numerical.** A plane-wave pilot in [random_gratings.py](scripts/random_gratings.py) used 15 pairs of reciprocal vectors of length 2, a slow cosine, smooth saturation or a binary threshold of a Gaussian field, and \(\delta=.12\). For basis sizes 123 and 257 and seven Bloch parameters the sampled bands overlapped around the target (including the comparison of consecutive sampled intervals with midpoint in \([.8,1.2]\)). This held in the scalar matrices and in a transverse magnetic calculation using Fourier coefficients of the reciprocal permittivity. The grid was \(36^3\). This small example tests the proposal and does not satisfy the many-direction hypotheses in the weak-contrast limit. It gives no certification of band edges. Its normalized scalar profile had measured squared power .133 and .339 respectively on the exact sphere.

**Numerical.** In sphere_average.py the shifted quadratic trace, cap smoothing and the continuous sphere integral are tested in finite positive matrix examples. With 35,000 quadrature directions the spherical average matched the sinc integral within .0002. The normalized off-diagonal error for a cyclic example of character orthogonality was below \(5\cdot10^{-15}\). In binary_gratings.py the projection formulas for (S56) were checked by finite Fourier transforms in up to five variables, along with translation orthogonality, permutation averaging, the sine integral, product bounds and moment estimates. The sign approximation mean squared error times \(\sqrt m\) was about 2.66 in the sampled \(m=1024\) example. In grating_martingale.py the conditional mean, Taylor error, random-order estimate, hyperbolic cosine bound, Gaussian derivative identity and moments, binary remainder, rational approximations and union bounds were tested. The largest ratio to the tested conditional variance envelope was below .35. See also compact_average.py, decorrelation_phase.py and compact_random.py for the underlying comparisons, arithmetic and energy grid.

**Limitations.** Theorem 46's arithmetic condition is substantial and can lead to very large cells. In Theorem 47 the realized directions may be as few as \(\lceil\delta^{-2}\rceil\), but a smooth response and randomness of phases and directions enter the proof. Theorem 48 handles a discontinuous threshold with fixed directions but requires a diffuse enough distribution at angular scale \(\delta^2\), hence at least \(1/(K\delta^4)\) directions counted with multiplicity. None of these assertions bounds all deterministic binary patterns generated from \(\lceil\delta^{-2}\rceil\) equal-length carriers.
