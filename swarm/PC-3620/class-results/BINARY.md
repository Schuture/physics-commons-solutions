# Random binary gratings at the proposed carrier count

**Theorem 50 (proved).** Use the two equations, physical units and assumptions on \(U,D,K,A,Y,R\) from [SPHERES.md](SPHERES.md) §1. Let \(q_j\) be independently drawn from possibly different laws on the common reciprocal lattice, on \(|q|=R\). Use nonnegative weights \(a_j\) summing to 1 with
\[
               a_j\le K\delta^2,\qquad
           \mu=\sum_j a_j\operatorname{law}(q_j)
                              \quad\text{satisfying (S47)} .
\]
In particular the simpler hypothesis on the background is \(\widehat U=0\) at lengths in \([7/4,9\sqrt2/4]\), with arbitrary slow frequencies allowed. For independent standard real Gaussians \(g_j,h_j\), independent of the directions, use
\[
 V(x)=U(x)+D(x)\operatorname{sgn}
                 \sum_j\sqrt{a_j}\,[g_j\cos(q_j\cdot x)+h_j\sin(q_j\cdot x)] .
\]
Then with probability at least \(1-\delta^{10}\), **every gap with centre in \([1,2]\)** satisfies
\[
                            w\le A^{1000}Y^{150}\delta^2.            \tag{B50}
\]
This includes \(m=\lceil\delta^{-2}\rceil\) carriers of equal weight. In Theorem 48 the mass condition was imposed on the realized list, requiring many more carriers.

**Theorem 51 (proved).** Take \(m\ge\lceil\delta^{-2}\rceil,\ a_j=1/m\) and the same assumptions on the independent directions. Take \(\theta_j\) independent uniform phases, independent of the directions. The **same conclusion** holds with the binary grating
\[
           V(x)=U(x)+D(x)\operatorname{sgn}
                         \sum_{j=1}^m\cos(q_j\cdot x+\theta_j).      \tag{B51}
\]
Both results use a single periodic sample on all of space. The sign can have either value at zero. They require **no arithmetic independence and no extra periods** for \(U,D\). It suffices for the average sampling law to have mass at most \(K\delta^4\) in every ball of radius \(\delta^2\). Thus one may sample one direction per angular region from a finely spaced set of directions, with the regions of comparable areas. For example use the rational perturbations of the cube-face lists in SPHERES §6 with mesh \(\delta^2/100\) or smaller. Group the list into \(m\) equally numerous sets, increasing the face grid count to a multiple of \(m\) as needed. No coprimality requirement on the denominators is needed here. With rational frequencies and an integer \(L\) clearing all denominators one may choose \(U,D\) on the same cubic cell of side \(L\sqrt{\lambda_{\rm mid}}\) mid-gap wavelengths.

**Idea.** First prove a trace estimate for the empirical distribution of the sampled carriers that is uniform over all bounded multipliers. A bound on the ordinary maximum eigenvalue could have a logarithmic loss depending on cell volume. We control the trace of the excess over a cutoff instead, using a dimension-free estimate per unit volume. This already gives the Gaussian result. For uniform phases, smooth the binary response by adding random phase shifts with a variance decreasing to zero. At typical phase vectors the gradient of the conditional expectation is, up to a small error, the vector of sines times **one common scalar**. This permits use of the uniform multiplier bound even though the derivative of a threshold is singular. All arguments through §5 are **proved**.

## 1. An empirical quadratic bound

Use the test energies, coordinates and operator \(G\) of §2 of SPHERES. In particular \(A=10^{10}K,\ t=A^{700}Y^{140}\delta^2,\ Y=\log(2/\delta)\). Work in the nontrivial range \(\delta<4A^{-1000}\), \(Y>100,\ t<\delta/1024\). There is nothing to prove if the coarse estimate \(4\delta\) suffices. At each test, in the normalized coordinates with \(q_i'=q_i/\sqrt\lambda\), we claim that except with probability at most \(2000e^{-100Y}/t\),
\[
      \sum_i a_i\|\mathcal T(b e^{iq_i'\cdot x})\|^2
                  \le A^{110}Y^3 \|b\|_\infty^2
                       \quad\text{for every bounded periodic } b .   \tag{B52}
\]
The event is independent of \(b\), which can be chosen after seeing the entire list. It suffices to take the same period cell. Recall the notation \(G^\xi=e^{-i\xi\cdot x}G e^{i\xi\cdot x}\) and \(\tau\) for trace per unit volume.

### Trace inequality for independent summands

On a finite-dimensional space let \(X\) be random with \(0\le X\le I,\ M=\mathbb E X\), and \(B\) a fixed Hermitian matrix. Then
\[
                \mathbb E\,{\rm tr}\exp(B+(X-2M)/10)
                                      \le {\rm tr}\exp B.           \tag{B53}
\]
For a proof put \(Z=(X-2M)/10,\ H=B+sZ,\ f(s)={\rm tr}\exp H,\ g(s)={\rm tr}Z^2\exp H\). Then \(f'(s)={\rm tr}Z\exp H\) and
\[
                          f''(s)\le g(s),\qquad
                           |g'(s)|\le\|Z\|g(s).
\]
Indeed the derivative of the exponential is \(\int_0^1 e^{(1-u)H} Z e^{uH}du\), as follows by expanding both sides in powers (integrate \(u^j(1-u)^k\) by parts). In an eigenbasis of \(H\) with eigenvalues \(d_i\), this multiplies entries by \(c_{ij}=\int_0^1 e^{(1-u)d_i+u d_j}du\le (e^{d_i}+e^{d_j})/2\). For Hermitian \(P\), \(\sum c_{ij}|P_{ij}|^2\le{\rm tr} P^2 e^H\). Use this for \(P=Z\) to get the first inequality. For the second use weighted Cauchy–Schwarz with \(Z^2,Z\), and \(Z^4\le\|Z\|^2 Z^2\).

Thus \(g(s)\le e^{.2s}g(0)\) on \(0\le s\le1\) by \(\|Z\|\le.2\), giving \(f(1)\le f(0)+f'(0)+g(0)\). Since \(\mathbb E Z=-M/10,\ \mathbb E Z^2=(\mathbb E X^2)/100\le M/100\), taking expectation proves (B53). No commutation of the summands is assumed.

### Applying the trace inequality

Use the Fourier ball \(\Pi_5\) of radius 5, containing the supports at both ends of all \(G^{q_i'}\). Each fibre there is finite and \(\tau\Pi_5\le 10\), by the volume of the ball divided by \((2\pi)^3\), even with three components. Put
\[
         X_i=a_i G^{q_i'},\quad S=\sum X_i,\quad M=\mathbb E S .
\]
These are independent summands, positive with norm at most \(a_i/t\le1\). Iterate (B53) on that ball fibre by fibre, adding one term at a time and then integrating. This yields
\[
   \mathbb E\tau\big(\Pi_5 e^{(S-2M)/10}\big)\le10 .
\]
With \(L=1000Y\) define \(Z=(S-2M-L\Pi_5)_+\), the positive part by spectral calculus. Since \((x-L)_+\le10e^{(x-L)/10}\),
\[
                        \mathbb E\tau Z\le100e^{-100Y}.
\]
In particular except with probability \(100e^{-100Y}/t\) or less, we have \(\tau Z\le t\) and \(S\le 2M+L\Pi_5+Z\). Pair with \(bG\bar b\), which is positive. By (S54), \(\tau M bG\bar b\le A^{100}Y^3\|b\|_\infty^2\). The term with \(L\) costs at most \(L A^{30}Y\|b\|_\infty^2\) by (J47) of [COMPACT.md](COMPACT.md), and the term with \(Z\) at most \(\|b\|_\infty^2\) by \(\|G\|\le1/t\). This proves (B52) with the stated slack.

## 2. Gaussian amplitudes

At a given test condition on the directions satisfying (B52). Run §5 of SPHERES, replacing (S54) in (S59) by (B52). The argument is unchanged with \(C=A^{110}Y^3\). In particular, for \(p=\lceil40Y\rceil\), \(J=\lceil48Y/\log2\rceil\), it gives (S53) except with conditional probability \(J4^{-p}+8\delta^{22}\). The probability estimate over all tests in that proof, now including \(2000 e^{-100Y}/t\) per test, is still less than \(\delta^{10}\). This proves Theorem 50.

## 3. Smoothing the phase variables

For Theorem 51 condition on any direction list satisfying (B52) at a fixed test. The only random variables now needed are the phases. Write \(S(z)=\sum_{i=1}^m\cos z_i\) on the phase torus, and set
\[
      \epsilon=\delta^{48},\qquad
      h_s(z)=\mathbb E\operatorname{sgn}
        [ S(z+\sqrt{s}\,g)+\epsilon\sqrt m\,\xi ],
               \qquad 0<s\le 1/64,                                 \tag{B54}
\]
where \(g\) has independent standard Gaussian coordinates and \(\xi\) is a further independent standard Gaussian. We will use the following derivative bound. Call \(z\) good if at least \(m/4\) coordinates have \(|\sin z_i|\ge1/2\). On this set
\[
       \sqrt s\,\partial_i h_s(z)=\frac{b(z)}{\sqrt m}\sin z_i+e_i(z),
          \qquad |b|\le10^{10},\qquad |e_i|\le10^{10}/m .           \tag{B55}
\]
The scalar \(b\) is the same for all \(i\). Everywhere else one may take \(b=0,\ |e_i|\le1\), since differentiating the translated Gaussian density in the \(i\)-th coordinate gives \(|\sqrt s\,\partial_i h_s|\le\mathbb E|g_i|\le1\).

### Density estimates for the other coordinates

For a coordinate with \(|\sin z_i|\ge1/2\) consider \(X_i=\cos(z_i+\sqrt s\,g_i)\). Its law contains a component of mass \(1/10\) uniform on an interval of length \(\sqrt{s}/2\). Indeed on \([-1,1]\) the derivative in \(g_i\) has modulus between \(3\sqrt s/8\) and \(\sqrt s\), and the normal density is at least \(1/5\). Consequently for real \(v\),
\[
       |\mathbb E e^{iv X_i}|\le
               \exp(-10^{-5}\min(s v^2,1)).
\]
For this use \(1-|\sin w/w|\ge .01\min(w^2,1)\), \(w=\sqrt s\,v/4\), which follows from the alternating expansion up to 1, decrease on \([1,2]\) and the bound \(1/2\) beyond 2. This argument concerns \(X_i\) in (B54), unrelated to the matrices of §1.

For any \(i\), the sum of all the other \(X_j\)'s plus \(\epsilon\sqrt m\,\xi\) has a density \(\rho_{-i}\) with
\[
            \|\rho_{-i}\|_\infty\le 10^9/\sqrt{m s},\qquad
            \|\rho_{-i}'\|_\infty\le 10^9/(m s)                     \tag{B56}
\]
at good \(z\). To check this, there remain at least \(m/5\) good coordinates. The characteristic function is bounded by
\[
       e^{-10^{-6}m\min(sv^2,1)} e^{-m\epsilon^2 v^2/2}.
\]
For the two bounds integrate this function times \(1\) and \(|v|\) respectively, dividing by \(2\pi\). Indeed the density is a translated Gaussian averaged over the other variables, so its Fourier formula follows just by Gaussian integration and Fubini, as does the differentiated formula. For \(|v|\le1/\sqrt s\) rescale by \(\sqrt{10^{-6}m s}\). For larger \(v\) the contributions are at most \(2e^{-10^{-6}m}(\epsilon\sqrt m)^{-j}\), \(j=1,2\). Here \(m\ge\delta^{-2}\) and \(e^{-10^{-6}m}\le\delta^{96}\) since \(Y>100\). These estimates imply (B56).

Let \(\rho\) be the density of the full sum with the same Gaussian noise. For each \(i\) it satisfies \(\rho(0)=\mathbb E\rho_{-i}(-X_i)\). Differentiation in \(z_i\) gives
\[
        \partial_i h_s=-2\mathbb E\sin(z_i+\sqrt s\,g_i)
                                             \rho_{-i}(-X_i).
\]
Replace this expected product by the product of expectations. Its error before the factor 2 is at most \(s\|\rho'_{-i}\|_\infty\): use half the expectation of the product of the two differences at independent copies of \(g_i\), and the Lipschitz bounds in \(g_i\). Since \(\mathbb E\sin(z_i+\sqrt s\,g_i)=e^{-s/2}\sin z_i\), this proves (B55) with \(b=-2\sqrt{ms} e^{-s/2}\rho(0)\).

### A typical phase vector at almost every spatial point

Let \(\Theta\) be uniform on the entire phase torus. Put \(z_i(x)=q_i'\cdot x+\Theta_i\). For each fixed \(x\), the probability that \(z(x)\) is bad is at most \(e^{-m/5}\). Indeed a coordinate is good with probability \(2/3\). For their number \(B\), \(\mathbb E 2^{-B}=(2/3)^m\), hence the probability is at most \(2^{m/4}(2/3)^m\). With \(\chi\) the spatial indicator of the bad event, \(\mathbb E\langle\chi\rangle\le e^{-m/5}\). By (B55) and (B52),
\[
     \left\|\sum_{i=1}^m
      \|\mathcal T(D\,\sqrt s\,\partial_i h_s(z(\cdot)))\|^2
                      \right\|_{L^p(\Theta)}
                  \le A^{120}Y^3,\qquad p=\lceil40Y\rceil .         \tag{B57}
\]
To see this, the leading part uses (B52) with \(b\) there equal to \(D(x)b(z(x))\) and weights \(1/m\). The sine image has squared norm at most that of the corresponding complex exponential times the same real multiplier, since the cosine and sine images are Hermitian with real inner product. Each fixed phase contributes only a scalar of modulus one to the complex exponential image. For the errors use (S52) and \(\sum |e_i|^2\le 10^{20}/m +m\chi\). The \(L^p\) bound for their sum of squared norms is at most
\[
              A^{30}Y t^{-1}(10^{20}/m+m e^{-m/(5p)}).
\]
Use \(mt\ge1\), \(m e^{-m/(5p)}\le1/m\) since \(m\ge e^{2Y}/4\), and the squared sum inequality. This proves (B57). Only a probability estimate at a single spatial point was needed. No number of spatial grid points occurs.

## 4. From the smoothed responses to the binary sample

Start with independent uniform phases \(\Theta^{(0)}\). Put \(s_0=1/64,\ s_j=s_0\,2^{-j}\) and add at step \(j\) an independent Gaussian vector with covariance \(s_j I\) to the phases for
\(1\le j\le J=\lceil160Y/\log 2\rceil\). Use the resulting \(\Theta^{(J)}\) as the phase vector for (B51). It has exactly the required uniform law. Define
\[
       L_j=\mathcal T\left(D h_{s_j}
                   ((q_i'\cdot x+\Theta_i^{(j)})_{i=1}^m)\right).
\]
As \(2s_j=s_{j-1}\), the conditional mean of \(L_j\) given the past is \(L_{j-1}\). Also \(\mathbb E L_0=0\) by simultaneous shift by \(\pi\). This martingale uses the same \(\epsilon\) at every step, including the initial one.

We record how to use (S60) of SPHERES with an averaged derivative estimate. For any of these increments, express the next random input as a standard Gaussian vector. In the initial step from zero take \(\Theta_i^{(0)}=2\pi\Phi(g_i)\) where \(\Phi\) is the cumulative distribution function of a standard Gaussian. These are independent uniform angles by the inverse distribution identity, and the derivatives in \(g_i\) are bounded by 3. In later steps the derivatives with respect to the fresh Gaussians include exactly the factor \(\sqrt{s_j}\). In the proof of (S60), at fixed rotation angle and given the past, the rotated Gaussian is still standard and independent of its derivative in that angle. Thus one may replace \(C\) in (S60) by
\[
           \left\|\sum_i\|\partial_{g_i} L_j\|^2\right\|_{L^p},
\]
where this outer norm now averages also the past. In detail the bound on a \(2p\)-th moment before integration in the angle and the past uses \((2p)^p\) times the \(p\)-th power of the sum of squared norms. The rotated vector has the same law at every angle, so integration gives the asserted replacement. In each case the phase vector including the past is uniform. By (B57) the replacement constant is at most \(C=A^{125}Y^3\), using \(9/s_0=576\) as extra factor in the initial case. It follows that every increment, including the first, has probability at most \(4^{-p}\) of exceeding \(\sqrt{32pC}\) in norm.

For the terminal error one can interpret \(h_{s_J}\) as conditional expectation with a further Gaussian shift and scalar noise as in (B54). At a fixed point let
\[
  B=m^{-1/2}S(z),\qquad
  B'=m^{-1/2}S(z+\sqrt{s_J}\,g)+\epsilon\xi,\quad
               z_i=q_i'\cdot x+\Theta_i^{(J)} .
\]
The mean square of \(B'-B\) is \(1-e^{-s_J/2}+\epsilon^2\le s_J+\epsilon^2\) by independence and uniform phases. We need only
\[
                       \Pr(|B|\le\delta^{40})\le100\delta^{40}.     \tag{B58}
\]
For completeness, the cosine of a uniform phase has density \(1/(\pi\sqrt{1-x^2})\) on \((-1,1)\), thus contains mass at least \(1/4\) uniform on \([-1/2,1/2]\). As in the characteristic function argument of §3, the characteristic function of \(B\) is bounded by \(\exp(-10^{-3}\min(v^2,m))\). Here one uses \(1-|\sin w/w|\ge .1\min(w^2,1)\), by the same expansion and monotonicity as there. For \(u=\delta^{40}\), integrate against the triangular probability density \(u(1-u|v|)_+\). This expectation of the squared sinc is at least \(\Pr(|B|\le u)(\sin(.5)/.5)^2\), and at most
\[
                     u\sqrt{1000\pi} + e^{-.001m}
\]
by splitting at \(|v|=\sqrt m\). This proves (B58).

Outside \(|B|\le u\) the two signs can differ only on \(|B'-B|\ge u\). By the second moment bound, (B58), and Jensen applied to the conditional average, the expected squared cell error in replacing \(\operatorname{sgn}B\) by \(h_{s_J}(z)\) is at most \(10^3\delta^{40}\), using \(s_J\le\delta^{160}\), \(\epsilon=\delta^{48}\). After multiplication by \(D\) and application of \(\mathcal T\), (S52) shows that the probability of norm error above 1 is at most \(10^3\delta^{38}\).

## 5. Conclusion and scope

The square of \(1+(J+1)\sqrt{32pC}\) is below \(A^{300}Y^{20}\), so (S53) holds simultaneously outside a set of probability at most
\[
       2\delta^{-2}\left[2000e^{-100Y}/t+
                    (J+1)4^{-p}+10^3\delta^{38}\right]\le\delta^{10}.
\]
Here (B52) is the only condition on the directions used in §§3–4. The union bound uses the distribution at each fixed test. The Gaussian representation need not be chosen independently for different tests, since the final phases have their prescribed joint law in each case. Thus (S51) proves (B50) for (B51).

The thresholds are compatible with substantial power on the exact carrier sphere. For example take \(D\) constant, \(R=2\), and the distinct carriers on one open hemisphere from \(m\) disjoint angular regions of equal sampling mass, available by restricting and refining the dictionary of SPHERES §6. Use a sufficiently large absolute \(K\). For a fixed such list and \(B\) as in §4, \(\|B\|_2^2=1/2\) by Fourier orthogonality, and
\[
             \mathbb E_\Theta\langle |B|\rangle\ge1/\sqrt6
\]
by the same independent moment calculation as in SPHERES §3 at each point. The squared power of the binary term on the signed carriers is at least \(2\langle |B|\rangle^2\) by Cauchy–Schwarz against \(B\). Its phase expectation is at least \(1/3\), so the event that it is at least \(1/6\) has probability at least \(1/5\) since it never exceeds 1. This event intersects the stated high-probability upper bound for every \(\delta\) in the range. For instance one can add a deterministic slow profile of modulus at most \(1/4\), use \(D=1/4\), and add offset \(1/2\) in Maxwell. These are examples of the hypotheses and the power distribution at energy 1.

**Limitations.** These estimates concern random phases or Gaussian amplitudes and independent sampling, even when done in prescribed separate regions. The directions can be drawn from any finite suitable set of reciprocal points. Deterministically chosen lists need not satisfy the empirical inequality (B52). Arbitrary optimization over phases is not included here. [Theorem 49](PERMUTATIONS.md) gives such an option with a different sampling hypothesis and an integer-relation condition. No complete gap is inferred from any of the probability bounds.

## 6. Tests

**Numerical.** The plane-wave test of [SPHERES §7](SPHERES.md) includes random binary gratings. In random_weights.py the trace derivatives in (B53) agreed with finite differences within \(5\cdot10^{-12}\) for the reported derivative. The largest tested ratio for its trace inequality was below .997. Initial examples had zero excess above the doubled mean plus the tested cut. Adding a low-rank part produced nonzero excess also, testing the bound for adaptive multipliers in (B52).

**Numerical.** In phase_noise.py the derivative and density estimates were tested by Gaussian quadrature and direct integration of the characteristic functions. The largest tested \(m\) times the covariance correction in the unscaled derivative was below .017. For the finite difference of the expected sign, substituting the first positive-frequency sample at frequency zero originally gave a discrepancy above \(10^{-5}\). Using the analytic value there, the maximum sampled relative discrepancy was below \(8\cdot10^{-10}\). Small tests include rare phases, the expression as a common real multiplier plus an error, the terminal error and the bound (B58). Other needed tests are in grating_martingale.py and sphere_average.py.
