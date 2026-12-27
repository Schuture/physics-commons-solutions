# Directed transmission in an ordinary packing, up to Rayleigh distance

**Theorem V (proved).** Use the full lossless vector Maxwell model [(1)](localization.md) in the unmodulated packing of [Theorem X](rayleigh.md), or its general local Poisson-factor laws. In particular the following applies to identical nonoverlapping balls of radius $1/8$ with permittivity $1+\delta$ in air, using Poisson proposals of intensity eight and retaining just those with no other proposal within $1/4$. This packing has no lattice or high-order template. Use length and time as in X. Fix $M<\infty$ with $0<\delta\le M-1$ and $0<f\le F_*$ with $F_*<\infty$. Put
$$
  N_0=2+\delta^{-1}+f+f^{-1},\qquad
  r=\delta^2 f^3,\qquad
  L_{\rm R}=\frac1{fr}=\frac1{\delta^2 f^4}.
$$

Given $0<\epsilon<1/10$, there are constants $C_1,C_2<\infty$, $c>0$ such that, for sufficiently large $N_0$, there is a deterministic speed $v\in[1/(2\sqrt{2M}),1]$ with the following property. For **each** distance
$$
        C_1/f\le R_*\le c L_{\rm R},\quad
        s=(fR_*)^{-1/2},\quad
        I=(f(1-s),f(1+s)),\quad w=C_2\sqrt{R_*/f},
$$
take source and receiver balls $X,Y$ of radius $w$ about zero and $R_* e_1$. We can require $w\le\epsilon R_*$. Write $t=R_*/v$. There is a deterministic compact, smooth, divergence-free unit magnetic input $h$ in $X$, complex-valued, such that with probability at least $1-\epsilon$,
$$
 \begin{split}
    \|Y e^{2\pi i t T} 1_I(T)(h,0)\|_W &\ge 2^{-1/2}-\epsilon,\\
    \|Y e^{2\pi i t T} 1_I(T)X\|_{W\to W} &\ge 1-\epsilon .           \tag{V19}
 \end{split}
$$
Here and below the symbol for a region also denotes multiplication by its indicator. The second assertion uses a locally prepared source, which may depend on the medium. The first bound approaches the maximum from magnetic data on a single sign of frequency. In particular the comparison uses the total unfiltered input energy. The probability assertion is for each requested distance, without simultaneous quantification across distances. The direction can be prescribed arbitrarily for the isotropic packing by rotation.

This covers low frequency at fixed finite contrast and weak disorder at any fixed positive frequency. It gives a propagation distance of Rayleigh order, **without a logarithmic loss** for these preparations. We do not identify that distance with a scattering or transport mean free path. In particular nothing here rules out eventual localization at a larger scale. See [response lemma (V2)](response.md) for the probabilistic estimate and [small-case calculations](../code/pulse.py) with [output](../data/pulse.log).

## 1. A dispersion relation on the axis

Use the torus of the response lemma and all notation in (V1), including the continuous extension of $J$ from Section 2 there. We write $D_\nu,J_\nu$ when showing the auxiliary frequency. In this appendix $C$ in field equations is curl divided by $2\pi$, with symbol $C(k)u=i k\times u$. Unsubscripted constants in inequalities may change between uses.

At $k_0=-n f e_1$ choose
$$
                n^2=1+J_{f,22}(k_0),
                  \qquad 1\le n\le\sqrt{1+2\delta}.
$$
Such a choice exists by continuity and (X6). Use the smallest if needed. Signed permutations imply that $J_\nu$ along this axis is diagonal with its last two entries equal. Each of those entries is even in each transverse component, and the $23$ entry is odd in each of them. Thus the transverse block of $D_f$ vanishes at $k_0$, and both of its first transverse derivatives there vanish as well.

Put
$$
       v=\frac{\partial_{k_1}D_{\nu,22}(k_0)}
                    {\partial_\nu D_{\nu,22}(k_0)}
                      \bigg|_{\nu=f}.                               \tag{V20}
$$
The denominator is $-2n^2/f-\partial_\nu J_{\nu,22}$ there. The derivative of $G_\nu$ in $\nu$ is nonnegative and bounded by $C/(A^2 f)$, because the cutoff stays fixed. The derivative of $J_\nu$ is the expected compression of $K_k(\partial_\nu G_{\nu,k})K_k$. It is therefore nonnegative with norm at most $C\delta^2/(A^2 f)$. The numerator is $-2n/f-\partial_{k_1}J_{f,22}$. The same formula for the spatial derivative gives
$$
     |\partial_{k_1}J_{f,22}(k_0)|
         \le C_q\,2\delta J_{f,22}(k_0)/(A f)
$$
by $K_k^2\le2\delta K_k$ and (X6)–(X8). For $A$ fixed sufficiently large this is at most $2n(n-1)/f$, since $J_{f,22}(k_0)=(n-1)(n+1)$, and also at most $n/(2f)$. This proves the stated bounds on $v$ after increasing $A$ if needed.

For $|k-k_0|\le b f s$, $0<b<1/8$, use
$$
                 \nu(k)=f-v(k_1-k_{0,1}).
$$
In particular $|\nu-f|\le b f s$, and we take $s\le1/4$. At this frequency and momentum write $D=D_\nu(k)$, and set
$$
      p(k)=\frac1n\left(e_2-\frac{D_{12}}{D_{11}}e_1\right).
$$
For small $b$, $D_{11}\le-1/2$ and $|D_{12}|\le C b s$. The plane block has norm $\le C b^2 s^2$ by Taylor expansion from the degeneracy, the derivative cancellations above and (V20). We use the second derivative bounds in Section 2 of the response lemma, including the mixed derivatives. Consequently
$$
     \|D p(k)\|\le C b^2 s^2,\qquad
     \| i C(k) p(k)/\nu(k)-e_3\|\le C b s .                           \tag{V21}
$$
The second formula uses $-k_0\times(e_2/n)=f e_3$. The longitudinal correction in the first formula removes an error of **first order** in $b s$. These choices were made using only deterministic data.

## 2. Turning the mean inverse into a field

Use any grid $k$ as in Section 1, with $\nu=\nu(k)$ and $\eta=s^2$. Since $R_*\le c/(fr)$ we have $\eta\ge r/c$, so (V2) applies for $c\le1/K_1$. Use $u_0$ for the plane wave at $k$ with vector $p(k)$, in the orthonormal Fourier basis. In this step $R$ denotes the inverse of (V2). Define
$$
      u=-i\eta R u_0,\qquad
      (D-V)u=i\eta (u-u_0),\qquad
      \mathbb E\|u-u_0\|^2\le C(b^4+c).                              \tag{V22}
$$
Indeed, for a Hermitian matrix $D-V$, the squared error equals
$\|u_0\|^2-\eta\operatorname{Im}\langle u_0,Ru_0\rangle$.
Using $R_0$ instead gives at most $\|Du_0\|^2/\eta^2$ by the spectral theorem. The expectation differs from this by at most $C r/\eta$ by (V2). This proves (V22) without assuming that the plane wave itself has small residual in the random material.

On this **actual torus with its full Maxwell field space** take
$$
                   E=U\sqrt a\,u,\qquad H=i C E/\nu .
$$
Since $C G_\nu/\nu$ and $C^2 G_\nu/\nu^2$ are bounded multipliers, both fields belong to the curl domain. Direct multiplication gives the exact identity
$$
       (Z_\nu-B) E
         = (Z_\nu-aK)\sqrt a\,u
         = \sqrt a (D-V)u .                                         \tag{V23}
$$
Here $Z_\nu G_\nu=Q I$, $U=I+G_\nu K$ and $B U=K$. In particular if $T_L$ is the full Maxwell operator on this torus, then
$$
 \begin{split}
  \|(T_L-\nu)(H,E)\|_W &\le \nu\eta\,\|u-u_0\|,\\
  \|H-h_k\|&\le C_A\|u-u_0\|+C_A b s+C\delta/A ,
 \end{split}                                                        \tag{V24}
$$
where $h_k$ is the plane wave with vector $e_3$ of norm one. For the first relation the magnetic equation holds exactly and the electric pencil residual is $\nu(Z_\nu-B)E$, with $W\ge I$. For the second use $\|C\sqrt a/\nu\|\le 4A$, (V21) and $\|C G_\nu/\nu\|\le C/A$. The last inequality holds because $C P=0$ and the remaining part has multiplier bounded by $C\nu/|k|$ on the high support. Also $\|u\|\le\|u_0\|$ and $\|K\|\le2\delta$. Thus the last constant is independent of the cutoff scale $A$ for $A$ sufficiently large. This is where preparation by a magnetic source is helpful. No small norm for the **longitudinal electric** correction was assumed.


## 3. Smooth filtering and superposition

Fix a real smooth $\phi$ with $0\le\phi\le1$, supported in $(-1,1)$ and identically one on $[-1/2,1/2]$. Put
$$
 \phi_+(\lambda)=\phi((\lambda-f)/(fs)),\quad
 \phi_-(\lambda)=\phi_+(-\lambda),\quad D_* = 1-\phi_+-\phi_- .
$$
These have $0\le D_*\le1$. To track the errors, let $\alpha>0$ be an arbitrarily small desired accuracy in the following mean-square norm bounds. On the torus put $m_k=(h_k,0)$. Uniformly over the indicated grid frequencies,
$$
 \begin{split}
   (\mathbb E\|D_*(T_L)m_k\|_W^2)^{1/2} &\le\alpha,\\
   \left(\mathbb E\|
     (e^{2\pi i t T_L}-e^{2\pi i t\nu(k)})\phi_+(T_L)m_k\|_W^2
                         \right)^{1/2}&\le\alpha.                    \tag{V25}
 \end{split}
$$
In fact $(H,-E)$ has the same residual bound as (V24) at $-\nu$. The average of these two trial pairs is $(H,0)$, close to $m_k$ as indicated there. For the first line apply $D_*$ to each trial pair. It vanishes at distance less than $fs/4$ from the respective frequency, hence costs at most $4\nu\eta\,\|u-u_0\|/(fs)$. For the second line the negative trial pair costs at most $2\nu\eta\,\|u-u_0\|/f$ by the separation from the positive filter. For the positive trial pair bound the phase error by $2\pi t$ times the frequency residual using the scalar spectral theorem. Since $t\le 2\sqrt{2M}R_*$ and $R_* f\eta=1$, the combined root mean square error is bounded by $C\delta/A+C_A(b+\sqrt c)$ by (V22)–(V24). Choose $A$ large enough first, then $b,c$ small enough for (V25), taking the sufficiently-large-$N$ threshold after these choices.

Let $\mathcal L_t$ act by the affine phase $e^{2\pi i t\nu(k)}$ at every momentum, using the same affine expression even far from the carrier. It is translation by $v t e_1$ times a constant phase. For any deterministic unit magnetic input $m$ with a sum of squares of coefficients outside the family of $m_k$ in (V25) at most $\beta^2$, we have
$$
 \begin{split}
  \big(\mathbb E\|D_*(T_L)m\|_W^2\big)^{1/2}&\le\alpha+\beta,\\
  \big(\mathbb E\|
       e^{2\pi i t T_L}\phi_+(T_L)m-\phi_+(T_L)\mathcal L_t m
                         \|_W^2\big)^{1/2}&\le\alpha+2\beta .          \tag{V26}
 \end{split}
$$
Indeed the expected energy inner products of the errors at different momenta vanish. Translating the entire realization and the fields is an isometry between the corresponding energy spaces, preserves the law, and gives the two different characters at the two momenta. This applies separately to each error operator, since $\mathcal L_t$ commutes with translations. The remaining part of $m$ costs at most the indicated factor times $\beta$ by contraction on magnetic inputs. We do not require any joint choice of quasimodes over the continuum of frequencies in a single realization.

Here is an input meeting these requirements. Use any smooth scalar bump $g$ of $L^2$ norm one supported in the unit ball. Set $w_0=B_0/(fs)$ with $B_0$ a large constant and take
$$
    G(x)= w_0^{-3/2}g(x/w_0)e^{2\pi i k_0\cdot x},\qquad
    h_{\rm pre}= -\frac1{2\pi i n f}\operatorname{curl}(G e_2),
       \qquad h=h_{\rm pre}/\|h_{\rm pre}\|.
$$
This gives compact divergence-free magnetic data in both the physical sample and the torus, using the same formula. In the torus Fourier series,
$$
     \sum_k |k-k_0|^2 |\widehat G(k)|^2
                     =\|\nabla g\|_2^2/(2\pi w_0)^2 ,
$$
by the differentiated carrier, regardless of whether $k_0$ is a grid point. Thus the norm outside $|k-k_0|\le b f s$ is $\le C/(b B_0)$. Also $\|h_{\rm pre}-G e_3\|\le C/(fw_0)$. These estimates give (V26) for $m=(h,0)$ with $\beta$ arbitrarily small by increasing $B_0$ after $b$ has been fixed.

## 4. Transfer from the torus and control of preparation

We include the finite speed argument because the material need have no spatial regularity. For positive scalar $e\ge1$, with the energy norm of (1), the maximum speed for $e^{2\pi i tT}$ is at most one. For a smooth nondecreasing ramp $q$ into $[0,1]$ zero on the negative half-line, use the time-dependent multiplier
$$
                 \zeta(t,x)=q(\operatorname{dist}(x,S)-t)
$$
for $t\ge0$, with $S$ the initial closed support. For domain data, differentiate $\langle\Psi(t),\zeta(t)\Psi(t)\rangle_W$. The time derivative of the multiplier contributes $-\int q'|\Psi|_W^2$. The other terms combine into the curl commutator, bounded by $\int|\nabla\zeta|\,|\Psi|_W^2$ since $2|E||H|\le e|E|^2+|H|^2$. The distance is Lipschitz with weak derivative of norm at most one, so this expectation is nonincreasing and was zero initially. One can also use smoothed distance functions from below and pass to the limit. Negative times use the same bound. The proof works on a torus using periodic distance. Domain approximation by smoothing with arbitrarily small support enlargement gives the assertion on all data. If two media agree on an open neighborhood of the resulting support throughout a bounded time interval, the compact waveform inside solves both equations. Uniqueness follows by multiplying by the inverse group, first on the domain. In particular an interior solution can be placed on a torus when its support stays strictly inside the period box.

The torus inputs are the periodization of the Poisson inputs inside its centered cube. Hence the material agrees with that on space at distance greater than one from its boundary. Fourier inversion expresses $\phi_\pm(T)$ as integrals of the propagator with integrable scalar coefficients of uniformly bounded $L^1$ norm. Outside $|u|\le D_0/(fs)$ in the time variable their $L^1$ norm is arbitrarily small, say $\le\alpha$, by increasing fixed $D_0$ since the rescaled transform is that of the fixed smooth function. In the first term of the second line of (V26) these times are shifted by $t$. Because
$$
        L=N^{10},\qquad R_*\lesssim1/(fr)\lesssim N^6,
         \qquad (fs)^{-1}\le R_* ,
$$
all retained waves in (V26) stay in a common interior region when $N$ is large enough. Place the truncated-time integrals in both spaces. Their norms and differences are identical by finite speed. The omitted terms cost at most the sum of their tail norms in each space. Thus (V26) holds in infinite space with $T$ in place of $T_L$ and extra errors $\le 4\alpha$ in each bound.

In addition both $\phi_+(T)m$ and $\phi_+(T)\mathcal L_t m$ have norms outside their respective balls $X,Y$ at most $\alpha$ by the same truncation, with $C_2=B_0+D_0+1$. Finally fix $C_1$ sufficiently large for $s\le1/4$ and $C_2 s\le\epsilon$. This ordering of constants leaves a nonempty distance range as $N_0\to\infty$.

## 5. Energy at the receiver

Take $\alpha,\beta$ sufficiently small, for example each below $\epsilon^3/10^4$. By Markov and a union bound, except on an event of probability $\le\epsilon$, the norms in the infinite-space (V26) are each below $\epsilon/100$. Put $P_I=1_I(T)$ and $\eta_0=\epsilon/100$. Since $m$ is magnetic, changing the sign of the electric field fixes $m$ and conjugates $T$ to $-T$. The two smooth filters have disjoint support, so
$$
       \|\phi_+(T)m\|_W\ge (1-\eta_0)/\sqrt2,\quad
       \|P_I m\|_W\le 1/\sqrt2,\qquad
       \|P_I m-\phi_+(T)m\|_W\le\eta_0.
$$
The last estimate uses $P_I D_*(T)$. The output of the smooth positive filter has norm outside $Y$ at time $t$ at most $\eta_0+\alpha$ by comparison to the translated and then filtered input in (V26). These bounds imply the first assertion of (V19). For the second use $X\phi_+(T)m$ as a trial. Its norm is at most $\|\phi_+(T)m\|_W$ and the portion removed has norm $\le\alpha$. Applying $P_I$ and propagating, we retain norm at least $\|\phi_+(T)m\|_W-\eta_0-2\alpha$ in $Y$. Dividing proves (V19). If desired the first preparation step can be realized up to arbitrarily small additional error by truncating the filter in time as above. The exact output after the positive band projection satisfies both Maxwell divergence constraints.

