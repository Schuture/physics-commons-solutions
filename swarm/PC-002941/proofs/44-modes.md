# 44. Weak-contrast graph estimates and resulting signals

**Proved.** We finish the weak-contrast theorem (43.1), and specify both the moving frames and the phases of the limiting coherent fields.

## 44.1 The compensated expansion and reciprocal translations

Use $R=r_S(D+p)$ where $S$ solves (43.9), and $\Sigma=\Gamma S$. We claim
$$
            \Gamma\|G_p(z)-r_S(p)\|\to0                       \tag{44.1}
$$
for the full constant compression in Sections 16 and 19, with the complex energies in Section 43.3.

Use (17.4) with matrix columns and $W$ of (43.3), as in Section 23.2. Every centered insertion now has the factor $\lambda^2$ in place of the small parameter $t$ of that expansion. At order $l$, (17.7)–(17.9) apply as proved there, entrywise. To verify the hypotheses for the Fourier operations, at fixed small $\epsilon$ and fixed order the intermediate edge multipliers including the cutoffs have smooth compact support. The plane matrix elements of each anchored piece and all their fixed momentum derivatives are bounded by (43.4) with arbitrarily many spare moments. Thus the integrations by parts and relative sums there apply. The matrix ordering, adjoint rule and choice of output cells are exactly those of Section 23.2, now with nonmoving unit cells. The cumulant bounds are those of Section 43.1. The resulting net-momentum constraints are
$$
                \sum_{i\in B'} (q_{i-1}-q_i)=0
                    \pmod{2\pi\mathbb Z^d}.                  \tag{44.2}
$$

We detail the effect of this change. Regard edge momenta as lying on the torus represented by $[-\pi,\pi)^d$, with the factors evaluated at the chosen representatives in the cutoff ball, zero near the faces. The common translations in Section 17.3 give exactly torus delta functions in (44.2). Free variables are integrated against normalized torus measure. Given the non-tree variables there is exactly one assignment on a tree, by successive leaves, with unit measure Jacobian by translations and reflection. Hence no multiplicative count of reciprocal choices is required. Phase factors are independent of representatives modulo the reciprocal lattice as used for common shifts in (17.7).

For a two-position block of consecutive insertions on the same side, (44.2) implies exact equality of the exterior momenta since $2L<2\pi$. Thus the block equals precisely the replacement $\Sigma$ in (43.9), including the factor $\lambda^4=\Gamma$ and the two exterior cutoffs. This gives all the same exclusions as in Section 17.4. Arbitrary two-position blocks have a uniform bound on the factor (17.7) by the order-two case of (16.10), proved in Section 43.1, without any need for pointwise momentum equality.

In (18.1)–(18.2) take
$$
          b(q)=\eta\|r_S(q)\|\mathbf1_{\{|q|\le L\}},\quad
          v=\eta,\quad \mathscr L=1+|\log\epsilon|.
$$
The $L^1,L^2$ and radial bounds follow from Section 43.3. In (18.2) use an annulus of width $\sqrt\epsilon$ about radius $t$ with $t$ fixed. Off it $b(q)\le C\eta/\sqrt\epsilon$, since the real displacement is $O(\epsilon)$. On it the product angular measure is $O(\epsilon^{1/8})$ by the cap argument there after dividing radii by $t$. This gives (18.2) with $\epsilon^{1/16}$, absorbing logarithms. It also gives the four-factor version with $\epsilon^{1/32}$. For the torus argument $a\pm q\pm q'$ use the same estimates, summing over a bounded number of translates of the cutoff ball for that factor, with $a$ in the fundamental cube. In the four-factor estimate one can simply integrate one more variable on the torus using the uniform offset bound.

All of Section 18.2 is combinatorial and unchanged. In Section 18.3 each net flow and bundle integration is now on the torus, with translation and reflection preserving Haar probability. Thus (18.6) holds with $\epsilon^{J/32}$ and the new $v,\mathscr L$. The power identity is
$$
                (\epsilon^2/\eta)^l\,v^{l-V_0}
                         =h^{-l/2}v^{(l-2V_0)/2}.
$$
Since $v^{1/2}=\sqrt h\,\epsilon^2\le\epsilon$ for fixed $h$ and small enough $\epsilon$, summation exactly as after (18.7) gives (17.5) with $\epsilon$ in place of $\kappa$ and some $c_1>0$. This applies to orders up to any fixed multiple of $|\log\epsilon|$. Applying the matrix version of (17.6) in Section 23.2 with $\|W\|=O(\epsilon^2)$ and $\|\Sigma\|=O(\Gamma)$ leaves a residual $o(1)$ by taking that multiple large, since $\epsilon^2/\Gamma=\epsilon^{-2}$. The exact inverse bounds of Section 43.1 and its $O(\epsilon)$ replacement error prove (44.1).

## 44.2 The dispersion centers

Work at the fixed $p$. In the vector case take the transverse Schur complement $D(E,\lambda)$ of
$$
                        A_E(p)-\mu(p,E)
$$
by eliminating the line along $p$, whose diagonal block is uniformly invertible near $(t^2,0)$. In the scalar case take the displayed expression. Thus $D$ is analytic, Hermitian for real parameters, and
$$
     D(E,\lambda)=(t^2-m^2 E)\mathbf1+O(\epsilon^2),\qquad
     \partial_E D=-\mathbf1+O(\epsilon)                      \tag{44.3}
$$
locally. Define $\bar E(\lambda)$ by $\operatorname{tr}D(\bar E,\lambda)=0$ near $t^2$, and set $D_0(\lambda)=D(\bar E,\lambda)$. The root is real analytic by the simple derivative (or contraction in a small complex disk using (44.3)). For any real $E=t^2+O(\epsilon)$, $z=E+\Gamma\zeta$ with $|\operatorname{Re}\zeta|<1$ and $h_0<\operatorname{Im}\zeta<2h_0$, (43.6), (43.9) and (44.1) imply
$$
       \Gamma G_p^\perp(z)=
           [D(E,\lambda)/\Gamma-\zeta\mathbf1-S_p]^{-1}
                             +o(1).                          \tag{44.4}
$$
Indeed the Schur complement of the inverse denominator in $r_S$ changes by $-\Gamma(\zeta\mathbf1+S_p)+o(\Gamma)$, since the cross blocks are $O(\epsilon^2)$ before the perturbation. Both scaled inverses are bounded by the damping estimates, so the $o(1)$ error follows. We use the same notation for the constant compression restricted to $T(p)$ as in Section 38.

There are just two cases.

1. **One scaled center.** If $D_0=O(\epsilon^4)$, including every one-polarization problem, put
$$
       M=[\lambda^4]D_0,\qquad H=M-\operatorname{Re}S_p,\qquad
       B_*=H-i C(p).
$$
Here and below real and imaginary parts of matrices are Hermitian parts. With $E=\bar E$ the right side of (44.4) tends to $(B_*-\zeta\mathbf1)^{-1}$.
2. **Separated centers.** Otherwise the input space has dimension two, and $D_0$ is traceless with eigenvalues $\pm r(\lambda)$ where $r/\Gamma\to\infty$. Indeed the first nonzero Taylor term has degree two or three and is a nonzero traceless Hermitian matrix. Take an orthonormal eigenbasis $e_j$ of this **Taylor coefficient**, and let $E_j(\lambda)$ be the nearby energy where the eigenvalue issuing from the corresponding branch at $\bar E$ vanishes. This means to continue the ordered eigenvalue whose projection at $\bar E$ tends to $e_j e_j^*$, sorting for each sign of $\lambda$ separately. By (44.3) the ordered eigenvalues decrease at speed $1+O(\epsilon)$ in difference quotients, giving unique roots at distances $r(1+O(\epsilon))$ from $\bar E$. Over these distances $D$ changes by a scalar plus $O(\epsilon r)$ by integration of (44.3). Hence the gap remains $2r+O(\epsilon r)$ and the projections differ from the projections at $\bar E$ by $O(\epsilon)$, as follows by dividing the two-by-two spectral projection formula by the gap. At $E=E_j$, (44.4) therefore tends to
$$
       \frac{e_j e_j^*}{-\zeta-e_j^*S_p e_j}
$$
by eliminating the other channel whose real diagonal tends in absolute value to infinity. The formula applies to either sign of $\lambda$.

## 44.3 From resolvents to time signals

Take $s=2t T/\Gamma$. In case 1 the full matrix limit is
$$
  e^{is\sqrt{\bar E}}\mathcal A_p(s)\longrightarrow
       \begin{cases}
         e^{-i T B_*}&T\ge0,\\
         (e^{i T B_*})^*&T<0.
       \end{cases}                                             \tag{44.5}
$$
In case 2 the corresponding columns satisfy
$$
  e^{is\sqrt{E_j}}\mathcal A_p(s)e_j
       =\exp\!\left(iT e_j^*\operatorname{Re} S_p\,e_j
                        -|T| e_j^* C(p)e_j\right)e_j+o(1).
                                                               \tag{44.6}
$$
To prove this use the weighted spectral measures as in (23.9), replacing $\kappa$ by $t$ and using the same identity in the scalar case. The spectral variable in that formula is the actual energy. On compact sets of the new variable $x=(\text{energy}-E)/\Gamma$ its ratio to $t^2$ tends uniformly to one. Thus the vague limits of the signal measures are the same as those of the scaled propagator measures. They are identified by (44.4) using analyticity upstairs, adjoint symmetry downstairs and the Poisson kernel as in Section 23.3.

In case 1 the limiting density in $x$ is
$$
             \frac1\pi (B_*-x)^{-*}\, C(p)\,(B_*-x)^{-1},
                                                               \tag{44.7}
$$
by the boundary imaginary part. The notation $^{-*}$ means inverse adjoint. Its Fourier transform is the right side of (44.5). Indeed the density is $1/(2\pi i)$ times the difference of the inverse and its adjoint. At $T>0$ close the Fourier integral below, where all eigenvalues of $B_*$ lie by $C(p)>0$. The difference is $O(|x|^{-2})$ on large semicircles and the matrix contour integral of the inverse gives $e^{-iT B_*}$ by the power series and a large circle. At zero use continuity, giving identity for the total mass. At $T<0$ take adjoints. In case 2 one gets the scalar Cauchy law in the specified column with the indicated center and width, of total mass one on that polarization. Tightness of the signal measures for each column in its own frame and for all the off-diagonal entries needed in that column follows exactly as in Section 23.3 by positivity and unit total mass. Since $s(\sqrt{\text{energy}}-\sqrt E)\to T x$ on compact sets, this proves (44.5)–(44.6) uniformly for bounded $T$.

The squared norm along the matrix exponential for positive $T$ has derivative at most $-2c_p$ times itself by the Hermitian part of $-iB_*$. The adjoint bound is identical. In the separated case the two limiting column directions are orthogonal. This proves (43.1) and gives the asserted scalar equality. The energy shifts through the linewidth order in these limits are specified by convergent, finite-order mean and covariance formulas together with scalar root finding. No assumption of a pole of the exact averaged resolvent below the real axis was used.

**Numerical.** The last test in [check_on_shell.py](../scripts/check_on_shell.py) integrates (44.7) and checks (44.5) on a noncommuting example, with a finite spectral cutoff. See [the output](../data/check_on_shell.txt) and the graph checks in Section 18.
