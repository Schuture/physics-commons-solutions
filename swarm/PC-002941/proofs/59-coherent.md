# 59. The coherent amplitude on the attenuation length

**Proved, with Section 60.** For the models in Section 56 we can also compute the **complex** ensemble mean, including dephasing to leading order on the attenuation length. The phase shift involves a one-sided covariance series. We include reflections due to unequal host and effective admittances. For the mean power we recover a classical one-channel scaling function, and give the version with the two interfaces. The estimates below are for the joint long-sample, small-scattering limit. The separate result (56.2) takes infinite length first.

## 59.1 Statements and conventions

Use whole cells and the host leads, fixing the transmission phase between the end planes. On the line require $k/p$ bounded away from zero as well as the assumptions in Section 56. For the moving cuts in Section 15.1 refer the amplitudes to the nominal planes by the host propagation in (15.1). Equivalently one removes the phase due to the difference of actual and nominal lead lengths. For a low-frequency limit that phase is $o(1)$ anyway. In the stacks take a fixed crossing direction. In each case we will also allow matched end coordinates described below.

In the following definitions use **the original normalized product** as in Section 4.3 or 6, before the changes in Section 7.1 or D2. In particular include the exact second-order and higher changes of the mean transfer in the rotation angle. Let $\epsilon,\theta,b_j,h_j$ be those of (4.9) for this product. Define
$$
 \begin{split}
 Q_+&=\tfrac12\mathbb E|b_0|^2+
       \sum_{l\ge1} e^{2il\theta}\mathbb E(\bar b_0 b_{-l})
                     = c+i\omega,\qquad
            c=\tfrac12\mathcal S_b(2\theta),\\
 d_0&=\mathcal S_h(0),\\
 L_*&=n\epsilon^2 c,\qquad
 D_*=n\epsilon^2 d_0,\qquad
 \Theta=n(\theta-\epsilon^2\omega).
 \end{split}                                                     \tag{59.1}
$$
All series are absolutely summable uniformly. We have $d_0\ge0$ and $c$ bounded above and away from zero. In particular $L_*=n\gamma+o(1)$ in the limit used here. Use the following ratio $\mu$ of internal to host admittance and define $\mathcal R=((\mu-1)/(\mu+1))^2$.

| Problem | $\mu$ |
|---|---|
| Line | $p/k$ |
| Stack (6.3) at normal incidence | $m$ |
| Stack (6.5) | $m/\tau$, with $\tau=\sqrt{1-\lvert s\rvert^2}$ as in Section 5 |
| Stack (6.7) | 1 |

The positive ratio stays in a compact subset of $(0,\infty)$. Matched coordinates mean taking $\mu=1$, by using internal admittance as the reference in the two propagating ports. This is a transfer observable. All statements with the tabulated $\mu$ use the physical leads.

Let $\epsilon\downarrow0$ with $0\le n\epsilon^2\le C_0$ for any fixed $C_0$. Then
$$
 \boxed{\displaystyle
  \mathbb E t_n=(1-\mathcal R)\sum_{j\ge0}\mathcal R^j
       e^{i(2j+1)\Theta}
       e^{-(2j^2+2j+1)L_*-(2j+1)^2 D_*/2}
          +o(1).}                                             \tag{59.2}
$$
For the fixed-contrast low-frequency limit of the slabs, (6.3) or (6.5), one has $D_*=2L_*+o(1)$. Thus in matched coordinates the modulus of the predicted coherent field in these limits is $\exp(-2n\gamma)+o(1)$. In general even on this scale an angular phase noise can contribute to the loss as well as reflection. The hypotheses on $n\epsilon^2$ matter. We do not infer from (59.2) the value of the infinite-length exponent of the complex mean.

Define the nonnegative even density and Fourier coefficients
$$
 \begin{split}
   \rho(u)&=\frac{\pi u}4\tanh(\pi u/2)\operatorname{sech}(\pi u/2),\\
   z_j(u)&=\int_0^\pi
      (\mu^{-1}\cos^2 t+\mu\sin^2 t)^{-(1-iu)/2}
                                     e^{2ijt}\frac{dt}{\pi}.
 \end{split}                                                   \tag{59.3}
$$
Here $\int_{\mathbb R}\rho=1$ and $\sum_{j\in\mathbb Z}|z_j(u)|^2=1$. Then
$$
 \boxed{\begin{split}
   \mathbb E|t_n|^2={}&
    \int_{\mathbb R}\rho(u)e^{-(1+u^2)L_*/2}
                \sum_{j\in\mathbb Z} |z_j(u)|^2
                 e^{-2j^2(L_*+D_*)} e^{2ij\Theta}\,du+o(1).
 \end{split}}                                                   \tag{59.4}
$$
In matched coordinates the leading term is just
$$
 \mathcal P(L_*)=
   \frac{e^{-L_*/2}}{\sqrt{2\pi}\,L_*^{3/2}}
          \int_{\mathbb R}
             y^2 \operatorname{sech} y\, e^{-y^2/(2L_*)}\,dy ,
                    \qquad \mathcal P(0)=1 .                 \tag{59.5}
$$
In particular as $L\to\infty$ this function satisfies $\mathcal P(L)\sim(\pi/2)^{5/2} L^{-3/2}e^{-L/2}$. This last asymptotic is of the limiting function. It illustrates why the finite-length mean-power rate can exceed the prediction in (56.2) for easily measurable values of mean power.

**Context.** The function (59.5) and its large-$L$ asymptotic agree with Izrailev, Krokhin and Makarov, [equations (2.56a) and (2.59a)](https://arxiv.org/pdf/1110.1762), in the convention $L_*=L_{\rm sample}/L_{\rm loc}$. Compare the quadratic weak-fluctuation formula in Texier, [equations (14)–(15) and the paragraph following them](https://arxiv.org/pdf/1910.01989), and the symmetry for angular growth in Comtet, Texier and Tourigny, [equation (2.14)](https://arxiv.org/pdf/1911.00117). Negative moments of the **norm** can have quite different thresholds for other products, cf. Mohammadpour and Quas, [Theorem 1.1](https://arxiv.org/pdf/2507.01148) on pressure for a particular parabolic pair. The calculations here establish the rates and the coherently averaged fields for the specified stealthy systems with two-sided memory. They do not use a postulated diffusion or random-phase model.

## 59.2 Two unitary actions

For a real unimodular matrix $M$, in traveling coordinates write its first row as $(a,b)$ and its second as $(\bar b,\bar a)$. Its action on the traveling ratio is
$$
            w\mapsto M\cdot w=\frac{a w+b}{\bar a+\bar b w},
                     \qquad \ell_M(w)=\bar a+\bar b w .
$$
This preserves the unit disk. On its boundary $w=e^{-2it}$, the denominator has modulus $\|M v(t)\|$ by taking the two traveling coordinates of a real unit vector. Angular measure is transformed with Jacobian $|\ell_M|^{-2}$. Use the following actions on circle $L^2$ with normalized measure:
$$
 \begin{split}
   U(M)f(w)&=\ell_M(w)^{-1} f(M\cdot w),\\
   V_u(M)f(w)&=|\ell_M(w)|^{-(1-iu)} f(M\cdot w),
                                  \qquad u\in\mathbb R .
 \end{split}                                                     \tag{59.6}
$$
Both are unitary by the Jacobian and invertibility. Each reverses product order, since the denominators multiply under successive transformations. For $U$ restrict to the closed span of $e_j(w)=w^j$, $j\ge0$. Its invariance in both directions follows by analytic power series inside the disk with no pole on the closed disk. The matrix element $\langle e_0,U(M)e_0\rangle=1/\bar a$ is the transmission amplitude by the boundary equations. The matrix element $\langle e_0,V_u(M)e_0\rangle$ is $J_{1-iu}(M)$ with the complex exponent in the defining integral of Section 56.2.

The exact power of this **single** transfer between equal unit leads satisfies
$$
             \operatorname{sech}^2(\log\|M\|)
              =\int_{\mathbb R}\rho(u)J_{1-iu}(M)\,du .
                                                               \tag{59.7}
$$
To verify it put $f(y)=(y\operatorname{sech}y)'$. Its Fourier transform in convention $\widehat f(u)=\int e^{-iuy} f(y)\,dy$ is $2\pi\rho(u)$ by differentiating the transform $\pi\operatorname{sech}(\pi u/2)$ of $\operatorname{sech}y$. For the latter transform integrate in the strip of height $i\pi$, using the simple pole at $i\pi/2$ and cancellation of the vertical sides at infinity. This also gives $\int\rho=f(0)=1$. With $x=\log\|M\|$ and $r=\sinh x>0$, integrating $f$ against (56.7) and substituting $v=\sinh y$ gives
$$
 \frac2\pi\int_0^r\frac{g(v)\,dv}{\sqrt{r^2-v^2}},\qquad
 g(v)=\frac{d}{dv}\frac{\operatorname{arsinh} v}{\sqrt{1+v^2}}
           =\frac{f(\operatorname{arsinh}v)}{\sqrt{1+v^2}} .
$$
The integral equals $(1+r^2)^{-1}$. Indeed the primitive of $g$ vanishing at zero is $\int_0^v t(1+t^2)^{-1}(v^2-t^2)^{-1/2}dt$ by direct substitution. Express $t/(1+t^2)$ as the integral of its derivative from zero, or use the following inversion. For any continuous $g$, multiply the displayed integral as a function of $r$ by $r/\sqrt{w_0^2-r^2}$ and integrate to $w_0$. Interchanging gives $\int_0^{w_0}g$ since the inner integral without $2/\pi$ equals $\pi/2$ by the squared substitution. The same operation on $(1+r^2)^{-1}$ gives the stated primitive. The operation is injective since applying it twice gives a constant times the primitive with weight $r$ by that same interchange. This proves (59.7) by Fourier inversion, also at $x=0$ by continuity. Formula (3.2) gives the left side as the power.

For matched ports the integral of $\rho(u)e^{-(1+u^2)L/2}$ gives (59.5) by the Gaussian Fourier integral applied to $f$, then integration by parts. The large-$L$ constant follows by dominated convergence and the second derivative of the transform of $\operatorname{sech}$. This proves the angular identities without assuming a particular ensemble.

## 59.3 Mean conjugation and the leads

Write $P_n$ for the product in (4.9) in the specified original normalization. For either unitary action in (59.6), the physical transmission calculation can use
$$
             H^{-1} P_n H,\qquad H=\operatorname{diag}(\sqrt\mu,1/\sqrt\mu)
                                                               \tag{59.8}
$$
in real coordinates, with error $o(1)$ in the stated averages. We justify the bounded end changes here.

* On the line use the scale $p$ instead of $k$ for the derivative, normalizing this change to determinant one by an irrelevant common scalar. This is $H$. The gauge of (2.6) is uniformly $1+O(|W|)$ and the constant mean change is $1+O(\epsilon/p)$. They thus give left and right end multipliers tending to identity, since $H$ is bounded with bounded inverse. With moving cuts the host corrections are just the phases specified in Section 59.1.
* For the stack the lead scale in $Z$ is $\tau$, the internal one is $m$ in the low-frequency regimes, followed by a mean change tending to identity. At weak contrast at fixed frequency (6.7) the constant conjugations tend to identity. The end comparisons in Section 5.4 with exterior vacuum actually use multipliers $1+o(1)$ on the left and right of the product. In the summable telescoping bounds there, the step differences in the compared sequences are $O(k e^{-\delta l})$ at low frequency and $O(|\lambda| e^{-\delta l})$ at weak contrast for agreement to radius $l$. Subtract the identical zeroth order and use analytic locality from Section 5.3. A one-sided agreement up to the section gives this bound at distances $l$ into the common side. This proves the claim by summing the same series, with the fixed bounded lead changes.

A real multiplier near identity acts near identity on each fixed Fourier polynomial in (59.6), uniformly there by its explicit action. By unitarity the same is true in norm on any compact set of test functions, in particular the images of $e_0$ by $H$ or its inverse for the given range of $\mu$. Thus the end errors are uniform in $n$ even for long products, using the adjoint to move one end to the test vector. In (59.7) integrate by domination by the integrable $\rho$.

We have $U(H^{-1})e_0=(\alpha-\beta w)^{-1}$, $\alpha=(\sqrt\mu+1/\sqrt\mu)/2$, $\beta=(\sqrt\mu-1/\sqrt\mu)/2$. Thus its squared Fourier coefficients are $(1-\mathcal R)\mathcal R^j$. For $V_u(H^{-1})e_0$ the Fourier coefficients are (59.3), so Parseval gives the claimed sum. Since both actions are unitary and reverse order, the physical element in (59.8) uses this same vector on both sides of the action of $P_n$. It remains to compute the mean action on Fourier polynomials. This is done in Section 60.

**Numerical.** [check_coherent.txt](../data/check_coherent.txt) tests (59.7) by direct angle integration, the two forms of (59.5), and (59.2), (59.4) at zero scatter with nontrivial lead ratios.
