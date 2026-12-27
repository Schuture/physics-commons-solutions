# 47. Fixed-contrast bulk Maxwell waves without cubic symmetry

**Proved, with Sections 48–49.** For the Maxwell time signal one can also allow an anisotropic static tensor. Here are two sets of hypotheses, both with $d=2,3$.

1. Take (8.1) or its variant in Section 15.2, or either law in Section 19.1. Fix any admissible nonzero contrast and take $a$ sufficiently small as in those sections.
2. Take any label model of Section 45.1, with sufficiently small but **fixed** nonzero contrast, and suppose that the intersection of kernels in (45.5) is trivial. Equivalently it suffices that the periodic tensors have no common nonzero input on which all their outputs agree. In this version we need no size bound on the inclusions. This more general Maxwell result does not even require the gap.

In both cases $\Gamma=\kappa^{d+2}$ is a strictly positive attenuation scale in energy for every direction. In terms of (19.3), for a constant $c>0$ independent of direction and uniformly for bounded real $T$,
$$
       \boxed{\displaystyle
        \sup_{|n|=1}\|\mathcal A_{\kappa n}(2\kappa T/\Gamma)\|
                                 \le e^{-c|T|}+o(1)
                       \qquad(\kappa\downarrow0).}             \tag{47.1}
$$
The convention for scaled time differs from (19.5) by the constant there. Formulas (48.3) and (49.5) below specify a possible $c$ and the actual mode limits, including sequences of incoming directions where the two branch centers coalesce on the scale of the width. The corresponding amplitude loss scale per unit time is of order $\kappa^{d+1}$. We do not infer a fixed-real-energy sheet limit from (47.1). Under cubic symmetry the simpler Section 19 result and its spatial version in Section 25 still apply.

## 47.1 Ingredients from the static problem

Use $H=\mathbf1+C_0$ of Section 11, which is now a real symmetric positive definite matrix. It is close to identity by taking $a$ small in case 1, by (9.8) on constant inputs, or $|\lambda|$ small in case 2 by compression. In case 1 (12.13) and Section 15.2 imply
$$
             \mathfrak C[\mathbf1]=\sum_l\mathbb E M_l^* M_l>0
                                                               \tag{47.2}
$$
in the positive definite sense, by Section 12.3 applied to each nonzero $e$. In case 2 this follows from (45.5). In both cases we have (11.6) and (12.6), including bounded density of the centered $Z_0$ near zero. In case 2 (11.6) follows by an inverse series on ordinary stationary $L^6$, using the projection bound in Section 11.3 for small enough $|\lambda|$. Strong continuity on $L^2$ is the same as in that section. All hypotheses for the proof of (12.6) then hold, including (12.2) by the change-volume bound of Section 45.3. In particular these steps in the general case use neither the stress calculation nor an assumed rate of convergence in homogenization.

Use exactly the smooth high operator (19.6) with a fixed large cutoff $L$, $\rho=z/\kappa^2$ in the complex disk there. Use (19.7)–(19.10) with **the order of the factors as written**. All these proofs apply without a scalar $C_0$, since the cancellation in (19.10) uses
$$
           (\mathbf1+K_\rho(u)C_0)D_\rho(u)=\mathbf1 .
$$
In case 2 the small prefactor for the norm of $\mathcal U= t X\mathcal L X$ and its $z$ derivative is $|\lambda|$ in place of $f$ in the discussion following (19.7), with $t=\kappa^2$. We use $U=\mathcal U$ with no high truncation. The nonconstant mean-zero part of the polarization obeys the $O(\kappa^{d/4})$ low-ball bound used in (19.10) by (12.6).

## 47.2 General label models and closed-mode kernels

The bounds (20.4)–(21.1) hold as written in case 1. We give the proof needed in case 2. This avoids any derivatives of discontinuous indicators. Use **fixed unit cubes** instead of moving balls in all block matrices and (20.7). On the full physical space use
$$
        M=K I,\qquad B=(\mathbf1+\lambda K I)^{-1},\qquad
        \mathcal L=\rho\lambda I B ,
                                                               \tag{47.3}
$$
where $K$ denotes the high operator of (19.6). The following bounds cost constants uniform in $\kappa$.

For the finite list of outer sequence exponents $p_1$ used in Section 20.2 (including 2), $K$ is bounded on the spaces
$$
              \ell^{p_1}(\mathbb Z^d; L^{p_2}(Q_0)),
                            \qquad 2\le p_2\le4 ,
$$
with vector values understood. For nearby cubes use the Euclidean $L^{p_2}$ bound from Section 20.1, uniform by interpolation. On distant cubes replace the kernel by $K(i-j)$ as there. The error is bounded by $C(1+|i-j|)^{-d-1}$ in every indicated cube norm. Cube integrals and constant outputs have norm one, and the remaining lattice convolution is bounded on $\ell^{p_1}$ by the unit-cube comparison of Section 20.1. This proves the claim. Take $|\lambda|$ sufficiently small for $B$ to be bounded on all these spaces by the geometric series. Then the differentiation by index differences in Section 20.2 applies on cubes of inner norm $L^{p_2}$. Indeed the summable majorants of the differentiated blocks of $M$ are the same by (20.2), with nearby blocks controlled by boundedness. It follows that (20.4) holds as a deterministic majorant for the cube $L^{p_2}\to L^{p_2}$ norms of $B$, uniform also in $p_2$. At fixed $\kappa$ take the common bounds from both (20.6) and the estimates of arbitrary derivative order. For $K$ itself use the same type of summable majorant directly by (20.2), with mass $C(1+|\log\kappa|)\le C'\kappa^{-\varepsilon}$, $\varepsilon=1/100$. The meaning of the inverse on lifts and the diagonal periodic mean between cutoffs are therefore as in Section 20.2.

Consider (20.8) at order $s$. The only configuration dependence in (47.3) is through indicators. Expand the mixed differences of the inverse by the finite-difference rule there and include the initial factor $I$. A typical term has at most $2s+1$ operators $K,B$ together, separated by multiplications, among which there are at most $s$ nonempty differences of $I$. Their sets of labels partition the list. A difference on a set $J$ of these labels satisfies on cube $i$
$$
    \|\Delta_J I_i\|_{4s}
       \le C 2^{|J|}\exp\!\left(-\frac{c}{s}
                      \max_{l\in J}\operatorname{dist}(i,l)^\alpha\right).
                                                               \tag{47.4}
$$
Indeed take first the difference in the most remote label, use the assumed $L^2$ bound, and interpolate with the pointwise bound on the indicator, summing the remaining alternating terms. Thus the multiplication maps cube $L^{p_2}$ to cube $L^{p_2'}$ with $1/p_2'=1/p_2+1/(4s)$ at the stated cost. Starting with $p_2=4$ on the incoming plane, use this change at each nonempty difference, ending no lower than 2. In between use the uniform block bounds just proved. All compositions have their original $L^2$ matrix elements by consistency of the inverse series and summable bounds on the cube indices.

The sum of (47.4) over the labels of this factor costs at most $(Cs)^{C|J|}$, by counting lists with maximum distance $R$ and summing against the stretched exponential there. The products of these costs are $(Cs)^{Cs}$. Summing the intermediate cube indices and the choices of differences as in Section 20.3 proves (20.8) including the power $\kappa^{-\varepsilon(2s+1)}$. With no differences the bound is $C\kappa^{-\varepsilon}$. At fixed $\kappa$ momentum derivatives and any prescribed powers of the distances again cost finite constants. Continuity on the input space follows from the same estimates and the inverse difference identity, now using $L^2$ continuity of $I$ together with interpolation for the difference in a fixed cube. This proves all the hypotheses of Section 21 and therefore (21.1) in case 2.

## 47.3 The ordered covariance

The scaled mixed-norm estimates in Section 22.1 remain valid. In case 2 use the geometric series on stationary $L^6$ as above for the high multipliers as well. Their uniform operator bounds, including each fixed order of scaled $u$ derivatives, follow as in Section 20.1. Only the inverse of the undifferentiated operator must be bounded by the small-contrast condition. The arguments (22.3)–(22.5) then apply to the fixed-cube splitting in case 2, using the rapid-tail block majorants at each fixed $\kappa$ from (47.3) also for the adjoint inverse. For both cases keep the adjoint in (22.3) literally. Define
$$
        D_\rho^\ell(u)=D_{\bar\rho}(u)^*
                          =(\mathbf1+C_0 K_\rho(u))^{-1}.
$$
Then in place of (22.4) the leading term of $N_l^\kappa(u,v;\rho)$ is
$\rho D_\rho^\ell(u)M_l D_\rho(v)$.
The moment errors and derivative bounds are unchanged. Consequently in (22.2) the limiting map is now
$$
 \mathcal H_\infty(u,v;\rho)[Q]=
       \rho^2 D_\rho^\ell(u)\,
       \mathfrak C[D_\rho(v) Q D_\rho^\ell(v)]\, D_\rho(u).
                                                               \tag{47.5}
$$
Both outside factors are identity at inner $u$, and both inside factors at inner $v$. This is the required change when the tensor does not commute with the high projection. As in Section 23.2 the uniform pair estimates extend to arbitrary momenta obeying (17.8), using the two resampling factors in their respective order even when the two momentum pairs are not reverses.

**Numerical.** [check_periodic.py](../scripts/check_periodic.py) tests the mixed Hölder exponents and [check_anisotropy.py](../scripts/check_anisotropy.py) tests the order of the two correction matrices in a nonscalar example. See [the first](../data/check_periodic.txt) and [second output](../data/check_anisotropy.txt).
