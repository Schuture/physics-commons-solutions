# Alternative proof of the exact count comparison (DB11)

**Proved.** This replaces Section 5 of [the density proof](implant.md) after the construction of the weight path. It uses the sign count of a finite matrix. The complementary resolvent in the matrix includes the **entire** static subspace. We assume (DB10), the common local path $\Delta_t$ of that section and its norm and transport estimates. Write $n_-(M)$ for the number of strictly negative eigenvalues of a finite Hermitian matrix, counted with multiplicity.

## Reduction on a single torus

Use one torus $j=B$ or $P$. In ordinary unweighted space set
$$
 A=W_0^{-1/2}D_{\rm op}W_0^{-1/2},\qquad
 V=1_{\mathcal V}W_0^{-1/2}
$$
where $V$ maps to the local field space. Thus $\|V\|\le\sqrt2$ and the pencil, under congruence by $W_0^{-1/2}$, is
$$
                 A-uI-uV^*\Delta_t V .
$$
This is a self-adjoint operator on a fixed domain by the isometric identification in (1) and bounded perturbation. Split $A=A_1\oplus A_2$ with the first subspace the spectral projection onto $[f/2,2f]$. It is finite dimensional by (2) and (9). Write $V=(B,C)$ for its columns in this splitting and define
$$
       J=A_1-fI,\qquad G=C(A_2-fI)^{-1}C^*,\qquad
       R=G+BJ^{-1}B^* .
$$
Here the letter $B$ in the matrix formulas is a restriction map. The torus label will occur only as a subscript. $J$ is invertible by (DB10), $R=R_j(f)$ as defined before (DB12), and $\|G\|\le4/f$. In particular $\|f\Delta_t G\|\le .04$. Define
$$
       H_t=J-B^*(I-f\Delta_t G)^{-1} f\Delta_t B.                    \tag{DB16}
$$
It is Hermitian by the norm-convergent series. We claim
$$
          N_t^j(f)-N_0^j(f)=n_-(H_t)-n_-(J).                       \tag{DB17}
$$

In fact the second diagonal block $A_2-uI-u C^*\Delta_t C$ is invertible for $u$ close to $f$, uniformly in $t$, by the same small-norm estimate with $C^* \Delta_t C$. For a first component $x$, solve for the unique second component $y$ so the second row vanishes. Then
$$
     y=(A_2-uI)^{-1}C^* z,\qquad
     z=u\Delta_t(Bx+Cy)
       =(I-u\Delta_t C(A_2-uI)^{-1}C^*)^{-1}u\Delta_t Bx .
$$
Thus (DB16), with $f$ replaced by $u$ keeping the split fixed, is the first row on this graph. Its kernel reproduces the full kernel bijectively. The quadratic form on $x$ equals that of the full pencil on $(x,y)$. Differentiating it in $u$ for fixed $t,x$ gives
$$
          -\langle (x,y),(I+V^*\Delta_t V)(x,y)\rangle
                        \le -.98\|x\|^2 .
$$
Terms from differentiating $y$ vanish by the second row. Differentiation holds in the graph norm by the displayed inverse formulas and the boundedness of $A_2(A_2-uI)^{-1}$. The inequality uses $\|\Delta_t\|\le .01$.

Consequently every ordered eigenvalue of the finite matrix decreases strictly in $u$, by the matrix variational principle. In a sufficiently short strip $[f-\eta,f]$ the increase of negative count from the lower end to the upper equals the count of physical levels in $[f-\eta,f)$, including multiplicities, because it counts exactly those zeros. At each fixed $t_0$ we can choose such an $\eta>0$ for which the lower end is clear, also for all nearby $t$ by continuity. Both $n_-$ at the lower end and the physical positive count below that end are locally constant by the matrix formula and (2) with the relatively continuous weights. Thus $N_t^j(f)-n_-(H_t)$ is locally constant in $t$, hence constant throughout. At $t=0$ this proves (DB17). No monotonicity in $t$ was used.

## Comparing the two tori

Use subscripts again. On the direct sum of their two finite subspaces take
$$
 \begin{split}
   J_*&=J_B\oplus J_P,\qquad
   B_*=(\sqrt{1-v}\,B_B,\ \sqrt{v}\,B_P),\\
   G_*&=(1-v)G_B+vG_P,\qquad
   R_*=G_*+B_*J_*^{-1}B_*^*=(1-v)R_B+vR_P,\qquad 0\le v\le1 .
 \end{split}
$$
Use (DB16) with these three starred matrices or maps at $t=1$. It is continuous Hermitian and nonsingular. Indeed its kernel would give
$$
            x=J_*^{-1}B_*^* z,\qquad z=f\Delta_1 R_* z
$$
by setting $z=(I-f\Delta_1G_*)^{-1} f\Delta_1 B_* x$. The second equation has only the zero solution, since
$$
     \|(I-f\Delta_1 R_B)^{-1}\|\le 1+4F B^{10000},
     \qquad
     \|f\Delta_1 (R_*-R_B)\|\le F e^{-U^{1/3}}
$$
with product less than one as in the resolvent identity following (DB13). The $B$ on the right here is the small torus side. Thus the negative count is constant along $v$. At $v=0$ this count is $n_-(H_{1,B})+n_-(J_P)$, and at $v=1$ it is $n_-(J_B)+n_-(H_{1,P})$. Subtract $n_-(J_*)$ on both sides and use (DB17). This gives (DB11).

**Computer-assisted (certified finite examples only).** [inertia.py](../code/inertia.py) uses rational arithmetic and symmetric congruence to check both reductions on small pencils, with [output](../data/inertia.log). One path has a four-dimensional kernel at $t=1/2$. Its four reduced entries there have two downward crossings, an upward crossing and a quartic tangency. A change to the complementary resolvent removes this coincidence while preserving the endpoint count difference. These examples exercise the convention at equality. The argument for arbitrary operators is the analytical one above.
