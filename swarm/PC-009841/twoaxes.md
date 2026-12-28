# Two distinguished modes in the click measurement

**Proved analytically.** This file supplies the measurement estimates in [thirdstep.md](thirdstep.md). The choice of the second mode is motivated by the statistic of [fifth.md](fifth.md). We consider fixed $n,h$ with $n/h$ in a compact subinterval of $(1,\infty)$ and $h\asymp m$. Put $D=D_n(h)$, $B=h-1$, $B'=h-2$, and $M=P_n/\binom{n-1}{h-1}$ for the all-positive composition projector $P_n$ at total $n$ divided by its trace.

For a unit vector $y$ take the second mode $u$ to be the unit normalization of
\[
                (I-yy^\dagger)(h|y_i|^2 y_i)_i .
\]
Rephase the rows so $y,u$ are real. Suppose $h\max_i |y_i|^2=O(\log m)$, and the empirical moments of $h|y_i|^2$ through order $40$ are bounded, with the second and third tending to $2,6$. Then the pre-normalization length in $u$ tends to $\sqrt2$, and both columns have entries bounded by $C(\log m)^{3/2}/\sqrt h$. Use the densities
\[
          L_\ell=\frac{D}{D_{n-\ell}(B)}
                               \operatorname{tr}(M\Pi_\ell(y)),
          \qquad W_y=1+\sum_{\ell=0}^n L_\ell.
\]
Here $\Pi_\ell$ projects onto $\ell$ photons and $\int W_y\,dy=n+2$ on the unit sphere. Denote by $v$ the photon number in mode $u$, by $\ell$ the number in $y$, and put
\[
         R_\ell=n-\ell,\qquad r=R_\ell-v,\qquad A=(\ell,v).
\]
Write $M_{A'A}$ for the corresponding block on the remaining $B'$ modes with row label $A'$ and column label $A$. Superscript $\sharp$ projects the remaining-mode operators onto the harmonics $a+b\le d_0$ of [rectangular.md](rectangular.md), with this fixed degree applied across all pairs of labels. Write $E=M-M^\sharp$. Throughout this proof
\[
       m^{-0.205}\lesssim\eta\lesssim m^{-1/6-\xi},
                    \qquad 0<\xi\le 1/100,\qquad \ell\asymp m\eta. \tag{1}
\]

## 1. Occupation tail

For some constants $c,C>0$,
\[
       \frac{D}{D_{R_\ell}(B)}
          \sum_{v\ge V}\operatorname{tr} M_{AA}
                          \le m^C L_\ell \exp(Cm\eta^3-cV).
                                                                    \tag{2}
\]
We prove this with the one-color saddle of [displacement.md](displacement.md). Use its positive scalar radii $t,s$ from (6) there at $\ell$, and $X=\sqrt{ths}$. The one-color trace with top coherent ket and bra both of amplitude $X$, and thermal parameter $t$ on the bulk, equals its $F(t,1,x,z')$ at $x=X/t$, $z'=X$. The saddle estimate and (7) there imply
\[
             F(t,1,X/t,X)\ t^{-R_\ell} \ell! X^{-2\ell}
                     \le m^C U_\ell,\qquad
             U_\ell=\binom{n-1}{h-1}D_{R_\ell}(B)L_\ell/D .       \tag{3}
\]
In the one-color case the trace at general $X$ has the nonnegative series in $|X|^2$ and $t$ from fixing the leading population and bulk sum. The measurement conserves total and the bulk operator is diagonal.

Increase the thermal parameter on $u$ from $t$ to $t+\epsilon$ with $\epsilon>0$ sufficiently small and fixed. We claim the new trace is at most $C e^{C m\eta^3}$ times the old trace. Then (2) follows by selecting the indicated coefficients in the nonnegative series with the factor $(1+\epsilon/t)^v$.

Here are details of the claim. The rank-one increment of the thermal operator is obtained by adjoining the sources $\delta=\sqrt\epsilon z u,\ \delta'=\sqrt\epsilon\bar z u^t$ in (12) of displacement.md and integrating $z$ with density $\pi^{-1}e^{-|z|^2}$. This follows by the coherent kernel of the bulk operator. In the displacement integral with variable $w$, at zero increment the saddle has $|w|+|\widetilde w|=O(\sqrt{m\eta})$ with conjugate treated independently on the shifted contour. The new integration adds $-|z|^2$ and changes the analytic site exponents to
\[
 B_t\big((y_j w+\sqrt\epsilon z u_j/t)
                      (y_j\widetilde w-\sqrt\epsilon\bar z u_j)\big)
\]
in the notation of (5) there. The negative quadratic real-part bound on the real contour near the origin persists for both variables at small fixed $\epsilon$, by the uniform second derivative bounds, since $\|u\|=1$. Work first on the cube with component magnitudes through $\sqrt h/(\log m)^3$; all individual site arguments tend uniformly to zero there. Shift just $w$ to its old critical point. The real Hessian bound persists on this cube since $|y_j w|$ and $|u_j z|$ are uniformly small and the columns have unit norm. At $z=0$ and the shifted center the new linear terms in $z$ have size at most $C\sqrt m\,\eta^{3/2}$. Indeed the term from $B_t'(0)$ vanishes by $u\perp y$ and the next term has this bound by the empirical moments, exactly the gradient estimate (13) there. Integration in the shifted variables therefore costs at most $C e^{Cm\eta^3}$ times the old exponential at its saddle by completing the square. The old integral has a prefactor bounded away from zero.

For completeness on the distant region, on the original real contour the single-site modulus is at most
\[
    \frac{t}{1-t}
         \exp\{C\sqrt\epsilon |y_j w| |u_j z|
                          +C\epsilon |u_j z|^2\}.
\]
At zero increment this follows from the unitary bound for the site trace of a displacement. For the change use (4),(12) of displacement.md before taking logs. The exponential term in the bracket changes by a factor $e^\delta$ with $|\delta|$ bounded by a constant times the two terms in the exponent above, while its original absolute value including $e^{-|y_j w|^2/2}$ is bounded. Use $|e^\delta-1|\le e^{|\delta|}-1$ and enlarge the constant. Summation and Cauchy–Schwarz let the bare factors $e^{-|w|^2/2-|z|^2}$ absorb these costs for small $\epsilon$. Thus the distant integral is exponentially negligible at exponent of order $m/(\log m)^6$, even allowing $O(m\eta)$ in log from the coherent sources. Boundary errors on shifting the cube have the same bound by the local quadratic estimate and the $O(\sqrt{m\eta})$ shift. This proves the claim.

## 2. The two-color estimate

Take two labels $A=(\ell,v)$ and $A'=(\ell',v')$ satisfying, for fixed constants,
\[
       |\ell-\ell'|\le C\sqrt{m/\eta}\log m,\quad
              \ell,\ell'\asymp m\eta,\quad
                 0\le v,v'\le m\eta^3\log m .                    \tag{4}
\]
Write $s_0=R_{\ell'}-v'$ for the second bulk population, $N=(r+s_0)/2,\ k=(r-s_0)/2$ and $H_N=N(1+N/B')$. Here $N,k$ and the spin $J$ can be half-integers, with $J-k$ integral. For a two by two color matrix $T$ let $F(T)$ be the trace of
\[
                  (M_{A'A}\otimes M_{AA'})\,\Gamma_{\rm bulk}(T)
\]
using the color component from $(s_0,r)$ to $(r,s_0)$. Define $F^\sharp$ and $F^E$ analogously. By (5)–(6) of rectangular.md we have $F^E=F-F^\sharp$. Denote the coefficients of the spin matrix elements $\mathscr D^J_{k,-k}$ by $p_J,p_J^\sharp,p_J^E$ respectively. Use
\[
 \begin{split}
        \Lambda&= W_y^2 D_{R_\ell}(B)D_{R_{\ell'}}(B)/D^2,\\
        Q&=r s_0/B',\qquad e_m=\eta^2+(\log m)/\sqrt{m\eta}.
 \end{split}
\]
We prove a small-angle estimate. For $S=\left(\begin{smallmatrix}1&U\\V&1\end{smallmatrix}\right)$, $\omega_0=|U|+|V|\le c(\log m)^{-20}$,
\[
 |F(S)e^{-Q UV}|\le m^{C_1}\Lambda e^{-|2k|}
   \exp\left[C\left(m\eta^5\log^C m\,\omega_0+
             m e_m\log^C m\,\omega_0^2+
                           m\log^{12}m\,\omega_0^3\right)\right].  \tag{5}
\]
Here $C_1$ can be taken as an absolute fixed exponent, independent of the chosen fixed harmonic degree or the constants in the moment bounds of $y$. Powers of logarithms with unspecified fixed exponents can depend on the estimates used. Since the transform contains only monomials with exponent difference $2k$, we need only prove this without the factor $e^{-|2k|}$ and with $e^{o(1)|k|}$ allowed instead. Apply that result at $Ue^{2\operatorname{sign}(k)}, Ve^{-2\operatorname{sign}(k)}$ to get the factor, allowing a fixed change in angle cutoff.

### Choice of coefficient radii

For each top count $\ell$ write $t_\ell,s_\ell$ for the one-color radii in (3). Use both distinguished modes as coherent modes, the rest thermal with two-color matrix $\operatorname{diag}(t_1,t_2)S$. The generating function is the trace of the product of the two all-click projectors against this thermal operator times the two-mode coherent ket and bra. As in (2)–(3) of displacement.md, use independent phases for extracting each prescribed top power and each thermal **row** population. Use moduli
\[
 \begin{array}{c|cc}
     &\text{amplitude on }y&\text{amplitude on }u\\ \hline
     A &\sqrt{t_\ell h s_\ell}&\sqrt{t_\ell v}\\
     A'&\sqrt{t_{\ell'} h s_{\ell'}}&\sqrt{t_{\ell'} v'} .
 \end{array}
\]
The ket in color one and bra in color two use row $A$, and the remaining two use row $A'$. Both $t_i$ have modulus $t=\sqrt{t_\ell t_{\ell'}}$. If a power is zero evaluate at zero instead of integrating that variable. In particular no factorial cost of moving the first occupation to the midpoint is needed.

At $S=I$ the copies separate. Uniformly over their phases the modulus after the Cauchy coefficient factors and factorials and division by $\binom{n-1}{h-1}^2$ is at most $m^{C_1}\Lambda e^{o(1)|k|}$. To check this use Cauchy–Schwarz in each scalar trace after splitting each residual thermal weight $t^{N_{\rm rest}}$ between $t_\ell^{N_{\rm rest}/2}$ and $t_{\ell'}^{N_{\rm rest}/2}$. Phases act unitarily. In each squared-norm trace the coherent projector on $u$ at amplitude $\sqrt{t_\ell v}$ times a phase is at most $e^v t_\ell^{N_u}$ in positive operator order, by the norm of a coherent ket with amplitude $\sqrt v$ after factoring $t_\ell^{N_u/2}$. This leaves the scalar $F$ of (3). The Cauchy factors for bulk counts have product $t^{-(r+s_0)}$ instead of $t_\ell^{-r}t_{\ell'}^{-s_0}$. Their ratio is $(t_\ell/t_{\ell'})^{(r-s_0)/2}$. Its log in absolute value is at most $C|k||\ell-\ell'|/m=o(1)|k|$ by smoothness in (6) of displacement.md, covered by the allowed factor. The other powers of $t_\ell$ supply $t_\ell^{-v}$ and likewise for the primed label. The leftover factor $e^v v!/v^v$ is at most polynomial, with value one at zero, by Stirling. Apply (3) on both sides. All remaining losses are bounded by a fixed polynomial, for example $m^{20}$ for sufficiently large sizes.


### Local saddle estimates with a second mode

We detail the changes to Sections 1–3 of displacement.md. Put $\phi_i=\arg t_i$, and let $\chi_i$ be the sum of the two leading-$y$ phases in color $i$ minus $\phi_i$, taken modulo $2\pi$ in $[-\pi,\pi]$. In scalar form with coherent amplitudes $X=(X_y,X_u)$ and $Z=(Z_y,Z_u)$ on ket and bra, the integral (3) there has **two** independent displacement variables $w_y,w_u$. Its outside term is $\exp(ZX/t_i)$, source exponent $-Z w+\widetilde w X/t_i$ and bare Gaussian $e^{-|w|^2/2}$. At site $j$ use displacement $y_j w_y+u_j w_u$. The two-color version has the same substitution for each displacement, and uses the inverse of the thermal color matrix on both ket vectors in the integral. The formula follows by two applications of the coherent resolution proved there. The quadratic part at zero sources and positive $t_i$ is the negative definite one in that file on **each** mode, by orthonormality. All local estimates of the analytic saddle remain valid. For explicit radii take the cube of scaled displacements (divide by $\sqrt h$) up to $(\log m)^{-3}$. On that cube the individual arguments are $o(1)$ and derivatives through the required fixed orders are bounded in the averaged log by the assumed moments. The boundary shift has size $O(\sqrt\eta)$. To bound the outside of this smaller cube we use the unitary bound for the product of the phase matrix and the common radius $t$, allowing $O((\log m)^{-8})$ color perturbations and keeping phases unitary. Thus the bare Gaussian loss of order $h/(\log m)^6$ still dominates. In taking the third order Taylor remainder in $U,V$, one may use either of the following implementations. On the analytic critical value the third derivatives are uniformly bounded after dividing by $h$ by the implicit equations and the moment bounds. On the Gaussian log prefactor and uniform $o(1)$ remainder Cauchy on disks of radius $c(\log m)^{-8}$ costs $O(\log^{24}m)$, bounded by $m$ for large size. Thus the cubic remainder in (5) suffices. The far phases $|\phi_i|>(\log m)^{-4}$ cost $\exp(-c m/(\log m)^{10})$ by the far-angle argument in displacement.md. For $S$ near identity at our radii the perturbation from the common-radius unitary is $O((\log m)^{-20})$, and the $O(m\eta\log^C m)$ source and normalization costs and $O(m\omega_0^2)$ cost of the removed quadratic exponent are absorbed. The same estimates with off-diagonal unitary modulus at least $c(\log m)^{-20}$, and color perturbation smaller than every inverse log power, cost $\exp(-c' m/(\log m)^{42})$ using the radii in Section 4 of displacement.md.

The following three bounds specify the small-phase calculation. Write $L=\log m$, use $C$ in exponents of $L$ for fixed sufficiently large constants, and use ordinary Euclidean norms for the two-component phase vectors.
1. At $S=I$ the scalar critical log for each color equals
\[
        h f(t_i,s' e^{i\chi_i})+O(m\eta^3 L^C),
            \qquad s'=\sqrt{s_\ell s_{\ell'}} ,                  \tag{6}
\]
including the bounded log prefactor. Here $f$ is (5) of displacement.md. The correction at the critical value has the same bound through one phase derivative. Indeed on dividing by $\sqrt h$, both variables of the leading saddle are $O(\sqrt\eta)$, and the two additional source magnitudes are $O(\eta^{3/2}\sqrt L)$. If the second displacement is held at zero, the leading critical equations are unchanged. The gradient in the second displacement at that point is $O(\eta^{3/2}\sqrt L)$, since its linear term from the first mode vanishes by orthogonality. The full critical point changes by this order by the bounded inverse Hessian. The change of the critical value is therefore $O(\eta^3 L)$ per site including the outside source product, by Taylor. These bounds hold in a fixed small complex neighborhood for the **local equations** by the implicit estimates. Hence they also give the indicated phase derivative. The log prefactor with its error only needs a bounded modulus on the phase contours.
2. After removing the displayed quadratic in (5), the change of the log trace from $S=I$ is bounded in absolute value by
\[
 C m\left[\eta^5 L^C\omega_0+
      (e_m L^C+|\phi|+\eta|\chi|)\omega_0^2+L^{12}\omega_0^3\right]. \tag{7}
\]
To see this repeat (12)–(14) of displacement.md with the two-mode displacement just described, projecting the source derivatives off **both** $y$ and $u$. The leading vector in the first derivative is proportional to $y$ or $u$, and the cubic in the first displacement alone is proportional to $(|y_j|^2 y_j)_j$, also projected out exactly. The other cubic terms each contain the second saddle component $O(\eta^{3/2}\sqrt L)$ in scaled coordinates. Thus each projected gradient has norm at most $C\sqrt m\,\eta^{5/2} L^C+O(L^C)$ by Taylor through cubic and the empirical moments. This gives the linear bound since $m\eta^5$ may be small by a power at the lower end of (1). More explicitly, in that case use the gradient error **$O(\eta L^C)$** from the contour fluctuation proof of (14) in displacement.md: projection removes the entire linear term for every displacement, so the unscaled displacement derivative of the remaining vector has norm $O(\eta L^C)$ throughout the central log-radius neighborhood. This error is $o(\sqrt m\,\eta^{5/2})$ even at the lower end.
   
   The Hessian blocks satisfy exactly the bounds of (14) there by the same argument, since both leading directions have small site entries. Their mixed trace constraint uses the derivative with respect to the log thermal parameter **at fixed coherent amplitudes**. At zero phase the leading term from (6) is $h(f_{\log t}-s'f_s)$, within $O(|\ell-\ell'|)$ of each $n-\ell,n-\ell'$ by the two nearby saddles (6) of displacement.md. The other terms are bounded by $O(m\eta^3 L^C+L^C)$ by the local derivative estimate and Cauchy. The changes from $n-\ell,n-\ell'$ to $r,s_0$ cost $O(m\eta^3 L)$. At nonzero phases the additional change is $O(m(|\phi|+\eta|\chi|))$ by the same derivative formulas. The mixed Hessian pairing consequently gives $Q$ to error $O(m(e_m L^C+|\phi|+\eta|\chi|))$, by multiplying the scalar trace averages and using traceless parts exactly as in (11) there. This proves (7).
3. The phase-dependent costs in (7) can be replaced by $O(m e_m L^C\omega_0^2+m\omega_0^4)$ on the **absolute coefficient bound**. To justify this, take the log modulus at $S=I$ after removing its polynomial upper bound and the allowed $e^{o(1)|k|}$ from the Cauchy–Schwarz argument. It is at most zero. By (6) and the scalar phase bound following (7) of displacement.md it is also at most
\[
    C E_0-cm(|\phi|^2+\eta|\chi|^2),\qquad
                  E_0=(m\eta^3+\eta^{-2})L^C.                  \tag{8}
\]
In comparing the baseline in (6) with the normalization via (3), the log-amplitude saddle parameters $t,s'$ are the geometric means of their two counterparts. The linear terms cancel on summing the two colors. The second derivative bound in the log $s$ variable is $O(\eta)$, its log difference is $O(|\ell-\ell'|/(m\eta))$, and the log $t$ difference is $O(|\ell-\ell'|/m)$. Thus the loss is $O((\ell-\ell')^2/(m\eta))=O(\eta^{-2}L^2)$. The two $u$-amplitudes in the normalization cost $O(v+v'+\log m)$ by Stirling, already within $E_0$. This proves (8). If $m(|\phi|^2+\eta|\chi|^2)$ exceeds a sufficiently large multiple of $E_0$, absorb (7)'s phase costs into half this Gaussian loss and $O(m\omega_0^4)$ by completing squares. Otherwise $\eta|\chi|\le C\sqrt{\eta E_0/m}\le C e_m L^C$.
   
   In this last range, to sharpen the bound on $\phi$ compare to the **same source phases relative to $t_i$**, i.e. hold $\chi$ and the second relative phases fixed when replacing $\phi$ by zero. One can adjust the independent ket phases by $-\phi_i$. The scalar log $h f(t_i,s'e^{i\chi_i})$ loses at least $c m|\phi|^2-Cm\eta|\chi||\phi|$ in real part in changing from zero thermal phase, by $f(t,0)$ and the $O(\eta)$ mixed derivative, since its first real-part derivative vanishes at zero phases. Equation (6) adds only $O(1+m\eta^3 L^C|\phi|)$ to this comparison using the critical-value derivative. At zero thermal phase the same Cauchy–Schwarz upper bound holds regardless of the source phases. Hence for $|\phi|$ above a large multiple of $e_m L^C$ use the resulting quadratic loss to absorb the $\phi$ term in (7) at cost $O(1+m\omega_0^4)$. Below that threshold the desired bound holds directly. This proves the phase assertion.

Combining the three bounds and the extraction circles proves (5).


## 3. Consequences for each spin

Let $d_{N,J}$ use dimension $B'$ in the formula of residual.md, including the half-integer case with integer $N\pm J$. Define
\[
             t_0=\xi/10,\quad \delta=m^{2t_0}\eta^2,\quad
       J_c=m^{1+t_0}\eta^2,\qquad J_f=m/(\log m)^{100}.
\]
Then, for an absolute exponent $C_2$ independent of the fixed $d_0$, we have
\[
 \frac{D_r(B')D_{s_0}(B')\,|p_J^E|}{d_{N,J}\Lambda}
 \le
 \begin{cases}
    C_{d_0} m^{C_2-t_0(d_0+1)/2}, &J\le J_c,\\
    m^{O_{d_0}(1)}\exp\big(o(1)(\eta J^2/m+J^3/m^2)\big),
                                        &J_c<J\le J_f .
 \end{cases}                                                       \tag{9}
\]
For all spins the projected part alone satisfies
\[
       \frac{D_r(B')D_{s_0}(B')\, |p_J^\sharp|}{d_{N,J}\Lambda}
                                     \le m^{O_{d_0}(1)} .          \tag{10}
\]
For the latter, $\operatorname{tr}M_{AA}\le W_y D_{R_\ell}(B)/D$ by definition. The block proof of (4) of rectangular.md then bounds the norm of $M^\sharp_{A'A}$ by a fixed polynomial times $\sqrt{\Lambda/(D_r(B')D_{s_0}(B'))}$. We used positivity for the trace norm of $M_{A'A}$ and the fact that the projection vanishes unless $|r-s_0|\le d_0$. The spin matrix unit has trace norm $d_{N,J}$, proving (10).

To prove (9), first observe that the last cubic cost in (5) can be taken to be
\[
                     o(m)\omega_0^3+O(m\omega_0^4)               \tag{11}
\]
at the indicated angles. At zero coherent sources the entire trace depends on $U,V$ only through $UV$ by independent color phase invariance, so the homogeneous cubic in its log vanishes identically. The third derivatives of the scaled critical value change by $o(1)$ on moving from zero sources to the present ones. This follows from the local implicit equations in Section 2 by uniform boundedness of the next derivatives and $O(\sqrt\eta)$ scaled source size. Fourth derivatives are uniformly bounded there for the same reason. Terms from the log prefactor and the saddle error have third and fourth derivatives of size at most $O(\log^{32}m)$ by Cauchy as above, which is $o(m)$. This proves (11), with the phase absorption cost already of fourth order.

At $|U|,|V|\le2\delta$ the exponent in (5) is bounded. Indeed $m\eta^5\delta,m e_m\delta^2,m\delta^3$ all vanish even after any fixed logarithmic factors by (1), since $m\eta^6=O(m^{-6\xi})$ and $\sqrt{m/\eta}\,\eta^4=O(m^{-1/12})$. The triangular Taylor argument (11)–(12) of secondstep.md applies with $r,s_0$ in (5) of rectangular.md. In particular the exponent of the flat function at a retained label differs from $Q$ by $O_{d_0}(1)$, since its counts differ from $r,s_0$ only by fixed integers. Thus after division by $e^{Q UV}$ and $m^{C_1}\Lambda e^{-|2k|}$ the residual is bounded at $|U|,|V|\le\delta$ by
\[
                   C_{d_0}\big[(|U|+|V|)/\delta\big]^{d_0+1}.   \tag{12}
\]
The fixed-degree coefficients are bounded by $C_{d_0}m^{C_1}\Lambda e^{-|2k|}\delta^{-(a+b)}$. For $F^\sharp$ the bound (5) with (11) extends up to the logarithmic angle cutoff with a polynomial factor depending on $d_0$, by (7) of rectangular.md.

Apply (9) of secondstep.md with $\lambda=2J/H_N$. For the half-integer case use $\mathscr D^J$ on $SU(2)$ exactly as in that argument. Near rotation angle zero use its notation $a,c,b,\omega$ for $\exp(\lambda H/2)U_0$ there, with the off-diagonal modulus of $U_0$ equal to $\sin\omega$. The extra factors from the two diagonals are $T_{11}^r T_{22}^{s_0}$. By determinant one their log modulus equals
\[
             -N\log|1-UV|+k\log |T_{11}/T_{22}|.
\]
The term involving $k$ is absorbed by $e^{-|2k|}$. For $\omega\le c_0(\log m)^{-20}$ we have
\[
    \operatorname{Re}(UV)=|c|^2\lambda^2/4-\omega^2+
             O(\lambda^4+\lambda^2|\omega|+\lambda\omega^2+|\omega|^3).
\]
The quadratic term is the calculation in Section 4 of secondstep.md, while at $\omega=0$ the function is even in $\lambda$, giving the fourth-order pure error. Now $N+Q=H_N-k^2/B'\le H_N$ and is comparable with $m$. Combining with (5) and (11), the maximum exponent including the diagonal factors is bounded above by
\[
 H_N\lambda^2/4-c_1m\omega^2+
 C\big(1+m\eta^5 L^C \lambda+m e_m L^C\lambda^2+m\lambda^4\big)
                                                    +o(m)\lambda^3 . \tag{13}
\]
Use $\lambda^2|\omega|\le\epsilon\omega^2+C_\epsilon\lambda^4$, and $m\eta^{10}L^C=o(1)$ for the linear angular term. The cost from larger $\omega$ is negligible. The far-rotation argument at the end of the first paragraph on local saddles applies with $\lambda=O(L^{-100})$ as well, since the perturbation in the unitary bound is $O(L^{-100}+\eta)$, smaller than $L^{-42}$. For the retained polynomial use (8) of rectangular.md. Its proof only requires the matrix perturbation $o(L^{-40})$ and the relative difference of the two occupations $o(L^{-20})$ by the final bounds there. Both hold, the latter by (4). Fixed numerical factors in the angular cutoffs may be absorbed by decreasing constants.

The spatial dimension ratio in (9) is at most
\[
           C m\exp\{J^2/H_N+O(1+J^4/m^3)\},
\]
by Stirling applied symmetrically at $N\pm J$ and log concavity of the dimensions at $N\pm k$. This also holds when $N$ is a half-integer by the gamma formula. Its quadratic is canceled exactly by $-\lambda J+H_N\lambda^2/4$. For $J>J_c$, the errors in (13) and the remaining dimension error are $O(1)+o(\eta J^2/m+J^3/m^2)$ because $e_m L^C=o(\eta)$ and $\lambda\gtrsim m^{t_0}\eta^2$. This proves the second line of (9). For $J\le J_c$, the positive errors in (13) are bounded, and for $\omega\le m^{-t_0/2}\delta$ apply (12). At larger angles the negative term in (13) dominates all fixed polynomial costs since $m^{1-t_0}\delta^2=m^{1+3t_0}\eta^4$ grows as a power. This proves the first line with, for example, $C_2=30$ using the preceding coefficient prefactor $m^{20}$ and the two Schur factors. These estimates complete the measurement calculation.

