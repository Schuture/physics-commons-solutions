# Weak contrast with a populated band and a quantitative periodic control

**Theorem G (proved).** Here is one family in which the weak-contrast localization and both sides of a finite-size twist test can be proved together. In particular the window can have **at least a fixed fraction of the vacuum order of the number of modes**, in every sample and at every twist. The two size laws use the same spatial profile and the same one-site distribution. A comparison with the case of identical marks matters because even the ordered system can have exceptionally narrow bands.

## 1. Definition and results

Use conventional cells and the frequency units of [(1)](localization.md). Given $\delta>0$, let $D_0$ be the greatest power of two at most $\min(\delta,2^{-10})$. Run the [power theorem](power.md) on this allowance, asking for radius **$6d$** in the first test in Section 6 there, keeping $9d$ in the second test. The same halting proof works since the existence proof gives $10d$. Call the voxel material $\sigma_v$, with $M_c$ voxels per axis. Use the returned $f_c,\rho,d,F$ and put
$$
 \begin{gathered}
 n=\log_2(F/d)=28+200\log_2(1/\rho)\ge4028,\quad U=2^n,\quad
 \lambda=U^{-32}/M_c,\\
 J=[f_c-d,f_c+d],\quad I=(f_c-d/2,f_c+d/2),\\
 A=2^{20} n/d+1,\qquad q_0=d/(32FD_0),\qquad t_0=3/4.              \tag{G1}
 \end{gathered}
$$
Here $n$ is an integer, $1/d$ an integer power of two, and $A$ an odd integer. In particular $F/200\le f_c-d$, $f_c+d<F$, $AF\le U^2$, $D_0\ge1024\rho$ and $q_0<1/100$. These follow directly from (C2).

Convolve $\sigma_v$ periodically with the product kernel $\lambda^{-3}\prod_{i=1}^3 g(x_i/\lambda)$, where
$$
                  g(s)=\tfrac{35}{32}(1-s^2)_+^3 ,
$$
and denote the result by $\sigma$. Take $\chi(x)=\prod_i j(x_i)$, where $j(s)=h^3(10-15h+6h^2)$, $h=\min(1,\max(0,2-8|s|))$. Thus $\chi$ equals one in the centered cube of side $1/4$ and vanishes outside the cube of side $1/2$. Set
$$
 v_i(x)=\tfrac43(1+D_0/2-\sigma(x))\,\chi((x-Ai)/A),\qquad
 \varepsilon(x)=\sigma(x)+\sum_{i\in\mathbb Z^3}t_i v_i(x),\qquad
             t_i\sim {\rm Unif}[t_0-q_0,t_0+q_0].                    \tag{G2}
$$
The primary law uses independent marks. In the control all marks are equal to one common draw. These are scalar $C^2$ dielectrics, $1\le\varepsilon\le1+D_0$ since $1\le\sigma\le1+D_0/4$ and $0\le v_i\le 2D_0/3$. Both use unit permeability, with no loss, dispersion or emission mechanism.

**Localization and disorder strength.** For independent marks $J^\circ$ is almost surely in the spectrum with pure point spectral subspace and the exponential conclusions of [Theorem S](fractional.md), including (7) with exponential weight $\exp(\pi d |x-y|_\infty/32)$ and Euclidean amplitude tail length at most $8\sqrt3 f/(\pi d)$ vacuum wavelengths. The ordinary period of the reference in wavelengths is $f$. The standard deviation at each point in the inner cube of a site is in
$$
             [d/(96\sqrt3 F),\,d/(48\sqrt3 F)] .
$$
This follows from $D_0/3\le v_i\le 2D_0/3$ there. The standard deviation throughout the rest is bounded above by the same upper value. For sufficiently small $\delta$ the period in wavelengths, the widths in $f$ and $f^2$, and the tail length bound in wavelengths have respective orders
$$
   \delta^{-97},\qquad \delta^{103},\qquad \delta^6,\qquad
                     \delta^{-200}.
$$
The random standard deviation in the inner cube is $\Theta(\delta^{200})$. In particular the site-to-site detuning can be much smaller than the contrast of the comparison material. The independent spacing in wavelengths is $\Theta(\delta^{-200}\log(1/\delta))$. [Example 1](examples.md) gives larger random variation on the same asymptotic spacing scale.

**Size test.** On the torus of side $P=AN$ use the positive ordered frequencies $f_j(\theta)$ including the two zero conventions of [the phase argument](packing.md), with twists in cycles. For a realization put
$$
 \mathcal C(P)=|I|^{-1}\int_{[0,1]^3}
            \sum_{l=1}^3\sum_j
                 |\partial_{\theta_l}\operatorname{clip}_{\overline I} f_j(\theta)|
                    \,d\theta.                                      \tag{G3}
$$
This is a sum over three directions of a level-motion Thouless number, integrated over twists. It divides total absolute movement by window width, equivalent to a mean movement divided by the spacing based on the window count. It measures movement *during* the phase cycles. Merely subtracting the spectra at the two ends of a full cycle would give zero. For every integer $N\ge1$ we have
$$
 \begin{array}{ll}
 \text{either law, every realization and twist:}
     &\#\{f_j(\theta)\in I\}\ \ge 10^{-5} P^3 f_c^2 d,\\
 \text{independent marks:}
     &\mathbb E\mathcal C(AN)\ \le 2^{-500000 n N},\\
 \text{one common mark, every allowed value:}
     &\mathcal C(AN)=N^2\mathcal C(A),\qquad
                           \mathcal C(A)\ge 2^{-2^{800n}} .
 \end{array}                                                         \tag{G4}
$$
These inequalities give a finite, if enormous, guaranteed separation. For example at $N\ge 2^{800n}$ the chance in the independent law of exceeding $2^{-2^{800n}}$ is at most $2^{-499999 n N}$ by Markov. This deliberately loose comparison includes uncertainty in the bandwidth of the common-mark crystal.

## 2. The smoothed gap

Use any integer torus side and any twist. We show the gap of $\sigma$ covers $[f_c-5d,f_c+5d]$. Suppose that at such a frequency there is a field $(H,E)$, $\|E\|_2=1$. Use Section 1 of [the quantitative packing comparison](power-packing.md) with $\sigma_v$ for $\sigma_0$, and $e=\sigma$. Up to the bound on $\|E^*\|_{\mathcal Y}$ there is no use of (Q6). In detail the transverse part has $\mathcal Y$ norm $\le 1+20F/M_c$, and $E^*=E_T-\Pi(\sigma_v-1)E^*$ has norm $\le42 F$ there by the multiplier bound and $D_0\le2^{-10}$. It has the same curl as $E$, with $\sigma_v E^*$ orthogonal to gradients.

The convolution differs from $\sigma_v$ only within distance $\lambda$ of voxel faces. Summing the one-sided strip bounds in that proof in both directions on each of three axes gives
$$
        \|(\sigma-\sigma_v)E^*\|_2
           \le 36(M_c\lambda)^{1/4}\,42 F\le 2000 F U^{-8} .
$$
Pairing the two divergence constraints with the gradient difference $E-E^*$ gives the same bound on $\|E-E^*\|_2$ since $\sigma\ge1$. In fact we may use $(H,E)$ itself as trial for $\sigma_v$. The pencil residual is at most $4000 F^2 U^{-8}$ by the coefficient difference estimate and $\|\sigma-\sigma_v\|_\infty\le1$. Since $F\le U$ and $d=F/U$, this is below $d$. The weighted operator residual is no larger and the trial has weighted norm at least one. This contradicts the original gap of radius $6d$ by the spectral theorem. The smoothed gap on all space follows by Bloch decomposition as in the packing proof.

## 3. Localization and actual spectral occupation

Use (F1)–(F2) with $w=A/2$, $V=D_0$, activation $p=1$ and uniform density
$$
               R_t=(2q_0)^{-1}=16 U D_0\le U^2 .
$$
We specify the changes caused by this density and its support. The common response proof of (10) uses comparison to $\sigma$ at zero marks, even though zero is outside the actual support. The estimate is deterministic for all parameters in the larger unit cube. The proof of (11) uses the density upper bound $R_t$. At fixed $f$ the deleted-site spectra are thus avoided almost surely. In (F7) the spectrum of $L_i$ needs to have measure zero only on the reciprocal support, which follows by the same Fubini argument using positivity there. In (F8) bound the restricted integral by $R_t$ times the full integral of the finite spectral approximants, and pass by Fatou on the reciprocal support. Thus take $C_s'=16 R_t$ throughout (F2) and the path proof. No other change is needed through Section 5 of Theorem S.

Here $q=A/8$ in (F2). As in the proof of Theorem D, $H_*\le17 F$, $D_*\le 5\cdot10^6 (AF)^3\le U^7$, $B_*^s\le U$ and the bracket is $\le27$. The separation factor is $\exp(-(3\pi/8)dA)\le U^{-64}$. In particular $\Lambda<1/4$ even with $C_s'$ and the exponential assertions follow from S.

For spectral occupation take a torus of side $A$ with any fixed twist, initially at zero mark. Fix $f\in J$. We show that at some $t$ **strictly inside** the mark support this frequency is attained. Use the inner cube of side $l=A/4$ where the dielectric is constant $c_0=1+D_0/2$ when $t=t_0$. Let $\zeta$ be the product of three squared first Dirichlet sines there, extended by zero, normalized in $L^2$. It belongs to $H^2$ since the values and first derivatives vanish at the boundary. For $|k|=f\sqrt{c_0}$ and a perpendicular unit vector $p$, use
$$
             E=\zeta e^{2\pi i k\cdot x}p,\qquad H=i C E/f,
                   \qquad C=(2\pi)^{-1}\operatorname{curl}.
$$
The magnetic equation holds exactly. The electric residual $g=C^2E/f-fc_0 E$ satisfies $\|g\|\le 40/A$. To see this expand the trigonometric polynomial on the cube. Its shifts $h$ have $|h|\le\sqrt3/l$ and are mutually orthogonal Fourier labels after removal of the carrier. The change in $C(k)^2$ is bounded by $2|k||h|+|h|^2$. Dividing by $f$ gives at most $10/l$. There are no surface distributions by the $H^2$ extension.

Use the one-site $U_i$ of (F6), denoted by $U_i$ also with the single site of the torus as index. Write the error pair as $U_i^*r_0$ with $r_0=g/\sqrt{v_i}$ on the core, zero elsewhere. Then $\|r_0\|\le 100/(A\sqrt{D_0})$. Set
$$
           a=t_0 U_i\Psi+r_0/f,\qquad \Psi=(H,E).
$$
The equation is $(D-fW_*)\Psi=f U_i^* a$ with the notation of (1). Hence $K_{ii}(f)a=U_i\Psi$, $\|a\|\ge .4\sqrt{D_0}$ by $v_i\ge D_0/3$ on the core and $Af D_0\gg1$ from (G1). For instance $AfD_0\ge 2^{20}n U D_0/200\ge 10^6$. Thus
$$
    \|(K_{ii}-t_0^{-1})a\|/\|a\|
          \le\frac{400}{AfD_0}
          \le \frac{80000}{2^{20}n U D_0}
          < q_0/8.                                                   \tag{G5}
$$
There is a spectral value within this distance of $4/3$. Inverting that value gives a mark within $q_0/8$ of $t_0$, since both reciprocal arguments exceed one. By (F6) the Maxwell torus operator then has frequency $f$. This argument has avoided a loss of inverse gap width by putting the residual inside the site map.

Repeat the torus by translations of $A$, using this same mark. Its Bloch field at $f$ has periodic energy density. In the independent medium every finite patch of marks within any positive tolerance of the prescribed one occurs almost surely, using infinitely many disjoint trials. Cutting the Bloch field off in the interior of such a patch gives a relative pencil residual $O(1/\text{side}+\text{tolerance})$, by the curl product rule and periodic energy density. Apply the spectral theorem and take countably many growing sides, decreasing tolerances and a countable dense set of frequencies. This proves spectral occupation of all of $J$ almost surely.


## 4. A mode count for every sample

Keep the cutoff $\zeta$ and use every wavevector
$$
       k\in (3/l)\mathbb Z^3,\qquad
                 \left||k|/\sqrt{c_0}-f_c\right|\le d/16 .
$$
Take one positive transverse polarization for each plane wave in the constant material $c_0$, with both magnetic and electric amplitudes, multiplied by $\zeta$. These fields in one cube are orthogonal in constant energy. Indeed after removing the carriers, each has shifts of size at most $1/l$ in every component, and the carrier separation is at least $3/l$ in some component. Distinct sites have disjoint cores.

In this constant material the residual at $f_c$ of **every linear combination**, relative to its constant energy norm, is at most $d/16+\sqrt3/l$. To check this use the Fourier series on each core, where each label is attached to only one carrier. Its change of first-order operator symbol in constant energy has norm at most the shift length. The fields vanish at the boundary so the residual is valid after extension. In the actual medium the additional pencil residual has ordinary norm at most $F D_0 q_0$ times the constant energy norm, since $|\varepsilon-c_0|\le D_0 q_0$ on each core. Converting the first bound to ordinary pencil norm costs at most $\sqrt{c_0}$, and the actual energy norm of a field is at least $1/\sqrt{c_0}$ times its constant norm. Thus the relative operator residual is at most
$$
       c_0(d/16+\sqrt3/l)+\sqrt{c_0} d/32<d/4 .
$$
These bounds hold at every twist, including when choosing different fundamental domains for the cuts. Projection to the open interval $(f_c-d/4,f_c+d/4)$ is injective on this trial space by the spectral theorem. In particular its dimension is a lower bound for the number of positive frequencies in that smaller interval.

To count carriers, cubes of side $3/l$ about the allowed wavevectors cover the shell with $d/32$ in place of $d/16$, by the distance to the nearest grid point and $dA\ge 2^{20}n$. The shell has volume at least $12 (f_c/2)^2 d/16$ by radial integration. Divide by $(12/A)^3$ and multiply by $N^3$ sites. This proves the first bound in (G4). The result is independent of loss, radiative boundaries and any statistical averaging. There is no assumption that a random eigenfunction coincides with a core trial field.

## 5. Independent amplitudes

Use [the winding bound (W1)–(W8)](winding.md). We record explicitly how the probability weights enter. Write $n_1=2(1+8PF)^3$, $n_2=2(1+14PF)^3$ as there. In (D12) integrate over the new mark interval, giving a factor $R_t$ and counting crossings only there. The proof by weighted substitution on lines is unchanged. The number of crossings is still at most $n_1$ since the full unit interval can be used for this count. The estimate (W4) has $C_s'$ in place of $C_s$, and (W5) acquires a factor $R_t$ by the reciprocal density bound. Thus in (W6) one can use
$$
             H_1'=1+R_t n_2+\frac{2\Lambda}{C_s'(1-\Lambda)} .
$$
Use $p=1$ in (W1), make this replacement and multiply the whole expression by $R_t$. This bounds the normalized statistic of (D7) at every fixed twist. Now integrate (W8) over the transverse twists for each of the three axes. Tonelli applies by nonnegativity. The resulting bound on (G3) is
$$
   \mathbb E\mathcal C(P)
    \le 6\pi\sqrt3\,R_t N^6 n_1 A_{\max} F B_* e^{\gamma w}
                        H_1' S(y)\, e^{-\beta P},                    \tag{G6}
$$
where $\gamma=4\pi d$, $\beta=3\gamma/56$, $y=e^{-(\gamma-\beta)A}$. Ordered positive frequencies are Lipschitz by the phase estimate in [the packing proof](packing.md) and only finitely many clipped ranks can vary by (9), so (G3) is well defined. One can use measurable coordinate differences before taking derivatives.

For the numerical bound, $n_1,n_2\le N^3 U^7$ since $PF\le N U^2$. Thus $H_1'\le N^3 U^{10}$. Also $A_{\max} F B_*\le U^3$ by (D10) and $D_0\le1$. The product $e^{\gamma w} S(y)$ is at most $2^{12}$ by $w=A/2$, $y\le1/2$ and $(\gamma-\beta)A>\gamma w$. Thus (G6) is bounded by
$$
     2^{18}N^{12}U^{22}\exp(-\beta AN)\le 2^{-500000 n N}.
$$
Indeed $\beta A\ge (12\cdot3/56)2^{20}n>600000 n$, and $18+12\log_2 N+22n<100000 n N$. This proves the independent bound. The same conclusion with the same loose final bound holds for the expectation of $X(I)$ of (W8) on any single prescribed phase segment of length at most one.

## 6. The periodic control and a quantitative nonflatness test

For a common amplitude, translate by $A$ along each axis on the side-$AN$ torus. Simultaneous eigenspaces for these commuting translations give exactly the spectra of the side-$A$ problem at $(\theta+m)/N$, $m\in\{0,\ldots,N-1\}^3$, counting multiplicity. In the sum of absolute coordinate derivatives of the clipped levels, ordering this union does not change the sum almost everywhere. Along a line, two Lipschitz functions have equal derivatives almost everywhere on their coincidence set by the difference quotient at accumulation points. Equivalently apply this observation to each of finitely many maximum and minimum operations. Fubini gives the assertion for all three coordinates outside a null set. Each unfolded derivative costs $1/N$. Each phase cube changes variables with Jacobian $N^3$ and the cubes partition the unit phase torus. This proves the factor $N^2$ in (G4).

For clarity we prove the otherwise very small positive lower bound. This prevents an unquantified nonflatness assertion from being needed in a finite comparison. It also applies to every single permitted common amplitude. Put
$$
                            B=U^{100}.
$$
Choose any ordered rank $j$ with $f_*=f_j(0)$ in the smaller interval of Section 4 at side $A$. We show that on $0\le z\le1$ in the first phase coordinate there is a value at which there is **no** Maxwell frequency within $h=2^{-B^7}$ of $f_*$. Other phase coordinates are zero in this assertion.

Scale the spatial cube of side $A$ to unit side. Use the eight-component reduction from Section 2 of [Theorem B](bloch-tail.md) for a real candidate $y$ with $|y-f_*|\le h$, radian frequency $\omega=2\pi A y$. It implies that any such positive Maxwell frequency gives a kernel of
$$
           -(\nabla+2\pi i z e_1)^2 I_8+V_0(x,y),                   \tag{G7}
$$
with
$$
             \|V_0\|_\infty,\ \|\partial_y V_0\|_\infty \le B .
$$
Here are bounds justifying this very large choice. The convolution kernel of Section 1 has coordinate derivative $L^1$ norms through order two at most $10^4\lambda^{-j'}$ at order $j'=1,2$ by the polynomial formula. The site cutoff in scaled coordinates has derivatives there bounded by $10^6$. Thus the scaled coefficient has first and second derivatives at most $U^{42}, U^{84}$, respectively, by $M_c\le U^7$, $A\le U^2$ and the product rule. The same derivatives of the index and logarithm of the index are bounded by $10 U^{42}$ and $10 U^{84}$ using $\varepsilon\ge1$. Also $\omega,2\pi A\le U^3$. In (G7) the zero-order terms are the three constant derivative matrices of norm one applied by multiplication to the derivatives of $V$ in that reduction, plus the product $(-h(v)P_++i\omega n_{\rm ind}\tau)V$ in its notation with $n_{\rm ind}=\sqrt\varepsilon$. Each matrix $h(v)$ has norm $|v|$. Differentiating with respect to $y$ just replaces a frequency in these terms by $2\pi A$. The two asserted bounds follow, for example with $10^{12}U^{84}<B$ as an intermediate bound.

For $|z|\le8 B$ split off the Fourier labels of length $\le64 B$. The number $m$ of scalar coordinates including components is $\le 8(129B)^3\le B^4$ for $B\ge 2^{26}$. The complementary free diagonal has real part at least $B^2$ by
$4\pi^2((|k|-8B)^2-(8B)^2)$
for $|k|>64 B$. The high inverse of (G7) therefore exists with norm $\le 2/B^2$ by a geometric series. It is analytic in $z$ on a neighborhood of this disk, by the diagonal inverse and norm convergence. Form the finite Schur complement $S(z,y)$ with this high block eliminated. Its norm is $\le B^3$ by the low diagonal bound $4\pi^2(72B)^2$, potential bound and inverse bound. Its $y$ derivative has norm $\le B^2$ by differentiating the four blocks, including the inverse with its two inverse factors. At $z_*=1/2+iB$ every free diagonal has imaginary part of modulus at least $4\pi^2 B$. The full inverse thus has norm $\le1/B$, whence so does the low compression $S^{-1}$. In particular
$$
      |\det S(z_*,f_*)|\ge 1,\qquad
            \max_{|z|\le8B}|\det S(z,f_*)|\le 2^{B^5}.
$$
For the second use $m\le B^4$ and the product of singular values.

Interpolate this determinant at $K=2B^5$ equally spaced points of $[0,1]$ including endpoints. The sum of absolute Lagrange weights at $z_*$ is at most $K(3BK)^K\le2^{B^6}$ since distinct nodes are separated by at least $1/K$. The error at $z_*$ is bounded by
$$
             2\cdot2^{B^5} (2B/(7B))^K < 1/2 .
$$
Indeed apply the Cauchy integral formula on $|z|=8B$ to the determinant divided by the product of factors $z-x_l$ for the nodes, using the residues at the nodes and at $z_*$. Each node factor in the numerator at $z_*$ has magnitude $\le2B$ and in the denominator on the circle at least $7B$. Thus at least one real node has determinant of magnitude at least $2^{-2B^6}$. Changing $f_*$ to $y$ changes the determinant there by at most $m(B^3)^{m-1}B^2 h\le 2^{B^5}h$ by columnwise multilinearity or its derivative. Hence it cannot vanish. The kernel implication in (G7) proves the required frequency exclusion at that node.

The ordered rank chosen at phase zero thus changes by at least $h$ on this line even after clipping to $\overline I$, since $f_*$ has distance at least $d/4>h$ from its endpoints. The phase Lipschitz constant is $1/A$ by the rotation proof in [the packing proof](packing.md). The change between the same first-coordinate endpoints is at least $h/2$ for both transverse phases in $[0,h/16]$. Integrating in (G3) gives at least $h^3/(512d)\ge 2^{-B^8}$. This proves (G4).

## 7. Numerical bounds for one specified allowance

**Computer-assisted (certified) arithmetic and proved inequalities.** For $\delta=2^{-10}$ in (G1)–(G2), $n\ge 4028$. Here is a conservative table of base-ten exponent bounds for every returned design. There is no assumption that the first candidate $\rho$ succeeds. The columns use $2^{10}>10^3$ and Markov. In each row with final entry $b$, the probability of $\mathcal C>10^b$ is at most $10^b$.

| sites per side $N$ | $\log_{10}\mathbb E\mathcal C$ at most | $b$ |
|---:|---:|---:|
| 1 | −604200000 | −302100000 |
| 2 | −1208400000 | −604200000 |
| 4 | −2416800000 | −1208400000 |
| 8 | −4833600000 | −2416800000 |
| 16 | −9667200000 | −4833600000 |
| 32 | −19334400000 | −9667200000 |
| 64 | −38668800000 | −19334400000 |

See [code](../code/weak_cycle.py) and [output](../data/weak_cycle.log). The table bounds **mean motion from above**, without a simulation or numerical band estimate. The actual integer spacing $A$ in conventional units depends on the returned $\rho$. Neither the physical size nor the required phase resolution is practical. A very small upper bound alone at a single size could be due to very weak coupling between the cores even with equal marks. The quantitative separation in (G4) is guaranteed only at much larger sizes. The lower-rank, larger-contrast [Example 3](examples.md) is used for direct simulations.

**Numerical.** The remaining tests in the script check residuals, orthogonality, folding and interpolation in small cases. The interpolation proof uses the determinant bound at $B\ge 2^{26}$. Extrapolating the estimate $8(129B)^3\le B^4$ down to $B=2^{20}$ failed an initial test and is not used.

