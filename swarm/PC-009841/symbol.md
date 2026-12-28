# Conditioning the all-click measurement on a fixed number of modes

**Proved analytically.** These are the detector estimates for [recursive.md](recursive.md). They replace occupation saddles in many variables by a local integral against coherent states, with a positive leading density for diagonal blocks. We can then compare off-diagonal terms to the **actual** diagonal traces, even for rare occupations.

## 1. Statement

Let $h\asymp m$ be the number of spatial sites and let $n/h$ tend to a finite limit strictly greater than one. Let $M$ be the all-positive occupation projector at total $n$ divided by $E_n=\binom{n-1}{h-1}$. Use
\[
             m^{-0.18}\le\eta\le m^{-a_0},\quad
             0<a_0<0.01,\qquad b=a_0/1000 .
\]
Take a bounded integer $L$ with $m\eta^{L+1}\ge m^{0.1}$. Use $3\le W\le L+1$ and a fixed small $\nu>0$ with $K\nu<b/10$, $K=10^5(L+2)^4$. Let $Q$ be an isometry into $\mathbb C^h$ of fixed width $l$ (possibly zero).
* Write $q_j=\sqrt h Q_{\cdot j}$ as orthonormal functions in normalized counting measure. They have sup norms at most $m^\nu$ and integer weights $1\le w_j\le \min(W,L)$.
* Every pointwise product of at least three columns and conjugates with one more unconjugated factor than conjugated and total weight $w<W$ belongs to the span of columns of weight at most $w$. Conjugating preserves weight.
* Consider a label $A$ of matched occupations with $A_j\le m\eta^{w_j}m^\nu$ and its block on $r=n-|A|$ remaining photons. Set $B=h-l$, $T_A=\operatorname{tr}M_{AA}$, $\mu_A=M_{AA}/T_A$, $P_\perp=I-QQ^\dagger$.

The following bounds hold uniformly for large sizes.
1. $T_A\ge \exp[-C m\eta m^\nu\log m]$. For any unit mode $u\in Q^\perp$ and every fixed $j\ge1$,
\[
       \operatorname{tr}\mu_A N_u^{\underline j}
                          \le C_j(1+m\eta^W m^{K\nu})^j .         \tag{1}
\]
Here $N_u$ counts photons and underlining denotes a falling factorial. For $u$ the normalized projection of a coordinate vector the right side can be replaced by $C_j$.
2. For another allowed label $A'$, put $s=n-|A'|,\ k=(r-s)/2,\ \Lambda=T_A T_{A'}$. With the component from $(s,r)$ to $(r,s)$ as in [twoaxes.md](twoaxes.md), put
\[
   F(S)=\operatorname{tr}[(M_{A'A}\otimes M_{AA'})\Gamma_{\rm bulk}(S)],
                 \qquad S=\begin{pmatrix}1&U\\ V&1\end{pmatrix}.
\]
For $\epsilon_0=|U|+|V|\le c m^{-10b}$ we have
\[
  |F(S)e^{-rs UV/B}|\le m^{C_l}\Lambda e^{-|2k|}
   \exp\left[Cm\eta^W m^{K\nu}\epsilon_0+
            Cm\eta^2 m^{K\nu}\epsilon_0^2+o(m)\epsilon_0^3+
                                               Cm\epsilon_0^4\right].\tag{2}
\]
For $S$ within $O(m^{-50b})$ of a unitary with off-diagonal modulus at least $c'm^{-10b}$,
\[
                    |F(S)|\le\Lambda e^{-c'' m^{1-22b}}.         \tag{3}
\]
The constants $c,c'$ can be any fixed positive constants. In particular $C_l$ is independent of any later choice of harmonic degree or moment order.

## 2. A local integral

Use $d=1,2$ colors with thermal matrix $C=\operatorname{diag}(t_i)S$, $S=1$ for one color. Put $a=(1-t)^{-1}$, $t_*=1-h/n$, $b_*=t_* /(1-t_*)$. Let $P$ be all clicks without a total constraint. Trace $P^{\otimes d}$ against the outer product of the specified matched ket and bra labels tensored with $\Gamma_{\rm bulk}(C)$. In two colors use kets $A,A'$ and bras $A',A$. Extract powers of $t_i$ at bulk row counts $r,s$ and divide by $E_n^2$ for $F(S)$. The full totals are then enforced since $P$ preserves each color number. In one color use $A$ on both sides and extract $r$ for $T_A$, dividing by $E_n$. Take initial radii $t_*$.

Define at one spatial site
\[
 \mathcal B_C(g)=\int\prod_{i=1}^d(d^2z_i/\pi-\delta_0(dz_i))
             \exp[-\bar z(I-C)z+\bar z g-\bar g z].
\]
Bars on contour variables are initially conjugates and can be continued independently. This signed measure omits the vacuum in a coherent trace. In one color $\mathcal B_t(g)=a e^{-a\bar g g}-1$. At zero with $C=t_*I$ the value is $b_*^d$.

For $|\arg t_i|\le m^{-4b}$ and the matrices of (2), we claim that up to negligible errors the unextracted trace is
\[
        \int d\zeta\,dw\ H(\zeta)\,
          e^{-\bar\zeta C\zeta+\bar w\zeta-\bar\zeta w}
                          \prod_{j=1}^h\mathcal B_C((Qw)_j).      \tag{4}
\]
Here $C$ acts in color at each matched mode. Measures are complex Lebesgue divided by $\pi$ in each component. Use balls or fixed-coordinate cubes of radii $\sqrt h m^{-2b}$ for $\zeta$ and $\sqrt h m^{-b}$ for $w$, allowing fixed multipliers. $H$ is the trace of the matched matrix unit against $|\zeta\rangle\langle\zeta|$ using unnormalized coherent vectors. In one color it equals $|\zeta^A|^2/A!$. In two colors its modulus equals $\prod_{i=1}^2|\zeta_i^A\zeta_i^{A'}|/\sqrt{A!A'!}$ where $\zeta_i$ groups modes in color $i$. Negligible errors cost at most $b_*^{dh} e^{-c_1m^{1-22b}}$ before coefficient radii and divisors, or $e^{-c_2m^{1-22b}}$ afterwards. Indeed $b_*^h t_*^{-n}/E_n$ is polynomial by Stirling and matched labels together cost only $\exp[O(m\eta m^\nu\log m)]$. For (2) we obtain the stronger error exponent $m^{1-9b}$ to allow also $e^{-rsUV/B}$.

To prove (4), let $K_C=\operatorname{Tr}_{\rm bulk}[P^{\otimes d}\Gamma_{\rm full}(C)]$. The matched operator being tested is $K_C\Gamma_{\rm matched}(C^{-1})$. With $D_v$ the Weyl displacement of the matched modes,
\[
 e^{|v|^2/2}\operatorname{tr} K_C D_v
             =\prod_j\mathcal B_C\big(C(Qv)_j,(\bar vQ^\dagger)_j\big)
\]
using two arguments for independent $g,\bar g$. This follows by the coherent kernel of $\Gamma(C)$ and $D_v=e^{-|v|^2/2}e^{a^\dagger v}e^{-\bar v a}$, as in (3)–(4) of [displacement.md](displacement.md). Weyl inversion integrates $\operatorname{tr}K_C D_v$ times $D_{-v}\Gamma_{\rm matched}(C^{-1})$. Test on finite matrix units by extracting coherent coefficients in the Gaussian identity of that file. On the original real contour the transform before multiplication by $e^{|v|^2/2}$ is bounded by $b_*^{dh}\exp[O(m\epsilon_0)]$ by the unitary and derivative bounds there. The specified matrix element of $D_{-v}\Gamma(C^{-1})$ has a bare factor $e^{-|v|^2/2}$ times a polynomial of degree at most the sum of the matched ket and bra counts, with coefficients bounded by $\exp[O((1+\sum |A|)\log m)]$ by normal ordering. Restrict to the indicated $w$ cube in $v$ with loss at exponent $m^{1-2b}$.

Change $v=C^{-1}w,\ \bar v=\bar w$ in the complexification, with Jacobian $\det(C)^{-l}$. Interpolate the multiplier linearly from identity to $C^{-1}$. On the cube the individual arguments are $O(m^{\nu-b})$. For real $C=t_*I$ the log of the site product has quadratic part $-a_*\bar w[(1-\theta)I+\theta C^{-1}]w$ at interpolation parameter $\theta$, where $a_*=(1-t_*)^{-1}$. There is also the negative quadratic $-\bar v v$ from the two displacements. The real part stays strictly negative definite under the indicated small perturbations. Higher terms cost $o(1)|w|^2$ by the sup norm and orthogonality. The site product at zero costs at most $O(m\epsilon_0)$ in log over $b_*^{dh}$. Matched polynomials cost $O((1+\sum|A|)\log m)$ in log. Integrating the holomorphic volume form on the sides therefore gives negligible error.

On the new contour the matched coherent kernel in test variables $\bar u,x$ including the Jacobian and both displacement Gaussians is
\[
                  \det(C)^{-l} e^{(\bar u+\bar w) C^{-1}(x-w)}.
\]
Gaussian integration in $\zeta$ gives this from $|\zeta\rangle\langle\zeta|$ with the exponential in (4). On the real $w,\zeta$ contours the mixed term is imaginary and the site product is bounded by $b_*^{dh}\exp[O(m\epsilon_0)-c|w|^2]$ by the same local bounds. The $\zeta$ tail is negligible at exponent $m^{1-4b}$. This proves the formula without assuming a globally positive representation of the click.

For the large phases use the original Weyl integral. If the reference unitary $\operatorname{diag}(e^{i\phi_i})S_0$ has distance $D_0$ from $I$, its zero-displacement site modulus is at most $b_*^d(1-c D_0^2)$ by the variance argument after (4) of displacement.md. The change due to displacement averaged over sites is at most $C |v|^2/h$ by common phase invariance and the unitary bound. A matrix perturbation adds $O(\|S-S_0\|)$ uniformly, which is $o(D_0^2)$ for $D_0\ge m^{-4b}$ in (2) or $D_0\ge c'm^{-10b}$ in (3). For $|v|\le c_3\sqrt h D_0$ with small $c_3$ use arithmetic-geometric mean on site moduli. Beyond, the bare $e^{-|v|^2/2}$ from the tested displacement absorbs all polynomial and perturbation costs. This proves the phase deletions and gives (3) once the lower bound on $T_A$ is shown.

## 3. Scalar saddle at prescribed amplitude

Write $Z=\zeta/\sqrt h,\ Y=w/\sqrt h$, $q=\sqrt h Q$. The local exponent per site is
\[
   \mathcal L(C,Z,Y)=-\bar Z C Z+\bar Y Z-\bar Z Y+
                        h^{-1}\sum_j\log\mathcal B_C((qY)_j).
\]
Denote the critical value in $Y,\bar Y$ by $f(C,Z)$. The saddle exists with $|Y|+|\bar Y|=O(|Z|)$ for conjugate amplitudes, also with the analogous bound for independent variables. This holds even on a fixed small color neighborhood of $t_*I$ for the local equations. At $t_*I$ the displacement quadratic is $-(a_*/t_*)\bar Y Y$. The Hessian stays uniformly close to this one on the local cube by the small individual arguments and orthogonality in the two differentiated directions. Invert the linear term and use contraction. Translate the cube to pass through the critical point. Side errors relative to the exponential there are $e^{-cm^{1-2b}}$ since the shift is $O(m^{-2b})$. On the translated cube the real part drops at least quadratically. Thus the inner integral in (4) including the outside exponential equals
\[
                       e^{h f(C,Z)}(d(C,Z)+o(1)) ,               \tag{5}
\]
where $d$ is the Hessian Gaussian integral with the stated normalization. Indeed the third derivative in $Y$ of the per-site exponent is $O(m^\nu)$ by taking one sup norm and two quadratic means. On the scale $\log m/\sqrt h$ this gives $o(1)$ log error. The prefactor is bounded above and away from zero, tending to a positive real constant uniformly when $C-t_*I=o(1)$.

In one color at real $t$ the value $f(t,Z)$ is real by conjugation and uniqueness (the displacement variables interchange with a sign). Solving the quadratic saddle gives
\[
      f(t,Z)=\log\frac{t}{1-t}-[t+t(1-t)]|Z|^2+
                                   O(m^{2\nu}|Z|^4).             \tag{6}
\]
This holds with two $Z$ derivatives, reducing the powers accordingly, by analytic expansion of the site logs and bounded inverse Hessian. Fixed $t$ derivatives are valid by Cauchy on the local equations. For $r=n-|A|$ solve $\partial_{\log t}f(t,Z)=r/h$ for real $t=t_r(Z)$ by (6). Then
\[
     t_r(Z)=t_*+O(|A|/m+|Z|^2),\qquad
                I_r(Z)=f(t_r(Z),Z)-(r/h)\log t_r(Z).
\]
The second log derivative tends to $a_*(a_*-1)>0$. Move the short coefficient arc in (4) to this radius separately for every $Z$, using analyticity of the finite inner integral. On the connectors at phases $\pm m^{-4b}$ the loss is at least $c m^{1-8b}$ by the radial second derivative and (6). Choose the fixed multiplier of the $Z$ ball sufficiently small so the log radius change is a sufficiently small fraction of $m^{-4b}$. The color perturbation in (2) costs $O(m^{1-10b})$ by (5) and explicit differentiation at the saddle. The real baseline after removing the radial cost is at most $h I_r(0)=h\log b_*-n\log t_*+O(|A|)$ by the negative quadratic in (6).

In one color, Gaussian integration of the phase on the new arc therefore gives
\[
          T_A\asymp\frac1{\sqrt h E_n}\int
                  e^{h I_r(Z)}\frac{|\zeta^A|^2}{A!}\,d\zeta .   \tag{7}
\]
Indeed the real part of the exponent per site loses at least $c\phi^2$, its third derivative stays bounded, and the central Gaussian has positive leading prefactor by (5). The deleted absolute errors are negligible also relative to (7): integrate where all $|\zeta_j|$ are between one and two, and use $\log A!\le C|A|\log m$, (6) and Stirling for the claimed lower bound. This also proves (3). At width zero use an empty integral with only its exponential.

## 4. Amplitude bounds by weight

For weight $i$ put
\[
          R_i=\eta^{i/2}m^{10\nu i^2},\qquad
             \mathcal D=\{Z:|Z_j|\le R_{w_j}\}.
\]
The radii decrease by at least a factor $m^{-a_0/3}$ per step and lie well within the $Z$ cutoff. The real Hessian of $I_r$ differs from $-2[t_*+t_*(1-t_*)]I$ by $o(1)$ by (6) and radial stationarity. In the box we also have the componentwise estimate
\[
             \partial_{\bar Z_j} I_r(Z)
               =-[t_r+t_r(1-t_r)] Z_j+o(R_{w_j}).               \tag{8}
\]
Indeed solve first at fixed nearby $t$, also complex. In the inverted saddle equations each linear term is a scalar times the corresponding amplitude or conjugate. All remaining terms are projections on $q_j$ or its conjugate of odd pointwise products of $qY$ and its formal conjugate with charge $1$ or $-1$, by the one-color site formula. On $|Y_i|,|\bar Y_i|\le C_4R_{w_i}$ for sufficiently large $C_4$, terms of weight less than $w_j$ vanish by the span assumption. At weight $w_j$ with $d'\ge3$ factors one has $\sum w_i^2\le w_j^2-2(d'-1)$ with multiplicities. The sup norm cost is at most $m^{d'\nu}$, so such terms are $o(R_{w_j})$. Higher weights through degree $2L+3$ gain a further $\sqrt\eta$ against costs $m^{O(\nu (L+2)^3)}$ (one can use exponent $(2L+3)(10L^2+1)\nu$). The tail is geometric by $\|qY\|_\infty\le C m^\nu R_1$ and the fixed disk of analyticity. Thus the saddle map preserves this box and is a contraction in ordinary norm on the outer small ball as before. This proves the component bounds, and differentiation at fixed saddle followed by radial stationarity gives (8).

Let $b^+,b^-$ be the row and column of site means of $\bar z,z$ in the normalized one-color site integrals at the critical point. In ordinary Euclidean norms,
\[
      \|P_\perp b^-\|+\|b^+P_\perp\|
                    \le C\sqrt h\,\eta^{W/2}m^{K\nu/8}
                                      \quad(Z\in\mathcal D).      \tag{9}
\]
The linear terms are in the matched space, and the odd nonlinear terms of weight below $W$ project out by the span assumption. Apply the same sup norm and tail estimates as above. Both projected means have sup norm $o(1)$ since the unprojected means are $O(m^\nu R_1)$ sitewise and projection adds at most this order by orthogonality. The means divided by $\sqrt h$ are uniformly Lipschitz as functions of $Z$ on the full ball at fixed $t$, by the bounded site derivatives, orthogonality and inverse Hessian.

For the tails consider $e^{h I_r(Z)}\prod_j[h^{A_j}|Z_j|^{2A_j}/A_j!]$. Outside $\mathcal D$ clip radii larger than $R_{w_j}/2$ to $R_{w_j}/2$, obtaining $Z_0$. At $Z_0$ the gradient of $I_r$ in every extended radial coordinate is at most $-cR_{w_j}$ by (8), and the Hessian is strictly negative throughout. Since $A_j=o(h R_{w_j}^2)$, the log of the displayed integrand drops by at least $ch|Z-Z_0|^2$ plus a linear radial cost, using $\log(1+x)\le x$. This holds also for the geometric mean for two labels with their respective $I_r,I_s$, with the same clipping. Even an added $o(h)|Z-Z_0|^2$ in the exponent leaves tails smaller than every inverse power relative to the integral without this addition. For detail, compare the clipped boundary value to an inward radial shell of thickness $m^{-3}$ on each clipped coordinate with all others fixed. Radial log derivatives there are $O(m^2)$ by (6) and the powers, and volume costs at most polynomial since $hR_L^2\ge c m^{0.1}$. Sum over the fixed possible sets of clipped coordinates. At least one travels at least $R_L/2$. The same argument tolerates fixed polynomial factors on these tails.


## 5. Occupation moments

For (1) replace the thermal action in the bulk by the one with single-particle matrix $t(I+xuu^\dagger)$ and differentiate $j$ times at zero. This marks exactly $N_u^{\underline j}$ since the bulk number sectors are already selected by $t$. In the Weyl calculation, the perturbation on the full modes has no action on $Q$. In particular it leaves the displacement source $t Qv$ unchanged. It inserts in the product of site integrals exactly
\[
                       t^j \left(\bar z u\,u^\dagger z\right)^j.
\]
This follows by differentiating the coherent kernel before carrying out the site integrals. All tails and deformations of Sections 2–3 are valid with this insertion. For precision about the far contours, expand the power into at most $h^{2j}$ terms. At most $2j$ sites are differentiated. On the original real contour their displaced traces are bounded by a constant depending on $j$ times a polynomial in $1+|v|$, by normal ordering the insertions against a displacement and summing a geometric trace with fixed powers of creation or annihilation operators. Equivalently, a site integral with a monomial in $\bar z,z$ is obtained by differentiating the full-plane Gaussian integral and its vacuum subtraction in the linear sources. At $v$ real the Gaussian exponential including $e^{-|v_{\rm site}|^2/2}$ has modulus at most one since $\operatorname{Re}(1+t)/(1-t)>0$ for $|t|<1$. The remaining sites obey the same product bounds, losing at most a constant in log in the arithmetic-geometric mean estimate from the removed sites. On the local contours the site denominators stay away from zero. All insertions there cost at most a polynomial by the analytic formulas.

On the translated contour in (5), the insertion divided by the undifferentiated integrand is the corresponding moment under independent normalized complex site functionals. Each cumulant at a site of fixed order is bounded. For the two sums $\bar z u,u^\dagger z$ the joint cumulants of orders $j'\ge2$ are then bounded by $C_{j'}\sum_i|u_i|^{j'}\le C_{j'}$, by independence and unit norm. These statements follow also by expanding the finite Taylor coefficients of the log moment generating functions. First moments at the saddle are bounded by (9), or by a constant for the projected coordinate vector, whose normalizing divisor is $1-o(1)$. At displacement distance $d_1/\sqrt h$ from the saddle in scaled variables they change by at most $C d_1$, by orthogonality and bounded site derivatives. Thus on $\mathcal D$ the extra cost in the translated Gaussian integral is at most
\[
      C_j\left(1+m\eta^W m^{K\nu/4}+d_1^2\right)^j ,
\]
or $C_j(1+d_1^2)^j$ for a projected coordinate. Integrating in $d_1$ against the absolute Gaussian bound costs a constant at each fixed order. The same is true of the phase integral relative to its Gaussian factor. Outside $\mathcal D$ use the polynomial bound and Section 4. Comparing to (7) proves (1), including its constant version.

## 6. Off-diagonal color derivatives

We give the details that yield the required accuracy of the quadratic term in (2). Write $C=C_0+X$ with $C_0=\operatorname{diag}(t_1,t_2)$ and $X_{12}=t_1 U,\ X_{21}=t_2 V$. At fixed $Z$ use the critical value in (5). In computing it make the translations
\[
                 Y\mapsto Y-X Z,\qquad \bar Y\mapsto\bar Y+\bar Z X
\]
in the expression for $\mathcal L$. This does not change the value. The extra exponent in each site's unintegrated Gaussian is now exactly
\[
                 (\bar z-\bar e_j)X(z-e_j),\qquad e_j=(qZ)_j,    \tag{10}
\]
including the distributed constant. Indeed the outside constant changes by $+\bar Z X Z$, distributed using orthogonality of the columns. This translation removes a potentially large Hessian term from differentiating the constraints.

At the scalar critical points the means of $z-e$ and $\bar z-\bar e$ are precisely the residual projected means in (9). This follows by differentiating in the two displacement variables, which gives $Q^\dagger b^-=\sqrt h Z,\ b^+ Q=\sqrt h\bar Z$. Write
\[
  D_Z=\sum_{i=1,2}\operatorname{dist}(Z_i,\mathcal D)^2,\qquad
  E=\eta^W m^{K\nu/4}+D_Z .
\]
Here $Z_i$ is the matched amplitude vector in color $i$. The squared norms of these means divided by $h$ are $O(E)$, by the Lipschitz observation after (9) and nearest-point projection onto the box. Hence the linear coefficients of $f$ in $U,V$ are $O(E)$ by independence and (10). The derivatives of these coefficients before saddle optimization in $Y,\bar Y$ have norm $O(\sqrt E)$, since one mean vector is retained, and changing the other costs $O(\sqrt h)$ in norm for unit changes in the scaled displacement. The inverse Hessian is bounded, so optimizing the saddle changes second coefficients by $O(E)$ compared with the partial second derivatives at fixed translated variables.

Let $v_{ij}$ be the scalar centered mixed covariance of $\bar z,z$ in color $i$ at site $j$. The covariances of $z,z$ or $\bar z,\bar z$ vanish at zero field, and all three covariances change from their zero-field values by $O(|(qY)_j|^2+|(\bar Y q^\dagger)_j|^2)$, by symmetry and analyticity. On $\mathcal D$ the latter is $O(\eta m^{22\nu})$. Throughout the ball the covariance vectors divided by $\sqrt h$ are uniformly Lipschitz in $Z$. Thus the mean squares of the anomalous covariances and the empirical variances (squared moduli) of $v_{ij}$ are
\[
                       O(\eta^2 m^{44\nu}+D_Z).
\]
The coefficient of $UV$ at fixed translated variables is $t_1t_2 h^{-1}\sum_j v_{1j}v_{2j}+O(E)$ by (10), independence of the sites and colors, and bounded covariances. Indeed the covariance of a product of two independent variables with the reverse product is the product of the mixed covariances plus terms with one covariance and two means. The $U^2,V^2$ coefficients use the corresponding anomalous products and are $O(\eta^2 m^{44\nu}+E)$. The mixed product can be replaced by the product of site averages with the same error.

On the new arcs put $t_1=t_r(Z_1)e^{i\phi_1},t_2=t_s(Z_2)e^{i\phi_2}$. The scalar derivative in $\log t_i$ of the critical value is
\[
                  t_i h^{-1}\sum_j v_{ij}+O(E).
\]
Indeed the $-\bar Z C Z$ derivative subtracts the matched part of the products of the means, leaving just the products of the projected means. This derivative equals $r/h+O(|\phi_1|)$ or $s/h+O(|\phi_2|)$ by radial stationarity. Replacing $h$ with $B$ in the resulting extensive mixed coefficient $rs/h$ costs $O(1)$. Thus
\[
 \begin{split}
  \left|h[f(C,Z)-f(C_0,Z)]-(rs/B)UV\right|
       &\le C m E \epsilon_0+
         C m(\eta^2 m^{44\nu}+E+|\phi_1|+|\phi_2|+m^{-1})\epsilon_0^2\\
       &\qquad +o(m)\epsilon_0^3+Cm\epsilon_0^4 .                 \tag{11}
 \end{split}
\]
For the last two terms use (5) on the local equations on a fixed color polydisk, where the critical value differs from its zero-amplitude value by $O(|Z|^2)$ by the displacement bound and stationarity. At zero amplitude it depends on $U,V$ only through their product by color phase invariance. Cauchy gives the stated third and fourth order bounds. No differentiation of a possibly small oscillatory integral is used.

At $C_0$ the absolute exponential including coefficient radii is at most
\[
             \exp[h I_r(Z_1)+h I_s(Z_2)-cm(\phi_1^2+\phi_2^2)].
\]
In (11) the linear phase costs are absorbed by half this Gaussian and $O(m\epsilon_0^4)$. The $D_Z$ terms cost at most $o(h)D_Z$, absorbed by the tail argument of Section 4. For each color replace $I_r$ or $I_s$ by their average at that same amplitude. Over the two colors together the log cost is $o(1)|2k|$ since $\partial_r(h I_r(Z))=-\log t_r(Z)=-\log t_*+o(1)$ uniformly, with the constant terms canceling. The absolute polynomial $H$ now gives in each color exactly the geometric mean of the monomials of the two diagonal labels. Cauchy–Schwarz and (7) give the bound (2) with $e^{o(1)|2k|}$ in place of $e^{-|2k|}$. The Gaussian prefactors cost at most a fixed polynomial, for example $m^{10(l+1)}$ for large $m$. The negligible errors remain so by the stronger near-matrix exponent recorded in Section 2. Finally every monomial $U^a V^b$ of $F$ has $a-b=2k$. Apply the estimate at $U e^{2\operatorname{sign}k},V e^{-2\operatorname{sign}k}$, with a fixed change of angular constant. This proves (2).

