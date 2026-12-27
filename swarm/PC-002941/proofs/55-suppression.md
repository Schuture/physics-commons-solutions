# 55. The usual scalar linewidth can cancel exactly

**Proved.** The finite-order alternative in Section 50 is needed even for identical hard balls with an independent continuous input at every cube. We give examples with **$N=5$ and $N=6$**, in both dimensions, for all fixed nonzero admissible contrasts on the very same laws. In (50.2) their energy linewidths are of orders $\kappa^{d+8}$ and $\kappa^{d+10}$ respectively, with $c(n)>0$ for **every** incident direction. The examples have no sample periods and retain some Bragg peaks beyond the exact gap. They also illustrate how controls on more than the density itself change the attenuation order.

## 55.1 A kernel and two moment constraints

Use $X(q)=\chi_1(|q|/0.12)$ in Section 52 with $\chi_1$ the unperiodized cutoff of Section 1 ($\chi_1=0$ outside $[-3,3]$). Put
$$
            G=\mathcal F^{-1}((1-X^2)/|q|^2).
$$
This kernel is real even and has the properties in Section 24.2. At distances $\ge1$ its derivatives of every fixed order are bounded by $C_l e^{-c_l\sqrt{|x|}}$. To verify the stronger tail, the cutoff derivatives satisfy bounds $C^{j+1}(j!)^2$ by the bump estimate of (C4), the product rule and radial composition away from zero. For the last step one can take a complex neighborhood of fixed radius for the analytic radial argument on compact annuli. The coefficient of degree $j$ in its increment to power $l$ is bounded by $C^j$ for $l\le j$ by the Cauchy estimate. Use the Taylor coefficients of the bump up to $j$, then restore $j!$. For $(i q)^\alpha (1-X^2)/|q|^2$ the $j$th derivative in one coordinate is integrable with this same bound for $j>d+|\alpha|$, by the analytic radius comparable to $|q|$ above the cutoff. Multiply the spatial kernel derivative by the $j$th power of a largest coordinate, and take $j$ a small multiple of $\sqrt{|x|}$ as in (C4). This proves the tail.

Use indices $j\in\mathbb Z^d$, cell midpoints $z_j=j+(1/2,\ldots,1/2)$, and $\delta=0.18$. For the example with $N=5$ take two family centers $u_0=0,u_*=-\delta e_1$ relative to the midpoint. For $N=6$ take $u_0=0$, $u_i=\delta e_i$ for $1\le i\le d$, and $u_*=-\delta e_1$. Each family $l$ puts two balls of radius $a/4$ and volume $f$ at
$$
             z_j+u_l+(c_{l,j}\pm a X_{l,j})e_1 ,
                                                               \tag{55.1}
$$
where $X_{l,j}$ are scalar variables near $s=3/2$, distinct from the cutoff notation. Choose $a>0$ sufficiently small. For each family solve (1.2) on each line in direction $e_1$, with input $a X_{l,j}$. Thus already for arbitrary such variables we have $K=1$ by Section 8.1, and the balls are separated and entirely inside their specified cubes. We use independent $X_{*,j}$ uniform on a small fixed interval $[s-\epsilon,s+\epsilon]$. The other variables will be determined by a translation-equivariant rule.

For any real polynomial $P$ of degree at most two use the cell quantities
$$
 M_j(P)=\frac{1}{2 f^2 a^{2-d}}
  \int_{Q_j}\!\int_{\mathbb R^d}
     I(x)G(x-y)I(y)\,\frac{P(x-z_j)+P(y-z_j)}2\,dy\,dx .
                                                               \tag{55.2}
$$
Constrain the following quantities in **every** cell to equal their values on the constant input $X_{l,j}=s$ for all $l,j$.

* For $N=5$ use $P=1$.
* For $N=6$ use $P=1,x_1,\ldots,x_d$, with the coordinates in the argument of $P$.

We verify solvability and locality before using the constraints.

## 55.2 Dominant derivatives and controls

Uniformly in $1\le X_{l,j}\le2$, the derivatives of $M_j(P)$ with respect to the variables $X_{l,i}$ have the form
$$
             \delta_{ij}\,P(u_l)\,\varphi'(X_{l,j})
                      +\mathcal E_{j;l,i},\qquad
               \varphi(x)=\Phi(2x)
                                                               \tag{55.3}
$$
with $\Phi$ from Section 24.1 in radial notation. There is $c>0$ with
$$
       \sup_j\sum_{l,i} e^{c\sqrt{|j-i|}}
                    \sup_{\{X\}}|\mathcal E_{j;l,i}|=o(1)
                           \quad(a\downarrow0).
                                                               \tag{55.4}
$$
Here and below the lattice norm may be Euclidean.

Indeed the line corrections have size $O(a^2)$ with the same bound for the derivatives in weighted row sums. Use (1.2) and its differentiated contraction as in (C4), in which the exponential weight can be fixed for all sufficiently small $a$ by bounding the kernels at a fixed larger value of $a$. The operator derivative in the unscaled input is $O(a)$, and passing to $X$ costs another $a$. Move the integration balls to the origin for differentiation. For mutual interactions of different families or different cubes all distances are bounded below by a fixed constant. Each differentiated integrand then costs $O(a)$ before the volume factors, with the summable stretched tail also after including the polynomial. This gives $O(a^{d-1})$ in (55.4). The smooth remainder of $G-\Phi$ on bounded sets has the same local estimate. For a self term the kernel is translation invariant within the translated ball and only the polynomial changes. The double integral of $|\Phi|$ on the ball is bounded by $C f^2 a^{2-d}(1+|\log a|)$ by scaling. Hence this derivative costs at most $O(a(1+|\log a|))$ after normalization. For the two directed partner terms replace the polynomials by $P(u_l)$ and use the exact mutual Newton integral of Section 24.2. This gives the displayed derivative, including the logarithmic case since the additive constant has zero derivative. The polynomial errors are $O(a)$ and so are their derivatives in the weighted sums. For this estimate the partner kernel costs $O(a^{2-d}(1+|\log a|))$ and its derivative in $X$ costs $O(a^{2-d})$ since the gap between the balls is comparable to $a$. This proves (55.3)–(55.4). All differentiations can be taken in the uniform sequence norm by the same bounds and the smooth separated-ball formulas, with bounded second derivatives for each fixed $a$.

At the constant input the leading control matrix in one cell is $\varphi'(s)$ times the columns $(P(u_l))_P$ for $l\ne *$. It is invertible by the listed centers and $\varphi'(s)\ne0$. Call this matrix $J$. Iterate by subtracting $J^{-1}$ times the constraint errors in each cell. On a sufficiently small fixed ball around the constant controlled variables the derivative in those variables has weighted absolute row sums $<1/2$, by (55.3)–(55.4) and continuity of $\varphi'$. First choose the ball and then $a$ small. Choose $\epsilon$ small so the change at the center is less than half the radius by the bounded derivatives for the free family. This gives invariance and a unique solution there for every input. The weighted bounds also give a stretched-exponentially summable majorant for dependence on the free variables, by summing the series of nonnegative derivative majorants with the submultiplicative weight. For example one may compare two iterates and pass to the limit. The solution is shift-equivariant, continuous, and satisfies Section 45.1 after decorating, using the changed collar volumes for the $L^2$ distance. Randomize the origin uniformly. The free family can be read from the configuration. In detail the close partners are identifiable, and any period would preserve their groups in the same cube by the gap between clusters of groups (group diameter $<0.4$ and different groups separated by $>0.6$ for small $a$). It then preserves the center pattern within each group, with the small corrections incapable of permuting the families by a common translation. Equivalently, the uniquely leftmost pair in $e_1$ in each group is the free one. The group shift has a common integer index difference since the free midpoints differ from their prescribed sites by $O(a^2)$. A period would repeat the independent free labels, impossible almost surely. This also verifies (50.1).

## 55.3 Which polynomial survives?

For $N=5$ use $P_*=x_1$, and for $N=6$ use $P_*=x_1^2-x_2^2$. The cell observable $M_j(P_*)$ has a **positive variance per volume**. To check, take constant free inputs $x$ near $s$. The controlled variables are then constant within each family by uniqueness and differentiable by the contraction. At $s$ their derivatives converge as $a\downarrow0$ to the solutions $b_l$ of
$$
       \sum_{l\ne *}P(u_l)b_l+P(u_*)=0
$$
on the respective list of constraints, by (55.3). At $N=5$ this gives $b_0=-1$. At $N=6$ it gives $b_1=1,b_0=-2$ and all other controlled derivatives zero. Thus the derivative of $M_j(P_*)$ has limit
$$
         \varphi'(s)
             \begin{cases}
                  -\delta & N=5,\\
                  2\delta^2 & N=6 .
             \end{cases}                                      \tag{55.5}
$$
It is nonzero for all sufficiently small $a$. The two periodic averages test of Section 6.2 applies to this bounded continuous observable, with stretched locality by the preceding estimates. Equivalently its projection sum in Section 45.2 has strictly positive variance.

We connect this calculation to $b_2$ in (52.2). Near the two zero arguments one can use $I$ in place of $V$ in the anchored symbol of $U_2$. Indeed each omitted term has the deterministic multiplier $(1-X^2)/|q|^2$ directly on one or both exterior arguments, and it vanishes identically there. For the whole construction one may separate these terms first using exterior multipliers and use the symmetrized symbol of $I G I$ for the remaining term. With anchor the output cube the latter symbol is (55.2) times $2g^2 f^2 a^{2-d}$, replacing the polynomial average by
$$
        \tfrac12\big(e^{-iq'\cdot(x-j)+iq\cdot(y-j)}
                  +e^{-iq'\cdot(y-j)+iq\cdot(x-j)}\big).
$$
The constant Taylor coefficient is deterministic by the constraint, and so are both first-degree coefficients in the second example. In (51.3), derivatives on the reanchoring phase paired with such lower terms therefore give zero. Also one may replace $j$ by $z_j$ inside the two phases when computing the first unconstrained coefficient, since the additional factor depends just on $q-q'$ and lower centered jets vanish. The outgoing derivative in the first example, or the difference of the two outgoing second derivatives in the second, is now a nonzero constant multiple of
$$
                   \sum_j\Delta_0 M_j(P_*).
$$
It is nonzero in label $L^2$ by (55.5) and the martingale variance identity. The second derivative difference annihilates the squared radius, so in both cases this proves a nonzero harmonic test of pure outgoing degree $1$ or $2$. Thus $N_0=5$ or $6$ respectively, and no later index can lower the order. For any fixed incident unit vector the highest outgoing harmonic in (53.6) is this same nonzero term, since the other terms have lower outgoing degree. This proves $c(n)>0$ everywhere and concludes the examples.

**Numerical.** [check_suppressed.py](../scripts/check_suppressed.py) tests a nine-cell line repeated transversely, retaining just the immediate neighboring cubes in the energy sum and approximating the mutual ball integrals by center values. It includes the exact Newton self energies. The [output](../data/check_suppressed.txt) tests the derivative matrix, convergence, the first reciprocal harmonic of the point set, and the nonzero slope (55.5). The interaction truncation and moment quadrature in this check are absent from the proof.
