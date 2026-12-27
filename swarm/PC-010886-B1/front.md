# A comparison across a plane with arbitrary damage behind it

**Proved.** The following estimates will be used for the [upper bound on the axial prefactor](diffusion.md). Write $G=G_\beta$, $\mu=1/\xi$, $H(n)=\sum_{u\in\mathbb Z^2}G(n,u)$, $A=g_R$ at the first crossing $R$ in [I1](field.md). Take $\beta=\beta_c-t$ for $t>0$ sufficiently small. Distances and radii use max norm. A point is written $x=(x_1,x_\perp)$. The forward direction is the first coordinate. In $J$ arbitrary finitely many bonds with both ends in $x_1\le0$ can be weakened, even to zero. There are no couplings other than the remaining ordinary nearest-neighbour ones. The results are uniform in this modification. We use free exhaustion for graphs with holes.

Put $S_r=\partial Q_r(0)$, $b_s=m_J(0\mid S_s)$, $b=b_R$. Here $m$ is the mean on imposing plus spins as in [K1](fk.md). We prove
\[
 \begin{split}
    b_s &\le C G_J(0,s e_1)/\sqrt{g_s}\quad(1\le s\le R),\\
    G_J(0,y)&\le C b\,G(y)/\sqrt A
                                     &&(\|y\|_\infty\ge 4R),\\
    \sum_{u}G_J(0,(n,u))&\asymp b\, H(n)/\sqrt A
                                     &&(n\ge L_0 R).
 \end{split}                                                         \tag{U1}
\]
Here $L_0$ is a fixed integer. The upper row estimate also holds for $\|y\|_\infty\ge a R$ for any fixed $a>0$, with constants depending on $a$. A small value of $b$ is allowed. Given an ordered path prefix at its first hit of a plane, the edges tested in finding the prefix give exactly this kind of modification upon translating its last position to zero.

## U1. The pin in a damaged graph

We use [K5](fk.md), [G5](ghost.md), [N9](directional.md) and [N13](path.md). In particular the latter applies with any $r\le R/M$ sufficiently large, since its proof uses local estimates only through $Mr$. For the bounded radii the corresponding ordinary row comparisons can also be made by paths of bounded length. With no damage in $x_1>0$, (N13) therefore compares $G_J(0,z)$ to $G_J(0,s e_1)$ whenever $z_1\ge a s,\ \|z\|_\infty\le B s$ with $a>0,B<\infty$ fixed, $s\le R$. Chain steps smaller than $a s/(4M)$, also smaller than $s/(2M)$, in the forward half with this clearance. Use a path increasing the axial clearance first when needed. For bounded $s$ one can use Griffiths with the forward edges. In particular
\[
      a_{s/4}\le C_0 a_s,\qquad a_s=G_J(0,s e_1)/\sqrt{g_s}
\]
for $s\ge4$, with $C_0$ independent of all further choices. Round down here and in fixed fractions of large radii. For bounded $s$ we have $a_s\ge c_s>0$.

For any $0<\epsilon<1$ we now show
\[
               b_s\le C_\epsilon a_s+\epsilon b_{\lfloor s/4\rfloor}    \tag{U2}
\]
for $s$ sufficiently large depending on $\epsilon$. This proves the first line of (U1) on choosing $\epsilon C_0<1/2$ and iterating. Wire $S_s$ to a ghost. In (K5) cut the connection from this ghost to 0 on $S_{\lfloor s/2\rfloor}$ using patches $P$ disjoint from $S_s$ and 0. Take the ghost as the first site, and as the deleted set just that ghost. Thus
\[
              b_s\le\sum_P q(P,S_s)m_J(0\mid P)
\]
where $q(P,S_s)$ is the pair obtained by separately wiring the two sets in $J$. Indeed the free hitting probability is bounded by this pair. For patches of radius $h\ll s$ on the middle shell, $q(P,S_s)\le C\sqrt{g_s/g_h}$ by (G5). Also
\[
           m_J(0\mid P)\le C b_{\lfloor s/4\rfloor}\sqrt{g_s/g_h}.       \tag{U3}
\]
Here apply (K5) in the other order, from 0 to the ghost at $P$, with the single cut $S_{\lfloor s/4\rfloor}$. The first hitting probability is at most $b_{\lfloor s/4\rfloor}$ since that shell separates 0 from the star. The residual ghost mean is bounded by (G5). All uses of (K5) with a wired ghost follow by large finite star couplings and passage to the limit. Each pin on a surrounding shell fixes the interior law independently of exterior couplings.

Choose $0<\alpha<1/20$. Cover the strip $|x_1|\le\alpha s$ on the middle shell with $O(\alpha^{-1})$ cubes centred there of radius $\lfloor\alpha s\rfloor$. There are only a bounded number of rows of cubes in the axial direction on each relevant face. Their total cost is at most
\[
                   C\alpha^{p_- -1}b_{\lfloor s/4\rfloor}
\]
by (U3), the bound on $q$ and (A1+). Since $p_->1$, this can be made less than $\epsilon b_{\lfloor s/4\rfloor}/2$.

Use cubes of radius $h=\lfloor\eta s\rfloor$, for $0<\eta\ll\alpha$, centred at points $z$ with $|z_1|\ge\alpha s$ on the rest of the shell. At most $C\eta^{-2}$ suffice. For $z_1>0$, the cost of each is at most $C_{\alpha,\eta}a_s$ by (N13), using $q\le1$. For $z_1<0$ denote the reflection of $z$ in the plane by $\bar z$. We claim for $h$ large, $h\le c_\alpha s$ and a fixed integer $K>1$,
\[
 m_J(0\mid Q_h(z))\le
     \frac{C G_J(0,\bar z)}{\sqrt{g_h}}
       + C_\alpha(h/s)^{p_-}m_J(0\mid Q_{Kh}(z)).                      \tag{U4}
\]
Restore the internal bonds in $P'=Q_{Kh}(z)$, obtaining $\widehat J$. Take $K$ large enough for applying (N13) to pin $Q_h(z)$, using the fixed small ratio there, and take $c_\alpha$ small enough that $P'$ remains on the negative side at distance at least $\alpha s/2$ from the plane. Thus by Griffiths and (N13) the left side is at most $C G_{\widehat J}(0,z)/\sqrt{g_h}$.

Reflection gives $G_{\widehat J}(0,z)\le G_{\widehat J}(0,\bar z)$. In symmetric boxes identify the spin at each pair of reflected sites by the sign on the positive side and by the product of the two spins. Condition only on all the products. The interaction on positive-side signs is ferromagnetic, since each positive-side bond is at least the reflected bond and the latter enters with a sign. The same holds for the couplings of those signs to the fixed plane, whose spins are still random. There are no bonds directly between the strict half-spaces. With zero fields Griffiths gives the sign of the row difference, which is twice the corresponding correlation on a disagreeing pair and zero otherwise. The argument passes to exhaustion.

The increase at $\bar z$ on restoring $P'$ is at most
\[
 m_J(0\mid P')\,m_{\widehat J}(\bar z\mid P')
          \le C_\alpha m_J(0\mid P')g_s/\sqrt{g_h}.
\]
Use (PZ2) down to deletion of $P'$, which gives a subgraph of $J$, and the fact that fixing $P'$ erases the effect of its internal bonds. The second inequality is the single-site bound following (G5). This proves (U4) by (A1+). Iterate it three times, at $h,Kh,K^2h$, with $\eta$ small enough for all distances. Each row term costs at most $C_{\alpha,\eta} a_s$ by the forward comparison. The last term costs at most $C_{\alpha,K}\eta^{3p_-}b_{\lfloor s/4\rfloor}$ since $S_{\lfloor s/4\rfloor}$ separates the last cube from 0. After summation over the cover, $3p_->2$ allows us to choose $\eta$ so this error is at most the remaining half of the allowance. This establishes (U2).

## U2. Individual rows and forward sums

For the second line of (U1) use (K5) from 0 with cut $S_R$ for $\|y\|_\infty\ge4R$. The first hit costs at most $b$. Increase the second pin response to the undamaged one and cover the shell by boundedly many small cubes of radius comparable with $R$, small enough for (N13). Pin responses are subadditive by (K5) with the cover and a wired terminal, as above. For each patch use (N13) and (N9) to pay $C G(y)/\sqrt A$. To decrease the lower cutoff to $aR$, use a smaller cut at a fixed fraction of $R$, using $b_s\le C_a a_R$ by the first part and the forward comparison. To see directly that $a_R\le C b$, use (K5) from 0 with cut $S_R$ and endpoint $2R e_1$. The second pin is at most $C\sqrt A$ by (A2) and separation. Thus $G_J(0,2R e_1)\le C b\sqrt A$, which proves $a_R\le C b$ by the forward comparison.

The following lower estimate is useful for subsets of a distant plane. Fix an integer $L\ge 8$, put $z=L R e_1$ and let $n\ge(L+4)R$. For every $y=(n,u)$ we have
\[
 \begin{split}
 G_J(0,y)&\ge c_L (b/\sqrt A)G_J(z,y),\\
 0\le \sum_u\big[G(y-z)-G_J(z,y)\big]
     &\le C e^{-\mu L R} H(n).
 \end{split}                                                         \tag{U5}
\]
For the first apply (PZ3) on a small cube of side comparable with $R$ about $z$, small enough to use (N13) for both rows. Its energy in the uniform measure is at most $C A$. This gives $G_J(0,y)\ge c G_J(0,z)G_J(z,y)/A$. Apply the first line of (U1) and the forward comparison.

For the second inequality it is enough to estimate the loss on deleting the whole plane at 0 in the undamaged graph. Use the proof of (N11), now deleting plane rectangles between two sites on the **same** side. All patch and energy bounds there apply. The use of opposite sides in (N11) was only to set the final pair to zero. For the plane one can use squares of side $R$ and the identical bisection starting with the distance to their edges. Sum over finite subsets of the partition first, increasing to the whole plane. The remaining limiting correlation is the one with that plane deleted. For instance, the error on leaving sites farther than distance $d$ along the plane is bounded by the sum over them of twice the products of the original rows by (PZ2) on singletons, tending to zero by exponential decay. Average representatives over the squares by (N9). This bounds the loss by
\[
            \frac C{R^2 A}\sum_{v\in\mathbb Z^2}
                       G(LR,v)G(n,u-v).
\]
Sum in $u$ and apply (W2) with $H(0)\asymp R^2 A$. All constants in this last argument are independent of $L$. Taking $L$ sufficiently large proves the last line of (U1), since $H(n-LR)\ge \tfrac12 e^{\mu L R} H(n)$.

**Computer-assisted (certified for finite examples).** [front.py](tests/front.py) and its [output](tests/front.txt) check the reflection and restoration inequalities on a strip with every subset of five bonds behind the mirror. The finite pin-to-row ratios illustrate the comparison. The constants in (U1) come from the proof.
