# Changing a graph far behind a marked site

**Proved.** In this file and [the next one](renewal.md) we construct a renewal equation with a summable signed error. The goal is to prove a uniform spectral assertion at the bottom of the disordered phase spectrum seen by a spin, and hence a uniform Ornstein–Zernike equivalent in a cone. No uniform isolation of a particle is assumed. We work near $\beta_c$ on the disordered side and use [U1–U5](front.md), [the stopped paths U10–U13](diffusion.md), [Z4](spread.md) and the notation of those files. In particular $R$ is an integer, $A=g_R$, $\mu=1/\xi$, $H=H_\beta$, and
\[
               R\mu\asymp 1,\qquad H(0)\asymp R^2 A .
\]
All distances in estimates through the renewal construction can be max distances.

## V1. States and cuts

Let $\mathcal S$ consist of all finite sets of bonds deleted from the lattice with both ends at first coordinate at most zero. Include the empty set $o$. We use $s$ also for the remaining graph. Define
\[
 a_s=m_s(0\mid\partial Q_R)/\sqrt A,\qquad
 X_s(j,u)=\frac{e^{\mu jR}}{a_s H(0)}
                         G_s(0,(jR,u)).
\]
Take $X_s=0$ for $j<N$, with a fixed integer $N\ge10$ at least $L_0$ of (U1). We have $a_o\asymp1$, $0<a_s\le a_o$. For $j\ge N$,
\[
  c\le\sum_u X_s(j,u)\le C,\qquad
   \sum_u e^{\alpha |u|/R} X_s(j,u)\le C e^{C\alpha j}
                       \qquad(0\le\alpha\le\alpha_0).                 \tag{V1}
\]
Indeed (U1) gives the mass and pointwise upper bound by a constant times $G(jR,u)/H(jR)$, and Z4 gives the tail. The stated linear exponent suffices, also obtained by Hölder between $\alpha=0$ and fixed small $\alpha_0$.

Use a graph $I\subset s$ obtained by further finitely many deletions with both ends at coordinate at most $kR$ for fixed $k\ge4$. Points removed can be kept as isolated sites. With origin still at 0 and terminal plane $jR$ for $j\ge k+N$, cut the ordered parity path at its first visit to the plane $kR$. For a prefix $\gamma$ ending at $(kR,v)$, translate that endpoint to zero. The remaining graph is a state $r$ since no tested bond goes ahead of the plane. The row of $I$ in the normalization defining $X_s$ is a nonnegative sum
\[
      \sum_{v,r} L(k,v,r)\, X_r(j-k,u-v),
 \qquad L(k,v,r)=\sum_{\gamma\to(v,r)} e^{\mu kR}
                                    q_I(\gamma)\,a_r/a_s .           \tag{V2}
\]
Use the fixed edge orders of (N15), with zero edges omitted. The new coefficients are independent of the terminal, including its axial distance. No division by $a_I$ is made. This also works if the initial mark has been deleted, by taking a zero row. We have
\[
        \sum_{v,r} L(k,v,r)e^{\alpha |v|/R}\le C e^{C\alpha k}.        \tag{V3}
\]
The mass bound follows at once from (V1) and Griffiths. For the exponential bound test a transverse square of side $R$ with a new terminal $(kR+R,v_0)$ at its lower corner as in (U12). For each prefix ending in the square the remaining pair to the terminal is at least $c a_r A$, by the forward comparison in U1. The resulting sum of prefix masses is at most the ordinary pair in $I$ to this terminal, bounded by $C a_s G(kR+R,v_0)$ by (U1) in $s$. Thus the sum of $L$ in the square is at most $C e^{\mu kR}G(kR+R,v_0)/A$. Average over that square by (N9), allowing the displacement weight to change by a bounded factor, and sum. For the full plane at $k+1$ use (W2) and Z4 of [spread.md](spread.md) directly. These give the bound of (V1) in $o$ for the actual full row even if $k+1<N$, where the truncated sequence $X_o$ is zero. One can equally use (I5) to bound a small fixed exponential moment by $C e^{Ck}$ and interpolate with (W2) for smaller exponents. Restricting the prefixes is allowed. All these bounds hold with the initial graph an arbitrary finite deletion of the full graph up to the cut and with denominator 1 in place of $a_s$, using $s=o$ and $a_o\asymp1$.

## V2. A backward excursion

In state $s$, for separation $jR$ with $j\ge N$, the mass of paths visiting the plane at $-dR$, summed over terminal sites in the forward plane, is at most
\[
                           C e^{-c d}a_s H(jR)                       \tag{V4}
\]
for integers $d\ge 8$. Cover the backward plane by cubes $P$ of a sufficiently small fixed fraction of $R$ in radius, centres $z=(-dR,v)$ on a mesh comparable to $R$. The unnormalized mass for each cube is at most
$m_s(0\mid P)m_s((jR,u)\mid P)$ by (N14). The second factor is at most $C G((jR,u)-z)/\sqrt A$ by increase to the full graph and (N13). For the first factor cut the pin to $P$ on $\partial Q_R$ using (K5) with the ghost wiring $P$ as terminal. Pay $a_s\sqrt A$ for the first hit. Increase the second pin to the separately wired pair between the shell and $P$ in the full graph. Cover the shell by boundedly many small cubes as in U2. The response to the union is at most the sum of the responses by (K5) from a ghost at the union, deleting that ghost. Apply (N13) at each of the two small cubes in succession with disjoint enlargements. This costs at most $C G(z)/A$ by (N9). Thus the first factor is at most $C a_s G(z)/\sqrt A$. Sum over $u$ and over the mesh with averaging by (N9). The bound is
\[
               C a_s H(dR) H((j+d)R)/(R^2 A),
\]
which proves (V4). For a path starting in a graph with arbitrary additional deletions, including ahead, the same bound with $a_s$ replaced by 1 follows directly from (N14) and the two full-graph pin bounds. Estimates are of unnormalized mass.

## V3. A signed representation of a loss

Suppose now that the origin is in a graph $I$ with arbitrary finite deletions having both ends at coordinate at most $l R$, $l\ge 8$. Let $I'$ be obtained by deleting in addition any finite set of bonds with both ends at coordinate at most $-lR$. Normalize **both** rows here by $H(0)e^{-\mu jR}$ at terminal plane $jR$. Their difference, larger graph first, has the following representation for $j\ge l+N$,
\[
 \begin{split}
  \frac{e^{\mu jR}}{H(0)}
       (G_I(0,(jR,u))-G_{I'}(0,(jR,u)))
    &=\sum_{l\le k\le j-N}\sum_{v,r} D(k,v,r) X_r(j-k,u-v)
                     +E(j,u),\\
   \sum_{v,r}|D(k,v,r)| e^{\alpha |v|/R}&\le C e^{-c(k+l)},\\
             \sum_u |E(j,u)|e^{\alpha |u|/R}&\le C e^{-c(j+l)} .
 \end{split}                                                         \tag{V5}
\]
Here $\alpha>0$ is a sufficiently small absolute constant. The kernels are signed, independent of the terminal plane. A bounded fixed rescaling of the backward distance is possible, by the same proof.

Cut at $lR,(l+1)R,\ldots$ up to $(j-N)R$. We specify exactly what is propagated. At the first cut, split the prefix masses of the two graphs according to whether the path visits $-lR$ before the cut. For visiting prefixes keep the two separate terms from (V2) with their respective signs. Nonvisiting prefixes are common, since no bond queried can be a changed bond. For each use, in unnormalized notation,
\[
 q_I G_{I-\Delta}-q_{I'}G_{I'-\Delta}
   = -(q_{I'}-q_I)G_{I'-\Delta}
          +q_I(G_{I-\Delta}-G_{I'-\Delta}).                            \tag{V6}
\]
Here the two source locations in the remaining rows are the end of the prefix and the common terminal. We have $q_{I'}\ge q_I$. In (N15) the product on the path is the same and the ratio $Z_0(I-\Delta)/Z_0(I)$ can only increase on removing untested edges. Indeed the derivative of its log in an untested coupling is the diminished spin pair minus the original one, as the two hyperbolic cosine derivatives cancel. Use Griffiths. This comparison also works if the path extraction is continued to the terminal.

Keep the first term of (V6) in the signed kernel. Propagate only the last term to the next cut. Repeat with the new pair of graphs. Thus the incoming coefficient of every propagated difference is the product of the preceding **larger-graph** coefficients, which telescopes to the original $q_I$ of the full prefix. At any stage the nonvisit condition is imposed from the origin through that stage for continued propagation. Conditional coefficients at a new cut compare the two graphs **left at the preceding cut**. Using the two original cumulative coefficients for the new negative term would double count earlier changes. At the last cut keep the remaining differences as $E$.

Here is a mass justification that also controls the kernels at every possible delay. In a difference on any remaining graph the loss itself is bounded by the larger-graph mass of paths which eventually reach the back plane. This follows by the same comparison of coefficients on complete nonvisiting paths, with terminal row 1, and nonnegativity of all other terms in the smaller graph. In particular each propagated difference is nonnegative.

At the first step the positive visiting term is bounded by (V4) for the initial graph with arbitrary deletions. For a subsequent cut at $kR$, the positive visiting term uses paths in $I$ reaching the back plane **after** the cut at $(k-1)R$. In each remaining larger graph at that preceding cut apply (V4) with $d=k-1+l$. Sum the resulting estimates with the incoming coefficients, using (V1)–(V3) at the preceding cut. In the plane normalization this costs at most $C e^{-c(k+l)}$. At any cut $kR$ the entire mass of the outgoing differences is bounded in the same way by (V4) with $d=k+l$. The sum of the absolute masses of both negative terms at that step is at most the sum of the positive visiting mass and the outgoing difference mass, by nonnegativity of the incoming difference. These are bounds after summing the terminal plane. Taking $j=k+N$ and using the lower mass in (V1) proves the bound on total absolute kernel weights in (V5) at $\alpha=0$, including $k=l$. The bound on the final error follows from the outgoing differences with $k=j-N$.

For the exponential displacement weight, the retained positive coefficients are bounded by unrestricted larger-graph coefficients. The negative ones in absolute value are bounded in sum by the unrestricted smaller-graph coefficients. In fact on incoming common prefixes $q_I\le q_{I'}$ and the new negative terms are each dominated by the corresponding smaller-graph term on disjoint prefixes. Use (V3) for both and Cauchy–Schwarz with the exponentially small bound, taking $\alpha$ small. For the error use domination by the full row and (V1) in exactly the same way. This completes (V5). The argument in infinite volume uses finite-prefix coefficients and path tightness as in U5 of [diffusion.md](diffusion.md). All sums at fixed steps are bounded by nonnegative masses.

**Computer-assisted (certified for finite cases).** [behind.py](tests/behind.py) and its [output](tests/behind.txt) check the sign comparisons, the propagated remainder and the two-step accounting on a ladder. A first implementation erroneously used the smaller cumulative coefficient again in the negative terms. It failed the reconstruction. The conditional form (V6) passed. The tests also allow deletions on incident bonds for which a query removes a zero edge.
