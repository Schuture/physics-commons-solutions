# XXXV. Almost singlets orthogonal to the ground state

**Refuted, with a proof.** One possible way of strengthening the trace estimate would use a dimension-independent lower bound on the nonsinglet fraction of a real admissible vector orthogonal to the ground state. Even for the true ground state of this Hamiltonian the infimum of that fraction over lengths is zero. This happens at **every** spin, including after projection to the physical space.

More precisely, for \(n=2m,\ m\ge 2,\ m+1\ge 12\pi^2\) and \(b=2S\), there is a real unit vector \(u\) in the physical space such that
\[
  u\text{ is admissible as in XIX},\quad
  \langle\Omega,u\rangle=0,\quad S^y_{\rm tot}u=0,\quad
  \langle u,\mathbf S_{\rm tot}^2u\rangle\le 24\pi^2/m.
                                                               \tag{XXXV.1}
\]
Consequently its nonsinglet squared norm is at most \(12\pi^2/m\). The energy of this vector is not controlled by the estimate.

## XXXV.1 Producing a zero by averaging pairings

Group consecutive sites into \(m\) blocks of an even and an odd site. In each block join \(b-1\) strands of the even site to \(b-1\) of the odd by singlets and project these strands symmetrically at their two ends, normalizing the result. This gives the spin-\((b-1)/2\) singlet, as follows by invariance and the nonzero Néel coefficient, with the scalar 1 at \(b=1\). The remaining free strand of each site carries a spinor. Write \(W\) for the linear map adjoining the fixed normalized singlets just described and projecting symmetrically at every site on all \(b\) strands.

Let \(\xi_\pi(a)\) be the product of normalized singlets on the free strands, pairing even \(r\) with odd \(\pi(r)\) in block indices for a permutation \(\pi\). Rotate the even free strand of each pair by \(V(a)=\exp(-ia\sigma^y)\). We write \(\pi\) also for the circle constant in angle bounds, distinguished by context. Set \(u_\pi(a)=W\xi_\pi(a)\). It is real, killed by \(S^y_{\rm tot}\), and admissible when nonzero by XIII.1 and XIX.1. Choose singlet phases giving strictly positive overlaps with \(\Omega\) at 0, using the common coefficient signs on the support in the signed basis and the nonzero Néel entries.

Averaging the free pair products at zero over \(\pi\) gives a nonzero multiple of the singlet formed from the two symmetric spins \(m/2\) on the free even and free odd strands. Indeed the average is the projection to the symmetric space at the odd end and automatically symmetric at the even end by simultaneous permutation invariance. The projection is nonzero by the Néel coefficient. Also \(W^*\Omega\) is a singlet by equivariance and has nonzero overlap with that averaged singlet. Hence
\[
  \frac{\sum_\pi\langle\Omega,u_\pi(a)\rangle}
       {\sum_\pi\langle\Omega,u_\pi(0)\rangle}
       =\frac{\sin((m+1)a)}{(m+1)\sin a}.                       \tag{XXXV.2}
\]
Indeed the singlet space of the two symmetric spins has dimension one by the ladder calculation, and its even reduced state is the normalized identity by the equal-modulus singlet coefficients. The normalized rotation trace is the finite geometric sum on the right. Thus some \(\pi\) has a real overlap zero at a point \(0<a\le\pi/(m+1)\).

## XXXV.2 Uniform estimates after projection

Write \(\Pi_0\) for the normalized singlet projection on two free strands of a block. Then
\[
   W^*W=h^m\bigotimes_{r=1}^m[(1-\lambda)1+4\lambda\Pi_0],
 \qquad h=\left(\frac{b+1}{2b}\right)^2,\qquad
               \lambda=\frac{b-1}{3(b+1)}<\frac13 .            \tag{XXXV.3}
\]
On one site the symmetric projection on the spin-\((b-1)/2\) space times the free spinor is \((b+1)/(2b)+\mathbf T\cdot\boldsymbol\sigma/b\), by the two possible Casimirs (at \(b=1\), \(\mathbf T=0\)). The paired spins \(\mathbf T,\mathbf T'\) have vanishing means and \(\langle T_i T'_j\rangle=-(b^2-1)\delta_{ij}/12\) by isotropy. This proves (XXXV.3), since \(4\Pi_0=1-\boldsymbol\sigma\cdot\boldsymbol\sigma'\). In particular every \(u_\pi(a)\) is nonzero.

We give the estimates explicitly to avoid dividing a strand error by an exponentially small projection probability. In expanding (XXXV.3), on each cycle of \(\pi\) call positions at which we take the identity **cuts**. The cycle splits into open segments between successive cuts, including a segment around the whole cycle if there is one cut. With no cut call the cycle a closed segment. Segment lengths \(k\) count free pairs. The weights in \(\|u_\pi(0)\|^2/h^m\) are
\[
                 (1-\lambda)^{\#\mathrm{cuts}}\,
                 \lambda^{m-\#\mathrm{cuts}}\,
                 4^{\#\mathrm{closed}} .                      \tag{XXXV.4}
\]
Relative to each such weight the factor for \(\|u_\pi(a)\|^2\) is \(\prod_{\rm closed}\cos^2(ka)\). For the overlap of \(u_\pi(a)\) with its simultaneous rotation by \(g\in SU(2)\), the same closed factors occur, multiplied by
\[
        \prod_{\rm open}\frac12
                    \operatorname{tr}(V(a)^{-k}g V(a)^k g^{-1}).
\]
To see these rules, contract the normalized singlet bras at the selected positions first on the ket and then on the bra. Joining two successive normalized pairs gives a factor of modulus \(1/2\) and a normalized pair with their successive rotations multiplied, by the two-by-two antisymmetric singlet tensor \(i\sigma^y/\sqrt 2\) and \(g(i\sigma^y)g^T=i\sigma^y\). The orientation of the even and odd ends is consistent on each cycle. Signs cancel between bra and ket. Closing a final pair instead gives its normalized trace. Thus every selected position contributes \(1/4\) to the squared weight except one per closed segment. The orientation of the open pair changes by conjugation under \(g\), giving the displayed trace.

Normalize (XXXV.4) as a probability law. Its expectation of the sum of **squares** of all segment lengths is at most \(6m\). In fact on a cycle of length \(l\) first put independent cuts of probability \(1-\lambda\). A segment at a given pair has mean length at most \(1+2\sum_{s\ge1}\lambda^s\le 2\) by counting its extension to either side up to the next cut, truncated at \(l-1\). Summing over pairs gives the desired squared lengths. Giving the no-cut outcome its factor of four adds at most \(3l^2\lambda^l\le 3l\) before division by the normalizer \(1+3\lambda^l\ge1\). The normalized cycle laws multiply. Consequently
\[
           \frac{\|u_\pi(a)\|^2}{\|u_\pi(0)\|^2}
                 \ge1-6ma^2\ge1/2
\]
for the \(a,m\) in (XXXV.1)–(XXXV.2), using \(1-\prod\cos^2(ka)\le\sum k^2 a^2\). For a simultaneous rotation through angle \(t\) about \(z\) or \(x\) the trace factor on an open segment is \(1-(1-\cos t)\sin^2(ka)\), by Pauli multiplication. The negative second derivative at \(t=0\) of the overlap yields the corresponding squared spin expectation. The sum for the two axes divided by \(\|u_\pi(0)\|^2\) is bounded by \(12ma^2\). The \(y\) contribution vanishes. Normalizing \(u_\pi(a)\) now proves (XXXV.1).

**Numerical.** `diagnostics/singlet_obstruction.py` checks (XXXV.2), the local projection, the segment weights, overlaps, and the Casimir identity on small physical rings. Its large-cycle checks use only the contraction at the angle bound. The script does not search for a small excitation energy.

