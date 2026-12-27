# PC-013578 revision report

## Result and scope

The revised argument retains the claim for $b=e^{i\theta}$, $0<|\theta|<\pi/2$, $Q=2\cos\theta$. It identifies a normal unital coassociative coproduct on $M_0$ with the distributional formula (5.44) and constructs a faithful normal semifinite weight with value $F(0,-iQ,0)$ on $\pi_0(F)$. The same weight is used for both invariances. The two targets are [Mazáč, Claims 5.10 and 5.11](https://arxiv.org/pdf/2611.06907#page=56). The real positive deformation parameter in [De Commer, Schrader, Shapiro and Voigt](https://arxiv.org/abs/2512.21579) covers the earlier $Q\ge2$ case.

## Changes and checks

* Lemma 3(2) leaves $W_{45}^*$ before $W_{53}$ and moves $W_{31}$ across two disjoint factors. The implementing words are $VW_{31}W_{24}^*$ and $V$. Their conjugations of $x_{56}$ agree. The rewrite check reads all eight displayed rows and compares them with consequences of the pentagon and disjoint tensor supports. The old intermediate line fails on 486 of 729 inputs in a finite shear representation. All corrected rows pass.
* Lemma 4(5) applies Lemma 3(4), equation (3.4), fibre by fibre to the two additional GNS variables. The Weyl action leaves both multiplicity coordinates fixed. Cauchy–Schwarz and exponential kernel decay allow integration, including for nonproduct vectors. Symbolic checks of the two integral phases give zero differences.
* Lemmas 3(4) and 4(3)–(6) detail the contour and domain arguments. The shifted inverse in the second regularized Fourier transform agrees with the adjoint at the upper shift. The previous lower-shift adjoint grows on the positive real tail by Lemma 1(4). The substitutions have absolute Jacobians 1 and 2, and the Gaussian bound controls all nine integration variables. Lemma 5 uses the resulting GNS identity for invariance in the sense of [Kustermans and Vaes, Definition 1.1](https://arxiv.org/pdf/math/0005219#page=3).
* The algebra checks passed. Parts B and C reproduced the archived numerical output byte for byte in the environment below. These tests check formulas and finite examples. The analytic steps, in particular the domain and limit arguments, require mathematical review.

## Reproduction

Run from the folder containing `solution.md`. The versions used were Python 3.10.19, SymPy 1.14.0, NumPy 2.2.6 and mpmath 1.3.0. Keep Python assertions enabled. The first two scripts use only the standard library.

```bash
python3 verify_record.py
python3 verify_legs.py
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 verify_pc013578.py
```

Compare the last two outputs with `record/legs.txt` and `verify_output.txt` respectively. The final digits of numerical results can depend on the numerical libraries. For a quick run of Part A use `python3 -c 'from verify_pc013578 import part_a_symbolic; part_a_symbolic()'`.

The [posted deposit](https://github.com/Schuture/physics-commons-solutions/tree/5a721da1416976fb019709352d506ea0ce5294c1/swarm/PC-013578) supplies the historical material. `AI_SESSIONS.md` distinguishes the 17 saved search entries, nine Python excerpts and original stdout from later annotations and the revision log. The original conversation was unavailable. For byte and line comparisons, run `python3 verify_record.py --git` in a clone containing that commit or pass the original directory as the sole argument. The revision log includes the commands to reproduce both the discarded trial and its correction.

## Further sources and limitations

The pentagon input and conventions were checked against [De Commer et al., Appendices A and B](https://arxiv.org/pdf/2512.21579#page=82) and [Woronowicz, Theorem 6.1](https://users.fuw.edu.pl/~slworono/PDF-y/QEFFIN.pdf#page=28). [Baaj and Vaes](https://arxiv.org/abs/math/0211145) provide context for the double construction. Source and file checks used the public GitHub repository, web and PDF text searches, Git, Python and KaTeX for math syntax.

The estimates are for fixed $Q$ in the open interval. The boundary $Q=0$, higher rank on the unit circle and explicit dual modular data and dual coproduct remain outside the claim.
