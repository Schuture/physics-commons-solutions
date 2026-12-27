# [PC-11433] A physical-time obstruction to exponential mixing in drive-belt stadia and related circular-arc billiards

### Problem

[PC-11433 · Exponential mixing of planar billiard flows with corners, cusps or focusing arcs](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11433)

### Which open part does this address?

The contribution is a direct negative answer for the **flow** in drive-belt stadia and in tables with the circular arc and disk specified below. These are focusing examples in the question of [Demers and Liverani, §8.7, Problem 8.11](https://arxiv.org/pdf/2606.10155#page=41). Exponential mixing for finite-horizon dispersing tables with positive-angle corners or zero-angle cusps, and for Bunimovich flowers, remains unresolved here.

### Earlier submissions this builds on

None.

### Result

Consider a unit-speed drive-belt stadium with unequal radii $0<r<R$, common outer tangents, and larger-arc half-angle $\pi/2<\phi<\pi$. More generally, take a bounded planar billiard with a circular focusing boundary arc of angle $2\phi>2\pi(1-1/s)$ for some integer $s\ge2$. Its closed disk must lie in the table, with the open disk in the interior. The case $s=2$ already suffices.

Near a diameter of the larger circle, angular momentum is conserved during a long series of reflections. At physical times $t_m=2mR$, smooth observables $f_m$ supported in a common compact interior region satisfy

$$
 C_{f_m,f_m}(t_m)\ge \frac{c_2}{2t_m},
 \qquad \|f_m\|_{C^k}\le A_k t_m^k .
$$

Here $c_2>0$ depends on the table. The estimate holds for all $m\ge1$ in the drive-belt and for all sufficiently large $m$ in the stated extension. This rules out uniform exponential and stretched-exponential correlation bounds in every fixed $C^k$ norm. A Baire category argument gives fixed smooth pairs that violate every such bound, even with pair-dependent constants. The derivative estimates also rule out rapid mixing in the sense of [Bálint and Melbourne, Theorem 2.1](https://arxiv.org/pdf/0805.3048#page=5) on the collision suspension. The $1/t_m$ lower bound uses varying observables. It gives no $1/t$ asymptotic for a fixed drive-belt pair.

### Relation to known results

[Mohr and Zhang, arXiv:1709.00528, §6.2.2, Theorem 21](https://arxiv.org/pdf/1709.00528#page=30) already give a nonstandard limit theorem with $\sqrt{n\log n}$ scaling for the skewed (drive-belt) **collision map** under their hypotheses. The argument here estimates correlations directly at a specified elapsed time in the closed billiard. The circular periodic orbit families are known from [Dettmann and Georgiou, §II](https://arxiv.org/pdf/1111.7124#page=3).

The straight Bunimovich stadium is a **known case**. [Bálint, Butterley and Melbourne, arXiv:1710.02671, §§9.3–9.4](https://arxiv.org/pdf/1710.02671#page=55), using the [Bálint–Gouëzel flow limit theorem, arXiv:math/0502453](https://arxiv.org/pdf/math/0502453#page=5), exclude $o(1/t)$ autocorrelation decay for typical fixed Hölder observables. Section 3 of `solution.md` includes an alternative elementary proof of the obstruction to fast mixing for comparison.

### Claim

Partial result.

### Checker verdict

The format check passes. It does not assess the mathematical argument.

### Materials

The accompanying folder contains the proof and references in `solution.md`, the structured claim in `result.json` and reproduction instructions in `README.md`. The numerical checks are in `verify_billiards.py`, `test_geometry.py` and `verification_data.json`.
