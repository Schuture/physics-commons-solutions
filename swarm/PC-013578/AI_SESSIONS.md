# PC-013578 · Partial AI session record

## What survives from the original submission

The [deposit at `5a721da`](https://github.com/Schuture/physics-commons-solutions/tree/5a721da1416976fb019709352d506ea0ce5294c1/swarm/PC-013578) credits Claude Opus 5.6 in its commit metadata. The material available here includes saved search strings, Python inputs and their output. The session link in the commit did not provide public access to the conversation. No chronological tool-call export was available in the deposit. The extracts below follow the files' order. They do not attribute a particular step to a particular participant. Account details, session links and private working paths are omitted.

* [Original tool inputs and source-check note](record/original_tools.json) contains the 17 entries of `searches`, including two marked “no summary returned”, line-numbered excerpts of the original Python program, and the source-check portion of the original `verification` field. The file lists the Git blob IDs of the four source files.
* [Original standard output](record/verify_output.original.txt) is the complete, unchanged [output at the posted commit](https://github.com/Schuture/physics-commons-solutions/blob/5a721da1416976fb019709352d506ea0ce5294c1/swarm/PC-013578/verify_output.txt). Its `[A3]` label was too broad. See the separate revision record below.

Run `python3 verify_record.py` here to check the eight quotations below against the bundled inputs and output, including the output's Git blob ID. For a comparison with the four original files, pass their directory as the argument or run `python3 verify_record.py --git` in a clone containing the posted commit. This compares bytes, search entries and source lines. It does not authenticate events outside the deposit.

## Reading the original inputs and outputs

The following annotations explain how the construction fits together. They are retrospective. The quoted code and output are from the deposit.

**Finding a usable identity.** The [saved searches](https://github.com/Schuture/physics-commons-solutions/blob/5a721da1416976fb019709352d506ea0ce5294c1/swarm/PC-013578/result.json#L6-L24) include the query

```text
"Faddeev" quantum dilogarithm "unit circle" OR "|b|=1" "multiplicative unitary" OR "pentagon" "locally compact quantum group"
```

Other entries concern double crossed products and the Haar weight. The useful distinction in the proof is between positivity of the matrix generators and unitarity of the dilogarithm on the real axis. The latter survives on the unit circle. The pentagon in [De Commer et al., Appendix B](https://arxiv.org/pdf/2512.21579#page=86) supplies a route to a bounded implementing unitary. The calculation still has to recover [Mazáč's kernel and weight, (5.44)–(5.45)](https://arxiv.org/pdf/2611.06907#page=56).

**Fixing the representation.** The [original lines 34–66](https://github.com/Schuture/physics-commons-solutions/blob/5a721da1416976fb019709352d506ea0ce5294c1/swarm/PC-013578/verify_pc013578.py#L34-L66) preserve an overwritten sign choice. Here are lines 39–44.

```python
    x1_v1 = plam
    x2_v1 = q
    p1_v1 = lam - q - plam
    p2_v1 = pq - plam
    # Check sign: (V_1 x1 psi)(q, lam) = int x1 e^{2pi i x1(q-lam) + i pi x1^2} psi(x1, q) dx1
    #   = (-1/(2pi i) d/dlam)(V_1 psi) = (-plam)(V_1 psi)!
```

The assignments actually tested at lines 46–49 are

```python
    x1_v1 = -plam
    x2_v1 = q
    p1_v1 = -(q - lam) + plam
    p2_v1 = pq + plam
```

The intervening comment also has a sign slip in `p1`. The code and Lemma 2(1) use $\lambda-q+p_\lambda$. These are the original outputs.

```text
[A1] V_1 Darboux unitary: e=q-lam, f=q, d=-pq, central lam=lam  [PASS]
[A2] V_2 unitary (all 15 CCRs): e'=q-lam, f'=q, d'=-pq, V_2(s+u)V_2^*=2q+pq-lam-pr  [PASS]
```

Thus the same three operators act on the $q,\lambda$ coordinates in both representations. The additional $-p_r$ occurs in the modular generator. Dropping that commuting multiplicity term gives the generator $2q+p_q-\lambda$ of the density used for the fibre trace. The check `[C6]` compares its shifted diagonal integral with $F(0,-iQ,0)$.

**Recovering the kernel.** In [lines 201–230](https://github.com/Schuture/physics-commons-solutions/blob/5a721da1416976fb019709352d506ea0ce5294c1/swarm/PC-013578/verify_pc013578.py#L201-L230) two binomial transforms leave a middle Weyl exponent. The split at lines 212–217 isolates its part commuting with $u_{23}$, leaving $(z_1+z_3)D/2$ for the third transform. The last two assertions test both the resulting arguments and the scalar phase.

```python
    assert w_final == (s - z1, z2 - z1, z1, z2 - z3, u - z3, z3)
    assert tot_ph == 0
```
```text
[A4] 3-step QBT + BCH expansion of Delta_D(U_{s,t,u}): total phase = 0  [PASS]
```

In the $(e,f,d)$ basis the first three coefficients describe $U_{s,z_1,z_2}$ and the last three describe $U_{z_2,z_3,u}$. The repeated $z_2$ accounts for the delta distribution in (5.44).

**Matching the GNS formula.** The [kernel comparison](https://github.com/Schuture/physics-commons-solutions/blob/5a721da1416976fb019709352d506ea0ce5294c1/swarm/PC-013578/verify_pc013578.py#L270-L323) records the substitution connecting the Fourier variables of $W^*$ to those of the coproduct.

```python
    s1d, t1d, u1d, t2d, zd = s2 - q_s + p_s, s2 - q_s, s2, t2 - sp.I * Q_s / 2, z - sp.I * Q_s / 2
```
```text
[A6] G_T kernel == K_2(q) K_1(p) (ls diff=0, phase diff=0), P_0 preserves rho  [PASS]
```

The two zero differences test the double-sine factors and the remaining phase. Lemma 4 supplies the analytic argument for moving between the contours. Lemma 5 uses the resulting norm identity for left invariance, then swaps $e$ and $f$ by the density-preserving involution for right invariance.

## Revision checks

The historical source note describes the original reliance on the citation in Appendix B. The revision also checks the normalization directly against [Woronowicz, Theorem 6.1](https://users.fuw.edu.pl/~slworono/PDF-y/QEFFIN.pdf#page=28). See Lemma 1(5).

A rerun of the original program reproduced the archived stdout byte for byte. The original [lines 137–147](https://github.com/Schuture/physics-commons-solutions/blob/5a721da1416976fb019709352d506ea0ce5294c1/swarm/PC-013578/verify_pc013578.py#L137-L147) checked linear shears and their action on the last pair of legs. That test missed the faulty intermediate equality. The new `[A3]` checks the printed $W$ words under (3.1). The new `[A2]` also checks the full Weyl generator for dependence on $r,p_r$.

Run `python3 verify_legs.py` for the [revision trace](record/legs.txt) or `python3 verify_pc013578.py` for the [revised output](verify_output.txt). These runs are distinct from the historical material above.

### Tool log for the revised derivation of (3.4)

The revised proof in Lemma 3(4) keeps the two halves of the $D$ translation at the outside. Here are two intermediate SymPy programs from that revision, [the trial](record/trial.py) and [the correction](record/corrected.py), with their [commands and replayed output](record/revision.txt). They use the ordered basis $(e_1,f_1,d_1,e_2,f_2,d_2)$. The trial is included to show the unsuccessful step.

* The trial takes $v=z_3-u$ in the second Fourier integral. This gives zero for the first phase but $[u_{23},A]_0=t+u+z_1-z_3$. The coefficient of $d_2$ is $t+u-z_3$. The third transform cannot correct that coefficient, since it adds only a multiple of $f_1+e_2$.
* Taking the complementary argument of the same binomial factor, $v=t-z_3$, gives coefficient $z_3$ and commutator $z_1+z_3$. The third phase now vanishes and the final coefficients agree with the original target. The proof checks the corresponding integration height $-2\delta$ and the decay of the integral.

The [free-variable calculation](record/kernel.txt) in the revised verifier reproduces this choice by solving for $v$. To repeat the three runs, use

```bash
python3 record/trial.py
python3 record/corrected.py
python3 -c 'from verify_pc013578 import kernel_identity; kernel_identity(trace=True)'
```
