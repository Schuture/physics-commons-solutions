# A second route from surfacewise symmetry to the requested conclusion

**Status.** This alternative proof also gives Theorem 1 from ordinary bounces alone. It uses [Zhang, Theorem A, p. 6](https://arxiv.org/pdf/2612.23286v1) for circularity of the axis. It shares some geometric lemmas with [Rudolph](https://arxiv.org/pdf/2612.38852v1) but bypasses the two large axis computations omitted from the local Lean replay. The only specialized geometric input beyond the reduced check is the circle theorem. In particular neither calculation for positive Hessian rank is assumed here.

## A. Inputs and the inner neighborhood

Use §§2–6 of NOTES.md up to the proof of one integer phase on **each** regular torus. Keep the notation $U,\Gamma,s,\mathcal P,f,X,Y$. We now have a quasisymmetric filling in the exact sense of [QS](https://github.com/finn-rudolph/quasisymmetry-lean/tree/0cf8fd578b51f12e71214f2035cbcd991de359fc). Names in typewriter font below refer to that revision. The auxiliary statements used here can be read in its `QS/Statements` and `QS/Defs` directories. We explain the two cases of the reduced check.

* By `FillingBand` the off-axis region is a regular band with label range $(0,c)$ and admits joint charts. By `InnerVariation` there is $t_0\in(0,c)$ such that the strength varies on every level $0<t\le t_0$. By `InnerFilling`, $W=\Gamma\cup\{0<s<t_0\}$ with the original fields is an `IsAngularFilling`. In particular it is an open solid torus with all the inner levels and their primitive, nonconstant phases.
* Apply `Replay.regularOrCircle` to $W$. It says that either $\Gamma$ is already a circle, or there are smooth action data with a primitive that is regular off the axis in a sufficiently small neighborhood. The first case goes directly to §C. To see the dichotomy, `RegularAngularAction` and `CoreActionExtension` first produce a smooth free $2\pi$-periodic action $\Phi$ on $W$ with generator $K$ and a smooth primitive $\Psi$. By `PrimitiveRanks` the Hessian of $\Psi$ has constant rank on the axis. If the rank is zero, `ZeroHessianCircle` gives the circle. If it is positive, `PrimitiveRanks` gives `HasSignedLabel`.

In the latter case we use the following consequences of `HasCoreData`, `IsRegularAngularAction` and `HasCoreProducts`. The action preserves the regular levels and the strength, commutes with $B$ and has the axis as one orbit. Throughout $W$,
$$
B\times K=\nabla\Psi.
$$
On $W\setminus\Gamma$ there are smooth functions $A,\psi$ of the label with
$$
B\cdot K=A(s),\qquad \Psi=\psi(s).
$$
There is a smooth equivariant product chart $S^1\times D^2$ onto a neighborhood of $\Gamma$ with the central circle parametrizing $\Gamma$. The action is translation in the first factor. In the cited definition the chart is lifted to $\mathbb R\times D^2$ with invertible differential and precisely the circle identifications, which gives this chart on the quotient.

In addition, by `HasSignedLabel` there are $t_*\in(0,t_0)$ and $\sigma=\pm1$ such that $\sigma\psi'(t)>0$ for $0<t\le t_*$. Specifically, the speed $a$ of `HasRadialPrimitive` is $\psi'$ and the signed speed is strictly positive on that interval. Thus $d\Psi\ne0$ throughout this punctured sublevel.

## B. Producing Zhang's hypotheses

**Direct check for the original all-orbit question (proved).** If all passing orbits are tested too, one can skip the rank dichotomy and get the nonvanishing derivative from the action alone. On any regular surface with nonconstant strength, $Xf$ cannot vanish identically. Otherwise $Yf$ is nonzero somewhere, and $X(Yf)=Y(Xf)=0$ on that torus by the constant coordinate fields. Follow a passing orbit through such a point at $h>\max_S f$ and $\mu>0$. Its $f$ and $Yf$ are constant along the line. Equation (3) of NOTES.md gives a constant nonzero radial drift, a contradiction. This argument also works with the stationary orbit at that point if included. In this version $\psi'(s)\ne0$ on $(0,t_0)$, since a zero would force the nowhere-zero $K$ to be parallel to $B$ throughout that surface, and $Kf=0$ there.

**Invariance of the magnetic one-form (proved).** Now take $\alpha=B\cdot dx$ on the three-dimensional region $W$. On each regular torus $\alpha$ restricts to the closed $\beta$ of §2. As $\alpha(K)=A(s)$ and $K$ is tangent, Cartan's formula gives
$$
\mathcal L_K\alpha=q\,ds\qquad\text{on }W\setminus\Gamma
$$
for some smooth $q$. Force balance gives $\mathcal L_B\alpha=d(\mathcal P+f^2)$. The commutator vanishes, and $K$ annihilates $\mathcal P$ and $f$, so
$$
(Bq)ds=\mathcal L_B\mathcal L_K\alpha=\mathcal L_K d(\mathcal P+f^2)=0 .
$$
On the dense set of irrational surfaces, $q$ is constant on each surface. Thus $Kq=0$ there and by continuity throughout the punctured neighborhood. Consequently $\Phi_v^*(q\,ds)=q\,ds$ for all $v$. Integrating $d(\Phi_v^*\alpha)/dv$ over a full period gives $2\pi q\,ds=0$. Hence $\mathcal L_K\alpha=0$, also on the axis by smoothness. Since $Kf=0$ we have $\mathcal L_K(\alpha/f)=0$.

Choose $t_1\in(0,t_*)$ with $t_*<t_0$ so small that the compact sublevel including the axis lies inside the product chart. The closed sublevel is a smoothly embedded closed solid torus. Here are the details. In the chart the sublevel is $S^1\times D_*$ by invariance. The planar compact set $D_*$ contains a neighborhood of the origin. Its boundary is a single smooth embedded circle, since the level $S_{t_1}$ is connected, is the product of the first circle and the boundary, and is regular in the disk variables. There are no other boundary points by the neighborhood property at the axis and compact containment in the chart. The Jordan curve theorem and the smooth planar Schoenflies theorem now give a closed smooth disk. Indeed the exterior is excluded by compactness, and on the connected interior membership is constant.

Let $\Omega$ be the interior of that solid. All fields extend smoothly past its boundary in $W$. In [Zhang, Definition 1.1](https://arxiv.org/pdf/2612.23286v1) take the tuple $(\Omega,B,\mathcal P,K,\Psi,\Gamma)$. Conditions E1–E3 are force balance, solenoidality, boundary tangency and nonvanishing. Conditions Q1–Q3 were just established. The derivative of $\psi$ has a fixed nonzero sign on $(0,t_*]$, so the regular levels of $\Psi$ are precisely the given tori in this solid and its boundary is one level. The value at the axis is their limiting endpoint value by continuity and shrinking. There $d\Psi=0$ because $K$ and $B$ are tangent to the same curve. The pressure is constant on the tori and on the axis, the latter also following from $B\cdot\nabla\mathcal P=0$. This verifies N1–N2 without assuming a nondegenerate normal Hessian.

## C. Completion

In the regular case Zhang's Theorem A makes $\Gamma$ a circle. In either case the rest uses only the following results of the reduced Lean check.

1. For an angular filling with a circular axis, `Replay.fromCircle` gives a unit normal $n$ and center $o$ of this circle such that every rotation about $o+\mathbb R n$ preserves the filling, each regular level and the field. Apply it to $W$.
2. For $V=U\setminus\Gamma$, the band $0<s<t_0$ is therefore rotationally symmetric for that same axis. All of $V$ is a regular band with one-phase strength on every surface. Apply `IsodynamicContinuation` with this nonempty open subinterval. It gives the same rotation symmetry throughout $V$, including across any constant-strength levels. Since $U=V\cup W$ the symmetry holds everywhere. Pressure invariance follows as in the main proof.

The two geometric routes have overlapping inputs. The special external result in this route beyond the reduced Lean check is Zhang's Theorem A. The deduction from normalized bounce means to a quasisymmetric filling is also checked in Lean. The application of the circle theorem in §B is a written argument.
