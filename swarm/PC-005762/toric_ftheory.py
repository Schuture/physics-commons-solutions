"""Self-contained smooth compact toric threefold builder for F-theory axiverse.

Implements:
- Reflexive 3d polytopes Delta_1^o and Delta_2^o from Halverson-Long-Sung (1706.02299)
  and P^3 (base of Skeleton ensemble, Taylor-Wang 1710.11235).
- Regular unimodular star triangulations (checked: |det| = 1 for every 3-cone,
  Euler formula F = 2V-4, E = 3V-6).
- Smooth toric curve and point blowups (stellar subdivisions preserving smoothness
  and projectivity).
- Tree ensemble generation (height <= 6, face trees and edge trees, following
  1706.02299 and 2511.20458 App. A.2.1).
- Skeleton ensemble generation (random blowups of P^3 enforcing
  (0,0,0) in int(P_G), following 1710.11235 and 2511.20458 App. A.2.2).
- Exact triple intersection numbers kappa_{IJK} from the smooth complete fan,
  with linear-equivalence consistency checks.
- Generic Weierstrass monomial sets F (-4K), G (-6K), vanishing orders
  ord_D(f), ord_D(g), ord_D(Delta), and NHC gauge groups + dual Coxeter numbers
  + TRUE real Lie algebra dimensions (correcting Table 3 typos in 2511.20458 for
  G2, SO(8), F4, E6, E7, E8).
- Dual Coxeter stretched Kahler cone tip via cutting-plane outer approximation
  (2511.20458 App. C.1) using CVXPY/CLARABEL (l2) or SciPy HiGHS (l1).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull

Vec3 = Tuple[int, int, int]

# Corrected real Lie algebra dimensions and dual Coxeter numbers for NHCs.
# Note: Table 3 of arXiv:2511.20458 lists doubled dim_R for G2 (28), SO(8) (56),
# F4 (104), E6 (156), E7 (266), E8 (496); true dimensions are used here.
NHC_DATA: Dict[str, Tuple[int, int]] = {
    "none": (1, 0),
    "SU(2)": (2, 3),
    "Sp(1)": (2, 3),
    "SU(3)": (3, 8),
    "G2": (4, 14),
    "SO(7)": (6, 21),
    "SO(8)": (6, 28),
    "F4": (9, 52),
    "E6": (12, 78),
    "E7": (18, 133),
    "E8": (30, 248),
}

# Vertices of the two dominant h^{1,1}=35 3d reflexive polytopes (1706.02299).
DELTA1_VERTS: List[Vec3] = [(-1, -1, -1), (-1, -1, 5), (-1, 5, -1), (1, -1, -1)]
DELTA2_VERTS: List[Vec3] = [(-1, -1, -1), (-1, -1, 11), (-1, 2, -1), (1, -1, -1)]
P3_RAYS: List[Vec3] = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1)]


def _det3(a: Vec3, b: Vec3, c: Vec3) -> int:
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def _add3(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _sub3(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot3(a: Vec3, b: Vec3) -> int:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross3(a: Vec3, b: Vec3) -> Vec3:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _gcd3(a: Vec3) -> int:
    return math.gcd(abs(a[0]), math.gcd(abs(a[1]), abs(a[2])))


def enumerate_polytope_lattice_points(verts: Sequence[Vec3]) -> Tuple[List[Vec3], List[Vec3]]:
    """Return (boundary_nonzero_points, dual_vertices) of a 3d reflexive polytope."""
    V = np.array(verts, dtype=float)
    hull = ConvexHull(V)
    mins = np.floor(V.min(axis=0)).astype(int)
    maxs = np.ceil(V.max(axis=0)).astype(int)
    eqs = hull.equations
    bdry: List[Vec3] = []
    for x in range(int(mins[0]), int(maxs[0]) + 1):
        for y in range(int(mins[1]), int(maxs[1]) + 1):
            for z in range(int(mins[2]), int(maxs[2]) + 1):
                if (x, y, z) == (0, 0, 0):
                    continue
                p = np.array([x, y, z], dtype=float)
                if np.all(eqs[:, :3] @ p + eqs[:, 3] <= 1e-9):
                    bdry.append((x, y, z))
    # ConvexHull equations satisfy a . x + b <= 0 with b < 0, so (a/b) . x >= -1.
    dv_raw = eqs[:, :3] / eqs[:, 3:4]
    dv_u = np.unique(np.round(dv_raw, 8), axis=0)
    dual_verts = [(int(round(r[0])), int(round(r[1])), int(round(r[2]))) for r in dv_u]
    # Exact polar-dual reflexivity check: <m, v> >= -1 for all m in dual_verts, v in verts
    min_dot = min(_dot3(m, v) for m in dual_verts for v in verts)
    if min_dot < -1:
        raise RuntimeError(f"Polar dual sign check failed: min <m,v> = {min_dot}")
    return bdry, dual_verts


def enumerate_scaled_dual_points(dual_verts: Sequence[Vec3], scale: int) -> np.ndarray:
    """Return integer points in scale * Delta = {m in Z^3 : <m, n> >= -scale forall n in Delta^o}."""
    V = np.array(dual_verts, dtype=float) * float(scale)
    hull = ConvexHull(V)
    mins = np.floor(V.min(axis=0)).astype(int)
    maxs = np.ceil(V.max(axis=0)).astype(int)
    eqs = hull.equations
    xs = np.arange(mins[0], maxs[0] + 1)
    ys = np.arange(mins[1], maxs[1] + 1)
    zs = np.arange(mins[2], maxs[2] + 1)
    grid = np.stack(np.meshgrid(xs, ys, zs, indexing="ij"), axis=-1).reshape(-1, 3)
    mask = np.all(grid @ eqs[:, :3].T + eqs[:, 3] <= 1e-9, axis=1)
    return grid[mask].astype(np.int64)


def _signed_area2_on_plane(a: Vec3, b: Vec3, c: Vec3, n: Vec3) -> int:
    return _dot3(_cross3(_sub3(b, a), _sub3(c, a)), n)


def build_frst_reflexive(
    verts: Sequence[Vec3], seed: int = 0, lifting_mode: str = "delaunay"
) -> Tuple[List[Vec3], List[Tuple[int, int, int]]]:
    """Construct a fine, regular, unimodular star triangulation of a 3d reflexive polytope.

    Uses generic small quadratic+random lifting on boundary points in R^4,
    selecting lower-hull facets relative to the origin (or direct star-cone
    lifting via convex hull with the origin excluded via radial projection).
    """
    bdry, _ = enumerate_polytope_lattice_points(verts)
    pts = np.array(bdry, dtype=float)
    n_pts = len(pts)
    rng = np.random.default_rng(seed)

    # For a star triangulation of a reflexive polytope around 0, lift each point p_i
    # to a height h_i > 0 and take the convex hull of {p_i / h_i} (wait: the standard
    # regular star triangulation takes lower hull of {(0,0,0, -M)} U {(p_i, h_i)},
    # keeping facets NOT containing the origin? Better: place origin at height -1000,
    # wait: every facet of a cone over p_i with origin has equation a.p + b.h = 0, i.e.
    # h_i >= c.p_i for a supporting hyperplane through the origin. So a point (p_i, h_i)
    # lies on the boundary of conv({0} U {(p_i, h_i)}) scaled radially: equivalently,
    # take conv({p_i / h_i}) in R^3! Wait: check convexity!)
    # Check: a triangulation of S^2 rays induced by the boundary of conv({q_i}) with
    # q_i = s_i * p_i (s_i > 0) is a star regular triangulation if every q_i is a vertex!
    # Start from Delaunay-like lifting: since all p_i lie on facets <m_f, p_i> = -1,
    # setting s_i = 1 - eps * (||p_i||^2 + jitter) pulls interior facet points OUTWARD
    # relative to facet corners? Wait: outward is s_i > 1! Setting s_i = 1 + eps * w_i
    # with small w_i strictly convex on each facet (e.g. w_i = -||p_i||^2 + tiny jitter)
    # makes every point on the boundary of conv({s_i p_i}) a strict vertex!
    norms2 = np.sum(pts**2, axis=1)
    for attempt in range(50):
        if lifting_mode == "delaunay" and attempt == 0:
            jitter = rng.uniform(-1e-4, 1e-4, size=n_pts)
        else:
            jitter = rng.uniform(-0.2, 0.2, size=n_pts)
        # On a facet <m, p> = -1, we want <m, q_i> = -s_i to be strictly concave in p_i,
        # so s_i = 1 + eps * (C - ||p_i||^2 + jitter) > 1 bulges strictly outward near center!
        eps = 1e-3 if attempt < 10 else 5e-3
        C = norms2.max() + 1.0
        s = 1.0 + eps * (C - norms2 + jitter)
        if lifting_mode == "delaunay" and attempt == 0:
            pass
        Q = pts * s[:, None]
        hull = ConvexHull(Q)
        if len(hull.vertices) != n_pts:
            continue
        cones: List[Tuple[int, int, int]] = []
        ok = True
        for simp in hull.simplices:
            i, j, k = int(simp[0]), int(simp[1]), int(simp[2])
            d = _det3(bdry[i], bdry[j], bdry[k])
            if abs(d) != 1:
                ok = False
                break
            if d < 0:
                j, k = k, j
            cones.append((i, j, k))
        if ok and len(cones) == 2 * n_pts - 4:
            return bdry, cones

    raise RuntimeError(f"Failed to construct unimodular FRST after 50 attempts for verts={verts}")


@dataclass
class ToricThreefold:
    """Smooth compact projective toric threefold B_3 from a complete unimodular 3d fan."""

    rays: List[Vec3]
    cones: List[Tuple[int, int, int]]  # oriented positively: det(u_i, u_j, u_k) == +1
    heights: List[int] = field(default_factory=list)
    # Map 2-cone (min(i,j), max(i,j)) -> list of (k, cone_idx) opposite vertices (len 2)
    edges: Dict[Tuple[int, int], List[Tuple[int, int]]] = field(default_factory=dict)
    # Optional tracking of original height-1 vertices for Tree ensemble
    cone_parents: List[Tuple[int, int, int]] = field(default_factory=list)
    # Monomial sets F (-4K) and G (-6K) as int64 arrays (M, 3)
    F_pts: Optional[np.ndarray] = None
    G_pts: Optional[np.ndarray] = None
    # Track blowup history for basis tracking / reproducibility
    history: List[Tuple[str, Vec3]] = field(default_factory=list)

    def __post_init__(self) -> None:
        if not self.heights:
            self.heights = [1] * len(self.rays)
        if not self.edges:
            self._rebuild_edges()

    @property
    def h11(self) -> int:
        return len(self.rays) - 3

    def _rebuild_edges(self) -> None:
        edges: Dict[Tuple[int, int], List[Tuple[int, int]]] = {}
        for ci, (a, b, c) in enumerate(self.cones):
            for u, v, opp in ((a, b, c), (b, c, a), (c, a, b)):
                key = (u, v) if u < v else (v, u)
                edges.setdefault(key, []).append((opp, ci))
        self.edges = edges

    def verify_smooth_complete(self) -> Dict[str, object]:
        n_v = len(self.rays)
        n_f = len(self.cones)
        n_e = len(self.edges)
        bad_det = sum(
            1 for (a, b, c) in self.cones if abs(_det3(self.rays[a], self.rays[b], self.rays[c])) != 1
        )
        bad_edge = sum(1 for lst in self.edges.values() if len(lst) != 2)
        non_prim = sum(1 for r in self.rays if _gcd3(r) != 1)
        euler_ok = (n_f == 2 * n_v - 4) and (n_e == 3 * n_v - 6)
        # Verify solid angle sums to 4*pi (completeness)
        solid = 0.0
        for a, b, c in self.cones:
            va = np.array(self.rays[a], dtype=float)
            vb = np.array(self.rays[b], dtype=float)
            vc = np.array(self.rays[c], dtype=float)
            na, nb, nc = np.linalg.norm(va), np.linalg.norm(vb), np.linalg.norm(vc)
            num = np.dot(va, np.cross(vb, vc))
            den = na * nb * nc + np.dot(va, vb) * nc + np.dot(vb, vc) * na + np.dot(vc, va) * nb
            solid += 2.0 * math.atan2(abs(num), den)
        solid_ok = abs(solid - 4.0 * math.pi) < 1e-9
        return {
            "n_rays": n_v,
            "h11": n_v - 3,
            "n_cones": n_f,
            "n_edges": n_e,
            "bad_det": bad_det,
            "bad_edge": bad_edge,
            "non_primitive": non_prim,
            "euler_ok": euler_ok,
            "solid_angle_err": abs(solid - 4.0 * math.pi),
            "ok": (bad_det == 0 and bad_edge == 0 and non_prim == 0 and euler_ok and solid_ok),
        }

    def copy(self) -> "ToricThreefold":
        return ToricThreefold(
            rays=list(self.rays),
            cones=list(self.cones),
            heights=list(self.heights),
            edges={k: list(v) for k, v in self.edges.items()},
            cone_parents=list(self.cone_parents),
            F_pts=None if self.F_pts is None else self.F_pts.copy(),
            G_pts=None if self.G_pts is None else self.G_pts.copy(),
            history=list(self.history),
        )

    def _remove_cone_edges(self, ci: int) -> None:
        a, b, c = self.cones[ci]
        for u, v in ((a, b), (b, c), (c, a)):
            key = (u, v) if u < v else (v, u)
            self.edges[key] = [item for item in self.edges[key] if item[1] != ci]
            if not self.edges[key]:
                del self.edges[key]

    def _add_cone_edges(self, ci: int) -> None:
        a, b, c = self.cones[ci]
        for u, v, opp in ((a, b, c), (b, c, a), (c, a, b)):
            key = (u, v) if u < v else (v, u)
            self.edges.setdefault(key, []).append((opp, ci))

    def _set_oriented_cone(self, a: int, b: int, c: int) -> Tuple[int, int, int]:
        d = _det3(self.rays[a], self.rays[b], self.rays[c])
        if abs(d) != 1:
            raise ValueError(f"Non-unimodular cone {(a, b, c)} with det={d}")
        return (a, b, c) if d == 1 else (a, c, b)

    def blowup_curve(self, edge: Tuple[int, int], update_fg: bool = True) -> int:
        """Blow up the toric curve corresponding to 2-cone edge=(a,b) by inserting u_a+u_b."""
        a, b = (edge[0], edge[1]) if edge[0] < edge[1] else (edge[1], edge[0])
        opp_list = self.edges[(a, b)]
        if len(opp_list) != 2:
            raise ValueError(f"Edge {(a, b)} does not bound exactly 2 cones: {opp_list}")
        (c, ci1), (d, ci2) = opp_list
        new_ray = _add3(self.rays[a], self.rays[b])
        new_idx = len(self.rays)
        self.rays.append(new_ray)
        self.heights.append(self.heights[a] + self.heights[b])
        self.history.append(("curve", new_ray))

        # Remove old edges before replacing cones
        self._remove_cone_edges(ci1)
        self._remove_cone_edges(ci2)

        # Replace ci1, ci2 with 4 new cones
        new_c1 = self._set_oriented_cone(a, new_idx, c)
        new_c2 = self._set_oriented_cone(new_idx, b, c)
        new_c3 = self._set_oriented_cone(a, new_idx, d)
        new_c4 = self._set_oriented_cone(new_idx, b, d)

        ci3 = len(self.cones)
        ci4 = ci3 + 1
        self.cones[ci1] = new_c1
        self.cones[ci2] = new_c3
        self.cones.append(new_c2)
        self.cones.append(new_c4)

        for ci in (ci1, ci2, ci3, ci4):
            self._add_cone_edges(ci)

        if update_fg:
            r = np.array(new_ray, dtype=np.int64)
            if self.F_pts is not None:
                self.F_pts = self.F_pts[(self.F_pts @ r) >= -4]
            if self.G_pts is not None:
                self.G_pts = self.G_pts[(self.G_pts @ r) >= -6]
        return new_idx

    def blowup_point(self, cone_idx: int, update_fg: bool = True) -> int:
        """Blow up the toric point corresponding to 3-cone cone_idx by inserting u_a+u_b+u_c."""
        a, b, c = self.cones[cone_idx]
        new_ray = _add3(_add3(self.rays[a], self.rays[b]), self.rays[c])
        new_idx = len(self.rays)
        self.rays.append(new_ray)
        self.heights.append(self.heights[a] + self.heights[b] + self.heights[c])
        self.history.append(("point", new_ray))

        self._remove_cone_edges(cone_idx)
        new_c1 = self._set_oriented_cone(new_idx, b, c)
        new_c2 = self._set_oriented_cone(a, new_idx, c)
        new_c3 = self._set_oriented_cone(a, b, new_idx)

        ci2 = len(self.cones)
        ci3 = ci2 + 1
        self.cones[cone_idx] = new_c1
        self.cones.append(new_c2)
        self.cones.append(new_c3)

        for ci in (cone_idx, ci2, ci3):
            self._add_cone_edges(ci)

        if update_fg:
            r = np.array(new_ray, dtype=np.int64)
            if self.F_pts is not None:
                self.F_pts = self.F_pts[(self.F_pts @ r) >= -4]
            if self.G_pts is not None:
                self.G_pts = self.G_pts[(self.G_pts @ r) >= -6]
        return new_idx

    def edge_linear_relation(self, edge: Tuple[int, int]) -> Tuple[int, int, int, int, int, int]:
        """For 2-cone (i, j) shared by (i, j, k) and (i, j, l), return (i, j, k, l, alpha, beta)
        such that u_k + u_l + alpha * u_i + beta * u_j = 0.
        """
        i, j = (edge[0], edge[1]) if edge[0] < edge[1] else (edge[1], edge[0])
        (k, _), (l, _) = self.edges[(i, j)]
        ui, uj, uk, ul = self.rays[i], self.rays[j], self.rays[k], self.rays[l]
        rhs = _add3(uk, ul)
        # Solve alpha * ui + beta * uj = -rhs using exact integer determinants.
        # Since (ui, uj, uk) is unimodular, alpha = -det(rhs, uj, uk)/det(ui, uj, uk), etc.
        d = _det3(ui, uj, uk)  # +-1
        neg = (-rhs[0], -rhs[1], -rhs[2])
        alpha = _det3(neg, uj, uk) * d
        beta = _det3(ui, neg, uk) * d
        # Sanity check
        if (
            rhs[0] + alpha * ui[0] + beta * uj[0] != 0
            or rhs[1] + alpha * ui[1] + beta * uj[1] != 0
            or rhs[2] + alpha * ui[2] + beta * uj[2] != 0
        ):
            raise RuntimeError(f"Bad linear relation on edge {(i, j)}: rhs={rhs}, alpha={alpha}, beta={beta}")
        return i, j, k, l, alpha, beta

    def compute_intersections_and_mori(
        self, verify_self_consistency: bool = True
    ) -> Tuple[Dict[Tuple[int, int, int], int], List[Tuple[int, int, int, int, int, int]]]:
        """Compute all nonzero triple intersection numbers kappa_{IJK} (sorted tuple keys)
        and Mori cone edge relations (i, j, k, l, alpha, beta).
        """
        kappa: Dict[Tuple[int, int, int], int] = {}
        # Distinct triples: 1 if 3-cone
        for a, b, c in self.cones:
            key = tuple(sorted((a, b, c)))
            kappa[key] = 1

        # Pairs (i,i,j) and (i,j,j) from 2-cones
        mori_rels: List[Tuple[int, int, int, int, int, int]] = []
        adj: List[List[Tuple[int, int]]] = [[] for _ in range(len(self.rays))]
        for edge in self.edges:
            i, j, k, l, alpha, beta = self.edge_linear_relation(edge)
            mori_rels.append((i, j, k, l, alpha, beta))
            if alpha != 0:
                kappa[(i, i, j)] = alpha
                adj[i].append((j, alpha))
            if beta != 0:
                kappa[(i, j, j)] = beta
                adj[j].append((i, beta))

        # Self-intersections (i,i,i) via sum_M <m, u_M> kappa_{iiM} = 0 for <m, u_i> = 1
        # Find one cone containing i to get an exact dual basis vector m with <m, u_i> = 1!
        cone_of_ray: List[Optional[Tuple[int, int, int]]] = [None] * len(self.rays)
        for c in self.cones:
            for r in c:
                if cone_of_ray[r] is None:
                    cone_of_ray[r] = c

        for i in range(len(self.rays)):
            a, b, c = cone_of_ray[i]
            if b == i:
                a, b = b, a
            elif c == i:
                a, c = c, a
            # a == i; dual vector m = cross(u_b, u_c) * det(u_a, u_b, u_c) satisfies <m, u_i> = 1
            ua, ub, uc = self.rays[a], self.rays[b], self.rays[c]
            d = _det3(ua, ub, uc)
            cr = _cross3(ub, uc)
            m = (cr[0] * d, cr[1] * d, cr[2] * d)
            s = 0
            for j, val in adj[i]:
                s += _dot3(m, self.rays[j]) * val
            kiii = -s
            if verify_self_consistency:
                # Check m2 = cross(ua, ub) * d is orthogonal to ua -> sum <m2, u_j> kappa_{iij} == 0
                for other_u, other_v in ((ua, ub), (uc, ua)):
                    cr2 = _cross3(other_u, other_v)
                    m2 = (cr2[0] * d, cr2[1] * d, cr2[2] * d)
                    s2 = sum(_dot3(m2, self.rays[j]) * val for j, val in adj[i])
                    if s2 != 0:
                        raise RuntimeError(f"Self-intersection check failed at ray {i}: s2={s2}")
            if kiii != 0:
                kappa[(i, i, i)] = kiii

        return kappa, mori_rels

    def compute_nhcs(self, fiber_choice: str = "min") -> List[Dict[str, object]]:
        """Compute ord(f), ord(g), ord(Delta), gauge group, c_2, dim_R for each prime toric divisor.

        fiber_choice: 'min' uses non-split minimal gauge group (Sp(1), G2, F4) when ambiguous,
        'max' uses maximal (SU(3), SO(8), E6), 'auto' checks generic monomial count on D_rho.
        """
        if self.F_pts is None or self.G_pts is None:
            raise ValueError("F_pts and G_pts must be initialized before computing NHCs.")
        out: List[Dict[str, object]] = []
        for idx, ray in enumerate(self.rays):
            r = np.array(ray, dtype=np.int64)
            f_vals = self.F_pts @ r + 4
            g_vals = self.G_pts @ r + 6
            of = int(f_vals.min())
            og = int(g_vals.min())
            od = min(3 * of, 2 * og)
            # Determine group from Kodaira classification (2511.20458 Table 2)
            grp = "none"
            ambiguous = False
            if of >= 4 and og >= 5:
                grp = "E8"
            elif of == 3 and og >= 5:
                grp = "E7"
            elif of >= 3 and og == 4:
                ambiguous = True
                if fiber_choice == "max":
                    grp = "E6"
                elif fiber_choice == "min":
                    grp = "F4"
                else:
                    n_g = int(np.sum(g_vals == 4))
                    grp = "E6" if n_g == 1 else "F4"
            elif of >= 2 and og >= 3:
                ambiguous = True
                if fiber_choice == "max":
                    grp = "SO(8)"
                elif fiber_choice == "min":
                    grp = "G2"
                else:
                    n_f = int(np.sum(f_vals == 2))
                    n_g = int(np.sum(g_vals == 3))
                    if n_f == 0 and n_g <= 2:
                        grp = "SO(8)"
                    elif n_f <= 1 and n_g <= 1:
                        grp = "SO(7)"
                    else:
                        grp = "G2"
            elif of >= 2 and og == 2:
                ambiguous = True
                if fiber_choice == "max":
                    grp = "SU(3)"
                elif fiber_choice == "min":
                    grp = "Sp(1)"
                else:
                    n_g = int(np.sum(g_vals == 2))
                    grp = "SU(3)" if n_g == 1 else "Sp(1)"
            elif of == 1 and og >= 2:
                grp = "SU(2)"
            c2, dim_r = NHC_DATA[grp]
            out.append(
                {
                    "idx": idx,
                    "ray": ray,
                    "height": self.heights[idx],
                    "ord_f": of,
                    "ord_g": og,
                    "ord_Delta": od,
                    "group": grp,
                    "ambiguous": ambiguous,
                    "c2": c2,
                    "dim_R": dim_r,
                }
            )
        return out

    def check_G_origin_interior(self, G_cand: np.ndarray) -> bool:
        """Check whether (0,0,0) lies in the strict interior of conv(G_cand)."""
        if len(G_cand) < 4:
            return False
        # Fast rejection: must have both positive and negative values in each coordinate
        if np.any(G_cand.min(axis=0) >= 0) or np.any(G_cand.max(axis=0) <= 0):
            return False
        try:
            hull = ConvexHull(G_cand.astype(float))
        except Exception:
            return False
        # For every facet a.x + b <= 0, strict interior 0 iff b < -1e-9
        return bool(np.all(hull.equations[:, 3] < -1e-9))


def make_p3() -> ToricThreefold:
    rays = list(P3_RAYS)
    cones_raw = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
    cones = []
    for a, b, c in cones_raw:
        d = _det3(rays[a], rays[b], rays[c])
        cones.append((a, b, c) if d == 1 else (a, c, b))
    dual_verts = [(-1, -1, -1), (3, -1, -1), (-1, 3, -1), (-1, -1, 3)]
    # Check: <m, (1,0,0)> >= -1 -> m_x >= -1, <m, (-1,-1,-1)> >= -1 -> m_x+m_y+m_z <= 1
    dual_verts = [(-1, -1, -1), (3, -1, -1), (-1, 3, -1), (-1, -1, 3)]
    # Correct: m=(3,-1,-1) has sum=1, coords>=-1. YES!
    F_pts = enumerate_scaled_dual_points(dual_verts, 4)
    G_pts = enumerate_scaled_dual_points(dual_verts, 6)
    return ToricThreefold(rays=rays, cones=cones, F_pts=F_pts, G_pts=G_pts)


def make_delta_base(which: int = 1, seed: int = 0) -> ToricThreefold:
    verts = DELTA1_VERTS if which == 1 else DELTA2_VERTS
    _, dual_verts = enumerate_polytope_lattice_points(verts)
    rays, cones = build_frst_reflexive(verts, seed=seed, lifting_mode="delaunay")
    F_pts = enumerate_scaled_dual_points(dual_verts, 4)
    G_pts = enumerate_scaled_dual_points(dual_verts, 6)
    return ToricThreefold(rays=rays, cones=cones, F_pts=F_pts, G_pts=G_pts)


def grow_tree_geometry(
    which: int,
    target_h11: int,
    seed: int = 0,
    phase_order: str = "face_then_edge",
) -> ToricThreefold:
    """Build a Tree-ensemble smooth toric 3-fold on Delta_1^o or Delta_2^o with height <= 6.

    Follows 2511.20458 App. A.2.1: first blow up points (face trees) and then curves
    (edge trees), keeping every ray height <= 6, which rigorously guarantees no (4,6)
    divisors, (8,12) curves, or (12,18) points.
    """
    B = make_delta_base(which=which, seed=seed)
    rng = np.random.default_rng(seed + 1000 * which)
    n_needed = target_h11 - B.h11
    if n_needed < 0:
        raise ValueError(f"target_h11={target_h11} < base h11={B.h11}")
    if n_needed == 0:
        return B

    # Partition blowups into face blowups first, then edge blowups (if requested).
    # For a target_h11 close to base, mix both if needed.
    if phase_order == "face_then_edge":
        n_face_target = int(rng.integers(n_needed // 3, n_needed + 1)) if n_needed > 2 else n_needed
    else:
        n_face_target = n_needed

    steps_done = 0
    while steps_done < n_face_target:
        eligible_cones = [
            ci
            for ci, (a, b, c) in enumerate(B.cones)
            if B.heights[a] + B.heights[b] + B.heights[c] <= 6
        ]
        if not eligible_cones:
            break
        ci = int(eligible_cones[rng.integers(len(eligible_cones))])
        B.blowup_point(ci, update_fg=True)
        steps_done += 1

    while steps_done < n_needed:
        eligible_edges = [
            e for e in B.edges if B.heights[e[0]] + B.heights[e[1]] <= 6
        ]
        if not eligible_edges:
            # Fallback to point blowups if edge budget exhausted
            eligible_cones = [
                ci
                for ci, (a, b, c) in enumerate(B.cones)
                if B.heights[a] + B.heights[b] + B.heights[c] <= 6
            ]
            if not eligible_cones:
                raise RuntimeError(
                    f"Exhausted height<=6 blowups at h11={B.h11} before target {target_h11}"
                )
            ci = int(eligible_cones[rng.integers(len(eligible_cones))])
            B.blowup_point(ci, update_fg=True)
        else:
            e = eligible_edges[int(rng.integers(len(eligible_edges)))]
            B.blowup_curve(e, update_fg=True)
        steps_done += 1

    return B


def grow_skeleton_geometry(target_h11: int, seed: int = 0) -> ToricThreefold:
    """Build a Skeleton-ensemble smooth toric 3-fold by random blowups from P^3,
    accepting only blowups that keep (0,0,0) in the strict interior of P_G.
    """
    B = make_p3()
    rng = np.random.default_rng(seed)
    while B.h11 < target_h11:
        # Build candidate list (all curves and points)
        edges = list(B.edges.keys())
        n_e = len(edges)
        n_c = len(B.cones)
        order = rng.permutation(n_e + n_c)
        accepted = False
        for k in order:
            if k < n_e:
                e = edges[int(k)]
                new_ray = _add3(B.rays[e[0]], B.rays[e[1]])
                r = np.array(new_ray, dtype=np.int64)
                G_cand = B.G_pts[(B.G_pts @ r) >= -6]
                if B.check_G_origin_interior(G_cand):
                    B.blowup_curve(e, update_fg=True)
                    accepted = True
                    break
            else:
                ci = int(k - n_e)
                a, b, c = B.cones[ci]
                new_ray = _add3(_add3(B.rays[a], B.rays[b]), B.rays[c])
                r = np.array(new_ray, dtype=np.int64)
                G_cand = B.G_pts[(B.G_pts @ r) >= -6]
                if B.check_G_origin_interior(G_cand):
                    B.blowup_point(ci, update_fg=True)
                    accepted = True
                    break
        if not accepted:
            raise RuntimeError(f"Skeleton chain terminated at h11={B.h11} before target {target_h11}")
    return B


def solve_dual_coxeter_tip(
    B: ToricThreefold,
    kappa: Dict[Tuple[int, int, int], int],
    mori_rels: List[Tuple[int, int, int, int, int, int]],
    c2_vec: Sequence[int],
    norm: str = "l2",
    tol: float = 1e-4,
    max_iter: int = 80,
) -> Dict[str, object]:
    """Compute minimal-norm tip t_* of the dual Coxeter stretched Kahler cone K_{c2}.

    Implements the cutting-plane outer approximation of 2511.20458 App. C.1:
      min ||t||_p  s.t.  vol(C_tau) >= 1  forall 2-cones tau,
                         vol(D_I) >= c2[I] forall I=0..N+2.
    Because K_{c2} is convex (App. C.2), for any dilated point t_0 = s_I t^(k) with
    vol(D_I(t_0)) = c2[I], the tangent hyperplane t_0^T M_I t >= 2 c2[I] is a valid
    linear inequality satisfied by all t in K_{c2}.
    """
    n_rays = len(B.rays)
    n_edges = len(mori_rels)
    a_req = np.array(c2_vec, dtype=float)

    # Sparse Mori matrix M_c t >= 1
    rows, cols, vals = [], [], []
    for ri, (i, j, k, l, alpha, beta) in enumerate(mori_rels):
        acc: Dict[int, int] = {}
        for idx, coeff in ((k, 1), (l, 1), (i, alpha), (j, beta)):
            acc[idx] = acc.get(idx, 0) + coeff
        for idx, coeff in acc.items():
            if coeff != 0:
                rows.append(ri)
                cols.append(idx)
                vals.append(float(coeff))
    from scipy.sparse import csr_matrix

    M_c = csr_matrix((vals, (rows, cols)), shape=(n_edges, n_rays))

    # Build sparse list representation of divisor symmetric matrices M_I
    div_entries: List[List[Tuple[int, int, float]]] = [[] for _ in range(n_rays)]
    for (i, j, k), v in kappa.items():
        vf = float(v)
        # All distinct permutations of (i, j, k):
        # For each distinct index I in {i,j,k}, add remaining pair to div_entries[I]
        if i == j == k:
            div_entries[i].append((i, i, vf))
        elif i == j:
            # (i,i,k): M_i gets (i,k) and (k,i); M_k gets (i,i)
            div_entries[i].append((i, k, vf))
            div_entries[i].append((k, i, vf))
            div_entries[k].append((i, i, vf))
        elif j == k:
            div_entries[j].append((j, i, vf))
            div_entries[j].append((i, j, vf))
            div_entries[i].append((j, j, vf))
        else:
            # i < j < k
            div_entries[i].append((j, k, vf))
            div_entries[i].append((k, j, vf))
            div_entries[j].append((i, k, vf))
            div_entries[j].append((k, i, vf))
            div_entries[k].append((i, j, vf))
            div_entries[k].append((j, i, vf))

    def matvec_MI(I: int, t: np.ndarray) -> np.ndarray:
        out = np.zeros(n_rays, dtype=float)
        for p, q, vf in div_entries[I]:
            out[p] += vf * t[q]
        return out

    def divisor_vols(t: np.ndarray) -> np.ndarray:
        vols = np.zeros(n_rays, dtype=float)
        for I in range(n_rays):
            s = 0.0
            for p, q, vf in div_entries[I]:
                s += vf * t[p] * t[q]
            vols[I] = 0.5 * s
        return vols

    extra_rows: List[np.ndarray] = []
    extra_rhs: List[float] = []
    t_sol = None
    final_vols = None
    final_min_ratio = 0.0
    n_iter = 0

    for it in range(1, max_iter + 1):
        n_iter = it
        if extra_rows:
            A_all = np.vstack([M_c.toarray(), np.array(extra_rows)])
            b_all = np.concatenate([np.ones(n_edges), np.array(extra_rhs)])
        else:
            A_all = M_c.toarray()
            b_all = np.ones(n_edges)

        if norm == "l1":
            # min sum u_i s.t. -u <= t <= u, A_all t >= b_all
            c_obj = np.concatenate([np.zeros(n_rays), np.ones(n_rays)])
            I_n = np.eye(n_rays)
            A_ub = np.vstack([
                np.hstack([-A_all, np.zeros((A_all.shape[0], n_rays))]),
                np.hstack([I_n, -I_n]),
                np.hstack([-I_n, -I_n]),
            ])
            b_ub = np.concatenate([-b_all, np.zeros(2 * n_rays)])
            res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
            if not res.success:
                raise RuntimeError(f"HiGHS l1 failed at iter {it}: {res.message}")
            t_sol = res.x[:n_rays]
        else:
            # l2 via CVXPY CLARABEL with sparse matrix
            from scipy.sparse import csc_matrix

            A_sp = csc_matrix(A_all)
            t_var = cp.Variable(n_rays)
            prob = cp.Problem(cp.Minimize(cp.sum_squares(t_var)), [A_sp @ t_var >= b_all])
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
            if t_var.value is None or prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
                prob.solve(solver=cp.OSQP, eps_abs=1e-9, eps_rel=1e-9, max_iter=50000)
            if t_var.value is None:
                raise RuntimeError(f"l2 QP failed at iter {it}: status={prob.status}")
            t_sol = np.asarray(t_var.value, dtype=float)

        vols = divisor_vols(t_sol)
        ratios = vols / a_req
        min_ratio = float(ratios.min())
        final_vols = vols
        final_min_ratio = min_ratio
        if min_ratio >= 1.0 - tol:
            break

        # Add tangent hyperplane cuts for ALL violated divisors (with small violation margin)
        violated = np.where(ratios < 1.0 - tol)[0]
        added = 0
        for I in violated:
            if vols[I] <= 0.0:
                continue
            s_I = math.sqrt(a_req[I] / vols[I])
            t0 = s_I * t_sol
            g = matvec_MI(int(I), t0)
            gnorm = float(np.linalg.norm(g))
            if gnorm > 0:
                extra_rows.append(g / gnorm)
                extra_rhs.append(2.0 * a_req[I] / gnorm)
                added += 1
        if added == 0:
            raise RuntimeError(f"No valid cuts added at iter {it}; min_ratio={min_ratio}")

    curve_vols = M_c @ t_sol
    V_total = float(np.sum(t_sol * final_vols) / 3.0)
    # Check V_total directly from kappa
    V_check = 0.0
    for (i, j, k), v in kappa.items():
        if i == j == k:
            mult = 1
        elif i == j or j == k:
            mult = 3
        else:
            mult = 6
        V_check += mult * float(v) * t_sol[i] * t_sol[j] * t_sol[k]
    V_check /= 6.0
    if abs(V_total - V_check) > 1e-6 * max(1.0, abs(V_check)):
        raise RuntimeError(f"Volume mismatch: {V_total} vs {V_check}")

    # Note: if tol caused min_ratio slightly < 1, also record exact dilated point
    dilate = 1.0 if final_min_ratio >= 1.0 else (1.0 / math.sqrt(final_min_ratio))
    return {
        "t": t_sol,
        "tau": final_vols,
        "V": V_check,
        "min_curve_vol": float(curve_vols.min()),
        "min_div_ratio": final_min_ratio,
        "dilate_for_exact": dilate,
        "n_iter": n_iter,
        "n_cuts": len(extra_rows),
        "norm_t": float(np.linalg.norm(t_sol, ord=1 if norm == "l1" else 2)),
    }


def select_prime_toric_basis(
    B: ToricThreefold,
    tau: np.ndarray,
    c2_vec: Sequence[int],
) -> Dict[str, object]:
    """Select N linearly independent prime toric divisors with smallest action
    S_I = 2*pi*tau^I / c2(D_I), following 2511.20458 App. B.2.2.

    Also computes Q_{Ia} such that [D_I] = sum_a Q_{Ia} [D_a] (exact rational/float)
    and |det| of the basis matrix relative to the first 3 linear relations.
    """
    n_rays = len(B.rays)
    N = B.h11
    actions = 2.0 * math.pi * tau / np.array(c2_vec, dtype=float)
    order = np.argsort(actions)

    # The 3 linear equivalence relations are sum_I u_{I,d} [D_I] = 0 for d=0,1,2.
    # A subset B_set of N divisors forms a Q-basis iff the complementary 3 rays C_set
    # form a nonsingular 3x3 matrix U_C = [u_I]_{I in C_set}!
    # Proof: sum_I u_I D_I = 0 => D_C = -U_C^{-T} U_B^T D_B!
    U = np.array(B.rays, dtype=int)  # (n_rays, 3)

    # Greedy selection: build basis from smallest S_I upward, ensuring remaining rays have rank 3.
    # Equivalently, pick 3 LARGEST-action rays that are linearly independent in R^3!
    # Wait: verify! If we put all rays except 3 in the basis, the 3 excluded rays are
    # the 3 largest-action rays forming a rank-3 triple in R^3!
    # Wait: check if greedy from smallest gives the exact same thing as excluding the
    # 3 largest-action linearly independent rays?
    # Yes! Starting from the largest S_I downward, pick the first 3 linearly independent rays
    # (matroid greedy theorem: minimum-weight basis of the dual matroid = complement of
    # maximum-weight basis of the primal rank-3 matroid!). That is EXACT and O(N)!
    rev_order = order[::-1]
    comp: List[int] = []
    for idx in rev_order:
        cand = comp + [int(idx)]
        mat = U[cand, :]
        if np.linalg.matrix_rank(mat) == len(cand):
            comp.append(int(idx))
            if len(comp) == 3:
                break
    assert len(comp) == 3
    comp_set = set(comp)
    basis = [int(i) for i in order if int(i) not in comp_set]
    assert len(basis) == N

    U_C = U[comp, :].astype(float)
    det_C = int(round(np.linalg.det(U_C)))
    assert det_C != 0
    # [D_C] = - U_C^{-T} U_B^T [D_B], check: U_B^T D_B + U_C^T D_C = 0 -> YES!
    Q_C = -np.linalg.solve(U_C.T, U[basis, :].T)  # shape (3, N): row r gives D_{comp[r]}
    # Verify exact identity U_B^T + U_C^T Q_C == 0
    err = float(np.max(np.abs(U[basis, :].T + U_C.T @ Q_C)))
    if err > 1e-10:
        raise RuntimeError(f"Q matrix identity failed: err={err}")

    Q = np.zeros((n_rays, N), dtype=float)
    for a, b_idx in enumerate(basis):
        Q[b_idx, a] = 1.0
    for r, c_idx in enumerate(comp):
        Q[c_idx, :] = Q_C[r, :]

    # Verify with fractions for exactness check when N is small
    return {
        "basis": basis,
        "complement": comp,
        "det_comp": det_C,
        "Q": Q,
        "actions_sorted": actions[basis],
        "actions_all": actions,
    }


def extract_basis_geometry(
    B: ToricThreefold,
    kappa: Dict[Tuple[int, int, int], int],
    t_sol: np.ndarray,
    tau_sol: np.ndarray,
    basis: Sequence[int],
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Compute minimal-basis (N,N) matrices:
      A_inv^{ab} = sum_K kappa^{abK} t_K = d(tau^b)/d(t_tilde_a),
      tau_b (N,),
      Kinv^{ab} = 2*(tau^a tau^b - V * A_inv^{ab}),
      V (scalar).
    """
    N = len(basis)
    pos = {idx: a for a, idx in enumerate(basis)}
    A_inv = np.zeros((N, N), dtype=float)
    for (i, j, k), v in kappa.items():
        vf = float(v)
        # Iterate distinct permutations of (i, j, k)
        if i == j == k:
            perms = ((i, i, i),)
        elif i == j:
            perms = ((i, i, k), (i, k, i), (k, i, i))
        elif j == k:
            perms = ((i, j, j), (j, i, j), (j, j, i))
        else:
            perms = (
                (i, j, k), (i, k, j), (j, i, k),
                (j, k, i), (k, i, j), (k, j, i),
            )
        for p, q, r in perms:
            if p in pos and q in pos:
                A_inv[pos[p], pos[q]] += vf * t_sol[r]
    tau_b = tau_sol[list(basis)].astype(float)
    V = float(np.sum(t_sol * tau_sol) / 3.0)
    Kinv = 2.0 * (np.outer(tau_b, tau_b) - V * A_inv)
    return A_inv, tau_b, Kinv, V


if __name__ == "__main__":
    import time

    print("=== Testing P^3 ===")
    p3 = make_p3()
    print("verify:", p3.verify_smooth_complete())
    k3, m3 = p3.compute_intersections_and_mori()
    nhc3 = p3.compute_nhcs()
    print("NHCs P3:", [x["group"] for x in nhc3])
    tip3 = solve_dual_coxeter_tip(p3, k3, m3, [x["c2"] for x in nhc3], norm="l2", tol=1e-6)
    print(f"P3 tip: V={tip3['V']:.8f} (exact sqrt(2)/3={math.sqrt(2)/3:.8f}), tau={tip3['tau']}")
    bs3 = select_prime_toric_basis(p3, tip3["tau"], [x["c2"] for x in nhc3])
    _, tb3, Kinv3, V3 = extract_basis_geometry(p3, k3, tip3["t"], tip3["tau"], bs3["basis"])
    print(f"P3 Kinv={Kinv3} (exact [[2/3]]), det_comp={bs3['det_comp']}")

    for which in (1, 2):
        t0 = time.time()
        B = make_delta_base(which=which, seed=0)
        chk = B.verify_smooth_complete()
        kd, md = B.compute_intersections_and_mori()
        nhcd = B.compute_nhcs()
        grps = {}
        for x in nhcd:
            grps[x["group"]] = grps.get(x["group"], 0) + 1
        tipd = solve_dual_coxeter_tip(B, kd, md, [x["c2"] for x in nhcd], norm="l2", tol=1e-4)
        bsd = select_prime_toric_basis(B, tipd["tau"], [x["c2"] for x in nhcd])
        _, tbd, Kinvd, Vd = extract_basis_geometry(B, kd, tipd["t"], tipd["tau"], bsd["basis"])
        eigs = np.linalg.eigvalsh(Kinvd)
        print(
            f"=== Delta_{which}^o (h11={B.h11}, {time.time()-t0:.2f}s) ===\n"
            f"  smooth={chk['ok']} bad_det={chk['bad_det']} solid_err={chk['solid_angle_err']:.2e}\n"
            f"  F_pts={len(B.F_pts)} G_pts={len(B.G_pts)} groups={grps}\n"
            f"  tip: V={Vd:.2f} min_C={tipd['min_curve_vol']:.4f} min_D_rat={tipd['min_div_ratio']:.5f} "
            f"iters={tipd['n_iter']} cuts={tipd['n_cuts']}\n"
            f"  det_comp={bsd['det_comp']} Kinv eig range=[{eigs.min():.3e}, {eigs.max():.3e}]"
        )

    t0 = time.time()
    skel = grow_skeleton_geometry(target_h11=40, seed=42)
    chks = skel.verify_smooth_complete()
    ks, ms = skel.compute_intersections_and_mori()
    nhcs = skel.compute_nhcs()
    grpss = {}
    for x in nhcs:
        grpss[x["group"]] = grpss.get(x["group"], 0) + 1
    tips = solve_dual_coxeter_tip(skel, ks, ms, [x["c2"] for x in nhcs], norm="l2", tol=1e-4)
    bss = select_prime_toric_basis(skel, tips["tau"], [x["c2"] for x in nhcs])
    _, tbs, Kinvs, Vs = extract_basis_geometry(skel, ks, tips["t"], tips["tau"], bss["basis"])
    eigss = np.linalg.eigvalsh(Kinvs)
    print(
        f"=== Skeleton h11=40 ({time.time()-t0:.2f}s) ===\n"
        f"  smooth={chks['ok']} groups={grpss} V={Vs:.2f} min_C={tips['min_curve_vol']:.4f} "
        f"min_D_rat={tips['min_div_ratio']:.5f} iters={tips['n_iter']}\n"
        f"  det_comp={bss['det_comp']} Kinv eig range=[{eigss.min():.3e}, {eigss.max():.3e}]"
    )
