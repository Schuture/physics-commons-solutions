"""Periodic-BC droplet segmentation, tracking, and event (coalescence/breakup/drift/nucleation) analysis."""
import numpy as np
from scipy.ndimage import label


def segment_periodic(phi, dx, dy, thresh=0.0, min_area=4.0):
    """Label connected components of {phi > thresh} with 4-connectivity and periodic BCs.

    Returns (labels_periodic, props) where labels_periodic is int32 array (0 = background,
    1..K = droplets), and props is list of dicts for each droplet.
    """
    mask = phi > thresh
    Nx, Ny = phi.shape
    lab, n = label(mask)  # 4-connectivity default
    if n == 0:
        return lab, []

    # Union-find to merge labels across periodic x and y seams
    parent = np.arange(n + 1, dtype=np.int32)

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    # x seam
    lx0, lx1 = lab[0, :], lab[-1, :]
    m_x = (lx0 > 0) & (lx1 > 0)
    for a, b in zip(lx0[m_x], lx1[m_x]):
        union(int(a), int(b))
    # y seam
    ly0, ly1 = lab[:, 0], lab[:, -1]
    m_y = (ly0 > 0) & (ly1 > 0)
    for a, b in zip(ly0[m_y], ly1[m_y]):
        union(int(a), int(b))

    roots = np.array([find(i) for i in range(n + 1)], dtype=np.int32)
    lab = roots[lab]

    # Compute areas and filter tiny noise pixels < min_area
    cell_area = dx * dy
    counts = np.bincount(lab.ravel(), minlength=n + 1)
    keep_ids = np.where((counts >= max(1, int(np.ceil(min_area / cell_area)))) & (np.arange(n + 1) > 0))[0]
    remap = np.zeros(n + 1, dtype=np.int32)
    for new_id, old_id in enumerate(keep_ids, start=1):
        remap[old_id] = new_id
    lab = remap[lab]
    K = len(keep_ids)
    if K == 0:
        return lab, []

    Lx, Ly = Nx * dx, Ny * dy
    xs = (np.arange(Nx) + 0.5) * dx
    ys = (np.arange(Ny) + 0.5) * dy
    cx_cos = np.cos(2.0 * np.pi * xs / Lx)
    cx_sin = np.sin(2.0 * np.pi * xs / Lx)
    cy_cos = np.cos(2.0 * np.pi * ys / Ly)
    cy_sin = np.sin(2.0 * np.pi * ys / Ly)

    # Extract per-droplet properties via coordinate lists (fast for typical K ~ 10-300)
    ix, iy = np.nonzero(lab)
    ids = lab[ix, iy]
    order = np.argsort(ids)
    ix, iy, ids = ix[order], iy[order], ids[order]
    splits = np.searchsorted(ids, np.arange(1, K + 2))

    props = []
    for k in range(K):
        s, e = splits[k], splits[k + 1]
        px, py = ix[s:e], iy[s:e]
        area = (e - s) * cell_area
        # Circular mean centroid
        mx = np.arctan2(cx_sin[px].mean(), cx_cos[px].mean())
        my = np.arctan2(cy_sin[py].mean(), cy_cos[py].mean())
        x0 = (mx % (2.0 * np.pi)) * Lx / (2.0 * np.pi)
        y0 = (my % (2.0 * np.pi)) * Ly / (2.0 * np.pi)
        # Wrapped displacements around centroid for gyration tensor & aspect ratio
        dx_p = ((xs[px] - x0 + 0.5 * Lx) % Lx) - 0.5 * Lx
        dy_p = ((ys[py] - y0 + 0.5 * Ly) % Ly) - 0.5 * Ly
        cxx = np.mean(dx_p * dx_p)
        cyy = np.mean(dy_p * dy_p)
        cxy = np.mean(dx_p * dy_p)
        tr = cxx + cyy
        det = cxx * cyy - cxy * cxy
        disc = np.sqrt(max(0.0, 0.25 * tr * tr - det))
        l1 = 0.5 * tr + disc
        l2 = max(1e-12, 0.5 * tr - disc)
        aspect = np.sqrt(l1 / l2)
        # Isoperimetric/spread measure: for a disk Rg^2 = R^2/2 = A/(2*pi)
        compactness = area / (2.0 * np.pi * max(tr, 1e-12))
        props.append({
            "id": k + 1,
            "area": float(area),
            "d": float(np.sqrt(area)),
            "x": float(x0),
            "y": float(y0),
            "rg2": float(tr),
            "aspect": float(aspect),
            "compactness": float(compactness),
            "phi_mean": float(phi[px, py].mean()),
            "phi_max": float(phi[px, py].max()),
        })
    return lab, props


def match_frames(lab1, props1, lab2, props2, Lx, Ly, dt, min_overlap_frac=0.15, min_overlap_area=2.0):
    """Match droplets between two consecutive frames using pixel overlap.

    Returns dict with:
      - kept: list of (p1, p2, vx, vy, speed, dA_dt) for 1-to-1 links
      - merges: list of (list_of_p1, p2) for k>=2 -> 1 coalescence events
      - splits: list of (p1, list_of_p2) for 1 -> k>=2 breakup events
      - complex: count of k>=2 -> m>=2 events
      - nucleated: list of p2 with no parent
      - dissolved: list of p1 with no child
    """
    K1, K2 = len(props1), len(props2)
    if K1 == 0 or K2 == 0:
        return {
            "kept": [], "merges": [], "splits": [], "complex": 0,
            "nucleated": list(props2), "dissolved": list(props1),
        }
    # Overlap counts between labels in frame 1 and frame 2
    stride = K2 + 1
    both = (lab1 > 0) & (lab2 > 0)
    pair = lab1[both].astype(np.int64) * stride + lab2[both].astype(np.int64)
    uniq, cnts = np.unique(pair, return_counts=True)

    dx = Lx / lab1.shape[0]
    dy = Ly / lab1.shape[1]
    cell_area = dx * dy

    # Build bipartite adjacency if overlap >= min_overlap_frac * min(A1, A2) OR >= min_overlap_area
    adj1 = {i: [] for i in range(1, K1 + 1)}
    adj2 = {j: [] for j in range(1, K2 + 1)}
    for u, c in zip(uniq, cnts):
        i = int(u // stride)
        j = int(u % stride)
        oa = c * cell_area
        a1 = props1[i - 1]["area"]
        a2 = props2[j - 1]["area"]
        if oa >= min_overlap_area or oa >= min_overlap_frac * min(a1, a2):
            adj1[i].append(j)
            adj2[j].append(i)

    # Connected components of the bipartite graph
    vis1, vis2 = set(), set()
    kept, merges, splits, nucleated, dissolved = [], [], [], [], []
    n_complex = 0

    for i0 in range(1, K1 + 1):
        if i0 in vis1:
            continue
        comp1, comp2 = [], []
        stack = [(1, i0)]
        vis1.add(i0)
        while stack:
            side, u = stack.pop()
            if side == 1:
                comp1.append(u)
                for v in adj1[u]:
                    if v not in vis2:
                        vis2.add(v)
                        stack.append((2, v))
            else:
                comp2.append(u)
                for v in adj2[u]:
                    if v not in vis1:
                        vis1.add(v)
                        stack.append((1, v))
        if len(comp1) == 1 and len(comp2) == 0:
            dissolved.append(props1[comp1[0] - 1])
        elif len(comp1) == 1 and len(comp2) == 1:
            p1, p2 = props1[comp1[0] - 1], props2[comp2[0] - 1]
            dx_c = ((p2["x"] - p1["x"] + 0.5 * Lx) % Lx) - 0.5 * Lx
            dy_c = ((p2["y"] - p1["y"] + 0.5 * Ly) % Ly) - 0.5 * Ly
            vx, vy = dx_c / dt, dy_c / dt
            kept.append((p1, p2, vx, vy, float(np.hypot(vx, vy)), (p2["area"] - p1["area"]) / dt))
        elif len(comp1) >= 2 and len(comp2) == 1:
            merges.append(([props1[i - 1] for i in comp1], props2[comp2[0] - 1]))
        elif len(comp1) == 1 and len(comp2) >= 2:
            splits.append((props1[comp1[0] - 1], [props2[j - 1] for j in comp2]))
        else:
            n_complex += 1

    for j0 in range(1, K2 + 1):
        if j0 not in vis2:
            nucleated.append(props2[j0 - 1])

    return {
        "kept": kept, "merges": merges, "splits": splits, "complex": n_complex,
        "nucleated": nucleated, "dissolved": dissolved,
    }


def make_circular_droplet(Nx, Ny, Lx, Ly, x0, y0, R, D22, D_tilde, phi_bar=None, amp=1.0,
                          width=1.4, vel_dir=(1.0, 0.0), psi_kick=0.3):
    """Initialize a circular droplet at (x0, y0) of radius R with small dipole psi bias to trigger drift."""
    xs = (np.arange(Nx) + 0.5) * (Lx / Nx)
    ys = (np.arange(Ny) + 0.5) * (Ly / Ny)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    dx = ((X - x0 + 0.5 * Lx) % Lx) - 0.5 * Lx
    dy = ((Y - y0 + 0.5 * Ly) % Ly) - 0.5 * Ly
    r = np.hypot(dx, dy)
    phi = amp * np.tanh((R - r) / width)
    if phi_bar is not None:
        phi = phi + (phi_bar - phi.mean())
    ux, uy = vel_dir
    un = np.hypot(ux, uy)
    if un > 0:
        ux, uy = ux / un, uy / un
    # Steady bulk psi = (D_tilde/D22)*phi plus dipole gradient along vel_dir
    psi = (D_tilde / D22) * phi - psi_kick * (dx * ux + dy * uy) / max(R, 1.0) * np.exp(-0.5 * (r / (1.5 * max(R, 2.0))) ** 2)
    psi -= psi.mean()
    return phi, psi
