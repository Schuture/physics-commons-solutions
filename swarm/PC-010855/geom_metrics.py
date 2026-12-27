#!/usr/bin/env python3
"""
Crystal structure parsing and geometric similarity metrics for PC-010855:
  - CIF (via gemmi, including space-group expansion and disorder component extraction)
    and Quantum ESPRESSO .scf.in parsing
  - Niggli reduced-cell distance (rmsd_rCL, rmsd_rCA, dV_rel)
  - Periodic molecular extraction via covalent-bond BFS
  - Simulated Cu Ka PXRD with Cromer-Mann scattering factors (ADP-free)
  - de Gelder (2001) triangle-weighted cross-correlation powder similarity (PXS)
  - VC-PWDF (Mayo, Otero-de-la-Roza & Johnson 2021/2022) variable-cell powder diff
    + polar-decomposition strain norm + optional 2x supercell polytype check
  - COMPACK-style N-molecule cluster overlay (n_match, rmsd_N, rmsd_conf)
  - Neumann-Perrin (2005) periodic RMSCD
"""
import os, sys, re, math
from collections import deque, Counter
import numpy as np
from scipy.optimize import linear_sum_assignment
import gemmi
import spglib

# Covalent radii (Angstrom, CCDC / Alvarez-style for organic molecular BFS)
COV_RAD = {
    'H': 0.31, 'D': 0.31, 'B': 0.84, 'C': 0.76, 'N': 0.71, 'O': 0.66,
    'F': 0.57, 'Si': 1.11, 'P': 1.07, 'S': 1.05, 'Cl': 1.02, 'Br': 1.20, 'I': 1.39,
}

# Cromer-Mann X-ray scattering factor parameters: [a1,b1,a2,b2,a3,b3,a4,b4,c]
# Source: International Tables for Crystallography Vol. C, Table 6.1.1.4
CROMER_MANN = {
    'H':  [0.489918, 20.6593, 0.262003, 7.74039, 0.196767, 49.5519, 0.049879, 2.20159, 0.001305],
    'D':  [0.489918, 20.6593, 0.262003, 7.74039, 0.196767, 49.5519, 0.049879, 2.20159, 0.001305],
    'B':  [2.0545, 23.2185, 1.3326, 1.0210, 1.0979, 60.3498, 0.7068, 0.1403, -0.1932],
    'C':  [2.3100, 20.8439, 1.0200, 10.2075, 1.5886, 0.5687, 0.8650, 51.6512, 0.2156],
    'N':  [12.2126, 0.0057, 3.1322, 9.8933, 2.0125, 28.9975, 1.1663, 0.5826, -11.5290],
    'O':  [3.0485, 13.2771, 2.2868, 5.7011, 1.5463, 0.3239, 0.8670, 32.9089, 0.2508],
    'F':  [3.5392, 10.2825, 2.6412, 4.2944, 1.5170, 0.2615, 1.0243, 26.1476, 0.2776],
    'Si': [6.2915, 2.4386, 3.0353, 32.3337, 1.9891, 0.6785, 1.5410, 81.6937, 1.1407],
    'P':  [6.4345, 1.9067, 4.1791, 27.1570, 1.7800, 0.5260, 1.4908, 68.1645, 1.1149],
    'S':  [6.9053, 1.4679, 5.2034, 22.2151, 1.4379, 0.2536, 1.5863, 56.1720, 0.8669],
    'Cl': [11.4604, 0.0104, 7.1964, 1.1662, 6.2556, 18.5194, 1.6455, 47.7784, -9.5574],
    'Br': [17.1789, 2.1723, 5.2358, 16.5796, 5.6377, 0.2609, 3.9851, 41.4328, 2.9557],
    'I':  [20.1472, 4.3470, 18.9949, 0.3814, 7.5138, 27.7660, 2.2735, 66.8776, 4.0712],
}

def norm_elem(sym):
    s = re.sub(r'[^A-Za-z]', '', str(sym))
    if not s:
        return 'C'
    s = s[0].upper() + s[1:].lower()
    if s == 'D':
        return 'H'
    return s

def lattice_from_params(a, b, c, alpha, beta, gamma):
    """Row-vector lattice matrix H (3x3): cart = frac @ H."""
    ar, br, gr = np.radians([alpha, beta, gamma])
    ca, cb, cg = np.cos(ar), np.cos(br), np.cos(gr)
    sg = np.sin(gr)
    v1 = np.array([a, 0.0, 0.0])
    v2 = np.array([b * cg, b * sg, 0.0])
    v3x = c * cb
    v3y = c * (ca - cb * cg) / sg
    v3z = math.sqrt(max(c * c - v3x * v3x - v3y * v3y, 1e-12))
    v3 = np.array([v3x, v3y, v3z])
    return np.vstack([v1, v2, v3])

def cell_params(H):
    a, b, c = np.linalg.norm(H, axis=1)
    al = np.degrees(np.arccos(np.clip(np.dot(H[1], H[2]) / (b * c), -1.0, 1.0)))
    be = np.degrees(np.arccos(np.clip(np.dot(H[0], H[2]) / (a * c), -1.0, 1.0)))
    ga = np.degrees(np.arccos(np.clip(np.dot(H[0], H[1]) / (a * b), -1.0, 1.0)))
    V = abs(np.linalg.det(H))
    return float(a), float(b), float(c), float(al), float(be), float(ga), float(V)

def _pbc_dist(df, H):
    df_w = df - np.round(df)
    dc = df_w @ H
    return np.linalg.norm(dc, axis=-1), df_w

def _dedup_atoms(species, fracs, occs, H, tol=0.35):
    """Deduplicate symmetry-equivalent overlapping sites; resolve disorder by keeping highest occupancy."""
    n = len(species)
    if n == 0:
        return species, fracs, False
    # First remove exact symmetry overlaps of the SAME atom/altloc
    order = np.argsort(-np.array(occs))
    keep_s, keep_f, keep_o = [], [], []
    disordered = any(o < 0.99 for o in occs)
    for idx in order:
        f = fracs[idx] % 1.0
        s = species[idx]
        o = occs[idx]
        clash = False
        for ks, kf, ko in zip(keep_s, keep_f, keep_o):
            df = f - kf
            df -= np.round(df)
            d = float(np.linalg.norm(df @ H))
            if d < tol:
                clash = True
                break
        if not clash:
            keep_s.append(s)
            keep_f.append(f)
            keep_o.append(o)
    return keep_s, np.array(keep_f, dtype=np.float64), disordered

def parse_cif(path):
    """Parse small-molecule or general CIF into P1 full cell dict using gemmi."""
    doc = gemmi.cif.read_file(path)
    block = doc.sole_block() if len(doc) == 1 else doc[0]
    for b in doc:
        if b.find_value('_cell_length_a'):
            block = b
            break
    ss = gemmi.make_small_structure_from_block(block)
    uc = ss.cell
    H = lattice_from_params(uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma)
    sg = ss.find_spacegroup() if hasattr(ss, 'find_spacegroup') else (
        gemmi.find_spacegroup_by_name(ss.spacegroup_hm) if ss.spacegroup_hm else None
    )
    if sg is None:
        sym_loop = block.find_values('_symmetry_equiv_pos_as_xyz')
        if not sym_loop:
            sym_loop = block.find_values('_space_group_symop_operation_xyz')
        if sym_loop:
            ops = gemmi.GroupOps([gemmi.parse_triplet(str(x).strip().strip("'\"")) for x in sym_loop])
        else:
            ops = gemmi.SpaceGroup(1).operations()
    else:
        ops = sg.operations()
    # Robust extraction: prefer raw CIF loop if SmallStructure misses atoms (e.g., no _atom_site_label)
    # or if _atom_site_type_symbol is present explicitly (avoids misreading labels like Ca/Ni for C/N!).
    raw_sites = []
    tbl = block.find(['_atom_site_type_symbol', '_atom_site_fract_x', '_atom_site_fract_y', '_atom_site_fract_z'])
    lbl_tbl = block.find(['_atom_site_label'])
    occ_tbl = block.find(['_atom_site_occupancy'])
    if tbl and len(tbl) > 0:
        for ri in range(len(tbl)):
            sym_s = str(tbl[ri][0]).strip().strip("'\"")
            lbl_s = str(lbl_tbl[ri][0]).strip().strip("'\"").upper() if (lbl_tbl and ri < len(lbl_tbl)) else ''
            # Fix quirky Ammon Blind-Test CIF symbols: CARn -> Ca (meant C), NITn -> Ni (meant N)
            if sym_s == 'Ca' and lbl_s.startswith('CAR'):
                sym_s = 'C'
            elif sym_s == 'Ni' and lbl_s.startswith('NIT'):
                sym_s = 'N'
            def _pf(s):
                s = str(s).strip().split('(')[0]
                return float(s) if s not in ('?', '.') else 0.0
            fx = _pf(tbl[ri][1]); fy = _pf(tbl[ri][2]); fz = _pf(tbl[ri][3])
            occ = _pf(occ_tbl[ri][0]) if (occ_tbl and ri < len(occ_tbl)) else 1.0
            raw_sites.append((norm_elem(sym_s), fx, fy, fz, occ))
    else:
        for site in ss.sites:
            raw_sites.append((norm_elem(site.element.name), float(site.fract.x), float(site.fract.y), float(site.fract.z), float(site.occ)))
    # Check disorder in asymmetric unit
    has_disorder = any(occ < 0.99 for _, _, _, _, occ in raw_sites) or any(
        site.disorder_group != 0 for site in ss.sites
    )
    all_s, all_f, all_o = [], [], []
    for el, fx, fy, fz, occ in raw_sites:
        if occ < 0.05:
            continue
        seen_site = []
        for op in ops:
            p = np.array(op.apply_to_xyz([fx, fy, fz]), dtype=np.float64) % 1.0
            dup = False
            for sp in seen_site:
                df = p - sp
                df -= np.round(df)
                if np.linalg.norm(df @ H) < 0.15:
                    dup = True
                    break
            if not dup:
                seen_site.append(p)
                all_s.append(el)
                all_f.append(p)
                all_o.append(occ)
    if has_disorder:
        # Remove split-site clashes keeping highest occupancy
        species, fracs, _ = _dedup_atoms(all_s, np.array(all_f), all_o, H, tol=0.45)
    else:
        species, fracs, _ = _dedup_atoms(all_s, np.array(all_f), all_o, H, tol=0.15)
    # Parse temperature metadata if present
    temp = None
    for tag in ('_diffrn_ambient_temperature', '_cell_measurement_temperature'):
        v = block.find_value(tag)
        if v and v not in ('?', '.'):
            m = re.match(r'([0-9]+(?:\.[0-9]+)?)', str(v).strip().strip("'\""))
            if m:
                temp = float(m.group(1))
                break
    return {
        'path': path,
        'cell': H,
        'species': species,
        'fracs': fracs,
        'temperature': temp,
        'disordered': has_disorder,
        'spacegroup': sg.hm if sg else 'P 1',
    }

def parse_qe(path):
    """Parse Quantum ESPRESSO .scf.in file into P1 full cell dict."""
    txt = open(path).read()
    lines = txt.splitlines()
    cell = []
    atoms_s, atoms_f = [], []
    mode = None
    cell_unit = 'angstrom'
    pos_unit = 'crystal'
    for l in lines:
        s = l.strip()
        low = s.lower()
        if low.startswith('cell_parameters'):
            # In Quantum ESPRESSO: 'angstrom' -> A; 'bohr' or 'cubic'/'alat' (with celldm(1)=1.0) -> bohr!
            if 'angstrom' in low:
                cell_unit = 'angstrom'
            else:
                cell_unit = 'bohr'
            mode = 'cell'; cell = []; continue
        if low.startswith('atomic_positions'):
            if 'angstrom' in low: pos_unit = 'angstrom'
            elif 'bohr' in low: pos_unit = 'bohr'
            else: pos_unit = 'crystal'
            mode = 'pos'; continue
        if mode == 'cell':
            if not s:
                if len(cell) == 3: mode = None
                continue
            cell.append([float(x) for x in s.split()[:3]])
            if len(cell) == 3: mode = None
        elif mode == 'pos':
            if not s or s.startswith(('K_POINTS', 'CELL_', '&', '/')):
                mode = None; continue
            p = s.split()
            if len(p) >= 4:
                atoms_s.append(norm_elem(p[0]))
                atoms_f.append([float(p[1]), float(p[2]), float(p[3])])
    H = np.array(cell, dtype=np.float64)
    if cell_unit == 'bohr':
        H *= 0.529177210903
    arr = np.array(atoms_f, dtype=np.float64)
    if pos_unit == 'bohr':
        arr = (arr * 0.529177210903) @ np.linalg.inv(H)
    elif pos_unit == 'angstrom':
        arr = arr @ np.linalg.inv(H)
    arr = arr % 1.0
    # Ensure right-handed
    if np.linalg.det(H) < 0:
        H[2] = -H[2]
        arr[:, 2] = (-arr[:, 2]) % 1.0
    return {
        'path': path,
        'cell': H,
        'species': atoms_s,
        'fracs': arr,
        'temperature': 0.0,
        'disordered': False,
        'spacegroup': 'P 1',
    }

def parse_structure(path):
    if path.lower().endswith('.cif'):
        s = parse_cif(path)
    else:
        s = parse_qe(path)
    if np.linalg.det(s['cell']) < 0:
        H = s['cell'].copy()
        H[2] = -H[2]
        f = s['fracs'].copy()
        f[:, 2] = (-f[:, 2]) % 1.0
        s['cell'], s['fracs'] = H, f
    s['mols'] = extract_molecules(s)
    s['Z'] = len(s['mols'])
    return s

def extract_molecules(struct, scale=1.22, margin=0.25):
    """Extract unwrapped whole molecules in Cartesian coordinates via periodic BFS."""
    H = struct['cell']
    species = struct['species']
    fracs = struct['fracs']
    n = len(species)
    radii = np.array([COV_RAD.get(sp, 0.80) for sp in species])
    # Pairwise periodic distance via minimum image across neighbor cells (-1,0,1)
    # Use shift vectors for small cells (a, b, or c < 5 A)
    lens = np.linalg.norm(H, axis=1)
    nrep = np.maximum(1, np.ceil(2.6 / np.maximum(lens, 1.0)).astype(int))
    # Build adjacency with lattice shift vector!
    adj = [[] for _ in range(n)]
    shifts = []
    for ix in range(-nrep[0], nrep[0] + 1):
        for iy in range(-nrep[1], nrep[1] + 1):
            for iz in range(-nrep[2], nrep[2] + 1):
                shifts.append((ix, iy, iz))
    shifts = np.array(shifts, dtype=np.float64)
    # Check pairwise distances
    cart = fracs @ H
    shift_cart = shifts @ H
    # Vectorized over shifts for speed (n <= 400 typical)
    diff0 = cart[None, :, :] - cart[:, None, :] # (n, n, 3)
    rcut = scale * (radii[:, None] + radii[None, :])
    # Check X-H bonds slightly tighter/safer to prevent H bridging
    is_hh = np.array([[species[i] == 'H' and species[j] == 'H' for j in range(n)] for i in range(n)])
    rcut = np.where(is_hh, 0.0, rcut)
    for sh, shc in zip(shifts, shift_cart):
        d2 = np.sum((diff0 + shc[None, None, :]) ** 2, axis=-1)
        is_zero = (sh[0] == 0 and sh[1] == 0 and sh[2] == 0)
        mask = (d2 > 0.15 ** 2) & (d2 < rcut ** 2)
        if is_zero:
            np.fill_diagonal(mask, False)
        ii, jj = np.where(mask)
        sh_i = tuple(int(x) for x in sh)
        for i, j in zip(ii, jj):
            adj[i].append((j, sh_i))
    visited = [False] * n
    mols = []
    for start in range(n):
        if visited[start]:
            continue
        q = deque([(start, np.array([0, 0, 0], dtype=int))])
        visited[start] = True
        atoms_idx = []
        atom_shifts = []
        while q:
            u, su = q.popleft()
            atoms_idx.append(u)
            atom_shifts.append(su)
            for v, sh in adj[u]:
                if not visited[v]:
                    visited[v] = True
                    q.append((v, su + np.array(sh, dtype=int)))
        idxs = np.array(atoms_idx, dtype=int)
        shs = np.array(atom_shifts, dtype=np.float64)
        mol_fracs = fracs[idxs] + shs
        mol_cart = mol_fracs @ H
        mol_sp = [species[k] for k in idxs]
        # Wrap molecule centroid into [0, 1)^3
        com_f = mol_fracs.mean(axis=0)
        wrap = np.floor(com_f)
        mol_fracs -= wrap
        mol_cart = mol_fracs @ H
        mols.append({
            'indices': idxs,
            'shifts': shs - wrap,
            'species': mol_sp,
            'fracs': mol_fracs,
            'cart': mol_cart,
            'centroid': mol_cart.mean(axis=0),
            'centroid_heavy': mol_cart[[k for k, sp in enumerate(mol_sp) if sp != 'H']].mean(axis=0)
                              if any(sp != 'H' for sp in mol_sp) else mol_cart.mean(axis=0),
            'formula': tuple(sorted(Counter(mol_sp).items())),
        })
    return mols

def niggli_cell(H):
    """Return Niggli-reduced row-vector lattice matrix H_n and integer transform P (H_n = P @ H)."""
    Hn = spglib.niggli_reduce(H.copy(), eps=1e-5)
    if Hn is None:
        return H.copy(), np.eye(3, dtype=int)
    if np.linalg.det(Hn) < 0:
        Hn = -Hn
    P = np.rint(Hn @ np.linalg.inv(H)).astype(int)
    if abs(round(np.linalg.det(P))) != 1:
        return H.copy(), np.eye(3, dtype=int)
    return Hn, P

def reduced_cell_metrics(A, B):
    HA, _ = niggli_cell(A['cell'])
    HB, _ = niggli_cell(B['cell'])
    pa = cell_params(HA)
    pb = cell_params(HB)
    # Sort lengths a<=b<=c check (Niggli enforces a<=b<=c)
    la, lb = np.sort(pa[:3]), np.sort(pb[:3])
    rmsd_rCL = float(np.sqrt(np.mean((la - lb) ** 2)))
    rmsd_rCA = float(np.sqrt(np.mean((np.array(pa[3:6]) - np.array(pb[3:6])) ** 2)))
    va = pa[6] / max(A['Z'], 1)
    vb = pb[6] / max(B['Z'], 1)
    dV_rel = float(abs(va - vb) / (0.5 * (va + vb)))
    return {'rmsd_rCL': rmsd_rCL, 'rmsd_rCA': rmsd_rCA, 'dV_rel': dV_rel, 'Vmol_A': va, 'Vmol_B': vb}

def _transform_struct(struct, P):
    """Transform lattice by integer matrix P: H_new = P @ H_old. Supports |det(P)| >= 1 (supercell!)."""
    H_old = struct['cell']
    H_new = P @ H_old
    if np.linalg.det(H_new) < 0:
        P = -P
        H_new = -H_new
    detP = int(round(abs(np.linalg.det(P))))
    Pinv = np.linalg.inv(P)
    if detP == 1:
        new_f = (struct['fracs'] @ Pinv) % 1.0
        new_s = list(struct['species'])
    else:
        # Enumerate integer lattice points inside supercell P
        inv_P = np.linalg.inv(P)
        corners = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)], dtype=float)
        old_corners = corners @ P
        lo = np.floor(old_corners.min(axis=0)).astype(int) - 1
        hi = np.ceil(old_corners.max(axis=0)).astype(int) + 1
        shifts = []
        seen = []
        for ix in range(lo[0], hi[0] + 1):
            for iy in range(lo[1], hi[1] + 1):
                for iz in range(lo[2], hi[2] + 1):
                    v = np.array([ix, iy, iz], dtype=float) @ Pinv
                    vw = v % 1.0
                    # Handle rounding near 1.0
                    vw = np.where(vw > 1.0 - 1e-8, 0.0, vw)
                    if not any(np.linalg.norm((vw - sv) - np.round(vw - sv)) < 1e-6 for sv in seen):
                        seen.append(vw)
                        shifts.append(np.array([ix, iy, iz], dtype=float))
        new_f_list, new_s = [], []
        for sh in shifts:
            nf = ((struct['fracs'] + sh[None, :]) @ Pinv) % 1.0
            new_f_list.append(nf)
            new_s.extend(struct['species'])
        new_f = np.vstack(new_f_list)
    return {'cell': H_new, 'species': new_s, 'fracs': new_f}

def compute_pxrd(H, species, fracs, wavelength=1.54056, th2_min=5.0, th2_max=45.0,
                 npts=4001, sigma=0.08, include_h=False):
    """Simulated Cu Ka PXRD (ADP-free) with Cromer-Mann form factors and LP factor."""
    if not include_h:
        keep = [i for i, sp in enumerate(species) if sp != 'H']
        species = [species[i] for i in keep]
        fracs = fracs[keep]
    n = len(species)
    if n == 0:
        return np.zeros(npts)
    # Reciprocal lattice (2*pi omitted; rows are b1, b2, b3 satisfying a_i . b_j = delta_ij)
    G = np.linalg.inv(H).T
    s_max = np.sin(np.radians(th2_max / 2.0)) / wavelength
    s_min = np.sin(np.radians(th2_min / 2.0)) / wavelength
    # Bound h, k, l by |G^{-1}| = H row lengths: h_max = ceil(2 * s_max * |a|)
    hmax = np.ceil(2.0 * s_max * np.linalg.norm(H, axis=1) + 1e-6).astype(int)
    hmax = np.minimum(hmax, 18) # prevent OOM on badly skewed relaxed cells!
    hs = np.arange(-hmax[0], hmax[0] + 1)
    ks = np.arange(-hmax[1], hmax[1] + 1)
    ls = np.arange(-hmax[2], hmax[2] + 1)
    hh, kk, ll = np.meshgrid(hs, ks, ls, indexing='ij')
    hkl = np.stack([hh.ravel(), kk.ravel(), ll.ravel()], axis=1)
    # Use Friedel symmetry: keep half-space (h>0 or (h==0 and k>0) or (h==0 and k==0 and l>0))
    half = (hkl[:, 0] > 0) | ((hkl[:, 0] == 0) & (hkl[:, 1] > 0)) | ((hkl[:, 0] == 0) & (hkl[:, 1] == 0) & (hkl[:, 2] > 0))
    hkl = hkl[half]
    q = hkl @ G  # |q| = 1/d = 2*sin(theta)/lambda
    invd = np.linalg.norm(q, axis=1)
    s = 0.5 * invd
    mask = (s >= max(s_min - 0.01, 1e-4)) & (s <= s_max + 0.01)
    hkl = hkl[mask]
    s = s[mask]
    if len(hkl) == 0:
        return np.zeros(npts)
    sin_th = np.clip(s * wavelength, 0.0, 0.999999)
    th = np.arcsin(sin_th)
    th2 = np.degrees(2.0 * th)
    # Form factors per unique element
    s2 = s * s
    uniq = sorted(set(species))
    ff = {}
    for el in uniq:
        p = CROMER_MANN.get(el, CROMER_MANN['C'])
        val = (p[0]*np.exp(-p[1]*s2) + p[2]*np.exp(-p[3]*s2) +
               p[4]*np.exp(-p[5]*s2) + p[6]*np.exp(-p[7]*s2) + p[8])
        ff[el] = val
    # Structure factors F(hkl) = sum_j f_j exp(2 pi i hkl . frac_j)
    # Group by element for fast BLAS matmul!
    F_re = np.zeros(len(hkl))
    F_im = np.zeros(len(hkl))
    for el in uniq:
        idx = [i for i, sp in enumerate(species) if sp == el]
        f_sub = fracs[idx]  # (m, 3)
        ang = (2.0 * np.pi) * (hkl @ f_sub.T)  # (nhkl, m)
        F_re += ff[el] * np.sum(np.cos(ang), axis=1)
        F_im += ff[el] * np.sum(np.sin(ang), axis=1)
    F2 = F_re * F_re + F_im * F_im
    # Friedel multiplicity 2 cancels after normalization; LP factor:
    cos_th = np.cos(th)
    cos_2th = np.cos(2.0 * th)
    LP = (1.0 + cos_2th * cos_2th) / np.maximum(2.0 * sin_th * sin_th * cos_th, 1e-8)
    intens = F2 * LP
    # Bin onto 2theta grid with Gaussian broadening (fast local stencil)
    grid = np.linspace(th2_min, th2_max, npts)
    dx = grid[1] - grid[0]
    prof = np.zeros(npts)
    hw = int(math.ceil(5.0 * sigma / dx))
    inv_2s2 = 1.0 / (2.0 * sigma * sigma)
    in_rng = (th2 >= th2_min - 5.0 * sigma) & (th2 <= th2_max + 5.0 * sigma) & (intens > 1e-10 * intens.max())
    for t0, I0 in zip(th2[in_rng], intens[in_rng]):
        c = int(round((t0 - th2_min) / dx))
        lo = max(0, c - hw)
        hi = min(npts, c + hw + 1)
        if lo < hi:
            d = grid[lo:hi] - t0
            prof[lo:hi] += I0 * np.exp(-d * d * inv_2s2)
    mmax = prof.max()
    if mmax > 0:
        prof /= mmax
    return prof

def de_gelder_similarity(p1, p2, th2_min=5.0, th2_max=45.0, tri_width=1.0):
    """de Gelder (2001) triangle-weighted cross-correlation similarity S_12 in [0, 1]."""
    n = len(p1)
    dx = (th2_max - th2_min) / (n - 1)
    m = int(round(tri_width / dx))
    lags = np.arange(-m, m + 1) * dx
    w = np.maximum(0.0, 1.0 - np.abs(lags) / tri_width)
    # Use FFT convolution for O(N log N)
    nfft = 1 << (n + len(w) - 1).bit_length()
    fw = np.fft.rfft(w, nfft)
    fp1 = np.fft.rfft(p1, nfft)
    fp2 = np.fft.rfft(p2, nfft)
    def wdot(a, fb):
        conv = np.fft.irfft(fb * fw, nfft)[m:m + n]
        return float(np.dot(a, conv))
    c12 = wdot(p1, fp2)
    c11 = wdot(p1, fp1)
    c22 = wdot(p2, fp2)
    denom = math.sqrt(max(c11 * c22, 1e-30))
    return float(np.clip(c12 / denom, 0.0, 1.0))

def pxs_similarity(A, B, sigma=0.08, include_h=False, tri_width=1.0):
    pA = compute_pxrd(A['cell'], A['species'], A['fracs'], sigma=sigma, include_h=include_h)
    pB = compute_pxrd(B['cell'], B['species'], B['fracs'], sigma=sigma, include_h=include_h)
    return de_gelder_similarity(pA, pB, tri_width=tri_width)

def _polar_strain(H_ref, H_cand):
    """Rotation-invariant strain tensor U - I mapping H_cand -> H_ref (row vectors: H_ref = H_cand @ F)."""
    F = np.linalg.inv(H_cand) @ H_ref
    U, S, Vt = np.linalg.svd(F)
    # Polar factor P = V @ diag(S) @ V^T (right stretch tensor)
    eps = Vt.T @ np.diag(S - 1.0) @ Vt
    return float(np.linalg.norm(eps, 'fro')), float(abs(np.linalg.det(F) - 1.0))

def _enumerate_cell_transforms(HA, HB, max_len_ratio=1.35, max_ang_diff=25.0, max_cands=80, det_target=1):
    """
    Find integer matrices P with |det(P)| == det_target such that H_B' = P @ HB closely matches HA.
    Searches short lattice vectors of HB within max_len_ratio of HA's lengths.
    """
    la = np.linalg.norm(HA, axis=1)
    ang_a = cell_params(HA)[3:6]
    # Generate short lattice vectors of HB
    lb = np.linalg.norm(HB, axis=1)
    # Conservative integer bounds using reciprocal heights
    VB = abs(np.linalg.det(HB))
    heights = np.array([
        VB / np.linalg.norm(np.cross(HB[1], HB[2])),
        VB / np.linalg.norm(np.cross(HB[0], HB[2])),
        VB / np.linalg.norm(np.cross(HB[0], HB[1])),
    ])
    rmax = max_len_ratio * la.max() * (det_target ** 0.5)
    bnd = np.minimum(4, np.ceil(rmax / np.maximum(heights, 0.5)).astype(int))
    vs = []
    for ix in range(-bnd[0], bnd[0] + 1):
        for iy in range(-bnd[1], bnd[1] + 1):
            for iz in range(-bnd[2], bnd[2] + 1):
                if ix == 0 and iy == 0 and iz == 0:
                    continue
                if math.gcd(math.gcd(abs(ix), abs(iy)), abs(iz)) != 1 and det_target == 1:
                    continue
                vec = np.array([ix, iy, iz], dtype=float) @ HB
                lv = float(np.linalg.norm(vec))
                vs.append(((ix, iy, iz), vec, lv))
    # For each axis k=0,1,2 of HA, filter candidate vectors matching length
    cand_k = []
    for k in range(3):
        lo = la[k] / max_len_ratio
        hi = la[k] * max_len_ratio
        ck = [v for v in vs if lo <= v[2] <= hi]
        ck.sort(key=lambda x: abs(math.log(x[2] / la[k])))
        cand_k.append(ck[:35])
    # Filter pairs (0,1) matching angle gamma, then pick 2 matching alpha, beta and det
    cos_a = np.cos(np.radians(ang_a))
    results = []
    for p0, v0, l0 in cand_k[0]:
        for p1, v1, l1 in cand_k[1]:
            if p0 == p1 or p0 == (-p1[0], -p1[1], -p1[2]):
                continue
            cg = np.dot(v0, v1) / (l0 * l1)
            ag = math.degrees(math.acos(max(-1.0, min(1.0, cg))))
            if abs(ag - ang_a[2]) > max_ang_diff:
                continue
            for p2, v2, l2 in cand_k[2]:
                det = (p0[0]*(p1[1]*p2[2]-p1[2]*p2[1])
                       - p0[1]*(p1[0]*p2[2]-p1[2]*p2[0])
                       + p0[2]*(p1[0]*p2[1]-p1[1]*p2[0]))
                if abs(det) != det_target:
                    continue
                if det < 0:
                    p2_use, v2_use = (-p2[0], -p2[1], -p2[2]), -v2
                else:
                    p2_use, v2_use = p2, v2
                # Check angles alpha (1,2) and beta (0,2) — allow flipped sign of v2_use
                ca = np.dot(v1, v2_use) / (l1 * l2)
                cb = np.dot(v0, v2_use) / (l0 * l2)
                aa = math.degrees(math.acos(max(-1.0, min(1.0, ca))))
                ab = math.degrees(math.acos(max(-1.0, min(1.0, cb))))
                if abs(aa - ang_a[0]) > max_ang_diff or abs(ab - ang_a[1]) > max_ang_diff:
                    continue
                P = np.array([p0, p1, p2_use], dtype=int)
                H_cand = P @ HB
                sn, _ = _polar_strain(HA, H_cand)
                results.append((sn, P))
    # Deduplicate P and sort by strain norm
    seen = set()
    uniq = []
    for sn, P in sorted(results, key=lambda x: x[0]):
        key = tuple(P.ravel())
        if key not in seen:
            seen.add(key)
            uniq.append((sn, P))
            if len(uniq) >= max_cands:
                break
    return uniq

def vc_pwdf(A, B, sigma=0.08, include_h=False, tri_width=1.0, allow_supercell=False):
    """
    Variable-Cell Powder Difference (Mayo, Otero-de-la-Roza & Johnson 2021/2022).
    Returns dict with vc_pwdf in [0, 1], strain_norm, transform P, and pxs_raw.
    """
    HA, PA = niggli_cell(A['cell'])
    HB, PB = niggli_cell(B['cell'])
    An = _transform_struct(A, PA)
    Bn = _transform_struct(B, PB)
    pA = compute_pxrd(An['cell'], An['species'], An['fracs'], sigma=sigma, include_h=include_h)
    pB_raw = compute_pxrd(Bn['cell'], Bn['species'], Bn['fracs'], sigma=sigma, include_h=include_h)
    pxs_raw = de_gelder_similarity(pA, pB_raw, tri_width=tri_width)
    best_diff = 1.0 - pxs_raw
    best_strain, _ = _polar_strain(An['cell'], Bn['cell'])
    best_P = np.eye(3, dtype=int)
    best_det = 1
    # Check 1:1 Niggli cell transforms (also include reverse if B has fewer atoms? Z_A == Z_B for det=1)
    cands = []
    if A['Z'] == B['Z']:
        cands.extend((1, sn, P) for sn, P in _enumerate_cell_transforms(An['cell'], Bn['cell'], det_target=1))
    if allow_supercell:
        if A['Z'] == 2 * B['Z']:
            cands.extend((2, sn, P) for sn, P in _enumerate_cell_transforms(An['cell'], Bn['cell'], det_target=2))
        elif 2 * A['Z'] == B['Z']:
            # Swap roles: transform A to B
            return_sw = vc_pwdf(B, A, sigma=sigma, include_h=include_h, tri_width=tri_width, allow_supercell=True)
            return_sw['pxs_raw'] = pxs_raw
            return return_sw
    # Evaluate deformed powder patterns (keep fractional coords fixed in transformed cell, set cell = An['cell']!)
    for det, sn, P in cands:
        Bt = _transform_struct(Bn, P)
        # Anisotropic deformation: keep Bt['fracs'], replace lattice by An['cell']
        pB_def = compute_pxrd(An['cell'], Bt['species'], Bt['fracs'], sigma=sigma, include_h=include_h)
        diff = 1.0 - de_gelder_similarity(pA, pB_def, tri_width=tri_width)
        if diff < best_diff:
            best_diff = diff
            best_strain = sn
            best_P = P
            best_det = det
    # Also compute direct cell-transform match using global cell transform matrix P_glob
    return {
        'pxs_raw': float(pxs_raw),
        'vc_pwdf': float(best_diff),
        'strain_norm': float(best_strain),
        'P_niggli': best_P.tolist(),
        'det_P': int(best_det),
        'HA_niggli': An['cell'],
        'HB_niggli': Bn['cell'],
    }

def _kabsch(P, Q, allow_reflection=True):
    """Find optimal orthogonal R (det=+1, or +-1 if allow_reflection) and t minimizing |P @ R + t - Q|."""
    Pc = P.mean(axis=0)
    Qc = Q.mean(axis=0)
    P0 = P - Pc
    Q0 = Q - Qc
    C = P0.T @ Q0
    U, S, Vt = np.linalg.svd(C)
    R = U @ Vt
    if not allow_reflection and np.linalg.det(R) < 0:
        U[:, -1] *= -1
        R = U @ Vt
    t = Qc - Pc @ R
    err = P @ R + t - Q
    rmsd = float(np.sqrt(np.mean(np.sum(err * err, axis=1))))
    return R, t, rmsd

def _heavy_coords(mol, include_h=False):
    if include_h:
        return mol['cart'], mol['species']
    idx = [i for i, sp in enumerate(mol['species']) if sp != 'H']
    if not idx:
        return mol['cart'], mol['species']
    return mol['cart'][idx], [mol['species'][i] for i in idx]

def _mol_atom_automorphisms(coords, species, max_auto=24):
    """
    Find approximate graph/geometry atom permutations for aligning two identical molecules.
    Returns list of index arrays perm such that coords_B[perm] matches coords_A order.
    Uses RDKit-free distance-matrix + connectivity graph signature backtracking!
    """
    n = len(species)
    if n == 1:
        return [np.array([0])]
    # Build bond graph from coordinates
    dmat = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=-1)
    rad = np.array([COV_RAD.get(s, 0.8) for s in species])
    adj = (dmat > 0.2) & (dmat < 1.25 * (rad[:, None] + rad[None, :]))
    # Compute iterative color refinement (WL hash) for equivalence classes
    colors = [species[i] for i in range(n)]
    for _ in range(4):
        new_c = []
        for i in range(n):
            nbrs = sorted(colors[j] for j in range(n) if adj[i, j])
            new_c.append((colors[i], tuple(nbrs)))
        colors = [str(c) for c in new_c]
    # Canonical ordering not needed if we match molA to molB directly via _match_mol_perms
    return colors, adj, dmat

def _match_mol_perms(cA, sA, cB, sB, max_perms=16):
    """Return candidate permutations p such that sB[p[i]] == sA[i] preserving bond graph."""
    n = len(sA)
    if n != len(sB) or sorted(sA) != sorted(sB):
        return []
    if n == 1:
        return [np.array([0])]
    colA, adjA, dA = _mol_atom_automorphisms(cA, sA)
    colB, adjB, dB = _mol_atom_automorphisms(cB, sB)
    # Build degree+color signature (use sorted species + WL color)
    def sig(colors):
        uniq = sorted(set(colors))
        return colors
    if sorted(colA) != sorted(colB):
        # Fallback: match by element only + distance matrix
        colA = list(sA)
        colB = list(sB)
        if sorted(colA) != sorted(colB):
            return []
    by_col_B = {}
    for j, cb in enumerate(colB):
        by_col_B.setdefault(cb, []).append(j)
    # Choose ordering of A nodes starting from rarest color and expanding by adjacency
    orderA = []
    usedA = set()
    start = min(range(n), key=lambda i: (len(by_col_B.get(colA[i], [])), -int(adjA[i].sum())))
    orderA.append(start); usedA.add(start)
    while len(orderA) < n:
        cands = [i for i in range(n) if i not in usedA and any(adjA[i, u] for u in orderA)]
        if not cands:
            cands = [i for i in range(n) if i not in usedA]
        nxt = min(cands, key=lambda i: (len(by_col_B.get(colA[i], [])), -sum(1 for u in orderA if adjA[i, u])))
        orderA.append(nxt); usedA.add(nxt)
    # Backtracking search (capped at max_perms)
    perms = []
    mapping = [-1] * n
    usedB = [False] * n
    # Also check approximate bond graph consistency (fast pruning)
    def bt(pos):
        if len(perms) >= max_perms:
            return
        if pos == n:
            perms.append(np.array(mapping, dtype=int))
            return
        u = orderA[pos]
        prev = orderA[:pos]
        for v in by_col_B.get(colA[u], []):
            if usedB[v]:
                continue
            ok = True
            for w in prev:
                if adjA[u, w] != adjB[v, mapping[w]]:
                    ok = False; break
            if ok:
                mapping[u] = v
                usedB[v] = True
                bt(pos + 1)
                usedB[v] = False
                mapping[u] = -1
    bt(0)
    if not perms:
        # Geometric fallback for slightly stretched bonds (e.g. disordered / DFT vs expt):
        # match by sorted distances to all same-element atoms via Hungarian
        cost = np.full((n, n), 1e6)
        for i in range(n):
            da = np.sort(dA[i])
            for j in range(n):
                if sA[i] == sB[j]:
                    db = np.sort(dB[j])
                    cost[i, j] = np.linalg.norm(da - db)
        _, col_ind = linear_sum_assignment(cost)
        perms = [col_ind]
    return perms

def _build_cluster(struct, mol_idx, n_cluster, include_h=False, extra=20):
    """Build Cartesian cluster of closest n_cluster+extra periodic molecules around struct['mols'][mol_idx]."""
    H = struct['cell']
    mols = struct['mols']
    ref = mols[mol_idx]
    ref_c = ref['centroid_heavy']
    # Determine periodic repetitions covering at least ~25 A or enough molecules
    n_tot = max(n_cluster + extra, 30)
    V = abs(np.linalg.det(H))
    vol_per_mol = V / max(len(mols), 1)
    r_est = (3.0 * n_tot * vol_per_mol / (4.0 * np.pi)) ** (1.0 / 3.0) + 10.0
    heights = np.array([
        V / np.linalg.norm(np.cross(H[1], H[2])),
        V / np.linalg.norm(np.cross(H[0], H[2])),
        V / np.linalg.norm(np.cross(H[0], H[1])),
    ])
    nrep = np.maximum(1, np.ceil(r_est / np.maximum(heights, 1.0)).astype(int))
    nrep = np.minimum(nrep, 4)
    # Collect shifted centroids first (fast)
    items = []
    for ix in range(-nrep[0], nrep[0] + 1):
        for iy in range(-nrep[1], nrep[1] + 1):
            for iz in range(-nrep[2], nrep[2] + 1):
                sh = np.array([ix, iy, iz], dtype=float) @ H
                for k, m in enumerate(mols):
                    c = m['centroid_heavy'] + sh
                    d = float(np.linalg.norm(c - ref_c))
                    items.append((d, k, sh))
    items.sort(key=lambda x: x[0])
    items = items[:n_cluster + extra]
    cluster = []
    for d, k, sh in items:
        coords, sp = _heavy_coords(mols[k], include_h=include_h)
        cluster.append({
            'mol_idx': k,
            'coords': coords + sh[None, :],
            'species': sp,
            'centroid': (mols[k]['centroid_heavy'] + sh),
            'dist': d,
        })
    return cluster

def compack_overlay(A, B, n_cluster=20, include_h=False, mol_dist_tol=1.5, atom_max_tol=2.0,
                    *, check_formula_sets=True):
    """
    COMPACK-style molecular cluster overlay (Motherwell & Chisholm 2005).
    Compares coordination shells of n_cluster molecules allowing proper rotations AND reflections
    (to match enantiomorphs/inverted settings), optimizing Kabsch alignment over matched cluster atoms.
    Returns n_match (out of n_cluster), rmsd_N (Angstrom), rmsd_conf (1-mol RMSD), inverted flag.
    Leave check_formula_sets enabled for classification. The optional source
    audit also evaluates one legacy overlay without that early rejection.
    """
    if len(A['mols']) == 0 or len(B['mols']) == 0:
        return {'n_match': 0, 'rmsd_20': 99.0, 'rmsd_conf': 99.0, 'inverted': False}
    # Check full multicomponent composition compatibility (largest molecule as central reference!)
    fa_cnt = Counter(m['formula'] for m in A['mols'])
    fb_cnt = Counter(m['formula'] for m in B['mols'])
    if check_formula_sets and fa_cnt != fb_cnt:
        # Check if one is a supercell multiple (Z_A == k * Z_B)
        # Allow if the SET of distinct molecular formulas matches (for Z=4 vs Z=2 etc.)
        if set(fa_cnt.keys()) != set(fb_cnt.keys()):
            return {'n_match': 0, 'rmsd_20': 99.0, 'rmsd_conf': 99.0, 'inverted': False}
    # Pick heaviest molecular formula as central reference (never H2O in a hydrate!)
    def _mol_mass(f):
        return sum(cnt * (1 if el == 'H' else 12) for el, cnt in f)
    main_formula = max(fa_cnt.keys(), key=_mol_mass)
    # Deduplicate central molecules (of main_formula!) in A and B by neighbor-centroid distance fingerprint
    def unique_sites(struct):
        cl_fps = []
        uniq = []
        for i, m in enumerate(struct['mols']):
            if m['formula'] != main_formula:
                continue
            cl = _build_cluster(struct, i, min(n_cluster, 12), include_h=include_h, extra=4)
            fp = np.array([mm['dist'] for mm in cl[1:13]])
            if not any(len(fp) == len(ofp) and np.max(np.abs(fp - ofp)) < 0.05 for ofp in cl_fps):
                cl_fps.append(fp)
                uniq.append(i)
        return uniq[:4] # cap at 4 unique Z' sites for speed
    uA = unique_sites(A)
    uB = unique_sites(B)
    # Build clusters for uA[0] (and additional uA if Z'>1, checking best over uA[0] vs all uB, then avg)
    cA0_list = [_build_cluster(A, ia, n_cluster, include_h=include_h, extra=20) for ia in uA]
    cB0_list = [_build_cluster(B, ib, n_cluster, include_h=include_h, extra=20) for ib in uB]
    # First compute best 1-molecule conformational RMSD across unique molecules
    best_conf = 99.0
    perm_cache = {}
    def get_perms(m1, m2):
        key = (id(m1), id(m2))
        if key not in perm_cache:
            perm_cache[key] = _match_mol_perms(m1['coords'], m1['species'], m2['coords'], m2['species'], max_perms=16)
        return perm_cache[key]
    best = {'n_match': 0, 'rmsd_20': 99.0, 'rmsd_conf': 99.0, 'inverted': False, 'R': np.eye(3), 't': np.zeros(3)}
    # Check each unique central molecule pair (ia, ib)
    for clA in cA0_list:
        mA0 = clA[0]
        subA = clA[:n_cluster]
        centA = np.array([m['centroid'] for m in subA])
        for clB in cB0_list:
            mB0 = clB[0]
            perms = get_perms(mA0, mB0)
            if not perms:
                continue
            centB = np.array([m['centroid'] for m in clB])
            for perm in perms:
                # Test BOTH proper and improper rotation alignment on central molecule
                # (for planar molecules, SVD might pick one sign; explicitly test reflection if det < 0 or planar!)
                cA_pts = mA0['coords']
                cB_pts = mB0['coords'][perm]
                R0, t0, rmsd1 = _kabsch(cA_pts, cB_pts, allow_reflection=True)
                if rmsd1 < best_conf:
                    best_conf = rmsd1
                # Evaluate both R0 and R0 with smallest-singular-value direction flipped (handles near-planar/symmetric flips!)
                R_trials = [R0]
                if np.linalg.det(R0) < 0:
                    # Also try proper rotation
                    Rp, tp, r1p = _kabsch(cA_pts, cB_pts, allow_reflection=False)
                    R_trials.append(Rp)
                # Also check 3D reflection across molecular plane if molecule is nearly planar
                _, s_vals, Vt_A = np.linalg.svd(cA_pts - cA_pts.mean(axis=0))
                if len(s_vals) == 3 and s_vals[2] < 0.35 * max(s_vals[0], 1e-6):
                    # Reflect along normal Vt_A[2]
                    nvec = Vt_A[2]
                    Refl = np.eye(3) - 2.0 * np.outer(nvec, nvec)
                    R_trials.append(Refl @ R0)
                for R_init in R_trials:
                    t_init = cB_pts.mean(axis=0) - cA_pts.mean(axis=0) @ R_init
                    R, t = R_init, t_init
                    # 2 iterations of centroid match + Kabsch refinement
                    matched_pairs = []
                    for it in range(2):
                        cA_trans = centA @ R + t
                        dmat = np.linalg.norm(cA_trans[:, None, :] - centB[None, :, :], axis=-1)
                        # Hungarian matching on neighbor centroids
                        ri, ci = linear_sum_assignment(dmat)
                        # Keep matched pairs with centroid distance < mol_dist_tol
                        # (also require central molecule pair (0, 0))
                        keep = [(i, j) for i, j in zip(ri, ci) if dmat[i, j] < mol_dist_tol]
                        if not keep:
                            matched_pairs = []
                            break
                        if it == 0 and len(keep) >= 2:
                            PA = centA[[i for i, j in keep]]
                            PB = centB[[j for i, j in keep]]
                            R, t, _ = _kabsch(PA, PB, allow_reflection=True)
                        else:
                            matched_pairs = keep
                    if not matched_pairs:
                        continue
                    # Now compute EXACT atom-level RMSD across matched molecules (best perm for each neighbor!)
                    PA_all, PB_all = [], []
                    n_ok = 0
                    for i, j in matched_pairs:
                        ma, mb = subA[i], clB[j]
                        ma_t = ma['coords'] @ R + t
                        mb_c = mb['coords']
                        # Check centroid already < mol_dist_tol; find best permutation minimizing atom RMSD
                        best_p_err = 99.0
                        best_mb = None
                        for pm in get_perms(ma, mb):
                            diff = ma_t - mb_c[pm]
                            r_m = float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))
                            if r_m < best_p_err:
                                best_p_err = r_m
                                best_mb = mb_c[pm]
                        if best_mb is not None and best_p_err < atom_max_tol:
                            PA_all.append(ma['coords'])
                            PB_all.append(best_mb)
                            n_ok += 1
                    if n_ok == 0:
                        continue
                    PA_cat = np.vstack(PA_all)
                    PB_cat = np.vstack(PB_all)
                    Rf, tf, rmsd_f = _kabsch(PA_cat, PB_cat, allow_reflection=True)
                    if (n_ok > best['n_match']) or (n_ok == best['n_match'] and rmsd_f < best['rmsd_20']):
                        best = {
                            'n_match': int(n_ok),
                            'rmsd_20': float(rmsd_f),
                            'rmsd_conf': float(best_conf),
                            'inverted': bool(np.linalg.det(Rf) < 0),
                            'R': Rf,
                            't': tf,
                        }
                    if best['n_match'] == n_cluster and best['rmsd_20'] < 0.05:
                        break
            if best['n_match'] == n_cluster and best['rmsd_20'] < 0.05:
                break
        if best['n_match'] == n_cluster and best['rmsd_20'] < 0.05:
            break
    best['rmsd_conf'] = float(best_conf)
    # Remove non-JSON-serializable arrays in summary wrapper
    return {
        'n_match': best['n_match'],
        'rmsd_20': best['rmsd_20'],
        'rmsd_conf': best['rmsd_conf'],
        'inverted': best['inverted'],
    }

def compute_all_geom(A, B, sigma=0.08, include_h=False):
    rc = reduced_cell_metrics(A, B)
    vp = vc_pwdf(A, B, sigma=sigma, include_h=include_h, allow_supercell=False)
    vps = vc_pwdf(A, B, sigma=sigma, include_h=include_h, allow_supercell=True)
    cp = compack_overlay(A, B, n_cluster=20, include_h=include_h)
    return {
        'rmsd_rCL': rc['rmsd_rCL'],
        'rmsd_rCA': rc['rmsd_rCA'],
        'dV_rel': rc['dV_rel'],
        'Vmol_A': rc['Vmol_A'],
        'Vmol_B': rc['Vmol_B'],
        'pxs_raw': vp['pxs_raw'],
        'vc_pwdf': vp['vc_pwdf'],
        'strain_norm': vp['strain_norm'],
        'vc_pwdf_super': vps['vc_pwdf'],
        'strain_super': vps['strain_norm'],
        'det_P_super': vps['det_P'],
        'n_match': cp['n_match'],
        'rmsd_20': cp['rmsd_20'],
        'rmsd_conf': cp['rmsd_conf'],
        'inverted': cp['inverted'],
    }

if __name__ == '__main__':
    # Quick self-test & smoke check on key pairs!
    import time
    t0 = time.time()
    # 1. Self-consistency test + axis-swap invariance on PYRAZI/PYRAZI01 & BNZQUI/BNZQUI03
    pairs = [
        ('PYRAZI_vs_PYRAZI01', 'work/PC-010855/refdata/25_pv18/PYRAZI/PYRAZI.scf.in', 'work/PC-010855/refdata/25_pv18/PYRAZI01/PYRAZI01.scf.in'),
        ('BNZQUI_vs_BNZQUI03', 'work/PC-010855/refdata/25_pv18/BNZQUI/BNZQUI.scf.in', 'work/PC-010855/refdata/25_pv18/BNZQUI03/BNZQUI03.scf.in'),
        ('OXALAC_a_vs_b', 'work/PC-010855/refdata/25_pv18/OXALAC03/OXALAC03.scf.in', 'work/PC-010855/refdata/25_pv18/OXALAC04/OXALAC04.scf.in'),
        ('ETDIAM16_vs_18', 'work/PC-010855/refdata/25_pv18/ETDIAM16/ETDIAM16.scf.in', 'work/PC-010855/refdata/25_pv18/ETDIAM18/ETDIAM18.scf.in'),
        ('SUCACB02_vs_07', 'work/PC-010855/refdata/25_pv18/SUCACB02/SUCACB02.scf.in', 'work/PC-010855/refdata/25_pv18/SUCACB07/SUCACB07.scf.in'),
        ('Aspirin_I_20K_220K', 'work/PC-010855/cod/7050900.cif', 'work/PC-010855/cod/7050901.cif'),
        ('Aspirin_I_vs_II', 'work/PC-010855/cod/7050897.cif', 'work/PC-010855/cod/1515581.cif'),
        ('Urea_60K_293K', 'work/PC-010855/cod/1008787.cif', 'work/PC-010855/cod/1008785.cif'),
        ('Glycine_a_288_323', 'work/PC-010855/cod/2105696.cif', 'work/PC-010855/cod/2105700.cif'),
        ('Glycine_a_vs_b', 'work/PC-010855/cod/2105696.cif', 'work/PC-010855/cod/2201044.cif'),
        ('Glycine_a_vs_g', 'work/PC-010855/cod/2105696.cif', 'work/PC-010855/cod/1556579.cif'),
        ('I_expt1_vs_expt2', 'work/PC-010855/refdata/25_polymorph/expt/i/i-expt-1.cif', 'work/PC-010855/refdata/25_polymorph/expt/i/i-expt-2.cif'),
        ('I_expt1_vs_gav1', 'work/PC-010855/refdata/25_polymorph/expt/i/i-expt-1.cif', 'work/PC-010855/refdata/25_polymorph/expt/i/i-gavezzotti-1.cif'),
        ('I_expt1_vs_ver1', 'work/PC-010855/refdata/25_polymorph/expt/i/i-expt-1.cif', 'work/PC-010855/refdata/25_polymorph/expt/i/i-verwer-1.cif'),
    ]
    for name, pa, pb in pairs:
        if not (os.path.exists(pa) and os.path.exists(pb)):
            print(f'{name}: missing file')
            continue
        A, B = parse_structure(pa), parse_structure(pb)
        g = compute_all_geom(A, B)
        print(f"{name:20s} Z={A['Z']},{B['Z']} dV={g['dV_rel']:.3f} PXS={g['pxs_raw']:.3f} VC={g['vc_pwdf']:.3f} VCs={g['vc_pwdf_super']:.3f}(det{g['det_P_super']}) eps={g['strain_norm']:.3f} nm={g['n_match']:2d} rmsd={g['rmsd_20']:.3f} conf={g['rmsd_conf']:.3f}")
    print(f'Elapsed: {time.time()-t0:.1f}s')
