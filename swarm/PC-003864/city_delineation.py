#!/usr/bin/env python3
"""
Fast Arcaute-Cottineau (d_min, c_min, N_min) city delineation engine and
spatial coarsening utilities for PC-003864.
"""
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components


class UrbanSystem:
    """Elementary spatial units with population, area, emissions, adjacency, and commuting OD."""

    def __init__(self, name, data_dict):
        self.name = name
        self.codes = data_dict["codes"]
        self.names = data_dict["names"]
        self.group_coarse = data_dict["group_coarse"]
        self.pop = np.asarray(data_dict["pop"], dtype=np.float64)
        self.area_km2 = np.asarray(data_dict["area_km2"], dtype=np.float64)
        self.density = np.asarray(data_dict["density"], dtype=np.float64)
        self.lon = np.asarray(data_dict["lon"], dtype=np.float64)
        self.lat = np.asarray(data_dict["lat"], dtype=np.float64)
        self.U = len(self.pop)

        # Undirected adjacency CSR
        edges = np.asarray(data_dict["adj_edges"], dtype=np.int32)
        self.adj_edges = edges
        if len(edges) > 0:
            rows = np.concatenate([edges[:, 0], edges[:, 1]])
            cols = np.concatenate([edges[:, 1], edges[:, 0]])
            self.adj = sparse.csr_matrix(
                (np.ones(len(rows), dtype=np.int8), (rows, cols)),
                shape=(self.U, self.U),
            )
        else:
            self.adj = sparse.csr_matrix((self.U, self.U), dtype=np.int8)

        # Commuting OD arrays
        self.od_orig = np.asarray(data_dict["od_orig"], dtype=np.int32)
        self.od_dest = np.asarray(data_dict["od_dest"], dtype=np.int32)
        self.od_flow = np.asarray(data_dict["od_flow"], dtype=np.float64)
        self.tot_commuters = np.asarray(data_dict["tot_commuters"], dtype=np.float64)
        self.tot_workers_all = (
            np.asarray(data_dict["tot_workers_all"], dtype=np.float64)
            if "tot_workers_all" in data_dict
            else self.tot_commuters
        )

        # Emissions dictionary
        self.emissions = {}
        for k in data_dict:
            if k.startswith("odiac_") or k.startswith("graced_"):
                self.emissions[k] = np.asarray(data_dict[k], dtype=np.float64)

    @classmethod
    def from_npz(cls, name, path):
        with np.load(path, allow_pickle=True) as z:
            d = {k: z[k] for k in z.files}
        return cls(name, d)

    def coarsen(self, new_name=None):
        """Aggregate elementary units by `group_coarse` (e.g., UK MSOA->LTLA, FR commune->EPCI)
        to directly measure MAUP spatial granularity sensitivity!
        """
        groups, inv = np.unique(self.group_coarse, return_inverse=True)
        G = len(groups)
        pop = np.bincount(inv, weights=self.pop, minlength=G)
        area = np.bincount(inv, weights=self.area_km2, minlength=G)
        den = pop / np.maximum(area, 1e-6)
        lon = np.bincount(inv, weights=self.lon * np.maximum(self.pop, 1.0), minlength=G) / np.maximum(
            np.bincount(inv, weights=np.maximum(self.pop, 1.0), minlength=G), 1.0
        )
        lat = np.bincount(inv, weights=self.lat * np.maximum(self.pop, 1.0), minlength=G) / np.maximum(
            np.bincount(inv, weights=np.maximum(self.pop, 1.0), minlength=G), 1.0
        )
        # Coarse adjacency
        eu = inv[self.adj_edges[:, 0]]
        ev = inv[self.adj_edges[:, 1]]
        keep = eu != ev
        e_lo = np.minimum(eu[keep], ev[keep])
        e_hi = np.maximum(eu[keep], ev[keep])
        if len(e_lo) > 0:
            pairs = np.unique(np.column_stack([e_lo, e_hi]), axis=0).astype(np.int32)
        else:
            pairs = np.zeros((0, 2), dtype=np.int32)

        # Coarse commuting OD
        co = inv[self.od_orig]
        cd = inv[self.od_dest]
        od_mat = sparse.coo_matrix((self.od_flow, (co, cd)), shape=(G, G)).tocsr()
        od_mat.sum_duplicates()
        coo = od_mat.tocoo()
        tot_comm = np.bincount(inv, weights=self.tot_commuters, minlength=G)
        tot_all = np.bincount(inv, weights=self.tot_workers_all, minlength=G)

        d = {
            "codes": groups,
            "names": groups,
            "group_coarse": groups,
            "pop": pop,
            "area_km2": area,
            "density": den,
            "lon": lon,
            "lat": lat,
            "adj_edges": pairs,
            "od_orig": coo.row.astype(np.int32),
            "od_dest": coo.col.astype(np.int32),
            "od_flow": coo.data.astype(np.float64),
            "tot_commuters": tot_comm,
            "tot_workers_all": tot_all,
        }
        for k, v in self.emissions.items():
            d[k] = np.bincount(inv, weights=v, minlength=G)
        return UrbanSystem(new_name or f"{self.name}_coarse", d)

    def build_density_cores(self, d_min, use_all_workers_denom=False, contiguous_commuting=False):
        """Step 1 & precomputation for Step 2 at a fixed density threshold d_min.
        Returns a lightweight dict enabling O(U) evaluation of ANY commuting threshold c_min!
        """
        in_core = self.density >= d_min
        core_nodes = np.where(in_core)[0]
        if len(core_nodes) == 0:
            return None

        # Connected components on induced subgraph of core nodes
        sub_adj = self.adj[core_nodes][:, core_nodes]
        n_cores, labels = connected_components(sub_adj, directed=False)
        core_of = np.full(self.U, -1, dtype=np.int32)
        core_of[core_nodes] = labels

        # Compute commuting share from every non-core origin u to every core k
        # Only need OD edges whose destination is in a core and origin is NOT in a core
        dest_core = core_of[self.od_dest]
        mask_od = (dest_core >= 0) & (core_of[self.od_orig] < 0)
        orig_sub = self.od_orig[mask_od]
        dcore_sub = dest_core[mask_od]
        flow_sub = self.od_flow[mask_od]

        denom = self.tot_workers_all if use_all_workers_denom else self.tot_commuters

        best_core = np.full(self.U, -1, dtype=np.int32)
        best_frac = np.zeros(self.U, dtype=np.float64)

        if len(orig_sub) > 0:
            # Sparse (U x n_cores) matrix of commuting flows from non-core units into cores
            mat = sparse.coo_matrix((flow_sub, (orig_sub, dcore_sub)), shape=(self.U, n_cores)).tocsr()
            mat.sum_duplicates()
            indptr = mat.indptr
            indices = mat.indices
            data = mat.data
            for u in range(self.U):
                s, e = indptr[u], indptr[u + 1]
                if e > s and denom[u] > 0:
                    row_d = data[s:e]
                    j = int(np.argmax(row_d))
                    best_core[u] = indices[s + j]
                    best_frac[u] = row_d[j] / denom[u]

        return {
            "d_min": float(d_min),
            "n_cores": int(n_cores),
            "core_of": core_of,
            "best_core": best_core,
            "best_frac": best_frac,
            "contiguous_commuting": contiguous_commuting,
        }

    def delineate(self, core_state, c_min, y_key="odiac_annual"):
        """Step 2: attach peripheral units with commuting share >= c_min to their dominant core.
        If c_min >= 1.0, pure morphological cores only (no commuting attachment).
        If contiguous_commuting=True, retain only attached peripheral units in the same
        connected spatial component as their assigned core (OMB-style contiguity check!).
        Returns arrays of city-level (N, Y, A, N_core, Y_core, n_units, core_id) for all cores.
        """
        n_cores = core_state["n_cores"]
        core_of = core_state["core_of"]
        assign = core_of.copy()

        if c_min < 1.0:
            attach = (core_of < 0) & (core_state["best_core"] >= 0) & (core_state["best_frac"] >= c_min)
            assign[attach] = core_state["best_core"][attach]

            if core_state["contiguous_commuting"] and np.any(attach):
                # Keep only attached nodes reachable from their assigned core through nodes with same assign
                # Fast BFS starting from core nodes
                visited = core_of >= 0
                frontier = np.where(visited)[0]
                indptr, indices = self.adj.indptr, self.adj.indices
                while len(frontier) > 0:
                    nxt = []
                    for u in frontier:
                        cid = assign[u]
                        for v in indices[indptr[u]:indptr[u + 1]]:
                            if not visited[v] and assign[v] == cid:
                                visited[v] = True
                                nxt.append(v)
                    frontier = np.array(nxt, dtype=np.int32)
                # Drop non-contiguous detached peripheral units
                assign[~visited] = -1

        y_unit = self.emissions[y_key]
        valid = assign >= 0
        a_v = assign[valid]
        N_city = np.bincount(a_v, weights=self.pop[valid], minlength=n_cores)
        A_city = np.bincount(a_v, weights=self.area_km2[valid], minlength=n_cores)
        Y_city = np.bincount(a_v, weights=y_unit[valid], minlength=n_cores)
        n_units = np.bincount(a_v, minlength=n_cores)

        c_mask = core_of >= 0
        c_v = core_of[c_mask]
        N_core = np.bincount(c_v, weights=self.pop[c_mask], minlength=n_cores)
        A_core = np.bincount(c_v, weights=self.area_km2[c_mask], minlength=n_cores)
        Y_core = np.bincount(c_v, weights=y_unit[c_mask], minlength=n_cores)

        return {
            "N": N_city,
            "A": A_city,
            "Y": Y_city,
            "N_core": N_core,
            "A_core": A_core,
            "Y_core": Y_core,
            "n_units": n_units,
            "assign": assign,
        }

    def percolation_curve(self, d_grid):
        """Measure percolation transition (giant cluster fraction, total cluster count, mean cluster size)
        as a function of density threshold d_min.
        """
        rows = []
        tot_pop = self.pop.sum()
        for d in d_grid:
            mask = self.density >= d
            idx = np.where(mask)[0]
            if len(idx) == 0:
                rows.append((d, 0, 0.0, 0.0, 0.0))
                continue
            sub = self.adj[idx][:, idx]
            nc, lab = connected_components(sub, directed=False)
            cpop = np.bincount(lab, weights=self.pop[idx], minlength=nc)
            rows.append((
                float(d),
                int(nc),
                float(cpop.max() / tot_pop),
                float(cpop.sum() / tot_pop),
                float(np.sum(cpop >= 50_000)),
            ))
        return rows
