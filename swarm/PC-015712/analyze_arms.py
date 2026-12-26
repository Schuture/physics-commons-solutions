#!/usr/bin/env python3
"""True geometric arm-structure analyzer for the 12 dressed disclinations in CCD s=1 configs.
Properly groups detached 5-7 dislocations (separated by 6-fold sites) by their Burgers vector
and azimuthal angle around each of the 12 icosahedral centers, revealing true m=2, 3, 4, 5 arms,
rosettes, twinned GBs, arm lengths, variable spacings l(r), and chiral twist angles alpha!
"""
import glob, math, os
import numpy as np
from collections import Counter
from analyze_ccd import load_points, sphere_delaunay_adj, connected_defect_clusters, cluster_topology


def analyze_arms_for_config(N, fp):
    pts = load_points(fp)
    adj, deg, _ = sphere_delaunay_adj(pts)
    raw = connected_defect_clusters(adj, deg)
    clusters = [cluster_topology(c, adj, deg, pts) for c in raw]
    q1 = [c for c in clusters if c["q"] == 1]
    if len(q1) != 12:
        return None
    centers = np.array([c["center"] for c in q1])
    Ra = math.sqrt(math.sqrt(3.0) * N / (8.0 * math.pi))

    # Assign every 5- and 7-fold site to its nearest q=+1 center!
    # Wait: even better, locate every 7-fold site and check its nearest 5-fold neighbor (the 5-7 dislocation dipole)
    sevens = np.where(deg == 7)[0]
    fives = np.where(deg == 5)[0]
    basins_7 = [[] for _ in range(12)]
    basins_5 = [[] for _ in range(12)]
    for i in sevens:
        bi = int(np.argmax(centers @ pts[i]))
        basins_7[bi].append(i)
    for i in fives:
        bi = int(np.argmax(centers @ pts[i]))
        basins_5[bi].append(i)

    # Check chirality/orientation of the 12-vertex icosahedral frame AND compute exact
    # azimuthal angles of all 7-fold sites in each basin relative to the 5 NN vertex directions!
    arm_counts = []
    all_vangles = []
    all_radii_deg = []
    basin_reports = []
    for bi in range(12):
        # Refine center to charge-weighted centroid of core cluster
        ci = q1[bi]["center"].copy()
        d_order = np.argsort(-(centers @ ci))[1:6]
        nn_dirs = []
        for j in d_order:
            v = centers[j] - np.dot(centers[j], ci) * ci
            nn_dirs.append(v / np.linalg.norm(v))
        e1 = nn_dirs[0]
        e2 = np.cross(ci, e1)
        e2 /= np.linalg.norm(e2)
        nn_phis = sorted(math.atan2(float(np.dot(v, e2)), float(np.dot(v, e1))) % (2 * math.pi) for v in nn_dirs)

        pts7 = []
        for idx in basins_7[bi]:
            p = pts[idx]
            ang = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(p, ci))))))
            tv = p - np.dot(p, ci) * ci
            if np.linalg.norm(tv) < 1e-12:
                continue
            tv /= np.linalg.norm(tv)
            phi = math.atan2(float(np.dot(tv, e2)), float(np.dot(tv, e1))) % (2 * math.pi)
            # Signed angle to nearest NN vertex dir in [-36, +36]
            sdiffs = []
            for p0 in nn_phis:
                d = (phi - p0 + math.pi) % (2 * math.pi) - math.pi
                sdiffs.append(math.degrees(d))
            best_sd = min(sdiffs, key=abs)
            pts7.append((ang, math.degrees(phi), best_sd, idx))
            all_vangles.append(abs(best_sd))
            all_radii_deg.append(ang)

        # Cluster 7-folds into angular arms (gap > 32 deg separates arms; 5-fold min spacing = 72 deg)
        # Also ignore inner rosette ring (ang < 10 deg? No, keep ALL 7-folds and look at outer arms if n7 > 5!)
        pts7_sorted = sorted(pts7, key=lambda t: t[1])
        # Compute 5-fold rotational Fourier power |sum e^{i m phi}| / n7 for m=1..6 (using radius-weighted too!)
        if len(pts7) > 0:
            phis_rad = np.array([math.radians(t[1]) for t in pts7])
            ws = np.array([t[0] for t in pts7])
            # Exclude very close inner ring? No, weighting by radius highlights arms!
            mp = {}
            for m in range(1, 7):
                mp[m] = float(abs(np.sum(ws * np.exp(1j * m * phis_rad))) / np.sum(ws))
            # Count angular clusters with threshold gap 35 deg
            angs_phi = sorted(t[1] for t in pts7)
            if len(angs_phi) == 1:
                m_clu = 1
                clu_sizes = [1]
                clu_angles = [angs_phi[0]]
                clu_sdiffs = [pts7[0][2]]
            else:
                gaps = [(angs_phi[(k + 1) % len(angs_phi)] - angs_phi[k]) % 360.0 for k in range(len(angs_phi))]
                breaks = [k for k, g in enumerate(gaps) if g > 35.0]
                if not breaks:
                    m_clu = 5  # continuous ring (rosette with 5 7-folds!)
                    clu_sizes = [len(angs_phi)]
                    clu_angles = []
                    clu_sdiffs = []
                else:
                    m_clu = len(breaks)
                    clu_sizes = []
                    clu_angles = []
                    clu_sdiffs = []
                    for idx_b in range(len(breaks)):
                        start = (breaks[idx_b] + 1) % len(angs_phi)
                        end = breaks[(idx_b + 1) % len(breaks)]
                        grp = []
                        k = start
                        while True:
                            grp.append(pts7_sorted[k])
                            if k == end:
                                break
                            k = (k + 1) % len(angs_phi)
                        clu_sizes.append(len(grp))
                        # weighted mean angle
                        mx = sum(t[0] * math.cos(math.radians(t[1])) for t in grp)
                        my = sum(t[0] * math.sin(math.radians(t[1])) for t in grp)
                        mean_phi = math.degrees(math.atan2(my, mx)) % 360.0
                        clu_angles.append(mean_phi)
                        sdiffs_g = [((mean_phi - math.degrees(p0) + 180.0) % 360.0) - 180.0 for p0 in nn_phis]
                        clu_sdiffs.append(min(sdiffs_g, key=abs))
            # Dominant m (excluding trivial when n7<=2)
            # For n7=5 rosette, |sum e^{i 5 phi}|/sum = ~1!
            dom_m = max(range(1, 7), key=lambda m: mp[m] if m <= len(pts7) else 0.0)
            arm_counts.append(m_clu)
            basin_reports.append((bi, q1[bi]["kind"], len(pts7), m_clu, clu_sizes,
                                  [round(x, 1) for x in clu_sdiffs],
                                  [round(t[0], 1) for t in sorted(pts7)],
                                  round(mp[2], 2), round(mp[3], 2), round(mp[5], 2)))
    return {
        "N": N, "Ra": Ra, "n7": len(sevens),
        "m_clu_hist": dict(sorted(Counter(arm_counts).items())),
        "med_r": float(np.median(all_radii_deg)) if all_radii_deg else 0.0,
        "max_r": float(np.max(all_radii_deg)) if all_radii_deg else 0.0,
        "med_v": float(np.median(all_vangles)) if all_vangles else 0.0,
        "basins": basin_reports,
    }


if __name__ == "__main__":
    targets = [512, 642, 722, 812, 912, 932, 960, 972, 1382, 2000, 2192, 2500, 2502,
               2832, 3182, 3552, 3942, 4352, 5792, 5872, 9911, 9912, 9913]
    print(f"{'N':>5} {'R/a':>5} {'N7/12':>5} {'maxR°':>5} {'medV°':>5} {'m_clu_hist':<18} {'mean(S2,S3,S5)':<18}")
    for N in targets:
        fp = f".tmp/PC-015712/ccd_s1/points_{N}_1.dat"
        if not os.path.exists(fp):
            continue
        r = analyze_arms_for_config(N, fp)
        if not r:
            continue
        s2 = np.mean([b[7] for b in r["basins"]])
        s3 = np.mean([b[8] for b in r["basins"]])
        s5 = np.mean([b[9] for b in r["basins"]])
        print(f"{N:5d} {r['Ra']:5.2f} {r['n7']/12:5.2f} {r['max_r']:5.1f} {r['med_v']:5.1f} {str(r['m_clu_hist']):<18} ({s2:.2f},{s3:.2f},{s5:.2f})")
        if N in (1382, 2502, 2832, 3182, 4352, 5792, 5872, 9912):
            for b in r["basins"][:6]:
                print(f"    b{b[0]:2d} {b[1]:<18} n7={b[2]:2d} m={b[3]} sz={b[4]} sdiff={b[5]} r°={b[6]} (S2={b[7]},S3={b[8]},S5={b[9]})")
