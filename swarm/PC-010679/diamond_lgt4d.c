#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>

// 4D classical Z2 LGT on (diamond lattice in 3D) x (1D Euclidean time)
// Diamond lattice = bipartite graph of FCC A-sites (r) and B-sites (g):
//   Unit cell = simple cubic cell of side L^3 containing 4 A-sites (FCC) and 4 B-sites (FCC + (1/4,1/4,1/4))!
//   Even simpler: take BCC lattice (x,y,z) with x+y+z even (2 sublattices? No, 4-colorable BCC!):
//   Our exact GCC [0,2]->[1,3] bulk ideal!
//     Vertices of G_{02}:
//       color 0: (4x,4y,4z) with x+y+z even
//       color 2: (4x+2,4y+2,4z+2) with x+y+z even
//     Use integer grid (ix,iy,iz) in [0, 2L)^3 with periodic BC (where ix=2*x, i.e., actual coord = 2*ix)!
//     Color 0: ix,iy,iz all even, ((ix+iy+iz)/2) even
//     Color 2: ix,iy,iz all odd,  ((ix+iy+iz-3)/2) even
//     Each color-0 site connects to 4 color-2 sites along:
//       (+1,+1,+1), (+1,-1,-1), (-1,+1,-1), (-1,-1,+1)!
//     Check color of (ix+1,iy+1,iz+1): sum = s+3, (s+3-3)/2 = s/2 even -> color 2!
//     Check (ix+1,iy-1,iz-1): sum = s-1, (s-1-3)/2 = s/2 - 2 even -> color 2!
//     Hexagonal plaquettes = the 6-vertex cycles of the diamond lattice!
//     Each color-1/3 site (also 1 per unit cell!) is centered on a unique hexagonal plaquette:
//       color 1: (even,even,even) with (sum/2) odd; color 3: (odd,odd,odd) with ((sum-3)/2) odd!
//     WAIT: verify! Around color-1 site c=(ix,iy,iz), its 6 neighbors of color 0 and 2 form a hexagon:
//       Take c=(0,0,2) (color 1, sum/2=1 odd):
//       color-0 neighbors (dist^2 = 4 in scaled coords): (±2,0,2), (0,±2,2), (0,0,0), (0,0,4) -> 6!
//       No, color-1 site touches 4 color-3 sites along (+1,+1,+1) etc., and 8 color-0/2 sites?
//       In GCC, a hexagonal (0,2)-face sits between a color-1 cell and a color-3 cell!
//       So each hexagon is uniquely indexed by a pair (c1, c3) connected by a diamond bond of G_{13}!
//       Count: for L=2, there are 2^3=8 even sites (4 col0, 4 col2? No: (2L)^3 = 64 -> 8 col0, 8 col2, 8 col1, 8 col3)!
//       Wait: #edges of G_{02} = 4 * #col0 = 32; #edges of G_{13} = 4 * #col1 = 32! EXACT SELF-DUAL!
//       Let's find the 6 edges of G_{02} around bond (c1, c3) = (c1, c1 + d) with d in {(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)}!
//       For d = (+1,+1,+1): the 6 edges of G_{02} are the alternating cycle of (c0, c2) at distance^2 = 2 from midpoint (c1+c3)/2!
//         c1 = (0,0,0) [even, sum/2=0? Wait take c1=(2,0,0), c3=(3,1,1)], mid = (2.5, 0.5, 0.5):
//         Relative to c1=(0,0,0), d=(1,1,1), the 6 offsets of (c0,c2) around the bond (0,0,0)-(1,1,1) are:
//         c0 offsets: (2,0,0)? Check dist to (0,0,0) = 4, dist to (1,1,1) = 3!
//         c2 offsets: (1,-1,1), (-1,1,1), (1,1,-1)? Check!
//         From (0,0,0): the 6 (c0,c2) around bond (0,0,0)-(1,1,1) in cyclic order:
//           v0 = (2, 0, 0) [col0? sum/2=1 odd -> NO! Need col0: (0,2,-2)?]
//         Check exact GCC coords: col0 has (x,y,z) even, (x+y+z)/2 even; col1 has (x,y,z) even, (x+y+z)/2 odd!
//         So relative to c1, c0 has offset with sum/2 odd, i.e., permutations of (±2,0,0)!
//         And c2 has offset from c1 with (sum - 3)/2 even -> relative to c1 (sum/2 odd):
//         (ix+dx + iy+dy + iz+dz - 3)/2 = (sum/2) + (dx+dy+dz-3)/2 even <=> (dx+dy+dz-3)/2 odd <=> dx+dy+dz ≡ 1 mod 4!
//         Around d=(1,1,1) (sum=3): neighbors in {±1}^3 with sum ≡ 1 mod 4 are (1,1,-1), (1,-1,1), (-1,1,1) [sum=1]!
//         And c0 offsets (±2,0,0) closest to (1,1,1) are (2,0,0), (0,2,0), (0,0,2)!
//         Check cyclic order:
//           (2,0,0) --(diff=(-1,1,-1)!)--> (1,1,-1) --(diff=(-1,-1,1)!)--> (0,0,2)? Wait: (1,1,-1) to (0,2,0) diff=(-1,1,1)!
//           Let's verify diffs are in {(+1,+1,+1),(+1,-1,-1),(-1,+1,-1),(-1,-1,+1)} (ALLOWED c0->c2 steps!):
//           (2,0,0) -> (1,1,-1): diff = (-1,+1,-1) OK!
//           (1,1,-1) -> (0,2,0): diff = (-1,+1,+1) -> negated (from c2->c0): (+1,-1,-1) OK!
//           (0,2,0) -> (-1,1,1): diff = (-1,-1,+1) OK!
//           (-1,1,1) -> (0,0,2): diff = (+1,-1,+1) -> Wait: (0,0,2)->(-1,1,1) = (-1,+1,-1) OK!
//           (0,0,2) -> (1,-1,1): diff = (+1,-1,-1) OK!
//           (1,-1,1) -> (2,0,0): diff = (+1,+1,-1) -> (2,0,0)->(1,-1,1) = (-1,-1,+1) OK!
//         WHOA! Wait: (1,-1,1) is in {±1}^3 with sum=1; (-1,1,1) sum=1; (1,1,-1) sum=1!
//         ALL 6 DIFFS MATCH! Exact 6-cycle of the diamond hexagon!!
#include <string.h>

static uint64_t rng_state = 98765432101234567ULL;
static inline uint64_t xs64(void) {
    uint64_t x = rng_state; x ^= x << 13; x ^= x >> 7; x ^= x << 17; return rng_state = x;
}
static inline double ru(void) { return (xs64() >> 11) * (1.0 / 9007199254740992.0); }

int main(int argc, char **argv) {
    // Parameter M: side length 2*M in integer coords (so M^3 unit cells, 4*M^3 sites of EACH color!)
    // Actually take N = 2*M, periodic mod N: #col0 = N^3 / 16 (so for M=2, N=4 -> 4 col0; M=3, N=6 -> wait need N%4==0!).
    // Take N = 4*K (K=1: 4 col0; K=2: 32 col0, 128 edges, 128 hex plaq; K=3: 108 col0, 432 edges, 432 hex plaq)!
    if (argc < 6) {
        fprintf(stderr, "Usage: %s K Lt bs bt nsweeps hot [seed]\n", argv[0]);
        return 1;
    }
    int K = atoi(argv[1]), Lt = atoi(argv[2]);
    double bs = atof(argv[3]), bt = atof(argv[4]);
    int nsweeps = atoi(argv[5]), hot = atoi(argv[6]);
    if (argc >= 8) rng_state = strtoull(argv[7], NULL, 10) + 12345ULL;

    int N = 4 * K;
    // Wait, standard C (no nested funcs): use macro!
    #define W(a) ((((a) % N) + N) % N)

    // Index all col0, col1, col2, col3 sites
    int *id_site = (int *)malloc((size_t)N*N*N * sizeof(int));
    for (int i = 0; i < N*N*N; i++) id_site[i] = -1;
    int nc[4] = {0,0,0,0};
    int *sx[4], *sy[4], *sz[4];
    int cap = N*N*N/16 + 4;
    for (int c = 0; c < 4; c++) {
        sx[c] = (int *)malloc(cap*sizeof(int));
        sy[c] = (int *)malloc(cap*sizeof(int));
        sz[c] = (int *)malloc(cap*sizeof(int));
    }
    for (int x = 0; x < N; x++)
        for (int y = 0; y < N; y++)
            for (int z = 0; z < N; z++) {
                int p = (x&1) + (y&1) + (z&1);
                if (p == 0) {
                    int col = (((x+y+z)/2) & 1) ? 1 : 0;
                    int idx = nc[col]++;
                    sx[col][idx]=x; sy[col][idx]=y; sz[col][idx]=z;
                    id_site[(x*N+y)*N+z] = idx;
                } else if (p == 3) {
                    int col = (((x+y+z-3)/2) & 1) ? 3 : 2;
                    int idx = nc[col]++;
                    sx[col][idx]=x; sy[col][idx]=y; sz[col][idx]=z;
                    id_site[(x*N+y)*N+z] = idx;
                }
            }
    int nv0 = nc[0], nv2 = nc[2], nv1 = nc[1];
    int n_v = nv0 + nv2; // spatial vertices (col0: 0..nv0-1, col2: nv0..nv0+nv2-1)
    int n_e = 4 * nv0;   // spatial edges (col0 i, dir d=0..3)
    int n_p = 4 * nv1;   // spatial hex plaquettes (col1 i, dir d=0..3)
    int D[4][3] = {{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};

    // Edge endpoints: e = 4*i + d connects v0=i to v2=nv0 + id(col0[i] + D[d])
    int *eu = (int *)malloc(n_e*sizeof(int));
    int *ev = (int *)malloc(n_e*sizeof(int));
    for (int i = 0; i < nv0; i++)
        for (int d = 0; d < 4; d++) {
            int x = W(sx[0][i]+D[d][0]), y = W(sy[0][i]+D[d][1]), z = W(sz[0][i]+D[d][2]);
            int e = 4*i + d;
            eu[e] = i;
            ev[e] = nv0 + id_site[(x*N+y)*N+z];
        }
    // Helper: find edge index given col0 (x0,y0,z0) and col2 (x2,y2,z2)
    // Plaquette edges (6 edges per plaquette):
    int *pe = (int *)malloc(6 * n_p * sizeof(int));
    // Precompute incident plaquettes per spatial edge (should be EXACTLY 6!)
    int *ep_cnt = (int *)calloc(n_e, sizeof(int));
    int *ep = (int *)malloc(6 * n_e * sizeof(int));
    int *ep_pos = (int *)malloc(6 * n_e * sizeof(int));
    for (int i = 0; i < nv1; i++) {
        for (int d = 0; d < 4; d++) {
            int a = D[d][0], b = D[d][1], c = D[d][2];
            // Apply signs (a,b,c) to canonical d=(1,1,1) cycle!
            int cyc[6][3] = {{2,0,0},{1,1,-1},{0,2,0},{-1,1,1},{0,0,2},{1,-1,1}};
            int p = 4*i + d;
            for (int k = 0; k < 6; k++) {
                // edge between cyc[k] (col0) and cyc[(k+1)%6] (col2) [or swapped by parity of k]
                int k0 = (k%2==0) ? k : (k+1)%6;
                int k2 = (k%2==0) ? (k+1)%6 : k;
                int x0 = W(sx[1][i] + a*cyc[k0][0]), y0 = W(sy[1][i] + b*cyc[k0][1]), z0 = W(sz[1][i] + c*cyc[k0][2]);
                int x2 = W(sx[1][i] + a*cyc[k2][0]), y2 = W(sy[1][i] + b*cyc[k2][1]), z2 = W(sz[1][i] + c*cyc[k2][2]);
                int id0 = id_site[(x0*N+y0)*N+z0];
                // find dir d2 from (x0,y0,z0) to (x2,y2,z2)
                int found = -1;
                for (int d2 = 0; d2 < 4; d2++) {
                    if (W(x0+D[d2][0])==x2 && W(y0+D[d2][1])==y2 && W(z0+D[d2][2])==z2) {
                        found = 4*id0 + d2; break;
                    }
                }
                if (found < 0) { fprintf(stderr, "BAD HEX!\n"); return 3; }
                pe[6*p + k] = found;
                int pos = ep_cnt[found]++;
                if (pos >= 6) { fprintf(stderr, "BAD EP CNT!\n"); return 4; }
                ep[6*found + pos] = p;
                ep_pos[6*found + pos] = k;
            }
        }
    }
    for (int e = 0; e < n_e; e++) if (ep_cnt[e] != 6) { fprintf(stderr, "ep_cnt[%d]=%d\n", e, ep_cnt[e]); return 5; }
    // Vertex incident spatial edges (EXACTLY 4!)
    int *ve_cnt = (int *)calloc(n_v, sizeof(int));
    int *ve = (int *)malloc(4 * n_v * sizeof(int));
    for (int e = 0; e < n_e; e++) {
        ve[4*eu[e] + ve_cnt[eu[e]]++] = e;
        ve[4*ev[e] + ve_cnt[ev[e]]++] = e;
    }
    for (int v = 0; v < n_v; v++) if (ve_cnt[v] != 4) { fprintf(stderr, "ve_cnt!=4\n"); return 6; }

    // 4D spins: spatial links Us[t*n_e + e], temporal links Ut[t*n_v + v]
    int8_t *Us = (int8_t *)malloc((size_t)Lt * n_e);
    int8_t *Ut = (int8_t *)malloc((size_t)Lt * n_v);
    for (int i = 0; i < Lt * n_e; i++) Us[i] = hot ? (ru()<0.5?1:-1) : 1;
    for (int i = 0; i < Lt * n_v; i++) Ut[i] = hot ? (ru()<0.5?1:-1) : 1;

    double acc_s[7][3];
    for (int i=0;i<7;i++) for (int j=0;j<3;j++) {
        double ds = 2.0 * (bs*(2*i-6) + bt*(2*j-2));
        acc_s[i][j] = ds <= 0 ? 1.0 : exp(-ds);
    }
    double acc_t[5];
    for (int i=0;i<5;i++) {
        double ds = 2.0 * bt * (2*i-4);
        acc_t[i] = ds <= 0 ? 1.0 : exp(-ds);
    }

    int n_therm = nsweeps / 3, n_meas = 0;
    double sum_ps = 0, sum_pt = 0, sum_ps2 = 0;
    double sum_PP_nn = 0, sum_PP_far = 0;
    int8_t *P = (int8_t *)malloc(n_v);

    for (int sw = 0; sw < nsweeps; sw++) {
        for (int t = 0; t < Lt; t++) {
            int tp = (t+1==Lt) ? 0 : t+1;
            int tm = (t==0) ? Lt-1 : t-1;
            // Update spatial links
            for (int e = 0; e < n_e; e++) {
                int8_t u = Us[t*n_e + e];
                int ss = 0;
                for (int j = 0; j < 6; j++) {
                    int p = ep[6*e + j];
                    int pr = 1;
                    for (int k = 0; k < 6; k++) {
                        int ek = pe[6*p + k];
                        if (ek != e) pr *= Us[t*n_e + ek];
                    }
                    ss += pr;
                }
                int a = eu[e], b = ev[e];
                int st = Us[tp*n_e + e] * Ut[t*n_v + a] * Ut[t*n_v + b]
                       + Us[tm*n_e + e] * Ut[tm*n_v + a] * Ut[tm*n_v + b];
                double prb = acc_s[(u*ss + 6)>>1][(u*st + 2)>>1];
                if (prb >= 1.0 || ru() < prb) Us[t*n_e + e] = -u;
            }
            // Update temporal links
            for (int v = 0; v < n_v; v++) {
                int8_t u = Ut[t*n_v + v];
                int st = 0;
                for (int j = 0; j < 4; j++) {
                    int e = ve[4*v + j];
                    int w = (eu[e] == v) ? ev[e] : eu[e];
                    st += Us[t*n_e + e] * Us[tp*n_e + e] * Ut[t*n_v + w];
                }
                double prb = acc_t[(u*st + 4)>>1];
                if (prb >= 1.0 || ru() < prb) Ut[t*n_v + v] = -u;
            }
        }
        if (sw >= n_therm && (sw % 2 == 0)) {
            double ps = 0, pt = 0;
            for (int t = 0; t < Lt; t++) {
                int tp = (t+1==Lt) ? 0 : t+1;
                for (int p = 0; p < n_p; p++) {
                    int pr = 1;
                    for (int k = 0; k < 6; k++) pr *= Us[t*n_e + pe[6*p+k]];
                    ps += pr;
                }
                for (int e = 0; e < n_e; e++) {
                    pt += Us[t*n_e+e]*Us[tp*n_e+e]*Ut[t*n_v+eu[e]]*Ut[t*n_v+ev[e]];
                }
            }
            ps /= (double)(Lt * n_p);
            pt /= (double)(Lt * n_e);
            sum_ps += ps; sum_pt += pt; sum_ps2 += ps*ps;
            for (int v = 0; v < n_v; v++) {
                int8_t p = 1;
                for (int t = 0; t < Lt; t++) p *= Ut[t*n_v + v];
                P[v] = p;
            }
            double cnn = 0, cfar = 0; int cnt_far = 0;
            for (int e = 0; e < n_e; e++) cnn += P[eu[e]] * P[ev[e]];
            // Distance in col0: (x,y,z) shift by (N/2, N/2, 0) (which is even, sum/2=N/2=2K even -> col0!)
            for (int i = 0; i < nv0; i++) {
                int x2 = W(sx[0][i] + N/2), y2 = W(sy[0][i] + N/2), z2 = sz[0][i];
                int j = id_site[(x2*N+y2)*N+z2];
                cfar += P[i] * P[j]; cnt_far++;
            }
            sum_PP_nn += cnn / n_e;
            sum_PP_far += cfar / cnt_far;
            n_meas++;
        }
    }
    double mps = sum_ps/n_meas, mpt = sum_pt/n_meas;
    double sps = sqrt(fmax(0.0, sum_ps2/n_meas - mps*mps));
    printf("DIAM K=%d (ne=%d,np=%d) Lt=%d bs=%.4f bt=%.4f hot=%d | <Ps>=%.4f(std=%.4f) <Pt>=%.4f | PP_nn=%.4f PP_far=%.4f\n",
           K, n_e, n_p, Lt, bs, bt, hot, mps, sps, mpt, sum_PP_nn/n_meas, sum_PP_far/n_meas);
    return 0;
}
