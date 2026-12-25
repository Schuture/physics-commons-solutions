#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static int mod_pow(int a, int e, int p) {
    int r = 1;
    a %= p;
    while (e > 0) {
        if (e & 1) r = (r * a) % p;
        a = (a * a) % p;
        e >>= 1;
    }
    return r;
}

static int prim_root(int p) {
    for (int g = 2; g < p; g++) {
        int seen[100] = {0}, cnt = 0, x = 1;
        for (int i = 0; i < p - 1; i++) {
            if (!seen[x]) { seen[x] = 1; cnt++; }
            x = (x * g) % p;
        }
        if (cnt == p - 1) return g;
    }
    return -1;
}

static void run_case(int p, int n, int r, const char *kind, uint64_t *hist) {
    int m = p - 1;
    int g = prim_root(p);
    int xs[64];
    for (int i = 0; i < m; i++) xs[i] = mod_pow(g, i, p);
    uint8_t mask[64][64];
    memset(mask, 0, sizeof(mask));
    if (strcmp(kind, "interval") == 0) {
        for (int i = 0; i < m; i++)
            for (int v = 0; v < r; v++) mask[i][v] = 1;
    } else if (strcmp(kind, "qr") == 0) {
        int is_qr[64] = {0};
        for (int a = 1; a < p; a++) is_qr[(a * a) % p] = 1;
        int S[64], cnt = 0;
        for (int v = 1; v < p && cnt < r; v++) if (is_qr[v]) S[cnt++] = v;
        if (cnt < r) S[cnt++] = 0;
        for (int i = 0; i < m; i++)
            for (int k = 0; k < r; k++) mask[i][S[k]] = 1;
    } else if (strcmp(kind, "qr0") == 0) {
        int is_qr[64] = {0};
        for (int a = 1; a < p; a++) is_qr[(a * a) % p] = 1;
        int S[64], cnt = 0;
        S[cnt++] = 0;
        for (int v = 1; v < p && cnt < r; v++) if (is_qr[v]) S[cnt++] = v;
        for (int i = 0; i < m; i++)
            for (int k = 0; k < r; k++) mask[i][S[k]] = 1;
    } else if (strcmp(kind, "inv_interval") == 0) {
        for (int i = 0; i < m; i++) {
            int inv = mod_pow(xs[i], p - 2, p);
            for (int v = 0; v < r; v++) mask[i][(v * inv) % p] = 1;
        }
    } else if (strcmp(kind, "two_intervals") == 0) {
        int h = r / 2;
        for (int i = 0; i < m; i++) {
            for (int v = 0; v < h; v++) mask[i][v] = 1;
            for (int v = 0; v < r - h; v++) mask[i][(p / 2 + v) % p] = 1;
        }
    } else if (strcmp(kind, "random") == 0) {
        uint64_t rng = 123456789ULL + p * 31 + n * 7;
        for (int i = 0; i < m; i++) {
            int perm[64];
            for (int v = 0; v < p; v++) perm[v] = v;
            for (int v = p - 1; v > 0; v--) {
                rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
                int j = (int)((rng >> 33) % (v + 1));
                int tmp = perm[v]; perm[v] = perm[j]; perm[j] = tmp;
            }
            for (int k = 0; k < r; k++) mask[i][perm[k]] = 1;
        }
    } else if (strcmp(kind, "cosets_3") == 0) {
        // union of cosets of cubic residues (p=13: subgroup size 4, take 2 cosets -> 8, truncate to 6)
        int in_s[64] = {0}, cnt = 0;
        for (int c = 1; c < p && cnt < r; c++) {
            if (in_s[c]) continue;
            for (int k = 0; k < (p - 1) / 3 && cnt < r; k++) {
                int v = (c * mod_pow(g, 3 * k, p)) % p;
                if (!in_s[v]) { in_s[v] = 1; cnt++; }
            }
        }
        for (int i = 0; i < m; i++)
            for (int v = 0; v < p; v++) if (in_s[v]) mask[i][v] = 1;
    }

    // Precompute evaluation columns: step[j][i] = xs[i]^j mod p
    int V[16][64];
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            V[j][i] = mod_pow(xs[i], j, p);

    // Gray-like odometer traversal with running vector eval[i]!
    int c[16] = {0};
    int ev[64] = {0};
    uint64_t total = 1;
    for (int j = 0; j < n; j++) total *= p;
    for (int s = 0; s <= m; s++) hist[s] = 0;

    for (uint64_t idx = 0; idx < total; idx++) {
        int sc = 0;
        for (int i = 0; i < m; i++) sc += mask[i][ev[i]];
        hist[sc]++;
        // Increment odometer (loop over j=0..n-1)
        for (int j = 0; j < n; j++) {
            c[j]++;
            for (int i = 0; i < m; i++) {
                int val = ev[i] + V[j][i];
                if (val >= p) val -= p;
                ev[i] = val;
            }
            if (c[j] < p) break;
            c[j] = 0;
            // wrapped p times -> ev[i] already wrapped back to original!
        }
    }
}

int main(int argc, char **argv) {
    int p = (argc > 1) ? atoi(argv[1]) : 13;
    int n = (argc > 2) ? atoi(argv[2]) : 6;
    int r = (argc > 3) ? atoi(argv[3]) : p / 2;
    const char *kinds[] = {"interval", "qr", "qr0", "inv_interval", "two_intervals", "cosets_3", "random"};
    int nk = 7;
    printf("p=%d m=%d n=%d r=%d\n", p, p - 1, n, r);
    for (int k = 0; k < nk; k++) {
        uint64_t hist[64];
        run_case(p, n, r, kinds[k], hist);
        printf("%s:", kinds[k]);
        for (int s = 0; s < p; s++) printf(" %llu", (unsigned long long)hist[s]);
        printf("\n");
    }
    return 0;
}
