/* Optional exact screening for full stress-controlled cohesive runs.
   Each tile keeps an upper bound on the stress of every still omitted
   site. Add ds * max(0,G over the tile) to it after each event (ds>0).
   This preserves the bound even when the transfer changes sign. As soon
   as the bound reaches a site's threshold, reconstruct its actual stress
   by replaying *all* past events in order. From then on the site gets
   the usual exact updates. No cutoff or approximation of G is used.
   L is a power of two, at least TILE. Compile with -ffp-contract=off. */
#define TILE 16
struct tile_search {
    int *list, count, *source;
    unsigned char *listed;
    double *envelope, *upper, *next, *drop;
};

static void init_tiles(struct tile_search *s, int L, const double *G) {
    int N = L*L, mask = L-1;
    s->list = malloc(N*sizeof(int));
    s->listed = malloc(N);
    s->source = malloc(80*L*sizeof(int));
    s->drop = malloc(80*L*sizeof(double));
    s->upper = malloc((N/(TILE*TILE))*sizeof(double));
    s->next = malloc((N/(TILE*TILE))*sizeof(double));
    s->envelope = malloc(N*sizeof(double));
    /* Max over each possible periodic TILE-square, separably. */
    double *row = calloc(N, sizeof(double));
    for (int y=0; y<L; ++y)
        for (int x=0; x<L; ++x)
            for (int j=0; j<TILE; ++j) {
                double g = G[y*L + ((x+j)&mask)];
                if (g > row[y*L+x]) row[y*L+x] = g;
            }
    for (int y=0; y<L; ++y)
        for (int x=0; x<L; ++x) {
            double v = 0.0;
            for (int j=0; j<TILE; ++j) {
                double g = row[((y+j)&mask)*L+x];
                if (g > v) v = g;
            }
            s->envelope[y*L+x] = v;
        }
    free(row);
}

static void free_tiles(struct tile_search *s) {
    free(s->list); free(s->listed); free(s->source); free(s->drop);
    free(s->upper); free(s->next); free(s->envelope);
}

/* Index of vector i-j on the torus, with separate horizontal and
   vertical wrap. The row offsets here are multiples of L. */
static inline int delta_index(int i, int j, int L) {
    int rows = L*L-L;
    return (((i & rows) - (j & rows)) & rows) | ((i - j) & (L-1));
}

static int tile_argmax(struct tile_search *s, int L, const double *G, double *sig,
                       const double *sigY, int nev, double sig0) {
    if (!nev) {
        s->count = 0;
        memset(s->listed, 0, L*L);
        for (int t=0; t<(L/TILE)*(L/TILE); ++t) {
            s->upper[t] = sig0;
            s->next[t] = 0.0;
        }
    }
    int src = nev ? s->source[nev-1] : 0;
    double ds = nev ? s->drop[nev-1] : 0.0;
    for (int j=0; j<s->count; ++j) {
        int i = s->list[j];
        sig[i] += ds*G[delta_index(i, src, L)];
    }
    int t = 0;
    for (int y=0; y<L; y+=TILE) {
        for (int x=0; x<L; x+=TILE, ++t) {
            s->upper[t] += ds*s->envelope[delta_index(y*L+x, src, L)];
            if (s->upper[t] < s->next[t]) continue;
            double next = INFINITY;
            for (int r=y; r<y+TILE; ++r) {
                for (int i=r*L+x; i<r*L+x+TILE; ++i) {
                    if (s->listed[i]) continue;
                    if (sigY[i] <= s->upper[t]) {
                        s->listed[i] = 1;
                        s->list[s->count++] = i;
                        double v = sig0;
                        for (int k=0; k<nev; ++k)
                            v += s->drop[k]*G[delta_index(i,s->source[k],L)];
                        sig[i] = v;
                    } else if (sigY[i] < next) next = sigY[i];
                }
            }
            s->next[t] = next;
        }
    }
    int best = -1;
    double max_ex = 1e-9;
    for (int j=0; j<s->count; ++j) {
        int i = s->list[j];
        double ex = sig[i]-sigY[i];
        /* The dense scan keeps the first (lowest index) maximum. */
        if (ex > max_ex || (ex == max_ex && i < best)) {
            max_ex = ex;
            best = i;
        }
    }
    return best;
}
