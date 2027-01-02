// All subdeterminants of a real precision matrix, retaining 2x2 mode blocks.
// Interface called by optics.py. Use no fast-math or threaded libraries.
#include <cmath>
#include <algorithm>
#include <cstdint>
namespace {
using Real = long double;
constexpr int width = 24; // up to 12 optical modes
struct Rows { Real a[width][width]; }; // lower triangle
void recurse(const Rows& g, int n, int bits, Real value, Real* f){
    if (n == 0) { f[bits] = value; return; }
    // First discard the last pair of coordinates. No update is necessary.
    const int i = n - 2;
    recurse(g, i, bits, value, f);
    const Real a = g.a[i][i], b = g.a[i+1][i], c = g.a[i+1][i+1];
    const Real det = a*c - b*b;
    Rows h;
    for (int u=0;u<i;u++){
        Real d = ( c*g.a[i][u] - b*g.a[i+1][u])/det;
        Real e = (-b*g.a[i][u] + a*g.a[i+1][u])/det;
        for (int v=0;v<=u;v++)
            h.a[u][v] = g.a[u][v] - d*g.a[i][v] - e*g.a[i+1][v];
    }
    recurse(h, i, bits | (1 << (i/2)), value / std::sqrt(det), f);
}
}
extern "C" void clicks(int m, const double* B, Real* p){
    if (m < 1 || m > width/2) return;
    Rows g;
    for (int u=0;u<2*m;u++){
        for (int v=0;v<=u;v++){
            const double* b = B + 2*((u/2)*m + v/2);
            Real val = (u%2==v%2 ? (u%2 ? -b[0] : b[0]) : b[1]);
            g.a[u][v] = (u==v ? 1 : 0) - val;
        }
    }
    recurse(g,2*m,0,1,p);
    // Unnormalized mask masses by Boolean Moebius inversion.
    for (int bit=1;bit<(1<<m);bit*=2)
        for (int base=0;base<(1<<m);base+=2*bit)
            for (int t=0;t<bit;t++)
                p[base+bit+t] -= p[base+t];
}
