// Local XY Metropolis ramps to test resolution of vacancy hysteresis.
// These are illustrative protocols. The proposal distribution, starting state
// and the grid here are our choices, not historical simulation inputs.
// Build with g++ -std=c++17 -O3 xy_ramp.cpp -o xy_ramp
// Usage: ./xy_ramp [last_replicate [first_replicate [all|base|shifted]]] > xy_ramps.csv

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <vector>

namespace {
#ifdef XY_TINY_TORUS
constexpr int L = 2;
#else
constexpr int L = 16;
#endif
constexpr int N = L * L;
constexpr double tau = 6.28318530717958647692528677;
constexpr int equil = 10000;
constexpr int measurements = 100000;

struct Spin {
    double x, y;
    double dot(Spin r) const { return x*r.x + y*r.y; }
    Spin operator+(Spin r) const { return {x+r.x, y+r.y}; }
    Spin operator-(Spin r) const { return {x-r.x, y-r.y}; }
};

class Lattice {
    std::array<Spin, N> unit, spin;
    std::array<bool, N> occupied;
    std::mt19937_64 rng;
    double beta;
    int vacancies = 0;

    double uniform() { return (rng() >> 11) * 0x1.0p-53; }
    bool accept(double delta) {
        return delta <= 0.0 || uniform() < std::exp(-beta * delta);
    }

    Spin field(int i) const {
        const int left  = (i % L == 0)   ? i+L-1 : i-1;
        const int right = (i % L == L-1) ? i-L+1 : i+1;
        return spin[left] + spin[right] + spin[(i+L)%N] + spin[(i+N-L)%N];
    }

    void sweep(double D) {
        // One full phase sweep, including the uniform angle at a vacancy.
        for (int i = 0; i < N; ++i) {
            const double angle = tau*uniform();
            const Spin candidate{std::cos(angle), std::sin(angle)};
            if (!occupied[i]) {
                unit[i] = candidate;
            } else if (accept(field(i).dot(unit[i]-candidate))) {
                spin[i] = unit[i] = candidate;
            }
        }
        // Then one full occupation sweep with a symmetric toggle proposal.
        // Delta E for insertion = D - s_i . sum_j eta_j s_j.
        for (int i = 0; i < N; ++i) {
            const double insertion = D - unit[i].dot(field(i));
            if (accept(occupied[i] ? -insertion : insertion)) {
                vacancies += occupied[i] ? 1 : -1;
                occupied[i] = !occupied[i];
                spin[i] = occupied[i] ? unit[i] : Spin{0.0, 0.0};
            }
        }
    }

public:
    Lattice(double T, std::uint64_t seed) : rng(seed), beta(1/T) {
        spin.fill({1.0, 0.0});
        unit = spin;
        occupied.fill(true);
    }

    std::int64_t measure(double D) {
        for (int i = 0; i < equil; ++i) sweep(D);
        std::int64_t total = 0;
        for (int i = 0; i < measurements; ++i) {
            sweep(D);
            total += vacancies;
        }
        return total;
    }
};

#ifndef XY_TINY_TORUS
enum Grid { coarse, added, shifted };

void cycle(int hundredths_T, Grid protocol, int rep) {
    const std::uint64_t seed = 100000*hundredths_T + 1000*protocol + rep;
    Lattice lat(hundredths_T / 100.0, seed);
    std::vector<int> grid{100,110,120,130};
    if (protocol == added) grid.insert(grid.begin()+2, 118);
    if (protocol == shifted) grid[2] = 118;
    const char *label[] = {"coarse", "added", "shifted"};
    const auto record = [&](const char *dir, int hundredths_D) {
        const auto total = lat.measure(hundredths_D/100.0);
        std::cout << L << ',' << hundredths_T/100.0 << ','
                  << label[protocol] << ',' << rep << ','
                  << seed << ',' << dir << ',' << hundredths_D/100.0 << ','
                  << equil << ',' << measurements << ',' << total << '\n' << std::flush;
    };
    for (int D : grid) record("up", D);
    // The turnaround point is visited once. Every step inherits the state
    // from the previous step, including at the reversal.
    for (auto it = grid.rbegin()+1; it != grid.rend(); ++it) record("down", *it);
}
#endif
} // namespace

int main(int argc, char **argv) {
    const int reps = (argc > 1) ? std::atoi(argv[1]) : 8;
    if (reps < 1 || reps > 999) return 1;
#ifdef XY_TINY_TORUS
    // Same updates and averaging at one fixed field for the 2x2 check.
    for (int i = 1; i <= reps; ++i) {
        Lattice lat(0.42, 4210000 + i);
        std::cout << lat.measure(1.15) << '\n';
    }
#else
    // Each replicate uses its own seeds, so disjoint ranges may be replayed.
    const int first = (argc > 2) ? std::atoi(argv[2]) : 1;
    if (first < 1 || first > reps) return 1;
    const std::string mode = (argc > 3) ? argv[3] : "all";
    if (mode != "all" && mode != "base" && mode != "shifted") return 1;
    std::cout << "L,T,grid,rep,seed,direction,D,equil,samples,total_vacancies\n";
    if (mode != "shifted") {
        for (int i = first; i <= reps; ++i) {
            cycle(42, coarse, i);
            cycle(42, added, i);
            cycle(41, coarse, i);
        }
    }
    // Equal-time control. Only the field at the third visit changes.
    if (mode != "base") {
        for (int i = first; i <= reps; ++i) cycle(42, shifted, i);
    }
#endif
}
