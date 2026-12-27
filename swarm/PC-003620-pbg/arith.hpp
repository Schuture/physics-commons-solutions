#pragma once
#include <array>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <cassert>
#include <cstdlib>
using I = int64_t;
using Z = __int128;
using u32 = uint32_t;
using u64 = uint64_t;
using V3 = std::array<int, 3>;

inline int radius(V3 g) {
    return std::max({std::abs(g[0]), std::abs(g[1]), std::abs(g[2])});
}
inline bool bcc(V3 g) {
    return ((g[0] - g[1]) % 2 == 0) && ((g[0] - g[2]) % 2 == 0);
}
