#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

namespace FDHistogram {

inline constexpr long long exactFloatCount = 1LL << std::numeric_limits<float>::digits;

// ==========================================
// Function: Count the four default PDF bins and their signed imbalances
// Method: Accumulate three inclusive prefix counts and their signs. Clipping
//         prefixes at the last edge preserves the overflow-first test even
//         during iterations where consecutive fitted boundaries cross.
//         Use only for local counts exactly representable as floats.
// ==========================================
inline void countFourBins(int n, const float* x, const float* response, float trial,
                          const float* edges, float* difference, float* count) {
    const float t0 = std::min(edges[0], edges[2]);
    const float t1 = std::min(std::max(edges[0], edges[1]), edges[2]);
    const float t2 = edges[2];
    int count0 = 0, count1 = 0, count2 = 0;
    int diff0 = 0, diff1 = 0, diff2 = 0, total = 0;
    for (int i = 0; i < n; ++i) {
        const float y = x[i] - trial * response[i];
        const float a = std::fabs(y);
        const int sign = (y > 0.0f) - (y < 0.0f);
        const int in0 = !(a > t0), in1 = !(a > t1), in2 = !(a > t2);
        count0 += in0;
        count1 += in1;
        count2 += in2;
        diff0 += in0 * sign;
        diff1 += in1 * sign;
        diff2 += in2 * sign;
        total += sign;
    }
    difference[0] = diff0;
    difference[1] = diff1 - diff0;
    difference[2] = diff2 - diff1;
    difference[3] = total - diff2;
    count[0] = count0;
    count[1] = count1 - count0;
    count[2] = count2 - count1;
    count[3] = n - count2;
}

}  // namespace FDHistogram
