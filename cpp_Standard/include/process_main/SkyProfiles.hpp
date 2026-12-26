#ifndef FQ_SKY_PROFILES_HPP
#define FQ_SKY_PROFILES_HPP

#include <algorithm>
#include <cmath>
#include <vector>

// ==========================================
// Function: Share the residual sky model between preprocessing and extraction
// Method: Store column then row corrections in science units at equally
//         spaced bin centres for each amplifier.
// ==========================================
struct SkyProfiles {
    int spacing = 0;
    std::vector<double> values;

    // ==========================================
    // Function: Count the equally spaced bins for an amplifier axis
    // Method: Use the serialized spacing even when the build default changes.
    // ==========================================
    int bins(int length) const {
        return spacing > 0 ? std::max(1, length / spacing) : 0;
    }

    // ==========================================
    // Function: Count all coefficients in amplifier order
    // Method: Assign the unpaired central column to the right amplifier.
    // ==========================================
    std::size_t count(int nx, int ny, int split) const {
        const std::size_t rows = bins(ny);
        if (split == 1) return rows + bins(nx);
        return 2 * rows + bins(nx / 2) + bins(nx - nx / 2);
    }

    // ==========================================
    // Function: Apply identical residual sky subtraction in Stages 1 and 3
    // Method: Interpolate within each axis and hold the end bins constant.
    //         Missing profiles in older normalized images give zero correction.
    // ==========================================
    bool subtract(int nx, int ny, int split, std::vector<float>& image) const {
        if (spacing == 0) return values.empty();
        if (spacing < 0 || nx < split || ny <= 0 || (split != 1 && split != 2)
            || image.size() != static_cast<std::size_t>(nx) * ny
            || values.size() != count(nx, ny, split)) return false;
        std::size_t offset = 0;
        const auto interpolate = [&](int length) {
            const int n = bins(length);
            std::vector<double> result(length);
            for (int i = 0; i < length; ++i) {
                const double t = std::clamp((i + 0.5) * n / length - 0.5, 0.0, n - 1.0);
                const int lo = static_cast<int>(t), hi = std::min(lo + 1, n - 1);
                result[i] = values[offset + lo] + (t - lo) * (values[offset + hi] - values[offset + lo]);
            }
            offset += n;
            return result;
        };
        for (int amp = 0; amp < split; ++amp) {
            const int start = amp == 0 ? 0 : nx / 2;
            const int end = amp + 1 == split ? nx : nx / 2;
            const auto columns = interpolate(end - start);
            const auto rows = interpolate(ny);
            for (int y = 0; y < ny; ++y) {
                auto* row = image.data() + static_cast<std::size_t>(y) * nx + start;
                for (int x = 0; x < end - start; ++x) {
                    row[x] -= static_cast<float>(columns[x] + rows[y]);
                }
            }
        }
        return true;
    }
};

#endif
