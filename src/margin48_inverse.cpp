// Optional acceleration of the proposal inverse CDF. A repeated chip
// invalidates the entire proposal, so the remaining slots need no lookup.
#include <algorithm>
#include <cstdint>
#include <vector>

extern "C" void unique_proposals(const int64_t *groups, const int16_t *cols,
                                 const double *cdf, const double *unif,
                                 int16_t *out, int rows, int k, int n, int slots) {
    std::vector<int> seen(n, -1);
    for (int r = 0; r < rows; ++r) {
        for (int j = 0; j < k; ++j) {
            const int idx = r * k + j;
            const auto *p = cdf + (groups[r] * slots + cols[idx]) * n;
            int chip = std::min(n - 1, int(std::upper_bound(p, p + n, unif[idx]) - p));
            out[idx] = int16_t(chip);
            if (seen[chip] == r) break;
            seen[chip] = r;
        }
    }
}
