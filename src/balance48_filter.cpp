// Generate ordered candidates for the 0.5 pp / 48 stop. Python rechecks both looks.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

using namespace std;
using Grid = array<array<int,3>,84>;

unsigned draw(mt19937_64& rng, unsigned bound) {
    const uint64_t threshold = -uint64_t(bound) % bound;
    uint64_t x;
    do { x = rng(); } while (x < threshold);
    return x % bound;
}

int main(int argc, char** argv) {
    if (argc != 3) return 1;
    mt19937_64 rng(stoull(argv[1]));
    int count = stoi(argv[2]), total, bits;
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    if (!(cin >> total >> bits) || total < 48 || total > 255 || bits != 1308000) return 2;
    array<array<int,3>,12> block;
    for (auto& triple : block) for (auto& j : triple)
        if (!(cin >> j) || j < 0 || j > 8) return 3;
    vector<Grid> grid(total);
    for (auto& g : grid) for (auto& t : g) for (auto& v : t)
        if (!(cin >> v) || v < 0 || v > 3*bits) return 4;
    int index[512] = {}, col = 0;
    for (int i=0; i<9; ++i) for (int j=i+1; j<9; ++j) for (int k=j+1; k<9; ++k)
        index[(1<<i)|(1<<j)|(1<<k)] = col++;

    vector<unsigned char> ids(total);
    iota(ids.begin(), ids.end(), 0);
    int accepted[3] = {}, complete = 0;
    for (uint32_t attempt=1; complete<3 && attempt; ++attempt) {
        unsigned char p[9] = {0,1,2,3,4,5,6,7,8};
        for (int j=8; j>0; --j) swap(p[j], p[draw(rng,j+1)]);
        int cols[12];
        for (int j=0; j<12; ++j) {
            auto t = block[j];
            cols[j] = index[(1<<p[t[0]])|(1<<p[t[1]])|(1<<p[t[2]])];
        }
        // Partial Fisher-Yates is uniform starting from any previous permutation.
        int sampled = 0;
        auto extend = [&](int n) {
            for (; sampled<n; ++sampled)
                swap(ids[sampled], ids[sampled+draw(rng,total-sampled)]);
        };
        extend(24);
        for (int w=0; w<3; ++w) {
            if (accepted[w] == count) continue;
            int64_t sum = 0, sq = 0;
            auto keep = [&](int begin, int n) {
                extend(n);
                for (int j=begin; j<n; ++j) {
                    int64_t x = grid[ids[j]][cols[j%12]][w];
                    sum += x;
                    sq += x*x;
                }
                // Counts sum over three pairs. Keep a guard band around exact ties.
                int64_t cutoff = 3*bits/200;
                return n*sq-sum*sum >= n*n*(n-1)*cutoff*cutoff-1024;
            };
            if (!keep(0,24) || !keep(24,36)) continue;
            extend(48);
            cout.put(char(w));
            for (int j=0; j<4; ++j) cout.put(char(attempt>>(8*j)));
            cout.write(reinterpret_cast<char*>(p),9);
            cout.write(reinterpret_cast<char*>(ids.data()),48);
            if (++accepted[w] == count) ++complete;
        }
    }
    return complete == 3 && cout ? 0 : 5;
}
