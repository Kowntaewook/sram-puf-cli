// Rejection sampling on STM32. Only integer counts and assignment order enter the filter.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <random>
using namespace std;

using I = int64_t;
using Block = array<array<int,3>,12>;
using Grid = array<array<int,84>,84>;

// Uniform integer in [0,bound) by rejection. Independent of the C++ library's shuffle.
unsigned pick(mt19937_64& rng, unsigned bound) {
    const uint64_t threshold = -uint64_t(bound) % bound;
    uint64_t x;
    do { x = rng(); } while (x < threshold);
    return x % bound;
}

// One unit of u equals 5/98304 percentage points. Test SE <= d/10.
bool pass(I s, I ss, I n, I d) {
    return 2500*(n*ss-s*s) <= n*n*(n-1)*d*d*98304LL*98304;
}

int main(int argc, char** argv) {
    if (argc != 4) return 1;
    mt19937_64 rng(stoull(argv[1]));
    const int count = stoi(argv[2]), half_count = stoi(argv[3]);
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    Block block;
    Grid grid;
    for (auto &t : block) for (auto &v : t) if (!(cin >> v)) return 2;
    for (auto &r : grid) for (auto &v : r) if (!(cin >> v)) return 3;
    int id[9][9][9] = {}, c = 0;
    for (int i=0;i<9;i++) for (int j=i+1;j<9;j++) for (int k=j+1;k<9;k++) {
        array<int,3> t = {i,j,k};
        do { id[t[0]][t[1]][t[2]] = c; } while (next_permutation(t.begin(),t.end()));
        ++c;
    }
    array<int,84> pool;
    for (int j=0;j<84;++j) pool[j] = j;
    for (int r=0;r<count;++r) {
        int p[9] = {0,1,2,3,4,5,6,7,8}, cols[12], slot=0, path[48];
        for (int j=8;j>0;--j) swap(p[j],p[pick(rng,j+1)]);
        while (p[slot]!=0) ++slot;
        for (int j=0;j<12;++j) {
            auto t=block[j];
            cols[j]=id[p[t[0]]][p[t[1]]][p[t[2]]];
        }
        I s=0, ss=0;
        auto extend = [&](int a,int b) {
            for (int j=a;j<b;++j) {
                // Partial Fisher-Yates from any permutation is a fresh ordered sample.
                swap(pool[j],pool[j+pick(rng,84-j)]);
                I x=path[j]=grid[pool[j]][cols[j%12]];
                s+=x;
                ss+=x*x;
            }
        };
        auto save = [&](int d,int n) {
            cout << d << ' ' << n << ' ' << slot;
            for (int i=0;i<n;i++) cout << ' ' << path[i];
            cout << '\n';
        };
        extend(0,24);
        bool low=pass(s,ss,24,2), high=!pass(s,ss,24,4);
        bool extra=r<half_count && !pass(s,ss,24,5);
        if (low) save(2,24);
        // When 24 boards already exceed the 36-board SSE limit, 36 cannot pass at .2.
        if (!high && (low || 2500*(24*ss-s*s)>24LL*36*35*4*98304*98304)) continue;
        extend(24,36);
        if (!low && pass(s,ss,36,2)) save(2,36);
        if (extra && pass(s,ss,36,5)) save(5,36);
        if (high && !pass(s,ss,36,4)) {
            extend(36,48);
            save(4,48);
        }
    }
}
