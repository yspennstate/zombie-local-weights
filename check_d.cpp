// Admissible finite-memory weights on Z^d (d = 2 or 3) for the zombie infection model.
// Types: self-avoiding walks of at most m steps, smallest code over the 2^d d! symmetries of the cube.
// p = num/10000. The final check uses integers only and rounds every value of V upwards.
// usage: check_d d m num
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <unordered_map>
#include <vector>

typedef uint64_t u64;
static int D, Q;                          // dimension, number of directions 2d
static std::vector<std::vector<int>> SYM; // SYM[s][direction] = image direction

static void build_symmetries() {
    std::vector<int> perm(D);
    for (int i = 0; i < D; ++i) perm[i] = i;
    do {
        for (int flip = 0; flip < (1 << D); ++flip) {
            std::vector<int> s(Q);
            for (int dir = 0; dir < Q; ++dir) {
                int axis = dir / 2, sign = dir % 2;
                s[dir] = 2 * perm[axis] + (sign ^ ((flip >> axis) & 1));
            }
            SYM.push_back(s);
        }
    } while (std::next_permutation(perm.begin(), perm.end()));
}

static u64 canonical(const int* w, int n) {
    u64 best = ~0ULL;
    for (const auto& s : SYM) {
        u64 c = 0;
        for (int i = 0; i < n; ++i) c = c * Q + s[w[i]];
        best = std::min(best, c);
    }
    return ((u64)n << 56) | best;
}

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    D = atoi(argv[1]);
    Q = 2 * D;
    int m = atoi(argv[2]);
    long long num = atoll(argv[3]);
    if (D < 2 || D > 3 || m < 1 || m > 20 || num <= 0 || num >= 10000) return 2;
    build_symmetries();
    std::unordered_map<u64, int> id;
    std::vector<u64> code(1, canonical(0, 0));
    id[code[0]] = 0;
    std::vector<int> start(1, 0), kid;
    for (size_t t = 0; t < code.size(); ++t) {
        int n = code[t] >> 56, w[32];
        u64 c = code[t] & ((1ULL << 56) - 1);
        for (int i = n - 1; i >= 0; --i) { w[i] = c % Q; c /= Q; }
        int pos[32][3] = {{0}};
        for (int i = 0; i < n; ++i) {
            for (int a = 0; a < 3; ++a) pos[i + 1][a] = pos[i][a];
            pos[i + 1][w[i] / 2] += (w[i] % 2) ? -1 : 1;
        }
        for (int d = 0; d < Q; ++d) {
            int next[3] = {pos[n][0], pos[n][1], pos[n][2]};
            next[d / 2] += (d % 2) ? -1 : 1;
            bool hit = false;
            for (int i = 0; i <= n; ++i)
                if (pos[i][0] == next[0] && pos[i][1] == next[1] && pos[i][2] == next[2]) hit = true;
            if (hit) continue;
            w[n] = d;
            int skip = n + 1 > m ? n + 1 - m : 0;
            u64 key = canonical(w + skip, n + 1 - skip);
            auto it = id.find(key);
            if (it == id.end()) {
                it = id.emplace(key, (int)code.size()).first;
                code.push_back(key);
            }
            kid.push_back(it->second);
        }
        start.push_back((int)kid.size());
    }
    size_t N = code.size();
    double p = num / 10000.0;
    std::vector<double> h(N, 1.0), g(N);
    bool settled = false;
    int it = 0;
    for (; it < 20000 && !settled; ++it) {
        double top = 0;
        settled = true;
        for (size_t t = 0; t < N; ++t) {
            int k = start[t + 1] - start[t];
            double V[64];
            V[0] = 0;
            for (int B = 1; B < (1 << k); ++B) {
                double sum = 0, low = 0;
                int c = 0;
                for (int j = 0; j < k; ++j)
                    if (B >> j & 1) {
                        double s = V[B ^ (1 << j)];
                        sum += h[kid[start[t] + j]] + s;
                        low = std::max(low, s);
                        ++c;
                    }
                V[B] = std::max(low, p * sum / c);
            }
            g[t] = V[(1 << k) - 1];
            if (g[t] > h[t] * (1 - 2e-7)) settled = false;
        }
        if (settled) break;
        for (size_t t = 0; t < N; ++t) { g[t] += h[t]; top = std::max(top, g[t]); }
        for (size_t t = 0; t < N; ++t) h[t] = std::max(g[t] / top, 1e-6);
    }
    std::vector<long long> W(N);
    for (size_t t = 0; t < N; ++t) W[t] = std::max(1LL, (long long)(h[t] * 1e12 + 0.5));
    size_t bad = 0;
    for (size_t t = 0; t < N; ++t) {
        int k = start[t + 1] - start[t];
        __int128 V[64];
        V[0] = 0;
        for (int B = 1; B < (1 << k); ++B) {
            __int128 sum = 0, low = 0;
            int c = 0;
            for (int j = 0; j < k; ++j)
                if (B >> j & 1) {
                    __int128 s = V[B ^ (1 << j)];
                    sum += W[kid[start[t] + j]] + s;
                    low = std::max(low, s);
                    ++c;
                }
            __int128 den = 10000 * c;
            V[B] = std::max(low, (num * sum + den - 1) / den);
        }
        if (V[(1 << k) - 1] > W[t]) ++bad;
    }
    printf("d=%d m=%d types=%zu p=%lld/10000 lambda=%.5f iterations=%d violations=%zu %s\n", D, m, N, num,
           (double)num / (10000 - num), it, bad, bad ? "FAIL" : "PASS");
    return bad ? 1 : 0;
}
