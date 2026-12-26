// Admissible weights on Z^d (d = 2 or 3) for the zombie infection model.
// The type of a vertex is the set of sites, relative to it, recorded as occupied, each with an age.
// When x, with susceptible set B, infects y, then y records x and the neighbours of x outside B with
// age 1, and the sites recorded by x with their age raised by one. A site recorded twice keeps the
// smaller age. Sites with age above m or graph distance above r from y are forgotten.
// Types are taken up to permutations and sign changes of the coordinates.
//
// usage: check_occ d m r          number of types and the largest q for which the iteration contracts
//        check_occ d m r num      computes weights at q = num/10000 and checks them in integers
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unordered_map>
#include <vector>
using std::vector;

typedef uint32_t Fact;               // x, y, z (offset 16, 5 bits each) and age (4 bits)
static int D, DIRS;

static Fact pack(const int* c, int age) {
    return (Fact)((c[0] + 16) << 14 | (c[1] + 16) << 9 | (c[2] + 16) << 4 | age);
}
static void unpack(Fact f, int* c, int& age) {
    c[0] = (int)(f >> 14) - 16;
    c[1] = (int)((f >> 9) & 31) - 16;
    c[2] = (int)((f >> 4) & 31) - 16;
    age = f & 15;
}

int main(int argc, char** argv) {
    if (argc != 4 && argc != 5) return 2;
    D = atoi(argv[1]);
    const int m = atoi(argv[2]), r = atoi(argv[3]);
    if (D < 2 || D > 3 || m < 1 || m > 15 || r < 1 || r > 14) return 2;
    DIRS = 2 * D;
    int dir[6][3] = {{0}};
    for (int i = 0; i < DIRS; ++i) dir[i][i / 2] = (i & 1) ? -1 : 1;

    vector<vector<int>> syms;        // permutation of the axes followed by sign changes
    vector<int> perm(D);
    for (int i = 0; i < D; ++i) perm[i] = i;
    do {
        for (int s = 0; s < (1 << D); ++s) {
            vector<int> g(perm);
            g.push_back(s);
            syms.push_back(g);
        }
    } while (std::next_permutation(perm.begin(), perm.end()));

    vector<Fact> u, w, best;
    auto canon = [&](const vector<Fact>& t) -> std::string {
        best.clear();
        bool first = true;
        for (const auto& g : syms) {
            w.clear();
            for (Fact f : t) {
                int c[3], a, e[3] = {0, 0, 0};
                unpack(f, c, a);
                for (int i = 0; i < D; ++i) e[i] = (g[D] >> i & 1) ? -c[g[i]] : c[g[i]];
                w.push_back(pack(e, a));
            }
            std::sort(w.begin(), w.end());
            if (first || w < best) best = w;
            first = false;
        }
        return std::string((const char*)best.data(), sizeof(Fact) * best.size());
    };

    std::unordered_map<std::string, uint32_t> id;
    vector<const std::string*> keys;
    vector<uint8_t> amask;           // directions not recorded as occupied
    vector<uint64_t> start;          // first transition of each type
    vector<uint32_t> child;          // for each nonempty B in A (increasing), for each y in B
    auto add = [&](const std::string& k) -> uint32_t {
        auto res = id.emplace(k, (uint32_t)keys.size());
        if (res.second) keys.push_back(&res.first->first);
        return res.first->second;
    };
    add(std::string());
    vector<Fact> t;
    for (size_t i = 0; i < keys.size(); ++i) {
        t.resize(keys[i]->size() / sizeof(Fact));
        if (!t.empty()) std::memcpy(t.data(), keys[i]->data(), keys[i]->size());
        int A = (1 << DIRS) - 1;
        for (Fact f : t) {
            int c[3], a;
            unpack(f, c, a);
            for (int k = 0; k < DIRS; ++k)
                if (c[0] == dir[k][0] && c[1] == dir[k][1] && c[2] == dir[k][2]) A &= ~(1 << k);
        }
        amask.push_back((uint8_t)A);
        start.push_back(child.size());
        for (int B = 1; B < (1 << DIRS); ++B) {
            if ((B & A) != B) continue;
            for (int y = 0; y < DIRS; ++y) {
                if (!(B >> y & 1)) continue;
                u.clear();
                auto put = [&](const int* c, int a) {      // c relative to y
                    if (std::abs(c[0]) + std::abs(c[1]) + std::abs(c[2]) > r) return;
                    const Fact f = pack(c, a);
                    for (Fact& g : u)
                        if ((g >> 4) == (f >> 4)) {
                            if (f < g) g = f;
                            return;
                        }
                    u.push_back(f);
                };
                int c[3] = {-dir[y][0], -dir[y][1], -dir[y][2]};
                put(c, 1);                                  // x itself
                for (int k = 0; k < DIRS; ++k)
                    if (!(B >> k & 1)) {
                        int e[3] = {dir[k][0] - dir[y][0], dir[k][1] - dir[y][1], dir[k][2] - dir[y][2]};
                        put(e, 1);
                    }
                for (Fact f : t) {
                    int e[3], a;
                    unpack(f, e, a);
                    if (a >= m) continue;
                    for (int k = 0; k < 3; ++k) e[k] -= dir[y][k];
                    put(e, a + 1);
                }
                child.push_back(add(canon(u)));
            }
        }
        if (keys.size() > 12000000) {
            printf("too many types\n");
            return 1;
        }
    }
    const size_t N = keys.size();
    fprintf(stderr, "types=%zu transitions=%zu\n", N, child.size());

    // out[t] = V_t(A(t)) computed from h
    auto apply = [&](const vector<double>& h, double q, vector<double>& out) {
        double V[64];
        for (size_t i = 0; i < N; ++i) {
            const int A = amask[i];
            V[0] = 0;
            const uint32_t* c = child.data() + start[i];
            for (int B = 1; B < (1 << DIRS); ++B) {
                if ((B & A) != B) continue;
                double sum = 0, mx = 0;
                int n = 0;
                for (int y = 0; y < DIRS; ++y) {
                    if (!(B >> y & 1)) continue;
                    const double rest = V[B & ~(1 << y)];
                    sum += h[*c++] + rest;
                    if (rest > mx) mx = rest;
                    ++n;
                }
                V[B] = std::max(mx, q * sum / n);
            }
            out[i] = V[A];
        }
    };
    vector<double> h(N, 1.0), g(N);
    auto rho = [&](double q) {       // damped power iteration, started from the previous vector
        double val = 0, last = -1;
        for (int it = 0; it < 4000; ++it) {
            apply(h, q, g);
            double mg = 0, mh = 0;
            for (size_t i = 0; i < N; ++i) {
                mg = std::max(mg, g[i]);
                mh = std::max(mh, h[i]);
            }
            val = mg / mh;
            for (size_t i = 0; i < N; ++i) h[i] = 0.5 * (h[i] / mh + g[i] / mg);
            if (it > 20 && std::fabs(val - last) < 1e-7) break;
            last = val;
        }
        return val;
    };

    if (argc == 4) {
        double lo = 0.40, hi = 0.75;
        while (hi - lo > 5e-5) {
            const double mid = 0.5 * (lo + hi);
            if (rho(mid) <= 1.0) lo = mid; else hi = mid;
        }
        printf("d=%d m=%d r=%d types=%zu q=%.5f lambda=%.5f\n", D, m, r, N, lo, lo / (1 - lo));
        return 0;
    }

    const long long num = atoll(argv[4]);
    if (num <= 0 || num >= 10000) return 2;
    const double val = rho((double)num / 10000.0);
    // Turn the eigenvector into weights with room to spare. Types from which the infection is soon
    // trapped have entries close to zero, so h is taken as a large multiple of the vector plus one
    // and then iterated with h <- V(A) + 1 until V(A) < h holds everywhere.
    double hmax = 0;
    for (size_t i = 0; i < N; ++i) hmax = std::max(hmax, h[i]);
    for (size_t i = 0; i < N; ++i) h[i] = 1e8 * h[i] / hmax + 1.0;
    for (int it = 0; it < 2000; ++it) {
        apply(h, (double)num / 10000.0, g);
        double worst = 0;
        for (size_t i = 0; i < N; ++i) worst = std::max(worst, (g[i] + 0.5) / h[i]);
        if (worst < 1.0) break;
        if (it % 50 == 0) fprintf(stderr, "it=%d worst=%.9f\n", it, worst);
        for (size_t i = 0; i < N; ++i) h[i] = g[i] + 1.0;
    }
    vector<long long> H(N);
    for (size_t i = 0; i < N; ++i) {
        const double x = std::ceil(h[i] * 1e4);
        // positive weights, small enough that the integer sums below cannot overflow
        if (!(x >= 1.0 && x <= 2e12)) {
            fprintf(stderr, "weight out of range\n");
            return 1;
        }
        H[i] = (long long)x;
    }
    size_t bad = 0;
    long long V[64];
    for (size_t i = 0; i < N; ++i) { // exact check, every quotient rounded up
        const int A = amask[i];
        V[0] = 0;
        const uint32_t* c = child.data() + start[i];
        for (int B = 1; B < (1 << DIRS); ++B) {
            if ((B & A) != B) continue;
            __int128 sum = 0;
            long long mx = 0;
            int n = 0;
            for (int y = 0; y < DIRS; ++y) {
                if (!(B >> y & 1)) continue;
                const long long rest = V[B & ~(1 << y)];
                sum += (__int128)H[*c++] + rest;
                if (rest > mx) mx = rest;
                ++n;
            }
            const __int128 den = (__int128)10000 * n;
            V[B] = std::max(mx, (long long)((sum * num + den - 1) / den));
        }
        if (V[A] > H[i]) ++bad;
    }
    printf("d=%d m=%d r=%d types=%zu q=%lld/10000 lambda=%.5f contraction=%.7f violations=%zu %s\n", D, m, r, N, num,
           (double)num / (10000 - num), val, bad, bad ? "FAIL" : "PASS");
    return bad ? 1 : 0;
}
