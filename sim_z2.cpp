// Zombie infection model on Z^2 from one infected vertex, run as its chain of transitions.
// Prints P(Z >= n), Z = number of vertices ever infected, for several rates lambda.
// usage: sim_z2 runs seed
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static const int L = 1501, CAP = 100000;

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    const long runs = atol(argv[1]);
    std::mt19937_64 rng(strtoull(argv[2], 0, 10));
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    const int step[4] = {1, -1, L, -L};
    std::vector<uint8_t> state(L * L, 0);            // 0 susceptible, 1 infected, 2 removed
    std::vector<int> where(4 * (size_t)L * L, -1);   // position of edge 4*x+dir in the active list
    std::vector<int> active, touched;
    const double rates[4] = {1.0, 5720.0 / 4280.0, 1.8, 2.0};
    const long marks[] = {2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000};
    const int K = sizeof(marks) / sizeof(marks[0]);

    auto drop = [&](int e) {
        const int i = where[e], last = active.back();
        active[i] = last;
        where[last] = i;
        active.pop_back();
        where[e] = -1;
    };
    auto infect = [&](int y) {
        for (int d = 0; d < 4; ++d) {                // edges into y stop being active
            const int x = y - step[d];
            if (state[x] == 1 && where[4 * x + d] >= 0) drop(4 * x + d);
        }
        state[y] = 1;
        touched.push_back(y);
        for (int d = 0; d < 4; ++d)
            if (state[y + step[d]] == 0) {
                where[4 * y + d] = (int)active.size();
                active.push_back(4 * y + d);
            }
    };

    for (int i = 0; i < L; ++i)                      // closed border
        state[i] = state[L * (L - 1) + i] = state[L * i] = state[L * i + L - 1] = 2;
    printf("lambda,n,runs,count,probability\n");
    for (double lambda : rates) {
        const double p = lambda / (1.0 + lambda);
        std::vector<long> count(K, 0);
        long capped = 0;
        for (long r = 0; r < runs; ++r) {
            infect((L / 2) * L + L / 2);
            while (!active.empty() && (int)touched.size() < CAP) {
                const int e = active[rng() % active.size()];
                const int x = e / 4;
                if (unit(rng) < p)
                    infect(x + step[e % 4]);
                else {
                    state[x] = 2;
                    for (int d = 0; d < 4; ++d)
                        if (where[4 * x + d] >= 0) drop(4 * x + d);
                }
            }
            const long z = (long)touched.size();
            if (z >= CAP) ++capped;
            for (int k = 0; k < K; ++k)
                if (z >= marks[k]) ++count[k];
            for (int e : active) where[e] = -1;
            active.clear();
            for (int v : touched) state[v] = 0;
            touched.clear();
        }
        for (int k = 0; k < K; ++k)
            printf("%.6f,%ld,%ld,%ld,%.8f\n", lambda, marks[k], runs, count[k], (double)count[k] / runs);
        fprintf(stderr, "lambda %.6f: %ld runs reached the cap of %d\n", lambda, capped, CAP);
        fflush(stdout);
    }
    return 0;
}
