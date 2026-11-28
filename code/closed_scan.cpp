// Find every even N in [8, LIMIT] whose June graph contains a closed set with
// no prime pair ANYWHERE (not only the part reachable from the seed).
//
// Vertices: odd primes x < N - 1 with x ∤ N.  Arrows x -> y for y | N - x when
// N - x is composite.  A vertex is "good" if some path leads to a row whose
// partner is prime; otherwise "bad".
//
// Reduction.  If x is bad then N - x is composite and its least prime factor
// L(x) = lpf(N - x) is also bad, with L(x) <= sqrt(N - x) < sqrt(N).  Iterating
// L from a bad vertex therefore reaches a cycle of L made of bad primes below
// sqrt(N).  Conversely if one vertex of an L-cycle is good, the whole cycle is
// good (each cycle vertex has an arrow to the next).  So:
//
//     a bad vertex exists  <=>  some L-cycle among primes < sqrt(N) is bad.
//
// For each N we evaluate L on the primes below sqrt(N) (one table lookup each,
// on the contiguous block N - q), find the cycles of L, and run a full
// all-factor search from one vertex of each cycle.  A search that exhausts
// certifies a closed sink-free set; we print it.
//
// Build:  g++ -O3 -march=native -fopenmp -o closed_scan closed_scan.cpp
// Run:    ./closed_scan LIMIT

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <cmath>
#include <omp.h>

typedef uint64_t u64;
typedef uint32_t u32;
static uint16_t *SPF;
static u64 LIMIT;

static inline u32 spf_odd(u64 m) { return SPF[m >> 1]; }  // 0 => prime (m odd >= 3)

static void build_table() {
    u64 n = (LIMIT >> 1) + 1;
    SPF = (uint16_t *)calloc(n, sizeof(uint16_t));
    if (!SPF) { fprintf(stderr, "allocation failed\n"); exit(1); }
    u32 root = (u32)std::sqrt((double)LIMIT) + 2;
    std::vector<char> comp(root + 1, 0);
    std::vector<u32> ps;
    for (u32 i = 3; i <= root; i += 2)
        if (!comp[i]) { ps.push_back(i); for (u64 j = (u64)i * i; j <= root; j += 2 * i) comp[j] = 1; }
    const u64 BLOCK = 1ull << 22;
    u64 nblocks = (n + BLOCK - 1) / BLOCK;
#pragma omp parallel for schedule(dynamic, 1)
    for (u64 blk = 0; blk < nblocks; ++blk) {
        u64 i0 = blk * BLOCK, i1 = std::min(n, i0 + BLOCK);
        u64 lo = 2 * i0 + 1, hi = 2 * (i1 - 1) + 1;
        for (u32 p : ps) {
            u64 pp = (u64)p * p;
            if (pp > hi) break;
            u64 start = std::max(pp, ((lo + p - 1) / p) * p);
            if ((start & 1) == 0) start += p;
            for (u64 m = start; m <= hi; m += 2ull * p) { uint16_t &s = SPF[m >> 1]; if (s == 0) s = (uint16_t)p; }
        }
    }
    SPF[0] = 1;
}

static inline int factors(u64 m, u64 *out) {
    int k = 0;
    while (m > 1) { u32 s = spf_odd(m); u64 q = s ? s : m; out[k++] = q; while (m % q == 0) m /= q; }
    return k;
}

// all-factor depth-first search from x; true if a prime partner is reachable
static bool reaches_pair(u64 N, u64 x, std::vector<u64> &seen) {
    seen.clear(); seen.push_back(x);
    std::vector<u64> stack{x};
    u64 f[16];
    while (!stack.empty()) {
        u64 p = stack.back(); stack.pop_back();
        u64 m = N - p;
        if (m >= 3 && spf_odd(m) == 0) return true;
        if (m < 3) continue;
        int k = factors(m, f);
        for (int i = 0; i < k; ++i)
            if (std::find(seen.begin(), seen.end(), f[i]) == seen.end()) { seen.push_back(f[i]); stack.push_back(f[i]); }
    }
    return false;
}

int main(int argc, char **argv) {
    LIMIT = argc > 1 ? strtoull(argv[1], 0, 10) : 1000000ull;
    if (LIMIT > 4294967295ull) { fprintf(stderr, "LIMIT must be < 2^32\n"); return 1; }
    double t0 = omp_get_wtime();
    build_table();
    fprintf(stderr, "table built in %.1fs\n", omp_get_wtime() - t0);
    u32 root = (u32)std::sqrt((double)LIMIT) + 2;
    std::vector<u32> small;
    for (u32 q = 3; q <= root; q += 2) if (spf_odd(q) == 0) small.push_back(q);
    // index of a small prime, for the functional graph
    std::vector<int> idx(root + 1, -1);
    for (size_t i = 0; i < small.size(); ++i) idx[small[i]] = (int)i;

    std::vector<std::pair<u64, std::vector<u64>>> found;
    u64 cycles_total = 0, searches_total = 0;
    const u64 CHUNK = 1ull << 20;
    u64 nchunks = (LIMIT - 8) / CHUNK + 1;
#pragma omp parallel
    {
        std::vector<int> L(small.size()), state(small.size());
        std::vector<u64> seen;
        std::vector<std::pair<u64, std::vector<u64>>> mine;
        u64 cyc = 0, srch = 0;
#pragma omp for schedule(dynamic, 1)
        for (u64 ch = 0; ch < nchunks; ++ch) {
            u64 a = 8 + ch * CHUNK, b = std::min(LIMIT, a + CHUNK - 1);
            if (a & 1) ++a;
            for (u64 N = a; N <= b; N += 2) {
                u64 rN = (u64)std::sqrt((double)N);
                while (rN * rN > N) --rN;
                while ((rN + 1) * (rN + 1) <= N) ++rN;
                size_t cnt = 0;
                while (cnt < small.size() && small[cnt] <= rN) ++cnt;
                // L on small primes: -1 sink (partner prime), -2 not a vertex, else index of lpf
                for (size_t i = 0; i < cnt; ++i) {
                    u32 q = small[i];
                    if (N % q == 0 || N - q < 3) { L[i] = -2; continue; }
                    u32 s = spf_odd(N - q);
                    L[i] = s == 0 ? -1 : idx[s];
                    state[i] = 0;
                }
                // cycles of the functional graph i -> L[i] (L[i] is a small prime index, < cnt)
                for (size_t i = 0; i < cnt; ++i) {
                    if (L[i] < 0 || state[i] != 0) continue;
                    // walk, marking with 1 (on current path)
                    int j = (int)i;
                    while (j >= 0 && state[j] == 0) { state[j] = 1; j = L[j]; }
                    if (j >= 0 && state[j] == 1) {
                        // found a new cycle containing j
                        ++cyc; ++srch;
                        if (!reaches_pair(N, small[j], seen)) {
                            std::vector<u64> s(seen); std::sort(s.begin(), s.end());
                            mine.push_back({N, s});
                        }
                    }
                    // mark path as done
                    j = (int)i;
                    while (j >= 0 && state[j] == 1) { state[j] = 2; j = L[j]; }
                }
            }
        }
#pragma omp critical
        { found.insert(found.end(), mine.begin(), mine.end()); cycles_total += cyc; searches_total += srch; }
    }
    std::sort(found.begin(), found.end());
    printf("LIMIT %llu: even N from 8; least-factor cycles examined %llu\n", (unsigned long long)LIMIT, (unsigned long long)cycles_total);
    u64 last = 0; int distinctN = 0;
    for (auto &x : found) if (x.first != last) { ++distinctN; last = x.first; }
    printf("targets with a closed set containing no prime pair: %d\n", distinctN);
    for (auto &x : found) {
        printf("N=%llu closed set from a bad cycle (size %zu):", (unsigned long long)x.first, x.second.size());
        for (size_t i = 0; i < x.second.size() && i < 40; ++i) printf(" %llu", (unsigned long long)x.second[i]);
        if (x.second.size() > 40) printf(" ...");
        printf("\n");
    }
    fprintf(stderr, "total %.1fs\n", omp_get_wtime() - t0);
    return 0;
}
