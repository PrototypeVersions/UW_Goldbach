// Smallest-factor-first walk with backtracking (the rule proposed at the end of
// the GPT chat), run from the least odd prime b with b ∤ N, for every even N in
// [8, LIMIT].
//
//   At a prime p test N - p.  If it is prime, stop: (p, N - p) is a Goldbach row.
//   Otherwise try the distinct prime factors of N - p in increasing order.
//   A prime already visited in this arch is skipped.  When a branch has no
//   untried factor, back up to the most recent untried choice (depth-first).
//   The search "exhausts" when the stack empties: the visited set is then closed
//   (every complement composite, every factor already visited).
//
// Table: smallest prime factor of every odd m <= LIMIT, stored as uint16 at
// index m>>1, with 0 meaning "m is prime" (every odd composite m <= 2^32 has a
// prime factor < 65536).
//
// Build:  g++ -O3 -march=native -fopenmp -o backtrack_scan backtrack_scan.cpp
// Run:    ./backtrack_scan LIMIT  [report_every]
//
// Output: per-category counts, the exhausted targets with their closed sets,
// and the largest number of distinct primes any single search visited.

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <cmath>
#include <omp.h>

typedef uint64_t u64;
typedef uint32_t u32;

static uint16_t *SPF;  // index m>>1 for odd m
static u64 LIMIT;

static inline u32 spf_odd(u64 m) {  // m odd, m >= 3; returns smallest prime factor
    uint16_t s = SPF[m >> 1];
    return s ? s : (u32)0;  // 0 => prime
}

static void build_table() {
    u64 n = (LIMIT >> 1) + 1;
    SPF = (uint16_t *)calloc(n, sizeof(uint16_t));
    if (!SPF) { fprintf(stderr, "allocation failed\n"); exit(1); }
    u32 root = (u32)std::sqrt((double)LIMIT) + 2;
    // small odd primes up to root by simple sieve
    std::vector<char> comp(root + 1, 0);
    std::vector<u32> ps;
    for (u32 i = 3; i <= root; i += 2) {
        if (!comp[i]) { ps.push_back(i); for (u64 j = (u64)i * i; j <= root; j += 2 * i) comp[j] = 1; }
    }
    const u64 BLOCK = 1ull << 22;  // odd numbers per block
    u64 nblocks = (n + BLOCK - 1) / BLOCK;
#pragma omp parallel for schedule(dynamic, 1)
    for (u64 blk = 0; blk < nblocks; ++blk) {
        u64 i0 = blk * BLOCK, i1 = std::min(n, i0 + BLOCK);  // indices
        u64 lo = 2 * i0 + 1, hi = 2 * (i1 - 1) + 1;              // odd numbers lo..hi
        for (u32 p : ps) {
            u64 pp = (u64)p * p;
            if (pp > hi) break;
            u64 start = std::max(pp, ((lo + p - 1) / p) * p);
            if ((start & 1) == 0) start += p;
            for (u64 m = start; m <= hi; m += 2ull * p) {
                uint16_t &s = SPF[m >> 1];
                if (s == 0) s = (uint16_t)p;
            }
        }
    }
    SPF[0] = 1;  // m = 1 is not prime
}

// distinct prime factors of odd m > 1, increasing
static inline int factors(u64 m, u64 *out) {
    int k = 0;
    while (m > 1) {
        u32 s = spf_odd(m);
        u64 q = s ? s : m;
        out[k++] = q;
        while (m % q == 0) m /= q;
    }
    return k;
}

struct Frame { u64 p; u64 f[16]; int nf, next; };

enum Outcome { LEAST_PATH = 0, BACKTRACK = 1, EXHAUSTED = 2 };

// Returns outcome; fills visited (in discovery order).
static Outcome search(u64 N, u64 seed, std::vector<u64> &visited, int &maxdepth) {
    visited.clear();
    std::vector<Frame> st;
    st.reserve(64);
    visited.push_back(seed);
    bool deviated = false;  // took something other than the least factor, or backed up
    auto push = [&](u64 p) -> bool {  // returns true if p is a sink
        u64 m = N - p;
        if (m >= 3 && spf_odd(m) == 0) return true;
        Frame fr; fr.p = p; fr.nf = factors(m, fr.f); fr.next = 0;
        st.push_back(fr);
        return false;
    };
    if (push(seed)) { maxdepth = 0; return LEAST_PATH; }
    maxdepth = 1;
    while (!st.empty()) {
        Frame &top = st.back();
        if (top.next >= top.nf) { st.pop_back(); deviated = true; continue; }
        u64 q = top.f[top.next++];
        if (top.next > 1) deviated = true;
        if (std::find(visited.begin(), visited.end(), q) != visited.end()) { deviated = true; continue; }
        visited.push_back(q);
        if (push(q)) return deviated ? BACKTRACK : LEAST_PATH;
        if ((int)st.size() > maxdepth) maxdepth = (int)st.size();
    }
    return EXHAUSTED;
}

int main(int argc, char **argv) {
    LIMIT = argc > 1 ? strtoull(argv[1], 0, 10) : 1000000ull;
    u64 report = argc > 2 ? strtoull(argv[2], 0, 10) : 0;
    if (LIMIT > 4294967295ull) { fprintf(stderr, "LIMIT must be < 2^32\n"); return 1; }
    double t0 = omp_get_wtime();
    build_table();
    fprintf(stderr, "table built in %.1fs\n", omp_get_wtime() - t0);

    u64 cnt[3] = {0, 0, 0};
    u64 maxvis = 0, maxvisN = 0;
    std::vector<std::pair<u64, std::vector<u64>>> fails;
    const u64 CHUNK = 1ull << 20;
    u64 nchunks = (LIMIT - 8) / CHUNK + 1;
#pragma omp parallel
    {
        u64 c[3] = {0, 0, 0}, mv = 0, mvN = 0;
        std::vector<u64> vis;
        std::vector<std::pair<u64, std::vector<u64>>> f;
#pragma omp for schedule(dynamic, 1)
        for (u64 ch = 0; ch < nchunks; ++ch) {
            u64 a = 8 + ch * CHUNK, b = std::min(LIMIT, a + CHUNK - 1);
            if (a & 1) ++a;
            for (u64 N = a; N <= b; N += 2) {
                u64 seed = 3;
                while (N % seed == 0) { seed += 2; while (spf_odd(seed) != 0) seed += 2; }
                int md;
                Outcome o = search(N, seed, vis, md);
                c[o]++;
                if (vis.size() > mv) { mv = vis.size(); mvN = N; }
                if (o == EXHAUSTED) { std::vector<u64> s(vis); std::sort(s.begin(), s.end()); f.push_back({N, s}); }
            }
            if (report && omp_get_thread_num() == 0 && (ch % 256) == 0)
                fprintf(stderr, "  chunk %llu/%llu  %.0fs\n", (unsigned long long)ch, (unsigned long long)nchunks, omp_get_wtime() - t0);
        }
#pragma omp critical
        {
            for (int i = 0; i < 3; ++i) cnt[i] += c[i];
            if (mv > maxvis) { maxvis = mv; maxvisN = mvN; }
            fails.insert(fails.end(), f.begin(), f.end());
        }
    }
    std::sort(fails.begin(), fails.end());
    printf("LIMIT %llu  (even N from 8)\n", (unsigned long long)LIMIT);
    printf("least-factor path succeeds        %llu\n", (unsigned long long)cnt[LEAST_PATH]);
    printf("needs backtracking, succeeds      %llu\n", (unsigned long long)cnt[BACKTRACK]);
    printf("exhausted (closed set, no pair)   %llu\n", (unsigned long long)cnt[EXHAUSTED]);
    printf("most distinct primes in one search %llu at N=%llu\n", (unsigned long long)maxvis, (unsigned long long)maxvisN);
    for (auto &x : fails) {
        printf("EXHAUSTED N=%llu size=%zu :", (unsigned long long)x.first, x.second.size());
        for (u64 q : x.second) printf(" %llu", (unsigned long long)q);
        printf("\n");
    }
    fprintf(stderr, "total %.1fs\n", omp_get_wtime() - t0);
    return 0;
}
