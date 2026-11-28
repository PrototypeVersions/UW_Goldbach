// Strict Goldbach for monic quartics over GF(q), q odd: F = G + H with G monic
// irreducible of degree 4 and H monic irreducible of degree 3.
//
// Every monic quartic is a translate t -> t + beta of exactly one quartic with
// t^3-coefficient 1 (p != 2), and translation preserves the problem, so it is
// enough to treat F = t^4 + t^3 + f2 t^2 + f1 t + f0.
//
// Fast pass (the construction used in the proof):
//   H = t^3 + (f2 - B) t^2 + f1 t + (f0 - C),  G = F - H = t^4 + B t^2 + C.
//   G is irreducible iff chi(B^2 - 4C) = chi(C) = -1.
//   H is irreducible iff it has no root, i.e. C - f0 is not a value of
//   x^3 + (f2 - B) x^2 + f1 x.
// For fixed (f2, f1, B) the set of f0 for which NO admissible C exists is
//   Bad = intersection over admissible C of (C - V),  V = value set,
// computed by successive filtering.  Survivors try further B; anything left
// gets a full search over all irreducible cubic H with a complete quartic
// irreducibility test.
//
// Build: g++ -O3 -march=native -fopenmp -o quartic_scan quartic_scan.cpp
// Run:   ./quartic_scan q [q ...]

#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <omp.h>

struct Field {
    int q, p, k;
    std::vector<uint16_t> add, mul, neg, sub;
    std::vector<int8_t> chi;
    int A(int a, int b) const { return add[a * q + b]; }
    int M(int a, int b) const { return mul[a * q + b]; }
    int S(int a, int b) const { return sub[a * q + b]; }
};

static std::vector<int> polmulmod(const std::vector<int> &a, const std::vector<int> &b, const std::vector<int> &mod, int p) {
    std::vector<int> out(a.size() + b.size() - 1, 0);
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j) out[i + j] = (out[i + j] + a[i] * b[j]) % p;
    int k = mod.size() - 1;
    for (int d = (int)out.size() - 1; d >= k; --d) {
        int c = out[d];
        if (c) for (int j = 0; j <= k; ++j) out[d - k + j] = ((out[d - k + j] - c * mod[j]) % p + p) % p;
    }
    out.resize(k, 0);
    return out;
}

static bool irreducible_Fp(const std::vector<int> &f, int p) {  // monic, low first
    int k = f.size() - 1;
    for (int d = 1; d <= k / 2; ++d) {
        int cnt = 1;
        for (int i = 0; i < d; ++i) cnt *= p;
        for (int g = 0; g < cnt; ++g) {
            std::vector<int> gc(d + 1);
            int x = g;
            for (int i = 0; i < d; ++i) { gc[i] = x % p; x /= p; }
            gc[d] = 1;
            std::vector<int> r = f;
            for (int i = k; i >= d; --i) {
                int c = r[i];
                if (c) for (int j = 0; j <= d; ++j) r[i - d + j] = ((r[i - d + j] - c * gc[j]) % p + p) % p;
            }
            bool zero = true;
            for (int i = 0; i < d; ++i) if (r[i]) { zero = false; break; }
            if (zero) return false;
        }
    }
    return true;
}

static Field make_field(int q) {
    Field F; F.q = q;
    int p = 2; while (q % p) ++p;
    int k = 0, m = q; while (m % p == 0) { m /= p; ++k; }
    if (m != 1) { fprintf(stderr, "%d is not a prime power\n", q); exit(1); }
    F.p = p; F.k = k;
    std::vector<int> mod(k + 1, 0);
    if (k == 1) { mod = {0, 1}; }
    else {
        int cnt = 1; for (int i = 0; i < k; ++i) cnt *= p;
        for (int g = 0; g < cnt; ++g) {
            int x = g; for (int i = 0; i < k; ++i) { mod[i] = x % p; x /= p; }
            mod[k] = 1;
            if (mod[0] && irreducible_Fp(mod, p)) break;
        }
    }
    std::vector<std::vector<int>> dig(q, std::vector<int>(k));
    for (int e = 0; e < q; ++e) { int x = e; for (int i = 0; i < k; ++i) { dig[e][i] = x % p; x /= p; } }
    auto enc = [&](const std::vector<int> &d) { int v = 0, w = 1; for (int i = 0; i < k; ++i) { v += d[i] * w; w *= p; } return v; };
    F.add.assign((size_t)q * q, 0); F.mul.assign((size_t)q * q, 0); F.sub.assign((size_t)q * q, 0);
    F.neg.assign(q, 0); F.chi.assign(q, 0);
    for (int a = 0; a < q; ++a) {
        std::vector<int> d(k);
        for (int i = 0; i < k; ++i) d[i] = (p - dig[a][i]) % p;
        F.neg[a] = enc(d);
        for (int b = 0; b < q; ++b) {
            for (int i = 0; i < k; ++i) d[i] = (dig[a][i] + dig[b][i]) % p;
            F.add[a * q + b] = enc(d);
        }
    }
    for (int a = 0; a < q; ++a)
        for (int b = a; b < q; ++b) {
            int v;
            if (k == 1) v = (a * b) % p;
            else v = enc(polmulmod(dig[a], dig[b], mod, p));
            F.mul[a * q + b] = F.mul[b * q + a] = v;
        }
    for (int a = 0; a < q; ++a) for (int b = 0; b < q; ++b) F.sub[a * q + b] = F.add[a * q + F.neg[b]];
    for (int a = 1; a < q; ++a) F.chi[a] = -1;
    for (int a = 1; a < q; ++a) F.chi[F.mul[a * q + a]] = 1;
    return F;
}

// evaluate monic polynomial with low-first coefficients c (deg = c.size()) at x
static inline int ev(const Field &K, const int *c, int deg, int x) {
    int v = 1;
    for (int i = deg - 1; i >= 0; --i) v = K.A(K.M(v, x), c[i]);
    return v;
}

static bool has_root(const Field &K, const int *c, int deg) {
    for (int x = 0; x < K.q; ++x) if (ev(K, c, deg, x) == 0) return true;
    return false;
}

// is monic quartic g (low first, 4 coeffs) irreducible?  no root and no monic quadratic factor
static bool quartic_irreducible(const Field &K, const int *g) {
    if (has_root(K, g, 4)) return false;
    int q = K.q;
    for (int u = 0; u < q; ++u)
        for (int v = 0; v < q; ++v) {
            // skip reducible quadratics (they would give roots)
            int disc = K.S(K.M(u, u), K.M(K.A(K.A(1 % K.p, 1 % K.p), K.A(1 % K.p, 1 % K.p)), v));
            if (K.chi[disc] != -1) continue;
            // divide g by x^2 + u x + v
            int r[5] = {g[0], g[1], g[2], g[3], 1};
            for (int i = 4; i >= 2; --i) {
                int c = r[i];
                if (c) { r[i - 1] = K.S(r[i - 1], K.M(c, u)); r[i - 2] = K.S(r[i - 2], K.M(c, v)); r[i] = 0; }
            }
            if (r[0] == 0 && r[1] == 0) return false;
        }
    return true;
}

int main(int argc, char **argv) {
    for (int ai = 1; ai < argc; ++ai) {
        int q = atoi(argv[ai]);
        double t0 = omp_get_wtime();
        Field K = make_field(q);
        int one = 1 % K.p, four = 4 % K.p;
        long long need_other_B = 0, need_full = 0;
        std::vector<std::vector<int>> exceptions;
        // admissible C for each B
        std::vector<std::vector<int>> W(q);
        for (int B = 0; B < q; ++B)
            for (int C = 0; C < q; ++C)
                if (K.chi[C] == -1 && K.chi[K.S(K.M(B, B), K.M(four, C))] == -1) W[B].push_back(C);
#pragma omp parallel
        {
            std::vector<char> V(q);
            std::vector<int> L, L2;
            long long nb = 0, nf = 0;
            std::vector<std::vector<int>> exc;
#pragma omp for schedule(dynamic, 1)
            for (int f2 = 0; f2 < q; ++f2)
                for (int f1 = 0; f1 < q; ++f1) {
                    std::vector<int> pending;  // f0 not yet solved
                    bool first = true;
                    for (int B = 1; B < q && (first || !pending.empty()); ++B) {
                        int a = K.S(f2, B);
                        std::fill(V.begin(), V.end(), 0);
                        for (int x = 0; x < q; ++x) {
                            int c[3] = {0, f1, a};
                            V[ev(K, c, 3, x)] = 1;
                        }
                        // candidates: f0 still bad for this B
                        if (first) { L.resize(q); for (int i = 0; i < q; ++i) L[i] = i; }
                        else L = pending;
                        for (int C : W[B]) {
                            L2.clear();
                            for (int f0 : L) if (V[K.S(C, f0)]) L2.push_back(f0);
                            L.swap(L2);
                            if (L.empty()) break;
                        }
                        if (!first) nb += (long long)(pending.size() - L.size());
                        pending = L;
                        first = false;
                    }
                    for (int f0 : pending) {
                        ++nf;
                        // full search: all monic irreducible cubic H
                        int Fc[4] = {f0, f1, f2, one};
                        bool found = false;
                        for (int h2 = 0; h2 < q && !found; ++h2)
                            for (int h1 = 0; h1 < q && !found; ++h1)
                                for (int h0 = 0; h0 < q && !found; ++h0) {
                                    int Hc[3] = {h0, h1, h2};
                                    if (has_root(K, Hc, 3)) continue;
                                    int G[4] = {K.S(Fc[0], h0), K.S(Fc[1], h1), K.S(Fc[2], h2), K.S(Fc[3], one)};
                                    if (quartic_irreducible(K, G)) found = true;
                                }
                        if (!found) exc.push_back({f0, f1, f2});
                    }
                }
#pragma omp critical
            { need_other_B += nb; need_full += nf; exceptions.insert(exceptions.end(), exc.begin(), exc.end()); }
        }
        std::sort(exceptions.begin(), exceptions.end());
        printf("q=%d (p=%d): normalised targets %lld; solved by B=1 for all but %lld; full search needed %lld; exceptions %zu",
               q, K.p, (long long)q * q * q, need_other_B + need_full, need_full, exceptions.size());
        for (auto &e : exceptions) printf(" [t^4+t^3+%d t^2+%d t+%d]", e[2], e[1], e[0]);
        printf("  (%.1fs)\n", omp_get_wtime() - t0);
        fflush(stdout);
    }
    return 0;
}
