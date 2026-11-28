"""Polynomial Goldbach over GF(q) for any odd prime power q and degree n:
which monic F of degree n are NOT a sum G + H with G monic irreducible of
degree n and H monic irreducible of degree 1..n-1 ("loose"), or of degree
exactly n-1 ("strict", Bender's convention)?

Irreducibility tables come from a sieve over products of monic polynomials.

Run:  python3 -I code/poly_survey.py
"""
import itertools
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf import GF  # noqa: E402
from cubic_theorem import name  # noqa: E402


def monic_coeffs(K, d):
    """All monic polynomials of degree d: array (q^d, d) of non-leading coefficients, low first."""
    q = K.q
    idx = np.arange(q ** d)
    return np.stack([(idx // q ** i) % q for i in range(d)], axis=1) if d else np.zeros((1, 0), dtype=np.int64)


def encode(K, C):
    q = K.q
    return (C * (q ** np.arange(C.shape[1]))).sum(axis=1) if C.shape[1] else np.zeros(len(C), dtype=np.int64)


def multiply_all(K, A, B):
    """Products of every row of A (monic deg a) with every row of B (monic deg b):
    returns non-leading coefficient arrays of the monic products, shape (|A|*|B|, a+b)."""
    a, b = A.shape[1], B.shape[1]
    Af = np.concatenate([A, np.ones((len(A), 1), dtype=np.int64)], axis=1)
    Bf = np.concatenate([B, np.ones((len(B), 1), dtype=np.int64)], axis=1)
    out = np.zeros((len(A), len(B), a + b + 1), dtype=np.int64)
    for i in range(a + 1):
        for j in range(b + 1):
            out[:, :, i + j] = K.add[out[:, :, i + j], K.mul[Af[:, None, i], Bf[None, :, j]]]
    return out.reshape(-1, a + b + 1)[:, : a + b]


def irreducible_tables(K, n):
    irr = {}
    for d in range(1, n + 1):
        reducible = np.zeros(K.q ** d, dtype=bool)
        for e in range(1, d // 2 + 1):
            P = multiply_all(K, monic_coeffs(K, e), monic_coeffs(K, d - e))
            reducible[encode(K, P)] = True
        irr[d] = ~reducible
    return irr


def survey(q, n):
    K = GF(q)
    irr = irreducible_tables(K, n)
    Fs = monic_coeffs(K, n)                 # all targets
    loose = np.zeros(len(Fs), dtype=np.int64)
    strict = np.zeros(len(Fs), dtype=np.int64)
    for d in range(1, n):
        Hs = monic_coeffs(K, d)[irr[d]]
        for H in Hs:
            Hf = np.concatenate([H, [1]])
            G = Fs.copy()
            G[:, : d + 1] = K.sub[G[:, : d + 1], Hf[None, :]]
            ok = irr[n][encode(K, G)]
            loose += ok
            if d == n - 1:
                strict += ok
    bad_loose = [name(K, list(Fs[i])) for i in np.nonzero(loose == 0)[0]]
    bad_strict = [name(K, list(Fs[i])) for i in np.nonzero(strict == 0)[0]]
    return len(Fs), bad_loose, bad_strict, int(loose.min()), int(strict.min())


if __name__ == "__main__":
    plan = [(q, 4) for q in (3, 5, 7, 9, 11, 13, 17, 19)] + [(q, 5) for q in (3, 5, 7, 9)] + [(3, 6), (5, 6), (3, 7), (3, 8)]
    for q, n in plan:
        t0 = time.time()
        T, bl, bs, ml, ms = survey(q, n)
        print(f"q={q:2d} n={n}: targets {T:8d}; loose exceptions {len(bl)}; strict exceptions {len(bs)}; "
              f"min reps loose {ml}, strict {ms}  ({time.time()-t0:.0f}s)", flush=True)
        if bl:
            print("    loose:", bl)
        if bs and len(bs) <= 12:
            print("    strict:", bs)
