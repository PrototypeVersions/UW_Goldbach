"""Table-driven arithmetic in GF(q) for any prime power q = p^k (small q).

Elements are integers 0..q-1, read as polynomials over F_p of degree < k in
base p.  Addition, multiplication, negation, inverse and the quadratic
character are lookup tables, so polynomial evaluation over all of GF(q) is
vectorised with numpy fancy indexing.
"""

from __future__ import annotations

import itertools

import numpy as np


def factor_prime_power(q):
    for p in range(2, q + 1):
        if q % p == 0:
            k, m = 0, q
            while m % p == 0:
                m //= p
                k += 1
            assert m == 1, "not a prime power"
            return p, k


def polymulmod(a, b, mod, p):
    """a, b: coefficient lists (low first) over F_p; mod: monic, low first."""
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] = (out[i + j] + x * y) % p
    k = len(mod) - 1
    for d in range(len(out) - 1, k - 1, -1):
        c = out[d]
        if c:
            for j in range(k + 1):
                out[d - k + j] = (out[d - k + j] - c * mod[j]) % p
    return (out + [0] * k)[:k]


def find_irreducible(p, k):
    """A monic irreducible polynomial of degree k over F_p (low first)."""
    if k == 1:
        return [0, 1]
    for coeffs in itertools.product(range(p), repeat=k):
        f = list(coeffs) + [1]
        if f[0] == 0:
            continue
        # irreducible iff no factor of degree <= k/2: brute force over monic g
        ok = True
        for d in range(1, k // 2 + 1):
            for gc in itertools.product(range(p), repeat=d):
                g = list(gc) + [1]
                # polynomial remainder of f by g over F_p
                r = f[:]
                for i in range(len(r) - 1, d - 1, -1):
                    c = r[i]
                    if c:
                        for j in range(d + 1):
                            r[i - d + j] = (r[i - d + j] - c * g[j]) % p
                if not any(r[:d]):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            return f
    raise ValueError


class GF:
    def __init__(self, q: int):
        self.q = q
        self.p, self.k = factor_prime_power(q)
        p, k = self.p, self.k
        digits = np.array([[(e // p ** i) % p for i in range(k)] for e in range(q)])
        w = p ** np.arange(k)
        self.add = ((digits[:, None, :] + digits[None, :, :]) % p) @ w
        self.neg = ((-digits) % p) @ w
        mod = find_irreducible(p, k)
        mul = np.zeros((q, q), dtype=np.int64)
        polys = [list(d) for d in digits]
        for a in range(q):
            for b in range(a, q):
                c = polymulmod(polys[a], polys[b], mod, p) if k > 1 else [(a * b) % p]
                v = sum(int(x) * p ** i for i, x in enumerate(c))
                mul[a, b] = mul[b, a] = v
        self.mul = mul
        self.sub = self.add[:, self.neg]          # sub[a, b] = a - b
        self.one = 1
        inv = np.zeros(q, dtype=np.int64)
        for a in range(1, q):
            inv[a] = int(np.nonzero(mul[a] == 1)[0][0])
        self.inv = inv
        # quadratic character via squares
        squares = set(int(mul[a, a]) for a in range(1, q))
        self.chi = np.array([0] + [1 if a in squares else -1 for a in range(1, q)])
        self.elements = np.arange(q)

    def const(self, n: int) -> int:
        """The image of the integer n in GF(q)."""
        return n % self.p

    def poly_eval_all(self, coeffs):
        """Evaluate sum coeffs[i] x^i at every x in GF(q); coeffs are field elements."""
        x = self.elements
        val = np.zeros(self.q, dtype=np.int64)
        for c in reversed(coeffs):           # Horner
            val = self.add[self.mul[val, x], c]
        return val
