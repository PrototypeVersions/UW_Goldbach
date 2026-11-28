"""Goldbach for monic cubics over every odd finite field: the computational part,
plus numerical checks of the inequality used for large q.

Setting: F monic of degree 3 over GF(q), q odd.  A representation is
F = G + H with G monic irreducible of degree 3 and H monic irreducible of
degree 1 or 2.  A cubic is irreducible iff it has no root in GF(q).

  * Linear H = t + a works iff a is not a value of P(x) = F(x) - x, so some
    linear H works iff P is not a permutation of GF(q).
  * Quadratic H = t^2 + u t + v (irreducible iff chi(u^2 - 4v) = -1) works iff
    v is not a value of W_u(x) = F(x) - x^2 - u x.

Part 1 checks every monic cubic for every odd q < 83 with p != 3, and for
q = 3, 9, 27.  The large-q argument in polynomial_goldbach.md covers the rest.
Part 2 checks the explicit lower bound S_u >= (q - 8 sqrt q - 10)/6
(p != 3) and S_u >= (q - 7 sqrt q - 6)/6 (p = 3) on random targets.

Run:  python3 -I code/cubic_theorem.py
"""

import math
import os
import random
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf import GF  # noqa: E402


def prime_powers_odd(lo, hi):
    out = []
    for q in range(lo, hi):
        if q % 2 == 0:
            continue
        p = next(d for d in range(2, q + 1) if q % d == 0)
        m = q
        while m % p == 0:
            m //= p
        if m == 1:
            out.append(q)
    return out


def name(K, coeffs):
    """Readable name for a monic poly given low-first coefficients (field elements)."""
    def el(a):
        if K.k == 1:
            return str(int(a))
        digs = [(int(a) // K.p ** i) % K.p for i in range(K.k)]
        return "(" + "+".join(f"{d}w^{i}" if i else str(d) for i, d in enumerate(digs) if d) + ")" if a else "0"
    n = len(coeffs)
    terms = [f"t^{n}"]
    for i in range(n - 1, -1, -1):
        c = coeffs[i]
        if c:
            mon = "" if i == 0 else ("t" if i == 1 else f"t^{i}")
            terms.append((el(c) if (c != 1 or i == 0) else "") + mon)
    return " + ".join(terms)


def survey_q(q):
    K = GF(q)
    x = K.elements
    sq = K.mul[x, x]
    cube = K.mul[sq, x]
    four = K.const(4)
    pp_targets = []
    exceptions = []
    linear_ok = 0
    for f2 in range(q):
        # values of F(x) - x for all (f1, f0), as array (q*q, q)
        base2 = K.add[cube, K.mul[f2, sq]]                     # x^3 + f2 x^2
        for f1 in range(q):
            base1 = K.add[base2, K.mul[f1, x]]                 # + f1 x
            P1 = K.sub[base1, x]                               # minus x
            # values for each f0: add f0
            vals = K.add[P1[None, :], np.arange(q)[:, None]]   # (f0, x)
            srt = np.sort(vals, axis=1)
            is_pp = ~(np.diff(srt, axis=1) == 0).any(axis=1)
            linear_ok += int((~is_pp).sum())
            for f0 in np.nonzero(is_pp)[0]:
                F = [int(f0), f1, f2]
                pp_targets.append(F)
                Fx = K.add[base1, int(f0)]                     # F(x)
                base = K.sub[Fx, sq]                           # F(x) - x^2
                u = x
                W = K.sub[base[None, :], K.mul[u[:, None], x[None, :]]]   # (u, x)
                present = np.zeros((q, q), dtype=bool)
                present[np.repeat(u, q), W.ravel()] = True
                disc = K.sub[sq[u][:, None], K.mul[four, x][None, :]]      # u^2 - 4v, (u, v)
                good = (K.chi[disc] == -1) & ~present
                if not good.any():
                    exceptions.append(name(K, F))
    return {"q": q, "targets": q ** 3, "linear_H_works": linear_ok,
            "F_minus_t_permutation": len(pp_targets), "exceptions": exceptions}


def bound_check(q, samples=40, seed=0):
    K = GF(q)
    x = K.elements
    sq = K.mul[x, x]
    cube = K.mul[sq, x]
    four = K.const(4)
    three = K.const(3)
    rng = random.Random(seed)
    worst_margin = math.inf
    checked = 0
    for _ in range(samples):
        f2, f1, f0 = (rng.randrange(q) for _ in range(3))
        a = K.sub[f2, 1]
        if K.p == 3 and a == 0:
            continue  # handled by linear H in the proof
        Fx = K.add[K.add[K.add[cube, K.mul[f2, sq]], K.mul[f1, x]], f0]
        base = K.sub[Fx, sq]
        for u in range(q):
            b = K.sub[f1, u]
            if K.p != 3:
                if K.mul[three, b] == K.mul[a, a]:
                    continue                                   # degenerate conic
                bound = (q - 8 * math.sqrt(q) - 10) / 6
            else:
                # f = u^2 - 4 P_u(x) must have distinct roots:
                # disc of x^3 + a x^2 + b x + C in char 3 is a^2 b^2 - b^3 - a^3 C
                C = K.sub[f0, K.mul[u, u]]
                ab = K.mul[a, b]
                d = K.sub[K.sub[K.mul[ab, ab], K.mul[K.mul[b, b], b]], K.mul[K.mul[K.mul[a, a], a], C]]
                if d == 0:
                    continue
                bound = (q - 7 * math.sqrt(q) - 6) / 6
            W = K.sub[base, K.mul[u, x]]
            present = np.zeros(q, dtype=bool)
            present[W] = True
            discs = K.sub[sq[u], K.mul[four, x]]
            S = int(((K.chi[discs] == -1) & ~present).sum())
            worst_margin = min(worst_margin, S - bound)
            checked += 1
    return checked, worst_margin


if __name__ == "__main__":
    small = [q for q in prime_powers_odd(3, 83) if q % 3 != 0] + [3, 9, 27]
    total_exc = []
    for q in sorted(small):
        r = survey_q(q)
        print(f"q={q:3d}: targets {r['targets']:7d}, linear H works {r['linear_H_works']:7d}, "
              f"F-t a permutation {r['F_minus_t_permutation']:5d}, exceptions {r['exceptions']}", flush=True)
        total_exc += [(q, e) for e in r["exceptions"]]
    print("ALL EXCEPTIONS:", total_exc)
    print()
    for q in [83, 89, 97, 101, 121, 125, 127, 169, 81, 243]:
        checked, margin = bound_check(q)
        print(f"bound check q={q}: {checked} (target, u) pairs, smallest S_u - bound = {margin:.2f}", flush=True)
