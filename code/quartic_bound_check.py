"""Numerical check of the one-parameter bound used for quartics above the
threshold.  For F = t^4 + t^3 + f2 t^2 + f1 t + f0 and admissible B,
  N_B = #{C : chi(C) = chi(B^2 - 4C) = -1 and C - f0 not a value of x^3 + (f2-B)x^2 + f1 x}
should satisfy
  N_B >= (q - 33 sqrt q - 12)/12   (p != 3),
  N_B >= (q - 30 sqrt q - 7)/12    (p = 3, general family),
  N_B >= (2q - 11 sqrt q - 3)/12   (p = 3, special family f1 = f0 = 0, chi(f2 - B) = -1),
where a = f2 - B and the side conditions are those of Lemma Q2 in
polynomial_goldbach.md.  Also checks small fields, where the bounds are
negative but the inequalities must still hold.

Run:  python3 -I code/quartic_bound_check.py
"""
import math, os, random, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf import GF


def disc_cubic(K, a, b, c):
    """Discriminant of x^3 + a x^2 + b x + c."""
    m, ad, sb = K.mul, K.add, K.sub
    def k(n):
        return K.const(n % K.p)
    a2, b2 = m[a, a], m[b, b]
    t1 = m[a2, b2]
    t2 = m[k(4), m[b2, b]]
    t3 = m[k(4), m[m[a2, a], c]]
    t4 = m[k(27), m[c, c]]
    t5 = m[k(18), m[m[a, b], c]]
    return ad[sb[sb[sb[t1, t2], t3], t4], t5]


def N_B(K, f2, f1, f0, B, x, sq, cube):
    a = K.sub[f2, B]
    vals = K.add[K.add[cube, K.mul[a, sq]], K.mul[f1, x]]
    V = np.zeros(K.q, dtype=bool); V[vals] = True
    C = x
    ok = (K.chi[C] == -1) & (K.chi[K.sub[K.mul[B, B], K.mul[K.const(4), C]]] == -1) & ~V[K.sub[C, f0]]
    return int(ok.sum())


def sqfree(K, a, b, c):
    return disc_cubic(K, a, b, c) != 0


def check(q, samples, seed=1):
    """Compare N_B with the bound of Lemma Q2 for every admissible B."""
    K = GF(q)
    x = K.elements; sq = K.mul[x, x]; cube = K.mul[sq, x]
    rng = random.Random(seed)
    worst = math.inf; count = 0
    quarter = K.inv[K.const(4)]
    targets = [(rng.randrange(q), rng.randrange(q), rng.randrange(q)) for _ in range(samples)]
    targets += [(rng.randrange(q), 0, 0) for _ in range(samples // 2)]          # special family
    for f2, f1, f0 in targets:
        special = f1 == 0 and f0 == 0
        for B in range(1, q):
            a = K.sub[f2, B]
            c2 = K.sub[f0, K.mul[K.mul[B, B], quarter]]      # f0 - B^2/4
            if K.p != 3:
                # Lemma Q2(a): a^2 != 3 f1, and P+f0 or P+f0-B^2/4 squarefree
                if K.mul[a, a] == K.mul[K.const(3), f1]:
                    continue
                if not (sqfree(K, a, f1, f0) or sqfree(K, a, f1, c2)):
                    continue
                bound = (q - 33 * math.sqrt(q) - 12) / 12
            elif special:
                # Lemma Q2(c): f1 = f0 = 0, chi(a) = -1
                if K.chi[a] != -1:
                    continue
                bound = (2 * q - 11 * math.sqrt(q) - 3) / 12
            else:
                # Lemma Q2(b): a != 0, both cubics squarefree
                if a == 0 or not sqfree(K, a, f1, f0) or not sqfree(K, a, f1, c2):
                    continue
                bound = (q - 30 * math.sqrt(q) - 7) / 12
            n = N_B(K, f2, f1, f0, B, x, sq, cube)
            worst = min(worst, n - bound); count += 1
    return count, worst


if __name__ == "__main__":
    for q, s in [(5, 40), (7, 40), (9, 40), (11, 40), (13, 40), (25, 30), (27, 30), (81, 20),
                 (243, 10), (1151, 12), (1153, 12), (1163, 8), (2187, 6)]:
        c, w = check(q, s)
        print(f"q={q}: {c} (target, B) pairs; smallest N_B - bound = {w:.1f}", flush=True)


def identity_check(q, trials=200, seed=2):
    """Check the exact identity behind Lemma Q2:
    N_B = sum_y w(y) + (1/3) sum_x w(P(x)) (chi(delta(x)) - 2)
          - (1/3) sum_{P'(x)=0} w(P(x)) + (1/3) sum_{n(y)=2} w(y),
    with w(y) = (1/4)(1 - chi(y+f0))(1 - chi(B^2 - 4f0 - 4y)), B != 0."""
    from fractions import Fraction as Fr
    K = GF(q); rng = random.Random(seed)
    x = K.elements; sq = K.mul[x, x]; cube = K.mul[sq, x]
    four = K.const(4); three = K.const(3); two = K.const(2)
    for _ in range(trials):
        f2, f1, f0 = (rng.randrange(q) for _ in range(3))
        B = rng.randrange(1, q)
        a = K.sub[f2, B]
        P = K.add[K.add[cube, K.mul[a, sq]], K.mul[f1, x]]
        n = np.bincount(P, minlength=q)
        def w(y):
            C = K.add[y, f0]; D = K.sub[K.mul[B, B], K.mul[four, C]]
            return Fr((1 - int(K.chi[C])) * (1 - int(K.chi[D])), 4)
        # delta(x) = (x+a)^2 - 4(x^2 + a x + f1)
        delta = K.sub[K.mul[K.add[x, a], K.add[x, a]], K.mul[four, K.add[K.add[sq, K.mul[a, x]], f1]]]
        dP = K.add[K.add[K.mul[three, sq], K.mul[K.mul[two, a], x]], f1]
        rhs = sum(w(y) for y in range(q))
        rhs += Fr(1, 3) * sum(w(int(P[i])) * (int(K.chi[delta[i]]) - 2) for i in range(q))
        rhs -= Fr(1, 3) * sum(w(int(P[i])) for i in range(q) if dP[i] == 0)
        rhs += Fr(1, 3) * sum(w(y) for y in range(q) if n[y] == 2)
        lhs = N_B(K, f2, f1, f0, B, x, sq, cube)
        assert lhs == rhs, (q, f2, f1, f0, B, lhs, rhs)
    return trials


if __name__ == "__main__":
    for q in (3, 5, 7, 9, 11, 13, 25, 27, 49, 81):
        print(f"identity check q={q}: {identity_check(q)} random (target, B) pairs, all exact")
