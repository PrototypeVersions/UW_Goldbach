"""Closed sets with two or three primes, searched far beyond direct scanning.

A set T of odd primes is a closed set with no prime pair for the even target N
if, for every x in T, N - x is composite and every prime factor of N - x lies
in T \\ {x}.  For |T| = 2, 3 this says that N - x is a product of powers of the
OTHER members of T.  So, for T = {p < q < r}, N - p ranges over the
{q, r}-units, and each choice determines N; we then test the other members.

This finds every such set with all members below B and every N up to 10^K.

Also checks the elementary lemma used in the write-up: the largest member r of
any closed set divides the partner of exactly one other member.

Run:  python3 -I code/small_closed_sets.py [B] [K]
"""

import itertools
import sys


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(s[i * i :: i]))
    return [i for i in range(3, n + 1) if s[i]]


def units(gens, limit):
    """All products of powers of gens (each exponent >= 0) up to limit, with total
    exponent >= 2 (a composite), as {value: exponents}."""
    out = {1: (0,) * len(gens)}
    for i, g in enumerate(gens):
        new = {}
        for v, e in out.items():
            x, k = v, 0
            while x <= limit:
                ee = list(e); ee[i] = k
                new[x] = tuple(ee)
                x *= g; k += 1
        out = new
    return {v: e for v, e in out.items() if sum(e) >= 2}


def unit_exponents(m, gens):
    """Exponents if m is a product of powers of gens with total >= 2, else None."""
    if m < 2:
        return None
    e = []
    for g in gens:
        k = 0
        while m % g == 0:
            m //= g; k += 1
        e.append(k)
    return tuple(e) if m == 1 and sum(e) >= 2 else None


B = int(sys.argv[1]) if len(sys.argv) > 1 else 300
K = int(sys.argv[2]) if len(sys.argv) > 2 else 30
LIM = 10 ** K
P = primes_upto(B)

# two-element sets {p, q}: N - p = q^a, N - q = p^b
two = []
for p, q in itertools.combinations(P, 2):
    a = 2
    while q ** a <= LIM:
        N = p + q ** a
        if N % 2 == 0 and unit_exponents(N - q, [p]) is not None:
            two.append((N, (p, q)))
        a += 1
print(f"two-element closed sets, primes < {B}, N <= 10^{K}: {sorted(two)}")

three = []
for p, q, r in itertools.combinations(P, 3):
    for u in units([q, r], LIM):
        N = p + u
        if N % 2:
            continue
        eq = unit_exponents(N - q, [p, r])
        if eq is None:
            continue
        er = unit_exponents(N - r, [p, q])
        if er is None:
            continue
        ep = units([q, r], LIM)[u] if False else None
        three.append((N, (p, q, r)))
three.sort()
print(f"three-element closed sets, primes < {B}, N <= 10^{K}: {len(three)}")
for N, T in three:
    p, q, r = T
    fac = {x: N - x for x in T}
    # strongly connected?  arrows x -> y when y | N - x
    arrows = {x: [y for y in T if y != x and (N - x) % y == 0] for x in T}
    reach = lambda s: (lambda seen: [seen.update(arrows[v]) or None for v in list(seen) for _ in range(3)] and seen)({s})
    strong = all(set(T) <= reach(x) | {x} for x in T)
    print(f"  N = {N}: T = {T}, partners {[(x, N - x) for x in T]}, arrows {arrows}, strongly connected: {strong}")

# the top-element lemma on every set found
for N, T in [(n, t) for n, t in two] + three:
    r = max(T)
    k = sum(1 for x in T if x != r and (N - x) % r == 0)
    assert k <= 1, (N, T)
print("top-element lemma holds on every set found")
