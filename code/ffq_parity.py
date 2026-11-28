"""Parity in the polynomial arch.

1. Independent check (sympy factorisation over F_q) that the polynomial
   counterexamples found by ffq_arch.py really have no monic Goldbach
   representation, and the June walk on the degree-6 example.
2. Pellet's formula: for q odd and squarefree monic f of degree n,
       mu(f) = (-1)^n * chi(disc f),   chi = quadratic character of F_q.
   So the parity of the number of prime factors is an ALGEBRAIC function of
   the coefficients.  Over the integers no such formula is known.
3. Large q at fixed degree: the share of rows with an irreducible partner tends
   to 1/n for every target, and the Liouville bias along the arch shrinks.

Run:  python3 -I code/ffq_parity.py
"""

import json
import os
import random
import sys

import numpy as np
import sympy
from sympy import GF, Poly, symbols

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ffq_arch import FFq, june_walk, arch_rows  # noqa: E402

t = symbols("t")
out = {}


def to_poly(ff, d, i):
    c = ff.full(d, [i])[0]
    return Poly([int(x) for x in reversed(c)], t, modulus=ff.q)


def irreducible_sympy(P):
    return P.is_irreducible


# 1. independent check of the counterexamples over F_3
ff3 = FFq(3, 6)
checks = []
for n, Fs in {3: ["t^3 + 2t + 1", "t^3 + 2t + 2"], 6: ["t^6 + t^4 + t^3 + t^2 + 2t + 2"]}.items():
    for Fname in Fs:
        F = Poly(sympy.sympify(Fname.replace("^", "**").replace("2t", "2*t")), t, modulus=3)
        found = []
        for d in range(1, n):
            for coeffs in np.ndindex(*([3] * d)):
                H = Poly([1] + list(coeffs), t, modulus=3)
                if not H.is_irreducible:
                    continue
                G = F - H
                if G.is_irreducible:
                    found.append(str(H.as_expr()))
        checks.append({"F": Fname, "representations_found_by_sympy": found})
out["sympy_check"] = checks
print(checks)

# the June walk on the degree-6 counterexample, from every possible start
n = 6
Fi = next(i for i in range(3 ** 6) if ff3.name(6, i) == "t^6 + t^4 + t^3 + t^2 + 2t + 2")
rows = arch_rows(ff3, n, Fi)
walks = {}
for H, G, facs in rows:
    seen, sink = june_walk(ff3, n, Fi, H)
    walks[ff3.name(*H)] = {"visited": len(seen), "sink": sink}
out["deg6_walk"] = {
    "rows": len(rows),
    "every_start_cycles_without_pair": all(w["sink"] is None for w in walks.values()),
    "largest_visited_set": max(w["visited"] for w in walks.values()),
    "sample_rows": [(ff3.name(*H), " * ".join(ff3.name(*f) for f in facs)) for H, G, facs in rows[:10]],
}
print(out["deg6_walk"])


# 2. Pellet's formula
def chi(a, q):
    a %= q
    if a == 0:
        return 0
    return 1 if pow(a, (q - 1) // 2, q) == 1 else -1


pellet = {}
for q, nmax in [(3, 5), (5, 4), (7, 4)]:
    ff = FFq(q, nmax)
    agree = total = 0
    for n in range(2, nmax + 1):
        for i in range(q ** n):
            facs = ff.factor(n, i)
            if len(set(facs)) != len(facs):
                continue  # not squarefree
            mu = (-1) ** len(facs)
            P = to_poly(ff, n, i)
            disc = int(sympy.discriminant(P.as_expr(), t)) % q
            total += 1
            agree += mu == (-1) ** n * chi(disc, q)
    pellet[f"q={q}"] = f"{agree}/{total} squarefree monic polynomials of degree 2..{nmax}"
out["pellet"] = pellet
print(pellet)

# 3. Large q at fixed degree n = 4
from ffq_arch import survey  # noqa: E402

large_q = {}
for q in [3, 5, 7, 11, 13]:
    ff = FFq(q, 4)
    n = 4
    c = survey(q, n, ff)
    nrows = sum(len(ff.irreducibles(d)) for d in range(1, n))
    # Liouville bias along the arch for a few random targets
    rng = random.Random(q)
    lam_n = np.array([(-1) ** len(ff.factor(n, i)) for i in range(q ** n)])
    biases = []
    C = ff.coeffs[n]
    w = q ** np.arange(n)
    for _ in range(20):
        Fi = rng.randrange(q ** n)
        s = cnt = 0
        for d in range(1, n):
            for Hi in ff.irreducibles(d):
                cH = ff.full(d, [int(Hi)])[0]
                G = C[Fi].copy()
                G[: d + 1] = (G[: d + 1] - cH) % q
                s += lam_n[int(G @ w)]
                cnt += 1
        biases.append(abs(s) / cnt)
    large_q[q] = {
        "rows_per_target": nrows,
        "min_share_irreducible_partner": float(c.min() / nrows),
        "max_share": float(c.max() / nrows),
        "targets_without_representation": int((c == 0).sum()),
        "mean_abs_liouville_bias": float(np.mean(biases)),
    }
    print(q, large_q[q], flush=True)
out["large_q_n4"] = large_q
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "ffq_parity.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=str)
