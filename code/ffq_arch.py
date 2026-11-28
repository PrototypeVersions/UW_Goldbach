"""The prime-pairing arch over F_q[t], q an odd prime.

Polynomial version of the arch.  Fix a monic F of degree n.  A row is
(H, F - H) with H monic irreducible of degree 1..n-1; its partner G = F - H is
monic of degree n.  F has a "Goldbach representation" if some partner G is
irreducible (F = G + H, both monic irreducible).  The June walk goes from H to
the monic irreducible factors of a reducible partner F - H, all of degree < n.
Everything in the June 25 draft carries over: factors have smaller degree,
H | F - H iff H | F, and the set of possible states is finite.

Run:  python3 -I code/ffq_arch.py
"""

from __future__ import annotations

import itertools
import json
import os
import sys
from collections import Counter

import numpy as np


class FFq:
    """Monic polynomials over F_q of degree <= nmax, with factor tables.

    A monic polynomial of degree d is encoded by the integer
    sum_{i<d} c_i q^i of its non-leading coefficients (c_0 = constant term)."""

    def __init__(self, q: int, nmax: int):
        self.q, self.nmax = q, nmax
        # coefficient arrays (q^d, d) of non-leading coefficients, for each degree
        self.coeffs = {}
        for d in range(nmax + 1):
            idx = np.arange(q ** d)
            self.coeffs[d] = np.stack([(idx // q ** i) % q for i in range(d)], axis=1) if d else np.zeros((1, 0), int)
        # factor tables: fac[d][i] = (deg a, index a, index b) with a irreducible of
        # least degree dividing the poly, b = cofactor (monic, degree d - deg a);
        # deg a == d means irreducible
        self.fac = {}
        for d in range(1, nmax + 1):
            fa = np.full((q ** d, 3), -1, dtype=np.int64)
            for e in range(1, d // 2 + 1):
                irr_e = np.nonzero(self.fac[e][:, 0] == e)[0]
                A = self.full(e, irr_e)                         # (k, e+1)
                Bidx = np.arange(q ** (d - e))
                B = self.full(d - e, Bidx)                     # (m, d-e+1)
                prod = np.zeros((len(irr_e), len(Bidx), d + 1), dtype=np.int64)
                for i in range(e + 1):
                    prod[:, :, i:i + d - e + 1] += A[:, None, i:i + 1] * B[None, :, :]
                prod %= q
                enc = (prod[:, :, :d] * (q ** np.arange(d))).sum(axis=2)
                unset = fa[enc, 0] == -1
                ai = np.broadcast_to(irr_e[:, None], enc.shape)
                bi = np.broadcast_to(Bidx[None, :], enc.shape)
                sel = unset
                fa[enc[sel], 0] = e
                fa[enc[sel], 1] = ai[sel]
                fa[enc[sel], 2] = bi[sel]
            irr = fa[:, 0] == -1
            fa[irr, 0] = d
            fa[irr, 1] = np.nonzero(irr)[0]
            fa[irr, 2] = 0
            self.fac[d] = fa

    def full(self, d, idxs):
        """Full coefficient arrays (len, d+1) including the leading 1."""
        c = self.coeffs[d][idxs]
        return np.concatenate([c, np.ones((len(c), 1), dtype=np.int64)], axis=1)

    def is_irreducible(self, d, i):
        return self.fac[d][i, 0] == d

    def factor(self, d, i):
        """Multiset of monic irreducible factors as (degree, index)."""
        out = []
        while d > 0:
            e, a, b = self.fac[d][i]
            out.append((int(e), int(a)))
            d, i = d - int(e), int(b)
        return out

    def irreducibles(self, d):
        return np.nonzero(self.fac[d][:, 0] == d)[0]

    def sub_lower(self, n, Fi, d, Hi):
        """Index of F - H, F monic degree n, H monic degree d < n."""
        q = self.q
        cF = self.coeffs[n][Fi].copy()
        cH = self.full(d, [Hi])[0]
        cF[: d + 1] = (cF[: d + 1] - cH) % q
        return int((cF * q ** np.arange(n)).sum())

    def name(self, d, i):
        c = list(self.full(d, [i])[0])
        terms = []
        for k in range(d, -1, -1):
            a = int(c[k])
            if a == 0:
                continue
            mon = "" if k == 0 else ("t" if k == 1 else f"t^{k}")
            coef = "" if (a == 1 and k > 0) else str(a)
            terms.append(coef + mon if mon else coef)
        return " + ".join(terms)


def arch_rows(ff: FFq, n: int, Fi: int):
    """Rows (H as (deg, idx), partner index) for H monic irreducible, deg 1..n-1, H not dividing F."""
    rows = []
    for d in range(1, n):
        for Hi in ff.irreducibles(d):
            G = ff.sub_lower(n, Fi, d, int(Hi))
            facs = ff.factor(n, G)
            if (d, int(Hi)) in facs:      # H | F - H  <=>  H | F : excluded, as p | N is
                continue
            rows.append(((d, int(Hi)), G, facs))
    return rows


def survey(q: int, n: int, ff: FFq):
    """For every monic F of degree n: number of Goldbach rows (vectorised over F).
    If H | F then H | F - H, which is then reducible, so no exclusion is needed."""
    irr_n = ff.fac[n][:, 0] == n
    C = ff.coeffs[n]
    weights = q ** np.arange(n)
    counts = np.zeros(q ** n, dtype=np.int64)
    for d in range(1, n):
        for Hi in ff.irreducibles(d):
            cH = ff.full(d, [int(Hi)])[0]
            G = C.copy()
            G[:, : d + 1] = (G[:, : d + 1] - cH) % q
            counts += irr_n[G @ weights]
    return counts


def june_walk(ff, n, Fi, start):
    """All-factor search from `start`; returns (visited set, sink or None)."""
    rows = {H: (G, facs) for H, G, facs in arch_rows(ff, n, Fi)}
    seen, stack = {start}, [start]
    while stack:
        H = stack.pop()
        if H not in rows:
            continue
        G, facs = rows[H]
        if len(facs) == 1 and facs[0][0] == n:
            return seen, H
        for f in facs:
            if f not in seen:
                seen.add(f)
                stack.append(f)
    return seen, None


def main():
    report = {}
    for q, nmax in [(3, 9), (5, 7), (7, 6)]:
        ff = FFq(q, nmax)
        for n in range(2, nmax + 1):
            c = survey(q, n, ff)
            bad = np.nonzero(c == 0)[0]
            key = f"q={q}, n={n}"
            report[key] = {
                "targets": int(q ** n),
                "no_representation": int(len(bad)),
                "min_reps": int(c.min()),
                "mean_reps": float(c.mean()),
                "examples": [ff.name(n, int(i)) for i in bad[:5]],
            }
            print(key, report[key], flush=True)
            # walk on the first counterexample with n >= 4
            if len(bad) and n >= 4 and "walk" not in report:
                Fi = int(bad[0])
                rows = arch_rows(ff, n, Fi)
                start = rows[0][0]
                seen, sink = june_walk(ff, n, Fi, start)
                report["walk"] = {
                    "q": q, "n": n, "F": ff.name(n, Fi),
                    "rows": len(rows),
                    "walk_from": ff.name(*start),
                    "visited": sorted(ff.name(*h) for h in seen),
                    "sink": sink,
                    "sample_rows": [
                        (ff.name(*H), " * ".join(ff.name(*f) for f in facs)) for H, G, facs in rows[:8]
                    ],
                }
                print("walk", report["walk"], flush=True)
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "ffq_survey.json")
    with open(out, "w") as fh:
        json.dump(report, fh, indent=1)


if __name__ == "__main__":
    main()
