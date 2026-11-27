"""Conservation of logarithms on one arch, and the twisted arch.

For an even target N and every odd prime p < N - 1, write m = N - p.  Then
log m is the sum of log q over the prime factors q of m, with multiplicity.
Sorting those contributions by the cofactor k = m / q gives the exact identity

    L(N) = theta_1(N) + sum_{k >= 3 odd} theta_k(N) + P(N)          (*)

    L(N)       = sum_p log(N - p)
    theta_k(N) = sum of log q over primes q with N - kq an odd prime
    P(N)       = the extra log q from repeated factors (q^2 | N - p, ...)

theta_1(N) is the log-weighted count of ordered Goldbach pairs.  If N had no
Goldbach pair, (*) would say that the composite partners carry ALL of L(N).

The twisted arch gives row p the weight 1 + lambda(N - p) (Liouville lambda).
Every Goldbach row gets weight 0.  Identity (*) holds verbatim with weights.

Run:  python3 -I code/conservation.py 1000000 1048576 9699690 10000000
"""

from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from arch import Sieve  # noqa: E402

C2 = 0.6601618158468696  # twin prime constant


def singular_series(N: int, sv: Sieve) -> float:
    s = 2 * C2
    for q, _ in sv.factor(N):
        if q > 2:
            s *= (q - 1) / (q - 2)
    return s


def li(x: float) -> float:
    # offset logarithmic integral via numeric integration (adequate to 1e-6 rel.)
    a, b, n = 2.0, x, 200000
    h = (b - a) / n
    s = 0.5 * (1 / math.log(a) + 1 / math.log(b))
    for i in range(1, n):
        s += 1 / math.log(a + i * h)
    return s * h


def predictions(N: int, sv: Sieve) -> dict:
    """Main terms that standard theorems supply (PNT, Siegel-Walfisz/Bombieri-
    Vinogradov), plus the Hardy-Littlewood conjectural value for theta_1."""
    root = math.isqrt(N)
    lN = li(N)
    small = [int(q) for q in sv.primes if 2 < q <= root and N % q]
    S_small = lN * math.fsum(math.log(q) / (q - 1) for q in small)
    P = lN * math.fsum(math.log(q) / (q - 1) ** 2 for q in sv.primes if q > 2 and N % q)
    # L(N) ~ integral of log(N - t) / log t dt over 3 < t < N - 2 (midpoint rule
    # on a grid refined near t = N, where log(N - t) has an integrable singularity)
    xs = np.concatenate([np.linspace(3, N - 1000, 400001), N - np.geomspace(1000, 2, 20001)])
    ys = np.log(N - xs) / np.log(xs)
    L = float(np.trapezoid(ys, xs))
    theta1 = singular_series(N, sv) * lN
    return {
        "L": L,
        "S_small": S_small,
        "P": P,
        "theta1_HL": theta1,
        "theta1_plus_S_large_known": L - S_small - P,
    }


def liouville(sv: Sieve) -> np.ndarray:
    n = np.arange(sv.limit + 1, dtype=np.int64)
    om = np.zeros(sv.limit + 1, dtype=np.int8)
    while True:
        mask = n > 1
        if not mask.any():
            break
        om[mask] += 1
        n[mask] //= sv.spf[n[mask]]
    lam = np.where(om % 2 == 0, 1, -1).astype(np.int8)
    return lam


def analyse(N: int, sv: Sieve, lam: np.ndarray) -> dict:
    root = math.isqrt(N)
    primes = [int(p) for p in sv.primes if 2 < p < N - 1]
    # accumulators: real weight 1, twisted weight w = 1 + lambda(N-p)
    acc = {key: [0.0, 0.0] for key in ("L", "theta1", "P", "S_small", "S_large", "theta3", "theta5")}
    lists = {key: ([], []) for key in acc}
    theta_by_k = {}
    edges_w2 = []  # sum over edges p->q of w(p) w(q) log q
    edges_w1 = []
    edges_1 = []
    goldbach_rows = 0
    twisted_goldbach_weight = 0
    for p in primes:
        m = N - p
        w = 1 + int(lam[m])
        lm = math.log(m)
        lists["L"][0].append(lm)
        lists["L"][1].append(w * lm)
        if sv.is_prime[m]:
            goldbach_rows += 1
            twisted_goldbach_weight += w
            lists["theta1"][0].append(lm)
            lists["theta1"][1].append(w * lm)
            continue
        for q, e in sv.factor(m):
            lq = math.log(q)
            k = m // q
            theta_by_k[k] = theta_by_k.get(k, 0.0) + lq
            key = "S_small" if q <= root else "S_large"
            lists[key][0].append(lq)
            lists[key][1].append(w * lq)
            if k == 3:
                lists["theta3"][0].append(lq); lists["theta3"][1].append(w * lq)
            if k == 5:
                lists["theta5"][0].append(lq); lists["theta5"][1].append(w * lq)
            if e > 1:
                lists["P"][0].append((e - 1) * lq)
                lists["P"][1].append(w * (e - 1) * lq)
            wq = 1 + int(lam[N - q])
            edges_1.append(lq)
            edges_w1.append(w * lq)
            edges_w2.append(w * wq * lq)
    for key in acc:
        acc[key] = [math.fsum(lists[key][0]), math.fsum(lists[key][1])]
    resid_real = acc["L"][0] - (acc["theta1"][0] + acc["S_small"][0] + acc["S_large"][0] + acc["P"][0])
    resid_tw = acc["L"][1] - (acc["theta1"][1] + acc["S_small"][1] + acc["S_large"][1] + acc["P"][1])
    sig = singular_series(N, sv)
    return {
        "N": N,
        "factorisation": sv.factor(N),
        "odd_primes": len(primes),
        "goldbach_rows_ordered": goldbach_rows,
        "twisted_goldbach_weight": twisted_goldbach_weight,
        "sum_lambda": int(sum(int(lam[N - p]) for p in primes)),
        "real": {k: v[0] for k, v in acc.items()},
        "twisted": {k: v[1] for k, v in acc.items()},
        "identity_residual_real": resid_real,
        "identity_residual_twisted": resid_tw,
        "theta1_HL_prediction": sig * li(N),
        "singular_series": sig,
        "edges": {
            "plain": math.fsum(edges_1),
            "w(p)": math.fsum(edges_w1),
            "w(p)w(q)": math.fsum(edges_w2),
        },
        "theta_k_top": sorted(((k, v) for k, v in theta_by_k.items()), key=lambda t: t[0])[:12],
    }


def divisibility_profile(N: int, sv: Sieve, lam: np.ndarray, D: int) -> dict:
    """R_d = #{p : d | N-p} and W_d = sum (1 + lambda(N-p)) over those p, d <= D."""
    A = np.zeros(N + 1, dtype=np.int64)
    W = np.zeros(N + 1, dtype=np.int64)
    ps = sv.primes[(sv.primes > 2) & (sv.primes < N - 1)]
    ms = N - ps
    A[ms] = 1
    W[ms] = 1 + lam[ms].astype(np.int64)
    out = []
    for d in range(3, D + 1, 2):
        R = int(A[d::d].sum())
        Wd = int(W[d::d].sum())
        out.append((d, R, Wd))
    return out


def main(argv):
    Ns = [int(x) for x in argv[1:]] or [1_000_000]
    top = max(Ns)
    sv = Sieve(top)
    lam = liouville(sv)
    report = []
    for N in Ns:
        r = analyse(N, sv, lam)
        r["predicted"] = predictions(N, sv)
        prof = divisibility_profile(N, sv, lam, math.isqrt(N))
        # worst relative deviation of W_d from R_d among d with R_d >= 100
        devs = [(abs(Wd - R) / R, d, R, Wd) for d, R, Wd in prof if R >= 100]
        devs.sort(reverse=True)
        z = [abs(Wd - R) / math.sqrt(R) for d, R, Wd in prof if R >= 100]
        r["divisibility"] = {
            "D": math.isqrt(N),
            "moduli_with_R_at_least_100": len(devs),
            "worst_relative_deviation": devs[0] if devs else None,
            "median_abs_dev_over_sqrtR": float(np.median(z)) if z else None,
            "share_with_dev_over_sqrtR_below_2": float(np.mean(np.array(z) < 2)) if z else None,
        }
        report.append(r)
        print(json.dumps(r, indent=1, default=str))
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "conservation.json"), "w") as fh:
        json.dump(report, fh, indent=1, default=str)


if __name__ == "__main__":
    main(sys.argv)
