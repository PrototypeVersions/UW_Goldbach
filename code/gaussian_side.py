"""Sums-of-two-squares variant.  Keep only rows whose smaller prime p is
1 mod 4, i.e. p = a^2 + b^2 is the norm of a Gaussian prime.  Does this
algebraic structure on one side remove the parity obstruction?  Test it with
the twisted weights 1 + lambda(N - p) on those rows only.

Run:  python3 -I code/gaussian_side.py
"""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from arch import Sieve
from conservation import liouville

sv = Sieve(10_000_000)
lam = liouville(sv)
print("N | rows p=1 mod 4 | Goldbach rows among them | twisted weight on them | median z_d | share z_d<2 | twisted S_large / real (theta1 + S_large)")
for N in (1_000_000, 1_048_576, 8_388_608, 10_000_000):
    ps = sv.primes[(sv.primes > 2) & (sv.primes < N - 1) & (sv.primes % 4 == 1)]
    ms = N - ps
    w = 1 + lam[ms].astype(np.int64)
    gold = sv.is_prime[ms]
    A = np.zeros(N + 1, np.int64); W = np.zeros(N + 1, np.int64)
    A[ms] = 1; W[ms] = w
    z = []
    for d in range(3, math.isqrt(N) + 1, 2):
        R = int(A[d::d].sum())
        if R >= 100:
            z.append(abs(int(W[d::d].sum()) - R) / math.sqrt(R))
    # large-factor weight: sum over composite partners of log of prime factors > sqrt N
    root = math.isqrt(N)
    th1 = float(np.log(ms[gold]).sum())
    Sl = Slw = 0.0
    for m, wt in zip(ms[~gold], w[~gold]):
        for q, e in sv.factor(int(m)):
            if q > root:
                Sl += math.log(q); Slw += wt * math.log(q)
    print(f"{N} | {len(ps)} | {int(gold.sum())} | {int(w[gold].sum())} | {np.median(z):.2f} | {np.mean(np.array(z) < 2):.3f} | {Slw / (th1 + Sl):.4f}")
