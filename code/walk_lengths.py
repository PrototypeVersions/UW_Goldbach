"""How many rows does the smallest-factor-first search test before it finds a
prime pair?  If each tested row were an independent trial succeeding with
probability about 2*S(N)/log N, the mean would grow like log N.

Run:  python3 -I code/walk_lengths.py
"""
import math, os, random, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from arch import Sieve

TOP = 2 * 10**7
sv = Sieve(TOP)
isp = sv.is_prime

def rows_tested(N):
    b = 3
    while N % b == 0:
        b += 2
        while not isp[b]: b += 2
    seen, stack = [b], [b]
    order = 0
    # depth-first, smallest factor first: push factors in reverse order
    while stack:
        p = stack.pop(); order += 1
        m = N - p
        if m > 1 and isp[m]:
            return order
        for q in reversed(sv.distinct_factors(m)):
            if q not in seen:
                seen.append(q); stack.append(q)
    return None

rng = random.Random(1)
print("range | sample | mean rows tested | median | max | mean / log N")
for X in (10**4, 10**5, 10**6, 10**7):
    vals = []
    for _ in range(3000):
        N = 2 * rng.randrange(X // 2, X)
        r = rows_tested(N)
        if r is not None: vals.append((r, N))
    v = np.array([r for r, _ in vals]); L = np.mean([math.log(N) for _, N in vals])
    print(f"[{X:.0e}, {2*X:.0e}] | {len(v)} | {v.mean():.2f} | {np.median(v):.0f} | {v.max()} | {v.mean()/L:.3f}")
