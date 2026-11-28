"""Smallest-factor-first search with backtracking, plus restarts.

When the search exhausts (every branch leads to an already-visited prime), pick
the smallest odd prime p < N, p not dividing N, that has not been visited yet,
and start the same search again from p.  Stop at the first row (p, N - p) with
both entries prime.

Also computes, for each target, the set of "trapped" primes: those from which
no sequence of June moves (taking any prime factor) ever reaches a prime pair.

Run:  python3 -I code/restart_search.py
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from arch import Sieve, odd_primes_coprime  # noqa: E402

sv = Sieve(10_000)
isp = lambda n: n > 1 and bool(sv.is_prime[n])


def dfs(N, start, visited):
    """Smallest factor first, backtracking. Returns a winning p or None.
    `visited` is shared across restarts and updated in place."""
    visited.add(start)
    stack = [(start, iter(sv.distinct_factors(N - start)) if not isp(N - start) else None)]
    if isp(N - start):
        return start
    while stack:
        p, it = stack[-1]
        q = next(it, None)
        if q is None:
            stack.pop()
            continue
        if q in visited:
            continue
        visited.add(q)
        if isp(N - q):
            return q
        stack.append((q, iter(sv.distinct_factors(N - q))))
    return None


def restart_search(N):
    U = odd_primes_coprime(sv, N)
    visited, starts = set(), []
    start = U[0]
    while True:
        starts.append(start)
        win = dfs(N, start, visited)
        if win is not None:
            return starts, win, len(visited)
        unvisited = [p for p in U if p not in visited]
        if not unvisited:
            return starts, None, len(visited)
        start = unvisited[0]


def trapped(N):
    """Primes in U_N that cannot reach any prime pair by June moves."""
    U = [p for p in odd_primes_coprime(sv, N) if N - p > 1]  # drop p = N-1, partner 1
    good = {p for p in U if isp(N - p)}
    changed = True
    while changed:
        changed = False
        for p in U:
            if p not in good and not isp(N - p) and any(q in good for q in sv.distinct_factors(N - p)):
                good.add(p)
                changed = True
    return sorted(p for p in U if p not in good), len(U)


def above_third(N):
    return sum(1 for p in odd_primes_coprime(sv, N) if p > N / 3 and N - p > 1)


print("N | restart points | pair found | primes visited | trapped primes anywhere on the arch | |U_N|")
for N in (128, 1718, 1862, 1928, 2200, 6142):
    starts, win, nvis = restart_search(N)
    bad, size = trapped(N)
    print(f"{N} | {starts} | {win} + {N - win} | {nvis} | {len(bad)} of {size} | primes above N/3: {above_third(N)}")
    print(f"    trapped: {bad}")
