"""Independent re-check of the worked examples quoted in the GPT chat and the
UWgoldbach notes. Every assertion here is exact integer arithmetic.

Run:  python3 -I code/verify_earlier_claims.py
"""

import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from arch import Sieve, goldbach_rows

sv = Sieve(200_000)
isp = lambda n: n > 1 and bool(sv.is_prime[n])
results = []


def check(label, cond):
    results.append((label, bool(cond)))


def closed_set_all_factors(N, seed):
    """Everything reachable from `seed` by June moves taking ANY prime factor
    of a composite complement. Returns (reachable set, list of sinks found)."""
    seen, stack, sinks = {seed}, [seed], []
    while stack:
        p = stack.pop()
        m = N - p
        if m > 1 and isp(m):
            sinks.append(p)
            continue
        for q in sv.distinct_factors(m):
            if q not in seen:
                seen.add(q)
                stack.append(q)
    return seen, sinks


# 128: eight primes, closed under every factor choice, with 19 + 109 elsewhere
S, sinks = closed_set_all_factors(128, 3)
check("128: closed set from 3 is {3,5,7,11,13,23,29,41}", S == {3, 5, 7, 11, 13, 23, 29, 41})
check("128: no prime pair inside that set", not sinks)
check("128: 19 + 109 is a prime pair", isp(19) and isp(109))
check("128: T=195 gives 67 + 61", 195 - 128 == 67 and 256 - 195 == 61 and isp(67) and isp(61) and 195 % 15 == 0)

# 2200: forced two-cycle
check("2200 - 3 = 13^3", 2200 - 3 == 13 ** 3)
check("2200 - 13 = 3^7", 2200 - 13 == 3 ** 7)
check("2200 = 47 + 2153 (both prime)", isp(47) and isp(2153))

# 1348: least-factor cycle of length 5
N = 1348
path, p = [3], 3
for _ in range(5):
    p = int(sv.spf[N - p])
    path.append(p)
check("1348: least-factor path 3,5,17,11,7,3", path == [3, 5, 17, 11, 7, 3])
check("1348 = 29 + 1319", isp(29) and isp(1319))

# 2408: width-2 trap, third factor of 2405 wins
check("2408 - 3 = 5*13*37", 2408 - 3 == 5 * 13 * 37)
check("2408 = 37 + 2371", isp(37) and isp(2371))

# 98: seven rows 3..15 contain no prime pair; 19 + 79 elsewhere
check("98: no prime pair among smaller endpoints 3..15", all(not (isp(x) and isp(98 - x)) for x in range(3, 16, 2)))
check("98 = 19 + 79", isp(19) and isp(79))

# 218: June walk repeats; first switch at state 5 with T=225 gives 7 + 211
check("218: spf(215)=5, spf(213)=3", sv.spf[215] == 5 and sv.spf[213] == 3)
check("218: T=225 gives 7 + 211", 225 - 218 == 7 and 436 - 225 == 211 and isp(7) and isp(211))
check("218: 19,79,139,199 primes in AP", all(isp(x) for x in (19, 79, 139, 199)) and 79 - 19 == 139 - 79 == 199 - 139)

# 326 second switch example
check("326: 323 = 17*19", 323 == 17 * 19)
check("326: rows from T=357,459,561", [(T - 326, 652 - T) for T in (357, 459, 561)] == [(31, 295), (133, 193), (235, 91)])
check("326: T=345 gives 19 + 307", 345 - 326 == 19 and 652 - 345 == 307 and isp(19) and isp(307))

# Exhausted targets have representations
for N, (a, b) in {54: (7, 47), 126: (13, 113), 150: (11, 139), 330: (13, 317)}.items():
    check(f"{N} = {a} + {b}", a + b == N and isp(a) and isp(b))

# November identity V_k = k(N-k): cumulative sums of (N+1-2j)
ok = True
for N in range(4, 400, 2):
    s = 0
    for k in range(1, N // 2 + 1):
        s += N + 1 - 2 * k
        ok &= s == k * (N - k)
check("Nov: V_k = k(N-k) for all even N < 400", ok)

# Bozek's six exceptional targets: closed set from the least eligible seed
for N, size in {128: 8, 1718: 28, 1862: 21, 1928: 14, 2200: 2, 6142: 10}.items():
    b = next(q for q in (3, 5, 7, 11, 13) if N % q)
    S, sinks = closed_set_all_factors(N, b)
    check(f"{N}: seed {b} reaches closed set of size {len(S)} (quoted {size}), no sink", not sinks and len(S) == size)

# The N - 3p fallback escapes each of the six closed sets (table in the earlier
# backtracking notes): from visited p take a factor q of N - 3p outside the
# closed set, then search again from q with the old set still marked visited.
def search_from(N, q, visited):
    seen, stack = set(visited) | {q}, [q]
    while stack:
        p = stack.pop()
        m = N - p
        if m > 1 and isp(m):
            return p
        for r in sv.distinct_factors(m):
            if r not in seen:
                seen.add(r)
                stack.append(r)
    return None


for N, p, q in [(128, 11, 19), (1718, 11, 337), (1862, 3, 109), (1928, 11, 379), (2200, 3, 7), (6142, 5, 11)]:
    b = next(x for x in (3, 5, 7, 11, 13) if N % x)
    S, _ = closed_set_all_factors(N, b)
    ok = p in S and (N - 3 * p) % q == 0 and q not in S and N % q != 0
    sink = search_from(N, q, S) if ok else None
    check(f"{N}: fallback p={p}, q={q} | N-3p escapes the closed set to a prime pair ({sink} + {N - sink if sink else '-'})", ok and sink is not None)

width = max(len(l) for l, _ in results)
for label, ok in results:
    print(f"{'PASS' if ok else 'FAIL'}  {label}")
print(f"\n{sum(ok for _, ok in results)}/{len(results)} checks passed")
