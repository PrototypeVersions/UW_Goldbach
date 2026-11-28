"""Do weak Goldbach targets cluster?  Counts all ordered pairs of odd primes
summing to each even N up to 4e6 by FFT, normalises by S(N) N / log^2 N and a
local moving average, then measures correlations of the residuals.

Run:  python3 -I code/goldbach_rigidity.py
"""
import numpy as np, math
X = 4_000_000
s = np.ones(X+1, bool); s[:2] = False
for i in range(2, int(X**0.5)+1):
    if s[i]: s[i*i::i] = False
s[2] = False                                   # odd primes only
a = s.astype(np.float64)
n = 1 << (2*X).bit_length()
R = np.rint(np.fft.irfft(np.fft.rfft(a, n)**2, n)[:X+1]).astype(np.int64)   # ordered pairs
primes = np.nonzero(s)[0]
Ns = np.arange(X//4, X+1, 2)                    # even N in [1e6, 4e6]
# singular series S(N) = 2*C2*prod_{p|N, p>2} (p-1)/(p-2)
C2 = 0.6601618158468696
S = np.full(Ns.shape, 2*C2)
for p in primes[primes < X]:
    if p > X: break
    idx = (Ns % p == 0)
    if idx.any(): S[idx] *= (p-1)/(p-2)
    if p > 2000: break   # larger p barely matter; finished below
rest = primes[primes > 2000]
# exact correction for larger prime divisors via factor loop on remaining cofactors
m = Ns.copy()
for p in primes[primes <= 2000]:
    while True:
        d = (m % p == 0)
        if not d.any(): break
        m[d] //= p
big = m > 1   # m is 1, 2^k or a product of primes > 2000
for i in np.nonzero(big)[0]:
    v = int(m[i]);
    while v % 2 == 0: v //= 2
    q = 2001
    while v > 1 and q*q <= v:
        if v % q == 0:
            S[i] *= (q-1)/(q-2)
            while v % q == 0: v //= q
        q += 2
    if v > 1: S[i] *= (v-1)/(v-2)
E = S * Ns / np.log(Ns)**2
ratio = R[Ns] / E
# remove the slow drift of the crude main term with a running median over 2001 points
w = 2001
med = np.convolve(ratio, np.ones(w)/w, mode='valid')
r = ratio[w//2: -(w//2)] / med - 1
print("even N in [1e6, 4e6]:", len(r), " min ratio:", round(float((ratio/np.median(ratio)).min()),3),
      " sd of normalised residual:", round(float(r.std()),4))
for lag in (1, 2, 3, 5, 10, 50):
    c = np.corrcoef(r[:-lag], r[lag:])[0,1]
    print(f"correlation of residual at N and N+{2*lag}: {c:+.4f}")
# the 1000 weakest targets: are their neighbours weak too?
order = np.argsort(r)[:1000]
nb = np.concatenate([r[np.clip(order-1,0,len(r)-1)], r[np.clip(order+1,0,len(r)-1)]])
print("weakest 1000 targets: mean residual", round(float(r[order].mean()),4), "; their two neighbours:", round(float(nb.mean()),4))
print("residual range against local trend:", round(float(r.min()),4), round(float(r.max()),4))
# multiplicative maps: residual at N versus at 2N and 3N (N in the first half)
Nr = Ns[w//2: -(w//2)]
pos = {int(n): i for i, n in enumerate(Nr)}
for k in (2, 3):
    pairs = [(r[i], r[pos[k*int(n)]]) for i, n in enumerate(Nr) if k*int(n) in pos]
    a = np.array(pairs)
    print(f"correlation of residual at N and {k}N: {np.corrcoef(a[:,0], a[:,1])[0,1]:+.4f} over {len(a)} pairs")
# controls: N versus 2N+2, 2N+6, 2N-4 (not multiples), and N versus 2N split by N mod 3
for off in (2, 6, -4, 30):
    pairs = [(r[i], r[pos[2*int(n)+off]]) for i, n in enumerate(Nr) if 2*int(n)+off in pos]
    a = np.array(pairs); print(f"control N vs 2N{off:+d}: {np.corrcoef(a[:,0], a[:,1])[0,1]:+.4f}")
for res in (0, 1, 2):
    pairs = [(r[i], r[pos[2*int(n)]]) for i, n in enumerate(Nr) if 2*int(n) in pos and int(n) % 3 == res]
    a = np.array(pairs); print(f"N = {res} mod 3, N vs 2N: {np.corrcoef(a[:,0], a[:,1])[0,1]:+.4f}")
print("mean residual by N mod 3:", [round(float(np.mean([r[i] for i, n in enumerate(Nr) if int(n)%3==k])),5) for k in range(3)])
# remove the mean residual of each class of N mod 3*5*7*11 = 27720, then retest N vs 2N
Nr_i = Nr.astype(np.int64)
cls = Nr_i % 27720
means = np.zeros(27720); cnts = np.zeros(27720)
np.add.at(means, cls, r); np.add.at(cnts, cls, 1)
means = means / np.maximum(cnts, 1)
rc = r - means[cls]
for k in (2, 3):
    pairs = [(rc[i], rc[pos[k*int(n)]]) for i, n in enumerate(Nr) if k*int(n) in pos]
    a = np.array(pairs)
    print(f"after removing class means mod 27720, N vs {k}N: {np.corrcoef(a[:,0], a[:,1])[0,1]:+.4f}")
pairs = [(rc[i], rc[i+1]) for i in range(len(rc)-1)]
a = np.array(pairs); print(f"after removing class means mod 27720, N vs N+2: {np.corrcoef(a[:,0], a[:,1])[0,1]:+.4f}")
print("spread of class means mod 27720:", round(float(means.min()),5), round(float(means.max()),5))
# second pass: also remove class means modulo 13*17*19*23 = 96577, one prime at a time
rc2 = rc.copy()
for ell in (13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
    c2 = Nr_i % ell
    m2 = np.zeros(ell); n2 = np.zeros(ell)
    np.add.at(m2, c2, rc2); np.add.at(n2, c2, 1)
    rc2 = rc2 - (m2 / np.maximum(n2, 1))[c2]
for k in (2, 3):
    pairs = [(rc2[i], rc2[pos[k*int(n)]]) for i, n in enumerate(Nr) if k*int(n) in pos]
    a = np.array(pairs)
    print(f"after also removing class means mod each prime 13..47, N vs {k}N: {np.corrcoef(a[:,0], a[:,1])[0,1]:+.4f}")
