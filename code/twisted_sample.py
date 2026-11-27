"""Is the twisted-arch agreement typical?  Run it on a fixed random sample of
even targets in [10^6, 2*10^6] instead of hand-picked ones.

For each target report
  * median z_d = |W_d - R_d| / sqrt(R_d) over odd d <= sqrt(N) with R_d >= 100
  * absorbed  = twisted S_{>sqrt N} / (real theta_1 + real S_{>sqrt N})
  * the singular series S(N), which grows with the small odd primes dividing N

Run:  python3 -I code/twisted_sample.py [count] [seed]
"""

import math
import os
import random
import statistics
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from arch import Sieve  # noqa: E402
from conservation import analyse, divisibility_profile, liouville  # noqa: E402

count = int(sys.argv[1]) if len(sys.argv) > 1 else 100
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 2016
lo, hi = 1_000_000, 2_000_000
rng = random.Random(seed)
Ns = sorted(2 * rng.randrange(lo // 2, hi // 2) for _ in range(count))

sv = Sieve(hi)
lam = liouville(sv)
rows = []
for N in Ns:
    r = analyse(N, sv, lam)
    prof = divisibility_profile(N, sv, lam, math.isqrt(N))
    z = [abs(W - R) / math.sqrt(R) for d, R, W in prof if R >= 100]
    absorbed = r["twisted"]["S_large"] / (r["real"]["theta1"] + r["real"]["S_large"])
    rows.append((N, r["singular_series"], statistics.median(z), float(np.mean(np.array(z) < 2)), absorbed))

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "twisted_sample.txt")
with open(out, "w") as fh:
    fh.write(f"# {count} even targets drawn uniformly from [{lo}, {hi}] with seed {seed}\n")
    fh.write("# N  singular_series  median_z  share_z_below_2  absorbed\n")
    for N, s, mz, sh, ab in rows:
        fh.write(f"{N} {s:.4f} {mz:.3f} {sh:.3f} {ab:.4f}\n")
    mz = [x[2] for x in rows]
    ab = [x[4] for x in rows]
    lowS = [x for x in rows if x[1] < 2.0]
    highS = [x for x in rows if x[1] >= 2.0]
    summary = [
        f"median of median_z: {statistics.median(mz):.3f}  (|standard normal| has median 0.674)",
        f"targets with median_z < 1: {sum(m < 1 for m in mz)} of {len(mz)}",
        f"absorbed: median {statistics.median(ab):.4f}, min {min(ab):.4f}, max {max(ab):.4f}",
        f"singular series < 2: {len(lowS)} targets, median_z median {statistics.median([x[2] for x in lowS]):.3f}, absorbed median {statistics.median([x[4] for x in lowS]):.4f}",
        f"singular series >= 2: {len(highS)} targets, median_z median {statistics.median([x[2] for x in highS]):.3f}, absorbed median {statistics.median([x[4] for x in highS]):.4f}",
    ]
    for line in summary:
        fh.write("# " + line + "\n")
print(open(out).read())
