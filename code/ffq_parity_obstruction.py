"""Are the F_3[t] counterexamples pure parity obstructions?

Stickelberger/Pellet: a squarefree monic G of degree n over F_q (q odd) has an
odd number of irreducible factors iff chi(disc G) = (-1)^(n-1).  An
irreducible partner therefore needs chi(disc(F - H)) = (-1)^(n-1).  Call a row
"parity-allowed" if that holds.  If a target has NO parity-allowed row, it
cannot have a Goldbach representation, for a purely algebraic reason.

Run:  python3 -I code/ffq_parity_obstruction.py
"""
import os, sys
import numpy as np
import sympy
from sympy import symbols
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ffq_arch import FFq

t = symbols("t")
q = 3
def chi(a):
    a %= q
    return 0 if a == 0 else (1 if pow(a, (q - 1) // 2, q) == 1 else -1)

for n in (3, 4, 5, 6):
    ff = FFq(q, n)
    disc_sign = {}
    for i in range(q ** n):
        c = ff.full(n, [i])[0]
        expr = sum(int(c[k]) * t ** k for k in range(n + 1))
        disc_sign[i] = chi(int(sympy.discriminant(expr, t)))
    need = (-1) ** (n - 1)
    C = ff.coeffs[n]; w = q ** np.arange(n)
    irr = ff.fac[n][:, 0] == n
    allowed = np.zeros(q ** n, int); reps = np.zeros(q ** n, int)
    ds = np.array([disc_sign[i] for i in range(q ** n)])
    for d in range(1, n):
        for Hi in ff.irreducibles(d):
            cH = ff.full(d, [int(Hi)])[0]
            G = C.copy(); G[:, :d + 1] = (G[:, :d + 1] - cH) % q
            Gi = G @ w
            allowed += ds[Gi] == need
            reps += irr[Gi]
    no_rep = set(np.nonzero(reps == 0)[0])
    no_allowed = set(np.nonzero(allowed == 0)[0])
    print(f"degree {n}: targets {q**n}; without representation {len(no_rep)}; "
          f"with no parity-allowed row {len(no_allowed)}; overlap {len(no_rep & no_allowed)}")
    for i in sorted(no_rep):
        print(f"    {ff.name(n, int(i)):32s} parity-allowed rows: {allowed[i]} of {sum(len(ff.irreducibles(d)) for d in range(1, n))}, representations {reps[i]}")
    if n >= 5:
        print(f"    mean share of parity-allowed rows over all targets: {allowed.mean() / sum(len(ff.irreducibles(d)) for d in range(1, n)):.3f}")
