"""Independent confirmation, with sympy's factorisation over F_3, that each
polynomial counterexample found by ffq_arch.py has no monic Goldbach
representation.

Run:  python3 -I code/ffq_confirm.py
"""
import itertools, json, os
import sympy
from sympy import Poly, symbols

t = symbols("t")
here = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(here, "..", "results", "ffq_survey.json")))
allF = [(n, f) for n in (3, 4, 5, 6) for f in r[f"q=3, n={n}"]["examples"]]
print(len(allF), "counterexamples over F_3")
for n, Fs in allF:
    F = Poly(sympy.sympify(Fs.replace("^", "**").replace("2t", "2*t")), t, modulus=3)
    reps = rows = 0
    for d in range(1, n):
        for c in itertools.product(range(3), repeat=d):
            H = Poly([1] + list(c), t, modulus=3)
            if H.is_irreducible:
                rows += 1
                reps += (F - H).is_irreducible
    print(f"{Fs:32s} rows {rows:3d} representations {reps}")
