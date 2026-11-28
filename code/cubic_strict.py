"""Strict version (Bender's convention): F = G + H with G monic irreducible
cubic and H monic irreducible QUADRATIC.  Exhaustive over all monic cubics for
odd q < 83 with p != 3 and for q = 3, 9, 27, 81; and, for q = 243, over the
char-3 family F = t^3 + t^2 + f1 t + f0 that the large-q proof does not cover.

Run:  python3 -I code/cubic_strict.py
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf import GF
from cubic_theorem import prime_powers_odd, name

def strict_ok(K, sq, cube, four, f2, f1, f0):
    x = K.elements; q = K.q
    Fx = K.add[K.add[K.add[cube, K.mul[f2, sq]], K.mul[f1, x]], f0]
    base = K.sub[Fx, sq]
    W = K.sub[base[None, :], K.mul[x[:, None], x[None, :]]]
    present = np.zeros((q, q), dtype=bool)
    present[np.repeat(x, q), W.ravel()] = True
    disc = K.sub[sq[:, None], K.mul[four, x][None, :]]
    return ((K.chi[disc] == -1) & ~present).any()

def run(q, only_f2=None):
    K = GF(q); x = K.elements; sq = K.mul[x, x]; cube = K.mul[sq, x]; four = K.const(4)
    exc = []
    f2s = [only_f2] if only_f2 is not None else range(q)
    for f2 in f2s:
        for f1 in range(q):
            for f0 in range(q):
                if not strict_ok(K, sq, cube, four, f2, f1, f0):
                    exc.append(name(K, [f0, f1, f2]))
    return exc

for q in sorted([q for q in prime_powers_odd(3, 83) if q % 3] + [3, 9, 27, 81]):
    e = run(q)
    print(f"q={q:3d}: strict exceptions {len(e)} {e[:8]}", flush=True)
e = run(243, only_f2=1)
print(f"q=243, family t^3+t^2+f1 t+f0: strict exceptions {len(e)}", flush=True)
