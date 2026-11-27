"""Shared arithmetic for the arch experiments (standard library + numpy only).

Notation used everywhere in this repository:
  N        the even target (the draft's apex is N/2 in June, N in September)
  row p    the pair (p, N - p) for an odd prime p < N
  U_N      odd primes p < N with p not dividing N
  G_N      the June graph: p -> q when N - p is composite and q | N - p
"""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np


class Sieve:
    """Smallest-prime-factor table up to `limit` inclusive."""

    def __init__(self, limit: int):
        self.limit = limit
        spf = np.zeros(limit + 1, dtype=np.int64)
        spf[1] = 1
        for i in range(2, int(limit ** 0.5) + 1):
            if spf[i] == 0:
                spf[i] = i
                block = spf[i * i :: i]
                mask = block == 0
                block[mask] = i
                spf[i * i :: i] = block
        zero = spf == 0
        spf[zero] = np.arange(limit + 1)[zero]
        spf[0] = 0
        self.spf = spf
        self.is_prime = np.zeros(limit + 1, dtype=bool)
        self.is_prime[2:] = spf[2:] == np.arange(2, limit + 1)
        self.primes = np.nonzero(self.is_prime)[0]
        self._omega_big = None

    def factor(self, n: int) -> list[tuple[int, int]]:
        """Prime factorisation as [(prime, exponent), ...] in increasing order."""
        out = []
        n = int(n)
        while n > 1:
            p = int(self.spf[n])
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out.append((p, e))
        return out

    def distinct_factors(self, n: int) -> list[int]:
        return [p for p, _ in self.factor(n)]

    def Omega_table(self) -> np.ndarray:
        """Omega(n) (prime factors with multiplicity) for 0..limit."""
        if self._omega_big is None:
            om = np.zeros(self.limit + 1, dtype=np.int16)
            n = np.arange(self.limit + 1)
            for i in range(2, self.limit + 1):
                om[i] = om[i // self.spf[i]] + 1
            self._omega_big = om
        return self._omega_big


def odd_primes_coprime(sv: Sieve, N: int) -> list[int]:
    """U_N: odd primes p < N with p not dividing N."""
    return [int(p) for p in sv.primes if 2 < p < N and N % p != 0]


def goldbach_rows(sv: Sieve, N: int) -> list[tuple[int, int]]:
    """All rows (p, N-p) with p <= N-p and both odd primes."""
    return [
        (int(p), int(N - p))
        for p in sv.primes
        if 2 < p <= N // 2 and sv.is_prime[N - p]
    ]
