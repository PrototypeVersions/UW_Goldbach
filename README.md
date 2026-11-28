# UW_Goldbach

A sustained attempt to turn Blake A. Myers's 2016–2017 prime-pairing-arch drafts into a proof of the binary Goldbach conjecture: every even number greater than 2 is a sum of two primes.

**The conjecture is not proved here.** The attempt produced two elementary theorems that settle what the reductio can and cannot do, an exact counting identity, a concrete demonstration of the obstruction, and a computation of the smallest-factor-first rule through $2^{32}$.

**Main document: [attempt.md](attempt.md)**

- **§2 Closure.** Every move in the drafts stays inside one finite set of primes. The chain of "new" factors therefore cycles on every arch, including a hypothetical counterexample. "Exhaustion forces a prime pair elsewhere" is equivalent to the conjecture on each arch.
- **§3 Conservation of logarithms.** On every arch the identity $\sum_p\log(N-p)=\theta_1+\sum_{k\ge3}\theta_k+P$ is exact, and $\theta_1$ is the Goldbach count. Standard theorems fix $\theta_1+S_{>Q}$, about $N/2$. Goldbach asks how that number splits between Goldbach rows and large prime factors.
- **§4 The twisted arch.** Weighting rows by $1+\lambda(N-p)$ deletes every Goldbach row. For targets coprime to 3 the divisor counts nevertheless agree with the real arch within random noise, and the missing weight moves into large factors. This is the parity problem on the arch, and it explains why November's threshold of three prime factors is exactly where Chen's theorem stops.
- **§5 Backtracking to $2^{32}$.** The smallest-factor-first walk with backtracking finds a prime pair on every even target through 4,294,967,294 except the six known exceptional targets below 6,200.

Companion notes from the earlier GPT session are in the separate UWgoldbach repository, which this repository does not modify.

## Code

| File | Purpose |
|---|---|
| [`code/arch.py`](code/arch.py) | Shared sieve and factorisation |
| [`code/verify_earlier_claims.py`](code/verify_earlier_claims.py) | 36 independent checks of the worked examples from the chat and earlier notes |
| [`code/conservation.py`](code/conservation.py) | The identity, predicted main terms, twisted arch, divisor-count comparison |
| [`code/restart_search.py`](code/restart_search.py) | The search with restarts from unvisited primes, on the six trapped targets |
| [`code/twisted_sample.py`](code/twisted_sample.py) | The twisted-arch comparison on 100 random targets |
| [`code/backtrack_scan.cpp`](code/backtrack_scan.cpp) | Smallest-factor-first search with backtracking on every even target to a limit below $2^{32}$ |
| [`results/`](results) | Output of the runs quoted in the text |

Python scripts need only numpy and should be run as `python3 -I code/<script>.py`.
