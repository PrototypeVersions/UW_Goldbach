# UW_Goldbach

A sustained attempt to turn Blake A. Myers's 2016–2017 prime-pairing-arch drafts into a proof of the binary Goldbach conjecture: every even number greater than 2 is a sum of two primes.

**The conjecture is not proved here.** The attempt produced two elementary theorems that settle what the reductio can and cannot do, an exact counting identity, a concrete demonstration of the obstruction, and a computation of the smallest-factor-first rule through $2^{32}$.

**Main document: [attempt.md](attempt.md)**

- **§2 Closure.** Every move in the drafts stays inside one finite set of primes. The chain of "new" factors therefore cycles on every arch, including a hypothetical counterexample. "Exhaustion forces a prime pair elsewhere" is equivalent to the conjecture on each arch.
- **§3 Conservation of logarithms.** On every arch the identity $\sum_p\log(N-p)=\theta_1+\sum_{k\ge3}\theta_k+P$ is exact, and $\theta_1$ is the Goldbach count. Standard theorems fix $\theta_1+S_{>Q}$, about $N/2$. Goldbach asks how that number splits between Goldbach rows and large prime factors.
- **§4 The twisted arch.** Weighting rows by $1+\lambda(N-p)$ deletes every Goldbach row. For targets coprime to 3 the divisor counts nevertheless agree with the real arch within random noise, and the missing weight moves into large factors. This is the parity problem on the arch, and it explains why November's threshold of three prime factors is exactly where Chen's theorem stops.
- **§5 Backtracking to $2^{32}$.** The smallest-factor-first walk with backtracking finds a prime pair on every even target through 4,294,967,294 except the six known exceptional targets below 6,200.

**Follow-up: [options.md](options.md)** works through every further route.

- **Polynomial arches.** Over $\mathbb F_3[t]$ there are genuine counterexamples, e.g. $t^6+t^4+t^3+t^2+2t+2$ is not a sum of two monic irreducibles. Every structural lemma of the June drafts holds there. Pellet's formula makes parity algebraic in $\mathbb F_q[t]$, which is why the large-$q$ case is provable; no integer analogue is known.
- **Closed sets.** The largest member of a closed set is entered from at most one other member. There are no two- or three-element closed sets with members below 1,000 for $N\le10^{30}$, apart from $\{3,13\}$ at 2,200.
- **Almost-all, sums of two squares, Siegel zeros, amplification.** Each is worked through, with the reason it stops.

**Complete theorems in the polynomial analogue: [polynomial_goldbach.md](polynomial_goldbach.md)** ([paper/goldbach_low_degree.pdf](paper/goldbach_low_degree.pdf); the earlier cubic-only note is [paper/cubic.pdf](paper/cubic.pdf)). For every odd $q$, every monic cubic over $\mathbb F_q$ is a monic irreducible cubic plus a monic irreducible quadratic, except exactly eight polynomials over $\mathbb F_3$. Every monic quartic is a monic irreducible quartic plus a monic irreducible cubic, except exactly six over $\mathbb F_3$. Allowing a summand of any lower degree leaves two and three exceptions. The analytic thresholds are $q\ge83$ for cubics and $q\ge1151$ for quartics, and a computer search covers all smaller fields. Bender's general theorem gives about $10^{490}$ and $10^{1743}$. Exhaustive data in degrees 5–8 find exceptions only over $\mathbb F_3$.

**Short note: [paper/barriers.pdf](paper/barriers.pdf)** (LaTeX source alongside) collects the rigorous results.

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
| [`code/ffq_arch.py`](code/ffq_arch.py), [`code/ffq_parity.py`](code/ffq_parity.py) | Polynomial arches over $\mathbb F_q[t]$: survey, counterexamples, Pellet's formula, large-$q$ behaviour |
| [`code/gf.py`](code/gf.py), [`code/cubic_theorem.py`](code/cubic_theorem.py), [`code/cubic_strict.py`](code/cubic_strict.py), [`code/poly_survey.py`](code/poly_survey.py) | Finite-field arithmetic for any odd prime power; the computational part of the cubic theorem and checks of its inequalities; degrees 4–8 survey |
| [`code/quartic_scan.cpp`](code/quartic_scan.cpp), [`code/quartic_bound_check.py`](code/quartic_bound_check.py) | Computational part of the quartic theorem over all 205 small fields (compiled, OpenMP); exact check of the counting identity and of the three character-sum bounds |
| [`code/small_closed_sets.py`](code/small_closed_sets.py) | Two- and three-element closed sets far beyond direct scanning |
| [`code/closed_scan.cpp`](code/closed_scan.cpp) | Closed sets anywhere in the graph, every even $N$ to a limit |
| [`code/walk_lengths.py`](code/walk_lengths.py) | Rows tested by the walk before success |
| [`code/gaussian_side.py`](code/gaussian_side.py) | Twisted arch restricted to $p\equiv1\pmod 4$ |
| [`code/goldbach_rigidity.py`](code/goldbach_rigidity.py) | Do weak targets cluster? FFT count of all pairs to $4\cdot10^6$ |
| [`results/`](results) | Output of the runs quoted in the text |

Python scripts need only numpy and should be run as `python3 -I code/<script>.py`.
