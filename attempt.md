# An attempt on Goldbach through the prime-pairing arch

**Status: Goldbach's conjecture is not proved here.** I tried to turn the reductio from the June 25, 2016 draft and the GPT conversation into a proof, and I could not. This file explains how far the attempt went, which parts are now theorems, which are measurements, and the exact point where every version stops.

**Follow-up.** [options.md](options.md) works through every further route: polynomial arches, closed sets, an almost-all theorem for the walk, sums of two squares, Siegel zeros, amplification and nearby provable statements. [paper/barriers.pdf](paper/barriers.pdf) collects the rigorous results as a short note.

There are four results.

1. **The chain of new factors can never be infinite, on any arch.** Every move in the drafts stays inside one finite set of primes. In a hypothetical counterexample the search simply cycles forever. That is not a contradiction. (§2)
2. **The reductio has an exact counting form.** On every arch the logarithms of the partners $N-p$ are divided exactly among the Goldbach rows and the prime factors of the composite partners. Standard theorems already determine every part of this division except one number, and the conjecture asks how that number splits. (§3)
3. **A "twisted arch" shows why no divisibility count can finish the job.** Give each row the weight $1+\lambda(N-p)$, where $\lambda$ is Liouville's function. Every Goldbach row gets weight zero. Yet for targets coprime to 3, every count of the form "how many partners are divisible by $d$", for $d\le\sqrt N$, agrees with the real arch within random noise at the sizes tested. For multiples of 3 the agreement is weaker at these sizes, as parity bias predicts. The missing Goldbach weight reappears as extra large prime factors, about two-thirds of it in the rows whose partner is three times a prime. This is Selberg's parity problem, made visible on your arch. (§4)
4. **Your smallest-factor-first rule with backtracking, run to $2^{32}$.** It finds a prime pair from the least eligible seed on every even target from 8 to 4,294,967,294 except the same six that were known below $10^8$. (§5)

Throughout, $N$ is the even target. In the June drafts the apex is $N/2$.

---

## 1. Setting

For an odd prime $p<N$ the **row** of $p$ is the pair $(p,N-p)$. Let

$$U_N=\{p \text{ odd prime}:\ p<N,\ p\nmid N\}.$$

If $p\mid N$ and $N=p+q$ with $q$ prime, then $p\mid q$, so $q=p$ and $N=2p$. Apart from that trivial case, every Goldbach representation uses two primes from $U_N$.

The **June graph** $G_N$ has an arrow $p\to q$ whenever $N-p$ is composite and $q$ is a prime factor of $N-p$. A row whose partner $N-p$ is prime is a **sink**: it is a Goldbach row, and no arrow leaves it.

## 2. Why the chain of new factors cannot run forever

**Lemma 2.1 (closure).** Suppose a move takes an odd integer $m$ with $1<m<N$ and $\gcd(m,N)=1$ and outputs a prime factor $q$ of $m$. Then $q\in U_N$.

*Proof.* $q$ is odd because $m$ is odd, $q\le m<N$, and $q\nmid N$ because $\gcd(m,N)=1$. $\square$

Every move in the six drafts and in the GPT notes is of this kind.

- **June move.** Take $m=N-p$ with $p\in U_N$. Then $\gcd(N-p,N)=\gcd(p,N)=1$.
- **September switch.** Here $T$ is odd, $\gcd(T,N)=1$ and $N+1<T<2N-1$. Take $m=T-N$ or $m=2N-T$. Both equal $\pm T$ modulo $N$, so both are coprime to $N$.
- **The $N-3p$ fallback.** This move explicitly keeps only factors $q\nmid N$.
- **Backtracking.** This changes only the order in which moves are tried.

**Consequence.** Any search assembled from these moves visits only primes in $U_N$, a set with fewer than $N/2$ elements. A run of genuinely new primes therefore stops after at most $|U_N|$ steps, on *every* arch, whether or not $N$ is a sum of two primes. The June 25 conclusion, that the left column would contain infinitely many primes, can never be reached.

Now suppose $N$ were a counterexample. Every partner $N-p$ with $p\in U_N$ would be composite, so a move is always available. The search never stops. It cycles inside $U_N$, and nothing about cycling is contradictory. This is exactly the behaviour seen at 128 or at 2200, where $2200-3=13^3$ and $2200-13=3^7$.

**Lemma 2.2 (the "exhaustion" target is the conjecture itself).** Fix any search built from the moves above that stops only on a prime pair. For even $N\ge8$ the following statements are equivalent.

- (E) If the search exhausts its fresh factors, then some row of the arch is a prime pair.
- (G) $N$ is a sum of two primes.

*Proof.* If (G) holds, the conclusion of (E) is true, so (E) holds. If (G) fails, the search never finds a pair. It has finitely many states, so it exhausts, and the conclusion of (E) is false. $\square$

Bożek's paper states the graph version of this observation: if $N$ is not a sum of two primes, its factorization graph contains an exceptional autonomous component. [Bożek, abstract](https://arxiv.org/abs/1909.09900)

So the "precise target" named at the end of the GPT chat, that exhaustion forces a pair elsewhere, is not a weaker statement. On each arch it is the conjecture. The same holds for any formulation of the reductio that only uses the existence of moves, cycles or closed sets. All of those are perfectly consistent with a counterexample. A contradiction has to come from **counting**: the counterexample arch would need more of something than it can have. §3 sets up that count exactly.

## 3. The counting form of the reductio

### 3.1 An exact identity

For each odd prime $p<N-1$, factor $N-p$. Its logarithm is the sum of $\log q$ over its prime factors $q$, counted with multiplicity. For a prime $q$ dividing $N-p$ write $N-p=kq$. The cofactor $k$ is odd, and the row of $p$ is $p=N-kq$. Sort every contribution $\log q$ by its cofactor $k$.

$$
\boxed{\;L(N)=\theta_1(N)+\sum_{k\ge3\ \mathrm{odd}}\theta_k(N)+P(N)\;}
$$

where

- $L(N)=\sum_p\log(N-p)$, the total weight of the arch.
- $\theta_k(N)=\sum\log q$ over primes $q$ such that $N-kq$ is an odd prime. In particular $\theta_1(N)$ is the log-weighted number of Goldbach rows.
- $P(N)$ is the extra weight from repeated factors, the terms with $q^2\mid N-p$, $q^3\mid N-p$, and so on.

This is an identity, not an estimate. The script checks it on every arch it tests, with a floating-point residual below $2\times10^{-9}$.

**What the identity says about your reductio.** If $N$ had no Goldbach pair, $\theta_1(N)=0$ and the composite partners would carry *all* of $L(N)$ through their prime factors. That is the quantitative form of "the composites keep producing prime factors". The reductio succeeds on $N$ exactly when one can show that the composite rows *cannot* carry all of it:

$$
N \text{ is a sum of two primes}\iff \sum_{k\ge3}\theta_k(N)+P(N)<L(N).
$$

This turns the problem into an **upper bound** problem, and upper bounds are what sieves do best. That is the hopeful part. The rest of this section explains why it still does not close.

### 3.2 Every term except one is already known

Split the factor weight at $Q$. Put $S_{\le Q}(N)$ for the contributions $\log q$ with $q\le Q$ and $k\ge3$, and $S_{>Q}(N)$ for those with $q>Q$.

**Proposition 3.2.** For every $A>0$ there is $B>0$ with the following property. Put $Q=\sqrt N/(\log N)^B$. Then, uniformly for even $N$,
$$
\theta_1(N)+S_{>Q}(N)=M(N)+O_A\!\left(\frac{N}{(\log N)^A}\right),
$$
where
$$
M(N)=\int_2^N\frac{\log(N-t)}{\log t}\,dt-\operatorname{li}(N)\!\!\sum_{\substack{3\le q\le Q\\ q\nmid N}}\frac{\log q}{q-1}-\operatorname{li}(N)\!\!\sum_{\substack{q\ \mathrm{odd}\\ q\nmid N}}\frac{\log q}{(q-1)^2}
$$
is explicit, and $M(N)=\bigl(\tfrac12+o(1)\bigr)N$.

*Proof sketch.* $L(N)$ follows from the prime number theorem with the de la Vallée Poussin error term, by partial summation. Rows with $p>N-N/(\log N)^{A+1}$ are handled separately because $\log(N-t)$ is singular at $t=N$. The term $S_{\le Q}$ equals $\sum_{q\le Q}\log q\,\bigl(\pi(N;q,N)-\mathbf 1[N-q\text{ prime}]\bigr)$ up to the endpoint rows. The Bombieri–Vinogradov theorem, with $B$ chosen from $A$, gives its main term with total error $O(N/(\log N)^A)$; the subtracted indicators total at most $Q\log Q$. In $P(N)$, prime powers $q^j\le Q$ are again covered by Bombieri–Vinogradov, with density $1/\varphi(q^j)$ and $\sum_{j\ge2}1/\varphi(q^j)=1/(q-1)^2$. For $q^j>Q$ with $j\ge2$ use the trivial count $N/q^j+1$. Summed, this is $O(N^{3/4}(\log N)^{B+1})$. Subtract both from $L(N)$ using 3.1. Mertens' estimate gives $M(N)\sim N/2$. [Bombieri–Vinogradov, Koukoulopoulos, Theorem 18.9](https://dms.umontreal.ca/~koukoulo/documents/publications/primes.pdf) $\square$

So on every large arch a single number, about $N/2$, is already fixed by standard theorems. Goldbach asks how it splits between the Goldbach rows, $\theta_1$, and the large prime factors of composite partners, $S_{>Q}$.

The numbers below are exact sums over the whole arch, split at $Q=\sqrt N$. The predicted columns use the main terms above, together with the Hardy–Littlewood formula $\mathfrak S(N)\operatorname{li}(N)$ for $\theta_1$, which is a conjecture.

| $N$ | $L(N)$ | $\theta_1$ (Goldbach) | $S_{\le\sqrt N}$ | $S_{>\sqrt N}$ | $P$ | $\theta_1+S_{>\sqrt N}$ | predicted $M(N)$ | $\theta_1$, Hardy–Littlewood |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^6$ | 1,010,302 | 138,064 | 412,960 | 425,560 | 33,718 | 563,624 | 563,574 | 138,419 |
| $2^{20}$ | 1,059,496 | 108,716 | 466,322 | 440,726 | 43,732 | 549,442 | 549,058 | 108,449 |
| $2^{23}$ | 8,455,690 | 743,430 | 3,795,927 | 3,615,049 | 301,284 | 4,358,479 | 4,362,315 | 745,231 |
| $10^7$ | 10,077,501 | 1,171,022 | 4,250,657 | 4,368,457 | 287,365 | 5,539,479 | 5,540,469 | 1,170,585 |
| $2\cdot3\cdots19$ | 9,776,209 | 3,739,282 | 3,041,299 | 2,968,237 | 27,392 | 6,707,518 | 6,700,794 | 3,738,156 |

The known total, $\theta_1+S_{>\sqrt N}$, is predicted to within 0.1% at every target. The Goldbach share of that total ranges from 17% to 25% for these typical targets. It is 56% for the primorial $2\cdot3\cdots19=9{,}699{,}690$. As $N$ grows the share decays like $2\mathfrak S(N)/\log N$.

### 3.3 How the June walk reaches large primes

The arrows into a prime $q$ come from the rows $p=N-kq$ with $k\ge3$ odd and $N-kq$ prime. Thus a prime $q$ with $N/5<q<N/3$ can be entered **only** from the row whose partner is $3q$. More generally, for $N/(2j+1)<q<N/(2j-1)$ the possible cofactors are $3,5,\dots,2j-1$. A walk that has left its seed never sits above $N/3$, because every factor of an odd composite partner is at most a third of it. The only primes above $N/5$ that a walk can ever enter are those $q$ with $N-3q$ prime, and it enters them from the row of $N-3q$. The rows whose partner is three times a prime are the bridge between the June walk and the top of the arch. They return in §4.

### 3.4 What the reductio would have to prove

By 3.1 and 3.2, Goldbach for a large $N$ is equivalent to an upper bound
$$
S_{>Q}(N)\ <\ M(N)+(\text{a quantity that is } O(N/(\log N)^A)),
$$
which must be accurate to within the Goldbach weight itself: about 20% at $N=10^7$, shrinking like $1/\log N$. Each piece of $S_{>Q}$ is a binary problem of the same type as Goldbach. It counts representations $N=p+kq$ with primes $p$ and $q>Q$ and an odd cofactor $3\le k<N/Q$.

The tools that bound such sums from above lose a constant factor. Brun–Titchmarsh gives a factor 2 for each prime modulus. Selberg's sieve gives roughly 4 for binary prime problems. Selberg also showed that no Brun- or Selberg-type sieve, whatever its weights, can bound the primes from above to within better than a factor 2. That is the parity problem, and §4 shows it directly on the arch. [Parity problem, statement and Selberg's example](https://en.wikipedia.org/wiki/Parity_problem)

## 4. The twisted arch: a counterexample that no divisibility count can see

Let $\lambda(n)=(-1)^{\Omega(n)}$, where $\Omega(n)$ counts prime factors with multiplicity. Give the row of $p$ the weight
$$
w(p)=1+\lambda(N-p)\in\{0,2\}.
$$
The **twisted arch** keeps each row whose partner has an even number of prime factors, counted twice, and deletes every row whose partner has an odd number. It is a weighting of the real arch, not a set of primes.

Three facts are exact.

- **(T1) No Goldbach rows.** A prime partner has $\lambda=-1$, so every Goldbach row has weight 0.
- **(T2) Rows with partner three times a prime are doubled.** If $N-p=kq$ then $w(p)=1-\lambda(k)$. Hence the twisted $\theta_k$ equals $(1-\lambda(k))\theta_k$. It doubles when $k$ has an odd number of prime factors ($k=3,5,7,11,\dots$) and vanishes otherwise ($k=1,9,15,21,\dots$).
- **(T3) The identity 3.1 holds verbatim with these weights**, since each row still splits its own logarithm among its factors.

In the language of the November draft, $V=p(N-p)$ has $\Omega(V)=1+\Omega(N-p)$. The twisted arch keeps exactly the rows with $\Omega(V)$ odd and deletes those with $\Omega(V)$ even. November's Lemma 1 asks for a row with $\Omega(V)<3$, that is $\Omega(V)=2$. That threshold sits precisely on the parity wall. Chen's theorem gives a row with $\Omega(V)\le3$ on every large arch. Getting from 3 to 2 is the step no divisibility count can take. [Chen's theorem](https://en.wikipedia.org/wiki/Chen%27s_theorem); an explicit version holds for every even number above $\exp(\exp(32.7))$. [Johnston, Bordignon and Starichkova](https://arxiv.org/abs/2207.09452)

**Measured: the twisted arch has the same small-divisor counts.** For each odd $d\le\sqrt N$ let $R_d$ be the number of rows with $d\mid N-p$, and $W_d$ the twisted weight of those rows. If the twisted arch were indistinguishable from the real one, the discrepancy $z_d=|W_d-R_d|/\sqrt{R_d}$ would behave like the absolute value of a standard normal: median 0.674, below 2 about 95% of the time.

| $N$ | moduli with $R_d\ge100$ | median $z_d$ | share with $z_d<2$ | $\sum_p\lambda(N-p)$ | rows |
|---:|---:|---:|---:|---:|---:|
| $10^6$ | 353 | 0.75 | 95.5% | −225 | 78,497 |
| $2^{20}$ | 468 | 0.61 | 96.8% | 202 | 82,024 |
| $2^{23}$ | 1,447 | 0.64 | 97.6% | −94 | 564,162 |
| $10^7$ | 1,264 | 0.67 | 95.4% | −1,218 | 664,578 |

**Is this typical?** The four targets above are all coprime to 3. A fixed random sample of 100 even targets from $[10^6,2\cdot10^6]$ (seed 2016, `code/twisted_sample.py`) gives the following.

| Sample | Targets | median of median $z_d$ | median share with $z_d<2$ | twisted $S_{>\sqrt N}$ as share of real $\theta_1+S_{>\sqrt N}$ |
|---|---:|---:|---:|---|
| $3\nmid N$ | 62 | 0.68 | 96.0% | median 99.4%, lowest 98.2% |
| $3\mid N$ | 38 | 1.45 | 75.5% | median 96.4%, lowest 90.2% |

For targets coprime to 3 the agreement is as close as pure noise allows. For multiples of 3 it is visibly weaker at this size. Every partner then avoids the factor 3, so partners have fewer prime factors and $\lambda$ is biased toward $-1$. The primorial below is the extreme case of the same effect.

**Measured: where the Goldbach weight goes.**

| $N$ | real $\theta_1$ | twisted $\theta_1$ | real $S_{>\sqrt N}$ | twisted $S_{>\sqrt N}$ | real $\theta_1+S_{>\sqrt N}$ | real $\theta_3$ | twisted $\theta_3$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^6$ | 138,064 | 0 | 425,560 | 558,678 | 563,624 | 92,132 | 184,264 |
| $2^{20}$ | 108,716 | 0 | 440,726 | 547,781 | 549,442 | 72,201 | 144,401 |
| $2^{23}$ | 743,430 | 0 | 3,615,049 | 4,348,399 | 4,358,479 | 494,400 | 988,800 |
| $10^7$ | 1,171,022 | 0 | 4,368,457 | 5,510,941 | 5,539,479 | 779,622 | 1,559,244 |

$L$ and $S_{\le\sqrt N}$ agree between the two arches to within 1.2%, and $P$ to within 2.2%. Those differences are the size of the random fluctuation. The twisted large-factor weight absorbs 99.1–99.8% of the known total $\theta_1+S_{>\sqrt N}$. The Goldbach rows have vanished, and the composite partners carry the whole weight without strain. About two-thirds of the shift comes from the doubled rows with partner $3q$; at $2^{20}$ and $2^{23}$, where $5\nmid N$, most of the rest comes from partners $5q$.

**What this means for the reductio.** An argument whose ingredients are the identity 3.1 and the counts of rows divisible by each small $d$ proves the same conclusion for the real arch and for the twisted arch. The twisted arch has no Goldbach rows. So such an argument cannot prove PRIMEROW. In particular, no upper bound for $S_{>Q}$ derived from that information can be smaller than its twisted value, which is the whole known total. That is exactly too weak by $\theta_1$, the quantity one is trying to show is positive.

**Status of this section.** The three exact facts are theorems. The agreement of divisor counts is a measurement. Proving it in general would require Liouville cancellation along the arch in progressions, a Chowla-type statement for shifted primes that is open. The agreement also visibly fails at moderate size for highly composite targets. At the primorial $9{,}699{,}690$ every partner avoids all primes up to 19. Its partners have few prime factors, and $\lambda$ is biased: the median $z_d$ is 10. That bias is expected to fade only very slowly as $N$ grows. The argument is therefore the parity *heuristic*, in the precise form Selberg identified, and not a theorem that no proof exists. Parity-breaking methods do exist, as in Friedlander–Iwaniec's primes of the form $a^2+b^4$, but they require bilinear information that nobody knows how to obtain on a single arch. [Friedlander and Iwaniec, *Asymptotic sieve for primes*, Annals 1998](https://arxiv.org/abs/math/9811186)

## 5. Smallest factor first, then backtrack, to $2^{32}$

This is the rule proposed at the end of the GPT chat. Start at the least odd prime $b$ not dividing $N$. At a prime $p$, test $N-p$. If it is composite, try its distinct prime factors in increasing order and skip primes already visited in this arch. When a branch runs out, return to the most recent untried choice. The search **exhausts** when nothing is left to try. The visited set is then closed: every partner is composite and every factor has already been visited.

The program stores the smallest prime factor of every odd number below $2^{32}$ in 16 bits, about 4 GB, and runs the search on every even target. It reproduces the earlier counts exactly at $10^6$ and at $1.2\times10^8$: 22,380,253 / 37,619,738 / 6.

| Even targets $8\le N\le 4{,}294{,}967{,}294$ | Count |
|---|---:|
| The least-factor walk alone reaches a prime pair | 696,068,106 |
| Backtracking is needed, then a prime pair is reached | 1,451,415,532 |
| The search exhausts: closed set, no prime pair | 6 |
| **Total** | **2,147,483,644** |

The six exhausted targets are 128, 1,718, 1,862, 1,928, 2,200 and 6,142, with closed sets of 8, 28, 21, 14, 2 and 10 primes. They are exactly the targets Bożek found below $10^8$, and none appears between 6,142 and $2^{32}$. Each of the six has a prime pair elsewhere on its arch, and the $N-3p$ fallback from the earlier notes escapes each one. The busiest search visited 329 distinct primes, at $N=3{,}379{,}002{,}608$. The run took 25 minutes on two cores. Bożek looked for closed sets anywhere in the graph; this scan follows only the search from the prescribed seed. [Bożek, *Exceptional autonomous components of Goldbach factorization graphs*](https://arxiv.org/abs/1909.09900)

### 5.1 Restarting from an unvisited prime

A natural repair, suggested after this note was first written: when the search exhausts, restart it from any prime in $U_N$ not yet visited. Below $2^{32}$ this is needed only at the six targets above. Restarting from the smallest unvisited prime, `code/restart_search.py` gives the following.

| $N$ | Start points | Prime pair found | Primes that can never reach a pair by moves | Primes above $N/3$ |
|---:|---|---|---:|---:|
| 128 | 3, 17, 19 | $19+109$ | 22 of 29 | 17 |
| 1,718 | 3, 19 | $19+1{,}699$ | 144 of 265 | 161 |
| 1,862 | 3, 23 | $613+1{,}249$ | 135 of 280 | 169 |
| 1,928 | 3, 19 | $127+1{,}801$ | 113 of 291 | 177 |
| 2,200 | 3, 7 | $491+1{,}709$ | 6 of 324 | 197 |
| 6,142 | 3, 11 | $11+6{,}131$ | 193 of 797 | 491 |

One restart suffices except at 128, where the first restart, 17, is wasted: $128-17=3\cdot37$ and $128-37=7\cdot13$ both lead back into the trap. The trapped region is far larger than the closed set itself, because many primes feed only into it. At 1,718 more than half of all candidates can never reach a pair by moves.

Restarting makes the search **complete**: it finds a pair whenever one exists. That is also why it cannot supply the proof. A prime above $N/3$ never receives an arrow, since every factor of a composite partner is at most a third of it, so a restart is the only way such a prime is ever tested. In a counterexample the algorithm would restart roughly $2N/(3\log N)$ times, try every prime, and stop with nothing. Stopping after trying everything is no more contradictory than cycling forever. Proving that the restarted search always succeeds is the same as proving Goldbach, exactly as in Lemma 2.2.

The computation supports the rule but is not evidence of a proof. By Lemma 2.2, proving that the search never exhausts beyond 6142 would prove Goldbach. In fact it would prove something stronger, because Goldbach does not rule out closed sets like those at 128 and 2200.

## 6. What a proof along these lines would need

Each version in the drafts stops at the same place for the same reason.

- **June 21, row counting.** Comparing how many primes sit on each side needs the *intersection* of two sets of positions. Counting each side separately cannot give it.
- **June 25 and the chat, fresh factors.** Lemma 2.1: the walk lives in a finite set, so it cycles. Lemma 2.2: "exhaustion forces a pair" is the conjecture.
- **September, row switching.** It is a richer set of moves, but by Lemma 2.1 it has the same closure. On large arches it provably reaches every eligible prime up to $c\sqrt N$, yet a reachable state guarantees nothing about whether its row is a pair.
- **November, $\Omega(V_k)<3$.** This sits exactly on the parity wall, as §4 shows. Chen reaches $\Omega\le3$.
- **April, boxes.** It is a counting argument using only which rows are prime on each side. The $N=98$ example in the earlier notes refutes the combinatorial step, and §4 explains why no such count suffices.

A proof by counting has to show that the composite rows cannot carry the arch's full logarithmic weight. By §4, it must use information that distinguishes partners with an even number of prime factors from those with an odd number. The known framework for that is Friedlander and Iwaniec's asymptotic sieve. It needs a level of distribution above $2/3$ and a bilinear Möbius-cancellation hypothesis for the sequence being sifted. For the partners $N-p$ of a single arch, Bombieri–Vinogradov gives level $1/2$. Results beyond $1/2$ exist only for specially weighted versions and stay below $2/3$. The bilinear condition is unknown. Kevin Ford also showed that distribution information at any fixed level below 1 is not enough even for the weaker conclusions of Bombieri's asymptotic sieve, which concern numbers with at least two prime factors. [Ford, *On Bombieri's asymptotic sieve*](https://arxiv.org/abs/math/0401215)

I also tried four other routes during this attempt. Each fails, for the reason given.

- **Pigeonhole on least factors.** Map each row to the least prime factor of its partner, a prime below $\sqrt N$. There are far more rows than such primes, but each prime $q$ can receive about $\pi(N)/q$ rows, and the capacities add up to more than enough. Deciding whether they add up to *exactly* enough is the sieve of Eratosthenes at level $\sqrt N$. The linear sieve's lower-bound function vanishes there.
- **Prime valuations of $\prod_p(N-p)$, in the style of Erdős's proof of Bertrand's postulate.** For a factorial the valuations are given by Legendre's formula. For a product over primes they are prime counts in progressions to moduli near $N/3$, which is the unknown $S_{>Q}$ again.
- **A smallest counterexample.** Using $N-2r=p+q$ for smaller even numbers produces $N=p+q+2r$, a ternary sum. The descent never returns to a binary one.
- **Ruling out small closed sets one size at a time.** A closed set $\{p,q\}$ requires $q^a-q=p^b-p$, as with $13^3-13=3^7-3$ at 2200. Bożek proved that 2200 is the only target with a two-element exceptional component. I know of no comparable result for larger sets whose primes change with $N$. A classification of small closed sets would not settle the question anyway, because in a counterexample the whole of $U_N$, about $N/\log N$ primes, is closed.

## 7. Reproducing

All scripts are in [`code/`](code). Python needs only numpy. Run every Python script with `-I`.

| Script | What it does | Run time |
|---|---|---|
| `verify_earlier_claims.py` | 36 exact checks of the worked examples in the chat and the earlier notes, including the six fallback escapes | 1 s |
| `conservation.py` | Identity 3.1, the predicted main terms, the twisted arch and the divisor-count comparison. Writes `results/conservation.json` | 15 s for five targets up to $10^7$ |
| `restart_search.py` | §5.1: restarts on the six trapped targets. Writes `results/restart_six.txt` | 1 s |
| `twisted_sample.py` | The random-sample check in §4. Writes `results/twisted_sample.txt` | 1 min |
| `backtrack_scan.cpp` | §5. Output in `results/backtrack_scan_2pow32.txt` | 25 min to $2^{32}$ on two cores; needs 4.3 GB of RAM |

```
python3 -I code/verify_earlier_claims.py
python3 -I code/conservation.py 1000000 1048576 8388608 9699690 10000000
g++ -O3 -march=native -fopenmp -o backtrack_scan code/backtrack_scan.cpp
./backtrack_scan 4294967294
```
