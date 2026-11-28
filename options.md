# Every option, worked through

This note follows [attempt.md](attempt.md). There I showed that every search built from the drafts' moves is consistent with a counterexample, and that counting arguments based on divisibility run into the parity problem. Here I work through each route that might get past those obstacles, plus several that came up along the way (§7 and the list at the end). **None of them proves Goldbach.** Each section says what was established, what was measured, and why the route stops.

| Route | Outcome |
|---|---|
| 0. **Complete theorems (polynomial analogue)** | Every monic cubic over every odd finite field is a monic irreducible cubic plus a monic irreducible quadratic, except 8 polynomials over $\mathbb F_3$. Every monic quartic is a monic irreducible quartic plus a monic irreducible cubic, except 6 over $\mathbb F_3$. Proofs and data: [polynomial_goldbach.md](polynomial_goldbach.md), [paper/goldbach_low_degree.pdf](paper/goldbach_low_degree.pdf). |
| 1. The arch over polynomials $\mathbb F_q[t]$ | **Genuine counterexamples exist** in $\mathbb F_3[t]$ that satisfy every lemma of the June drafts. Parity there is algebraic (Pellet's formula), which is why the large-$q$ case is provable. |
| 2. Closed sets | A new lemma: the largest member of a closed set is entered from at most one other member. There are no two- or three-element closed sets with members below 1,000 for any $N\le10^{30}$, apart from $\{3,13\}$ at 2,200. Searching the whole graph for every even $N\le3\cdot10^8$ finds closed sets only at Bożek's six targets. |
| 3. An almost-all theorem for the walk | The walk tests about $\tfrac12\log N$ rows before succeeding, just like independent trials. The restart variant needs at most 1,205 starting points for every even $N\le4\cdot10^{18}$. A proof for the pure walk is out of reach for a stated reason. |
| 4. Sums of two squares | Restricting one prime to $a^2+b^2$ leaves the parity obstruction intact, both measured and in the analysis. |
| 5. The Siegel-zero dichotomy | It cuts the wrong way. If a Siegel zero existed, the predicted count for some even numbers would lose its main term, so any proof has to survive that world. |
| 6. From one counterexample to many | Weak targets don't cluster. Neighbours of the 1,000 weakest targets are normal. |
| 7. Nearby provable statements | Two primes plus a few powers of 2; Chen; almost all $N$. Each shows which ingredient the binary problem is missing. |

---

## 1. The arch over polynomials

**Set-up.** Fix an odd prime $q$ and a monic polynomial $F\in\mathbb F_q[t]$ of degree $n$. A row is $(H,F-H)$, where $H$ is monic irreducible of degree $1,\dots,n-1$. Its partner $F-H$ is monic of degree $n$. $F$ has a **Goldbach representation** if some partner is irreducible, that is, $F=G+H$ with both monic irreducible. This is the analogue that Bender and Pollack study. [Bender and Pollack, *On quantitative analogues of the Goldbach and twin prime conjectures over* $\mathbb F_q[t]$](https://arxiv.org/abs/0912.1702)

Every lemma of the June 25 draft holds here.

- Factors of a reducible partner have smaller degree, so they lie in the left column.
- $H\mid F-H$ if and only if $H\mid F$. This is Lemma 3(a).
- If $D\nmid F$, then $D$ cannot divide both $H$ and $F-H$. This is Lemma 3(b).
- Irreducibles of every degree exist, the analogue of Bertrand–Chebyshev used on June 21.
- The set of states is finite.

**Result: counterexamples exist.** `code/ffq_arch.py` checks every monic target. A separate factorisation in sympy confirms all nine counterexamples (`code/ffq_confirm.py`).

| Field | Degree $n$ | Targets | Targets with **no** representation | Smallest number of representations |
|---|---:|---:|---:|---:|
| $\mathbb F_3$ | 3 | 27 | 2 | 0 |
| $\mathbb F_3$ | 4 | 81 | 3 | 0 |
| $\mathbb F_3$ | 5 | 243 | 3 | 0 |
| $\mathbb F_3$ | 6 | 729 | **1**: $t^6+t^4+t^3+t^2+2t+2$ | 0 |
| $\mathbb F_3$ | 7, 8, 9 | 2,187; 6,561; 19,683 | 0 | 6; 14; 42 |
| $\mathbb F_5$ | 2–7 | up to 78,125 | 0 | 310 at $n=7$ |
| $\mathbb F_7$ | 2–6 | up to 117,649 | 0 | 508 at $n=6$ |

The degree-6 target has 80 rows. All 80 partners are reducible. For example, the partner of $t^2+t+2$ is $(t+1)^3\,t\,(t^2+1)$. The June walk cycles from every one of the 80 starting rows, and the largest set it visits has 17 elements.

**Two of them fail purely because of parity.** By Stickelberger's theorem, an irreducible partner of degree $n$ must have $\chi(\operatorname{disc})=(-1)^{n-1}$. For both degree-3 counterexamples, *every* partner has the opposite sign, so no row can be a prime pair for a purely algebraic reason. That is Selberg's parity obstruction, realised as an actual failure of Goldbach in a sibling ring. The counterexamples of degrees 4–6 are different: a third of their rows pass the parity test (4 of 14, 8 of 32, 28 of 80), but every such partner splits into three or more factors (`code/ffq_parity_obstruction.py`).

**What this settles.** Any argument that uses only the features listed above would prove a false statement in $\mathbb F_3[t]$. The June 21 and June 25 arguments are of that kind: they use unique factorisation, reflection, finiteness and the existence of primes of each size. A proof over the integers has to use something these polynomial rings lack in small degree. In practice that means quantitative prime counting with error terms strong enough to kick in for large $N$. Over $\mathbb F_3$ there are none at degrees 7, 8 and 9: small exceptions stop, as they tend to.

**Why the large-$q$ case is provable: Pellet's formula.** For squarefree monic $f$ of degree $n$ and odd $q$,
$$\mu(f)=(-1)^n\,\chi\bigl(\operatorname{disc} f\bigr),$$
where $\chi$ is the quadratic character of $\mathbb F_q$. I checked it on every squarefree monic polynomial of degree 2–5 over $\mathbb F_3$ (240), degree 2–4 over $\mathbb F_5$ (620) and over $\mathbb F_7$ (2,394).

So in $\mathbb F_q[t]$ the parity of the number of prime factors is an algebraic function of the coefficients. Along the arch, the twisted weight $1+\lambda(F-H)$ becomes a character of a polynomial in the coefficients of $H$. Character sums of polynomials cancel by Weil-type bounds, and that removes the parity obstruction as $q$ grows. The table shows it at degree 4 (`code/ffq_parity.py`).

| $q$ | rows per target | lowest share of rows that are prime pairs | highest share | mean $\lvert$Liouville bias$\rvert$ along an arch |
|---:|---:|---:|---:|---:|
| 3 | 14 | 0 | 0.64 | 0.28 |
| 5 | 55 | 0.11 | 0.55 | 0.076 |
| 7 | 140 | 0.15 | 0.44 | 0.076 |
| 11 | 506 | 0.19 | 0.35 | 0.027 |
| 13 | 819 | 0.20 | 0.35 | 0.023 |

The share of prime-pair rows tends to $1/n=0.25$ for *every* target. That is pointwise Goldbach, the integer statement we can't prove. **Over the integers no analogue of Pellet's formula is known.** Nothing expresses $\lambda(N-p)$ through a character of an algebraic quantity attached to $p$. This is the most precise description I can give of the missing ingredient.

## 2. Closed sets

A closed set $T$ for the target $N$ is a finite set of odd primes not dividing $N$ with two properties. For each $x\in T$, $N-x$ is composite, and every prime factor of $N-x$ is in $T$. Bożek proved that a counterexample forces such a set and that 2,200 is the only target with a two-element one. [Bożek](https://arxiv.org/abs/1909.09900)

**Lemma 2.1 (top element).** Let $r=\max T$. Then $r$ divides $N-x$ for at most one $x\in T$. More generally, a member $s\in T$ divides the partner of at most one smaller member.

*Proof.* $s\nmid N-s$ because $s\nmid N$. If $s\mid N-x$ and $s\mid N-y$ with $x\neq y$ both smaller than $s$, then $s\mid x-y$ with $0<|x-y|<s$. $\square$

**Corollary 2.2 (three elements).** Let $T=\{p<q<r\}$ be closed with every member a factor of some other member's partner. Then $r$ divides exactly one of $N-p$ and $N-q$. The other partner is a pure prime power: $N-q=p^b$ if $r\mid N-p$, and $N-p=q^a$ if $r\mid N-q$, with exponent at least 2.

*Proof.* $N-p$ is built from $q,r$ and $N-q$ from $p,r$. By Lemma 2.1, $r$ divides at most one of them, and $r$ must divide one because $r$ is a factor of some partner. The other partner then has a single prime factor and is composite. $\square$

**Search far beyond direct scanning.** For a set of two or three primes, each partner is a product of powers of the other members. Fixing the members and running through those products determines $N$ (`code/small_closed_sets.py`).

| Members below | $N$ up to | Two-element closed sets | Three-element closed sets |
|---:|---:|---|---:|
| 1,000 | $10^{30}$ | only $\{3,13\}$ at 2,200 | **none** |
| 200 | $10^{100}$ | only $\{3,13\}$ at 2,200 | **none** |

As a check, with members up to 2,200 and $N\le10^4$ the search finds the four three-element closed sets at 2,200. They are $\{3,13\}$ together with 1,471, 1,693, 2,083 or 2,161, primes whose partners $729=3^6$, $507$, $117$ and $39$ lead straight back into $\{3,13\}$. None of the four is strongly connected.

**Closed sets anywhere in the graph.** The seed scan in attempt.md §5 only follows the search from one starting prime. `code/closed_scan.cpp` finds every closed set anywhere in the graph, using this reduction. From a bad vertex, repeatedly taking the *least* prime factor of the partner stays among bad vertices below $\sqrt N$ and eventually cycles. So it is enough to test one vertex of each such cycle.

For every even $N$ from 8 to 300,000,000 it examined 117,616,690 least-factor cycles. Closed sets with no prime pair occur at exactly 128, 1,718, 1,862, 1,928, 2,200 and 6,142, Bożek's six targets. This independently confirms his count below $10^8$ and extends it to $3\cdot10^8$. The run took 19 minutes on two cores (`results/closed_scan_3e8.txt`).

**Why size-by-size classification can't finish the job.** In a counterexample the whole of $U_N$, about $N/\log N$ primes, is closed. Ruling out small closed sets says nothing about large ones. Closed sets with fixed members occur for only finitely many $N$, by the $S$-unit theorem in the earlier notes. Members that grow with $N$ need Pillai-type results that don't exist for three or more primes.

## 3. An almost-all theorem for the smallest-factor-first walk

**What the walk does.** Here are 3,000 random targets in each range (`code/walk_lengths.py`).

| Range | Mean rows tested | Median | Max | Mean $/\log N$ |
|---|---:|---:|---:|---:|
| $[10^4,2\cdot10^4]$ | 4.31 | 3 | 43 | 0.45 |
| $[10^5,2\cdot10^5]$ | 5.75 | 3 | 57 | 0.48 |
| $[10^6,2\cdot10^6]$ | 6.86 | 4 | 65 | 0.48 |
| $[10^7,2\cdot10^7]$ | 8.51 | 5 | 108 | 0.52 |

The walk behaves like a sequence of independent trials, each succeeding with probability about $2\mathfrak S(N)/\log N$. A proof would have to control about $\log N$ nearly independent rows chosen by the walk itself.

**Why the pure walk resists an almost-all proof.** The earlier notes show that for almost all $N$ the walk connects any two primes below about $\log\log N/\log\log\log N$ in two steps. From those, the next rows are the factors of $N-r$ for those small $r$. The expected number of prime pairs among them is about $(\log\log N)^2/\log N\to0$. Each further level multiplies the number of rows by only a few factors. Reaching $\log N$ rows needs a number of levels that grows with $N$, and no sieve or equidistribution theorem controls conditions nested that deeply. The September switches avoid this. Choosing $T$ as a multiple of $br$ turns the search into Goldbach in a fixed residue class, where Salmensuu's mean-value theorem applies. That is why the earlier notes could prove density one for the switching rule but not for the pure walk.

**The restart variant is easy to bound.** With restarts from the smallest unvisited prime, the search has tested every prime below its current starting point. It therefore succeeds no later than the smallest prime $p$ with $N-p$ prime. Oliveira e Silva, Herzog and Pardi found that for every even $4<N\le4\cdot10^{18}$ that prime is at most 9,781. So the restart variant needs **at most 1,205 starting points on every even number up to $4\cdot10^{18}$**, and at most three below $2^{32}$ (attempt.md §5.1). [Oliveira e Silva, Herzog and Pardi](https://www.ams.org/journals/mcom/2014-83-288/S0025-5718-2013-02787-1) This proves nothing beyond the computation itself.

## 4. Sums of two squares on one side

Restrict the arch to rows whose smaller prime is $p\equiv1\pmod4$, a norm $a^2+b^2$ of a Gaussian prime. Friedlander and Iwaniec broke parity for sequences of norms, so this is the natural place to try (`code/gaussian_side.py`).

| $N$ | rows with $p\equiv1\pmod4$ | Goldbach rows among them | their twisted weight | median $z_d$ | share $z_d<2$ | twisted large-factor weight / real $\theta_1+S_{>\sqrt N}$ |
|---:|---:|---:|---:|---:|---:|---:|
| $10^6$ | 39,175 | 5,402 | 0 | 0.77 | 91.2% | 99.1% |
| $2^{20}$ | 40,952 | 4,239 | 0 | 0.66 | 95.0% | 99.5% |
| $2^{23}$ | 281,911 | 24,928 | 0 | 0.64 | 95.9% | 99.7% |
| $10^7$ | 332,180 | 38,807 | 0 | 0.75 | 93.2% | 99.5% |

The obstruction is unchanged. The analysis explains why. The norm structure sits on $p$, but the primality we can't see is on the partner $N-p$. Making it visible requires a bilinear estimate of the form
$$\sum_{w,z\in\mathbb Z[i]}\alpha_w\beta_z\,\Lambda\bigl(N-|wz|^2\bigr).$$
By the circle method, this is $\int S(\theta)e(-N\theta)\,B(\theta)\,d\theta$, where $B(\theta)=\sum\alpha'_m\beta'_n e(mn\theta)$ with $m=|w|^2$, $n=|z|^2$. The standard minor-arc argument bounds this by $\sup|B|\cdot\int|S|$. Here $\int|S|\le(N\log N)^{1/2}$ by Cauchy–Schwarz, and a bilinear bound saves at most a square root, $\sup|B|\gg N^{1-\delta}$ with $\delta\le\tfrac12$. The product beats the main term $N/\log N$ only if $\delta>\tfrac12$. That is the same square-root barrier that blocks the binary problem itself. The Gaussian structure does not touch it.

## 5. The Siegel-zero dichotomy

Siegel zeros break parity for twin primes: Heath-Brown showed that infinitely many Siegel zeros would give infinitely many twin primes. For Goldbach, Matomäki and Merikoski work out what happens. If $L(s,\chi)$ has a real zero $\beta_0=1-1/(\eta\log q)$, then for every even $h\ge q^{10}$ the weighted Goldbach count equals $h\,\mathfrak S_h$ times a correction factor depending on $h$ and $q$, up to an error that is small when $\eta$ is large. The correction can **vanish** for some $h$. Conversely, one even $h$ with roughly the expected count rules out the zero. [Matomäki and Merikoski, *Siegel zeros, twin primes, Goldbach's conjecture, and primes in short intervals*](https://arxiv.org/abs/2112.11412)

So the dichotomy does not help. If Siegel zeros exist, some even numbers would have far fewer representations than predicted, though not necessarily none. A proof that also gives roughly the right count would settle the Landau–Siegel problem along the way. A proof of bare existence is not ruled out by this, but it must work even in a world where the main term vanishes at some targets. The same mechanism explains the polynomial picture in §1. A Siegel zero makes $\lambda$ resemble a character $\chi$, a weak integer stand-in for Pellet's formula, and that is exactly when parity becomes breakable.

## 6. From one counterexample to many

The exceptional set has size at most $X^{7/12+\varepsilon}$. [Perelli and Pintz, citing Althöfer and Pintz](https://arxiv.org/abs/2610.29470) If one counterexample forced more than that many others, we would have a contradiction. That would need some smoothness in the Goldbach count. `code/goldbach_rigidity.py` counts all pairs for every even $N$ from $10^6$ to $4\cdot10^6$ with an FFT and normalises by $\mathfrak S(N)N/\log^2N$ and a local average.

- Every target lies within 3.3% of its local trend, with standard deviation 0.5%.
- The 1,000 weakest targets average 2.15% below trend. Their neighbours $N\pm2$ average +0.09%.
- The correlation between $N$ and $N+2k$ is between −0.04 and +0.04. After removing residue-class effects modulo 27,720 it is −0.004 at $N+2$.
- One second-order effect: targets $N\equiv1\pmod3$ sit 0.14% above trend and $N\equiv2\pmod3$ sit 0.14% below. That fits the Chebyshev bias of primes modulo 3, since $N\equiv1$ needs two primes from the more common class $2\pmod3$.
- Under $N\mapsto2N$ and $N\mapsto3N$ there is a weak **negative** correlation. It is about −0.09 after removing residue-class means modulo 27,720, and still −0.08 after also removing them modulo each prime from 13 to 47. I did not find its source. Negative means a weak $N$ predicts a slightly *strong* $2N$. That is the opposite of amplification.

No mechanism ties a counterexample to other targets. Amplification would need a structural map, and I found none.

## 7. Nearby statements that are provable, and what each has that Goldbach lacks

- **Two primes plus a few powers of 2.** Every large even number is $p+q+2^{k_1}+\dots+2^{k_K}$ with $K$ bounded: Pintz and Ruzsa have 8, and a 2026 preprint claims 6. [Six powers of 2](https://arxiv.org/abs/2610.15784) The powers of 2 add a third, very sparse but highly structured summand. That gives the circle method the averaging it needs to control the exceptional set.
- **Chen's theorem.** $N=p+P_2$, the parity-blind neighbour of Goldbach (§4 of attempt.md).
- **Almost all $N$**, with at most $X^{7/12+\varepsilon}$ exceptions. Averaging over $N$ supplies what a single arch lacks.
- **Large $q$ in $\mathbb F_q[t]$** (§1). Algebraic parity is available there.

Each of these adds one of three things that a single integer arch lacks: an extra variable to average over, a tolerance for two prime factors, or an algebraic handle on parity.

## Other ideas considered along the way

- **Lift through polynomials over $\mathbb Z$.** Every polynomial in $\mathbb Z[x]$ of degree at least 1 is a sum of two irreducibles (Hayes). Evaluating at an integer $a$ with $F(a)=N$ would need both summands to take prime values at $a$. That is a case of Schinzel's Hypothesis H, harder than Goldbach.
- **Ternary to binary.** Helfgott's theorem writes every odd number as three primes. Forcing one of the three to be 3 is the binary problem again.
- **Bożek's stronger conjecture**, that no closed set exists beyond 6,142. It is stronger than Goldbach, so it can't be a stepping stone. The scans support it: from the seed to $2^{32}$ and anywhere in the graph to $3\cdot10^8$.
- **Formalisation.** The closure lemma, the top-element lemma and the $\mathbb F_3[t]$ counterexamples are finite or elementary statements. Formalising them in Lean would fit the planned Formal Conjectures contribution.

## Round 2 (November 28)

**How the function-field case was actually proved.** For $q$ fixed with $q>685{,}090\,p^2$ and degree $\to\infty$, Sawin and Shusterman proved the twin-prime analogue over $\mathbb F_q[T]$, and their proof also gives the Goldbach analogue. [Sawin–Shusterman, Remark 1.2](https://arxiv.org/abs/1808.04001) The key step, in their words, is that on certain special subspaces the Möbius function "can be mimicked by Dirichlet characters". As I understand it, the subspaces come from characteristic $p$. Adding a $p$-th power to $f$ does not change $f'$, so by Pellet's formula $\mu$ becomes a character of a norm form along those directions. This is the mechanism §1 pointed to, now as a theorem. Over $\mathbb Z$ the analogue would be a large structured family of shifts along which $\lambda(n)$ agrees with a Dirichlet character. There is no derivative or Frobenius to produce one. The only known situation where $\lambda$ looks like a character is a Siegel zero, and §5 shows that Goldbach's main term can vanish there.

**Minimal counterexample.** Suppose $N$ is the least even number $>2$ that is not a sum of two primes. Then every $N-2j$ has a representation $p+q$, and every such representation must have $p+2j$ and $q+2j$ composite. This gives nothing new. Taking $q=3$ and $j=(N-p-3)/2$ already turns these conditions into "$N-p$ is composite for every prime $p\le N-5$", which is the hypothesis itself. Knowing Goldbach below $N$ adds no leverage at $N$.

**Chen plus the arch.** In a counterexample, Chen's lower bound still holds: $\gg N/\log^2N$ partners are products of exactly two primes. The sieve's upper and lower bounds for "prime or semiprime" partners stay consistent with having no primes at all. This is the parity barrier again (attempt.md §4).

**Loose end.** The weak negative correlation between $N$ and $2N$ in §6 is still unexplained. One candidate is Chebyshev-type biases modulo primes $\ell>47$. These favour $\chi_\ell(N)=+1$, and $\chi_\ell(2N)=\chi_\ell(2)\chi_\ell(N)$. I have not tested it, and it would not bear on a proof.

## Where this leaves the attempt

The arch reductio, in every form, is either equivalent to Goldbach (§2 of attempt.md) or blocked by parity (§4 there). The polynomial counterexamples in §1 show this concretely: the drafts' premises are compatible with failure. A proof would need a genuinely new parity-breaking ingredient for the partners $N-p$ of a single arch, something like an integer analogue of Pellet's formula or a bilinear estimate beating the square-root barrier. Nobody currently knows how to obtain either. The most solid outputs of this project are the barrier results themselves, collected in [paper/barriers.pdf](paper/barriers.pdf).
