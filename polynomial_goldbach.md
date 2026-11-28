# Goldbach for cubic polynomials over every odd finite field

This is the one route in [options.md](options.md) that ends in a complete theorem. It lives in the polynomial world, not the integers, so it says nothing directly about the classical conjecture. It does settle the polynomial analogue completely in degree 3, with an explicit threshold and a full list of exceptions.

## Statements

Let $q$ be an odd prime power and $F\in\mathbb F_q[t]$ monic of degree $n$. A **representation** of $F$ is $F=G+H$ with $G$ monic irreducible of degree $n$ and $H$ monic irreducible of degree $<n$. It is **strict** if $\deg H=n-1$, the convention of Bender and of Bender–Pollack. [Bender](https://arxiv.org/abs/0809.4381) · [Bender–Pollack](https://arxiv.org/abs/0912.1702)

**Theorem A (degree 2).** For every odd $q$, every monic quadratic has a strict representation.

**Theorem B (degree 3).** Let $q$ be odd.
1. Every monic cubic over $\mathbb F_q$ has a representation, except exactly $t^3+2t+1$ and $t^3+2t+2$ over $\mathbb F_3$.
2. Every monic cubic over $\mathbb F_q$ has a **strict** representation, a monic irreducible cubic plus a monic irreducible quadratic, except exactly these eight over $\mathbb F_3$:
$$t^3+2t+1,\ t^3+2t+2,\ t^3+t^2+2,\ t^3+t^2+t+2,\ t^3+t^2+2t+1,\ t^3+2t^2+2,\ t^3+2t^2+t+2,\ t^3+2t^2+2t.$$

For comparison, Bender's general theorem gives strict representations once $q>3n^4\cdot16^{n^4}(n+1)^{8n^4+1}$. For $n=3$ that is about $10^{490}$. As far as I could find, no explicit result for cubics existed beyond that.

## Proofs

Throughout, $\chi$ is the quadratic character of $\mathbb F_q$. We use Weil's bound: if $f\in\mathbb F_q[x]$ has degree $d$ and is not a constant times a square, then $\bigl|\sum_{x\in\mathbb F_q}\chi(f(x))\bigr|\le(d-1)\sqrt q$. [Lidl–Niederreiter, *Finite Fields*, Thm. 5.41] A polynomial of degree at most 3 is irreducible iff it has no root in $\mathbb F_q$. A monic quadratic $t^2+ut+v$ is irreducible iff $\chi(u^2-4v)=-1$.

**Theorem A.** Take $H=t+a$. Then $F-H=t^2+(b-1)t+(c-a)$ has discriminant $(b-1)^2-4c+4a$, which runs through all of $\mathbb F_q$ as $a$ does. Choose $a$ to make it a non-square. $\square$

**Lemma 1 (linear $H$).** $F-(t+a)$ is irreducible iff $a$ is not a value of $P(x)=F(x)-x$ on $\mathbb F_q$. So a representation with linear $H$ exists iff $P$ is not a permutation of $\mathbb F_q$.

**Lemma 2 (the conic).** For $P(x)=x^3+ax^2+bx+c$ we have $P(x_1)-P(x_2)=(x_1-x_2)\,Q(x_1,x_2)$ with
$$Q=x_1^2+x_1x_2+x_2^2+a(x_1+x_2)+b.$$
- If $p\ne3$, $Q$ is a non-degenerate conic iff $a^2\ne3b$. It then has $q-\chi(-3)\ge q-1$ affine points, and at most 2 of them lie on the diagonal, where $Q(x,x)=P'(x)$.
- If $p=3$, $Q=(x_1-x_2)^2+a(x_1+x_2)+b$. When $a\ne0$ it has exactly $q$ affine points, one on the diagonal.

*Proof.* The determinant of the conic is $(3b-a^2)/4$. Its points at infinity satisfy $t^2+t+1=0$, so there are $1+\chi(-3)$ of them. In characteristic 3, substitute $s=x_1-x_2$, $w=x_1+x_2$; then $w=-(s^2+b)/a$. $\square$

**Proposition 3 (quadratic $H$).** Fix $F=t^3+f_2t^2+f_1t+f_0$ and $u\in\mathbb F_q$. Put $P_u(x)=F(x)-x^2-ux=x^3+ax^2+bx+c$ with $a=f_2-1$, $b=f_1-u$, $c=f_0$. Let
$$S_u=\#\{v\in\mathbb F_q:\ t^2+ut+v \text{ and } F-(t^2+ut+v) \text{ are both irreducible}\}.$$
- (a) If $p\ne3$ and $a^2\ne3b$, then $S_u\ge(q-8\sqrt q-10)/6$.
- (b) If $p=3$, $a\ne0$, and $f=u^2-4P_u$ has distinct roots, then $S_u\ge(q-7\sqrt q-6)/6$.

*Proof.* $F-(t^2+ut+v)=P_u-v$. Let $n(v)$ be its number of roots in $\mathbb F_q$, and $m(v)$ the number of ordered pairs $x_1\ne x_2$ with $P_u(x_1)=P_u(x_2)=v$. Checking the cases $n\in\{0,1,2,3\}$ gives
$$\mathbf 1[n(v)=0]=1-n(v)+\tfrac13m(v)+\tfrac13\mathbf 1[n(v)=2],$$
where $n(v)=2$ happens only at critical values. The irreducibility of $t^2+ut+v$ is $\tfrac12(1-\chi(u^2-4v))$ except at $v=u^2/4$. So $S_u\ge\tfrac12(M-|T|)-\tfrac12$, where
$$M=\sum_v\mathbf 1[n(v)=0],\qquad T=\sum_v\mathbf 1[n(v)=0]\,\chi(u^2-4v).$$

*Main term.* $\sum_v n(v)=q$, and $\sum_v m(v)$ is the number of off-diagonal affine points of the conic of Lemma 2. Hence $M\ge(q-3)/3$ in case (a) and $M\ge(q-1)/3$ in case (b).

*Error term.* $\sum_v\chi(u^2-4v)=0$ and $\sum_v n(v)\chi(u^2-4v)=\sum_x\chi(f(x))$ with $f=u^2-4P_u$ cubic. For the $m$ term, a point $x_1$ has $1+\chi(\delta(x_1))$ partners $x_2$ on the conic, where
$$\delta(x)=(x+a)^2-4(x^2+ax+b)=-3x^2-2ax+a^2-4b.$$
So
$$\sum_v m(v)\chi(u^2-4v)=\sum_x\chi(f(x))+\sum_x\chi(\delta(x)f(x))-\sum_{\text{diagonal}}\chi(f).$$
In case (a), $\delta f$ has degree 5 and is not a constant times a square. In case (b), $\delta(x)=ax+a^2-b$ is linear and $f$ has three simple roots, so $\delta f$ is not a constant times a square either. Weil gives
$$|T|\le\tfrac23\cdot2\sqrt q+\tfrac13\cdot4\sqrt q+\tfrac43=\tfrac83\sqrt q+\tfrac43\quad\text{in (a)},\qquad |T|\le\tfrac23\cdot2\sqrt q+\tfrac13\cdot3\sqrt q+\tfrac23=\tfrac73\sqrt q+\tfrac23\quad\text{in (b)}.$$
Combining these bounds proves both inequalities. $\square$

**Lemma 4 (characteristic 3, $f_2=1$, strict).** Let $q=3^k\ge9$ and $F=t^3+t^2+f_1t+f_0$. Choose $u$ with $-(f_1-u)$ a non-zero square, which leaves $(q-1)/2$ choices. Then at least $q/3-\sqrt q/3-1>0$ values of $v$ give a strict representation $F=(t^3+Bt+C)+(t^2+ut+v)$.

*Proof.* Here $G=t^3+Bt+C$ with $B=f_1-u$ and $C=f_0-v$. The map $L(x)=x^3+Bx$ is $\mathbb F_3$-linear with kernel $\{0,\pm s\}$, where $s^2=-B$. So its image $I$ is a subspace of index 3, and $I=\ker(y\mapsto\operatorname{Tr}(\gamma y))$ for some $\gamma\ne0$. $G$ is irreducible iff $v-f_0\notin I$. Write $\mathbf 1_I$ with the additive characters $y\mapsto\psi(j\gamma y)$, $j=0,1,2$. The cross terms are Gauss sums of absolute value $\sqrt q$, and the rest cancel. $\square$

**Proof of Theorem B.**

- *Large $q$, $p\ne3$, $q\ge83$.* Choose $u$ with $a^2\ne3b$; only one value of $u$ is excluded. Proposition 3(a) gives $S_u\ge(83-8\sqrt{83}-10)/6>0$. This produces strict representations.
- *Large $q$, $p=3$, $q\ge81$, $f_2\ne1$.* The discriminant of $f$ is $a^2b^2-b^3-a^3(f_0-u^2)$ in characteristic 3. As a polynomial in $u$ its leading term is $u^3$, so at most three values of $u$ are excluded. Proposition 3(b) gives $S_u\ge(81-63-6)/6=2$. This produces strict representations.
- *$p=3$, $f_2=1$, every $q=3^k\ge9$.* Lemma 4 gives a strict representation. For the non-strict statement it is even simpler: $F-t$ has $x^2$-coefficient $1\ne0$, so by Lemma 2 it takes some value twice, is not a permutation, and Lemma 1 applies.
- *The remaining fields*, all odd $q<83$ with $p\ne3$ together with $q=3,9,27,81$, were checked exhaustively over all $q^3$ monic cubics. [`code/cubic_theorem.py`](code/cubic_theorem.py) checks the non-strict version and [`code/cubic_strict.py`](code/cubic_strict.py) the strict one. The only failures are the polynomials listed, all over $\mathbb F_3$. $\square$

**Checks.** The field tables were tested for the field axioms and cyclicity on $\mathbb F_9,\dots,\mathbb F_{243}$. The inequalities in Proposition 3 were compared with exact counts on random targets at $q=81,83,89,97,101,121,125,127,169,243$. The smallest excess of $S_u$ over the bound was $8.0$, so no sampled case comes close. The census of linear-$H$ failures matches Dickson's classification of cubic permutation polynomials, although the proof does not use it. There are $q^2$ such failures when $q\equiv2\pmod3$ and $p\ne3$, none when $q\equiv1\pmod3$, and 6, 45 and 378 for $q=3,9,27$.

## Higher degree: data and a route

Exhaustive counts over every monic target ([`code/poly_survey.py`](code/poly_survey.py)):

| Degree | Fields checked | Exceptions (non-strict) | Exceptions (strict) |
|---:|---|---|---|
| 4 | $\mathbb F_3,\mathbb F_5,\mathbb F_7,\mathbb F_9,\mathbb F_{11},\mathbb F_{13},\mathbb F_{17},\mathbb F_{19}$ | 3, all over $\mathbb F_3$ | 6, all over $\mathbb F_3$ |
| 5 | $\mathbb F_3,\mathbb F_5,\mathbb F_7,\mathbb F_9$ | 3, all over $\mathbb F_3$ | 12, all over $\mathbb F_3$ |
| 6 | $\mathbb F_3,\mathbb F_5$ | 1, over $\mathbb F_3$ | 1, over $\mathbb F_3$ |
| 7, 8 | $\mathbb F_3$ | none | none |

Every exception found in any degree is over $\mathbb F_3$. This suggests a sharp form of the Bender–Pollack conjecture: for odd $q\ne3$, every monic polynomial of degree at least 2 has a strict representation, and over $\mathbb F_3$ the exceptions stop at degree 6.

**A route to degree 4.** Translating $t\mapsto t+\beta$ makes the $t^3$-coefficient of $F$ equal to 1, since $p\ne2$. Choosing $H=t^3+h_2t^2+f_1t+h_0$ then makes $G=F-H=t^4+Bt^2+C$ biquadratic. Over odd $q$, $t^4+Bt^2+C$ is irreducible iff $\chi(B^2-4C)=\chi(C)=-1$. I verified this criterion exhaustively for $q\le13$, $25$ and $27$. So degree 4 reduces to counting pairs $(B,C)$ satisfying two character conditions and a rootless-cubic condition. That is the same machinery as Proposition 3 with one more variable. The resulting threshold is larger, so the finite check would need a compiled search. I have not carried it out.
