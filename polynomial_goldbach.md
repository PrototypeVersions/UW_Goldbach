# Goldbach for cubic and quartic polynomials over every odd finite field

This is the one route in [options.md](options.md) that ends in a complete theorem. It lives in the polynomial world, not the integers, so it says nothing directly about the classical conjecture. It does settle the polynomial analogue completely in degrees 3 and 4, with explicit thresholds and full lists of exceptions.

## Statements

Let $q$ be an odd prime power and $F\in\mathbb F_q[t]$ monic of degree $n$. A **representation** of $F$ is $F=G+H$ with $G$ monic irreducible of degree $n$ and $H$ monic irreducible of degree $<n$. It is **strict** if $\deg H=n-1$, the convention of Bender and of Bender–Pollack. [Bender](https://arxiv.org/abs/0809.4381) · [Bender–Pollack](https://arxiv.org/abs/0912.1702)

**Theorem A (degree 2).** For every odd $q$, every monic quadratic has a strict representation.

**Theorem B (degree 3).** Let $q$ be odd.
1. Every monic cubic over $\mathbb F_q$ has a representation, except exactly $t^3+2t+1$ and $t^3+2t+2$ over $\mathbb F_3$.
2. Every monic cubic over $\mathbb F_q$ has a **strict** representation, a monic irreducible cubic plus a monic irreducible quadratic, except exactly these eight over $\mathbb F_3$:
$$t^3+2t+1,\ t^3+2t+2,\ t^3+t^2+2,\ t^3+t^2+t+2,\ t^3+t^2+2t+1,\ t^3+2t^2+2,\ t^3+2t^2+t+2,\ t^3+2t^2+2t.$$

**Theorem C (degree 4).** Let $q$ be odd.
1. Every monic quartic over $\mathbb F_q$ has a **strict** representation, a monic irreducible quartic plus a monic irreducible cubic, except exactly these six over $\mathbb F_3$:
$$t^4+t^2+2t+1,\ t^4+2t^2+2,\ t^4+t^3+t^2+2t+2,\ t^4+t^3+2t^2+2t+2,\ t^4+2t^3+t^2+2t+1,\ t^4+2t^3+2t^2+t+2.$$
2. Every monic quartic over $\mathbb F_q$ has a representation, except exactly three over $\mathbb F_3$: $t^4+2t^2+2$, $t^4+t^3+2t^2+2t+2$ and $t^4+2t^3+2t^2+t+2$.

For comparison, Bender's general theorem gives strict representations once $q>3n^4\cdot16^{n^4}(n+1)^{8n^4+1}$. That is about $10^{490}$ for $n=3$ and $10^{1743}$ for $n=4$. Here the analytic thresholds are $q\ge83$ for cubics and $q\ge1151$ (or $q\ge3^7$ in characteristic 3) for quartics, and a computer check covers the fields below them. As far as I could find, no explicit result in degree 3 or 4 existed before this. In the opposite regime, $q$ fixed and degree $\to\infty$, Sawin and Shusterman proved the twin-prime analogue for $q>685{,}090\,p^2$ and remark that their proof also gives the Goldbach analogue. [Sawin–Shusterman, Ann. of Math. 196 (2022), Remark 1.2](https://arxiv.org/abs/1808.04001) That covers neither small degree nor small fields such as $\mathbb F_3$.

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

## Proof of Theorem C

**Lemma 5 (normalisation).** If $F$ is monic of degree 4 with $t^3$-coefficient $f_3$, then $F(t+\beta)$ with $\beta=(1-f_3)/4$ has $t^3$-coefficient 1. Substituting $t\mapsto t-\beta$ in a representation of $F(t+\beta)$ gives one of $F$ of the same type. So it is enough to treat
$$F=t^4+t^3+f_2t^2+f_1t+f_0 .$$

**Lemma 6 (biquadratics).** For odd $q$, $t^4+Bt^2+C$ is irreducible over $\mathbb F_q$ iff $\chi(B^2-4C)=\chi(C)=-1$.

*Proof.* If $B^2-4C$ is a square, then $y^2+By+C$ splits over $\mathbb F_q$ and $t^4+Bt^2+C=(t^2-y_1)(t^2-y_2)$. Otherwise its roots $y_1,y_2=y_1^q$ lie in $\mathbb F_{q^2}\setminus\mathbb F_q$, and $t^4+Bt^2+C$ is irreducible iff $y_1$ is not a square in $\mathbb F_{q^2}$. That holds iff the norm $y_1^{q+1}=y_1y_2=C$ is not a square in $\mathbb F_q$. $\square$

**The construction.** For $B,C\in\mathbb F_q$ put $G=t^4+Bt^2+C$ and
$$H=F-G=t^3+at^2+f_1t+(f_0-C),\qquad a=f_2-B .$$
Let $P(x)=x^3+ax^2+f_1x$. The cubic $H$ is irreducible iff it has no root, that is iff $C-f_0$ is not a value of $P$. So for $B\ne0$ the number of strict representations of this shape is
$$N_B=\#\{C:\ \chi(C)=\chi(B^2-4C)=-1,\ C-f_0\notin P(\mathbb F_q)\}.$$
Write $y=C-f_0$, let $n(y)$ be the number of $x$ with $P(x)=y$, and put
$$w(y)=\tfrac14\bigl(1-\chi(y+f_0)\bigr)\bigl(1-\chi(B^2-4f_0-4y)\bigr).$$
When $B\ne0$, $w(y)$ is exactly the indicator of $\chi(C)=\chi(B^2-4C)=-1$. At $C=0$ and at $C=B^2/4$ one factor is $1-\chi(\text{non-zero square})=0$. So $N_B=\sum_yw(y)\,\mathbf 1[n(y)=0]$. We also need
$$A_1=P+f_0,\qquad A_2=B^2-4f_0-4P,\qquad \delta(x)=(x+a)^2-4(x^2+ax+f_1)=-3x^2-2ax+a^2-4f_1 .$$

**Lemma 7 (exact identity).** For $B\ne0$,
$$N_B=\sum_yw(y)+\tfrac13\sum_xw(P(x))\bigl(\chi(\delta(x))-2\bigr)-\tfrac13\sum_{P'(x)=0}w(P(x))+\tfrac13\sum_{n(y)=2}w(y).$$

*Proof.* For $n\in\{0,1,2,3\}$, $\mathbf 1[n=0]=1-n+\tfrac13n(n-1)+\tfrac13\mathbf 1[n=2]$. Multiply by $w(y)$ and sum. First, $\sum_yw(y)n(y)=\sum_xw(P(x))$. Next, $n(y)(n(y)-1)$ counts ordered pairs $x_1\ne x_2$ with $P(x_1)=P(x_2)=y$. For $x_1\ne x_2$ that equation is $Q(x_1,x_2)=0$ with $Q$ as in Lemma 2. For fixed $x_1$, $Q(x_1,\cdot)$ is a monic quadratic with discriminant $\delta(x_1)$, so it has $1+\chi(\delta(x_1))$ roots, and $x_2=x_1$ is one of them iff $Q(x_1,x_1)=P'(x_1)=0$. $\square$

Expanding $w(P(x))=\frac14(1-\chi(A_1))(1-\chi(A_2))$ and using $\sum_y\chi\bigl((y+f_0)(B^2-4f_0-4y)\bigr)=-\chi(-1)$, valid because this quadratic has distinct roots when $B\ne0$ [Lidl–Niederreiter, Thm. 5.48], Lemma 7 gives
$$N_B\ \ge\ \frac{q-3+E-4d}{12},$$
where $d=\#\{x:P'(x)=0\}$ and, writing $\Sigma(f)=\sum_x\chi(f(x))$,
$$E=\Sigma(\delta)-\Sigma(\delta A_1)-\Sigma(\delta A_2)+\Sigma(\delta A_1A_2)+2\Sigma(A_1)+2\Sigma(A_2)-2\Sigma(A_1A_2).$$
The last term of Lemma 7 is non-negative and has been dropped.

**Proposition 8.** Let $B\ne0$ and $a=f_2-B$.
- (a) If $p\ne3$, $a^2\ne3f_1$, and at least one of $A_1,A_2$ is squarefree, then $N_B\ge(q-33\sqrt q-12)/12$.
- (b) If $p=3$, $a\ne0$, and $A_1,A_2$ are both squarefree, then $N_B\ge(q-30\sqrt q-7)/12$.
- (c) If $p=3$, $f_1=f_0=0$ and $\chi(a)=-1$, then $N_B\ge(2q-11\sqrt q-3)/12$.

*Proof.* We bound each term of $E$ with Weil's bound, $|\Sigma(f)|\le(d_f-1)\sqrt q$ where $d_f$ is the number of distinct roots, once $f$ is not a constant times a square. $A_1$ and $A_2$ are coprime, since a common root would force $B^2=0$.

(a) $\delta$ is quadratic with discriminant $16(a^2-3f_1)\ne0$, so $|\Sigma(\delta)|=1$. $A_1$, $A_2$, $\delta A_1$ and $\delta A_2$ have odd degree. $A_1A_2$ is a product of coprime cubics, so some root has odd multiplicity. For $\delta A_1A_2$, of degree 8, suppose $A_1$ is squarefree. Each of its three roots would need to be a root of $\delta$ for the product to be a square, and $\delta$ has only two. The case where $A_2$ is squarefree is symmetric. So
$$|E|\le1+(4+4+7+2\cdot2+2\cdot2+2\cdot5)\sqrt q=33\sqrt q+1,$$
and $d\le2$.

(b) In characteristic 3, $\delta=ax+a^2-f_1$ is linear, so $\Sigma(\delta)=0$. $\delta A_i$ has degree 4. $A_i$ is squarefree, so at most one root of the product is double and the others are simple. $\delta A_1A_2$ has degree 7. So
$$|E|\le(3+3+6+4+4+10)\sqrt q=30\sqrt q,$$
and $d=1$, since $P'=2ax+f_1$.

(c) Now $P=x^2(x+a)=A_1$ and $\delta=a(x+a)$. Most terms can be computed exactly:
- $\Sigma(\delta)=0$;
- $\Sigma(\delta A_1)=\chi(a)(q-2)=-(q-2)$;
- $\Sigma(A_1)=-\chi(a)=1$;
- $\Sigma(\delta A_1A_2)=-\Sigma(A_2)+2$, because $A_2(0)=A_2(-a)=B^2$;
- $\Sigma(A_1A_2)=S+1$ with $S=\Sigma((x+a)A_2)$.

These give $E=q-\Sigma(\delta A_2)+\Sigma(A_2)-2S$. Since $A_2'=-4P'=ax$ vanishes only at $0$, where $A_2=B^2\ne0$, $A_2$ is squarefree. Also $A_2(-a)\ne0$, so $(x+a)A_2$ is squarefree of degree 4. Hence $E\ge q-(3+2+6)\sqrt q$. The single point with $P'=0$ is $x=0$, where $w(P(0))=w(0)=0$, so the diagonal term vanishes and the bound is $(q-3+E)/12$. $\square$

**Choosing $B$.** Write $\operatorname{disc}(x^3+\alpha x^2+\beta x+\gamma)=\alpha^2\beta^2-4\beta^3-4\alpha^3\gamma-27\gamma^2+18\alpha\beta\gamma$, with $\alpha=f_2-B$.
- *$p\ne3$, $q\ge1151$.* Exclude $B=0$ and the at most two $B$ with $a^2=3f_1$.
  - If $(f_1,f_0)\ne(0,0)$, $\operatorname{disc}A_1$ is a non-zero polynomial in $B$ of degree $\le3$: its leading term is $4f_0B^3$, or $f_1^2B^2$ when $f_0=0$.
  - If $f_1=f_0=0$, then $A_2$ has a repeated root iff $B^2/4$ is a critical value $4a^3/27$ of $P$. That is a non-zero cubic condition $27B^2=16(f_2-B)^3$.

  So at most 6 values of $B$ are excluded. Since $q>1113$, Proposition 8(a) gives $N_B>0$.
- *$p=3$, $q\ge3^7$, $(f_1,f_0)\ne(0,0)$.* In characteristic 3, $\operatorname{disc}=\alpha^2\beta^2-\beta^3-\alpha^3\gamma$. Exclude:
  - $B=0$ and $B=f_2$;
  - at most 3 roots of $\operatorname{disc}A_1$;
  - at most 5 roots of $\operatorname{disc}(P+f_0-B^2)$, whose leading term in $B$ is $-B^5$.

  Here $A_2=-(P+f_0-B^2)$ because $4=1$. Since $q>914$, Proposition 8(b) gives $N_B>0$.
- *$p=3$, $f_1=f_0=0$, $q\ge81$.* Take $B=f_2-a$ with $a$ a non-square and $B\ne0$. Proposition 8(c) gives $N_B>0$ since $q>33$.

**Remaining fields.** These are every odd $q<1151$ with $p\ne3$ (199 fields), together with $q=3,9,27,81,243,729$. They were checked by [`code/quartic_scan.cpp`](code/quartic_scan.cpp) over all $q^3$ normalised targets of each field, about $6.5\times10^{10}$ targets in total, in about 17 minutes on this machine. For each target and each $B\ne0$ in turn, the program does three things:
- it filters the admissible $C$;
- whatever survives every $B$ gets a full search over all monic irreducible cubics $H$, with a complete irreducibility test of $F-H$;
- it reports a failure only when that full search fails.

The only failures are over $\mathbb F_3$: the normalised quartics $t^4+t^3+t^2+2t+2$ and $t^4+t^3+2t^2+2t+2$. Their three translates each are exactly the six listed in Theorem C(1), matching the independent search in [`code/poly_survey.py`](code/poly_survey.py). All representations found above are strict, which proves (1). Part (2) follows from (1) when $q\ne3$, and from the exhaustive non-strict search of `poly_survey.py` when $q=3$. Output: [`results/quartic_scan.txt`](results/quartic_scan.txt). $\square$

**Checks.** [`code/quartic_bound_check.py`](code/quartic_bound_check.py) verifies the identity of Lemma 7 exactly, in rational arithmetic, on 200 random $(F,B)$ for each $q\in\{3,5,7,9,11,13,25,27,49,81\}$. It also compares the three bounds of Proposition 8 with exact counts of $N_B$ for every admissible $B$ on random targets and on the special family, at $q=5,\dots,243$ and $q=1151,1153,1163,2187$. No bound is violated. Above the threshold the smallest excess is 67 for $p\ne3$ and 29 at $q=2187$ ([`results/quartic_bound_check.txt`](results/quartic_bound_check.txt)). Lemma 6 was checked exhaustively for $q\le13$, $25$ and $27$.

## Higher degree: data

Exhaustive counts over every monic target ([`code/poly_survey.py`](code/poly_survey.py)):

| Degree | Fields checked | Exceptions (non-strict) | Exceptions (strict) |
|---:|---|---|---|
| 4 | $\mathbb F_3,\mathbb F_5,\mathbb F_7,\mathbb F_9,\mathbb F_{11},\mathbb F_{13},\mathbb F_{17},\mathbb F_{19}$ | 3, all over $\mathbb F_3$ | 6, all over $\mathbb F_3$ |
| 5 | $\mathbb F_3,\mathbb F_5,\mathbb F_7,\mathbb F_9$ | 3, all over $\mathbb F_3$ | 12, all over $\mathbb F_3$ |
| 6 | $\mathbb F_3,\mathbb F_5$ | 1, over $\mathbb F_3$ | 1, over $\mathbb F_3$ |
| 7, 8 | $\mathbb F_3$ | none | none |

Every exception found in any degree is over $\mathbb F_3$. Theorem C now proves the degree-4 row for every odd $q$. The data suggest a sharp form of the Bender–Pollack conjecture: for odd $q\ne3$, every monic polynomial of degree at least 2 has a strict representation, and over $\mathbb F_3$ the exceptions stop at degree 6.
