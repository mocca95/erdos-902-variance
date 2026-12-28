# Reverse coverage after a long prefix, allowing all remaining stars

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

The [construction of local tournament laws](localstars.md) gives
positive semidefinite moment matrices after a long prefix. We extend
its last inequality to functions of arbitrary remaining stars, including
the rows of the reverse coverage test.

Take the same thresholds
$$
 b_h=\lfloor Cn2^h a_h\rfloor,\qquad
 C=10^{10},\quad a_h=1+\sum_{k=1}^h k^2 2^{-k/2},\quad M=b_n.
$$
Fix valid stars on $P$ with $j=n-|P|=\lfloor n/3\rfloor$, put
$W=V\setminus P$, and write $L$ for conditional expectation, evaluated
on each term by the relevant local law. A star is the list of games
incident to one specified player. The degree of a sum here counts the
maximum number of stars used by any term.

**Theorem.** For large $n$, any $A\subseteq W$ of size $1\le t\le n$,
and any sum $g$ of degree $d\le\lfloor n/3000\rfloor$ on $W$,
$$
 L\left[\left(\sum_{x\in W\setminus A} Z_x-b_{n-t}\right)g^2\right]
 \ge 0\qquad\text{if }A\subseteq D(P),                         \tag{1}
$$
where $Z_x=1_{\{x\text{ beats every player in }A\}}$. More generally
for arbitrary $A\subseteq W$ one may replace the sum in (1) by
$|D(A)|$, adding the known terms for $x\in P$. As in the preceding
note, use just the star of $x$ for $Z_x$. For $A\subseteq D(P)$ no
player of $P$ can contribute. Choose an integer $d\ge1$ bounding the degree of $g$, increasing it from zero to one if necessary since $n$ is sufficiently large. When $t+3d\le j$ the
result follows already by conditioning on the stars of $A$ and
applying part 3 of the earlier theorem. Indeed $t+2d+1\le j$, so
the star of $x$ and those of $A$ can be read together in every term.
We assume from now on that $t>j-3d$, so
$t\ge n/4$ and $d\le t/500$. In this case we prove (1) even for
arbitrary $A\subseteq W$.

## Reduction to independent games

Write $X=W\setminus A$, $N=|X|$, $p=2^{-t}$, $m=Np$. We use the
decomposition and comparisons in the positivity proof of the earlier
note. Decompose $g$ on the valid supports into terms $u_H$ indexed
by intersections $H$ of sets of edges incident to at most $d$ stars,
and put $w=\sum_H u_H$ on the space of independent fair games in $W$.
Here and below expectation and norms with no subscript use these fair
games. The properties we need are as follows.

* The $u_H$ are orthogonal. Each depends only on the edges of $H$
  and vanishes unless $P$ together with the whole stars present in $H$
  is valid, meaning that all subsets $I$ there have
  $|D(I)|\ge b_{n-|I|}$.
* Every vertex whose whole star is absent from $H$ has degree at most
  $d$ in $H$. There are at most $d$ whole stars.
* Replacing the left side of (1) by
  $\mathbb E[(\sum_x Z_x-b_{n-t})w^2]$ costs at most $\|w\|_2^2$.
  Indeed the comparison for each pair of terms uses the bounded factor
  $Z_x$ and at most $2d+1$ stars. Changes of representatives use
  $3d+1\le j$ stars. As in the proof of (8) in the earlier note, the
  factor multiplying $\|w\|_2^2$ is bounded above by
  $5(N+b_{n-t})\exp(10nd^2-1000n(j-2d)^4)$, also for $d=0$.

The case $\|w\|_2=0$ is immediate. Normalize $\|w\|_2=1$.
We will prove
$$
 \mathbb E\left[w^2\sum_{x\in X} Z_x\right]\ge m-3\sqrt{nm}.      \tag{2}
$$
This suffices since
$$
 m-b_{n-t}\ge Cn2^{(n-t)/2}/\sqrt2-1-2n,
 \qquad \sqrt{nm}\le 10\sqrt C n2^{(n-t)/2}.
$$

## Fourier decomposition on the games between $A$ and $X$

Use the independent fair signs indexed by $(a,x)\in A\times X$,
positive when $x$ beats $a$. Expand in products of these signs. All other
games can be left as parameters. For a monomial call the number of signs
at $a$ its row degree there, and similarly use column degree at $x$.
Each monomial in $w$ has at most $d$ rows and at most $d$ columns of
degree above $d$, by the properties of $H$. Write $w_R$ for the
orthogonal projection of $w$ onto the monomials with row degree above
$d$ precisely in $R\subseteq A$. Thus $|R|\le d$ and
$\sum_R\|w_R\|_2^2=1$. Put
$$
 B=\sum_{h=0}^d\binom th\le 2^{t/20},
$$
using $\sum_{h=0}^d\binom th\le(et/d)^d$ when $d\ge1$.

We first verify that the projection retains enough of the support
condition. Let $G_R$ denote validity of the stars of $R$ alone. Then
$$
 \|1_{G_R^c}w_R\|_2\le e^{-n^3}.                                   \tag{3}
$$
Indeed only terms $u_H$ with all whole stars of $R$ present can
contribute to $w_R$. Their sum $v$ has norm at most one by orthogonality
and vanishes on $G_R^c$. Let $Q_a$ project onto row degree at most $d$
in row $a$. We have
$$
 w_R=\prod_{a\in R}(I-Q_a)\prod_{a\in A\setminus R}Q_a\,v.
$$
For each nonempty $U\subseteq R$ consider the event that the bound
for $U$ fails but those of all proper subsets hold. It is determined
by rows in $U$ and games outside the array. Expand $I-Q_a$ for $a\in U$.
The term with no $Q_a$ in $U$ vanishes on that event. Each other term
has norm at most one and degree at most $d$ in some row $a\in U$.
Given everything except that row of the array, the conditional
probability of the event is at most
$\exp(-10^6n(n-|U|+1)^4)$ by (1) of the preceding note with $S=A$,
retention probability zero and the games to $P$ fixed. The squared
supremum of a function of degree at most $d$ on this row is at most
$\sum_{h=0}^d\binom Nh$ times its conditional squared norm, by
Cauchy–Schwarz on the Fourier expansion. This factor is at most
$(d+1)M^d$. Sum the resulting norm estimates over at most $2^d$
terms and $2^d$ choices of $U$. The stated bound follows since
$\ln M\le n$ for large $n$.

## Keeping the columns of degree at most $d$

For each $x$ write $l_{R,x}$ for the projection of $w_R$ onto column
degree at most $d$ at $x$, and put $l_x=\sum_R l_{R,x}$. We claim
$$
 T:=\sum_x\mathbb E[Z_x l_x^2]\ge m-o(\sqrt m).                     \tag{4}
$$
First consider the diagonal sum for one $R$. Write $v_{R,x}$ for
the projection of $w_R$ onto the monomials using only signs in $R$
at column $x$. This projection is contained in $l_{R,x}$ since
$|R|\le d$. Each monomial in $w_R$ uses at most $td$ signs in rows
outside $R$. Consequently
$$
 \sum_x\|w_R-v_{R,x}\|_2^2\le td\|w_R\|_2^2 .
$$
For $p_R=2^{-t+|R|}$ and $Y_{R,x}=1_{\{x\text{ beats }R\}}$, independence
and conditional expectation on the omitted signs give
$$
\begin{aligned}
 \sum_x\mathbb E[Z_x v_{R,x}^2]
 &=p_R\sum_x\mathbb E[Y_{R,x}v_{R,x}^2] \\
 &\ge p_R\mathbb E[|D(R)\cap X|w_R^2]-p_R td\|w_R\|_2^2 \\
 &\ge p_R(b_{n-|R|}-2n-td)\|w_R\|_2^2-p_R M e^{-2n^3}.
\end{aligned}
$$
The second line subtracts conditional variances, and the third uses
(3). Uniformly over $R$ the coefficient in the last line is at least
$m-o(\sqrt m)$. Indeed $a_n-a_{n-|R|}\le 4 n^2 2^{-(n-|R|)/2}$ gives a relative error $O(n^2 2^{-(n-d)/2})$,
whose product with $\sqrt m$ tends to zero as $t-d\ge n/5$.
The subtracted polynomial in $n$ is multiplied by $p_R\le2^{-t+d}$.

For any function $f$ of column degree at most $d$ at $x$,
$$
 \mathbb E[Z_x f^2]\le pB\|f\|_2^2,
$$
by evaluation of its expansion at the all-positive signs. Therefore
$$
 \sum_{R,x}\mathbb E[Z_x(l_{R,x}-v_{R,x})^2]\le pBtd=o(1).
$$
The triangle inequality in the direct sum over $R,x$, with weights
$Z_x$, shows that the diagonal sum for $l_{R,x}$ is at least
$m-o(\sqrt m)$.

For $R\ne R'$ choose a row $a$ in their symmetric difference, say
$a\in R\setminus R'$. Two monomials in $l_{R,x}$ and $l_{R',x}$
can contribute to $\mathbb E[Z_x l_{R,x}l_{R',x}]$ only if they agree
off column $x$. Hence the first must use exactly $d+1$ signs in row
$a$, including the one at $x$. Let $q_{R,x}$ be the projection of
$l_{R,x}$ onto just these monomials. Summing its squared norms over
$x$ counts any monomial at most $d+1$ times. It follows that
$$
 \sum_x|\mathbb E[Z_x l_{R,x}l_{R',x}]|
 \le pB\sqrt{(d+1)N}\,\|w_R\|_2\|w_{R'}\|_2.
$$
Sum this over ordered pairs. There are at most $B$ sets $R$, so the
total is at most $pB^2\sqrt{(d+1)N}=o(\sqrt m)$. This proves (4).

Finally, $h_x=w-l_x$ satisfies $\sum_x\|h_x\|_2^2\le d$ by the
bound on the number of columns above degree $d$ for each monomial.
The same triangle inequality gives
$$
 \left(\mathbb E[w^2\sum_x Z_x]\right)^{1/2}
 \ge\sqrt T-\sqrt d .
$$
Use (4), $d\le n/3000$ and $m\ge Cn/2$ for large $n$ to get (2).

This is a statement about simultaneous localizing inequalities.
When $|P\cup A|>n$ it does not produce a joint law on those stars,
or an actual tournament with the required coverage.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
