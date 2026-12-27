# Many private tuples after contracting a small set of common predecessors

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

## Scope

Let $S_n$ mean that each set of $n$ vertices in a tournament of order at
least $n$ has a common predecessor, a vertex beating all its members.
Write $D(P)$ for the common predecessors of a set $P$, with
$D(\varnothing)=V$. A tuple is private at $x$ if its common predecessor
set is exactly $\{x\}$.

This note gives local structural consequences of $S_n$. At the numerical
thresholds below, exponentially many disjoint choices of the last two or
three targets have the **same** small, nonempty predecessor set. Contracting
that set makes every one of these choices private at one vertex. The
contraction works in an ordinary tournament. The proof uses no independence
or algebraic hypothesis on its edges.

All logarithms are natural. Asymptotic statements concern sequences with
$n\to\infty$.

## The local problem

Fix $r\ge 2$. For a prefix $P$ of size $n-r$, put $R=D(P)$.
For each candidate target $y$ put $A_y=R\cap D(\{y\})$.
Call $A_y$ its trace and let $\mathcal A$ be the family of distinct
traces, choosing one representative target per trace. We use two properties.

1. Every intersection of at most $r$ traces is nonempty.
2. Every subset of $R$ of size at most $n$ is disjoint from some trace.

The first follows by appending targets to the prefix. For the second,
choose a target beating the prescribed rows. Both arguments allow padding
a shorter set to size $n$. More generally one may start directly with any
finite family satisfying these two properties. Every intersection of at most
$r-1$ traces then contains at least $n+1$ rows. Otherwise a trace
avoiding that intersection contradicts the first property.

We call an unordered choice of $r$ distinct traces an $r$-tuple.
Two tuples are disjoint if they share no trace. This places no disjointness
condition on the sets of rows they cover.

## Theorem 1

Assume $|\mathcal A|\le 2^{n+o(n)}$, and one of the following bounds.

| Number of remaining targets | Number of rows |
| --- | --- |
| $r=2$ | $\lvert R\rvert\le 2.585n$ |
| $r=3$ | $\lvert R\rvert\le 5.694n$ |

For all sufficiently large $n$, and for **each** $U\subseteq R$ of size at
most $n$, the following conclusions hold.

* There are at least $\exp(0.119n)$ disjoint $r$-tuples whose intersections
  are nonempty subsets of $R\setminus U$ of size at most $0.012n$.
* Some **fixed** $I\subseteq R\setminus U$ with
  $1\le |I|\le 0.012n$ is the exact intersection of at least
  $\exp(0.034n)$ disjoint $r$-tuples.
* One may keep at least $\exp(0.024n)$ of the latter tuples so that all
  participating traces, including traces from different tuples, have
  pairwise symmetric difference greater than $0.001n$.

Consequently the family of possible sets $I$ in the second conclusion has
transversal number greater than $n$. The choices for different $U$
need not be compatible.

### Counting estimates

Set $L=\log 2$, $h(t)=-t\log t-(1-t)\log(1-t)$, and
$F(a)=a h(1/a)$ for $a\ge1$, with $0\log0=0$.
For a uniform $n$-subset of $an$ rows, avoidance of a fixed set
of $bn$ rows has probability
$$
 \frac{\binom{(a-b)n}{n}}{\binom{an}{n}}
 =\exp\{-[F(a)-F(a-b)]n+O(\log n)\}
$$
when $a-b\ge1$, and zero otherwise. The avoidance probability increases
with the population and decreases with the forbidden set. Rounding
population sizes by a bounded amount does not affect the exponents here.

If the population has $bn$ marked rows, the probability of exactly
$tn$ marked draws has exponential rate
$$
 G(a,b,t)=F(a)-b h(t/b)-(a-b)h((1-t)/(a-b)).
$$
Indeed its numerator is $\binom{bn}{tn}\binom{(a-b)n}{(1-t)n}$.
For a tail away from the mean $b/a$ the same rate at its nearer endpoint
gives an upper bound $\exp(-nG+O(\log n))$. The exponent is convex in
$t$ and minimized at the mean, and there are only $n+1$ terms.
We also use stochastic monotonicity of the number of marked draws.
Changing an unmarked row to marked can only increase the count. Adding
unmarked rows can only decrease it, as seen by giving the rows independent
continuous priorities and sampling the first $n$.

We record the numerical inequalities used below. Their strict margins
absorb all integer rounding and all $o(n)$ terms in logarithms.

| Expression | Bound |
| --- | --- |
| $F(2.562)-F(1.562)-L$ | $>0.000096$ |
| $F(5.694)-F(5.694-2.562)$ | $>0.684$ |
| $F(5.694)-F(5.694-2.585)-L$ | $>0.000030$ |
| $F(2.585)-F(1.585)$ | $>0.681$ |
| $F(2.585)-F(1.573)-L$ | $>0.00023$ |
| $L-F(2.585)+F(1.585)$ | $<0.01181$ |
| $G(2.562,1,0.577)$ | $>0.1201$ |
| $G(1.585,0.988,0.577)$ | $>0.01259$ |
| $5.694h(0.012/5.694)$ | $<0.08594$ |
| $5.694h(0.001/5.694)$ | $<0.009648$ |

These checks require only rational arithmetic. To reproduce them, reduce each
positive rational logarithm argument to $2^j v$ with $1\le v\le 2$.
For $z=(v-1)/(v+1)$, sum
$2\sum_{k=0}^{19}z^{2k+1}/(2k+1)$ and allow an upper error
$2z^{41}/(41(1-z^2))$. Use the same rule for $\log 2$ and take
endpoints according to the signs of the coefficients. The companion
[exact check](private.py) implements these ten comparisons.

### A pair avoiding a prescribed collection of traces

First consider the two-target problem on a set $S$ of $an$ rows,
where $a\le2.585$. Allow columns with repeated restrictions to $S$,
keeping their original labels. There are still at most $2^{n+o(n)}$
labels. Each restricted trace contains at least $n+1$ rows. The
avoidance estimate and the first numerical inequality imply $a>2.562$
for sufficiently large $n$. Indeed, otherwise the union of the sets of
samples avoided by all columns would have probability tending to zero.

Fix a set $H$ of at most $\exp(0.12n)$ forbidden column labels, and any
$U$ of at most $n$ rows in the original row set. We claim there are
two labels $B,C$ outside $H$ with
$$
 1\le |S\cap B\cap C|\le0.012n,\qquad
 S\cap B\cap C\cap U=\varnothing .
$$
Here and below we use the same letters for column labels and their traces.

Call a column $B$ eligible if it lies outside $H$ and
$|S\cap B|\le1.012n$. Take a uniform $n$-set $V$ in $S$.
With probability tending to one some eligible $B$ avoids $V$. Indeed,
columns in $H$ contribute at most
$\exp((0.12-0.681)n+o(n))$ to the union bound. Columns with
$|S\cap B|>1.012n$ contribute at most
$\exp(-0.00023 n+o(n))$. Some column always avoids $V$.

For each eligible $B$, independently of $V$, fix an $n$-subset of
$S\cap B$ containing $S\cap B\cap U$, and a column $C(B)$
avoiding that subset. This gives both intersection conditions, since
every pair intersects in $S$. We must show some $C(B)$ lies outside
$H$.

Suppose all $C(B)$ belong to $H$. For each $C\in H$, fix an
$n$-subset $Z_C$ of $S\cap C$. With probability tending to one,
$$
 |V\cap Z_C|<0.577n\quad\text{for all }C\in H .
$$
For each fixed $C$ the upper tail is bounded using population
$2.562n$ and $n$ marked rows, with rate greater than $0.1201$.
This pays for all $\exp(0.12n)$ choices.

On the other hand, fix an eligible $B$. Conditional on $V$ avoiding
$B$, it is a uniform sample in $S\setminus B$. This population has
at most $1.585n$ rows, of which at least $0.988n$ belong to
$Z_{C(B)}$, since $|S\cap B\cap C(B)|\le0.012n$.
Therefore the conditional probability of
$|V\cap Z_{C(B)}|<0.577n$ is at most
$\exp(-0.01259n+o(n))$. The probability of avoidance itself is at most
$\exp(-(F(2.585)-F(1.585))n+o(n))$.
Summing the product over all $B$ gives at most
$$
 \exp((0.01181-0.01259)n+o(n))=o(1).
$$
Only one $C(B)$ was fixed per $B$, so this sum has no additional
factor for $H$. This contradicts the two high probability assertions
and proves the claim.

### From pairs to triples

For $r=2$ use the claim with $S=R$. For $r=3$, each trace $A$
supports the two-target problem on $S=A$, since any two further
columns intersect there and every $n$-subset is avoided. Thus
$|A|>2.562n$ for every $A$, by the same avoidance count.

Choose a uniform $n$-set in $R$. The probability that any column of
$H$ avoids it is at most $\exp((0.12-0.684)n+o(n))$. The probability
that any column of size greater than $2.585n$ avoids it is at most
$\exp(-0.000030 n+o(n))$. Consequently some $A\notin H$
has size at most $2.585n$. Use the pair claim in $S=A$ with the
original labels and the same $H$. This produces the required triple
$A,B,C$. No repeated column is possible in a tuple with such a small
intersection, by the $n+1$ lower bound on shorter intersections.

### Matching, common intersection and separation

Greedily form tuples, forbidding every previously used trace. The argument
continues until there are at least $\lfloor e^{0.12n}/r\rfloor$
disjoint tuples. The first conclusion follows. The number of possible
intersections of size at most $0.012n$ is bounded by
$$
 \sum_{j\le0.012n}\binom{|R|}{j}\le
 \exp((5.694h(0.012/5.694)+o(1))n).
$$
Pigeonholing gives at least $\exp(0.034n)$ tuples with the same
nonempty intersection $I$. All these tuples already avoid $U$
in their intersection.

Within one such tuple, omitting a coordinate leaves at least $n+1$
rows, and all but $|I|$ of them are outside the omitted trace while
belonging to all the others. In particular any two traces of the tuple
differ on more than $0.001n$ rows. Select tuples greedily, removing
any remaining tuple with a trace at distance at most $0.001n$ from
one of the selected traces. Because traces were distinct, one choice
removes at most
$$
 r\sum_{j\le0.001n}\binom{|R|}{j}
 \le \exp((0.009648+o(1))n)
$$
tuples, including itself. The exponent left is greater than $0.024$.
All participating traces are one throughout $I$, so their distances
remain unchanged when $I$ is contracted. This proves Theorem 1.

## Contraction in the tournament

Suppose now that the rows and columns come from an ordinary tournament.
Use the prefix $P$ above and the common intersection $I$ from
Theorem 1. For a chosen tuple of target vertices $E$,
$D(P\cup E)=I$. No vertex of $P$ can occur among the new targets,
since its trace would be all of $R$, making it redundant.
No vertex of $I$ lies among the targets since no vertex beats itself.

Replace $I$ by a single vertex $x$. Against each vertex $z$ outside
$I$, let $x$ beat $z$ precisely when some member of $I$ beat
$z$. Keep all edges between outside vertices. This is a tournament on
$M-|I|+1$ vertices if the original order was $M$.

For targets outside $I$, every original predecessor maps to a new
predecessor, and their number falls by at most $|I|-1$. For a target
set containing $x$, lift $x$ to all of $I$ and keep the remaining
targets. If the set had size at most $n-|I|+1$, the lifted set has
at most $n$ members. An original predecessor beats all of $I$, so
beats $x$ under the new rule. Thus the new tournament has
$S_{n-|I|+1}$. For each chosen $E$, no outside vertex was or
becomes a predecessor of $P\cup E$, and $x$ is one. Hence all
these $n$-sets are private at $x$.

On the local matrix the analogous operation replaces the rows of $I$
by their coordinatewise Boolean OR. Every old intersection maps into
the new intersection, so the minimum for each length drops by at most
$|I|-1$. The lifted-set proof gives avoidance through size
$n-|I|+1$. No columns need to be removed.

## The two-target volume threshold

There is a sharper asymptotic conclusion at the elementary two-target
threshold. Let $a_0>2$ solve
$$
 F(a_0)-F(a_0-1)=L .
$$
The left side is strictly decreasing to zero and tends to $2L$ at
$2$. Numerically $a_0=2.56218338\ldots$. If
$r=2$ and $|R|=(a_0+o(1))n$, one may replace the size bound on
$I$ by $o(n)$ and the exponent $0.034$ for disjoint pairs with
a common intersection by
$$
 J-o(1),\qquad
 J=G(a_0,1,1/(a_0-1))=0.21731164\ldots .
$$

To prove this fix any $\gamma<J$ with $\gamma>0$. Choose
$1/a_0<t<1/(a_0-1)$ with $G(a_0,1,t)>\gamma$, then take an
arbitrarily small fixed $\eta>0$ with
$(1-\eta)/(a_0-1)>t$. Repeat the pair proof with forbidden
size $e^{\gamma n}$, eligible size at most $(1+\eta)n$, and
cutoff $tn$. The upper tail on each fixed $Z_C$ has rate greater
than $\gamma$. The conditional lower tail has a strictly positive
rate because its limiting worst-case mean fraction is
$(1-\eta)/(a_0-1)$. The sum of the avoidance probabilities over
all columns is at most $e^{o(n)}$, by the defining equation of
$a_0$. The contribution of columns larger than $(1+\eta)n$
tends to zero exponentially since
$F(a_0)-F(a_0-1-\eta)>L$. The matching and pigeonhole argument
now loses at most $a_0h(\eta/a_0)+o(1)$ in the exponent.
First making $\gamma$ close to $J$, then making $\eta$ small,
and taking a diagonal sequence proves the assertion. All bounds are
uniform over the prescribed $U$.

## A separate assertion at arbitrary local size

The next lemma yields exact private tuples in a submatrix without the
numerical restrictions on $|R|$. Its price is a potentially larger
loss in the size of the sets one can still avoid.

Let $m=|R|$, assume the two local properties at the start of the note,
and let $0\le s\le n$. For a set $B$ of columns put
$$
 c(B)=\Pr\{\text{some }y\in B\text{ has } A_y\cap U=\varnothing\},
 \qquad U\text{ uniform among the }n\text{-sets of }R .
$$
Choose $\rho>0$ with
$$
 m\rho<\binom ns/\binom ms .
$$
In this lemma tuples are nonempty collections of at most $r$ distinct
column labels. There is a nonempty submatrix $X\times W$ in which every $r$-tuple
has a common winning row and every set of at most $s$ rows is avoided
by a column. For every $x\in X$ there is a probability law on
private tuples at $x$ in this submatrix with the following property.
A uniformly chosen coordinate $Y$ of the tuple can be coupled to an
$n$-set $U'$ of the original rows such that
$$
 A_Y\cap U'=\varnothing,
 \qquad
 \Pr(U'=u)\le \frac{1}{\rho\binom mn}\quad\text{for every }u .
$$
Here tuples may have length less than $r$ if repeated labels are
discarded. When $s\ge1$, shorter intersections have at least
$s+1$ rows, so every private tuple has exactly $r$ distinct labels.

Indeed, while a current row $x$ admits a set $B$ of current columns
with $c(B)<\rho$ meeting every private tuple at $x$, delete $B$
and $x$. Use all nonempty tuples of at most $r$ columns. If there are no
private tuples the empty set suffices. Every surviving tuple keeps a
winning row. The total capacity of deleted columns is less than
$m\rho$, by subadditivity. For a fixed set of $s$ original rows,
the probability that a uniform $n$-set contains it is
$\binom ns/\binom ms$. At least one such extension must therefore
be avoided by a surviving column. This proves the claimed avoidance
and prevents deletion of every column or every row.

Fix a row $x$ at termination. For nonnegative weights $w_y$ on
surviving columns set
$$
 L_w=\mathbb E\max_{y\in W,\ A_y\cap U=\varnothing} w_y ,
$$
with empty maximum zero. The columns with $w_y>L_w/\rho$ have
capacity less than $\rho$, by the strict inequality in the definition
and finiteness. When $L_w=0$ their capacity is zero. They cannot meet
every private tuple at $x$. Thus some such tuple has mean weight
at most $L_w/\rho$.

For completeness let $K$ be the convex hull of uniform coordinate
laws of private tuples at $x$. Let $Q$ consist of all column mass
vectors obtained by sending at most $1/(\rho\binom mn)$ units from
each $n$-set $u$ to columns avoiding it. Both sets are compact and
convex. The maximum of $w\cdot q$ over $q\in Q$ equals
$L_w/\rho$ for nonnegative weights. If $K$ and $Q$ were
disjoint, strict separation would give weights with the minimum on
$K$ greater than the maximum on $Q$. Replacing negative weights
by zero cannot decrease the minimum, and leaves the maximum unchanged
because arbitrary incoming mass can be discarded. This contradicts
the preceding mean weight bound. A vector in the intersection has total
mass one, hence its flow gives the required coupling.

## Limitations

Theorem 1 concerns prefixes whose predecessor sets lie in the stated
ranges. We do not deduce from $M=O(n2^n)$ alone that such a prefix
exists. The [two-target construction](output/pdf/depthtwo.pdf)
attains the asymptotic threshold in the pair case. We have no
example in the triple range. The contraction preserves the full local
intersection property but can reduce the guaranteed tournament index.
Its private target sets still have size $n$. In particular a strict
reduction of the index does not yield private sets at the reduced
index. The final lemma keeps an induced submatrix and has a different
tradeoff. None of these arguments determines the asymptotic order of
Schütte's function.

OpenAI Codex (GPT-6) developed this argument under the submitter’s direction.
