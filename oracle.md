# A fixed response rule for adaptive tests of predecessor traces

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

## What this tests

Fix an integer $i\ge 3$ as $n\to\infty$. In a tournament with Schütte's
property $S_n$, fix $n-i$ targets and let $R$ be their common predecessors.
A column is the set of members of $R$ beating one more target. Every
$n$-subset of $R$ is disjoint from some column. Any $i$ columns have a
nonempty intersection, and the intersections of $i-1$ columns have size
at least $n+1$. The last assertion follows by using a single additional
target beating all the remaining predecessors if there are at most $n$.
Minima at earlier stages give further lower bounds.

Here we study a weaker procedure. A query specifies $U\subset R$ of size
$n$ and returns the index and **entire column** of the first column
disjoint from $U$ in a hidden ordered list. Smaller queries can be padded
by any fixed rule. The list is drawn once before any queries. Repetition
gives the identical answer. The procedure can use arbitrary computation,
private randomness independent of the list, and every entry of its
transcript. It has no other access to the list.

This is an obstruction to arguments based on finding a small intersection
among columns returned by such a rule. It gives no construction of
tournaments. In fact, with high probability an observer who knows the
list can expose a bad pair in just two queries.

## Parameters

Use natural logarithms, $h(z)=-z\log z-(1-z)\log(1-z)$ and
$F(w)=w h(1/w)$ for $w\ge1$. For $1/2\le p<1$ put

$$
 x_0=0,\qquad x_j=\sum_{\ell=0}^{j-1}p^{-\ell},\quad
 x_{j-1}=p(x_j-1),\qquad x=x_i,\qquad y=x_{i-1}.
$$

Assume the strict inequality

$$
 I(p)=F(x)-F(x-y)<\log 2. \tag{1}
$$

Here $p$ is the density sought on the rows **outside** the query. In
particular $p=1/2$ gives $x_j=2^j-1$, and the identity

$$
 F(x)-F(x-y)=x h(y/x)-(x-1)h(y/(x-1))
$$

proves (1) strictly in this case.

## Statement

For some $\beta,\tau>0$ depending only on $i,p$, there is a distribution
on ordered lists of at most $2^n$ columns on $\lceil xn\rceil$ rows with
the following properties.

* With probability tending to one every possible query has a response.
* For any adaptive procedure making at most $\exp(\beta n)$ queries,
  with probability tending to one **every** $j$ distinct returned indices
  have intersection of size at least $(x_{i-j}+\tau)n$ for $1\le j<i$,
  and every $i$ have a nonempty intersection. All subfamilies can be
  tested, including ones selected retrospectively in arbitrary order.
  The failure probability bound is uniform over the procedures.
* With probability tending to one there exist two queries whose responses
  intersect in fewer than $x_{i-2}n$ rows.

The second assertion bounds the supremum of the failure probabilities.
The third rules out bounding the probability of the union over all
procedures. One can condition the list distribution on full coverage
and on the existence of the bad pair without changing the second assertion.

## The list and the one-step estimate

Choose a sufficiently small fixed $\epsilon>0$, set $q=p+\epsilon<1$,
$m=\lceil xn\rceil$, and $w=\lfloor q(x-1)n\rfloor$. Each column is an
independent uniform $w$-subset of $R$. Write

$$
 a_n=\frac{\binom{m-n}{w}}{\binom mw}
     =\frac{\binom{m-w}{n}}{\binom mn}
     =\exp(-I_q n+O(\log n)),\qquad
 I_q=F(x)-F(x-q(x-1)).
$$

By continuity $0<I_q<\log 2$. Take
$L=\lceil n^2/a_n\rceil\le 2^n$ columns for all sufficiently large $n$.
The probability of missing some query is at most $2^m\exp(-n^2)$.

Call a family of columns valid if it satisfies the intersection bounds
in the second assertion with $\tau=\epsilon/2$. Suppose a fixed valid
family has at most $Q$ members. Given a fixed query $U$, a fresh column
$C$ conditional on avoiding $U$ is uniform on the $w$-subsets of
$R\setminus U$. Its size exceeds $(y+\tau)n$ for large $n$.
For any intersection $B$ of $j$ old columns, $1\le j\le i-1$, put
$k=i-j$. Then

$$
 \mathbb E(|B\cap C|\mid C\cap U=\varnothing)
 =\frac{w}{m-n}|B\setminus U|
 \ge q(x_k-1+\tau)n-O(1).
$$

For $k\ge2$ the excess over $(x_{k-1}+\tau)n$, divided by $n$, is at
least $\epsilon(x_k-1)-(1-q)\tau-o(1)\ge\epsilon/2-o(1)$.
For $k=1$ the mean is at least $q\tau n-O(1)$. The positive buffer at
level $i-1$ matters here because the query could otherwise remove all
but one of the rows of $B$.

The hypergeometric lower tail bound for sampling without replacement,
$\Pr(X\le\mathbb EX-t)\le\exp(-2t^2/w)$, and a union bound show

$$
 \Pr(C\cap U=\varnothing,\ \text{adjoining } C
       \text{ spoils validity})\le
 a_n\, i(1+Q)^{i-1}\exp(-c n) \tag{2}
$$

for a constant $c>0$. For fixed $i,p$ one can take
$c=c_0(i,p)\epsilon^2$ for all sufficiently small $\epsilon$ with
$n\epsilon$ sufficiently large. Every old intersection was allowed.
No randomness of the old family was used.

## Conditioning on the full transcript

Take $Q=\lfloor\exp(\beta n)\rfloor$ with
$0<\beta<\min(I_q/2,c/(2i))$. Fix the private randomness of the
procedure. Stop on a missing response or a validity failure. Condition
on a particular successful transcript so far. For each unused index
$b$, the only restrictions on its column are that it intersect the
earlier queries whose returned indices were greater than $b$.
Indeed, after the transcript is fixed the queries are fixed and these
restrictions, together with the returned column identities and values,
characterize that transcript. The restrictions factor over indices.
For any unused index their unconditional probability is at least
$1-Qa_n=1-o(1)$.

The next query is fixed given this transcript. In (2) we can discard the
restrictions in the numerator and divide by $1-Qa_n$. A returned index
already in the transcript cannot create a new violation. Taking a union
over unused indices and then query times bounds the probability of any
validity failure before stopping by

$$
 \frac{QL a_n\, i(1+Q)^{i-1}\exp(-cn)}{1-Qa_n}=o(1).
$$

Add the probability of any missing response, then average over the
procedure's private randomness. This proves the first two assertions.
In particular there is no assumption that a new query, conditional on
the previous failures at an index, is still likely to be answered
there. The factor $La_n=O(n^2)$ is what makes the union bound useful.

## Why omniscient selection is different

Fix the first column $C_1$. Put $t=x_{i-2}=p(y-1)>0$.
For two independent uniform columns of size $yn+O(1)$ the exponent for
intersection size $tn+O(1)$ is

$$
 J=xh(y/x)-y h(t/y)-(x-y)h((y-t)/(x-y)).
$$

There is a strict gap

$$
 J=I(p)-[F(y)-F(y-t)]<I(p). \tag{3}
$$

To see this, condition the second column on avoiding a prescribed
$n$-subset of the first. Its intersection with the first then has mean
$tn+O(1)$, so an integer within bounded distance of the mean has
probability $\exp(o(n))$ by the hypergeometric formula and Stirling's
estimate. Given intersection size $tn+O(1)$, the avoidance probability
is $\binom{yn-tn+O(1)}n/\binom{yn+O(1)}n$. Comparing the two orders of
conditioning gives (3). All entropy arguments in $J$ are interior,
since $y-t=p(x-y)$ and $0<t<y$.

Consequently one can fix $0<t'<t$ close to $t$, and then $\epsilon>0$
small enough that with the actual weight $w$ the probability of
$|C_b\cap C_1|=\lfloor t'n\rfloor$ is
$r_n=\exp(-J' n+o(n))$ with $J'<I_q$. This is continuity of the same
hypergeometric exponent in both parameters. Choose
$J'<\alpha<I_q$ and consider indices $2\le b\le K=\lfloor\exp(\alpha n)\rfloor$.
Conditional on $C_1$ their number meeting this intersection test is
binomial with mean $(K-1)r_n\to\infty$, hence is at least half the mean
with high probability.

For each such $b$ choose, using only $C_1,C_b$, an $n$-subset $U_b$ of
$R\setminus C_b$ meeting $C_1$. This is possible since
$C_1\setminus C_b\ne\varnothing$ and $m-w\ge n$. Conditional on these
two columns the probability of some index $2,\ldots,b-1$ avoiding $U_b$
is at most $Ka_n=o(1)$. Thus the expected number of preempted choices
is $o((K-1)r_n)$. By Markov's inequality at least one of the bad
columns is returned by its query with high probability. The first
column is returned by any $n$-subset of its complement. This proves the
third assertion, including reachability under the fixed rule.

## Profiles below one

At any fixed depth, continuity of (1) permits $p>1/2$, decreasing every
$x_j$ for $j\ge2$ below $2^j-1$. Some illustrative values follow.
The logarithmic slacks are rounded down.

| $i$ | $p$ | $x_i$ (approx.) | $\log 2-I(p)$ exceeds |
|---:|---:|---:|---:|
| 3 | 0.5460 | 6.18590 | 0.00014 |
| 4 | 0.5191 | 13.78650 | 0.00016 |
| 5 | 0.5087 | 29.35987 | 0.00007 |
| 6 | 0.5041 | 60.93077 | 0.00010 |

These are separate choices of $p$ at each starting depth. All levels in
one experiment use the same $p$. For any prescribed query budget
$Q=\exp(o(n))$ one may take $\epsilon=\epsilon_n\to0$ with
$n\epsilon_n^2/\log(n+Q)\to\infty$, so the positive buffer goes to zero.
One may also approach any endpoint of an interval satisfying (1) from
within that interval by a diagonal choice of parameters. The bounds on
intersections are lower bounds. Along a descending path, however, they
give the actual limiting sizes. To see this, take $\epsilon_n\to0$ as
above and always choose the next query within the current intersection
of all earlier responses. Every previously selected column meets the
query, so the response is fresh. For the current intersection $B$, the
comparison mean for a fresh independent column given avoidance is
$w(|B|-n)/(m-n)$. The same transcript argument with a two-sided
hypergeometric bound gives an error $o(n)$ with high probability along
all $i$ steps. Induction therefore gives the successive normalized
sizes $x_i,x_{i-1},\ldots,x_0$. Simultaneous validity supplies enough
rows for the last query even though $x_1=1$.

This construction does not achieve a limiting coefficient bounded
strictly below one as $i\to\infty$. Indeed $x\ge i$ and for $p$ bounded
away from one,

$$
 I(p)=-\log(1-p)-\frac{p}{2(1-p)x}+O(x^{-2}).
$$

This follows by expanding $F(w)=1+\log w-1/(2w)+O(w^{-2})$.
Condition (1) itself keeps $p$ away from one, since
$F(x)\ge\log x$ and $F(1+(1-p)(x-1))\le 1+\log(1+(1-p)(x-1))$.
It follows first that $p=1/2+O(1/x)$, then that $x$ grows exponentially
in $i$, and finally that $x/2^i\to1$ by the geometric sum for $x$.
For example $p=1/2+\alpha 2^{-i}$ with fixed $0<\alpha<1/4$ works for
large $i$ and gives

$$
 I(p)=\log 2+(2\alpha-1/2)2^{-i}+o(2^{-i}),\qquad
 x_i=2^i-1-2\alpha(i-2)+o(1).
$$

Thus a fixed positive saving at each finite depth is compatible with
this access restriction. Proving an obstruction for all columns at
once, or using the additional constraints imposed by tournament
orientations, remains a separate problem.

OpenAI Codex (GPT-6) developed this argument under the submitter’s direction.
