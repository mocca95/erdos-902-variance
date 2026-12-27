# A simultaneous repair below the random Schütte threshold

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Write $D(Y)$ for the vertices beating all members of $Y$. Let $f(n)$ be the minimum order, among tournaments of order at least $n$, at which every $n$-set $Y$ has $D(Y)\ne\varnothing$. Put $L=\ln 2$.

**Theorem.** For an absolute constant $a$ and all sufficiently large $n$,
$$
 f(n)\le\left\lceil 2^n\left[L n^2+n\ln n+(1+\ln L-2L)n+(1/L-1/2)\ln n+a\right]\right\rceil.                 \tag{1}
$$
This saves $(2\ln 2)n2^n+O(2^n)$ compared with the first-moment upper bound. The leading order remains unchanged. At this order a fair random tournament can, with high probability, be converted into one having the required property by reversing at most one edge per initially uncovered set.

## The repair rule

Use the order $M$ on the right of (1). In the initial tournament put
$$
 N(Y)=\{x\notin Y: x\text{ beats all but at most one member of }Y\}.
$$
All sets called $Y$ or $W$ below have size $n$. An uncovered set has $D(Y)=\varnothing$. For each uncovered $Y$ choose a list $R(Y)\subseteq N(Y)$. For every covered $Y$ set $R(Y)=D(Y)$. Join $Y,W$ when **at least one is uncovered** and
$$
 R(Y)\cap W\ne\varnothing,\qquad Y\cap R(W)\ne\varnothing.
$$
Call $Y$ threatened if it admits an injection $x\mapsto W_x$ from $D(Y)$ to its uncovered neighbors such that $x\in W_x$. Every uncovered set is threatened. All these conditions refer to the initial tournament.

For each uncovered $Y$ choose $x\in R(Y)$ outside all its threatened neighbors, provided this is possible. Reverse its single loss $y\to x$ with $y\in Y$. Choose all reversals using the initial tournament and perform their union simultaneously.

The new win of $x$ over $Y$ persists. If another repair destroyed a win $x\to z$ with $z\in Y$, its uncovered set $W$ would contain $x$ and its selected candidate $z$ would belong to $Y\cap R(W)$. This gives a threatened neighbor $W$ containing $x$, a contradiction.

If a previously covered $Y$ lost all its original witnesses, each such witness $x$ would have lost a win against some $y\in Y$ by the repair of an uncovered set $W_x\ni x$ with chosen candidate $y$. These $W_x$ are distinct since each repair changes just one edge. They show that $Y$ is threatened. But the choice for $W_x$ then forbids $y\in Y$, a contradiction.

## The random tournament

Take independent fair games and put
$$
 p=2^{-n},\qquad \lambda=Mp,\qquad A=\binom Mn,\qquad B=Ae^{-\lambda}.
$$
Stirling's formula gives
$$
 \ln A=Ln^2+n\ln n+(1+\ln L)n+(1/L-1/2)\ln n+O(1),
 \qquad p^2 B\to e^{(1+\ln L-2L)/L-a}/\sqrt{2\pi}.                         \tag{2}
$$
Choose $a$ sufficiently large throughout. The mean number of uncovered sets is $A(1-p)^{M-n}=(1+o(1))B$, of order $4^n$. In comparison, setting this mean to one on the decreasing branch gives the expansion in (1) with $2Ln$ added inside the brackets and an $O(1)$ term in place of $a$. Indeed replacing $1+\ln L-2L$ by $1+\ln L$ makes $\ln B$ bounded with either sign available by varying $a$. The consecutive ratio of the first moment is $(1-p)(M+1)/(M+1-n)<1$ there and thereafter.

Put $q=10n$ and $k=\lceil n^2/1000\rceil$. For each $Y$ the mean of the binomial count $|N(Y)|$ is $(M-n)(n+1)p\sim Ln^3$. By a Chernoff bound and a union bound over $A$ tests, with high probability all these counts exceed $n^3/4$. Given such a tournament, draw independently a uniform $q$-subset of $N(Y)$ at each uncovered $Y$. By sampling without replacement the probability that any specified $j$ distinct candidates there all occur in its list is at most
$$
 \theta^j,\qquad \theta=40/n^2.
$$
It is zero for $j>q$.

We may further assume no two distinct sets with fewer than $k$ winners each have intersection greater than $3n/4$. For a fixed pair the number of vertices outside its union beating at least one of its sets is binomial with success probability at least $3p/2$. By comparison with a binomial of parameters $M-2n,3p/2$, of mean $\mu$, the probability of at most $2k$ successes is bounded by
$$
 \exp(-\mu+2k\ln(e\mu/(2k)))\le \exp(-n^2)
$$
for large $n$, since $\mu/n^2\to 3L/2$. There are at most $A2^n M^{n/4}=\exp((5L/4+o(1))n^2)$ such pairs before imposing the winner conditions. This proves separation with high probability.

We estimate probabilities **jointly** with these two high-probability conditions. We do not condition the games on them.

## Counting connected families

Take $t+1\le n^2$ distinct sets forming a rooted tree along the neighbor relation. We allow additional edges. Mark either all the sets ($b=1$) or all except the root ($b=0$). Require the marked sets to have pairwise intersection at most $3n/4$ and every witness of every marked set to lie inside the union $U$ of the family.

For any fixed family each vertex outside $U$ beats at least one of the $t+b$ marked sets with probability at least
$$
 (t+b)p-\binom{t+b}2p2^{-n/4}
$$
by inclusion and exclusion. This is independent across exterior vertices and independent of all games inside $U$. Since $|U|\le n^3$ and $t\le n^2$, the probability of the necessary exterior condition is at most
$$
 \exp(-(t+b)\lambda+o(1))                                \tag{3}
$$
uniformly. We impose the intersection restriction only to obtain (3), dropping it for the internal count.

Label each node covered or uncovered according to its status. To justify multiplying (3) by interior bounds, expand each tree edge into a choice of a candidate on each side witnessing the edge. For each node labeled uncovered, charge $\theta$ for each distinct candidate required of its list, discarding terms requiring more than $q$ candidates there. This is an upper bound on the list probability **given all the games**, on the event of sufficiently large pools. After charging we keep the interior tests of membership in $N$ for those candidates, and in $D$ for candidates at covered nodes. Except for (3) and restrictions on internal winners specified below, we drop the conditions on numbers of winners and pool sizes. This leaves only conditions on internal games.

### Counting a child

First take $b=1$ and require that each node have fewer than $k$ winners. There are at most $4^t$ rooted plane tree shapes by the up and down steps of their contour walks. Each family of interest admits such a description. There are at most $2^{t+1}$ labelings. Fix the shape and labeling, assign the root in $A$ ways, and assign sets in preorder, each after its parent. We show that the total weight, summing over choices and averaging over new games, is at most $C p^2 A$ per new set, for an absolute constant $C$.

Let $H$ be the union of the sets already assigned. Expose all games inside $H$. For a child $W$ of $Y$ first choose $x\in R(Y)\cap W$.

* If $Y$ is covered, discard any history with $|D(Y)\cap H|\ge k$. This is an interior test. There are at most $k$ choices of $x$ inside $H$, and outside $H$ the total weight is at most $Mp$ by exposing games against $Y$. This costs $O(n^2)$ in all.
* If $Y$ is uncovered, at most $q$ candidates required earlier at $Y$ can be reused without paying another list factor. All are in $H$. The cost of the new choices, charging for the list and testing almost-wins outside $H$, is at most $\theta(|H|+M(n+1)p)$. Thus the total cost is $O(n)$.

The games of $x$ against $Y$ are now known and $x$ loses at most once there. There are $An/M$ possible $W$ containing $x$. To test the other half of the neighbor relation take $y\in Y\cap R(W)$. Write $u=|(W\setminus\{x\})\cap H|$. The $n-1-u$ games of $y$ against $W\setminus(H\cup\{x\})$ are independent and fresh.

* If $W$ is covered, $y$ must beat $x$. There is at most one such $y$, and it must win all the fresh games, of probability $2p2^u$.
* If $W$ is uncovered, each $y$ losing to $x$ must win all those games. For the at most one $y$ beating $x$, a further loss is allowed, giving probability at most $2np2^u$. Summing over $y$ and charging for its first use at $W$ costs at most $4np2^u\theta$. Choices with $y\in W$ are impossible.

For uniform $W$ containing $x$,
$$
 \mathbb E 2^u
 =\sum_{J\subseteq H\setminus\{x\}}\Pr(J\subseteq W)
 \le (1+(n-1)/(M-1))^{|H|}\le 2.
$$
After summing over $W$, the second half therefore costs $O(Ap^2/n)$ for a covered child and $O(Ap^2/n^2)$ for an uncovered one, using $Mp\sim Ln^2$. Two covered nodes cannot be adjacent. Thus the product of the two costs is always $O(Ap^2)$. The bound is uniform over the interior games already exposed. In each summand the new tests use only games inside $H\cup W$. Exposing all other games inside that union allows iteration, or equivalently backward induction over the preorder.

Combining this count with (3), the probability that such a family exists is at most
$$
 2e^{o(1)}B\rho^t,\qquad \rho=C_0p^2 B,                       \tag{4}
$$
where $C_0$ is an absolute constant absorbing the shapes and labels.

### A star with unrestricted center

If a threatened set $Y$ has at least $k$ winners, choose $k$ distinct such winners and their distinct certifying uncovered neighbors. Use (3) with $t=k$ and $b=0$, since the leaves are separated and have no winners. For the interior bound, choose all $k$ winners $x_i$ first, at total cost at most $(Mp)^k$ by independence. Include them in the initial $H$ along with $Y$ and expose all games there. Now assign the leaves in order. The second half of the child calculation alone applies to each leaf containing its prescribed $x_i$, costing $O(Ap^2/n^2)$, as $|H|\le n+k+nk\le n^3$. Thus the probability bound for this star is
$$
 e^{o(1)}A\rho^k,                                               \tag{5}
$$
enlarging $C_0$ if needed. By (2) we can take $a$ so large that $\rho\le e^{-2000}$ for all sufficiently large $n$. Then (5) tends to zero since $\ln A\sim Ln^2$. Hence with high probability every threatened set has fewer than $k$ winners.

### Neighbors of an uncovered set

If an uncovered set $Y$ has at least $n$ threatened neighbors, start with $Y$ and take $n$ of them in succession, adding each together with its own uncovered certifying sets. Ignore repetitions. Stop after the first complete addition bringing the size to at least $n+1$. This produces a connected family of size between $n+1$ and $n+k\le n^2$. Every member is threatened, and all its winners lie in the union by construction. Separation applies to every pair. Take a spanning tree and apply (4). The sum of the bounds is at most
$$
 2e^{o(1)}B\sum_{t\ge n}\rho^t=o(1)
$$
by (2).

It remains to bound how many candidates one neighbor can exclude. If an uncovered $Y$ has a threatened neighbor $W$ containing at least five members of $R(Y)$, use $Y,W$ together with the uncovered sets certifying the threat at $W$. Again all winners are internal, and there are at most $k+2$ nodes. Use a tree rooted at $Y$ with first child $W$ and any further nodes children of $W$. In place of the first child bound simply sum over $W$ in $A$ ways and require five specified members of $W\setminus Y$ to beat all but at most one of $Y$. This costs at most $A\binom n5((n+1)p)^5$ including the choice of five, by independence. Drop **all** other candidate requirements for this first edge, so no lists have been charged when the ordinary child estimates resume. By (3) and the remaining child estimates, the probability of such a pair is bounded by
$$
 O(B^2 n^{10}p^5)\sum_{j\ge0}\rho^j=o(1).
$$
Indeed $B=O(p^{-2})$. Consequently each uncovered set loses at most $4(n-1)$ choices from its $10n$-element list. The repair rule proves (1).

## How many sets need repair?

If $X$ counts the initially uncovered sets then $X/B$ tends to one in probability. In the second factorial moment, the expected contribution of pairs with intersection above $3n/4$ is $o(1)$ by the separation calculation. For each other distinct pair the exterior calculation in (3) gives an upper bound $e^{-2\lambda+o(1)}$, regardless of adjacency. Thus $\mathbb E[X(X-1)]\le (1+o(1))B^2$. The conclusion follows from $\mathbb E X\sim B\to\infty$ by Chebyshev. This proof applies also at the order in [the local lemma refinement](simultaneous.md).

## Reproducibility

[The check program](repair.py) enumerates protected choices on small random instances, verifies the resulting tournaments by direct intersection, and checks the intersection moment used above. See [the recorded output](repair.txt). These finite checks are separate from the asymptotic argument.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
