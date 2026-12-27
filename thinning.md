# Thinning a common predecessor set

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament on $M\ge n$ players has $S_n$ if every $n$ players have a common predecessor. Let $f(n)$ be its least possible order, $D(P)$ the players beating all of $P$, and $B_k$ the number of $n$-sets $T$ with $|D(T)|\le k$. Write $L=\ln 2$. We use natural logarithms. A property holds for density one of the integers if the proportion of exceptions up to $N$ tends to zero.

**Theorem.** For density one of the integers $n$, every $S_n$ tournament of order $M=f(n)$ has
$$
 \ln B_{\lfloor n^2/\ln n\rfloor}\ge n^{2-L-o(1)}.                  \tag{1}
$$
In fact let $0<a<1$ be fixed and put $k=\lfloor L n^2/(a\ln n)\rfloor$. For density one of the integers, take $s=\lfloor n^{1-a}/(\ln n)^3\rfloor$. Then
$$
 B_k\ge(1-o(1))\binom Ms M2^{-s}.                               \tag{2}
$$
For each fixed $u>2$ and $0<\eta<1$, at every sufficiently large record low of $f(n)/(n^u2^n)$ one can take $s=\lfloor(1-\eta)n^{1-a}/(2u)\rfloor$ with $1-o(1)$ in (2) replaced by $\eta-o(1)$.

For the sets counted in these lower bounds there is a partition into $s$ and $n-s$ players with every player of the larger part beating every player of the smaller one. The result uses information at several successive minimum orders. The earlier [compression estimate](compression.md) applies at every sufficiently large $n$ and also below the cutoffs above. These estimates leave the order of growth of $f(n)$ open.

## A finite bound

Let $1\le s<n$, $r=n-s$, and let $P$ be an $s$-set. Put $W=D(P)$, $m=|W|$. Any $r$-set $A$ of $W$ has at least one predecessor in $W$ by applying $S_n$ to $P\cup A$. Also $m\ge r$ since otherwise one could append all of $W$ to $P$ and pad. In particular $m\ge f(r)$. Let $\mathcal H$ consist of the **distinct sets** $D(P\cup A)$ with $A\subseteq W$, $|A|=r$. For $0<p<1$,
$$
 \sum_{H\in\mathcal H}p^{|H|}\ge f(r)-(1-p)m .                  \tag{3}
$$
Indeed, remove each player in $W$ independently with probability $p$. For every $H$ completely removed, restore one of its members. The resulting set $R$ intersects every $H$, including those arising from $r$-sets using restored players. If $|R|\le r$ one could choose an $r$-set of $W$ containing $R$, whose predecessors miss $R$. Hence $|R|>r$ and the induced tournament has $S_r$. Taking expected sizes gives (3).

For every integer $k\ge1$ this gives at least
$$
 m-(m-f(r))/p-\binom mr p^k                                    \tag{4}
$$
distinct predecessor sets of size at most $k$ at this prefix. Indeed divide (3) by $p$ and bound each of the larger terms by $p^k$. Each distinct small set gives a separate $n$-set $P\cup A$. The resulting $n$-sets at different $P$ are distinct. If a set had two different prefixes of size $s$ with all other members beating the prefix, two players in opposite differences would have to beat each other. We claim distinctness of the predecessor sets only within each prefix.

## Averaging the excess over the minimum

Now let $M=f(n)$. Write $F=M2^{-s}$ and
$$
 x_j=\ln(f(j)/2^j),\quad v=x_n-x_{n-1},\quad w=x_n-x_{n-s}.
$$
The recurrence $f(j)\ge2f(j-1)+1$ follows from the one-target case above and averaging indegrees. Thus $x_j$ is increasing. Every outdegree is at most $M-f(n-1)$. For uniform $P$, double counting and $2-e^{-v}\le e^v$ give
$$
 \mathbb E m
 =\sum_y\frac{\binom{|O_y|}s}{\binom Ms}
 \le F(2-e^{-v})^s\le F e^{sv}, \qquad f(r)=Fe^{-w},
$$
where $O_y$ is the set beaten by $y$. In particular $\mathbb E(m-f(r))\le F(e^{sv}-e^{-w})$.

Suppose $sv+w=O(p)$ and $p=o(1)$. The proportion with $m>2F$ is $O(p)$ by the last bound. On the other prefixes we can use $m\le2F$ to control the last term of (4). Since $M=O(n^2 2^n)$ by the classical first moment bound, for $p=n^{-a}$ and the stated $k$,
$$
 \ln((2F)^r p^k)\le L r^2+O(n\ln n)-L n^2+O(\ln n)\to-\infty
$$
whenever $s/\ln n\to\infty$ and $s=o(n)$. Summing (4) on the good prefixes, using $m\ge f(r)$ and charging the excess even on the omitted prefixes, now gives
$$
 \frac{B_k}{\binom Ms F}\ge 1-o(1)-\frac{sv+w}{p}.              \tag{5}
$$
Here $e^{sv}-e^{-w}=sv+w+O(p^2)$.

## The choices of length

At a record low, $v\le u\ln(n/(n-1))$ and $w\le u\ln(n/(n-s))$, so $sv+w\le (2u+o(1))s/n$. This gives the record assertion. There are infinitely many such lows since $u>2$.

For the density assertion use the stated $s=s(n)$ on a dyadic interval $N\le n<2N$ and write $s_*=\max s(n)$ there. The total increase of $x_j$ through $2N$ is $O(\ln N)$ by the classical upper bound. Each increment occurs in at most $s_*$ of the differences $w$. Thus
$$
 \sum_{N\le n<2N}(s(n)v+w)=O(s_*\ln N)=O(N^{1-a}/(\ln N)^2).
$$
All but $O(N/\ln N)$ indices of this interval satisfy $s(n)v+w\le n^{-a}/\ln n$ by Markov's inequality. This gives density one by summing dyadic intervals, and (5) gives (2). Finally take $a=L$ and use $\ln M=Ln+O(\ln n)$ and $\ln\binom Ms\ge s\ln(M/s)$ to obtain $\ln B_k\ge(L-o(1))n^{2-L}/(\ln n)^3$, proving (1).

## A packing at almost every prefix

On the density-one set constructed in the proof of (2), for all but an $o(1)$ fraction of the $s$-sets $P$, the following additional assertion holds. Every maximal disjoint family of members of $\mathcal H$ of size at most $k$ covers $(1-o(1))|D(P)|$ players. Maximality here is by inclusion, and the size bound applies to each member separately.

To see this, let $U\subseteq W$ contain no member of $\mathcal H$ of size at most $k$. Remove only players of $U$, independently with probability $p$. As in (3), the expected number of sets needing a restoration is at most $\binom mr p^{k+1}$, so
$$
 |U|\le (m-f(r))/p+\binom mr p^k.                                \tag{6}
$$
This applies in particular to the uncovered portion of $W$ after any maximal packing. For the indices in the density proof we have $\mathbb E(m-f(r))=o(pF)$. Thus for all but $o(1)$ of the prefixes we have $m-f(r)=o(pF)$ by Markov's inequality, with a threshold given by the square root of the normalized expectation. In particular $m=(1+o(1))F$. Applying the same tail bound as in (5) proves the assertion.

Consequently, for all but an $o(1)$ fraction of the players $y$, at least
$$
 (1-o(1))2^{-s}\binom Ms
$$
different $n$-sets with at most $k$ common predecessors have $y$ among those predecessors. Indeed take one maximal packing at each good prefix and one witnessing $n$-set $P\cup A$ for each member. The total number of incidences $(P,y)$ so covered is at least $(1-o(1))F\binom Ms$. For each $y$ the number is at most $\binom{|O_y|}s\le (1+o(1))2^{-s}\binom Ms$ by the degree bound and $sv=o(1)$. The average is within a factor $1-o(1)$ of this upper bound, so the same holds for almost all players. At a fixed player the counted tests from different prefixes are distinct by the split property.

## Finite checks

In the [Paley examples](thinning.py) of orders seven and nineteen the program enumerates 12,520 retained subsets across all proper nonempty prefixes for $n=2$ and $n=3$ respectively. It restores the least indexed player of every missed set, checks that the result hits every set of predecessors, and compares the expected number of missed sets with the polynomial in (3). It checks (4) and (6) at three probabilities for every $1\le k\le m$ in these examples, maximizing the admissible size in (6) by enumeration. It also checks the complements of 1,389 distinct maximal packing unions, counted separately at each prefix and threshold. The [counts](thinning.txt) are supplementary. Run `make thinning` to reproduce them.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
