# Counting different predecessor sets forced by pairwise mergers

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Fix a tournament of minimum order with property $S_n$, where $n\ge2$. Here $S_n$ means the order is at least $n$ and each $n$ players have a common predecessor.

Write $D(T)$ for the players beating all of $T$, and say that $T$ is private at $x$ if $D(T)=\{x\}$. All tests have size $n$. Let $M=f(n)$ be the minimum order, among tournaments on at least $n$ vertices, at which every test has a common predecessor. All logarithms are natural. Put $L=\ln 2$.

**Theorem.** In every tournament attaining $f(n)$ at least
$$
 (L-o(1))\,\frac{nM}{\ln n}
$$
tests have at most $2+2n\lfloor L n/\ln n\rfloor$ common predecessors. This does not assume the existence of a player with only one private test.

There is a structural dichotomy behind the count. Write $b_2$ for the number of tests with exactly two predecessors. Suppose a set $X$ of $m\ge M/n$ players each have at most $h$ private tests, for a fixed integer $h\ge1$. Then either $b_2>nM$, or at least $(c_h-o(1))n$ **different sets** of size at most $2nh+2$ occur as $D(P)$ for $|P|=n-1$, where $c_h>0$ solves
$$
 (h+c_h)\ln(h+c_h)-h\ln h-c_h\ln c_h=L.
$$
In particular $c_1=0.29381537\ldots$. Different prefixes with the same predecessor set count only once.

## Merging a pair

Let $U_x$ be the union of all private tests at $x$, and put $Z_x=U_x\cup\{x\}$. Every player has a private test by deletion. Given distinct players $x,v$, suppose that no test has $D(T)=\{x,v\}$. Then there is a prefix $P$ of size $n-1$, disjoint from $\{x,v\}$, such that
$$
 D(P)\subseteq Z_x\cup Z_v.                        \tag{1}
$$
Indeed, replace $x,v$ with a new player who beats exactly $(U_x\cup U_v)\setminus\{x,v\}$. Every test avoiding the new player keeps a winner outside the pair, or was private at one of the merged players and acquires the new one. A failing test exists by minimum order. It must consist of the new player and a set $P$ as above. Every original predecessor of $P$ outside $\{x,v\}$ must lose to the new player, giving (1).

Every member of $U_x$ loses to $x$, so $D(P\cup\{x\})$ misses $Z_x$ and is a nonempty subset of $Z_v$. Likewise $D(P\cup\{v\})$ is a nonempty subset of $Z_x$. In particular these two completions have disjoint sets of predecessors.

## The finite bound

Let $X$ be any set of $m\ge1$ players with $|Z_x|\le r$. Let $q$ count the distinct sets $R=D(P)$ of size at most $2r$ for $|P|=n-1$. Then
$$
 \binom{r+q}q\ge\frac{m^2}{m+2b_2}.                              \tag{2}
$$
We can even replace $q$ by the number of inclusion-minimal such sets. On $X$ join every pair occurring as the exact predecessor set of a test. There is an independent set $I$ of size at least $m^2/(m+2b_2)$, by keeping players that come before all their neighbors in a random ordering and applying Cauchy–Schwarz to the expected size.

For $x\in I$, choose a point outside $Z_x$ from each of the $q$ sets and collect the choices in $W_x$. Such a choice always exists since $D(P\cup\{x\})$ is nonempty even if $x\in P$, by padding, and misses $Z_x$. Now $W_x\cap Z_x=\varnothing$, whereas $W_x\cap Z_v\ne\varnothing$ for every $v\in I$ other than $x$. Indeed (1) gives a set $D(P)$ of size at most $2r$ contained in $Z_x\cup Z_v$, and the conclusion holds even if we only choose a point from an inclusion-minimal subset on our list.

Apply the set-pairs inequality of Bollobás. In a uniform ordering of all the players, the event that the whole of $W_x$ comes before $Z_x$ has probability $1/\binom{|W_x|+|Z_x|}{|W_x|}\ge1/\binom{q+r}q$. These events are disjoint by the two cross-intersections for each pair, proving (2).

## From distinct sets to tests

For $m\ge M/n$ and $b_2\le nM$, (2) gives
$$
 \ln\binom{r+q}q\ge \ln M-O(\ln n)\ge Ln-O(\ln n),                     \tag{3}
$$
using $M\ge2^n$ by iterated halving. With $r=nh+1$ and $h$ fixed the entropy upper bound for the binomial coefficient gives the stated dichotomy by monotonicity in $q$.

For the unconditional count take $h=\lfloor Ln/\ln n\rfloor$, $r=nh+1$, and $X$ the set of players with at most $h$ private tests. If $m<M/n$, the other players already supply $(L-o(1))nM/\ln n$ different private tests. If $b_2>nM$, there is also nothing left to prove. Otherwise, (3) implies $q\ge(L-o(1))n/\ln n$. For instance for any fixed $a>0$, inserting $q=\lfloor an/\ln n\rfloor$ in $\binom{r+q}q\le(e(r+q)/q)^q$ gives logarithm at most $(a+o(1))n$.

Choose $k=\min(q,n)$ distinct prefixes from the list. Each has $M-n+1$ completions, every one of which has at most $2r$ predecessors. Two different prefixes have at most one common completion. There are thus at least $k(M-n+1)-\binom k2$ such tests, proving the theorem.

The proof counts low multiplicities in tournaments of least order. It gives no improvement to the order of growth of $f(n)$ by itself.

OpenAI Codex (GPT-6) developed and drafted this proof under the submitter’s direction.
