# Merging two players and counting completions of the same prefix

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Fix a tournament of minimum order with property $S_n$, where $n\ge2$. Here $S_n$ means the order is at least $n$ and each $n$ players have a common predecessor.

Write $D(T)$ for the players beating all of $T$, and say that $T$ is private at $x$ if $D(T)=\{x\}$. All tests have size $n$. Let $M=f(n)$ be the minimum order, among tournaments on at least $n$ vertices, at which every test has a common predecessor. All logarithms are natural. Put $L=\ln 2$.

**Theorem.** In every tournament attaining $f(n)$, at least
$$
 (L/2-o(1))\,\frac{nM}{\ln n}
$$
tests have at most $1+n\lfloor (L/2)n/\ln n\rfloor$ common predecessors. This does not require the existence of a player with only one private test.

A fixed-parameter variant holds as well. If a positive fraction $a$ of the players have at most $h$ private tests each for a fixed integer $h\ge1$, then at least $(a c_h-o(1))nM$ tests have at most $nh+1$ predecessors. Here $c_h>0$ solves
$$
 (h+c_h)\ln(h+c_h)-h\ln h-c_h\ln c_h=L/2.
$$

## Merging a pair

Let $U_x$ be the union of all private tests at $x$. Every player has at least one such test since deleting a player must destroy the property. Given distinct players $x,v$, suppose that no test has $D(T)=\{x,v\}$. Then there is a prefix $P$ of size $n-1$, disjoint from $\{x,v\}$, such that
$$
 D(P)\subseteq (U_x\cup\{x\})\cup(U_v\cup\{v\}).                        \tag{1}
$$
Indeed, replace $x,v$ with a new player who beats exactly $(U_x\cup U_v)\setminus\{x,v\}$. Every test avoiding the new player keeps a winner outside the pair, or was private at one of the merged players and acquires the new one. A failing test exists by minimum order. It must consist of the new player and a set $P$ as above. Every original predecessor of $P$ outside $\{x,v\}$ must lose to the new player, giving (1).

Write $Z_x=U_x\cup\{x\}$. Every member of $U_x$ loses to $x$, so $D(P\cup\{x\})$ misses $Z_x$ and is a nonempty subset of $Z_v$. Likewise $D(P\cup\{v\})$ is a nonempty subset of $Z_x$. In particular these two completions have disjoint sets of predecessors.

## Counting large families of completions

Let $X$ consist of the players with at most $h$ private tests, so $|Z_x|\le nh+1$ for $x\in X$. Write $m=|X|$ and $r=nh+1$. Let $\mathcal B$ be the tests with at most $r$ predecessors and $B=|\mathcal B|$. Write $d_P$ for the number of $T\in\mathcal B$ containing an $(n-1)$-set $P$. Fix a threshold $K$. Call $P$ large if $d_P\ge K$.

Build a graph on $X$ of exceptional pairs. Include every pair occurring as the exact predecessor set of a test. Also include every pair $x,v$ for which $P\cup\{x\}$ and $P\cup\{v\}$ both belong to $\mathcal B$ for some prefix $P$ with $d_P<K$. The number of edges is at most
$$
 E=B+\tfrac12KnB,
$$
since $\sum_P d_P=nB$. Every other pair has a large prefix satisfying (1) with both completions in $\mathcal B$.

For each $x\in X$, let $k_x$ count the large $P$ with $x\notin P$ and $P\cup\{x\}\in\mathcal B$. For each such incidence choose one player in $D(P\cup\{x\})$ and collect these choices in $W_x$. Thus $W_x$ misses $Z_x$ and $|W_x|\le k_x$. For each nonexceptional pair $x,v$, (1) implies $W_x\cap Z_v\ne\varnothing$ and $W_v\cap Z_x\ne\varnothing$.

Assume $m>0$. At least $m/2$ vertices of the exceptional graph have degree at most $4E/m$. More generally, for any $0<\eta<1$, all but at most $\eta m$ of its vertices have degree at most $2E/(\eta m)$. Let $X'$ be the latter low-degree set and $m'=|X'|$. Color the induced graph with at most $1+2E/(\eta m)$ colors. In a random subset of all players with independent inclusion probability $p$, the events of containing $W_x$ and missing $Z_x$ are disjoint within each color class. Their probabilities are at least $p^{k_x}(1-p)^r$. Arithmetic and geometric means yield
$$
 \ln\frac{m'}{1+2E/(\eta m)}
 \le r\ln\frac1{1-p}+\frac{\sum_{x\in X}k_x}{m'}\ln\frac1p.              \tag{2}
$$

There are at most $nB/K$ large prefixes. Two distinct ones occur together in at most one test. Counting a test once, then charging its extra occurrences to pairs of large prefixes gives
$$
 \sum_{x\in X}k_x\le \sum_{P:\ d_P\ge K} d_P
 \le B+\tfrac12(nB/K)^2.                                                   \tag{3}
$$

## Consequences

We have $M\ge 2^n$ by iteratively adding a target of largest outdegree among the current common predecessors. Suppose $h=O(n)$ and $m\ge M/n$. We may take $B\le nM$ since larger values already prove both conclusions. Take $K=n^4\sqrt M$ and $\eta=1/n$. By (3) the total number of incidences is at most $B+M/(2n^4)$. Only $\tfrac12(nB/K)^2$ of these counted with multiplicity can be repeats, and the left side in (2) is at least $\frac12\ln M-O(\ln n)\ge (L/2)n-O(\ln n)$.

For fixed $h$ and $m\ge aM$, take $p=c_h/(h+c_h)$ in (2). The equation in the statement is exactly $h\ln(1/(1-p))+c_h\ln(1/p)=L/2$. This gives the fixed-parameter conclusion.

For the unconditional theorem put $h=\lfloor (L/2)n/\ln n\rfloor$ and $p=1/n$. Then $r\ln(1/(1-p))=o(n)$, giving
$$
 \sum_{x\in X}k_x\ge (L/2-o(1))nm/\ln n .                              \tag{4}
$$
When $m<M/n$ this estimate can be replaced by zero at a cost of $o(nM/\ln n)$.

We must also charge the many private tests owned by players outside $X$. To avoid counting them twice, **remove** any $h$ private tests at each such player from $\mathcal B$ before defining the degrees $d_P$. This removal might discard a completion $P\cup\{x\}$ of a merging pair. Its sole predecessor must belong to $Z_v$. For a fixed $v\in X$, each of the at most $r$ possible owners in $Z_v$ has at most $h$ discarded tests and each of these supplies at most $n$ choices of $x$. Mark such pairs as additional exceptional edges. Recompute the degrees and the exceptional graph on the retained family. The bound $KnB/2$ still applies to all prefixes below the threshold after removal. Thus the bound on $E$ increases by at most $mrhn$, which does not change the estimate of the left side of (2). The upper bound (3) now uses $B-h(M-m)$ for the first term, while the error can still use the original $B$. Therefore (4) gives
$$
 B\ge h(M-m)+(L/2-o(1))nm/\ln n-o(nM/\ln n),
$$
which is the claim.

This constrains the number of tests of low multiplicity in a tournament of least order. It does not determine the growth of $f(n)$.

OpenAI Codex (GPT-6) developed and drafted this proof under the submitter’s direction.
