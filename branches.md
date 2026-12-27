# Allowing a different continuation after each response

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

The [private-set path construction](shells.md) forces one particular player at each step. Here we permit any number of possible responses and a different continuation after each one. The leading threshold is unchanged in a fair random tournament.

## Rules and result

The initial active set $R$ is the entire vertex set. In a round the first player names any $T\subseteq R$ of size at most $n$ such that
$$
 E(T)=\{x: D(\{x\})\cap T=\varnothing\}\ne\varnothing,
$$
where $D(S)$ denotes common predecessors. The second player chooses any $x\in E(T)$, and $R$ becomes $R\cap D(\{x\})$. This removes $x$ itself if present. Both players know the tournament. The empty test is allowed. A winning strategy empties the active set within $n$ rounds for **every** response sequence.

Let $L=\ln 2$, $p=2^{-n}$, $M$ be the tournament order and $\lambda=Mp$. Fix constants $c_0>0$ and $0<c_-<\sqrt2 L<c_+$. In a tournament with independent fair games, with probability tending to one:

* If $c_0n\le\lambda\le c_- n^{3/2}$, there is a winning strategy.
* If $\lambda\ge c_+n^{3/2}$, there is none.

The first assertion follows from [the private-set path theorem](shells.md), since a private set with no internal winner has just one possible response. A win in this game implies failure of $S_n$. Failure of $S_n$ itself requires only a single list of targets with no common predecessor. Thus the upper side of our threshold is compatible with the existence of many such lists.

## Two possibilities for a strategy

Put $c=c_+$ and $M_0=\lceil c n^{3/2}2^n\rceil$. Fix $0<\varepsilon<1$ so small that
$$
 (1-\varepsilon^2)c^2/(2L)>L.
$$
Write
$$
 s=\lfloor(1-\varepsilon)c\sqrt n/L\rfloor,\quad
 h=\lceil4\log_2 n\rceil,\quad H=n^{5/4},\quad k=\lceil K\sqrt n\rceil,
$$
with $K>L/(\varepsilon c)$. A step is called small if $|E(T)|\le H$.

Suppose a winning strategy exists. Continue it with empty tests after success. We may restrict attention to histories with distinct answers. For $T\ne\varnothing$, every row in $T$ beats all previous answers, so none of those answers can belong to $E(T)$. When $T$ is empty any fresh answer works. Fix any reached prefix of $n-s$ distinct answers.

* If some continuation with distinct answers has at most $h$ steps among the last $s$ that are not small, keep the full list and $m=s-h$ small steps among the last $s$.
* Otherwise construct $k$ lists with that prefix one at a time. Whenever a step among the last $s$ is not small, choose an answer outside all lists so far and the current history. This is possible since the number excluded is at most $n+ks=O(n)<H$ for large $n$. At small steps take any permissible answer. Each later list has at least $h$ elements outside each earlier one. Thus the intersections between their underlying $n$-sets have size at most $n-h$. All the lists have no common predecessor individually.

We show that neither outcome occurs with appreciable probability.

## A list with many small steps

Let $P=(v_1,\ldots,v_n)$ and let $J$ be the selected indices, with $|J|=m$. Write $t_j=|T_j|$ at these indices. The nonempty tests $T_j$ are disjoint, since each is eliminated from the active set at its step. Every $y\in T_j$ beats $v_i$ for $i<j$ and loses to $v_j$ unless $y=v_j$. These requirements specify at least $\sum_{j\in J}jt_j-m$ distinct games. Indeed if $y=v_a$, then $a\ge j$, and in every specified game between this row and another list member $v_i$ we have $i<a$. The endpoint of greater index therefore identifies the row, and the row belongs to just one test. Each test can cost one missing diagonal at most.

Outside the list and the selected tests there are at least $M-n-mn$ players. For each selected $j$ at most $H$ such players beat all of $T_j$. For fixed list and tests, these counts are independent over $j$, because the tests are disjoint, and the games involved are separate from the specified games above. Each count is binomial with success probability $2^{-t_j}\ge p$. With $\theta=(\ln n)/8$ its lower-tail probability is at most
$$
 \exp\left(\theta H-(1-e^{-\theta})(M-n-mn)p\right)
$$
by Markov's inequality for the negative exponential. Thus the probability of this first outcome is at most
$$
 2^s n^m M^n 2^m
 \max_{1\le t_j\le n}
 \prod_{j\in J}\left[M^{t_j}2^{-jt_j}
 \exp\left(\theta H-(1-e^{-\theta})(M-n-mn)p\right)\right],
$$
where one takes the largest bound over $J$ as well. This count includes choices made after seeing the tournament by a union bound over fixed lists and tests. The expression for each size vector and $J$ is decreasing for $M\ge M_0$ when $n$ is large. Its logarithmic derivative is at most $(n+mn)/M-m(1-e^{-\theta})p<0$.

At $M_0$ the log probability is at most
$$
 Ln^2+Ln\sum_{a=0}^{s-1}a-m c n^{3/2}+o(n^2)
 =\left(L-\frac{(1-\varepsilon^2)c^2}{2L}+o(1)\right)n^2.
$$
Here $t_j(\ln M_0-jL)\le n((n-j)L+O(\ln n))$, and $m\theta H=o(n^2)$. This proves the first exclusion.

## Many separated completions of one prefix

There are at most $M^{n+ks}$ possible collections of ordered lists with a common prefix of length $n-s$. For any fixed such collection with the required separation, each player outside the union beats at least one of the lists with probability at least
$$
 p\left(k-\binom k2 2^{-h}\right)
$$
by the first two inclusion-exclusion terms. These events are independent for the outside players. The second outcome therefore has probability at most
$$
 M^{n+ks}\exp\left(-(M-n-ks)p\left(k-\binom k2 2^{-h}\right)\right).
$$
This too is decreasing for $M\ge M_0$, since $(n+ks)/M_0=o(kp)$. Its logarithm at $M_0$ is at most
$$
 (L+K(1-\varepsilon)c-Kc+o(1))n^2=(L-K\varepsilon c+o(1))n^2,
$$
again negative with a fixed margin. This completes the proof.

## Finite comparisons

The [program](branches.py) compares four rules for $1\le n\le M$ by recursion. In order they require a private certificate as in [the path note](shells.md) for all $n$ rounds, a single permissible response in every round until success, a branching strategy as here, or an unrestricted choice of targets. For the latter three an early win counts. The [counts](branches.txt) exhaust labelled tournaments of orders four and five for the displayed parameters. The other rows use samples with seed $902000+M$ and play no role in the proof.

Encode $D(\{x\})$ as the integer with bit $y$ set precisely when $y\to x$, numbering from zero. For $n=2$ the tournament $(4,1,2,7)$ admits a branching strategy but no single-response strategy. The tournament $(28,197,200,162,78,87,9,113)$ has dominating pairs $\{0,3\}$ and $\{3,6\}$ but admits no branching strategy. A seven-player example is $(38,84,104,19,69,26,41)$. All three are checked by a second implementation using sets and explicit loops.

For a direct proof in the seven-player example, every player has indegree three and the only dominating pairs are $\{1,6\},\{2,3\},\{4,5\}$ by intersecting the displayed masks. Thus after any first answer $x$ at most one answer can finish the game. For any two of the three active rows $y,w$ both $x$ and the loser of the game between $y,w$ lie outside $D(\{y\})\cup D(\{w\})$. Hence those two sets of size three intersect. A test of $y,w$ admits their common predecessor and also the winner between them. Shorter tests admit at least as many answers. No last test can force a win.

## Scope

A strategy using these tests can require near-certain elimination of $T$ in the game with real columns from [the path note](shells.md). Indeed the same mixture with a uniform target works for any nonempty $E(T)$ and $|T|\le n$, and a union bound gives conditional probability at least $1-\varepsilon$ for a response in $E(T)$. Over the entire strategy this guarantees success with probability at least $(1-\varepsilon)^n$. The upper bound here does not exclude other probability profiles that impose constraints on many rows at once. Nor does an assertion about a fair random tournament establish a universal lower bound for $f(n)$.

OpenAI Codex (GPT-6) developed this proof under the submitter's direction.
