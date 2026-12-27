# A private set for every player at the classical upper bound

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Write $D(S)$ for the vertices beating all of $S$. An $n$-set is private at $x$ if $D(S)=\{x\}$. A tournament of order at least $n$ has property $S_n$ if every $n$-set has a common predecessor. It is critical if it has this property and loses it after any single vertex deletion. A tournament of minimum order with $S_n$ is critical, but the converse is not part of this definition.

**Theorem.** For all sufficiently large $n$, at order
$$
 M=\lceil(L+n^{-1/4})n^2 2^n\rceil,\qquad L=\ln2,
$$
there is an ordinary tournament with the following simultaneous properties.

1. It has $S_n$, and **each player has exactly one private $n$-set**. The private sets of distinct players intersect in at most four players. In particular the tournament is critical.
2. There is a unique $(n-1)$-set $P$ minimizing $|D(P)|$. It has $n+2$ common predecessors. None of its completions to an $n$-set is private. Every pair of members of $D(P)$ occurs as the exact predecessor set of a completion.
3. Every $n$-set other than the private sets and the completions of $P$ has more than $n+2$ common predecessors.

This strengthens the last result of [the multiplicity note](last.md). It contrasts with the [small probability of criticality](critical.md) for a fair tournament. We first specify sparse forced games, then use a local lemma estimate in the distribution conditioned on avoiding unwanted winners of all private sets. The final tournament has the original order, without pruning.

## Choosing the sets

Partition the vertices into $P,R,Q$ of sizes $n-1,n+2,M-2n-1$. Write $H=P\cup R$. For $x\in H$ reserve disjoint $n$-sets $C_x\subset Q$ with union $W$. Every such set is to be private at its owner.

Partition $Q$ into three pools of sizes differing by at most one. For each $x\in Q$ independently choose $C_x$ uniformly among the $n$-subsets of the next pool in cyclic order, excluding $W$ from the choices. Fix these sets so that
$$
 |C_x\cap C_y|\le4\quad(x\ne y),\qquad
 |\{x:v\in C_x\}|\le n^2\quad(v\in V).
$$
Indeed, the available part of each pool has size at least $M/4$ for large $n$. The probability that any pair of random sets shares five or more labels is bounded by $M^2\binom n5(4n/M)^5=o(1)$, by conditioning on the first. Each label outside $W$ occurs in independent trials of total mean at most $4n$. The union bound $M(4e/n)^{n^2}=o(1)$ proves the other claim. Labels in $W$ occur exactly once.

## Games before conditioning

Orient $R\to P$, use any tournament in $P$ and one of minimum indegree at least two in $R$. Give each $v\in Q$ losses to a single member of $P$ and a pair of members of $R$, with wins against the rest of $H$.

* On $C_x$ for $x\in P$, take the single loss to $x$ and use pairs in $R$ with empty intersection.
* On $C_x$ for $x\in R$, take the pairs to have intersection exactly $\{x\}$, and use at least two choices of the single loss in $P$.
* For $v\in Q\setminus W$ choose the two parts of the loss set uniformly and independently, independently for each such $v$.

Thus among $H$ exactly $x$ beats $C_x$ for $x\in H$. With probability tending to one no member of $H$ beats a full $C_x$ for any $x\in Q$, by the union bound
$$
 |H|M\max\{1/(n-1),2/(n+2)\}^n=o(1). \tag{1}
$$
This uses the exclusion of $W$.

In $Q$ force $x\to C_x$ for every $x\in Q$. There is no conflict by the cycle of pools. Use independent fair games for the remaining pairs of $Q$, independently of the choices involving $H$. Let $E_{v,x}$ be the event that $v\in Q$ beats $C_x$, for each owner $x\in V$ with $x\ne v$. Omit impossible events. Each has probability at most $p=2^{4-n}$, since $v$ has at most four forced wins over $C_x$. Each free game is involved in at most $2n^2$ events by the occurrence bound. We condition on avoidance of this entire family $\mathcal E$. This uses no game involving $H$, so (1) is unaffected.

## A conditional estimate

Here is the elementary local lemma calculation we use. Consider a finite family of events on independent variables with probabilities at most $p=2^{4-n}$. Each event uses at most $2n$ variables, and each variable occurs in at most $2n^2+2$ events. Say events are neighbors if they share a variable. Each has at most $D=2n(2n^2+2)$ neighbors, and $p(1-2p)^{-D}\le2p$ for large $n$.

Every subfamily can be avoided with positive probability, and an event has conditional probability at most $2p$ given avoidance of any subfamily of the others. To check this by induction on the conditioning size, the avoidance probability is positive by the preceding smaller bounds. Separate the subfamily into nonneighbors and neighbors of the event. Conditional on avoiding nonneighbors its probability is unchanged. The cost of conditioning further on avoiding neighbors is at most $(1-2p)^{-D}$ by applying the smaller bounds in sequence. If there are no neighbors, only independence is needed. This also proves positivity of the conditioning used above.

For an event $F$ of the family let $\mathcal B$ be any subfamily of the other events, and $\mathcal J$ the neighbors of $F$ in $\mathcal B$. We need the lower bound
$$
 \Pr(F\mid\text{avoid }\mathcal B)\ge
 \Pr(F)\left(1-(1-2p)^{-2D}
      \sum_{E\in\mathcal J}\Pr(E\mid F)\right). \tag{2}
$$
Assume $\Pr(F)>0$. First condition on avoidance of $\mathcal B\setminus\mathcal J$, leaving the probability of $F$ unchanged. Subtract the sum of conditional intersection probabilities for $F\cap E$, $E\in\mathcal J$, and use that the remaining denominator is at most one. Each intersection depends only on the variables of $F,E$. Among the events already avoided at most $2D$ use such variables. Conditioning on the others leaves the intersection probability unchanged, and the extra avoidance costs at most $(1-2p)^{-2D}$ by the proved upper bound. This proves (2).

## Covering all the remaining tests

Fix an $n$-set $T$ different from all $C_x$ and not containing $P$. If some $|T\cap C_z|>n/2$, pick one such $z$ and call the case heavy. Otherwise call it light. For candidates take all $v\in Q\setminus(W\cup T)$ with no forced game against $T\cap Q$. In the heavy case also exclude all $v$ with $C_v\cap C_z\ne\varnothing$. There are at least $M-O(n^3)$ candidates. Indeed each player in $Q$ has at most $n+n^2$ forced games there and each label occurs in at most $n^2$ sets.

Write $t=|T\cap R|$, $s=|T\cap P|\le n-2$. In the experiment before conditioning, each candidate succeeds with probability
$$
 r=2^{-(n-t-s)} (1-s/(n-1))
      \binom{n+2-t}2/\binom{n+2}2\ge 2^{-n}. \tag{3}
$$
This uses the two elementary estimates from [the multiplicity proof](last.md) for $k=2$. In detail, $2^s(1-s/(n-1))\ge1$ and the logarithm of the last fraction is concave in $t$, with endpoints zero and $-\ln\binom{n+2}2\ge -nL$.

Independently for every candidate, mark a success with probability
$$
 (1-1/n)2^{-n}/r.
$$
Write $F_v$ for a marked success. Its unconditional probability is $(1-1/n)2^{-n}$. The family consisting of $\mathcal E$ and the $F_v$ satisfies the local lemma assumptions. For each candidate count the choices of its losses in $H$ as a single variable, and its coin as another variable. Different $F_v$ have disjoint variables since the candidates are outside $T$. A free game in $Q$ is used by at most one $F_v$.

A neighbor of $F_v$ in $\mathcal E$ involving a different would-be winner needs that winner to beat $v$ along a game used in $F_v$. Its probability given $F_v$ is zero. For a neighbor with the same winner $v$ the probability given $F_v$ is at most
$$
 2^{4+|T\cap C_x|-n}.
$$
Indeed $F_v$ prescribes wins only against $T$, and there are at most four additional forced wins against $C_x$. In the light case all these bounds are at most $2^{4-n/2}$. In the heavy case all $x\ne z$ have $|T\cap C_x|\le n-|T\cap C_z|+4\le n/2+4$. For $z$ itself our extra exclusions ensure no forced wins over $C_z$, so the bound improves to $2^{|T\cap C_z|-n}\le 1/2$.

Order the candidates arbitrarily. Apply (2) to $F_v$ with $\mathcal B$ consisting of $\mathcal E$ and all earlier marked successes. It gives the following lower bounds conditional on avoiding them all, uniformly in the chosen set and candidate.
$$
 (1-1/n)2^{-n}\begin{cases}
 1-o(1/n)&\text{in the light case},\\
 1/2-o(1/n)&\text{in the heavy case}.
 \end{cases} \tag{4}
$$
Indeed there are at most $D$ neighbors and $(1-2p)^{-2D}=1+O(Dp)$. The preceding $F$ events are not neighbors.

Multiplying the failure bounds along the list shows that, conditional on avoiding $\mathcal E$, the probability of no marked success is at most
$$
 \begin{cases}
 \exp(-Ln^2-n^{7/4}/2)&\text{in the light case},\\
 \exp(-Ln^2/2-n^{7/4}/4)&\text{in the heavy case}.
 \end{cases}
$$
If at most $n+2$ candidates beat $T$, the conditional probability of no marks given the games is at least $n^{-(n+2)}$. Thus the bounds with a factor $n^{n+2}$ apply to having at most $n+2$ successes. The number of light sets is at most $M^n$, that of heavy sets at most $M2^n M^{\lfloor n/2\rfloor}$. Both union bounds tend to zero. The marks are auxiliary for each fixed test, so no independence between different tests is assumed.

## Conclusion

Choose a realization satisfying (1) in the sense that no unwanted member of $H$ wins, and the simultaneous coverage just proved, under avoidance of $\mathcal E$. Each $C_x$ is private at $x$. We have $D(P)=R$ and all completions of $P$ have at least two predecessors in $R$. Every other $n$-set has more than $n+2$ predecessors. For a pair $A\subset R$ use a player beating $R\setminus A$ to realize $A$ exactly as in [the earlier construction](last.md).

Every $(n-1)$-set other than $P$ has an extension that neither contains $P$ nor equals any $C_x$. At most one completion can contain $P$, and at most one can be a private set from the list since the intersections of the $C_x$ have size at most four. The extension has more than $n+2$ predecessors, proving uniqueness of the minimizing prefix. This finishes the proof.

## What minimum order would force instead

There is a further restriction on a tournament attaining $f(n)$. Let $U_y$ be the union of all private $n$-sets at $y$. Suppose $x$ has exactly one private set $C_x$. Then for every $y\in C_x$,
$$
 D((C_x\setminus\{y\})\cup\{x\})\subseteq U_y. \tag{5}
$$
In fact let $v$ be in the set on the left. It beats $x$ and all members of $C_x$ except $y$, and it cannot beat $y$ because $C_x$ is private at $x$. Also $v\ne y$ since $x$ beats $y$. Delete $x$ and reverse $y\to v$. Now $v$ covers $C_x$, the only surviving test that lost its sole predecessor on deletion. Any test harmed by the reversal must contain $v$. Such a test could not have had $x$ as a predecessor since $v$ beats $x$. Consequently, to lose all its predecessors it must have been private at $y$ in the original tournament. If $v\notin U_y$, the smaller tournament still has $S_n$, a contradiction.

In a critical tournament each player has at least $n$ outgoing arcs whose individual reversal destroys $S_n$. These are exactly the arcs to members of $U_y$ for the given player $y$. Indeed a private set containing the head loses its only predecessor, and an affected test must have been such a private set. In the construction above every player has exactly $n$ of these arcs. Nevertheless (5) fails at every $x$ for every $y\in C_x$. The test on the left contains at most one member of $P$, and cannot equal any specified $C_z$ since it shares $n-1$ elements with $C_x$ and differs from it. Its predecessor count exceeds $n+2$, whereas $|U_y|=n$. Thus the constructed tournaments allow a reduction of order with one deletion and one reversal even though no deletion alone works.

## Other fixed or linearly growing residual sizes

For every integer $k\ge 2$ with $\binom{n+k}{k}\le2^n$ the same three conclusions hold with $n+2$ replaced by $n+k$. In the second conclusion every completion of $P$ has at least $k$ predecessors and every $k$-subset of $D(P)$ is realized in place of every pair. The condition implies $k<n/2$ for large $n$ by Stirling at $\lfloor n/2\rfloor$. Use $|R|=n+k$ and minimum indegree at least $k$ in $R$. Give each member of $Q$ exactly $k$ losses in $R$. The prescribed intersections of these loss sets over a reserved set $C_x$ can still be empty or a single specified vertex, using two disjoint $k$-sets or two meeting only at that vertex. There is room since $2k\le n+k$. In (1) the new factor $k/(n+k)<1/3$ still beats $M$ after raising to the power $n$. In (3) replace the last fraction by $\binom{n+k-t}k/\binom{n+k}k$. Its logarithm is concave in $t$ with endpoint at $n$ at least $-nL$, by the assumed binomial bound. The cost of the marks is now $n^{n+k}=\exp(O(n\ln n))$, still absorbed in both union bounds. All other arguments are unchanged, using $R\setminus A$ for each $k$-subset $A$.

The construction controls the effect of deleting each single player. The reduction in (5) saves one vertex here, leaving the order of growth of $f(n)$ open.

OpenAI Codex (GPT-6) developed and drafted this proof under the submitter's direction.
