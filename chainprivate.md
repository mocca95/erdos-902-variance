# The chain can coexist with many private sets at every vertex

Tony Montero Canete · 27 December 2026 · Research note for Erdős problem 902

An $n$-set $C$ is private at $x$ if its only common predecessor is $x$. The existence of a private set at every vertex implies that deleting any single vertex destroys $S_n$.

**Theorem.** In [the nested construction](chain.md) take any positive integer $k\le 2^{n/2}/n^{20}$ and replace $b$ by
$$
 b=n-\lceil4\log_2 n\rceil-\lceil\log_2 k\rceil.
$$
All conclusions of the theorem in that note, including the product estimates, hold with the additional property that each vertex has at least $k$ private $n$-sets. One can select $k$ of them per vertex so that any two selected sets, even at the same vertex, meet in at most four points. In particular $k=1$ preserves the entire interval of the original construction. At the other extreme one can take $k=\lfloor 2^{n/2}/n^{20}\rfloor$, still retaining $b\ge n/2+16\log_2 n-2$. All these intervals contain every $2\le r\le n/R$ for $R\to\infty$.

The proof uses the conditioning argument from [the private set construction](protected.md). We give the changes for a growing number of sets and for the nested minima. All notation and equation numbers from the chain refer to [the nested construction](chain.md).

## Forced wins and losses

Put $H=P_1\cup F_1$, $B=F_b\setminus F_1$ and $Z=B\cup Q$. The choice of $b$ gives
$$
  |H|=2n,\qquad |F_b|=O(M/(kn^4)).
$$
For each vertex $x\in H\cup B$ reserve $k$ disjoint $n$-sets $C_{x,i}$ in $Q$, all disjoint across these vertices. Their union $W$ has size $O(M/n^3)$. Partition $Q$ into three almost equal pools. For each vertex $x\in Q$ choose $k$ independent uniform $n$-sets in the next pool in cyclic order, excluding $W$. Write $U_v=\bigcup_{j=1}^k C_{v,j}$. Fix choices such that

* any two designated sets have intersection at most four,
* each label occurs in at most $kn^2$ designated sets,
* $|C_{x,i}\cap U_v|\le4$ whenever $v\ne x$.

Indeed the available part of each pool has size at least $M/4$ for large $n$. The union bound for a five-point intersection of two sets is $(kM)^2\binom n5(4n/M)^5=o(1)$. For labels outside $W$ the mean number of occurrences is at most $4kn$, so the union bound for excessive occurrences is at most $M(4e/n)^{kn^2}=o(1)$. For the last property, intersections involving reserved sets are empty. Otherwise condition on all the choices of $v$ and use a union bound of $kM^2\binom n5(4kn/M)^5=o(1)$, since this is $O(n^{10}k^6/M^3)=O(n^{-116})$ even at the upper endpoint. The pair bound above is smaller, being $O(n^{10}k^2/M^3)$.

Preserve all prescribed games of the chain on $P_1\cup F_1$ and against $B$, including the independent choices of one loss in $F_1$ for each vertex of $B$. Each vertex of $Q\setminus W$ uses the original independent choices of losses in $P_b$ and $F_1$. For each reserved set $C_{x,i}\subset W$ impose the following choices on its members.

* In $P_b$, all lose only to $x$ if $x\in P_b$. Otherwise each loses to exactly one member and at least two different choices are used on the set.
* In $F_1$, all lose only to $x$ if $x\in F_1$. Otherwise use single losses with at least two different choices on the set.
* All beat $P_1\setminus P_b$, except that they lose to $x$ if $x$ is in that difference.

Thus the only possible common predecessor of $C_{x,i}$ in $H$ is its owner, and it is one if the owner lies in $H$. No member of $Q$ beats all of $P_b$, so the nested identities $D(P_s)=F_s$ are preserved. Every completion of $P_1$ still has a winner in $F_1$, and has exactly one when the last target is outside $F_1$.

For each $x\in Z$ force $x$ to beat $U_x$. There is no conflict by the cycle of pools and the use of $Q$ as targets for members of $B$. Leave all remaining games inside $Z$ independent and fair, independently of the choices involving $H$.

For vertices of $H$, the probability of beating some entire designated set of a vertex in $Q$ is at most
$$
 2nkM\max\{1/|P_b|,1/(n+1)\}^n=o(1).
$$
The remaining unwanted wins are the events $E_{v,x,i}$ that $v\in Z$, $v\ne x$, beats $C_{x,i}$. Omit impossible events. Each uses only fair games in $Z$, and has probability at most $p=2^{4-n}$ by the bound on $|C_{x,i}\cap U_v|$. Each free game occurs in at most $2kn^2$ such events. We condition on avoiding the whole family $\mathcal E$ of these events. This leaves unchanged the probability estimate for vertices of $H$.

## Conditioning estimates

We recall the elementary argument, including a version for rare marked successes. Suppose events on independent variables have probability at most $p_*$, use at most $2n$ variables each, and each variable belongs to at most $2kn^2+2$ events. Let $D=2n(2kn^2+2)$ and assume $Dp_*=o(1)$. Events are neighbors when they use a common variable. Every subfamily can be avoided with positive probability, and an event has probability at most $2p_*$ given avoidance of any subfamily of the others. Induct on the size of the avoided family. Avoiding nonneighbors does not affect the event, and avoiding the remaining at most $D$ neighbors costs a factor at most $(1-2p_*)^{-D}\le2$ by the induction hypothesis. Positivity follows by multiplying the conditional avoidance probabilities.

Two consequences will be useful.

1. With $p_*=p$ for $\mathcal E$ alone, an event $A$ depending on at most $m$ free games in $Z$ and on variables independent of the free games of $Z$ satisfies
$$
 \Pr(A\mid\text{avoid }\mathcal E)
 \le \Pr(A)\exp(O(mkn^2 2^{-n})).                               \tag{7}
$$
Indeed at most $2mkn^2$ events of $\mathcal E$ meet those games. Avoidance of the rest leaves $A$ unchanged, and the remaining conditioning costs at most $(1-2p)^{-2mkn^2}$.
2. In an enlarged family as above let $F$ be an event and $\mathcal A$ a subfamily of other events, of which $\mathcal J$ are its neighbors. For $\Pr(F)>0$,
$$
 \Pr(F\mid\text{avoid }\mathcal A)\ge
 \Pr(F)\left(1-(1-2p_*)^{-2D}
       \sum_{E\in\mathcal J}\Pr(E\mid F)\right).                  \tag{8}
$$
Condition first on avoiding $\mathcal A\setminus\mathcal J$. Subtract the sum of the conditional probabilities of the intersections $F\cap E$, $E\in\mathcal J$, and use that the remaining denominator is at most one. Each intersection is affected by at most $2D$ events from the first conditioning, giving the factor shown by the preceding upper bound argument.

## Preserving the minima on tests containing $P_b$

For a test containing $P_b$ use the same $s,r,d,j$ and the same candidates in $B$ as in the chain proof. No member of $B$ has a forced loss in $Z$, since all designated sets are in $Q$. Forced wins can only improve the unconditioned success probability for each candidate. Successes remain independent before conditioning. Thus the original binomial tail bounds hold before conditioning, including the case $r=0$.

The test uses at most $nN_s$ free games. By (7) the extra cost in the exponent is
$$
 O(k n^5 2^{s-n})=O(n),
$$
using $s\le b$ and $h_s=O(n)$. This cost is $O(n^{-15})$ if $s\le n/2$. When $s>n/2$ and $r=0$ the slack after the union bound is $\Omega(n\sqrt s)$, and for $r=1$ it is $\Omega(ns)$. For $r\ge2$, if $d\ge 2r$ then $d\ge 2s/3$ and the slack in (4) after the union bound is $\Omega(nd)$. If $d<2r$, then $r>s/3>n/6$ and the estimate in that case gives an exponent at least a constant times $nd2^r/r^2$. Thus the original conclusion holds simultaneously under the conditioning.

The edge counts (2) and (5) are equally stable. A player of $Q$ has at most one forced game against $B$ since those designated sets are disjoint, and the losses against $F_1$ are unchanged in number. Members of $B$ have no forced game against $B$. The same Hoeffding argument works before conditioning, since at most one extra game is prescribed. With $m\le m_r$ in (7) the added exponent is $O(m_r k n^2 2^{-n})=O(m_r 2^{-n/2}n^{-18})=o(m_r 2^{-r/2})$, preserving those estimates. The deterministic count for the exceptional prefix player is unchanged.

## Tests missing a position of $P_b$

Fix such a test $T$ of size $n-r$, excluding the designated sets themselves, and take as candidates the vertices of $Q\setminus(W\cup T)$ with no forced game inside $Z$ against $T$. If some designated set $C$ has $|T\cap C|>n/2$, call the test heavy, choose one such $C$ and also exclude candidates whose own designated sets meet $C$. All other tests are light. There are at least
$$
 M-O(M/n^3+kn^3)=(1-O(n^{-3}))M
$$
candidates, by the occurrence bound and the bound of $kn$ on the number of forced wins per vertex of $Z$ inside $Z$. Before conditioning, successes are independent and each has probability $q\ge 2^{r-n}$ as in the chain proof.

For (3) and for $r>J=\lceil\log_2 k+8\log_2 n\rceil$ we may use (7) directly with $m\le nM$. This adds $O(kn^5)=O(2^{n/2}n^{-15})$ to the exponent. The mean is at least $(1-O(n^{-3}))M2^{r-n}$. For (3) the unconditioned exponent is $\Omega(n^{-4}M2^{-n/2})=\Omega(2^{n/2}n^{-2})$, which absorbs the extra cost and the union bound. This also covers all $b<r<n$ because $b>n/2$. For $J<r\le b$, the mean exceeds $m_r$ by at least $2^{r-1}Ln(n-r)$ as before. The exponent $\Omega(2^r(n-r)^2)$ again absorbs both costs since $2^r\ge kn^8$. At these lengths the test cannot itself be a designated set.

For $0\le r\le J\le n/2-12\log_2 n+1$, mark each successful candidate independently with probability $a_r 2^{r-n}/q$, where $a_0=1-1/n$ and $a_r=1/2$ for $r\ge1$. Let $F_v$ be the event of a marked success at the candidate $v$. Add these events to $\mathcal E$ for this one test, taking $p_*=2^{J+4-n}$. Now $Dp_*=O(k^2n^{11}2^{-n})=O(n^{-29})$. The $F_v$ use disjoint variables since the candidates are outside $T$. Each uses at most $n$ free games, the pair of loss choices in $H$, and a mark. Each variable belongs to at most $2kn^2+2$ events in the enlarged family.

Apply (8) to $F_v$ with $\mathcal A$ consisting of $\mathcal E$ and any earlier marked successes. A neighbor with a different would-be winner needs a game opposite to one prescribed by $F_v$. Its conditional probability is zero. For the same winner $v$, the event of beating $C_{x,i}$ has conditional probability at most $2^{4+|T\cap C_{x,i}|-n}$. For a light test all these probabilities are at most $2^{4-n/2}$. For a heavy test, all designated sets other than the chosen $C$ meet $T$ in at most $n/2+4$ points. For $C$ itself no additional win is forced by our candidate exclusions and $T$ does not contain $C$. At least $\max(1,r)$ of its games are still required, since $|T|=n-r$. Thus this conditional probability is at most $2^{-\max(1,r)}$. As $D2^{8-n/2}=O(n^{-17})$ and $(1-2p_*)^{-2D}=1+O(n^{-29})$, the lower bound on each conditional marked success probability is
$$
 a_r2^{r-n}(\beta_r-o(n^{-2})),\qquad
 \beta_r=1\text{ for light tests},\quad
 \beta_r=1-2^{-\max(1,r)}\text{ for heavy tests}.
$$
Multiply along the candidate list to bound the probability of no marked success given avoidance of $\mathcal E$. If the number of successes before marking is at most $m_r$, the conditional probability of no mark given all games is at least $(1-a_r)^{m_r}$. Hence the probability of at most $m_r$ successes under the conditioning is at most
$$
 \exp\left(m_r\ln\frac1{1-a_r}
 -a_r(\beta_r-O(n^{-2}))2^r(Ln^2+K n^{3/2})\right).                \tag{9}
$$
For light tests the number at any length is bounded by $M^n$. For heavy tests it is at most $kM 2^n M^{\lfloor n/2\rfloor}$ by specifying the chosen designated set, its intersection and the rest. The two logarithms are at most $\beta_0 Ln^2+O(n\ln n)$, since $\ln k=O(n)$. At $r=0$ the positive term in (9) is $\ln n$, and at $r=1$ it is $(n+1)L$. In both cases $\beta_r=\beta_0$ and the margin of order $n^{3/2}$ suffices. For $r=2,3$ the positive term is $O(n)$ and $a_r2^r\ge2$, with $\beta_r\ge\beta_0$.

For $4\le r\le J$ we have $\beta_r\ge15/16$ in both cases. The size formula (1) and $r\le n/2$ give
$$
 \frac{m_r}{2^r(Ln^2+Kn^{3/2})}\le\frac12+o(1)
$$
uniformly. Therefore the exponent in (9) is at most
$$
 -\left(\frac{15}{32}-\frac{L}{2}-o(1)\right)2^r(Ln^2+Kn^{3/2}).
$$
Since $16(15/32-L/2)>1$, this even pays for the union over all $M^n$ tests. This completes the remaining union bounds.

## Conclusion

With positive conditional probability the only winner of each designated set is its owner, and all other tests have the needed multiplicities. This proves the theorem, including the global multiplicity bounds, uniqueness and nesting of the minimizing sets, and the product estimates since (2), (3) and (5) have all been retained. The examples still have order $(\ln2+o(1))n^2 2^n$. These tournaments are not of minimum order. In a fair tournament of order $M-1$ the expected number of tests without a winner is at most
$$
 M^n\exp(-(M-1-n)2^{-n})=\exp(-K n^{3/2}+O(n\ln n))=o(1).
$$
Hence $f(n)\le M-1$. Protection against single deletions, even with many private sets, need not imply minimum order.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
