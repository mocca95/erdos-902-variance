# Local tournament laws without a global extension

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Here is a test of the distinction between the local positivity in [the full degree construction](fullstars.md) and a joint distribution on actual tournaments. At order $M=O(n2^n)$ there exist **relabelling-invariant** local laws with all its consistency, support and positivity conclusions, yet with no extension to a joint law. We change the laws at the very last level only. A [subsequent argument](original.md) treats the unmodified laws. Whether any actual tournament has Schütte's property at such an order remains open.

We use the notation and constants of that construction with $n$ sufficiently large. A star is the list of all games incident to one player. We keep the laws on fewer than $n$ stars unchanged. We keep the uniform error bound $e^{-1000n}$ from density one on the valid configurations of $n$ stars, relative to independent fair games. The threshold on every set $U$ is still $|D(U)|\ge b_{n-|U|}$, where $D(U)$ is the set of players who beat all its members.

Run `make nonextension` for the [integer checks](nonextension.py) on the marker and cancellation rules. The same script [illustrates](nonextension.txt) the moment obstruction with 16 abstract signs, assigning the uniform law on up to three signs and a density $1-0.1z_1z_2z_3z_4$ relative to uniform on four. These small laws would give the fourth moment $-227/4096$ for the average of all 16 signs. This example tests only the last step, independently of the tournament construction.

## A perturbation

Fix $r=4000$, $m=2n+2$, and $\lambda=e^{-1100n}$. Write $\sigma(x,i)$ for $+1$ if $x$ beats $i$ and $-1$ otherwise. On each $n$-set $S$ sum over all partitions
$$
 S=P\sqcup Y,\qquad |Y|=r,
$$
and all $m$-sets $X\subseteq V\setminus S$. Use the following conditions.

* All players outside $P\cup X$ beat all of $P$, including the players in $Y$.
* For every $U\subseteq S$ at least $b_{n-|U|}$ players **outside $X$** beat all members of $U$. For $U=\varnothing$ omit this requirement.

Both conditions are observable without the games from $X$ to $S$. Use factor zero unless they hold. Choose an ordered pair of distinct players $i_1,i_2\in P$ and a partition of $X$ into ordered parts $X_1,X_2$ of size $n+1$ each. Require $i_a$ to beat every member of $X_a$ for $a=1,2$. On this event take as factor
$$
 \prod_{x\in X,\ i\in P:\,(x,i)\notin (X_1\times\{i_1\})\cup(X_2\times\{i_2\})}
 (-\sigma(x,i))
 \ \prod_{y\in Y}\prod_{x\in X}\sigma(x,y),                                   \tag{1}
$$
and otherwise take zero. Average this factor uniformly over the choices of the two players and two parts. Call the result $H_{P,Y,X}$, including the first two conditions.

For given $P$ at most one $X$ can contribute. It must consist exactly of the players outside $P$ who do not beat all of $P$. Moreover, two different $P,P'$ cannot both contribute, even with different $X$. A player of $P\setminus P'$ must beat each player of $P'\setminus P$ and vice versa, since both lie in $S$. Consequently
$$
 H_S=\sum_{P,Y,X} H_{P,Y,X},\qquad |H_S|\le1.
$$
Set $f'_S=f_S-\lambda H_S$. The change vanishes off the valid configurations, and the original error from one on them is at most $e^{-4000n}$. Indeed, at the last step of the [iteration](coherent.md) the error is at most $2^n e^{-16000n}+2^{n+2} e^{-5000n}\le e^{-4000n}$. The earlier levels have error at most $e^{-16000n}$. Hence the new density has the stated bound and is positive there.

For any proper $A\subset S$ and $T\subseteq V\setminus S$ with $|T|\le n-|A|$, condition the reference law on the games incident to $A$ and the games of $S\setminus A$ against $T$. Pick $i\in S\setminus A$. In each term of (1) at least $n+1$ independent factors involve games against $i$ with no condition imposed on that game in its term. Since $|T|\le n$, at least one of them is unobserved, which makes the conditional mean of that term zero. This argument is before summing over the sets $X$. It proves normalization and preserves (1) of [the overlap construction](coherent.md), including exact agreement on all common games. Averaging the choices above ensures relabelling invariance.

## The positive semidefinite test is preserved

Use the proof of [full degree positivity](fullstars.md) with $p_0\le n/4$ fixed valid stars and $d=\lfloor(n-p_0)/2\rfloor$. After multiplying by the fixed density, the unmodified quadratic form is bounded below by
$$
 (1-o(1))\sum_I\|u_I\|_2^2
$$
for the grouped representatives $I$ in that proof. Their decomposition and choice are unchanged since the supports, agreements on all common games and fair inner products have not changed. The only modified entries have $S=P_0\cup I\cup J$ of size exactly $n$, hence $I,J$ are disjoint, of size $d$ and outside the fixed $P_0$.

For such an entry fix all games internal to $S$ too. In any nonzero term there is a player of $P$ in each of $I,J$, as $d>r$. Each such player must lose to all but at most $m$ players outside $S$. For a given player this has fair probability at most
$$
 2^{-(M-n)}\sum_{j=0}^m\binom{M-n}j\le e^{-M/2}.
$$
Thus the support of $H_S$ requires an event on each of the two independent blocks of remaining games, each of probability at most $d e^{-M/2}$ by a union bound. Using $|H_S|\le1$ and Cauchy–Schwarz in each block, then averaging the internal data, gives
$$
 |\mathbb E H_S u_I u_J|\le d e^{-M/2}\|u_I\|_2\|u_J\|_2 .
$$
There are at most $M^d$ representatives. Thus the change costs $o(1)\sum_I\|u_I\|_2^2$. Positivity follows with the same range of $p_0,d$.

## A global obstruction using more fixed stars

Fix disjoint $P,X$ of sizes $n-r,m$. Prescribe the games of $P$ so that every player of $P$ beats all of $X$ and loses to all players outside $P\cup X$, with arbitrary games inside $P$. This is a valid observation since every nonempty subset of $P$ has at least $M-O(n)$ predecessors, and has strictly positive probability. Write $L=V\setminus(P\cup X)$, $N=|L|$, and for $y\in L$ put
$$
 Z_y=\prod_{x\in X}\sigma(x,y).
$$
Use conditional expectations given the fixed observation, evaluating products on subsets $Y\subseteq L$ of size at most $r$ under the corresponding local laws.

In the fair conditional law, for every such $Y$, with probability at least $1-\exp(-\exp(\Omega(n)))$, all nonempty $U\subseteq P\cup Y$ have the required number of predecessors outside $X$. Indeed for $l=|U\cap Y|>0$ the players in $L\setminus Y$ give independent fair chances $2^{-l}$, and it suffices to attain the largest required threshold $b_{n-l}$. The comparison mean $(N-|Y|)2^{-l}$ exceeds $b_{n-l}$ by at least $0.7 Cn2^{3(n-l)/4}$ using the first increment of $a_t$ after $n-l$. The lower tail and a union bound suffice since $l\le r$ is bounded. The case $l=0$ is deterministic. Specifically, let $G$ be the event $|D(U)\setminus X|\ge b_{n-|U|}$ for every nonempty $U\subseteq P\cup Y$. Counting only $L\setminus Y$ gives the sufficient condition just used to bound its probability.

For $1\le |Y|\le r$ the expectation of $\prod_{y\in Y} Z_y$ under the **original** conditional laws is $O(e^{-4000n})$. In fact its fair expectation is zero, the density ratio is $f_{P\cup Y}/f_P$, and $G$ implies validity. For $|Y|<r$ this conclusion is unchanged. For $|Y|=r$, all the marker requirements hold, every first-product factor in (1) is one, and no competing partition can contribute. Thus
$$
 H_{P\cup Y}=1_G\prod_{y\in Y} Z_y ,
 \qquad
 \mathbb E'\prod_{y\in Y} Z_y
 =O(e^{-4000n})-\lambda\,\Pr_{\rm fair}(G)/f_P\le-\lambda/2 .
$$

Were there a joint distribution on all games, it would therefore satisfy
$$
 0\le\mathbb E'\left(N^{-1}\sum_{y\in L}Z_y\right)^r
 \le -(1-o(1))\lambda/2+O(e^{-4000n})+r!N^{-r/2}<0
$$
for large $n$. Indeed almost all ordered $r$-tuples have distinct entries. For repeated entries cancel even powers. The fraction leaving the empty product is at most $r!N^{-r/2}$ by pairing, and $r\ln 2/2>1100$. Here the left inequality uses that $r$ is even. This proves non-extension.

This last test conditions on $n-r$ stars, well beyond $n/4$. The obstruction concerns precisely this modified family of local laws. It does not preclude other laws arising from tournaments at the same order.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
