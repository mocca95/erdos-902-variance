# A uniform bound on the probability of single-deletion criticality

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Call a tournament critical here if it has $S_n$ (every $n$ players have a common predecessor) and deleting **any** one vertex destroys $S_n$. At order $M>n$ this is equivalent to having $S_n$ and a private $n$-set at each vertex, meaning an $n$-set that only that vertex beats. Every tournament attaining the least order $f(n)$ is critical. We show that this joint requirement is very unlikely in the fair random model, uniformly over the order.

**Theorem.** Fix $0<\gamma<\log_2(4/3)=0.415037\ldots$. For all sufficiently large $n$ and all $M\ge n$, the probability that a fair random tournament of order $M$ is critical is at most
$$
 \exp(-2^{\gamma n}).
$$

Choose $d$ strictly between $\gamma$ and $\log_2(4/3)$. Put
$$
 L=\ln2,\quad p=2^{-n},\quad\lambda=Mp,\quad s=\lfloor2^{dn}\rfloor,\quad
 b=\binom Mn(1-p)^{M-n}.
$$
Here $b$ is the expected number of $n$-sets with no predecessor. It differs from the mean number of private sets at a player by a factor $M(1-p)/((M-n)p)$ at $M>n$.

## Very small or large orders

For $M<2^n$ the property $S_n$ is impossible. Append a target of maximum outdegree among the current common predecessors to at most halve their number, and pad if necessary. If $M\ge2^{(1+d)n}$, the probability of even one private set is at most
$$
 \binom Mn (M-n)p(1-p)^{M-n-1}\le\exp(-\lambda/2)
$$
for large $n$, by a union bound and $n\ln M+\ln M=o(\lambda)$ uniformly in this range. Both cases give the claim.

Henceforth $2^n\le M<2^{(1+d)n}$. In particular $\lambda p=o(1)$ and $\ln M=O(n)$.

## When many sets are expected to have no predecessor

Suppose $b\ge s/n^5$. Then $\lambda\le(5/4)L n^2$ for large $n$. Indeed $b$ decreases with $M$ from $M=\lceil(5/4)L n^2 2^n\rceil$ onwards by the consecutive ratio $(M+1)(1-p)/(M+1-n)$. At this endpoint $\ln b\le -(L/4+o(1))n^2$.

Use independent coins to keep each $n$-set for testing with probability $s/(n^5 b)$. Let the bad events be that a set was kept and has no predecessor. Their expected count is $u=s/n^5$. The probability of $S_n$ is at most the probability of no bad event. By the complementary-pair replacement in [the Poisson note](deletion.md), this last probability only increases if all directed arcs are independent. Indeed the replacement can be done with the coins fixed.

For this independent model, two disjoint tests use independent bits. The sum of joint probabilities for distinct overlapping tests is
$$
 O(u^2)\sum_{j=1}^{n-1}(3n^2/M)^j
 \exp\left(\frac{(2^j-1)\lambda p}{(1-p)^2}\right)
 =O(u^2 n^2 p)=o(u).
$$
The inequality follows from (4) of [the Poisson note](deletion.md) with $N=M$ and the elementary overlap count there. The estimate for the sum still holds with the present upper bound on $\lambda$. For $j\le3n/4$ use the geometric sum and $M\ge2^n$. For larger $j<n$, the two factors together are at most $\exp((-3L/4+5L/8+o(1))n^2)$. The same sequential Harris argument as in that note, using the coin for discarding a test as an additional increasing coordinate for the avoidance event, gives probability at most $\exp(-u+o(u))$. This is more than sufficient since $d>\gamma$.

## Finding private sets with small total overlap weight

For an $n$-set $T$ let $w_v(T)$ count the members of $T$ beaten by $v$. With probability at least $1-\exp(-\Omega(M(3/4)^n))$, for **every** $T$ we have
$$
 \sum_v 2^{w_v(T)-n}\le 3M(3/4)^n.
$$
Indeed, the summands outside $T$ are independent in $[0,1]$ with mean $(3/4)^n$ by the binomial theorem. A multiplicative Chernoff bound gives the claim, allowing $n$ for the inside terms and a union bound over $M^n$ choices, since $M(3/4)^n\ge(3/2)^n$.

If every player has a private set, choose one $T_v$ for each player. They are distinct. For each fixed owner $u$, we have $|T_u\cap T_v|\le w_v(T_u)$ for every $v$. Average over $s$ distinct owners chosen uniformly without replacement. On the preceding high-probability event, some resulting collection $\mathcal T$ satisfies
$$
 \sum_{\{T,S\}\in\binom{\mathcal T}2}2^{|T\cap S|-n}
 \le \binom s2 \frac{3M}{M-1}(3/4)^n\le2s^2(3/4)^n.
$$

## When few sets are expected to have no predecessor

Suppose now that $b<s/n^5$. Fix any collection of $s$ different $n$-sets satisfying just the preceding numerical overlap bound, without conditioning on it being private. Each player outside their union beats at least one of the sets with probability $q$ satisfying
$$
 sp(1-2s(3/4)^n)\le q\le sp
$$
by the first two inclusion-exclusion terms, since a joint win on $T,S$ costs probability $p\cdot2^{|T\cap S|-n}$. These events are independent over such players. If all $s$ sets are private, at most $s$ external players may beat any of them. With $Y$ the number of such players and $N\ge M-sn$ the number outside the union, Markov's inequality applied to $(1+\lambda)^{-Y}$ gives
$$
 \Pr(Y\le s)\le (1+\lambda)^s
 \exp\left(-Nq\frac{\lambda}{1+\lambda}\right)
 \le \left[(1+\lambda)\exp(-\lambda+1+\lambda\epsilon_n)\right]^s,
 \quad \epsilon_n=sn/M+2s(3/4)^n.
$$
There are at most $(e\binom Mn/s)^s$ possible collections.

If $\lambda\le n^3$ then $\lambda\epsilon_n=o(1)$ and $\binom Mn e^{-\lambda}=b\exp(o(1))$. The union bound is at most
$$
 \left[e^{2+o(1)}(1+\lambda)b/s\right]^s\le \exp(-s)
$$
for large $n$. If $\lambda>n^3$, the term $-\lambda(1-\epsilon_n)$ in the logarithm dominates $\ln\binom Mn+\ln(1+\lambda)+2=O(n^2)$ and again the bound is at most $\exp(-s)$. Including the exceptional probability from the preceding section still gives at most $\exp(-2^{\gamma n})$, as $\log_2(3/2)>d>\gamma$. This proves the theorem.

**Scope.** This is a probability bound. An extremal tournament may lie in an event of much smaller probability. In particular it does not determine the growth of $f(n)$.

OpenAI Codex (GPT-6) developed this proof under the submitter's direction.
