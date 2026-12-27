# How many prefixes can share the same small predecessor set?

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let $D(S)$ denote the set of vertices beating every member of $S$. A tournament of order at least $n$ has property $S_n$ if every $n$-set has a common predecessor. We ask how large a set $P$ of players can be if **all** its $(n-2)$-subsets have the same nearly minimal set of common predecessors. This imposes the same equality on the entire collection of subsets, a stronger requirement than equality of their sizes.

Write $L=\ln 2$, $F(x)=x\ln x-(x-1)\ln(x-1)$ for $x>1$ and define
$$
 F(a)-F(a-1)=L,\qquad F(\alpha)=L,\qquad 2<a<2.6,\quad 1.2<\alpha<1.4.
$$
The equations have unique solutions by monotonicity.

**Theorem.** In any sequence of tournaments of order $O(n^2 2^n)$ with $S_n$, if $|P|\ge n-2$ and every $(n-2)$-subset of $P$ has the same predecessor set $A$ of size $(a+o(1))n$, then
$$
 |P|\le \alpha n+\frac{3\ln n}{2 F'(\alpha)}+O(1).
$$
There exist tournaments of order $(L+o(1))n^2 2^n$ attaining this up to $O(1)$ with $|A|=an+O(\ln n)$. They have $\Theta(n2^n)$ such subsets in $P$. The predecessor sets of **all** $(n-3)$-subsets of $P$ have size $O(n)$ in this construction.

## Upper bound

Let $M$ be the order and $m=|P|$. The set $A$ beats all of $P$ and is disjoint from it. Each vertex outside $A$ beats at most $n-3$ members of $P$, since otherwise it is a predecessor of one of the specified subsets. Thus for different $(n-3)$-subsets $S\subset P$ the sets $D(S)\setminus A$ are disjoint.

Each such set contains at least $(a-o(1))n$ vertices. Indeed, take any $y\in D(S)$ and append it. The [two-target lower bound](output/pdf/depthtwo.pdf) gives $|D(S\cup\{y\})|\ge(a-o(1))n$. This counts the indegree of $y$ in $D(S)$. The average of those indegrees is $(|D(S)|-1)/2$, hence $|D(S)|\ge(2a-o(1))n$. The two-target bound applies since $M=2^{n+o(n)}$, using the elementary halving bound for the lower side. Therefore
$$
 \binom m{n-3}\le M/((a-o(1))n)=O(n2^n).
$$

For any fixed $c>0$, the largest integer $m$ such that $\binom m{n-3}\le c n2^n$ satisfies
$$
 m=\alpha n+\frac{3\ln n}{2 F'(\alpha)}+O_c(1). \tag{1}
$$
First $m/n\to\alpha$ by Stirling and monotonicity. The ratio of consecutive binomial coefficients in $m$ stays bounded, so the logarithm at the largest integer is $nL+\ln n+O_c(1)$. It is also $n F(m/n)-\tfrac12\ln n+O(1)$ by Stirling, since shifting the lower index by three changes the logarithm by $O(1)$. The mean value theorem gives $m-\alpha n=O(\ln n)$, and Taylor expansion then proves (1).

## Construction

Set $c=0.03$ and choose $m$ as in (1). Write $K=\binom m{n-3}=\Theta(n2^n)$. Use the construction of [The sharp two-target residual bound](depthtwo.tex), Sections 2 and 3, with its row set now called $A$. Here are the facts used. For $N=\lceil(L+n^{-1/4})n^2 2^n\rceil$, we have $an+O(\ln n)$ rows in $A$, a set of outside players of size in $[(1-3/n)N,N]$, and fixed games within $A$ and between $A$ and those players, such that

* any two distinct targets from the rows and outside players have a common predecessor in $A$,
* for every $t$-set of rows, $0\le t\le n$, at least $(1-3/n)N2^{-t}$ outside players beat all those rows.

No games between outside players have yet been set. Introduce a disjoint $m$-set $P$ and let every row beat all of $P$. Each outside player independently beats exactly a uniform $(n-3)$-subset of $P$. Independently use fair games between the outside players. The common predecessors of every $(n-2)$-subset of $P$ are the rows, provided no member of $P$ beats that many members. This last condition is automatic for large $n$ if the internal tournament on $P$ is chosen regular or almost regular, which we now require. Such an orientation exists by cyclic order for odd $m$ and by deleting one vertex from the next odd order otherwise. Its maximum outdegree is at most $m/2<n-2$.

Any $n$-set with at least $n-2$ targets from $P$ already has a predecessor in $A$ by the pair property, padding shorter lists if needed. Fix an $n$-set with $s\le n-3$ members of $P$ and $t$ rows. At least $(1-3/n)N2^{-t}-n$ outside players beat the rows and are outside the target set. Independently across those candidates, each beats all remaining targets with probability
$$
 r_s 2^{-(n-t-s)}, \qquad r_s=\binom{n-3}s/\binom ms.
$$
All the inter-player edges tested are distinct. The mean number of successes is at least
$$
 (1-3/n)N2^{-n} 2^s r_s-n.
$$

For $0\le s\le n-5$ we have $2^s r_s\ge1$. Indeed the successive ratios $2(n-3-s)/(m-s)$ decrease, so the minimum is attained at an endpoint. The value at zero is one and at $n-5$ it is
$$
 \frac{2^{n-5}\binom{m-n+5}2}{K}=\Theta(n).
$$
Consequently the mean is at least $Ln^2+n^{7/4}/2$ for large $n$. The probability of failure for a fixed set is at most the exponential of the negative mean. There are at most $\exp(Ln^2+O(n\ln n))$ such sets.

For $s=n-4$, we have $2^{n-4}r_{n-4}=2^{n-4}(m-n+4)/K=\Theta(1)$. Now the mean is $\Omega(n^2)$ and there are at most $\binom m{n-4}(N+|A|)^4=\exp(5Ln+O(\ln n))$ choices.

For $s=n-3$ the probability for an eligible player equals $2^{t-3}/K\le1/K$, so the correction for excluded players is at most $n/K$. The mean is at least
$$
 (1-3/n)N/(8K)-n/K\ge (L/(8c)-o(1))n.
$$
Since $c<1/32$, this exponent beats the count $K(N+|A|)^3=\exp(4Ln+O(\ln n))$. Thus with probability tending to one the tournament has $S_n$.

Finally each $(n-3)$-set in $P$ has a binomial number of outside predecessors with mean at most $N/K=O(n)$. The probability of at least $C n$ such predecessors is at most $(e N/(K C n))^{Cn}$ for an integer $C$ greater than $N/(Kn)$. Choose $C$ a fixed sufficiently large integer so this is $o(1/K)$. A union bound gives the simultaneous upper bound on the sizes of the predecessor sets, since $|P|+|A|=O(n)$. Also $\binom m{n-2}=\Theta(K)$, proving the multiplicity claim.

**Scope.** This optimizes a collection of prefixes with a common predecessor set in the stated size regime. It does not lower the general upper bound on the order of the tournament. OpenAI Codex (GPT-6) developed this proof under the submitter’s direction.
