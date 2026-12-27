# The last step with prescribed multiplicity

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let $D(S)$ be the set of players who beat all members of $S$. Write $\nu_j=\min_{|S|=j}|D(S)|$. A tournament of order at least $n$ has property $S_n$ if $\nu_n\ge1$. Here we prescribe $\nu_n\ge k$ and ask for the smallest $\nu_{n-1}$, at the order of the classical probabilistic construction. All logarithms are natural. Put
$$
 L=\ln2,\qquad M=\lceil(L+n^{-1/4})n^2 2^n\rceil,qquad
 p_t(m,k)=\frac{\binom{m-k}{t}}{\binom mt}.
$$
For $1\le k<M$ define the integer
$$
 m_0=\min\{m\ge n+k: M p_n(m,k)\ge k\}.
$$

**Theorem.** Fix $K>0$. Uniformly for integers $1\le k\le Kn$ and sufficiently large $n$, every tournament of order at most $M$ and at least $n$ with $\nu_n\ge k$ has $\nu_{n-1}\ge m_0$. There is an ordinary tournament of order exactly $M$ with
$$
 \nu_n=k,\qquad m_0\le \nu_{n-1}\le m_0+O_K(1).
$$
There is just one minimizing $(n-1)$-set $P$. Every $n$-set not containing $P$ has more than $\nu_{n-1}$ common predecessors. If $k\le n/10$ one can take $\nu_{n-1}=n+k=m_0$.

This solves a local multiplicity problem. The order used for the construction is part of the hypothesis. It does not show that the least order with $S_n$ grows as $n^2 2^n$.

## Necessity

Fix an $(n-1)$-set $P$ and put $R=D(P)$, $m=|R|$. Extending $P$ by one player shows that $m\ge k$. If $m\le n$, padding $R$ to size $n$ gives a player beating all of $R$. This player cannot belong to $P$ because $R$ is nonempty and beats $P$. Adding that player to $P$ leaves no common predecessor. Thus $m>n$.

For each $n$-subset of $R$ take a player beating all its members. This player again lies outside $P$ and is beaten by at least $k$ members of $R$, by adding it to $P$. Thus $m\ge n+k$. Each such $n$-subset needs at least $k$ distinct players beating it, and each eligible player covers at most $\binom{m-k}{n}$ of these subsets. Counting incidences gives $M p_n(m,k)\ge k$. This is the last step of the counting method used by [Mukunda](https://github.com/Vittal-Mukunda/erdos-902-schutte/tree/schutte-paper-v1), keeping the multiplicity on both sides.

## Choosing the row size

Fix an integer $B>4K+10$ and put $b=1/(40 B^2)$. Choose a constant $A>1$ sufficiently large that
$$
 \frac{LA}{16}e^{bj}> (B+1)L+2j+2+B\quad (j\ge0). \tag{1}
$$
This is possible since $(1+j)e^{-bj}$ is bounded. Use the least $m\ge n+k$ with
$$
 p_n(m,k)\ge (A/n)2^{-n}. \tag{2}
$$
For large $n$ we have $m\le Bn$, since at $m=Bn$ every factor $1-k/(m-i)$ for $0\le i<n$ exceeds $3/4$. For $k\le n/10$ already $m=n+k$ suffices, as
$$
 \binom{n+k}{k}\le(e(n+k)/k)^k\le(11e)^{n/10}<2^{n/2}.
$$
The middle expression increases with $k$.

For $k>n/10$ the ratio of the requirement in (2) to $k/M$ is bounded above by a constant depending only on $K$ and $A$. Increasing $m$ by one multiplies $p_n$ by
$$
 \frac{(m+1-k)(m+1-n)}{(m+1)(m+1-k-n)}
 =1+\frac{kn}{(m+1)(m+1-k-n)}\ge 1+\frac{1}{10(B+1)^2}
$$
for $n+k\le m\le Bn$. Thus $m_0\le m\le m_0+O_K(1)$, where the first inequality follows from (1) and $k\le Kn$.

We abbreviate $p_t=p_t(m,k)$. We require two estimates
$$
 2^tp_t\ge1\quad(t\le n/2),\qquad
 2^tp_t\ge(A/n)e^{b(n-t)}\quad(n/2<t\le n). \tag{3}
$$
When $k\le n/10$, the sequence $\ln p_t$ is concave as $p_{t+1}/p_t=1-k/(m-t)$ decreases. Hence $2^t p_t\ge 2^{t/2}$ by the preceding binomial bound, proving both estimates for large $n$.

When $k>n/10$ the successive increments of $\ln p_t$ decrease by at least $1/(10B^2 n)$. Indeed the derivative of $\ln(1-k/(m-x))$ is $-k/((m-x)(m-x-k))$ on $[0,n-1]$. Concavity after adding $t^2/(20B^2n)$ to $\ln(2^t p_t)$ now gives
$$
 \ln(2^t p_t)\ge \frac tn\ln(A/n)+\frac{t(n-t)}{20B^2 n}.
$$
For $t\le n/2$ the second term is at least $bt$, absorbing the possibly negative first term. For $t>n/2$ it is at least $b(n-t)$. This proves (3). It also follows that $m\ge 2k+1$ for large $n$. Indeed $p_1>1/2$ by the strict margin in the proof for $t=1$.

## Realization

Use disjoint sets $P,R,Q$ of sizes $n-1,m,N=M-m-n+1$. Every member of $R$ beats $P$. Give $R$ a tournament with minimum indegree at least $\lfloor(m-1)/2\rfloor\ge k$, using a regular tournament on an odd number of players and deleting one player if necessary. Orient games inside $P$ arbitrarily. Independently for each member $x$ of $Q$ choose a uniform $k$-subset of $R$ to beat $x$, and a single uniform member of $P$ to beat $x$, independently of that subset. Let $x$ beat all remaining members of $R\cup P$. Use independent fair games in $Q$.

Thus $D(P)=R$. Every $n$-set containing $P$ has at least $k$ common predecessors, and exactly $k$ if the last target is in $Q$.

Consider any fixed $n$-set not containing $P$, with $t$ elements in $R$ and $s\le n-2$ in $P$. There are at least $N-n$ potential predecessors in $Q$ outside this set. They succeed independently, since only their games with the fixed set matter. Their individual probability is
$$
 p_t(1-s/(n-1))2^{-(n-t-s)}\ge p_t 2^{-(n-t)}.
$$
Indeed $2^s(1-s/(n-1))$ starts at one and is nondecreasing through $s=n-2$. Let $X$ count the successes and $\mu=\mathbb E X$.

If $t\le n/2$, then by (3), $\mu\ge \mu_0=(N-n)2^{-n}\ge Ln^2+n^{7/4}/2$. A Chernoff bound gives
$$
 \Pr(X\le m)\le \exp[-\mu_0+m+m\ln(\mu_0/m)]
 \le\exp(-Ln^2-n^{7/4}/3).
$$
This beats the union bound over $M^n=\exp(Ln^2+O(n\ln n))$ choices.

For $t>n/2$ put $j=n-t$. The crude count $M^n$ would lose too much. There are at most $2^{m+n}M^j\le\exp(((B+1)L+2j)n)$ sets in this class, since only the part outside $R\cup P$ can draw on the large pool and its size is determined by the two chosen subsets. By (3) we have $\mu\ge LAne^{bj}/2$. From (1) we have $m\le\mu/2$, and the Chernoff bound $\Pr(X\le m)\le e^{-\mu/8}$ pays for this class with at least $2n$ to spare in the exponent. Summing over $j$ proves that with probability tending to one all the required sets have more than $m$ predecessors.

Every $(n-1)$-set other than $P$ can be padded to size $n$ without containing $P$, so it too has more than $m$ predecessors. This proves the theorem.

## Two consequences

If $k=\lfloor zn\rfloor$ with $z>0$ fixed and $F(1+z)>L$, where $F(x)=x\ln x-(x-1)\ln(x-1)$ and $F(1)=0$, let $x>1+z$ solve $F(x)-F(x-z)=L$. The left side decreases strictly to zero, so the solution exists and is unique. The least possible $\nu_{n-1}$ at order $M$ is then
$$
 xn-\frac{\ln n}{F'(x-z)-F'(x)}+O_z(1).
$$
Indeed for $m=xn+O(\ln n)$, Stirling gives
$$
 \ln p_n=-Ln+(m-xn)(F'(x-z)-F'(x))+O_z(1).
$$
The two binomial coefficients have canceling $-\tfrac12\ln n$ terms and flooring $zn$ costs $O_z(1)$. Compared with $\ln(k/M)=-Ln-\ln n+O_z(1)$ this brackets the integer minimum by monotonicity. For $F(1+z)\le L$ already $m=n+k$ suffices in (2), by Stirling for $\binom{n+k}{k}$. In particular the elementary lower bound $n+k$ is then exact.

For $k=1$ and $m=n+1$, every member $x$ of a minimizing $R$ can be isolated as the only common predecessor of some extension of $P$. Take a player beating $R\setminus\{x\}$. Under $S_n$ alone this conclusion need no longer hold at $m=n+2$. The construction with $k=2$ has just one minimizing prefix, of size $n-1$, with $n+2$ common predecessors, and **no** $n$-set anywhere having a unique predecessor. These tournaments are not of least order for $S_n$, since deleting one player preserves that property. This is precisely where a lower bound using minimality would need extra information.

## Prescribing every extension of minimum size

If $\nu_n\ge k$ and $|D(P)|=n+k$ for an $(n-1)$-set $P$, then every $k$-subset $A$ of $R=D(P)$ occurs as $D(P\cup\{y\})$ for at least $k$ different $y$ outside $P$. Indeed use the $k$ players beating $R\setminus A$. They lie outside $P$ and their extensions leave at least $k$ rows, all in $A$.

One extra row allows completely free choice. Let $k+1\le n/10$ and start from the theorem with multiplicity $k+1$, so $m=n+k+1$. For any family $\mathcal F\subseteq\binom Rk$ one can arrange that the extensions of $P$ with exactly $k$ common predecessors realize precisely $\mathcal F$, each once. Every other $n$-set has at least $k+1$ predecessors. The minimizing $(n-1)$-set remains unique.

For each $A\in\mathcal F$ choose a superset $B$ of size $k+1$ in $R$. More than $m$ players in $Q$ beat $R\setminus B$ by the construction. Each is beaten within $R$ by exactly $B$. Choose one such $y_A$ for each $A$, all distinct, possible since each $B$ is used at most $k+1$ times and the candidate pools for different $B$ are disjoint. Reverse the arc from the sole member of $B\setminus A$ to $y_A$. The common predecessors in $Q$ of sets not containing $P$ can only increase in number. The predecessors of $P$ are unchanged and among completions of $P$ only the stated ones lose a predecessor. This proves the assertion, including $\nu_n=k$ when $\mathcal F\ne\varnothing$.

## The obstruction survives single-deletion criticality

The following proof works by deletion. A [second construction](protected.md) uses conditional probabilities to keep the specified order and uniqueness of the minimizing prefix.

Call a tournament critical if it has $S_n$ and deleting any single vertex destroys $S_n$. This is necessary at order $f(n)$. An $n$-set is private at $x$ when its common predecessor set is exactly $\{x\}$. A private set at every vertex certifies criticality in a tournament with $S_n$ of order greater than $n$.

**Theorem.** For all sufficiently large $n$ there is a critical tournament of order at most $M$ and an $(n-1)$-set $P$ with $|D(P)|=n+2$ such that
$$
 |D(P\cup\{y\})|\ge 2\qquad(y\notin P).
$$
Every pair of members of $D(P)$ occurs as the exact predecessor set of such an extension. In particular $P$ is within one of minimizing the number of common predecessors in its layer, yet it has no private completion even when the last player may come from anywhere in the tournament.

**Proof.** Start with the block sizes and fixed games of the construction for $k=2$, $m=n+2$. We protect every member of $H=P\cup R$ from deletion by giving it a private set. For each $x\in H$ reserve a disjoint $n$-set $C_x\subset Q$. Every vertex of the reserved sets will still lose to one member of $P$ and two of $R$.

* For $x\in P$, let the single loss in $P$ of each member of $C_x$ be to $x$. Choose the pairs of losses in $R$ with empty intersection.
* For $x\in R$, let the pairs of losses in $R$ of members of $C_x$ all include $x$ with at least two different second members, and use at least two different choices for the loss in $P$.

Thus among $H$ precisely $x$ beats $C_x$. Put $W=\bigcup_{x\in H}C_x$. We must protect $W$ as well, since deleting one of the targets in a private set can destroy its role as a certificate. To close this requirement using polynomially many vertices, take three further disjoint pools $U_1,U_2,U_3$ of size $n^4$ each in $Q\setminus W$. Put $Q_0=Q\setminus(W\cup U_1\cup U_2\cup U_3)$ and $Z=V\setminus Q_0$.

For every $x$ in $W\cup U_3$ choose an $n$-set $C_x$ in $U_1$. For each $x$ in $U_1$ choose one in $U_2$, and for each $x$ in $U_2$ one in $U_3$. We can choose all these sets so that $|C_x\cap C_y|\le4$ for all distinct owners $x,y\in Z$. Indeed choose them independently in the specified pools. Two independent $n$-sets in the same pool have probability at most $\binom n5(n/n^4)^5=O(n^{-10})$ of sharing five or more labels. There are $O(n^8)$ pairs, and the original $C_x$ for $x\in H$ are disjoint from all the new sets.

Orient $x\to C_x$ for each new owner. These prescriptions do not conflict, by the direction of the cycle of pools, and no new prescribed edge is incident with $H$. For each member of the pools choose independently its single loss in $P$ and pair of losses in $R$ uniformly as in the original construction. Complete the unspecified games within $Z\setminus H$ independently and fairly.

With probability tending to one the only player of $Z$ beating $C_x$ is $x$, simultaneously for all $x\in Z$. Indeed for $y\in Z\setminus H$ different from $x$, membership in $C_x$ or a forced loss already suffices to rule out $y$. Otherwise at most four games of $y$ against $C_x$ are forced wins, by the intersection bound for $C_y$. The probability is at most $2^{4-n}$. For $y\in H$, only the new sets need checking, and the corresponding probability is at most $\max(1/(n-1),2/(n+2))^n$. Take a union bound over $O(n^8)$ pairs and fix a successful orientation.

For each member of $Q_0$ use the previous independent choices of losses in $H$. Against $Z\setminus H$ take independent fair games conditioned on not beating any entire $C_x$ for $x\in Z$. This event has probability at least $1-|Z|2^{-n}>0$. Use independent draws for different members of $Q_0$. Games inside $Q_0$ remain independent fair games. This ensures $D(C_x)=\{x\}$ for every $x\in Z$ and keeps $D(P)=R$ with at least two common predecessors for each completion of $P$.

Consider a fixed $n$-set $T$ different from all $C_x$ and not containing $P$. There are at least $|Q_0|-n$ independent candidates in $Q_0\setminus T$. Relative to the earlier probability, their individual success probability is multiplied by a factor at least
$$
 1-\sum_{x\in Z}2^{t_x-n},\qquad t_x=|T\cap C_x|.
$$
Indeed, after beating $T$ in the unconditioned experiment, beating the rest of $C_x$ costs probability $2^{t_x-n}$. Use a union bound and divide by the probability of the conditioning event, at most one. The earlier probability is at least $2^{-n}$ by (3) and its proof for $k\le n/10$. If all $t_x\le n/2$, the factor is at least $1-O(n^4 2^{-n/2})$. The expected number of successful candidates is at least $Ln^2+n^{7/4}/2$ for large $n$, enough for the union bound over $M^n$ sets, using $1-z\le e^{-z}$.

Otherwise choose one $t_x>n/2$, necessarily at most $n-1$. Every other $t_y$ is at most $n-t_x+4$ by the intersection bound. The factor is at least $1/2-O(n^4 2^{-n/2})$. There are at most $|Z|2^n M^{\lfloor n/2\rfloor}$ sets of this kind, by specifying the exceptional set, its intersection and the remaining labels. The mean is at least $Ln^2/2+n^{7/4}/4$, again sufficient. Thus there is a realization with $S_n$.

Take a smallest induced subtournament containing $Z$ and having $S_n$. Every vertex outside $Z$ is indispensable by this choice. Each vertex $x$ in $Z$ still has its private set $C_x\subseteq Z$ and is therefore indispensable as well. Since $P,R$ are retained, $D(P)=R$ and all remaining completions of $P$ keep their previous predecessor sets. This proves criticality and the assertion about the prefix. For each pair $A\subset R$ take a player beating all $n$ vertices of $R\setminus A$ in the final tournament. It lies outside $P$ and its completion of $P$ leaves a subset of $A$ of size at least two, hence exactly $A$.

The proof makes no claim that this critical tournament attains $f(n)$. Nor does it guarantee that $P$ is the unique minimum after deletion. Its residual size $n+2$ differs from the universal minimum bound by one.

OpenAI Codex (GPT-6) developed and drafted this proof under the submitter's direction.
