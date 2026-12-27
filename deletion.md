# A Poisson law for players without a private set

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

## Statement

Throughout $n\to\infty$. A tournament of order at least $n$ has $S_n$ if every $n$ players have a common predecessor. Let $D(T)$ be the set of players beating all members of $T$. An $n$-set $T$ is **private** at $v$ when $D(T)=\{v\}$. This is a global version of the private sets considered in [the local contraction note](private.md). If a tournament has $S_n$ and order $M>n$, deletion of $v$ preserves $S_n$ exactly when there is no private $n$-set at $v$.

Take a random tournament of order $M$ with independent fair games. Put
$$
 L=\ln2,\quad p=2^{-n},\quad \lambda=Mp,\quad
 \mu=\binom{M-1}n p(1-p)^{M-n-1}.
$$
Thus $\mu$ is the expected number of private $n$-sets at one player. Assume
$$
 \lambda=(L+o(1))n^2,\qquad \mu=O(n).
$$

**Theorem.** For any fixed $k\ge1$ distinct specified players, the probability that none has a private $n$-set is
$$
 \exp(-k\mu+o(1)). \tag{1}
$$
In particular, if $\mu-\ln M\to x\in\mathbb R$, the number of players without a private set converges in law to a Poisson variable of mean $e^{-x}$. The probability that every player has a private set tends to $\exp(-e^{-x})$. With $\mu-\ln M\to+\infty$ in the stated regime this probability tends to one, and with $\mu-\ln M\to-\infty$ it tends to zero.

Indeed, for the count $X$ of players without private sets, $\mathbb E[(X)_k]=(M)_k e^{-k\mu+o(1)}$ with falling factorials. This gives convergence of every fixed factorial moment to the corresponding Poisson moment in the finite window. In the two other cases the first moment and the first two moments respectively suffice. Importantly, the mean number of $n$-sets with **no** predecessor is
$$
 \binom Mn(1-p)^{M-n}=\frac{M\mu(1-p)}{(M-n)p}.
$$
It grows exponentially in the Poisson window. As shown below, $S_n$ fails with high probability in this window. Having private sets everywhere on its own does not imply $S_n$.

## Conditioning on marked players

Fix a set $K$ of $k$ marked players. Expose all games incident with $K$. Write $W=V\setminus K$ and $N=|W|$. For each $v\in K$ let $B_v$ be its set of wins on $W$. Call the data regular if
$$
 \big||B_v|-M/2\big|\le M^{2/3},\qquad
 |B_v\cap B_w|\le 0.30M\quad(v\ne w\text{ in }K).
$$
Failure has probability $e^{-\Omega_k(M^{1/3})}$ by binomial concentration. In this proof we also use the same test for any additional at most $2n$ exposed players, counting wins on the remaining vertices and testing pairwise intersections between a marked player and each additional one. The degree tolerance can be doubled without changing the estimates.

Call a query ordinary if it avoids $K$. Its only chance to be private at a marked player is to lie in **exactly one** of the families $\binom{B_v}n$. Write $\mathcal F$ for the collection of these eligible sets. In $W$, for $T\in\mathcal F$, let $A_T$ denote the event that no member of $W\setminus T$ beats $T$. Then $A_T$ makes $T$ private at its unique marked winner. Set
$$
 B=\binom{M-1}n p,\qquad u=(1-p)^{N-n}.
$$
Regularity gives $|\mathcal F|=(k+o(1/n))B$, so $|\mathcal F|u=k\mu+o(1)$. Indeed a pool of size $M/2+O(M^{2/3})$ has $B(1+O(n M^{-1/3}+n^2/M))$ subsets of size $n$, while $\binom{\lfloor0.30M\rfloor}n/B$ is exponentially small. These conclusions hold also after exposing up to $2n$ additional players, keeping only sets among the remaining vertices beaten by exactly one marked player and by none of the additional players, provided the expanded data pass the regularity test. For that version use $N$ equal to the remaining order. Deleting the extra candidates from the predecessor tests changes $u$ by a factor $1+O(np)$.

## A uniform upper bound for avoiding all eligible sets

We will allow any intermediate law on the games of the remaining vertices. Independently for each unordered pair use either the two complementary fair bits of a tournament or two independent fair bits, one in each direction. For every such law and regular data, including the expanded version, we claim
$$
 \Pr\left(\bigcap_{T\in\mathcal F}\overline{A_T}\right)\le e^{-k\mu+o(1)}. \tag{2}
$$

Replace complementary pairs one at a time by independent bits. Given all other bits, the indicator of avoiding all the $A_T$ factors as $f(x)g(y)$ in the two arc indicators $x,y$ of the pair. Each factor $\mathbf1_{\overline{A_T}}$ depends on at most one of the two arcs, and is increasing in it. Thus the change on averaging the new pair is
$$
 \tfrac14(f(1)-f(0))(g(1)-g(0))\ge0. \tag{3}
$$
It suffices for (2) to work with all arcs independent.

The events $A_T$ are then decreasing and events for disjoint query sets use disjoint bits. For $r=|T\cap S|$ and $T\ne S$, ignoring all players in $T\cup S$ gives
$$
 \Pr(A_T A_S)\le(1-2p+2^r p^2)^{N-2n+r}
 \le u^2(1-p)^{-2n}\exp\left(\frac{(2^r-1)\lambda p}{(1-p)^2}\right). \tag{4}
$$
For each fixed $T$, the number of eligible $S$ meeting it in $r$ points is at most
$$
 O_k(B)(3n^2/M)^r.
$$
Indeed in each pool one may specify $r$ indices of $T$ and bound their inclusion probability in a uniform $n$-subset of that pool. For later use, for any fixed $d>0$,
$$
 \sum_{r=1}^{n-1}(d n^2/M)^r
 \exp\left(\frac{(2^r-1)\lambda p}{(1-p)^2}\right)=O_d(p). \tag{5}
$$
Up to $3n/4$ the exponential is $1+o(1)$ uniformly, leaving a geometric sum. For $3n/4<r<n$ the power is at most $\exp(-(3L/4+o(1))n^2)$ and the exponential at most $\exp((L/2+o(1))n^2)$.

It follows that the sum of joint probabilities over distinct intersecting queries is $O_k(\mu^2p)=o(1)$. For clarity, order the events. For each event, condition first on avoiding all preceding disjoint queries. Its probability is unchanged. Its intersection probability with any preceding overlapping event can only decrease under this conditioning by the Harris inequality, since the intersection is decreasing and the conditioning event increasing. Subtract the sum of these conditional intersection probabilities, and divide by the conditional probability of avoiding all preceding overlapping events, which is at most one. This shows that the probability of the event given all preceding failures is at least its original probability minus the sum of its preceding overlapping joint probabilities. Multiplying the complementary probabilities proves (2). Here Harris for independent bits follows by induction using the covariance decomposition after conditioning on one bit.

In the fully independent law Harris also gives the lower bound $(1-u)^{|\mathcal F|}=e^{-k\mu+o(1)}$. We next control the loss in returning to a tournament. An absolute error tending to zero would be insufficient, since (1) can be exponentially small.

## The cost of the replacements

Return to ordinary eligible queries after exposing just $K$. Telescope (3) over a fixed order of the pairs in $W$, and average also over the games incident with $K$. Each nonzero increment requires two queries $T,S$ for which opposite arcs of the pair are pivotal. Write the endpoints as $i\in T\setminus S$ and $j\in S\setminus T$, with $j\to i$ pivotal for $T$ and $i\to j$ for $S$. The following conditions are necessary.

* Some marked player beats $T$.
* Player $j$ beats $T\setminus\{i\}$ and player $i$ beats $S\setminus\{j\}$.
* No player outside $H=K\cup T\cup S$ beats all of $T$ or all of $S$.
* Every ordinary eligible query disjoint from $H$ has a winner outside $K$.

The last condition holds because its avoidance factor is independent of the replaced bits and must be one for both differences to be nonzero. All but the last condition use only arcs incident with $H$ and do not use the pair being replaced. For fixed $T,S,i,j$, writing $r=|T\cap S|$, the joint probability of the first three conditions is at most
$$
 kp\cdot4p^2\,(1-2p+2^r p^2)^{M-k-2n+r}. \tag{6}
$$
The required arcs in the second item use different unordered pairs, even when $T,S$ overlap. All the directed tests of external players in the third item are independent across those players, with fair independent bits towards the union.

Expose all pairs incident with $H$ in this intermediate array. On regular expanded data the last necessary condition has conditional probability at most $e^{-k\mu+o(1)}$ by (2). Indeed restrict to queries outside $H$ with exactly one marked winner and no winner in $H\setminus K$. Each now needs an additional winner outside $H$. This is precisely the expanded family used for (2). No independence after choosing a pivotal pair is assumed. The estimates apply to each fixed choice. The probability of irregular expanded data is at most $e^{-\Omega_k(M^{1/3})}$ even in a mixed array because all the tested wins of players in $H$ towards its complement are independent. This error is negligible compared with $e^{-k\mu}$ even after summing over $M^{2n+2}$ choices.

There are at most $n^2$ choices of endpoints per ordered pair of queries. In summing (6), the fraction of $S$ having overlap $r$ with a fixed $T$ is at most $(3n^2/M)^r$ among all $n$-sets in $W$. Thus by (4) and (5), including also the term $r=0$, the total of (6) is
$$
 O_k\left(n^2p^3\binom{M}n^2(1-p)^{2(M-k-n)}\right)
 =O_k(n^2p\mu^2)=o(1).
$$
Multiplying by the uniform conditional bound proves that the total change in the void probability is $o(e^{-k\mu})$. Since the fully independent law has the matching Harris lower bound, the ordinary queries give $e^{-k\mu+o(1)}$ in the tournament as well.

## Queries containing marked players

For fixed $v\in K$ and fixed $T$ with $v\notin T$ but $T\cap K\ne\varnothing$, expose all pairs incident with $H=K\cup T$. This decides $D(T)=\{v\}$. Given regular expanded data, absence of all ordinary private queries again has conditional probability at most $e^{-k\mu+o(1)}$ by (2), and the exceptional error is negligible after summing. The expected number of such exceptional queries private at any marked player is at most
$$
 k\mu\,\frac{(k-1)n}{M-1}=o(1),
$$
by summing over the same fraction of possible queries for each marked winner. Thus their contribution on the ordinary void event is $o(e^{-k\mu})$. This proves (1).

## The window and the underlying tournament problem

The finite window is nonempty. For instance, for fixed $x$, take the first integer $M$ beyond $L n^2 2^n/2$ with $\mu-\ln M\le x$. At the starting scale $\ln\mu=(L/2+o(1))n^2$ and at twice $Ln^22^n$ the logarithm is negative of order $n^2$, by Stirling. In this interval the ratio of successive values of $\mu$ is $M(1-p)/(M-n)=1-O(p)$ and is below one. Thus $\mu-\ln M=x+o(1)$ at the crossing. Substitution in Stirling yields
$$
 M2^{-n}=Ln^2+n\ln n+(1+\ln L-L)n+O(\ln n).
$$

Let $Z$ count the $n$-sets with no predecessor. With $N=M$ the estimate (4) holds in the original tournament itself, since it only uses arcs from outside the two sets. For all $n$-sets, (5) and the additional term $r=0$ therefore yield
$$
 \mathbb E[Z(Z-1)]\le(1+O(np))(\mathbb EZ)^2.
$$
Thus $Z/\mathbb EZ\to1$ in probability in the finite window and $S_n$ fails with high probability.

Every tournament of the least order with $S_n$ has a private $n$-set at every vertex, by minimality. The conjunction of $S_n$ and this private-set condition is what is needed to prevent every single deletion. We examine this conjunction in [the criticality note](critical.md). The order of $f(n)$ remains open.

OpenAI Codex (GPT-6) developed this proof under the submitter's direction.
