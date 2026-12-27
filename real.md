# One exceptional set and a game played with actual tournament columns

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

In a tournament let $D(S)$ consist of the players beating all of $S$. Schütte's condition $S_n$ asks that $D(S)$ be nonempty for every $n$-set $S$. It fails exactly when one can choose $n$ targets leaving no common predecessor. We compare this search with an adaptive game in which one may ask for simultaneous guarantees on all the rows and all the answers must be actual targets in the same tournament.

## Rules and separation

Initially $R=V$. In each of $n$ rounds, on the current active rows $y\in R$ the first player specifies
$$
 0<c\le1/2,\qquad c\le b_y\le1,\qquad
 \sum_{y\in R} D(b_y\Vert c)\le n\ln(1/(2c)), \tag{1}
$$
where $D(b\Vert c)$ denotes binary relative entropy in nats. The second player chooses a law on $x\in V$ with
$$
 \Pr(x=y\text{ or }x\to y)\ge b_y\qquad(y\in R).
$$
Only requests admitting some such law are allowed. Draw $x$ from the law and replace $R$ by $R\cap D(\{x\})$. Both players may use the whole tournament and the full history. The first player seeks a positive probability of an empty final set against every second strategy. This is the [individual probability game](margins.md) with the further restriction to realizable laws. The divergence budget is the one in that game. The [finite criterion](clocks.md) alone does not assert feasibility of all requests in (1).

**Theorem.** For every sufficiently large $n$ there is a tournament of order $(\ln2+o(1))n^2 2^n$ with the following properties.

* Exactly one $n$-set $P$ has no common predecessor. In fact all other $n$-sets have at least $n^{2-o(1)}$ common predecessors.
* Every set of size at most $n$, including $P$, can be eliminated in one step by some target, allowing equality with the target. In particular every test in [the branching game](branches.md) has an answer.
* The second player can prevent an empty final set on **every** path. A single fixed set of $n-1$ targets can be avoided in the support of all responses, for every feasible request on every active set.

In the last assertion one may instead ask for strict wins in the probability constraints if one also checks feasibility using strict wins. The update of $R$ stays unchanged.

Thus restoring all actual tournament columns while retaining (1) still need not allow the first player to force the sampled targets to form a dominating set with positive probability. The feasibility restriction matters. The theorem does not rule out using the *infeasibility* of a profile as information. It gives no lower bound for $f(n)$ from the existence of these tournaments.

## A tournament with types

Write $P=\{p_1,\ldots,p_n\}$ and orient its games with $p_1$ beating all other members. Put $L=\ln2$, $a=n^{-3}$, $u=\ln n$ and let $N$ be the smallest multiple of $n$ at least $(L+u^{-1/4})n^2 2^n$. Take $Q$ of size $N$ split into equal types $Q_i$ indexed by $1\le i\le n$. Every member of $Q_i$ loses to $p_i$ and beats $P\setminus\{p_i\}$.

Fix a skew-symmetric sign matrix $A$ of order $n$ with zero diagonal and entries $\pm1$ elsewhere. We require
$$
 \max_i\left|\sum_j A_{ji}\right|\le n^{2/3},\qquad
 J_i=\{j:A_{ji}=1\},\qquad
 \left|\sum_{j\in J_i} A_{jk}\right|\le n^{2/3}\quad(k\ne i). \tag{2}
$$
Independent fair signs above the diagonal work with high probability. For the last bound expose column $i$, then sum independent fair signs apart from a possible zero. Hoeffding's inequality and a union bound suffice. In particular $|J_i|=(1/2+o(1))n$.

For $s_k=n^{-1}\sum_j A_{jk}$ define $H_{jk}=A_{jk}-s_k+s_j$. This skew-symmetric matrix has exact zero column sums and $H_{jk}=A_{jk}+O(n^{-1/3})$. Orient the games in $Q$ independently, with probability $1/2+a H_{jk}$ of a member of $Q_j$ beating a member of $Q_k$. For $T\subseteq Q$ put $B_j(T)=Q_j\cap D(T)$, $B_U(T)=\bigcup_{j\in U}B_j(T)$ and $\mu_t=N2^{-t}$ for $t=|T|$. We can fix the tournament so that both of the following hold.

1. For $0\le t\le n-200u$, each $B_j(T)$ has at least $\mu_t/(2n)$ members. A uniform choice from it beats each $y\in Q_k\setminus T$ with probability within $n^{-12}$ of $1/2+a H_{jk}$.
2. For $0\le t\le n$ and any $U\subseteq[n]$ omitting at most $1000u$ indices,
$$
 u^{-1/2}\mu_t\le |B_U(T)|\le 6\mu_t,\qquad
 \max_j |B_j(T)|\le u^{-3/4}\mu_t. \tag{3}
$$

To see this, for each fixed $T$ count the independent successes outside $T$. The single-type mean is $(1+O(n^{-2}))\mu_t/n$, uniformly, since the relative change per game is at most $3a$. For the first assertion the mean is at least $n^{130}$ for large $n$. After revealing the candidates using just their games against $T$, the games with $y\notin T$ are still independent for all candidates other than $y$ itself. The possible diagonal costs at most $1/|B_j(T)|$. Concentration with error $n^{-12}/2$ and a union bound give the assertion.

For (3) the pooled mean is $(1+O(u/n))\mu_t$. The lower-tail Chernoff exponent is at least $(1-O(u^{-1/2}\ln u+u/n))\mu_t$, using $1-z+z\ln z$ for the lower-tail rate at relative level $z$. The upper-tail exponent at $6\mu_t$ exceeds $2\mu_t$. For the upper tail of one type the exponent is at least $(1+o(1))u^{1/4}\mu_t$ by the bound $(e\mathbb E X/k)^k$ for $\Pr(X\ge k)$. There are at most $\exp(Ln^2+O(n\ln n))$ choices in each union bound and $\mu_t\ge (L+u^{-1/4})n^2$. These estimates prove (3).

For any $n$-set other than $P$, demand wins on its $t$ members of $Q$ and exclude the types belonging to its $n-t$ members of $P$. If $t\le n-200u$, at least one type is left and assertion 1 applies. Otherwise use (3). No vertex beats $P$, while $p_1$ eliminates it under the diagonal convention. Shorter sets can be padded to an $n$-set different from $P$. This proves the first two claims.

## Turning marginal requests into tests

Extend the requests by $b_y=c$ off $R$, which does not change (1). We will use the extended requests for constructions, while requiring feasibility only on $R$. Write $l=\ln(1/c)$.

For $c<q<1$, $k>0$, if
$$
 (1-c)e^{-kq}+ce^{k(1-q)}\le 1, \tag{4}
$$
then $D(b\Vert c)\ge k(b-q)_+$ by the exponential variational inequality for a Bernoulli variable and nonnegativity. Put $t_y=(b_y-q)_+/(1-q)$. Thus
$$
 \sum_{y\in V}t_y\le n(l-L)/(k(1-q)). \tag{5}
$$
We record two choices.

* For $c\le0.49$ and $l\le n/(10^8u)$, take $q=0.499$, $k=(l-L+10^{-5})/(1-q)$. In (4) the first term is proportional to $(1-c)c^{q/(1-q)}$, increasing up to $q$, and the second is constant. At $c=0.49$ their sum is less than one. Indeed $\ln(1/0.98)\ge0.02+0.02^2/2$, $e^{-z}\le1-z+z^2/2$ for $z\ge0$, and $e^{10^{-5}}\le(1-10^{-5})^{-1}$. Hence (5) gives $\sum t_y\le n-1000u$.
* For $l>n/(10^8u)$ use $q=1/l$ and $k=(l-L+1/10)/(1-q)$. The left side of (4) tends uniformly to $e^{-1}+e^{1/10}/2<1$. Thus
$$
 \sum t_y\le n-n/(10l). \tag{6}
$$

For $0.49<c<1/2$ put $d=1/2-c$ and $q=1/2-d/4$. Here Pinsker gives $D(b\Vert c)\ge2(b-c)^2\ge8(q-c)(b-q)_+$, whence
$$
 \sum t_y\le\frac{n\ln(1/(1-2d))}{8(q-c)(1-q)}\le0.7n, \tag{7}
$$
using $\ln(1/(1-2d))\le 2d/(1-2d)$.

We use the following elementary rounding. Given numbers $t_y\in[0,1]$ for $y\in Q$, put $v=\sum_{y\in Q}t_y$. There is a random subset $T$ of sizes $\lfloor v\rfloor,\lceil v\rceil$ with inclusion probabilities $t_y$. Lay consecutive half-open intervals of lengths $t_y$ on a line and select those meeting $Z+\mathbb Z$ for $Z$ uniform in $[0,1)$. Consequently, if a response always beats $T$ and has conditional winning probability at least $q$ at each other $y\in Q$, then it meets every request on $Q$.

When $v\le n$ we may also arrange
$$
 \Pr(y\notin T,\ |T|\le n-1)\ge\min(1,n-v)(1-t_y)\qquad (y\in Q). \tag{8}
$$
Only $v=n-e$ with $0<e<1$ needs work. Choose a vector $z$ with sum $n$ and $t_y\le z_y\le\min(1,t_y/(1-e))$. Such a choice exists since the sum of the upper bounds is at least $n$. Indeed the concave function $\sum\min(1,t_y/(1-e))$ is minimized on the cube slice of sum $n-e$ at a vertex. There are $n-1$ ones, one entry $1-e$ and zeros otherwise at every vertex, as two fractional entries can be perturbed oppositely. With probability $1-e$ round $z$, and with probability $e$ round $(t-(1-e)z)/e$. The latter vector is nonnegative, bounded by $t$ and has sum $n-1$. This proves (8).

## Responses when the baseline is close to half

First suppose $n^{-10}\le d=1/2-c<0.01$. Choose $T$ by (7) and rounding on $Q$. Independently choose a uniform type $j$ among those with $b_{p_j}\le1-2/n$. At most $5nd$ types are excluded by (1) and Pinsker, since each excluded type costs at least $2(1/2-2/n)^2$ and $\ln(1/(1-2d))\le2d/0.98$. Choose a uniform player from $B_j(T)$. All requests on $P$ hold since each included type has probability at most $2/n$.

For a player of type $k$ outside $T$ in $Q$ the average win probability is at least
$$
 1/2-n^{-12}-15ad\ge q.
$$
Indeed the mean of column $k$ of $H$ over all types is zero. Removing a fraction at most $5d$ changes that mean by at most $15d$ since $|H_{jk}|\le3/2$. Thus the rounding guarantee applies.

For $0\le d<n^{-10}$, (1) and Pinsker give $b_y\le 1/2+O(n^{-9/2})$ for all $y$. Take any feasible law on the actual active set. For each $p_i$ in its support let $\sigma_i$ choose a type $j$ uniformly from $J_i$, then a uniform member of $Q_j$. Write $g_x(y)$ for the indicator that target $x$ eliminates $y$, including the diagonal, or the strict win indicator in the strict variant. For all active $y$,
$$
 \mathbb E_{x\sim\sigma_i}g_x(y)\ge (1-a)b_y+a g_{p_i}(y). \tag{9}
$$
In fact for $y\in P$ the left side is at least $1-1/|J_i|$. On $Q_i$ it is at least $1/2+(1-o(1))a$ by assertion 1 with $T=\varnothing$. On every other type it is at least $1/2-o(a)$ by (2), and $g_{p_i}(y)=0$ there. These estimates imply (9).

Leave each original mass on $Q$ in place and replace mass $w_i$ on $p_i$ by mass $w_i/a$ distributed as $\sigma_i$. By (9) the unnormalized expectation at $y$ is at least $b_y$ times the new total mass $1+(1/a-1)\sum_i w_i$. Normalize to get a feasible response supported entirely on $Q$.

## Responses at lower baselines

Suppose $c\le0.49$, and use the applicable $q$ and $t_y$ from (5) or (6). Let
$$
 v=\sum_{y\in Q} t_y,\qquad s=\sum_{i=1}^n(1-b_{p_i}).
$$
We first treat $s\ge1$.

If $v\le\lfloor n-200u\rfloor$, draw $T$ by rounding, with $|T|\le n-200u$. Choose a type $j$ independently with probabilities $(1-b_{p_j})/s$ and draw a uniform player from $B_j(T)$. All constraints on $P$ hold. The conditional baseline on $Q\setminus T$ is at least $1/2-2a\ge q$ by assertion 1.

If $v>\lfloor n-200u\rfloor$, only (6) can apply. The contribution $\sum_{y\in P}t_y$ is less than $200u+1$. Hence at most $1000u$ types have $b_{p_j}>1/2$, since $q=o(1)$. Omit those types and call the remaining index set $U$. Draw $T$ using (8), and use a uniform response from $B_U(T)$. Its type probabilities are bounded by $u^{-1/4}$ from (3), so all requests on $P$ hold.

When $|T|\le n-1$, for every $y\in Q\setminus T$ the fraction of these responses beating $y$ is
$$
 \frac{|B_U(T\cup\{y\})|}{|B_U(T)|}\ge \frac{u^{-1/2}}{12}.
$$
Thus the win probability at each $y\in Q$ is at least
$$
 t_y+(1-t_y)\min(1,n-v)u^{-1/2}/12\ge t_y+(1-t_y)q\ge b_y.
$$
Indeed $n-v\ge n/(10l)$ and $q=1/l$, with $l>n/(10^8u)$, so $\min(l,n/10)\ge 12\sqrt{u}$ for large $n$. The extra margin is needed precisely because covering a full $n$-set need not guarantee a win against any particular further opponent.

Finally let $s<1$. Since $\sum_{y\in P}t_y\ge n-s/(1-q)$, the first case of (5) cannot occur. From (6),
$$
 s\ge (1-q)n/(10l),\qquad
 \sum_{y\in Q}(b_y-q)_+\le s-(1-q)n/(10l)\le s-q.
$$
In particular $q/s\le 10/((1-q)n)=o(1)$. If strict wins are required and all of $P$ is active, feasibility excludes $s<1$ since each target fails to beat at least one member of $P$.

For diagonal elimination put mass $1-s$ on $p_1$, which eliminates all of $P$. With the remaining mass $s$, choose a type $j$ with probabilities $(1-b_{p_j})/s$. Independently choose a test in $Q$ of size at most one with inclusion probabilities $(b_y-q)_+/(s-q)$ and draw a uniform response from $B_j(T)$. This latter law has baseline at least $q/s$ outside $T$ on $Q$, so it meets the requests there after multiplication by $s$. Only mass $1-b_{p_j}$ can miss $p_j$.

In the strict variant with some $p_j$ inactive, put all mass on responses of this type $j$ instead. For $Q$ use the same test law and uniform response within the type. The same lower bound on $Q$ holds for each type separately, and this type beats every active member of $P$.

Thus in all cases there is a feasible law on $Q\cup\{p_1\}$. A path of at most $n$ answers in this set cannot contain $P$, and can be padded to an $n$-set different from $P$. It always has a common predecessor. This proves the theorem.

OpenAI Codex (GPT-6) developed and drafted this proof under the submitter's direction.
