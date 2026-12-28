# Many choices of a last target outside a given set

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

The argument combines the without-replacement step of [spread.md](spread.md) with a lower bound on the number of available choices at **both** stages. The count of choices at the last stage applies separately at each good prefix. The bounds hold simultaneously for all the indicated sets.

Let $T$ be a tournament with $S_n$, meaning that $M\ge n$ and every $n$ players have a common predecessor, $M=|V|$, $D(A)$ the common predecessors of $A$, and $O_y$ the players beaten by $y$. Let $B$ meet every $D(Q)$ for $|Q|=j$, $1\le j\le n$. Write
$$
 C=\frac{M}{n2^n},\qquad b=\frac{|B|}{n2^j}.
$$
Every set meeting every $D(\{x\})$ has size at least $n+1$ by $S_n$. If a set $B$ works at level $j$, the set $B\cap D(\{x\})$ works at level $j-1$ for every $x$. Choosing $x$ of maximum outdegree in $B$ gives $b>1/2$. Apply this to $B=V,j=n$ to get $C>1/2$. In particular, if $8\le t<n$, every list of at most $t$ players has at least
$$
 F=(n+1)2^{n-t-1}
$$
predecessors since its predecessors work at level $n-t$. One may instead use any larger proved common lower bound $F$ for those lists.

Put $\rho=t/n$, $K=\lfloor F/4\rfloor$ and $L=\ln(4C)$, with the displayed value of $F$. When a stronger $F$ is available one may use $L=\ln(2M/(2^t F))$. Assume
$$
 512 b j L\le\rho^2 n.                                                   \tag{1}
$$
For any $Y\subseteq V$, $U\subseteq B$ with
$$
 |Y|\le K,\qquad |U|\le \frac{\rho^2}{1024b^2}|B|,
$$
at least $\rho K^{j-1}/(256b)$ ordered lists $P$ of length $j-1$ outside $Y$ each have at least $F/2$ choices of $y\notin Y$ for which
$$
 D(P\cup\{y\})\cap U=\varnothing,
 \qquad |B\cap D(P\cup\{y\})|<(b-\rho/8)n.                               \tag{2}
$$
Repetitions in a list are allowed. Padding to $j$ distinct targets outside $Y$ yields at least
$$
 \frac{\rho}{256 b}(K/j)^j
$$
different $j$-sets satisfying (2), because each padded set accounts for at most $j^j$ ordered lists. If $|B|\le K$, one can take $Y=B$ and every target is external to $B$. Each maximal disjoint packing of the traces $B\cap D(Q)$ over **all** $j$-sets $Q$ outside $B$ with $|B\cap D(Q)|<(b-\rho/8)n$ (without fixing $U$) covers more than $\rho^2|B|/(1024 b^2)$ rows by applying (2) to the uncovered-test obstruction $U$ given by the packing union.

## A target distribution with a cap

Given any probability law $w$ on the rows, take $t$ independent targets of law $w$. Counting expected predecessors gives
$$
 \sum_{y\in V} w(O_y)^t\ge F .
$$
The terms with $w(O_y)<(F/(2M))^{1/t}$ contribute at most $F/2$, so at least $F/2$ vertices achieve the threshold or more. At least $K$ remain outside $Y$. The uniform law on any $K$ of these vertices is a mixed strategy winning against $w$ with probability at least $(F/(2M))^{1/t}$. Minimax, with the choice of a $K$-subset of $V\setminus Y$ as a pure strategy, gives a law $p$ there of atom size at most $1/K$ against which every row wins with probability at most
$$
 1-(F/(2M))^{1/t}\le 1-\tfrac12 e^{-L/t}\le \tfrac12 e^{L/t}.
$$
The first inequality uses $2^t F/M\ge1/(2C)$ for the displayed lower bound $F$. It also holds with the adjusted $L$.

## Choosing the prefix

On $B$ use weights $v_x=1+(2b/\rho)\mathbf1_{x\in U}$. Take $j-1$ independent targets of law $p$ and let $R=B\cap D(P)$. Then
$$
 \mathbb E\sum_{x\in R}v_x
 \le 2bn(1+\rho/(512b))\exp((j-1)L/t)
 \le (2b+\rho/64)n.
$$
Indeed $(j-1)L/t\le\rho/(512 b)$, and for $0\le a\le1/256$ one has $(1+a)e^a\le1+4a$. Thus at least a fraction $\rho/(256 b)$ in probability has weight at most $(2b+\rho/32)n$ by Markov's inequality. Each ordered list has probability at most $K^{1-j}$.

## Counting the last targets

Fix such a prefix and put $x=|R|/n$, $z=|R\cap U|/n$, $k=b-\rho/8$. The transversal property gives $x\ge1$ and the weight gives $x\le2b(1-z/\rho)+\rho/32$, so $z<\rho$. Form a $t$-set $A$ by taking $R\cap U$ and a uniformly random $l=(\rho-z)n$ subset of $R\setminus U$. Every realization has at least $F$ common predecessors.

Consider a player $y$ with positive probability $w_y$ to beat $A$ who fails (2). The trace $R\cap D(\{y\})$ misses $U$, so it must have at least $kn$ members, all of which the sample avoids. Write $g(v)=-\ln(1-v)$. The factors of this avoidance probability and convexity of $q\mapsto g(k/q)$ on $q>k$ give
$$
 -\frac1n\ln w_y\ge
 (\rho-z)g\left(\frac{k}{x-(\rho+z)/2+1/(2n)}\right)
 \ge\rho g\left(\frac{k}{2b-3\rho/8}\right)
 \ge \rho\ln2+\frac{\rho^2}{16b}.
$$
For the second inequality the first denominator is at most $(1-z/\rho)(2b-3\rho/8)$ using $t\ge8$. Use convexity of $g$ and $g(0)=0$. For the last, $k/(2b-3\rho/8)\ge1/2+\rho/(32b)$ and $g'(1/2)=2$. In particular all failing players together contribute at most
$$
 M2^{-t}\exp(-\rho^2 n/(16b))<F/4
$$
to the expected number of predecessors, since $M2^{-t}/F\le e^L/2$, $L\ge\ln2$ and (1) holds. The bound $L\ge\ln2$ also holds for a stronger valid $F$, by greedily halving the predecessor set $t$ times. At most $F/4$ further contributions come from $Y$. Every remaining contribution is at most one. This proves the claimed count of last targets. The last-stage argument only uses $|R|\ge t$, the displayed weight constraint on the given $R$, the hypothesis on $F$, and $\rho^2 n/(16 b)> L+\ln 2$ for the strict inequality.

## Scope

For minimum $B=B_j$ one has $b\le C$ by taking predecessors of $n-j$ greedily chosen targets. If $C$ stays bounded, fix $0<\rho_0<1$ and take $t=\lfloor\rho_0 n\rfloor$, $\rho=t/n$. The argument then gives a positive fixed fraction of levels $1\le j\le c(C,\rho_0)n$, shrinking $c$ so that $|B_j|\le K$. All targets may be chosen outside $B_j$ and one can still save $\rho n/8$ relative to $|B_j|2^{-j}$. Alternatively if $bj\ln(4C)=o(n)$ take $t=\lceil\sqrt{512 b j n\ln(4C)}\rceil$. Then $t=o(n)$, the test count is $\exp((\ln2-o(1))nj)$ and the forbidden set $Y$ may have size $2^{n-o(n)}$. This is a joint restriction on external targets and rows in $B_j$. It does not force any individual row to be indispensable. The savings in (2) concern length $j$ in $B_j$, not the one-step change from $\tau_j$ to $\tau_{j-1}$. They do not give a lower bound of order $n^2 2^n$.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
