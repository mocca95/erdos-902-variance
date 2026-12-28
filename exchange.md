# Separated external predecessor sets forced by exchange

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let $1\le j\le n\le M$ and let $B$ be a **minimum** set meeting every $D(Q)$ for $|Q|=j$ in a tournament with $S_n$ (every $n$ players have a common predecessor). Here $D(Q)$ consists of the common predecessors of $Q$. Write $m=|B|=\tau_j$, $M=|V|$, $W=V\setminus B$, and $N=\binom Mj$. For $Z\subseteq B$ write
$$
 \mathcal Q(Z)=\{Q: |Q|=j,\ D(Q)\cap B\subseteq Z\},\qquad
 E_Q=D(Q)\cap W.
$$

## Counting after an arbitrary deletion

If $|Z|=r$, every $C\subseteq W$ of size $c<r$ leaves at least
$$
 1+\lfloor n/j\rfloor(r-c-1)                                           \tag{1}
$$
different sets $D(Q)$ with $Q\in\mathcal Q(Z)$ unhit. Indeed take a representative $Q$ for each such set. Every block of up to $\lfloor n/j\rfloor$ representatives can be covered by one player by $S_n$. With fewer unhit sets, these players together with $C$ and $B\setminus Z$ would form a transversal of size below $m$. The block representatives need not be external.

Averaging over uniform $C$ and using distinct sets $D(Q)$ gives, for $0\le c<r$ and $c\le|W|$,
$$
 \sum_{\text{distinct }D(Q),\ Q\in\mathcal Q(Z)}
 \frac{\binom{|W|-|E_Q|}{c}}{\binom{|W|}c}
 \ \ge\ 1+\lfloor n/j\rfloor(r-c-1).                                  \tag{2}
$$
The same inequality holds after replacing $W$ by any subset $W'$ of size at least $c$, and $E_Q$ by $D(Q)\cap W'$. It even holds with arbitrary $W'\subseteq V$, allowing some restorations in $Z$.

## A separation statement

Suppose $j<n$, $|Z|=r$, $2\le r<\tau_{n-j}$, and $W\ne\varnothing$. Put
$$
 k=r-1,\quad \beta=\frac{\tau_{n-j}-r}{|W|},\quad
 h=k\beta,\quad \eta=(4N)^{-2/h}.
$$
Every $E_Q$ in this family has size at least $\beta |W|$, since $D(Q)$ meets every predecessor set at level $n-j$. There are at least
$$
 \tfrac34\exp(h/8)                                                        \tag{3}
$$
members $Q$ of $\mathcal Q(Z)$ with the following simultaneous properties:
$$
 |E_Q|\le |W|\,\frac{\ln(4N)}{k},\qquad
 |E_Q\triangle E_{Q'}|>\eta\beta |W|\quad (Q\ne Q').                      \tag{4}
$$
In fact the separated family may be chosen so that for each pair at least one of the two one-sided differences exceeds $\eta$ times the size of the set from which it is taken.

To prove this take a maximal collection of the sets $E_Q$ below the size cutoff in (4), separated in the stronger sense just stated. Write $a$ for its size. Each small $E_Q$ admits a representative $R$ in the collection satisfying $|R\setminus E_Q|\le\eta |R|$. Choose $k$ independent uniform players of $W$. Every set above the cutoff has probability at most $1/(4N)$ of being missed. Each representative has at least $h/2$ sampled occurrences except on an event of probability at most $e^{-h/8}$ by the binomial lower tail. For a fixed small set, conditional only on the positions falling in **its own** representative $R$, the samples at those positions are independent uniform on $R$. Thus the chance that $E_Q$ is missed while $R$ has at least $h/2$ occurrences is at most $\eta^{h/2}=1/(4N)$. There are at most $N$ tests in the two size ranges combined. A union bound shows that the probability of missing any set is at most $1/4+a e^{-h/8}$. This probability is one by minimum cardinality of $B$, proving (3).

## A uniform consequence

Suppose $M\le C_0 n2^n$ for a fixed $C_0$ and $1\le j\le n/3$. Let $Z$ be **any** subset of $B$ of size at least $\alpha m$ for fixed $0<\alpha\le1$. Then for all sufficiently large $n$ there are $\exp(\Omega_{C_0,\alpha}(n))$ different $Q$ with
$$
 \varnothing\ne D(Q)\cap B\subseteq Z,\qquad
 |E_Q|=O_{C_0,\alpha}(j 2^{-j}M),
 \qquad |E_Q\triangle E_{Q'}|\ge 2^{-j}M\exp(-O_{C_0,\alpha}(j)).
$$
Indeed $(n+1)2^{i-1}\le\tau_i\le M2^{-(n-i)}$ follows from the one-step recursion on transversals. Hence $r=o(\tau_{n-j})$, $h\gg_{C_0,\alpha} n$ and $\ln N=O(nj)$. For $j=o(n)$ the separation itself is $2^{n-o(n)}$ players. The estimates here operate on the **external predecessor sets**. They do not require the targets to be external. The separate [last-target argument](external.md) can forbid $B$ among the targets, with different restrictions.

Neither the cardinality argument nor the separation argument yields a divergent factor in $\tau_j/(n2^j)$. For example, when $M$ and $m$ have the scales $n2^n$ and $n2^j$, respectively, the exponent in (3) is of order $n$ and the elementary upper bound $\ln N$ is of order $nj$.

## Records and a bound on the internal traces

The same proof is effective beyond bounded $C_0$. Write $b_j=m/(n2^j)$ and suppose $M=f(n)$ is a record low of $f(n)/(n^u2^n)$ for some fixed $u>2$. For $1\le j\le n/3$ and $|Z|\ge\alpha m$ the conclusion improves to
$$
 \#\{Q\}\ge\exp(\Omega_{u,\alpha}(b_j n)),\qquad
 |E_Q|=O_{u,\alpha}((j/b_j)2^{-j}M),\qquad
 |E_Q\triangle E_{Q'}|\ge 2^{-j}M\exp(-O_{u,\alpha}(j/b_j)).
$$
Indeed $\tau_{n-j}\ge f(n-j)$ since a transversal of level $n-j$ itself induces a tournament with $S_{n-j}$. Thus $\tau_{n-j}\ge (1-j/n)^u 2^{-j}M$ by the record condition, and $r\le m\le M2^{j-n}$, so $\beta\gg_u 2^{-j}$. Also $\ln N=O(nj)$ from the classical first moment upper bound. This proves the claims using (3) and (4).

One may add $|B\cap D(Q)|\le \lceil\log_2(2N)\rceil$ to either of the two asymptotic consequences. First choose a uniform subset $Z'$ of $Z$ of size $\lfloor |Z|/2\rfloor$. For a fixed trace of size $s$ the probability of containment is at most $2^{-s}$. A union bound shows some $Z'$ contains no larger trace. Apply the result to $Z'$ instead of $Z$, with $\alpha/3$ in place of $\alpha$.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
