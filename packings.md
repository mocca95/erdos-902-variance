# Packing disjoint sets of common predecessors

Tony Montero Canete · 30 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let $D(P)$ be the set of players beating every member of $P$ in a tournament of order $M$. A tournament with $S_n$ has $M\ge n$ and $D(P)\ne\varnothing$ for all $n$-sets $P$. For $1\le t\le n$ let $L_t$ denote the largest number of $t$-sets $P$ whose sets $D(P)$ are pairwise disjoint and nonempty. The tests $P$ themselves may overlap. We give a lower bound for all $S_n$ tournaments, then determine the leading constant in a fair random tournament. Neither assertion settles the order of the least $M$ with $S_n$.

If $2t\le n$, then $L_t=1$ in every $S_n$ tournament, since a common predecessor of the union of any two tests works for both. Also for $t<n$, each $D(P)$ meets $D(Q)$ for **every** $(n-t)$-set $Q$. This follows by padding the union to size $n$. Thus disjoint sets counted by $L_t$ are disjoint groups each of which can supply a winner against every such list, including lists using players from several groups.

## An unrestricted bound

Put $b=2(1-M^{-1/n})$. In every $S_n$ tournament, for each real $a>1$ one has
$$
          L_t\ \ge\ 1+\left\lfloor
                 \frac{a-1}{2a^2 b}\,\frac{n4^t}{M}\right\rfloor .       \tag{1}
$$
This many tests can be chosen with $|D(P)|\le abM2^{-t}$ for each test. In particular $a=2$ gives the factor $1/(8b)$ in (1). When $M=2^{n+o(n)}$, $b=1+o(1)$ and one can use any fixed $a>1$ arbitrarily close to one.

For the proof put $m_0=M2^{1-t}$. Given any set $U$ with
$$
                    |U|\le (1-1/a)n2^{t-1},
$$
we shall find an admissible test with $D(P)$ disjoint from $U$. First choose $t-1$ targets, allowing repeats. Their common predecessors $R$ can be made to satisfy
$$
       \frac{|R|}{m_0}+a\,\frac{|R\cap U|}{n}\le
                    1+a\,\frac{|U|}{n2^{t-1}}\le a.                   \tag{2}
$$
Indeed, the left side is a weighted count with fixed positive vertex weights. At each step choose one of the current common predecessors as target, so the remaining weight at least halves. Choosing randomly in proportion to weight leaves expected weight at most half the total by summing over unordered pairs. Before any such choice the set is nonempty by $S_n$ and padding.

Write $m=|R|$, $f=|R\cap U|$, so $f<n$ since $m>0$. Append a target that beats every member of $R\cap U$ and at least a fraction $M^{-1/(n-f)}$ of $R$. Such a target exists since $n-f$ independent uniform samples of $R$, together with $R\cap U$, always have a common predecessor. Otherwise a union bound over the $M$ possible predecessors would give probability less than one. The new count is at most
$$
 m (1-M^{-1/(n-f)})
 \le a m_0(1-f/n)(1-M^{-1/(n-f)})
 \le a m_0(1-M^{-1/n}) .
$$
Here we used (2) and the fact that $z(1-e^{-c/z})$ is increasing for $c,z>0$, by $e^x\ge 1+x$. Remove repetitions and pad to $t$ distinct targets, which can only decrease the count and still leaves a nonempty predecessor set. Iterating this procedure with $U$ the union of previously selected predecessor sets gives (1).

## A sharp random estimate

Use a fair random tournament, with one independent fair coin per unordered pair. Assume
$$
        M=2^n n^{O(1)},\qquad \frac n2\le t\le n,\qquad
        \frac{n-t}{\ln n}\longrightarrow\infty .
$$
Here $|\ln M-n\ln 2|=O(\ln n)$. Define
$$
        p=2^{-t},\qquad A=\frac{2t\ln M}{Mp^2}.
$$
For each fixed $0<\epsilon<1$, with probability tending to one,
$$
       1+\lfloor(1-\epsilon)A\rfloor\ \le\ L_t\
                 \le\ 1+\lfloor(1+\epsilon)A\rfloor.                  \tag{3}
$$
The lower bound holds with pairwise disjoint tests as well. If $A\to\infty$, we have $L_t=(1+o(1))A$ with or without this extra requirement. All $t$-sets satisfy $|D(P)|=(1+o(1))Mp$ with high probability. If $A$ tends to a positive integer, (3) alone leaves a possible choice of two values.

For example, when $M\sim Cn^2 2^n$ with fixed $C>\ln 2$, a union bound $M^n\exp(-(M-n)2^{-n})=o(1)$ shows that the tournament has $S_n$ with high probability. For $t/n\to\alpha\in(1/2,1)$, (3) gives
$$
            L_t\sim \frac{2\alpha\ln 2}{C}\,2^{2t-n}.
$$
The unrestricted (1) has the same exponential rate at this order, with a factor of order $n$ remaining between the bounds. For $M=O(n^{5/3}2^n)$, (1) forces $L_t=\Omega(n^{-2/3}2^{2t-n})$.

## An inequality for increasing events

For increasing events $E_1,\ldots,E_s$ of finitely many independent bits, put $N=\sum_i\mathbf1_{E_i}$ and $q_i=\Pr(N=1,E_i)$. Then
$$
     2\Pr(N\ge2)\ \ge\ \Pr(N\ge1)^2-\sum_i q_i^2+\Pr(N\ge2)^2 .       \tag{4}
$$
To prove this, use states $0$ for no event, $i$ for the unique event $E_i$, and $\infty$ for at least two events. Order these states by $0<i<\infty$ with distinct labels incomparable. The state increases whenever a bit increases. On pairs of states define a symmetric function $F$ equal to zero if either state is zero or both are the same single label, two if both are $\infty$, and one otherwise.

For $u\le u'$, $v\le v'$, one has
$$
                  F(u',v')+F(u,v)\ge F(u',v)+F(u,v').
$$
It suffices to check adjacent steps. For a first step $0\to i$ the difference as a function of the other state is zero at $0,i$ and one elsewhere. For $i\to\infty$ it is one at $i,\infty$ and zero elsewhere. Both are increasing. Start with two independent copies of the bits and identify corresponding bits one at a time. At each identification, condition on all the other bits of both copies. The expected $F$ increases or stays fixed since the change is the displayed difference times $u_0(1-u_0)$ for the success probability $u_0$ of that bit. The final expectation is the left side of (4), the initial one its right side.

## Upper estimate

Write $r=2+\lfloor(1+\epsilon)A\rfloor$. We may take $r\le\binom Mt$. We have
$$
      rp=o(1),\qquad rt=o(M),\qquad Mp=n^{\omega(1)} .
$$
The last expression means faster growth than any fixed power of $n$. By the binomial tail bound over at most $M^t$ tests, simultaneously all predecessor sets have size $(1+o(1))Mp$ with probability tending to one.

Consider a family of $r$ tests and a hypothetical fresh player with independent fair games against the union of all their targets. Denote the probability that it beats at least one test by $q$. With high probability every family with pairwise disjoint predecessor sets has
$$
                      q\ge(1-o(1))rp .                                 \tag{5}
$$
Indeed, let $\eta=1/n$. We may assume all sizes are at least $(1-\eta)Mp$ by the same tail bound. A disjoint family has at least $(1-\eta)rMp-rt\ge (1-2\eta)rMp$ distinct successful players outside the union of targets. For a fixed family the count outside is binomial with mean at most $Mq$. For $q<(1-3\eta)rp$ the probability of reaching this number is at most $\exp(-\Omega(\eta^2 rMp))$, summable over $M^{rt}$ families. This proves (5).

For any family satisfying (5), apply (4) to the fresh player's wins on the tests. Each event has probability $p$, and $q_i\le p$. Thus the probability of at least two wins is at least $(1-o(1))\binom r2p^2$, uniformly even when $r$ is bounded since $r\ge2$. All players outside the target union give independent trials. The probability of a disjoint family satisfying (5) is at most
$$
        \exp\left(rt\ln M-(1-o(1))M\binom r2p^2\right)=o(1),
$$
using $r-1>(1+\epsilon)A$. This proves the upper estimate.

## Lower estimate with external players

Put $r=1+\lfloor(1-\epsilon)A\rfloor$. The case $r=1$ follows from the uniform count. Hence take $r\ge2$, so
$$
      \frac{M(r-1)p^2}{2}\le(1-\epsilon)t\ln M,
      \qquad r=O\left(\frac{n^2}{Mp^2}\right).                          \tag{6}
$$
Fix a pool of $V=\lfloor M/n^5\rfloor$ players used for the targets. First consider only common predecessors outside the pool. Since $2^{n-t}$ dominates every power of $n$, we have $rt=o(V)$ and $rp=o(1)$. Consider all ordered families $\mathcal P=(P_i)_{i=1}^r$ of disjoint $t$-sets in the pool. Call a family successful if no external player beats all members of two of its tests. We prove that a successful family exists with high probability by the second moment.

For a fixed family let $B_{\mathcal P}$ be the event that a fixed external player beats at least two tests. Its probability $b_0\le\binom r2 p^2=o(1)$ is independent of the family. For another such family $\mathcal Q=(Q_h)$ write
$$
  w_{ih}=|P_i\cap Q_h|,\quad
  s_{ij,hk}=w_{ih}+w_{ik}+w_{jh}+w_{jk},\qquad
  S=\sum_{i<j,\ h<k}(2^{s_{ij,hk}}-1).
$$
For a single external player we claim
$$
       {\rm Cov}(\mathbf1_{B_{\mathcal P}},\mathbf1_{B_{\mathcal Q}})
                      \le p^4 S.                                       \tag{7}
$$
Start with independent copies of its games for the two families. Identify corresponding bits one at a time. At each identification the increment of the probability of both events is one quarter the probability that the bit is pivotal for both events, using values of the other bits in the two copies. This follows by conditioning, as for (4).

The event $B_{\mathcal P}$ is the union of the events of beating $P_i\cup P_j$. If a bit is pivotal it is pivotal for at least one of these events, and similarly for $\mathcal Q$. Take the union bound over pairs of such events at each identification. For any fixed pair the sum of its increments is exactly $2^{-4t+s_{ij,hk}}-2^{-4t}$ by the same identification argument. This proves (7).

Let $Z$ count successful families. Taking $\mathcal P$ fixed and $\mathcal Q$ uniform, by symmetry and independence across external players,
$$
 \frac{\mathbb E Z^2}{(\mathbb E Z)^2}
 \le \mathbb E_{\mathcal Q} \exp\left((1-b_0)^{-2}Mp^4 S\right).          \tag{8}
$$
Indeed the single-player ratio is one plus the covariance in (7) divided by $(1-b_0)^2$. We next bound the expectation, including families with nearly equal unions of two tests.

## Overlaps of two families

Let $d=\lceil\sqrt{(n-t)\ln n}\rceil$, so $\ln n=o(d)$ and $d=o(n-t)$. A cell of the matrix $w$ is large if its entry is at least $d$. Write
$$
          u=\sum_{i,h}w_{ih},\quad
          v=\sum_{i,h:w_{ih}\ge d}w_{ih},\quad
          H=\#\{(i,h):w_{ih}\ge d\}.
$$
Each row and column has sum at most $t$. We prove
$$
      (1-b_0)^{-2}Mp^4 S
           \ \le\ \lambda u+(1-\epsilon/2)(\ln M)v,
 \qquad \lambda=2Mp^4 r^2 2^{4d}.                                      \tag{9}
$$

Separate the two-by-two submatrices in the sum for $S$ into four types.

* With no large cell, only submatrices containing a positive entry contribute. There are at most $ur^2$ of these, each contributing at most $2^{4d}$. This gives the first term of (9).
* If at least one cell is large and all large cells in the submatrix lie in a single row or column, their sum is at most $t$. The contribution to $S$ is at most $Hr^2 2^{t+2d}$. Since $Mp^4 r^2=O(n^4/M)$ by (6) and $H\le v$, the contribution to (9) is $o(v)$, using $2^{t+2d}/M=n^{-\omega(1)}$.
* Otherwise there are two large cells in distinct rows and columns. They determine the submatrix. For those submatrices with sum at most $2t-d$ the contribution to $S$ is at most $H^2 2^{2t-d}$. As $H\le rt$, $H\le v$ and $Mp^2 r=O(n^2)$, the contribution to (9) is $O(n^2 t 2^{-d}v)=o(v)$.
* It remains to bound the submatrices with sum greater than $2t-d$. Each of their two rows has more than $t-d$ entries counted with multiplicity in these two columns, so its sum in all large cells exceeds $t-3d$. There are at most $v/(t-3d)$ such rows. A pair of rows determines at most one qualifying column pair since $t>3d$ for large $n$. Indeed each such column must have sum above $t-d$ in the two rows, and three such columns would have total above $2t$. Thus there are at most $(r-1)v/(2(t-3d))$ qualifying submatrices. Each contributes at most $2^{2t}$. The contribution to (9) is at most
$$
         (1+o(1))\frac{Mp^2(r-1)v}{2(t-3d)}
             \le (1-\epsilon+o(1))(\ln M)v
$$
by (6). This proves (9).

To average, regard the $rt$ positions of $\mathcal Q$ as a uniform injection into the pool. Prescribe $l$ matched positions by specifying their exact images in the fixed union of the $P_i$. For a feasible prescription $J$,
$$
 \mathbb E[\mathbf1_J e^{\lambda u}]
       \le (V-rt)^{-l} e^{\lambda l}
           \exp\left((e^\lambda-1)\frac{(rt)^2}{V-rt}\right).            \tag{10}
$$
Indeed, the probability of the prescription is at most $(V-rt)^{-l}$. Expose the other positions one by one. Their conditional match probability is at most $rt/(V-rt)$ at each step. The final exponential factor in (10) is $1+o(1)$, since
$$
 \lambda=O(n^4 2^{4d}/M)=o(1),\qquad
 \lambda (rt)^2/(V-rt)
         =O(n^{15}2^{4d}/(M^4p^4))=o(1).
$$

For $v=0$ we can use (10) with no prescription and (9). For any integer $l\ge d$, all outcomes with $v=l$ are accounted for by recording all matches in the large cells. For a record of $H$ such cells there are at most $(r^2t)^H$ ways to specify cells and their sizes, then at most $t^{2l}$ ways to give the two positions of each match. Hence the number of records is at most
$$
        t^{2l}\sum_{H=1}^{\lfloor l/d\rfloor}(r^2t)^H
             \le \exp(o(l\ln M))
$$
uniformly, since $d\to\infty$ and $\ln r=O(\ln M)$. This counts redundant records harmlessly. For each, multiply (10) by $\exp((1-\epsilon/2)l\ln M)$ and use $\ln(V-rt)=(1-o(1))\ln M$. After summing over records the bound is at most $\exp(-(\epsilon/3)l\ln M)$. Summing these bounds proves that (8) is at most $1+o(1)$. The second moment therefore gives a successful family with probability tending to one.

## Including players in the pool

Select one successful family using only games across the cut. For each test pair, a fixed player in the pool has probability at most $p^2$ of beating all targets of both, conditional on the selection. It cannot do so if itself a target in the pair. Thus the expected number of pairs with a common winner in the pool is at most
$$
                V\binom r2p^2=O(r/n^3)
$$
by (6). Drop one test per offending pair. With high probability the number dropped is at most $r/n$, so none when $r$ is bounded. The uniform lower bound on $|D(P)|$ holds simultaneously, so no remaining predecessor set is empty. Taking $\epsilon/2$ in the lower-bound construction instead of $\epsilon$ absorbs this loss for $A\to\infty$, and when $A$ is bounded there is no loss. The two regimes give (3) in general by passing to subsequences.

## Finite checks

Run `make packings` with Python 3.10 or later for the [program](packings.py) and [output](packings.txt). There are 50,486 weighted constructions on the Paley tournaments of orders 3, 7 and 19, 8,855 multisets of four increasing events, and 74,790 family pairs tested by enumeration of all row outcomes in each pool. Another 5,000 seeded examples test the four overlap bounds. These examples do not enter the asymptotic proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
