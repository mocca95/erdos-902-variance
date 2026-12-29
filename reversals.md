# Private tests in a tournament reached by single-game reversals

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order $M\ge n$ has $S_n$ if every $n$-set $T$ has a common predecessor, a player beating all its members. Write $D(T)$ for the set of common predecessors, $f(n)$ for the least possible order, and $d_x$ for the outdegree of $x$. A test is an $n$-set. A test $H$ is private at $x$ if $D(H)=\{x\}$. Put $U_x$ equal to the union of the tests private at $x$. Call a win $x\to y$ protected if $y\in U_x$.

Consider the graph on labelled $S_n$ tournaments of order $M$, adjacent when they differ in just one game. The following conclusion holds in **each connected component**. It need not hold at the starting tournament. For example, replace each player of an $S_n$ tournament by two copies, using the old results between pairs of copies and any orientation within a pair. Projecting each test and padding gives at least two winners, hence no private tests.

**Theorem.** Take $n\ge2$ and $a=f(n-1)$. In each component there is a tournament in which the number $P$ of protected wins satisfies
$$
 P\ge\max_{1\le j<M}
  \frac{j(2a-j+1)}{1-j(j-1)/(M(M-1))}
 \ge a(a+1).                                                     \tag{1}
$$
In this same tournament every player has at most $\sqrt{M(M-1-2a)}$ unprotected wins. The number of private tests is at least $P/n$.

In particular, at every minimum order $M=f(n)$ one can reach a tournament having at least $f(n-1)(f(n-1)+1)/n$ private tests. By [the known lower bound](paired.md) this is $\Omega(n4^n)$. At a set of indices $n$ of natural density one, the number of private tests achieved is at least
$$
 (1/2-o(1))M^2/n .
$$
The same asymptotic holds at the record lows of $f(n)/(n^u2^n)$ for any fixed $u>2$, with the $o(1)$ replaced by $O_u(1/\sqrt n)$. The proof also relates private tests at successive players in a directed path.

## Choosing an orientation

Choose in the component a tournament for which the outdegrees sorted into **nondecreasing** order form a lexicographically least list. Whenever changes affect only players with outdegree at least $t$, and one such player ends with outdegree below $t$, the sorted list strictly decreases. This follows by comparing the sorted entries below $t$ before and after the change.

Let $V_t=\{v:d_v\ge t\}$ and put
$$
 A_t(x)=\{y\in V_t:x\to y,\ y\notin U_x\}.
$$
For each integer $0\le t\le d_x$ we have
$$
                  |A_t(x)|\le d_x-t .                            \tag{2}
$$
Indeed, any subset of the unprotected wins of one player can be reversed in any order. Only that player can lose a win in the operation, so a newly uncovered test would have been private at that player originally and would meet the chosen heads. This is impossible by definition. Thus reversing the wins against $A_t(x)$ one at a time stays within the component. A violation of (2) would strictly decrease the sorted list.

Every player has indegree at least $a$. The inneighbours of any player induce a tournament with $S_{n-1}$, by appending that player to the targets. If there were fewer than $n-1$ inneighbours one could append them all and pad, an impossibility. In particular $M\ge 2a+1$. The argument below works for any common indegree lower bound $a\ge1$, including for $n=1$ with $a=1$.

Write $h_x=M-1-d_x$. If the $r$ unprotected wins of $x$ have heads $y_1,\ldots,y_r$ arranged by increasing indegree, (2) implies $h_{y_i}\ge h_x+i$. In fact $t=d_x$ first gives $d_{y_i}<d_x$, and one can then take $t=d_{y_i}$. Consequently
$$
 r(r+1)+2r(h_x-a)\le 2\sum_y(h_y-a)=M(M-1-2a),                  \tag{3}
$$
proving the individual estimate.

## A polynomial bound on the number of reversals for the individual estimate

The individual bound $r\le\sqrt B$ alone is attainable by a path of fewer than $M^3$ single-game reversals. Put $B=M(M-1-2a)$. Whenever a player $x$ has $r>\sqrt B$ unprotected wins, reverse all $r$ against their heads $Y$, taking the games one at a time as before. The total increase in $\sum_z d_z^2$ over this block is
$$
 r(r+1)-2\sum_{y\in Y}(d_x-d_y)
 \ge r(r+1)-B>r,
$$
since $d_x-d_y=h_y-h_x\le h_y-a$. The sum of squares is below $M^3$, which bounds the total path length. This estimate concerns the length of the path. Identifying the unprotected wins can require testing many sets.

## Counting protected wins without a regularity assumption

Index the players in order of increasing indegree $h_1\le\cdots\le h_M$ and set $s_k=\sum_{i=1}^k h_i$. The unprotected wins with heads among the first $k$ have tails among those same players. By (2) each such tail $i$ has at most $h_k-h_i$ of them. The total number of wins with heads among the first $k$ is $s_k$, so
$$
 P\ge 2s_k-kh_k.
$$
This means $s_{k-1}-P/2\le (k-2)(s_k-P/2)/k$ for $k\ge2$. Iterating gives
$$
 ja-P/2\le s_j-P/2
 \le \frac{j(j-1)}{M(M-1)}(s_M-P/2).
$$
Use $s_M=M(M-1)/2$ for the first bound of (1). Take $j=a$ for the second. Each private test contributes to just $n$ protected wins since its winner is unique. This proves the theorem.

For the asymptotic conclusions set $M=f(n)$ and $v_n=\ln(f(n)/(2f(n-1)))\ge0$. The classical first-moment upper bound $f(n)=O(n^2 2^n)$ yields $\sum_{n=2}^N v_n=O(\ln N)$. Thus $v_n=o(1)$ on a density-one set, for instance by discarding indices with $v_n>n^{-1/2}$. At a record low, $v_n\le u\ln(n/(n-1))$. Since $M-1-2a\le M v_n$, (3) implies both claims. For fixed $u>2$ the same upper bound guarantees infinitely many records.

## Private tests at successive players

For every win $x\to y$ with $d_y\ge d_x$ there is a private test $H$ at $x$ containing $y$ with
$$
 \big(D(H\setminus\{y\})\setminus\{x,y\}\big)\cap V_{d_x}
      \subseteq U_y.                                             \tag{4}
$$
Thus every alternative winner of high enough outdegree who misses only $y$ from this test is itself in some test private at $y$. For $x$ of minimum outdegree, every win of $x$ has such a test with at least $n-1$ alternatives in $U_y$. Indeed $|D(H\setminus\{y\})|\ge n+1$. Otherwise a player beating all these predecessors, necessarily outside the target set, could be appended to the $n-1$ targets, contradicting $S_n$.

Here is a version allowing a lower threshold. Fix $0\le t\le d_x$ with equality in (2), and take $y\in U_x\cap V_t$. Set $A=A_t(x)$ and
$$
 J=\bigcup_{T:\ D(T)=\{x,y\},\ T\cap A\ne\varnothing}T.
$$
Then some private $H$ at $x$ containing $y$ satisfies
$$
 \big(D(H\setminus\{y\})\setminus\{x,y\}\big)\cap V_t
       \subseteq U_y\cup J .                                    \tag{5}
$$
At $t=d_x$ we have $A=J=\varnothing$ and $y\in U_x$ automatically by (2), giving (4).

To prove (5), suppose it fails and put $Z=A_t(y)\setminus J$. For every private $H$ at $x$ with $y\in H$ there is some $z\in Z$ beating $H\setminus\{y\}$. In fact an alternative outside $U_y\cup J$ cannot beat $y$ by privacy and therefore lies in $Z$.

First reverse $x\to A$ and $y\to Z$, one game at a time. Only $x,y$ can lose tests. No private test at either can be lost since only originally unprotected wins have changed. A test initially won exactly by $x,y$ cannot be lost either. It would have to meet both $A$ and $Z$, contrary to the exclusion of $J$. Now reverse $x\to y$. An affected test contains $y$, so $y$ could never have been its winner. If it was private at $x$, the vertex $z$ found above now beats it, and other original winners besides $x$ cannot have lost it. Thus the whole sequence stays in the component. All affected players started in $V_t$, and $x$ now has outdegree $d_x-|A|-1=t-1$, a contradiction.

## Finite checks and scope

The [program](reversals.py) searches for violations of (2) and (5) and performs the corresponding improving changes. It checks the resulting inequalities on all labelled examples with $(M,n)=(5,1),(7,2)$, on 60 sampled tournaments of order 15 with $S_2$ and on ten extensions of the order-19 Paley tournament with $S_3$. The terminal orientations only need to satisfy the two tested conditions. The calculation does not assume that they optimize over an entire component.

The count concerns an orientation reachable from each starting tournament while retaining $S_n$. It gives no lower bound of this size for the private tests of an arbitrary starting orientation. The number of private tests can still be a very small fraction of all tests, and the argument does not determine the growth of $f(n)$.

OpenAI Codex (GPT-6) developed and drafted this proof under the submitter's direction.
