# Two independent directions for the reserve players

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament has $S_n$ if every $n$ players have a common predecessor, a player who beats them all. Let $f(n)$ denote the least order at least $n$ with this property. For sufficiently large $n$ we obtain
$$
                 f(n)\le 0.6465\, n^2 2^n .
$$
The order of growth remains open.

The construction uses the two translations from the [single-direction argument](hyperplanes.md). A reserve player now tests two independent directions. The added test lets the reserve player concentrate a high probability of winning on a smaller set of teams. The geometric mean of the main players’ winning probabilities against a two-direction reserve remains above one half. The paired tests control the terms in the square of a correlation sum that come from linearly independent directions. A second change uses collisions among targets in the same tag to pay for the correlations caused by full sets of projections.

## Players and games

Take the constants
$$
 q=5,\qquad a=.396,\qquad \gamma=.3965,\qquad C=.6464.
$$
Write
$$
 d=\lfloor an/\log_2 q\rfloor,\quad V=\mathbb F_q^d,\quad H=q^d,\quad
 B=\left\lfloor Cn^2 2^n/H^2\right\rfloor .
$$
Use one main team for each $i\in V$, including $0$. The team contains all main players $(i,t,x)$ with $1\le t\le B$ and $x\in V$. Call $(i,t)$ a tag. We also use two families of reserves.

* For each $z\in V\setminus\{0\}$ take $R_1=\lfloor 2^n/H\rfloor$ single-direction reserves of type $z$.
* For every ordered linearly independent pair $z,w\in V$ take $R_2=\lfloor 2^n/H^2\rfloor$ two-direction reserves of type $(z,w)$.

As $2a<1$, both reserve multiplicities grow exponentially. The total order $M$ satisfies
$$
 M=BH^2+(H-1)R_1+(H-1)(H-q)R_2
    =(C+o(1))n^2 2^n\le .6465\,n^2 2^n
$$
for large $n$.

Order the teams arbitrarily. For $i<j$, the game of $(i,t,x)$ against $(j,u,y)$ uses one fair bit indexed by
$$
 (i,t,j,u,\,j^Tx-i^Ty).
$$
A one means that the first player wins. The same index always uses the same bit. Games within a team are arbitrary.

A reserve player plays one game against the entire main tag $(i,t)$, with the same result for every member. A single-direction reserve of type $z$ wins with probability $\alpha_0=.8$ if $i^Tz=0$, and $\beta_0=.1$ otherwise. A two-direction reserve of type $(z,w)$ wins with probability
$$
 \alpha\beta^{\mathbf1_{i^Tz\ne0}+\mathbf1_{i^Tw\ne0}},
 \qquad \alpha=.894,\quad \beta=.481 .
$$
Every game between reserves is fair. All random choices for distinct indices, individual reserve and tag pairs, and pairs of reserve players are independent.

Write
$$
 \begin{split}
 L_0&=\log_2(2\alpha_0),\qquad b_0=\log_2(\alpha_0/\beta_0)=3,\\
 L&=\log_2(2\alpha),\qquad \lambda=1/(2\log_2(1/\beta)),\\
 g_1&=1+\tfrac15\log_2(1-\alpha_0)+\tfrac45\log_2(1-\beta_0),\\
 g_2&=1+\tfrac1{25}\log_2(1-\alpha)
   +\tfrac8{25}\log_2(1-\alpha\beta)
   +\tfrac{16}{25}\log_2(1-\alpha\beta^2).
 \end{split}
$$
We will use
$$
 \begin{gathered}
 0<L_0,L<1,\quad 0<2\lambda<1,\quad
 \min(g_1,g_2,\lambda L)>\gamma>a,\\
 .99L_0-.05 b_0>a,\qquad
 \ln 2\,(1-a^2/\log_2 q)<C.                                      \tag{1}
 \end{gathered}
$$
In particular $\lambda L>.39698$, $g_2>.39700$ and the last expression before $C$ is below $.64634$. The [check](directions.py) verifies the comparisons by rational arithmetic.

## Lists tested by the reserves

Fix an ordered list of $n$ distinct players. We test only main players on teams absent from the list and reserves not in the list. Call these candidates eligible. Let $r$ be the number of reserves on the list, $h$ the number of distinct main tags there and $e=n-r-h$. Let $D_z$ count these tags with team index $j$ satisfying $j^Tz\ne0$.

An eligible single-direction reserve of type $z$ beats the list with probability $2^{-n} F_z$, and an eligible two-direction reserve of type $(z,w)$ does so with probability $2^{-n} F_{zw}$, where
$$
 F_z=2^{e+L_0h-b_0D_z},\qquad
 F_{zw}=2^{e+Lh}\beta^{D_z+D_w}.
$$
The successes of all eligible reserves are independent for this fixed list. For $k=1,2$ there are at least $R_k-n\ge 2^n/(2H^k)$ eligible players per type. Thus if either of
$$
 \sum_{z\ne0}F_z\le H n^4,\qquad
 \sum_{z,w\ \mathrm{independent}} F_{zw}\le H^2 n^4                   \tag{2}
$$
fails, the probability of no eligible success is at most $\exp(-n^4/2)$. The sum over all such lists tends to zero since $\ln M=O(n)$.

Assume (2) for the rest of the proof. These constraints depend only on the list. Set
$$
 K=\sum_{z\ne0}2^{-D_z},\qquad T=\max_{z\ne0}2^{-D_z}.
$$
Expanding $K^2$, dependent ordered pairs contribute at most $4TK$, since each nonzero direction has four nonzero multiples including itself. The sum for independent pairs is bounded by concavity of the power $2\lambda$ applied to the $H^2$ terms $\beta^{D_z+D_w}$, with zeros inserted at dependent pairs. Equation (2) gives
$$
 K^2\le 4TK+H^2 n^{8\lambda} 2^{-2\lambda(e+Lh)}.
$$
Therefore
$$
 K\le 4T+H n^{4\lambda}2^{-\lambda(e+Lh)}
    \le 4T+H n^{4\lambda}2^{-\gamma(n-r)} .                         \tag{3}
$$
If $r\le .01n$, the first inequality in (2) gives
$$
 b_0D_z\ge e+L_0h-\log_2 H-4\log_2 n
       \ge (.99L_0-a)n-4\log_2 n>.05 b_0 n
$$
by (1). Thus $T\le 2^{-.05n}$ in this case. In particular all main team vectors in the list together span $V$, since no nonzero direction is orthogonal to all of them.

## Correlations inside one tag

Consider an eligible main tag $(i,t)$. For every listed main tag $(j,u)$, let $\ell_{ju}$ count its entries and put
$$
 A_{ju}(i)=\{i^Ty:(j,u,y)\text{ is listed}\},\qquad
 c_i=\sum_{j,u}\big(\ell_{ju}-|A_{ju}(i)|\big),\qquad
 t_i=\#\{(j,u):|A_{ju}(i)|=q\}.
$$
All sums and counts here concern listed main tags. For a listed reserve $v$, let $p_{iv}$ be the probability that a player of team $i$ beats $v$. Let $E_x$ be success of candidate $(i,t,x)$. Its probability is
$$
 p_i=2^{-n+c_i}\prod_{v\text{ listed reserve}}(2p_{iv}).
$$
Indeed, distinct projections within a listed tag require distinct bits and each collision requires the same result.

Conditional on $E_x$, candidate $(i,t,x+z)$ needs at least one additional favorable bit from each tag $(j,u)$ counted by $D_z$ except possibly the full projection sets. To see this, its bit indices for that tag are a translate of the first set by $j^Tz$ up to sign. No nonempty proper subset of the additive group of prime order $q$ is invariant under a nonzero translation. The reserve games are unchanged. Consequently
$$
 \sum_{z\ne0}\Pr(E_{x+z}\mid E_x)\le 2^{t_i}K .
$$
If $N$ counts successful candidates of tag $(i,t)$ then $\mathbb EN=Hp_i$ and $\mathbb EN^2\le Hp_i(1+2^{t_i}K)$. By Cauchy–Schwarz,
$$
 \Pr(N>0)\ge \frac{H 2^{-n}}{1+K}\,
                   2^{c_i-t_i}\prod_{v\text{ listed reserve}}(2p_{iv}).   \tag{4}
$$

## Averaging the collisions

Under the uniform law on **all** team indices $i\in V$, including the indices of occupied teams, we have
$$
                        \mathbb E_i(c_i-t_i)\ge 0.                    \tag{5}
$$
The expressions $c_i,t_i$ make sense for all $i$ independently of any games. For a single tag with fewer than $q$ entries the full-set penalty vanishes. For more than $q$ entries at least one projection collision is certain. When there are exactly $q$ entries, count how many of the last $q-1$ projections equal the first. This is a lower bound for the number of collisions and has expectation $(q-1)/q$, because the corresponding vectors are distinct. A full projection set requires the first two projections to differ, an event of probability $(q-1)/q$. This proves (5) after summing.

For each listed reserve, $\mathbb E_i\log_2(2p_{iv})$ equals $g_1$ or $g_2$. In the second case the two evaluations are independent and uniform because the two directions are linearly independent. Removing the at most $n$ occupied teams changes the mean of
$$
 c_i-t_i+\sum_{v\text{ listed reserve}}\log_2(2p_{iv})
$$
by $O(n^2/H)=o(1)$ uniformly, since the absolute value is $O(n)$. Equations (1) and (5) give a mean at least $\gamma r-o(1)$ on the eligible teams.

Success events for distinct eligible main tags are independent. Every bit used against a main target identifies the eligible tag by its team, and every bit used against a reserve identifies the tag directly. Averaging (4) by the arithmetic-geometric mean inequality shows that the probability of no eligible success is at most
$$
 \exp\left(- (C-o(1))n^2\frac{2^{\gamma r}}{1+K}\right),              \tag{6}
$$
since there are at least $(H-n)B$ eligible main tags and $(H-n)BH2^{-n}=(C+o(1))n^2$.

## Orbits and the final bound

By (3),
$$
 (1+K)2^{-\gamma r}
 \le (1+4T)2^{-\gamma r}+ H n^{4\lambda}2^{-\gamma n}.
$$
The final term decays exponentially since $a<\gamma$. If $r>.01n$, the first term does too as $T\le1$, so summing (6) over at most $M^n$ lists gives $o(1)$. If $r\le.01n$, then $T\le2^{-.05n}$ and the displayed bound is at most $1+o(1)$. The failure probability is at most $\exp(-(C-o(1))n^2)$ uniformly in these remaining lists.

For a $d$ by $d$ matrix $W$ over $\mathbb F_q$, translate each target $(j,u,y)$ to $(j,u,y+Wj)$ and fix the listed reserves. Match the eligible main candidates by $(i,t,x)\mapsto(i,t,x+W^Ti)$, again fixing reserves. These maps preserve the comparisons needed for success since $j^TW^Ti=i^TWj$, and reserve comparisons use only tags. No games within a main team enter the test. The list constraints (2) are unchanged. Thus failure of every eligible candidate is identical throughout each orbit under the additive group of matrices. Every remaining list has its main team indices spanning $V$, so its stabilizer is trivial. Each orbit of ordered lists has size $q^{d^2}$.

Taking one representative per orbit, the logarithm of the union bound for the remaining lists is at most
$$
 n\ln M-d^2\ln q-(C-o(1))n^2
  =\big(\ln 2\,(1-a^2/\log_2 q)-C+o(1)\big)n^2.
$$
By (1) this tends to minus infinity. All three contributions vanish, proving existence.

## Checks

Run `make directions` for the [program](directions.py) and [recorded output](directions.txt). The program checks (1) by rational arithmetic and tests the projection counts, orbit action, reserve weights and correlation estimates in small dimensions. The finite examples are independent of the asymptotic proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
