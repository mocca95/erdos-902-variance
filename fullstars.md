# Positivity up to half the number of observable stars

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

In an actual tournament, the square of a sum of real functions of the games is nonnegative. For local laws on $n$ stars, where a star is the list of games of one player, we may evaluate the expectation of the square term by term when each summand depends on at most $\lfloor n/2\rfloor$ stars. A single distribution on the games involved in all the summands need not be available.

We show that this test of positivity **at the full degree** can be passed at order $O(n2^n)$, simultaneously with the local common predecessor bounds and exact agreement on all overlaps. This removes the additive logarithmic loss from [the overlap construction](coherent.md). As there, it gives no tournament at this order.

Run `make fullstars` for the [exact checks](fullstars.py) of the row decompositions, possible row changes and representative comparisons. The [small examples](fullstars.txt) are separate from the asymptotic proof.

## Statement

Take the laws of [the overlap construction](coherent.md), changing $k_i=t_i+2$ to $k_i=t_i+1000$ in (3) and increasing the absolute constant $C$ sufficiently. We use its notation. All proofs there continue to apply. In the signed measure lemma one allows $k_i\le n+999$ with the identical estimates, and $O(n(v+1000)^2)$ in the variation term can be absorbed as before.

Fix any valid observation on a set $P_0$ of $p_0\le n/4$ stars. For any finite family of functions $g_i$ on additional stars $S_i$, $|S_i|\le d=\lfloor(n-p_0)/2\rfloor$, the matrix
$$
 \left(\mathbb E_{P_0\cup S_i\cup S_j}
   [g_i g_j\mid\text{fixed observation}]\right)_{i,j}
$$
is positive semidefinite. The subscript means the local law on the indicated stars. This includes $p_0=0$ and also gives positivity with any nonnegative factor on up to $n/4$ fixed stars inserted, by averaging conditional results under the corresponding degree restriction. We give the proof for large $n$. All density estimates below are relative to independent fair games.

## A bound for compressed observations

Consider $m\le M$ independent rows of fair signs, each split into blocks of lengths $a,b\ge n/3$, $a+b\le n$. Let $\mathcal C$ be the observation that gives the signs in each row with at most $n/1000$ negative entries and gives just one symbol for any other row. One row is revealed with probability $q\le e^{-0.4 n}$, and the same cutoff applied to either block alone gives probability at most $e^{-0.2 n}$. These follow from $\sum_{i\le l}\binom hi\le (eh/l)^l$ for $1\le l\le h/2$.

Let $F$ be bounded in absolute value by 2. Decompose functions orthogonally by their row supports, so the component on $R$ has mean zero separately in each of those rows and is independent of other rows. Assume
$$
 \|F-\mathbb E[F\mid\mathcal C]\|_2\le e^{-50 n^2},
 \qquad \|\operatorname{proj}_{|R|<500n} F\|_2\le e^{-50 n^2}.                 \tag{1}
$$
Then for any functions $u,v$ of the first and second blocks respectively,
$$
 |\mathbb E Fuv|\le e^{-3 n^2}\|u\|_2\|v\|_2.                                \tag{2}
$$

To see this write $K=\mathbb E[F\mid\mathcal C]$, also bounded by 2. The projection commutes with the decomposition by rows, so its part on fewer than $500n$ rows also has norm at most $e^{-50 n^2}$. These errors are harmless by independence of the two blocks. Write $K_R$ for a component on $l=|R|\ge500n$ rows. It satisfies
$$
 \|K_R\|_2\le 2(2\sqrt q)^l.
$$
Indeed, after averaging out the other rows, take the difference between each row's value and the unrevealed symbol, in all $l$ coordinates. This mixed difference is supported on all $l$ rows being revealed and is at most $2^{l+1}$ in absolute value. Centering in every row gives $K_R$ and cannot increase its norm.

Decompose $K_R$ further by the separate row supports $U,V$ on the two sides, with $U\cup V=R$. For a row in $U\triangle V$ this requires averaging over one side. On centered functions of the one-row observation, the norm of that averaging map is at most $(e^{-0.2 n}/(1-q))^{1/2}$. Indeed subtract the constant at the unrevealed symbol, apply conditional Cauchy–Schwarz using the conditional probability of revelation at most $e^{-0.2 n}$, and center again. The squared norm after constant subtraction is at most the initial one divided by $1-q$, by Cauchy–Schwarz on the revealed event. Tensoring across rows gives a factor at most $e^{-0.09 n|U\triangle V|}$ for the component norm relative to $\|K_R\|_2$.

When $|U\triangle V|\ge l/10$ the sum of squared component norms is thus at most $3^l e^{-0.018 n l}\|K_R\|_2^2$ for this $R$. Summing over $R$ and using $\sum_R\|K_R\|_2^2\le4$ gives a total norm at most $e^{-4n^2}$ for large $n$. For the other pairs use the bound $2(2\sqrt q)^l$ on each component norm. For given $U,l$ there are at most $(l+1)M^{l/10}$ possibilities for $V$, and conversely. Since $\ln M\le n$, summing the bounds for $l\ge500n$ gives row and column sums at most $e^{-4n^2}$. To bound the bilinear form, decompose $u,v$ into their own components on $U,V$. Each entry contributes at most its component norm times the norms of the two matching components of $u,v$. Weighted Cauchy–Schwarz with the row and column sums proves (2).

## Approximating a density on nearly $n$ stars

Let $S$ have $n-n/10^5\le s\le n$. Fix the stars of a subset $P\subseteq S$ of size at most $n/3$ to any valid observation, and fix all games internal to $S$ compatibly. The remaining games are the independent signs from the $M-s$ outside players to $S\setminus P$, with a positive sign for a win by the outside player. We show that
$$
 F=f_S-1
$$
on the remaining variables satisfies both estimates (1), with $\mathcal C$ the observation of the full rows on $S\setminus P$ at the same cutoff $n/1000$. No assumptions on the frequencies of different patterns against $P$ are needed.

### Truncating the recursion

For each $Y\subseteq S$ use the weighted norm from the overlap construction at $Y$. Extending any function of a smaller observation to a larger one cannot increase this norm, since the maximum defining the weight can only increase. With $G_Y$ also denoting multiplication by its indicator, put
$$
 E_Y=\mathcal R_Y-G_Y,\qquad D_Y=I-\mathcal R_Y .
$$
Here $D_Y$ denotes an operator, distinct from the common predecessor set $D(Y)$. We have
$$
 \|E_Y\|_*\le e^{-Kn},\qquad \|D_Y\|_*\le2
$$
for any fixed $K$ by increasing $C$, by the estimate following (5) in the overlap proof. Since $E_YG_Y=0$ and $D_YG_Y=0$, telescoping the iteration gives, for nonempty $Y$,
$$
 f_Y=h_Y-\sum_{k\ge0}D_Y E_Y^k h_Y,\qquad
 h_Y=\sum_{Z\subsetneq Y}(-1)^{|Y|-|Z|+1}f_Z .                              \tag{3}
$$
This series converges absolutely in the weighted norm. Expand (3) recursively to $f_\varnothing=1$. The terms with no operators combine to one, by the alternating sum identity. There are at most $(n+1)^{n+1}$ underlying decreasing chains by assigning each element a removal step.

Retain only products with at most $\lfloor n/10^5\rfloor$ occurrences of $E$. For a chain with total $k$ occurrences of $E$, there are at most $2^n 2^{n+k}$ choices of terms and the weighted norm per term is at most $2^n e^{-Knk}$. Thus the discarded part has weighted norm at most $e^{-200n^2}$ for sufficiently large fixed $K$, for instance $K=10^8$. In the retained terms the number of $D$ factors is at most $n$ so far.

Uniformly under the fixed data above, $\mathbb E e^{2W_S}\le 2$, where $W_S$ is the weight exponent used for $S$. To check this, consider a possible failure $U$ at depth $t=n-|U|$. It must have $l=|U\setminus P|\ge1$. There are at least $b_{t+l}-n$ outside predecessors of $U\cap P$, each surviving independently with probability $2^{-l}$. Their mean is at least $b_t+0.7 Cn2^{3t/4}$, and the lower comparison using exactly $b_{t+l}-n$ candidates has mean at most $7 Cn2^t$. Using $1-e^{-2\theta_t}\ge2\theta_t-2\theta_t^2$ in the exponential moment bound gives
$$
 \mathbb E e^{2W_U}\le
 \exp(2A_t+14\epsilon^2 Cn-1.4\epsilon Cn2^{t/4}),
$$
where $W_U$ here denotes the individual score in the overlap construction, with $\epsilon,\delta$ chosen small as there. This is at most $e^{-3n}$ by increasing $C$. Sum over $U$ and include the value one on valid configurations. Hence the discarded part is small also in the conditional fair $L^2$ norm.

### Discarding deep failures

In the retained products replace $D_Y$ and $E_Y$ by the formulas that ignore failures of depth greater than $h=\lfloor n/10^5\rfloor$ in inclusion-exclusion and in $G_Y$. When $|Y|<n-h$ both truncated operators are zero. Thus in a surviving term there are at most $h+1$ occurrences of $D$, and at most $2h+1$ changes by the kernels $P_z$ in total.

Here are details justifying the replacement in conditional $L^2$. Expand each operator into signed integrals of $P_z$ followed by multiplication of the integrand by a coefficient of the failure family evaluated at the resulting configuration, including the possibility of $z=0$. All coefficients have absolute value at most $2^n$ for each exact union and depth vector. This follows by the same finite differences as for a face, now setting all missing maxima to $-1$. There are at most $(n+1)^n$ index vectors, and the sum of absolute masses per operator including coefficients is at most $\exp(O(n^3))$ by the signed measure estimate. Use identical index sets for both versions, assigning zero coefficients where necessary. For each fixed path of the kernels, the coefficients before and after the replacement agree unless some deep failure occurs at one of the queried configurations. We estimate this probability without the coefficients.

At each step the current set $Y$ can only decrease. Before the step require validity on the still present fixed stars $P\cap Y$. Initially this holds and taking subsets preserves it. Given the present configuration, for a subset $U\subseteq P\cap Y$ meeting its chosen face $B$ (before drawing any games to refresh), we have $t\ge 2n/3$ and $Z_U\ge1/(16(t+1)^2)$ by (2) of the overlap proof. Exactly as in its mean estimate, the new $d_U$ has expectation at least $b_t+0.7 Z_U Cn2^{3t/4}$, because $U$ and its subsets were valid. It is a sum of independent indicators and constants, so its probability of falling below $b_t$ is at most $\exp(-\Omega(Cn2^{t/2}/(t+1)^4))$ by the lower tail bound. Untouched subsets remain valid. A union bound shows that the probability of losing validity on any still present fixed stars is at most $\exp(-\exp(\Omega(n)))$ along the path.

For the other deep failures, condition on the random choices of which games are refreshed and the histories of the fixed stars while still present. The bits from $V\setminus S$ to $Y\setminus P$ remain independent fair bits. They start fair and independent, none are used to choose the refresh positions, and none are incident to any of the fixed stars. The path is sampled before weighting by the coefficients. While the fixed stars still present are valid, the argument using $b_{t+l}-n$ candidates applies to every deep $U\subseteq Y$ with $l=|U\setminus P|\ge1$, giving failure probability at most $\exp(-\Omega(Cn2^{t/2}))$. Consequently the probability of encountering any deep failure is doubly exponentially small in $n$. This estimate is uniform over the allowed $z$ on every face, including the zero atom with no change.

Jensen's inequality for each path expectation, followed by the triangle inequality over the signed measures and chains, still gives a doubly exponentially small $L^2$ error. Indeed there are at most $2n$ operators per retained term, and all absolute costs together are $\exp(O(n^4))$. This proves the claimed replacement.

### What the remaining operators can see

In each changed game of a step $P_z$ the player outside $Y$ is the only one choosing what to refresh. Thus at each player outside $S$ at most one bit to $S$ is changed per step. A row starting with more than $n/1000$ losses against $S\setminus P$ cannot be a predecessor of any tested $U$ of depth $\le h$, even after all $2h+1$ changes. Each such $U$ misses at most $h$ positions of $S$. Coupling the changes identically shows that the truncated expression is a function of $\mathcal C$. The fixed observations and games inside $S$ are parameters throughout, including when a later step can change one of those games.

Every summand after removing the initial one starts with a truncated $D_Y$. By (3) of the overlap construction it is a sum of integrals against $K_{L,k}$ with $L$ containing at least one set of size $n-h$ or larger. Consider the expansion of the input of this integral in products of distinct fair signs. At every outside player of $Y$ the multiplier of $P_z$ is linear in the $z_i$. In particular to give a surviving monomial it must supply at least
$$
 \sum_{i\in L\setminus P}k_i\ge1000(n-h-|P|)
$$
degrees from distinct outside players on signs to $L\setminus P$. At most $n$ of these outside players can be in $S$. Thus after fixing the data every surviving sign product still involves at least $500n$ different rows outside $S$ on the unfixed coordinates. One can expand before fixing any data, since the finite operators are all defined on unconditioned configurations. This is the reason for using the telescoping expression (3).

We have approximated $f_S-1$ in conditional $L^2$, with error at most $e^{-50n^2}$, by a function which is both compressed and supported in the indicated high degrees. Orthogonal projection gives both parts of (1). The bound on valid densities gives $|f_S-1|\le2$ everywhere.

## The conditional moment matrix

Use the fair orthogonal subspaces $U_H$ in the proof of part 3 of [the local star construction](localstars.md), taking the fixed stars there to be $P_0$. Briefly, on the remaining vertices intersect all nonempty families of sets of edges incident to at most $d$ specified players. The resulting family $\mathcal H$ has size at most $e^{10nd^2}$. Each $H$ comprises all edges at $A(H)$ and a graph of maximum degree at most $d$ off those players. A function in $U_H$ uses the edges in $H$, vanishes unless $P_0\cup A(H)$ is valid and is orthogonal to functions on each strictly smaller member. These subspaces are orthogonal under the fair law off $P_0$, and their sums represent all the required functions on valid configurations. This follows by the same restriction, projection and zero-extension argument there. By (1) of the overlap construction the local expectation of any product does not depend on which two sets of $d$ players cover the respective edge sets.

Choose one such representing set $I$ of exactly $d$ players off $P_0$ per $H$, padding arbitrarily. In a linear combination of the initial functions collect the corresponding terms as $u_H$, then group by representatives as $u_I$. Thus
$$
 \sum_I\|u_I\|_2^2=\sum_H\|u_H\|_2^2
$$
in the conditional fair norm. In the conditional local quadratic form multiply by the positive constant $f_{P_0}$ evaluated at the observation. The expression to bound from below now has entries
$$
 \mathbb E[f_S u_I u_J],\qquad S=P_0\cup I\cup J,
$$
where expectations use fair games outside the fixed observations. With $f_S$ replaced by one we would obtain exactly $\sum_H\|u_H\|_2^2$.

For $s<n-n/10^5$, the error of this replacement per pair of constituent terms $u_H,u_{H'}$ is at most
$$
 e^{-\exp(\Omega(n))}\|u_H\|_2\|u_{H'}\|_2.
$$
Indeed on $G_S$ this follows from the density bound. On its complement apply Cauchy–Schwarz and bound the conditional probability of an invalid observation on $S$ given $H$ on the support of $u_H$, and likewise for $H'$. A minimal failure must involve some player outside $P_0\cup A(H)$ with at most $d$ extra games fixed by $H$. Expose everything except that player's remaining games outside $S$. If dropping that player leaves a set below its threshold, the failure cannot be minimal. Otherwise at least $b_{t+1}-2n$ candidates give independent fair chances at depth $t\ge n-s$, so the Chernoff exponent is $\Omega(Cn2^{t/2})$, as in the overlap proof. Sum over the at most $2^n$ possible failures. The same argument for any subset of $S$ of size less than $n-n/10^5$ bounds its invalidity on this support, even if it omits some stars in $A(H)$.

It remains to consider $s\ge n-n/10^5$. Put $P=P_0\cup(I\cap J)$. Then $|P|\le n/3$ and both $I\setminus J,J\setminus I$ have size at least $n/3$ for all large $n$. On invalidity of $P$ use the same doubly exponential estimate for the constituent terms, since then $f_S=0$. Otherwise fix the stars of $P$ and all the internal games of $S$. The remaining variables of $u_I$ and $u_J$ use the first and second blocks of outside games respectively. By (1) and (2) above, followed by Cauchy–Schwarz in the fixed data, the absolute contribution of the replacement error on validity of $P$ is at most
$$
 e^{-3n^2}\|u_I\|_2\|u_J\|_2 .
$$
There are at most $M^d\le e^{n^2}$ representatives. Summing this last estimate therefore costs $o(1)\sum_H\|u_H\|_2^2$. The doubly exponential bounds remain negligible even summed over all pairs from $\mathcal H$. This proves positivity.

The use of a star as a single unit of degree is important. For example, the indicator of validity on $n$ stars is available as one observation, but a product of two such indicators need not be. No argument here passes from the consistent local laws to a realization on all vertices.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
