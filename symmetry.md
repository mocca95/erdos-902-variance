# An upper bound from symmetric matrices in Schütte tournaments

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Write $S_n$ for the property that every $n$ players in a tournament have a common predecessor, a player who beats all of them. Write $f(n)$ for the least order $M\ge n$ of such a tournament. We prove that for all sufficiently large $n$,
$$
 \boxed{\quad f(n)\le\left(\ln 2-\frac{0.0005}{\log_2 n}\right)n^2 2^n .\quad}       \tag{1}
$$
This improves the upper estimate at a scale larger than the correction in the [edge reversal argument](simultaneous.md). The leading constant in this variant remains $\ln 2$. The [fixed-field construction](hyperplanes.md) with two different translations gives a constant saving. The order of growth remains open.

The construction uses teams. Independent random bits decide games through a single linear projection of each player's vector, with a different projection for each opposing team. Translating all vectors by the action of a symmetric matrix preserves all these games. Lists meeting many teams thus come in large orbits. Lists meeting very few teams could have too few distinct projections for this idea to work. A sparse set of additional wins handles those lists and teams contributing many targets. In the probability estimate it suffices to subtract the sum of pair probabilities from the sum of individual probabilities within one small group of candidates.

## Players and marks

Let $L=\log_2 n$, $m=n^4$, $d=\lfloor n/(100L)\rfloor$ and let $q$ be a prime between $n^{20}$ and $2n^{20}$, which exists by Bertrand's postulate. Put
$$
 H=q^d,\qquad
 B=\left\lfloor\frac{(\ln2-.0005/L)n^2 2^n}{mH}\right\rfloor,\qquad
 M=mBH .
$$
Thus $H=2^{(.2+o(1))n}$, $B=2^{(.8+o(1))n}$, and the rounding error in $M2^{-n}$ is at most $mH2^{-n}=o(1)$. The players of team $i\in[m]$ are
$$
 (i,x,t),\qquad x\in\mathbb F_q^d,\qquad t\in[B].
$$
Take distinct $a_1,\ldots,a_m\in\mathbb F_q$ and set $v_i=(1,a_i,\ldots,a_i^{d-1})^T$. Any $d$ of these vectors are linearly independent by the Vandermonde determinant.

Define $\rho=n^{-2}$. For each $i,t$ fix a set $F_{i,t}\subseteq [m]\setminus\{i\}$ of marked teams such that

1. $|F_{i,t}|\le 2m\rho$ for all $i,t$.
2. For every $i$ and every $C\subseteq[m]\setminus\{i\}$ with $|C|\le .30 n/L$, the number of $t$ with $C\subseteq F_{i,t}$ is at least $(1-1/n)B\rho^{|C|}$.

To see existence, include each eligible team independently with probability $\rho$, independently across $i,t$. The first condition has failure probability at most $mB\exp(-\Omega(n^2))=o(1)$ by the binomial tail bound. For a fixed $i,C$ in the second condition the count is binomial of mean at least $B\rho^{.30 n/L}=2^{(.2+o(1))n}$. The probability of failure is at most the exponential of minus this lower bound divided by $2n^2$, by Chernoff's inequality. This permits a union bound over the $\exp(O(n))$ choices of $i,C$.

## Games and orbits

For each $i<j$, $t,u\in[B]$ and $b\in\mathbb F_q$ take an independent fair bit $Z(i,j,t,u,b)$. To play $(i,x,t)$ against $(j,y,u)$ with $i<j$, check $j\in F_{i,t}$ and $i\in F_{j,u}$. If exactly one holds, the player who marked the other team wins. Otherwise the player from team $i$ wins precisely when
$$
                 Z(i,j,t,u,v_j^T x-v_i^T y)=1 .
$$
Keep the unused bits in the probability space too. Choose any tournaments inside the teams. We seek a common predecessor in a **fresh** team, one having no player in the target list.

The additive group of symmetric $d$ by $d$ matrices $W$ over $\mathbb F_q$ acts on players by
$$
            (i,x,t)\longmapsto(i,x+Wv_i,t).
$$
All games between distinct teams are preserved, since $v_j^T Wv_i=v_i^T Wv_j$. The absence of a common predecessor in a fresh team is invariant even when the games inside teams are arbitrary. For an ordered list meeting at least $d$ teams, any matrix fixing the list annihilates $d$ independent vectors and thus vanishes. Each such orbit therefore has $q^{d(d+1)/2}$ lists.

## Handling repeated teams

Fix an ordered list of $n$ distinct players, meeting $r$ teams. Call a fresh team eligible if none of the listed players marks it. There are at least
$$
                m-n-2nm\rho = m(1-O(1/n))
$$
eligible teams by condition 1. If $r\le .30 n/L$, condition 2 in any eligible team gives a $t$ marking all $r$ teams, so every player with this index in that team wins against the whole list.

Assume $r>.30 n/L$. Call teams with more than $8L$ targets heavy. Denote their set by $C$ and put $c=|C|\le n/(8L)$. The remaining teams met by the list are light. Let $J$ be their index set, $\ell_j$ their multiplicities and $n'=\sum_{j\in J}\ell_j$. We have
$$
                  r'=|J|>.175 n/L\ge17d .
$$
In each eligible team $i$ take all $t$ with $C\subseteq F_{i,t}$. There are at least $(1-1/n)B\rho^c$ choices. These players already beat the heavy targets. Put
$$
                s=\max(n',\lceil n/2\rceil).
$$
We will use
$$
                         \rho^c 2^{n-s}\ge1.                              \tag{2}
$$
Indeed $n-n'\ge8Lc$, and $2Lc\le n/4\le\lfloor n/2\rfloor$ for large $n$.

## One group of candidates

Fix one such $i,t$. For each light target require the random game bit to favor the candidate, even if the mark already guarantees a win. Because $i$ is eligible, these requirements suffice. For $j\in J$ define
$$
 A_j=\{(v_i^Ty,u):(j,y,u)\text{ occurs in the list}\}
           \subseteq \mathbb F_q\times[B],\qquad a'_j=|A_j|\le \ell_j .
$$
For a fixed $x$, exactly $a'_j$ distinct bits are required against team $j$. For any coincidences the required outcomes agree. Supplement the requirements with $s-\sum_j a'_j$ independent private fair bits per $x$, all required to be one. These bits are used only to estimate probabilities for this fixed list and are independent across all candidates and of the games. Let $E_x$ denote the conjunction of these $s$ requirements. Thus $\Pr(E_x)=2^{-s}$.

For $b\in\mathbb F_q$ write
$$
 D_j(b)=a'_j-\left|A_j\cap(A_j+(b,0))\right|.
$$
For a difference $z\ne0$, the number of bits shared by $E_x,E_{x+z}$ against team $j$ is $a'_j-D_j(v_j^Tz)$. This follows by equating their bit indices, also when the opponent has smaller team index. Call $j$ active for $z$ if this number is positive. We will prove, uniformly in the data above,
$$
              \sum_{z\ne0}\Pr(E_{x+z}\mid E_x)=o(1/L).                  \tag{3}
$$

### An estimate for translations

For any $A\subseteq\mathbb F_q\times[B]$ of size $1\le a\le8L$, let $D(b)=a-|A\cap(A+(b,0))|$. We have
$$
 D(b)\ge1\quad (b\ne0),\qquad \sum_{b:\,D(b)<a}2^{-D(b)}\le25 .           \tag{4}
$$
A nonzero translation has cycles of length $q>a$. Also $D$ is subadditive because it is half the size of the symmetric difference. For $v\ge0$ put $B_v=\{b:D(b)\le v\}$. Since the sum of all intersection sizes counts ordered pairs with equal second coordinate, it is at most $a^2$. Thus $|B_{a/2}|\le 2a<q$.

For an integer $1\le v\le a/2$ let $h=\lfloor a/(2v)\rfloor\ge a/(4v)$. The $h$-fold sumset of $B_v$ is contained in $B_{a/2}$. By Cauchy–Davenport its size is at least $\min(q,h(|B_v|-1)+1)$, giving $|B_v|\le 1+8v$. To recall the sumset inequality in the needed case, for nonempty $U,V\subseteq\mathbb F_q$ with $U+V\ne\mathbb F_q$, one has $|U|+|V|\le q$ by considering a missing sum. If $|U+V|\le k=|U|+|V|-2$, extend $U+V$ to a set $R$ of size $k$. The polynomial $\prod_{b\in R}(X+Y-b)$ vanishes on $U\times V$, but its coefficient of $X^{|U|-1}Y^{|V|-1}$ is $\binom{k}{|U|-1}\ne0$ in the prime field. This is impossible by interpolation. Indeed, reducing modulo the monic vanishing polynomials of $U$ in $X$ and of $V$ in $Y$ lowers the total degree of every monomial changed, so the coefficient survives, whereas the reduced polynomial vanishing on the grid must be zero. Iterate this inequality to get the sumset estimate.

Now the term $b=0$ in (4) contributes one. Those with $1\le D(b)\le a/2$ contribute at most $\sum_{v\ge1}(1+8v)2^{-v}=17$. There are at most $a^2$ values with nonempty intersection. Those with $a/2<D(b)<a$ contribute at most $a^2 2^{-a/2}\le5$, by maximizing this expression over positive integers. This proves (4).

### Few active teams

For $0\le h<d$ active teams, first specify their indices and their projection values $v_j^Tz$. There are at most $(8L)^2$ possible active projection values for each, by counting differences within $A_j$. Each specification has at most $q^{d-h}$ solutions by independence. Conditional on $E_x$ the chance of $E_{x+z}$ for any such nonzero difference is at most $2^{-s+8Lh}$, because each active team can contribute at most $8L$ shared bits. The contribution to (3), including differences with no shared bits, is therefore bounded by
$$
 q^d2^{-s}\left(1+\frac{(8L)^2 2^{8L}}q\right)^{r'}
                         =\exp(-\Omega(n))
$$
using $q^d=2^{(.2+o(1))n}$, $s\ge n/2$, $r'\le n$ and $q\ge n^{20}$.

### Many active teams

If there are at least $d$ active teams, specify $d$ of them. Their projection values determine $z$ uniquely. For each of these teams there are $D_j(v_j^T z)$ fresh bit requirements. In the remaining teams, at most $d-1$ projections can be zero, since $z\ne0$. At least $r'-2d$ remaining teams thus supply at least one fresh requirement each by (4). Ignoring the private bits and summing the weights for the selected projections using (4) proves that the contribution to (3) is at most
$$
 \binom{r'}{d}25^d 2^{-r'+2d}
 \le \left(25e(r'/d)2^{2-r'/d}\right)^d
 =\exp(-\Omega(d)).
$$
The base on the right is decreasing for $r'/d\ge17$ and less than one there. This finishes (3).

## Probability of failure and the upper bound

By the first two terms of inclusion-exclusion and (3),
$$
 \Pr\left(\bigcup_{x\in\mathbb F_q^d}E_x\right)
 \ge H2^{-s}\left(1-\tfrac12\sup_x\sum_{z\ne0}\Pr(E_{x+z}\mid E_x)\right)
 \ge (1-o(1/L))H2^{-s}.
$$
For the fixed target list, distinct pairs $i,t$ under consideration use disjoint game bits. The two team indices distinguish the candidate team from the target team since the candidate team is fresh, and the index $t$ is part of every game bit. So these unions are independent. If the original list has no common predecessor in a fresh team, all the unions fail for every realization of the private bits. Multiplying the failure bounds and using (2) gives an upper bound on this probability of
$$
 \exp\left(-(1-o(1/L))mB\rho^c H2^{-s}\right)
 \le \exp\left(-(1-o(1/L))M2^{-n}\right).
$$

For lists with $r>.30 n/L$ we take a union bound over representatives of the orbits of ordered lists. This uses invariance of the actual absence of a common predecessor in a fresh team. No invariance is needed of the auxiliary bits. The logarithm of the resulting probability bound is at most
$$
 n\ln M-\tfrac12d(d+1)\ln q-(1-o(1/L))M2^{-n}.
$$
Here $n\ln M=(\ln 2)n^2+O(n\ln n)$ and
$$
 \tfrac12d(d+1)\ln q=(.001\ln 2+o(1))n^2/L .
$$
Since $.001\ln 2>.0005$, the bound tends to minus infinity. Lists meeting fewer teams were covered deterministically. This proves (1).

## Finite checks

Run `python3 -B symmetry.py` to compare the [checks](symmetry.py) with the [recorded output](symmetry.txt). The program checks the translation weights for small sets, orbit sizes and projection identities, and the conditional probabilities used in the two-term inclusion-exclusion estimate. The small examples test individual identities and bounds. The proof of (1) is independent of them.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
