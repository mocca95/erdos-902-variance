# A cost forced by the random domains in Schütte's problem

Tony Montero Canete · 30 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

In [Korsky's block construction](https://hexagonmath.org/pdf/2612.10986v2#page=1), a correction in a record of the solvability conditions costs $kg$ bits at each site, where $k$ is the codimension of the domain and $g$ is the length of a local label. Here we derive a restriction on $kg$ from the probability of success of the tournament itself. The conclusions concern a random model. They do not give a lower bound for arbitrary tournaments.

## Model and statement

Use the [random block model](kblock.md#model) with the parameters and size bounds of that note. Take the domains $H_{i,d}$ **independently and uniformly** among the $d$-dimensional subspaces of $V_d$, independently of the maps. A domain is shared for repeated occurrences of the same pair $(i,d)$. We require only $N_0\ge1$ copies per site and local label at level zero.

To recall the notation, there are $32n\le Q=rp\le Cn$ sites in $r$ blocks of $p$ sites. We have $\ln n=o(g)$, $g\le p=o(n)$, $\ln n=o(D)$, $D=o(n)$ and $k=o(n)$. There are $O(n)$ levels. Level $x$ has $d_x=n-D_x$, $D_x\ge D$, $D_x=O_x(D)$ for fixed $x$, and $Q2^g N_x2^{d_x}\le C nD 2^{n-x}$ players. All spaces are binary. The domain for site $i$ at this level lies in the coordinate space $V_{d_x}$ of dimension $d_x+k$ in $V=\mathbb F_2^{n+k}$. Write $W=\bigoplus_z W_z$ with $\dim W_z=p$. The maps $U_i:\mathbb F_2^g\to W_{z(i)}$ and $D_z:W\to V$ are independent uniform linear maps, where $z(i)$ denotes the block of $i$.

**Theorem.** If
$$
                         kg/D\longrightarrow\infty,                  \tag{1}
$$
the probability of property $S_n$ tends to zero. This property requires a common predecessor for every $n$ distinct players. In particular any sequence with success probability bounded away from zero must have $kg=O(D)$.

Together with the [two previous rank tests](kblock.md#parameters-and-statement), this rules out nonvanishing success when $g=\Omega(n/D)$ and $D=o(n^{2/3})$, without assuming an upper bound on the correction cost. Indeed, if success is bounded below along a subsequence, $kg/D$ must be bounded there, since otherwise a further subsequence satisfies (1). We can then apply the consequence (3) of the block note.

## When the codimension is small

It suffices to treat the case $k/\ln n\to\infty$. To see this, suppose instead $k=O(\ln n)$ along a subsequence. By (1), $g\ln n/D\to\infty$. Pass to any further subsequence and refine so that $pD=o(ng)$ or $pD\ge a n g$ for a constant $a>0$. In the first case the first rank test of the block note gives failure. In the second,
$$
            pg/D\ge a n(g/D)^2\gg n/(\ln n)^2,\qquad
            \sqrt{pg}\ge g\gg\ln n,
$$
so the second rank test gives failure as well. Here $\gg$ means that the ratio tends to infinity. Every subsequence has a further subsequence with $k=O(\ln n)$ or $k/\ln n\to\infty$. For the rest of the proof assume the latter condition.

## Two assignments of players

Use the $n$ prescribed sites $J$ balanced between blocks, one nonzero local label $a_i$ per site, and a predetermined level-zero group of that label there. As in (7) of the [block note](kblock.md#choosing-the-target-groups), with probability tending to one there is a choice with no auxiliary winner from $E$. In detail, for fixed labels the probability of no such winner is $(1-2^{-n})^{|E|}$, bounded below. For two independent uniform lists the number $v$ of sites where their labels differ tends to infinity in probability. The joint probability divided by the product is
$$
              \left(\frac{1-2^{1-n}+2^{-n-v}}{(1-2^{-n})^2}\right)^{|E|},
$$
bounded and tending to one in probability since $|E|\le C2^n$. The count of successful choices therefore has second moment asymptotic to the square of its mean. Fix such a list using only the $E$ forms. The assumed uniform bound on the expected number of $B$ winners excludes them with probability tending to one. The auxiliary games are constant within each selected group. All estimates below are uniform for every such fixed label list, independent of the maps and domains.

Write $w_i=U_i a_i$ at these sites, and put
$$
                  A_z u=(u\cdot D_z w_i)_{i\in J}.
$$
Let a target assignment be a choice of one player $y_i\in H_{i,d_0}$ per selected group. For two independent uniform assignments put $Y_i=y_i+y_i'$ and define
$$
                  T w=(Y_i\cdot D_{z(i)}w)_{i\in J}.
$$
Conditional on the maps and domains the $Y_i$ are independent and uniform in their domains. Consider a group $j$ outside the selected groups at site $l$ and level $x$, with local label $\ell$. Write $R_{l,x}=A_{z(l)}|_{H_{l,d_x}}$. By the fair bits in the game rule, the probability of a winner in this group against a fixed assignment is
$$
           q_j=2^{\operatorname{rank}R_{l,x}-n}\le2^{-D_x}.
$$
The joint probability for the two assignments is $q_j$ times
$$
           \mathbf1[TU_l\ell\in\operatorname{im}R_{l,x}].
$$
In fact the two systems have a common matrix, the first right side is uniform, and the difference of the right sides is $TU_l\ell$.

Let $Z$ count assignments with no winner from a group outside the $n$ selected groups. Write $\mathbb E_c$ for expectation over the fair bits conditional on the maps and domains. We have $\mathbb E_c Z>0$. Put
$$
 h_{l,x}=2^{-g}\#\{\ell:TU_l\ell\in\operatorname{im}R_{l,x}\}.
$$
For each external group the factor in the second moment ratio is $(1-2q_j+q_j\mathbf1)/(1-q_j)^2\le\exp(2q_j\mathbf1)$ for large $n$. Different external groups use independent bits. Enlarging the sum to all groups gives
$$
 \frac{\mathbb E_c Z^2}{(\mathbb E_c Z)^2}
  \le \mathbb E_Y\exp\left(\sum_{x\ge0} 2C nD\,2^{-x}
                                  \frac1Q\sum_{l=1}^Q h_{l,x}\right).
                                                                    \tag{2}
$$
In the sum omit absent levels. We will apply convexity with weights $2^{-x-1}$, putting zero in the exponent at absent levels. It suffices to control a single level with exponent $\sigma\sum_l h_{l,x}$, where $\sigma=4CnD/Q=O(D)$.

## A rank event

Use
$$
                         b=\lceil\min(k,D)/2\rceil .
$$
Then $gb/D\to\infty$ in all cases. With probability tending to one we have the event
$$
  \mathcal G=\{\operatorname{rank}(A_z|_{V_{d_x}})\ge d_x+b
                                 \text{ for every }z,x\}.             \tag{3}
$$
Indeed, the $w_i$ are independent as vectors with probability at least $1-n2^{-7p/8}$ because each block has at most $p/8$ selected sites. Conditional on such images the matrix for any $z,x$ is uniform of size $n$ by $d_x+k$. Its first $d_x+b$ columns have full rank except with probability at most $2^{d_x+b-n}\le2^{-D+b}$. This suffices for the union bound. The event (3) uses only maps.

For the high probability event $\mathcal U$ on the site maps defined in (7) below, we claim uniformly in each present level $x$ that
$$
          \mathbb E\left[\mathbf1_{\mathcal G\cap\mathcal U}
                     \exp\left(\sigma\sum_l h_{l,x}\right)\right]\le1+o(1),  \tag{4}
$$
where this expectation includes maps, domains and differences. Because of dependence through $Y$, we prove the estimate in several steps.

## Exposing the domains last

First expose $Y$. Before seeing the domains, the $Y_i$ are independent. Each atom has probability at most $2^{-d_0}$ since this bound holds in every domain. Moreover, conditional on $Y$, the domains remain independent. For $i\in J$ the law of $H_{i,d_0}$ is uniform among subspaces of the specified dimension containing $Y_i$. This follows because the likelihood of $Y_i$ is exactly $2^{-d_0}$ on each such domain. Other domains keep their original laws. The maps are still unexposed.

Now also expose all maps. On $\mathcal G$, at any site $l$ with
$$
                 \operatorname{rank}(T U_l)\ge g/4,                   \tag{5}
$$
the conditional probability that $h_{l,x}\ge n^{-5}$ is at most $2^{-bg/16}$ for large $n$. Here is a proof. Write $A=A_{z(l)}|_{V_{d_x}}$, $H=H_{l,d_x}$ and $S=\operatorname{im}(TU_l)$. Write $P$ for the prescribed space in $H$, namely the span of $Y_l$ if $l\in J$ and $d_x=d_0$, and zero otherwise. Then $\dim P\le1$. The fraction $h_{l,x}$ equals $2^{-j}$ for
$$
                 j=\dim S-\dim(S\cap AH).
$$
If $h_{l,x}\ge n^{-5}$ then $S\cap AH$ is a subspace of $S$ of codimension at most $L=\lceil5\log_2 n\rceil$. There are at most $2^{gL}$ possibilities by describing such a subspace by $L$ forms on $S$, allowing redundant zeros.

For each possibility take $m=\lfloor g/8\rfloor$ of its vectors independent modulo $AP$, possible by (5) and $g/\ln n\to\infty$. Each vector has at most $2^{k-b}$ lifts through $A$ by (3). For any selection of lifts they are independent modulo $P$. The probability that a uniform $H$ containing $P$ contains all these lifts is at most $2^{-km}$, by taking the ratio of counts of independent $m$-tuples in the quotient spaces of dimensions $d_x-\dim P$ and $d_x+k-\dim P$. This probability is zero when the smaller dimension is below $m$. Summing gives
$$
              2^{gL-bm}.
$$
Since $b/\ln n\to\infty$ this is at most $2^{-bg/16}$ for large $n.

For fixed $x$, conditional on $Y$ and the maps, the $h_{l,x}$ are independent over sites. Let $B_1$ count sites failing (5). On $\mathcal G$ the conditional expectation in (4) is at most
$$
          e^{\sigma B_1}\big(e^{\sigma n^{-5}}+e^\sigma 2^{-bg/16}\big)^Q
                         =(1+o(1)) e^{\sigma B_1}                        \tag{6}
$$
since $bg/D\to\infty$ and $D/\ln n\to\infty$.

## Controlling the remaining exponential moment

We use the elementary estimate that a uniform binary $a$ by $c$ matrix has rank at most $j$ with probability at most $2^{-(a-j)(c-j)+j}$ for $0\le j\le\min(a,c)$. Indeed count the possible containing $j$-spaces of the columns using ordered bases, and multiply by the probability of containment.

With probability tending to one the site maps have the following property $\mathcal U$. In any one block, for any $1\le u\le\lfloor p/g\rfloor$ distinct sites $l$ and any subspaces $P_l\le\mathbb F_2^g$ of dimension $h=\lfloor g/2\rfloor$, we have
$$
                  \dim\sum_l U_l P_l\ge u g/16.                    \tag{7}
$$
Indeed, the $uh$ basis images for fixed choices are independent uniform vectors in dimension $p$. With $j=\lfloor ug/16\rfloor$, the base-two logarithm of the probability of rank less than $ug/16$ is at most $-(p-j)(uh-j)+j\le-0.39pug$ for large $n$, since $(1-1/16)(1/2-1/16)>0.40$. There are at most $Q^u 2^{u h(g-h+1)}$ choices by counting bases. The logarithm to base two of the number of choices is at most $0.26pug$ for large $n$. The union bound over sizes and blocks proves (7).

Both events are determined by the maps alone. In (6) retain only the indicator of $\mathcal U$ in the upper bound. Thus we need to show
$$
                      \mathbb E[\mathbf1_{\mathcal U} e^{\sigma B_1}]\le 1+o(1).
                                                                    \tag{8}
$$

For (8) use a different order of exposure, with no conditioning on $\mathcal G$. Expose $Y$ and the site maps, leaving the $D_z$ independent. With probability $1-2^{-\Omega(n^2)}$ the sum of the ranks of the lists $(Y_i:z(i)=z)$, over target blocks, is at least $n/2$. Indeed each new vector in a block has conditional probability at most $2^{p-d_0}$ of lying in the previous span. Use the bound on atoms above and sum over at most $2^n$ choices of dependent positions. Failure costs $o(1)$ in (8) even with $e^{\sigma Q}$ since $D=o(n)$.

In the satisfactory case select $m=\lfloor n/2\rfloor$ rows, independent within each target block. On those rows $T$ is a uniform random $m$ by $Q$ matrix. This follows by independence of the block maps and the independent linear forms on each map's output. In particular these row restrictions on the different input summands $W_z$ are independent. In fact the full restrictions $T|_{W_z}$ are also conditionally independent, as each uses only columns indexed by its own summand in the maps $D_{z(i)}$.

Let $B_z'$ count the sites failing (5) in one input block $z$. If $B_z'\ge u$ for $1\le u\le p$, set $v=\min(u,\lfloor p/g\rfloor)$. Then at each of $v$ such sites the kernel of $T U_l$ contains an $h$-space $P_l$. On $\mathcal U$ the uniform row restriction of $T$ must annihilate a space of dimension at least $vg/16$ by (7). Thus, conditional on the exposed data,
$$
  \Pr(B_z'\ge u)\le Q^v2^{v h(g-h+1)}\,2^{-mvg/16}
             \le 2^{-c n\min(ug,p)}
$$
for an absolute $c>0$ and all sufficiently large $n$, since $g=o(n)$ and $vg\ge\min(ug,p)/2$. The last bound is at most $2^{-cnu}$. Consequently the conditional moment in (8) on the satisfactory data is at most
$$
                \left(1+\sum_{u=1}^p e^{\sigma u}2^{-cnu}\right)^r=1+o(1),
$$
using $\sigma=O(D)=o(n)$. This proves (8).

## Conclusion

By (2), convexity and (4), the expected second moment ratio times the indicator of $\mathcal G\cap\mathcal U$ is at most $1+o(1)$. The ratio is at least one, so its excess above one on this event has expectation $o(1)$. Chebyshev's inequality gives $Z\ge\mathbb E_c Z/2$ with probability tending to one.

For a winner within a selected group, ignore its own target. Its remaining $n-1$ fair comparisons give probability at most $2^{1-D_0}$ of any such relaxed winner in the group by summing over vertices. These tests involve only bits between selected groups. Conditional on the maps and domains they are independent of the external tests. The expected number of assignments counted by $Z$ having such a winner is at most $n2^{1-D_0}\mathbb E_c Z=o(\mathbb E_c Z)$. Markov's inequality and the preceding bound therefore give an assignment with no winner at all with probability tending to one, as claimed.

## Other necessary scales

If the probability of success is bounded away from zero, then
$$
     \frac{ng}{D}=O(p),\qquad \frac{pg}{D}=O(k+\ln n),\qquad
     \frac Dg=\Omega(n^{1/3}),\qquad p=O((D/g)^2).
$$
Indeed, the first rank test in the block note gives the first restriction by passing to subsequences. The second test then gives $\min(pg/D,\sqrt{pg})=O(k+\ln n)$. The right side is $o(D)$ since $kg=O(D)$ and $g\to\infty$. Hence eventually $pg<D^2$, and the minimum is $pg/D$. Thus $n(g/D)^2=O(D/g+\ln n)$, which forces $D/g=\Omega(n^{1/3})$. Using this in $p=O((D/g)(k+\ln n))$ gives the last bound.

## Exact checks

The [program](projection.py) and [output](projection.txt) test 196 conditional laws of the domain, 13,472 bounds for lifts, 13,600 fractions of eligible labels, 256 uniform row restriction laws across 65,536 combinations of row lists and map pairs, and 64 rank estimates across 142,602 matrices. Use Python 3.10 or later with assertions enabled. These finite checks are independent of the asymptotic proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
