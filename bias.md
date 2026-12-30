# Necessary bias and label size in the block construction

Tony Montero Canete · 30 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament has property $S_n$ if every set of $n$ vertices has a common predecessor, called a witness. In the [block model](kblock.md#model) with the auxiliary games below, a probability of success bounded away from zero forces
$$
                  \delta D=\Omega(1),\qquad
                  g\ge (2-o(1))\delta n.
$$
In particular the condition $g=\Omega(n/D)$ in the [common directions argument](kblockcover.md) follows from the games themselves. The two tests use targets in different auxiliary parts. The first leaves too few groups able to beat targets in $B$. The second uses targets in $E$ whose linear conditions exclude every site.

This is a restriction on a family of random tournament constructions. It holds for arbitrary maps and domains chosen before drawing the games, and gives no general lower bound for the minimum order of an $S_n$ tournament.

## Model and statement

Use the main part $A$ of the [fixed-map note](kblockdet.md). For clarity, $Q=rp$ sites are divided into $r$ blocks of $p$ sites, with
$$
 n\le Q\le Cn,\qquad \ln n=o(g),\quad g\le p=o(n),\qquad
 \ln n=o(D),\quad D=o(n),\qquad 0\le k=o(n).
$$
Here $C$ is fixed. Each site $i$ has a linear map $U_i$ from $g$ bits to the binary $p$-space of its block $z(i)$. Let $W$ be the direct sum of these block spaces. Each block has a linear map $D_z:W\to\mathbb F_2^{n+k}$. At level $x=0,\ldots,s$, with $s=O(n)$, the groups at site $i$ are copies of a $d_x$-dimensional subspace $H_{i,d_x}$ on the first $d_x+k$ coordinates, where $d_x=n-D_x$, $D\le D_x\le n$. For each fixed $X$, eventually $s\ge X$ and $\max_{x\le X}D_x\le C_XD$ for a constant $C_X$. Each site has $N_x$ groups per local label $\ell\in\mathbb F_2^g$ at this level, with
$$
       N_0\ge 2^{D/2},\qquad |A_x|=Q2^gN_x2^{d_x}\le CnD2^{n-x}.
$$
Group $j$ has label $w_j=U_{i_j}\ell_j$ and block $z_j=z(i_j)$. For different groups $j,l$, vertex $u$ in $j$ beats vertex $y$ in $l$ exactly when
$$
             u\cdot D_{z_j}w_l+y\cdot D_{z_l}w_j=c_{jl}.
$$
The bits for distinct unordered group pairs are independent and fair, with $c_{lj}=1-c_{jl}$. Within groups the games are arbitrary.

Use the auxiliary game rules of [Korsky, §3.2](https://hexagonmath.org/pdf/2612.10986v2#page=6), allowing the following parameters. Every auxiliary vertex has one common outcome against all vertices of a given group. All choices of coins and forms are independent except for the sharing specified here.

* Each $B_z$ and $E$ has $2^n$ vertices. Games within $B=\bigcup_z B_z$ and within $E$ are fair. A $B$ vertex beats an $E$ vertex with probability $2^{-1+1/4}$.
* A vertex of $B_z$ beats a group with probability $2^{-1+\omega}$ in block $z$ and $1-2^{-1+\delta}$ outside that block, with fresh coins for all vertex-group pairs.
* Each $v\in E$ uses one uniform linear form $f_{v,i}$ on the local label space at each site $i$. It beats group $j$ if $f_{v,i_j}(\ell_j)=0$ or if an extra coin for $(v,j)$ succeeds. The extra coins have probability zero at level zero. At other levels any probabilities are allowed, including Korsky's $2^{x/(4g)}-1$ for $0\le x\le g$.

Put $m=\lceil n/r\rceil$, the maximum occupancy of a block in an evenly distributed list of $n$ distinct sites. Suppose
$$
 0\le \omega,\delta\le1,\qquad \ln n=o(\delta n),\qquad
                 \omega m\le\delta n/2.                              \tag{1}
$$

**Theorem.** For some $c>0$ depending only on the level bounds, the probability of $S_n$ tends to zero if $\delta D\le c$. It also tends to zero if, for any fixed $\epsilon>0$,
$$
                       g\le(2-\epsilon)\delta n.                     \tag{2}
$$
Both assertions apply along subsequences, uniformly in the chosen maps and domains. Thus on every subsequence on which the probability stays bounded away from zero, $\delta D=\Omega(1)$ and $\liminf g/(\delta n)\ge2$.

**Corollary.** In this model, if $kg=O(D)$ and $D=o(n^{2/3})$, then the probability of $S_n$ tends to zero.

Indeed, if the probability stays positive and bounded below on some subsequence, the theorem gives $g=\Omega(n/D)$ there. The expected number of $B$ witnesses for a target at each of $n$ evenly distributed sites is at most
$$
              r2^{\omega m-\delta(n-m)}=o(1),
$$
using $2-2^\delta\le2^{-\delta}$ and $m\le p=o(n)$. This verifies the auxiliary hypothesis of the [common directions theorem](kblockcover.md#setting-and-result), which gives a contradiction. Its proof and the [copy argument](kblockdet.md#varying-the-copies) used there require the lower bound on $Q$ only to provide $n$ distinct evenly distributed target sites, so $Q\ge n$ suffices here. The budget $kg=O(D)$ is still an assumption of this corollary.

For comparison, Korsky takes $g=32\lceil n^{1/3}\rceil$, $D=p=g^2$, $r=k=g$, $\delta=32/p$ and $\omega=1/g$. Then $\delta D=32$ and $g/(\delta n)=g^3/(32n)\ge1024$.

## An estimate for auxiliary witnesses

Fix $b$ targets in $B$, $e$ in $E$ and $a=n-b-e$ level-zero targets in distinct groups of $A$ at different sites, at most $m$ in any block. Provided the choices leave the relevant games of $B$ candidates unexposed, the expected number of witnesses in $B$ is at most
$$
                 r2^{\omega m-\delta(a-m)+e/4}.                      \tag{3}
$$
Indeed, a vertex in $B$ outside the target set faces $b$ fair games, $e$ games with advantage $1/4$ in the exponent, and $a$ games against groups. For the latter, each outside-block comparison has probability at most $2^{-1-\delta}$, since $2^\delta+2^{-\delta}\ge2$. Summing over the blocks gives (3). We check the exposure separately for each test.

## Targets in $B$ force a minimum bias

Fix $X$ so large that $4C2^{-X}<(\ln 2)/32$. Write $D_*=\max_{x\le X}D_x$ and take $c=1/(2C_X)$. Assuming $\delta D\le c$, choose
$$
                  b=2D_*,\qquad e=0,\qquad a=n-b.
$$
Thus $a\sim n$, $b\to\infty$ and $\delta b\le1$. Fix any $b$ distinct vertices in $B$ as targets, and choose $a$ level-zero target sites $J$ from the evenly distributed $n$ sites.

We first choose nonzero local labels at these sites to obtain many disjoint relations, as in the [fixed-map argument](kblockdet.md#choosing-the-local-labels). Within a block take $h=\lfloor p/g\rfloor+1$ unused sites whenever possible. The sum of their maps $U_i$ on the direct sum of the local spaces has a nonzero kernel vector since $hg>p$. Fix its nonzero components as the local labels at the corresponding sites. Mark only these sites used. This gives a support $S$ with $\sum_{i\in S}U_i\ell_i=0$. Repeat and then fill all unused positions arbitrarily with nonzero labels. At most $r(h-1)\le Q/g=o(n)$ positions lie outside the disjoint supports. For every $T\subseteq J$ with $|T|<n/4$, at least
$$
                          u_n=ng/(4p)                                \tag{4}
$$
supports meet $J\setminus T$ for large $n$. Indeed they cover at least $n/2$ positions there, and $h\le2p/g$.

An assignment chooses one of $L=2^{\lfloor D/2\rfloor}$ level-zero copies per site with the specified label and uses its zero vertex. For a group $j$ at level $x>X$, let $R_j$ be the linear map on its domain given by
$$
                  R_j u=(u\cdot D_{z_j}U_i\ell_i)_{i\in J}.
$$
For each fixed assignment the chance that $j$ supplies a witness against the $A$ targets alone is
$$
      q_j=2^{\operatorname{rank}R_j-a}\le\min\{2^{d_x-a},2^{-u_n}\}.
$$
The right-hand side of its system consists of $a$ independent fair bits. The second bound uses the independent row relations in (4) with $T$ empty.

Now expose the comparisons between all groups and the $b$ targets in $B$. Call a group active if it beats all of them. These indicators $I_j$ are independent between groups, with means at most $2^{-b+\delta b}$. This follows also for groups in the same block as a target since $1-2^{-1+\omega}\le1/2$. The expected number of active groups at levels $x\le X$ is at most
$$
       \sum_{x\le X} CnD2^{D_x-x}2^{-b+\delta b}
                    \le 4CnD2^{-D_*}=o(1).
$$
Thus with high probability every such group, including every possible target group, already loses to a target in $B$.

For the other levels define $\Lambda=2\sum_{j:\,x_j>X}I_jq_j$. The level sizes give
$$
 \mathbb E\Lambda
     \le 2\sum_{x>X}|A_x|2^{-a-b+\delta b}
     \le 4CnD2^{-X},\qquad
 \operatorname{Var}\Lambda\le 2\mathbb E\Lambda,
$$
the variance bound following from independence and $q_j\le1$. By Chebyshev, with high probability $\Lambda\le (\ln 2)nD/16$. Condition on such a realization with no initial active group. The same active set now applies to every assignment.

Let $Z$ count assignments with no witness in any active group. For two assignments let $T$ be the sites where they choose the same copy. For an active group $j$, let $q'_j$ be the chance of supplying a witness for each assignment, possibly different vertices. Always $q'_j\le q_j$. If $|T|<n/4$, then
$$
                            q'_j\le q_j2^{-u_n}.
$$
In fact, after exposing the first assignment's vector of bits, each support in (4) requires an even parity in the second vector involving at least one fresh fair bit. These tests use disjoint sets of fresh bits.

The trials at different active groups use disjoint group pairs. Since $q_j\le 2^{-u_n}=o(1)$, the mean of $Z$ is positive, and averaging over two independent uniform assignments gives
$$
 \frac{\mathbb E Z^2}{(\mathbb E Z)^2}
  =\mathbb E_{\rm pairs}\prod_{j:\,I_j=1}\frac{1-2q_j+q'_j}{(1-q_j)^2}
  \le \exp(\Lambda 2^{-u_n})+2^a L^{-n/4}\exp(\Lambda)=1+o(1).
$$
Here $(1-q_j)^{-2}\le2$ eventually. Prescribing at least $n/4$ coincidences costs at most $L^{-n/4}$ for any fixed set of that size. The first term tends to one since $u_n\ge g/4$ eventually. The second tends to zero since $\ln L\sim (\ln2)D/2$.

Choose a successful assignment using only the preceding exposures, possible with high probability by the second moment bound. Every $B$ candidate outside the target set still has all its required games unexposed, so (3) is $o(1)$ by (1) and $a\sim n$. No games of $E$ have been used. For each $E$ candidate, its forms at the $a$ distinct sites are independent and each must vanish on a specified nonzero local label. The candidate must also beat all $b$ targets in $B$. Thus the expected number of $E$ witnesses is
$$
              2^n2^{-a}(1-2^{-1+1/4})^b=(2-2^{1/4})^b=o(1).
$$
This concludes the first test.

## Targets in $E$ force long labels

Assume (2) and fix $e=g+\lceil3\log_2 n\rceil$ distinct targets in $E$, with $b=0$ and $a=n-e\sim n$. For a group at site $i$ to beat these targets, its local label must make all $e$ of their forms at that site equal to one. The zero label cannot do so. The chance that any site admits any such label is at most
$$
                        Q(2^g-1)2^{-e}=o(1).
$$
This excludes all levels at once, independently of the extra coins.

At $a$ distinct sites taken from the evenly distributed list choose one level-zero group per nonzero local label as a possible target, always using its zero vertex. Vary the local label independently across sites. The forms just tested belong to the targets in $E$. All forms of the other $E$ vertices and their games against those targets remain fresh.

Let $Y$ count lists of labels for which there is no witness in $E$. For any one list each of the $M=2^n-e$ candidates beats the $a$ groups and the $e$ auxiliary targets with probability $2^{-n}$. The trials are independent across candidates. Two lists differing at $v$ sites both admit a given candidate with probability $2^{-n-v}$, because distinct nonzero binary labels at one site are linearly independent and the $e$ auxiliary games are shared. Consequently
$$
 \frac{\mathbb E Y^2}{(\mathbb E Y)^2}
   =\mathbb E_{\rm pairs}
         \left(\frac{1-2^{1-n}+2^{-n-v}}{(1-2^{-n})^2}\right)^M
   =1+o(1).
$$
Indeed the integrand lies between one and $\exp(4\cdot2^{-v})$, and for two independent uniform lists $v\to\infty$ in probability. We can choose a list avoiding all $E$ witnesses with high probability, using only the forms and games internal to $E$.

The games of $B$ are untouched. By (1), (2) and $e+m=o(n)$ the exponent in (3) is at most
$$
         -\delta n/2+\delta(e+m)+e/4
                      \le (-\epsilon/4+o(1))\delta n.
$$
Since $\ln n=o(\delta n)$, the expectation in (3) tends to zero. This proves the second assertion.

## Finite checks

Run `python3 bias.py` with Python 3.10 or later for the [exact checks](bias.py) and [output](bias.txt). For two groups and two targets in $B$, the program enumerates 16 auxiliary outcomes and 4,096 fair bit tables. It checks the mean and variance of $\Lambda$ and all four conditional second moment ratios. It also checks that sharing the auxiliary outcomes affects even pairs that change every copy. The second test enumerates three small systems of target forms and 65,536 pairs of candidate tables, checking the second moment against 729 pairs of label lists. These finite examples check the probability calculations only.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
