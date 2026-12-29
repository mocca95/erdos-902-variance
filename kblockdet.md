# A restriction on the block construction with fixed linear maps

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

This addendum to the [random block obstruction](kblock.md) concerns the model based on [Korsky's construction](https://hexagonmath.org/pdf/2612.10986v2#page=1). We allow **arbitrary fixed maps and subspaces**, chosen before sampling the games. We retain the random bits between groups and the auxiliary game assumptions. The result concerns this family of distributions only.

## Statement

Keep the parameters, level sizes and games of the [block note](kblock.md), with arbitrary linear maps $U_i,D_z$ and arbitrary $d$-dimensional spaces $H_{i,d}\le V_d$ fixed in advance. Assume additionally that $N_0\ge 2^{D/2}$, so that each site and local label has many copies of its level-zero group.

In particular $Q=rp$ is between $32n$ and $Cn$, $\ln n=o(g)$, $g\le p=o(n)$, $\ln n=o(D)$, $D=o(n)$ and $k=o(n)$. We use $n$ fixed sites $J$ distributed as evenly as possible among the blocks. At each we choose a nonzero local label, so that the sum of local ranks is $n$.

**Theorem.** The probability of $S_n$ tends to zero if either
$$
                         pD=o(ng),                                    \tag{1}
$$
or
$$
                   r(k+1)=o(g).                                      \tag{2}
$$
In particular this holds under the budget assumptions
$$
                 g=\Omega(n/D),\qquad kg=O(D),\qquad D=o(n^{3/5}).    \tag{3}
$$
Indeed, on any subsequence one may pass to a further subsequence where (1) holds or $pD\ge a n g$ for a constant $a>0$. In the second case
$$
      \frac{r(k+1)}{g}
       =O\left(\frac{D}{g^2}\left(\frac Dg+1\right)\right)
       =O\left(\frac{D^5}{n^3}+\frac{D^3}{n^2}\right)=o(1).
$$
The choices $p=D=g^2$, $r=k=g$ with $g=32\lceil n^{1/3}\rceil$ in Korsky's construction do not satisfy either failure condition.

The proof varies the copies of the target groups and uses the zero vertex in each chosen group. Disjoint linear relations spread over a positive fraction of the $n$ sites control the correlations between different choices. We need a large rank loss only at a fixed number of initial levels.

## Choosing the local labels

Write $a_i=U_i\ell_i$ for the target label at site $i\in J$, lying in the summand $W_{z(i)}$. For a candidate in block $z$ the left-hand side of its system of equations has the form
$$
                   A_z u=(u\cdot D_z a_i)_{i\in J}.
$$
Every set $S\subseteq J$ with $\sum_{i\in S}a_i=0$ gives a row relation with exactly that support for every $A_z$, on every domain.

Fix a positive integer $X$, to be taken large in terms of $C$. We first specify allowed local subspaces of dimension at least $g/2$ at each selected site. In case (1) take the full spaces. In case (2) put $t=\lfloor g/(2r)\rfloor$, so $t-k\to\infty$. Let $D_*=\max_{x\le X}D_x=O_X(D)$ and, in each block $z$, take an arbitrary $t$-dimensional subspace $L_z\le V_{n-D_*}$. This is possible since $t\le g=o(n)$. At each selected site $i$ impose the homogeneous equations
$$
                         D_z U_i\ell_i\perp L_z
                       \qquad(1\le z\le r).
$$
There are at most $rt\le g/2$ equations per site. This gives the required local spaces. Every $A_z$ vanishes on $L_z$ and thus has kernel of dimension at least $t-k$ on each candidate domain in its block at levels $x\le X$. Indeed $L_z\subseteq V_{d_x}$ and $H_{j,d_x}$ has codimension $k$ there.

In both cases reserve $\lfloor n/2\rfloor$ of the sites of $J$ for free choices. Within each block, while at least
$$
                       m=\lfloor 2p/g\rfloor+1
$$
unreserved and unused sites remain, take any $m$ of them. The sum of their maps $U_i$ on the direct sum of the allowed local subspaces has a nonzero kernel vector, as the domain has dimension greater than $p$. On the support of this vector choose its nonzero components as the local labels. Mark only those sites as used. Sites on which the component vanishes remain available for the next step.

Thus the chosen supports are disjoint, have size at most $m\le 3p/g$, and cover at least $n/2-rm\ge n/3$ sites for large $n$, since $rm\le3Cn/g=o(n)$. Their number is at least $ng/(9p)$. In particular, if $T\subseteq J$ has size less than $n/8$, at least
$$
                          ng/(20p)                                   \tag{4}
$$
of the supports meet $J\setminus T$.

In case (1), the disjoint row relations bound all ranks by $n-ng/(9p)$, and $ng/p$ dominates every $D_x$ for $x\le X$. Combining this with the kernel argument in case (2), we obtain in either case a deterministic $b_n\to\infty$ with
$$
      \operatorname{rank}(A_{z(j)}|_{H_{j,d_x}})\le d_x-b_n
              \qquad (1\le j\le Q,\ 0\le x\le X).                    \tag{5}
$$
This holds for every completion of the labels in their allowed subspaces.

Fill the remaining unreserved sites with arbitrary allowed nonzero labels. The reserved sites can be filled from the allowed nonzero labels so that no vertex of $E$ wins, with probability tending to one over the $E$ forms. Indeed two independent uniform fillings differ in a number of places tending to infinity in probability. For one filling the chance of no $E$ winner is $(1-2^{-n})^{|E|}$, bounded below by a positive constant. For two filling choices at distance $v$ multiply the square of this probability by
$$
               \left(\frac{1-2^{1-n}+2^{-n-v}}{(1-2^{-n})^2}\right)^{|E|}.
$$
This is bounded and tends to one as $v\to\infty$, since $|E|\le C2^n$. Thus the number of successful fillings has second moment asymptotic to the square of its mean. Fix one using just the $E$ forms. As their games depend only on the site and local label at level zero, every choice of groups with these labels still excludes $E$.

## Varying the copies

Condition on the forms in $E$ and on the chosen labels. At each chosen site and local label take $L=2^{\lfloor D/2\rfloor}$ level-zero groups as possible targets. Call their union of $nL$ groups the pool. An assignment picks one of these $L$ copies independently at each site and uses its zero vertex.

Consider any group $j$ outside the pool at level $x$, and write $R_j$ for $A_z$ restricted to the group's domain in its block $z$. For a fixed assignment this group contains a winner with probability
$$
                   q_j=2^{\operatorname{rank}R_j-n}
                   \le 2^{-D_x-b_n\mathbf1_{x\le X}}.
$$
Indeed its system is $R_j u=c$, with $c$ the vector of independent fair bits against the selected groups. The events of supplying a winner are independent over groups outside the pool, since the group pairs used by different outside groups are disjoint. By the level size bound (4) of the block note,
$$
     \lambda=2\sum_{j\,\mathrm{outside}}q_j
                 \le 2CnD(2^{1-b_n}+2^{-X}).                         \tag{6}
$$

For two assignments let $T$ be the set of sites choosing the same copy. Let $q'_j$ be the probability that the outside group $j$ supplies a winner for each assignment, possibly different vertices. Always $q'_j\le q_j$. When $|T|<n/8$, (4) gives
$$
                       q'_j\le q_j 2^{-ng/(20p)}.                     \tag{7}
$$
To see this expose all entries of the first vector of bits. For each of the disjoint supports meeting $J\setminus T$, the second vector must have even parity on the support. Each parity involves at least one fresh fair bit, and they use disjoint sets of fresh bits. This gives (7) for every first vector admitting a winner.

Let $Z$ count assignments with no outside winner. Its expectation is positive. Averaging over two independent uniform assignments gives
$$
 \frac{\mathbb E Z^2}{(\mathbb E Z)^2}
     =\mathbb E_{\rm pairs}\prod_{j\,\mathrm{outside}}
                   \frac{1-2q_j+q'_j}{(1-q_j)^2}
     \le\mathbb E_{\rm pairs}\exp\left(2\sum_{j\,\mathrm{outside}}q'_j\right)
$$
since $q_j\le2^{-D}$ gives $(1-q_j)^2\ge1/2$ for all sufficiently large $n$. On pairs with $|T|<n/8$ the exponential is at most $\exp(\lambda 2^{-ng/(20p)})=1+o(1)$ as $ng/p\ge g$ and $\ln n=o(g)$. Other pairs contribute at most
$$
                        2^n L^{-n/8} e^\lambda=o(1).
$$
Indeed each prescribed set of $\lceil n/8\rceil$ coincidences costs $L^{-\lceil n/8\rceil}$. Choose $X$ fixed large enough in (6) that eventually $\lambda\le (\ln 2)nD/64$, whereas $\ln L\sim (\ln 2)D/2$. Consequently with probability tending to one there is an assignment without an outside winner.

Select such an assignment using only the already exposed variables. The bits between groups of the pool remain unexposed. For each group in the pool, even ignoring the game against its own target if selected, the probability of a winner is at most $2^{1-D_0}$ by a union bound over the $2^{d_0}$ vertices and at least $n-1$ fair comparisons. The sum is at most $nL2^{1-D_0}=o(1)$ since $D_0\ge D$. Independently, the expected number of winners in $B$ is $o(1)$ for this assignment by the uniform hypothesis on the selected sites. This proves the theorem.

## Finite checks

Run `python3 kblockdet.py` with Python 3.10 or later for [the program](kblockdet.py) and [the expected output](kblockdet.txt). In 6,752 tests of the conditional parity bound there are 3,690 equalities. Counting outcomes of all fair bits for two outside groups and two copies at each of three sites gives 16 second moment ratios, ranging from $32/27$ to $7/4$. The program reproduces them by summing over the sites where the copies differ. These examples do not enter the asymptotic proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
