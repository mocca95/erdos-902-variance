# A rank obstruction in the random block construction for Schütte tournaments

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament on at least $n$ vertices has property $S_n$ if every $n$ distinct vertices have a common predecessor. Samuel Korsky's [preprint, version 2](https://hexagonmath.org/pdf/2612.10986v2#page=1) proves an upper bound $O(n^{5/3}2^n)$ for the minimum order. Here we consider changing the parameters of the random construction underlying its Lemma 2.2. We show that below a certain scale injectivity fails at the dimensions used by the candidates and, with the specified games and level sizes, the tournament itself fails with high probability.

The scope is limited to the sampling model below. In particular we do not rule out specially chosen maps, other ways of counting the systems of equations, or other constructions. We make no assertion about the sharper estimate suggested in the final remark of the preprint.

## Parameters and statement

All linear spaces are binary. There are $Q=rp$ sites in $r$ blocks of $p$ sites each. Use $g$ bits per local label, dimension loss of order $D$ at level zero, and $k$ extra coordinates for varying the domain within a block. Thus we allow separate parameters for quantities set equal in the preprint. Suppose, with $C$ an absolute constant,
$$
 32n\le Q\le Cn,\qquad \ln n=o(g),\qquad g\le p=o(n),\qquad
 \ln n=o(D),\quad D=o(n),\quad 0\le k=o(n).
$$

**Theorem.** Under the model below the probability of $S_n$ tends to zero if either
$$
 \frac{pD}{ng}\longrightarrow0,                                      \tag{1}
$$
or, for a constant $a>0$,
$$
 pD\ge a n g,\qquad
 k+\ln n=o\big(\min\{pg/D,\sqrt{pg}\}\big).                       \tag{2}
$$
In either case, with probability tending to one over the maps, a single choice of local labels makes the main linear systems deficient simultaneously in every block for any fixed number of initial levels. There is one nonzero local label per selected site, so the sum of the local ranks is exactly $n$. The hypothesis on this sum in Korsky's original Lemma 2.2 applies to this list only if $D_x\ge 3p/2$. We study the systems used by the tournament even when the lemma's hypothesis is absent.

In particular suppose
$$
        g=\Omega(n/D),\qquad kg=O(D),\qquad D=o(n^{2/3}).             \tag{3}
$$
Then the same conclusion holds. Here $kg$ is the per-site correction budget in the recording method of Korsky's Lemma 2.1, and $g$ of order at least $n/D$ allows the local labels to accommodate the thresholds for repeated groups and auxiliary targets in that proof. These are hypotheses on the parameter choice. We do not claim that every successful counting argument needs those budgets.

Indeed every subsequence has a further subsequence on which (1) holds or $pD\ge a n g$. In the latter case
$$
 pg/D=\Omega(n^3/D^4),\qquad \sqrt{pg}=\Omega(n^{3/2}/D^{3/2}),
 \qquad k=O(D^2/n).
$$
These imply (2), and the subsequence criterion proves the assertion.

For comparison, in Korsky's original scales $r=k=g$, $p=D=g^2$, $D_x=\min\{4(x+1)p,n\}$ and $g=32\lceil n^{1/3}\rceil$. Then $pD/(ng)=g^3/n\ge32768$ and $\min(pg/D,\sqrt{pg})=k$. Neither failure hypothesis holds there.

## Model

Fix the parameters in advance. Write $W=\bigoplus_{z=1}^r W_z$, with $W_z=\mathbb F_2^p$, and $V=\mathbb F_2^{n+k}$. Write $V_d$ for the subspace on the first $d+k$ coordinates. For each site $i$ and each block $z$, use independent uniform linear maps
$$
 U_i:\mathbb F_2^g\to W_{z(i)},\qquad D_z:W\to V,
$$
where $z(i)$ is the block of $i$. For each $i,d$ take a $d$-dimensional subspace $H_{i,d}\le V_d$. These subspaces may be fixed, or random independently of the maps. No independence between the subspaces is needed.

At level $x=0,\ldots,s$, with $s=O(n)$, put $d_x=n-D_x$, $D\le D_x\le n$. For each fixed $X$, assume eventually $s\ge X$ and $D_x=O_X(D)$ for $0\le x\le X$. For each site $i$ and each local label $\ell\in\mathbb F_2^g$ put the same number $N_x$ of groups at level $x$, with $N_0\ge1$. Each such group $j$ has label $w_j=U_i\ell$ and one vertex for each $u\in H_{i,d_x}$. Assume
$$
                  Q2^g N_x2^{d_x}\le C nD 2^{n-x}.                  \tag{4}
$$
The level sizes in the preprint have this form, up to constants, with $D=p$ there.

Independently of all maps and subspaces, for each unordered pair of distinct groups take an independent fair bit $c_{jl}$ with $c_{lj}=1-c_{jl}$. A vertex $u$ of group $j$ beats vertex $y$ of group $l$ precisely when
$$
                u\cdot D_{z_j}w_l+y\cdot D_{z_l}w_j=c_{jl},           \tag{5}
$$
where $z_j,z_l$ are their blocks. All the bits for distinct group pairs are independent of the maps and subspaces. The orientations within groups are arbitrary.

We only need the following auxiliary games against level zero. Each auxiliary vertex has a common outcome on each group. All random choices for these rules are independent of the maps, subspaces and bits of (5).

* There are at most $C2^n$ vertices in $E$. Each uses independent uniform linear forms at the sites, independently of other vertices of $E$. It beats a level-zero group of site $i$ and local label $\ell$ exactly when its form at $i$ vanishes on $\ell$.
* For the other auxiliary vertices, denoted by $B$, fix in advance $n$ distinct sites $J$ distributed as evenly as possible across the blocks. For every choice of one level-zero group of nonzero local label at each of these sites, suppose the expected number of $B$ vertices beating all these groups is $o(1)$ uniformly, with these games independent of the $E$ forms.

For example, let each $B_z$ have at most $C2^n$ vertices, each winning independently per group with probability $2^{-1+\omega}$ in its own block, $1-2^{-1+\delta}$ outside, with $0\le\omega,\delta\le1$. Write $m_z$ for the number of selected sites in block $z$. The expectation is at most
$$
          C\sum_z 2^{\omega m_z-\delta(n-m_z)}
$$
since $2-2^\delta\le2^{-\delta}$. This suffices if $\delta n/\ln n\to\infty$ and $\omega\max m_z\le\delta n/2$, as $\max m_z\le p/32+1=o(n)$. This includes the corresponding probabilities and scales in Korsky's construction. The small expectation must be checked afresh if the parameters are changed.

## Choosing the target groups

Fix a positive integer $X$, eventually taken large in terms of $C$. At each site $i\in J$ we will take a nonzero $\ell_i$ and a predetermined group of level zero with this label. Denote the corresponding target labels by $a_i=U_i\ell_i$. For a prospective winner in block $z$, let
$$
            A_z u=(u\cdot D_z a_i)_{i\in J}.
$$
We will choose these labels before exposing any bits of (5), using just the maps and $E$ forms. Use a fixed rule for breaking ties. With probability tending to one, no vertex of $E$ beats all the chosen groups, and for some deterministic $b_n\to\infty$,
$$
 \operatorname{rank}(A_{z(i)}|_{H_{i,d_x}})\le d_x-b_n
             \qquad(1\le i\le Q,\ 0\le x\le X).                     \tag{6}
$$
The observation about the expectation for $B$ then excludes all remaining auxiliary winners with probability tending to one.

Here is the calculation for the $E$ forms used in both cases. For any fixed tuple of nonzero local labels the probability of no $E$ winner is
$P_E=(1-2^{-n})^{|E|}$, bounded below by a positive constant. For two tuples differing in $v$ positions, the joint probability divided by $P_E^2$ is
$$
       R(v)=\left(\frac{1-2^{1-n}+2^{-n-v}}{(1-2^{-n})^2}\right)^{|E|}.
                                                                    \tag{7}
$$
Indeed, distinct nonzero local labels are linearly independent in pairs. This ratio is bounded by an absolute constant and tends to one uniformly as $v\to\infty$.

### When the block width is small

Under (1), reserve $\lfloor n/2\rfloor$ of the sites of $J$ for free choices. Split the other sites within each block into disjoint sets of size $\lfloor p/g\rfloor+1$, dropping any remainder. The number of complete sets is at least
$$
           \frac{ng}{4p}-r=\Omega(ng/p),
$$
since $r\le Cn/p$ and $g\to\infty$. In each set the sum of the maps $U_i$ on the direct sum of the local spaces has a nonzero kernel vector. Choose its nonzero components as the local labels there, and any nonzero labels at positions with zero components. The chosen images admit a nontrivial dependence supported within the set. Thus the rank of the full list of $W$ labels is at most $n-\Omega(ng/p)$ for every filling of the other sites. This proves (6) since $ng/p$ dominates every $D_x$ for $x\le X$.

Fill all unassigned positions with arbitrary nonzero labels except for the reserved sites. Count successful fillings of those sites with no $E$ winner. Two uniform independent fillings differ in a number of positions tending to infinity in probability. By (7) the second moment divided by the square of the mean tends to one. Hence there is such a filling with probability tending to one.

### Forcing kernels in every block

Suppose (2) holds. Let $D_*=\max_{x\le X}D_x\le C_X D$ and $m=n-D_*+k$. Choose a small constant $c>0$ depending only on $a,C,C_X$ and put
$$
 t=\lfloor c\min(pg/D,\sqrt{pg})\rfloor,\qquad M=rt.
$$
We can and do require
$$
       M\le p/10,\qquad M(D_*+2t+1)\le ng/4.                         \tag{8}
$$
In fact $M\le c Cng/D\le c Cp/a$ in this case, and the second product is at most $C(c(C_X+1)+2c^2)ng$. Also $k+\ln n=o(t)$, $t=o(n)$ and $m\sim n$.

Count tuples consisting of a nonzero local label at each site of $J$ and one $t$-dimensional subspace $L_z\le V_{n-D_*}$ per block. Require the $n$ vectors $a_i$ to be linearly independent, require no $E$ winner, and impose $A_z L_z=0$ for every $z$. A successful tuple proves (6) with $b_n=t-k$, because $L_z\subseteq V_{d_x}$ and $H_{i,d_x}$ has codimension $k$ there.

Let $Z$ be the count. For fixed labels, independence of their $W$ images has probability $P_W=1-o(1)$, the same for every tuple. Indeed these images are independent draws, uniform within their blocks, and at most $p/8$ occur in any block for large $n$. The union bound for a linear dependence is at most $n2^{-7p/8}$. Conditional on independence, the $D_z$ impose $nrt$ independent fair tests. The mean is therefore the number of tuples times $P_W P_E 2^{-nrt}$.

For the second moment pick two independent uniform tuples, using primes for the second. Let $I$ be the dimension of intersection of the two spans in $W$, put $L=\sum_z\dim(L_z\cap L'_z)$, and let $G$ denote the event that the images are independent within each tuple. Then
$$
     \frac{\mathbb E Z^2}{(\mathbb E Z)^2}
        =P_W^{-2}\,\mathbb E[\mathbf1_G R(v)2^{IL}].                 \tag{9}
$$
For each block use a basis of the common span in $W$ extended separately to the two spans. On common basis elements, the required equations for $D_z$ save $\dim(L_z\cap L'_z)$ bits each. All other basis images are independent. This proves the formula.

For $0\le j\le M$ we have
$$
     \mathbb E[\mathbf1_G 2^{Ij}]
          \le (1+2^{j-g+1})^n(1+2^{j-3p/4})^{2n}.                   \tag{10}
$$
Condition first on the two local label lists. Each equal pair contributes one repeated image. After suppressing such repetitions all images are independent uniform draws in their respective blocks since different nonzero labels at a site are independent as vectors. Each exposed image has conditional probability at most $2^{-3p/4}$ of dependence on the earlier ones. On $G$, $I$ equals $2n$ minus the joint rank. It is the number of suppressed repetitions plus the number of dependent draws left. Multiplying the conditional moment bounds and then averaging over the independent coincidences, each of probability $1/(2^g-1)$, proves (10).

For $j\ge1$ we can use
$$
       \Pr(L=j)\le (t+1)^r 2^{-j(m-2t-1)}.                          \tag{11}
$$
Indeed, at one block an intersection of dimension at least $l$ supplies an ordered independent $l$-tuple in the first subspace that also belongs to the second. There are at most $2^{tl}$ choices and the probability for a given tuple is at most $2^{-l(m-t)}$ by taking ratios of counts of independent tuples. Multiply over blocks and sum over at most $(t+1)^r$ possible profiles. The displayed estimate allows one extra bit per dimension.

The variable $L$ is independent of the local labels and $U_i$. For $L=0$ the expectation in (9) contributes at most $1+o(1)$ by (7), since $v\to\infty$ in probability. For $L>0$ use the uniform constant bound on (7). We detail the remaining estimates. Here $r\log_2(t+1)=o(n)$ since $p\ge g$ and $\ln n=o(g)$, and the second factor in (10) tends uniformly to one by (8).
* For $1\le j\le g/2$ the first factor in (10) is also $1+o(1)$, and (11) sums to $o(1)$.
* For $g/2<j<g$ that factor is at most $3^n$, whereas the logarithm of (11) is $-\Omega(ng)$.
* For $j\ge g$ the base-two logarithm of the product of (10) and (11) is at most
$$
 j(D_*-k+2t+1)-ng+2n+o(n)\le -ng/2
$$
by (8). There are at most $M\le n$ summands for large $n$.

This gives a second moment ratio tending to one, as required for existence with probability tending to one.

## Varying the target vertices

A fixed number of initial levels in (6) suffices even though the higher levels could still have many expected winners. We use a second moment over the choice of the vertices inside the selected groups, adapting the [argument for the forest](cluster.md).

First record a property of the maps before making any target choices. For each level with groups, sample a batch of $m_0=\lfloor n/8\rfloor$ groups as follows. Choose distinct sites with counts as even as possible between blocks, randomizing the blocks assigned the larger count uniformly and then choosing the sites uniformly within each block. Draw a uniform local label independently at each chosen site and take a uniform one of its groups at this level. The expected batch average is the uniform group average for that level.

Call a batch good if for each $i\in J$ the linear forms
$$
              Y\mapsto Y\cdot D_{z(i)}w_j\quad (j\text{ in batch})
$$
are independent on $H_{i,d_0}$. With probability tending to one over the maps, the bad fraction at each level is at most $n^{-8}$. Indeed the probability of a zero local label is at most $m_0 2^{-g}$ for the whole batch. Otherwise the earlier bound for the $W$ images gives failure probability at most $n2^{-7p/8}$. Given independent images, for fixed $i$ the displayed forms are independent uniform draws in the dual of $H_{i,d_0}$. The further failure probability is at most $n2^{m_0-d_0}$ over the target sites. Use Markov's inequality and a union bound over levels. This property concerns the fixed sites $J$ and holds simultaneously with (6), without conditioning its proof on the chosen labels.

Fix all these satisfactory choices, still leaving the bits in (5) unexposed. Call a group external if it is not one of the $n$ selected groups. At level $x$ put
$$
       p_x^*=2^{-D_x-b_n\mathbf1_{x\le X}}.
$$
For an external group $j$ at that level write $R_j=A_{z_j}|_{H_{i,d_x}}$ with $i$ the site of $j$. For each fixed target assignment $y=(y_i)_{i\in J}$ the probability of some winner in $j$ is
$$
                       p_j=2^{\operatorname{rank} R_j-n}\le p_x^*.
$$
Indeed (5) specifies a system with independent fair constant terms, and the probability of membership in its image is as given. The joint probability for assignments $y,y'$ equals $p_j G_j(Y)$, where $Y_i=y_i+y'_i$ and
$$
           G_j(Y)=\mathbf1\big[(Y_i\cdot D_{z(i)} w_j)_{i\in J}
                                       \in\operatorname{im}R_j\big].
$$
Use the same definition of $G_j$ for selected groups for purposes of averaging.

Let $Z_0$ count assignments with no external winner. The trials in external groups involve disjoint sets of fair bits. Thus $\mathbb E Z_0>0$ and for independent uniform $Y_i\in H_{i,d_0}$,
$$
 \frac{\mathbb E Z_0^2}{(\mathbb E Z_0)^2}
    =\mathbb E_Y\prod_{j\,\rm external}
                         \frac{1-2p_j+p_jG_j(Y)}{(1-p_j)^2}
    \le\mathbb E_Y\exp\left(2\sum_{j\,\rm external} p_jG_j(Y)\right).
$$
Replace $p_j$ by $p_x^*$ and include all groups in the sum. Write $M_x=Q2^gN_x$. The new exponent is $\lambda$ times an average of batch averages, mixing levels proportionally to $M_xp_x^*$, with
$$
       \lambda=2\sum_x M_xp_x^*\le 2CnD(2^{1-b_n}+2^{-X})
$$
by (4). Choose $X$ fixed so large that $\lambda/m_0\le D/4$ eventually. Replacing bad batch averages by zero costs at most $\lambda n^{-8}=o(1)$ in the exponent. By convexity it suffices to bound the exponential moment on each good batch.

For such a batch, the vectors of bits in the definition of $G_j$ are independent uniform vectors in $\mathbb F_2^n$ over its groups. This follows by independence of the forms at each site and independence of the $Y_i$ across sites. The indicators are therefore independent with means at most $2^{-D}$. The required moment is bounded by
$$
        \left(1+(e^{\lambda/m_0}-1)2^{-D}\right)^{m_0}=1+o(1)
$$
since $D/\ln n\to\infty$. Consequently $Z_0\ge\mathbb E Z_0/2$ with probability tending to one.

For a winner in a selected group ignore its match against the target there. Deleting the corresponding equation leaves a probability at most $2^{1-D_0}$ of any such relaxed winner for each assignment. These tests use only bits between selected groups, independent of all external tests. The expected number of assignments counted by $Z_0$ with a relaxed winner is at most $n2^{1-D_0}\mathbb E Z_0=o(\mathbb E Z_0)$. Markov's inequality now yields an assignment with no winner in any group, irrespective of how matches inside groups are played. The auxiliary vertices have already been excluded for every assignment. This proves the theorem.

## Finite checks

Run `python3 kblock.py` with Python 3.10 or later for the [exact checks](kblock.py) and compare the [output](kblock.txt). These include 4,096 pairs of local maps in the dependence argument, 729 pairs of labels in (7), 4,802 tests of the joint kernel probability in (9), and checks on (10) and (11). The second moment over target assignments is calculated by direct counting and by the product formula in 196 examples. The tests include correlated forms, with 33 ratios above one. The small examples check individual calculations only.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
