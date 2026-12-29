# Common directions for candidate sites in the block construction

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

We extend the [fixed-map obstruction](kblockdet.md) for the model based on [Korsky's construction](https://hexagonmath.org/pdf/2612.10986v2#page=1). Even with arbitrary fixed maps and subspaces, under the size and recording budgets below the probability of $S_n$ tends to zero when $D=o(n^{2/3})$. Here $S_n$ asks that each $n$ distinct vertices have a common predecessor. This result is specific to the model, with the games still sampled at random. It gives no lower bound for arbitrary tournaments.

The earlier argument used $k$ extra directions in each of $r$ blocks to absorb the change of domain at a site. Here we first intersect the domains of several sites, grouping them separately at each level. The total number of groups of sites we need at that level is $O(r+k)$.

## Setting and result

Use the hypotheses and notation of the [fixed-map note](kblockdet.md), including the [level and game assumptions](kblock.md#model). We recall the main parameters. There are $Q=rp$ sites in $r$ blocks of $p$ sites, where
$$
 32n\le Q\le Cn,\qquad \ln n=o(g),\qquad g\le p=o(n),\qquad
 \ln n=o(D),\quad D=o(n),\quad 0\le k=o(n).
$$
All spaces are binary. A local label $\ell$ at site $i$ has $g$ bits and maps linearly to $U_i\ell$ in the summand $W_{z(i)}$ of dimension $p$ for its block $z(i)$. Each block has a linear map $D_z$ from $W=\bigoplus_z W_z$ into $\mathbb F_2^{n+k}$. At level $x$, sites have domains $H_{i,d_x}$ of codimension $k$ in the common coordinate space $V_{d_x}$ of dimension $d_x+k$, with $d_x=n-D_x$, $D_x\ge D$ and $D_x=O_x(D)$ for fixed $x$. All maps and domains are fixed before the games are drawn.

The level has at most $CnD2^{n-x}$ vertices, with $N_0\ge 2^{D/2}$ copies at level zero for each site and local label. Bits for distinct pairs of groups are independent fair bits. We use $n$ sites $J$ distributed as evenly as possible among the blocks. Against level zero, the $E$ vertices use independent uniform linear forms per site, and the expected number of $B$ winners for one group with a nonzero local label at each site of $J$ is uniformly $o(1)$ as in the two preceding notes.

**Theorem.** In this model, the probability of $S_n$ tends to zero under either condition
$$
                pD=o(ng)\qquad\text{or}\qquad r+k=o(g).              \tag{1}
$$
In particular this holds if
$$
             g=\Omega(n/D),\qquad kg=O(D),\qquad D=o(n^{2/3}).        \tag{2}
$$
The second budget in (2) is for recording a map from $g$ bits to a $k$-dimensional quotient at each site as in Korsky's Lemma 2.1. We do not claim that every possible way of counting the systems uses that many bits.

To obtain the consequence, from any subsequence pass to a further subsequence where $pD=o(ng)$ or $pD\ge a n g$ for some constant $a>0$. In the second case
$$
                \frac{r+k}{g}=O(D/g^2)=O(D^3/n^2)=o(1),
$$
using $r\le Cn/p$ and $kg=O(D)$. This proves the consequence by the subsequence criterion. Korsky's original parameters have $r=k=g$, $p=D=g^2$ and $g=32\lceil n^{1/3}\rceil$, so neither condition in (1) holds there.

## Proof

The first alternative in (1) is the corresponding assertion of the fixed-map note. For the second, we use the following implication from its proof. For each fixed positive integer $X$ it suffices to find subspaces $F_i\le\mathbb F_2^g$ at the target sites $i\in J$, each of dimension at least $g/2$, with the following property. For every choice of nonzero $\ell_i\in F_i$, the maps
$$
                    A_z u=(u\cdot D_z U_i\ell_i)_{i\in J}
$$
satisfy
$$
     \dim\ker(A_{z(j)}|_{H_{j,d_x}})\ge t_n
        \quad(1\le j\le Q,\ 0\le x\le X),\qquad t_n\to\infty.         \tag{3}
$$
The subspaces and $t_n$ may depend on $X$ and are fixed before any games are sampled.

To recall why the implication applies, the [disjoint row relations](kblockdet.md#choosing-the-local-labels) can be selected in arbitrary prescribed local spaces of dimension at least $g/2$, leaving half the target sites free. The unused labels are chosen to exclude $E$ winners. The [second moment over copies](kblockdet.md#varying-the-copies) uses (3) on levels $0$ through $X$ and the disjoint relations at all levels. Its exponential parameter is at most $2CnD(2^{1-t_n}+2^{-X})$. The proof requires only a sufficiently large fixed $X$, followed by sufficiently large $n$. The assumption on $B$ is used after a single assignment has been selected.

We now establish (3). For each $x\le X$ partition the candidate sites within each block into clusters $P$, using the following rule. For $k>0$ put up to $\lfloor n/(4k)\rfloor$ sites in a cluster, filling all but the last in the block. For $k=0$ take one cluster per block. The number $b_x$ of clusters at this level satisfies
$$
          b_x\le r+8Qk/n\le r+8Ck=o(g).
$$
Indeed, for positive $k$ the prescribed capacity is at least $n/(8k)$ for large $n$. Each cluster belongs to a single block $z(P)$, and
$$
      \dim\bigcap_{j\in P}H_{j,d_x}
          \ge d_x+k-|P|k\ge n/2                                    \tag{4}
$$
for large $n$, since these spaces all have codimension $k$ in $V_{d_x}$ and $D_x=O_X(D)=o(n)$.

Set $b=\sum_{x=0}^X b_x=o(g)$ and $t_n=\lfloor g/(2b)\rfloor\to\infty$. For each pair $(x,P)$ choose any $t_n$-dimensional space $L_{x,P}$ in the intersection in (4), possible since $t_n\le g=o(n)$. At every target site $i\in J$, let $F_i$ consist of all labels satisfying
$$
                  D_{z(P)} U_i\ell_i\perp L_{x,P}
                                  \qquad\text{for all }(x,P).         \tag{5}
$$
These are homogeneous equations in the local label alone, of total rank at most $bt_n\le g/2$. Consequently $\dim F_i\ge g/2$. For any selection in these spaces, $A_{z(P)}$ vanishes on $L_{x,P}$ by (5). This space is in the candidate domain for every site of the cluster at that level. This proves (3) and the theorem.

The same proof works whenever for each fixed $x$ one can cover the sites within their blocks by $o(g)$ clusters in total, each having intersection dimension at least $g$ at that level. Overlaps among the clusters are harmless. This version may apply when the domains have large codimension but much of their intersection is common.

## Finite checks

Run `python3 kblockcover.py` with Python 3.10 or later for [the program](kblockcover.py) and [the expected output](kblockcover.txt). It enumerates intersections of 3,375 ordered triples of hyperplanes and verifies (3) at 720 site and level pairs, with 120 equalities, all at $k=0$. Each check uses $n$ target sites, with no balance requirement for these linear algebra tests. These small examples exercise the linear algebra only, outside the asymptotic size assumptions.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
