# Can products of codes reduce the correction cost in Schütte tournaments?

Tony Montero Canete · 30 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

The [random-domain obstruction](projection.md) leaves open deliberate correlations between the coefficient maps and the domains. We examine a way of introducing such correlations by encoding sites with vectors. It permits a joint description of changes of domain, potentially much shorter than describing them separately. We show that if $D=o(n^{2/3})$ and the specified joint description costs $O(nD)$ bits at each fixed level, the resulting tournament fails with high probability. The maps and domains in this result can be deterministic. The games still have random bits.

The conclusion applies only within this construction. Property $S_n$ requires a common predecessor for every set of $n$ distinct vertices.

## Model and statement

Use the [model with unrestricted auxiliary biases](netbias.md#model-and-statement), including the underlying [rules of the games](bias.md#model-and-statement). In particular $n\le Q=rp\le Cn$, with $r$ blocks of $p$ sites each. We have $\ln n=o(\min(g,D))$, $g\le p=o(n)$, $D=o(n)$ and $k=o(n)$. Level $x$ has $d_x=n-D_x$, $D_x\ge D$, $D_x=O_x(D)$ for fixed $x$, and at most $CnD2^{n-x}$ players. It has $N_x$ groups per site and local label, with $N_0\ge2^{D/2}$.

Write $W=\bigoplus_z W_z$ with $\dim W_z=p$, $V=\mathbb F_2^{n+k}$, and $V_d$ for its first $d+k$ coordinates. Site $i$ has label map $U_i:\mathbb F_2^g\to W_{z(i)}$ in block $z(i)$, and domain $H_{i,d_x}\le V_{d_x}$ of dimension $d_x$. Write $K_{i,x}\le V_{d_x}^*$ for the annihilator of that domain. Each block has a map $D_z:W\to V$. All these data are fixed before the games. All vector spaces are binary.

In each block give its sites vectors $v_i$ in a common finite-dimensional space $P_z$. Assume that for every subset $I$ of sites in that block
$$
     \dim\sum_{i\in I}\operatorname{im} U_i
                    \le h_z\dim\langle v_i:i\in I\rangle           \tag{1}
$$
for a positive integer $h_z$ which may depend on the block and on $n$. For each level put
$$
       q_{z,x}=\dim\sum_{i:\,z(i)=z} v_i\otimes K_{i,x},
       \qquad B_x=\sum_z h_z q_{z,x}.                                    \tag{2}
$$
Here $v\otimes K$ denotes the space of tensors $v\otimes a$ for $a\in K$.

**Theorem.** Suppose $B_x=O_x(nD)$ for each fixed $x$. If the probability of $S_n$ stays bounded away from zero, then $D=\Omega(n^{2/3})$ and the population has order at least $\Omega(n^{5/3}2^n)$. There is no assumption $kg=O(D)$ and no independence assumption on the maps or domains. The result also holds if the vectors $v_i$, their spaces and the $h_z$ are different at different levels, provided (1) holds at each fixed level and the same budget condition holds.

## The proposed saving

A typical application is
$$
              U_i\ell=L_z(v_i\otimes R_i\ell),                        \tag{3}
$$
with $R_i$ taking values in a space of dimension $h_z$ and $L_z$ linear and common to the block. This implies (1). In the [recording method of Korsky, Lemma 2.1](https://hexagonmath.org/pdf/2612.10986v2#page=3), the domain corrections at the sites of a block are values of $XU_i\ell$ modulo $H_{i,d_x}$ for one linear map $X:W_z\to V_{d_x}$. They are determined by at most $h_z q_{z,x}$ bits. Indeed, for each basis vector $e$ of the $h_z$-space, the quantities
$$
                   a(X L_z(v_i\otimes e)),\qquad a\in K_{i,x},
$$
are evaluations of a single functional on the space in (2). The theorem applies if this particular bit budget is $O_x(nD)$ in total. It does not assert that every way to encode the corrections costs this many bits.

For instance, suppose $K_{i,x}$ is contained in the image of $w_i\otimes\mathbb F_2^k$ under a common linear map, for vectors $w_i$ in another space in the block. Then $q_{z,x}\le k\dim\langle v_i\otimes w_i\rangle$. The latter dimension before multiplication by $k$ is the dimension of the span of componentwise products of words from two binary linear codes having the $v_i$ and $w_i$ as generator columns. Indeed, the products of generator rows are the rows of the matrix with columns $v_i\otimes w_i$. The theorem rules out the saving based solely on a small value of this product dimension under its hypotheses.

## A necessary supply of sites of large rank

Suppose to the contrary that success probability is bounded below along a sequence with $D=o(n^{2/3})$. By the [bias theorem](netbias.md#model-and-statement), $g=\Omega(n/D)$, so $D=o(g^2)$. Against one target at each of $n$ balanced sites, the expected number of $B$ winners is at most $4r2^{-\alpha}=o(1)$ in the notation of that theorem, since $\alpha=\Omega(n/D)$. Thus the [fixed-map rank obstruction](kblockdet.md#statement) gives $pD=\Omega(ng)$ by passing to subsequences. Its proof works for $Q\ge n$ as explained in the [bias note](bias.md#model-and-statement). In particular
$$
                    p/g\to\infty,\qquad r=O(D/g)=o(g).               \tag{4}
$$

Here is the form of the rank obstruction we will use. For each fixed sufficiently large $X$ it suffices to find $n$ sites $J$ balanced between blocks and local subspaces $F_i\le\mathbb F_2^g$ of dimension at least $g/2$ at the selected sites, with the following property. For every choice of nonzero labels $\ell_i\in F_i$, put
$$
                A_z u=(u\cdot D_z U_i\ell_i)_{i\in J}.
$$
At each $x\le X$, require
$$
        \dim\ker(A_{z(j)}|_{H_{j,d_x}})\ge b_n\quad
      \text{at all but }o(Q)\text{ sites }j,\qquad b_n\to\infty.      \tag{5}
$$
All choices may depend on $X$ and the fixed data but precede the games.

To verify sufficiency, [choose disjoint supports](kblockdet.md#choosing-the-local-labels) inside the prescribed local spaces. This leaves enough free sites to exclude $E$ by a second moment. Use the zero players of the chosen labels and vary their copies as in [the proof over copies](kblockdet.md#varying-the-copies). If $\eta_n=o(1)$ is a common bound for the exceptional fractions in (5), the only change in that proof is that its exponent parameter now satisfies
$$
             \lambda\le 2CnD(2^{1-b_n}+2\eta_n+2^{-X}).
$$
Indeed, the groups are equally numerous per site at a given level. At exceptional sites use the trivial bound $2^{-D_x}$ on the chance that an outside group supplies a winner. The disjoint relations still hold at every site and level and provide the same fresh parity tests. Choosing $X$ large and then $n$ large gives the same contradiction.

Consequently, a collection of site sets $I_z$ with $\sum_z|I_z|=\Omega(n)$ cannot have $\sum_z\dim\sum_{i\in I_z}\operatorname{im} U_i=o(n)$. Otherwise choose $J$ balanced and containing $\Omega(n)$ of these sites, possible by uniform sampling within blocks since $\lfloor n/r\rfloor/p$ is bounded below. For every label choice this costs $\Omega(n)$ dimensions in the rank of the full list of label images. Thus every $A_z$ has rank at most $n-\Omega(n)$. At the first $X+1$ levels $d_x=n-o(n)$, so (5) holds with the full local spaces. The same argument applies on every subsequence.

By the same reasoning, at most $o(Q)$ sites can have $\operatorname{rank} U_i<g/2$. Otherwise select a balanced set hitting $\Omega(n)$ such sites. At those selected sites take $F_i=\ker U_i$, and elsewhere take the full spaces. This again gives a linear rank loss in (5) for every choice. Thus we may exclude from the candidate analysis the sites with $v_i=0$ and all blocks with $h_z<g/2$, since (1) on singletons places these sites among the $o(Q)$ exceptions. The statement refers to each fixed level separately when using different vectors or weights.

## Using the compressed descriptions to find directions

Choose a real $M\to\infty$ sufficiently slowly that
$$
                  MD=o(\min(n,g^2)).                                 \tag{6}
$$
Fix $X$ and a level $x\le X$. Write $N=d_x+k\sim n$. In each remaining block $z$, abbreviate $q=q_{z,x}$.

**Small $q$.** If $q<n/4$, all domains of the nonexcluded sites in the block have intersection of dimension at least $N-q\ge n/2$ for large $n$. Indeed the sum of their annihilators has dimension at most $q$. Add the sites one at a time, projecting the second tensor factor modulo the sum of the earlier annihilators. Since $v_i\ne0$, the gain in tensor dimension is at least the gain in the dimension of that sum. For these blocks set $t_{z,x}=1$. We will use the common directions directly.

**Large $q$.** If $q\ge n/4$, set $t=t_{z,x}=\lceil Mq/n\rceil$. For the large blocks at this level,
$$
               \sum_{z:\,q_{z,x}\ge n/4} h_z t_{z,x}
                           \le (M+4)B_x/n=o(n)
$$
where throughout these sums we use only nonexcluded blocks. Since $h_z\ge g/2$ and $B_x=O_X(nD)$, the sum of $t_{z,x}$ over these blocks is also $O_X((M+4)D/g)=o(g)$. Adding the small blocks costs at most $r=o(g)$ more.

In each large block greedily take disjoint batches of $t$ linearly independent site vectors $v_i$ until this is impossible. The remaining site vectors span fewer than $t$ dimensions per block. By (1) the sum of the dimensions of their label spaces over large blocks is at most $\sum_z h_z t_{z,x}=o(n)$, with the sum restricted to those blocks. The necessary supply of sites of large rank therefore implies that only $o(Q)$ sites remain outside the batches in these blocks.

Choose a linear map $P_z\to\mathbb F_2^t$ for each such block, writing $a_i$ for the image of $v_i$. The maps may be chosen so the sum of the rank deficits
$$
             l_B=t-\dim\langle a_i:i\in B\rangle
$$
over all batches $B$ is at most $4Q/M$. In fact, a uniform map on a block sends the vectors of any single batch there to independent uniform draws. The expected number of nonzero null vectors of the resulting square matrix is $(2^t-1)2^{-t}<1$, and the dimension of its kernel is at most the number of such vectors in each outcome. Sum the expectations, with no requirement of independence between batches, using $t\ge M/4$.

In each large block let $\mathcal L_z$ be the space of linear maps $Y:\mathbb F_2^t\to V_{d_x}$ satisfying
$$
              Y a_i\in H_{i,d_x}\qquad(z(i)=z).
$$
The rank of these constraints is the dimension of the span of $a_i\otimes K_{i,x}$, hence is at most $q_{z,x}$ by projection. Write $e_i$ for the dimension of the possible values $Y a_i$ as $Y$ ranges over $\mathcal L_z$. For a batch $B$ in this block,
$$
                   \sum_{i\in B}(N-e_i)\le q_{z,x}+N l_B.           \tag{7}
$$
Indeed, the maps in $\mathcal L_z$ have dimension at least $Nt-q_{z,x}$, and the kernel of simultaneous evaluation on $B$ has dimension at most $N l_B$. The image has dimension at most $\sum_{i\in B}e_i$.

There are at most $p/t$ batches in any block. Dividing the sum in (7) by $N$ gives
$$
       \sum_{i\text{ in batches}}(1-e_i/N)
                  \le \sum_{z:\,q_{z,x}\ge n/4}\frac{p q_{z,x}}{t_{z,x}N}+\frac{4Q}M=o(n),
$$
since $q_{z,x}/t_{z,x}\le n/M$ and $rp=Q$. Thus in the large blocks all but $o(Q)$ sites have $e_i\ge N/2$, counting unbatched sites as exceptions.

**All blocks.** Let $T$ be the sum of $t_{z,x}$ over nonexcluded blocks and $0\le x\le X$, so $T=o(g)$ and $T\ge1$ for large $n$. Put
$$
               b_n=\left\lfloor\frac{g}{2T}\right\rfloor
                              \longrightarrow\infty.
$$
For each large block and level $x\le X$ choose $b_n$ maps in $\mathcal L_z$. They can be chosen to give $b_n$ independent values at every nonexceptional site at that level. In fact independent uniform draws give independent uniform values in a space of dimension $e_i$ at that site, with probability of dependence at most $2^{b_n-e_i}$. Use the union bound since $b_n\le g=o(n)$. Let $L_{z,x}\le V_{d_x}$ be the sum of the images of the chosen maps. In a small block instead choose any $b_n$-dimensional subspace of the common intersection for $L_{z,x}$. In both cases
$$
      \dim L_{z,x}\le b_n t_{z,x},\qquad
      \dim(L_{z,x}\cap H_{j,d_x})\ge b_n
$$
at each nonexceptional site $j$ of the block. The choices have been made separately for each level.

At any $n$ balanced target sites impose on every local label the equations
$$
                   D_z U_i\ell_i\perp L_{z,x}
                        \qquad(0\le x\le X,\ z\text{ nonexcluded at }x).
$$
There are at most $Tb_n\le g/2$ equations per label. Their solution spaces give the required $F_i$, since each resulting $A_z$ kills $L_{z,x}$. This establishes (5) and proves the contradiction.

We conclude that success probability bounded away from zero forces $D=\Omega(n^{2/3})$. The [population estimate for fixed maps](netbias.md#consequences-for-the-order) gives $|A|\ge(1-o(1))n\ln(N_0)2^n$ with $N_0\ge2^{D/2}$, proving the order claim.

## Exact checks

Run `python3 sitecode.py` with Python 3.10 or later for the [program](sitecode.py) and compare the [output](sitecode.txt). It checks 6,561 pairs of lists for the product dimension and enumerates the square projection matrices through size four. In 76,832 tests of (7) there are 13,692 equalities with the original tensor bound. Among 2,256 pairs of constrained maps in three examples, 579 give independent values at all sites. In 555 of these cases a nonzero local choice survives and the program verifies the lower bound on the restricted kernel dimension at all four sites. These finite checks illustrate the algebra and do not enter the asymptotic proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
