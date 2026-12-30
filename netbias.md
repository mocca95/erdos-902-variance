# Arbitrary auxiliary biases in the block construction

Tony Montero Canete · 30 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

The [lower bound on the order](threshold.md) in a random block model of Schütte tournaments continues to hold for every choice of the two comparison probabilities indexed by $\delta,\omega\in[0,1]$. The necessary scales for the biases change. What matters in the lower bound is the advantage left after distributing targets evenly among the blocks. To deal with very small advantages we first test sets consisting entirely of auxiliary targets.

## Model and statement

Take the [model of the bias note](bias.md#model-and-statement), **dropping both asymptotic restrictions in (1)** and retaining $0\le\delta,\omega\le1$. In particular $n\le Q=rp\le Cn$, $\ln n=o(\min(g,D))$, $g\le p=o(n)$, $D=o(n)$ and $k=o(n)$. There are $r$ blocks of $p$ sites. Level $x$ of the main part $A$ has groups of dimension $d_x=n-D_x$, with $D\le D_x\le n$, $D_x=O_x(D)$ for fixed $x$, and $|A_x|\le CnD2^{n-x}$. There are $N_0\ge2^{D/2}$ level-zero copies for each site and local label. All maps and domains can be fixed arbitrarily before sampling the games, except where we explicitly require random ones.

A vertex of $B_z$ beats an $A$ group in block $z$ with probability $2^{-1+\omega}$, and a group outside that block with probability $1-2^{-1+\delta}$. The comparison is common to the group, with fresh coins for distinct pairs. Each $B_z$ and $E$ has $2^n$ vertices. We keep all other games, sharing and independence assumptions from the linked model, including fair games within $B=\bigcup_z B_z$.

Write
$$
 \alpha=\delta n-(\delta+\omega)n/r,\qquad
 H(\omega)=-\log_2(2-2^\omega),\qquad
 \alpha'=\delta n-(\delta+H(\omega))n/r.
$$
At $\omega=1$ use $H=+\infty$, $\alpha'=-\infty$.

**Theorem.** If the probability that every $n$ vertices have a common predecessor stays bounded away from zero, then eventually $\omega<1$ and
$$
           \alpha\ge\alpha'=\Omega(n/D),\qquad
           g\ge(4-o(1))\alpha,\qquad
           \frac{\omega^2}{r}=O(\alpha/n).                            \tag{1}
$$
In particular $g=\Omega(n/D)$. If $kg=O(D)$ then $D=\Omega(n^{2/3})$.

**Random maps and domains.** Under the independent uniform sampling assumptions and $Q\ge32n$ of the [order theorem](threshold.md#statement), success probability bounded away from zero forces
$$
        D=\Omega(n^{2/3}),\qquad
        |A|\ge(1-o(1)) n\ln(N_0)\,2^n=\Omega(n^{5/3}2^n).            \tag{2}
$$
If the total order is also $O(n^{5/3}2^n)$, then
$$
 \begin{gathered}
   D,p=\Theta(n^{2/3}),\qquad r,g,k,\alpha,\alpha'=\Theta(n^{1/3}),\\
   \omega=O(n^{-1/6}),\qquad
   \delta=\omega/(r-1)+\Theta(n^{-2/3})=O(n^{-1/2}).
 \end{gathered}                                                       \tag{3}
$$
Each order symbol applies separately to every listed parameter. We make no claim of attainability for the largest individual biases in (3). The example in the order theorem still attains the order in (2). All conclusions concern this model of random games only.

## Balanced comparisons

Call a list balanced when its block occupancies differ by at most one. For a fixed $A$ group, the probability of beating $b$ distinct balanced $B$ targets is at most
$$
                       2^{-b+\alpha b/n+2}.                           \tag{4}
$$
Indeed, the group's block contains at least $b/r-1$ of the targets, each giving win probability $1-2^{-1+\omega}\le2^{-1-\omega}$. Each other target gives $2^{-1+\delta}$. The rounding costs at most $\delta+\omega\le2$ in the exponent. If $b$ is a positive multiple of $r$, the exact probability is
$$
                       2^{-b+\alpha' b/n},                            \tag{5}
$$
interpreted as zero at $\omega=1$.

Conversely, take $a$ distinct balanced groups in $A$, $b$ targets in $B$ and $e$ in $E$, with $a+b+e=n$. A vertex of $B$ outside the targets beats this list with probability at most
$$
                       2^{-n-\alpha a/n+2+e/4}.                      \tag{6}
$$
There are at most $a/r+1$ own-block groups, all other groups give probability at most $2^{-1-\delta}$, and the $b+e$ auxiliary games contribute $2^{-b-e+e/4}$. Both (4) and (6) use $2-2^t\le2^{-t}$. We apply the estimates only to fresh games.

We record the second moment calculation used twice below. An assignment makes independent choices at several positions. For each candidate $j$ the probability of witnessing a fixed assignment is $q_j$, independent of the assignment. For a pair of assignments let $q'_j$ be the probability of witnessing both. An entire group can count as one candidate, with different winners allowed for the two assignments. Suppose the trials for distinct candidates are independent, including for the pair, and $\max q_j=o(1)$. For the number $Z$ of assignments avoiding all candidates,
$$
 \frac{\mathbb E Z^2}{(\mathbb E Z)^2}
  =\mathbb E_{\rm pairs}\prod_j\frac{1-2q_j+q'_j}{(1-q_j)^2}
  \le \mathbb E_{\rm pairs}\exp\left(2\sum_j q'_j\right).             \tag{7}
$$
Here the pairs are independent uniform assignments. The bound follows from $(1-q_j)^{-2}\le2$ eventually. Always $q'_j\le q_j$. Write $\Lambda=2\sum_j q_j$. If the upper bound in (7) tends to one, Chebyshev gives $Z>0$ with probability tending to one.

## Targets entirely in B

Suppose $\alpha\le0$ along a subsequence. Then $\delta\le2/r=o(1)$. Take $n$ balanced target positions in $B$, each with a separate pool of $L=2^{\lfloor n/2\rfloor}$ choices in its block. These disjoint pools fit since $nL\le2^n$ for large $n$.

Use all groups of $A$ and all vertices of $B$ outside the pools as candidates. Their trials use disjoint coins. Each $A$ group has $q_j\le4\cdot2^{-n}$ by (4), and each external $B$ vertex has $q_j=2^{-n}$. Thus $\Lambda=O(nD+r)=o(n^2)$ by summing the level sizes. Every changed position costs a fresh win of probability at most $3/4$ for large $n$, since $\delta=o(1)$. For pairs with fewer than $n/2$ coincidences we have $q'_j\le q_j(3/4)^{n/2}$. Other pairs have probability at most $2^n L^{-n/2}$ by prescribing coincident positions. Hence (7) is at most
$$
            \exp(\Lambda(3/4)^{n/2})+2^n L^{-n/2}\exp(\Lambda)=1+o(1).
$$

Select a successful assignment using only these games. Edges between vertices of the pools remain fresh. The expected number of pool winners outside the targets is at most $nL2^{-n}=o(1)$. The expected number of $E$ winners is $(2-2^{1/4})^n=o(1)$ by the fresh comparisons with $B$. Thus success probability tends to zero on this subsequence. Henceforth we may assume $\alpha>0$.

## Balanced targets in A and B

Choose a fixed integer $X$ so large that $16C2^{-X}<(\ln 2)/64$, and put $D_*=\max_{x\le X}D_x=O_X(D)$. We claim that success probability tends to zero if there is an integer $b$ such that
$$
 2D_*\le b=o(n),\qquad
 \Pr(\text{a given group beats all balanced }B\text{ targets})
                               \le 2^{-b+3}                           \tag{8}
$$
for every group and a fixed balanced set of $b$ such targets.

Fix these targets and take $a=n-b$ balanced distinct sites for the other targets. The [disjoint relations of the bias note](bias.md#targets-in-b-force-a-minimum-bias) use only $a\sim n$ and the site bounds. To recall the argument, take $\lfloor p/g\rfloor+1$ unused sites within one block. A nonzero kernel vector of the sum of their maps $U_i$ on the direct sum of the local spaces exists by dimension. Fix the nonzero components as the local labels $\ell_i$, marking only their sites used. This gives a support $S$ with $\sum_{i\in S}U_i\ell_i=0$. Repeating leaves at most $Q/g=o(n)$ sites uncovered, which receive arbitrary nonzero labels. The disjoint supports have size at most $2p/g$. After removing any set $T$ of fewer than $n/4$ sites, at least $n/2$ covered sites remain, so at least $u=ng/(4p)$ supports meet the complement of $T$.

At each site use the zero vertex in one of $L=2^{\lfloor D/2\rfloor}$ level-zero copies with the specified label. Expose all games between $A$ groups and the $b$ fixed $B$ targets. The indicators $I_j$ that group $j$ beats those targets are independent. By (8) the expected number of such active groups at levels $x\le X$ is at most
$$
       \sum_{x\le X} CnD2^{D_x-x-b+3}\le16CnD2^{-D_*}=o(1).
$$
In particular all possible target groups are inactive with high probability.

For a group $j$ at level $x>X$, the probability of a winner against the $A$ targets alone is
$$
 q_j=2^{\operatorname{rank}R_j-a}\le\min(2^{d_x-a},2^{-u}),\qquad
 R_j y=(y\cdot D_{z_j}U_i\ell_i)_i
$$
on the group's domain. The right side in the witness equations is a vector of $a$ independent fair bits. Each disjoint support gives an independent row relation. Write $\Lambda_A=2\sum_{x_j>X}I_j q_j$. Then
$$
 \mathbb E\Lambda_A\le2\sum_{x>X}|A_x|2^{-a-b+3}
                  \le16CnD2^{-X},\qquad
 \operatorname{Var}\Lambda_A\le2\mathbb E\Lambda_A
$$
by independence and $q_j\le1$. With high probability there are no initial active groups and $\Lambda_A\le(\ln2)nD/32$. Condition on such a realization.

Use as candidates in (7) **both** the active groups and all $B$ vertices outside the fixed targets. The latter use their own games against the copies and the fixed targets. These are fresh, independent of the fair bits used by the active groups and disjoint for different $B$ candidates. By (6), each $B$ candidate has $q_j\le4\cdot2^{-n}$, so
$$
                 \Lambda\le\Lambda_A+8r\le(\ln2)nD/16
$$
eventually. This inclusion avoids any assumption that the expected number of $B$ winners tends to zero.

For two assignments let $T$ be the positions choosing the same copy. If $|T|<n/4$, a second winner in an active group requires at least $u$ parity tests on disjoint supports, each with a fresh fair bit even given the full first right side. Hence $q'_j\le q_j2^{-u}$. For a $B$ candidate there are at least $a-|T|-p\ge n/2$ changed positions outside its own block. Each requires a fresh win of probability at most $1/2$, so the same bound holds since $u\le n/4$. Thus (7) is at most
$$
        \exp(\Lambda 2^{-u})+2^aL^{-n/4}\exp(\Lambda)=1+o(1).
$$
Indeed $u\ge g/4$ eventually, and $\ln L\sim(\ln2)D/2$. Choose a successful assignment using only these tests. The expected number of $E$ winners is $(2-2^{1/4})^b=o(1)$ by the independent forms at the distinct sites and the fresh games against $B$. This proves the claim.

Taking $b=2D_*$, (4) gives (8) whenever $\alpha D/n\le1/(2C_X)$ with $D_*\le C_X D$. Therefore nonvanishing success requires $\alpha=\Omega(n/D)$.

## The label length and the exact bias

Suppose $g\le(4-\epsilon)\alpha$ for fixed $0<\epsilon<4$ along a subsequence. Take $e=g+\lceil3\log_2 n\rceil$ fixed targets in $E$ and $a=n-e$ balanced distinct sites in $A$. As in the [label test](bias.md#targets-in-e-force-long-labels), the chance of any site admitting a label on which all target forms equal one is at most $Q(2^g-1)2^{-e}=o(1)$. This excludes witnesses in $A$. At the chosen sites we can select nonzero labels for level-zero targets avoiding all $E$ winners with high probability. Indeed the second moment in that test uses only the other $E$ forms and the games within $E$.

The $B$ games remain fresh. By (6) the expected number of $B$ witnesses is at most
$$
      4r\,2^{-\alpha+\alpha e/n+e/4}=o(1)
$$
since $e=o(n)$, $\ln n=o(\alpha)$ by $\ln n=o(g)$ and $g\le(4-\epsilon)\alpha$ on this contradiction subsequence and $e/4\le(1-\epsilon/4+o(1))\alpha$. This proves $g\ge(4-o(1))\alpha$.

In particular $r\le Cn/g=O(D)$. Repeat (8) with $b=r\lceil2D_*/r\rceil=O(D)$, so that (5) now applies exactly. If $\omega=1$ or $\alpha'b/n\le3$, (8) holds. Thus eventually $\omega<1$ and $\alpha'=\Omega(n/D)$. Finally $H(0)=0$, $H'(0)=1$ and
$$
 H''(t)=\frac{2(\ln2)2^t}{(2-2^t)^2}\ge 2\ln2\qquad(0\le t<1).
$$
Hence $\alpha-\alpha'\ge(\ln2)\omega^2 n/r$, proving (1).

## Consequences for the order

For $n$ balanced sites the expectation in (6) summed over $B$ is at most $4r2^{-\alpha}$. On any subsequence with $D=O(n^{2/3})$ and success probability bounded away from zero this is $o(1)$ by (1). Thus the [common directions argument](kblockcover.md#setting-and-result) applies if $kg=O(D)$ and $D=o(n^{2/3})$, a contradiction. As noted in the [bias corollary](bias.md#model-and-statement), this argument only needs $Q\ge n$.

The estimate $|A|\ge(1-o(1))n\ln(N_0)2^n$ holds even for arbitrary fixed maps and domains and without any further bound on $D$. In the [population proof](threshold.md#the-necessary-population) include all $B$ vertices among the external candidates, after the labels excluding $E$ are fixed. Their trials are fresh and independent of the external group tests. Each has $q_j\le4\cdot2^{-n}$ by (6), adding at most $4r=o(n\ln N_0)$ to the sum of the $q_j$. When there are fewer than $(1-\epsilon/2)n$ coincidences at least $\epsilon n/2-p\ge\epsilon n/4$ changed positions are outside any given block. Thus $q'_j\le q_j2^{-\epsilon n/4}$ for these extra candidates. This suffices for the same argument with $u=\epsilon ng/(8p)$. In detail, under $|A|2^{-n}\le(1-\epsilon)n\ln N_0$ for fixed $0<\epsilon<1$, take
$$
   \lambda=(1-2^{-D})^{-2}(|A|2^{-n}+4r)
                        \le (1-\epsilon+o(1))n\ln N_0.
$$
All $q_j\le2^{-D}$ eventually. The sharper factor bound in the population proof gives second moment ratio at most
$$
        \exp(\lambda 2^{-u})+
        2^nN_0^{-(1-\epsilon/2)n}\exp(\lambda)=1+o(1).
$$
Games within the pool are still fresh, so the bound $nN_0 2^{1-D_0}=o(1)$ there finishes the proof.

For independent uniform maps and domains and $Q\ge32n$, suppose $D=o(n^{2/3})$ on a subsequence. The estimate $4r2^{-\alpha}=o(1)$ verifies the auxiliary hypothesis of the [random-domain theorem](projection.md). This forces $kg=O(D)$ on that subsequence, already ruled out. The argument is uniform in the fixed maps and domains wherever that theorem is not needed. This proves (2).

If the total order is $O(n^{5/3}2^n)$, the population estimate and $N_0\ge2^{D/2}$ give $D=\Theta(n^{2/3})$. The same auxiliary estimate allows the [remaining scale bounds](projection.md#other-necessary-scales). They give $D/g=\Omega(n^{1/3})$ and $ng/D=O(p)$, $pg/D=O(k+\ln n)$, $kg=O(D)$. Together with (1) these imply $g,\alpha,\alpha'=\Theta(n^{1/3})$, then $p=\Theta(n^{2/3})$ and $k,r=\Theta(n^{1/3})$. Now (1) yields $\omega=O(n^{-1/6})$ and the defining identity $\delta=\omega/(r-1)+r\alpha/((r-1)n)$ yields (3).

## Exact checks

Run `python3 netbias.py` with Python 3.10 or later. The [program](netbias.py) checks 4,000 rounded bounds and 250 equalities for complete rounds of targets. For three positions and two choices at each, it compares direct enumeration with the product of joint probabilities for the all-$B$ test and for two realizations of the active set in the mixed test. The [output](netbias.txt) records the exact means and second moment ratios. The proof does not depend on these examples.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
