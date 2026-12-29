# A simultaneous obstruction for the random forest in Schütte's problem

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

This note concerns the [random forest](forest.md). It gives a converse for that model. It does not bound the minimum over arbitrary tournaments or exclude exceptional realizations of the forest.

Write $d=n-D$ and $V=\mathbb F_2^d$. Recall that the target property $S_n$ requires a common predecessor for every list of $n$ distinct players. We prove that, under the hypotheses below, the probability of $S_n$ tends to zero if
$$
          \sum_{i=1}^G \dim K_i=o(n\min(t,u)).                  \tag{1}
$$
This remains true if the perturbation spaces are chosen after seeing all messages and maps. In fact, if there are at most $CnD2^D$ tags, $C\ge1$ constant, it suffices to have
$$
       \sum_i\dim K_i \le \frac{n\min(t,u)}{2000h},
       \qquad h=\lceil\log_2(10^4 C)\rceil .
$$
We also allow a separate space on each tag, provided these spaces admit a cover as described below.

In particular, consider the parameter scales
$$
  \sqrt{n\ln n}\ll D\ll n^{2/3}\ln n,\qquad
  t,u=\Theta(n\ln n/D),\qquad
  G=\lceil 10^6n/t\rceil,\qquad \dim K_i=O(D/\ln n)
$$
where both $\ll$ signs here mean little-oh. Then (1) holds since the ratio is $O(D^3/(n^2(\ln n)^3))$. This rules out simply lowering $D$ in the random forest at those scales. A separate argument at the end gives a sharp rank threshold for lists varying only their last children, even if perturbations are allowed to vary across tags.

## Model and hypotheses

We recall the parts of the forest used here. Take $D=o(n)$, $t=o(n)$, $G=o(n)$, $Gt\ge100n$, $DG/n\to\infty$, and $\min(D,t,u)/\ln n\to\infty$. There are at least two depths. In copy one of each group in each of layers $A,B$ there are at least $n^3$ first nodes, and each last parent has $2^u$ children. The tree shapes, counts, families of first nodes and paths to the last parents used below are fixed before sampling maps and messages. All trees in copy one within a layer have the same shape, with the same branching number at each given depth. At every node of positive depth in these copies the message is independent uniform in $\mathbb F_2^t$. Each leaf is a team with vector $v$ given by applying the group's independent uniform linear map $M_i$ to its concatenated messages. The maps are independent of all messages and shared across layers. Write $T_i$ for the last $t$ columns of $M_i$.

Each tag in the two layers has one player per label in $V$. Within copy one the number of tags per team is positive and constant in each layer. The total number of tags in both layers is at most $C nD2^D$ for a fixed $C\ge1$, and outside copy one it is $o(2^D)$. The latter holds with the forest's penalties since $2^{-b_1/100}$ is smaller than $n^{-10}$. Assume $\dim K_i\le d/100$. Once maps, messages and spaces have been fixed, games between different teams with one in $A$ follow the forest's bilinear rule. For a candidate in group $i$ of vector $v$ against a target in group $j$ of vector $w$ the winning condition has the form
$$
               (w+c)\cdot x+(v+c')\cdot z=b,
$$
where $x,z$ are their labels, $c,c'$ are uniform in $K_i,K_j$, and $b$ is a fair bit, absorbing either choice of order. This is the conditional product law given maps, messages and the chosen spaces, with independence within and across unordered tag pairs. Uniformity here allows any rule for selecting the spaces before the games are sampled. Games inside teams and between teams of $B$ can be arbitrary.

Use the forest's three populations of $2^n$ reserves. Against distinct first nodes of $A$ in copy one, each tree or copy reserve plays independent fair games, common to all labels of a tag. A group reserve favours $\lceil\eta G\rceil$ groups, $\eta=D/(10^4n)$, and wins against $A$ independently per tag with probability $3/5$ there and $1/2-\eta/4$ elsewhere. Only these games of reserves are needed. Conditional on these data and the favoured sets, the specified reserve trials are independent across reserves, across disjoint first nodes and of the bilinear games.

## Clustering the spaces

Fix $h=\lceil\log_2(10^4 C)\rceil$. Partition the candidate groups greedily into consecutive blocks of total dimension $\sum \dim K_i\le d/100$ each, starting a new block whenever adding the next group would exceed that limit. The union of two consecutive blocks has weight greater than $d/100$. Thus for $b$ blocks
$$
        b\le 1+200\sum_i\dim K_i/d,\qquad
        r=bh\le h+\frac{n\min(t,u)}{10d}\le\frac{\min(t,u)}4
$$
for large $n$. We will put $h$ independent directions into the common annihilator of each block, with every target vector perpendicular to all $r$ directions. We explain why the result is uniform in the spaces. In the probability estimates use the deterministic upper bound $\lfloor\min(t,u)/4\rfloor$ for $r$.

Choose $n$ families of $n$ distinct first nodes in layer $A$, copy one, all first nodes distinct even between families. In each family the group counts $n_i$ are $\lfloor n/G\rfloor$ or $\lceil n/G\rceil$, in particular $n_i\le .02t$ for large $n$. In each first node fix a path to a last parent. Thus one final child still has to be chosen per path. Two events hold with probability $1-o(1)$.

* Every $p=\lfloor n/(2t)\rfloor$ groups together have last-column images spanning at least $.4n$ dimensions. Indeed for any fixed $p$ groups there are $pt=(.5+o(1))n$ independent uniform columns. The number of subspaces of dimension $a=\lfloor .4n\rfloor$ is at most $2^{a(d-a+1)}$ by counting ordered bases. Each contains all columns with probability $2^{-(d-a)pt}$. This allows a union bound over $2^G$ choices.
* At every selected last parent the child messages solve every consistent system of at most $r$ binary affine equations on $t$ bits. For each such system the probability of missing it is at most $\exp(-2^{u-r})$. Padding by zero equations gives at most $2^{r(t+1)}$ systems per parent, which permits the union bound.

Work on these events and fix one family. A path in group $i$ has vector $a+T_i z$ when given final message $z$, with prefix image $a$ already fixed. For one block start $W$ at the sum of its perturbation spaces. As long as an unprocessed target group $i$ has
$$
             \dim((\operatorname{im} T_i+W)/W)<t/2,
$$
declare it exceptional for this block, and adjoin to $W$ the whole image of $T_i$ and its $n_i$ prefix images. This adds at most $.52t$ dimensions. The process stops before $p$ additions since otherwise $W$ would contain the images of $p$ last blocks but have dimension at most $d/100+.52pt<.4n$. Thus $\dim W<.4n$. Do this separately for all blocks.

Choose $h$ directions per block successively from its final $W^\perp$. Require each new direction to be independent of all earlier ones, and for every target group $i$ unexceptional for this block require its image under $T_i^T$ to be outside the span of all earlier images under $T_i^T$. A uniform draw fails with probability at most
$$
             2^{r-(d-.4n)}+G2^{r-t/2}=o(1),
$$
since $T_i^T$ maps $W^\perp$ to a space of dimension at least $t/2$ for the unexceptional groups. For each path, the equations of perpendicularity to directions from exceptional blocks vanish identically, including their constant terms. The remaining equations have independent rows. The last-parent event therefore supplies a child meeting all the equations on that path.

This gives a list of $n$ teams. Choose one tag on each. Let $W_0$ be the $n$ by $d$ matrix with their vectors as rows. For every candidate tag in group $i$, **every** matrix formed by adding arbitrary vectors of $K_i$ to its rows has rank at most $d-h$, since the directions for the block of $i$ annihilate all those rows. This works independently for all $n$ families. Use a fixed rule for all choices before drawing games.

## Varying the target labels

A constant rank loss $h$ alone need not make the expected number of winning tags small. We will instead vary all $n$ target labels, keeping their teams and tags fixed. The following estimate applies to one family.

Call candidate tags outside its $n$ target teams external. For such a tag $a$ write $v_a$ for its vector, $C_a$ for the matrix of perturbations $c$ of the target rows and $p_a$ for the probability that some label on the tag wins against a fixed list of labels $z$. The independent fair bits imply
$$
       p_a=\mathbb E 2^{\operatorname{rank}(W_0+C_a)-n}
              \le p_*=2^{-D-h}.
$$
For two choices of target labels put $Y_j=z_j+z'_j$ at position $j$, whose group is $i_j$. Define
$$
 g_v(Y)=\Pr\left[\big((v+c'_j)\cdot Y_j\big)_{j=1}^n
                           \in\operatorname{im} W_0\right],
 \qquad c'_j\text{ independent uniform in }K_{i_j}.
$$
Let $q_a(Y)$ be the probability that the same tag admits winners against both lists, possibly different labels. Then
$$
                  q_a(Y)\le p_*\big(g_{v_a}(Y)+2^{-D}\big).          \tag{2}
$$
In fact, for fixed perturbations the two right sides must differ by a vector of $\operatorname{im}(W_0+C_a)$. If they do, the probability over the fair bits is at most $p_*$. For fixed difference $y\notin\operatorname{im}W_0$, every solution of $(W_0+C_a)l=y$ has $l\notin K_i^\perp$. Each such $l$ works with probability $2^{-n}$ over $C_a$, giving the extra $2^{-D}$ by summation.

For uniform independent $Y_j\in V$ and any $k$ linearly independent vectors $v_1,\ldots,v_k$, we claim
$$
                    \mathbb E_Y\prod_{l=1}^k g_{v_l}(Y)
                             \le (3/4)^{Dk}.                         \tag{3}
$$
Use independent perturbations for each factor. At each position $j$ the resulting row of $k$ bits has maximum point probability at most $(3/4)^k$. For $k=1$ the perturbed vector is nonzero with probability at least $1/2$ because $v_1\ne0$. For $k\ge2$, if $Y_j\notin K_{i_j}^\perp$ the bits are independent fair given $Y_j$. The complementary case $Y_j\in K_{i_j}^\perp$ contributes at most $2^{-k}$ to any specified outcome since it requires $k$ prescribed values of $v_l\cdot Y_j$ for linearly independent $v_l$. Thus the bound is $2^{1-k}\le (3/4)^k$. Rows are independent. If the columns all belong to $\operatorname{im} W_0$, fixing the rows on a set of $\operatorname{rank}W_0$ independent positions determines the remaining rows. There are at least $D$ of the latter, proving (3).

## Batches of independent vectors

In each layer, take a random batch of
$$
                   m=G\lfloor n/(4G)\rfloor\sim n/4
$$
copy-one tags, choosing $m/G$ distinct first nodes uniformly within each group, then one uniform descendant tag per chosen node. The expected batch average of any function on tags equals its average over that layer's copy-one tags. With probability $1-o(1)$ over maps and messages, in both layers the fraction of bad batches, those with dependent vectors, is at most $n^{-8}$. Indeed, before fixing maps and messages, dependence of first messages within any group has probability at most $G2^{m/G-t}$. Otherwise the full message vectors are locally independent and the images under the random maps independent uniform, failing with probability at most $2^{m-d}$. Apply Markov's inequality. This event does not require independence of the subsequent choices of target teams from the batches.

Let $X$ count target label assignments with no external winning tag. External tags use independent games, so $\mathbb E X=2^{nd}\prod_a(1-p_a)>0$. For a uniform difference $Y$ the second moment ratio satisfies
$$
 \frac{\mathbb E X^2}{(\mathbb E X)^2}
  =\mathbb E_Y\prod_a\frac{1-2p_a+q_a(Y)}{(1-p_a)^2}
  \le\mathbb E_Y\exp\left(2\sum_a q_a(Y)\right).
$$
By (2), the terms involving $2^{-D}$ and the tags outside copy one contribute $o(1)$ in the exponent. Enlarge the remaining sum to all copy-one tags, including those inside target teams. Put $\lambda=2CnD2^{-h}$. With a mixture of batches in proportion to the layers' copy-one tag counts, the remaining exponent is at most $\lambda$ times the expected batch average of $g$. Discard bad batches at additive cost at most $\lambda n^{-8}=o(1)$. By convexity of the exponential it now suffices to bound, uniformly on good batches,
$$
 \mathbb E_Y\exp\left(\frac\lambda m\sum_{a\text{ in batch}} g_{v_a}(Y)\right)
 \le \left(1+(e^{\lambda/m}-1)(3/4)^D\right)^m=1+o(1).
$$
Here bad batches may be assigned the value zero for their average. The inequality follows from $e^{cx}\le 1+(e^c-1)x$ on $[0,1]$, expansion over subsets, and (3). Finally $\lambda/m\le .01D$ for large $n$ and $D/\ln n\to\infty$. Thus $X\ge\mathbb E X/2$ with probability $1-o(1)$.

For candidates in target teams ignore their game against their own team. Every such tag then has probability at most $2p_*$ of any success for fixed labels by deleting one row. The total number of these tags is at most $n/(Gn^3)$ times the copy-one count in layer $A$, so their summed probability is $O(D/(nG))=o(1)$. The relaxed games are all between target teams and independent of the external tests. The expected number of assignments counted by $X$ with such a relaxed winner is therefore $o(\mathbb E X)$. Markov's inequality shows that with probability $1-o(1)$ some assignment has no winner from either layer.

## Reserves and conclusion

The estimates are uniform over our families on the stated high probability events. By Markov's inequality, with probability tending to one at least half the families have an assignment without a winner from either layer. No independence between those families was used.

Select the lists using only the preceding data and the bilinear games, ruling out even relaxed winners. Expose the reserve games last, conditioning on all favoured group sets. Each tree or copy reserve beats an entire such list with probability $2^{-n}$. A group reserve has at most
$$
             (\eta G+1)(n/G+1)=(1+o(1))\eta n
$$
favoured positions, using $DG/n\to\infty$ and $G=o(n)$. Its win probability is at most $2^{-n}$ since its normalized probability is at most $(6/5)^{(1+o(1))\eta n}(1-\eta/2)^{n-(1+o(1))\eta n}<1$. Thus each family has probability at least $(1-2^{-n})^{3\cdot 2^n}$ of no reserve winner, bounded away from zero. These events are independent given the favoured sets by disjointness of all first nodes. With probability tending to one some list therefore has no common predecessor. This proves the claimed converse.

**Arbitrary covers.** More generally, each tag may have its own perturbation space. Suppose there are subspaces $L_1,\ldots,L_q$ of dimension at most $d/100$ each, with total dimension at most $n\min(t,u)/(2000h)$, such that every tag's space lies in some $L_i$. The same conclusion holds. Cluster the $L_i$ instead of the original groups, assigning each tag to one space containing its perturbations. The construction of $W$ still processes target groups according to the original maps $T_i$. In (2) use the candidate tag's own space and in (3) use the target tag's own space, fixed across the independent perturbation draws there. All batch and reserve estimates still use the original groups.

## Sharp rank threshold on the last children

Here is a second obstruction. This one permits a different perturbation space for every candidate tag. Take the same model of maps and messages, fix just one family of paths as above and let $R$ be the maximum codimension in $V$ of the span of the $n$ vectors obtained by choosing the last children. Put
$$
     a=\min(t,u),\qquad \alpha=(\sqrt{D^2+4na}-D)/2.
$$
Then $R/\alpha\to1$ in probability. In particular for $D=o(\sqrt{na})$, even arbitrary tag-specific spaces of dimension $O(D)$ cannot complete the rank on some such list. This conclusion needs no clustering or hypothesis (1).

The $n_i$ first messages in each group are linearly independent with probability at least $1-G2^{.02t-t}$ simultaneously. Condition on satisfactory prefix messages. The prefix images $x_j$ are then independent uniform in $V$, independent of the last maps $T_i$ and child messages. The vectors to be tested have the form $x_j+T_{i_j}z_j$, where $z_j$ ranges over the $2^u$ final messages below its parent.

There are at most $2^{na}$ distinct choices of message tuples. Conditional on the last messages and last maps, any fixed tuple gives $n$ independent uniform vectors. Summing over the possible annihilating subspaces of dimension $l$ shows
$$
          \Pr(R\ge l)\le 2^{na-l(D+l)+l}.
$$
This proves the upper tail above $(1+\epsilon)\alpha$ for fixed $\epsilon>0$.

For the other tail take $l=\lfloor(1-\epsilon)\alpha\rfloor$, $0<\epsilon<1$. Count pairs consisting of one child index per path and one $l$-dimensional subspace $H$ annihilating all the chosen vectors. Let $Z$ be their number. Each pair works with probability $2^{-nl}$. To compute the second moment sample two independent uniform pairs of indices and subspaces before imposing these conditions. Write $k=\dim(H\cap H')$, and let $B_i$ have as rows the $n_i$ differences of the two chosen last messages in group $i$. Put $I=n-\sum_i\operatorname{rank} B_i$. Then
$$
             \frac{\mathbb E Z^2}{(\mathbb E Z)^2}
                         =\mathbb E 2^{kI}.                          \tag{4}
$$
Indeed, the two systems on each $x_j$ have $2l-k$ independent equations if consistent. Consistency requires the $k$ common directions to annihilate the images of every difference. For each group $i$ this costs $2^{-k\operatorname{rank} B_i}$ over $T_i$, proving (4).

The variables $k$ and $I$ are independent. For $1\le j\le l$,
$$
             \Pr(k\ge j)\le 2^{-j(d-2l+j)+j}.                       \tag{5}
$$
For fixed $H$ count ordered independent $j$-tuples in it. Each lies in $H'$ with probability at most $2^{-j(d-l)}$ by taking the ratio of counts of tuples in dimensions $l$ and $d$. An intersection of dimension at least $j$ supplies at least $2^{j(j-1)}$ tuples.

With probability $2^{-u}$ the two child indices coincide, forcing the corresponding difference row to be zero. Otherwise the row is uniform, including the possibility of zero. These trials are independent across rows. The probability a row lies in the span of earlier rows in its group is at most $p_0=2^{-u}+2^{-t/2}$. Counting dependent rows gives
$$
             \mathbb E 2^{jI}\le (1+2^j p_0)^n.                      \tag{6}
$$
For $j\ge 2t$ a better estimate is
$$
             \mathbb E 2^{jI}\le 2^{nj-na+n+G}.                       \tag{7}
$$
In each group condition on the indices, leaving $v\le .02t$ uniform rows and the rest zero. At most $2^{b(v+t)}$ matrices of size $v$ by $t$ have rank $b$, by factoring through dimension $b$. Thus the conditional mean of $2^{-j\operatorname{rank} B_i}$ is bounded by $2^{-tv}\sum_{b\ge0}2^{b(v+t-j)}\le2^{1-tv}$. Averaging over the equal indices and multiplying gives (7), using $2^{-u}+(1-2^{-u})2^{-t}\le 2^{1-a}$.

For clarity, the following estimates sum (5) times the moment bounds over positive $j$.

* For $j\le a/4$, (6) is at most $\exp(2n2^{-a/4})=1+o(1)$ and (5) sums to $o(1)$ since $d-2l\sim n$.
* For $j\ge 2t$, (7) gives a combined base-two logarithm at most $j(D+2l-j)-na+O(n)\le l(D+l)-na+O(n)\le-\epsilon na+O(n)$.
* In the intermediate range, if $u\le t/2$ then $a=u$ and (6) has base-two logarithm at most $n(j-a)_++2n$. For $j\ge a$ this gives the same bound as the preceding case. For $j<a$ the resulting logarithm is at most $-nj+o(nj)+2n$.
* Otherwise $a>t/2$ and $j<2t<4a$. Bound the logarithm in (6) by $n(j-t/2)_++2n$. Together with (5) this gives at most $-n\min(j,t/2)+o(na)+2n\le-na/4+o(na)$.

The sum tends to zero. Thus (4) is $1+o(1)$, proving the rank threshold by the second moment inequality.

Fix $0<\epsilon<1$. In the same forest game, if every tag uses a perturbation space of dimension at most $(1-\epsilon)\alpha$, then the probability of $S_n$ again tends to zero. Indeed $\alpha/a=n/(D+\alpha)\to\infty$, so $\alpha/\ln n\to\infty$. Use the $n$ disjoint families from the first proof. With high probability at least half have a choice losing at least $(1-\epsilon/2)\alpha$ dimensions, by Markov's inequality. Pick one player on each chosen team, without varying labels. Even granting the candidate its own team for free, each candidate tag has success probability at most $2^{1-D-\epsilon\alpha/2}$. The sum over all tags and all chosen lists is $o(1)$. The same independent reserve tests finish the proof. In particular this rules out $D=o(n^{2/3}(\ln n)^{1/3})$ when $t,u=\Theta(n\ln n/D)$ and the per-tag dimension is $O(D)$, subject to the model hypotheses.

## Exact checks

Run [cluster.py](cluster.py) with Python 3.10+ and compare with [cluster.txt](cluster.txt). The finite tests include 14,112 ordered pairs of blocks, with examples where adding a prefix image makes another group exceptional. They check the two-list bound (2) before averaging the right sides, the joint moments (3) on up to three independent vectors, and the rank second moment (4) by direct enumeration of 524,288 instances of the reduced model with independent prefix images and each first child translated to zero. They also check the intersection and moment bounds (5)–(7) with exact rational arithmetic. The small dimensions test the identities independently of the asymptotic size assumptions.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
