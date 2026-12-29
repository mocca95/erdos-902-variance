# Counting repetitions across levels of nested teams in Schütte's tournament problem

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order at least $n$ has property $S_n$ if every $n$ players have a common predecessor, a player beating all of them. Write $f(n)$ for the minimum possible order. We show
$$
          f(n)=O\!\left(n^{5/3}\ln n\,2^n\right).                  \tag{1}
$$
The order of growth remains open. Samuel Korsky's [Theorem 1.1](https://hexagonmath.org/pdf/2612.10986v2#page=1) gives a stronger upper bound without the logarithm. This note gives a different construction.

## Idea

We refine the [nested team construction](tree.md), counting repetitions at every level in one test. We give the full argument. Candidates in the first layer use a bilinear game against both layers. This gives many translations preserving a failed test, so the union bound can count orbits. The second layer can play differently against itself, and handles lists with many repeated teams or many auxiliary players.

The teams are leaves of rooted trees. A node has a message, the team vector coming from all the messages on its path. To estimate the rank of the team vectors on a target list, we use one representative per initial node, then differences between siblings at the next level, and so on. With suitable sharing of games, the second layer and auxiliary players can handle lists with too many repetitions at any level. Thus when later messages come from much larger families, only a small number of differences are needed.

There is a second requirement. If several targets have the same tag, a successful candidate must pass some linear equations involving its team vector. Those equations could rule out all the choices at the very first level. We add smaller copies of the tree with the messages on an initial segment set to zero. A copy with a long zero segment is penalized in some games so that we can bound how often it occurs on a target list. When needed for candidates, it recovers both the penalty and its smaller population by satisfying many equations automatically.

## Parameters and players

Let $y=\ln n$. Take $n$ sufficiently large. Round integer parameters up as they are defined. Put
$$
 D=10^{25}n^{2/3}y,\quad t=10^{24}ny/D,\quad G=10^6n/t,\quad
 s=10^{-10}D/y,\quad R=D/y^{3/2},\quad L=G/1000 .
$$
Start with $b_1=\lceil 10^9 y\rceil$, double at every step, and stop at the first $b_m\ge 10^{25}ny/D$. Put $u=b_m$, $b_0=0$, $a=\sum_{k=1}^m b_k<2u$ and $H=2^d$ with $d=n-D$. Write $V=\mathbb F_2^d$. We use
$$
 m\le 2y,\quad u=o(D),\quad G=o(D),\quad R=o(s),\quad
 \frac{DR}{nu}\to\infty,\quad \frac{sL}{nu}>10^{16},\qquad 2Gmts<.001nD.             \tag{2}
$$
The other parameters are
$$
 C=10^{18},\quad N_k=Cny/b_k,\quad \ell=\lceil 40\log_2 n\rceil,
 \quad \eta=D/(10^4n),\quad \kappa=10^7 y/D.
$$
Use the real thresholds $N_k$ without rounding. For (2), $Gt=(10^6+o(1))n$, $s\sim10^{-10}D/y$ and $u<2\cdot10^{25}ny/D$. In particular $N_m\le10^{-7}D$, $N_m=\Theta(D)$, $\eta G\to\infty$ and $\kappa=o(\eta)$.

There are two layers $A,B$, each divided into $G$ groups. In each group put one copy of a tree for every index $j\in\{1,\ldots,m\}$. In all copies every node at depth $k-1$ has $2^{b_k}$ children at depth $k$, for $1\le k\le m$. Leaves are teams. Every team in copy $j$ has cost parameter $q=b_{j-1}$. A node of positive depth carries a message in $\mathbb F_2^t$, zero at depths $k<j$. The concatenation of the $m$ messages on a path determines its team vector $v$ via a common linear map $M_i:\mathbb F_2^{mt}\to V$ for group $i$ across both layers and all copies. Put $U_i=\mathrm{im}(M_i)$. Group $i$ also has a perturbation space $K_i\le V$ of dimension at most $s$.

Put $T_A=4nD$ and $T_B=1$. Each team of cost $q$ in layer $X$ has
$$
      \left\lfloor \frac{T_X 2^n}{G 2^a H}\,2^{-q/100}\right\rfloor
$$
tags, each with a player of every label $x\in V$. A tag includes its team identity. Rounding gives relative error $o(1)$ uniformly, since $u=o(D)$. Add three populations of $2^n$ reserves each. The order is $M=(4+o(1))nD2^n$, as the factors $2^{-q/100}$ sum to $1+o(1)$ over copies.

## Games

Draw independently at distinct specified indices, conditional on any choices specifying the indices or probabilities. Orient games within one team arbitrarily.

**The bilinear game.** For two tags on different teams with at least one team from $A$, fix an order independent of labels. If the first has vector $v$ and group $i$ and the second vector $w$ and group $i'$, the first player of label $x$ beats the second of label $z$ when
$$
                   b+(w+c)^Tx+(v+c')^Tz=1.                             \tag{3}
$$
Draw one fair bit $b$ and independent uniform $c\in K_i$, $c'\in K_{i'}$ per unordered tag pair.

**Between distinct teams of $B$.** For every unordered pair of distinct nodes at depth $k\ge1$ in the forest of $B$, mark either direction with probability $p_k=b_k/(10^9 n)$ each or leave it unmarked. In a game between teams use the first depth with distinct nodes and a mark on their pair. A mark $U\to W$ means that each player below $U$ plays one game against the entire subtree of $W$, independently for different players below $U$. The arrow specifies sharing only. If there was no mark on the two paths, repeat the rule on the pair of tags with probability $\rho=D/(10^8 n)$ for each direction. Absent any mark use independent games for every pair of players. In every case the probability of a player of cost $q$ beating one of cost $q'$ is
$$
                        r(q,q')=\frac{1+(q'-q)/(10^5 n)}{2}.
$$
This is consistent with the sharing, since every positive-depth node lies in just one copy.

**Reserves.** Games among reserves are fair and separate for each pair.

* Each tree reserve marks nodes of $A$ at all depths $1\le k\le m$, independently, with probability $\theta_k=b_k/(100D)$ at depth $k$. Use the first marked node on the path, playing one fair game with its entire subtree. If none is marked, use one fair game per tag.
* Each copy reserve beats each tag of $A$ of cost $q$ with probability $(1+q/(10^5 D))/2$, separately per tag.
* Against either of the preceding kinds of reserve every player of $B$ has an independent game and wins with probability $(1+\kappa)/2$.
* Each group reserve chooses a uniform subset of $\lceil\eta G\rceil$ favoured groups. It wins against $A$ and $B$ with probability $3/5$ in those groups and $1/2-\eta/4$ elsewhere. For $A$ use one game per tag, for $B$ a separate game against each player.

Throughout, one game per tag means a common outcome for all labels on that tag.

## Uniform rank estimates

A set $S$ of teams from the two layers is admissible if it has size at most $n$, at most $t/2$ teams per group and meets the following bounds in **each** layer.

* Let $E_k$ be the number of teams in the set from that layer minus the number of their distinct nodes at depth $k$. Require $\sum_k b_k E_k\le Cny$.
* The sum of the costs $q$ of teams from the layer across all groups is at most $Cny$.

Give the messages at all active depths $k\ge j$ independent uniform values in $\mathbb F_2^t$. Take the $M_i$ independent uniform linear maps and each $K_i$ the span of $s$ independent uniform vectors, independently of everything else. With probability $1-o(1)$ every admissible $S$ of size at least $d+D/4$ spans a space of codimension at most $R$ in $V$, and adjoining $K_i$ completes that span to $V$ for all but at most $L$ groups $i$.

First consider the vectors of messages, separately in each group. At depth $k$ use the following rows of length $t$.

1. For copies starting at $j=k$, use the message of every distinct depth-$k$ node represented.
2. In copies starting at $j<k$, for each represented node at depth $k-1$ select one represented child as reference and use the difference from it for every other represented child.

There are as many rows in total over all depths as there are teams. Each row is the depth-$k$ block of a full path vector, or of a difference of two full path vectors, with all earlier blocks zero. For this, choose any team of $S$ below each specified child. Hence the rank of all path vectors in the group is at least the sum of the row ranks over depths, by taking independent rows at each depth and looking at the earliest nonzero block of a combination.

For a fixed selection of $r\ge1$ rows at a given depth and group these rows are independent uniform random vectors, as is seen by conditioning on the reference messages. There are at most $2^{8b_k r}$ selections, since a node address in the group costs at most $\log_2(2m)+\sum_{l\le k}b_l+1\le 3b_k$ bits and each row needs at most two addresses and a type bit. For $r\le t/2$ the probability of losing at least $b=\lceil 40 b_k r/t\rceil$ dimensions is at most $2^r 2^{-b(t-r)}$ by designating dependent positions in order of exposure. A union bound over selections, $r$, groups and depths tends to zero since $b_1\ge 10^9 y$.

Let $r_k$ count rows at depth $k$ across the groups. We have $r_1\le n$. For $k>1$ the first rule uses at most the number of teams of copy $k$ across layers and the second at most the sum across layers of the excesses at depth $k-1$. Since $b_k=2b_{k-1}$, the two aggregate bounds of admissibility give
$$
       (40/t)\sum_k b_k r_k\le (40/t)(nb_1+8Cny)<D/100
$$
for the loss in the sum of local ranks.
Conditioning on satisfactory messages, the images of local bases for any one such $S$ are independent uniform vectors. When $|S|\ge d+D/4$ there are at least $d+D/5$ basis vectors. Choosing $R$ independent annihilators gives probability at most $2^{-DR/5}$ of codimension at least $R$. There are at most $(2Gm2^a+1)^n\le2^{3nu}$ sets. After successful maps are fixed, failure of completion by $K_i$ costs at most $2^{R-s}$ per group independently. The final union bound is $2^{3nu+G+(R-s)L}=o(1)$ by (2).

## Preliminary tests

Fix an ordered list of $n$ distinct players. Let $g$ count its players of $B$ and $h=h_T+h_G$ its reserves, with $h_G$ group reserves and $h_T$ of all other kinds. For each layer $X$ write $e_X$ for its number of listed players minus the number of their tags, and $E_{X,k}$ for the analogous excess over distinct nodes at depth $k$. Let $Z_X$ be the sum of the costs $q$ over all listed players from that layer. Call a layer regular on the list if
$$
       e_X\le u/1000,\qquad \sum_k b_k E_{X,k}\le Cny,\qquad Z_X\le Cny.
$$
In particular regularity implies $E_{X,m}\le N_m$.
A group is heavy if more than $t/2$ teams of the two layers combined are represented. Let $J$ count all listed players in either layer in heavy groups. We normalize win probabilities for an entire list by multiplying by $2^n$.

Except for a total probability $o(1)$ of failure of the reserve tests, it suffices to treat lists satisfying
$$
                      A\text{ is regular},\qquad J<D/1000.             \tag{4}
$$
Indeed, a tree reserve outside the list has normalized probability at least
$$
     (1-\kappa)^g\,2^{e_A+\frac12\sum_k\theta_k(E_{A,k}-e_A)}.
$$
To see this, condition on its marks. A first mark at a node with $r$ represented tags saves $r-1$ fair games. Such a first mark occurs with probability $\theta_k\prod_{l<k}(1-\theta_l)\ge\theta_k/2$ since $\sum_l\theta_l=o(1)$. At depth $k$ the sum of $r-1$ over represented nodes is $E_{A,k}-e_A$. Take expectations and apply Jensen's inequality to the exponential. The bound exceeds $n^{10}$ if $e_A>u/1000$ or $\sum_k b_k E_{A,k}>Cny$, since $\kappa n=10^7ny/D$ and $\sum_k \theta_k E_{A,k}=\sum_k b_k E_{A,k}/(100D)$. If $e_A\le u/1000$ but $Z_A>Cny$, a copy reserve has normalized probability at least
$$
              (1-\kappa)^g\exp((Z_A-u e_A)/(2\cdot10^5D))>n^{10}.
$$
Indeed, discarding repeats within a tag loses at most $u e_A$ in the cost sum and $u^2=o(ny)$.

If $J\ge D/1000$ and $e_A\le u/1000$, specify $\lceil\eta G\rceil$ favoured groups capturing as many heavy groups as possible. They contain at least $D/1000$ targets. Either all heavy groups fit or we have captured at least $\eta Gt/2\ge50D$ targets. Only repetitions within tags of $A$ can reduce the number of distinct favoured games. A group reserve chooses that subset with probability at least $2^{-G}$ and thus has normalized probability at least
$$
             2^{-G}(6/5)^{D/1000-e_A}(1-\eta/2)^n
                    =\exp(\Omega(D))
$$
by $G,u=o(D)$. Each test uses at least $2^{n-1}$ independent trials, enough to sum the errors over $M^n$ lists. We do not condition on the outcomes of these tests.

Expose just the favoured group sets and work uniformly for every realization. Put $P_i=\prod_z 2p_{iz}$, where $z$ runs over listed group reserves and $p_{iz}$ is the probability that a player of either layer from group $i$ beats $z$. For any set of at least $G-L$ groups the arithmetic mean on that set satisfies
$$
                    \operatorname{mean} P_i \ge \exp(\eta h_G/5).
                    \tag{5}
$$
For each factor at most $\lceil\eta G\rceil/(G-L)\le1.01\eta$ of those groups are favoured for large $n$. The mean logarithm is at least
$\ln(1+\eta/2)+1.01\eta\ln((4/5)/(1+\eta/2))\ge\eta/5$.
Sum and use the arithmetic-geometric mean inequality. Also $P_i\le\exp(D/20000)$.

## The common second moment estimate

Use candidates only below depth-one nodes that contain no listed player. For layer $A$ candidates take as bilinear targets all listed players from the two layers. For layer $B$ candidates take just the listed players of $A$ as bilinear targets. Write $e$ for the excess over distinct tags among the bilinear targets. For each represented bilinear tag $\tau$ in group $i'$ write $Y_\tau$ for the differences from its first listed label. Put
$$
          F(v)=\prod_\tau\Pr_{c'\in K_{i'}}[(v+c')\perp Y_\tau].        \tag{6}
$$
The draws are uniform and independent between tags. A candidate of vector $v$ beats $r$ bilinear targets with probability $2^{-r+e}F(v)$ since each tag requires agreement on the differences and a single favourable fair bit.

Let $S$ consist of the teams represented just once among the bilinear targets outside heavy groups. In the applications below all layers contributing to $S$ are regular, so $S$ is admissible. If necessary pad $S$ by distinct teams to size $\lceil d+D/4\rceil$, keeping it admissible. Use fresh depth-one nodes of copy one in available groups, possible since $G\lfloor t/2\rfloor>n$ and $2^{b_1}>n$. Use a fixed rule depending only on the team identities. Assuming the uniform rank estimates, call a group good if completion by $K_i$ holds for the padded set. With $a_0$ added teams, in every good group $i$ we have
$$
          \dim(K_i+\langle w:w\text{ from }S\rangle)^\perp\le a_0.
$$

On a candidate tag of a good group let $D_x$ mean success of label $x$, possibly with an independent thinning test. Conditional on $D_x$ of positive probability, each perturbation added to a vector $w$ in $S$ in the coefficient of $x$ is still uniform in $K_i$, independently. A single prescribed win requires one fair bit for every choice of perturbations. For another winner $x+l$, $l\ne0$, all those perturbed vectors must be perpendicular to $l$. This costs $2^{-|S|}$ if $l\notin K_i^\perp$. Inside $K_i^\perp$ it is impossible unless $l$ also annihilates the vectors of $S$. If the conditional probability of all the games outside (3) and any extra test for the second winner is at most $Q$, independently of the games in (3), we have
$$
           \sum_{l\ne0}\Pr(D_{x+l}\mid D_x)
             \le Q(2^{d-|S|}+2^{a_0}-1).                            \tag{7}
$$
We use this estimate conditional on the sharing choices specified below. When the bound is $o(1)$ uniformly, the second moment inequality for the number of successes on the tag gives probability at least $(1-o(1))H\Pr(D_x)$ of some success, as the marginal probability is the same for every label. Tags with zero probability require no estimate.

## Choosing a copy and averaging over its tree

Here is the estimate that permits many levels. Fix a list, a layer and a group $i$ of candidates. For now fix only the maps $M_i$ and perturbation spaces across groups, leaving the messages random. Fix identities and labels of the targets independently of these messages. In (6) use $v=M_i z$ for a concatenated message $z\in\mathbb F_2^{mt}$. Write the equations of (6) in the form $Az+Bc'=0$, where $c'$ is a uniform element of the product of the target perturbation spaces, and use $w=\operatorname{rank} B$. Let $T$ be $A$ followed by projection modulo $\mathrm{im}(B)$ and $r=\operatorname{rank}T$. Then
$$
           F(M_i z)=2^{-w}\mathbf1_{Tz=0},\qquad w+r\le e.             \tag{8}
$$
For $0\le k\le m$ let $r_k$ be $r$ minus the rank of the restriction of $T$ to the blocks after $k$. Thus $r_0=0$ and $r_m=r$.

We assume $e\le u/8$. If there is a $k$ with $r_k>b_k/8$, take the largest such $k$ and use copy $j=k+1$. Otherwise use copy $j=1$. The last depth cannot violate the bound. Write $q=b_{j-1}$. The first $j-1$ blocks vanish, so the prefix permits completion to $Tz=0$. Given a prefix through depth $k-1$ permitting completion, the probability of still permitting completion after sampling block $k\ge j$ is
$$
                    2^{-\Delta_k},\qquad \Delta_k=r_k-r_{k-1}.
$$
Indeed, project the new equations modulo the image of the later blocks. They form a consistent system of rank $\Delta_k$ on the new block. Put $\Delta_k=0$ for $k<j$. We have $\Delta_k\le b_k/8$ at every depth and $\sum_k\Delta_k=r-r_{j-1}$. In particular
$$
                   r_{j-1}\ge q/8.                                  \tag{9}
$$

We shall use nonnegative weights $W_k$ at depth $k$ and the path product $W=\prod_k W_k$ on leaves. At the first depth give zero weight to nodes containing listed players, at most $n$ children per root. At each parent with a positive path product and a prefix permitting completion suppose that, conditionally on the previous stages, the active child messages remain uniform and the other children's weights are independent across children, independent of their own messages, with
$$
             0\le W_k\le 2^{b_k/8},\qquad
             \mathbb E W_k\ge \alpha_k\ge 1/n.                        \tag{10}
$$
Here and below the pairs of child weights and messages are jointly independent across siblings. The choices giving the weights can depend on previous stages. The numbers $\alpha_k$ are deterministic for the test. Then, except with probability at most $\exp(-n^5)$ for the given list, layer and group, the mean over the leaves of the chosen copy satisfies
$$
               \operatorname{mean} W\,2^e F(v)
                   \ge (1-o(1))2^{r_{j-1}}\prod_k\alpha_k.             \tag{11}
$$
In fact the mean over children of $W_k$ times the indicator of permitting completion has expectation at least $(1-n2^{-b_1})\alpha_k 2^{-\Delta_k}$. Hoeffding with tolerance $n^{-2}\alpha_k2^{-\Delta_k}$ bounds the conditional error per parent by
$\exp(-2^{b_k/2}n^{-6})$. This permits even $2^{O(n^2)}$ choices, since $b_1\ge 10^9 y$. Apply the bounds successively, multiplying the averages by the earlier path products and summing over parents. The errors in the multiplicative factors accumulate to $o(1)$. At the final level use (8) and $e-w\ge r$ to get (11).

The probability estimate for (11) conditions on the maps and spaces alone before exposing messages and the relevant weights. It is uniform in those maps and spaces. Thus it can be combined by a union bound with the rank estimates without requiring conditional independence after the ranks are fixed.

## Testing layer $A$

Assume (4) and in addition
$$
                     h<D/1000,\qquad B\text{ is regular}.             \tag{12}
$$
Here $e=e_A+e_B\le u/8$, and
$$
          |S|\ge n-h-2E_{A,m}-2E_{B,m}-J\ge n-.003D.
$$
No padding is needed. Equation (7) applies with $Q=1$ and gives $o(1)$.

Expose the tree reserves' marks on $A$ and outcomes of their first marked games. At a depth-$k$ node count only marks from listed tree reserves with no mark on an earlier node of the current path. Take $W_k=2^b$ if there are at most $b_k/100$ such marks and the node wins all $b$ corresponding games. Take weight zero otherwise, with the depth-one exclusions as above. The chance $2^{-b}$ cancels $2^b$ in the expectation. Conditionally on earlier stages the expected number of counted marks is at most $b_k/10^5$, so Chernoff gives (10) with $\alpha_k=1-n^{-3}$ for large $n$. We can use (11) simultaneously for every such list and group, at total error $o(1)$. Condition on the messages, maps, spaces and exposures satisfying the estimates for layer $A$ and the rank estimates.

In a good group, on a positive-weight team in the chosen copy the success probability for one label is
$$
                 2^{-n} P_i W 2^e F(v)(1-q/(10^5D))^{h_C},
$$
where $h_C$ counts listed copy reserves. The last factor is at least $2^{-q/1000}$ since $h_C\le D$. Thus (9) pays for it and the population factor $2^{-q/100}$ in (11). The remaining trials on the tested tags are independent. In particular every remaining reserve game used is tag-specific and every unordered tag pair in (3) has a unique tested tag. By (5), (7) and (11), the probability of no success is at most
$$
             \exp(-(4-o(1))(G-L)nD/G)\le \exp(-3nD).                 \tag{13}
$$

Take the linear space of binary $d$ by $d$ matrices $P$ satisfying
$$
                    P U_i\perp K_i,\qquad P^T U_i\perp K_i
                    \qquad(1\le i\le G).
$$
Its codimension is at most $2Gmts$. Translate each listed label in either layer by $Pw$ on its team of vector $w$ and match candidate labels in $A$ by adding $P^Tv$. The changes in (3) cancel, and the games of $A$ candidates against reserves are unchanged across labels. All counts, differences, chosen copies, weights, good groups and tested tags are unchanged. In particular (8) and the copy selection depend on the target labels only through within-tag differences. Failure of the restricted test of layer $A$ is constant on each orbit for every realization of the remaining games.

By the rank bound on $S$, listed vectors span at least $d-R$ dimensions, so the stabilizer of an ordered list has dimension at most $dR$. The logarithm of the number of orbits is at most
$$
      (n^2-d^2+2Gmts+dR+O(n\log n))\ln 2<2nD
$$
by (2). Together with (13) this gives conditional error $o(1)$ uniformly on the required exposures.

## The marks used by layer $B$

Return to (4), now with (12) failing. We test layer $B$ against the entire list, using (3) just against layer $A$, so $e=e_A$. We use a union bound over all lists. The messages and games used for the weights will be estimated for a fixed list as in (11), without conditioning on successful tests in $A$. Here
$$
 |S|\ge n-g-h-2E_{A,m}-J\ge n-g-h-.002D,\qquad
 a_0\le \max(0,g+h-.748D+1).                                        \tag{14}
$$

For a candidate path compare each successive node with the distinct nodes at that depth of the listed $B$ targets still remaining. Remove all targets of a node whenever its pair is marked. Finally compare a candidate tag with the remaining distinct listed tags. A forward arrow points from the candidate unit to the listed unit, a reverse arrow the other way. At any one stage let $j_a$ count the still present targets on unit $a$, and put
$$
             f=\sum_{a\text{ forward}}(j_a-1),\qquad
             b=\sum_{a\text{ reverse}}j_a .
$$
Use $z=p_k$ and $B_*=b_k/10^5$ at depth $k$, or $z=\rho$ and $B_*=D/100$ at the tag stage. We always require $b\le B_*$. For independent marks at that stage,
$$
 \Pr(b\le B_*)\ge .99,\qquad
 \Pr(b\le B_*,\ f\ge2\ell)\ge 1/n
       \quad\text{if}\quad z\sum_a(j_a-1)\ge 20\ell.                  \tag{15}
$$
Indeed $\mathbb E b\le nz\le .001 B_*$. If some $j_a-1\ge2\ell$, require a forward mark there, with probability $z\ge 2/n$ for large $n$, and bound the reverse count on the other units by Markov. Otherwise $\operatorname{Var} f\le 2\ell\mathbb E f$, so Chebyshev bounds the probability of falling below $2\ell$ by $10/81$ when the mean is at least $20\ell$. Combine this with the reverse estimate.

At each depth $k$ expose the node marks for these comparisons and only the outcomes of the reverse games against the listed players. If $b\le B_*$ and the node wins all reverse games, take
$$
          W_k=\prod_{a\text{ reverse}} r(q,q_a)^{-j_a},
$$
where $q_a$ is the cost of the listed node. Otherwise take zero weight. Use the same first-depth exclusions as in (10). These exclusions separate all tested paths from all target paths, so the pairs used at a depth are fresh and independent across siblings and their games are independent of messages. Each reverse game is one game per listed player shared across the whole candidate node. The win probability cancels the displayed weight, which is at most $3^{B_*}\le2^{b_k/8}$. Thus (10) holds with $\alpha_k=.99$.

**The cumulative forward savings.** Write $f_k$ for $f$ at depth $k$, and $F_{\rm tree}=\sum_k f_k$. If $\sum_k b_k E_{B,k}>Cny$, retain only paths with $F_{\rm tree}\ge2\ell$. We show that, in all cases, with probability of error at most $G\exp(-n^5)$ for this fixed list, the mean in every group satisfies
$$
           \operatorname{mean}\mathbf1_{\rm retained} W\,2^{e_A}F(v)
                         \ge n^{-2}2^{r_{j-1}}.                       \tag{16}
$$

To prove this, consider a parent as in (10), and put $Y_k=W_k$ times the indicator of permitting completion. Let $E'_k$ be the excess over distinct depth-$k$ nodes among the targets remaining on the parent path. Conditionally on the history, for each child other than the first-depth exclusions,
$$
 .99\cdot 2^{-\Delta_k}\le\mathbb E Y_k\le 2^{-\Delta_k},\qquad
 \mathbb E(Y_k f_k)\ge .99\cdot 2^{-\Delta_k}p_k E'_k .
$$
For the last inequality, sum the contributions when each given unit is marked forward. The reverse bound still has probability at least $.99$ on the other units by Markov, and reverse win probabilities cancel the weights.

As in (11), the two empirical means over children are within $n^{-2}2^{-\Delta_k}$ of their conditional means simultaneously at all these parents, except with probability at most $\exp(-n^5)$ per group. Indeed the variables are bounded by $n2^{b_k/8}$ and Hoeffding costs at most $\exp(-2^{b_k/2}n^{-6})$ per average. The excluded children at the first depth are assigned zero in both means. Hence the average of $Y_k$ is at least $.98\cdot 2^{-\Delta_k}$. For a fixed realization satisfying these bounds, descend the tree with child probabilities proportional to $Y_k$. The conditional expected $f_k$ in this descent is at least $.9p_k E'_k-2n^{-2}$.

Suppose $\sum_k b_k E_{B,k}>Cny$. Until the cumulative forward savings reach $2\ell$, the remaining excess $E'_k$ is at least
$$
                      E_{B,k}-2\ell-2u/10^5 .
$$
Indeed, a forward node holding $j_a$ targets can remove at most $j_a-1$ from the excess at any finer depth or over tags. Reverse removals cost at most their numbers of targets. On a positive-weight path these sum to at most $2u/10^5$. If the descent had probability less than $1/n$ of reaching $2\ell$, its expected $F_{\rm tree}$ would be at most $2\ell+1$, since $F_{\rm tree}\le n$. But by the conditional bounds, summing over the stages before reaching $2\ell$ gives expectation at least
$$
    .9(1-1/n)\sum_k p_k(E_{B,k}-2\ell-2u/10^5)_+-2mn^{-2}
                  >2\ell+1,
$$
since $\sum_k p_k E_{B,k}>Cy/10^9$ and $u^2=o(ny)$. Thus retained paths have probability at least $1/n$ under this descent.

For every path of positive descent probability the product of its $Y_k$ divided by $2^a$ equals its descent probability times the product of the child averages encountered. That product of averages is at least $.98^m 2^{-r+r_{j-1}}$. Summing over the retained paths and using (8), together with $.98^m/n\ge n^{-2}$, proves (16).

## Finishing the test of $B$

Condition on all the maps, spaces, messages, favoured groups, and the node exposures for this list, assuming the rank and average bounds hold. For a candidate tag on a retained path of positive weight in the chosen copy of a good group, draw its remaining tag marks. Always require $b\le D/100$. If $e_B>u/1000$ but $F_{\rm tree}<2\ell$, require also $f\ge 2\ell$ for these tag marks. In this case the remaining excess over tags is at least $u/1000-2\ell-2u/10^5\ge u/2000$, by the same removal bound. Since $\rho u/2000\ge20\ell$, the probability of meeting the requirements is at least $1/n$ by (15). Fix such marks temporarily without exposing the tag games.

Let $F_*$ and $B_{\rm rev}$ be the sums of $f$ and $b$ over all stages, including tags. The product
$$
                    I(q)=\prod_{a\text{ listed player in }B}2r(q,q_a)
$$
uses all listed players in $B$ separately. A forward mark on a unit of multiplicity $j_a$ gives an extra factor $r(q,q_a)^{-(j_a-1)}$ for success. Write $U$ for the product of those factors over all forward marks. We have $U\ge2^{F_*/2}$ for large $n$. To control the second moment, accept a winning label only with probability $\min(1,2^\ell/U)$ using fresh independent trials for every candidate player in this fixed-list analysis. Put $D_*=\min(U,2^\ell)$. Then
$$
       \Pr(D_x)=2^{-n} P_i (1+\kappa)^{h_T}
                  W\,2^{e_A}F(v) I(q)D_* .                           \tag{17}
$$
Reverse node games have already been won, accounted for by $W$. Reverse tag games are still random and are shared across candidate labels. Either $\sum_k b_k E_{B,k}>Cny$ or $e_B>u/1000$ guarantees $D_*=2^\ell$.

For a second label all reserve games are fresh. Every game against $B$ except the reverse games is fresh as well, and so is the thinning test. The factor outside (3) in (7) is
$$
  Q=2^{-g-h}P_i(1+\kappa)^{h_T} I(q)D_*
            \prod_{a\text{ reverse at any stage}}r(q,q_a)^{-j_a}
     \le 2^{-g-h+.03D}.
$$
Indeed $B_{\rm rev}\le 2u/10^5+D/100$, each inverse factor per target is at most three, $\ln I(q)\le u/10^5$, $\kappa n=o(D)$ and $P_i\le\exp(D/20000)$. By (14) the first term in (7) is at most $2^{-.968D}$, and the second is zero if $a_0=0$ and at most $2^{-.718D+1}$ otherwise. The probability of at least one accepted winner on this tag is therefore at least $(1-o(1))H\Pr(D_x)$.

For all sufficiently large $n$,
$$
                    I(q)\ge 2^{-q/1000}\exp(Z_B/(2\cdot10^5 n)).
$$
For each factor use $\ln(1+x-z)\ge x/2-2z$ for small nonnegative $x,z$. Thus (9) pays for the candidate penalty and the factor $2^{-q/100}$ in the tag population in every chosen copy. Let $c_*=\ell$ if $\sum_k b_k E_{B,k}>Cny$ or $e_B>u/1000$, and zero otherwise. Average the tag bound over the allowed tag marks, costing at most a factor $n$. By (5), (16) and (17) the sum of success probabilities over the tested tags is at least
$$
             \frac{2^{c_*}}{2n^3}(1+\kappa)^{h_T}
               \exp\!\left(\eta h_G/5+Z_B/(2\cdot10^5 n)\right).
$$
This exceeds $n^6$ if $c_*=\ell$. Otherwise failure of (12) means $h\ge D/1000$ or $Z_B>Cny$. In the first case the reserve factors are at least $\exp(\kappa h/2)$ and in the second the last exponential factor is at least $\exp(Cy/(2\cdot10^5))$. Each gives the same conclusion.

The tested tags are independent under the node exposure. A forward node mark gives each candidate player a fresh game, the reverse node results are fixed, and the remaining tag marks and games have disjoint indices on distinct tested tags. Failure for the list has probability at most $\exp(-n^6)$ apart from the errors for (16) and the uniform rank estimates. Sum over the at most $M^n$ lists, paying the uniform rank error only once. Combining with the reserve and $A$ tests gives total error $o(1)$ and proves (1).

## Finite checks

Run `make forest tree layers grouped` with Python 3.10+ for [the new program](forest.py), [its output](forest.txt) and the earlier checks for [nested teams](tree.py), [two layers](layers.py) and [the bilinear game](grouped.py). The new checks include exact first-mark savings on 511 player subsets, 990 conditional moment tests and 10,773 removal histories. In a tree of 16,384 leaves the program compares direct summation against weighted descent with different normalizing factors on different paths. The finite parameters are for checking identities and inequalities. The proof of (1) is asymptotic and requires very large $n$.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
