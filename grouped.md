# A power saving in Schütte's tournament problem

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order $M\ge n$ has $S_n$ if every $n$ players have a common predecessor, a player beating all of them. Write $f(n)$ for its minimum possible order. We show
$$
             f(n)\le (3+o(1)) n^{39/20}2^n .                         \tag{1}
$$
This leaves open the determination of the order of growth.

## Idea

A main player has a team vector $v$ and a label $x$ of dimension $d$ close to $n$. An interaction involving $w^T x+v^T y$ permits simultaneous translations of the candidates and the targets by a matrix and its transpose. This can save almost $n^2$ bits in the union bound. The obstacle is that a list whose vectors $w$ lie in a proper subspace can make many candidates win together, reducing the probability of at least one success.

Group the teams so that within each group their vectors lie in a low dimensional space. Give each group its own space of perturbations. For a test with enough distinct and well distributed teams, the perturbation space of almost every candidate group completes the span of the test. Its effect on the translations costs only the product of the two small dimensions per group. The same grouping permits separate guard maps with relatively few extra constraints on the translations.

## Parameters and games

Take the integer parameters below, rounding up. All estimates are for sufficiently large $n$. The choices are for slack.
$$
\begin{array}{c|ccccccccc}
 &D&G&u&t&s&L&k&r&R\\\hline
 \text{power of }n &.95&.77&.40&.46&.71&.71&.06&.29&.50
\end{array}
$$
Put $d=n-D$, $V=\mathbb F_2^d$, $H=2^d$, $m=G2^u$ and
$$
 B=\left\lfloor \frac{3nD\,2^n}{mH}\right\rfloor,\qquad
 \eta=\frac{D}{10^4 n},\qquad \theta=\frac{u}{10D},\qquad
 \kappa=\frac{u}{10^6n},\qquad \gamma=\frac{\kappa D}{10^4n}.
$$
Each of $G$ groups contains $2^u$ teams. Each team has $B$ tags, each with one player of each label in $V$. A team in group $i$ has a vector $v$ belonging to a fixed subspace $U_i$ of dimension at most $t$. Group $i$ also has a subspace $K_i$ of dimension at most $s$.

For each pair of tags on different teams, fix an order for the pair independently of labels. For the first team in group $i$ with vector $v$, and the second in group $j$ with vector $w$, the first player of label $x$ beats the second of label $y$ when
$$
              b+(w+a)^T x+(v+a')^T y=1.                              \tag{2}
$$
Here $b$ is a fair bit, $a$ is uniform in $K_i$ and $a'$ is uniform in $K_j$, independently even if $i=j$. Within a team orient games arbitrarily.

Add three populations of $2^n$ players each.

* **Team reserves.** For each team a reserve marks it with probability $\theta$. On marking, the reserve plays one fair game against the entire team. Otherwise it plays a separate fair game against each tag, shared by its labels.
* **Group reserves.** Each chooses a uniform subset of $\lceil\eta G\rceil$ favoured groups. It beats a whole main tag with probability $3/5$ in those groups and $1/2-\eta/4$ elsewhere, separately for each tag.
* **Guards.** For guard $z$ and group $i$ fix a linear map $A_{iz}:V\to\mathbb F_2^k$. Each guard beats main players with probability $(1-\gamma)/2$, separately for each pair of a tag and a value $A_{iz}x$ on that tag.

Guards beat reserves of both types with probability $(1+\kappa)/2$. Games among reserves and games among guards are fair. Marks are independent over pairs of a team reserve and a team. Favoured sets are independent over group reserves. These two arrays are independent of one another. All random choices for games are independent at distinct specified indices, conditional on any choices specifying those indices or probabilities. The order $M$ is $(3+o(1))nD2^n$.

## Fixed data

A set of teams is called admissible when it has size at most $n$ and at most $t/2$ teams in each group. We can arrange all the following conditions simultaneously.

1. For each admissible set $S$ of size at least $d+D/4$, its vectors span a space of codimension at most $R$. For all but at most $L$ groups $i$, their span together with $K_i$ is $V$.
2. For every set $Z$ of at most $n$ guards, in all but at most $L$ groups $i$, at most $2^r$ directions $h\in V$ have $A_{iz}h=0$ for at least $D/10$ members $z$ of $Z$.
3. For each list of at most $n$ main targets, for each represented tag $\tau$ in group $j$ write $Y_\tau$ for the set of label differences from the first label on the tag. Write $e$ for the number of main targets minus the number of represented tags. For
$$
     F(v)=\prod_{\tau}\Pr_{a'\in K_j}
                        [(v+a')\perp Y_\tau]                         \tag{3}
$$
with independent uniform draws in the factors, if $e\le u/8$, the mean of $F(v)$ on the teams of each group is at least $(1-n^{-2})2^{-e}$.

To see this, independently sample $2^u$ uniform messages in $\mathbb F_2^t$ per group and map the messages of group $i$ by a common independent uniform linear map $M_i:\mathbb F_2^t\to V$. Take $U_i=\mathrm{im}(M_i)$ and the images as team vectors. Independently let $K_i$ be spanned by $s$ independent uniform samples of $V$.

For $j\le t/2$ fixed distinct teams in a group, the probability of losing at least $b$ dimensions among their messages is at most $2^j 2^{-b(t-j)}$, by designating $b$ dependent positions in order of exposure. Put $\lambda=D/(100n)$. A union bound over the groups and sets, using $b=\lceil\lambda j\rceil$, works since $\lambda t\gg u$ with ratio tending to infinity. In detail the bound is at most
$$
       G\sum_{1\le j\le t/2} 2^{j(1+u-\lambda t/2)}=o(1).
$$
Hence in any set of condition 1, the sum of local message ranks is at least $d+D/5$. Conditional on such messages the images of their local bases are independent uniform vectors for each fixed set. The probability of codimension at least $R$ is at most $2^{dR-(d+D/5)R}$ by choosing $R$ independent annihilators. There are at most $(m+1)^n=2^{O(n^{1.40})}$ sets and $DR\ge n^{1.45}$. For any fixed acceptable choice of images and one such set, failure of completion by $K_i$ costs at most $2^{R-s}$ per group independently. The probability of some failure of condition 1 at this stage is at most
$$
             (m+1)^n 2^G 2^{(R-s)L}=o(1),
$$
since $sL\ge n^{1.42}$.

For condition 2 take independent uniform maps. For fixed $Z$ and $i$ a violation requires $r$ linearly independent directions each killed by at least $D/10$ specified maps. On linearly independent inputs even the same map has independent uniform values. A union bound over $Z$, exceptional groups, directions and specified subsets costs at most
$$
     (2^n+1)^n\,2^G\,\left(2^{dr+nr-krD/10}\right)^L=o(1),
$$
since $kD/n\to\infty$ and $krDL\ge n^{2.01}$.

Finally condition on the maps $M_i$ and the spaces $K_i$ only, leaving the messages independent. For one uniform $v\in U_i$ and independent $a'$ for the tags, the equations of (3) are at most $e$ homogeneous binary linear equations on their product space. Thus $\mathbb E F(v)\ge2^{-e}$. Hoeffding for $2^u$ samples in $[0,1]$ with tolerance $n^{-2}2^{-e}$ costs at most $\exp(-2^{u-2e}n^{-4})$ per group and list. This permits $2^{O(n^2)}$ choices. This last estimate is unconditional upon averaging, so it combines with the preceding high probability conclusions. Fix all the data.
## Preliminary tests

Fix an ordered list of $n$ distinct players. Let $h$ count reserves of both types and $g$ count guards in a set $Z$. Use $e$ as in condition 3, and let $E$ be the number of main targets minus the number of represented teams. A group is heavy if more than $t/2$ of its teams are represented. Let $J$ count main targets in heavy groups. We need test main candidates only on lists satisfying
$$
      h<D/100,\quad e\le u/8,\quad E<D/100,\quad J<D/100.               \tag{4}
$$
In fact, for each violation we have independent trials from a population outside the list, of size at least $2^{n-1}$. In the following estimates we multiply a single trial's probability of beating the list by $2^n$.

* For $h\ge D/100$ a guard gives at least $(1-\gamma)^n(1+\kappa)^h$. Repeated game indices can only help. The log is at least $\kappa D/200-2n\gamma=\Omega(\kappa D)$.
* For a team reserve we get
$$
      (1-\kappa)^g 2^e
                 \prod_{\rm represented\ teams}(1+\theta(2^{j-1}-1))
          \ \ge\ (1-\kappa)^g 2^{e+\theta(E-e)},
$$
where $j$ counts represented tags on a team and the inequality is weighted arithmetic-geometric mean. If $e>u/8$ or $E\ge D/100$ this is $\exp(\Omega(u))$, since $n\kappa=u/10^6$.
* Suppose $J\ge D/100$ and $e\le u/8$. There are at most $2n/t=o(\eta G)$ heavy groups. A group reserve favours all of them with probability at least $(\eta/2)^{2n/t}=\exp(-o(D))$. At least $J-e$ distinct tags are there. The normalized probability is at least
$$
         \exp(-o(D))(1-\kappa)^g(6/5)^{J-e}(1-\eta/2)^n
                    =\exp(\Omega(D)).
$$

In every case the probability of no such winner is at most $\exp(-n^4)$ for large $n$. Sum over at most $M^n$ lists. We have used unconditional probabilities and will not condition on the outcomes of these tests.

## Sharing games with team reserves

Expose only all mark indicators, the single shared bit for each marked pair of a team reserve and a team, and all favoured group sets. For a list satisfying (4) let $P$ be its set of team reserves. Give a candidate team weight zero if it is represented on the list, if it has more than $u/8$ marks from $P$, or if it loses any such marked game. Otherwise let its weight be $W=2^b$, where $b$ is its number of marks from $P$.

With probability $1-o(1)$, simultaneously for each such list and in each group, the mean of $W F(v)$ over its $2^u$ teams is at least $(1-o(1))2^{-e}$. Indeed, on each unrepresented team the mean of $W$ is the probability of at most $u/8$ marks, since the $2^{-b}$ chance of winning cancels the weight. The expected number of marks is at most $u/1000$, so that probability tends to one by Chernoff. Removing the represented teams costs at most $n2^{-u}$ in the mean of $F(v)$, negligible in condition 3. The variables $W F(v)$ are independent over teams for each fixed list and bounded by $2^{u/8}$. Hoeffding with tolerance $2^{-e}/n$ gives an error at most $\exp(-2^{u-2e-u/4}/n^2)$ per test, sufficient for all lists and groups. Condition on any such exposure.

## A tag of main candidates

For each remaining list let $S$ be the set of all teams represented exactly once outside heavy groups. It is admissible and
$$
                    |S|\ge n-g-h-2E-J\ge n-g-.04D .
$$
If needed, pad $S$ by arbitrary distinct teams to size $\lceil d+D/4\rceil$ while keeping it admissible. This is possible since $G\lfloor t/2\rfloor>n$. Use a fixed padding rule depending only on the team identities. Call a group good if the completion in condition 1 holds for the padded set and the bound in condition 2 holds for $Z$. There are at most $2L=o(\eta G)$ other groups. Writing $a$ for the number of added teams, in a good group
$$
   \operatorname{codim}\big(\langle w:w\text{ from }S\rangle +K_i\big)
              \le a\le \max(0,g-.71D+1).                              \tag{5}
$$
In a good group $i$ test each tag of each team of positive weight. For each label $x$ let $E_x$ be success against the list. Write $q=(1+\gamma)/2$ and let $p_{iz}$ denote the main probability of beating listed group reserve $z$. By (2), a tag with several targets requires agreement on the differences in (3) and one favourable fair bit. Hence
$$
   \Pr(E_x)=p_v=2^{-n} (1+\gamma)^g \,W\,2^eF(v)
              \prod_{\rm listed\ group\ reserves\ }(2p_{iz}).         \tag{6}
$$
The weight accounts for marked games already won. We may ignore tags with $p_v=0$.

Given $E_x$, for each team of $S$ the perturbation added to its vector $w$ in the coefficient of $x$ is still uniform in $K_i$, independently. Indeed its single prescribed win requires one fair bit for every choice of perturbations. For another winner $x+l$ with $l\ne0$, all these perturbed vectors must be perpendicular to $l$. This costs $2^{-|S|}$ if $l\notin K_i^\perp$. Inside $K_i^\perp$ it is impossible unless $l$ also annihilates the vectors of $S$. In addition the new label must win fresh games at the guards $z$ with $A_{iz}l\ne0$.

When $g\le D/2$ we have $a=0$, so
$$
                 T=\sum_{l\ne0}\Pr(E_{x+l}\mid E_x)
                          \le 2^{d-|S|}=o(1).
$$
When $g>D/2$ bound each exceptional direction in condition 2 by one. For the others use (5) and the guard factor to obtain
$$
             T\le 2^r+ q^{g-D/10}(2^a+2^{d-|S|})\le 2^r+o(1).
$$
Indeed $d-|S|\le g-.96D$, $n\log_2(1+\gamma)=o(D)$ and $a\le\max(0,g-.71D+1)$. Write $T_0$ for the appropriate uniform upper bound. The number $X$ of winners on this tag has mean $Hp_v$ and second moment at most $Hp_v(1+T_0)$. Thus $\Pr(X>0)\ge Hp_v/(1+T_0)$.

The arithmetic mean of the last product in (6) over good groups is at least one. For each factor the fraction of favoured groups among the good ones is at most $(1+o(1))\eta$, so the average logarithm is at least
$$
        \ln(1+\eta/2)+(1+o(1))\eta\ln\big((4/5)/(1+\eta/2)\big)>0 .
$$
Use the geometric mean and then the arithmetic mean. All tested tags have independent trials under the exposure above. In particular no tested team is represented, all remaining reserve games used are tag-specific, and distinct tested tags use disjoint unordered tag pairs against the list. Summing the success bounds with the group-wise mean estimate for $WF$ yields probability of no winner among the tested main tags at most
$$
          \exp\left(-(3-o(1))nD\frac{(1+\gamma)^g}{1+T_0}\right).     \tag{7}
$$
For $g>D/2$, $\gamma g=\Omega(n^{.30})$ dominates $r=O(n^{.29})$. For $n^{.65}(\ln n)^2<g\le D/2$ we have $\gamma g=\Omega((\ln n)^2)$ and $T_0=o(1)$. In both ranges we can sum (7) over all $M^n$ lists.

## Translations for the remaining lists

Now $g\le n^{.65}(\ln n)^2$. Fix the identities of the listed guards. Take the linear space of binary $d$ by $d$ matrices $C$ satisfying, for every group $i$,
$$
      C U_i\perp K_i,\qquad C^T U_i\perp K_i,\qquad
                   A_{iz} C^T U_i=0\quad(z\in Z).
$$
Its codimension is at most $Gt(2s+kg)=o(nD)$, since $.77+.46+.71=1.94$ and $.77+.46+.06+.65=1.94$.

Translate every main target label $y$ on a team of vector $w$ by $Cw$. Match the main candidate labels $x$ of vector $v$ by adding $C^T v$. The changes in (2) sum to zero. The guard indices of candidates are unchanged and games against listed reserves are independent of labels. The list still has distinct players. The represented teams, the weights, $S$, the good groups, the within-tag differences and (4) are unchanged. Hence failure of the main tests is constant on each orbit, for every realization of the remaining games.

By condition 1 on $S$ itself its vectors span at least $d-R$ dimensions, as now $|S|\ge d+D/4$. The stabilizer of an ordered list therefore has dimension at most $dR=o(nD)$. Each orbit has size at least $2^{d^2-o(nD)}$. Since $\log_2 M=n+O(\log n)$, the natural log of the number of orbits is at most
$$
          (n^2-d^2+o(nD))\ln 2\le (2\ln 2+o(1))nD.
$$
This is less than the exponent $(3-o(1))nD$ available in (7). The conditional error tends to zero uniformly in the allowed exposures. Adding the exposure and preliminary errors proves (1).

## Finite checks

Run `make grouped` for the [program](grouped.py) and [output](grouped.txt). The dimension-three checks include all 5,280 pairs of a perturbation space and a multiset of four vectors, 462,720 tests of (3) on two repeated tags, guard maps, the cancellation of truncated team weights and an exact joint distribution of successes including two guards. Each of two examples in dimension four enumerates all 65,536 matrices to compare the actual orbits with the dimension bound. These tests are separate from the asymptotic argument.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
