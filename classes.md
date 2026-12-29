# Sharing guard maps in Schütte's tournament problem

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order $M\ge n$ has $S_n$ if every $n$ players have a common predecessor, a player beating all of them. Write $f(n)$ for its minimum possible order. We refine the [grouped construction](grouped.md) and show
$$
                 f(n)=O(n^{11/6}\ln n\,2^n).                         \tag{1}
$$
This leaves open the determination of the order of growth. We give the full argument.

## Idea

A main player has a team vector $v$ and a label $x$ of dimension $d$ close to $n$. An interaction involving $w^T x+v^T y$ permits simultaneous translations of the candidates and the targets by a matrix and its transpose. This can save almost $n^2$ bits in the union bound. The obstacle is that a list whose vectors $w$ lie in a proper subspace can make many candidates win together, reducing the probability of at least one success.

Group the teams so that within each group their vectors lie in a low dimensional space. Give each group its own space of perturbations. For a test with enough distinct and well distributed teams, the perturbation space of almost every candidate group completes the span of the test. Its effect on the translations costs only the product of the two small dimensions per group. In this refinement, many guards share each map. A reserve occasionally marks an entire class of guards, so repeated classes on the target list help it win. We also estimate a sum of conditional probabilities over a subspace, without requiring that every nonexceptional direction be separated by almost all guards. This permits guard maps with just logarithmically many rows.

## Parameters and games

Take the integer parameters below, rounding up. All estimates are for sufficiently large $n$.
$$
\begin{gathered}
 D=n^{5/6}\ln n,\qquad G=10^6\sqrt n,\qquad u=n^{1/3},\qquad
 t=L=v_0=\sqrt n,\\
 s=n^{5/6}\sqrt{\ln n},\qquad R=n^{3/5},\qquad k=\log_2 n .
\end{gathered}
$$
Put $d=n-D$, $V=\mathbb F_2^d$, $H=2^d$, $m=G2^u$ and
$$
 B=\left\lfloor \frac{4nD\,2^n}{mH}\right\rfloor,\qquad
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
* **Guards.** Split them into $2^{v_0}$ equal classes. For class $c$ and group $i$ fix a linear map $A_{ic}:V\to\mathbb F_2^k$. Each guard of class $c$ beats main players with probability $(1-\gamma)/2$, separately for each pair of a tag and an index $(x+K_i^\perp,A_{ic}x)$ on that tag. The first entry is a coset. It is already preserved by the first two translation constraints below. Only the maps are shared within a class. These game choices are independent for different guards.

Each reserve of either type independently marks each guard class with probability $\phi=v_0/(10n)$. The guards beat this reserve with probability $w_0=(1+\kappa)/2$, using one shared game throughout each class marked by this reserve, and a separate game for each guard otherwise. Games among reserves and games among guards are fair. All marks and favoured group sets are independent. Random choices for games are independent at distinct specified indices, conditional on any choices specifying those indices or probabilities. The order $M$ is $(4+o(1))nD2^n$.

## Fixed data

A set of teams is called admissible when it has size at most $n$ and at most $t/2$ teams in each group. We can arrange all the following conditions simultaneously.

1. For each admissible set $S$ of size at least $d+D/4$, its vectors span a space of codimension at most $R$. For all but at most $L$ groups $i$, their span together with $K_i$ is $V$.
2. Put $q=(1+\gamma)/2$. For every admissible $S$ and every set $C$ of guard classes, $D/3\le c_0=|C|\le n$, form
$$
      N_i(S)=\big(K_i+\langle w:w\text{ from }S\rangle\big)^\perp.
$$
In all but at most $L$ groups $i$, either $\dim N_i(S)>c_0-D/4$ or
$$
 \sum_{l\in N_i(S)\setminus\{0\}}
          q^{|\{c\in C:A_{ic}l\ne 0\}|}
                    \le 2^{\lceil\gamma c_0\rceil}+1.
$$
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
Hence in any set of condition 1, the sum of local message ranks is at least $d+D/5$. Conditional on such messages the images of their local bases are independent uniform vectors for each fixed set. The probability of codimension at least $R$ is at most $2^{dR-(d+D/5)R}$ by choosing $R$ independent annihilators. There are at most $(m+1)^n=2^{O(n^{4/3})}$ sets and $DR\ge n^{43/30}$. For any fixed acceptable choice of images and one such set, failure of completion by $K_i$ costs at most $2^{R-s}$ per group independently. The probability of some failure of condition 1 at this stage is at most
$$
             (m+1)^n 2^G 2^{(R-s)L}=o(1),
$$
since $sL/(nu)\to\infty$.

For condition 2 fix all main team data and choose independent uniform maps for every class and group. Fix $S,C,i$ with $\dim N_i(S)\le c_0-D/4$. Denote the summands in condition 2 by $p_l$. Their expected sum is at most
$$
     2^{c_0-D/4} \big(q+(1-q)2^{-k}\big)^{c_0}\le 2^{-D/5}
$$
since $n\gamma=o(D)$ and $n2^{-k}\le1$. For any linearly independent directions the weights are independent, because the evaluations of each random linear map on those inputs are independent. Set $r=\lceil\gamma c_0\rceil$. The expected sum of products of weights over ordered linearly independent $r$-tuples is at most $2^{-Dr/5}$. If the sum of weights exceeds $2^r+1$, every independent prefix of length less than $r$ leaves total weight greater than one outside its span, as each summand is at most one. Iteration then makes the sum of products greater than one. Markov's inequality bounds the failure probability in this group by $2^{-Dr/5}$.

The maps are independent across groups. Summing over choices, failure anywhere costs at most
$$
   \sum_{D/3\le c_0\le n}
              (m+1)^n 2^{v_0 c_0+G-D\gamma c_0 L/5}=o(1),
$$
because $D\gamma\asymp(\ln n)^2$, $L=v_0$ and $D L\ge n^{4/3}\ln n$.

Finally condition on the maps $M_i$ and the spaces $K_i$ only, leaving the messages independent. In each test fix the identities of the targets, including their labels, independently of these messages. For one uniform $v\in U_i$ and independent $a'$ for the tags, the equations of (3) are at most $e$ homogeneous binary linear equations on their product space. Thus $\mathbb E F(v)\ge2^{-e}$. Hoeffding for $2^u$ samples in $[0,1]$ with tolerance $n^{-2}2^{-e}$ costs at most $\exp(-2^{u-2e}n^{-4})$ per group and list. This permits $2^{O(n^2)}$ choices. This last estimate is unconditional upon averaging, so it combines with the preceding high probability conclusions. Fix all the data.

## Preliminary tests

Fix an ordered list of $n$ distinct players. Let $h$ count reserves of both types and $g$ count guards. Write $C$ for the set of represented guard classes. Put $c_0=|C|$. Use $e$ as in condition 3, and let $E$ be the number of main targets minus the number of represented teams. A group is heavy if more than $t/2$ of its teams are represented. Let $J$ count main targets in heavy groups. We need test main candidates only on lists satisfying
$$
      h<D/100,\quad e\le u/8,\quad E<D/100,\quad J<D/100,\quad
      g-c_0<D/100.                                                     \tag{4}
$$
In the following estimates we multiply a single trial's probability of beating the list by $2^n$.

**Guards as candidates.** For $h\ge D/100$ we need to account for sharing within guard classes. Expose just the reserve marks on guard classes and the corresponding shared outcomes. For a fixed set of $h$ listed reserves, give a class weight zero if marked by more than $v_0/8$ of these reserves or if it loses any such marked game. Otherwise, with $b$ these marks, give weight $w_0^{-b}$. These weights over the classes are independent, bounded by $2^{v_0/8}$, and of mean equal to the probability of at most $v_0/8$ marks, which tends to one by Chernoff since the expected number is at most $v_0/10$. Hoeffding shows that the mean weight is at least $1/2$ for all choices simultaneously with probability $1-o(1)$. Indeed the error per choice is $\exp(-\Omega(2^{3v_0/4}))$, and there are at most $2^{O(n^2)}$ choices.

Condition on any such exposure. Each unlisted guard has normalized success probability at least its class weight times
$$
       (1-\gamma)^n(1+\kappa)^h\ge \exp(\kappa D/200-2n\gamma)
                                      =\exp(\Omega(\kappa D)).
$$
Repeated game indices can only help. The remaining trials are independent for these guards, including within a class, and each class retains at least half its members. Since $\kappa D$ grows faster than $\ln n$, the probability of failure for any one such list is at most $\exp(-n^4)$.

**Reserves as candidates.** Return to unconditional probabilities. In either population the trials outside the list are independent, with at least $2^{n-1}$ candidates. Each reserve has a normalized factor at least
$$
        (1-\kappa)^g 2^{\phi(g-c_0)}
$$
from playing listed guards, relative to $2^{-g}$. Indeed for $j$ listed guards of the same class, sharing multiplies the independent probability by $(2/(1-\kappa))^{j-1}$ when that class is marked. Apply weighted arithmetic-geometric mean to the two possibilities and multiply over classes.

* For a team reserve we therefore get at least
$$
   (1-\kappa)^g 2^{\phi(g-c_0)+e}
                 \prod_{\rm represented\ teams}(1+\theta(2^{j-1}-1))
          \ \ge\ (1-\kappa)^g 2^{\phi(g-c_0)+e+\theta(E-e)},
$$
where $j$ counts represented tags on a team. If $e>u/8$, $E\ge D/100$ or $g-c_0\ge D/100$ this is $\exp(\Omega(u))$, since $n\kappa=u/10^6$ and $\phi D/u\to\infty$.
* Suppose $J\ge D/100$ and $e\le u/8$. Specify $\lceil\eta G\rceil$ favoured groups to contain as many heavy groups as possible. They include at least $D/100$ main targets. Indeed either all heavy groups fit, or we capture at least $\eta Gt/2\ge 50D$ targets. A group reserve chooses this subset with probability at least $2^{-G}=\exp(-o(D))$. At least $D/100-e$ distinct tags are there. The normalized probability is at least
$$
          2^{-G}(1-\kappa)^g(6/5)^{D/100-e}(1-\eta/2)^n
                    =\exp(\Omega(D)).
$$

In both cases failure has probability at most $\exp(-n^4)$ for large $n$. Sum the guard and reserve bounds over at most $M^n$ lists, paying the guard-class exposure error only once. We will not condition on the outcomes of these tests.

## Sharing games with team reserves

Expose only the team reserves' mark indicators on main teams, the single shared bit for each marked pair of a team reserve and a team, and all favoured group sets. For a list satisfying (4) let $P$ be its set of team reserves. Give a candidate team weight zero if it is represented on the list, if it has more than $u/8$ marks from $P$, or if it loses any such marked game. Otherwise let its weight be $W=2^b$, where $b$ is its number of marks from $P$.

With probability $1-o(1)$, simultaneously for each such list and in each group, the mean of $W F(v)$ over its $2^u$ teams is at least $(1-o(1))2^{-e}$. Indeed, on each unrepresented team the mean of $W$ is the probability of at most $u/8$ marks, since the $2^{-b}$ chance of winning cancels the weight. The expected number of marks is at most $u/1000$, so that probability tends to one by Chernoff. Removing the represented teams costs at most $n2^{-u}$ in the mean of $F(v)$, negligible in condition 3. The variables $W F(v)$ are independent over teams for each fixed list and bounded by $2^{u/8}$. Hoeffding with tolerance $2^{-e}/n$ gives an error at most $\exp(-2^{u-2e-u/4}/n^2)$ per test, sufficient for all lists and groups. Condition on any such exposure.

## A tag of main candidates

For each remaining list let $S$ be the set of all teams represented exactly once outside heavy groups. It is admissible and
$$
                    |S|\ge n-g-h-2E-J\ge n-g-.04D .
$$
If needed, pad $S$ by arbitrary distinct teams to size $\lceil d+D/4\rceil$ while keeping it admissible. This is possible since $G\lfloor t/2\rfloor>n$. Use a fixed padding rule depending only on the team identities. Call a group good if the completion in condition 1 holds for the padded set and, when $g>D/2$, the alternative in condition 2 holds for the original $S,C$. There are at most $2L$ other groups. Writing $a$ for the number of added teams, in a good group
$$
   \operatorname{codim}\big(\langle w:w\text{ from }S\rangle +K_i\big)
              \le a\le \max(0,g-.71D+1).                              \tag{5}
$$
In a good group $i$ test each tag of each team of positive weight. For each label $x$ let $E_x$ be success against the list. Recall $q=(1+\gamma)/2$ and let $p_{iz}$ denote the main probability of beating listed group reserve $z$. By (2), a tag with several targets requires agreement on the differences in (3) and one favourable fair bit. Hence
$$
   \Pr(E_x)=p_v=2^{-n} (1+\gamma)^g \,W\,2^eF(v)
              \prod_{\rm listed\ group\ reserves\ }(2p_{iz}).         \tag{6}
$$
The weight accounts for marked games already won. We may ignore tags with $p_v=0$.

Given $E_x$, for each team of $S$ the perturbation added to its vector $w$ in the coefficient of $x$ is still uniform in $K_i$, independently. Indeed its single prescribed win requires one fair bit for every choice of perturbations. For another winner $x+l$ with $l\ne0$, all these perturbed vectors must be perpendicular to $l$. This costs $2^{-|S|}$ if $l\notin K_i^\perp$. Inside $K_i^\perp$ it is impossible unless $l$ also annihilates the vectors of $S$. In addition the new label must win fresh games at all guards when $l\notin K_i^\perp$, by the coset index. Inside $K_i^\perp$ it must win at least one fresh game per represented guard class $c$ with $A_{ic}l\ne0$.

When $g\le D/2$ we have $a=0$, so
$$
                 T=\sum_{l\ne0}\Pr(E_{x+l}\mid E_x)
                          \le 2^{d-|S|}=o(1).
$$
When $g>D/2$, $c_0\ge g-D/100\ge D/3$. By (5), $\dim N_i(S)\le a\le c_0-D/4$. Thus condition 2 applies to the directions in $N_i(S)$. The contribution from outside $K_i^\perp$ is at most $2^{d-|S|}q^g=o(1)$ since $d-|S|\le g-.96D$ and $n\gamma=o(D)$. This gives
$$
             T\le 2^{\lceil\gamma c_0\rceil}+1+o(1).
$$
Write $T_0$ for the appropriate uniform upper bound. The number $X$ of winners on this tag has mean $Hp_v$ and second moment at most $Hp_v(1+T_0)$. Thus $\Pr(X>0)\ge Hp_v/(1+T_0)$.

The arithmetic mean of the last product in (6) over good groups is at least one. For each factor the fraction of favoured groups among the good ones is at most $\lceil\eta G\rceil/(G-2L)\le 1.01\eta$ for large $n$, so the average logarithm is at least
$$
        \ln(1+\eta/2)+1.01\eta\ln\big((4/5)/(1+\eta/2)\big)>0 .
$$
Use the geometric mean and then the arithmetic mean. All tested tags have independent trials under the exposure above. In particular no tested team is represented, all remaining reserve games used are tag-specific, and distinct tested tags use disjoint unordered tag pairs against the list. Since $4(G-2L)/G>3$, summing the success bounds with the group-wise mean estimate for $WF$ yields probability of no winner among the tested main tags at most
$$
          \exp\left(-(3-o(1))nD\frac{(1+\gamma)^g}{1+T_0}\right).     \tag{7}
$$
For $g>D/2$, $g\gamma=\Omega((\ln n)^2)$ and
$$
             g\ln(1+\gamma)-\lceil\gamma c_0\rceil\ln 2
             \ge (1-\ln 2-o(1))g\gamma .
$$
Thus we can sum (7) over all $M^n$ lists in this range.

## Translations for the remaining lists

Now $g\le D/2$. Count separately for each $g$. For the guard classes on a given list take the linear space of binary $d$ by $d$ matrices $P_0$ satisfying, for every group $i$,
$$
      P_0 U_i\perp K_i,\qquad P_0^T U_i\perp K_i,\qquad
                   A_{ic} P_0^T U_i=0\quad(c\in C).
$$
Its codimension is at most $Gt(2s+kg)=o(nD)(1+\gamma g)$, uniformly since $Gt=O(n)$, $s=o(D)$ and $k=o(\gamma D)$.

Translate every main target label $y$ on a team of vector $w$ by $P_0 w$. Match the main candidate labels $x$ of vector $v$ by adding $P_0^T v$. The changes in (2) sum to zero. The guard indices of candidates are unchanged, including the cosets since $P_0^T v\in K_i^\perp$ and games against listed reserves are independent of labels. The list still has distinct players. The represented guard classes $C$, the represented teams, the weights, $S$, the good groups, the within-tag differences and (4) are unchanged. Hence failure of the main tests is constant on each orbit, for every realization of the remaining games. The orbits partition each family with fixed $g$ by applying the action separately in the disjoint families with fixed $C$.

By condition 1 on $S$ itself its vectors span at least $d-R$ dimensions, as now $|S|\ge d+D/4$. The stabilizer of an ordered list therefore has dimension at most $dR=o(nD)$. Each orbit has size at least $2^{d^2-Gt(2s+kg)-dR}$. Since $\log_2 M=n+O(\log n)$, the natural log of the number of orbits for this $g$ is at most
$$
          \big(n^2-d^2+O(n\log n)+Gt(2s+kg)+dR\big)\ln 2
                   \le (2\ln 2+o(1))nD(1+\gamma g).
$$
By Bernoulli's inequality the exponent available in (7) is at least $(3-o(1))nD(1+\gamma g)$, exceeding that logarithm by at least $nD$ for large $n$. Summing over $g$ gives conditional error tending to zero uniformly in the allowed exposures. Adding the exposure and preliminary errors proves (1).


## Checks and scope

Run `make classes grouped` with Python 3.10+ for the [new checks](classes.py), their [output](classes.txt) and the [earlier checks](grouped.py). The new checks include both uses of the marked guard classes, independent tuples of lengths two and three, a joint law testing the two parts of the guard index and an exhaustive test of the index under translations in dimension four. In the example the contribution from outside $K_i^\perp$ rises from $54/125$ to $136/125$ if the coset is omitted, exceeding the bound $108/125$. These calculations check finite identities. The result is asymptotic and the choice of constants requires extremely large $n$.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
