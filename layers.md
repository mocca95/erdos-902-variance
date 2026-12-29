# Two layers of teams in Schütte's tournament problem

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament on at least $n$ players has property $S_n$ if every $n$ distinct players have a common predecessor, a player who beats them all. For the minimum order $f(n)$ of such a tournament we prove
$$
                 f(n)=O\!\left(n^{7/4}\sqrt{\ln n}\,2^n\right).
                 \tag{1}
$$
This gives an upper bound. The order of growth remains open.

## Why two layers?

We use a layer $A$ of main teams and a smaller layer $B$ of teams with the same algebraic structure. In every game involving $A$ and another team, translating the target labels by a matrix and the candidate labels by its transpose can preserve the outcome. This allows us to reduce the number of lists tested against $A$ by a factor close to $2^{n^2}$. It works even when many of the targets belong to $B$.

The symmetry need only hold for candidates in $A$. Within $B$ we can therefore use a different tournament. Occasionally a player has one game against a whole team or a whole tag. Repetitions on the target list then make a common win more likely. Sharing in the opposite direction costs independence among candidates. We treat that cost at two scales. A shared result across a candidate team is accounted for by averaging weights over many teams. Sharing across just a tag is handled by the second moment within that tag. Against the reserves, every player of $B$ has fresh games. These features allow $B$ to handle lists with many reserves or many repetitions in $B$ by a union bound over all lists.

## Parameters and players

Take $n$ sufficiently large. Round the following integer parameters up, in order, and use natural logarithms except where a base is indicated.
$$
\begin{gathered}
 D=10^{11} n^{3/4}\sqrt{\ln n},\qquad
 u=10^{14} n\ln n/D,\qquad t=10^3nu/D,\qquad
 G=10^6n/t,\\
 s=10^{-10}D,\qquad L=G/1000,\qquad R=\sqrt n\ln n,\qquad
 \ell=20\log_2 n .
\end{gathered}
$$
Set $d=n-D$, $V=\mathbb F_2^d$, $H=2^d$ and $m=G2^u$. Write
$$
 \eta=\frac{D}{10^4 n},\qquad \theta=\frac{u}{10D},\qquad
 \kappa=p=\frac{10^6\ln n}{D},\qquad \rho=\frac{D}{10^5 n}.
$$
In particular $u\gg\ln n$, $u=o(D)$, $D=o(n)$, $G,t=\Theta(\sqrt n)$, $\eta G\to\infty$ and $\kappa=o(\eta)$. We use
$$
 \frac{n p}{u}\le 10^{-8},\qquad
 \frac{sL}{nu}\longrightarrow 10^6,\qquad
 \frac{2Gts}{nD}\longrightarrow 2\cdot 10^{-4}.
 \tag{2}
$$

There are $G$ groups. Each group contains $2^u$ teams of $A$ and $2^u$ other teams of $B$. Each team in $A$ has $\lfloor 4nD\,2^n/(mH)\rfloor$ tags, each team in $B$ has $\lfloor 2^n/(mH)\rfloor$ tags, and every tag contains one player of each label $x\in V$. A team in group $i$ has a vector $v\in U_i$ where $U_i\le V$ has dimension at most $t$. There is also a perturbation space $K_i\le V$ of dimension at most $s$. We choose these spaces and vectors below. Add two populations of $2^n$ reserves each. Thus $|B|=(1+o(1))2^n$ and the total order is $M=(4+o(1))nD2^n$.

## Games

Orient games within one team arbitrarily. All choices at distinct specified indices are independent, conditional on any choices specifying the indices or probabilities. A fair game means a uniform choice of the winner.

**Games between teams involving $A$.** For two tags on different teams with at least one team from $A$, fix an order of the tags independently of labels. If the first has vector $v$ and group $i$, and the second vector $w$ and group $j$, the first player of label $x$ beats the second of label $y$ when
$$
                   b+(w+a)^Tx+(v+a')^Ty=1.
                   \tag{3}
$$
Use one fair bit $b$ and independent uniform $a\in K_i$, $a'\in K_j$ per unordered pair of tags. Even when $i=j$ the two perturbations are independent.

**Games between teams of $B$.** For every unordered pair of distinct teams in $B$, mark one of the two directions with probability $p$ each, leaving the pair unmarked with probability $1-2p$. A mark $U\to W$ means that each player in $U$ plays one fair game against all players in $W$, independently for different players in $U$. The arrow specifies sharing only.

For unmarked team pairs, repeat this rule separately on each pair of tags across the teams, with probability $\rho$ for each direction. For a mark $\tau\to\sigma$, each player in $\tau$ has one independent fair game against the entire tag $\sigma$. If neither direction is marked, use separate fair games for every pair of players.

**Reserves.** Games among reserves are fair, one per pair.

* Each team reserve independently marks each team of $A$ with probability $\theta$. It plays one fair game against the whole team if marked, and otherwise one fair game per tag, shared across the labels of that tag. Each player in $B$ beats this reserve with probability $(1+\kappa)/2$, independently for every player and reserve.
* Each group reserve chooses a uniform subset of $\lceil\eta G\rceil$ favoured groups. It wins against $A$ and $B$ with probability $3/5$ in those groups and $1/2-\eta/4$ elsewhere. For $A$ it plays one game per tag. For $B$ it plays a separate game against every player.

## Fixed spaces and vectors

Call a set of teams from the two layers admissible if it has size at most $n$ and contains at most $t/2$ teams in each group. We require two properties.

1. For each admissible set $S$ of size at least $d+D/4$, its vectors span a subspace of codimension at most $R$. For all but at most $L$ groups $i$, adjoining $K_i$ to this span gives $V$.
2. Consider a list of at most $n$ players from the two layers. Let $e$ be its length minus its number of represented tags. For each represented tag $\tau$ in group $j$, let $Y_\tau$ be the set of label differences from its first listed label. Write
$$
 F(v)=\prod_{\tau}\Pr_{a'\in K_j}\big[(v+a')\perp Y_\tau\big],
 \tag{4}
$$
where the draws are uniform and independent between tags. If $e\le u/8$, the mean of $F(v)$ on the teams of each layer in each group is at least $(1-n^{-2})2^{-e}$.

To obtain them, give every team an independent uniform message in $\mathbb F_2^t$. In each group $i$ use a common independent uniform linear map $M_i:\mathbb F_2^t\to V$ to produce the team vectors, and take $U_i=\mathrm{im}(M_i)$. Independently span each $K_i$ by $s$ independent uniform vectors in $V$.

For $j\le t/2$ fixed teams in a group, losing at least $b$ dimensions among their messages has probability at most $2^j 2^{-b(t-j)}$, by designating $b$ dependent positions in the order of exposure. Put $\lambda=D/(100n)$ and take $b=\lceil\lambda j\rceil$. The union bound is at most
$$
            G\sum_{1\le j\le t/2}2^{j(2+u-\lambda t/2)}=o(1)
$$
since $\lambda t/2\ge 5u$. Thus for sets in property 1 the sum of local message ranks is at least $d+D/5$. Conditional on such messages, the images of their local bases are independent uniform vectors for each fixed set. Choosing $R$ independent annihilators gives probability at most $2^{-DR/5}$ of codimension at least $R$. There are at most $(2m+1)^n=2^{(1+o(1))nu}$ sets and $DR/(nu)\to\infty$. Next, fixing successful images, failure of completion by $K_i$ costs at most $2^{R-s}$ per group independently. The union bound at this stage is
$$
                    (2m+1)^n 2^G 2^{(R-s)L}=o(1)
$$
by (2) and $R=o(s)$.

For property 2, condition only on the $M_i$ and $K_i$, leaving all messages independent. Fix a list of player identities, including labels. For uniform $v\in U_i$ the equations in (4) are at most $e$ homogeneous binary linear equations on the product space of $v$ and the perturbations. Thus $\mathbb E F(v)\ge 2^{-e}$. Hoeffding's inequality for $2^u$ independent samples in $[0,1]$ with tolerance $n^{-2}2^{-e}$ costs at most $\exp(-2^{u-2e}n^{-4})$ per test. This permits $2^{O(n^2)}$ lists and groups. Averaging this bound and combining the error probabilities proves simultaneous existence. Fix all the data.

## Preliminary tests and a bound for group reserves

Fix an ordered list of $n$ distinct players. Let $h_T,h_G$ count its team and group reserves, $h=h_T+h_G$, and let $g$ count its players from $B$. For $X=A,B$, write $e_X$ for the number of listed players of $X$ minus the number of their tags, and $E_X$ for the same excess over teams. A group is heavy if it has more than $t/2$ represented teams from the two layers combined. Let $J$ count all listed players of $A$ and $B$ in heavy groups. Call a probability of success normalized when multiplied by $2^n$.

Except for a total probability $o(1)$ of failure of the reserve tests, it suffices to treat lists satisfying
$$
                   e_A\le u/32,\qquad E_A<D/1000,\qquad J<D/1000 .
                   \tag{5}
$$
Indeed, a team reserve outside the list has normalized probability at least
$$
 (1-\kappa)^g 2^{e_A}
 \prod_{\text{represented teams of }A}
        \big(1+\theta(2^{j-1}-1)\big)
 \ \ge\ (1-\kappa)^g 2^{e_A+\theta(E_A-e_A)},
$$
where $j$ counts the represented tags of a team. The inequality is weighted arithmetic-geometric mean. This gives $\exp(\Omega(u))$ if either of the first two bounds fails, since $\kappa n\le 10^{-8}u$.

If the first bound holds but $J\ge D/1000$, specify $\lceil\eta G\rceil$ favoured groups to capture as many heavy groups as possible. They contain at least $D/1000$ targets of the two layers. Indeed, either all heavy groups fit, or the chosen groups contain at least $\eta Gt/2\ge 50D$ targets. A group reserve chooses that subset with probability at least $2^{-G}$. Only the repetitions within tags of $A$ can reduce the number of distinct favoured games. The normalized probability is at least
$$
               2^{-G}(6/5)^{D/1000-e_A}(1-\eta/2)^n
                    =\exp(\Omega(D)),
$$
since $G,u=o(D)$ and $\ln(6/5)/1000>1/20000$.

In each case there are at least $2^{n-1}$ independent trials outside the list. The failure probability is at most $\exp(-n^4)$ per list, sufficient for all $M^n$ lists. We do not condition on the outcomes of these tests.

For the other tests expose the favoured group sets and work uniformly for every realization. Put
$$
    P_i=\prod_{\text{listed group reserves }z} 2q_{iz},
$$
where $q_{iz}$ is the probability that a player of either layer from group $i$ beats $z$. For any set of at least $G-L$ groups the arithmetic mean of $P_i$ on that set satisfies
$$
                    \operatorname{mean} P_i \ge \exp(\eta h_G/5).
                    \tag{6}
$$
Indeed, for each factor at most $\lceil\eta G\rceil/(G-L)\le 1.01\eta$ of those groups are favoured for large $n$. The mean logarithm is at least
$$
 \ln(1+\eta/2)+1.01\eta\ln\big((4/5)/(1+\eta/2)\big)\ge\eta/5 .
$$
Sum over the factors and apply the arithmetic-geometric mean inequality. Also $P_i\le\exp(D/20000)$ for every $i$.

## The common second moment estimate

In either layer use only candidates on teams absent from the list. Let $S$ be an admissible set of teams represented exactly once against which candidates use (3). If necessary pad $S$ by distinct teams to size $\lceil d+D/4\rceil$ keeping it admissible. This is possible since $G\lfloor t/2\rfloor>n$. Use a fixed rule depending only on the team identities. Call a group good if the completion in property 1 holds for the padded set. With $a_0$ added teams, in every good group $i$ we have
$$
 \dim \big(K_i+\langle w:w\text{ from }S\rangle\big)^\perp\le a_0 .
 \tag{7}
$$

For a fixed candidate tag in a good group let $E_x$ mean success of label $x$, possibly with an extra independent random test specified later. A target tag governed by (3) requires the equations of (4) and one favourable fair bit. These give probability $2^{-r+e}F(v)$ on $r$ such targets with excess $e$ over tags. Given $E_x$ of positive probability, the perturbation added to each vector $w$ in $S$ in the coefficient of $x$ remains uniform in $K_i$, independently. A single prescribed win requires one fair bit for every choice of perturbations.

For another winner $x+l$, $l\ne 0$, those perturbed vectors must all be perpendicular to $l$. This costs $2^{-|S|}$ if $l\notin K_i^\perp$. Inside $K_i^\perp$ it is impossible unless $l$ also annihilates the vectors of $S$. Suppose the conditional cost of all games outside (3) and any extra test for the second winner is at most $Q$, independently of the games in (3). Then by (7)
$$
       \sum_{l\ne 0}\Pr(E_{x+l}\mid E_x)
       \le Q\left(2^{d-|S|}+2^{a_0}-1\right).
       \tag{8}
$$
We will apply (8) conditional on any necessary sharing choices. Whenever the right side is $o(1)$ uniformly, the probability of some success in the tag is at least $(1-o(1))H\Pr(E_x)$, as the marginal probability is the same for every label. This follows by the second moment inequality for the number of successes. Tags with zero probability require no estimate.

## Testing layer $A$

In addition to (5), suppose
$$
                    h<D/1000,\qquad e_B\le u/32,\qquad E_B<D/1000 .
                    \tag{9}
$$
Now $S$ consists of all teams represented just once outside heavy groups, in either layer. Thus
$$
          |S|\ge n-h-2E_A-2E_B-J\ge n-.006D .
$$
No padding is needed. Equation (8) applies with $Q=1$ and gives $o(1)$.

Expose also the marks of team reserves on $A$ and the outcomes of their marked games. Give an unrepresented candidate team weight $W=2^b$ if it has at most $u/8$ marks from the listed team reserves and wins all those $b$ games. Otherwise give it weight zero, also assigning zero to represented teams. With probability $1-o(1)$, simultaneously for every such list and in each group,
$$
            \operatorname{mean}_{A} W F(v)\ge (1-o(1))2^{-e},
            \qquad e=e_A+e_B,
            \tag{10}
$$
using all targets in the two layers for (4). In fact, for an unrepresented team the mean weight is the probability of at most $u/8$ marks, as the win probability $2^{-b}$ cancels $2^b$. This tends to one by Chernoff since the expected number is at most $u/10000$. Removing represented teams costs at most $n2^{-u}$ in the mean of $F(v)$, negligible in property 2. The variables $W F(v)$ are independent over candidate teams for each fixed list and bounded by $2^{u/8}$. Hoeffding with tolerance $2^{-e}/n$ gives an error at most $\exp(-2^{u-2e-u/4}/n^2)$ per test, sufficient for all lists and groups.

Condition on any such exposure. In a good group a candidate of positive weight on a team of vector $v$ succeeds with probability
$$
                         2^{-n} P_i W 2^e F(v).
$$
All tested tags have independent trials. No tested team is represented and each remaining random choice belongs to a unique candidate tag in the games against the list. By (6), (8) and (10), summing the success bounds over the tested tags gives probability of failure at most
$$
                    \exp\big(-(4-o(1))(G-L)nD/G\big)
                    \le \exp(-3nD).
                    \tag{11}
$$

For counting lists take the linear space of binary $d$ by $d$ matrices $C$ satisfying, in every group $i$,
$$
                      C U_i\perp K_i,\qquad C^T U_i\perp K_i .
$$
Its codimension is at most $2Gts$. Translate each target label $y$ in either layer by $Cw$ on its team of vector $w$. Match the candidate labels $x$ of $A$ by adding $C^T v$. The changes in (3) cancel, and games of candidates against reserves are unchanged. The list retains distinct players, and all its counts, good groups, differences in (4), weights and tested tags are unchanged. Thus failure of the tests of $A$ is constant on each orbit for every realization of the remaining games.

By property 1 on $S$, the vectors of the listed teams span at least $d-R$ dimensions. The stabilizer of an ordered list has dimension at most $dR$. Thus the logarithm of the number of orbits is at most
$$
     \big(n^2-d^2+2Gts+dR+O(n\log n)\big)\ln 2 < 2nD
$$
for large $n$, by (2). This and (11) give conditional error $o(1)$, uniformly in the allowed exposures.

## A marking estimate

For a fixed candidate team or tag, consider the pairs it forms with the corresponding target units, of positive multiplicities $j_1,\ldots,j_r$ with $\sum j_a\le n$. For each pair independently, mark forward or reverse with probability $z$ each, or leave unmarked. Forward means an arrow from the candidate unit to the target unit. Define
$$
 F_*=\sum_{\text{forward }a}(j_a-1),\qquad
 b_*=\sum_{\text{reverse }a}j_a .
$$
For $z=p$ take $b_{\max}=u/1000$, and for $z=\rho$ take $b_{\max}=D/100$. In either case
$$
 \Pr(b_*\le b_{\max})\ge .99,\qquad
 \Pr(b_*\le b_{\max},\ F_*\ge\ell)\ge n^{-1}
 \quad\text{if}\quad z\sum_a(j_a-1)\ge 10\ell .
 \tag{12}
$$
In fact $\mathbb E b_*\le nz\le .001 b_{\max}$, so Markov gives the first bound. If some $j_a-1\ge\ell$, require a forward mark there, with probability $z$, and use the same Markov bound on the others. Both $p$ and $\rho$ exceed $2/n$ for large $n$. Otherwise $F_*$ has variance at most $\ell\mathbb E F_*$, so Chebyshev gives probability at most $10/81$ of falling below $\ell$ when its mean is at least $10\ell$. Combining with the reverse bound proves (12).

## Testing layer $B$

Now assume (5) holds and (9) fails. We can use a separate union bound over all lists. Work conditional only on the favoured group sets at first. The set $S$ now consists of the teams of $A$ represented just once outside heavy groups. Thus
$$
        |S|\ge n-g-h-2E_A-J\ge n-g-h-.003D,\qquad
        a_0\le \max(0,g+h-.747D+1).
        \tag{13}
$$
Use (4) for the targets from $A$ only, so $e=e_A$.

**Team marks.** For each unrepresented candidate team of $B$ expose its team marks against the represented teams of $B$, and the outcomes on reverse marks only. Write $f,b$ for $F_*,b_*$ in (12) with $z=p$. Require $b\le u/1000$ and, if $E_B\ge D/1000$, also require $f\ge\ell$. These mark conditions have probability at least $1/n$ since $pD/1000\ge10\ell$ for large $n$. Assign weight $W=2^b$ if the requirements hold and the candidate team wins all $b$ reverse games. Assign zero otherwise and to represented teams. Again the chance $2^{-b}$ cancels the weight, so each unrepresented team has mean weight at least $1/n$.

For every group, except with probability at most $\exp(-n^5)$ for this fixed list and group,
$$
                   \operatorname{mean}_{B} W F(v)\ge 2^{-e_A}/(2n).
                   \tag{14}
$$
Indeed, property 2 and the loss of at most $n2^{-u}$ give mean expectation at least $(1-o(1))2^{-e_A}/n$. These weighted variables are independent across unrepresented teams because each exposed pair has one represented and one unrepresented team. They are bounded by $2^{u/1000}$. Apply Hoeffding with tolerance $2^{-e_A}/(3n)$, using $e_A\le u/32$ and $u\gg\ln n$. Condition on any such exposure satisfying (14).

**Tag marks.** In an unrepresented candidate team of positive weight in a good group, consider one candidate tag. On the team pairs left unmarked, use (12) with $z=\rho$ for the represented target tags there. Denote the two sums by $f',b'$. Always require $b'\le D/100$. If $e_B>u/32$ and $f<\ell$, also require $f'\ge\ell$. In this case the excess over tags remaining on unmarked team pairs is at least
$$
                      e_B-b-f\ge u/40 .
$$
Indeed reverse team marks remove at most $b$ targets and forward team marks remove an excess over tags of at most $f$. Since $\rho u/40\ge 10\ell$, the probability of satisfying the tag requirements is at least $1/n$ in every case. The tag marks are fresh at this stage.

**Capping the gain.** Fix any such tag marks for the moment. For a fixed label, forward marks at the two levels save $f+f'$ independent fair wins against $B$. Reverse team games have already been won. Reverse tag games have yet to be won and are shared by all labels on the candidate tag. To control the second moment even when a forward mark saves almost all the games, accept a winning label only with additional probability
$$
                       2^{-(f+f'-\ell)_+}
$$
using fresh independent trials for each candidate player (tag and label) in the analysis of this fixed list. Put $c=\min(f+f',\ell)$. For this thinned success event,
$$
          \Pr(E_x)=2^{-n} P_i (1+\kappa)^{h_T}
                    W\, 2^{e_A} F(v)\, 2^c .
          \tag{15}
$$
Whenever $E_B\ge D/1000$ or $e_B>u/32$, the requirements on the marks ensure $c=\ell$.

Given this success, another label must win fresh games at all listed reserves. Against $B$ the $b+b'$ reverse results are shared. There are $g-b-b'-f-f'$ fresh fair games for the new label, and the thinning test is equivalent to $(f+f'-\ell)_+$ further fresh fair wins. The factor outside (3) in (8) is therefore
$$
 Q=2^{-g-h+b+b'+c}P_i(1+\kappa)^{h_T}
       \le 2^{-g-h+.02D}
$$
for large $n$. Here $b\le u/1000$, $b'\le D/100$, $c\le\ell$, $P_i\le\exp(D/20000)$ and $\kappa n=o(D)$. This calculation conditions on the tag marks but leaves their game outcomes random. By (13) the first term of (8) is at most $2^{-.977D}$ and the second is zero if $a_0=0$, otherwise at most $2^{-.727D+1}$. In particular (8) gives $o(1)$ uniformly, proving the lower bound $(1-o(1))H\Pr(E_x)$ for at least one accepted winner on this tag.

**Summation.** Average this last bound over the tag marks, retaining only those meeting the requirements, at probability cost at most a factor $n$. Define $c_0=\ell$ if $E_B\ge D/1000$ or $e_B>u/32$, and $c_0=0$ otherwise. By (15) the probability of a winner on a tested tag is at least
$$
        (1-o(1))\frac{H}{n}2^{-n} P_i (1+\kappa)^{h_T}
                     W\,2^{e_A} F(v)\,2^{c_0}.
$$
The trials for distinct tested tags are independent under the team exposure and the favoured group sets. On a forward team mark each candidate player has its own game, while the reverse team games have been fixed. The remaining tag marks and all other games used have disjoint indices for distinct candidate tags.

Summing over the tested tags, (6), (14) and $|B|=(1+o(1))2^n$ give a sum of success probabilities at least
$$
                \frac{2^{c_0}}{3n^2}
                   (1+\kappa)^{h_T}\exp(\eta h_G/5).
$$
If $c_0=\ell$ this exceeds $n^5$. Otherwise $h\ge D/1000$ by failure of (9), so the last two factors have product at least $\exp(\kappa h/2)\ge n^{500}$, again sufficient. Thus the probability of no success is at most $\exp(-n^5)$, in addition to the errors for (14). Summing over the $M^n$ lists and combining the separate reserve and layer $A$ bounds gives total error $o(1)$. A tournament with $S_n$ therefore exists at the order claimed in (1).

## Finite checks

Run `make layers grouped` with Python 3.10+ for [the new program](layers.py), its [output](layers.txt) and the [earlier checks on the bilinear game](grouped.py). The new checks cover 461 multiplicity patterns at one scale, using exact first and second moments and a lower bound at half the mean for bounded gains. They also cover all 121 patterns of marks in a two-scale example including two singleton teams of $A$, two teams of $B$ and one reserve. They verify the conditional joint probabilities before averaging over the accepted markings, including the independent thinning. These examples test the identities separately from the asymptotic estimates.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
