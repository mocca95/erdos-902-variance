# Tests in a subspace of logarithmic codimension

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Consider the [whole-team construction](whole.md) for Schütte tournaments. We prove that the constraint
$$
                     a\le\log_2(2\alpha)
$$
on the dimension ratio is necessary for success with nonvanishing probability, even with arbitrary fair two-bit table laws and additional guards as below. Here $\alpha$ is the hyperplane reserve's win probability on a perpendicular team. The argument still works at $a=1$. It uses tests with exactly one player from each of $n$ distinct teams, so one shared result per whole team gives no extra coverage on a single test.

The number of guards may be almost $(\ln 2)n^2 2^n$ if their tests are sufficiently dispersed. The proof combines a subspace restriction on the teams with the [weighted count of uncovered lists](overlap.md). All conclusions concern the specified random model. A tournament has $S_n$ if every $n$ players have a common predecessor.

## Model and conclusion

Take $m\ge n^5$ teams, with $B\ge1$ tags each and one main player per tag and vector $x\in V=\mathbb F_2^d$. Assume
$$
 H=2^d,\qquad d/n\to a\in(0,1],\qquad N=mBH\sim C n^2 2^n,\qquad C>0 .
$$
A tag includes its team index. All parameters, team vectors, table laws and winner conventions are fixed before sampling the games. Each team has a fixed vector $v_i$ such that the absolute mean of each nontrivial character $(-1)^{v_i^T z}$ over teams is at most $K/n^2$ for a fixed $K$. For every pair of tags on different teams draw a table with two marginally fair bits, using either winner convention for that pair. The index used by players with labels $x,y$ on teams $i,j$ is $v_j^T x+v_i^T y$. Internal games in a team are arbitrary, including adaptive choices.

Allow the following additional players.

* At most $O(2^n)$ team reserves, each using one fair result per team.
* For every nonzero $z\in V$, at most $n^{O(1)}2^n/H$ hyperplane reserves of this type. Each beats a whole tag on team $i$ with probability $\alpha$ if $v_i^T z=0$, and $\beta$ otherwise. Here $0\le\beta\le\alpha<1$, $\alpha>0$ and $\alpha+\beta<1$ are fixed.
* Guards $u$, each with a fixed binary linear map $A_u$ on $V$ and win probability $p_u\le 1/2$ per index consisting of guard, tag and image $A_u x$. Put $\Lambda=\sum_u p_u^n$ and assume, for some fixed $\epsilon>0$,
$$
 \Lambda\le(\ln2-\epsilon)n^2,\qquad
 \max_{\dim W\ge r}\sum_{u:\, W\subseteq\ker A_u}p_u^n
       \le 2^{-\sqrt n},\qquad r=\lceil 2 n^{9/10}\rceil.              \tag{1}
$$

Use independent draws for different tables and for all distinct additional indices (reserve and team, reserve and tag, or guard index), jointly independent across the populations. Games among additional players are arbitrary.

**Theorem.** If $a>\log_2(2\alpha)$, the probability of $S_n$ tends to zero.

For example, (1) holds if the number of guards is at most $(\ln2-\epsilon)n^2 2^n$ and their maps are sampled independently and uniformly with at least one output bit, apart from a map event of probability $o(1)$. For each $r$-space the number of maps killing it is stochastically bounded by a binomial variable with that many trials (rounded up) and probability $2^{-r}$. The probability of at least $2^{n-\sqrt n}$ hits is at most $(e\,O(n^2)2^{\sqrt n-r})^{\lceil2^{n-\sqrt n}\rceil}$ by the binomial tail bound. There are at most $H^r$ spaces to test. Maps of guards with $\sum p_u^n$ exponentially small need no dispersion if handled separately, since we may simply remove such guards and bound the probability of any of them beating a fixed test by this sum, independently of other populations.

## Restricting the teams

Fix a large constant integer $L$ and take any subspace $U\subset V$ of codimension
$$
                   b=\lfloor2\log_2 n\rfloor-L.
$$
Write $I=\{i:v_i\in U\}$. By averaging the characters on $U^\perp$ we have
$$
 \left||I|/m-2^{-b}\right|\le K/n^2,\qquad
 \left|\mathbb E_i\mathbf1_{\{i\in I\}}(-1)^{v_i^T z}\right|
                         \le K/n^2 \quad(z\notin U^\perp).
$$
In the second average $i$ is still uniform on all teams. Thus $|I|\ge c m/n^2$ for some $c>0$. By making $L$ large we ensure that for every $z\notin U^\perp$ the mean hyperplane win probability on $I$ is bounded above by a constant strictly below $1/2$. Indeed twice the mean is at most $\alpha+\beta+(\alpha-\beta)K/(2^L-K)$.

A test $T$ uses $n$ ordered uniform distinct teams in $I$ and independent uniform tags and labels in them. Requiring distinctness costs a factor $1+o(1)$ relative to sampling with replacement since $|I|=\Omega(n^3)$. For $z\notin U^\perp$, drop the distinctness indicator after multiplying the win probabilities on the sampled teams. Thus the expected number of winners among these reserves is exponentially small, including the sum over all types. For $z\in U^\perp$ the corresponding bound is
$$
                   2^b n^{O(1)} 2^{n-d}\alpha^n=o(1)
$$
by the strict hypothesis on $a$.

For a main tag outside the occupied teams, all shifts by $U^\perp$ preserve every table index against $T$. Thus a success produces at least $2^b$ successes. The probability of any success in the tag is at most
$$
                      h=2^{d-b-n}= (N2^{-n})2^{-b}/(mB)=O(1/(mB)),\qquad mB h=O(1).
$$
These estimates include $a=1$ since $mB\ge n^5$. Such tags use independent draws. For fixed $T$ let $F_T$ be the event of no winner among these tags, team reserves and guards. Write $P_T=\Pr(F_T)$ and $Z=\mathbb E_T[\mathbf1_{F_T}/P_T]$. Each $P_T$ is positive. Its main and team-reserve factors are bounded below by constants uniformly, since $(1-h)^{mB}$ and $(1-2^{-n})^{O(2^n)}$ are. The guards contribute $\prod_u(1-p_u^n)$.

Any player on an occupied team must beat the $n-1$ other teams of the test. The event that any such player passes this relaxed check has probability at most $n(N/m)2^{1-n}=o(1)$ and is independent of $F_T$ because it uses only games between occupied teams. The hyperplane reserves are independent of $F_T$ as well. The expected part of $Z$ spoiled by these two events is therefore $o(1)$.

## Guard collisions

For two independent tests consider the ratio
$$
                     \frac{\Pr(F_T\cap F_{T'})}{P_T P_{T'}} .
$$
The main and team-reserve factors together are uniformly $O(1)$ by the preceding constant bounds. When the sets of teams are disjoint, the team-reserve factor is one. For these disjoint team sets, removing main candidate tags on either set of teams from both tests gives an upper bound on the main factor of $(1-h)^{-2nB}=1+o(1)$, since the remaining requirements for the two tests then use disjoint tables. The probability of intersecting team sets is $O(n^2/|I|)=o(1)$.

For guard $u$ let $k_u$ be $n$ minus the number of tags shared by the tests on which the labels have the same image under $A_u$. Its joint success probability is $p_u^{n+k_u}$. Multiplying the individual failure ratios bounds the guard factor by
$$
            \exp\left((1-2^{-n})^{-2}\sum_u p_u^n 2^{-k_u}\right).     \tag{2}
$$
Call a pair exceptional if by discarding at most $s=\lceil5\log_2 n\rceil$ positions of the first list we can leave only shared tags and the corresponding label differences span a space of dimension less than $r$.

On a nonexceptional pair the sum in (2) is at most
$$
           2^{-s}\Lambda+\sum_{j=0}^s\binom nj 2^{-\sqrt n}=o(1).
$$
Indeed any guard with $k_u\le s$ kills the span after one of these deletions, and (1) applies. Thus the nonexceptional pairs contribute at most $1+o(1)$ to $\mathbb E Z^2$.

For an exceptional pair, at least $n-s$ tags must match. By a union bound over positions and matches the probability is at most
$$
       \binom ns n^{n-s}((|I|-n)B)^{-(n-s)}
                           \le 2^{-(1-a)n^2+o(n^2)} .
$$
Conditional on the tags, the differences on the shared positions are independent uniform vectors. For any choice of $n-s$ shared positions, the probability that these differences lie in some $r$-space is at most
$$
                    H^r 2^{-(d-r)(n-s)}=2^{-a n^2+o(n^2)} .
$$
There are at most $\binom ns$ such choices. The two costs give probability at most $2^{-n^2+o(n^2)}$ altogether, sufficient even with the uniform bound $\exp((1+o(1))\Lambda)$ from (2). Therefore $\mathbb E Z^2\le1+o(1)$. Since $\mathbb E Z=1$, the weighted count converges in probability to one. The spoiled part tends to zero in probability by Markov's inequality. This gives an uncovered test with high probability.

## A matching restriction for the whole-team model

In [the whole-team model](whole.md) our $\beta$ equals the product $\alpha\beta$ in that note, so $4(1-\alpha)(1-\beta)>1$ in the present notation. By arithmetic-geometric mean this implies $\alpha+\beta<1$. The guards have $\Lambda=(2p)^n$ with fixed $p<1/2$. Consequently $a\le\log_2(2\alpha)<\log_2(3/2)$ is necessary for nonvanishing probability of $S_n$ within those parameter restrictions.

For any fixed $0<a<\log_2(3/2)$, statement 3 of [the order threshold proof](overlap.md) applies to the main tables, since $q=3/4$ and the team bias condition implies its (1). The guards and hyperplane reserves beat a random distinct-team test with probability $o(1)$ in total, by the same averaging as above using all teams. The team reserves require a small change to that proof. Include failure of all team reserves in $F_T$ and their failure probability in $P_T$. The new independent factor in the second moment ratio is uniformly bounded because the team-reserve failure probability is bounded away from zero. It is one on disjoint team sets. On pairs with $k\ge\delta n$ in that proof, the main ratio is at most $1+o(1)$ and the probability of intersecting team sets is $o(1)$ even after the conditioning on typical tests. On the other pairs the bounded factor preserves the negligible contribution. The spoiled part is still negligible by independence. This proves failure with high probability below $(1-a^2)\ln 2$, matching the upper construction for admissible choices above this value in its stated range $1/2<a<\log_2(3/2)$. This last assertion concerns the whole-team parameter family, with no assertion at equality.

## Checks

Run `make slice` with Python 3.10+ for [the program](slice.py) and [output](slice.txt). The finite examples test the subspace identities and the two-list probabilities separately from the proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
