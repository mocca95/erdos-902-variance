# An order obstruction with varying table and reserve probabilities

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

The [subspace test](slice.md) uses fixed hyperplane probabilities. It leaves open a way to push the dimension closer to $n$ by making the hyperplane advantage tend to certainty. Here we combine a subspace test with a list starting with **six** hyperplane reserves to rule out even a change of order by this route. The result is a lower bound for a random model, not for arbitrary Schütte tournaments.

A tournament has $S_n$ if every $n$ players have a common predecessor. Fix $c=10^{-4}$. Use the player and independence conventions of [the subspace test](slice.md), with the following precise parameters for each $n$.

* There are $m\ge n^5$ teams, $B$ tags per team, $H=2^d$ labels in $V=\mathbb F_2^d$ per tag and $2^n\le N=mBH\le c n^2 2^n$. Each team has a fixed vector $v_i$ with
$$
          \max_{z\ne0}\left|\mathbb E_i(-1)^{v_i^Tz}\right|=O(n^{-3})
$$
for uniform $i$ (vacuous if $d=0$). Between two tags on different teams the index for labels $x,y$ is $v_j^T x+v_i^T y$. A fresh two-bit table with fair marginals is used for each such pair of tags. There is no restriction on the correlation within a table. Games internal to a team are arbitrary, even adaptive.
* There are $O(2^n)$ reserves playing one fair game per whole team. For every $z\ne0$ there are between one and $O(2^n/H)$ hyperplane reserves of this type, with the implied constant uniform in $z$. Each beats a whole tag on team $i$ with probability $\alpha$ if $v_i^Tz=0$, and $\beta$ otherwise, separately at each tag. We allow
$$
                0\le\beta\le\alpha\le1,\qquad
                       \alpha+\beta\le1+O(1/n).
$$
* There are at most $c n^2 2^n$ guards. Each guard $u$ has a fixed binary linear map $A_u$ on $V$ and beats a main player of label $x$ with probability at most $1/2$ per index consisting of guard, tag and image $A_u x$. Put $r=\lceil 2n^{9/10}\rceil$. Require for every subspace $W\subseteq V$ of dimension $r$
$$
           \#\{u:W\subseteq\ker A_u\}\le 2^{n-\sqrt n}.                \tag{1}
$$
This is vacuous for $d<r$. Independent uniform binary linear maps with at least one output bit satisfy (1) with high probability by the binomial estimate in [the subspace test](slice.md).

All these parameters, including maps and the winner convention for each pair of tags, are fixed before the game draws. The tables and the outcomes at distinct indices for the additional players against main players are mutually independent. No restrictions are needed on games among additional players.

**Theorem.** Under these assumptions the probability of $S_n$ tends to zero. In particular, even allowing the dimension, activation probabilities and both reserve probabilities to vary, this random family cannot yield $o(n^2 2^n)$ with nonvanishing probability. The hypotheses on bias, numbers of players and guard maps are part of the conclusion's scope.

## Choosing the test

Write
$$
                   L=n-d,\qquad L\ge3\log_2 n-\log_2 c,
                      \qquad 2^L\le mB\le c n^2 2^L .
$$
We will use tests with $h$ fixed hyperplane reserves and $l=n-h$ main players from distinct teams in a set $I$. Choose $h,I$ by the following rule.

1. If $1-\alpha>2L/n$, then $d>n/2$. Fix a subspace $U\subset V$ of codimension $b=\lfloor2\log_2 n\rfloor$. Use $I=\{i:v_i\in U\}$ and $h=0$.
2. Otherwise, when $d\ge4$, use all teams and take $h=6$ reserves of types
$$
                 e_1,e_2,e_1+e_2,\qquad e_3,e_4,e_3+e_4
$$
for four coordinate vectors. For every main tag at least one direction in each triple is perpendicular to its team vector. The chance $w_i$ of beating all six is therefore at most
$$
                        (1-\alpha)^2\le4(L/n)^2                         \tag{2}
$$
for the whole tag at once.
3. In the remaining case $d<4$ use all teams, $h=0$. Now $w_i=1\le4(L/n)^2$ for large $n$.

In all cases choose the main part of a test by drawing an ordered list of $l$ uniform distinct teams of $I$, an independent uniform tag per team and an independent uniform label per tag. In case 1 we have $|I|\ge m/(2n^2)$ and, for $z\notin U^\perp$, the conditional mean of $(-1)^{v_i^Tz}$ on $I$ is $O(1/n)$ in absolute value. This follows by expressing the subspace indicator as an average of $2^b$ characters, as in [the subspace test](slice.md). In every case $|I|=\Omega(n^3)$, so imposing distinctness costs at most a factor $1+o(1)$ in upper bounds for nonnegative averages.

## Keeping the additional players under control

For all additional players outside the fixed list we impose a **relaxed** requirement to win just against the main part. For a test $T$ let $a_u(T)$ be this probability for a hyperplane reserve $u$ outside the list. We have
$$
                    \mathbb E_T\sum_u a_u(T)=O(1).                      \tag{3}
$$
Indeed, apart from types in $U^\perp$ in case 1, each player's average win probability on $I$ is at most $(1+O(1/n))/2$. Dropping the distinctness indicator after multiplying the individual probabilities gives an average at most $O(2^{-l})$ for each player. The omitted types in case 1 together contribute at most
$$
              O(2^{b+L})\alpha^n\le O(n^2)2^L e^{-2L}=o(1).            \tag{4}
$$
The chance that some type is perpendicular to all selected team vectors is $o(1)$ in cases 2 and 3. Indeed the union bound gives $(1+o(1))2^d(1/2+O(n^{-3}))^l=O(2^{h-L})$. Otherwise each $a_u(T)$ is at most $\beta\le 1/2+O(1/n)$. In case 1 each is at most $\alpha^n=o(1)$.

Restrict the distribution to lists of teams with $\sum_u a_u(T)$ at most a sufficiently large constant and every $a_u(T)\le3/4$. The probability of this restriction is at least $1/2$ by (3), Markov's inequality and the preceding estimates. It leaves tag and label choices uniform. Thus all upper bounds on pair probabilities below may be proved before the restriction and multiplied by four. For every retained test, the probability of no relaxed success among the two reserve populations outside the list is bounded below by a positive constant. Use independence, $\ln(1-x)\ge-4x$ for $0\le x\le3/4$, and $O(2^n)$ team reserves each with success probability $2^{-l}$.

Let $F_T$ be the event of no relaxed winner among the additional players outside the list, including guards, and no actual winner on main teams outside the occupied teams. Write $P_T=\Pr(F_T)$ and $Z=\mathbb E_T[\mathbf1_{F_T}/P_T]$. Each $P_T$ is positive for large $n$, as also follows from the individual bounds below. Trials for eligible main tags, nonlisted reserves and guards are independent. In particular the results of the **fixed listed reserves** against a candidate tag are used only by that candidate tag. We do not test those reserves as candidates.

We have $\mathbb E Z=1$. The part contributed by tests where some occupied-team player beats the other $l-1$ main targets has expectation at most $l(N/m)2^{1-l}=o(1)$, by independence from $F_T$. Thus as in [the weighted failure proof](overlap.md) it is enough to show $\mathbb E Z^2\le1+o(1)$.

## Main tags

Consider the ratio $\Pr(F_T\cap F_{T'})/(P_T P_{T'})$ for two independently sampled tests. The reserve factor is uniformly bounded and equals one for disjoint team sets. The probability of intersecting team sets is $O(n^2/|I|)=o(1)$.

For an eligible main tag $j$ write $p_j(T)$ for the probability of supplying a winner. In case 1 shifts by $U^\perp$ preserve the entire test, so
$$
                       p_j(T)\le H2^{-n-b},\qquad
                       \sum_j p_j(T)=O(1).
$$
The main factor in the ratio is uniformly bounded. On disjoint team sets it is at most $1+o(1)$ by dropping all candidate tags on either occupied set, costing at most $(1-H2^{-n-b})^{-2nB}=1+o(1)$. The remaining tables for the two tests are disjoint.

In cases 2 and 3 each probability is at most $H2^{-l}=2^{h-L}=o(1)$, and (2) gives
$$
                   \sum_j p_j(T)\le 4(L/n)^2 N2^{-l}
                                         \le256 c L^2 .                \tag{5}
$$
The intersection calculation now has to include the common results against the $h$ fixed targets. As in (2) of [the overlap argument](overlap.md), first drop the tags on either occupied set, at cost at most $(1-H2^{-l})^{-2nB}=1+o(1)$. For the remaining tags the main factor is then bounded by
$$
        (1+o(1))\exp\left((1-H2^{-l})^{-2}\sum_j p_{12,j}\right),
$$
where $p_{12,j}$ is the probability of supplying winners for both tests, possibly different players. If $t$ main tags match, then
$$
       p_{12,j}\le p_j(T),\qquad
       p_{12,j}\le 4(L/n)^2 H^2 2^{-2l+t}.
$$
For the second inequality, require the tag to beat all fixed reserves just once, sum over two players and ignore the second player's requirements on matched tags. For $t\le L/2$ the sum of these bounds is at most $256 c L^2 2^{h-L/2}=o(1)$. For $t>L/2$, the probability of that many matches is at most
$$
          4\left(\frac{n^2}{(m-n)B}\right)^{\lceil L/2\rceil}
                               \le 2^{-L^2/4}
$$
for large $n$. Indeed $\log_2(mB)\ge\max(L,5\log_2 n)$, so the negative logarithm of the base in bits is at least $.6L-o(1)$. Hence the bound $\exp((256c+o(1))L^2)$ from (5) is affordable, since $256c<(\ln2)/4$.

## Guards

For guard $u$ let $k_u$ be $l$ minus the number of shared tags where the two labels have the same image under its map. The guard factor is at most
$$
              \exp\left((1-2^{-l})^{-2}\sum_u 2^{-l-k_u}\right)
              \le \exp((64c+o(1))n^2).                               \tag{6}
$$
If we cannot delete at most $s=\lceil5\log_2 n\rceil$ entries from the first main list to leave only shared tags with label differences spanning a space of dimension less than $r$, the sum in (6) is at most
$$
                 64c n^2 2^{-s}+2^{h-\sqrt n}
                                  \sum_{j=0}^s\binom lj=o(1).
$$
Indeed every guard with $k_u\le s$ kills such a remaining span of dimension at least $r$ for some deletion and (1) bounds their number for each choice.

Otherwise the probability of the exceptional pair is at most $2^{-n^2+o(n^2)}$. At least $l-s$ tags match, costing at most
$$
        4\binom ls n^{l-s}((|I|-n)B)^{-(l-s)}
                  \le 2^{-Ln+o(n^2)}
$$
since $|I|\ge m/(2n^2)$. Given the tags, on any $l-s$ shared positions the label differences are independent uniform vectors. The probability they have rank less than $r$ is at most $2^{-dn+o(n^2)}$, by a union bound over at most $H^r$ spans of $r$ vectors, each of size at most $2^r$. This upper bound is harmless also when $r>d$. There are at most $\binom ls$ choices of positions.

Thus the exceptional pairs contribute $o(1)$ even after multiplying (6) by the worst main and reserve factors, since $320c<\ln2$ and $L\le n$. For the other pairs the guard factor is at most $1+o(1)$, and the preceding main and reserve estimates give a contribution at most $1+o(1)$. This proves the required second moment estimate. Chebyshev gives $Z>1/2$ with high probability, and Markov bounds the spoiled part by $1/2$ with high probability. A remaining test has no common predecessor.

## Checks

Run `make triples` with Python 3.10+ for [the program](triples.py) and [output](triples.txt). The finite tests use both triples and allow different winners at one candidate tag. The asymptotic proof is independent of the checks.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
