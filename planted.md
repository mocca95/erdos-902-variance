# How few players can have few losses against a given set?

Tony Montero Canete · 30 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order $M\ge n$ has $S_n$ if every $n$ players have a common predecessor, a player who beats them all. For an $n$-set $T$ of players and fixed $0<\alpha<1/2$, let $L(T)$ count all players who lose to fewer than $\alpha n$ members of $T$. Membership in $T$ is allowed and a player does not lose to itself.

We determine the minimum possible exponential rate of $L(T)$ in $S_n$ tournaments of order $M=2^n n^{O(1)}$. The examples attain this rate even with $M=O(n^{5/3}2^n)$. This does not determine the minimum order required for $S_n$.

Write $H(v)=-v\ln v-(1-v)\ln(1-v)$, with $0\ln0=0$. Define
$$
 \Phi(\beta)=(1-\beta)\ln2+\beta H(\alpha/\beta)-H(\alpha)
              \qquad(\alpha\le\beta\le1),\qquad
 b_*=\min\{\beta\in[\alpha,1]:\Phi(\beta)\ge0\}.
$$
The function is strictly concave with derivative $\ln(\beta/(2(\beta-\alpha)))$ on the interior. Its maximum $\Phi(2\alpha)=\ln2-H(\alpha)$ is positive and $\Phi(1)=0$. Thus $b_*=\alpha$ if $H(\alpha)\le(1-\alpha)\ln2$. Otherwise $b_*$ is the unique zero in $(\alpha,2\alpha)$. In both cases $b_*\ln2<2\alpha\ln2<H(\alpha)$ by strict concavity of $H$.

**Theorem.** For every fixed $C$, every tournament with $S_n$ and $M\le n^C2^n$ satisfies
$$
                    L(T)\ge 2^{b_*n-O_{\alpha,C}(\ln n)}
$$
for every $n$-set $T$. For all sufficiently large $n$ some tournament with $S_n$ and $M=O(n^{5/3}2^n)$ has an $n$-set $T$ with
$$
                    L(T)\le 2^{b_*n+O_\alpha(\ln n)}.
$$
Allowing order $O(n^2 2^n)$ gives an elementary example with $L(T)\le 2^{b_*n+O_\alpha(\ln n)}$.

## Averaging the deletions

Put $r=\lceil\alpha n\rceil$. For $1\le j\le n$, remove a uniformly random $j$-set $J$ from $T$. The number of common predecessors of $T\setminus J$ is at least $(n+1)2^{j-1}$. Indeed an $(n-1)$-set has at least $n+1$ predecessors, since otherwise one more target beating them all would contradict $S_n$. At each earlier step one can at least halve the set of predecessors by appending one of maximum outdegree among them.

A player with at least $r$ losses contributes at most $\binom jr/\binom nr$ to the expectation, since $J$ must contain any $r$ of those losses. Therefore
$$
                L(T)\ge (n+1)2^{j-1}-M\binom jr/\binom nr.          \tag{1}
$$
For large $n$, if $b_*=\alpha$, take $j=r-1$ and the subtraction vanishes. In the case $b_*>\alpha$ take $j=\lfloor b_* n-D\ln n\rfloor$ with $D$ sufficiently large. The logarithm of the ratio of the subtracted term to the first is at most $n\Phi(j/n)+O_C(\ln n)$ by the binomial entropy bounds. In fact replacing $\alpha$ by $r/n$ in the entropy expression only decreases it, since the partial derivative in $\alpha$ is $\ln((\beta-\alpha)/(1-\alpha))$. Concavity and $\Phi'(b_*)>0$ now give the lower bound.

## An estimate used in both constructions

Set
$$
                R_j=2^{n-j}\binom jr/\binom nr\quad (r\le j\le n).
$$
A player who loses to a uniform $r$-subset of $T$ and beats its complement beats any prescribed $n-j$ targets in $T$ with probability $2^{-(n-j)}R_j$.

There is $c_\alpha>0$ such that, for $j\ge\lceil b_* n\rceil$,
$$
            \log_2 R_j\ge c_\alpha\min(j-b_* n,n-j)-O_\alpha(\ln n).
                                                                    \tag{2}
$$
Indeed, the logarithm in natural units equals $n\Phi(j/n)+O_\alpha(\ln n)$ by the entropy bounds. The rounding of $\alpha n$ changes the entropy terms by $O(\ln n)$ even for $j=r$, by integrating the logarithmic derivative. The two line segments joining the graph at $b_*,2\alpha,1$ give (2).

## Elementary example

Take $T$, a set $U$ of $\lceil4n^2 2^{j_0}\rceil$ players and a set $P$ of $\lceil4n^2 2^n\rceil$ players, where $j_0=\lceil b_* n+D\ln n\rceil$. Every member of $U$ beats $T$. Independently for each member of $P$, choose its losses against $T$ as above. Use independent fair coins for all other games.

For large fixed $D$ we have $R_j\ge1$ throughout $j_0\le j\le n$. Indeed (2) gives this at $j_0$, $R_n=1$, and $R_{j+1}/R_j=(j+1)/(2(j+1-r))$ is decreasing. For a fixed $n$-set having $j$ targets outside $T$, try members of $P$ outside the set if $j\ge j_0$ and of $U$ otherwise. Their success probabilities are respectively $2^{-n}R_j$ and $2^{-j}$. Within the chosen part the trials are independent. The failure probability is at most $\exp(-(4-o(1))n^2)$, summable over $M^n$ sets. Also $L(T)\le |U|+n$.

## Example at the order of Korsky's construction

Use [Korsky, version 2, Sections 2–4](https://hexagonmath.org/pdf/2612.10986v2#page=3), retaining his letters $A,B,E$ for the three old parts, $g=32\lceil n^{1/3}\rceil$, $p=g^2$, $Q=gp$ and $K$ for a sufficiently large absolute construction constant. We keep all old games, fixing the maps and domains from Lemma 2.2 before drawing the games. We modify the proof of coverage since the new players may themselves be targets.

Let $V$ consist of all old players. Choose a sufficiently large constant $D=D(\alpha)$ so that by (2), for large $n$,
$$
          R_j\ge n^3 \quad\text{if}\quad
              b_* n+D\ln n\le j\le n-D\ln n.                         \tag{3}
$$
First add $T$, a set of $n$ new players with arbitrary internal games. Each group of $A$ chooses one uniform $r$-subset of $T$ as the losses of every member of that group against $T$. Each vertex of $B\cup E$ makes its own such choice. All these choices are independent and independent of the old games. In this first step we require coverage only for $n$-sets $S\subseteq V\cup T$ with $t=|S\cap T|<D\ln n$, by a player in $V$. Write $a,b,e$ for the target counts in $A,B,E$ and $j=n-t$.

### Covering lists with few targets in the new set

Assume $t<D\ln n$, so that $t=o(p)$ and $R_j\ge1$ for large $n$. The latter follows since $R_n=1$ and the ratios in the elementary example are at most one for $j+1\ge2r$. Use the definitions of Korsky's Section 3.3, with the level chosen from the $b$ auxiliary targets as before. In detail let $J$ be the occupied groups of $A$, $m=|J|$, $h=a-m$, $m_z$ the count in block $z$, $I$ the list of sites and local labels of the $a$ targets in $A$ and $\lambda(I)$ the sum of the local ranks by site. Write
$$
  x=\lfloor b/p\rfloor,\quad q=(x+1)p,\quad s=\min(4q,n),
       \quad d=n-s,\quad \rho_y=y/(4g).
$$
Ordinary sets satisfy
$$
  h,e\le g/16,\quad \max_z m_z\le p/2,\quad
      a-\lambda(I)\le q,\quad \sum_{l\in J}\rho_{x_l}\le q,
$$
where $x_l$ is the level of group $l$.

The proof of Lemma 3.1 still applies to nonordinary sets. Explicitly, an outside vertex of $B_z$ succeeds with probability at least
$$
              2^{-n+h+e/4+m_z/g-64n/p}R_j,
$$
and one of $E$ with probability at least
$$
               2^{-n-b/2}R_j
                    \max\{2^{a-\lambda(I)},2^{h+\sum_{l\in J}\rho_{x_l}}\}.
$$
Indeed, compared with the products for the old targets both estimates acquire $2^{-t}R_j$ and $a+b+e=n-t$. In the second estimate only the actual $B$ targets incur the extra cost $b/2$. Since $b<q$, failure of any ordinary condition gives at least $2^n-n$ independent trials in one part with success probability at least $2^{-n+g/128}$. A union bound suffices. This argument is unconditional.

For ordinary sets expose only the forms of $E$ and use Lemma 4.1, which holds with probability tending to one and is unaffected by our additions. We do not condition on any preceding coverage conclusion. When $d>0$ we have
$$
             \lambda(I)\ge a-q\ge n-2q-g/16-D\ln n\ge d+3p/2
$$
for large $n$. As in Section 4, retaining one entry per occupied group preserves the local ranks and the kernels. Thus Lemma 2.2 gives injectivity at $3Q/4$ or more sites, also automatic for $d=0$.

Test all unoccupied groups at level $x$ on those injective sites where the block $z$ has $b_z=|S\cap B_z|\le 8b/g$. As in Section 4 at least $Q/2$ sites pass and have at least $2^{g-h-e}$ eligible local labels each by Lemma 4.1. Eligibility requires the $h$ homogeneous difference equations from the repeated groups and the $e$ prescribed values of the forms of $E$. The equations against $A$ are unchanged and have a solution for a tested group of eligible label with probability $2^{d-m}$. The probability of beating the $B$ targets is at least
$$
            2^{-b+3b/p}.
$$
This uses Korsky's estimate for $b_z\le8b/g$, including when $b=0$. The extra coins against $E$ cost a factor at most $2^x$ in the reciprocal probability. Finally the independent games against $T$ contribute $2^{-t}R_j\ge2^{-t}$. Multiplication gives success probability at least
$$
          2^{d-m-b+3b/p-x-t}
                        \ge 2^{h+e-s+2x},
$$
using $m=n-b-e-t-h$ and $b\ge xp$. These trials are independent across tested groups conditional on the forms. The number of groups per site and label at this level is $Kp2^{s-x-g}$, more than $2n$, so at least half remain unoccupied. The expected number of successful groups is at least
$$
              (KQp/4)2^x\ge Knq/4.
$$

For completeness the number of failure events at each level after this conditioning is at most $2^{O(nq)}$ with an absolute constant for large $n$. Recording the identities of the $B,E,T$ targets costs $O(n(b+e+t))=O(nq)$ bits. The indices and multiplicities of occupied groups cost $O(nq)$ since
$$
            \sum_{l\in J}\min(4(x_l+1)p,n)
                   \le 4p(n+4gq)=O(nq).
$$
This specifies all tested groups, without requiring that they be eligible. All comparisons with $B,E,T$ are common to a whole candidate group. For the remaining comparisons the target vectors appear only in Korsky's system (9). Lemma 2.1 requires at most $g(p(a-d)+p^2)\le5Qq$ additional bits to decide solubility for every tested group and every realization of the bits. Thus identical records give identical failure events. As in the original proof we may take $n$ large relative to fixed $K$ and $D$ so that the recording constant is independent of them. Summing $2^{O(nq)}\exp(-Knq/4)$ over the levels gives $o(1)$ for sufficiently large $K$. Fix a realization with this coverage. In particular $V$ itself has $S_n$ by taking $t=0$.

### Adding a second copy

Now give each player $v\in V$ one twin $v'$. Whenever $v$ beats $w$ in $V$, both copies of $v$ beat both copies of $w$. Orient the game within each pair $\{v,v'\}$ arbitrarily. Independently for each twin $v'$ use probability
$$
                \delta=n^{D\ln2+3}2^{-(1-b_*)n}
$$
of beating every member of $T$, and otherwise let the twin lose to a uniform $r$-subset of $T$ and beat its complement. In particular this time the decisions for different players in one old group are independent. The expected number of twins beating all of $T$ is $|V|\delta$.

To find a common predecessor for any $n$ targets in the enlarged tournament, let $Y$ be the set of its $t$ targets in $T$. Project the others onto $V$ and pad the resulting set to any $j=n-t$ distinct players $J$ in $V$. A player outside $J$ beating $J$ will beat all non-$T$ targets in either copy. If $t<D\ln n$, the first copy therefore supplies a common predecessor by the coverage already established.

Suppose $t\ge D\ln n$. Fix $Y,J$ and use the twins of the common predecessors of $J$ in $V$. There are at least $(n+1)2^{t-1}$ of them. They all beat the non-$T$ targets, and independently beat all of $Y$ with probability at least $\delta$. When $j\le b_*n+D\ln n$, the expected number of successes is thus at least $n^4/2$. When $j>b_*n+D\ln n$, we may instead use the lower bound $(1-\delta)2^{-t}R_j$ for this probability. By (3) the expected number of successes is then at least $n^4/4$ for large $n$. The union bound over the at most $(|V|+n)^n$ choices of $J,Y$ shows that the probability of any failure is $o(1)$.

By Markov we may achieve coverage with at most $2|V|\delta$ twins beating $T$. Counting also the players in $T$, we have $L(T)\le n+2|V|\delta=2^{b_*n+O_\alpha(\ln n)}$. This completes the proof.

## Reproducible checks

Run `make planted` for the [program](planted.py) and [expected output](planted.txt). There are 8,805 deletion bounds in two Paley tournaments, 123,725 checks of successive ratios and 68,276 checks of the lifting of a winner to two copies, including tests in which both copies of a target occur. The program also estimates the root by bisection and compares it with the first $j$ for which $R_j\ge1$ at $n=1000$. For instance, for $\alpha=0.3$ the numerical value is $b_*\approx0.364732$ and the finite crossing is $365$. The proof uses none of the numerical values.

For the other extreme see [uniform bounds for every target set](uniform.md). There the minimum number over target sets for a suitable tournament of the same order has exponential rate $H(\alpha)$ in natural units, whereas here the rate for one exceptional set is $b_*\ln2$. Counting outside players only changes either count by at most $n$.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
