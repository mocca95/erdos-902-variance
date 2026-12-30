# Bounds and construction limits for Schütte’s tournament problem

Tony Montero Canete · 30 December 2026 · **Partial results for [Erdős problem 902](https://erdosproblemaday.com/problem/902)**

A tournament of order $M \ge n$ has $S_n$ if every $n$-set has a common predecessor. Let $f(n)$ be the minimum possible order. The order of growth remains open. Our current unrestricted bounds, for sufficiently large $n$, are
$$
             (0.77663853515625-o(1))n2^n\le f(n)\le C n^{5/3}\ln n\,2^n .
$$

Here $C$ is an absolute constant.

## Related result

Samuel Korsky's [*An Elementary Upper Bound for Schütte's Tournament Problem*](https://hexagonmath.org/pdf/2612.10986v2#page=1), dated 29 December 2026, gives the stronger upper bound $O(n^{5/3}2^n)$ in Theorem 1.1. His proof varies the domain of a binary linear system at different sites and records the right-hand sides modulo the images of the maps. The construction below uses random perturbations and weighted paths in trees of teams. Both approaches reduce the number of different failure events by linear algebra. The bound here retains an extra logarithm. The order of growth is still open.

## Disjoint sets of common predecessors

[The packing estimate](packings.md) concerns families of $t$-sets whose sets of common predecessors are nonempty and pairwise disjoint. Every $S_n$ tournament of order $M$ has such a family of size $\Omega(n4^t/M)$. In a fair random tournament with $M=2^n n^{O(1)}$ and $t/n\to\alpha\in(1/2,1)$ the maximum size is
$$
                 (1+o(1))\,\frac{2t\ln M}{M}\,4^t
$$
with probability tending to one. The proof also covers the transition for $t$ near $n/2$. This random estimate does not require $S_n$. Run `make packings` for the [checks](packings.txt).

## Changing games after duplication

[Prediction from classes](copies.md) bounds how many games must change if each of $m$ players is replaced by $2^k$ copies to produce an $S_n$ tournament of order $M=O(n2^n)$, with $\ln n=o(k)$ and $k=o(n)$. Under the maximum outdegree bound $(1/2+O(1/n))M$, the fraction of games between classes that must change is $\Omega(k/(n\ln(n/k)))$. Without a degree bound it is at least $\exp(-(B+o(1))n/k)$ where $B=\ln(M/((n+1)2^{n-1}))$. This second bound also applies to the uniform error of an arbitrary prediction given the class of one player and the identity of the other. Run `make copies` for the [checks](copies.txt).

## Affine teams with missing labels

[Choosing targets in batches](batches.md) extends the [bound for full binary teams](teams.tex) to arbitrary dense subsets on both sides of each comparison. In an ordinary $S_n$ tournament with each team containing at least $c2^n$ players in dimension $n+O(1)$ and with separately affine games between distinct teams, there must be at least $(1/2-o(1))n\ln n$ teams. The coefficient increases to one under the additional condition on hyperplanes in the note. Run `make batches` for the [checks](batches.txt).

## How many players can lose at most k games against a set?

[Uniform bounds](uniform.md) show that for every fixed $\alpha_0<1/2$ with $\alpha_0>0$ there is an $S_n$ tournament of order $M=\Theta_{\alpha_0}(n^{5/3}2^n)$ where every $n$-set has at least
$$
          c_{\alpha_0}\,M\,2^{-n}\sum_{j=0}^k\binom nj
$$
outside players losing at most $k$ games against it, simultaneously for all integers $0\le k\le\alpha_0 n$. This modifies Korsky's construction. In every tournament and for each $k$ separately, some $n$-set has at most the same quantity with the constant replaced by one. In particular these bounds match up to a constant for the maximum possible minimum at that order. Run `make uniform` for the [checks](uniform.txt).

[One exceptional set](planted.md) can have exponentially fewer such players. For fixed $0<\alpha<1/2$ and strictly fewer than $\alpha n$ losses, we determine the smallest possible exponential rate over tournaments with $S_n$ and order $2^n n^{O(1)}$. Examples attain this rate up to polynomial factors at order $O(n^{5/3}2^n)$. Run `make planted` for the [checks](planted.txt).

## Changing targets in arbitrary tournaments

[Common predecessors after changing targets](stability.md) gives many $n$-sets with at most $(C-1/2+o(1))n$ common predecessors when the order is $Cn2^n$ and $C=O(n^{2/3})$. They can be chosen so that changing up to $K$ entries can decrease the count by at most $o(n)$, for $CK=o(n)$. An iterated bound improves the cutoff further for bounded $C$.

For a prescribed group of players, how large can it be if we want each member to lose to at least $\alpha n$ of the same $n$ targets? For fixed $0<\alpha<1/2$ the [sharp exponential rate](stability.md#the-endpoint-for-losses-alone) is $I=\ln 2-H(\alpha)$, with binary entropy in nats. Under the same order bound, a group of size at most $n^{5/6}e^{In}$ always admits such targets for large $n$. The [uniform bounds](uniform.md) give counterexamples with a group of size $O_\alpha(n^{5/2}e^{In})$. Run `make stability` for the [checks](stability.txt).

## The sharp order for a random block model

[The model threshold](threshold.md) is $\Theta(n^{5/3}2^n)$ for success probability bounded away from zero under the specified sampling, level sizes and auxiliary game rules. This result uses the upper construction of Korsky. The lower bound for this model also forces the scales of the block width, label length, codimension and bias at this order. It does not settle the order for arbitrary tournaments.

[The auxiliary games](bias.md) force a lower bound on the outside bias and then on the length of a local label. [Independent random domains](projection.md) force an upper bound on the product of the label length and the codimension. These restrictions follow from the failure probability of the tournament. Run `make threshold` for the [bias tests](bias.txt), [projection tests](projection.txt) and related checks below.

[Arbitrary auxiliary biases](netbias.md) preserve the same necessary order in this random model. A test using only auxiliary targets forces a positive advantage on a balanced list. Mixed lists then bound the size of that advantage. Run `make netbias` for the [exact checks](netbias.txt).

[Products of codes for the sites](sitecode.md) give a way to compress the information about domain changes. Even with fixed maps and domains, when the specified description costs $O(nD)$ bits at each fixed level, the same order lower bound holds. The proof uses the compression to find small subspaces meeting many domains simultaneously. Run `make sitecode` for the [exact checks](sitecode.txt).

## Changing the parameters of the block construction

[A rank obstruction for random blocks](kblock.md) shows that the tournament fails with high probability in the model specified there when $D=o(n^{2/3})$, $g=\Omega(n/D)$ and $kg=O(D)$. This concerns changing the scales of the random construction. Korsky's original parameters are outside these failure regimes. Run `make kblock` for the [exact checks](kblock.txt).

[Arbitrary fixed linear maps](kblockdet.md) still give failure with high probability for $D=o(n^{3/5})$ under the same budgets and the added hypothesis of at least $2^{D/2}$ copies per site and local label at level zero. This statement retains random bits in the games. Run `make kblockdet` for the [exact checks](kblockdet.txt).

[Intersecting domains within blocks](kblockcover.md) extends the fixed-map obstruction to $D=o(n^{2/3})$ with the same hypotheses on copies and budgets. The directions needed at each level can be shared by clusters of sites. Run `make kblockcover` for the [exact checks](kblockcover.txt).

## When the random forest fails

[A converse for the random forest](cluster.md) shows that the tournament fails with high probability if the perturbation spaces can be covered by subspaces with too small a sum of dimensions. In particular, lowering $D$ below order $n^{2/3}\ln n$ while keeping the other scales in the indicated range fails. The note also determines the asymptotic maximum rank deficit when varying the last children on fixed paths. Neither conclusion gives a lower bound for arbitrary tournaments. Run `make cluster` for the [exact checks](cluster.txt).

## Counting repetitions across levels

[Aggregating the repetitions](forest.md) gives the bound $O(n^{5/3}\ln n\,2^n)$ stated at the start of this page. A single reserve can share results at many different depths. Weighting each branch by its remaining chances of success lets the second layer count the combined savings over all depths. Run `make forest` for the [exact checks](forest.txt).

## Nested teams

[Teams at the leaves of a tree](tree.md) give $f(n)=O(n^{5/3}(\ln n)^{3/2}2^n)$. At each level only the new differences between siblings need to contribute to the rank. Extra copies of the tree with some initial messages set to zero supply candidates for lists with several targets on a single tag. Run `make tree` for the [exact checks](tree.txt).

## Two layers of teams

[The two-layer construction](layers.md) gives $f(n)=O(n^{7/4}\sqrt{\ln n}\,2^n)$. Both layers admit translations when testing a candidate in the first layer. Within the second layer, a player sometimes plays one game against a whole team or tag. In one direction this handles repeated targets. In the other direction it can make the successes of different candidates dependent. Run `make layers` for [the exact finite checks](layers.txt).

## Sharing guard maps

[Guard classes](classes.md) give $f(n)=O(n^{11/6}\ln n\,2^n)$. A reserve can play one game against a whole marked class. This handles lists concentrated in few classes. For the other lists, a sum over possible differences of two winning labels permits much smaller guard maps. Run `make classes` for [the new checks](classes.txt).

## A power saving in the upper bound

[Grouped teams with random perturbations](grouped.md) give $f(n)=O(n^{1.95}2^n)$. A low dimensional space of perturbations for each group completes the span of the target vectors for most groups of candidates. Constraining the translations on the team and perturbation spaces still leaves enough of them to reduce the union bound. Run `make grouped` for the [exact finite checks](grouped.txt).

## Two projections

[Two independent projections](duo.md) give $\limsup f(n)/(n^2 2^n)\le .38648369511857$ where the exact upper bound is stated in (1) there. A pair of tags can use either comparison bit, their sum or a constant game. Each coordinate block permits its own translations. Run `make duo` for the [rational comparisons and finite tests](duo.txt).

## Reversals and duplications

[Single-game reversals](reversals.md) can reach a tournament with at least $f(n-1)(f(n-1)+1)/n$ private tests from every $S_n$ tournament, preserving $S_n$ along the path. On a density-one set of indices, for minimum tournaments we can reach at least $(1/2-o(1))M^2/n$ private tests. Run `make reversals` for the [finite tests](reversals.txt).

[Successive duplication with reserves](lift.md) forces $M_n/2^n$ to grow at least as $n^{1.460463-o(1)}$ under the near-minimum order or maximum degree hypotheses stated there. The bound is specific to this iterative construction. Run `make lift` for [the checks](lift.txt).

## What pair counts can detect

For every $n\ge3$, [two tournaments of order $f(n)+17$](switch.md) have identical labelled counts of common wins and common losses for every pair, yet exactly one has $S_n$. Only 75 game results differ. Counts for at most three rows determine all common-win counts and decide $S_n$. Run `make switch` for the [exact tests](switch.txt), including the examples of orders 36, 84 and 348.

## A restriction on the random construction

[Two triples of reserves](triples.md) rule out an order of $o(n^2 2^n)$ with nonvanishing probability in the specified random model. The table correlation and reserve probabilities can depend on $n$. The proof uses teams in a subspace or starts a test with six reserve players. It requires the stated bias, population and guard assumptions. Run `make triples` for the [exact checks](triples.txt).

## An upper bound from two translations

[Using guard maps](guardmaps.md) gives
$$
          \limsup_{n\to\infty}\frac{f(n)}{n^2 2^n}\le .42699 .
$$
A guard checks a linear image of each main player's label. Its game against a reserve depends on whether the map kills the reserve's direction. Thus a listed guard either distinguishes two possible winners or makes it easier for a reserve to beat the list. A quadratic lower bound on the arithmetic mean of the main win probabilities handles short lists of reserves. Run `make guardmaps` for the [rational comparisons and finite tests](guardmaps.txt).

[Tests in a subspace of logarithmic codimension](slice.md) prove that $a\le\log_2(2\alpha)$ is necessary in the indicated random model. Here $a$ is the limiting ratio of label dimension to $n$ and $\alpha$ is the success probability of a hyperplane reserve on a perpendicular team. This condition still applies with the additional guards specified there. Combined with the overlap argument it explains the limiting constant of the earlier whole-team model. Run `make slice` for the [finite tests](slice.txt).

[Reserves with one result per team](whole.md) give
$$
      \limsup_{n\to\infty}\frac{f(n)}{n^2 2^n}
          \le (1-\log_2^2(3/2))\ln 2=.4559652969658\ldots .
$$
Each such reserve plays one shared game against a whole team. As candidates they handle lists concentrated in few teams. Conditioning on their games leaves enough teams for the main candidates because the number of teams now grows exponentially. Run `make whole` for the [rational comparisons and finite tests](whole.txt).

[An order threshold for independent tables](overlap.md) proves a converse for the earlier active team construction. For each fixed admissible dimension ratio $a$, below the coefficient $(1-a^2)\ln 2$ that construction fails with high probability. The proof uses a weighted second moment over pairs of target lists and permits pair-dependent linear projections. It also gives weaker thresholds for arbitrary random matrices between tags under the stated independence assumptions. Run `make overlap` for the [exact comparisons](overlap.txt).

The [active team argument](active.md) proves
$$
     \limsup_{n\to\infty}\frac{f(n)}{n^2 2^n}
                   \le (1-(\ln(7/4))^2)\ln 2=.4760743957\ldots .
$$
Given a successful candidate, a team with $j$ tags containing exactly one target each has probability $1-4^{-j}$ of using a nonconstant table on at least one of those tags. Counting only successes with a typical number of such teams improves the second moment bound. The proof also gives a dimension restriction for this random model using groups of targets of different sizes. Run `make active` with Python 3.10+ for the [rational comparisons and finite tests](active.txt).

The [construction with team marks](teammarks.md) gives $f(n)\le .5088 n^2 2^n$ for all sufficiently large $n$. Individual reserves mark a small proportion of the teams and have a lower chance of beating the teams they mark. The probabilities for hyperplane reserves can now be chosen independently of the two-bit table law. A product estimate for independent directions controls correlations apart from a small exceptional set. Run `make teammarks` with Python 3.10+ for the [rational comparisons and finite tests](teammarks.txt).

[Taking limits in the binary construction](matched.md) gives
$$
 \limsup_{n\to\infty}\frac{f(n)}{n^2 2^n}
 \le \left(1-\big(\log_2(5-\sqrt{13})\big)^2\right)\ln 2
 =.5336490351\ldots .
$$
We also prove a restriction on the dimension in this random model. When the table parameter and the reserve probability ratio are equal as specified there, any fixed dimension ratio above $\log_2(5-\sqrt{13})$ leads to failure with high probability. The proof tests lists built from two kinds of subspaces. Run `make matched` with Python 3.10+ for the [rational comparisons and finite tests](matched.txt).

The [binary construction with three groups of reserves](three.md) proves $f(n)\le .5342 n^2 2^n$ for all sufficiently large $n$. The two outcomes for a pair of main tags have negative correlation. A third group of players covers lists with too many repetitions of a tag. We show that when the same tag appears twice, the average logarithmic cost of beating the two players is exactly the cost of two fair games before occupied teams are removed. Run `make three` with Python 3.10+ for the [rational comparisons and finite tests](three.txt).

The [five-element tables](tables.md) give $f(n)\le .55 n^2 2^n$ with two reserve populations. The number of winning positions in a table follows a six-point distribution. Run `make tables` with Python 3.10+ for the [rational comparisons and finite tests](tables.txt).

The [construction with two reserve populations](guards.md) proves $f(n)\le .5695 n^2 2^n$ for all sufficiently large $n$. The first reserves cover lists concentrated on certain teams. A second population covers lists with many first reserves, and linear maps control how much the games of two candidates depend on one another. Only the event of failure for main candidates needs to be invariant under the translations in the final counting step. Run `make guards` with Python 3.10+ for the [rational comparisons and finite tests](guards.txt).

The [two-direction construction](directions.md) gives $f(n)\le .6465 n^2 2^n$ for all sufficiently large $n$. We use the field of five elements and add reserve players indexed by pairs of independent directions. We control a sum of correlations by estimating its square, separating proportional directions. The proof also compares the numbers of projection collisions and full sets of projections within the target tags. Run `make directions` for the [rational comparisons and finite tests](directions.txt).

The [fixed-field construction](hyperplanes.md) lowers the coefficient of $n^2 2^n$ from the classical $\ln 2$ to $0.66$. Main players have vector labels over the field of eleven elements. A matrix translates the target list and its transpose translates the eligible candidates. All games needed to check coverage have unchanged outcomes. The resulting orbits reduce the number of cases in the union bound. Reserve players handle lists with too many dependent trials. We also show why lists containing the reserves themselves are covered.

The [growing-field variant](symmetry.md) uses a single translation by a symmetric matrix and a sparse set of guaranteed wins. It has a smaller saving of order $n^2 2^n/\log n$. Run `make hyperplanes symmetry` for the [rational comparisons and finite tests](hyperplanes.txt) and the [variant's checks](symmetry.txt).

## A lower bound from coupled observations

[The spectrum after a randomized message](spectral.md) bounds all singular values together under a single sampling law. With $S_n$ and $M=O(n2^n)$, even after a message of information $O(\ln n)$, approximating the sign rows with a fixed mean square saving requires expected real rank $\Omega(n^2/\ln n)$. The proof compares the two halves of a sample after randomly masking individual observations. Run `make spectral` for the [finite tests](spectral.txt).

[Groups of targets and block ranks](profile.md) gives restrictions for arbitrary $S_n$ tournaments. For $M=O(n2^n)$ and any partition into $m$ teams, a subset of size $\Omega(M)$ has average real block rank $\Omega(n/(1+\ln m)^2)$, weighted by team sizes and including diagonal blocks. The note also characterizes the profiles that satisfy a complementary matrix inequality and shows why the logarithmic profile is extremal. Run `make profile` for the [finite tests](profile.txt).

[Pairing unequal signal strengths](paired.md) gives $0.77663853515625$ for tournaments and for the geometric mean of the part sizes in the bipartite problem below. The two strengths follow a decreasing piecewise linear curve. The final section shows why these scalar inequalities alone admit constant increments at large depths. Run `make paired` for the [rational comparisons and finite tests](paired.txt) and the [limitation](pairlimit.txt).

[Mixing two signal strengths independently](strengths.md) gives $0.776636171875$ for tournaments and for the geometric mean of the two part sizes in the bipartite problem below. The two sign observations still use opposite uniform reference signs. Averaging the posterior errors over the strengths before comparing the two responses reduces the error bound. Run `make strengths` for the [rational comparisons and finite tests](strengths.txt).

The [Hellinger affinity argument](affinity.md) gives $0.776632$ for tournaments and for the geometric mean of the two part sizes in the bipartite problem below. A comparison of square roots of likelihoods permits a stronger signal. We couple the resulting two biased observations through opposite uniform signs to control the average intersection of two responses. Run `make affinity` for the [rational comparisons and finite tests](affinity.txt).

The [reverse divergence argument](opposite.md) compares a sparse random query with noisy signs. It then uses a sign vector and its negative as observations to draw two responses. Their intersection gives a constraint at every fixed depth from eight onwards, using the [earlier bounds](output/pdf/tilt.pdf) at depths six and seven. The coefficient $0.776623$ also applies to the geometric mean of the part sizes in the bipartite problem with the property on both sides. Run `make opposite tilt` for the [rational comparisons and finite tests](opposite.txt) and the [earlier certificate](tilt.txt).

## How many players can serve as common predecessors?

Write $\tau_j$ for the least size of a set of players containing a common predecessor of every $j$-set of targets, even if some targets belong to the chosen set. Use $\tau_j=\infty$ when impossible. Every tournament with $S_n$ satisfies $M+1\ge 2^{n-j}(\tau_j+1)$ for $1\le j\le n$. A universal lower bound of order $jn2^j$ for some $j$ proportional to $n$ would thus give a lower bound of order $n^2 2^n$ for $f(n)$.

* In every tournament with $S_n$ and $M\le n^2 2^n$, at all but $o(n)$ levels between $an$ and $bn$ for fixed $0<a<b<1$, [every minimum transversal contains many smaller ones](traces.md). For $1\le k\le K$ with $2^K\ln n=o(n)$, intersecting it with the common predecessors of $k$ outside players yields at least $2^{(2\ln 2-1-o(1))nk}$ distinct near-minimum transversals at level $j-k$. The count holds even after reducing each intersection to an inclusion-minimal transversal. Run `make traces` for the [examples](traces.txt).
* [Coupling probe lists through the restrictions](probes.md) extends both counts to $K=o(\sqrt{n/\ln n})$, and to $K=o(\sqrt n)$ when $M=O(n2^n)$. Run `make probes` for the [finite tests](probes.txt).
* In a [fair random tournament](typical.md), put $N=\lfloor\log_2 M\rfloor$. With probability tending to one, simultaneously for $1\le j\le N-14\log_2 N$, each $\tau_j$ is one of two explicit consecutive integers. For diverging $j$ the leading term is $(\ln 2+o(1))jN2^j$ whenever $\tau_j$ is finite, including the remaining lengths. Run `make typical` for the [finite checks](validation.md).
* In the [Paley tournament on 67 players](paley67/README.md), $\tau_2=15$. The upper bound replaces two of the sixteen common predecessors of a fixed pair with one other player. The lower bound is an exhaustive search in two cases. Run `make paley67` with Python 3.10+ and a C++17 compiler supporting unsigned 128-bit integers.
* For arbitrary tournaments, [exchanging players](exchange.md) forces many distinct sets of possible replacements after removing a fixed fraction of a minimum set at the orders and lengths specified there. A [sampling argument](external.md) also gives many tests outside the chosen set that have few common predecessors inside it, in the range specified there. Neither result proves the required growth of $\tau_j$.
* In an $S_n$ tournament of order $M\le n^2 2^n$, for each minimum level-$j$ transversal $B$ at the indicated levels, a [weighted selection](weightedprobes.md) controls every player's probability of remaining, even when the final intersection must avoid $o(n2^k)$ prescribed players. It yields fractional packings of total weight $(1-o(1))2^k$ inside the starting transversal. The marginal bound holds up to $k=o(n/\ln n)$, and $k=o(n)$ for $M=O(n2^n)$, at all but $o(n)$ levels in the stated interval. Run `make weightedprobes` for the [examples](weightedprobes.txt).

## How much information describes the games against a group?

For $M=2^{n+o(n)}$ and $S_n$ there is a sampling law $p$ with the following property. Draw $n$ players independently. After seeing a [label for each player](coding.md) of entropy $o(n)$ each, predicting all their games against a group $J$ requires lists of at least $2^{(1-o(1))n\max(1,np(J))}$ possible matrices for appreciable success. This holds simultaneously as a bound for every fixed group inside a common set of mass $1-o(1)$ depending on the labelling. There are also bounds allowing errors and testing binary affine dimensions.

With [a single message about the entire list](message.md) of entropy $o(n^2)$ one may even choose a partition from the message. Under the list size bounds there, the expected mass of groups where prediction succeeds tends to zero. A common predecessor may be among the exceptions. Run `make coding message` for the Paley examples with [individual labels](coding.txt) and [joint messages](message.txt).

The [Poisson count argument](counts.md) studies another restriction. Reveal a label of the first player, then use it to classify the opponent. For $S_n$ and $M=2^n n^{O(1)}$, there is a sampling law under which a fixed positive prediction advantage with $I(Y;U)=O(\ln n)$ requires $\Omega(n^2/\ln n)$ classes on average. Here $Y$ is the first player and $U$ is the label. In particular with polynomially many teams of $2^n$ players each, if every team can classify each other team into a bounded number of classes on which its players have constant outcomes, the order must be $\Omega(n^2 2^n/\ln n)$. The [fixed-field upper bound](hyperplanes.md) uses much smaller tags and exponentially many of them. Run `make counts` for the [finite tests](counts.txt).

A [reserve bound](blockers.md) handles schemes where a short list blocks the main players and their games against reserves are predicted by few profiles. With at least two main teams, balanced binary projections, subexponentially many tags, nonzero team vectors and one profile per tag, at least $(0.776632-o(1))n2^n$ reserves are needed. If the games within the reserve population are independently fair, the corresponding lower bound with high probability is $(\ln2-o(1))n^2 2^n$. Run `make blockers` for the [finite tests](blockers.txt).

In a tournament with $S_n$ and [arbitrary rules on projection differences](tags.md) between tags on different teams with full labels, nonzero team vectors and one profile per tag against reserves, the reserves **together with one team** must contain at least $(.776632-o(1))n2^n$ players whenever the number $s$ of tags and the field size $q$ satisfy $\ln(2q)\ln(2s)=o(n)$. This allows constant outcomes between tags. Run `make tags` for the [examples](tags.txt).

## Random Cayley tournaments

On a group of odd order $M$ choose one element of each nonidentity inverse pair independently and fairly, and let $a$ beat $b$ if $a^{-1}b$ was chosen.

* The [leading threshold for every such group](subgroups.md) depends on the number of subgroups of each order up to $n$. The largest threshold along suitable sequences is $(\ln 2+o(1))n^2(\log_3 n)2^n$ players. At this scale the obstruction comes from subgroups of order $n$. Run `make subgroups` for the [coset and probability checks](subgroups.txt).
* If every nonidentity element has order greater than $2n$, the [Poisson limit](cayley.md) for missing translation orbits gives a transition at $M2^{-n}=\ln(\binom{M}{n}/M)+O(1)$. For abelian groups under the same hypothesis the transition for realizing **all** win and loss patterns depends on the parity of $n$. Run `make cayley` for the [finite tests](cayley.txt).

These are random models. The estimates leave open whether there are exceptional choices giving much smaller tournaments.

## Random geometric tournaments

Give the players independent standard Gaussian labels in even dimension $d$ and determine each game by the sign of a fixed orthogonal skew-symmetric bilinear form. The [dimension threshold](spherical.md) shows that in every dimension this model fails with probability tending to one below $(\ln 2-\epsilon)n^2 2^n$ for fixed $\epsilon>0$. When $d\sim n^4$ the threshold coefficient is about $0.741898$. For $d/n^4\to\infty$ it is $\ln 2$. Exceptional configurations are possible in principle. Run `make spherical` for the [identity checks and examples](spherical.txt).

## Can local probability laws decide the order?

A star records all games of one player. At some order $M=O(n2^n)$ there are [probability laws on up to $n$ stars](coherent.md) which agree on the joint distribution of all games shared by any two observations. Every observed set of $s\le n$ players has at least $c n2^{n-s}$ common predecessors, for some constant $c>0$, with probability one in its law. A disjoint $n$ by $n$ rectangle of games is exactly uniform. Even after fixing $p$ valid stars, the conditional moment matrices for functions using at most $d$ more stars per term are positive semidefinite if $p+2d+64\log_2 d\le n$ and $d\ge1$.

A [stronger positivity theorem](fullstars.md) reaches $d=\lfloor(n-p)/2\rfloor$ for $p\le n/4$, with a larger choice of the constant in the order bound. This is the largest degree for which every product of two terms is automatically observable on at most $n$ stars including the fixed ones. Run `make fullstars` for the [finite tests](fullstars.txt).

A [modified family](nonextension.md) still passes every preceding consistency and square test for the full degree construction, yet it **cannot** extend to a joint law. Fixing $n-4000$ stars in this family would force a negative even moment. Run `make nonextension` for the [small tests](nonextension.txt).

In fact [neither original family extends](original.md), even without a perturbation. For a carefully chosen observation of $n-r$ stars with $r$ a large even constant, the original corrections give a negative average of parity products on distinct $r$-tuples beyond the possible range for any list of signs. Run `make original` for the [exact examples](original.txt).

These constructions do **not** give a joint distribution on all the games. The [first construction](localstars.md) gives consistency for nested observations and leads to [coverage tests after a long prefix](localrows.md). A [variant with private tests](localexchange.md) handles some linear inequalities expressing minimality. Run `make localstars` for the [small examples](localstars.txt) and [finite differences](coherent.txt).

The [assignment argument](menus.md) examines a different strategy in an actual tournament. It asks each target to defeat a small list of opponents. Many individual substitutions can work, but requiring the same choices to work across many groups of positions can fail even with requests approaching length $n$ in the stated regime.

## Patterns of wins and losses

[Sampling inequality](product.md) · [Sharp moment bounds](interpolation.md) · [Group examples](cores.md) · [Endpoint examples](endpoints.md)

Let $M\le n^2 2^n$ and assume $S_n$. There are a set $G$ of at least $(n+1)2^{n-2}$ players and a probability law on targets such that a list of $h$ independent targets has the following properties with probability tending to one.

* For $h=o(\sqrt{n/\ln n})$, all $2^h$ win and loss patterns occur on $(1+o(1))|G|2^{-h}$ players in $G$ each.
* For $h\le\gamma(n-1)$ and fixed $\gamma<(2\ln 2-1)/\ln 2=0.55730\ldots$, at least $2^h/n^{O_\gamma(1)}$ patterns occur on at least $|G|2^{-h}/2$ players in $G$ each.

A [rate calculation](rates.md) also reaches lists of full length. There is a law on targets such that, with probability tending to one, an independent list of length $n$ realizes at least $\exp((0.60352748-o(1))n)$ distinct patterns of exactly $\lfloor n/2\rfloor$ losses, each on at least $n/16$ rows outside the list. The sampling permits repetitions. The note gives sharp exponential rates for all fixed finite moment orders $r\ge1$ in the rectangular model. Run `make rates` for the [checks](ratescheck.txt).

At record lows of $f(n)/(n^u2^n)$ for fixed $u>2$ one can use uniform targets at minimum order. In that case the first statement extends to $h=o(\sqrt n)$ with a retained set of any fixed fraction sufficiently close to one, and the second allows any fixed $\gamma$ in the indicated range with $|G|\gg_{u,\gamma} M$.

The proof compares moments of pattern counts by changing one coordinate at a time. For balanced rows with bounded density constants in a general rectangular system, the critical fraction of the sampling length for the expected entropy deficit is $(2\ln 2-1)/\ln 2$. For the logarithm of the averaged second moment of normalized pattern counts it is $2\ln 2-1$. At either endpoint the corresponding quantity can grow as the cube root of the sampling length, and this rate is sharp. The matching examples are rectangular. Run `make product interpolation` for the [rational checks](product.txt) and [coordinate comparisons](transfercheck.txt).

## Which players can complete a dominating set?

At minimum order, [prescribing the extra players](fans.md) allows every pattern on a list $Q$ of $\lfloor d\log_2 n\rfloor$ random players for fixed $0<d<1$, for a set of indices $n$ of natural density one and also at the records above. With probability tending to one, for each $I\subseteq Q$ there is an $n$-set $T$ disjoint from $Q$ such that $T\cup J$ dominates precisely when $I\cap J\ne\varnothing$, simultaneously for every $J\subseteq Q$. There are many choices of $T$, with small, disjoint sets of common predecessors for a packing of these choices.

At any order $M\le n^2 2^n$ with $S_n$, put $C=M/(n2^n)$. The [weighted sampling bound](spread.md) gives at least $\exp((\ln 2-o(1))n^2)$ sets of $n$ players with fewer than $Cn-n/(16\ln n)$ common predecessors. At a fixed limiting ratio $C$, the [one-step cutoff](onecut.md) saves more than $n/4$ relative to $M2^{-n}$, and one can [exclude prescribed players](avoidtargets.md) both from the sets and from their common predecessors. Run `make spread` for the [finite tests](spread.txt).

## Independently relabelled teams

The [team model](permutations.md) assigns a separate random bijection to each class of opponents in a binary affine construction. For polynomially many teams, at least linearly many in $n$, with team size $2^{n+O(\log n)}-1$ and the specified fixed games within teams, [the second moment bound](sharper.md) gives failure with probability tending to one below $(1-\epsilon)(\ln2)n^2 2^n$ for every fixed $0<\epsilon<1$ if each class has at most half the teams. Two balanced classes suffice. The conclusions concern these random models and allow exceptional relabellings.

## How many games must change?

[Distance after deletion](dense.md) · [Initial distance bound](distance.md) · [Avoidance lemma](avoidance.md) · [Disjoint tests](packing.md)

Start from a fair random tournament. With probability tending to one the following bounds hold against **all** choices of changes, even when every player may participate. Write $z=M/(n2^n)$.

* For any fixed $A>0$ and $z\le A$, obtaining $S_n$ requires at least $c_A M^2$ reversals, with $c_A>0$.
* For $1/2\le z\le 10^{-22}n$ the lower bound is $10^{-22}n^2 4^n$, even if changes involving any $10^{-3}n2^n$ players are free. The changed games contain a matching of size at least $5\cdot10^{-4}n2^n$.

A distance of order $M^2$ at some $M\sim c n^2 2^n$, with $c>0$ fixed, would imply the lower bound of order $n^2 2^n$ by planting a minimum tournament whose players beat everyone outside it. The bounds above still decay as a fraction of $M^2$ in this range. Run `make distance dense` for the [row moments, product integrals and seven-player distance distribution](distance.txt) and the [tensor checks](densecheck.txt).

## Consequences for all tournaments

The [spectral estimates](channels.md) give a single probability distribution controlling the sign matrix and concentrations of rows. If $M\le An2^n$ with $A$ fixed, every $S_n$ tournament has an induced subtournament on at least $c_A M$ vertices with largest singular value of the sign matrix at most $C_A M/\sqrt n$. At record lows of $f(n)/(n^u2^n)$ with fixed $u>2$, the [rectangular spectral inequality](phase.md) gives a largest singular value $O_u(M/\sqrt n)$ for the full sign matrix. The order of this bound is sharp under the stated multiplicity hypotheses. The inequality also applies to the columns indexed by the common predecessors of a minimizing list, even if they are a very small part of the tournament. Run `make phase` for the [rational checks](phase.txt).

[Stratified sampling](strata.md) gives a simultaneous bound on all mean signs between two partitions whose smallest relative sizes have product at least $1/n$. Run `make strata` for the [checks](strata.txt).

The [successive intersection bound](splits.md) extends the [affine team argument](teams.tex) to certain nonbinary comparisons. It rules out $O(n)$ teams when every nontrivial restriction of a sufficiently large surviving team leaves between $1/2-o(1)$ and $1-\kappa$ of its players, under the size and blocking hypotheses in the note.

## Binary rank of changes from a total order

[Order and rank](order.md) · [Strict gap](strict.md) · [Parallel translates](parallel.md) · [Skew lifts](singer.md)

Start with any total order. Record a symmetric one for each game that must be reversed to obtain the tournament. The binary rank of that matrix, with **any** diagonal, is at least $(3/2+\epsilon)n$ for every $S_n$ tournament and all sufficiently large $n$, for an absolute $\epsilon>0$. No effective value for the gap is claimed. The proof uses the polynomial Freiman–Ruzsa theorem and a joint bound on the number of columns needed to express a list of linear combinations. The rank can be much larger than $n$ in a general tournament.

For bipartite tournaments with both parts of size $2^{n+o(n)}$ and the property in both directions, covering the columns by translates of a common binary subspace of dimension at most $n+o(n)$ takes exponentially many translates. The note also gives an order bound for ordinary tournaments under a common linear coefficient condition between teams. Run `make order parallel` for the [order tests](order.txt) and the [Fourier checks](parallel.txt).

[Higher powers on common predecessors](powers.md) gives a conditional route to a lower bound of order $n^2 2^n$. It would suffice to approximate certain products of the winning indicators in mean square at each of a range of lengths. The approximation step remains open. Run `make powers` for [the Gram matrix and Paley checks](powers.txt).

A [nested construction](chain.md) has unique, nested minimizing sets of $n-r$ targets over a long interval of lengths. Their numbers of common predecessors are asymptotic to $(\ln 2)nr2^r$ as $r$ grows there. Both main approximation errors above can stay near one. With a shorter interval one may also prescribe [many private sets](chainprivate.md), up to $\lfloor 2^{n/2}/n^{20}\rfloor$ at each player. Every single deletion then destroys the property, even though the order exceeds the minimum. Run `make chain` for the [finite checks](chain.txt).

## Reversing one edge per uncovered set

[The local lemma bound](simultaneous.md) · [Repair using short lists](repair.md) · [A limit of both rules](preservation.md) · [Private sets on individual arcs](arclimit.md)

Put $L=\ln 2$. With natural logarithms we obtain

$$
 2^{-n}f(n)\le T(n)+O(1),\qquad
 T(n)=L n^2+n\ln n+(1+\ln L-2L)n+(1/L-3/2)\ln n .
$$

This saves $(2Ln+\ln n+O(1))2^n$ vertices relative to the first moment estimate. At the order used in the proof, a fair tournament typically has $\Theta(n4^n)$ uncovered sets. Each can be given a winner by reversing a single game against it. We choose these changes simultaneously, keeping at least one original winner of each initially covered set. The proof bounds the number of conflicting choices of games before applying the local lemma.

With high probability even preserving just the original winners of **private** sets makes repair impossible for $2^{-n}M\le T(n)-\ln\ln n-C$, with $C$ an absolute constant. This concerns changes to a fair random tournament. The least order of an unrestricted tournament could be much smaller.

Even if private winners may be replaced arbitrarily, the [endpoint bound](support.md) shows that with high probability every nonempty change touching at most $M\ln n/(2048n^4)$ players leaves some initially private test without a winner when $2^n\le M$ and $2^{-n}M\le T(n)-\ln n-C$. The proof uses a random selection of private sets to account for repetitions among the changed games. Use `make support` for the finite check.

Use `make repair simultaneous` for the two finite tests. [The second program](simultaneous.py) checks all 97,185 assignments of candidates in the retained examples. All 66,146 avoiding the two specified types of conflict worked. Some of the other assignments also worked. The proofs do not depend on these tests.

## Restrictions at minimum order

For a set of indices $n$ of natural density one, every minimum tournament satisfies the following [bound from thinning](thinning.md) on the number $B_k$ of $n$-sets with at most $k$ common predecessors.

$$
 \ln B_{\lfloor n^2/\ln n\rfloor}\ge n^{2-\ln 2-o(1)}.
$$

Almost every player is a common predecessor of at least $\exp(n^{2-\ln 2-o(1)})$ such sets. The proof removes players independently from a common predecessor set and restores one member of each missed set. It uses the minimum orders at shorter lengths. Run `make thinning` for the [enumeration](thinning.txt).

[Simultaneous compression](compression.md) gives a bound for all sufficiently large indices. Let $B_r$ be the number of $n$-sets with at most $r$ common predecessors. In any minimum tournament of order $M$, for any $h$ tending to infinity with at most polynomial growth,

$$
 B_{hn}\ge 2^{-24}Mh\frac{2^{\sqrt{\log_2 h}}}{\sqrt{\log_2 h}}.
$$

In particular $B_{n^2/\ln n}/(nM)\to\infty$. The proof deletes many players at once, redistributes their responsibilities to fewer new players, and controls tests involving several of these replacements.

[Transferring private tests](transfer.md) · [Merging a pair](merge.md) · [Counting distinct predecessor sets](distinct.md) · [Mixed orientations](reverse.md)

A minimum tournament of order $M=f(n)$ has at least $(\ln 2-o(1))nM/\ln n$ sets of size $n$ with at most $2+2n\lfloor n\ln 2/\ln n\rfloor$ common predecessors. One proof merges two players and counts the different predecessor sets forced by the failure of every such merger. [The weighted inequality](transfer.md) addresses the smaller cutoff of $n$ predecessors. Use `make merge` to test the merger on small tournaments.

At infinitely many indices $n$, every minimum tournament also realizes a prescribed pattern of $r$ wins and $\ell$ losses against a positive fraction of ordered lists with the expected scale of multiplicity, when $r+\ell/(2\ln 2-1)\le (1-\epsilon)n$ for fixed $\epsilon>0$. The [comparison with erasures](reverse.md) explains the sampling law and gives a stronger frequency statement for sublinear list lengths.

## Homogeneous binary equations

[The line count](lines.md) gives a quantitative obstruction. Label a group by all nonzero binary vectors of dimension $n+1$. For each outside player try making the group members who beat it exactly the nonzero solutions of a homogeneous linear equation. This covers all $n$-sets of outsiders. On a set of indices $n$ of natural density one, every minimum tournament requires changes from predicted wins to actual losses on at least a fraction $1/16-o(1)$ of the cross games, even allowing arbitrary internal tournaments. Use `make lines` for small examples.

## The last step and tournaments in which every deletion matters

[Prescribed multiplicity](last.md) · [One private set for each player](protected.md) · [Finite checks](last.py) · [Recorded output](last.txt)

Let $\nu_i$ be the minimum number of common predecessors over all $i$-sets, and take $M=\lceil(\ln 2+n^{-1/4})n^2 2^n\rceil$. At order $M$ and with $\nu_n\ge k$, where $1\le k\le Kn$ for fixed $K$, the smallest possible $\nu_{n-1}$ is within $O_K(1)$ of the **least integer** $m\ge n+k$ satisfying

$$
 M\binom{m-k}{n}\ge k\binom mn.
$$

For $k\le n/10$ the value is exactly $n+k$. The proof gives the logarithmic correction for linearly growing $k$ above the transition in the note.

At the same order there also exist tournaments with $S_n$ in which deleting any player destroys $S_n$, each player has just one private $n$-set and a unique $(n-1)$-set minimizes the number of common predecessors. This minimizing set has $n+2$ predecessors and **no private completion**. The proof uses a conditional form of the local lemma. The examples can be made smaller by a deletion combined with a single edge reversal. They do not determine the minimum order.

Run `make last` to check the finite extension and threshold calculations, the conditional probability bound and the Paley examples. The asymptotic proofs use no numerical experiments.

## Additive orders and nonlinear comparisons between teams

[Proof](antidiagonal.md) · [Code](antidiagonal.py) · [Checks](antidiagonal.txt)

Consider $m$ teams of all binary words of length $m-1$. Order the opponents of team $i$ by $i+j+a$ modulo $m$, skipping the team itself. Each comparison uses the two corresponding bits and an arbitrary function of the two preceding prefixes, subject to the mixed monomial condition in the note at equal positions $d\ge4$. For this family a list of $7m/8+O(1)$ targets always suffices to leave no common predecessor. Thus $S_n$ requires $m\ge(8/7)n-O(1)$. A variant with restrictions only at seven positions still requires $m\ge(216/215)n-O(1)$. Neither assertion applies to all tournaments. Run `make antidiagonal` to reproduce the finite checks.

## What can be forced using actual tournament columns?

[One exceptional set](real.md) · [Branching strategies](branches.md) · [Three terms of the threshold, in Spanish](window.md)

There are tournaments of order $(\ln 2+o(1))n^2 2^n$ where **exactly one** $n$-set $P$ has no common predecessor. Every other $n$-set has at least $n^{2-o(1)}$ common predecessors. Every test of at most $n$ rows can be eliminated by one target if that target also eliminates itself. Even with full knowledge of the tournament, when the first player makes any feasible requests in the [individual probability game](margins.md), the second player can use actual targets and avoid a fixed set of $n-1$ members of $P$ on every path. The sampled targets can never form a dominating set in $n$ rounds. This is a limitation of that game.

A more specific rule asks to eliminate any set of at most $n$ currently active rows in a single step and allows a different continuation after each possible response. For independent fair games and $M\ge c_0 n2^n$ with $c_0>0$ fixed, this rule and the more restrictive private-set certificate below have a common threshold for $M2^{-n}$ up to $o(n)$. Writing $C=\sqrt2\ln 2$, the transition is at

$$
 C n^{3/2}+\tfrac12 n\ln n+(1+\ln C-\tfrac32\ln 2)n+o(n).
$$

This threshold is for the two specified rules. It does not estimate the least order with $S_n$. Run `make branches` to compare [the four finite recurrences](branches.py) with [their saved output](branches.txt) and [rounding, type and overlap checks](real.py) with [their output](real.txt). The numerical experiments are supplementary.

## Private sets, deletion and actual tournament responses

[Poisson law](deletion.md) · [Single-deletion criticality](critical.md) · [Paths with private witnesses, in Spanish](shells.md)

An $n$-set is private at a player if that player is its only common predecessor. In a fair random tournament, let $\mu$ be the expected number of private $n$-sets at one player. For $M2^{-n}\sim (\ln2)n^2$ and $\mu-\ln M\to x$ finite, the number of players without a private set converges to a Poisson variable of mean $e^{-x}$. The property $S_n$ fails with high probability in this window. For every $0<\gamma<\log_2(4/3)$ and all sufficiently large $n$, at **every** order $M\ge n$ the probability of $S_n$ together with its destruction by each single deletion is at most $\exp(-2^{\gamma n})$. A least-order tournament must satisfy both conditions. This bound concerns probability and does not imply nonexistence.

A separate note requires each response to come from a real tournament column. It considers a particular certificate for a sequence of $n$ targets with no common predecessor. Each target must be uniquely forced by a private $n$-set among the rows that are still active, and that set must have no internal winner. In the fair model the transition for this certificate is at $(\sqrt2\ln2+o(1))n^{3/2}2^n$ in the range $M\ge c_0 n2^n$ for fixed $c_0>0$. The unrestricted search may use other certificates, and the threshold for $S_n$ in fair tournaments is larger.

Run `make deletion` for [small exact examples and numerical diagnostics](deletion.py) and compare the [output](deletion.txt). None of these experiments enters the proofs.

## Local multiplicities on all subsets in a fair random tournament

[Extremal averages](restricted.md) · [Threshold for the adaptive game](localgame.md)

For a fixed $K>1$, let $h=\lfloor Kn\rfloor$, $a=K/(K-1)$ and $M=2^n n^{O(1)}$ with $\ln M=n\ln2+O(\ln n)$. From a set of at least $h$ targets draw a uniform $t$-subset. For $t$ in a fixed interval $[(1-\delta_K)n,n]$, the largest average number of common predecessors over all such sets is, with high probability,

$$
 M2^{-t}+an+a^2\log_2(M/(n2^n))+O_K(1).
$$

The individual-probability game below can be enlarged to let the first player recompute the minimum number of witnesses on any subset after every round. The leading threshold is unchanged in a fair random tournament. There are orders at which actual targets can eliminate all common predecessors with high probability, while a response law preserving only the required individual probabilities can prevent this on every path. The game still allows responses which are incompatible with any one tournament.

Run `make subsets` for [finite checks](subsets.py) and compare the [output](subsets.txt). The asymptotic results do not depend on these examples.

## Prescribed probabilities against all opponents

[Finite criterion](clocks.md) · [Entropy bound](entropy.md) · [Exact threshold using only individual probabilities](margins.md)

Suppose every $t$ targets have at least $m$ common predecessors. One can ask for a different winning probability against each of the opponents, simultaneously, with no atom larger than $1/m$ in the strategy. A condition involving the sum of binary divergences and a correction for the $t$ largest requests suffices. For example, in a tournament of order $2^n n^{O(1)}$ with $S_n$, one strategy wins with probability at least $3/5$ against each member of any specified group of $n$ opponents and at least $2/5$ against every other opponent. The strategy can depend on the group. In the nearly balanced case we also bound the entropy deficit from uniform.

How far can these guarantees go? In a game retaining only individual probabilities, even when the profiles can change after each round, the exact threshold satisfies a rounded version of the elementary counting recursion. Its leading constant is below $0.774375$, less than the proved bound $0.7766$ for tournaments. The game drops compatibility between the responses to different choices of targets.

Run `make profiles` for the six integer comparisons and the finite checks of the clock densities, point probabilities and rounding laws. [Source](profiles.py) · [Recorded output](profiles.txt). Only the six comparisons are used to separate the two constants.

## Transitions between nearly minimal predecessor sets

[Two-step theorem](two.md) · [Three-step proof](escape.md) · [Two-block construction](mixed.md) · [Many prefixes](prefixes.md) · [Nonlinear comparison rules](masks.md)

Write $a=2.5621833827\ldots$. Fix $n-3$ targets in a tournament of order $2^{n+o(n)}$ with $S_n$. On their common predecessors take columns corresponding to adding one more target. Call a column small if it has size at most $(a+\delta)n$. Start at any small column, draw a uniform $n$-subset of it, and choose a new column disjoint from the sample. Repeat with fresh samples. For some absolute $\delta>0$ the chance of a small first response followed by one of size at most $11n$ is at most $2e^{-\delta n}$, even with full knowledge of the family and adaptive responses. If the original targets have at most $29n$ common predecessors, the chance of even a small first response is less than $e^{-\delta n}$.

The [three-step argument](escape.md) used a dimension count. Two steps leave room for all the dimensions in that count. A [second channel](twosteps.md) and a [binary divergence comparison](positive.md) first excluded a particular construction. The [general two-step proof](two.md) conditions on replicas of the intermediate column, uses the inverse of a matrix of second moments to control cross covariances and couples two intermediate responses. The expected intersection would violate the lower bound required of every pair.

The constructions explain the remaining limitation. A single small column can occur with every other extension much larger. Even $\Theta(n2^n)$ different sets of $n-2$ targets can share exactly the same nearly minimal predecessor set. The largest size of a block in which **all** $(n-2)$-subsets do this is determined up to an additive constant in the stated regime.

The separate [nonlinear team bound](masks.md) extends the earlier affine obstruction to a bilinear rule with an additional function of each label. The theorem requires a lower bound on each positive distance to the affine functions and a condition on teams whose incoming functions are all affine. It covers, for example, bounded-degree functions with both directions of each pair affine or both nonaffine.

Run `make transitions` to check the [rational inequalities and finite examples](transitions.py) against [their output](transitions.txt), the [two-step set identities](twotest.py) against [six finite examples](twotest.txt), the [channel comparison](positive.py) against [its rational bounds](positive.txt), and the [two-step inequalities](two.py) against [their rational bounds](two.txt). The growth problem remains open.

## Conditional divergence tests and a sharp local threshold

[Lower bound](output/pdf/tilt.pdf) · [LaTeX](tilt.tex) · [Rational certificate](tilt.py) · [Integer tables](tiltdata.py) · [Independent numerical check](checktilt.py)

Two exponential tests eliminate an unknown sample probability on the rows retained after one witness. A cubic bound for the gain from a noisy observation and ten comparisons through depth seven give

$$
\liminf_{n\to\infty}\frac{f(n)}{n2^n}\ge\frac{7766}{10000}.
$$

The same bound holds for the geometric mean of the part sizes of a bipartite tournament with the property on both sides. The previous bound in this repository was 0.7755.

[Sharp residual for two remaining targets](output/pdf/depthtwo.pdf) · [LaTeX](depthtwo.tex)

A separate construction attains the elementary counting bound for the number of common predecessors of a set of size $n-2$. In tournaments of order $2^n n^{O(1)}$ that number is at least $an-O(\ln n)$, where $a=2.5621833827\ldots$. There exist tournaments of order $(\ln 2+o(1))n^2 2^n$ with $S_n$ and some such set with $an+O(\ln n)$ predecessors. The paper also treats the exponential rate for a range of parameters in [Question 4.5 of Alon, Bucić, Christoph and Krivelevich](https://doi.org/10.1017/fms.2024.120).

Three further notes examine what a solution would have to control.

* [Small common predecessor sets](private.md) gives exponentially many disjoint extensions sharing the same small predecessor set under stated local size hypotheses. Contraction produces private sets at the expense of a lower guaranteed index.
* [Adaptive tests](oracle.md) gives a distribution of fixed response lists that resists exponentially many adaptive queries. Knowing the list can expose a bad pair in two queries. This is a local information restriction.
* [Triangular team rules](triangular.md) proves that a family of tournament constructions with $n+o(n)$ teams requires comparison ranks close in mean to an additive order modulo the number of teams. The exceptional orders remain possible under this test.

Run `make tilt` with Python 3.10+ and no third-party packages. It checks [the exact certificate output](tilt.txt) and compares it with a separate 60-digit decimal calculation. It also checks [ten rational comparisons](private.py) and [finite identities and numerical examples](residual.py) against [recorded output](residual.txt). Run `make tilt-pdf` to rebuild both papers. The decimal calculation and the examples are diagnostics. Only the rational certificate is used for 0.7766.

## Binary affine teams and adaptive queries

* [The harmonic lower bound](output/pdf/teams.pdf) · [Source](teams.tex). In an ordinary tournament split into teams of $2^n$ players labelled by all binary vectors of length $n$, suppose each pair of teams uses its own rule affine over $\mathbb F_2$ in each label separately. Internal matches are unrestricted. Property $S_n$ requires at least $n\ln n-n\ln\ln n-O(n)$ teams. The paper includes unequal dimensions, bipartite variants and a construction with $(1+o(1))n^2$ teams. The proof blocks a possible exceptional team by reducing the rank of the remaining equations. A second argument uses extra tests to keep the surviving dimensions small.
* [Search in a random tournament](output/pdf/stars.pdf) · [Source](stars.tex). A query reveals all the edges incident to a vertex. For $M=dn2^n$ with $d\to\infty$ and $d=O(n)$, let $\ln(Q/n)/d\to a>0$ with $Q\le M$. For any fixed $0\le c<1$, the threshold for finding $n$ vertices with at most $cdn$ common predecessors is $a=1-c+c\ln c$, with value $1$ at $c=0$. Below it even adaptive searches fail with high probability. Above it a fixed list suffices with high probability. The endpoints at equality are left open. This describes search under the fair random law.

Run `make search` to compare [the exact finite examples](search.py) with [their saved output](search.txt), and `make search-pdf` to rebuild both notes. Adaptive and fixed lists can have very different finite probabilities. The program also checks all 512 binary affine games on a pair of planes. The asymptotic arguments do not depend on these computations.

## Structural results for deterministic tournaments

The following three notes concern the deterministic problem and its bipartite variant. Their proofs do not use numerical estimates from a program.

* [A binary rank bound](output/pdf/rank.pdf) · [Source](rank.tex). In the bipartite problem, if both parts have at most $2^{n+o(n)}$ vertices then the incidence matrix has binary rank at least $(5/2-o(1))n$. This strengthens the rank estimate in the earlier [note on constructions](output/pdf/obstructions.pdf). The proof finds a linear change of coordinates using squared Fourier coefficients. It then covers the remaining columns by a small number of affine spans. The adjacency matrix of an ordinary tournament already has rank at least $(M-1)/2$.
* [A distribution for every partition](output/pdf/equilibrium.pdf) · [Source](equilibrium.tex). Each partition into $m$ teams with $\ln(mM/2^n)=o(n)$ admits a distribution of high entropy whose conditional distributions on the teams have small mean squared bias against the same target law. As an application suppose each pair of teams uses its own total order to decide cross-team matches, with at most $d$ exceptions per vertex. If $m$ and $M/2^n$ are polynomial and $d\le 2^{(1-\gamma)n}$ for fixed $\gamma>0$, one team has size at least $(1-o(1))2^t f(n-t)$ for some $t=O(\log n)$. The paper gives the more general hypotheses.
* [Sampling targets and common predecessors](output/pdf/strategy.pdf) · [Source](strategy.tex). If every $t$ targets have at least $m$ common predecessors, put $B=\ln(M/(m2^t))$. There is a target law with entropy deficit at most $B$ against which every vertex wins with probability at most $(1+B/t)/2$. The paper also bounds how frequently a target can leave almost all current predecessors in place, and gives expansion bounds for rare families of tuples. The two sampling laws in this note have different guarantees.

Run `make structure` with Python 3.10+ for the [finite tests](structure.py) and compare the [output](structure.txt). These include three Paley tournaments, a twin-vertex variation, 3,418 interleavings of two teams with rational weights, and tests of the Fourier identities and union estimate. Only the entropy and logarithmic drift checks use floating point. Use `make structure-pdf` to rebuild these three PDFs.

## How much independent noise can a Schütte tournament tolerate?

[Proof](output/pdf/noise.pdf) · [Source](noise.tex) · [Experiments](frontier.py) · [Research log in Spanish](RESEARCH.md)

For independent orientations with any probabilities in $[\varepsilon,1-\varepsilon]$, if $n\varepsilon\to\infty$ and $M\le(\ln 2-\delta)n^2 2^n$ for a fixed $\delta>0$, then the probability of $S_n$ tends to zero. This matches the leading constant achieved above the threshold by fair orientations. The same obstruction applies to independent reversals in an arbitrary base tournament. At $M\le Cn2^n$ with fixed $C<1$, even $2^n\varepsilon\to\infty$ suffices for failure with high probability. The paper gives additional bounds in between.

The proof samples target sets using a fixed point and bounds a weighted second moment. For very sparse reversals it assigns opponents to distinct slots at targets and averages over the assignments. The theorem does not preclude exceptional deterministic tournaments.

### Two companion notes

* [All column intersections in random local models](output/pdf/blocks.pdf) · [Source](blocks.tex). For fixed $k\ge 2$, a local binary array must cover every $n$ rows by zeros and leave more than $n$ common ones in every $k$ columns. A sharp threshold applies when $2^{n+o(n)}$ columns are independent and identically distributed and groups of $o(n)$ rows are independent within each column. A fixed-weight example on $13n$ rows for $k=2$ shows why this qualification matters.
* [Obstructions to affine and cyclic constructions](output/pdf/obstructions.pdf) · [Source](obstructions.tex). A bipartite construction with one side made of parallel translates of binary dimension $n$ needs $\Omega(n^2)$ translates even at fixed positive density. Arbitrary nonempty subsets require $\Omega(n\log n)$ translates. The paper also treats binary rank, the special case with all nonzero linear forms as rows, and a cyclic rule for comparisons between teams in ordinary tournaments.

Run `make frontier` with Python 3.10+ to compare the [finite tests](frontier.py) with their [recorded output](frontier.txt). They check the sampling inequality on a finite grid, compare exact joint weights by two methods, check the fixed-weight example and exhaust all nonempty subsets of the four-dimensional binary space for a quotient lemma. The tabulated roots are numerical. None of the three proofs depends on the experiments. Use `make frontier-pdf` with pdfLaTeX to rebuild the three PDFs.

## Coupling successive witnesses in Schütte’s tournament problem

[Revision submitted as 6Z9EST](https://github.com/mocca95/erdos-902-variance/tree/a07f7e0cad4ce76fac1df70d758612716d7066bc) · [Submission page if public](https://erdosproblemaday.com/submission/6z9est)

[Read the second paper](output/pdf/cascade.pdf) · [LaTeX source](cascade.tex) · [Channel certificate](channel.py) · [Joint certificate](cascade.py) · [Research log in Spanish](RESEARCH.md)

Let $f(n)$ be the minimum order of a tournament on at least $n$ vertices in which every $n$-set has a common predecessor. The new lower bound is

$$
\liminf_{n\to\infty}\frac{f(n)}{n2^n}\ge \frac{7755}{10000}=0.7755.
$$

It applies also to the geometric mean of the two side sizes of a bipartite tournament with the property on both sides. The order of growth remains open. The classical upper bound is $(\ln 2+o(1))n^2 2^n$.

## How the second paper passes 0.775

The [earlier paper](output/pdf/paper.pdf) showed that a particular list of scalar inequalities admits a profile approaching 0.775. The second paper changes the joint law of two random choices. A noisy observation of the second witness lets the first sample gain conditional overlap at a controlled information cost. Three copies drawn given the observation and the first witness test how much variance remains. A separate independent observation handles dependence between the predicted sample bit and the posterior. Adjacent steps share one entropy inequality.

Section 7 explains a remaining obstacle. The new scalar constraints admit a profile tending to 1. Random arrays also realize those limiting sizes on typical paths while leaving arbitrary intersections uncontrolled. Neither construction is an upper bound on $f(n)$.

## Verify the second paper

Run these commands from this directory with Python 3.10 or later. No third-party Python packages are needed.

| Command | Role | Saved output |
| --- | --- | --- |
| `python3 channel.py` | Checks the binary coupling lemma on the entire unit square by rational subdivision | [channel.txt](channel.txt) |
| `python3 cascade.py` | Uses [certify.py](certify.py) for logarithms. Checks the information bound for the signal, the six pairs of inequalities and the three positive linear combinations | [cascade.txt](cascade.txt) |
| `python3 diagnostics.py` | Demonstrates the dependence issue on two bits exactly and compares the profile identities numerically at eleven depths | [diagnostics.txt](diagnostics.txt) |

The first two programs certify the proof. The third is a separate experiment. An [independent rational implementation](independent902.py) reads only the two literal tables and enumerates all information and size endpoints jointly. Run it with `python3 independent902.py` and compare the [output](independent902.txt). `make signals` also compares all four outputs. Use `make signals-pdf` to rebuild the second PDF with pdfLaTeX.

## First paper · Conditional variance in Schütte’s tournament problem

[Original revision](https://github.com/mocca95/erdos-902-variance/tree/e981df3d2124fae925000fdedd186a403d7e904b) · [Public verdict Z9WFBP](https://erdosproblemaday.com/submission/z9wfbp)

[Read the six-page proof](output/pdf/paper.pdf) · [LaTeX source](paper.tex) · [Exact certificate](certify.py) · [Research log in Spanish](RESEARCH.md)

Let $f(n)$ be the minimum number of vertices in a tournament on at least $n$ vertices in which every set of $n$ players has a common opponent who beat them all. The first bound was

$$
\liminf_{n\to\infty}\frac{f(n)}{n2^n}\ge\frac{7723}{10000}=0.7723.
$$

The result also holds for the geometric mean of the two side sizes in the bipartite problem, assuming each side has at least $n$ vertices and both satisfy the common predecessor condition. The order of growth remains open. The classical upper bound is $(\ln 2+o(1))n^2 2^n$.

### Previous method

[Mukunda](https://github.com/Vittal-Mukunda/erdos-902-schutte/tree/schutte-paper-v1) counts common predecessors at successive levels. [Patel](https://gist.github.com/Kapersky1337/5dc6b7804f0a0fcea5db54c5724e9e57) compares two successive choices and obtains 0.771523046875. [Svyable](https://github.com/Svyable/erdos-902/tree/faf656a136a076266eef5b5ef45aeb813196f991) reports an effective 0.77153268 for ordinary tournaments. The present bound is asymptotic.

Section 3 compares one random trace with the intersection of two conditionally independent copies. The same overlap enters both estimates. Keeping its slack bounds the conditional variance outside the first trace and improves the lower bound. Section 5 gives an explicit sequence satisfying the scalar inequalities at all levels. Its limiting coefficient 0.775 is a limitation of that system alone. It gives no upper bound for tournaments.

### Reproduce the earlier calculations

Use Python 3.10 or later with only the standard library. Run each script from this directory. The Make targets also compare the saved outputs.

| Command | Role | Expected output |
| --- | --- | --- |
| `python3 certify.py` | Exact rational enclosures for Sections 4 and 5, including 1,322 retained intervals | [checks.txt](checks.txt) |
| `python3 crosscheck.py` | Separate 65-digit numerical check with adaptive subdivision and a failing control at 5.70 | [audit.txt](audit.txt) |
| `python3 paley.py` | Finite checks of the overlap identities and entropy estimates on two Paley tournaments | [paley.txt](paley.txt) |

Only the first script enters the proof. It bounds logarithms by rational series and square roots by integer square roots. The second uses a different entropy formula. The third uses exact fractions for the counts and floating point for the entropy tests. The finite examples do not establish an asymptotic estimate.

Use `make check audit examples` for all three comparisons. Use `make paper` with pdfLaTeX and the packages listed in the source to rebuild the PDF, or `make all` to run all checks and rebuild the PDFs.

## Authorship and review

OpenAI Codex (GPT-6) developed and wrote the proof, code and documentation under the submitter’s direction. Separate Codex agents reviewed the arguments and calculations. No independent human verification or Lean formalization of this proof is claimed.
