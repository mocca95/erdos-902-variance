# Consistent tournament marginals for Schütte's problem

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A star is the list of all games incident to one specified player. Let
$D(A)$ denote the set of players beating every member of $A$, including
$D(\varnothing)=V$. A tournament has $S_n$ if every $n$ players have a
common predecessor. The construction below satisfies a relaxation of
this condition by consistent local probability laws.

The [construction on all overlaps](coherent.md) uses a different sequence of thresholds to obtain consistency even on the full common edge set of non-nested observations. Run `make localstars` for the [finite checks](localstars.txt).

## Statement

For all sufficiently large $n$ there are integers $b_0,\ldots,b_n$ with
$b_r\asymp n2^r$ uniformly, a set $V$ of size $M=b_n$, and a probability
law $\mu_S$ on the stars of every $S\subseteq V$, $|S|\le n$, with these
properties.

1. All games are tournament games, so the two entries of a shared game
   are opposite. The family of laws is invariant under relabelling. For
   $A\subseteq S$ the projection of $\mu_S$ to the stars of $A$ equals
   $\mu_A$.
2. The support consists of exactly those star configurations with
   $|D(A)|\ge b_{n-|A|}$ for every $A\subseteq S$. Call these configurations
   valid. The law has density $1+O(e^{-1000n(n-|S|+1)^4})$ on the valid
   configurations relative to fair independent games.
3. Fix any valid stars on $P$, write $r=n-|P|$, and take
   $0\le d\le\lfloor r/3\rfloor$. For any finite family of functions $g_i$,
   each depending on the stars of some $S_i\subseteq V\setminus P$ with
   $|S_i|\le d$, the matrix
   $$
   \left(\mathbb E_{\mu_{P\cup S_i\cup S_k}}
       [g_i g_k\mid\text{fixed stars on }P]\right)_{i,k}
   $$
   is positive semidefinite. The functions may use the fixed data on
   $P$ too. Here degree counts the number of whole stars in a term.
   Arbitrary functions of those stars are allowed.

Thus even positivity for sums of squares of linear star degree,
including the distance inequalities obtained by sums of squares,
can coexist with all the stated local intersection bounds at order
$O(n2^n)$. A nonnegative factor depending on $t$ further stars can also
be inserted in the expectation in part 3 if $3d+t\le r$. Condition on
those stars first and average. This applies in particular to
$|D(A)|-b_{n-|A|}$ if $|A\setminus P|\le t$. None of these assertions
supplies a joint law on all stars. The construction does not impose
minimum order, minimum transversals, or the consequences of comparing
different tournaments.

## The thresholds and a resampling estimate

Use the constants
$$
 C=10^{10},\qquad a_r=1+\sum_{k=1}^r k^2 2^{-k/2},\qquad
 b_r=\lfloor Cn2^r a_r\rfloor .
$$
We have $a_r<100$ by the geometric series and its first two derivatives.
A fair game is a single independent unbiased bit on an unordered pair.
Write $\mathcal F_S$ for all bits incident to $S$, write $G_S$ for the
validity event, and take all reference expectations under the fair law.

Fix $S$, $1\le s=|S|\le n$, and $i\in S$. In an arbitrary configuration,
resample the games from $i$ to $V\setminus S$ independently, keeping the
old bit with probability $p$ and using a fresh fair bit otherwise. For
$U\subseteq S$ containing $i$ put $t=n-|U|$. Call $U$ a minimal failure
if its own bound fails and all its proper subsets satisfy their bounds.
Uniformly in the initial configuration, if $0\le p\le 2^{-12-t/2}$ then
$$
 \Pr(U\text{ is a minimal failure after resampling})
 \le \exp[-10^6 n(t+1)^4].                                      \tag{1}
$$
In fact the event requires $|D(U\setminus\{i\})|\ge b_{t+1}$, determined
before the resampling. At least $b_{t+1}-n$ such players are outside
$S$, each beating $i$ with probability at least $(1-p)/2$ independently.
The binomial lower comparison has mean $m=(b_{t+1}-n)(1-p)/2$ with
$$
 m\le 100Cn2^t,\qquad m-b_t\ge 0.4 Cn2^{t/2}(t+1)^2 .
$$
Indeed $b_{t+1}/2-b_t\ge Cn2^{t/2}(t+1)^2/\sqrt2-1$ and the cost of
resampling bias is at most $100 Cn2^{t/2}/4096$. The usual binomial
lower tail $\exp(-(m-b_t)^2/(2m))$ gives (1). The same proof allows
any additional $n$ of the outside bits to be fixed arbitrarily, since
even subtracting another $n$ possible players leaves the displayed
mean gap.

## Marginal conditions with extra games

We construct densities $f_S$ with $f_\varnothing=1$, and the following
stronger consistency, writing $R=n-s$. For each $i\in S$ and
$T\subseteq V\setminus S$ of size at most $R$ impose
$$
 \mathbb E[f_S\mid\mathcal F_{S\setminus\{i\}},
         \text{ games between }i\text{ and }T]=f_{S\setminus\{i\}}.  \tag{2}
$$
The extra games are essential here. A star omitted from a smaller
test can still share games with the stars added in a larger one.

Assume the densities on smaller sets have already been constructed.
An initial signed function satisfying (2) is
$$
 h=\sum_{A\subsetneq S}(-1)^{s-|A|+1}f_A .                      \tag{3}
$$
Indeed each term for $A$ containing $i$ projects to $f_{A\setminus\{i\}}$
by (2) at that earlier stage, with extra games to $(S\setminus A)\cup T$,
of size at most $n-|A|$. The remaining bits of the conditioning outside
$\mathcal F_A$ are independent of $\mathcal F_A$. The terms cancel in
pairs except for $A=S\setminus\{i\}$.

We need to remove the values of $h$ on invalid configurations while
preserving (2). We give a correction uniform in any input $h$ satisfying
(2). All smaller densities vanish on invalid configurations by induction.

For each $i\in S$ and $R\le t\le n-1$, let $T_{i,t}$ be a signed mixture
of the preceding resampling operators at
$$
 p_\ell=2^{-12-t/2}\ell/(R+1),\qquad 1\le\ell\le R+1 .
$$
Choose weights by interpolation of polynomials of degree at most $R$
at $p=1$. The sum of their absolute values is at most
$\exp(20(R+1)(t+1))$. Indeed each Lagrange numerator at $1$ is at
most one in absolute value, and summing the reciprocal denominators
gives
$$
 ((R+1)2^{12+t/2})^R 2^R/R! .
$$
The bound follows from $R!\ge(R/e)^R$ when $R\ge1$, with the case
$R=0$ immediate.

These operators commute with each other and with coordinate
conditional expectations. In the orthogonal basis of products of
independent fair signs, resampling has multiplier $p^k$ when $k$ of
the signs are among the resampled bits. In particular $I-T_{i,t}$
projects to zero under every conditional expectation in (2) with this
$i$, by interpolation. The operators for distinct players act on
disjoint sets of bits, since the games inside $S$ are left unchanged.

## Grouping the failures

For a fixed configuration let $\mathcal B$ be its family of minimal
failures in $S$. Use inclusion-exclusion in the form
$$
 1_{G_S^c}=\sum_{\varnothing\ne\mathcal A\subseteq\mathcal B}
                   (-1)^{|\mathcal A|+1}.
$$
Group terms by $L=\bigcup_{U\in\mathcal A}U$ and by the vector
$t_i=\max_{i\in U\in\mathcal A}(n-|U|)$ for $i\in L$. Let
$c_{L,\mathbf t}$ denote the resulting coefficient, viewed as a function
of the configuration. It depends only on $\mathcal F_L$, is supported on
$G_L^c$, and $\sum_{L,\mathbf t} c_{L,\mathbf t}=1_{G_S^c}$.

For $\varnothing\ne B\subseteq S$, sum these coefficients over
$L\supseteq B$ and all the $t_i$ outside $B$, keeping the vector on $B$
fixed. Denote the sum by $c^B_{\mathbf t}$. We have
$$
 |c^B_{\mathbf t}|\le 2^{|B|}.                                     \tag{4}
$$
To check this, allow each maximum on $B$ to be at most a specified
threshold, using $-1$ for a player in no chosen set. The nonempty
subfamilies that qualify are all nonempty subfamilies of the individual
minimal failures meeting the thresholds. Their alternating sum is zero
or one. Taking one finite difference in each coordinate of $B$ bounds
the coefficient for exact maxima by (4). Since all prescribed $t_i$
are nonnegative, the exact condition includes membership of all $i\in B$
in the union. Moreover a nonzero coefficient requires, for every
$i\in B$, some minimal failure $U$ containing $i$ with $n-|U|=t_i$.

Define
$$
 \mathcal Rh=h-\sum_{L,\mathbf t}
      \left[\prod_{i\in L}(I-T_{i,t_i})\right]\, (c_{L,\mathbf t}h).     \tag{5}
$$
Every subtracted term projects to zero in (2). For $i\in L$ this
follows from interpolation. For $i\notin L$ move the operators through
the projection, then use that $c_{L,\mathbf t}$ is measurable on
$\mathcal F_{S\setminus\{i\}}$ and vanishes unless $f_{S\setminus\{i\}}=0$.
This proves preservation of the marginals.

Expansion of (5) gives $h1_{G_S}$ plus terms, up to sign, of the form
$$
 \left[\prod_{i\in B} T_{i,t_i}\right]\, (c^B_{\mathbf t}h),
 \qquad \varnothing\ne B\subseteq S .
$$
Write $v=\max_{i\in B}t_i$, taking one maximizing $i$. For each choice
of resampling probabilities in the product, expose the resampling of
$i$ last. A nonzero integrand requires a minimal failure of size $n-v$
containing $i$. By (1) and a union bound the conditional probability is
at most $2^n\exp(-10^6 n(v+1)^4)$. Use (4), the product bound on the
absolute weights, and the fact that the integrand vanishes on valid
configurations. For each $v$ there are at most $2^n(v+1)^n$ choices of
$B$ and vector. Since $v\ge R$ we obtain
$$
 \|\mathcal Rh-h1_{G_S}\|_\infty
 \le \eta_s\|h1_{G_S^c}\|_\infty,\qquad
 \eta_s=\exp[-5000n(R+1)^4].                                     \tag{6}
$$
For example the total factor at $v$ before the probability exponential
is at most $2^{3n}(v+1)^n\exp(20n(v+1)^2)$.

Iterate (5) from (3). By (6) the invalid part decays geometrically,
while the total change on the valid part is at most
$\eta_s\|h\|_\infty/(1-\eta_s)$. The limit $f_S$ satisfies (2) and
vanishes on invalid configurations. To see positivity on valid ones,
put $\alpha_s=\exp[-1000n(n-s+1)^4]$. By induction the initial sum
(3) has norm at most $2^{s+1}$ and on $G_S$ differs from one by at most
$2^s\alpha_{s-1}$. The final error is at most
$2^s\alpha_{s-1}+2^{s+2}\eta_s\le\alpha_s$. This proves the claimed
support and density estimate, and normalization follows from (2).
The construction commutes with relabelling. This proves parts 1 and 2.

## Positivity for functions of several stars

Fix valid data on $P$ and take $r,d$ as in part 3, with $d\ge1$.
All reference probabilities in this section concern independent fair
games on $W=V\setminus P$. For $T\subseteq W$, $|T|\le2d$, the
conditional law of its stars, with games to $P$ already fixed, has
density $f_{P\cup T}/f_P$. It vanishes off $G_{P\cup T}$ and differs
from one there on the valid configurations by at most
$4\alpha_{|P|+2d}$.

For $S\subseteq W$ denote by $E_S$ the edges of the complete graph
on $W$ incident to $S$. Let $\mathcal H$ comprise all nonempty-family
intersections of the edge sets $E_S$ with $|S|\le d$, including each
individual $E_S$ and the empty edge set. Every member $H$ has the form
$$
 H=E_{A(H)}\cup J(H),\quad |A(H)|\le d,\quad |J(H)|\le d^2,
 \quad \Delta(J(H))\le d,
$$
where $A(H)$ consists of the players with their whole star present,
and $J(H)$ is a graph off $A(H)$. Indeed $A(H)$ is the intersection of
the corresponding sets $S$, since $|W|>d+1$. Every other vertex is
omitted in some $S$, so has degree at most $d$ in $H$. One of the
$S$ covers all edges of $J(H)$, proving the edge bound. Consequently
$$
 |\mathcal H|\le (d+1)(d^2+1) M^{d+2d^2}\le e^{10nd^2}
$$
for large $n$, as $\ln M\le n$.

On each $H$ consider functions of its bits, supported on $G_{P\cup A(H)}$.
This event is determined by $H$ and the fixed data. Take the subspace
$U_H$ of such functions orthogonal in the fair law to all functions on
each strictly smaller $H'\in\mathcal H$, $H'\subsetneq H$. On valid
configurations any function of $H$ can be written as a sum of functions
in $U_{H'}$ over $H'\subseteq H$ in the family. To prove this, restrict
to the valid configurations of $H$, project orthogonally away from
the span of the functions on the strictly smaller sets, and extend
the remainder by zero. This remainder is in $U_H$. Apply induction
to the projected part since validity passes to smaller sets. Also
$U_H$ and $U_{H'}$ are orthogonal under fair games for $H\ne H'$.
For incomparable sets, condition on their intersection, also in
$\mathcal H$, and use independence of the remaining disjoint bits.
For nested sets orthogonality holds by definition.

For each $H$ choose a set $S_H$ of at most $d$ players with
$H\subseteq E_{S_H}$. When we use functions on $H,H'$ in one expectation
we can take $T=S_H\cup S_{H'}$. The result is independent of the choices.
Indeed for an alternative pair the two sets of queried stars could
together have size $4d$. Change the representative for just one
function at a time. Then at most $3d\le r$ stars are needed for the
comparison, so consistency in part 1 applies.

For any $H\in\mathcal H$ such that $H\subseteq E_T$ and $|T|\le2d$, and any fixed bits on $H$
valid on $P\cup A(H)$, the fair conditional probability of
$G_{P\cup T}^c$ is at most
$$
 2^n\exp[-10^6n(r-2d+1)^4].                                      \tag{7}
$$
Indeed $A(H)\subseteq T$. A minimal failure must contain a player
$i\in T\setminus A(H)$. That player's bits outside $P\cup T$, apart
from at most $d$ fixed by $J(H)$, are still independent and fair.
For each candidate minimal failure take its first such player and
condition on all other bits. Apply (1) with $p=0$ and sum over at most
$2^n$ subsets.

Write $L(uv)$ for the conditional expectation using the laws in part 1
with $u\in U_H$, $v\in U_{H'}$. Using (7) for both functions and
Cauchy–Schwarz on the invalid event, then the density estimate on its
complement, gives
$$
 |L(uv)-\mathbb E_{\rm fair}(uv)|
 \le 5\alpha_{|P|+2d}\|u\|_2\|v\|_2 .
$$
Here the norms are for the fair law. In particular (7) multiplies the
squared norm when bounding the integral of $u^2$ on the invalid event,
since $u$ is zero for invalid bits on its own support.

To evaluate the square of a linear combination of the initial functions,
first decompose each as above and collect terms in each $U_H$, giving
one $u_H$ per $H$. Every decomposition holds on the support of the
relevant law and can be used in each pair expectation. Orthogonality
under the fair law now gives the lower bound
$$
 \sum_{H,H'} L(u_H u_{H'})
 \ge (1-5|\mathcal H|\alpha_{|P|+2d})\sum_H\|u_H\|_2^2\ge0
$$
since $r-2d\ge d$. This proves part 3.

## What the laws say about a long prefix

Take $j=\lfloor n/3\rfloor$ and $|P|=n-j$. One may fix valid stars
on $P$ so that $B=D(P)$ has size at most $2M2^{j-n}$. Indeed under
fair games the expected size is at most $M2^{j-n}$, and the density
of the constructed law is at most $1+\alpha_{|P|}$. In all the
conditional laws, every list $Q$ of up to $j$ additional targets
leaves at least $b_{j-|Q|}$ rows of $B$ beating the entire list.
Every distance or pattern test on the remaining columns that admits
a representation by the sums of squares in part 3 has the required
positivity, even after restricting the rows to $B$.

## Coverage in the reverse direction after the prefix

Fix $A\subseteq B$ of size $1\le t\le n$, and put $X=V\setminus(P\cup A)$.
Every member of $P$ loses to every member of $A$, so
$$
 |D(A)|=\sum_{x\in X} Z_x,\qquad Z_x=1_{\{x\text{ beats all of }A\}}.
$$
After fixing the stars of $P$, for $3d+1\le j$ and a sum $g$ of
functions each using at most $d$ stars from $X$, we have
$$
 L\left[\left(\sum_{x\in X}Z_x-b_{n-t}\right)g^2\right]\ge0 .          \tag{8}
$$
This means a sum of expectations, evaluating each term by its own
conditional law and using the single star of $x$ for $Z_x$. In
particular, (8) holds simultaneously for all these row sets $A$ when
the functions use only columns outside $P\cup B$. The constant
function alone gives the reverse coverage inequality in conditional
expectation. The stronger assertion with support on the full stars of
$P\cup A$ is available when $t\le j$. We make no claim of such a joint
law when $t>j$.

For the proof put $p=2^{-t}$, $N=|X|$ and $m=Np$. In the fair law
the game blocks from $x$ to $A$ are independent for $x\in X$. Thus
$Z_x$ are independent Bernoulli variables of mean $p$. A sum $w$ of
functions of up to $d$ stars from $X$ satisfies
$$
 \mathbb E_{\rm fair}\left[w^2\sum_{x\in X}Z_x\right]
 \ge (m-2\sqrt{dm})\|w\|_2^2 .                                     \tag{9}
$$
To see this, condition on the other games, then decompose by subsets
$I\subseteq X$ of blocks. The component $w_I$ has mean zero separately
in every block of $I$, and vanishes for $|I|>d$ because a star from
$X$ reads only its own block. The components are mutually orthogonal.
In multiplication by $Z_x-p$ only diagonal terms and pairs
$I,I\cup\{x\}$ with $x\notin I$ contribute. The diagonal is bounded
below by $-dp\|w\|_2^2$ directly, but this cost can be avoided by
conditioning more finely first. Represent each random block by
independent $Z_x$ and an auxiliary random draw from its conditional
distribution for each possible value of $Z_x$. Condition on all
auxiliary draws. Each block now uses just its Bernoulli variable.
The mean-zero coordinate is $(Z_x-p)/\sqrt{p(1-p)}$, whose squared
value has inner product $1-2p\ge0$ with $Z_x-p$, so the diagonal is
nonnegative. The off-diagonal terms have absolute total at most
$$
 2\sqrt{p(1-p)}\sum_{I,x\notin I}\|w_I\|_2\|w_{I\cup\{x\}}\|_2
 \le 2\sqrt{pNd}\|w\|_2^2 .
$$
Here each lower set appears at most $N$ times and each upper set at
most $d$ times. Averaging the conditioned inequality gives (9).

Use the preceding decomposition into $u_H$ for $g$, taking only
intersections of $E_S$ with $S\subseteq X$. Put $w=\sum_H u_H$ on
the fair space. Each term still uses at most $d$ stars of $X$.
In comparing pair expectations, include the star $x$ as well whenever
$Z_x$ is a factor. A change of representative now needs at most
$3d+1\le j$ stars. In (7) and the density estimate replace $2d$ by
$2d+1$. The same proof, using $0\le Z_x\le1$, shows that replacing
the left side of (8) by the fair expectation for $w$ costs at most
$$
 5(N+b_{n-t})|\mathcal H|\alpha_{|P|+2d+1}\sum_H\|u_H\|_2^2
 \le \|w\|_2^2
$$
for large $n$. This also holds with $d=0$ and only the empty edge set.
Finally
$$
 m-b_{n-t}\ge Cn 2^{(n-t)/2}/\sqrt2-1-2n,\qquad
 2\sqrt{dm}\le 20\sqrt C n2^{(n-t)/2}.
$$
The first bound retains just the first increment of $a_n-a_{n-t}$
and subtracts the loss of at most $2n$ columns. Their difference
exceeds one. Equation (9) proves (8).

The open issue is global realization, or a stronger obstruction
requiring more than these local laws. The construction provides no
upper bound on the minimum order of an actual tournament with $S_n$.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
