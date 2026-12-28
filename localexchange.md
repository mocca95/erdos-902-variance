# Testing a proposed smaller transversal against the local laws

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

The [consistent tournament marginals](localstars.md) can also meet
the linear inequalities obtained by counting tests missed by every
proposed smaller transversal. In this variant the comparison $b_h\asymp n2^h$ is required only for $h\ge1$. Use
$$
 b_0=1,\qquad b_h=\lfloor Cn2^h a_h\rfloor\quad(1\le h\le n),
 \qquad C=10^{10},\quad a_h=1+\sum_{k=1}^h k^2 2^{-k/2},\quad M=b_n .
$$
The only change is at zero. It makes the minimal failure estimate
at $t=0$ easier. The construction, the positivity theorem and both
versions of the [reverse coverage inequalities](localrows.md) remain
valid. Indeed the only lower bounds on proper subsets needed in the
resampling estimate have indices at least one, and in the projection
argument for reverse coverage the row sets $R$ have $|R|<n$.
One must construct the laws anew with the revised validity events.

Let $j=\lfloor n/3\rfloor$ or $j=n$, and $|P|=n-j$. We can fix valid
stars on $P$ so that $B=D(P)$ has size $m=(1+o(1))M2^{j-n}$, and the
following holds. For **every** $H\subseteq V$ with $|H|<m$, and each
$y\in B\setminus H$, we have
$$
 \sum_{|Q|=j}\Pr\bigl(y\in D(Q),\ D(Q)\cap H=\varnothing
                 \mid \text{fixed stars on }P\bigr)
 \ge (1-o(1))\binom Mj\exp(-O(n)).                              \tag{1}
$$
Each probability uses the corresponding law on $P\cup Q$. The
estimates are uniform in $H,y$. For $j<n$ we may restrict the sum
to $Q$ disjoint from $P\cup B\cup H$.

A set meeting every $D(Q)$ for $|Q|=j$ is a transversal at level $j$.
By validity $B$ meets every test in its individual conditional law.
If $B$ were minimum in an actual tournament, each smaller $H$ would
miss at least one test. Inequality (1) gives a much larger sum than
one in conditional expectation, even prescribing $y$. In particular
$H=B\setminus\{y\}$ gives the count of private tests in $B$.
For $j=n$ this includes the linear conditions requiring every player
to have private $n$-sets. There is no assertion of a simultaneous
realization of the tests, no positivity claim for products of these
counts with arbitrary squares, and no implication of minimum order.

## Choosing the prefix

For $P=\varnothing$ there is nothing to fix. In general we may require
that every player in $P$ beats at most $0.6M$ players and that for all
$P'\subseteq P$,
$$
 \bigl||D(P')|-M2^{-|P'|}\bigr|
 \le 10^7 n2^{(n-|P'|)/2}.                                        \tag{2}
$$
Indeed in fair independent games $|D(P')|$ is binomial on $M-|P'|$
trials with probability $2^{-|P'|}$. The change of mean is at most $n$.
Since $a_n<50$ by the geometric series and $n-|P'|\ge j$, the binomial
tail at the displayed error is at most $2e^{-10n}$ for large $n$,
by the bound $2\exp(-u^2/(3\mu))$ at deviations $0\le u\le\mu$
from the mean $\mu$. A union bound suffices, and the outdegree condition
follows by the same estimate. Condition (2) implies validity, since
for $P'\ne\varnothing$, writing $h=n-|P'|$, the first increment of
$a_n-a_h$ gives
$$
 M2^{-|P'|}-b_h\ge Cn 2^{h/2}(h+1)^2/\sqrt2-1 .
$$
These stars have positive probability by the support theorem.
In particular $m2^{-j}\le 51Cn$ for large $n$.

## Forcing a missed test

Fix $H,y$. All but $o(1)$ of the $j$-sets $Q$ avoid $P\cup\{y\}$
and have no common predecessor in $P$. Indeed a given player of $P$
covers a fraction at most $0.6^j$ by the outdegree bound. When $j<n$
we may also require avoidance of $B\cup H$ since $jm/M=o(1)$.

For any such $Q$, use independent fair games conditional on the fixed
stars. Write $E$ for the event that $y$ beats $Q$ and no player in
$H$ beats $Q$. All random requirements are on disjoint lists of games,
one for each player in $\{y\}\cup(H\setminus(P\cup Q))$. Thus
$$
 \Pr(E)=2^{-j}(1-2^{-j})^{|H\setminus(P\cup Q)|}\ge \exp(-O(n)).
$$
The full set $P\cup Q$ has a common predecessor on $E$, namely $y$.
Subsets contained in $P$ are valid already.

Consider $P'\subseteq P$, $\varnothing\ne Q'\subseteq Q$ with
$h=n-|P'|-|Q'|\ge1$. On conditioning on $E$, the potential common
predecessors in $D(P')\setminus(P\cup Q)$ succeed independently.
Those in $H$ succeed with probability
$(2^{-|Q'|}-2^{-j})/(1-2^{-j})\ge2^{-|Q'|}-2^{-j}$,
and the rest with probability at least $2^{-|Q'|}$. Their total mean
$\mu$ satisfies
$$
 \mu\ge M2^{h-n}-10^7 n 2^{h/2}-n-51Cn .                         \tag{3}
$$
Here the error of (2) was multiplied by $2^{-|Q'|}$. Each of the
listed probabilities is at most $2^{-|Q'|}$ except possibly the
one for $y$, so also $\mu\le100 Cn2^h$ for large $n$.

For $1\le h<n$ we have
$$
 2^h(a_n-a_h)\ge \max\{80,\,2^{h/2}(h+1)^2/\sqrt2\}
$$
for large $n$. The second bound uses the first increment. It implies
the first one for $h\ge5$. For $1\le h\le4$ use $a_n\ge48$,
$a_1<2$, and $a_4<12$. Taking the convex combination of these two lower bounds with weights $2/3$ and $1/3$, respectively, it follows from (3) and the floors that
$\mu-b_h\ge 0.2 Cn2^{h/2}(h+1)^2$.
The exponential lower tail for independent Bernoulli variables now
bounds the probability of failure by $e^{-10n}$ or less. Summing over
at most $2^n$ subsets shows that conditional on $E$ the stars on
$P\cup Q$ are valid with probability $1-o(1)$.

On valid extensions the local density relative to the conditional
fair law is $f_{P\cup Q}/f_P=1+o(1)$ uniformly, by the construction.
This proves (1).

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
