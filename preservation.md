# How far can a repair that preserves original winners go?

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A test is an $n$-set. A winner beats every member of the test. A tournament of order at least $n$ has $S_n$ if every test has a winner. Start with a fair random tournament of order $M$ and allow any changes of games. We ask for $S_n$ in the result and that every test which initially had a winner retain at least one of its original winners. The [local lemma construction](simultaneous.md) does this. The result below rules it out a little further down. It even suffices to require retention for the tests that had a **unique** winner.

Put $L=\ln 2$, $p=2^{-n}$, $\lambda=Mp$, $d=1+\ln L-2L$ and
$$
 T(n)=Ln^2+n\ln n+dn+(1/L-3/2)\ln n.
$$
**Theorem.** For an absolute constant $C$ and every sequence $M\ge n$ with
$$
 \lambda\le T(n)-\ln\ln n-C,
$$
the probability of such a repair tends to zero. At $\lambda=T(n)+O(1)$ there is a choice of orders admitting such repairs with probability tending to one. Thus the coefficient of $\ln n$ is sharp for this class of repairs. This is not a lower bound for $f(n)$.

For $M<2^n$ the property is impossible. Indeed we can repeatedly append a target of maximum outdegree among the current winners to at least halve their number, padding the test when none remain. Hence assume $M\ge2^n$.

## Protected arcs

An arc $y\to x$ is protected if some test containing $x$ has $y$ as its only winner. Such an arc cannot be reversed in the allowed repair. For a fixed unordered pair its actual arc has an expected
$$
 \nu=\binom{M-2}{n-1}2p(1-p)^{M-n-1}
$$
such certificates. For $2^n\le M\le 2^n(T(n)-\ln\ln n-C)$ we can ensure $\nu\ge 4\ln n$ for large $n$. Indeed the consecutive ratio $(M-1)(1-p)/(M-n)$ decreases through one, so it suffices to check the endpoints. At $M=2^n$ the mean grows as $\exp((L+o(1))n^2)$. At the upper endpoint Stirling's formula as in [the local lemma calculation](simultaneous.md) gives
$$
 \nu=(1+o(1))\frac{2n}{\lambda}p^2\binom Mn e^{-\lambda}
 \sim \frac{2 e^{d/L+C}}{L\sqrt{2\pi}}\ln n.
$$
Choose $C$ accordingly.

Fix a test $W$ and $x\notin W$. Expose all games incident with $H=W\cup\{x\}$. This determines whether $W$ is uncovered and the set of losses $J=\{y\in W:y\to x\}$ of $x$ there. Write $j=|J|$. We need the following upper bound on the conditional probability of **no** protected arc $y\to x$ with $y\in J$, on regular exposed data:
$$
 \exp(-4j\ln n+o(1)).                                           \tag{1}
$$
Regularity here means that each member of $H$ beats $M/2+O(M^{2/3})$ vertices outside $H$ (use tolerance $2M^{2/3}$), and any two beat at most $0.30M$ in common there. Irregularity has probability $e^{-\Omega(M^{1/3})}$ by binomial concentration. We give details of (1) because the number of specified arcs need not be fixed.

Set $h=n-1$, $q=2p$ and $F=\binom{M-2}h q$. For each $y\in J$ consider all $h$-subsets $S$ outside $H$ beaten by $y$ such that no other member of $H$ beats $\{x\}\cup S$. On regular data the number per $y$ is $F(1+O(e^{-\delta n}))$ for an absolute $\delta>0$. Indeed the ratio of the full pool count to $F$ is $1+O(n M^{-1/3}+n^2/M)$ by expanding the binomial products, and the excluded sets come from $O(n)$ intersections of size at most $0.30M$. All these $S$ are distinct, also across $y$. Keep each independently with probability $t=4\ln n/\nu$.

Let $B$ be the vertices outside $H$ beating $x$. For each eligible $S$ the probability of retention and no winner on $S$ among $B\setminus S$ is
$$
 t(1-q)^{|B\setminus S|}=t e^{-\lambda}(1+O(e^{-\delta n})),
$$
decreasing $\delta$ if necessary, since $p M^{2/3}+np+Mp^2$ is exponentially small. This event certifies protection. The sum of probabilities is $4j\ln n+o(1)$, as $F e^{-\lambda}=\nu(1+O(e^{-\delta n}))$.

To bound the probability of avoiding all these events we use the argument of [the arc note](arclimit.md), equations (7)–(10). Replacing each unexposed complementary pair by two independent arc bits can only increase the avoidance probability. Indeed with coins and other bits fixed its indicator factors into two increasing functions, each using one direction. For independent arcs the events at disjoint $S$ use disjoint variables. For two distinct tests at overlap $\ell>0$ the joint event probability is at most
$$
 t^2\exp(-2\lambda+\lambda 2^{\ell-h}+o(1))
$$
by testing only competitors outside both sets. Per first test there are at most $O(jF)(3n^2/M)^\ell$ second tests at that overlap. Hence the sum over distinct overlapping pairs is $o(1)$, since $jFt e^{-\lambda}=O(n\ln n)$ and
$$
 \sum_{\ell=1}^{h-1}(3n^2/M)^\ell e^{\lambda 2^{\ell-h}}
   =O(e^{-\delta n}).
$$
For $\ell\le 3n/4$ this follows by a geometric sum, and above that the exponent from the power is at most $-(3L/4+o(1))n^2$ while the positive exponent is at most $\lambda/2$. Sequentially conditioning on avoidance gives (1). In detail, order the events, treating the discard coins as increasing coordinates. The current event is unchanged by conditioning on avoiding earlier disjoint tests, and its intersection with any earlier overlapping event can only decrease by Harris's inequality. If $D$ and $O$ denote avoiding the disjoint and overlapping earlier events respectively, the current event $A$ satisfies
$$
 \Pr(A\mid D\cap O)\ge\Pr(A\cap O\mid D)\ge
 \Pr(A)-\sum_{i\text{ earlier, overlapping}}\Pr(A\cap A_i).
$$
The first step uses $\Pr(O\mid D)\le1$. Multiply the complementary bounds.

## Almost every uncovered test remains impossible

Write $U$ for the number of uncovered tests, and $U_*$ for those uncovered tests at which at least one outside player has no protected loss. For fixed $W$ the probability of noncoverage is $b=(1-p)^{M-n}$. Conditional on noncoverage, $j$ for a fixed $x$ has the binomial law with parameters $n,1/2$ conditioned on $j\ge1$, by independence of the outside players. Both these conditions on $W,x$ are decided by the initial exposure. Thus summing (1) with its uniform error, and accounting for irregular data, gives
$$
 \frac{\mathbb E U_*}{\mathbb E U}
 \le (1+o(1))M\frac{p}{1-p}\big((1+n^{-4})^n-1\big)
       + M e^{-\Omega(M^{1/3})}/b=o(1).
$$
Here $Mp=O(n^2)$ and $1/b=\exp(O(n^2))$.

We have $\mathbb E U\to\infty$ since the first moment has its minimum on this interval at an endpoint by its consecutive ratio. At $M=2^n$ it grows as $\exp((L+o(1))n^2)$, and at the upper endpoint it is of order $n4^n\ln n$. Also $U/\mathbb E U\to1$ in probability. For two distinct tests at overlap $\ell$, ignoring potential winners in their union gives a joint probability at most $(1-2p+2^\ell p^2)^{M-2n+\ell}$, at most $b^2\exp(\lambda 2^{\ell-n}+o(1))$. Average over pairs as in the preceding geometric sum, with overlap weight at most $(3n^2/M)^\ell$ for $\ell>0$, now up to $n-1$. This gives the second moment claim.

By Markov's inequality, with high probability $U_*<U$. At any test counted by the difference every outside player has a protected loss, which cannot be reversed. That test cannot acquire a winner. This proves the claimed obstruction. The positive side follows directly from [the local lemma theorem](simultaneous.md).

A change that replaces winners even on initially private sets is outside the scope of this argument.

OpenAI Codex (GPT-6) developed and drafted this proof under the submitter's direction.
