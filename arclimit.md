# Private sets for every arc of a fair tournament

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

For a tournament of order at least $n$, property $S_n$ requires a common predecessor for every $n$-set. Let $D(Y)$ be the vertices beating all of $Y$. For an arc $e=y\to x$, let $Z_e$ count the $n$-sets $Y$ with $x\in Y$ and $D(Y)=\{y\}$. Call the arc protected if $Z_e>0$. Reversing this arc uncovers exactly $Z_e$ previously covered sets. Indeed a set losing a predecessor must contain $x$ and omit $y$, so it cannot gain $x$ as a predecessor. In a tournament with $S_n$, protection is equivalent to destruction of $S_n$ by this reversal. We consider protection even when $S_n$ fails.

Take independent fair games on $M\ge n$ vertices, with $n\to\infty$. Write
$$
 L=\ln 2,\qquad p=2^{-n},\qquad \lambda=Mp,\qquad m=\binom M2.
$$
For any specified pair, using its actual orientation, the mean is
$$
 \nu=\mathbb E Z_e=\binom{M-2}{n-1}2p(1-p)^{M-n-1}. \tag{1}
$$
At $M=n$ there are no such certificates and the binomial coefficient vanishes. For $M>n$ the win against $x$ is already specified. The other $n-1$ wins have probability $2p$, and the $M-n-1$ remaining players must all fail.

## The upper transition

**Theorem 1.** Suppose $M\ge 2^{n/2}$. For any fixed integer $r\ge1$ put
$$
 X_r=\#\{e: Z_e<r\},\qquad
 a_r=\nu-\ln m-(r-1)\ln\ln m .
$$
If $a_r\to x\in\mathbb R$, then
$$
 X_r\ \xrightarrow{\mathrm d}\ \operatorname{Poisson}
 \left(\frac{e^{-x}}{(r-1)!}\right).
$$
If $a_r\to+\infty$ then $\Pr(X_r=0)\to1$, and if $a_r\to-\infty$ then $\Pr(X_r=0)\to0$. In particular the probability of protection for **every** arc tends to $\exp(-e^{-x})$ when $\nu-\ln\binom M2\to x$.

To specify the center to within the window, set
$$
 b(s)=2Ln+2\ln s-L,\qquad
 G(s)=(n-2)Ln+(n-1)\ln s-\ln((n-1)!)+L-s .
$$
Let $s_r$ be the unique root in $[Ln^2/2,5Ln^2/4]$ of
$$
 G(s_r)=\ln\big(b(s_r)+(r-1)\ln b(s_r)\big). \tag{2}
$$
Then $M=2^n(s_r-x/(2Ln)+o(1/n))$ gives $a_r\to x$. Thus the width in the order is $2^n/(2Ln)$. For orientation, writing $c=1+\ln L-2L$,
$$
 s_r=Ln^2+n\ln n+cn+(1/L-5/2)\ln n+
 \frac cL-2\ln L-\tfrac12\ln(2\pi)
 +O_r((\ln n)^2/n). \tag{3}
$$
An explicit center accurate enough for the limit follows from a single correction. Let $s_0$ denote the displayed part of (3) without its error term. Then
$$
 s_r=s_0+G(s_0)-\ln\big(b(s_0)+(r-1)\ln b(s_0)\big)
 +O_r((\ln n)^2/n^2).
$$

There is a second transition for small orders, described at the end. The proof of the upper transition adapts the complementary-pair argument for [private sets at players](deletion.md). Here the head $x$ is compulsory. After exposing the endpoints, different heads give different pools of potential competing winners. In particular two distinct tests can agree on all $n-1$ unexposed targets.

## A joint estimate for specified pairs

Assume for now
$$
 M\ge 2^{n/2},\qquad \lambda\le 5Ln^2/4 . \tag{4}
$$
Fix $k$ distinct unordered pairs, with $k$ constant. Let $K$ be their endpoints and fix any orientations inside $K$. Write the resulting arcs as $e_i=y_i\to x_i$. Endpoints may repeat. For $0\le t_i\le1$ let $\eta=\nu\sum_i t_i$. Uniformly for $\eta\le Cn$ with $C$ fixed, we claim
$$
 \mathbb E\left[\prod_{i=1}^k(1-t_i)^{Z_{e_i}}
          \,\middle|\, \text{games inside }K\right]
 =e^{-\eta}\big(1+O(e^{-\delta n})\big) \tag{5}
$$
for some $\delta>0$. We use $0^0=1$. Independently retain each prospective incidence $(i,Y)$ with probability $t_i$. The left side is the probability that none of the retained incidences is private.

### Exposing the endpoints

Initially expose all pairs incident to $K$. We will also use this procedure with $H$ in place of $K$, where $K\subseteq H$ and $|H\setminus K|\le2n$. Put $W=V\setminus H$, $B_v=\{w\in W:v\to w\}$ for $v\in H$, and $C_x=\{w\in W:w\to x\}$ for heads $x\in K$. Throughout, pairs away from $K$ may independently have either complementary fair bits or two independent fair bits, one in each direction. Pairs incident to $K$ are tournament games.

Call the data regular if
$$
 \big||B_v|-M/2\big|\le 2M^{2/3}\quad (v\in H),\qquad
 |B_v\cap B_w|\le0.30M\quad(v\ne w\in H),
$$
$$
 \big||C_x\cap C_{x'}|-M/4\big|\le2M^{2/3}
 \quad(x\ne x'\text{ heads}).
$$
For each fixed $H$, failure has probability $e^{-\Omega(M^{1/3})}$ by binomial concentration. This bound holds also in any fixed mixed array just described. It is negligible even after multiplication by $M^{2n+O_k(1)}e^{Cn}$.

Let $h=n-1$, $q=2p$, and $F=\binom{M-2}h q$. For $i$ use all $h$-sets $S\subseteq B_{y_i}$ such that no member of $H\setminus\{y_i\}$ beats $\{x_i\}\cup S$. Write $\mathcal F_i$ for this family. For $H=K$ these are precisely the eligible tests with only the required head in $K$, called ordinary tests. With enlarged $H$ we use a subfamily of the original ordinary tests. On regular data
$$
 |\mathcal F_i|=F(1+O(e^{-\delta n})),\qquad
 u_{i,S}=(1-q)^{|C_{x_i}\setminus S|}
      =e^{-\lambda}(1+O(e^{-\delta n})).
 \tag{6}
$$
Here and below $\delta$ may decrease. The binomial coefficient for the full pool has relative error $O(nM^{-1/3}+n^2/M)$ from $F$. Excluded sets lie in at most $|H|$ intersections of size at most $0.30M$. The error in the logarithm of $u_{i,S}$ is $O(pM^{2/3}+np+Mp^2)$, exponentially small under (4). In particular $F e^{-\lambda}=\nu(1+O(e^{-\delta n}))$.

For $(i,S)$ eligible, the event $A_{i,S}$ that no member of $C_{x_i}\setminus S$ beats $S$ has probability $u_{i,S}$. It makes $\{x_i\}\cup S$ private at $y_i$. Distinct eligible tests with the same head must have different $S$, since there can be only one winner in $H$.

### The upper bound for avoiding all retained tests

On regular data, in every mixed array on $W$ the probability of avoiding all retained $A_{i,S}$ is at most
$$
 \exp(-\eta+O(e^{-\delta n})). \tag{7}
$$
Indeed, condition on the retention coins and on all but one unordered pair in $W$. The avoidance indicator factors as $f(a)g(b)$ for the two arc bits $a,b$ of this pair. Each factor for an individual test is increasing and uses at most one bit of the pair. Replacing complementary bits by independent ones increases the expectation by
$$
 \tfrac14(f(1)-f(0))(g(1)-g(0))\ge0. \tag{8}
$$
It suffices to prove (7) for independent directed arcs.

We record a joint bound also valid for the later replacement step. For distinct eligible tests $(i,S),(j,T)$ put $\ell=|S\cap T|$. Ignore all possible winners in $S\cup T$. For a row in both competitor pools, the probability of beating both free target sets is $q^2 2^\ell$. The exterior rows are independent, so the probability that none succeeds on either of its applicable tests is at most
$$
 \exp\big(-2\lambda+R_\ell+O(e^{-\delta n})\big),
 \qquad
 R_\ell=\begin{cases}
 \lambda 2^{\ell-h},&0\le\ell<h,\\
 \lambda/2,&\ell=h .
 \end{cases} \tag{9}
$$
For the first line use $|C_{x_i}\cap C_{x_j}|\le M/2+O(M^{2/3})$ and $1+z\le e^z$. For the second, the heads must be different and the intersection has size $M/4+O(M^{2/3})$. In either case the errors are $O(pM^{2/3}+np)$. These exterior tests use only pairs between $W\setminus(S\cup T)$ and $S\cup T$, so (9) holds for mixed arrays too.

For fixed $S,j$, the number of eligible $T$ at overlap $\ell$ is at most $O(F)(3n^2/M)^\ell$, by specifying $\ell$ points of $S$ in a uniform $h$-subset of $B_{y_j}$. We have
$$
 \sum_{\ell=1}^h(3n^2/M)^\ell e^{R_\ell}=O(e^{-\delta n}). \tag{10}
$$
If $\lambda<1$ the exponential is bounded. Otherwise $M\ge2^n$. Up to $\ell\le3n/4$ use the geometric sum since $R_\ell=o(1)$ uniformly there. Above this cutoff the logarithm of each term is at most $(-3L/4+5L/8+o(1))n^2$.

In the independent array, tests with disjoint free targets use disjoint bits. Treat the indicator of discarding a test as an additional independent coordinate. The retained bad events are decreasing. By (9) and (10) the sum of their joint probabilities over distinct overlapping tests is $O(\eta^2e^{-\delta n})$. To see the upper bound (7), order the events. First condition on avoiding the preceding events with disjoint targets. This leaves the current probability unchanged and by Harris's inequality can only decrease each joint probability of the current event with an earlier overlapping one. Subtract the sum of those joint probabilities and divide the remaining probability by the conditional probability of avoiding all earlier overlapping tests, at most one. This bounds the current conditional probability below by its original value minus the overlap sum. Multiplying the complementary probabilities proves (7) by (6). In the independent array, Harris's inequality in the other direction for the increasing avoidance events gives the matching lower bound
$$
 \prod_{i,S}(1-t_i u_{i,S})
 =\exp(-\eta+O(e^{-\delta n})).
$$
Here $\max_{i,S}t_i u_{i,S}=O(\eta/F)$, and $F\ge e^{\Omega(n^2)}$ under (4). Harris's inequality for product bits follows by induction from the conditional covariance identity on one bit.

### Recovering the tournament with relative error

Take $H=K$ initially and telescope (8) over a fixed order of the pairs outside $K$. A positive increment requires two retained ordinary tests $(i,S),(j,T)$ with opposite pivotal arcs of the pair. Write its endpoints as $a\in S\setminus T$ and $b\in T\setminus S$. Then $b\in C_{x_i}$ beats $S\setminus\{a\}$, and $a\in C_{x_j}$ beats $T\setminus\{b\}$. The required games use distinct unordered pairs even with overlap. Their probability is $(2q)^2$. Also no exterior competitor may win on either applicable test. Conditional on the initial regular data, these necessary conditions together with retention have probability at most
$$
 t_i t_j(2q)^2\exp(-2\lambda+R_\ell+O(e^{-\delta n})). \tag{11}
$$
The exterior conditions concern pairs disjoint from the two required rows inside the union.

Every retained ordinary test whose free targets avoid $S\cup T$ must also be avoided, since its factor is independent of the two pivotal bits. Expose all pairs incident to $H=K\cup S\cup T$ for each fixed choice. This decides the game conditions of (11). The new eligible families use only free targets outside $H$ and retain their fresh coins. On regular expanded data apply (7) to these families, giving an additional factor at most $\exp(-\eta+O(e^{-\delta n}))$. Summed errors from irregular expanded data are negligible by the concentration bound above after averaging over the initial exposure with the orientations inside $K$ fixed. This argument conditions on the exposed pairs for each fixed choice, without conditioning the unexposed games on pivotality.

There are at most $h^2$ endpoint choices per ordered pair of tests. Summing (11) by (10), now including $\ell=0$ with $e^{R_0}=1+o(1)$, costs $O(n^2 q^2\eta^2)$. Thus the total change in the avoidance probability is $O(e^{-\eta-\delta n})$. Averaging over the initial data proves (5) for ordinary tests.

### Sets meeting more endpoints

For each $i$, among the sets counted by (1) the fraction also containing a point of $K\setminus\{x_i,y_i\}$ is at most $(|K|-2)h/(M-2)$. Conditioning on the remaining orientations inside $K$ increases the expectation by at most $2^{\binom{|K|}2}$. Hence the expected number of retained exceptional private incidences is $O_k(\eta n/M)$. For each such prospective incidence $(i,Y)$ expose the pairs incident to $H=K\cup Y$ and its retention coin. This decides its occurrence. On regular expanded data the ordinary avoidance probability is at most (7), by restricting to the expanded families. The sum of the irregular errors is again negligible. Consequently the exceptional incidences change the ordinary avoidance probability by at most $O(e^{-\eta-\delta n})$, proving (5).

## From the joint estimate to the law

For $r=1$ and $\nu=O(n)$ take all $t_i=1$ in (5). The probability of no protection on the specified pairs is $e^{-k\nu}(1+O(e^{-\delta n}))$, uniformly even when endpoints coincide. For general fixed $r$, if $\nu\to\infty$ and $\nu=O(n)$, we get
$$
 \Pr(Z_{e_i}<r\ \text{for all }i)
 \sim \left(e^{-\nu}\frac{\nu^{r-1}}{(r-1)!}\right)^k . \tag{12}
$$
Indeed put $1-t_i=z_i/\nu$ for fixed nonnegative $z_i$. Then $e^{k\nu}\mathbb E\prod_i(z_i/\nu)^{Z_{e_i}}\to\exp(\sum_i z_i)$. Coefficients converge as well. At any positive radius $R$ the values at $(R,\ldots,R)$ are bounded eventually, so by nonnegativity the tails beyond total degree $d$ on a smaller box of radius $\rho$ are $O_R((\rho/R)^d)$. Every subsequence has a further subsequence with convergent coefficients, whose limits must be the coefficients of the limiting exponential by uniqueness. For each fixed vector $(j_i)$ the probability is therefore asymptotic to $e^{-k\nu}\prod_i \nu^{j_i}/j_i!$. Summing gives (12). If $\nu\to v<\infty$, the same argument on $[0,1)^k$ gives convergence to independent Poisson counts of mean $v$.

In the finite window, $\nu\sim\ln m$ and (12) multiplied by the falling factorial $(m)_k$ gives the asserted Poisson factorial moments. Off the window the first moment suffices when $a_r\to+\infty$, and the first two moments suffice when $a_r\to-\infty$. In the latter case the expectation diverges, using (12) when $\nu\to\infty$ and the bounded-mean limit along any subsequence with $\nu$ converging to a finite value. For (12), split at $\nu=(\ln m)/2$ to see the divergence directly.

For $\nu>6n$ under (4), use $k=1$ and $t_1=3n/\nu$ in (5). The probability of fewer than $r$ incidences is at most $2^{r-1}\exp(-3n+o(1))$, enough for the union bound since $\ln m\le2Ln+O(\ln n)$. For $\lambda>5Ln^2/4$, $\nu=o(1)$ uniformly by Stirling at the endpoint and the consecutive ratio $(M-1)(1-p)/(M-n)<1$ thereafter. The probability of even one specified pair being protected is then at most $\nu$. This finishes the proof of Theorem 1.

For the location, uniformly on the interval of (2) we have $\ln\nu=G(\lambda)+O(n^2p)$ and $\ln m=b(\lambda)+O(1/M)$. The difference of the two sides in (2) changes from positive to negative and has derivative $-1+O(1/n)$. Expanding at the root and using $b(s_r)\sim 2Ln$ gives the stated width and sign. Substitution of $s_0$ into (2) with Stirling's formula gives residual $O_r((\ln n)^2/n)$, proving (3) and the one-step correction by the derivative bound.

## Comparison with simultaneous repair

Write $A=\binom Mn$ and $B=Ae^{-\lambda}$. Near the upper transition
$$
 \nu=(1+o(1))\,\frac{2n}{\lambda}p^2 B .
$$
In the finite window $p^2B\sim L^2 n^2$. The number $U$ of uncovered sets satisfies $\mathbb E U=(1+o(1))B$ and $U/\mathbb E U\to 1$ in probability. Indeed for two distinct sets meeting in $j$ vertices the probability of joint noncoverage is at most $(1-2p+2^j p^2)^{M-2n+j}$. Relative to the square of the single probability this is at most $\exp(\lambda 2^{j-n}+o(1))$. Averaging with overlap weights at most $(3n^2/M)^j$ for $j>0$ as in (10) gives a second factorial moment at most $(1+o(1))$ times the squared mean. In particular $S_n$ fails with high probability here.

At the order in [the repair argument](repair.md), with
$$
 \lambda=Ln^2+n\ln n+cn+(1/L-1/2)\ln n+a+o(1)
$$
for fixed $a$, we instead have $p^2B\to e^{c/L-a}/\sqrt{2\pi}$. This order is above the upper transition by $(2\ln n+O(1))2^n$. In the initial tournament the fraction of protected arcs is
$$
 \frac{m-X_1}{m}
 =\big(1+o_{\Pr}(1)\big)\frac{2e^{c/L-a}}{L\sqrt{2\pi}\,n}.
$$
Indeed (5) for $k=1,2$ gives the mean fraction $1-e^{-\nu}+O(e^{-\delta n})$ and variance $O(1/m+e^{-\delta n})$. This concerns single reversals in the initial tournament. Simultaneous reversals can also destroy sets with multiple predecessors.

At the order in [the local lemma refinement](simultaneous.md), subtract $\ln n$ from this last expression for $\lambda$. Now $\nu\to v=2e^{c/L-a}/(L\sqrt{2\pi})$, and the protected fraction converges in probability to $1-e^{-v}$ by the same variance estimate. This order is $(\ln n+O(1))2^n$ above the upper transition. The [obstruction to repairs preserving private winners](preservation.md) uses the smaller group of arcs relevant to a single uncovered test.

## The lower transition

**Theorem 2.** For $n\le M<2^{n/2}$ put $d=n$ if $r=1$ and $d=n+1$ if $r\ge2$. Let
$$
 Q=M\Pr\big(\operatorname{Bin}(M-1,1/2)<d\big).
$$
For fixed $r$, if $Q\to u\in[0,\infty]$ then $\Pr(X_r=0)\to e^{-u}$. When $u$ is finite, the number of vertices having at least one outgoing arc with fewer than $r$ private sets converges to $\operatorname{Poisson}(u)$. The count here is of vertices, since each low-degree vertex can contribute many arcs.

For $M\le3n$, with probability tending to one every two vertices have fewer than $n$ common wins, by binomial concentration with mean $(M-2)/4$ and a union bound. There are also no vertices of outdegree zero with high probability. On this event every $n$-subset of a player's wins is private. A player of outdegree $j$ has exactly $\binom{j-1}{n-1}$ such sets on each outgoing arc, zero if $j<n$. Thus for large $n$ the deficient vertices are exactly those with degree below $d$.

For $3n\le M<2^{n/2}$, all outdegrees exceed $0.45M$ and every pair has at most $0.26M$ common wins with high probability, again by concentration. For any arc, among the choices of the other $n-1$ targets in the tail's wins excluding its head, the fraction also beaten by some competitor is at most $M(0.26/0.45)^{n-1}=o(1)$. Indeed a competitor must beat the head too. For tail outdegree $j$ and $c$ common wins, its fraction is at most $\binom{c-1}{n-1}/\binom{j-1}{n-1}\le(c/j)^{n-1}$ if the head is among the common wins, and zero otherwise. The total number of choices tends to infinity uniformly. This gives $X_r=0$ with high probability, and $Q=o(1)$ there.

It remains to count low degrees for $M\le3n$. Two low-degree indicators have nonpositive covariance, since given their shared game the remaining games are independent and their conditional probabilities move in opposite directions. Thus the variance of the count is at most $Q$, giving the assertions for $Q\to\infty$ and $Q\to0$.

Suppose $Q\to u\in(0,\infty)$. Put $N=M-1$ and $z=(M-2d+1)/\sqrt{M-1}$. Then $z\to\infty$ by the central binomial estimate, and $z=O(\sqrt{\ln M})$ by the Chernoff bound. In this range
$$
 \Pr(\operatorname{Bin}(N,1/2)\le d-1)
 \sim\frac{e^{-z^2/2}}{z\sqrt{2\pi}}.
$$
Indeed the final mass is asymptotic to $\sqrt{2/(\pi N)}e^{-z^2/2}$ by Stirling. Backward ratios of consecutive masses decrease and are $1-(2z/\sqrt N)(1+o(1))$ throughout the last $A\sqrt N/z$ entries for each fixed $A>0$. Bounding by geometric sums and then letting $A$ grow gives the displayed tail. For any fixed number $k$ of specified vertices, expose their mutual games. The external degrees are independent binomials on $M-k$ trials, with standardized cutoffs differing from $z$ by $O_k(M^{-1/2})$. Their tails are therefore $(1+o(1))Q/M$ uniformly. The factorial moments now give the Poisson law. Equivalently, on the positive branch $z>0$,
$$
 z^2=2\ln M-\ln\ln M-\ln(4\pi)+2x+o(1)
 \quad\Longrightarrow\quad
 \Pr(X_r=0)\to\exp(-e^{-x}).
$$

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
