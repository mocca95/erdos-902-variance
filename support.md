# Replacing private winners requires changes at many vertices

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A test is an $n$-set of players and its winners are the players beating the entire test. A tournament of order at least $n$ has property $S_n$ if every test has a winner. A test with one winner is called private. Put $L=\ln 2$, $p=2^{-n}$ and
$$
 T(n)=Ln^2+n\ln n+(1+\ln L-2L)n+(1/L-3/2)\ln n .
$$
At $Mp=T(n)+O(1)$ there is a choice of orders at which a fair tournament can typically be repaired to have $S_n$ while keeping at least one original winner per covered test, by [the local lemma construction](simultaneous.md). The [obstruction for preservation](preservation.md) leaves open what can happen if even the sole winner of a test may be replaced. Here we allow arbitrary replacements.

**Theorem.** There is an absolute constant $C$ such that for any sequence of orders $M$ with
$$
 2^n\le M,\qquad Mp\le T(n)-\ln n-C,
$$
the following holds with probability tending to one for a fair random tournament. Every nonempty set of reversals whose endpoints together number at most $M\ln n/(2048n^4)$ leaves at least one initially private test **with no winner at all**. In particular every change to obtain $S_n$ must touch more than $M\ln n/(2048n^4)$ vertices.

In the last assertion the initial tournament already fails $S_n$ with high probability by [the second moment calculation](preservation.md). This result concerns the distance of a random tournament from the desired ones and does not exclude exceptional tournaments.

## A sparse selection of private tests

Write $\lambda=Mp$, $A=\binom Mn$, $B=Ae^{-\lambda}$. We can choose $C$ so that throughout the range
$$
 1\le\lambda\le n^2,\qquad Bp^2\ge 100n^2.
$$
Indeed $B$ has decreasing consecutive ratio $(M+1)e^{-p}/(M+1-n)$, hence its minimum on the interval occurs at an endpoint. At $M=2^n$ we have $\ln B\sim Ln^2$. At the upper endpoint, using Stirling as in [the local lemma note](simultaneous.md), $Bp^2/n^2$ tends to $\exp((1+\ln L-2L)/L+C)/\sqrt{2\pi}$.

Independently mark each test with probability $\tau=100\lambda/(Bp^2)$, independently of the tournament. We need two properties of the marked private tests.

**Many per arc.** With high probability, on every arc $y\to x$ there are at least $n$ marked private tests containing $x$ with winner $y$. For a fixed unordered pair and its actual orientation the mean count before marking is
$$
 \nu=\binom{M-2}{n-1}2p(1-p)^{M-n-1}
 =(1+o(1))2nBp^2/\lambda.
$$
Thus $\tau\nu\sim 200n$ and in particular $\tau\nu\ge 100n$ for large $n$. Write $Z$ for the marked count. Set $u=3n/(\tau\nu)\le 0.03$. The single-pair estimate [(5) of the arc note](arclimit.md), applied with thinning parameter $\tau u$ and $\eta=3n$, gives
$$
 \mathbb E(1-u)^Z=e^{-3n}(1+o(1)).
$$
Indeed the final retention probability after two independent thinnings is $\tau u$. The hypotheses there hold since $\lambda\le (L+o(1))n^2$. Hence $\Pr(Z<n)\le e^{-3n}(1-u)^{-n}(1+o(1))=o(M^{-2})$. No independence between different pairs is needed.

**Small intersections.** With high probability no two distinct marked private tests share more than five players. For intersection size $j$ the pair count before marking is at most $A^2(3n^2/M)^j$. Each outside player beats at least one of the two tests with probability $2p-2^jp^2$. There must be at most two such players. Bounding that binomial lower tail by the sum of its first three masses gives a total expectation at most
$$
 O((\tau B)^2(1+\lambda)^2)
 \sum_{j=6}^{n-1}(3n^2/M)^j\exp(\lambda 2^{j-n}+o(1))=o(1).
$$
Indeed $\tau B=100\lambda p^{-2}\le 100n^2 p^{-2}$. Up to $3n/4$ use the geometric sum and $M\ge2^n$. Above that point the logarithm of each summand is at most $(-3L/4+L/2+o(1))n^2$.

## What a successful change requires

We count the possibility of a change jointly with these two properties. Let $S$ be its endpoint set of size $2\le s\le M\ln n/(2048n^4)$. Since there are at least $\lceil s/2\rceil$ changed arcs, we may choose a set $E$ of changed arcs in their original directions with
$$
 m=|E|=\min\left(\lceil s/2\rceil,
 \left\lfloor\frac{M\ln n}{64 n^5}\right\rfloor\right).
$$
Their endpoints belong to $S$ and need not exhaust it. Select $n$ marked private tests for each such arc $y\to x$, each containing $x$ with winner $y$. A test chosen for several arcs must have the same original winner and distinct corresponding targets. Thus we get $t$ distinct tests with multiplicities $j_1,\ldots,j_t$ such that
$$
 \sum_i j_i=nm,\qquad 1\le j_i\le n,\qquad m\le t\le nm.
$$
For each test $W$ keep one of its chosen arcs $y\to x$ as a distinguished arc. The original winner $y$ loses that win in the changed tournament. For $W$ to have any new winner one of the following must hold.

* There are at least $b=\max(1,j_i-1)$ further members of $S$ in $W$ besides $x$.
* We have $j_i=1$ and some $v\in S\setminus(W\cup\{y\})$ already beats $W\setminus\{x\}$ in the original tournament.

Indeed, if $W\cap S=\{x\}$ only games at $x$ can change among the games into $W$, so a replacement must satisfy the second condition. For larger intersections the multiplicity guarantees the first condition.

## Counting certificates of the change

For a fixed choice of $S,E$ and the tests, let $U$ be the union of $S$ and all the tests. Each vertex outside $U$ must fail to beat any of the tests, since their original winners lie in $S$. For tests with intersections at most five, the probability of this exterior event is at most
$$
 \exp\left(-(M-|U|)(tp-32\binom t2 p^2)\right)
 \le \exp(-t\lambda+\tfrac14t\ln n+o(t)).                                       \tag{1}
$$
This uses the first two inclusion-exclusion terms independently for each outside vertex. The error is uniform because $|U|\le s+nt$, $t\le nm\le M\ln n/(64n^4)$, $|U|p=O(\ln n/n)$ and $16Mt p^2\le\lambda^2\ln n/(4n^4)\le(\ln n)/4$. The exterior games are independent of the internal games used below. We can apply (1) before summing the interior weights and then drop the intersection bound for that sum.

Count ordered lists of tests. Start with $Q=S$, expose its internal games, and after each new test expose all games in the enlarged union $Q$. For a test with multiplicity $j$ choose the distinguished arc in at most $m$ ways. Among the $An/M$ choices for a test $W$ containing $x$ put $u=|(W\setminus\{x\})\cap Q|$. The requirement that $y$ beat all fresh targets costs at most $2p2^u$. If a second player $v$ as above is required to beat the fresh targets, this costs an additional factor $2p2^u$, with at most $s$ choices of $v$. These bounds use disjoint fresh games.

For a uniform test containing $x$, we have
$$
 \mathbb E 4^u\le \left(1+3(n-1)/(M-1)\right)^{|Q|}\le 2.
$$
This follows by expanding the product of $1+3\mathbf1_{z\in W}$ over $z\in Q\setminus\{x\}$ and using $|Q|\le s+nt$. Also
$$
 \mathbb E\big[2^u\mathbf1_{\{|(W\setminus\{x\})\cap S|\ge b\}}\big]
 \le 2(4ns/M)^b .
$$
Indeed prescribe $b$ such points in at most $s^b$ ways. Their inclusion probability is at most $(2n/M)^b$. They cost $2^b$ in the moment, and the remaining conditional moment is at most two by the same expansion, as the remaining inclusion ratio only decreases.

Multiplying the uniform interior bound by the mark probability and the assigned factor $e^{-\lambda+o(1)}n^{1/4}$ per test from (1), we obtain a cost per step of at most
$$
 C_1 m n^{1/4}\frac{n p\tau B}{M}
 \left[(4ns/M)^{\max(1,j-1)}+\mathbf1_{j=1}\,sp\right]
 \ \le\ C_2 m\, n^{-j/2} .                                     \tag{2}
$$
The constants are absolute. Here $np\tau B/M=100n$, $4ns/M\le(\ln n)/(512n^3)$, and $sp\le(\ln n)/(2048n^2)$. For $j=1,2$ the first term after including $n^{5/4}$ is $O(n^{-7/4}\ln n)$, and each further increase of $j$ costs another factor at most $(\ln n)/(512n^3)$. The second term contributes only $O(n^{-3/4}\ln n)$ after including $n^{5/4}$. All interior estimates are uniform over previously exposed games. Thus (2) iterates by summing over choices and fresh games one test at a time, keeping distinctness for the independent marks.

For fixed $t$, each certificate gives at least $t!$ ordered descriptions, counting multiplicities as labels on the distinct tests. There are at most $2^{nm}$ ordered compositions to consider. Thus for fixed $S,E$ the probability bound is at most
$$
 \sum_{t=m}^{nm}2^{nm}\frac{(C_2m)^t}{t!}\,n^{-nm/2}
 \le 2^{nm}e^{C_2m} n^{-nm/2}.
$$
It remains to sum over $S,E$. If $m=\lceil s/2\rceil$ there are at most $M^{s+2m}\le M^{4m}$ choices and $\ln M=O(n)$. An upper bound for the sum in this case is
$$
 \sum_{m\ge1}2m\big(M^4 2^n e^{C_2} n^{-n/2}\big)^m=o(1).
$$
Otherwise $s\ge M/n^5$ and $nm\ge16s$ for large $n$ by the choice of cutoff and the bound on $s$. Now the logarithm of the number of choices is at most
$$
 \ln\binom Ms+2m\ln M\le 6s\ln n+O(nm)\le(3/8)nm\ln n+O(nm).
$$
This leaves a bound $\exp(-(1/8)nm\ln n+O(nm))$ per size, summable over at most $M$ sizes since $m=\lfloor M\ln n/(64 n^5)\rfloor$ here. There is no need to specify any of the remaining changes within $S$.

The original tournament event does not depend on the auxiliary marks. Its probability is bounded by the probability of either preliminary property failing plus the preceding count. This proves the theorem.

## Finite checks

[The check program](support.py) verifies the restricted moment comparison on small populations satisfying the moment hypothesis. It also examines every change with exactly four endpoints in the sampled small tournaments. [The output](support.txt) gives the counts of private tests per change, aggregated by outcome. The four columns count tests retaining their winner, replacing it with one touched target, replacing it with multiple touched targets, and losing all winners. They test necessary conditions for a replacement. They do not test the asymptotic threshold.

OpenAI Codex (GPT-6) developed and drafted this proof under the submitter's direction.
