# Two consecutive values for minimum transversals in random tournaments

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

For a tournament on $M$ players let $D(T)$ be the set of players who beat every member of $T$. Let $\tau_j$ be the smallest size of a set $B$ such that
$$
 B\cap D(T)\ne\varnothing\qquad (|T|=j).
$$
Take $\tau_j=\infty$ when no such $B$ exists. The targets in $T$ are allowed to belong to $B$. Every member of $D(T)$ is outside $T$. Thus $S_j$ for $M\ge j$ means $\tau_j<\infty$.

The following result determines $\tau_j$ up to one player in a range of lengths in a tournament of independent fair games. It does not impose this conclusion on exceptional tournaments. We first explain the interest of the parameter for Schütte's problem.

The [finite checks](validation.md) include exact small tournament counts and nine certified locations of the deterministic threshold. Run `make typical` to reproduce them. No computation is needed in the proof.

## The deterministic inequality

If $S_n$ holds and $1\le j\le n$, then
$$
 \tau_1\ge n+1,\qquad \tau_i\ge2\tau_{i-1}+1\quad(2\le i\le n),
 \qquad M\ge2^{n-j}(\tau_j+1)-1.                                             \tag{1}
$$
Indeed, a set of at most $n$ players has a common predecessor by padding, so it cannot meet the predecessor sets of all singletons. If $B$ works at level $i$ then $B\cap D(\{x\})$ works at level $i-1$ for every $x$, again by padding. Take $x$ of minimum indegree in $B$. Iterate and use $\tau_n\le M$.

For $M=2^{n+O(\log n)}$ and $j$ proportional to $n$ but bounded away from $n$, the typical size below is $(\ln2+o(1))jn2^j$. A lower bound of this order for every $S_n$ tournament at just one such $j$ would give $f(n)=\Omega(n^2 2^n)$ by (1). The argument here uses independent games in an essential way.

## Location of the two values

Write $N=\lfloor\log_2 M\rfloor$, and let $M\to\infty$. Use natural logarithms except in $\log_2$. Here $X\gg Y$ means $X\ge cY$ for some uniform constant $c>0$. Uniformly for the integer lengths
$$
 1\le j\le N-14\log_2 N,
$$
put $A=\binom Mj$, $p=2^{-j}$, $\lambda=-\ln(1-p)$ and define for integer $0\le m\le M$
$$
 H_m=\ln\binom Mm,\qquad
 \mu_m=\sum_{s=0}^j \binom ms\binom{M-m}{j-s}(1-p)^{m-s}.
$$
A term with an impossible binomial coefficient is zero. For any particular $m$-set $B$, the probability of missing a test $T$ is
$$
 q_T(B)=(1-p)^{m-|T\cap B|},
$$
because the possible winners in $B\setminus T$ use disjoint games. Thus $\mu_m$ is the expected number of missed tests.

**Theorem.** Let $a_j$ be the first $m\le M/2$ with $H_m-\mu_m\ge-N$. With probability tending to one, simultaneously for all the indicated lengths,
$$
 \boxed{\quad \tau_j\in\{a_j,a_j+1\} .\quad}                                \tag{2}
$$
In particular, if $j\to\infty$ and $m_0=(\ln A)/\lambda$, then with high probability
$$
 \lambda\tau_j=\ln A-\ln\big(m_0\ln(M/m_0)\big)+o(1).                          \tag{3}
$$
The distinction between $\lambda$ and $p$ matters at short lengths. The formula locating the two integers uses the exact probabilities, including the prohibition on self-wins.

We prove the theorem by estimating the joint probability that two prescribed sets meet all tests. Estimates of size $\exp(-\Theta(\mu_m))$ with an unspecified coefficient would not locate the two values. We will need relative errors tending to zero.

## Preliminary sizes

The number $a_j$ exists for large $M$. For $m\le M/2$ the binomial logarithm increases up to the middle and $\mu_m$ decreases. In particular,
$$
 A e^{-\lambda m}\le\mu_m\le A e^{-\lambda m+\lambda j},\qquad
 1-p\le\frac{\mu_{m+1}}{\mu_m}\le1-p\left(1-\frac j{M-m}\right).              \tag{4}
$$
For the ratio average the effect of adding a uniformly chosen player outside $B$. A test has at most $j$ of those players. Here $\lambda j=O(1)$. In fact $\mu_m=A e^{-\lambda m}(1+O(jm/M))$, since a uniform test meets $B$ with probability at most $jm/M$.

At any fixed positive multiple of $m_0$, rounded to an integer, $m=O(2^j j N)=O(M/N^{12})$ and $H_m=m(\ln(M/m)+O(1))$. Also $\ln H_m=O(j+\ln N)=o(\ln A)$. Comparing (4) at $(1\pm\epsilon)m_0$ for arbitrary fixed $0<\epsilon<1$ shows $a_j\sim m_0$. For $m=a_j-1,a_j,a_j+1$ we have
$$
 H_m\asymp\mu_m,\quad pH_m\gg N^2,\quad \mu_m=O(2^j N^3),\quad
 \lambda m=\ln A+O(j+\ln N).                                                 \tag{5}
$$
Indeed $pH_m\gg j N\ln(M/m)\gg N^2$ by separating $j\le N/2$ and $j>N/2$. Crossing the prescribed boundary changes $H_m$ by $O(N)$ and decreases $\mu_m$ by at most a factor two. Also (4) gives $H_{a_j+1}-\mu_{a_j+1}\ge N$ for all large $M$. When $j\to\infty$, the ratios of successive $\mu_m$ here tend to one, so $\mu_m\sim H_m\sim m_0\ln(M/m_0)$. This proves (3) from (2).

## Comparing tests with independent copies

Fix $m$ as in (5). For any $m$-set $B$ let $E_B$ be success on all tests. We prove uniformly in $B,B'$ with $|B|=|B'|=m$ and $k=|B'\setminus B|$ that
$$
 \Pr(E_B)\le \exp(-\mu_m+O(N^{-4})),\qquad
 \Pr(E_B\cap E_{B'})\le \exp(-2\mu_m+\mu_{m+k}+O(N^{-4})).                 \tag{6}
$$

First give the two directions of each game independent fair bits, keeping self-wins forbidden. This can only increase the probabilities. Conditional on the remaining games, both events are increasing in the two win bits. For a fixed player as a row, only one of these two bits is ever used. For a fixed test, at most one direction occurs, but the conjunction of all tests can involve both directions. With all other bits fixed, success on every test for every prescribed set is a conjunction of conditions on at most one of the two bits each. Such a conjunction is constant, requires one bit, or requires both bits. Giving the bits independent values therefore weakly increases the conditional probability compared with complementary values.

Next, start with an independent copy of the directed bits for each test $T$. Within $T$, use the same bits for both sets of rows when there are two. The initial probability in the comparison is then
$$
 \prod_T(1-q_T(B))
 \quad\text{or}\quad
 \prod_T\big(1-q_T(B)-q_T(B')+q_T(B\cup B')\big),
$$
respectively. These products are bounded above by the exponentials in (6) without the error terms. To recover the directed model, merge copies of each bit $(i,x)$ for a row $i$ and a target $x$, two groups of copies at a time. At each stage different current bits are independent. We bound the total logarithmic increase.

Condition on all bits except the two being merged. Their test groups are disjoint, so the increase is $1/4$ if success requires both bits to be one and zero otherwise. In the former case there are two distinct tests $T,T'$ containing $x$ for which the bit is necessary, in one of the required row sets for each test. In particular $i$ must be a possible winner for both. With $h=|T\cap T'|$ it wins on both sets of remaining positions, at probability at most $2^{-2(j-1)+(h-1)}=2p^2 2^h$. For each of the two tests no other eligible row can win. The probability of these two absences is bounded above by
$$
 (1-p)^{2(m-j-1)}
 \exp(m\beta_h),\qquad
 \beta_h=\ln\left(1+\frac{p^2(2^h-1)}{(1-p)^2}\right).                         \tag{7}
$$
Indeed, the two tests have at least $m-j-1$ other rows each. Each common eligible row gives joint absence probability at most $1-2p+p^2 2^h$, and different rows are independent. These estimates do not require all the merges to have been made.

Keep also all success requirements for tests disjoint from $T\cup T'$. In the directed model these are independent of the two witnesses just used, since their column indices are different. The probability of the retained requirements is at most twice the current probability of full success. To see this, the sum of failure probabilities of all discarded tests for both sets is
$$
 O(j^2 A e^{-\lambda m+\lambda j}/M)=O(j^2\mu_m/M)=o(1).
$$
All success requirements are increasing in independent bits. By positive association their full probability is at least the product of the probabilities for the retained and discarded groups. This use of positive association also follows by conditioning on independent bits one at a time, since two increasing functions of a single bit have nonnegative covariance.

For each fixed $i,x,T,T'$ there is just one merge at which the two tests first share the bit. There are at most four choices of the two row sets and at most $2m$ choices of row. Use $\ln(1+z)\le z$ for the relative increases. By (7) the sum of logarithmic increases is at most a constant times
$$
 m p^2\mu_m^2\,
 \mathbb E\big[\,\mathbf1_{\{1\le h<j\}}h2^h e^{m\beta_h}\big],                \tag{8}
$$
where $h$ is the intersection size of two independent uniform tests. The factor $h$ counts possible common positions $x$.

Here is a uniform bound for the expectation. For $j=1$ it vanishes. For bounded $j\ge2$ the function $\beta_h$ extended to real $h$ is strictly convex, with $\beta_0=0$ and $\beta_j=\lambda$. Thus $\beta_h/\lambda<h/j$ at the intermediate integers. Since $\Pr(h\ge l)\le(j^2/M)^l$, the expectation is exponentially small in $N$ for bounded $j$.

For all sufficiently large $j$, if $1\le h\le 3j/4$ then $j\beta_h/\lambda\le 2j2^{-j/4}\le1/4$. Here $m\lambda\le\ln A$ by (4) and (5) for large $M$. The contribution on this range is $O(j^2 M^{-3/4})$ by a geometric sum. For $3j/4<h<j$ use $\beta_h/\lambda\le 2^{h-j}/(1-p)^2\le0.6$. The contribution is at most $j2^j(j^2/M)^{3j/4} M^{0.6j}$, which is $O(M^{-1})$ for all sufficiently large $j$. When $j>N/2$ we can use $m\beta_h=O(N^2 2^{-j/4})=o(1)$ on the first range and improve the total to $O(j^2/M)$. Since $mp^2\mu_m^2=O(2^j N^8)$, (8) is $O(N^{-4})$ throughout the specified range. This proves (6).

## The lower estimate on a single success probability

For the actual tournament we claim
$$
 \Pr(E_B)\ge\exp(-\mu_m-O(N^{-4})).                                           \tag{9}
$$
Reveal the games internal to $B$ first. The probability $\eta$ that some test contained in $B$ is missed is at most
$$
 \binom mj e^{-\lambda m+\lambda j}\le O(\mu_m)(m/M)^j .
$$
In particular $(1+\mu_m)\eta=o(N^{-4})$ by (5) and $m/M=O(N^{-12})$.

For a test with $l=|T\setminus B|\ge1$, let $d_T$ be the number of members of $B\setminus T$ beating all of $T\cap B$. The conditional probability of missing the test is
$$
 Q_T=(1-2^{-l})^{d_T}.
$$
On internal success, every $U\subseteq B$ of size $j-r$ has at least $2^{r+1}-1$ common predecessors inside $B$. This follows by induction from $r=0$. The set of these predecessors is nonempty by padding. Add to $U$ one of them with minimum indegree among them. This leaves at most half their number minus one half, and at least $2^r-1$ by induction. Take $U=T\cap B$, $r=l$ to get $Q_T\le e^{-2+2^{-l}}<1/2$. Conditional on the games inside $B$, all other tests are increasing success events in the independent games directed from $B$ to its complement. Positive association gives a conditional lower bound $\prod_{l\ge1}(1-Q_T)$, with the product over these tests.

Before conditioning, $d_T$ has the binomial law of parameters $m-j+l,2^{-(j-l)}$. Hence
$$
 \mathbb E Q_T=q_T(B),\qquad \mathbb E Q_T^2=(1-p(2-2^{-l}))^{m-j+l}
 \le (1-p)^{3(m-j)/2}.
$$
For the inequality use $1-3p/2\le(1-p)^{3/2}$. Summing the second moments costs at most $O(\mu_m^{3/2}A^{-1/2})=o(N^{-4})$ by (4) and (5).

On internal success we have $Q_T\le1/2$, so $\ln(1-Q_T)\ge-Q_T-2Q_T^2$. Apply Jensen to the exponential conditional on internal success, bounding the conditional expectations of the nonnegative terms by their unconditional expectations divided by $1-\eta$. This yields
$$
 \Pr(E_B)\ge (1-\eta)\exp\left(-\frac{\mu_m+o(N^{-4})}{1-\eta}\right)
$$
and proves (9).

## Counting successful sets of rows

Let $Z_m=\sum_{|B|=m}\mathbf1_{E_B}$. If $H_m-\mu_m<-N$, (6) and Markov give $\Pr(Z_m>0)\le e^{-N+O(N^{-4})}$. Take $m=a_j-1$. Every smaller successful set extends to a successful set of this size.

Now take $m=a_j+1$, so $H_m-\mu_m\ge N$. By (6) and (9),
$$
 \frac{\mathbb E Z_m^2}{(\mathbb E Z_m)^2}
 \le e^{O(N^{-4})}\sum_{k=0}^m
 \frac{\binom mk\binom{M-m}k}{\binom Mm}\exp(\mu_{m+k}).                      \tag{10}
$$
The weights are probabilities. By (4), $\mu_{m+k}\le \mu_m e^{-pk/2}$ throughout this sum. For $k\ge m/2$ this gives $o(N^{-4})$ for $\mu_{m+k}$ since $pm\gg jN$. For $k=0$ the term is at most $e^{-N}$.

For $1\le k\le4/p$ the logarithm of the term is at most
$$
 -N+2k\ln M-\mu_m(1-e^{-pk/2})\le -N+2k\ln M-kp\mu_m/8 .
$$
This suffices since $p\mu_m\gg N^2$. For $4/p<k<m/2$, use
$$
 \ln\left(\binom mk\binom{M-m}k\right)
 \le k\ln(M/m)+2k\ln(em/k)
 \le H_m/2+O(m).
$$
Here $\mu_{m+k}\le e^{-2} H_m$, so even the sum in this range is exponentially small in $H_m$, since $H_m/m\to\infty$.

The second moment ratio is therefore at most $1+O(N^{-4})$. Cauchy–Schwarz gives $\Pr(Z_m=0)=O(N^{-4})$. A union bound over the lengths proves (2).

## The remaining lengths

With probability tending to one the following bounds hold simultaneously for **every** $1\le j\le M$ with $\tau_j<\infty$:
$$
 \ln\binom Mj-O(N\ln N)
 \le -\ln(1-2^{-j})\tau_j
 \le \ln\binom Mj+O(\ln N).
$$
For $j\le J=\lfloor N-14\log_2 N\rfloor$ the lower bound follows from (2) and (5). For $j>J$ with $\tau_j<\infty$ we have $j\le N$ by (1), and repeated halving gives
$$
 -\ln(1-2^{-j})\tau_j\ge 2^{-j}\tau_j\ge 2^{-J}\tau_J
 \ge \ln\binom MJ-O(N).
$$
The last inequality uses (5) at $J$ and $2^{-J}/[-\ln(1-2^{-J})]=1+O(2^{-J})$. Each extra position adds at most $\ln M$ to the binomial logarithm, so this suffices.

For the upper bound take $m=\lceil(\ln A+3\ln N)/\lambda\rceil$ separately for each $1\le j\le N$. If $m\ge M$, use $\tau_j\le M$ whenever finite. Otherwise a single prescribed $m$-set fails with probability at most $\mu_m=O(N^{-3})$ by (4)'s first inequality pair, valid also above $M/2$. Sum over $j$.

Together with (2) and (5), this gives the leading term $(\ln 2+o(1))jN2^j$ simultaneously at all diverging lengths for which a transversal exists. At the short lengths use the error $O(j+\ln N)$ in (5), since $O(N\ln N)$ alone would not suffice there.

The proof only uses the tournament condition for the games within the chosen sets and the complementary directions in the comparison. The typical result does not give a new universal lower bound for $f(n)$.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
