# Avoiding rows with targets drawn from a bounded density

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let $M$ satisfy $\ln M=n\ln 2+O(\ln n)$. The sign matrix $x_{ij}$ of the fair independent tournament has a plus if $i$ beats $j$ and a minus otherwise, including on the diagonal. Write $O_i$ for the original wins of row $i$.

**Lemma.** With high probability the following holds simultaneously for
$$
 1\le D\le2\ln n,\qquad 10^9\ln n\le r\le 10^{-6} n/D,\qquad
 \max_j\pi_j\le e^{100D}/M
$$
with $r$ integral and any probability vector $\pi$. There is an exceptional set $E_\pi$ of at most $n^{3000}$ rows such that
$$
 |\pi(O_i)-1/2|\le n^{-1000}\qquad(i\notin E_\pi).
$$
For every set $C$ disjoint from $E_\pi$ with $|C|\le10^{-11}nr2^r$, and any family of at most $2M$ subsets $B$ of vertices with $\pi(B)\ge1/10$, there is a probability law on $r$-sets $T$ outside $C$ such that

* No row of $C$ beats $T$ in the original tournament.
* For every set $B$ in the family,
$$
 \Pr(T\subset B)\le\pi(B)^r(1+n^{-5}).
$$
* For any such $B$ and $v\in C$,
$$
 \Pr(T\subset B)\le\pi(B)^r
 \left( r\pi(B\setminus O_v)/\pi(B)+n^{-5}\right).
$$

The set $E_\pi$ is chosen before $C$ or the family is specified. The assertion allows these data and $\pi$ to depend on the whole tournament. For a smaller set the bounds apply to its enlargement, with the enlarged mass in both formulas. One may enlarge to $\pi$-mass between $1/10$ and $1/10+\max_j\pi_j$.

## Uniform control of large coefficients

Write $s_*=\lceil4000 D\rceil$, $s_{\max}=\lceil8000\ln n\rceil$. For a row set $A$, put $\chi_A(j)=\prod_{i\in A} x_{ij}$. With high probability all the distinct functions $\chi_A$ for $|A|\le s_{\max}$, viewed as vectors under uniform measure, have pairwise inner products at most $M^{-1/4}$ in absolute value. Indeed, for nonempty symmetric difference $F=A\triangle A'$ the product $\chi_F$ is made of independent fair signs outside the columns in $F$. Hoeffding's inequality permits the union bound over $M^{O(\ln n)}$ choices.

For any probability law $\nu$ with $\max_j\nu_j\le 10 e^{100D}/M$, let $E_\nu$ be the union of all nonempty row subsets $A$ of size at most $s_{\max}$ with $|\mathbb E_\nu\chi_A|>n^{-1000}$. There are fewer than $n^{2500}$ such subsets, since otherwise the Gram matrix of any $\lceil n^{2500}\rceil$ of them has norm at most $1+o(1)$ and hence the sum of squared coefficients is at most
$$
 (1+o(1))M\sum_j\nu_j^2\le (1+o(1))10 e^{100D}\le 11 n^{200}.
$$
This contradicts the lower bound $n^{500}$. Thus $|E_\nu|\le n^{3000}$ and the singleton coefficients for $\nu=\pi$ give the stated row bound.

## The high-degree part in one block

Write $N=\lfloor\sqrt M\rfloor$, $p=2^{-r}$ and $d=1-(r+1)p$. Fix a set $U$ of at most $10^{-11}nr2^r$ rows and a disjoint block of $N$ columns. All entries of this rectangle are independent fair signs. For an ordered tuple of $r$ columns let
$$
 Z_i(T)=\mathbf1_{\{i\text{ beats }T\}}-p(1+\sum_{a=1}^r x_{i,T_a}),\qquad
 W_U(T)=\mathbf1_{T\text{ distinct}}\prod_{i\in U}(1-Z_i(T)/d).
$$
All factors are nonnegative and an all-positive row forces zero. Let $H_U$ denote the terms of degree at least $s_*$ in the expansion in $-Z_i/d$, including the indicator of distinctness in each term. Split the positions into two lists $X,Y$ of lengths $\lceil r/2\rceil,\lfloor r/2\rfloor$. Give both list spaces uniform probability. With failure probability at most $e^{-100Dr}$, the norm of the kernel $H_U$ as an operator between their $L^2$ spaces is at most $e^{-100Dr}$.

For the proof the fourth power of the norm is bounded by the sum of fourth powers of singular values
$$
 \mathbb E_{X,X',Y,Y'} H_U(X,Y)H_U(X,Y')H_U(X',Y)H_U(X',Y')
$$
with independent lists. Average over the random matrix. We need only consider configurations in which each of the four combined tuples is distinct within itself. Put $a=\min(|X\setminus X'|,|Y\setminus Y'|)$. Since all four tuples are internally distinct, $X\cup X'$ is disjoint from $Y\cup Y'$. For any two different corners with tuples $T,T'$ we have $|T\setminus T'|=|T'\setminus T|\ge a$, even if the two corners share one entire list. A row used just once in the four expansions contributes zero by centering. For a row used two, three or four times the absolute expectation of its product is at most $4p2^{-a}$. Indeed $|Z_i/d|\le1$ for large $r$, and for two tuples
$$
 \mathbb E|Z_i(T)Z_i(T')|\le p2^{-a}+O(r^2p^2)
$$
by expanding the bound $|Z_i|\le\mathbf1_{\text{all positive}}+p(1+r)$. As $a\le r/2$ this suffices. For each row there are eleven ways it may occur at least twice. Grouping by the number $l$ of distinct rows used, independence gives an upper bound
$$
 \sum_{l\ge s_*}(44|U|p2^{-a})^l/l!.
$$
When $a\ge r/3$ this is at most $e^{-800Dr}$ for large $n$, since $(\ln2)4000/3>920$, $\ln(44|U|p)\le 3\ln n$ for nonempty $U$, and $r\ge10^9\ln n$. Otherwise a pair of independent lists has an overlap at least $r/6-1$. Its probability under the distinctness restriction is at most $N^{-r/8}$ by a union bound over matched positions, as $r=O(\ln N)$. This outweighs $\exp(44|U|p+800Dr)$, since $|U|p\le10^{-11}nr$ and $\ln N\sim n(\ln2)/2$. Markov's inequality proves the norm estimate.

## Partition into blocks

Uniformly partition the complement of a fixed $C$ of allowed size into blocks of $N$ columns, with a remainder of size less than $N$. For every fixed $U\subseteq C$, the bad block indicators for the norm bound are independent over blocks for each fixed partition. The probability that their proportion exceeds $e^{-10r}$ is at most $\exp(-\Omega(e^{-10r}M/N))$ by a binomial estimate. This permits union over the $2^{|C|}$ choices of $U$. Average over partitions, apply Markov's inequality to the fraction of bad partitions, and take a union bound over $C$, and the $O(n\ln n)$ possible pairs $(r,s_*)$. The cost $\exp(O((1+10^{-11}nr2^r)\ln M))$ is negligible relative to the preceding estimate since $r\le10^{-6} n$. When $D$ varies with the same pair $(r,s_*)$ use the largest value in the norm cutoff, or its supremum, with the same estimates. Consequently, with high probability the tournament has the property that for every allowed $C$ and pair, at least three quarters of partitions have at most an $e^{-10r}$ fraction of bad blocks for each individual $U\subseteq C$.

Fix such a tournament, and now fix $\pi,C$ and the family of sets. Consider the laws $\nu=\pi$ and $\nu=\pi(\cdot\mid B)$ for the given sets. A random partition as above also satisfies, on every full block $P$, for every such $\nu$ and every $|A|\le s_{\max}$,
$$
 \left|\frac M N\sum_{j\in P}\nu_j\chi_A(j)-\mathbb E_\nu\chi_A\right|\le n^{-1100}.
$$
Indeed, sample without replacement from the complement of $C$. The population mean of $M\nu_j\chi_A(j)$ differs from the full mean by at most $O(n^{200}|C|/M)$, and each summand is bounded by $10n^{200}$. Hoeffding more than suffices for the union over all blocks, laws and $M^{O(\ln n)}$ products. Thus fix a partition satisfying both this condition and the preceding norm guarantees. Including $A=\varnothing$ shows that the conditional law $\nu_P$ on $P$ has
$$
 \max_{j\in P} N\nu_P(j)\le 11 e^{100D},\quad
 |\mathbb E_{\nu_P}\chi_A-\mathbb E_\nu\chi_A|\le 3 n^{-1100},\quad
 \pi_P(B)=\pi(B)(1+O(n^{-1100})).
$$

Impose also the condition that all distinct monomials on at most $s_*$ rows of $C$ have empirical inner products bounded by $N^{-1/4}$ on every full block. It holds for a random partition of the complement of $C$ with probability tending to one given the initial global coherence event, applied up to $2s_{\max}$ rows if needed. The population inner products on that complement are bounded by $M^{-1/4}+O(|C|/M)=o(N^{-1/4})$, and Hoeffding applies as above. The number of vectors is at most $(1+|C|)^{s_*}$ with $(1+|C|)^{s_*} N^{-1/4}=o(1)$. Thus the Gram matrix of these monomials on each block has norm at most $1+o(1)$.

## Integration over one block

Fix $U\subseteq C$ and one of the laws $\nu$. Suppose $U$ is disjoint from $E_\nu$ with at most one exception $v\in U$. If $P$ is a good block for $U$, then
$$
 \mathbb E_{T\sim\nu_P^r}W_U(T)
 =1-d^{-1}\sum_{i\in U}\left(q_i^r-p(1+r(2q_i-1))\right)+O(e^{-c r}),
 \qquad q_i=\nu_P(O_i)
$$
for an absolute $c>0$. The high-degree part contributes at most $e^{-100Dr}(11e^{100D})^{r/2}$ by the norm estimate and the two $L^2$ norms of the product densities. For all lower terms remove the distinctness indicator at total cost at most
$$
 (1+|U|)^{s_*} r^2 \max_j\nu_P(j)=e^{-\Omega(n)}
$$
by the collision bound, since $rs_*\le 0.004001 n$ and $s_*\ln n=o(n)$.

The constant and linear terms are as displayed. For the remaining terms, let $c_A=\mathbb E_{\nu_P}\chi_A$. As in the Gram argument,
$$
 \sum_{A\subseteq C,\ 1\le|A|<s_*} c_A^2\le 12 e^{100D}.
$$
This follows from the block Gram bound and $\max_j N\nu_P(j)\le11e^{100D}$.

Fix $2\le s<s_*$. For an increasing list $i_1,\ldots,i_s$ of rows in $U$, expand
$$
 Z_i(T)=p\sum_{A\subseteq[r],\ |A|\ge2}\prod_{a\in A} x_{i,T_a}.
$$
After taking expectation over $T\sim\nu_P^r$, the absolute contribution of this list to degree $s$ is bounded by
$$
 (p/d)^s\sum_{J_1,\ldots,J_r}\prod_{a=1}^r |c_{\{i_j:j\in J_a\}}|.
$$
Here $J_a\subseteq[s]$ and each $j\in[s]$ occurs in at least two of them. Mark two such occurrences per $j$. For an upper bound enumerate in at most $r^{2s}$ ways the marks and in at most $2^{2s^2}$ ways the sets $J_a$ at marked positions. At each unmarked position sum freely at cost at most
$$
 2+2^s(2n^{-1000}),
$$
since the only coefficients not known to be at most $2n^{-1000}$ are the empty coefficient and possibly the singleton at $v$.

For the marked positions the sum of the product of absolute coefficients over all increasing row lists is at most $(12 e^{100D})^{s}$. Treat each nonempty $J_a$ as specifying a function of its indicated row indices and set it to zero unless those indices are strictly increasing in their own positions. Dropping the global increasing condition can only enlarge the sum. Each factor has counting-measure $L^2$ norm at most $(12 e^{100D})^{1/2}$. Whenever a variable occurs in $k\ge2$ factors, sum over it by Hölder with all exponents $k$, and bound each $L^k$ norm by its $L^2$ norm in that variable. Repeat for the other variables using the resulting functions, retaining their remaining formal arguments. This yields the product of the original $L^2$ norms. Thus the absolute contribution of degree $s$ is at most
$$
 d^{-s}r^{2s}2^{2s^2}(12e^{100D})^s \left(2^{1-s}+2n^{-1000}\right)^r
$$
using $d^{-s}=1+o(1)$. The prefactor is at most $\exp(20000s\ln n)$, and $2^{1-s}+2n^{-1000}\le e^{-s/10}$ since $2\le s<\lceil8000\ln n\rceil$. Thus the bound is at most $e^{-sr/12}$ and we can use $c=1/10$ for the integrated error after summation.

## Choosing the test

Choose a uniform block $P$ among those good for $U=C$. On this block sample from $\pi_P^r$ reweighted by $W_C$, and discard ordering. The normalizer is $1+O(n^{-100})$. Indeed, in the integrated formula all $|2q_i-1|\le 2n^{-1000}$ for $i\in C$, so by Taylor expansion the linear correction is $O(|C|p r^2 n^{-2000})$. The weight ensures distinct columns and excludes all original winners in $C$.

For a set $B$ of the family take $\nu=\pi(\cdot\mid B)$. In the numerator of the probability of $T\subset B$ we need the integral under $\nu_P^r$, multiplied by $\pi_P(B)^r$. For the first bound drop all factors at indices $C\cap E_\nu$, and for the second bound keep the one at $v$ if present. The pointwise inequality $W_C\le(1+O(rp))^{|C\setminus U|}W_U$ costs at most the factor $(1+O(rp))^{n^{3000}}=1+O(n^{-100})$, since each factor is nonnegative and at most $1+O(rp)$. Call the remaining set $U$. The fraction of chosen blocks where $U$ fails its norm bound is at most $2 e^{-10r}$. On these blocks bound the probability by one, contributing $o(n^{-100}\pi(B)^r)$.

For the other blocks apply the integrated formula. Each summand in parentheses is nonnegative by the tangent bound for $z^r$ at $z=1/2$. This gives the first result. Keeping only row $v$ for the second bound gives at most
$$
 1-q_v^r+O(rp)+O(e^{-cr})
 \le r\pi(B\setminus O_v)/\pi(B)+O(r n^{-1100})+O(rp)+O(e^{-cr}).
$$
Together with the block normalization and the estimate for $\pi_P(B)$ this proves the second bound.
