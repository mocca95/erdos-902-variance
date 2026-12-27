# Avoidance at fixed lengths and distance without a logarithmic loss

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament on at least $n$ vertices has property $S_n$ if every $n$ players have a common predecessor. Let $f(n)$ be the minimum possible order. Write $X$ for a tournament of independent fair games.

This note strengthens [the distance estimate](distance.md). Write $M=n z2^n$ with $1/2\le z\le 10^{-22}n$. With high probability the following holds simultaneously for every tournament $Y$ with property $S_n$ and every vertex set $A$ of size at most $10^{-3}n2^n$. Let $d_i$ count games involving $i$ and differing between $X$ and $Y$ **after deleting** $A$, putting $d_i=0$ on $A$. Then
$$
 \sum_i\min\{d_i,M/z\}>2\cdot10^{-22}M^2/z^2. \tag{1}
$$
In particular more than $10^{-22}n^2 4^n$ games must differ even away from the deleted vertices, with no restriction on the final degrees. The full graph of changes before deleting any players must include a matching of size at least $5\cdot10^{-4}n2^n$ since endpoints of any maximal matching cover all changes. At $M=c n^2 2^n$ this still allows a vanishing fraction of changes. A constant fraction lower bound would imply $f(n)=\Omega(n^2 2^n)$ by imposing an $S_n$ tournament on a small core and letting it beat all outsiders.

The key is a bound for products of sparse Fourier coefficients uniform in the number of rows. This permits suffixes of large **constant** length, where the previous argument needed length at least a constant times $\ln n$.

## A tensor bound

Let $r\ge 10^6$, $p=2^{-r}$, $d=1-(r+1)p$, $h=2^{r/4}$. For a finite set $U$ and $r$ subsets $A_1,\ldots,A_r$ of $U$, call the list admissible if every point of the union occurs at least twice. For any nonnegative arrays $g_j$ indexed by subsets of $U$,
$$
 \sum_{\text{admissible}}(hp/d)^{|\bigcup_j A_j|}\prod_{j=1}^r g_j(A_j)
 \ \le\ \prod_{j=1}^r\left(\sum_A g_j(A)^2\right)^{1/2}. \tag{2}
$$
For one point normalize the two entries of each array to $(a_j,b_j)$ with $a_j^2+b_j^2=1$. The empty term is at most
$\min_j a_j\le1-(2r)^{-1}\sum_j b_j^2$.
In the remaining terms, mark a pair of indices taking the second entry and sum the other choices freely. The resulting bound is
$$
 (hp/d)2^{(r-2)/2}\sum_{i<j} b_i b_j\le (2r)^{-1}\sum_j b_j^2
$$
by $a_j+b_j\le\sqrt2$ and the choice of $h$. Induct on $|U|$, fixing membership of a point in all $A_j$ and applying the induction hypothesis to the restricted arrays. The one-point inequality on the resulting pairs of norms completes the proof.

## A stronger avoidance lemma

Use the notation and hypotheses of [the avoidance lemma](avoidance.md), with the following changes.

* Replace the lower cutoff $10^9\ln n$ on the integer $r$ by $10^6$.
* Permit $|E_\pi|\le M^{1/10}$, retaining the original balance conclusion.
* Replace the errors $n^{-5}$ in the last two estimates by $e^{-r/10}$.

We prove the altered assertions here. Write $x_{ij}$ for the signs with a minus on the diagonal and $\chi_A(j)=\prod_{i\in A}x_{ij}$. With high probability $|\mathbb E_{\rm unif}\chi_A|\le M^{-1/4}$ for every nonempty $A$ of size at most $4n$. Indeed the terms off $A$ are independent fair signs and there are at most $M^{O(n)}$ choices. For each law $\pi$ with $\max_j\pi_j\le e^{100D}/M$, let $E_\pi$ be the union of those nonempty $A$ of size at most $2n$ with $|\mathbb E_\pi\chi_A|> M^{-.04}$. There are fewer than $\lceil M^{.09}\rceil$ such sets. Otherwise take that many monomials. Their Gram matrix under uniform measure has norm $1+o(1)$ by the preceding bound, so the sum of squared expectations is at most $(1+o(1))M\sum_j\pi_j^2\le 2n^{200}$, contradicting $M^{.01}$ as a lower bound. This gives the size and singleton bounds.

Take $C$ disjoint from $E_\pi$, $m=|C|\le10^{-11}nr2^r$, $1\le D\le2\ln n$ and $r\le10^{-6} n/D$. Set
$$
 s_* = \left\lceil6000D+n2^{-r/16}\right\rceil,\qquad N=\lfloor\sqrt M\rfloor.
$$
In particular $s_*\le n$. The number of subsets of $C$ of size at most $s_*$ is at most $e^{.014 n}$. If $s_*\le m$, use $(em/s_*)^{s_*}$ and $\ln(em/s_*)\le 2r$ by $s_*\ge n2^{-r/16}$. Otherwise use $2^{s_*}$. In both cases $2rs_*\le .014n$.

For $U\subseteq C$ and an ordered $r$-tuple $T$ of columns write
$$
 Z_i(T)=\mathbf1_{i\text{ beats }T}-p(1+\textstyle\sum_j x_{i,T_j}),\quad
 W_U(T)=\mathbf1_{T\text{ distinct}}\prod_{i\in U}(1-Z_i(T)/d).
$$
All factors are nonnegative and an all-positive row forces zero. Let $H_U$ denote the terms of degree at least $s_*$ in the expansion in $-Z_i/d$ with the distinctness indicator included. On a fixed block of $N$ columns outside $C$, split the positions of $T$ into two lists of lengths differing by at most one. Under uniform probability on each list space, the operator norm of $H_U$ is at most $e^{-100Dr}$ with failure probability at most $e^{-100Dr}$.

Indeed, the fourth-moment calculation in [the original proof](avoidance.md#the-high-degree-part-in-one-block) bounds the expected trace of $(H_U^*H_U)^2$ by the average of
$$
 \sum_{l\ge s_*}(44mp2^{-a})^l/l!
$$
over four internally distinct corners, with their original probability weights. Here $a=\min(|X_1\setminus X'_1|,|X_2\setminus X'_2|)$ uses set differences between the two lists of the split and their respective independent copies. For $a\ge r/3$ the ratio $44emp2^{-a}/s_*$ is at most
$44e\cdot10^{-11}r2^{-13r/48}\le e^{-.17r}$.
The tail is at most $2e^{-.17rs_*}\le e^{-900Dr}$. For $a<r/3$ the probability of the required large overlap is at most $N^{-r/8}$ and the sum is at most $e^{44mp}$. Thus the asserted bound follows by Markov.

As in [the partition argument](avoidance.md#partition-into-blocks), simultaneously for all $C,r,s_*$ at least three quarters of partitions outside $C$ into blocks of size $N$ with a remainder satisfy the following condition. For each $U\subseteq C$ at most an $e^{-10r}$ fraction of blocks fail its norm estimate. For detail, for any fixed partition and $U$ the failure indicators are independent. The probability of exceeding the cutoff is $\exp(-\Omega(e^{-10r}M/N))$ or less, allowing a union over $U$, then Markov over partitions and union over $C,r,s_*$. For continuous $D$ with a fixed pair use the supremum of its possible values in the norm cutoff. The upper endpoint $r\le10^{-6}n$ makes $O((1+m)\ln M)$ negligible in this estimate.

Require also that for $\nu=\pi$ and all $\nu=\pi(\cdot\mid B)$ in the family, on every full block $P$ and all $|A|\le2n$,
$$
 \left|\frac M N\sum_{j\in P}\nu_j\chi_A(j)-\mathbb E_\nu\chi_A\right|\le M^{-.06}.
$$
This holds on a fraction $1-o(1)$ of partitions by Hoeffding for sampling without replacement since $M\nu_j\le10 n^{200}$, the omission of $C$ costs $O(n^{200}m/M)$ and there are $M^{O(n)}$ tests. Fix a partition satisfying both conditions. Write $\nu_P$ for the conditional law on $P$. Then $\pi_P(B)=\pi(B)(1+O(M^{-.06}))$, $N\max_j\nu_P(j)\le11e^{100D}$, and the monomial expectations change by at most $3M^{-.06}$.

The Gram matrices of the monomials of degree at most $s_*$ on $C$, under **both** $\pi$ and $\pi_P$, have norm at most two. Their off-diagonal entries are bounded by $2M^{-.04}$ since $C$ avoids $E_\pi$, and $2M^{-.04}e^{.014n}=o(1)$. Consequently, for every $\nu$ above,
$$
 \sum_{A\subseteq C,\ |A|\le s_*}|\mathbb E_{\nu_P}\chi_A|^2\le22.
$$
Indeed the squared norm of the density relative to $\pi_P$ is at most $1/\pi_P(B)\le11$ or equals one. The same coefficient bound holds before conditioning on $P$.

Fix $\nu$ and remove from $C$ every row belonging to a nonempty monomial on $C$ of degree at most $19$ whose global $\nu$-expectation has absolute value above $2^{-40}$. At most $19\cdot22\cdot2^{80}$ rows are removed. We may retain a designated row $v$ even if marked for removal. Write $U$ for the resulting set. For $\nu=\pi$ no rows are removed. On a block good for $U$, put $q_i=\nu_P(O_i)$ where $O_i$ is the set of wins of $i$ in $X$. We claim
$$
 \mathbb E_{\nu_P^r}W_U
 =1-d^{-1}\sum_{i\in U}(q_i^r-p(1+r(2q_i-1)))+O(e^{-.3r}). \tag{3}
$$
The norm estimate bounds the contribution of $H_U$ by $e^{-100Dr}(11e^{100D})^{r/2}$. Removing the distinctness restriction in the lower degrees costs at most $e^{.014n}r^2\max_j\nu_P(j)$. The degrees zero and one then give the displayed terms.

For degrees $20\le s<s_*$, expand $Z_i=p\sum_{|J|\ge2}\prod_{j\in J}x_{i,T_j}$. A term is specified by the sets $A_j$ of rows whose signs occur at each position $j$, with their union of size $s$ and with each row occurring at least twice. The sum of absolute contributions in these degrees is bounded by
$$
 h^{-20}\,22^{r/2}<e^{-r}
$$
by (2), taking $g_j(A)=|\mathbb E_{\nu_P}\chi_A|$ for $A\subseteq U$, $|A|\le s_*$ and zero elsewhere.

For $2\le s<20$, mark two positions for each of the $s$ rows in increasing order and fix which rows occur at the marked positions, at cost at most $r^{2s}2^{2s^2}$. On an unmarked position only the empty coefficient and possibly that of $\{v\}$ can have magnitude above $2^{-39}$. On marked positions sum products of absolute coefficients over the row choices by Hölder as in [the original argument](avoidance.md#integration-over-one-block). Each factor is extended by zero off increasing lists in its own row variables. Each variable occurs at least twice and each factor has counting-measure $L^2$ norm at most $\sqrt{22}$. Summing one variable at a time gives at most $22^s$. The resulting bound for degree $s$ is
$$
 d^{-s}r^{2s}2^{2s^2}22^s(2^{1-s}+2^{-39})^r\le e^{-.5r}
$$
for $r\ge10^6$, proving (3).

Choose a uniform block among those good for $C$ and sample $\pi_P^r$ reweighted by $W_C$. Its normalizer is $1+O(e^{-.3r})$ by (3), since for $\nu=\pi$ the first-order sum is $O(mp r^2 M^{-.08})$ by Taylor. The law excludes all original winners in $C$. For a specified $B$, use $\nu=\pi(\cdot\mid B)$ in the numerator and multiply by $\pi_P(B)^r$. Dropping the removed factors costs at most $(1+O(rp))^{19\cdot22\cdot2^{80}}=1+O(e^{-.4r})$. The proportion of chosen blocks bad for $U$ is at most $2e^{-10r}$, where we bound the probability by one. In (3) all summands in parentheses are nonnegative by convexity. Keeping the term for $v$ gives the upper bound $1-q_v^r+O(rp+e^{-.3r})$, with $1-q_v^r\le r\pi(B\setminus O_v)/\pi(B)+O(r M^{-.06})$. This proves both asserted upper bounds with error $e^{-r/10}$, also when $r$ is fixed, as the displayed estimates allow that slack.

For explicit error accounting at fixed lengths put $\delta=e^{-.4r}$. For sufficiently large $n$ the absolute error in (3) is at most $18e^{-.5r}+3e^{-r}<\delta$. The Taylor correction in the normalizer is less than $\delta$, since $mp\le10^{-11}nr$ and $r\le10^{-6} n$. The mass ratio raised to $r$ and the cost of dropping factors are each at most $1+\delta$, using $4(19\cdot22\cdot2^{80})r2^{-r}<\delta$. For $\alpha=1$ or $\alpha=r\pi(B\setminus O_v)/\pi(B)$, respectively, use both the bound from discarding all nonnegative corrections and, when needed, the bound retaining the term for $v$. The probability divided by $\pi(B)^r$ is at most
$$
 \frac{(1+\delta)^2}{1-2\delta}(\min(1,\alpha)+3\delta)
     +2e^{-(10-\ln10)r}\le \alpha+12\delta\le\alpha+e^{-r/10}.
$$

## Applying the lemma

Suppose (1) fails for some $Y,A$. The law of the suffix will be supported wholly outside $A$. To keep the map for the fixed point continuous, let the fraction reserved for that law go to zero with the power sum outside $A$.

For $t=n-1$ and a probability law $q$ on all players put
$$
 w_i=q(B_i)+q_i/2,\quad S=\sum_{i\notin A}w_i^t=ns,\quad
 d'_i=\min(d_i,M/z),\qquad a_i=1+Mq_i+10^{21}z^2 d'_i/M,
$$
where $B_i$ is the set of wins of $i$ in $Y$. Write $Z=\sum_i a_iw_i^t$, $p_i=a_iw_i^t/Z$ and $\gamma=\min(10^{-5},2\cdot10^{13}s/t)$. When $S>0$, set $\pi_i=\mathbf1_{i\notin A}w_i^t/S$. Use $\gamma\pi=0$ when $S=0$. Choose by Brouwer a fixed point $q=(1-\gamma)p+\gamma\pi$. The map is continuous since $\gamma\to0$ as $S\to0$ and $\mathbb E_q w_i=1/2$ gives $Z>0$.

For $s>0$ the power mean gives $2\mathbb E_\pi w_i\ge (s/(2z))^{1/t}$. Also $\gamma\ln_+(2z/s)\le 4\cdot10^{13}z/(te)\le10^{-5}$, interpreting this product as zero at $s=0$. It follows that $2\mathbb E_p w_i\le1+2\cdot10^{-5}/t$. Since $\sum a_i\le2.2M$, Jensen applied twice to $\ln Z=\mathbb E_p\ln(a_i/p_i)+t\mathbb E_p\ln w_i$ yields $Z\le5nz$. The inequality $a_i\ge M(1-\gamma)p_i$ and the definition of $a_i$ give
$$
 w_i^t\le6nz/M,\qquad
 \sum_i d'_i w_i^t/M\le5\cdot10^{-21}n/z,\qquad
 \sum_{i\in A}w_i^t\le .006n. \tag{4}
$$
Every list of $n-1$ targets has at least $n+1$ predecessors, since otherwise appending a player beating all of them contradicts $S_n$. Taking independent targets of law $q$ gives $\sum_i w_i^t\ge n+1$. Thus $.99\le s\le 5z$.

Set $D=1+\ln(6z/s)$, $r=\lceil10^{13}s\rceil$, $j=t-r$, $\rho=r/t$. Then $sD\le6z$, $rD\le10^{-6}n$, $\rho\le\gamma$, $M\max_i\pi_i\le6z/s\le e^{100D}$ and $rM\max_i\pi_i\le10^{14}z$. Let $F$ be the common predecessors of $j$ independent targets sampled from $q'=(q-\rho\pi)/(1-\rho)$. With $x_i=\pi(B_i)$, weighted AM–GM gives $\Pr(i\in F)x_i^r\le w_i^t$. Using $\sum_i w_i^t\le2ns$, retain the sharper size estimate
$$
 \mathbb E|F|\le (1-\rho)^{-j}M^{r/t}(2ns)^{j/t}\le 2ns(3e)^r .
$$
Using Markov with factor six for five quantities, choose a prefix satisfying
$$
 |F|\le12ns(3e)^r,\quad
 \sum_{i\in F}x_i^r\le12ns,\quad
 \sum_{i\in F}d'_i x_i^r/M\le30\cdot10^{-21}n/z,\quad
 \sum_{i\in F\cap A}x_i^r\le .036n,\quad
 \sum_{i\in F\cap E_\pi}x_i^r=o(1).
$$
For the last estimate use $|E_\pi|\le M^{1/10}$ and (4).

Put $b_i=10^{15}z d'_i/M$ and $C=\{i\in F\setminus(E_\pi\cup A):b_i<1\}$. On $C$ we have $d'_i=d_i$. Since $\pi(A)=0$, even the uncounted changes at $A$ leave $|x_i-1/2|\le n^{-1000}+.1/r$. Thus $x_i^r\ge 2^{-r}/2$ and $|C|\le24ns2^r\le10^{-11}nr2^r$. Use the strengthened lemma, enlarging sets of mass below $.1$ to mass at most $.101$. These small sets contribute at most $24ns(3e\cdot .101)^r$ to the expected number of winners. The rows of mass at least $.1$ in $E_\pi\cup A$ contribute at most $.072n+o(1)$. For the other rows in $F$, either $b_i\ge1$ or $i\in C$ and $r\pi(B_i\setminus O_i)/x_i\le b_i$. Their total contribution is at most
$$
 \sum_{i\in F}(b_i+e^{-r/10})x_i^r
 \le 30\cdot10^{-6} n +12ns e^{-r/10}.
$$
Since $r\ge10^{13}s$ and $s\ge .99$, the total is less than $n+1$. This contradicts the required number of predecessors of the $t$ targets and proves (1).

## Finite checks

[The check program](densecheck.py) computes the integral of the product of the row factors without the distinctness restriction in two ways. It first counts plus signs in each row. Independently it takes the Walsh coefficients and counts admissible lists by recording the rows seen at least once and those seen exactly once. The two integer numerators agree in 27 tests. The program also checks (2) on 64 collections of integer arrays at lengths where the one-point estimate already holds. These finite checks are supplementary. See [the recorded output](densecheck.txt).
