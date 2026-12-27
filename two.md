# Escape in two steps

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

## Theorem

The [three-step theorem](escape.md) holds with **two** steps. More explicitly, let $L=\ln 2$, $F(x)=x\ln x-(x-1)\ln(x-1)$ and let $a=2.56218338\ldots$ solve $F(a)-F(a-1)=L$ in $(2,2.6)$. Some fixed $\delta>0$ works for all large $n$. Suppose a finite family $\mathcal G$ on any finite ground set satisfies
$$
 |\mathcal G|\le e^{(L+\delta)n},\quad n\le|A|\le(a+\delta)n,\quad
 |A\cap B|\ge(1-\delta)n\qquad(A,B\in\mathcal G).
$$
Let $\mathcal H$ have at most $e^{(L+\delta)n}$ members of size at most $11n$, with $|B\cap C|\ge(1-\delta)n$ for every $B\in\mathcal G,C\in\mathcal H$. Let $\mathcal G_1$ consist of the $B\in\mathcal G$ for which a uniform $n$-subset of $B$ has probability at least $e^{-\delta n}$ of being disjoint from some member of $\mathcal H$. Then no $A\in\mathcal G$ has this property with responses in $\mathcal G_1$. Taking $\mathcal H=\mathcal G$ gives the assertion about two rounds. As an alternative to the size bound $11n$ on the members of $\mathcal H$, it suffices that the ground set have size at most $29n$.

**Application.** Fix $n-3$ targets in a tournament of order $2^{n+o(n)}$ with $S_n$. On their common predecessors take columns corresponding to adding one more target. Every pair of columns meets on more than $n$ rows as in [the three-step application](escape.md). Call a column small if it has size at most $(a+\delta)n$. Start at any small column, take a fresh uniform $n$-subset at each step and respond with any column disjoint from the sample. The probability of a small first response followed by one of size at most $11n$ is at most $2e^{-\delta n}$ even for adaptive choices. Indeed with probability at most $e^{-\delta n}$ the first query has a response in $\mathcal G_1$, and otherwise for each possible small response the probability of success on the fresh second query is less than $e^{-\delta n}$. Here $\mathcal G$ contains the small columns and $\mathcal H$ those of size at most $11n$.

**One step on a bounded ground set.** If the fixed prefix has at most $29n$ common predecessors, the probability of even a small **first** response is less than $e^{-\delta n}$. Use all columns for $\mathcal H$. Every query in every $B\in\mathcal G$ has some response in $\mathcal H$, since its common predecessor beats all sampled rows and cannot belong to the prefix. Thus $\mathcal G_1=\mathcal G$.

The number of rounds is best possible for the abstract theorem. Take $m=\lfloor an\rfloor$, $A=[m]$, and $e^{Ln+o(n)}$ independently chosen uniform $n$-sets of $A$, each augmented by the same disjoint block of $m-n$ points. Every pair of resulting columns meets in at least $n$ points, including pairs with $A$. One random response avoids any fixed query in $A$ with probability $p=\binom{m-n}n/\binom mn=e^{-Ln+o(n)}$. Taking $\lceil1/p\rceil$ responses gives expected coverage at least $1-e^{-1}$ and deleting repetitions does not affect coverage.

## Path and notation

We first assume the bound $11n$ on terminal columns. If the theorem fails, take a diagonal sequence as in [the three-step proof](escape.md), with $\delta=o(1)$ and a path $A\to B\to C$ starting at a fixed violating $A$, with $B\in\mathcal G_1$ and $C\in\mathcal H$. Queries $U,V$ are uniform on the successful queries of the respective rounds with deterministic responses. In particular $U,B,C$ form a Markov chain. Put
$$
 d=1/a,\qquad b=1/(a-1),\qquad v=d(1-d).
$$
Write $E$ for all coordinates outside $A$, and use subscripts for restrictions. The arguments cited next use the cardinality bound and the intersections between $B$ and $C$, with no need for two terminal responses to meet each other. In particular the second-output channel only involves the restriction of $C$ to $A$. We recall the following estimates proved in the sections on maximal entropy in [escape.md](escape.md) and on the second output in [twosteps.md](twosteps.md).

* $|A|,|B|=(a+o(1))n$, $|C|\le11n$, and $I(B;C)=o(n)$. The sizes of $A,B$ are uniform estimates.
* $U$ is within $o(n)$ relative entropy of product Bernoulli $d$ on $A$. Given $B$ it is within $o(n)$ expected divergence of product Bernoulli $b$ on $A\setminus B$ with zeros elsewhere. Likewise for $V$ on $B$ given $B$, and on $B\setminus C$ given $B,C$ respectively. In particular the mean of $C$ given $B$ on $B$ is within $o(n)$ in expected total absolute error of $d$, and its covariance on $B$ is within $o(n)$ in expected nuclear norm of $vI$.
* For $B$ and $C$ separately a fresh independent channel on $A$ has output within $o(n)$ divergence of a fixed product. For $B$, use probabilities $b(1-B_j)$, with reference mean $d$, by coupling through $U$ as in [positive.md](positive.md). For $C$, use probabilities $b+(d-b)C_j$, with reference mean $d+d^2$.

Throughout, the nuclear norm $\|\cdot\|_*$ is the sum of singular values and $\|\cdot\|_F$ is the Frobenius norm. We use $\|R^TS\|_*\le\|R\|_F\|S\|_F$. For either fresh channel the estimates remain valid in conditional expectation given any variable carrying $o(n)$ mutual information about the input column, by data processing. Conditional on such a variable, the input on $A$ has means within $o(n)$ total absolute error of $d$, and covariance within $o(n)$ nuclear norm of $vI$, in expectation. Indeed write the output probabilities as $c+sX_j$, $s\ne0$, for input $X$. The output couples at expected Hamming distance $o(n)$ to its product reference by sequential thresholding and Pinsker. Hence its covariance differs from the reference covariance by $o(n)$ in expected nuclear norm, by the rank-one bound and Cauchy-Schwarz as in [escape.md](escape.md). Subtract the diagonal of mean conditional Bernoulli variances and divide by $s^2$. The mean estimate follows by inverting the affine formula.

## Replicas of the intermediate column

Draw $B_1,B_2,\ldots$ independently given $C$ by the reverse conditional law of $B$ given $C$. Let $Z_i=(B_1,\ldots,B_i)$. For $i\le h$ with $h\to\infty$ sufficiently slowly,
$$
 I(C;Z_i)\le iI(C;B)=o(n),\qquad I(B_{i+1};Z_i)\le I(B;C)=o(n).
$$
We will select $i<h$, condition on $Z_i$, and take $B=B_{i+1}$. To extend the joint law to $U,V$ we take the original kernel given $B,C$. In particular $U$ is drawn from its original law given $B$. The bounds for $V$ still hold in expectation after conditioning, since $I(V;Z_i\mid B)\le I(C;Z_i\mid B)\le I(C;Z_i)$, and given $B,C$ the law of $V$ is unchanged. The bounds for $U$ follow similarly from $I(B;Z_i)=o(n)$.

The point of the replicas is to ensure that learning $B$ changes the conditional means of $C$ little in squared Euclidean norm and its covariance between $E$ and $A$ little in nuclear norm. Put $D=C-d\mathbf1_A$ as a vector and set
$$
 m_i=\mathbb E[C\mid Z_i],\qquad K_i=\mathbb E[DD^T\mid Z_i],\qquad W_i=(I+K_i)^{-1}.
$$
The sum over $0\le i<h$ of $\mathbb E\|m_{i+1}-m_i\|^2$ is at most $11n$ by the martingale identity. Also
$$
 \sum_{i<h}\mathbb E\|W_{i+1}-W_i\|_F^2=O(n).
$$
Indeed put $T=K_{i+1}-K_i$. The resolvent identity gives
$$
 W_{i+1}-W_i+W_i T W_i
 =(W_{i+1}-W_i)(I+K_{i+1})(W_{i+1}-W_i).
$$
On taking expected traces the linear term vanishes and the sum telescopes, bounded by $\mathbb E\operatorname{tr}(I-W_0)\le\mathbb E\operatorname{tr}K_0=O(n)$ even on a large ground set. Select $i$ making both increments $o(n)$ in expected squared norm.

We claim
$$
 \mathbb E\|(K_{i+1}-K_i)_{EA}\|_*=o(n).
$$
For fixed $M\ge1$ put $g_M(K)=K(I+K/M)^{-1}$. In terms of $W=(I+K)^{-1}$ this equals $M(I-W)(I+(M-1)W)^{-1}$. The difference at two arguments has Frobenius norm at most $M^2$ times the Frobenius difference of their resolvents by the inverse difference formula. Restricting to the block with $|A|$ columns gives expected nuclear difference $o_M(n)$ for fixed $M$. For either $K=K_i,K_{i+1}$ write $H=K-g_M(K)\succeq0$. The part coming from eigenvalues of $K$ at most $\sqrt M$ is bounded above by $K/\sqrt M$. The other part has rank at most $\operatorname{tr}(K)/\sqrt M=O(n/\sqrt M)$ and is bounded above by $K$. Since $K_{AA}=vI$ up to expected nuclear error $o(n)$ by the fresh channel and the mean estimate, the trace of the latter part restricted to $A$ is at most $O(n/\sqrt M)+o(n)$ in expectation. This follows by testing $K_{AA}$ on the range projection of the restricted part. Thus $\mathbb E\operatorname{tr}H_{AA}\le O(n/\sqrt M)+o(n)$. The positive matrix factorization gives $\|H_{EA}\|_*\le\sqrt{\operatorname{tr}H_{AA}\operatorname{tr}H_{EE}}$. Let $M\to\infty$ after $n\to\infty$ to prove the claim. Subtracting the conditional mean outer products has cost $o(n)$ by the mean increment bound and Cauchy-Schwarz.

All these errors, including the conditional divergence estimates, are nonnegative in norm or absolute value. Fix one value of $Z_i$ for which their sum after division by $n$ tends to zero, averaging over $B$ when relevant. From now on use this conditional law, and denote its marginal means by $p_j=\Pr(B_j=1)$ and $q_j=\Pr(C_j=1)$. Write $X=B\cap A$, $Y=B\cap E$. We have
$$
 \sum_{j\in A}(|p_j-d|+|q_j-d|)=o(n),\qquad
 \sum_j p_j|q_j-d|=o(n). \tag{1}
$$
Indeed the mean of $C$ given $B$ is close to $d$ on $B$ by the estimates for $V$, and replacing it by $q$ costs $o(n)$ there by the squared increment bound. Also
$$
 \mathbb E\|\operatorname{Cov}(C_E,C_A)_{Y,X}\|_*=o(n). \tag{2}
$$
Replace the covariance by the corresponding conditional covariance given $B$ using the claim, then use the scalar covariance estimate on $B$ from the query $V$. Its scalar part is zero on this rectangular block.

## Orthogonality with two different channels

Take the conditional marginals of $B,C$ independently. Their mean overlap is $n+o(n)$ by (1), and every possible pair meets on at least $(1-o(1))n$ points. For either response $J=B,C$, define
$$
 N_J=\operatorname{Cov}(J,J_A)/v.
$$
There are matrices $M_B,M_C$ with
$$
 \|M_J-N_J\|_*=o(n),\qquad \|M_B^TM_C\|_*=o(n). \tag{3}
$$
Here is the detail of the Gaussian argument for these channels. Couple the fresh output of probability $c+sJ_j$ to product bits $W$ of the reference mean $w=c+sd$ with $o(n)$ expected disagreements. The cross covariance of $J$ with $W$ differs from $s\operatorname{Cov}(J,J_A)$ by nuclear norm $o(n)$, by the rank-one bound. Lift $W$ to independent standard normals $G$ by sampling conditional on $W_j=\mathbf1_{G_j\le z}$ for the quantile $z$ of probability $w$, using fresh randomness. Then $\mathbb E[JG^T]$ is $-\varphi(z)/(w(1-w))$ times that cross covariance, with $\varphi$ the normal density. Divide by the positive constant $-s v\varphi(z)/(w(1-w))$ to obtain $M_J$. Use the coupling of the rotated Gaussian inputs of correlation $-r$ in [the three-step proof](escape.md), with rotations from the singular value decomposition of $M_B^TM_C$. The overlap falls from its independent value by $r$ times the nuclear norm in (3) times the product of those positive constants, up to $O(r^2 n)$ by the Hermite expansion. The lower bound on every overlap, followed by $r\downarrow0$, gives (3).

Choose an orthogonal projection $Q$ on $\mathbb R^A$ of codimension $o(n)$ such that
$$
 \|(N_J[A,:]-I)Q\|_{\rm op}=o(1),\qquad
 \|(M_J-N_J)Q\|_{\rm op}=o(1)
$$
for both $J$, where $[A,:]$ denotes the rows of $A$. This is possible by removing the right singular vectors above a sufficiently slowly vanishing threshold, since all four error matrices have nuclear norm $o(n)$. Set
$$
 R=N_B[E,:]Q,\qquad S=N_C[E,:]Q.
$$
For each $j\in E$,
$$
 \|R_{j,:}\|_2^2\le (1+o(1))p_j(1-p_j)/v,\qquad
 \|S_{j,:}\|_2^2\le (1+o(1))q_j(1-q_j)/v. \tag{4}
$$
Indeed, test the covariance on any unit vector in the range of $Q$ and use Cauchy-Schwarz. Thus both matrices have squared Frobenius norm $O(n)$. The errors of approximating $M_J Q$ by $N_J Q$ are $o(\sqrt n)$ in Frobenius norm. Splitting the product in (3) into rows on $A$ and $E$ gives
$$
 \|R^TS+Q\|_*=o(n). \tag{5}
$$
Moreover $S$ differs from $N_C[E,:]$ in nuclear norm by $o(n)$, and likewise for $R$. For example the nuclear norm lost on projecting away $I-Q$ is bounded by
$$
 v^{-1}\sqrt{\operatorname{tr}\operatorname{Cov}(C_E)\,
 \operatorname{tr}((I-Q)\operatorname{Cov}(C_A))}=o(n).
$$

## The pairs that can contribute to the trace

Write $P_{jk}=\Pr(B_j=B_k=1)$ for $j\in E,k\in A$. We first replace $S$ by $S'=SP$, where $P$ projects onto right singular vectors of $S$ of singular value at most $T$. Choose $T\to\infty$ so slowly that
$$
 T\mathbb E\|S_{Y,X}\|_*=o(n),\qquad T\|S-S'\|_*=o(n).
$$
The first condition follows from (2) and the projection loss estimate. For the second, the sum of $T\sum_{s>T}s$ over dyadic $T\ge1$ is at most twice the sum of squared singular values. Thus one may select a dyadic threshold in a slowly growing range with both the lower endpoint and number of dyadic choices tending to infinity. The codimension of $P$ is $O(n/T^2)=o(n)$. Now
$$
 \sum_{j,k}P_{jk}(S'_{jk})^2=\mathbb E\|S'_{Y,X}\|_F^2
 \le T\mathbb E\|S'_{Y,X}\|_*=o(n).
$$
By (5), $\|R^TS'+QP\|_*=o(n)$, and $QP$ differs from $I$ in nuclear norm by $o(n)$. In particular the sum of $R_{jk}S'_{jk}$ over all pairs is $-|A|+o(n)$, and omitting any $o(n)$ columns of this sum costs $o(n)$ in signed total by taking the corresponding diagonal trace.

Fix $0<\tau<1/10$ throughout the next estimates. Take
$$
 D=\{j\in E:p_j\ge\tau,\ |q_j-d|\le\epsilon_n\}
$$
with $\epsilon_n\downarrow0$ sufficiently slowly. By (1),
$$
 |D|\le (10a+o(1))n,\qquad
 \sum_{j\in E\setminus D}p_j=O(\tau n)+o(n),\qquad
 \sum_{j\in E}p_j=(a-1)n+o(n). \tag{6}
$$
Indeed among the coordinates with $|q_j-d|\le\epsilon_n$ each uses at least $d-o(1)$ of the mass of $C$, of which $n+o(n)$ is already on $A$, and the other coordinates have total $p$-mass $o(n)$. The contribution of rows outside $D$ to the trace, even on a subset of columns, is $O(\sqrt\tau n)+o(n)$ by (4).

After discarding $o(n)$ columns $k$ of $A$ we have uniformly for all remaining $k$ and all $j$
$$
 p_k=d+o(1),\qquad R_{jk}=(P_{jk}-p_jp_k)/v+o(1).
$$
Indeed the projection error on column $k$ is bounded entrywise by $v^{-1}\sqrt{\operatorname{Var}(((I-Q)B_A)_k)}$, and the sum of those variances is $o(n)$. For $j\in D$ let $J_j$ consist of the remaining $k$ with $P_{jk}\le\eta_n$, where $\eta_n\downarrow0$ sufficiently slowly that the sum of $(S'_{jk})^2$ over $P_{jk}>\eta_n$ is $o(n)$. Those latter pairs cost $o(n)$ by Cauchy-Schwarz. On $J_j$ we have
$$
 R_{jk}=-p_j/(1-d)+o(1).
$$
By (4) this implies $|J_j|\le K(\tau)$, a fixed finite bound. We may delete any further $o(n)$ coordinates from $A$ and from all the $J_j$ before using the trace. The signed loss on these columns before the row restriction is $o(n)$, and the same bounds on discarded rows and pairs apply on the remaining columns. Write $r_j=|J_j|$ after such deletions.

We next bound $\sum_{k\in J_j}S'_{jk}$. After deleting $o(n)$ more indices of $A$ we have uniformly in $j,k$
$$
 S'_{jk}=\operatorname{Cov}(C_j,C_k)/v+o(1).
$$
Indeed $S'=N_C[E,:]QP$ and the sum of variances of the coordinates of $(I-QP)^TC_A$ is $o(n)$ by the scalar covariance estimate, the $o(n)$ rank of $I-QP$ and its bounded operator norm. We will also arrange that on every remaining set of size at most $K(\tau)$, the law of the corresponding bits of $C$ is within $o(1)$ in total variation of product Bernoulli $d$.

For $0\le r\le10$ put
$$
 M_r=\frac{\mathbb E[(\operatorname{Bin}(r,d)-h_r)_+]+(h_r-rd)d}{v},\qquad
 (h_0,\ldots,h_{10})=(0,0,1,1,2,2,3,3,3,4,4),
$$
and for $r\ge11$ put $M_r=\sqrt r$. We have $\sum_{k\in J_j}S'_{jk}\le M_{r_j}+o(1)$ uniformly on $D$. For $r_j\le10$ apply $C_j(W-h)\le(W-h)_+$ to $W=\sum_{k\in J_j}C_k$ and $h=h_{r_j}$, using $q_j=d+o(1)$ and the product approximation. For larger $r_j$ use Cauchy-Schwarz and (4), since right projection cannot increase the row norm. Consequently the trace estimate gives
$$
 \sum_{j\in D}p_j M_{r_j}\ \ge\ (a-1)n-O(\sqrt\tau n)-o(n). \tag{7}
$$
Here $(1-d)|A|=(a-1)n+o(n)$. The constants in the $O(\sqrt\tau n)$ errors are absolute. Terms $o(n)$ may depend on fixed $\tau$.

## Local posteriors on bounded sets of coordinates

Use $u=0.59$, $t=0.589$ and generate fresh bits $H=W_u(X)$ and $Z=W_t(X)$ on $A$ in the notation of [positive.md](positive.md). Here $W_s$ sends each bit $x$ independently to a bit of mean $d+s(x-d)$. By the scalar comparison there, the divergence of $H$ to product Bernoulli $d$ is $o(n)$ since the same holds for $W_{-b}(X)$. Obtain $Z$ from $H$ by independently retaining each bit with probability $t/u$ and replacing the rest by fresh Bernoulli $d$ bits. Couple $Z$ through product Bernoulli $d$ to a copy $U'$ of the first query with expected Hamming difference $o(n)$. Draw the corresponding response $B'$ and let $X'=B'_A$. Use a kernel from $Z$ only, so $(U',B')$ is conditionally independent of $B$ given $Z$.

We may discard $o(n)$ more indices of $A$ so that for **every** set $J$ of at most $K(\tau)$ remaining indices the following errors are uniformly $o(1)$.

1. The total variation distance from the law of $X_J$ to product Bernoulli $d$, and the analogous distance for $C_J$.
2. The expected total variation distance from the posterior law of $X_J$ given $Z$ to the product with probabilities $d+t(Z_k-d)$ for $k\in J$.
3. The probability $Z_J\ne U'_J$ and the expected total variation distance from the law of $U'_J$ given $B'$ to the product with probabilities $b(1-B'_k)$ on $J$.

To prove this, it suffices to show that for any disjoint collection of such sets the sum of errors is $o(n)$ uniformly. Indeed take a maximal disjoint collection where some error exceeds a sufficiently slowly vanishing threshold and discard its union. Item 3 follows from the Hamming bound and the reverse divergence estimate, by subadditivity of entropy on disjoint blocks and Pinsker.

For $C_J$ in item 1 use the fresh channel on $C_A$. The sum of the divergences of its output laws on disjoint blocks to their reference products is $o(n)$. Thus the corresponding total variation distances sum to $o(n)$ by Pinsker. Each block channel has a bounded linear inverse for fixed $K(\tau)$ since the one-bit slope is nonzero. Its inverse sends the product reference back to product Bernoulli $d$, proving the estimate.

For the other parts of items 1 and 2, complete a disjoint collection to a partition into blocks of size at most $K=K(\tau)\ge1$. With $\theta=1-(1-t/u)^K<1$, independently revealing each block of $H$ with probability $\theta$ suffices to simulate the retained bits and replacements on that block. Indeed the probability of retaining any bit is at most $\theta$, so sample the retention mask by first coupling its nonempty event to be contained in the reveal event, independently across blocks. For the expected divergence $f(s)$ of blocks of $H$ revealed at rate $s$ to their product reference, the derivative argument of [positive.md](positive.md) gives
$$
 \sum_J\mathbb E D(\mathcal L(Z_J\mid Z_{-J})\Vert\operatorname{Bern}(d)^{\otimes J})
 \le f'(\theta)\le f(1)/(1-\theta)=o(n).
$$
Indeed $f'$ sums the marginal divergences of the $H_J$ plus their mutual information with the revealed other blocks, and is increasing. Both parts dominate their counterparts for $Z$ by data processing. By Pinsker the sum of expected total variation distances is $o(n)$. The channel $W_t^{\otimes J}$ sends the conditional law of $X_J$ given $Z_{-J}$ to that of $Z_J$ given $Z_{-J}$. It fixes product Bernoulli $d$ and has a bounded linear inverse for bounded block sizes since $t\ne0$. Thus the conditional input laws are close to product in the same summed sense, giving item 1 by averaging. Updating by $Z_J$ is uniformly Lipschitz in the prior for bounded block sizes because the channel is strictly positive. The product reference updates to the product in item 2 by Bayes' formula. This proves the claimed deletion statement. We take $K$ to be an integer at least one.

## Coupling two intermediate responses

For $j\in D$, membership in $Y$ forces all $X$ bits on $J_j$ to be zero except on an event of probability at most $K\eta_n$. Put $s=1-d$ and $\alpha=s-t(b-d)$. Item 1 gives
$$
 p_j\le s^{r_j}+o(1),\qquad
 \sum_{j\in D}p_js^{-r_j}\le |D|+o(n). \tag{8}
$$
Under the above coupling,
$$
 \mathbb E[B_j B'_j]\le
 \mathbb E\left[B'_j\prod_{k\in J_j}(s-t(Z_k-d))\right]+o(1)
 = p_j\alpha^{r_j}+o(1), \qquad j\in D.
$$
For the inequality use the forcing event, conditional independence given $Z$, and item 2. For the equality replace $Z$ by $U'$ on the block and use item 3 given $B'$. Except with probability at most $K\eta_n$, when $B'_j=1$ the bits of $X'$ on the block are all zero, so the reference probabilities for $U'$ there equal $b$. These estimates are uniform for fixed $\tau$. On $A$, using item 2 for singletons and $U'\cap B'=\varnothing$ yields
$$
 \mathbb E|X\cap X'|=(1-t)dn+o(n)
$$
by $\mathbb E|X'|=n+o(n)$ and the Hamming bound. Discarded indices cost only $o(n)$ here.

For all integers $r\ge0$,
$$
 \alpha^r+0.54 M_r\le 1+0.0048(s^{-r}-1). \tag{9}
$$
For $0\le r\le10$, the [rational check](two.py) sums the binomial tail with each factor bounded upwards using $2.562183<a<2.562184$ from [positive.py](positive.py). For $r=11$ it compares by squaring. From $11$ onwards the right side increases by at least $0.0048s^{-11}(1/s-1)>0.4$ per step and the left by at most $0.54/(2\sqrt{11})<0.09$.

Multiply (9) by $p_j$ and sum on $D$. Using (6), (7), (8) and the trivial bound $\mathbb E[B_j B'_j]\le p_j$ off $D$ in $E$, we get
$$
 1-o(1)\le\frac{\mathbb E|B\cap B'|}{n}
 \le (1-t)d+(a-1)(1-0.54-0.0048)+0.0048\cdot10a+O(\sqrt\tau)+o(1).
$$
The three explicit terms total less than $0.995$. Let $n\to\infty$ at fixed $\tau$, then $\tau\downarrow0$. This contradicts the minimum intersection assumption and proves the theorem.

**Alternative hypothesis.** On a ground set of size at most $29n$, use $29n$ in the squared norm estimate for $C$ in the replica argument. All estimates up to (5) require only $|C|=O(n)$. In (6) use $|D|\le |E|\le(29-a+o(1))n$. Rows with $p_j<\tau$ have total $p$-mass $O(\tau n)$ on this ground set and those with $|q_j-d|>\epsilon_n$ still have total $p$-mass $o(n)$. The last upper bound therefore has $0.0048(29-a)$ in place of $0.0048\cdot10a$, giving a total less than $0.999$ by [the same rational check](two.py). This proves the alternative, and we can use the smaller of the two resulting constants $\delta$.

**Scope.** The [two-block tournament](mixed.md) can leave the small columns immediately. The general growth problem remains open. OpenAI Codex (GPT-6) developed this proof under the submitter's direction.
