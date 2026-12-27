# Escape from near-minimal columns in three steps

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

**Update.** The [two-step theorem](two.md) strengthens the three-step result and uses this note as a lemma.

The [two-target theorem](output/pdf/depthtwo.pdf) realizes an extremal set of common predecessors in an ordinary tournament. We ask whether responses to queries inside such sets can keep producing sets of the same size when there are three targets left.

Let $L=\ln 2$, $F(x)=x\ln x-(x-1)\ln(x-1)$ for $x\ge1$ with $0\ln 0=0$, and let $a$ be the unique solution in $(2,2.6)$ of
$$
 F(a)-F(a-1)=L.
$$
Write $d=1/a$ and $b=1/(a-1)$, so $d=b(1-d)$.

**Theorem.** There is an absolute $\delta>0$ such that for all large $n$ the following holds. Suppose a family $\mathcal G$ of sets on an arbitrary finite ground set satisfies
$$
 |\mathcal G|\le e^{(L+\delta)n},\qquad
 n\le |A|\le(a+\delta)n,\qquad
 |A\cap B|\ge(1-\delta)n
 \quad(A,B\in\mathcal G).
$$
Set $\mathcal G_0=\mathcal G$. For $1\le i\le3$ keep in $\mathcal G_i$ precisely the sets $A\in\mathcal G_{i-1}$ satisfying
$$
 \Pr_{U\text{ uniform in }\binom An}
 \{\exists B\in\mathcal G_{i-1}:\ U\cap B=\varnothing\}
 \ge e^{-\delta n}.
$$
Then $\mathcal G_{3}=\varnothing$. This holds separately for every subfamily with responses restricted to that subfamily. The same theorem holds with any smaller fixed positive $\delta$ by monotonicity.

**Interpretation.** At each step draw a fresh uniform $n$-subset of the current member of $\mathcal G$. A response must avoid the query. The probability of staying within the family for three responses is at most $3e^{-\delta n}$, even for an adaptive choice among all available responses. Indeed, label each set by the first round in which it was removed. Except with probability at most $e^{-\delta n}$ at any step, every response in the family has strictly smaller label. This argument also allows seeing the full family.

**Application to three remaining targets.** Consider at most $2^{n+o(n)}$ distinct columns such that any nonempty collection of at most three columns has nonempty intersection and each set of at most $n$ rows is avoided by a column. Then any two columns meet in more than $n$ rows, since otherwise a third column could avoid their intersection. Take as $\mathcal G$ all columns of size at most $(a+\delta)n$. In an ordinary tournament of order $2^{n+o(n)}$ with $S_n$, the hypotheses hold for the sets $D(P)\cap D(\{v\})$ on the rows $D(P)$ for any fixed prefix $P$ of $n-3$ targets, where $D$ denotes common predecessors. One can retain a single representative of each trace.

If $\mathcal G$ is nonempty then some $A$ is removed in the first round, since otherwise the process is stationary. All but an exponentially small fraction of its queries require a larger column. At least
$$
 \exp\big((F(a+\delta)-F(a+\delta-1))n-O(\ln n)\big)
$$
distinct larger columns must answer such queries. Indeed any fixed one avoids at most
$\binom{|A|-n}n/\binom{|A|}n$ of them as a fraction of all queries, and this ratio increases with $|A|$. The exponent approaches $L$ when the cutoff decreases to $a$ and the small family stays nonempty.

## A response with nearly maximal entropy

If the conclusion fails for arbitrarily small fixed $\delta$ and arbitrarily large $n$, take a sequence $n\to\infty$ satisfying
$|\mathcal G|\le e^{Ln+o(n)}$, $n\le|A|\le(a+o(1))n$, $|A\cap B|\ge(1-o(1))n$ throughout, and $\mathcal G_{3}$ nonempty. An input now means $A\in\mathcal G_i$ for some $1\le i\le3$. An admissible response is in $\mathcal G_{i-1}$, so a fraction at least $e^{-o(n)}$ of queries admit a response. All errors in the single-step estimates are uniform over these inputs. The input level is always fixed when taking conditional entropies.

Given $A$, take $U$ uniformly among those queries and put $B=f_{i,A}(U)$ using any deterministic choice of a response. Every input $A$ admits some response, so $|A|\ge(2-o(1))n$. With $x=|A|/n$, binomial counting gives
$$
 n F(x)-o(n)\le H(U\mid A)\le H(B\mid A)+H(U\mid A,B)
 \le Ln+n F(x-1+o(1))+o(n)
$$
for fixed input $A$ (in the upper bound use an error making the argument of $F$ at least one). Here and below entropies use nats. The last bound counts queries in $A\setminus B$. Since $F(x)-F(x-1)$ is strictly decreasing, $x=a+o(1)$. Both terms in the last upper bound are therefore saturated separately. In particular
$$
 H(B\mid A)=Ln+o(n),\qquad H(U\mid A,B)=nF(a-1)+o(n).
$$

For any distribution of the input, the expected relative entropies of the query given $A$ against independent Bernoulli bits of mean $d$ on $A$, and given $A,B$ against independent bits of mean $b$ on $A\setminus B$, are both $o(n)$. Indeed the first cross entropy is $-n\ln d-(|A|-n)\ln(1-d)=nF(a)+o(n)$ and the second is at most $nF(a-1)+o(n)$ since $|A\setminus B|\le(a-1+o(1))n$. In both cases the law and reference are zero off the specified set. The estimates are still true when additionally conditioning the query laws on any transcript $Z$ of entropy $o(n)$, since the increase in expected divergence is a conditional mutual information bounded by $H(Z)$.

By subadditivity of conditional entropy, the sum of the one-bit divergences is bounded by the joint divergence. Pinsker and Cauchy-Schwarz, on at most $3n$ rows at a time, yield
$$
 \mathbb E\sum_{j\in A}|\Pr(j\in U\mid A,Z)-d|=o(n),\qquad
 \mathbb E\sum_{j\in A}|\Pr(j\in U\mid A,B,Z)-b\mathbf1_{j\notin B}|=o(n).
$$
Averaging the second over $B$ and using $d=b(1-d)$ gives
$$
 \mathbb E\sum_{j\in A}|\Pr(j\in B\mid A,Z)-d|=o(n). \tag{1}
$$

## Removing bit correlations without bounding the ambient dimension

Let $X_1,\ldots,X_s$ be a fixed number of random columns, each of size at most $3n$, whose total correlation
$$
 \mathcal T=\sum_{i=1}^s H(X_i)-H(X_1,\ldots,X_s)
$$
is $o(n)$. There exists a transcript $Z$ with $H(Z)=o(n)$ such that for each distinct pair $X,Y$ of indices, writing $X_j,Y_j$ for their membership indicators,
$$
 \mathbb E\sum_j |\operatorname{Cov}(X_j,Y_j\mid Z)|=o(n). \tag{2}
$$

Start with an empty transcript. If for some pair the left side exceeds $\eta n$ with $0<\eta<1$, put $\sigma_j(Z)$ equal to the sign of the conditional covariance (choose $+1$ at zero). Use independent uniform signs $r_j$, independent of the columns and transcript, to form
$$
 V=n^{-1/2}\sum_j r_j X_j,\qquad W=n^{-1/2}\sum_j r_j\sigma_j(Z)Y_j.
$$
The mean of $\operatorname{Cov}(V,W\mid Z,r)$ exceeds $\eta$ by averaging the signs. The second moments are at most $3$ and fourth moments at most $27$ under this averaging, by expanding the sums for fixed columns and transcript. Clip both projections to $[-K,K]$ with $K=36/\eta$. This reduces the average covariance by at most $18/K$ by conditional Cauchy-Schwarz and averaging, since each clipping error has second moment at most $27/K^2$. Fix signs attaining mean conditional covariance at least $\eta/2$ after clipping.

Generate signs $S,T$ with the respective clipped projections divided by $K$ as conditional means, using independent private randomness. Then $S$ depends only on $X,Z$ and $T$ only on $Y,Z$, apart from that randomness. We have $\mathbb E\operatorname{Cov}(S,T\mid Z)\ge\eta/(2K^2)$. Pinsker applied to the bounded test $ST$ and Jensen give $I(S;T\mid Z)\ge\eta^2/(8K^4)$.

Append only $S$ to the transcript. The decrease in conditional total correlation is
$$
 \sum_i I(S;X_i\mid Z)-I(S;X_1,\ldots,X_s\mid Z)
 \ge I(S;Y\mid Z)\ge I(S;T\mid Z),
$$
since the subtracted term is $I(S;X\mid Z)$. Nonnegativity of conditional total correlation gives $O(\mathcal T\eta^{-6})$ bits before termination. Take $\eta=((1+\mathcal T)/n)^{1/7}$, which tends to zero and makes this number $o(n)$. This proves (2). No row index is charged to the transcript, since the signs at each step are fixed in advance for the current law.

## Selecting a path and controlling all its pairs

On the diagonal sequence, start from $A_0\in\mathcal G_3$. At step $i=1,2,3$ take a fresh query of the specified law in $A_{i-1}$ and response $A_i\in\mathcal G_{3-i}$. Each new column conditional on the previous columns has entropy $Ln+o(n)$ and each individual entropy is at most $Ln+o(n)$. Thus the total correlation is $o(n)$. Use (2) on the four columns and set $p_{ij}=\Pr(j\in A_i\mid Z)$.

Conditioning the bit differences of (1) on $Z$ and averaging over $A_{i-1}$ gives
$$
 \mathbb E\sum_j |\Pr(j\in A_{i-1}\cap A_i\mid Z)-d p_{i-1,j}|=o(n).
$$
By (2),
$$
 \mathbb E\sum_j p_{i-1,j}|p_{ij}-d|=o(n).
$$
This propagates to
$$
 \mathbb E\sum_j p_{hj}|p_{ij}-d|=o(n)\qquad (0\le h<i\le 3), \tag{3}
$$
by induction on the gap. Indeed $d p_{hj}\le p_{i-1,j}+p_{hj}|p_{i-1,j}-d|$, and the second term sums to $o(n)$ in expectation. Two consequences will be important. First, for $1\le h<i\le3$,
$$
 \mathbb E\sum_j p_{hj}p_{ij}=d\mathbb E|A_h|+o(n)=n+o(n). \tag{4}
$$
Second, set $e=(d+1/3)/2$ and $S=\{j:p_{3j}\ge e\}$, a set determined by $Z$. Since $1/3<e<d$,
$$
 |S|\le(a+o(1))n/e,\qquad
 \mathbb E\sum_{j\notin S}p_{hj}=o(n)\quad(h=0,1,2). \tag{5}
$$
The size bound uses only the upper bound on the last column. It need not be an input.

## The linear part of one response

For a fixed step, let $A,U,B$ denote its input, query and response. Given $A,Z$ put $m=|A|$, identify its coordinates in a fixed order and let $X$ be the vector of all membership indicators of $B$. Write $X_A$ for its restriction to $A$. All expectations of matrix norms below include the random $A,Z$ whenever these have not been fixed. Denote the nuclear norm (sum of singular values) by $\|\cdot\|_*$ and the Frobenius norm by $\|\cdot\|_F$. We use $\|D^TE\|_*\le\|D\|_F\|E\|_F$, obtained from the singular value decomposition and Cauchy-Schwarz, and $\|D\|_*\le\sqrt{\operatorname{rank}D}\,\|D\|_F$.

Couple the query $U$ on $A$ to a vector $W$ of independent Bernoulli bits of mean $d$, given $A,Z$, with $\mathbb E\|U-W\|_2^2=o(n)$. This uses the conditional divergence estimates preceding (1). Generate successive query bits and product bits by thresholding the same fresh uniform variable for each coordinate at the two conditional probabilities. Conditional on $A,Z$, the expected number of disagreements is bounded by the square root of $m/2$ times the square root of the corresponding divergence, by Pinsker, Cauchy-Schwarz and the chain rule. Average using $m\le3n$. By the same argument conditional on $A,B,Z$ one can couple $U$ to a vector $V$ of independent bits of mean $b$ on $A\setminus B$ and zero on $A\cap B$, with $\mathbb E\|U-V\|_2^2=o(n)$. Keep the original joint law of $A,B,U,Z$. Use the first coupling kernel for $W$ given $U,A,Z$, and the second for $V$ given $U,A,B,Z$, with independent extra randomness. Neither construction requires $W$ independent of $B$. In particular $\mathbb E\|W-V\|_2^2=o(n)$.

All covariances in this section are conditional on $A,Z$. Two matrices are called close here if the expected nuclear norm of their difference is $o(n)$. Replacing $W$ by $V$ in either argument of a covariance with $W,V$ or $X_A$ changes it to a close matrix. Indeed a conditional cross covariance of vector variables $D,E$ has nuclear norm at most
$$
 \sqrt{\mathbb E(\|D\|_2^2\mid A,Z)\mathbb E(\|E\|_2^2\mid A,Z)}
$$
by centering, the rank-one norm formula and Cauchy-Schwarz. Use $D=W-V$ and average. Consequently $\operatorname{Cov}(V)$ is close to $d(1-d)I_m$. But
$$
 \operatorname{Cov}(V)=b(1-b)\operatorname{diag}(1-\mathbb E[X_A\mid A,Z])+b^2\operatorname{Cov}(X_A).
$$
By (1) the diagonal in this expression is close to $(1-d)I_m$. Since $d=b(1-d)$, we conclude that $\operatorname{Cov}(X_A)$ is close to $d(1-d)I_m$. Also
$$
 \operatorname{Cov}(X_A,W)\text{ is close to }
 \operatorname{Cov}(X_A,V)=-b\operatorname{Cov}(X_A).
$$

Now extend $W$ to a standard Gaussian vector $G$ on these $m$ coordinates by sampling independent standard normals conditioned on whether they are at most the quantile $t$ of probability $d$, as specified by their bits. This uses fresh randomness given $W,A,Z$. Thus $G$ is standard Gaussian conditional on $A,Z$ and $W_j=\mathbf1_{G_j\le t}$. With $\varphi$ the standard normal density, integration gives
$$
 \mathbb E[G\mid W,A,Z]=-\frac{\varphi(t)}{d(1-d)}(W-d\mathbf1).
$$
The matrix of linear coefficients of the response is
$$
 M=\mathbb E[XG^T\mid A,Z].
$$
Let $P_A$ denote the restriction matrix to the ordered rows in $A$. We have shown
$$
 \mathbb E\|P_A M-\gamma I_m\|_*=o(n),\qquad
 \gamma=b\varphi(t)>0. \tag{6}
$$
For each row $j$, the sum of squares along that row of $M$ is at most $\Pr(j\in B\mid A,Z)$ by orthogonality of the Gaussian coordinates. In particular $\|M\|_F^2\le3n$.

## Comparing the three linear parts

Given $Z$, draw three inputs $D_i$ independently with respective conditional laws $\mathcal L(A_{i-1}\mid Z)$, $1\le i\le3$. For each use the kernel just constructed for that step conditional on $A_{i-1}=D_i,Z$. Write $m_i=|D_i|$, $X_i$ for the response vector, $G_i$ for its Gaussian input and $M_i$ for the corresponding linear coefficient matrix, a function of $D_i,Z$. With independent Gaussians and responses the expected overlap of any two responses is $n+o(n)$ by (4), since their conditional means given $Z$ are $p_h,p_i$. This resampling avoids any assumption of independence along the original path.

We claim
$$
 \mathbb E\|M_h^TM_i\|_*=o(n)\qquad(1\le h<i\le3). \tag{7}
$$
Condition on $Z$ and the three inputs. Take a singular value decomposition $M_h^TM_i=U\Lambda V^T$ with square orthogonal matrices $U,V$ and rectangular diagonal $\Lambda$. For fixed $0<r<1$, give the standard Gaussian vectors $U^TG_h,V^TG_i$ correlation $-r$ in each matching coordinate, all different coordinate pairs and leftover coordinates independent. Sample the two responses independently conditional on their respective Gaussian inputs by the same kernels as before. The separate laws are unchanged.

Under this coupling the conditional expected overlap equals its value for independent Gaussians minus
$r\|M_h^TM_i\|_*$, up to an error of absolute value at most $3r^2n$. Indeed expand each conditional response mean as a function of the rotated Gaussian vector in products of normalized Hermite polynomials. A product indexed by a multi-index of total degree $k$ has expectation against the counterpart in the second vector equal to $(-r)^k$ when the indices agree after padding by zeros, and zero otherwise. The constant term gives the independent value and the linear term is $-r$ times the sum of the matching diagonal entries of $U^TM_h^TM_i V$. Cauchy-Schwarz bounds the higher degrees by $r^2$ times the product of the two vector $L^2$ norms, each at most $\sqrt{3n}$ since each response has size at most $3n$.

For completeness the Hermite identity follows by expanding $\exp(tx-t^2/2)$ in powers of $t$ and multiplying two such generating functions. For standard normal variables of correlation $s$ their expected product is $\exp(stu)$ with parameters $t,u$. More precisely, $\exp(tx-t^2/2)=\sum_k \operatorname{He}_k(x)t^k/k!$ and the orthonormal polynomials are $\operatorname{He}_k/\sqrt{k!}$. Products over the independent coordinates give the multivariate identity. Polynomials are dense in Gaussian $L^2$, since for a function orthogonal to them its integral against $\exp(z\cdot x)$ with Gaussian weight is entire in the complex vector $z$ by Cauchy-Schwarz and has zero Taylor series. At purely imaginary $z$ uniqueness of Fourier transforms forces the function to vanish almost everywhere.

Every possible pair of responses still meets on at least $(1-o(1))n$ rows. Averaging the comparison gives $r\mathbb E\|M_h^TM_i\|_*\le 3r^2n+o(n)$ by (4). First let $n\to\infty$ at fixed $r$, then $r\downarrow0$, to obtain (7).

## Counting dimensions

Let $H_i$ be $M_i$ with rows off $S$ set to zero. The rows outside $S$ have expected total squared norm $o(n)$ for $i=1,2$, by (5) and the one-row bound after (6). Thus (7) also holds for $H_h^TH_i$ since $h\le2$, by the Frobenius product inequality. For all three $i$ we also have
$$
 \mathbb E\|P_{D_i}H_i-\gamma I_{m_i}\|_*=o(n). \tag{8}
$$
Indeed $\mathbb E|D_i\setminus S|=o(n)$ by (5). In applying (6) the removed rows cost at most $\gamma|D_i\setminus S|$ on the scalar identity and zeroing rows cannot increase the error norm.

Concatenate $H=[H_1\ H_2\ H_3]$ and let $Q$ be the orthogonal projection onto its kernel. Since only $|S|$ rows can be nonzero,
$$
 \operatorname{rank} Q\ge \sum_i m_i-|S|
 \ge (3a-a/e-o(1))n,
$$
a positive linear lower bound. Let $J=\operatorname{diag}(H_1,H_2,H_3)$ be the rectangular block diagonal matrix. The difference $J^TJ-H^TH$ consists of off-diagonal blocks of expected nuclear norm $o(n)$ by (7) for the restricted matrices, so
$$
 \mathbb E\|JQ\|_F^2=\mathbb E\operatorname{tr}\big(Q(J^TJ-H^TH)Q\big)=o(n).
$$
As $JQ$ has at most $9n$ columns, $\mathbb E\|JQ\|_*=o(n)$. Restrict its rows by the block diagonal matrix of the three $P_{D_i}$. By (8), the resulting matrix differs from $\gamma Q$ by expected nuclear norm $o(n)$. This contradicts $\|\gamma Q\|_*=\gamma\operatorname{rank}Q$ and proves the three-step result.


**Scope and assistance.** The conclusion concerns transitions between small columns. The process may move to larger ones, as illustrated in [the two-block construction](mixed.md). The argument gives no new order of growth for the tournament problem. OpenAI Codex (GPT-6) developed this proof under the submitter’s direction.
