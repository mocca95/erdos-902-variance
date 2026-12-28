# Sharp exponential rates for pattern moments and the central layer

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

The weighted comparison of [interpolation.md](interpolation.md) and the examples in [cores.md](cores.md) give the entire rate function, including the regime past the critical length. One consequence concerns patterns with exactly $s$ losses at the full list length. No lower bound for the minimum tournament order is claimed.

## The sharp rate function

Let $q,\mu$ be finite probability laws on rows and targets. Let $a_y=\mu(O_y)=1/2+o(1)$ uniformly, where $O_y$ is the winning set of row $y$, and let $Q_y=\mu(\cdot\mid O_y)$. Suppose for each row there is a probability law $P_y$ on lists of length $t$ satisfying
$$
 P_y\le K_1 Q_y^{\otimes t},\qquad \mathbb E_q P_y\le K_2\mu^{\otimes t},\qquad \ln(K_1K_2)=o(t).
$$
For $h$ independent targets $x$ of law $\mu$, the rows of law $q$ have a distribution $P_x(\sigma)$ of win and nonwin patterns. Put $L=\ln 2$ and
$$
 D_r(h)=\frac1{r-1}\ln\mathbb E_{x,\sigma}(2^h P_x(\sigma))^r,\qquad
 D_1(h)=hL-\mathbb E_x H(P_x),
$$
where the sign word in the expectation is uniform. For $r>1$ set
$$
 W(p)=2p\ln(2p),\qquad C_r(p)=2^{r-1}(p^r+(1-p)^r),\qquad C_1^*(p)=L-H(p),
$$
where $H(p)$ is binary entropy in nats. At $p=0$ use $W(0)=0$. Write $\mathcal P$ for laws $\pi$ on $[0,1]$ of mean $1/2$. For $r>1$, define
$$
 \Phi_r(\gamma)=\max_{\pi\in\mathcal P}\left\{\frac{\gamma}{r-1}\ln\mathbb E_\pi C_r(p)-\mathbb E_\pi W(p)\right\}.                 \tag{1}
$$
At $r=1$ replace the first term by $\gamma\mathbb E_\pi C_1^*(p)$.

**Theorem.** For $h/t\to\gamma\in[0,1]$, $h\le t$, and fixed $1\le r<\infty$,
$$
 \limsup D_r(h)/t\le \Phi_r(\gamma).
$$
The bound is optimal for the rectangular model even with exactly balanced rows, uniform $q,\mu$ and $K_1,K_2\to1$. For $1\le r\le2$ it is enough in (1) to take a two-point law on $\{p,1\}$ with mass $1/(2(1-p))$ at $p$, for $0\le p\le1/2$. In this range the formula involves only a maximum over a compact real interval.

For $r=1,2$ the maxima simplify to
$$
 \begin{aligned}
 \Phi_1(\gamma)&=(\gamma-1)L+\max_{0\le p\le1/2}
 \left(\tfrac\gamma2\ln(1-p)-(1-\tfrac\gamma2)\frac{p\ln p}{1-p}\right),\\
 \Phi_2(\gamma)&=(\gamma-1)L+\max_{0\le p\le1/2}
 \left(\gamma\ln(1-p)-\frac{p\ln p}{1-p}\right).
 \end{aligned}
$$
In the respective cases put $d=(1-\gamma/2)^{-1}$ and $d=1+\gamma$. The derivative in parentheses has the sign of $-\ln p-d(1-p)$, decreasing for $0<p<1/2$. Thus the maximizing $p$ is $1/2$ for $d\le2L$, and otherwise the unique $p\in(0,1/2)$ satisfying $\ln p=-d(1-p)$. These are the two thresholds for a positive exponential rate. Uniform boundedness below the thresholds uses the [weighted comparison](interpolation.md). At the full length,
$$
 \Phi_1(1)=\tfrac12\Phi_2(1)=p_0+\tfrac12\ln(1-p_0)=:G,
 \qquad \ln p_0=-2(1-p_0),\quad 0<p_0<1/2.                        \tag{2}
$$
The [finite checks](ratescheck.py) certify $0.08961969527<G<0.08961969528$ and $0.60352748528<L-G<0.60352748529$ by rational bounds for logarithms. They separately check the finite central pair and part-count formulas by enumeration, and the erasure tilt by floating point comparisons.

### Upper bound

Take $r>1$, put $\lambda=r-1$, and fix $0<\alpha<1$. In the weighted comparison (2)–(3) of [interpolation.md](interpolation.md), use $f_y=\mathbf1_{O_y}/a_y$ and the signed observation erased with probability $1-\alpha$. On a non-erasure the reference law samples a target $x\sim\mu$ and an independent fair sign. The row law uses the actual sign at $x$. For arbitrary posterior row weights $v$, put $p(x)=\sum_y v_y\mathbf1_{O_y}(x)$ and $F=\sum_y v_y f_y$. The observation's mixture density has $r$-moment exactly
$$
 1-\alpha+\alpha\mathbb E_\mu C_r(p(x)).
$$
We have $F=2p+o(1)$ uniformly and $\mathbb E_\mu p=1/2+o(1)$. Choose the auxiliary exponent in that comparison arbitrarily large but fixed. As it increases, $\beta\uparrow1$ and $J_\beta(F)$ tends uniformly to $\mathbb E_\mu F\ln F$ since $F\in[0,3]$ and $\mathbb E_\mu F=1$. The density constants have subexponential cost for each fixed exponent. Therefore the comparison, first letting $t\to\infty$ and then the exponent tend to infinity, gives for $J\sim\operatorname{Bin}(t,\alpha)$
$$
 \limsup\frac1t\ln\mathbb E_J e^{\lambda D_r(J)}\le
 \max_{\pi\in\mathcal P}\left\{\ln(1-\alpha+\alpha\mathbb E_\pi C_r)-\lambda\mathbb E_\pi W\right\}.
$$
Here the law of $p(x)$ can be put in $\mathcal P$ by adding $o(1)$ mass at zero or one and rescaling. Retain the single term $J=h$, using Stirling's formula for its probability. On setting $z=\ln(\alpha/(1-\alpha))$ this gives
$$
 \limsup\lambda D_r(h)/t\le\inf_{z\in\mathbb R}\max_{\pi\in\mathcal P}
 \left\{\ln(1+e^z\mathbb E_\pi C_r)-\gamma z-H(\gamma)-\lambda\mathbb E_\pi W\right\}.
$$
The expression is convex in $z$ and concave in the two moments of $\pi$. Their feasible set is compact and convex, as seen by taking the convex hull of $(p,C_r(p),W(p))$ and slicing at first coordinate $1/2$. For $0<\gamma<1$ the minimizing $z$ at each moment pair is $\ln(\gamma/(1-\gamma))-\ln\mathbb E_\pi C_r$, uniformly bounded. Convex minimax on a compact interval containing all these minimizers permits interchanging the extrema, yielding (1). At $\gamma=0,1$ take $z\to-\infty,+\infty$ respectively, with uniform limits. Finally $D_1\le D_r$ by Jensen, and the formula for $\Phi_r$ converges uniformly in $\gamma$ to the stated one at $r=1$, by the uniform Taylor expansion of $C_r$ in $r$ at one.

### Why a single core size suffices for $1\le r\le2$

Let $\pi_*$ maximize (1). Differentiating on segments toward other feasible laws shows it maximizes the expectation of
$$
 f(p)=c C_r(p)-W(p),\qquad c=\frac\gamma{(r-1)\mathbb E_{\pi_*}C_r}.
$$
At $r=1$ take $f=\gamma C_1^*-W$. A supporting line to the concave envelope at $1/2$ majorizes $f$ and has equality on the support of $\pi_*$. For $1<r\le2$,
$$
 p f''(p)=c\,2^{r-1}r(r-1)\,[p^{r-1}+p(1-p)^{r-2}]-2.
$$
At $r=1$ this becomes $\gamma/(1-p)-2$. These expressions are increasing when $\gamma>0$ and negative at the left endpoint. Thus $f$ is strictly concave and then possibly strictly convex. The line can touch the concave portion at most once and cannot touch the interior of a strictly convex portion. The only other possible contact point is $1$. When $\gamma=0$ use strict concavity directly. This proves the claimed support assertion for the original optimizer. Substitution at $r=1,\gamma=1$ gives (2).

### Matching examples

It suffices by continuity to use a fixed rational law $\pi$ with finitely many rational points $p_i$ of rational positive masses $b_i$ and mean $1/2$. Indeed approximate by rational laws and correct the mean by adding a vanishing mass at zero or one and rescaling. Put $D=\sum_i b_i W(p_i)$. For $1\le r\le2$ the two-point laws above suffice, giving precisely the groups with a common core of wins in [cores.md](cores.md).

Let $N\asymp t^4$ be divisible by the denominators so that $b_i N$ and $p_i b_iN$ are integral. For each of $m=\lceil e^{tD+t^{3/4}}\rceil$ groups take an independent uniform ordered partition of $[N]$ into parts of sizes $b_i N$. The rows of this group are all half-sets containing exactly $p_i b_iN$ wins in part $i$. Index each row by the pair of its group and its winning set, allowing repetitions of the same winning set in different groups. Use uniform rows and targets. Condition $Q_y^{\otimes t}$ on distinct targets and on each part count $n_i$ satisfying $|n_i-2b_ip_i t|\le t^{2/3}$. This has probability $1-o(1)$ uniformly, by the binomial tail and the union bound for repetitions, so $K_1=1+o(1)$.

For fixed distinct targets let $B_g$ denote the density of the conditioned mixture within group $g$. It is zero past the cutoffs. Otherwise it is at most
$$
 K_1\prod_i (2p_i)^{n_i}\le R_t:=\exp(tD+O_\pi(t^{2/3})).
$$
The first bound follows by sampling wins without replacement. A nonzero contribution must have $n_i=0$ if $p_i=0$. The mean over the random partition is at most $K_1$, since the unconditional half-set is uniform. A multiplicative Chernoff bound on $B_g/R_t\in[0,1]$ shows the probability the group average exceeds $K_1+t^{-1/4}$ is at most $\exp(-\Omega(t^{-1/2}m/R_t))$, enough to sum over $N^t$ lists. Repeated targets have density zero. This yields $K_2=1+o(1)$ for some fixed partitions.

Within one group the sign probabilities are $p_i$ on part $i$. On distinct target lists the likelihood ratio of the actual signs to independent Bernoulli bits with those respective probabilities is $1+O_\pi(t^2/N)$ uniformly on their common support, by the falling-factorial formula. Thus for $r>1$
$$
 \mathbb E_{x,\sigma}(2^h P_{x,g}(\sigma))^r\ge(1-o(1))\,\left[\sum_i b_i C_r(p_i)\right]^h.
$$
Indeed in the independent-bit calculation, after averaging the signs the factor on each target is $C_r(p_i)$ in part $i$. Weighting by these factors independently gives a target law with largest atom $O_r(1/N)$, so restricting to distinct lists costs $o(1)$ in relative terms. The inequality $(\sum_g z_g)^r\ge\sum_g z_g^r$ for nonnegative terms gives the full lower bound after multiplying by $m^{1-r}$. At $r=1$ use $H(P_x)\le\ln m+\mathbb E_g H(P_{x,g})$ and subadditivity over positions. This gives the same formula with $C_1^*$ as in (1). Approximation by rational laws and a diagonal choice finish the proof.

## Patterns with exactly $s$ losses at the full list length

Let $T$ be an $S_n$ tournament and let $B$ be any level-$j$ transversal, a set of $bn2^j$ rows meeting the common predecessor set of every $j$ targets, with $j\asymp n$, $j\le n$, $b\le n$. Let $\mu$ be a law on the targets such that $\mu(O_x)\le(1+C/n)/2$ for all rows, with $C\ge0$ fixed. One can always take $C=0$ by minimax for the skew sign matrix. At record lows of $f(n)/(n^u2^n)$ for fixed $u>2$ and $M=f(n)$, uniform targets work with $C=u$ by the degree bound in [product.md](product.md). Let
$$
 s\to\infty,\qquad 2s\le j,\qquad \ln(2b)=o(s).
$$
Draw all $j$ targets independently from $\mu$. A loss mask is a set of positions where the row loses, with wins required everywhere else. A row equal to any target is discarded.

**Theorem.** With probability tending to one at least
$$
 \binom js\exp\big(-(2G+o(1))s\big)                              \tag{3}
$$
different masks of size exactly $s$ occur on at least $e^{-C}n/16$ rows each. Here $G=0.089619695\ldots$ is given by (2). In particular at $j=n$, $s=\lfloor n/2\rfloor$, $B=V$, $M\le n^22^n$, this gives $\exp((0.60352748\ldots-o(1))n)$ such masks. At the records the uniform list is distinct with high probability. The minimax sampling statement allows repetitions.

### Weights on the surviving rows

Set $t=2s$. Choose an independent uniform $t$-set $A$ of positions. Expose the other $j-t$ targets and let $R$ be the rows of $B$ beating them all. For every $t-1$ further targets, including repeats, more than $n$ rows of $R$ beat them all. Otherwise we could append a player beating all such rows by $S_n$, contradicting the transversal property by padding. Also
$$
 \mathbb E |R|\le bn2^t e^C.
$$
Sample a fresh list of $t-1$ targets independently and choose a uniform common winner in $R$. Write $q_0$ for its law conditional on the exposed targets. Then
$$
 q_0(y)\le a_y^{t-1}/n\le 2^{1-t}e^C/n.
$$
Set $d_n=10\ln n/j$. The expected $q_0$-mass of rows with $2a_y<1-d_n$ is at most
$$
 n^{-1}\sum_{y\in B:\ 2a_y<1-d_n}a_y^{j-1}\le 2b(1-d_n)^{j-1}=o(1).
$$
Choose $v\to\infty$ with $v=o(t)$ and $\ln(2b)=o(v)$. With high probability $|R|\le e^v n2^t$ and the low-degree rows have mass $o(1)$. Discard these rows and rows with $q_0(y)<e^{-2v}/(n2^t)$, then normalize to a probability law $q$. On the retained rows
$$
 |2a_y-1|=O_C(\ln n/n)=o(t^{-1/2}),\qquad q(y)\le 4e^C/(n2^t).
$$
Use the conditional list law given this winner and append one draw from $Q_y$ to obtain $P_y$. The conditional density for the initial $t-1$ draws relative to $Q_y^{\otimes(t-1)}$ is at most $a_y^{t-1}/(nq_0(y))\le 2e^{C+2v}$. Before appending the last draw the mixture density relative to $\mu^{\otimes(t-1)}$ is at most $1+o(1)$ by the sampling rule. Appending costs at most $\max_y 1/a_y=2+o(1)$. Thus the hypotheses for (1) hold with $K_1\le2e^{C+2v}$ and $K_2\le4$, conditional on every such exposure.

### Concentration of the exact central mass

For independent target draws on $A$, let $P_x$ denote the pattern law under $q$. At first count a nonwin as a loss. We claim
$$
 \sum_{\sigma:\ |\sigma^-|=s}P_x(\sigma)=(1+o(1))\sqrt{2/(\pi t)}        \tag{4}
$$
with probability tending to one. For each row the probability of the central layer is $(1+o(1))\sqrt{2/(\pi t)}$, uniformly, by Stirling's formula and the degree bounds.

Here are details on pairs. Write $c_{yz}=Q_z(O_y)$ and $\epsilon=((1+\ln(K_1K_2)+\ln t)/t)^{1/4}$. For any fixed $y$ consider the event that the empirical proportion of targets beaten by $y$ differs from $a_y$ by more than $\epsilon$. Its probability under $\mu^t$ is at most $2e^{-2t\epsilon^2}$. For any $z$ with $|c_{yz}-a_y|>2\epsilon$ the complement has probability at most $2e^{-2t\epsilon^2}$ under $Q_z^t$. Using the two density bounds shows that the $q$-mass of all such $z$ is at most $2(K_1+K_2)e^{-2t\epsilon^2}=o(t^{-1})$. On all other pairs the four joint bit probabilities on one draw are $1/4+o(1)$, uniformly.

For these pairs the probability of two central counts is $(1+o(1))2/(\pi t)$. Indeed let $Z$ be their two win indicators and $\phi(u)=\mathbb E\exp(iu\cdot(Z-(1/2,1/2)))$. Since every atom has mass at least $1/8$ for large $t$, expanding $1-|\phi|^2$ using two independent copies and just the differences $(1,0),(0,1)$ gives $|\phi(u)|\le e^{-c|u|^2}$ on $[-\pi,\pi]^2$ for an absolute $c>0$. Also $\phi(w/\sqrt t)^t\to e^{-|w|^2/8}$ by Taylor expansion, because the bias is $o(t^{-1/2})$ and the covariance tends to $I/4$. Fourier inversion and dominated convergence after rescaling give the asserted probability, uniformly by the same bounds. Thus the second moment of the central mass is $(1+o(1))2/(\pi t)$, proving (4).

### Counting masks

Fix $0<\epsilon'<L-G$. By (1) at $\gamma=1$, choose fixed $r>1$ sufficiently close to one that $D_r(t)\le(G+\epsilon'/2)t$ for large $t$. All bounds are uniform on the good exposures, by the explicit estimates or by taking a contradicting subsequence. The expected total mass in masks with $2^t P_x(\sigma)>e^{(G+\epsilon')t}$ is at most $e^{-(r-1)\epsilon't/2}$ by the $r$-moment. With high probability this mass is $o(t^{-1/2})$. Central masks with $2^t P_x(\sigma)<1/2$ have combined mass at most $2^{-t-1}\binom{t}{t/2}$. By (4), the remaining central masks have combined mass at least $c/\sqrt t$ for some absolute $c>0$. Each has mass at most $2^{-t} e^{(G+\epsilon')t}$ and occurs on at least $e^{-C}n/8$ rows by the atom bound. Discarding all rows equal to an original target removes at most $j$ rows in total, so only $O_C(1)$ masks can drop below $e^{-C}n/16$. It follows that at least $\binom{2s}s\exp(-(2G+2\epsilon'+o(1))s)$ masks supported on $A$ occur with the required multiplicity, since the rows in $R$ beat all targets outside $A$.

The high probability statement is joint in the targets and $A$. By Markov's inequality, with high probability in the targets alone the conclusion holds for a proportion $1-o(1)$ of the choices of $A$. Each size-$s$ mask occurs in at most $\binom{j-s}s$ such choices. Double counting and then letting $\epsilon'$ tend slowly to zero yield (3).

The matching examples for (1) concern the entropy or higher moments in the rectangular model. They do not establish sharpness in (3), which counts masks in tournaments.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
