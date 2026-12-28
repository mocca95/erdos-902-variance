# Pattern moments from weighted sampling

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Write $L=\ln 2$, $b_*=2L-1$. We sharpen the [product bound](product.md) and determine how far two of its consequences extend for general systems of rows and targets. The critical fractions are $b_*=0.386294\ldots$ for the second moment and $b_*/L=0.557304\ldots$ for bounded expected entropy deficit. The [examples](endpoints.md) include the endpoints. Optimality here concerns rectangular systems under density bounds. The order of Schütte's function remains open.

## A comparison using one coordinate at a time

Let $q$ and $\mu$ be probability laws on finite sets of rows and targets. For each row $y$ let $f_y$ be a probability density relative to $\mu$, with $0\le f_y\le R$ for some $R>1$. Write $Q_y=f_y\mu$. Suppose there are measures of total mass one satisfying
$$
 P_y\le K_1 Q_y^{\otimes t},\qquad \mathbb E_q P_y\le K_2\mu^{\otimes t}.               \tag{1}
$$
Discard zero mass points of the reference spaces. Fix $p>1$, $r>1$ and put
$$
 \beta=\frac{(p-1)r}{pr-1},\qquad
 C=\frac{1+\beta(R-1)-R^\beta}{(1-\beta)(R-1)^2}.
$$
Thus $0<\beta<1$. As $p\to\infty$ at fixed $r$,
$$
 C\longrightarrow \frac{R\ln R-R+1}{(R-1)^2}.
$$

Put $J_\beta(F)=(1-\int F^\beta\,d\mu)/(1-\beta)$ for any probability density $F$.

Let $b_y$ be probability densities on a second finite reference space of law $\nu$. Suppose for every probability distribution $\pi$ on rows, with $F=\mathbb E_\pi f_y$, we have
$$
 \int(\mathbb E_\pi b_y)^r\,d\nu
 \le A\exp\left((r-1)J_\beta(F)\right).                                    \tag{2}
$$
Then every real function $g$ on the rows satisfies
$$
 \boxed{\quad \int\left|\mathbb E_q g(y)\prod_{i=1}^t b_y(z_i)\right|^r\,d\nu^{\otimes t}
 \le A^t K_1^{r(p-1)}K_2^{r-1}\mathbb E_q|g|^r .\quad}                             \tag{3}
$$

To prove this, first fix $\pi$ and let $m_y\ge0$ have mean one under $Q_y$. With $U=\mathbb E_\pi f_y m_y^p$, Hölder twice gives
$$
 1=\int\mathbb E_\pi f_y m_y\,d\mu
 \le\int U^{1/p}F^{(p-1)/p}\,d\mu
 \le\left(\int U^r\,d\mu\right)^{1/(pr)}
     \left(\int F^\beta\,d\mu\right)^{(pr-1)/(pr)}.
$$
For $0\le v\le R$ the Taylor remainder gives
$$
 1+\beta(v-1)-v^\beta\ge(1-\beta)C(v-1)^2.
$$
Indeed, the ratio to $(v-1)^2$ is the integral of $\beta(1-\beta)(1-s)(1+s(v-1))^{\beta-2}$ over $0\le s\le1$, decreasing in $v$, with the endpoints given by continuity. Since $\int F\,d\mu=1$, the inequality $-\ln z\ge1-z$ yields
$$
 \int U^r\,d\mu\ge\left(\int F^\beta\,d\mu\right)^{-(pr-1)}
 \ge \exp\big((r-1)J_\beta(F)\big)\ge \exp\left((r-1)C\int(F-1)^2\,d\mu\right).                                      \tag{4}
$$

It suffices to take $g\ge0$ by the triangle inequality. Let $d_{y,i}$ be the density of the first $i$ coordinates of $P_y$ relative to $Q_y^{\otimes i}$, with $d_{y,0}=1$. Take the density zero outside its reference support. Form
$$
 H_i=\mathbb E_q g(y)d_{y,i}(x_1,\ldots,x_i)^p
          \prod_{j\le i} f_y(x_j)\prod_{j>i} b_y(z_j).
$$
Use the product reference law with $i$ coordinates of law $\mu$ and $t-i$ of law $\nu$. Then $\int H_{i-1}^r\le A\int H_i^r$. Indeed, fix all coordinates except $i$. Use weights
$$
 q(y)g(y)d_{y,i-1}^p\prod_{j<i}f_y(x_j)\prod_{j>i}b_y(z_j)
$$
and divide by their sum to get $\pi$. On positive weights the function $m_y=d_{y,i}/d_{y,i-1}$ of $x_i$ has mean one under $Q_y$, by consistency of the marginals. Zero weights contribute nothing on either side almost surely. When all weights vanish there is nothing to prove. Otherwise apply (2) and (4) and restore the common factor.

Finally write $\ell_y=dP_y/d\mu^{\otimes t}$. We have $H_t\le K_1^{p-1}\mathbb E_q g\ell_y$ by (1). By Hölder,
$$
 (\mathbb E_q g\ell_y)^r\le K_2^{r-1}\mathbb E_q g^r\ell_y .
$$
Integration and the $t$ comparisons prove (3).

## The operator estimate

Put $u_y=f_y-1$, $\nu=\mu$, $b_y=1+\theta u_y$ for $0\le\theta\le1$. For $r=2$, the left side in (2) equals $1+\theta^2 V$, where $V=\int(F-1)^2\,d\mu$. Thus for $\theta^2\le C$ we can take $A=1$. Expanding (3) by orthogonality gives
$$
 \sum_{j=0}^t\binom tj\theta^{2j}\|\mathbb E_q g(y)u_y^{\otimes j}\|_2^2
 \le K_1^{2(p-1)}K_2\mathbb E_q g^2.                                               \tag{5}
$$
In the setting of [the product note](product.md), $f_y=\mathbf1_{O_y}/a_y$, $a_y=\mu(O_y)$, so take $R=1/\min_y a_y$ when this is greater than one. If $a_y=1/2+o(1)$ uniformly, every fixed $\theta^2<b_*$ works for large $t$ with $p$ fixed sufficiently large. Under the hypotheses $K_1K_2=O(1)$ and $|2a_y-1|\le D/t$ of the earlier estimate, this extends (9) of that note to every fixed $\gamma<b_*$, by the very same sum over subsets with $\gamma<\theta^2$. Taking $p=3/2$ gives $\beta=1/2$ and $C=(1+\sqrt R)^{-2}$, recovering the earlier estimate with factor $K_1K_2$.

## How many patterns are frequent?

Assume now $f_y=\mathbf1_{O_y}/a_y$ and
$$
 |2a_y-1|\le\delta=o(1).
$$
Take $R=2/(1-\delta)$. Let $s_y(x)=2\mathbf1_{O_y}(x)-1$ and take $h$ independent targets of law $\mu$. Write $P_x(\sigma)$ for the probability of pattern $\sigma\in\{-1,1\}^h$ under $q$ at these targets and $Z_\sigma=2^h P_x(\sigma)$. Define for $1<r\le2$
$$
 D_r(h)=\frac{\ln\mathbb E_{x,\sigma}Z_\sigma^r}{r-1},
 \qquad \gamma_r=\frac{(r-1)b_*}{2^{r-1}-1} ,
$$
where the word in the expectation is uniform. At $r=1$ take the limits
$$
 D_1(h)=hL-\mathbb E_x H(P_x),\qquad \gamma_1=b_*/L.
$$
Here $H$ is entropy in nats. Jensen gives $D_1(h)\le D_r(h)$ by using $P_x$ for the word and averaging $Z_\sigma^{r-1}$.

**Theorem.** For fixed $1\le r\le2$, $\gamma<\gamma_r$ and $h\le\gamma t$,
$$
 D_r(h)\le O_{r,\gamma}(1+\ln(K_1K_2)+t\delta^2).                                   \tag{6}
$$
For $h=\lfloor\gamma_r t\rfloor$, if $\ln(K_1K_2)=O(1)$ and $\delta=O(1/t)$, then
$$
 D_r(h)=O_r(t^{1/3}) .                                                               \tag{7}
$$
In (7) the constants may also depend on the constants in the hypotheses. For these same hypotheses (5) at $\theta^2=b_*$ holds with a factor $\exp(O(t^{1/3}))$ times $\mathbb E_q g^2$ on the right.

To prove (6) take $1<r\le2$. The reference observation is an erasure with probability $1-\alpha$. Otherwise sample a target from $\mu$ and an independent fair sign. For the row observation keep the erasure law and target, but use the actual sign of the row. Its density $b_y$ is one on an erasure and $1+\sigma s_y(x)$ otherwise. Write $z=\mathbb E_\pi s_y$. Then
$$
 \int(\mathbb E_\pi b_y)^r\,d\nu
 \le 1+\alpha(2^{r-1}-1)\int z^2\,d\mu.                                             \tag{8}
$$
Indeed, the even coefficients after the constant in $((1+z)^r+(1-z)^r)/2$ are nonnegative and sum to $2^{r-1}-1$ by continuity at one. Also $|z-(F-1)|\le \delta F\le3\delta$ for large $t$, since $1+s_y=2a_y f_y$.

Choose $\gamma<\alpha<\gamma_r$ and then $p$ sufficiently large. For some fixed $\xi>0$, $\alpha(2^{r-1}-1)(1+\xi)<(r-1)C$ for large $t$. Use $\int z^2\le(1+\xi)V+9(1+1/\xi)\delta^2$ in (8). Thus (2) holds with $\ln A=O_{r,\gamma}(\delta^2)$.

In (3) with $g=1$, the left side is $\mathbb E_J\exp((r-1)D_r(J))$ with $J$ binomial of parameters $t,\alpha$. The expression inside is nondecreasing in $J$ by Jensen upon forgetting the last target and sign. Since $\Pr(J\ge h)\ge1/2$ for large $t$, we get (6). For $r=1$ choose $r'>1$ sufficiently close to one and use $D_1\le D_{r'}$.

## At the critical fraction

We retain a term that was dropped in (4). For $2\le R\le3$ and $1/2\le\beta<1$, there is an absolute $c_0>0$ such that
$$
 J_\beta(F)\ge CV+c_0 V^2.                                                          \tag{9}
$$
In the Taylor integral divided by $1-\beta$, the coefficient for $v\le1$ is at least $\beta/2$. This exceeds the coefficient at $v=R$ by an absolute positive amount, as seen by restricting the difference of the integrals to $1/2\le s\le3/4$. Also $|F-1|\le2$, so $V\le 2\int|F-1|=4\int(1-F)_+$. Thus $\int(1-F)_+^2\ge V^2/16$, proving (9).

Suppose $\delta=O(1/t)$. For the exponent used in (3) take $r'=r$ if $r>1$ and $r'=1+t^{-1/3}$ if $r=1$. Put $\lambda=r'-1$ and $p=1+\lambda t^{1/3}$. Now $1-\beta=\lambda/(pr'-1)=O(t^{-1/3})$, so $C=b_*+O(t^{-1/3})$ by Taylor expansion of $R^\beta$. Use $\alpha=\gamma_r$ in (8) with exponent $r'$. Then $\alpha(2^\lambda-1)/\lambda=b_*+O(t^{-1/3})$. Using $\int z^2\le V+O(1/t)$ gives
$$
 \frac1\lambda\ln\int(\mathbb E_\pi b_y)^{r'}\,d\nu-J_\beta(F)
 \le O(t^{-1/3})V-c_0V^2+O(1/t)
 \le O(t^{-2/3}).
$$
Thus $\ln A=O(\lambda t^{-2/3})$ suffices. For $h=\lfloor\alpha t\rfloor$ the probability $\Pr(J\ge h)$ is bounded below by a positive constant by the binomial central limit theorem. Taking logs in (3) and dividing by $\lambda$ gives (7), since $1/\lambda=O_r(t^{1/3})$ and $(p-1)/\lambda=t^{1/3}$. The case $r=1$ again uses $D_1\le D_{r'}$. For the operator take $r=2$, $\theta^2=b_*$ and use $1+b_*V$ in place of (8), with the same calculation.

## Consequences for tournaments

For any tournament with $S_n$ and $M\le n^2 2^n$, use the [construction with a minimax law](product.md#tournaments) on targets, $t=n-1$ and the uniform law on the retained rows $G$, where $|G|\ge(n+1)2^{n-2}$. There $\delta=O(\ln n/n)$ and $\ln(K_1K_2)=O(\ln n)$. For any fixed $\gamma<b_*/L$ choose $r>1$ with $\gamma<\gamma_r$. At $h\le\gamma(n-1)$, (6) and Markov give, with probability tending to one over the targets,
$$
 2^{-h}\sum_\sigma Z_\sigma^r\le n^{O_\gamma(1)}.
$$
The words with $Z_\sigma\ge3/4$ have total $P_x$-mass at least $1/4$. Hölder now gives at least $2^h/n^{O_\gamma(1)}$ such words. Removing the targets from the rows loses at most $h$ witnesses per word, leaving at least $|G|2^{-h}/2$ players per word, each with the specified strict orientations.

At record lows of $f(n)/(n^u2^n)$ for fixed $u>2$ the same conclusion holds for **uniform** targets with $h\le\gamma n$. Use $t=\lfloor\alpha n\rfloor$ with $\gamma/\gamma_r<\alpha<1$ in the record construction of the product note. Then $|G|\gg_{u,\alpha}M$, and the expectation of the displayed moment is bounded. In this case the polynomial on the right, and the corresponding loss in word count, may be replaced by any function tending to infinity, up to a constant factor.

The hypotheses cover a positive fraction of the full length. The argument does not guarantee every pattern at those lengths, nor does it produce a dominating set of $n$ players.

## Finite checks

Run `make interpolation` for [the rational checks](transfercheck.py) and [the expected output](transfercheck.txt). At $p=r=2$ these check the steps on ten systems with the densities of (5), and on three systems with erasures. The monotonicity check concerns nonnegative weights. The signed control shows that an intermediate step can fail for a signed $g$. The bound (3) for general $g$ uses the triangle inequality before the comparison. The computations do not prove the asymptotic claims.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
