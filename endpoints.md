# Examples at the critical pattern lengths

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

We use the [group construction](cores.md) with a moving cutoff to match [the moment bounds](interpolation.md). Write $L=\ln 2$, $b_*=2L-1$. As there, for an independent list of $h$ targets let $Z_\sigma$ be $2^h$ times the probability of word $\sigma$ under the row law. Let
$$
 \gamma_r=\frac{(r-1)b_*}{2^{r-1}-1}\quad(1<r\le2),\qquad \gamma_1=b_*/L.
$$

**Theorem.** For all sufficiently large $t$ there are rectangular examples with uniform row and target laws, all rows winning on exactly half the targets and both constants in (1) of the interpolation note bounded by absolute constants, with the following properties.

* For any fixed $1\le r\le2$ and $h=\lfloor\gamma_r t\rfloor$, the quantity $D_r(h)$ of that note can be at least $\Omega(t^{1/3})$. At $r=2$ the same lower bound holds for the logarithm of $\mathbb E_x Z_\sigma^2$ for every fixed word. The logarithm of the left side in (5) there can be $\Omega(t^{1/3})$ at $g=1$, $\theta^2=b_*$.
* For any fixed $\gamma_r<\gamma\le1$ at $h=\lfloor\gamma t\rfloor$, one can have $D_r(h)\ge\Omega(t)$. For $\gamma>\gamma_1$ and any fixed $\tau>0$, one can have at most $2^h e^{-\Omega(t)}$ words with $Z_\sigma\ge\tau$ on every list.

The systems may depend on the fixed parameters. These are sharpness results for the sampling inequalities alone. The rows and targets are separate sets and there is no skew symmetry. In fact every list of $t$ targets is covered by some row, since its union with a core fits inside a half-set. The measures $P_y$ may nevertheless assign probability zero to that list.

## The sampling laws

Write $a$ for the fraction of targets in a group core, unrelated to the row winning probabilities, which are all $1/2$. For the endpoint take $a$ near $c t^{-1/3}$ for a sufficiently small fixed $c>0$. Above the endpoint take $a$ near a sufficiently small positive constant. Use $N=2t^4$ targets and round $a$ to the nearest multiple of $1/N$. Put
$$
 D=2aL+(1-2a)\ln\frac{1-2a}{1-a}=b_*a+O(a^2),
 \qquad m=\left\lceil\exp\left(tD-\frac L2\sqrt{at}\right)\right\rceil .
$$
Choose $m$ independent uniform cores $A_g$ of size $aN$. A uniform row chooses a uniform group $g$ and a uniform winning set $O$ of size $N/2$ containing $A_g$. Each pair $(g,O)$ is one row. The target law $\mu$ is uniform. Given a row let $P_y$ be $t$ independent draws from the uniform law $Q_y$ on $O$, conditioned on distinct entries and at most
$$
 2at-\sqrt{at}
$$
entries in the core. The repetition probability is $O(t^2/N)$. Before conditioning the core count is binomial of parameters $t,2a$ with variance tending to infinity. By the central limit theorem the conditioning event has probability bounded below by an absolute positive constant for large $t$, uniformly in the two regimes with $a\le1/8$. Indeed the standardized cutoff stays between $-1$ and zero up to rounding. Take an absolute constant $K_1$ for the reciprocal probability.

For a fixed distinct $t$-tuple with $s$ entries in the core of group $g$, the density $B_g$ of the group average of $P_y$ relative to $\mu^{\otimes t}$ vanishes above the cutoff and otherwise satisfies
$$
 B_g\le K_1 2^s\left(\frac{1-2a}{1-a}\right)^{t-s}
 \le R_t:=K_1\exp(tD-L\sqrt{at}).
$$
The first step uses sampling the remaining wins without replacement as in [the earlier example](cores.md#bounding-the-mixture). The expectation over the core is $N^t/(N)_t\le2$ by symmetry on distinct tuples, with $(N)_t=N(N-1)\cdots(N-t+1)$. Applying the chord bound for the exponential to $B_g/R_t$ as in that example, the probability of the group average over $g$ exceeding four is at most $\exp(-(4L-2)m/R_t)$. This can be summed over $N^t$ tuples since $m/R_t\ge K_1^{-1}\exp((L/2)\sqrt{at})$. Thus $K_2=4$ works with probability tending to one. Repeated entries have zero density.

## Cost of a shared core

For a fixed list let $s_g$ count its positions in $A_g$, with repetitions. Within group $g$ at most $2^{h-s_g}$ words are possible. For $r>1$ and $\lambda=r-1$, convexity on this support, and keeping only the individual group terms in the power of a sum, give
$$
 \mathbb E_\sigma Z_\sigma^r\ge m^{-r}\sum_g 2^{\lambda s_g}.
$$
With independent targets $s_g$ is binomial of parameters $h,a$ for each fixed group. Therefore
$$
 D_r(h)\ge -\ln m+\frac h\lambda \ln(1+a(2^\lambda-1)).
$$
At $r=1$ the same conclusion holds with the last term replaced by $haL$, by taking limits for each finite system.

For $h=\lfloor\gamma_r t\rfloor$ the linear term in $at$ cancels. The lower bound becomes
$$
 \frac L2\sqrt{at}-O(ta^2+1).
$$
The constant in the error can be taken absolute for $1\le r\le2$, since $(2^\lambda-1)^2/\lambda$ is bounded. Taking $a$ near $ct^{-1/3}$ and then choosing $c$ sufficiently small gives the asserted lower bound of order $t^{1/3}$. Above the endpoint the linear coefficient is positive, giving a lower bound of order $t$ for sufficiently small fixed core fraction.

In the balanced case $\mathbb E_x Z_\sigma^2$ is the same for every word, by equality of the pair probabilities for a common win and a common loss. For the operator take two independent rows from the same group. Their mean $\rho=4\mu(O_y\cap O_z)-1$ is $a/(1-a)$ by [the group calculation](cores.md#each-fixed-word). For $g=1$ the left side in (5) of the interpolation note equals $\mathbb E_{y,z}(1+\theta^2\rho)^t$. Keeping the pairs with the same group and applying Jensen gives at $\theta^2=b_*$
$$
 m^{-1}\left(1+b_*\frac a{1-a}\right)^t .
$$
Its logarithm is at least $(L/2)\sqrt{at}-O(ta^2+1)$ as before.

## Frequent words above the entropy threshold

Take $\gamma>\gamma_1$. With a sufficiently small fixed core fraction and some fixed $\epsilon>0$ we have $\gamma(a-\epsilon)L>D$ with a fixed positive margin for all large $t$. For each distinct list of length $h=\lfloor\gamma t\rfloor$ the probability over one random core that $s_g<(a-\epsilon)h$ is at most $e^{-c_1t}$ for some $c_1>0$, by the hypergeometric lower tail bound. Choose $0<c_2<c_1$ small enough that $me^{-c_2t}$ grows exponentially in $t$. By independence the probability that more than a fraction $e^{-c_2t}$ of the groups violate the bound is at most $\exp(-\Omega(me^{-c_2t}))$, by the binomial tail bound. We may sum over all $N^h$ lists and impose this property together with the mixture bound.

The remaining groups together realize at most
$$
 m2^{h-(a-\epsilon)h}\le 2^h e^{-\Omega(t)}
$$
words. Outside this support all the mass comes from the exceptional groups, so at most $2^h e^{-c_2t}/\tau$ further words have $Z_\sigma\ge\tau$. For lists with repeats, extend their distinct targets to $h$ distinct targets. Every word on the original list is obtained by projecting and repeating positions of a word on the extension. The support size of the remaining groups cannot increase, and the same exceptional groups have unchanged total mass. This proves the final assertion.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
