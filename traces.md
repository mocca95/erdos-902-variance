# Distinct traces inside minimum transversals

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order $M\ge n$ has $S_n$ if every $n$ players have a common predecessor. Write $D(Y)$ for the players beating all of $Y$. A level-$j$ transversal is a set meeting every $D(Y)$ for $|Y|=j$, with targets allowed inside the transversal. Write $\tau_j$ for the least size. Every transversal contains an inclusion-minimal one. For a transversal $B$ and $k<j$, a trace $B\cap D(Y)$ with $|Y|=k$ is a level-$(j-k)$ transversal, by padding shorter lists.

We count traces of nearly minimum size and even inclusion-minimal transversals inside them. The estimates apply to actual tournaments. They leave the order of growth in Schütte's problem open.

## Statement

Fix $0<a<b<1$ and any sequence of positive integers $K=K(n)$ with $2^K\ln n=o(n)$, for example $K=\lfloor\log_2 n-2\log_2\ln n\rfloor$. Assume $S_n$ and $M\le n^2 2^n$. Put $L=\ln 2$, $c_*=2L-1=0.386294\ldots$.

Choose $u=u_n\to\infty$ with $u\le\ln n$ and $2^K u\ln n=o(n)$, put $d=u\ln n/n$ and set $\varepsilon=\sqrt{(K+2^K)d}=o(1)$. Except for $o(n)$ values of $j$ in $[an,bn]$, the following holds for **every** minimum level-$j$ transversal $B$ and simultaneously for $1\le k\le K$.

* There are at least $2^{(c_*-o(1))nk}$ distinct traces $H=B\cap D(Y)$ with $Y\subseteq V\setminus B$, $|Y|=k$, and $|H|\le(1+\varepsilon)|B|2^{-k}=(1+o(1))\tau_{j-k}$.
* Choose one inclusion-minimal level-$(j-k)$ transversal in each such trace, by any rule. At least $2^{(c_*-o(1))nk}$ different transversals can be obtained, even if the rule tries to minimize this number.

For **fixed** $k$ one may replace $c_*$ by any fixed constant smaller than
$$
 \max\left\{
 \frac1k\sum_{i=1}^k -\log_2(1-2^{-i}),\quad
 \sup_{0<\theta\le1}
 \min\!\left(1,\frac{c_*}{J(\theta)}\right)
 \frac{D(((1+\theta)/2)^k\Vert 2^{-k})}{kL}\right\},                         \tag{1}
$$
where $J(\theta)=\theta+(1-\theta)\ln(1-\theta)$ and $D(s\Vert p)$ is binary relative entropy in nats, with $0\ln 0=0$. The second expression is strictly greater than $c_*$ for each fixed $k$. The first gives one for $k=1$ and $(1+\log_2(4/3))/2$ for $k=2$. In base two the maximum possible logarithm of the number of traces is at most $(1+o(1))nk$ by counting target lists.

## Choosing the levels

We have $\tau_1\ge n+1$, since a smaller transversal would have a common predecessor which it misses as a target. For $i\ge2$,
$$
 2\tau_{i-1}+1\le\tau_i .
$$
Indeed, a vertex of minimum indegree in a minimum level-$i$ transversal has at most $(\tau_i-1)/2$ predecessors in it. These form a level-$(i-1)$ transversal. Set $\delta_i=1-2\tau_{i-1}/\tau_i$. Then
$$
 \sum_{i=2}^n\delta_i\le\ln\frac{\tau_n}{2^{n-1}\tau_1}\le\ln(2n).
$$
By summation, except at $o(n)$ levels in the stated interval,
$$
 \delta_j\le d,\qquad \sum_{i=j-K+1}^j\delta_i\le Kd.
$$
Fix such a level and $B$, and write $m=|B|$, $\mu$ for the uniform law on $B$. Thus
$$
 m\le M2^{j-n},\qquad (1-Kd)m2^{-k}\le\tau_{j-k}\le m2^{-k}.                \tag{2}
$$

## Drawing the targets

We first describe one step, also for use on smaller sets than $B$. Let $R\subseteq B$ be a level-$(j-l)$ transversal of size at most $m2^{-l}(1+C_0\ln n/n)^l$, where $0\le l<K$ and $C_0=10$ suffices. For each player $y$ let $O_y$ be the players it beats and $a_y=|O_y\cap R|/|R|$. All $a_y$ are at most
$$
 1-\tau_{j-l-1}/|R|=1/2+O(Kd)
$$
by (2), where the displayed equality uses also $|R|\ge \tau_{j-l}$. For $l=0$, $R=B$ and the sharper upper bound $(1+d)/2$ holds.

Take $t=n-1$ independent uniform samples in $R$ and choose a uniform common predecessor $y$. Even with repetitions there are at least $n+1$ choices. Indeed, if there were at most $n$, appending a common predecessor of all of them would leave none, contrary to $S_n$. Thus the resulting law $q_0$ satisfies
$$
 q_0(y)\le a_y^t/(n+1).
$$
Keep only players outside $B$ with $q_0(y)\ge 1/(2M)$ and renormalize to $q_R$. The mass retained is at least $1/2-o(1)$ since $m\le M2^{j-n}$ and $q_0(y)\le 2^{-n+o(n)}$. On this support,
$$
 2a_y\ge 1-C_0\ln n/n
$$
by $M\le n^2 2^n$ and the lower cutoff on $q_0$. Consequently $R\cap D(\{y\})$ obeys the required size bound at step $l+1$. The targets chosen at successive steps are distinct, since a previously chosen target loses to all of the current set.

For the next argument use $R=B$, $q=q_B$. Write $f_y=\mathbf1_{O_y}/a_y$ on $B$ and $P_y$ for the law of the samples conditional on the chosen predecessor $y$. Then
$$
 P_y\le K_1(f_y\mu)^{\otimes t},\qquad
 \mathbb E_q P_y\le K_2\mu^{\otimes t},\qquad
 \ln(K_1 K_2)=O(nd).                                                      \tag{3}
$$
In fact the first density bound is $a_y^t/((n+1)q_0(y))$, and the second is the reciprocal of the retained mass. Also $|2a_y-1|=O(d)$ uniformly.

## Observations of losses

For fixed $0<\theta\le1$, consider the following densities on $B$,
$$
 b_y=1-\theta+\theta\frac{\mathbf1_{B\setminus O_y}}{1-a_y}.
$$
With probability $\theta$ we sample a player beating $y$, and otherwise a uniform player of $B$. Draw $y\sim q$ and then independent samples from $b_y\mu$ given $y$. Write $P_h$ for the resulting law of the first $h$ samples. We claim
$$
 D(P_h\Vert\mu^{\otimes h})=O_{\theta,\gamma}(nd)
 \quad\text{for}\quad h\le\gamma n,\qquad
 0<\gamma<\min(1,c_*/J(\theta)).                                          \tag{4}
$$
Here and below $D$ applied to measures denotes relative entropy.

Use the [weighted comparison](interpolation.md), equations (1)–(4) there, with input (3). Erase the observation with probability $1-\alpha$ for fixed $\gamma<\alpha<\min(1,c_*/J(\theta))$, using the same erasure probability for the reference $\mu$. For an arbitrary mixture of the rows write $F$ and $g$ for the corresponding mixtures of $f_y$ and the unerased $b_y$. Then
$$
 g-1=-\theta(F-1)+O(d)
$$
pointwise by $|2a_y-1|=O(d)$. For $1<r<2$ let
$$
 J_r(x)=\frac{(1-x)^r-1+rx}{r-1}\qquad(0<x\le1).
$$
The Taylor remainder of $z^r$ at one divided by $(z-1)^2$ is decreasing for $z\ge0$, by the integral of the second derivative with weight $1-s$ at $1+s(z-1)$, with endpoints interpreted by continuity. Since $g\ge1-\theta$ and $\int g\,d\mu=1$,
$$
 \int g^r\,d\mu\le1+(r-1)\frac{J_r(\theta)}{\theta^2}\int(g-1)^2\,d\mu .
$$
Choose $r$ close enough to one, then a small $\xi>0$, so that $\alpha(1+\xi)J_r(\theta)<c_*$, using $J_r(\theta)\to J(\theta)$. The moment including erasures is at most
$$
 1+(r-1)\left[\alpha(1+\xi)J_r(\theta)\int(F-1)^2\,d\mu+O_{\theta,r,\xi}(d^2)\right].
$$
The coefficient $C$ in (4) of the weighted comparison, with density cap $\max_y 1/a_y=2+O(d)$, tends to $c_*$ as $n$ and the auxiliary exponent $p$ tend to infinity. Thus we can fix $p$ sufficiently large and apply (2)–(3) there with $\ln A=O(d^2)$ and row weight one. This bounds the $r$-moment of the mixture density for $t$ observations with erasures by $\exp(O(nd))$. The number of unerased observations is binomial with parameters $t,\alpha$, and their density moment is nondecreasing in the number by Jensen. With probability at least $1/2$ at least $h$ are unerased for large $n$. Therefore the $r$-moment for $P_h$ is at most $2\exp(O(nd))$, which implies (4) by Jensen.

## Conditional sampling and the size of the trace

Fix $0<\beta<\gamma$ and put $s=\lfloor\beta n\rfloor$. Draw $X$ of length $s$ with law $P_s$. Given $X$, draw $k$ targets independently from the conditional law of $y$ given $X$. Call their list $Y$ and set $H=B\cap D(Y)$, allowing repetitions for now. Write
$$
 g_X(x)=\mathbb E[b_y(x)\mid X],\qquad p_X(x)=\Pr(x\to y\mid X).
$$
The increments of $D(P_h\Vert\mu^{\otimes h})$ are nondecreasing. By the chain rule an increment is the mean divergence of the next observation given the past, and one can forget the first observation by convexity and exchangeability. By (4) and $s<\gamma n$ with a linear gap,
$$
 \mathbb E D(g_X\mu\Vert\mu)=O(d),\qquad
 \mathbb E\int(g_X-1)^2\,d\mu=O(d).
$$
The second bound uses $0\le g_X\le3$ and $z\ln z-z+1\ge(z-1)^2/6$ in this interval. Since $g_X-1=\theta(2p_X-1)+O(d)$, the same squared bound holds for $z_X=2p_X-1$. Also $\int z_X\,d\mu=O(d)$ for every $X$ by the bounds on $a_y$. Thus, using $-1\le z_X\le1$,
$$
 \frac{\mathbb E|H|}{m2^{-k}}
 =\mathbb E\int (1+z_X)^k\,d\mu
 \le 1+O\big((k+2^k)d\big).
$$
For $\theta=1$ the estimate is uniform over the allowed $k$. The deterministic lower bound $\tau_{j-k}$ and (2) now give, with probability tending to one,
$$
 |H|=(1+o(1))m2^{-k},\qquad |Y|_{\rm distinct}=k .                          \tag{5}
$$
Indeed, a repetition gives size at least $\tau_{j-k+1}\ge2\tau_{j-k}$. In (5) one can require $|H|\le(1+\varepsilon)m2^{-k}$ for $\varepsilon=\sqrt{(K+2^K)d}=o(1)$ by Markov on $|H|-\tau_{j-k}$.

In all that follows (5) includes this explicit upper bound and distinctness. For each possible $H$ choose any inclusion-minimal level-$(j-k)$ transversal $C_H\subseteq H$. On (5) we have $|H\setminus C_H|\le(\varepsilon+Kd)m2^{-k}$. We count distinct $C_H$ for traces satisfying (5), which suffices for both assertions.

## Transmitting a full list through the intersection

First set $\theta=1$. Now all $s$ entries of $X$ are in $H$. We need almost all of them to be in $C_H$, even when $k$ is close to $\log_2 n$. This does not follow just from a union bound over the $M^k$ possible lists.

Write $w_y=1-a_y$ and
$$
 R(X)=\mathbb E_q\prod_{i=1}^s b_y(X_i).
$$
This is the density of $P_s$ relative to $\mu^{\otimes s}$, so $R(X)\ge e^{-\sqrt n}$ except with probability at most $e^{-\sqrt n}$. The joint density of $X,Y$ relative to $\mu^{\otimes s}\otimes q^{\otimes k}$ on this event is
$$
 R(X)^{1-k}\,\mathbf1_{\{X\subseteq H\}}\prod_{y\text{ in list }Y}w_y^{-s}
 \le 2^{ks}\exp\left(K\sqrt n+O(Ksd)\right)\mathbf1_{\{X\subseteq H\}} .     \tag{6}
$$
The product counts entries with multiplicities. This follows directly by conditional independence of the $k$ targets given $X$ and $2w_y=1+O(d)$.

Fix $\eta>0$. For fixed $Y$ satisfying (5), under $\mu^{\otimes s}$ the chance that all entries lie in $H$ is at most $2^{-ks}(1+\varepsilon)^s$. Given this event the chance that at least $\eta s$ entries lie in $H\setminus C_H$ is at most $2^s(3\varepsilon)^{\eta s}$ for large $n$. Multiplying by (6) and averaging over $q^{\otimes k}$ proves that, under our conditional sampling, with probability tending to one (5) holds and at least $(1-\eta)s$ entries belong to $C_H$. The small relative size of $H$ has canceled the factor $2^{ks}$.

Let $N$ be the number of different chosen transversals for (5). By (4) and the two-event entropy inequality, the union of the events of having at least $(1-\eta)s$ entries in one such transversal has $\mu^{\otimes s}$-probability at least $\exp(-O(nd))$. Indeed, if an event has $P_s$-probability $p$ and reference probability $v$, then $p\ln(1/v)\le D(P_s\Vert\mu^{\otimes s})+L$. For $0<\eta<1/4$, a union bound gives
$$
 \exp(-O(nd))
 \le N\exp(s h(\eta))\left((1+\varepsilon)2^{-k}\right)^{(1-\eta)s},
$$
where $h$ is binary entropy in nats. First let $\eta$ decrease to zero in the limiting estimate and then $\beta$ increase to $c_*$, choosing $\gamma$ between them as needed. This proves $\log_2 N\ge(c_*-o(1))nk$ uniformly.

## Two refinements for fixed $k$

**Noisy observations.** Use the same conditional sampling with $0<\theta<1$. Put $\lambda=(1+\theta)/2$. For a given entry $X_i$, its probability of lying in $H$ is
$$
 \mathbb E\,p_X(X_i)^k\ge(\mathbb E\, p_X(X_i))^k
 =\left(1-(1-\theta)\mathbb E_q a_y\right)^k=\lambda^k+o(1).
$$
Here the marginal of $X,y$ for one target is the original law before drawing the $k$ conditional copies. For any small fixed $\eta>0$, with probability bounded below by a positive constant at least $(\lambda^k-\eta)s$ entries lie in $H$ and (5) holds. The fraction in $H\setminus C_H$ is at most $\eta$ with probability tending to one on (5). In fact under $\mu^{\otimes s}$ the probability for any such list to have at least $\eta s$ entries in its difference is at most $M^k 2^s(2\varepsilon)^{\eta s}=\exp(-\omega(n))$, and (4) transfers this bound to $o(1)$ under $P_s$.

Thus with probability bounded below at least $(\lambda^k-2\eta)s$ entries lie in some chosen transversal. Use the two-event entropy inequality again. Applying the binomial upper tail under $\mu^{\otimes s}$ for each transversal gives
$$
 \exp(-O(nd))\le N\exp\left(-s D(\lambda^k-2\eta\Vert(1+\varepsilon)2^{-k})\right)
$$
when $\lambda^k-2\eta>2^{-k}$ and $n$ is large. Let $\eta\downarrow0$ and take $\beta$ arbitrarily close to $\min(1,c_*/J(\theta))$. This proves the second bound of (1). For $v=1-\theta\downarrow0$,
$$
 D((1-v/2)^k\Vert 2^{-k})=kL+(kv/2)\ln v+O_k(v),\qquad
 J(1-v)=1+v\ln v-v.
$$
Since $1/(2L)<1$, the ratio in (1) including its prefactor exceeds $c_*$ for all sufficiently small positive $v$ at fixed $k$.

**Successive restrictions.** Start at $R=B$ and at each of $k$ steps draw $y$ of law $q_R$ as above, replacing $R$ by $R\cap D(\{y\})$. Every final $H$ satisfies (5) for large $n$ by the size bounds in the drawing procedure. Fix a possible chosen transversal $C_H=C$ and consider the probability that the procedure produces it. It must remain inside $R$ at every step. Given the history through step $l$, with $C\subseteq R$, all $t$ samples in the next step must avoid $C$ in order for it to survive. Before conditioning on retention that has probability
$$
 (1-|C|/|R|)^t\le(1-2^{l-k}+o(1))^t
$$
uniformly by $|C|\ge\tau_{j-k}$, (2) and the size bound on $R$. Conditioning costs at most a factor three. Multiplying the $k$ bounds and summing over chosen transversals proves the first expression in (1).

## Small checks

Run `make traces` to compare [the program](traces.py) with its [recorded output](traces.txt). The exact calculations enumerate conditional sampling on a rectangle with unequal column sizes and check the successive survival inequality in the Paley tournament on 67 players. The rounded illustrations of (1) use $\theta=1-2^{-4k}$. No computation is required for the theorem.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
