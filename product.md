# A bound on all correlations from sampling a common predecessor

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament on $M\ge n$ vertices has $S_n$ if every $n$ vertices have a common predecessor. Its minimum possible order is $f(n)$. We first give a finite sampling inequality that also applies to rectangular systems.

[Weighted sampling](interpolation.md) gives another proof of (2) below and takes (9) up to every fixed fraction less than $2\ln2-1$. Its estimates for lower moments allow longer lists.

## The sampling inequality

Use finite probability spaces of rows $(Y,q)$ and targets $(X,\mu)$, discarding zero mass points. Row $y$ wins on $O_y\subseteq X$. Let
$$
 a_y=\mu(O_y)\ge c>0,\quad Q_y=\mu(\cdot\mid O_y),\quad
 u_y=\frac{dQ_y}{d\mu}-1,\quad \rho(y,z)=\langle u_y,u_z\rangle_{L^2(\mu)} .
$$
Let $t\ge1$ be an integer. Suppose there are probability measures $P_y$ on $X^t$ and constants $K_1,K_2\ge1$ such that
$$
 P_y\le K_1 Q_y^{\otimes t},\qquad \mathbb E_{y\sim q}P_y\le K_2\mu^{\otimes t}.       \tag{1}
$$
With $0<\theta\le \sqrt c/(1+\sqrt c)$ and $K=K_1K_2$, every real function $g$ on rows satisfies
$$
 \boxed{\quad\sum_{j=0}^t\binom tj\theta^{2j}
 \left\|\mathbb E_{y\sim q}g(y)u_y^{\otimes j}\right\|_{L^2(\mu^{\otimes j})}^2
 \le K\mathbb E_q g^2 .\quad}                                                     \tag{2}
$$
The term of degree zero is $(\mathbb E_q g)^2$. Equivalently, the operator $Tg(y)=\sum_z q(z)(1+\theta^2\rho(y,z))^t g(z)$ acts on $L^2(q)$ with operator norm at most $K$. It is positive semidefinite as an integral kernel by the sum of squares. In particular for each even $2\le j\le t$ and independent $y,z$ of law $q$,
$$
 \mathbb E|\rho(y,z)|^j\le \frac{K-1}{\binom tj\theta^{2j}}.                       \tag{3}
$$
This follows by retaining degrees zero and $j$ for $g=1$. For every real $p\ge1$ we therefore have
$$
 \|\rho\|_{L^p(q\otimes q)}\le C_{c,K}p/t .                                      \tag{4}
$$
For this assertion choose $\theta=\sqrt c/(1+\sqrt c)$. For $p\le t-1$ round up to an even integer $j\le t$, use $\binom tj\ge(t/j)^j$ and $j\le 3p$. Otherwise $|\rho|\le 1/c$ suffices. In particular $\mathbb E\exp(\lambda t|\rho|)\le2$ for some $\lambda=\lambda(c,K)>0$, by the power series and $j!\ge(j/e)^j$.

## A reverse inequality on products

Fix one winning set $O$ of measure $a\ge c$, and let $U$ have law $Q=\mu(\cdot\mid O)$. Let $V$ copy $U$ with probability $\theta$, otherwise taking an independent sample from $\mu$. Denote its law by $\nu$. For nonnegative $f,g$ we have
$$
 \mathbb E f(U)g(V)\ \ge\ (\mathbb E\sqrt{f(U)})^2(\mathbb E\sqrt{g(V)})^2 .          \tag{5}
$$
This is a form of reverse hypercontractivity. See [Mossel, Oleszkiewicz and Sen](https://arxiv.org/abs/1108.1210) for background. We give the proof for this pair of measures.

Suppose $\mathbb E_Q f=1$ by homogeneity. Put $b=\theta+(1-\theta)a$, $\eta=\theta/b$. The conditional expectation $Af=\mathbb E[f(U)\mid V]$ is $D=1-\eta+\eta f$ inside $O$ and one outside. Write $h=\mathbb E_Q\sqrt f$. Since $\mathbb E_Q D=1$, Cauchy–Schwarz gives $h^2\le\mathbb E_Q(f/D)$. Thus
$$
 \mathbb E_\nu\frac1{Af}
 =1+\frac{b\eta}{1-\eta}\left(1-\mathbb E_Q\frac fD\right)
 \le 1+(1-h^2)\le h^{-2}.
$$
Indeed $b\eta/(1-\eta)\le1$ is equivalent to $\theta^2\le a(1-\theta)^2$. Applying Cauchy–Schwarz to $\sqrt{gAf}/\sqrt{Af}$ gives (5).

This inequality holds for any product of such pairs with independent coordinates. Fix all but the last pair, apply (5) there and then apply induction to the functions $(\mathbb E_{\rm last}\sqrt f)^2$ and $(\mathbb E_{\rm last}\sqrt g)^2$. Thus for the product conditional expectation $A$, using $g=(Af)^{-2}$ in (5) gives
$$
 \mathbb E\frac1{Af}\le(\mathbb E\sqrt f)^{-2}.                                   \tag{6}
$$
The denominator is positive if $f$ has positive mean, since every coordinate can be refreshed at once.

## Passing to ordinary products

Refresh each of the $t$ coordinates independently from $\mu$ with probability $1-\theta$, leaving it unchanged otherwise. Let $L_y,\widehat L_y$ be the densities relative to $\mu^{\otimes t}$ of the refreshed $Q_y^{\otimes t}$ and $P_y$. The target law $\mu^{\otimes t}$ is preserved by this operation, so
$$
 L_y(x)=\prod_i(1+\theta u_y(x_i)),\qquad \mathbb E_q\widehat L_y(x)\le K_2 .
$$
We will prove
$$
 \int L_y^2/\widehat L_y\,d\mu^{\otimes t}\le K_1.                               \tag{7}
$$

Take $O=O_y$ in the preceding construction. On the input space use $f=dP_y/dQ_y^{\otimes t}$. The density ratio $\widehat L_y/L_y$ is the conditional expectation of $f$ given the refreshed output. Thus (6) bounds the integral in (7) by $(\mathbb E\sqrt f)^{-2}$. This is at most $K_1$ because $0\le f\le K_1$ and $\mathbb E f=1$.

Pointwise Cauchy–Schwarz now gives
$$
 \left|\mathbb E_q g(y)L_y(x)\right|^2
 \le K_2 \mathbb E_q\left[g(y)^2 L_y(x)^2/\widehat L_y(x)\right].
$$
Integrate and apply (7). Expanding $L_y$, the terms on different sets of coordinates are orthogonal because $\int u_y\,d\mu=0$. This proves (2).

## A higher range for balanced rows

When all $a_y$ are close to $1/2$, the coefficient $\theta$ in (2) may be increased at a cost in the constant. Fix
$$
 0<\theta<(\sqrt5-1)/2.
$$
There are constants $\delta>0$ and $0<p<1/2$, depending only on $\theta$, such that if $|a_y-1/2|\le\delta$ for every row in the support of $q$, then (2) holds with this $\theta$ and
$$
 K'=K_1^{(1-p)/p}K_2
$$
instead of $K$. We prove this extension separately to retain the explicit constant in (2).

In the one-coordinate inequality with $\mathbb E_Q f=1$, put $r=1-\eta$ and
$$
 D(x)=r+\eta x,\quad R(x)=\theta\eta(x-1)^2/D(x),\quad
 G_p(x)=x-1+(1-x^p)/p,\quad G_0(x)=x-1-\ln x .
$$
By the identity $1/D=1-(D-1)+(D-1)^2/D$, we have $\mathbb E_\nu[1/Af]-1=\mathbb E_Q R(f)$. For $x>0$, $x\ne1$, the derivative ratio satisfies
$$
 \frac{R'(x)}{G_0'(x)}=\theta\frac{(D(x)-r)(D(x)+1)}{D(x)^2}
 \le \theta\frac{(1+r)^2}{4r}
$$
by maximizing the quadratic in $1/D(x)$. At $a=1/2$ this upper bound is $\theta/(1-\theta^2)<1$.

This strict inequality persists for $R'(x)/G_p'(x)$ uniformly in $x$ if $p$ and $|a-1/2|$ are sufficiently small. Indeed
$$
 \frac{\theta\eta(x-1)(D(x)+1)}{D(x)^2(1-x^{p-1})}
$$
extends continuously to $x=0,1,\infty$ with values $0,2\theta\eta/(1-p),\theta$, jointly for $0\le p\le1/2$ and $a$ in a compact neighborhood of $1/2$ inside $(0,1)$. Now use compactness. Integration from one, taking account of the sign of $G_p'$ on either side, yields $R\le G_p$. Thus
$$
 \mathbb E_\nu[1/Af]\le 1+(1-\mathbb E_Q f^p)/p\le(\mathbb E_Q f^p)^{-1/p}.
$$
The second step is the tangent bound at one. By Cauchy–Schwarz as before, (5) holds with $(\mathbb E_Q f^p)^{1/p}$ in place of its first factor, first for normalized $f$ and then by homogeneity. The induction now uses $(\mathbb E_{\rm last} f^p)^{1/p}$ on the first input, leaving the other input unchanged. The deduction of (6) thus gives the upper bound $(\mathbb E f^p)^{-1/p}$ on products. For $0\le f\le K_1$ with mean one, $\mathbb E f^p\ge K_1^{p-1}$, so (7) holds with $K_1^{(1-p)/p}$. This proves the claimed extension.

## Multiplicities of simultaneous patterns

Suppose now that $t\to\infty$, $K=O(1)$ and $|2a_y-1|\le D/t$ on the support of $q$ for some constant $D$. For $h\le t$ sample $x=(x_1,\ldots,x_h)$ independently from $\mu$. For each word $\sigma\in\{-1,1\}^h$, let $Z_\sigma$ be $2^h$ times the $q$-mass of rows which win in exactly the positions marked $+1$. Here a nonwin includes equality in a tournament. Then
$$
 \mathbb E_x\max_\sigma|Z_\sigma-1|=O_{D,K}(h/\sqrt t)\qquad(1\le h\le\sqrt t).      \tag{8}
$$
In addition, for each fixed $0<\gamma<(3-\sqrt5)/2$ and $1\le h\le\gamma t$,
$$
 \max_\sigma\mathbb E_x|Z_\sigma-1|^2=O_{D,K,\gamma}(h/t).                         \tag{9}
$$
The order of the maximum and expectation differs. These estimates concern one set of row weights fixed before the sample.

Write $v_y=2a_y-1$. Then
$$
 Z_\sigma=\mathbb E_q\prod_{i=1}^h (1+\sigma_i v_y+\sigma_i\,2a_y u_y(x_i)).
$$
The constant term differs from one by at most $e^{Dh/t}-1$. The term indexed by a nonempty subset $J$ of $j$ positions is the tensor in (2), evaluated at those positions with
$$
 g(y)=(2a_y)^j\prod_{i\in J}\sigma_i\prod_{i\notin J}(1+\sigma_i v_y).
$$
Use the extension with $\sqrt\gamma<\theta<(\sqrt5-1)/2$. Since $|g|\le e^{Dh/t}$, its $L^2$ norm after pairing with the tensor is at most
$$
 \sqrt{K'} e^{Dh/t}\theta^{-j}\binom tj^{-1/2}.
$$
The extension is applicable for large $t$ and $K'=O_{K,\gamma}(1)$. Orthogonality for a fixed word and $\binom hj/\binom tj\le(h/t)^j$ give (9) by summing a geometric series.

For (8), expand also the last product in $g$. Take absolute values after row averaging, before maximizing over signs. For fixed $J$ the sum of the $L^2(q)$ norms of the row factors in this expansion is at most $(1+D/t)^h$. Indeed for the terms using $\ell$ additional positions the factors have magnitude at most $(1+D/t)^j(D/t)^\ell$. By (2) and the triangle inequality the same bound as above thus holds for the $L^2$ norm of the maximum absolute value of the contribution of $J$. Taking $\theta=1/4$ independently of $\gamma$, sum over $J$ and use
$$
 \sum_{j=1}^h \binom hj\theta^{-j}\binom tj^{-1/2}
 \le\sum_{j=1}^h \left(\frac{e h}{\theta\sqrt{jt}}\right)^j
 \le \frac h{\sqrt t}\sum_{j=1}^{\infty}\left(\frac e{\theta\sqrt j}\right)^j
$$
for $h\le\sqrt t$. This proves (8).

## Allowing polynomial losses

There is a useful version when $K$ is not constant. Suppose $B\ge1$, $B=o(t)$, $|2a_y-1|\le B/t$ and $\ln K\le B$. Then for all $p\ge1$
$$
 \|\rho\|_p\le C(p+B)/t                                                         \tag{10}
$$
with an absolute constant, for all large $t$. Use (3) with the least even $j\ge\max(p,B)$, choosing $\theta=1/4$. Here $K^{1/j}\le e$. If $j>t$, use $|\rho|\le3$.

Write $s_y(x)=2\mathbf1_{x\in O_y}-1$. The inner product of $s_y,s_z$ equals $4a_ya_z\rho(y,z)+v_y v_z$, so (10) holds for these inner products too, with a different absolute constant. For a nonempty set $J$ of $j$ positions put $c_J(x)=\mathbb E_q\prod_{i\in J}s_y(x_i)$. Squaring and using independence gives
$$
 \mathbb E_x c_J(x)^2=\mathbb E_{y,z}\langle s_y,s_z\rangle^j
 \le (C(j+B)/t)^j .
$$
Since $Z_\sigma=1+\sum_{J\ne\varnothing}c_J\prod_{i\in J}\sigma_i$, the triangle inequality gives
$$
 \mathbb E_x\max_\sigma|Z_\sigma-1|
 \le\sum_{j=1}^h\binom hj(C(j+B)/t)^{j/2}
 =O(h\sqrt{B/t})\qquad (h\le\sqrt{t/B}).                                       \tag{11}
$$
Use $j+B\le2jB$ and the same convergent series as for (8).

For $h\le\gamma t$ with $0<\gamma<(3-\sqrt5)/2$ the proof of (9) with $\ln K'=O_\gamma(B)$ gives $\max_\sigma\mathbb E Z_\sigma^2\le\exp(O_\gamma(B))$. In particular when $B=O(\ln t)$ this is polynomial in $t$, and with probability tending to one
$$
 \sum_\sigma(2^{-h}Z_\sigma)^2\le t^{O_\gamma(1)}2^{-h}                          \tag{12}
$$
by Markov's inequality, with the exponent also depending on the constant in $B=O(\ln t)$. At least one quarter of the total probability lies on words with $Z_\sigma\ge3/4$. By Cauchy–Schwarz there are at least $2^h/t^{O_\gamma(1)}$ such words.

## Tournaments

Suppose first every list of $t$ targets has at least $m_0\ge1$ winning rows among $M$ and $a_y\le b$ on all rows, with $1/2\le b\le1$. Let $H=Mb^t/m_0$. Sample the targets independently from $\mu$ and choose a uniform common winner $Y$. Denote its law by $q_0$. Then $q_0(y)\le a_y^t/m_0\le H/M$. Take
$$
 G=\{y:q_0(y)\ge 1/(2M)\},\qquad q=\mathrm{Unif}(G).
$$
The set $G$ has $q_0$-mass at least $1/2$, so $|G|\ge M/(2H)$. On it we have $a_y\ge b(2H)^{-1/t}$. For $P_y$ take the conditional law of the targets given $Y=y$. At a tuple of targets beaten by $y$ its density relative to $Q_y^{\otimes t}$ is $a_y^t/(q_0(y)|D(T)|)$, where $D(T)$ is the common winner set. This is at most $2H$. The mixture for $q_0$ is $\mu^{\otimes t}$, and $q(y)\le4H q_0(y)$. Thus (1) holds with $K_1=2H$, $K_2=4H$.

**Any order in the relevant range.** Suppose $S_n$ and $M\le n^2 2^n$. Take $t=n-1$ and $m_0=n+1$. Indeed if $n-1$ targets have at most $n$ common predecessors, append a player beating all of them using $S_n$, contradicting $S_n$ after padding. Lists with repetitions are treated by padding after dropping repeats. Choose a probability law $\mu$ on the vertices against which every row wins with probability at most $1/2$. Such a law exists by minimax for the skew sign matrix with zero diagonal, whose value is zero. Use $b=1/2$, so
$$
 H=\frac M{(n+1)2^{n-1}}\le 2n,\qquad |G|\ge(n+1)2^{n-2}.
$$
The bounds (10)–(12) hold with $B=4\ln(2H)$. Hence for $h=o(\sqrt{n/\ln(2H)})$, with probability tending to one **every word** occurs on $(1+o(1))|G|2^{-h}$ rows of $G$. In particular the list is then distinct, because a repeated position would forbid some words. For $h\le\gamma(n-1)$ a typical list has at least $2^h/n^{O_\gamma(1)}$ words with at least $|G|2^{-h}/2$ rows each. In both conclusions, rows equal to a target may be removed at a cost of at most $h$ per word, negligible relative to $|G|2^{-h}$. This gives strict orientations. These statements use $\mu$, which need not be the uniform law.

**Uniform targets at record orders.** Put $M=f(n)$ and take record lows of $f(n)/(n^u2^n)$ for any fixed $u>2$. There are infinitely many such lows by the classical upper bound. Every list of $t<n$ targets has at least $f(n-t)\ge M2^{-t}(1-t/n)^u$ common predecessors. Otherwise one could append at most $n-t$ targets from their common predecessors to eliminate them all, and pad. In particular with $\mu$ uniform we can take $b=(1+u/n)/2$ by the one-target bound. For $t=\lfloor\alpha n\rfloor$ with $0<\alpha<1$, $H\le e^{u\alpha}(1-\alpha)^{-u}$. Also $|G^c|/M\le(H-1)/(H-1/2)$ from the definition of $G$. Consequently for each fixed $\epsilon>0$ the set $G$ can be taken to have at least $(1-\epsilon)M$ players by taking $\alpha$ small. The sign rows $s_y$ on $G$, normalized by $\sqrt M$ in Euclidean space, have pairwise inner products with $L^p$ norm $O_{u,\epsilon}(p/n)$ for every $p\ge1$. In particular the fourth powers of the singular values of the matrix of signs on $G\times V$, divided before taking singular values by $\sqrt{M|G|}$, sum to $O_{u,\epsilon}(n^{-2})$. This is the second moment of the inner products. Using zero on the diagonal instead changes any inner product by at most $2/M$.

For $h=o(\sqrt n)$, (8) implies that a uniform list realizes every word on at least $(1-o(1))M2^{-h}$ players simultaneously with probability tending to one. Indeed for any fixed tolerance first take $\epsilon$ smaller than that tolerance, then apply (8) and remove the targets. Only the lower side is asserted for all $M$ rows. Without minimality a small exceptional set of rows can have an outsized effect on some patterns, as explained in [the one-word comparison](reverse.md).

These bounds concern an average over target lists or pairs of rows. The [group construction](cores.md) shows that the linear length estimates (9) and (12) can both fail under (1) alone when $\gamma>2\ln2-1$. The order of $f(n)$ remains open.

## Finite checks

[The check script](product.py) uses rational arithmetic. Run `make product` to compare against [the expected output](product.txt). It checks the matrix inequality (2) for every real $g$ on eight finite systems, including one in the higher range, and verifies the Walsh expansions and second moment identities on 62,060 pairs of lists and words. It also checks (5) and (6) on selected functions and (7) for 53 rows. These tests do not establish the asymptotic statements.

For the explicit parameters in the script the derivative estimate above has the following numerical certificate. By concavity of $z^{1-p}$,
$$
 (x-1)/(1-x^{p-1})\le (x+p)/(1-p).
$$
For $x>1$ take the tangent at one with $z=1/x$. For $x<1$ take $z=x$ to bound the left side by $x^{1-p}/(1-p)$ and apply the tangent again. Thus with $r_p=r-\eta p>0$ the derivative ratio is bounded by
$$
 \frac{\theta(D-r_p)(D+1)}{(1-p)D^2}\le\frac{\theta(1+r_p)^2}{4(1-p)r_p}.
$$
At $a=1/2,\theta=3/5,p=1/64$ this last number is $100489/102480<1$.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
