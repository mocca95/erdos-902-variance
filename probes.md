# Coupling the probes through successive intersections

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament on $M\ge n$ vertices has $S_n$ if every $n$ targets have a common predecessor. Denote by $D(Y)$ the players beating all of $Y$. A level-$j$ transversal is a set meeting every $D(Y)$ for $|Y|=j$, with targets allowed in the transversal, and $\tau_j$ is its minimum size.

We extend the [count of distinct traces](traces.md) beyond logarithmic lengths. The point is to count the **final sets** even when different histories of targets can produce the same set. A list of random probes is coupled from one restriction to the next, changing few entries in total. The order of growth in Schütte's problem remains open.

## Statement

Take any sequence of tournaments with $S_n$ and $M\le n^2 2^n$. Put
$$
 W=1+\ln\frac{M}{2^{n-1}\tau_1},\qquad c=2\ln 2-1 .
$$
Here $1\le W\le 1+\ln(2n)$ by $\tau_1\ge n+1$, $\tau_i\ge2\tau_{i-1}+1$ for $i\ge2$ and $\tau_n\le M$, as proved in [the earlier note](traces.md).

Fix $0<a<b<1$ and let $K\ge1$ be integral with $K^2W=o(n)$. For all but $o(n)$ levels $j$ in $[an,bn]$, every minimum level-$j$ transversal $B$ has the following property simultaneously for all $1\le k\le K$. There are at least
$$
 2^{(c-o(1))nk}                                                         \tag{1}
$$
distinct sets $H=B\cap D(Y)$ for $Y\subseteq V\setminus B$, $|Y|=k$, of size $(1+o(1))\tau_{j-k}$. Even choosing **one arbitrary inclusion-minimal** level-$(j-k)$ transversal $C_H\subseteq H$ per such set gives at least (1) different $C_H$.

In particular $K=o(\sqrt{n/\ln n})$ always suffices and $K=o(\sqrt n)$ suffices if $M=O(n2^n)$. More precisely, still assuming $K^2W=o(n)$, we prove the conclusion for each sequence of levels in this interval with
$$
 A=\ln\frac{\tau_j}{2^K\tau_{j-K}},\qquad KA=o(1).
$$
Indeed, the sum of $A$ over these levels is at most $K(W-1)$ by summing the nonnegative successive log ratios $\ln(\tau_i/(2\tau_{i-1}))$. Thus, except at $o(n)$ levels, $KA\le\sqrt{K^2W/n}=o(1)$.

## One step with a bounded range of degrees

Fix such a level and $B$, and put $m=|B|$. Start with $R_0=B$ and write $R_{l+1}=R_l\cap D(\{y_{l+1}\})$, $0\le l<K$. The remaining set $R_l$ is a level-$(j-l)$ transversal by padding. We construct transition laws using only $R=R_l$ and the fixed data, ensuring on every path that
$$
 e^{-A}\le v_l=2^l|R_l|/m\le (1+2W/n)^l.                                 \tag{2}
$$
The lower bound follows from the transversal size. Suppose the upper bound holds through $l$. Write $O_y$ for the players beaten by $y$ and $a_y=|R\cap O_y|/|R|$. All players satisfy
$$
 a_y\le 1-\tau_{j-l-1}/|R|\le 1-\frac{e^{-A}}{2v_l}=1/2+o(1).
$$

Take $t=n-1$ independent uniform samples of $R$ and choose a uniform common predecessor $y$ of those samples. Their predecessor set is a level-one transversal by padding and so has size at least $\tau_1$. The resulting law satisfies
$$
 q_0(y)\le a_y^t/\tau_1.
$$
Keep only players outside $B$ with $q_0(y)\ge 1/(2M)$. The mass retained is at least $1/2-o(1)$ because $q_0(y)\le2^{-n+o(n)}$ and $m\le M2^{j-n}$. On it
$$
 (2a_y)^t\ge 2^t\tau_1/(2M)=e^{1-W}/2,
 \qquad x_y=2a_y-1\ge -2W/n.
$$
Thus $v_{l+1}/v_l=1-x_y\le 1+2W/n$ for any retained $y$, since $y\notin B$. No previous target can be retained as it loses to all members of $R$.

Place the retained players into bins $h=\lfloor n(x_y)_+\rfloor$, $h\ge0$. There is a bin of original mass at least $1/(8(h+1)^2)$, since the sum of these bounds is at most $1/4$. Choose one by a fixed rule and condition $q_0$ on this bin among the retained players, obtaining $q_R$. Put $b_R=\max_{y\in\operatorname{supp}q_R}(x_y)_+$. Then $b_R=o(1)$ uniformly, the negative log mass of the bin is $O(1+nb_R)$, and
$$
 b_R\le (x_y)_++1/n\qquad (y\in\operatorname{supp}q_R).
$$

## The cost of the new probe law

For a nonempty set $R$ write $\mu_R$ for its uniform law. Fix $0<\beta<c$ and $s=\lfloor\beta n\rfloor$. Define a mixture of product laws
$$
 P_R=\mathbb E_{y\sim q_R}\mu_{R\cap D(\{y\})}^{\otimes s}.
$$
We claim the relative entropy bound
$$
 D(P_R\Vert\mu_R^{\otimes s})=O_\beta(W+nb_R).                             \tag{3}
$$

To apply [the comparison for loss observations](traces.md#observations-of-losses), put $\delta=W/n+b_R=o(1)$. Use $\mu_R$ as the reference and $f_y=\mathbf1_{O_y}/a_y$ on $R$. For each retained $y$ in the bin, the conditional law of the original $t$ samples given $y$ has density at most $a_y^t/(\tau_1 q_0(y))$ with respect to $(f_y\mu_R)^{\otimes t}$. The logarithm of this bound is at most $\ln 2+W-1+t b_R$. The density of their mixture with weights $q_R$, with respect to $\mu_R^{\otimes t}$, is at most the reciprocal of the selected mass. Thus (3) of the earlier note holds with its $d$ replaced by $\delta$. Also $|2a_y-1|\le2\delta$.

The proof of (4) there with $\theta=1$ now gives (3) here. Indeed the loss density $\mathbf1_{R\setminus O_y}/(1-a_y)$ is exactly the density of $\mu_{R\cap D(\{y\})}$ on $R$ since the selected player is outside $B$. For clarity, the moment comparison uses a fixed retention probability between $\beta$ and $c$, a moment order sufficiently close to one and an auxiliary exponent sufficiently large, all depending only on $\beta$. The density cap $2+O(\delta)$ tends to two uniformly. The logarithmic cost from the comparison itself is $O_\beta(n\delta^2)$ and that from the two input bounds is $O_\beta(n\delta)$. The probability of retaining at least $s$ observations is at least $1/2$ for large $n$. This gives the stated uniform bound.

The bin choice is useful when summing (3). Write $x_l=x_{y_{l+1}}$ at $R_l$. On any path to time $k\le K$,
$$
 \sum_{l<k} b_{R_l}
 \le \sum_{l<k}(x_l)_++k/n
 \le -\ln v_k+2kW/n+k/n
 \le A+3KW/n ,
$$
since $x_l\le-\ln(1-x_l)$ and every $x_l\ge-2W/n$. Therefore along **every** path
$$
 \sum_{l<k} D(P_{R_l}\Vert\mu_{R_l}^{\otimes s})=O_\beta(nA+KW).            \tag{4}
$$

## Moving the probes

Any law $P$ on lists of length $s$ can be coupled to a product $\mu^{\otimes s}$ with expected Hamming distance at most
$$
 \sqrt{sD(P\Vert\mu^{\otimes s})/2}.
$$
Indeed, at each coordinate maximally couple the next conditional distribution under $P$ to $\mu$, keeping the latter marginal fixed for every joint history. The expected number of differences is the sum of the mean total variation distances. Apply Pinsker, Cauchy–Schwarz and the chain rule.

Begin with $X_0$ of law $\mu_B^{\otimes s}$. Suppose that given just the history of targets through step $l$, $X_l$ has law $\mu_{R_l}^{\otimes s}$. With the corresponding coupling, draw $X_{l+1}$ from its kernel given $X_l$ so its marginal conditional on the target history is $P_{R_l}$. Then draw $y_{l+1}$ from the posterior given $X_{l+1}$ in this mixture. The joint law of this new target and list given the earlier targets is exactly
$$
 q_{R_l}(y)\mu_{R_l\cap D(\{y\})}^{\otimes s}.
$$
This proves the induction and gives the required target transitions. The product law is asserted conditional on the targets, without conditioning also on earlier lists.

By the triangle inequality and then Cauchy–Schwarz using the pathwise bound (4),
$$
 \mathbb E\,d_{\rm Ham}(X_0,X_k)
 \le \mathbb E\sum_{l<k}\sqrt{sD(P_{R_l}\Vert\mu_{R_l}^{\otimes s})/2}
 \le O_\beta\!\left(n\sqrt{KA+K^2W/n}\right)=o(n).                          \tag{5}
$$
Here each one-step distance was first averaged given its own past targets.

## Counting the final sets

By (2) all $H=R_k$ have size between $\tau_{j-k}$ and $m2^{-k}\exp(2KW/n)\le\tau_{j-k}\exp(A+2KW/n)$. Choose $C_H$ as in the statement. Given all $k$ targets, each entry of $X_k$ misses $C_H$ with probability at most $1-\exp(-A-2KW/n)=o(1)$. Thus (5) implies that in expectation $o(s)$ entries of $X_0$ miss $C_H$. For some $\eta=o(1)$, with probability $1-o(1)$ at least $(1-\eta)s$ of the original entries belong to a single chosen transversal.

If $N$ different chosen transversals occur, a union bound under the original product law gives
$$
 1-o(1)\le N\exp(s h(\eta))
       \left(2^{-k}\exp(2KW/n)\right)^{(1-\eta)s},
$$
where $h$ is binary entropy in nats. This follows by summing over at most $\eta s$ exceptional positions. Taking logarithms gives $\log_2 N\ge(\beta-o(1))nk$. All errors for fixed $\beta$ are uniform in $k\le K$, the indicated good levels and the choices of transversals. Letting $\beta$ approach $c$ proves (1).

Run `make probes` for [finite checks of the coupling and posterior sampling](probes.py) with [recorded output](probes.txt). The proof does not rely on the finite cases.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
