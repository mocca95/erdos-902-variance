# Mixed orientations from one-sided multiplicity in a tournament

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament with at least $n$ players has property $S_n$ if every $n$ players have a common predecessor. Denote the minimum possible order by $f(n)$.

For a tournament on $M$ vertices put $D(U)=\{y:y\to x\text{ for every }x\in U\}$ and $\nu_i=\min_{|U|=i}|D(U)|$. A vertex *realises* an ordered list of $r+\ell$ distinct targets if it beats the first $r$ and loses to the last $\ell$. It must lie outside the list. Write $Z$ for the number of such vertices when the list is uniform without replacement. The list positions matter, and no simultaneous claim for all assignments on a given set is intended.

Put $b_*=2\ln 2-1=0.38629\ldots$. Fix $u>0$ and assume, along a sequence with $M\ge 2^n$,
$$
 \nu_i\ \ge\ M2^{-i}(1-i/n)^u\qquad(0\le i<n). \tag{1}
$$

* For any $r+\ell/b_*\le(1-\epsilon)n$, with fixed $\epsilon>0$, there is $c=c(u,\epsilon)>0$ with $\Pr(Z\ge c M2^{-(r+\ell)})\ge c$ for all large $n$.
* For $r+\ell=o(n)$ we have $Z\ge(1-o(1))M2^{-(r+\ell)}$ with probability tending to one. Restricting to vertices of outdegree at least $(1-h/n)M/2$, the normalised count converges in probability to one whenever $h\to\infty$, $h=o(n)$ and $h\ell=o(n)$.

In particular, with $r=0$ the first conclusion concerns many common **successors**, although (1) assumes only predecessors.

Both results hold for every tournament of minimum order with $S_n$ at infinitely many $n$, unconditionally. Indeed $f(n)=O(n^2 2^n)$ by the classical probabilistic bound. For fixed $u>2$ choose successive record lows of $f(n)/(n^u 2^n)$, which tends to zero. Every $D(U)$ with $|U|=i<n$ induces an $S_{n-i}$ tournament, by appending targets within it. If it had fewer than $n-i$ members one could append them all, so the order condition also holds. Thus $\nu_i\ge f(n-i)$ and the record property gives (1). The elementary recurrence $f(n)\ge2f(n-1)+1$ follows by averaging indegrees and gives $M\ge2^n$. If $\liminf f(n)/(n2^n)<\infty$, record lows tending to zero can be chosen for any fixed $u>1$ instead.

In fact for fixed $u>2$ the record indices $\mathcal R$ have lower logarithmic density at least $1-2/u$. Write $a_n=\ln(f(n)/(n^u 2^n))$. Each decrease in the running minimum occurs at a record $n$ and is at most $a_{n-1}-a_n\le u\ln(n/(n-1))$ by the recurrence. The total decrease up to $N$ is at least $(u-2)\ln N-O(1)$ by the upper bound. Summing and replacing $\ln(n/(n-1))$ by $1/n+O(1/n^2)$ gives
$$
 \sum_{\substack{n\le N\\ n\in\mathcal R}} \frac1n\ge(1-2/u)\ln N-O_u(1).
$$
Thus the lower logarithmic density can be taken arbitrarily close to one at the price of changing the constants.

## A comparison with erasures

Fix $0<s<1$ and set $\beta=(1+s-2^s)/(1-s)$. Then $0<\beta<1$, and $\beta\to b_*$ as $s\uparrow1$. For $|z|\le1$,
$$
 (1+z)^s\le 1-\beta+\beta(1-z)^s+s(1+\beta)z. \tag{2}
$$
In fact, for $z\ge0$ the function $1+sz-(1+z)^s$ is $s(1-s)z^2$ times the integral of $(1-v)(1+vz)^{s-2}$ over $0\le v\le1$. The ratio to the corresponding expression for $-z$ decreases from one to $\beta$ as $z$ increases to one, by monotonicity of the two integrals. The endpoint integral is finite. For $z\le0$ the ratio is at least one.

Write $a(y,x)=2\mathbf1_{y\to x}-1$, including $a(y,y)=-1$. Put $v_y=\mathbb E_x a(y,x)$ for a uniform target, so
$$
 v_y\le 1-2\nu_1/M\le\delta=1-(1-1/n)^u=O_u(1/n).
$$
A forward coordinate draws a uniform reference target $x$ and contributes the factor $1+a(y,x)$ to a product. A changed coordinate is erased with probability $1-\beta$, contributing one, or else draws a uniform $x$ and contributes $1-a(y,x)$. All reference choices are independent. In this experiment repetitions are allowed.

Let $B$ be the average over uniform $y$ of a product of the coordinate factors times a fixed nonnegative weight $w_y$. Convert one forward coordinate to a changed coordinate, calling the resulting average $B'$. Then
$$
 \mathbb E B^s\le (1+C\delta) \mathbb E (B')^s,
 \qquad C=s(1+\beta)/(1-\beta). \tag{3}
$$
To check this, fix all other coordinates and let $p$ be the average after dropping the coordinate in question. If $p=0$ both sides vanish. Otherwise write the original average as $p(1+z_x)$, where $z_x$ is a convex combination of $a(y,x)$ with weights independent of $x$. Its mean is at most $\delta$. The changed average is $p$ or $p(1-z_x)$. Apply (2), and use $\mathbb E[(B')^s\mid\text{other coordinates}]\ge(1-\beta)p^s$ to absorb the error.

## The weights and the exact list length

Take $t$ with $r+t<n$ and use $r+t$ forward coordinates at first, then change the final $t$. Use the weights
$$
 w_y=(1-\beta v_y)^{-t}.
$$
With $L_y$ the product of all $r+t$ initial factors and $B_0=\mathbb E_y w_y L_y$, the unweighted average is at least $g=(1-(r+t)/n)^u$ pointwise, by (1) and padding. Hölder gives
$$
 g^{1+\beta}\le B_0 H^\beta,\qquad H=\mathbb E_y w_y^{-1/\beta}L_y.
$$
Moreover
$$
 \mathbb E H=\mathbb E_y(1+v_y)^{r+t}(1-\beta v_y)^{t/\beta}\le(1+\delta)^r,
$$
using $\log(1+z)\le z$ on the two factors involving $t$. The case $v_y=-1$ follows directly when $r+t>0$. Jensen applied to $H^{-s\beta}$ and (3) yield, for the final average $B_t$,
$$
 \mathbb E B_t^s\ge G:=(1+C\delta)^{-t}g^{s(1+\beta)}(1+\delta)^{-rs\beta}.
$$
Also $\mathbb E B_t=\mathbb E_y(1+v_y)^r\le(1+\delta)^r$, since the mean of one changed factor for row $y$ is $1-\beta v_y$.

Let $J$ count the non-erased coordinates among the last $t$, and $q=\Pr(J<\ell)$ under the reference law, so $J\sim\operatorname{Bin}(t,\beta)$. The contribution of $J<\ell$ to $\mathbb E B_t^s$ is at most $q^{1-s}(1+\delta)^{rs}$ by Hölder. Keep the $r$ forward targets and the first $\ell$ non-erased targets when available. They are independent uniform targets under the reference. On shorter outcomes, fill in independent targets to have a list of the same length. Average $B_t\mathbf1_{J\ge\ell}$ conditionally on this list, obtaining $B_*$. Concavity gives
$$
 \mathbb E B_*^s\ge G-q^{1-s}(1+\delta)^{rs},\qquad
 \mathbb E B_*\le(1+\delta)^r. \tag{4}
$$
In the list, let $Z'$ count vertices beating the first $r$ and **not beating** the last $\ell$, allowing equality in the latter positions. A counted vertex has weight in $B_*$ equal to $2^{r+\ell}/M$ times
$$
 w_y\sum_{j=\ell}^t \Pr(J=j)(1-v_y)^{j-\ell}
 \le w_y(1-\beta v_y)^t(1-v_y)^{-\ell}\le(1-\delta)^{-\ell}.
$$
Consequently $B_*\le (1-\delta)^{-\ell}2^{r+\ell} Z'/M$. For a distinct list, strict losses remove at most $\ell$ counted vertices. Repeated targets have probability $O(n^2/M)$.

For the first conclusion choose $s<1$ sufficiently close to one and $t=\lfloor(1-\epsilon/2)n\rfloor-r$. Then $\beta t-\ell$ is at least a positive multiple of $n$, so $q=o(1)$ and $G$ is bounded below. By (4), for some fixed $h>0$ we have $\Pr(B_*>h)$ bounded below. Indeed $\mathbb E B_*^s\le h^s+\Pr(B_*>h)^{1-s}(\mathbb E B_*)^s$. The loss $\ell 2^{r+\ell}/M=o(1)$ finishes the proof.

For the second conclusion take any fixed $s$ and $t=\lceil(2\ell+\sqrt n)/\beta\rceil$. Then $t=o(n)$, $q=o(1)$ and $G\to1$. By (4), $B_*\to1$ in probability because $1+s(x-1)-x^s$ is nonnegative, vanishes only at one and has expectation tending to zero at $x=B_*$.

To get the sharper restricted statement, omit rows with $v_y<-h/n$. Their fraction is $O_u(1/h)$ since $\mathbb E_y v_y=-1/M$ and $v_y\le\delta$. Their mean contribution to $B_*$ is at most their fraction times $(1+\delta)^r$, by the first moment bound applied just to these rows. Thus the remaining contribution still tends to one in probability. Its pointwise upper bound by $(1-\delta)^{-\ell}$ times the normalised restricted count proves the desired lower side. The expected normalised restricted count before requiring distinct targets is at most $(1+\delta)^r(1+h/n)^\ell=1+o(1)$ by independence of targets. The lower side and this first moment bound give convergence in probability to one. Removing repetitions and enforcing strict losses again have negligible effect.

## Why restrict the upper estimate?

A matching upper estimate for the unrestricted count does not follow from (1) alone. For $u>u'>2$, choose tournaments on $M_0$ vertices satisfying (1) with exponent $u'$ as in the record argument. Add $\lfloor cM_0/n\rfloor$ new vertices beaten by every old vertex, with arbitrary internal games, for fixed $0<c<u-u'$. Condition (1) continues to hold at the enlarged order with exponent $u$. In fact any nonempty list of $i<n$ targets has at least $M_0 2^{-i}(1-i/n)^{u'}$ old predecessors by padding the old targets within the original tournament. Also $(1-1/n)^{-(u-u')}\ge1+c/n$. The enlarged tournament retains $S_n$ by the same padding argument. A random list of $\lceil 3\log_2 n\rceil$ targets stays among old vertices with probability tending to one. All new vertices are then common successors, much more than the nominal count. The enlarged example need not have minimum order.

The comparison uses the sign reversal technique of [the local diameter argument](positive.md), here with fractional powers, erasures and a change of weights to handle irregular degrees. It gives a necessary condition at the selected orders, and no new order-of-growth lower bound.

## Weighted targets without record orders

Fix $C_0$ and take **any** tournament with $S_n$ and $M\le C_0 n2^n$. There is one probability law $p$ on targets, independent of $r,\ell$, with
$$
 D(p\Vert\mathrm{Unif})=O_{C_0}(1),\qquad \max_x p(x)\le 2 M^{-1/2},
$$
such that for $r+\ell/b_*\le(1-\epsilon)n$, independent targets of law $p$ form a distinct list with $Z\ge c M2^{-(r+\ell)}$ with probability at least $c=c(C_0,\epsilon)>0$. Here the initial order hypothesis is conditional, and the sample law need not be uniform.

Every set of $n-1$ targets has at least $n+1$ predecessors. Otherwise pad the predecessor set to size $n$ and choose a player beating the entire padded set. It lies outside the original targets since they lose to all their predecessors. Appending it eliminates all predecessors. Extending by successive targets of largest outdegree among the current predecessors gives $\nu_i\ge (n+1)2^{n-1-i}$ for all $i<n$. Write $B=\ln(M/((n+1)2^{n-1}))=O_{C_0}(1)$. The [entropy minimax argument](strategy.tex) supplies a law $p_0$ with $D(p_0\Vert\mathrm{Unif})\le B$ and $p_0(O_y)\le(1+B/(n-1))/2$ for all outneighbourhoods $O_y$.

For completeness let $A(y,x)$ be the win indicator with half for equality. For any law $\mu$, the averaged exponential
$$
 \mathbb E_{x\text{ uniform}} \exp[-2(n-1)((\mu^TA)_x-1/2)]
$$
is at least $\mathbb E_{x\text{ uniform}} [2\mu(O_x)]^{n-1}\ge e^{-B}$. This follows from $1-(\mu^TA)_x\ge\mu(O_x)$, $z\le e^{z-1}$, and the predecessor count for $n-1$ draws of law $\mu$. The negative logarithm of the exponential average is the minimum over probability laws $q$ of $D(q\Vert\mathrm{Unif})+2(n-1)(\mu^TAq-1/2)$, by subtracting the divergence from the Gibbs law. Convex minimax allows exchanging this minimum and the maximum over $\mu$. The second term after maximisation is nonnegative since $q^TAq=1/2$, proving both claims about $p_0$.

Discard atoms larger than $M^{-1/2}$ and renormalise to obtain $p$. Their total mass $d$ is at most $2(B+\ln2)/\ln M=O_{C_0}(1/n)$ by binary divergence. The conditional entropy bound $D(p\Vert\mathrm{Unif})\le(B+\ln2)/(1-d)$ follows by conditioning on the discarded set and dropping its nonnegative conditional divergence to the original uniform law. Thus $p(O_y)\le1/2+O_{C_0}(1/n)$ for every $y$.

Now use $p$ as the reference law of every target and keep **uniform** averaging over $y$. Set $v_y=2p(O_y)-1$ and choose $\delta=O_{C_0}(1/n)$ nonnegative and at least all $v_y$. Use $g=e^{-B}$ since the pointwise lower bound for $r+t<n$ holds for every target list. All inequalities (2)–(4) are unchanged with these parameters, and the repeated-target probability is $O(n^2M^{-1/2})$. The same first conclusion follows. Bounded entropy deficit per target alone does not give a constant density of these lists under uniform sampling.

OpenAI Codex (GPT-6) developed and drafted this proof under the submitter’s direction.
