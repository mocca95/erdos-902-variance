# Hellinger affinity and two coupled responses in Schütte tournaments

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

We prove the unrestricted bound
$$
                  \liminf_{n\to\infty}\frac{f(n)}{n2^n}\ge 0.776632 .
$$
Here $f(n)$ is the least order $M\ge n$ of a tournament in which every $n$ players have a common predecessor, a player beating them all. The bound also holds with the order replaced by the geometric mean of the two part sizes in the bipartite problem below. The [previous coefficient](opposite.md) was $0.776623$. The order of growth remains open.

The new step uses the affinity $\sum_z\sqrt{P(z)Q(z)}$ of two laws. Comparing a sparse query to a sign observation now permits a stronger signal. The price is that the signs used in the derivative of the bound have a tilted distribution. To draw two responses we couple those signs separately to opposite **uniform** sign vectors. Conditioning the disagreement probability on the entire tilted vector allows us to control its correlation with the posterior error.

## The finite-depth reduction

Put $L=\ln 2$, $F(x)=x\ln x-(x-1)\ln(x-1)$ for $x\ge1$, with $0\ln0=0$. Consider a bipartite tournament of part sizes $M_1,M_2\ge n$ in which every $n$ players on either side have a common predecessor on the other. Write $\nu_j,\nu'_j$ for the least numbers of predecessors of a $j$-set on the two sides. We use the [conditional divergence paper](tilt.tex) for the base cases at depths six and seven. We can assume $\sqrt{M_1M_2}\le n2^n$ along the sequence considered. Then
$$
 \ln M_i=(L+o(1))n,\qquad M_1M_2\ge 4^j\nu_j\nu'_j .
$$
Indeed, the minimax probabilities on the two sides limit the winning probabilities of every opponent to at most $v$ and $1-v$ respectively. Sampling independently and padding repeats gives $\nu_j\le M_2v^j$, $\nu'_j\le M_1(1-v)^j$. Both minima at $j=n-1$ are at least $n+1$, since otherwise a player beating all remaining predecessors could be appended. Hence $v\to1/2$ and the estimates follow. An ordinary tournament gives a bipartite one by taking two copies, using the original orientation at distinct indices and arbitrary orientations at equal indices.

Set
$$
 b_6=49.1985,\quad b_7=98.9048,\quad d=.504096,\qquad
 b_i=2b_{i-1}+d\quad(i\ge8).
$$
We prove $\liminf\nu_{n-i}/n\ge b_i$ and its counterpart on the other side for each fixed $i\ge8$. If the induction fails, pass to a subsequence and take the $m$ predecessors of a minimizing list with $m/n\to X<b_i$. Identify them with $[m]$. A response to an $n$-subset of these rows is the set of rows beating a player who beats that entire subset. Thus it is disjoint from the query. All queries have responses. Keep one size $k$ so that at least $1/(m+1)$ of the queries have a response of this size. Give the distinct retained responses $P$ the uniform law, identifying a set with its indicator vector. There are at most $\exp((L+o(1))n)$ of them.

Pass to a further subsequence with $k/n\to Y$. By appending one or two players and padding if needed, $Y\ge b_{i-1}$ and every pair of responses has intersection at least $(b_{i-2}-o(1))n$, including equal responses. Counting queries covered by one response gives
$$
 B=L-F(X)+F(X-Y)\ge0,\qquad
 F(X)-F(X-Y)=\int_0^1\ln\frac{X-t}{X-Y-t}\,dt .
$$
Here $X-Y\ge1$. Jensen at $t=1/2$ gives $\Delta=X-2Y\ge1/2$. Consequently $X\ge198$ and $\Delta<d$. Set $\Lambda=Y^2/X-b_{i-2}$. The estimate we will prove is
$$
 XB\ \ge\
 \frac{[.12499 V-\Lambda-.05/X]_+^2}{.5(1+6/X)},\qquad V=1.372.        \tag{1}
$$
In the probability calculations below we use the exact finite ratios $X=m/n$, $Y=k/n$, $q=Y/X$, $r=1/X$, $w=q(1-q)$. For all sufficiently large $n$ we have
$$
 0\le 1-2q\le .505r\le .0026,\qquad r\le 1/198.
$$
Limits in (1) and the induction always use the limiting ratios.

## Comparing the two observations

First generate independent bits given $P$, with probability of a one equal to zero on $P$ and $s=r/(1-q)$ elsewhere. Compare their mixture to independent bits of mean $r$. Its affinity with this reference is at least $\exp(-nB/2-o(n))$. Indeed, on each successful query a single disjoint component has likelihood ratio
$$
 \frac{s^n(1-s)^{m-k-n}}{r^n(1-r)^{m-n}}
                       = \exp(n(F(X)-F(X-Y))).
$$
Its mixture weight is at least $\exp(-nL-o(n))$. The successful queries have reference mass $\exp(-o(n))$ or more by the choice of size and the binomial mass at the mean.

Now observe signs $Z_j=\pm 1$ with independent uniform reference $\pi$, and given $P$ take independent signs with likelihood ratios $1+uZ_j(P_j-q)$, where $u=\sqrt{2vr}$, $0\le v\le V$. Put
$$
 L_v(Z)=\mathbb E_P\prod_j(1+uZ_j(P_j-q)),\quad
 A(v)=\mathbb E_\pi\sqrt{L_v},\qquad G(v)=-\frac2n\ln A(v).
$$
We have $G(V)\le B+o(1)$. To see this replace one coordinate at a time. Given the others with positive mixture mass, the conditional affinity is computed using the posterior mean $q+z$ of $P_j$ based on those others. It suffices to show that this affinity increases, since it is then averaged with the same nonnegative weights. Put $\xi=z/(1-q)$, so $-1\le\xi\le1$. For the sparse bit the deficit from affinity one is at least
$$
 \tfrac r2(1-\sqrt{1-\xi})^2 + r^2\xi^2/8
 \ \ge\ r z^2\left(\frac{2}{(1+\sqrt2)^2}+r/2\right)(1-1.01r).
$$
The first bound sums half the squared differences of square roots of the two probabilities, using a denominator at most two on the zero outcome. For signs put $x=u^2z^2\le .0035$. The deficit is
$$
 1-\sqrt{(1+\sqrt{1-x})/2}\ \le\ \tfrac x8(1+.32x).
$$
For example $\sqrt{1-x}\ge1-.501x$ in this interval and the outer square root is at least $1-.126x$. Rationalizing both differences gives the bound. Since $|z|\le.5013$, the coefficient of $rz^2$ for the signs is at most $(V/4)(1+.32\cdot 2V\cdot.5013^2 r)$, less than $.34314+.15r$ which the sparse coefficient exceeds.

## The tilted sign distribution

Use $\nu(dZ)=\sqrt{L_v(Z)}\,\pi(dZ)/A(v)$. The posterior on $P$ at a given $Z$ is always computed using the original channel and uniform prior. Let $a_j=q+\delta_j$ be the posterior mean at coordinate $j$ omitting the sign $Z_j$, and let $q+h_j$ be the mean with all signs. In this section expectation of functions of $Z$ uses $\nu$. Put $S=\mathbb E\sum_j\delta_j^2/n$. Conditional on the other signs, writing $x=u\delta_j$, we have
$$
 \mathbb E[Z_j\mid Z_{-j}]=\frac{x}{1+\sqrt{1-x^2}},
 \qquad
 XG'(v)=\frac1n\sum_j\mathbb E
 \frac{\delta_j^2}{\sqrt{1-x^2}(1+\sqrt{1-x^2})}\ge S/2.                 \tag{2}
$$
Indeed the two weights are proportional to $\sqrt{1\pm x}$. For the derivative use $du/dv=r/u$ and average $-Z_j\delta_j/(1+xZ_j)$ conditionally after differentiating the log affinity. In sums $x$ uses the corresponding $j$. These identities for $v>0$ have limits at zero.

The posterior formula gives the error
$$
 e_j=h_j-uwZ_j=\delta_j\frac{1-u^2w+uZ_j(1-2q)}{1+xZ_j}.
$$
We record two bounds,
$$
 \begin{split}
 \mathbb E\|e\|^2/n &\le(1+.2r)S,\\
 \mathbb E\langle Z,e\rangle/n &\ge
             -u(.503S+.507r\sqrt{XS}).
 \end{split}                                                            \tag{3}
$$
For the first, the conditional mean of $(1+xZ_j)^{-2}$ equals
$(1+x^2-2(1-\sqrt{1-x^2}))/(1-x^2)^2\le(1-x^2)^{-2}$. The numerator of $e_j/\delta_j$ is positive and at most
$1-x^2+u^2(.5013^2-w)+u(1-2q)\le 1-x^2+.065r$,
using $u<.118$. Squaring and averaging proves the first assertion. For the second, the conditional mean of $Z_j/(1+xZ_j)$ is
$-x/(\sqrt{1-x^2}(1+\sqrt{1-x^2}))$, and that of $1/(1+xZ_j)$ is $1/\sqrt{1-x^2}$. Use $x^2\le.0035$, $1-2q\le .505r$ and Cauchy–Schwarz.

## Coupling two responses

Couple $Z$ to a vector $T$ of independent uniform signs. Sequentially use a maximal coupling of $Z_j$ given its past and a fair $T_j$, using fresh randomness with dependence on the past only through earlier $Z$'s. Write $D_j=\mathbf1_{\{Z_j\ne T_j\}}$ and $t_j=\mathbb E[Z_j\mid Z_{<j}]$. Then
$$
 \mathbb E D_j= \mathbb E|t_j|/2,\qquad
 \mathbb E[D_j\mid Z]\le |t_j|\le .502u\,\mathbb E[|\delta_j|\mid Z_{<j}] .
$$
In fact, conditionally on the entire $Z$, only the heavier sign can disagree, with probability $|t_j|/(1+|t_j|)$. Future $Z$'s carry no additional information on $T_j$ once the prefix through $j$ is fixed. The last bound follows from (2) by conditioning again. By Cauchy–Schwarz, conditional Jensen and (3),
$$
 D=\frac1n\sum_j \mathbb E D_j\le .251u\sqrt{XS},\qquad
 E=\frac1n\sum_j\mathbb E |e_j|D_j\le .502u\sqrt{1+.2r}\,S .
$$
Given $T$, use independent conditional draws of $Z$ paired with $T$ and $Z'$ paired with $-T$. Both have law $\nu$. Draw independently from the respective posteriors given these vectors. Since every pair of responses has the required intersection and $\sum_j h_j=0$, we have
$$
 \Lambda+o(1)\ge -\mathbb E\langle h(Z),h(Z')\rangle/n .
$$
Expand $h(Z)=uwT+(h(Z)-uwT)$ and $h(Z')=-uwT+(h(Z')+uwT)$, and bound the inner product of the remainders by half the sum of their squared norms. The right side is at least
$$
 \begin{split}
 &u^2w^2 X+2uw\,\mathbb E\langle T,h-uwT\rangle/n
                         -\mathbb E\|h-uwT\|^2/n\\
 &\quad\ge 2vw^2 + 2uw\,\mathbb E\langle Z,e\rangle/n
                         -\mathbb E\|e\|^2/n-8uw E-8u^2w^2 D .
 \end{split}                                                             \tag{4}
$$
The second line uses $|Z_j-T_j|=2D_j$ and $T_j(Z_j-T_j)=-2D_j$.

Substituting (3) and the two disagreement estimates yields
$$
 \Lambda+o(1)\ge .12499v-(1+6r)S-.05r.                                    \tag{5}
$$
In detail $2w^2>.12499$. The coefficient of $S$ before absorbing the square root is at most
$$
 1+r\big(.2+2V(.503/2+2\cdot.502\sqrt{1+.2/198})\big)\le1+3.7r.
$$
The coefficient of $\sqrt S$ is at most
$$
 r\big(V\cdot .507/\sqrt{198}+.251(2V)^{3/2}/2\big)<.63r.
$$
Use $\sqrt S\le 3.2 S+1/12.8$. All estimates are uniform over $v$. Integrating (2) with the positive part of the resulting lower bound for $S$ gives (1), since $G(0)=0$, $G(V)\le B+o(1)$ and $4\cdot .12499<.5$. Here the limiting $\Lambda$ is positive, as $Y\ge b_{i-1}$, $X\le2b_{i-1}+d$ and $b_{i-1}\ge2b_{i-2}+d$.

## Closing the induction

Now use the limits. Put $e=d-\Delta\ge0$, $p=b_{i-1}-2b_{i-2}$ and $a=.12499V-p/2+d/4$. We have
$$
 \Lambda=X/4-\Delta/2+\Delta^2/(4X)-b_{i-2}
       \le p/2-d/4+e/2+d^2/(4X).
$$
Hence (1), with $c=.05+d^2/4$, gives
$$
 XB\ge 2(a-cr-e/2)_+^2/(1+6r)\ge
          2a^2-(4ac+12a^2)r-2ae .
$$
The second bound uses the tangent at $a$ and $1/(1+6r)\ge1-6r$ on the constant term. In the counting integral the second derivative in $t$ is at least $(X-Y)^{-2}-X^{-2}$. Integrate the quadratic Taylor lower bound at $1/2$ and use $\ln(1+x)\le x$ to obtain
$$
 XB\le(d-.5)\frac{X}{X-.5}-e-\frac{4/(1+dr)^2-1}{24}r
       \le .004096-.12 r-e .
$$
At $i=8$, $p=.5078$ and $198<X<199$. The lower bound exceeds $.00380-.043r-.1e$, contradicting the upper bound. For $i\ge9$, $p=d$, the lower bound exceeds $.00413-.046r-.1e$, again impossible.

Thus the induction holds on both sides. Take $j=n-i$ in the product inequality and then let the fixed depth $i$ increase. The limiting coefficient is $(98.9048+.504096)/128=.776632$. The method supplies an additive constant in the recurrence at each depth. That alone cannot yield growth faster than $n2^n$.

Run `make affinity opposite tilt` for the [rational comparisons and finite tests](affinity.py) with [recorded output](affinity.txt) and the earlier checks. The finite examples test identities and couplings, independently of the asymptotic proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
