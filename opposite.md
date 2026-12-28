# Opposite observations in the common predecessor problem

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

We prove
$$
 \liminf_{n\to\infty}\frac{f(n)}{n2^n}\ge 0.776623 ,
$$
where $f(n)$ is the least $M\ge n$ for which a tournament on $M$ players has a common predecessor for every $n$ players. The lower bound also holds with the order replaced by the geometric mean of the two part sizes in the bipartite problem below. The [previous estimate](tilt.tex) was $0.7766$. The order of growth remains open.

The argument bounds relative entropy **from the reference law to the observation law**. We first use queries with very few ones. We then compare these with observations in a symmetric binary channel, for which the negative of a reference observation is again a reference observation. Given two opposite observations, we draw independent responses from the two posterior laws. A large guaranteed intersection of the responses forces the entropy cost to increase.

We give all constants for the new step. Run `make opposite` for the [rational comparisons and finite tests](opposite.py) with [recorded output](opposite.txt), and `make tilt` for the previous depth bounds. All logarithms are natural. Put $L=\ln 2$ and $F(x)=x\ln x-(x-1)\ln(x-1)$ for $x\ge1$, with $0\ln0=0$.

## Reduction to sets

In a bipartite tournament with part sizes $M_1,M_2\ge n$, require that every $n$ players on either side are beaten by some single player of the opposite side. We use the reduction and finite depth bounds of [the conditional divergence paper](output/pdf/tilt.pdf). In particular, we can assume $\sqrt{M_1M_2}\le n2^n$ along the sequence considered, and then $\ln M_j=(L+o(1))n$ on both sides. If $\nu_s,\nu'_s$ are the minimum numbers of common predecessors of $s$ players on the two sides respectively, then
$$
 M_1M_2\ge 4^s \nu_s\nu'_s.
$$
Indeed minimax gives probabilities on the two sides against which every opponent wins with probability at most $v$ and $1-v$ respectively. Sample $s$ times independently and pad if necessary to get $\nu_s\le M_2v^s$ and $\nu'_s\le M_1(1-v)^s$, with $\nu_s$ referring to targets on side one. At $s=n-1$ both minima are at least $n+1$ by appending an opponent of the predecessors who beats them all if there are at most $n$. Thus $4v(1-v)\to1$, giving the part size estimates. To pass from an ordinary tournament to this setting, take two copies with games between distinct indices as in the tournament, breaking ties arbitrarily.

Write
$$
 b_6=49.1985,\quad b_7=98.9048,\quad d=0.502944,\qquad
 b_i=2b_{i-1}+d\quad(i\ge8).
$$
For each fixed $i\ge6$ we claim $\liminf\nu_{n-i}/n\ge b_i$ and likewise on the other side. The two base cases are proved in the paper above. Assume the assertion through $i-1$. If it fails at $i$, take a minimizing list and a subsequence on which the size $m$ of its predecessor set divided by $n$ tends to $X<b_i$. Identify this set with $[m]$.

A player on the same side as the list gives a **response**, the subset of $[m]$ beating that player. Every query consisting of $n$ elements of $[m]$ has a disjoint response, by applying the tournament property to the query. There are at most $\exp((L+o(1))n)$ distinct responses. Select one size $k$ so that a fraction at least $1/(m+1)$ of queries still have a disjoint response of that size. Keep just those responses of size $k$. Passing to a subsequence let $k/n\to Y$. By appending one or two players, padding if necessary,
$$
 Y\ge b_{i-1},\qquad |P\cap P'|/n\ge b_{i-2}-o(1)
$$
uniformly for two responses, even if identical. We use $P$ for both a set and its indicator vector.

One response is disjoint from $\binom{m-k}{n}$ queries. Hence
$$
 B=L-F(X)+F(X-Y)\ge0,\qquad
 F(X)-F(X-Y)=\int_0^1\ln\frac{X-t}{X-Y-t}\,dt .
$$
By convexity of the integrand and Jensen's inequality, $\Delta=X-2Y\ge1/2$. Consequently
$$
 1/2\le\Delta\le d,\qquad X\ge198,\qquad 0.4987\le q=Y/X\le1/2.
$$
Put $r=1/X$, $s=1/(X-Y)$ and $\Lambda=Y^2/X-b_{i-2}$. The key inequality will be
$$
 XB\ \ge\ \frac{[0.12499\cdot1.227-\Lambda]_+^2}{0.25\cdot1.020}.            \tag{1}
$$
In deriving it we use the exact finite ratios $X=m/n$, $Y=k/n$ and corresponding $q,r,s$ inside the channels, with limits taken in the inequalities. In particular $0\le 1-2q\le .503r$ for all sufficiently large $n$ by the strict numerical slack at the limit.

## Reverse divergence of a sparse observation

Take the uniform prior on the distinct retained responses $P$. For fixed $0<\epsilon<1$ generate independent output bits given $P$, with probabilities of one
$$
 r-(1-\epsilon)s(P_j-q).
$$
For $\epsilon=0$ this is zero on $P$ and $s$ off $P$. Denote the output law for positive $\epsilon$ by $W$ and the reference product law of mean $r$ by $\pi$. We have
$$
 D(\pi\Vert W)/n\le B-X\ln(1-\epsilon)+o(1).                               \tag{2}
$$
Indeed, for each successful query $U$ (one with a disjoint retained response), a single disjoint response gives likelihood ratio at $\epsilon=0$ equal to
$$
 s^n(1-s)^{m-k-n}/[r^n(1-r)^{m-n}]=\exp(n(F(X)-F(X-Y))).
$$
Smoothing loses at most a factor $(1-\epsilon)^m$ in this lower bound, and the prior weight is at least $\exp(-(L+o(1))n)$. This bounds $\ln(\pi(U)/W(U))$ from above on all successful queries. Their uniform law is $\pi$ conditioned on that event and has divergence $o(n)$ from $\pi$, since the event has probability at least $1/(m+1)$ times the mass at the mean of a binomial law. Couple this law to $\pi$ by the same uniform random threshold for each successive bit, using the respective conditional probabilities. By the chain rule, Pinsker and Cauchy–Schwarz the expected Hamming distance is at most $\sqrt{m\,o(n)/2}=o(n)$. Changing one output bit changes $\ln(\pi/W)$ by at most a constant depending on $\epsilon$ and the limiting ratios, as all component probabilities stay bounded away from zero and one. This proves (2).

## Replacement by signs

Replace the outputs by signs with independent uniform reference and conditional likelihood ratios $1+u Z_j(P_j-q)$ at signs $Z_j=\pm1$, where $u=\sqrt{2vr}$, $0\le v\le V=1.227$. Then
$$
 G(v)=-\frac1n\mathbb E_Z\ln\mathbb E_P\prod_j(1+uZ_j(P_j-q))
 \le D(\pi\Vert W)/n                                                       \tag{3}
$$
for sufficiently small fixed $\epsilon>0$. Here and below $Z$ is drawn from the uniform reference.

To compare one coordinate given all the others, let $z$ be the posterior mean of $P_j$ minus $q$. The posterior before using coordinate $j$ is the same in both experiments. By the chain rule, replacing this one coordinate does not increase reverse divergence if
$$
 -\tfrac12\ln(1-u^2z^2)
 \le D(\operatorname{Bern}(r)\Vert\operatorname{Bern}(r-(1-\epsilon)s z)).
$$
Put $\xi=(1-\epsilon)z/(1-q)$, so $-1\le\xi<1$ and the alternative mean is $r(1-\xi)$. The right side equals
$$
 r[-\ln(1-\xi)-\xi]+(1-r)[a-\ln(1+a)],\qquad a=\frac{r\xi}{1-r}.
$$
The first bracket is at least $(1-L)\xi^2$ by integrating $t/(1-\xi t)$ on $[0,1]$ after taking out $\xi^2$. The second is at least $a^2/(2(1+\max(a,0)))$, so the second term is at least $r^2\xi^2/2$. As $1-q\le(1+.503r)/2$ this gives a lower bound of
$$
 rz^2(1-\epsilon)^2\,4(1-L+r/2)(1-1.006r).
$$
The factor after $(1-\epsilon)^2$ exceeds $1.2274+.74r$ using $L<.69315$, $r\le1/198$. For the left side use $-\ln(1-x)\le x(1+x/(2(1-x)))$, with $x=u^2z^2\le2Vr\cdot.5013^2$, to bound it by $rz^2 V(1+.31r)$. This proves the comparison for small $\epsilon$, and replacing all coordinates proves (3).

## Two opposite observations

In the sign experiment let $h_j(Z)$ be the posterior mean of $P_j$ and let $a_j$ be the same posterior mean when omitting coordinate $j$. Write $\delta_j=a_j-q$, $w=q(1-q)$. Differentiating (3)'s definition of $G$ at $v>0$ and averaging over $Z_j$ gives
$$
 XG'(v)=S(v):=\frac1n\sum_{j=1}^m\mathbb E\frac{\delta_j^2}{1-u^2\delta_j^2}.
                                                                            \tag{4}
$$
Indeed the $j$th log derivative with respect to $u$ contributes $Z_j\delta_j/(1+uZ_j\delta_j)$ before the minus sign, and $du/dv=r/u$. Equation (4) extends by continuity at zero.

Decompose $h(Z)-q\mathbf1$ into its even part $E$ and odd part $O$ under $Z\mapsto -Z$. Draw independently from the posteriors given $Z$ and $-Z$ conditional on $Z$. Their expected intersection size, averaged over $Z$, is
$$
 nY^2/X+\mathbb E(\|E\|^2-\|O\|^2),
$$
because each posterior is supported on sets of size $k$. The intersection constraint yields
$$
 \Lambda+o(1)\ge n^{-1}\mathbb E(\|O\|^2-\|E\|^2).                           \tag{5}
$$
At zero the odd part vanishes and $n^{-1}\|E\|^2=S(0)$, so (5) alone does not require $\Lambda$ to be nonnegative. In our application it is positive in the limit since $Y\ge b_{i-1}$, $X\le2b_{i-1}+d$, and $b_{i-1}\ge2b_{i-2}+d$.

The posterior formula gives
$$
 h_j(Z)-q-uZ_jw
 =\delta_j\frac{1+uZ_j(1-2q)-u^2 w}{1+uZ_j\delta_j}.
$$
The even projection removes $uZ_j w$ and does not increase the mean square norm. Averaging the squared denominator's reciprocal over $Z_j$ gives $(1+u^2\delta_j^2)/(1-u^2\delta_j^2)^2$. Therefore
$$
 n^{-1}\mathbb E\|E\|^2\le C S(v),\qquad
 C=(1+.112\cdot.0026)^2\frac{1+.0124\cdot.5013^2}{1-.0124\cdot.5013^2},
$$
using $u^2<.0124$, $u<.112$ and $|1-2q|\le.0026$.

For the odd projection consider its inner product with the vector $Z$. Conditioning on the remaining signs gives
$$
 \mathbb E Z_j h_j(Z)=u\mathbb E\frac{a_j(1-a_j)}{1-u^2\delta_j^2}.
$$
Use $a_j(1-a_j)\ge w-(1-2q)^2/4-2\delta_j^2$ by completing the square. Cauchy–Schwarz with $\|Z\|^2=m$ yields
$$
 \frac1n\mathbb E\|O\|^2
 \ge 2v[w-(1-2q)^2/4-2S(v)/X]_+^2
 \ge .12499 v-8vw S(v)/X .
$$
Here $2(1/4-.0026^2/2)^2>.12499$. As $C+2V/198<1.020$, (4) and (5) give
$$
 XG'(v)\ge [ .12499 v-\Lambda-o(1)]_+/1.020
$$
uniformly on the interval. Integrate from $0$ to $V$ using $G(0)=0$, apply (2) and (3), take $n\to\infty$ and finally $\epsilon\downarrow0$. This gives (1), with $0.25$ in the denominator rounding up $2\cdot.12499$.

## Closing the recurrence

We now use the limiting ratios. Write $e=d-\Delta\ge0$. Since $X\le2b_{i-1}+d$,
$$
 \Lambda=X/4-\Delta/2+\Delta^2/(4X)-b_{i-2}
 \le (b_{i-1}-2b_{i-2})/2-d/4+d^2/(4X)+e/2 .
$$
Thus $\Lambda\le H+e/2$ with $H=.12849$ at $i=8$ and $H=.12590$ at $i\ge9$, using $X\ge396$ in the latter case. By the tangent inequality for the squared positive part, (1) implies
$$
 XB\ge \frac{(.12499 V-H)^2}{.255}-.12 e .
$$
In the integral for $F(X)-F(X-Y)$ the second derivative of the integrand is at least $(X-Y)^{-2}-X^{-2}$. Integrating the quadratic Taylor lower bound at $1/2$ and using $\ln(1+x)\le x$ gives
$$
 XB\le (d-.5)\frac{X}{X-.5}-e-\frac{X}{24}\big[(X-Y)^{-2}-X^{-2}\big].
$$
For $i=8$, use $198\le X\le199$, $X-Y\le(199+d)/2$. The upper bound is less than $.00234-e$ whereas the lower bound exceeds $.00242-.12e$. For $i\ge9$, use $X\ge396$ and drop the second derivative correction. The upper bound is less than $.002948-e$ whereas the lower bound exceeds $.002957-.12e$. This contradiction proves the induction on both sides.

For each fixed $i$, use the product estimate at $s=n-i$ to obtain a lower coefficient of $b_i/2^i$. Letting $i$ increase gives
$$
 (98.9048+.502944)/128=0.776623 ,
$$
as claimed. The argument changes the constant in the lower bound of order $n2^n$. It does not give a divergent ratio to that scale.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
