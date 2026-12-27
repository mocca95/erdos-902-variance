# A strategy with many possible witnesses

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

The [finite criterion](clocks.md) gives simultaneous lower bounds on winning probabilities. With multiplicities for all shorter lists, the same probabilities can be attained with a bound on the relative entropy of the strategy from the uniform law on all players. The cost in the entropy estimate counts only requests above one half.

## Theorem

Use the notation of [the finite criterion](clocks.md). Suppose $t\to\infty$, and for each $0\le j\le t$ every $j$-set is contained in at least $m2^{t-j}$ of the $O_i$. This holds in tournaments by the backwards doubling argument. Let $u$ be uniform on the $M$ indices, and set
$$
 B=\ln(M/(m2^t))\ge0,\qquad
 A(r)=\sum_{y\in V}D(\max(b_y,r)\Vert r).
$$
Suppose $c\le1/2$ stays bounded away from zero, $b_y\in[c,1]$, $A(c)=o(t)$ and, for some fixed $\eta>0$,
$$
 B+t\ln(2c)+A(c)\le -\eta.
$$
There exists a probability vector $q$ such that
$$
 q_i\le1/m,\qquad \sum_{i:y\in O_i}q_i\ge b_y\quad(y\in V),\qquad
 D(q\Vert u)\le B+A(1/2)+o(1).
$$

For example, the strategy against weights in [the quadratic bound](clocks.md) can have this entropy guarantee as well, first at fixed slack and then by a diagonal choice of slack. If all $b_y\le1/2$, the entropy cost above $B$ tends to zero. This does not resolve the general order of growth.

## Dual test and a sample of prescribed size

Let $w_y\ge0$ be arbitrary finite weights, $W_i=\sum_{y\in O_i}w_y$ and $L=\sum_y b_yw_y$. It suffices to find a law on the capped simplex with
$$
 D(q\Vert u)-\mathbb E_q W_i+L\le B+A(1/2)+o(1) \tag{1}
$$
uniformly in $w$. Indeed first maximize the objective over a box $0\le w_y\le R$ and minimize over $q$. Finite-dimensional convex minimax interchanges these operations. The penalty for each unfulfilled constraint is now $R$ times its shortfall. For each fixed instance take $R\to\infty$ and a converging subsequence of minimizers to get simultaneous feasibility and the asserted entropy bound.

Fix $s\in(0,1]$, $c\le r\le1/2$. Write $v_y=e^{sw_y}-1$, $Z=\prod_y(1+rv_y)$ and
$$
 p_y=rv_y/(1+rv_y),\qquad d_y=1-e^{-sw_y},\qquad
 h_y=r+(1-r)p_y.
$$
Let $U$ be the sum of independent Bernoulli bits of means $p_y$, and $V_i$ the sum of independent Bernoulli bits of means $d_y$ on $O_i$. Write $P_j=\Pr(U=j)$ and $Q_{ij}=\Pr(V_i=j)$. Put $b'_y=\max(b_y,r)$, $R_0=\sum_y D(b'_y\Vert h_y)$. Then $\ln Z\ge sL-A(r)+R_0$ by the binary divergence identity.

For $j\le t$ with $P_j>0$, draw the set of successes defining $U$ conditional on $U=j$. Choose a uniformly random index among $m2^{t-j}$ fixed distinct indices covering that set. The marginal law has cap $1/m$ and
$$
 q_i\le\frac{(2r)^j e^{sW_i} Q_{ij}}{m2^t Z P_j}.
$$
Indeed, the success sets of size $j$ have unconditioned weights $r^j\prod_{y\in J}v_y/Z$, and $Q_{ij}=e^{-sW_i}\sum_{J\subseteq O_i, |J|=j}\prod_{y\in J}v_y$. Consequently
$$
 D(q\Vert u)-s(\mathbb E_q W_i-L)\le B+j\ln(2r)+A(r)-R_0+
 \ln\frac{\max_i Q_{ij}}{P_j}. \tag{2}
$$

## The ratio of point probabilities at a mode

If $j$ is a mode of $U$ with $t/2\le j\le t$, then
$$
 -R_0+\ln(\max_i Q_{ij}/P_j)\le o(1) \tag{3}
$$
uniformly in the choices above.

To see this, Newton's inequalities for the elementary symmetric coefficients of $\prod_y(1+rv_y z)$ show that $l P_l/P_{l-1}$ decreases on the positive support, and we extend it by zero past the support. Since $j$ is a mode, choose $\lambda\in[j,j+1]$ between the ratios at $j+1$ and $j$. For $j=0$ use $\lambda=1$. Multiplication of the ratios on either side gives
$$
 P_l/P_j\le\lambda^{l-j}j!/l!.
$$
Thus $1/P_j\le e^\lambda j!/\lambda^j\le e^{j+1}(j+1)!/(j+1)^{j+1}$. In particular $P_j\ge(1-o(1))/\sqrt{2\pi j}$ by Stirling. If $R_0>\ln t$, this suffices.

Otherwise $\sum_y p_y^2+\sum_y d_y^2=o(t)$ by Pinsker applied to $A(r)\le A(c)$ and $R_0$, since $(1-r)p_y=h_y-r$ and $d_y\le p_y/r$. If $\mathbb E V_i<j-j^{2/3}$ the Chernoff bound gives $Q_{ij}\le\exp(-j^{1/3}/2)$. In the other cases the variance $\sigma_i^2$ of $V_i$ is at least $j-o(j)$. Fourier inversion gives
$$
 Q_{ij}\le\frac1{2\pi}\int_{-\pi}^{\pi}\exp(-2\sigma_i^2\sin^2(x/2))\,dx
 =\frac{1+o(1)}{\sqrt{2\pi}\sigma_i}.
$$
The inequality follows by multiplying the absolute values of the Bernoulli characteristic functions, and the asymptotic follows by putting $z=\sigma_i x$ and dominating by $\exp(-2z^2/\pi^2)$. This proves (3).

## Choosing the scale and reference probability

Write $a(s,r)=P_t/P_{t-1}$, defined as zero when fewer than $t$ weights are positive. Otherwise this ratio is continuous for $s>0$ and tends to zero as $s\downarrow0$. At fixed $s$ it is proportional to $r$. We use three cases.

* If $a(1,c)\ge1$, take $r=c$ and choose $s\le1$ with $a(s,c)=1$. Then $j=t$ is a mode by log concavity. By (2) and (3), $D(q\Vert u)-s(\mathbb E_q W_i-L)\le-\eta+o(1)$. Thus $\mathbb E_q W_i-L\ge0$ for large $t$ and (1) follows.
* If $a(1,c)<1\le a(1,1/2)$, take $s=1$ and choose $r\in[c,1/2]$ with $a(1,r)=1$. Again $j=t$ is a mode. The bound is $G(r)+o(1)$ for $G(r)=B+t\ln(2r)+A(r)$. This function is convex in $\ln r$, since its derivative in that variable is $t-\sum_y(b_y-r)_+/(1-r)$ and is nondecreasing. As $G(c)<0$ and $G(1/2)=B+A(1/2)\ge0$, (1) follows.
* Otherwise take $s=1$, $r=1/2$ and a mode $j\le t$. If $j\ge t/2$ apply (2) and (3). For $j<t/2$, the preceding Poisson comparison gives $\Pr(U>t)=o(1)$, since $\lambda\le t/2+1$ and the reciprocal of the Poisson probability at $j$ is $O(\sqrt{t+1})$. Now sample conditional on $U\le t$, using the same covering rule at each size. Summing the probability estimates for each size gives
$$
 q_i\le\frac{e^{W_i}}{m2^t Z\Pr(U\le t)}.
$$
This proves (1) also in this case, and hence the theorem.

OpenAI Codex (GPT-6) developed this proof under the submitter's direction.
