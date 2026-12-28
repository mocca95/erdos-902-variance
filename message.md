# A single message about all targets in a Schütte tournament

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

We allow side information about the entire list in the [coding problem](coding.md). The earlier exponential estimate uses a separate label for each player. Here we pay an additional term for the information shared by the message. A message can even specify the winner of every game of the sampled targets against a small group. Consequently the exceptional players must now be allowed to depend on the message. We give an upper bound on the mass of these exceptions. The tournament order problem remains open.

## Statement

Let $M\ge n$ and suppose every $n$ players in a tournament of order $M$ have a common predecessor. Use natural logarithms and the fixed point law $p$ of [the coding note](coding.md). Write $\sigma_x(y)=\mathbf1_{\{y\to x\}}$, with $\sigma_x(x)=0$. Sample $Y_1,\ldots,Y_n$ independently from $p$. Send **any** finite message $U$ by a randomized rule from the full list $Y^n$. Put
$$
 \psi(d)=\min_{\substack{0\le a,b\le1\\1-a+b\le 2d}}
                D_{\rm Ber}\left(a\,\middle\|\,(a+b)/2\right)
 \qquad(d\ge0).
$$
As in the coding note this function is continuous, $\psi(0)=\ln 2$ and $\psi(d)\le\ln2-h(d)$ on $[0,1/2]$, with $h$ the binary entropy. It vanishes on $[1/2,\infty)$.

There are nonnegative numbers $l_x(u)$ on the positive supports of $p$ and $U$, independent of all subsequent choices, satisfying
$$
 \mathbb E\sum_x p_x l_x(U)
 \ \le\ B:=\frac{H(U)}{n^2}+
     \frac{\ln(M/2^n)-\ln\Pr(\operatorname{Pois}(n)=n)}{n}.                \tag{1}
$$
Fix any $\delta>0$. For every message value $u$, choose a nonempty group $J\subseteq\operatorname{supp}p$, let $\theta=p(J)$, $L_J=\max(1,n\theta)$, and choose up to $K$ binary matrices on $[n]\times J$. All these choices may depend on $u$. If $\ln K\le nL_J(\psi(d)-\delta)$ for $K\ge1$ and $d\ge0$, then
$$
 \begin{split}
 &\Pr\left(\min_{A\text{ offered}}\frac1{n\theta}
 \sum_{i=1}^n\sum_{x\in J} p_x\mathbf1_{\{A_{ix}\ne\sigma_x(Y_i)\}}\le d
                          \,\middle|\, U=u\right)\\
 &\hspace{25mm}\le C_\delta\,\frac{\sum_{x\in J}p_x l_x(u)}{\theta}
                         +\exp(-c_\delta n).                            \tag{2}
 \end{split}
$$
Here the empty offer fails, and the constants are positive and depend only on $\delta$. We can take $n$ sufficiently large depending only on $\delta$.

In particular for **any partition chosen from the message**, with such lists and error levels for its groups, the expected $p$-mass of groups where prediction succeeds is at most $C_\delta B+\exp(-c_\delta n)$. The total size of the lists and the number of groups do not enter this conclusion. If $M=2^{n+o(n)}$ and $H(U)=o(n^2)$, then $B=o(1)$ by Stirling. Deleting the players with $l_x(u)>\sqrt B$ costs mass at most $\sqrt B$ in expectation and leaves conditional success $o(1)$ uniformly for every remaining group. For example $U$ can specify an arbitrary common predecessor. Such a player may be among the exceptions.

## The allocation

Realize each $Y_i$ independently as a uniformly selected common predecessor of $n$ independent draws from $p$, as in [the fixed point construction](strategy.tex). Let $N_{ix}$ count the occurrences of $x$ among those draws. Write $Q=\bigotimes_x\operatorname{Pois}(np_x)$, $N_i=(N_{ix})_x$ and
$$
 t_{ix}=\frac{\mathbb E[N_{ix}\mid Y_i]}{np_x},\qquad S_{ix}=\sigma_x(Y_i),
 \qquad \phi(a,b)=a\ln(a/b)-a+b .
$$
Use the continuous convention for a zero first argument and infinity if only the second argument is zero. In particular $t_{ix}=0$ when $S_{ix}=0$. The message uses only $Y^n$ and fresh randomness. Fix an order on the players, and write $\mathbb E_u$ for expectation given $U=u$. Define
$$
 \begin{split}
 c_x(u)&=\sum_i\mathbb E_u D\left(
  P_{N_{ix}\mid u,Y_{<i},N_{i,<x}}\ \middle\|\ Q_x\right),\\
 l_x(u)&=\frac{c_x(u)}{n^2p_x}
               +\frac1n\sum_i\mathbb E_u\phi(t_{ix},2S_{ix}).
 \end{split}
$$
By the chain rule, $\sum_x c_x(u)=\sum_i\mathbb E_u D(P_{N_i\mid u,Y_{<i}}\|Q)$. Averaging over messages costs at most
$$
 \sum_i I(Y_i;U,Y_{<i})-n\ln\Pr(\operatorname{Pois}(n)=n)
 \le H(U)-n\ln\Pr(\operatorname{Pois}(n)=n).
$$
Indeed $N_i$ has law $Q$ conditioned on total $n$ and, given $Y_i$, is independent of the message and the other winners. For a single input draw $X$ producing $Y_i$, the conditional density of $X$ given $Y_i$ relative to $p$ is $t_{ix}$ by symmetry. Thus
$$
 \sum_x p_x\mathbb E\phi(t_{ix},2S_{ix})
   =I(X;Y_i)-\ln2-\sum_xp_x^2
   \le \frac{\ln M}{n}-\ln2.
$$
This uses antisymmetry and independence of the $n$ input draws. It proves (1).

Two consequences of the chain rule will be useful. For the array $N_J=(N_{ix})_{i\in[n],x\in J}$ we have
$$
 D(P_{N_J\mid u}\| Q_J^{\otimes n})
 \le\sum_i\mathbb E_u D(P_{N_{i,J}\mid u,Y_{<i}}\|Q_J)
 \le \sum_{x\in J}c_x(u).                                                \tag{3}
$$
In the first inequality revealing $Y_{<i}$ makes earlier counts irrelevant, and in the second we forget earlier player coordinates outside $J$. For any law of the array, the divergence to $Q_J^{\otimes n}$ is at least the sum over $i,x$ of $np_x\phi(\mathbb E N_{ix}/(np_x),1)$, by subtracting the divergence to the product of Poisson laws with the new means. The same projection applies to any individual count.

## Success on a group

Fix $u$ and the group, put $l=\sum_{x\in J}p_xl_x(u)/\theta$, and denote the success event by $A$, of conditional probability $\alpha>0$. On $A$ take the first successful matrix, determined by $u,Y^n$. All the following laws are conditional on $u$ unless otherwise specified.

First consider $n\theta\ge1$. Given $A$ also, pick a random position $(i,x)$ independently of the data with probabilities $p_x/(n\theta)$, and at that position let $t=t_{ix}$, $S=S_{ix}$, and $T$ be the predicted bit. Under this experiment,
$$
 \begin{split}
 \mathbb E\phi(t,2S)&\le l/\alpha,\qquad \Pr(S\ne T)\le d,\\
 \phi(\mathbb E t,1)&\le l/\alpha+\frac{h(\alpha)}{\alpha n^2\theta},\\
 \mathbb E\phi(\mathbb E[t\mid T],1)&\le
      l/\alpha+\frac{h(\alpha)}{\alpha n^2\theta}+
                  \frac{\ln K}{n^2\theta}.                              \tag{4}
 \end{split}
$$
To see the last two bounds, reveal first the success flag and then, on success only, the chosen matrix index. The average divergence on the left of (3) after revealing information increases by the mutual information with the counts, at most $h(\alpha)$ and then at most $\alpha\ln K$. Discard the failure term and divide by $\alpha$. Apply the Poisson projection to each conditional law. The normalized means are expectations of $t_{ix}$ for these laws because given $Y^n$ the supplementary observations provide no information on the counts. Divide by $n^2\theta$ and use convexity, retaining only the predicted bit in the last bound.

If $l/\alpha+h(\alpha)/(\alpha n)$ is sufficiently small depending only on $\delta$, (4) is impossible. Indeed suppose this expression tends to zero along a sequence. Then $\mathbb E t\to1$ and $\mathbb E|t-2S|\to0$ by $\phi(a,b)\ge(\sqrt a-\sqrt b)^2$ and Cauchy–Schwarz. Thus $\Pr(S=1)\to1/2$. Pass to limits for $d\in[0,1/2]$ and the pair $a,b$ of probabilities of predicting one given respectively $S=1,0$. The limiting pair has $1-a+b\le 2d$. Write the left side in the last line of (4) as
$$
 \sum_{j=0}^1\phi(\mathbb E[t\mathbf1_{\{T=j\}}],\Pr(T=j)).
$$
Its lower limit is at least $D_{\rm Ber}(a\|(a+b)/2)\ge\psi(d)$ by lower semicontinuity. The upper limit is at most $\psi(d)-\delta$ by continuity, a contradiction.

For $n\theta<1$ we use the whole column of bits for each opponent $x$. Given $u,Y_{<i}$ put $b=\mathbb E[S_{ix}\mid u,Y_{<i}]$ and $t_0=\mathbb E[t_{ix}\mid u,Y_{<i}]$. We have
$$
 D_{\rm Ber}(b\|1/2)\le(2b-1)^2
 \le 12\big(\phi(t_0,1)+\phi(t_0,2b)\big).
$$
Use $\ln z\le z-1$ and the triangle inequality between $\sqrt{2b}$, $\sqrt{t_0}$ and $1$. Summing expectations, the first $\phi$ costs at most $c_x(u)/(np_x)$ by the projection in (3) and the second is bounded by the conditional expectations of $\phi(t_{ix},2S_{ix})$ by joint convexity. By the chain rule, since $Y_{<i}$ includes the earlier bits, this gives
$$
 n\ln2-H(S_{1x},\ldots,S_{nx}\mid U=u)\le 12n l_x(u).
$$
On further conditioning on success the deficit is at most $(12n l_x(u)+h(\alpha))/\alpha$ by the same flag argument. The matrix index and the column of errors determine the true bits. Therefore on success the entropy of each column is at most $\ln K$ plus the sum of its individual bit error entropies. Average over $x$ with weights $p_x/\theta$ and use concavity of $h$ to get
$$
 \ln K/n\ge\ln 2-h(d)-12l/\alpha-h(\alpha)/(\alpha n).
$$
This again bounds $l/\alpha+h(\alpha)/(\alpha n)$ below by a positive constant depending only on $\delta$.

Finally $h(\alpha)/\alpha\le1+\ln(1/\alpha)$. Thus either $\alpha\le C_\delta l$ or $\alpha\le\exp(-c_\delta n)$ for sufficiently large $n$. This proves (2). The dependence of the exceptional players on the message is essential for a uniform conditional conclusion. Take $U$ uniformly among the common predecessors of $Y^n$. By the fixed point, $U\sim p$, and $H(U)\le\ln M$. For any $u$ in its support, $\sigma_u(Y_i)=0$ for every $i$ given $U=u$. Thus any fixed nonempty subset of the support contains a player whose full column is perfectly predictable for some message. In fact $N_{iu}=0$ conditionally, giving $l_u(u)=1$.

## Finite checks

Run `make message` for the [program](message.py) and [output](message.txt). On the seven-player Paley tournament we use three messages for a pair of sampled players. They give the outcome between the two, the sum of their labels modulo seven, or a uniformly sampled common predecessor. For each of the 17 message values we test all 127 groups, offering the two most likely distinct matrices when available. We check the allocation, the count projection bounds in (3)–(4) and the entropy deficit of each column. The 4,318 tests of (4) allow either zero or one wrong bit. The checks use floating point arithmetic with tolerance $10^{-10}$. They are independent of the asymptotic proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
