# A limit on linear pattern lengths for balanced rows

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

The [sampling inequality](product.md) controls patterns on a list of independent targets. We give rectangular examples in which the estimates for a single pattern and for the sum of squared pattern probabilities both fail exponentially above the fraction
$$
 b_* = 2\ln 2-1 = 0.38629\ldots .
$$
The examples use a group of rows sharing a set of wins. They impose no tournament condition on the rows.

[Critical lengths](endpoints.md) treats the boundary by varying the core size.

## Statement

Let $\mu$ be a law on a finite set $X$ of targets, and $q$ a law on rows $y$ with winning sets $O_y\subseteq X$. Put $a_y=\mu(O_y)$ and $Q_y=\mu(\cdot\mid O_y)$. For a target list $x=(x_1,\ldots,x_h)$ and a word $\sigma\in\{-1,1\}^h$ set
$$
 Z_\sigma(x)=2^h\,q\{y:2\mathbf1_{x_i\in O_y}-1=\sigma_i\text{ for every }i\}.
$$
All logarithms are natural.

**Theorem.** Fix $b_*<\gamma\le 1$ and put $h=\lfloor\gamma t\rfloor$. For every sufficiently large integer $t$ there are finite systems with $q,\mu$ both uniform, $a_y=1/2$ for all rows, and probability measures $P_y$ satisfying
$$
 P_y\le 2Q_y^{\otimes t},\qquad \mathbb E_q P_y\le 4\mu^{\otimes t}.
$$
For some $c_\gamma>0$ these systems satisfy both
$$
 \mathbb E_{x\sim\mu^{\otimes h}} |Z_\sigma(x)-1|^2\ge e^{c_\gamma t}
 \qquad\text{for every fixed word }\sigma
$$
and
$$
 \sum_{\sigma}(2^{-h}Z_\sigma(x))^2\ge 2^{-h}e^{c_\gamma t}
 \qquad\text{for every target list }x .
$$
Thus neither (9) nor (12) in the [product note](product.md) extends to this range under the sampling hypotheses alone.

## Choosing the groups

For $0<v,a<1$ write
$$
 d(v\mid a)=v\ln(v/a)+(1-v)\ln((1-v)/(1-a)).
$$
Choose rational $0<a<1/2$, and write
$$
 r=\frac a{1-a},\qquad D=d(2a\mid a)=2a\ln 2+(1-2a)\ln(1-r).
$$
As $a\downarrow0$, $D/a\to b_*$ and $\ln(1+r)/a\to1$. We can therefore choose $a$ small enough and then a number $\beta$ with
$$
 D<\beta<\gamma\ln(1+r).
$$

Take $X=[N]$ with the uniform law $\mu$ and $N\asymp t^4$, choosing $N$ even with $aN$ integral. Independently for $1\le g\le m=\lceil e^{\beta t}\rceil$, choose a uniform $aN$-subset $A_g$ of $X$ as the core of group $g$. A row is a pair $y=(g,O)$ where $A_g\subseteq O\subseteq X$ and $|O|=N/2$. It wins on $O_y=O$. Under the uniform law $q$, the group $g$ is uniform, and within the group $O$ is uniform among the allowed sets.

For row $y$ condition $Q_y^{\otimes t}$ on the targets being distinct and at most $2at+3\sqrt t$ of them lying in $A_g$. Call the result $P_y$. Before conditioning, the count in $A_g$ has distribution $\operatorname{Bin}(t,2a)$ and the probability of a repetition is $O(t^2/N)$. By Chebyshev's inequality the conditioning event has probability at least $1/2$ for large $t$. This proves the first density bound for every choice of groups.

## Bounding the mixture

Fix a distinct $t$-tuple $x$. Let $B_g(x)$ be the density relative to $\mu^{\otimes t}$ of the average of $P_y$ within group $g$, evaluated at $x$. Write $s$ for the number of entries in $A_g$. If $s>2at+3\sqrt t$ then $B_g(x)=0$. Otherwise, with $(v)_j=v(v-1)\cdots(v-j+1)$,
$$
 B_g(x)\le 2\cdot 2^t\,\frac{((1/2-a)N)_{t-s}}{((1-a)N)_{t-s}}
 \le 2\cdot 2^s(1-r)^{t-s}\le R_t:=2\exp\left(Dt+3\sqrt t\ln\frac{2}{1-r}\right).
$$
Indeed all $t-s$ outside entries must belong to $O\setminus A_g$. The last bound uses the cutoff on $s$. Also $\mathbb E_{A_g} B_g(x)\le2$, since the unconditional $O$ is a uniform half-set and $(N/2)_t/(N)_t\le 2^{-t}$.

These variables are independent across groups for fixed $x$. The chord bound $e^{(\ln 2)z}\le 1+z$ for $0\le z\le1$ and Markov's inequality give
$$
 \Pr\left\{m^{-1}\sum_g B_g(x)>4\right\}
 \le \exp\big(-(4\ln 2-2)m/R_t\big).
$$
Since $\beta>D$, this probability is small enough to sum over all $N^t=\exp(O(t\ln t))$ tuples. Repeated entries give zero density. With probability tending to one over the groups the second density bound holds everywhere.

## Each fixed word

Write $\rho(y,z)=4\mu(O_y\cap O_z)-1$, as in the balanced case of the [product note](product.md). Since the complement of each winning set also has measure $1/2$, the probability of two rows both winning on a random target equals the probability of both losing. Hence for any word
$$
 \mathbb E_x Z_\sigma=1,\qquad
 \mathbb E_x Z_\sigma^2=\mathbb E_{y,z\sim q}(1+\rho(y,z))^h
$$
with independent rows. Within any one group the mean of $1+\rho$ for two independent rows is
$$
 4a+4(1-a)\left(\frac{1/2-a}{1-a}\right)^2=1+r.
$$
The group labels agree with probability $1/m$. Keeping these pairs and applying Jensen yields
$$
 \mathbb E_x Z_\sigma^2\ge m^{-1}(1+r)^h
 =\exp\big((\gamma\ln(1+r)-\beta)t+O(1)\big).
$$
This proves the first assertion independently of how the groups were chosen. The same calculation gives $\mathbb E_{y,z}(1+\gamma\rho(y,z))^t\ge m^{-1}(1+\gamma r)^t$, which grows exponentially since $\ln(1+\gamma r)\ge\gamma\ln(1+r)$. In particular the operator estimate (2) of the product note cannot hold with a bounded constant at $\theta^2=\gamma$.

## A bound for every list

For a fixed distinct $h$-tuple $x$, let $Z_{g,\sigma}$ be defined using only the uniform rows of group $g$. Here $\mathbb E_\sigma$ means the uniform average over the $2^h$ words. Nonnegativity gives
$$
 \mathbb E_\sigma Z_\sigma(x)^2\ge m^{-2}\sum_g\mathbb E_\sigma Z_{g,\sigma}(x)^2 .
$$
If $s$ entries of $x$ lie in $A_g$, all $s$ signs there must be positive. On the other $h-s$ entries the chance of any specified sign pattern under a random row of the group is within a factor $1+O_a(h^2/N)$ of the chance for independent signs with $\Pr(+1)=(1-r)/2$. Indeed for $j$ positives and $k$ negatives outside the core the exact probability is
$$
 \frac{((1/2-a)N)_j (N/2)_k}{((1-a)N)_{j+k}} .
$$
Replacing each falling factorial by its leading power gives the stated uniform relative error. Consequently
$$
 \mathbb E_\sigma Z_{g,\sigma}(x)^2
 \ge (1-o(1))2^s(1+r^2)^{h-s}.
$$
The factor per core entry is $2$ and the factor outside is $((1-r)^2+(1+r)^2)/2$.

Set
$$
 p=\frac{2a}{1+r}=2a(1-a),\qquad j_*=\lfloor ph\rfloor .
$$
Then $a<p<2a$, so $d(p\mid a)<D$ by monotonicity in the first argument above $a$. The probability over $A_g$ that exactly $j_*$ entries of this list lie in $A_g$ is
$$
 \pi=\binom h{j_*}\frac{(aN)_{j_*}((1-a)N)_{h-j_*}}{(N)_h}
 =\exp(-h d(p\mid a)+O_a(\ln h)).
$$
This uses the same falling factorial estimate and Stirling's formula. Since $m\pi=\exp(\Omega(t))$, a binomial lower tail bound gives probability at most $\exp(-m\pi/8)$ of fewer than $m\pi/2$ such groups. A union bound over $N^h$ lists proves this count simultaneously with probability tending to one. Fix groups for which this and the mixture bound both hold.

Using just these groups now gives
$$
 \mathbb E_\sigma Z_\sigma(x)^2
 \ge \frac{(1-o(1))\pi}{2m}2^{j_*}(1+r^2)^{h-j_*}
 =\exp\big((\gamma\ln(1+r)-\beta)t+O_a(\ln t)\big).
$$
Indeed $2a+(1-a)(1+r^2)=1+r$, and our choice of $p$ gives
$$
 p\ln 2+(1-p)\ln(1+r^2)-d(p\mid a)=\ln(1+r).
$$
Multiplying by $2^{-h}$ proves the second assertion. This extends to lists with repeats. The sum of squared pattern probabilities is the probability that two independent rows agree at every position. Deleting duplicate entries leaves this probability unchanged. Adding distinct new entries to reach $h$ positions can only decrease it, and $N\ge h$.

The group construction uses the freedom to choose separate sets of rows and targets. It gives no upper or lower bound for the minimum order of a tournament with property $S_n$.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
