# Stronger failure bounds for random relabellings

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Use the [model and notation of the first argument](permutations.md), with arbitrary fixed shifts $u_{ij}$. The games within teams are now fixed in advance. Write $L=\ln 2$. Failure means that some set of $n$ players dominates all players outside it, so the tournament fails to have property $S_n$.

In both cases below, the bijections are mutually independent and uniform. The class size bound $(1-\eta)m$ holds with a fixed $0<\eta<1$, even when there are only a few classes per team. In each case the indicated condition implies failure with probability at least $1-e^{-\Omega(n)}$.

* **Fixed matrices.** For arbitrary fixed invertible matrices, the condition is $mH\le(\min(1,2\eta)-\delta)Ln^2 2^n$ for any fixed $0<\delta<\min(1,2\eta)$. In particular, if the maximum class size is at most $m/2$, then for every fixed $0<\alpha<L$, failure holds when $mH\le\alpha n^2 2^n$. Indeed, one can take $\eta=1/2$ and then choose $\delta$ small enough.
* **Random matrices.** For each unordered pair $\{i,j\}$ with $i<j$, draw $A_{ij}$ uniformly from $\mathrm{GL}_d(\mathbb F_2)$ and set $A_{ji}=A_{ij}^T$. The draws are mutually independent and independent of all the bijections. The condition is $mH\le(1-\delta)Ln^2 2^n$ for any fixed $0<\delta<1$.

These are one-sided estimates. They give no guarantee of success above $Ln^2 2^n$.

## An example with failure for every relabelling

Take $m=n^2$ and $d=n+C$ for any fixed positive integer $C$, so $mH/(n^2 2^n)\to 2^C$. In each team partition its opponents as evenly as possible into $\lfloor\sqrt n\rfloor$ classes, giving maximum class size $o(m)$. Set every $A_{ij}=I$ and every $u_{ij}=e_1$, the first coordinate vector. Orient the teams so that the first three form a directed cycle and each beats all teams outside the cycle. Orient the remaining pairs arbitrarily. Put $c_{ij}=1$ precisely when team $i$ points to team $j$.

For each of the first three teams and each of its classes, select the player labelled $e_1$ in the corresponding bijection. Against any opponent label $v$ the left hand side of the game equation is
$$
e_1^Tv+e_1^Te_1+e_1^Tv=1.
$$
Thus the selected player beats every player in every team of that class to which its team points. Every team receives an arrow from one of the first three. For every realization at most $3\lfloor\sqrt n\rfloor$ selected players therefore dominate the entire tournament. For large $n$ enlarge the set to size $n$ to witness failure.

## Fixing the contribution of the internal games

Let $\theta$ be $\min(1,2\eta)$ in the fixed case and $1$ in the random case. Fix $0<\epsilon<\min(\eta,\delta)/100$. Choose balanced counts $t_i\le D$ exactly as in the first argument, now imposing the stronger condition $k_{ia}\le(1-\eta+\epsilon)n$ in every class. A union bound with the same hypergeometric tails works. Discard zero-weight classes and split the rest into two groups as before.

In team $i$ we draw the $t_i$ targets consecutively, allowing at least $\kappa H$ equally likely choices at each step, so the set of common internal predecessors has size at most
$$
r_i=\min\{H,\lceil(1+\epsilon)H2^{-t_i}\rceil\}.
$$
Here $\kappa>0$ is fixed. Start with all players of the team as the set $R$ of common internal predecessors of the targets chosen so far. If $|R|\le r_i$, choose any unused player uniformly. Otherwise choose uniformly among players in $R$ leaving at most $(1/2+\epsilon/(8D))|R|$ predecessors in $R$. By the mean indegree $(|R|-1)/2$, a fixed positive fraction of $R$ works. Since $|R|>r_i\ge H2^{-D}$ in this case, the number of choices suffices. The claimed final bound follows from $(1+\epsilon/(4D))^D\le1+\epsilon$. Pad the final set to exactly $r_i$ with arbitrary nontargets, according to a fixed rule, and call this $W_i(T)$. For $t_i=0$ it is the entire team.

Let $T,T'$ denote independent lists drawn by this procedure, independently of all random relabellings and matrices. The chance of at least $r$ repeated targets across the two lists is at most
$$
2^n(D/(\kappa H))^r.
$$
This follows by choosing the repeated positions of the second list and exposing its choices consecutively.

Expose the images of one list or the union of both, as appropriate. For fixed matrices an individual exposure is good with probability at least $1-e^{-\Omega(n)}$ as in the first argument. In the case of random matrices this still holds by conditioning on them.

## Estimates conditional on the target images and matrices

Fix the lists, their target images and the matrices. Assume each individual exposure is good. In each team intersect the first group's surviving set $A$ with $W_i(T)$ after removing all exposed players. In the pair calculation intersect $A'$ with $W_i(T')$ likewise. For first-group weight $K$ the new sizes are
$$
r_i2^{-K}(1+O(e^{-\Omega(n)}))
$$
outside a doubly exponentially small event, by the hypergeometric concentration in the [mask calculation](permutations.md#masks-after-exposure). This uses $r_i/H\ge2^{-D}$ and the uniformity of each individual $A$ before intersection. The overlap cannot increase. The second group remains independent and uniform conditional on its individual and joint counts. Removing additional players of the other list gives an upper bound in the pair calculation.

A list succeeds if its exposure is good and no $W_i(T)$ contains a player beating all targets outside team $i$. This implies domination since $W_i(T)$ contains all common internal predecessors. Put
$$
\lambda_i=r_i2^{-n+t_i},\qquad
\Lambda=\sum_i\lambda_i\le(1+\epsilon)mH2^{-n}+m2^{-n+D}
\le(\theta-\delta/2)Ln^2
$$
for all large $n$. In particular $\lambda_i=O(n)$ because $m\ge bn$. Conditional on a good exposure the probability of success in team $i$ is $e^{-\lambda_i+O(e^{-\Omega(n)})}$, also an upper bound when omitting the other list's exposed players. For the pair let $G_i=\sum_a g_{ia}$ be the total rank gain when the equations of the second list are added. If $G_i\ge\epsilon n$, one group has gain at least $\epsilon n/2$. The [last intersection estimate](permutations.md#last-intersection) gives conditional probability of joint success at most $e^{-2\lambda_i+O(e^{-\Omega(n)})}$. When $G_i<\epsilon n$, retain just the first-list bound. Bad individual exposures contribute zero by definition.

Let $Z$ be the probability mass of successful lists under our fixed list law given the realized bijections and matrices. Independence over teams after exposure gives
$$
\mathbb EZ=e^{-\Lambda}(1+O(e^{-\Omega(n)})),\qquad
\mathbb EZ^2\le
e^{-2\Lambda}(1+O(e^{-\Omega(n)}))
\,\mathbb E\exp\left(\sum_i\lambda_i\mathbf1_{\{G_i<\epsilon n\}}\right).
$$
Here we dropped the indicator of good exposures for the upper bound, so the expectation uses the original joint law. It remains to show that the last expectation is at most $1+e^{-\Omega(n)}$.

## Fixed matrices

Put $c=\max(1-\eta,1/2)$ and $h=1-c$, so $\theta=2h$. Condition on both lists and on the first list's images. Let $r$ be the number of repeated targets and $x=r/n$. We claim that uniformly in these data
$$
 \Pr(G_i<\epsilon n)\le 2^n 2^{-n^2(c(\theta-x)-6\epsilon)}.             \tag{1}
$$
This bound can exceed one for large $x$. To prove it, fix $i$ and use the required bijection at each source. For each class put $w_a=k_{ia}/n$, so $\sum_a w_a\le1$ and $w_a\le c+\epsilon$. Reveal the vectors of the new targets successively. As long as the total rank gain remains below $\epsilon n$, the probability of a dependence in class $a$ given the preceding images is at most
$$
 2^{(w_a+\epsilon)n}/(H-2D)\le 2^{-n(1-w_a-2\epsilon)}.
$$
Write $b_an$ for the number of dependent new vectors in class $a$. A total gain below $\epsilon n$ requires $0\le b_a\le w_a$ and $\sum_a b_a\ge1-x-\epsilon-D/n$.

We have $\sum_a(w_a-h)_+\le c-h+\epsilon$. For a single positive term use the upper bound on $w_a$, and for two or more use $\sum_a w_a\le1$. Therefore
$$
 \sum_a b_a(1-w_a-2\epsilon)
 \ge c\sum_a b_a-(c+\epsilon)(c-h+\epsilon)-2\epsilon
 \ge c(2h-x)-5\epsilon-D/n .
$$
Here $c(1-c+h)=2ch$. Multiplying the conditional bounds along each possible sequence of dependencies and taking a union bound over at most $2^n$ such sequences proves (1) for large $n$.

Each independent residual bijection affects at most $q=cm$ of the events $G_i<\epsilon n$ because of the class size bound at its source team. We use Hölder's inequality one bijection at a time, padding with a factor one of reciprocal exponent $1-s/q$ when only $s<q$ factors depend on it. This bounds the expectation of the product of nonnegative factors by the product of their $L^q$ norms. Integrating a variable replaces each affected factor by its $L^q$ norm in that variable, and taking successive norms gives the full norm. Since $\lambda_i\le(\theta-\delta/2)Ln^2/m$ for every team by the definition of $r_i$, (1) gives
$$
 \mathbb E\exp\left(\sum_i\lambda_i\mathbf1_{\{G_i<\epsilon n\}}\right)
 \le (1+u)^{1/c},\qquad u=2^{cn^2(x-\delta/4)} .                         \tag{2}
$$
The expectation here is still conditional. We used $6\epsilon+1/n<c\delta/4$.

For $x\le\delta/8$, (2) is at most $1+e^{-\Omega(n^2)}$. Otherwise its base-two logarithm divided by $n^2$ is at most $(x-\delta/4)_++o(1)$ uniformly. The probability of each such overlap is at most $2^{-xn^2+O(n\log n)}$ by the list estimate. Summing proves the required expectation bound.

## Independent uniform matrices

First fix the two lists, leaving their images and the matrices random. For a candidate team $i$ and each source $j\ne i$, use the bijection $p_{j,a_j(i)}$. Compute the rank of the first list's labels at this source and the rank of the union of both lists' labels there. Let $Q_i$ be the sum over $j\ne i$ of the increases in these ranks. These ranks are computed separately at each source, before applying any matrix or shift.

To bound the lower tail of $Q_i$ for a fixed $i$, reveal the first list's labels and then the new labels of the second list successively. At each source at most $2D$ labels are involved. Given the labels revealed so far, the probability of a fresh label lying in its current source span is at most $2^{2D}/(H-2D)$. With $r$ repeated targets, at least $(n-r-D-2\epsilon n)_+$ such dependencies are required for $Q_i<2\epsilon n$. Averaging over the lists and taking a union bound over $i$ gives
$$
\Pr(\exists i: Q_i<2\epsilon n)
\le m\sum_{r=0}^n4^n(D/(\kappa H))^r
\left(\frac{2^{2D}}{H-2D}\right)^{(n-r-D-2\epsilon n)_+}
\le e^{-(1-4\epsilon)Ln^2}.
$$
Here $r+(n-r-D-2\epsilon n)_+\ge(1-2\epsilon)n-D$. The $Q_i$ may share labels, so the argument uses only their individual tail bounds. This exceptional event costs at most $e^\Lambda$ in the expectation.

Now fix both lists and **all** their images, assuming $Q_i\ge2\epsilon n$ for every $i$. Only the matrices remain random in the rank calculation. For a single team $i$ reveal the action of its incident matrices on all the first source spans. From the second list choose $Q_i$ source labels extending bases in the separate source coordinates. Each new image under the relevant matrix, before the shift, is uniform off a subspace of dimension at most $2D$, even conditionally on the previous images revealed in this step. This follows from uniformity of an invertible linear map on a basis and independence across unordered pairs.

Track the rank gains from the chosen labels alone, which are bounded by the full rank gains. Whenever their total gain so far is below $\epsilon n$, the next shifted image belongs to the current candidate span with conditional probability at most $2^{-(\eta-3\epsilon)n}$. The bound uses a span of size at most $2^{(1-\eta+2\epsilon)n}$ and at least $2^d-2^{2D}$ possible images. At least $\epsilon n$ such occurrences are necessary for $G_i<\epsilon n$. Consequently
$$
\Pr(G_i<\epsilon n\mid\text{lists, images})\le 2^n2^{-(\eta-3\epsilon)\epsilon n^2}.
$$

With the lists and images still fixed, each event for team $i$ depends only on incident edge variables, so each independent matrix affects at most two factors. The product form of Cauchy–Schwarz gives
$$
\mathbb E_A\prod_i e^{\lambda_i\mathbf1_{\{G_i<\epsilon n\}}}
\le\prod_i
\left(1+e^{2\lambda_i}2^n2^{-(\eta-3\epsilon)\epsilon n^2}\right)^{1/2}
=1+e^{-\Omega(n^2)}.
$$
Indeed, integrate one edge at a time, replacing each of the two incident factors by the square root of the integral of its square in that edge. Successive replacements yield the full $L^2$ norms. We used $\lambda_i=O(n)$ and polynomially many teams.

In both cases $\Pr(Z>0)\ge(\mathbb EZ)^2/\mathbb EZ^2\ge1-e^{-\Omega(n)}$. Hence a dominating set of $n$ players exists with the claimed probability.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
