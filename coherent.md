# Locally consistent stars on every overlap

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order $M\ge n$ has $S_n$ if every $n$ players have a common predecessor. A **star** consists of the games of one player against everyone else. For $S\subseteq V$ let $\mathcal F_S$ comprise all games incident to $S$, with one independent fair bit per unordered pair under the reference law. Let $D(U)$ denote the common predecessors of $U$, with $D(\varnothing)=V$.

The [local star construction](localstars.md) gives laws on up to $n$ stars with exact consistency when the union of the queried sets has size at most $n$. Here we obtain consistency on **every shared game**, even when the union has size up to $2n$. For example, two disjoint $n$-sets share an entire $n$ by $n$ rectangle, on which the law below is exactly fair. This is a result about local distributions. We do not construct a tournament with $S_n$.

A [finite-difference analogue](coherent.py) checks the cancellation with integer arithmetic. It replaces the truncated powers by $\binom{z_i+k_i-1}{k_i-1}$ on nonnegative integers and truncates the largest one, two and three coordinate sums at 15, 24 and 31, respectively, in units of $1/160$. It tests the resulting face restrictions, 63 projected products and a nonzero control outside the degree range. A separate enumeration covers the 127 nonempty failure families on three stars. Run `make localstars` for the [output](coherent.txt). These examples do not enter the proof.

## The claim

Put
$$
 a_t=1+\sum_{h=1}^t 2^{-h/4},\qquad b_t=\lfloor Cn2^t a_t\rfloor,\qquad M=b_n
$$
for an absolute constant $C$ sufficiently large. Thus $1\le a_t<7$. Say that the stars on $S$ are valid, an event denoted $G_S$, when $|D(U)|\ge b_{n-|U|}$ for every $U\subseteq S$.

Put $F(r)=\max\{(r+1)^4,2^{r/32}\}$. For all sufficiently large $n$ there exist relabelling-invariant local laws, with densities $f_S$ relative to fair games on $\mathcal F_S$, for every $|S|\le n$. They have support exactly $G_S$, with $|f_S-1|\le \alpha_s=\exp[-1000nF(n-s)]$ there, $s=|S|$. For $A\subseteq S$ and $T\subseteq V\setminus S$, $|T|\le n-|A|$, they satisfy
$$
 \mathbb E[f_S\mid\mathcal F_A,\ (S\setminus A)\times T]=f_A.                \tag{1}
$$
The rectangle means the games between the indicated disjoint sets. Taking $A=S\cap S'$ and $T=S'\setminus S$ proves agreement on all common games. The positivity conclusion of part 3 of the local star construction also holds, by its proof, as detailed below.

## A signed measure on a simplex

Fix nonempty $L\subseteq S$ and integers $2\le k_i\le n+1$ for $i\in L$. We construct a finite signed measure $K_{L,k}$ on nonnegative $z_i$ of total coordinate sum at most $1/4$.

* It integrates a monomial to zero if any exponent in coordinate $i$ is strictly less than $k_i$.
* It is the unit atom at zero plus signed measures on the nonempty coordinate faces $B\subseteq L$ (the positive coordinates are exactly those of $B$). The measure there depends only on $n,B,k|_B$. If $b=|B|$ and $m=\max_{i\in B} k_i$, its total variation is at most $\exp(O(nm^2))$ with an absolute constant.
* On the support of the measure on such a face, for any $U\subseteq S$ with $U\cap B\ne\varnothing$ and $|U|=n-t$ we have
$$
 Z_U=\sum_{i\in U\cap B}z_i\ \ge\ [16(t+1)^2]^{-1}.                           \tag{2}
$$

To construct it, take the decreasing increments of
$$
 l_h=\tfrac18(h/(h+1)+h/n),\qquad 0\le h\le n.
$$
Define $\phi(z)$ as the probability that
$$
 \sum_{i\in I}(z_i+\xi_i)\le l_{|I|}\quad\text{for all } I\subseteq L ,
$$
where the $\xi_i$ are independent, each the sum of $k_i+2$ independent uniforms on $[0,1/(16n(k_i+2))]$. Thus $\phi$ equals one near zero. For nonnegative coordinates any zero coordinate can be deleted without changing the value, as every increment of $l_h$ exceeds $1/(8n)$. This also works for sufficiently small positive coordinates. The function has continuous mixed partial derivatives up to orders $k_i$ separately, bounded in absolute value at orders $r_i\le k_i$ by $\prod_i(32n(k_i+2))^{r_i}$. Indeed each differentiation can use a separate uniform convolution factor, replacing it by a difference of two translations divided by its interval length. The remaining convolution gives continuity.

In distributional notation take
$$
 K_{L,k}=\left(\prod_{i\in L}\partial_i^{k_i}\right)
 \left[\phi(z)\prod_{i\in L}\frac{(z_i)_+^{k_i-1}}{(k_i-1)!}\right].
$$
The bracketed function has compact support, so integration by parts proves the monomial assertion. By the product rule a coordinate with no derivative on $\phi$ contributes a unit atom at zero. A coordinate with $r_i\ge1$ derivatives on $\phi$ contributes on $z_i>0$ the factor
$\binom{k_i}{r_i}z_i^{r_i-1}/(r_i-1)!$ multiplying those derivatives. This proves the restriction assertion and the atom at zero. With $r=\sum_{i\in B}r_i$, integrating the power factors without the binomial coefficients over $\sum z_i\le1$ gives $1/r!$ by repeated integration. Thus the variation is bounded by
$$
 2^{bm}\max_{r\ge0}\frac{(32n(m+2))^r}{r!}\le 2^{bm}\exp(32n(m+2)).
$$
The restriction $\sum z_i\le1/4$ follows from the defining inequalities.

For the support claim on a face $B$, the mixed derivative involves each $i\in B$. A point of its support must admit some $x=z+\xi$ in the closed defining region on $B$ with $\sum_{i\in B}x_i=l_b$. Indeed take a smallest coordinate of $x$. If a proper nonempty set $I$ containing this coordinate were tight then $x_i\ge l_{|I|}-l_{|I|-1}$ there, and adjoining any outside coordinate would violate the next constraint by strict decrease of increments. Thus off the full equality some coordinate is in no tight constraint. Locally the indicator of the region is then independent of that coordinate, and its mixed distributional derivative vanishes. It also vanishes off the closed region. Convolution with the compactly supported smoothing kernels gives the claimed support inclusion. For $h=|B\setminus U|\le \min(t,b-1)$ we get
$$
 Z_U\ge l_b-l_h-(b-h)/(16n)
 \ge \tfrac18(1/(h+1)-1/(b+1))\ge [16(t+1)^2]^{-1}.
$$

## Corrections that preserve all projections

Start with $f_\varnothing=1$. Suppose the laws have been constructed on all smaller sets and put
$$
 h_0=\sum_{Y\subsetneq S}(-1)^{s-|Y|+1}f_Y .
$$
For each proper $A\subset S$ this has projection (1). Indeed $f_Y$ projects to $f_{Y\cap A}$ by induction, with extra players $(A\setminus Y)\cup T$ of size at most $n-|Y\cap A|$. These are exactly the additional opponents of $Y\setminus A$ whose games are revealed, and all other conditioning bits outside $\mathcal F_Y$ are independent. The alternating sum cancels except for the required term.

We transform any $h$ with these projections. On the configuration at which a function is evaluated, call $U\subseteq S$ a failure if $d_U=|D(U)|< b_{n-|U|}$. In inclusion-exclusion for the presence of a failure, group the nonempty families of failures by their union $L$ and the indices
$$
 t_i=\max_{U\text{ in the family},\,i\in U}(n-|U|),\qquad i\in L.
$$
Write $c_{L,\mathbf t}$ for the sum of their signs $(-1)^{\#\mathrm{family}+1}$. These functions sum to $1_{G_S^c}$, are measurable on $\mathcal F_L$, and vanish on $G_L$. Here we use **all** failures, including those with failing proper subsets.

Let $P_z$ be the averaging operator for the following random change. Independently at each outside player $y\notin S$, choose at most one $i\in L$, with probabilities $z_i$ and the remaining probability for no choice. Replace the game of $y$ against the chosen player by a fair bit. No other games change. In particular $P_0=I$. Define
$$
 \mathcal Rh=h-\sum_{L,\mathbf t}
      \int P_z(c_{L,\mathbf t}h)\,dK_{L,k}(z),\qquad k_i=t_i+2 .                  \tag{3}
$$
Consider a projection in (1) with $A\subsetneq S$. Its conditional expectation commutes with $P_z$ because both are diagonal on products of distinct independent fair signs. For $L\subseteq A$, the projection of $c_{L,\mathbf t}h$ vanishes by $c_{L,\mathbf t} f_A=0$.

Otherwise let $I=L\setminus A$ be nonempty. On a product of signs that survives the projection, the multiplier of $P_z$ is a product over outside players $y$ of
$$
 1-\sum_{i\in L:\,\{i,y\}\text{ used}}z_i .
$$
Only $y\in T$ can contribute a variable from $I$. Thus the total degree in those variables is at most $n-|A|$. But $k_i\ge n-|L|+2$ on $L$, so
$$
 \sum_{i\in I}k_i\ge |I|(n-|L|+2)>n-|L|+|I|\ge n-|A|.
$$
The monomial property annihilates each such multiplier. This proves that (3) preserves (1).

The atoms at zero in (3) leave $h1_{G_S}$. On a nonempty face $B$, group all terms with the same $t_i$ for $i\in B$, summing over $L\supseteq B$ and all the other indices. This is possible because the operator and the measure on the face depend only on $B$ and the retained indices. Denote the grouped coefficient by $c^B_{\mathbf t}$. We use three facts.

1. $|c^B_{\mathbf t}|\le2^{|B|}$. For upper bounds on the maxima at $B$, putting $-1$ for an absent player, the corresponding alternating sum is zero or one. Indeed all nonempty subfamilies of the individually allowed failures qualify. Take one finite difference per coordinate to extract the exact nonnegative maxima.
2. A nonzero value requires an actual failure of depth $v=\max_{i\in B}t_i$, where depth means $n-|U|$.
3. At a nonzero value, every failure intersects $B$. Otherwise toggling the untouched failure in a family leaves the prescribed maxima unchanged and reverses the sign. The family still contains a set incident to $B$.

## Controlling errors on invalid configurations

A single change per outside player can leave a badly deficient set still deficient. We use a weighted norm to account for the size of that deficit. Fix two sufficiently small absolute constants $\epsilon>0$ and $\delta>0$. For $t=n-|U|$ set
$$
 \theta_t=\epsilon 2^{-t/2},\qquad
 A_t=\delta\epsilon Cn\,2^{t/8},\qquad
 W_U(x)=A_t+\theta_t(b_t-d_U(x)).
$$
Let $W(x)$ be the largest $W_U(x)$ over failures, or zero on valid configurations. In particular $d_U(x)\ge b_t-W(x)/\theta_t$ for every $U$.

Write $Y$ for the random configuration after $P_z$ starting at $x$. For $U$ meeting the active face $B$, let $Z=Z_U$. The number $d_U(Y)$ is a sum of independent indicators and constants with mean at least
$$
 (1-Z)d_U(x)+\tfrac12\sum_{i\in U\cap B}z_i d_{U\setminus\{i\}}(x)-nZ.
$$
Indeed the expression without the subtraction is exact on restricting every count to players outside $S$. The missing candidates inside $S$ cost at most $nZ$. Using $\theta_t/(2\theta_{t+1})=1/\sqrt2$ and $b_{t+1}/2-b_t\ge 0.8 Cn2^{3t/4}$, we obtain
$$
 \mathbb E d_U(Y)\ge b_t-W(x)/\theta_t+0.7 Z Cn2^{3t/4}.
$$
Here $C$ is sufficiently large, and $t\le n-1$. The exponential moment of the negative count is bounded by $\exp(-(1-e^{-\theta_t})\mathbb E d_U(Y))$. Thus
$$
 \ln\mathbb E e^{W_U(Y)-W(x)}
 \le A_t+\tfrac12\theta_t^2 b_t-0.35\theta_t Z Cn2^{3t/4}
 \le -c Cn 2^{t/8}                                                        \tag{4}
$$
for an absolute $c>0$. In the first inequality we discarded $((1-e^{-\theta_t})/\theta_t-1)W(x)\le0$. To see the last step use (2), $b_t\le 7Cn2^t$, and $\inf_{t\ge0}2^{t/8}/(t+1)^2>0$. Take $\epsilon,\delta$ small enough before choosing $C$.

If $c^B_{\mathbf t}(Y)\ne0$ and $U$ is a maximizing failure at $Y$ of depth $t$, then (4) applies and
$$
 \delta\epsilon Cn2^{v/8}\le W(Y)=W_U(Y)\le (7+\delta)\epsilon Cn2^{t/2}.
$$
Hence $v\le 4t+O(1)$ where the absolute constant may depend on the fixed $\delta$. Sum (4) over the at most $2^n$ possible maximizers. For some absolute $c'>0$ this gives
$$
 \mathbb E[1_{\{c^B_{\mathbf t}(Y)\ne0\}}e^{W(Y)-W(x)}]
 \le 2^n \exp[-c' Cn2^{v/32}].                                             \tag{5}
$$
In particular the extra offset in $W_U$ pays for corrections with large interpolation orders even if the maximizing failure is different from the one defining $v$.

Use the norm $\|h\|_*=\max_x e^{-W(x)}|h(x)|$. For given $v$ there are at most $2^n(v+1)^n$ choices of $B$ and retained indices, the coefficient is bounded by $2^n$ and the measure has variation $\exp(O(n(v+2)^2))$. Each $v\ge n-s$. Combining these estimates with (5), and then increasing the fixed $C$, proves
$$
 \|\mathcal Rh-h1_{G_S}\|_*
 \le e^{-5000nF(n-s)}\|h1_{G_S^c}\|_* .
$$
Indeed $2^{v/32}/F(v)$ has a positive infimum on nonnegative integers. The constants are not optimized.

Iterate $\mathcal R$ starting at $h_0$. The norm of the invalid part decreases geometrically, and convergence in this norm is pointwise for each fixed $n$. On the valid part the norm is the ordinary supremum norm. The initial function has supremum norm at most $2^{s+1}$ and on the valid part it differs from one by at most $2^s\alpha_{s-1}$. The geometric sum changes it there by at most $2^{s+2}\exp[-5000nF(n-s)]$. The total error is at most $\alpha_s$ because $F(r+1)\ge F(r)+1$ (where the exponential dominates, its increment is already greater than one). Thus the limit is positive on the valid part and zero elsewhere. Normalization follows by taking $A=T=\varnothing$ in (1). All steps commute with relabelling, completing the induction.

## Positivity and scope

As in part 3 of [the local star proof](localstars.md), after fixing any valid $p$ stars, the conditional moment matrix for arbitrary functions of at most $d$ additional stars per term is positive semidefinite for $3d+p\le n$. An alternative sufficient condition is $d\ge1$ and $p+2d+64\log_2 d\le n$. To apply that proof, the only other input besides consistency and the density estimate is the fair probability bound (7) there on intersections of star supports. Indeed with the other stars and up to $n$ extra games fixed, a minimal failure involving a fresh player at depth $t$ requires its proper subset obtained by dropping that player to have at least $b_{t+1}$ predecessors. At least $b_{t+1}-2n$ give independent fair chances. The gap in mean is at least $0.7 Cn2^{3t/4}$, and the lower comparison has mean at most $7 Cn2^t$. Thus the Chernoff exponent is at least $0.03 Cn2^{t/2}$, exceeding $10^6nF(t)$ for a sufficiently large absolute $C$. This gives the requisite estimate with the stronger exponent $F$.

In the notation of that argument, the representatives for functions on $H,H'\in\mathcal H$ can now be changed even when $p+3d>n$. Two choices of representatives involve two sets of at most $p+2d$ stars, both containing the games of $H,H'$ and the fixed stars. By (1) their expectations conditional on the fixed data agree. The fair orthogonal decomposition and the error bound are unchanged. With $r=n-p$, the factor lost in the last step is at most
$$
 5\exp(10nd^2-1000nF(r-2d)).
$$
It is less than one both when $r-2d\ge d$ and when $r-2d\ge64\log_2 d$.

Consequently even agreement on all common games of two such observations and the specified positivity can hold at order $O(n2^n)$. This does not assert that the laws extend jointly to a single random tournament. Such an extension would solve the upper-bound side of Schütte's problem at this order.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
