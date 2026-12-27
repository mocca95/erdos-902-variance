# Higher powers on the common predecessors of a long prefix

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order $M\ge n$ has property $S_n$ if every $n$ players have a common predecessor. Let $f(n)$ be the minimum such order. Write $D(P)$ for the common predecessors of a list $P$, $O_y$ for the opponents beaten by $y$, and $\nu_i=\min_{|P|=i}|D(P)|$. A repeated target does not invalidate this lower bound, by padding. All norms on finite probability spaces are in $L^2$. The results constrain the whole set of players on the rows $D(P)$. They leave the order of growth open.

## A test using independent probes with different laws

Fix a nonempty set $F$ of rows and an integer $1\le t\le n$. In applications $F=D(P)$ with $|P|=n-r$, and $t$ can exceed $r$. Choose probability laws $p_i$ on $F$, $1\le i\le t$, averaging to the uniform law $\mu$ of $F$. Put $\lambda=\bigotimes_i p_i$ and
$$
 a_{iy}=p_i(O_y),\qquad a_y=\mu(O_y),\qquad w_y=\prod_i a_{iy}.
$$
Suppose $a_y\le b$ for all $y$, where $1/2\le b<1$. In $L^2(\lambda)$ define
$$
 v_y(x)=w_y^{-1/2}\mathbf 1_{\{x_i\in O_y\ \forall i\}},
$$
using zero when $w_y=0$. Let $B$ be the orthogonal projection onto the sum of all coordinate degrees $k$ with $|k-t/2|\le t^{2/3}$. A term on a particular set of coordinates depends only on those coordinates and has zero mean in each of them. Let $V$ be any subspace of this band of dimension $d$. Put $L_y=\tfrac12\sum_i(a_{iy}-b)^2$.

**Stratified test.** If $b\le 1/2+\tfrac12 t^{-1/3}$, then
$$
 \frac1M\sum_y e^{-L_y}\operatorname{dist}(Bv_y,V)^2
 \ge \frac{\nu_t}{M b^t}(1-\sqrt{d b^t})_+^2-2e^{-t^{1/3}/2}. \tag{1}
$$
The sharper weights $w_y/b^t$ can replace $e^{-L_y}$. In particular, if the left side is small enough to violate the inequality, some player must beat more than a fraction $b$ of the rows. For $F=D(P)$ this player as a new target then leaves fewer than $(1-b)|F|$ predecessors.

**Proof.** Let $f_1,\ldots,f_d$ be an orthonormal basis of $V$ and $H(x)=\sum_j |f_j(x)|^2$. The projection $\Pi v_y$ onto $V$ has absolute value at most $\sqrt{H(x)}$ on every atom of $\lambda$, since $\|v_y\|\le1$. For each atom $x$ at least $\nu_t$ players beat all its entries. Each such $y$ has $w_y>0$, and $w_y\le b^t$ by the arithmetic-geometric mean inequality. On these pairs
$$
 w_y|(I-\Pi)v_y(x)|^2\ge(1-\sqrt{b^t H(x)})_+^2.
$$
Integrating and using Jensen with $\int H=d$ gives
$$
 \sum_y w_y\operatorname{dist}(v_y,V)^2\ge \nu_t(1-\sqrt{d b^t})_+^2. \tag{2}
$$
The omitted squared mass $\|(I-B)v_y\|^2$ for $w_y>0$ is the probability that a sum of independent Bernoulli variables of means $1-a_{iy}$ falls outside the band. Indeed each normalized indicator in the tensor has constant part of squared norm $a_{iy}$. If $|a_y-1/2|\le t^{-1/3}/2$, Hoeffding bounds this probability by $2e^{-t^{1/3}/2}$. Otherwise $a_y<1/2-t^{-1/3}/2$, so $w_y/b^t\le e^{-t^{2/3}}$. By orthogonality the omitted squared mass subtracts exactly from the squared distance in (2). Finally $\ln a\le \ln b+(a-b)/b-(a-b)^2/2$ on $(0,1]$. Summing gives $w_y/b^t\le e^{-L_y}$, proving (1).

## A test in a single homogeneous degree

For this test all probes have law $\mu$. Write
$$
 u_y=\frac{\mathbf1_{O_y}-a_y}{\sqrt{a_y(1-a_y)}}\quad (a_y>0),
 \qquad u_y=0\quad(a_y=0).
$$
Fix $2\le j\le t$. Let $H_j$ be the space of symmetric functions on $F^j$ with zero average in every coordinate, with the product law $\mu^j$. Define
$$
 N=\binom tj,\quad
 C=\max_{0\le i\le j}\frac{\binom ji}{\binom ti(1-b)^i},\quad
 D=N\left(\frac{1-b}{b}\right)^j.
$$
Then for every $d$-dimensional subspace $V\subseteq H_j$,
$$
 \frac1M\sum_y\operatorname{dist}(u_y^{\otimes j},V)^2
 \ \ge\ \frac{\nu_t}{M b^t C}(1-\sqrt{d/D})_+^2. \tag{3}
$$
Here $C=1$ whenever $j\le (1-b)t$. This bound concerns the actual powers of the centered traces and their approximation in mean square. No selection of a law on the whole vertex set is required.

**Proof.** For $f\in H_j$ let $Uf(x)=N^{-1/2}\sum_{|J|=j}f(x_J)$, where $x\in F^t$. Distinct terms are orthogonal under $\mu^t$ by averaging a coordinate present in just one, so $U$ is an isometry. For $a=a_y>0$ let $Q=\mu(\cdot\mid O_y)$ and $\rho=\sqrt{(1-a)/a}$. The restriction estimate needed here is
$$
 \|Uf\|_{L^2(Q^t)}^2\le N\rho^{2j} C\|f\|_{L^2(\mu^j)}^2. \tag{4}
$$
To prove it, split the mean-zero space of one probe orthogonally into the line of $u_y$, the mean-zero functions supported on $O_y$, and those supported off $O_y$. Tensors involving the third space vanish under restriction. Group the remaining terms by the number $i$ of coordinates from the second space. By symmetry each group is of the form
$$
 f_i(x)=\binom ji^{-1/2}\sum_{|I|=i} g_i(x_I)\prod_{k\notin I}u_y(x_k),
$$
where $g_i$ is symmetric in the $i$ coordinates of the second space. In particular $\|f_i\|^2=\|g_i\|^2$ under the original laws, and $g_0$ is scalar. On restriction $u_y=\rho$. Each $i$-subset of $[t]$ occurs in $\binom{t-i}{j-i}$ terms of $Uf_i$. Different subsets and different $i$ remain orthogonal under $Q^t$ since $g_i$ still has zero conditional means. Its squared norm becomes $a^{-i}\|g_i\|^2$. Consequently
$$
 \|Uf_i\|_{L^2(Q^t)}^2
 =N\rho^{2j}\frac{\binom ji}{\binom ti (1-a)^i}\|g_i\|^2.
$$
Summation proves (4). The ratio in $C$ is at most $(j/(t(1-b)))^i$.

Let $h_y=(I-\Pi)u_y^{\otimes j}$ for projection $\Pi$ onto $V$, and set $H(x)=\sum_{k=1}^d |Uf_k(x)|^2$ for any orthonormal basis $f_k$ of $V$. When $y$ beats every target in $x$, the unprojected value is $\sqrt N\rho^j$, and $|U\Pi u_y^{\otimes j}(x)|\le\sqrt{H(x)}$. Therefore
$$
 \frac{|Uh_y(x)|^2}{N\rho^{2j}}\ge (1-\sqrt{H(x)/D})_+^2.
$$
Sum over the at least $\nu_t$ such players for each $x$ and integrate in $\mu^t$. For each $y$ the integral on the event that it beats all entries is at most $a_y^t C\|h_y\|^2$ by (4). Jensen gives (3), since $\int H=d$.

## Bias summed over the lengths near $n$

Assume $S_n$ and suppose that for some fixed $u>0$,
$$
 \nu_k\ge M 2^{-k}(1-k/n)^u\qquad (k\le n/2).
$$
This holds at record lows of $f(n)/(n^u2^n)$ by the argument in the [stratification note](strata.md). Write $m_r=\nu_{n-r}$ and
$$
 \delta_r=1-2m_{r-1}/m_r,\qquad 2\le r\le n.
$$
Greedy halving gives $\delta_r\ge0$. Every $n-1$ targets have at least $n+1$ predecessors, since otherwise a target beating those predecessors could be appended using $S_n$. Thus
$$
 \sum_{r=2}^n\delta_r\le\ln\frac{M}{(n+1)2^{n-1}}. \tag{5}
$$
For each $r$ take any minimizing prefix $P$ of length $n-r$ and $F=D(P)$. Every player beats at most $b_r=(1+\delta_r)/2$ of $F$, since the members of $F$ beating that player still number at least $m_{r-1}$. These facts provide both directions needed in (1) and (3).

Fix $A,K>0$ and take $R\to\infty$ with $R^2=o(n)$. For every $R\le r\le n/R$ set $t=\lceil Ar\rceil$. Use either of the following errors $E_r$, allowing all choices to vary with $r$.

* Use the left side of (1) with $b=b_r$ and any $d\le 2^t/t$.
* Use the left side of (3) at $j=\lfloor t/2-\sqrt t\rfloor$ with any $d\le 2^t/t^{3/2}$.

Then
$$
 \boxed{\quad\sum_{R\le r\le n/R}\frac1r\min\{\ln(1/E_r),AK\}
 \le A\ln\frac{M}{(n+1)2^{n-1}}+o(1).\quad} \tag{6}
$$
We use $\ln(1/0)=+\infty$. For the second error $a_y<1$ since $m_{r-1}\ge1$.

Indeed, where $r\delta_r>K$ the clipped logarithm is already bounded by $Ar\delta_r$. Otherwise $b_r=1/2+O_K(1/r)$, giving $db_r^t=O_{A,K}(1/t)$ in the first case. In the second, $C=1$ for large $r$, and $D\gg_{A,K} 2^t/\sqrt{t}$ by Stirling. In both cases
$$
 E_r\ge e^{-Ar\delta_r}\big(1-O_{u,A,K}(r/n+r^{-1/2})\big).
$$
Here we used $t\ln(1+\delta_r)\le Ar\delta_r+K/r$ and $e^{-Ar\delta_r}\ge e^{-AK}$. This also absorbs the exponentially small term in (1). After division by $r$ the errors sum to $O_{u,A,K}(1/R+1/\sqrt R)$. Apply (5).

For example, take $R=\lceil(\ln n)^2\rceil$. If $M=n^{1+o(1)}2^n$ at such records, then for every fixed $A>0$ and $\epsilon>0$ the sum of $1/r$ over levels at which **any** permitted approximation has error below $1-\epsilon$ is $o(\ln n)$. The choices can be made separately at each level, so the quantifier covers every minimizing prefix and every stratification there. Even at $M=O(n^2 2^n)$ some level must have all the errors at least $e^{-A-o(1)}$ by taking $K>1$. At these levels the ambient number of rows is at most $M 2^{r-n}=2^{r+o(r)}$, so taking $A$ large tests ranks larger than any prescribed fixed power of the number of rows.

Conversely, an upper bound $E_r\le e^{-A}$ for some choice at every level in the displayed interval gives $M\gg n^2 2^n/R^2$ by (6) with $K\ge1$. With a fixed sufficiently large $R$ the proof has an $O_{A,K,u}(1)$ error instead of $o(1)$ and gives the full lower order $n^2 2^n$ under that additional hypothesis. The missing step is to produce such approximations, or to exploit the large residuals directly. A large number of linearly independent high powers by itself does not give a target with extra wins.

## Finite checks

The [independent finite calculations](powers.py) expand unnormalized symmetric tensors in the centered indicator and a contrast supported on its winning set. They verify the restricted Gram matrix for the $j+1$ symmetric tensors of those two contrasts, including the off-diagonal zeros, in 28 cases with $2\le j\le3$ and $2\le t\le5$. They also check (2) and (3) for all subspaces spanned by one of the tested row vectors in four Paley examples. The lower bound in (3) is zero in the two cases with $j=t$ and $d=1$. The [output](powers.txt) is supplementary.
