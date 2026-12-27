# A uniform spectral bound from common predecessors

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament on $M\ge n$ vertices has $S_n$ if every $n$ vertices have a common predecessor, a player beating all of them. Write $f(n)$ for the minimum possible order. The sign of a game is $1$ on a win, $-1$ on a loss, and zero on the diagonal.

## A rectangular inequality

Let $S(x,y)\in[-1,1]$ be a real matrix with finite row and column probability spaces $(X,\mu)$ and $(Y,\nu)$. Discard points of zero mass. Use the operator $S:L^2(\nu)\to L^2(\mu)$ given by
$$
 Sg(x)=\int S(x,y)g(y)\,d\nu(y).
$$

**Theorem.** Suppose $L$ is a positive integer and $d\ge 1/L$. Assume $S1\le d$ pointwise and for all lists of columns $y_1,\ldots,y_s$, allowing repetitions,
$$
 \int\prod_{j=1}^s(1+S(x,y_j))\,d\mu(x)\ge1-sd\qquad(1\le s\le L).
$$
Then
$$
 \|S\|_{2\to2}^2\le8192d. \tag{1}
$$

For a tournament take any probability $p$ on all vertices and give **both** sides the law $p$. For $1\le s\le L\le M$ let $\rho_s$ be the least $p$-mass of the common predecessors of any $s$ distinct targets from the original tournament. Take
$$
 d=\max\left\{1/L,\max_{1\le s\le L}(1-2^s\rho_s)/s\right\}.
$$
Every list of $s$ columns can be padded after removing repeats to give an $s$-set in the original tournament. On its common predecessors the product is $2^s$, and elsewhere the product is nonnegative. The one-target bound gives $S1(z)=1-p_z-2p(\{x:x\text{ beats }z\})\le d$.

Under [the multiplicity hypotheses of the stratified sampling note](strata.md), $\rho_s\ge2^{-s}(1-s/n)^u$ for the uniform law, fixed $u>0$, $n\ge2$ and $s\le L=\lfloor n/2\rfloor$. Here $d\le\max(3,u)/n$, by $1-(1-v)^u\le\max(1,u)v$ for $0\le v\le1$. Thus the ordinary sign matrix divided by $M$ has largest singular value $O_u(1/\sqrt n)$. The previous bound had a factor $\sqrt{\ln\ln n}$. The final section shows that the new scale cannot be improved under these multiplicity hypotheses alone.

These hypotheses hold at every record low of $f(n)/(2^n n^u)$ for a tournament of least order $f(n)$ satisfying $S_n$. Each set of common predecessors of $s$ targets must itself induce a tournament satisfying $S_{n-s}$, by appending targets within that set. It has at least $n-s$ members, since otherwise one could append them all and pad. For each fixed $u>2$ the classical upper bound gives infinitely many such records.

## A bounded complex test

Write $a=S^*1$, $b=S1$, $K=S^*S$ and $k=\|S\|_{2\to2}^2$. The one-target bound implies $a\ge-d$. Since $b\le d$ and the means coincide,
$$
 -d\le\int a\,d\nu=\int b\,d\mu\le d,\qquad
 \int a_+\,d\nu,\int b_-\,d\mu\le 2d,\qquad
 \int |a|\,d\nu,\int |b|\,d\mu\le3d .
$$
Here positive and negative parts are nonnegative. We leave the measure implicit in what follows, using $\mu$ on rows and $\nu$ on columns.

Fix any column $z$ and integer $t\ge1$ with $t+1\le L$ and $td\le1$. For every real $g$ with $\|g\|_2\le1$ and $\|g\|_\infty\le\sqrt t$ and every $0<e\le1/4$ we claim
$$
 e\sqrt t(1-e^2)|Kg(z)|
 \le a_+(z)+11.5td+10e^2tk .                                      \tag{2}
$$
Set $w_y(x)=1+S(x,y)$ and draw $X_1,\ldots,X_t$ independently from $\nu$. Define
$$
 F_z=\int w_z(x)\prod_{j=1}^t w_{X_j}(x)\,d\mu(x).
$$
The multiplicity bound gives $F_z\ge1-(t+1)d$ even for repeated columns, by hypothesis. Also
$$
 \mathbb E F_z=\int w_z(1+b)^t\le(1+a(z))\exp(td)
 \le1+a_+(z)+4td.
$$
Here $1+a(z)\le2$ and $\exp(v)\le1+2v$ for $0\le v\le1$.

Write $h=g-\int g$ and set
$$
 \phi(y)=\sqrt{1-e^2 h(y)^2/t}+i e h(y)/\sqrt t,\qquad c=\int\phi .
$$
We have $|h|\le2\sqrt t$, $\|h\|_2\le1$, $|\phi|=1$, $1-e^2/t\le c\le1$ with $c$ real, and $\|\phi-c\|_2^2=1-c^2\le 2e^2/t$. Since $\mathbb E\prod_j\phi(X_j)=c^t$ is real, subtracting the constant lower bound for $F_z$ gives
$$
 \left|\operatorname{Im}\mathbb E\left[F_z\prod_j\phi(X_j)\right]\right|
 \le a_+(z)+6td.                                                 \tag{3}
$$

The expectation in (3) equals
$$
 \int w_z\left(c(1+b)+S(\phi-c)\right)^t .
$$
At each point, both $c(1+b)$ and $c(1+b)+S(\phi-c)=\int w_y(\cdot)\phi(y)\,d\nu(y)$ have modulus at most $1+d$. Taylor expansion of the $t$-th power along their connecting line segment shows that the imaginary part differs from
$$
 e\sqrt t\,c^{t-1}\int w_z (1+b)^{t-1}Sh
$$
by at most $t^2\exp(td)\|S(\phi-c)\|_2^2\le6e^2tk$. The factor $2$ in $w_z\le2$ cancels the Taylor factor $1/2$. For $t=1$ the remainder vanishes.

Removing $(1+b)^{t-1}$ costs at most $7et\sqrt{dk}\le 3.5td+3.5e^2tk$. Indeed, its difference from one is bounded both by $2$ and by $2t|b|$, by Bernoulli’s inequality for $b\le0$ and the exponential estimate above for $b\ge0$, hence has squared norm at most $12td$. Apply Cauchy–Schwarz and $\|Sh\|_2\le\sqrt k$. Finally
$$
 \left|\int w_z Sh-Kg(z)\right|
 \le \left|\int a g\right|+\left|\int g\right|\left|\int a\right|+\left|\int g\right||K1(z)|
 \le 3\sqrt t\,d+4d
$$
because $K1=S^*b$. This costs at most $7etd\le2td$ after multiplying by the coefficient. Together with $c^{t-1}\ge1-e^2$, these bounds prove (2).

## Applying a different test at every column

It suffices to consider $k>8d$. Let $f$ be a real unit eigenvector of $K$ with eigenvalue $k$. Then $k|f(z)|=|Kf(z)|\le\|Sf\|_2=\sqrt k$. Order the columns by increasing $|f|$, resolving ties arbitrarily. For each $z$ set
$$
 t_z=\max(1,\lceil f(z)^2\rceil),\qquad
 g_z(y)=
 \begin{cases}
 f(y) & y\text{ before }z,\\
 f(z)/2 & y=z,\\
 0 & y\text{ after }z .
 \end{cases}
$$
Since $k\le1$ and $k>8d$, we have $t_z+1\le 1/k+2<1/d\le L$ and $t_zd\le1$. The hypotheses of (2) hold with $g_z$ and $t_z$. Moreover $\int t_z\,d\nu(z)\le2$. Symmetry of the kernel $K(z,y)=\int S(x,z)S(x,y)\,d\mu(x)$ gives the exact identity
$$
 \int f(z)(Kg_z)(z)\,d\nu(z)=\tfrac12\langle f,Kf\rangle=k/2.
$$
Every distinct pair contributes once and every diagonal term contributes half. Since $\sqrt{t_z}\ge|f(z)|$, integration of (2) yields
$$
 e(1-e^2)k/2\le25d+20e^2k .
$$
Choosing $e=1/80$ gives $k\le (25600000/3199)d<8192d$.

## Thin sets of columns

Assume the same uniform multiplicity hypotheses and $S_n$. Write $\nu_j$ for the minimum number of common predecessors of $j$ distinct targets among the $M$ players, with $\nu_0=M$. Let $F$ be the common predecessors of any minimizing list of $n-r$ distinct targets, $1\le r\le n$. Use all players as rows and only $F$ as columns, taking uniform probability on each side. Then
$$
 \frac{\|S_{X,F}\|_{\rm ordinary}^2}{M|F|}
 \le8192\max\{\max(3,u)/n,\delta_r\},\qquad
 \delta_r=1-2\nu_{n-r+1}/\nu_{n-r}.
$$
Indeed, the product lower bound is unchanged. For every row, at least $\nu_{n-r+1}$ members of $F$ beat it by appending that player and padding if necessary. Thus its mean sign is at most $\delta_r$. This argument avoids the loss of $M/|F|$ from simply restricting the square matrix estimate. It does not control intersections of $n$ such columns.

## Sharpness of the spectral scale under the multiplicity hypotheses

Fix $u>0$ and put $\alpha=\min(1,u)$. Write $D(T)$ for the set of common predecessors of $T$. There are tournaments of order $M=(256\alpha^{-2}+o(1))n^2 2^n$ satisfying $S_n$ and
$$
 |D(T)|\ge M2^{-s}(1-\alpha s/n)\qquad (s=|T|\le n)
$$
whose normalized sign matrices have operator norm at least $\sqrt\alpha/(24\sqrt n)$.

For $u<1$ concavity gives $1-\alpha s/n\ge (1-s/n)^u$, and for $u\ge1$ this follows from $\alpha=1$.

Round $256\alpha^{-2}n^2 2^n$ up to a multiple of three. Partition the vertices equally into $A,B,C$. Orient games independently with expected sign $\theta=\sqrt\alpha/(4\sqrt n)$ along the cycle $A$ to $B$ to $C$ to $A$, and expected sign zero within a part. Write $a_{xy}$ for the expected sign with $a_{xx}=0$. For fixed $T$, $|T|=s$, the count of common predecessors is a sum of independent indicators over candidates outside $T$. Its mean $\mu_T$ satisfies
$$
 \frac{2^s\mu_T}{M}
 \ge \frac1M\sum_x\prod_{y\in T}(1+a_{xy})-\frac{s2^s}{M}
 \ge \exp(-s\theta^2)-\frac{s2^s}{M}
 \ge 1-\frac{\alpha s}{8n}.
$$
The second step uses $\ln(1+v)\ge v-v^2$ for $|v|\le1/2$, the zero column means and Jensen's inequality. For $1\le s\le n$, the probability of having at most $M2^{-s}(1-\alpha s/n)$ common predecessors is at most
$$
 \exp\left(-M2^{-s}(7\alpha s/(8n))^2/2\right)
 \le\exp(-98s^2 2^{n-s}).
$$
This follows by the lower Chernoff bound, using that $(u-a)^2/u$ increases for $u\ge a\ge0$. Since $s2^{n-s}\ge n$ and $\ln M\le n$ for large $n$, the union bound tends to zero, including the zero threshold at $s=n$. The mean sign on $A\times B$ exceeds $\theta/2$ with probability tending to one by independence. Testing with the normalized indicators of $A$ and $B$ gives norm at least $\theta/6$.

This proves optimality of the order under the stated multiplicity hypotheses. It does not address the best constant or optimality for tournaments of minimum order.

## Exact checks

The [finite checks](phase.py) compare the triangular identity on all $2\times3$ matrices with entries in $\{-1,0,1\}$ using three vectors and fixed nonuniform weights. They also compare both complex expectations by direct enumeration and by factoring across the draws, using rational points of the unit circle. The [output](phase.txt) includes 480 such comparisons for 40 rectangular matrices, three lengths and four choices of the fixed column. For $L=t+2$ the program computes a valid $d$ from all lists up to length $t+1$, since the last length is automatic. In the 240 cases with $td\le1$ it checks the subtraction in (3), including 72 with strictly positive lower bound. Run `make phase` to reproduce them. These checks are independent of the proof.

The theorem constrains arbitrary tournaments by their multiplicities but does not determine the order of growth of $f(n)$. OpenAI Codex (GPT-6) developed and drafted this proof under the submitter's direction.
