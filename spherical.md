# A dimension threshold for random geometric tournaments

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

For $M\ge n$ write $S_n$ for the property that every $n$-set of players has a common predecessor, a player who beats them all. Consider the following attempt to construct an $S_n$ tournament with dependent games. Let $d\ge 2$ be even, choose an orthogonal matrix $J$ with $J^T=-J$, and give the $M$ players independent standard Gaussian vectors $g_i$ in $\mathbb R^d$. For distinct players orient

$$
 i\to j \quad\Longleftrightarrow\quad g_i^T J g_j>0.
$$

One may use independent uniform points of the unit sphere instead, since the lengths do not affect the games. One choice of $J$ rotates each coordinate plane through a right angle. The choice of such a fixed $J$ has no effect on any estimate below.

## Result

Write $L=\ln 2$, $k=2/\pi$ and $s=n^2/\sqrt d$. All limits are as $n\to\infty$. Each threshold assertion uses strict inequalities.

1. If $s\to s_0\in[0,\infty)$ and $M/(n^2 2^n)\to c$ is finite, the probability of $S_n$ tends to zero for $c<C(s_0)$ and to one for $c>C(s_0)$, where
   $$
   C(s_0)=\max_{0\le a\le \sqrt L}(L-a^2)\exp(k a s_0).
   $$
   In particular $C(0)=L$, and $C(s_0)>L$ whenever $s_0>0$.
2. If $d/n^2\to\infty$ and $d/n^4\to0$, the threshold is
   $$
   \ln\frac{M}{n^2 2^n}=(k\sqrt L+o(1))s.
   $$
   More precisely, assume $\ln M=Ln+o(n)$. A limsup of the left side divided by $s$ strictly below $k\sqrt L$ gives failure with high probability. A liminf strictly above it gives success with high probability.
3. For each fixed $K>0$, if $d\le K n^2$, some $\kappa(K)>0$ gives failure with high probability for every $n\le M\le 2^n e^{\kappa(K)n}$.

Consequently **every sequence of dimensions** gives failure with high probability if $n\le M\le (L-\epsilon)n^2 2^n$ for fixed $\epsilon>0$. This follows by subsequences, splitting off $M<2^n/n$ first. In the latter range even a fixed set of $n$ targets has expected number of common predecessors at most $1/n$. This is an obstruction for a random construction. It neither rules out specially chosen configurations nor gives a general lower bound for Schütte's problem.

The maximum in the first assertion is attained at $a=Lk s_0/(1+\sqrt{1+Lk^2s_0^2})$, by differentiation. For $d\sim n^4$ this gives $C(1)\approx 0.74189765$. The [program](spherical.py) checks 11,500 rational instances of the joint exponential bound identities and makes floating-point comparisons for trivariate orthants and the threshold. The [saved results](spherical.txt) are illustrative. No computations enter the proof.

## The Gaussian probability for a fixed list

Given the labels of a set $A$, let $p_A$ be the probability that a fresh player beats every member of $A$. Orthogonality of $J$ gives
$$
 p_A=\Pr\{Z\cdot g_i>0\ \forall i\in A\},
$$
where $Z$ is a standard Gaussian vector independent of the labels. For $m=|A|$, write $I+E$ for the matrix of inner products of the $g_i/\sqrt d$ with $i\in A$. Uniformly for $\|E\|_{\rm op}\le 1/10$ one has
$$
 \ln(2^m p_A)=
 \frac{\mathbf1^T E\mathbf1-\operatorname{tr} E}{\pi}
       + O(m\|E\|_{\rm op}^2).                                      \tag{1}
$$

To see this, put $H=I-(I+E)^{-1}$ and $F(x)=|x|^T H |x|/2$, with absolute values coordinatewise. Gaussian integration on the positive orthant yields
$$
 2^m p_A=\det(I+E)^{-1/2}\,\mathbb E e^{F(X)}
$$
for a standard $m$-dimensional Gaussian $X$. Jensen gives the lower bound $\ln\mathbb E e^{F(X)}\ge\mathbb EF(X)$. For the reverse estimate take an independent copy $Y$ and interpolate $U_\theta=Y\cos\theta+X\sin\theta$ for $0\le\theta\le\pi/2$. Jensen first in $Y$ and then in $\theta$ gives
$$
 \mathbb E e^{F(X)-\mathbb E F(X)}
 \le \mathbb E e^{F(X)-F(Y)}
 \le \frac2\pi\int_0^{\pi/2}
 \mathbb E e^{(\pi/2)\nabla F(U_\theta)\cdot U'_\theta}\,d\theta
 =\mathbb E e^{(\pi^2/8)\|\nabla F(X)\|^2}.
$$
The path is piecewise smooth almost surely and $U_\theta,U'_\theta$ are independent standard Gaussians for fixed $\theta$. The gradient norm is at most $\|H\|_{\rm op}\|X\|$. Thus the logarithm on the left is $O(m\|H\|_{\rm op}^2)$ by the Gaussian integral. Finally
$$
 2\mathbb EF(X)=k\mathbf1^T H\mathbf1+(1-k)\operatorname{tr}H.
$$
Expanding $H$ and $\ln\det(I+E)$ to first order proves (1).

## Uniform approximation when $d/n^2\to\infty$

For $|A|=n$ write
$$
 T_A=\frac{\|\sum_{i\in A}g_i\|^2}{nd},\qquad
 a_A=\frac{(1-T_A)\sqrt d}{2n}.
$$
For each fixed $B>0$ we can require a list of $m\le 2n$ distinct indices to satisfy
$$
 \|E\|_{\rm op}\le C_B n/\sqrt d,\qquad
 |\operatorname{tr} E|\le C_B n^{3/2}/\sqrt d.                       \tag{2}
$$
Call this event regularity. Its failure probability for a given list is at most $e^{-Bn^2}$ for large $n$. Indeed each quadratic form of $I+E$ at a fixed unit vector has law $\chi^2_d/d$. Apply the chi-square exponential bound to a $1/4$-net of at most $9^m$ points. The supremum over the net bounds half the operator norm of $E$. The trace of $I+E$ has law $\chi^2_{md}/d$, with the second estimate also following by the exponential bound. In detail the tail estimate for $|\chi^2_r-r|>u$ is $2\exp(-c\min(u^2/r,u))$ by the moment generating function. For the trace use $u=C_B n^{3/2}\sqrt d$.

For a regular $n$-set (1) gives
$$
 \ln(2^n p_A)=-k a_A s+o(s),                                         \tag{3}
$$
uniformly, since $n^{3/2}/\sqrt d=o(s)$ and $n^3/d=o(s)$. Also $|a_A|\le C_B/2$. For any regular list of size $m\le 2n$, (1) yields $p_A\le 2^{-m}e^{O_B(s)}$. Here $s=o(n)$.

For any fixed $a\ge0$, let $\delta=2an/\sqrt d$, $y=1-\delta$ and
$$
 I=\frac d2(y-1-\ln y)=(a^2+o(1))n^2.
$$
Then
$$
 \Pr(a_A\ge a)\le e^{-I},\qquad
 \Pr\left(y-\frac1{n\sqrt d}\le T_A\le y\right)\ge c_a n^{-1}e^{-I}.\tag{4}
$$
Indeed $dT_A$ has law $\chi^2_d$. The first inequality is Chernoff's bound. On the displayed interval the density of $T_A$ is bounded below by a constant times $\sqrt d\,e^{-I}$, by Stirling's formula and the mean value theorem applied to $t-1-\ln t$.

For two $n$-sets $A,A'$ write $r=|A\cap A'|/n$, $u=r^2$. The following estimate is uniform, including small positive overlaps.
$$
 \Pr(a_A,a_{A'}\ge a)
 \le \exp\left(-2I+(2a^2+o(1))n^2\frac{u}{1+u}\right).              \tag{5}
$$
To verify this, the normalized sums $n^{-1/2}\sum_{i\in A}g_i$ and its counterpart have coordinate correlation $r$. Their squared lengths give the exponential bound
$$
 \exp(dty)\big[(1+t)^2-u t^2\big]^{-d/2},\qquad
 t=\frac{\delta}{y(1+u)}.
$$
Adding $2I$ to its logarithm and dividing by $d$ gives, with $v=u\delta/(1+u)$,
$$
 -v-\ln(1-v)-\frac12\ln\left(1-\frac{u\delta^2}{(1+uy)^2}\right)
 =\frac{u\delta^2}{2(1+u)}+O(u\delta^3).
$$
This proves (5). In particular $2u/(1+u)\le r$.

## Success in high dimension

Suppose first $s\to s_0<\infty$ and $c>C(s_0)$. There is a fixed positive gap between $a^2+c e^{-k a s_0}$ and $L$ on $[0,\sqrt L]$. For any particular $A$, conditional on its labels the chance it has no common predecessor is $(1-p_A)^{M-n}$. By (2) we can discard irregular sets at total cost $o(1)$, taking $B>2L$. There are at most $\exp((L+o(1))n^2)$ candidate sets. Use (4) to discard $a_A>\sqrt L+\eta$ for a fixed small $\eta>0$. For $a_A\le 0$ the conditional failure probability on a regular set is at most $\exp(-(c+o(1))n^2)$. Split $[0,\sqrt L+\eta]$ into fixed intervals of sufficiently small width. On an interval $[a,b]$ the joint probability of membership, regularity and failure is at most
$$
 \exp\{-[a^2+c e^{-k b s_0}+o(1)]n^2\}
$$
by (3) and (4). All exponents exceed $L$ by a fixed positive amount by continuity and the choice of width. A union bound proves success.

If $s\to\infty$ and $\liminf s^{-1}\ln(M/(n^2 2^n))>k\sqrt L$, again discard the exceptional sets and those with $a_A>\sqrt L+\eta$ for sufficiently small $\eta>0$. On all remaining sets $Mp_A/n^2\to\infty$ uniformly by (3), which is sufficient.

## Failure in high dimension

We may assume $\ln M=Ln+o(n)$ by the reduction for $M<2^n/n$. In the bounded-$s$ case choose a fixed $a\ge0$ such that
$$
 a^2+c\exp(-k a s_0)<L.
$$
In the divergent-$s$ case choose $0<a<\sqrt L$ with $ka>\limsup s^{-1}\ln(M/(n^2 2^n))$. In both cases choose $h>0$ with $a^2+h<L$ so that for all regular sets in the interval of (4), $Mp_A\le h n^2$ for large $n$. This follows from (3).

Fix $B=10$ in (2). Restrict to regular sets in that interval. Subdivide $[0,h n^2]$ into $\lceil h n^3\rceil$ equal bins of length at most $1/n$, and choose a deterministic bin of greatest probability for $Mp_A$ under this restriction. Denote by $G_A$ the event of regularity, interval membership and membership in the chosen bin. If $q$ is its left endpoint, (4) implies
$$
 \alpha=\Pr(G_A)\ge n^{-O(1)}e^{-I},\qquad
 q\le Mp_A\le q+1/n\quad\text{on }G_A.
$$
Let $X_A$ indicate $G_A$ and the absence of a common predecessor. Thus $\mathbb E X_A=(1+o(1))\alpha e^{-q}$. We show that $X=\sum_A X_A$ has $\mathbb E X^2/(\mathbb E X)^2\le 1+o(1)$.

For a given pair ignore candidates in $A\cup A'$ itself. Conditional on the labels of this union, the probability of failure for both sets is at most
$$
  (1-p_A-p_{A'}+p_{A\cup A'})^{M-|A\cup A'|}.
$$
The contribution from irregular unions normalized by $(\mathbb E X_A)^2$ is at most $e^{-Bn^2}/(\mathbb E X_A)^2=o(1)$ uniformly, so it can be discarded. Fix $r_0<1$ so close to one that $(L-a^2)r_0>h$. For $r\le r_0$ and regular unions,
$$
 Mp_{A\cup A'}\le M2^{-(2-r)n}e^{O_B(s)}=o(1).
$$
On $G_A\cap G_{A'}$ the conditional probability above is at most $(1+o(1))e^{-2q}$. For $r>r_0$ use the simpler upper bound $(1+o(1))e^{-q}$ from the first set alone.

Disjoint sets have independent $G$ events and so contribute at most $1+o(1)$ after normalization. For $\ell=rn\ge1$ equations (4) and (5) bound $\Pr(G_A\cap G_{A'})/\alpha^2$ by
$$
 n^{O(1)}\exp((a^2+o(1))n\ell).
$$
The fraction of pairs with this overlap is at most $(n^2/M)^\ell$. Hence for $1\le\ell\le r_0 n$ the normalized contributions sum to $o(1)$ by geometric decay. For $\ell>r_0 n$ there is an extra factor at most $e^{h n^2}$, absorbed by the choice of $r_0$. This includes the diagonal. The second moment bound proves failure with high probability.

## Failure for $d\le K n^2$

Assume $M\ge 2^n/n$. Take the first $m=\lfloor n/2\rfloor$ players as targets and write $S$ for the sum of their labels. From the remaining players, scan in order and select the first $n-m$ satisfying
$$
 g_i\cdot S/\|S\|\le -\sqrt n.
$$
The acceptance probability is $\exp(-n/2+O(\ln n))$ independently of the first $m$ labels. There are enough accepted players with high probability. Conditional on the first $m$ labels and successful selection, the selected labels are independent with the respective truncated Gaussian law. This holds even conditional on the indices selected. The unselected labels before the last acceptance have the rejected law, of density at most twice the original density, and later labels have the original law. Hence conditional on the selected labels and indices there are at most $2Mp_A$ expected common predecessors among all unselected players.

In what follows condition on successful selection. Its probability is independent of the first $m$ labels because the acceptance probability is constant. To estimate $\mathbb E p_A$ sample an independent unit vector $w$ uniformly for the fresh player's direction after applying $J^T$. The event that $w$ beats the first $m$ players has probability $2^{-m}$. Given that event and $w$, $w\cdot S$ is a sum of $m$ independent half-normal variables and the orthogonal projection of $S$ is an independent Gaussian of covariance $mI$ in dimension $d-1$. Except with conditional probability $e^{-\Omega(n)}$ one has
$$
 w\cdot S\ge c_1 n,\qquad \|S\|\le C_1\sqrt{n(d+n)}.
$$
These bounds follow from the half-normal moment generating function and the chi-square tail bound. With $b=w\cdot S/\|S\|>0$, the probability of beating a selected later target is at most
$$
 \Phi(-\sqrt n\,b/\sqrt{1-b^2})\le 1/2
$$
by resolving its label along $S$ and its orthogonal complement, where $\Phi$ is the standard normal distribution function. On the good event this upper bound is at most $\Phi(-c_2/\sqrt{K+1})<1/2$. Even on the exceptional event, given $w$ and the first $m$ labels with $w$ beating them, the probability of beating all the last $n-m$ targets is at most $2^{-(n-m)}$ by independence. In particular $\mathbb E p_A\le 2^{-n}e^{-c_3(K)n}$ for some $c_3(K)>0$. The conditional expectation bound on the number of common predecessors proves the third assertion with any sufficiently small $\kappa(K)>0$.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
