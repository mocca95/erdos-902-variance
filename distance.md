# How far is a fair tournament from property $S_n$?

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament on $M\ge n$ vertices has property $S_n$ if every $n$ players have a common predecessor, a player who beats them all. Let $f(n)$ be the minimum order. Write
$$
 \lambda=M2^{-n},\qquad z=\lambda/n,\qquad
 1/2\le z\le 10^{-22}n .
$$
Let $X$ be a tournament with all games independent and fair, and count the differing games between two tournaments on the same vertex set.

**Theorem.** With probability tending to one, every tournament $Y$ with $S_n$ differs from $X$ in more than
$$
 10^{-22}\frac{M^2}{z^2\ln n} \tag{1}
$$
games. The changes may be chosen after observing $X$ and can use all players. For any fixed $u>0$, if every indegree in $Y$ is at least $(1-u/n)M/2$, we also obtain
$$
 10^{-22} e^{-2u}\frac{M^2}{z(z+\ln n)} . \tag{2}
$$

The degree condition holds for every minimum tournament at any record low of $f(n)/(n^u2^n)$ for $u\ge1$. Indeed the predecessors of any one player induce a tournament with $S_{n-1}$, by appending that player to the targets. If there were fewer than $n-1$ predecessors we could append them all and pad. Thus each indegree is at least $f(n-1)\ge(1-1/n)^u M/2$ at a record. If the record orders also lie in the stated range, (2) applies.

**Why distance matters.** A positive constant lower bound on distance divided by $M^2$, even just for one tournament $X$ at each order $M=\lfloor c n^2 2^n\rfloor$ for one fixed $c>0$ and all large $n$, would imply $f(n)=\Omega(n^2 2^n)$. Indeed, if $f(n)\le M$, imposing a minimum tournament on $f(n)$ players and making them beat all others costs at most $f(n)M$ changes and suffices by padding the targets within that core. Our proved bounds fall short of such a constant. In particular (2) gives order $n^2 4^n$ changes when $z\ge\ln n$ under its degree condition, while $M^2$ can have order $n^4 4^n$.

## Balancing the distribution of targets

Assume $X$ satisfies the [avoidance lemma](avoidance.md), and suppose $Y$ contradicts either bound under its hypotheses. Write $O_i$ and $B_i$ for the sets beaten by $i$ in $X$ and $Y$, and $d_i=|O_i\triangle B_i|$. Use $L=\ln n$ for (1) and $L=e^{2u}(1+(\ln n)/z)$ for (2). In either case
$$
 \sum_i d_i\le 2\cdot10^{-22} M^2/(z^2 L).
$$
Put $t=n-1$. Any list of $t$ targets, even with repetitions, has at least $n+1$ common predecessors in $Y$. Otherwise a single additional target beating all the predecessors exists by $S_n$ and padding, contradicting $S_n$ for the enlarged list.

For a probability vector $q$ on the $M$ players put
$$
 w_i=q(B_i)+q_i/2,\qquad
 a_i=1+M q_i+10^{21}z^2 L d_i/M,\qquad
 Z=\sum_i a_i w_i^t .
$$
Write $S=\sum_i w_i^t$, $s=S/n$, $\pi_i=w_i^t/S$, $p_i=a_i w_i^t/Z$ and
$$
 \gamma=\min\{10^{-5},(10^{13}s+10^9\ln n+1)/t\}.
$$
By sampling $t$ independent targets of law $q$, we have $S\ge n+1$ for every $q$. Thus Brouwer gives a fixed point of the continuous map
$$
 q\mapsto (1-\gamma)p+\gamma\pi.
$$
The second term reserves part of the list for targets of law $\pi$. We first bound the cost of this reservation.

By symmetry $\mathbb E_q w_i=1/2$. By the power mean inequality,
$$
 \mathbb E_\pi w_i\ge (S/M)^{1/t}
     =\tfrac12(s/(2z))^{1/t}
     \ge\tfrac12(1-\ln_+(2z/s)/t)
$$
where $\ln_+ x=\max(0,\ln x)$. Thus
$$
 2\mathbb E_p w_i\le1+\frac{\gamma\ln_+(2z/s)}{t(1-\gamma)}.
$$
Here $\gamma\ln_+(2z/s)\le10^{-5}$ for large $n$, since $s\ln_+(2z/s)\le 2z$, $s\ge1$ and $z\le10^{-22}n$. On the support of $p$ apply Jensen twice to get
$$
 \ln Z=\mathbb E_p\ln(a_i/p_i)+t\mathbb E_p\ln w_i
 \le \ln\sum_i a_i -t\ln2 + 2\cdot10^{-5}.
$$
Since $\sum_i a_i\le 2.2M$, we have
$$
 Z\le5\lambda,\qquad
 w_i^t\le Z/((1-\gamma)M)\le6\lambda/M,\qquad
 \sum_i d_i w_i^t/M\le 5\cdot10^{-21} n/(z L). \tag{3}
$$
The middle bound comes from $a_i\ge M q_i\ge(1-\gamma)M p_i$ when $p_i>0$, and $p_i=0$ implies $w_i=0$.

Thus $1\le s\le 6z$. In case (2) also $s\ge 2ze^{-2u}$ for large $n$. Indeed the mean of $w_i$ for uniform $i$ is at least $(1-u/n)/2$ by the indegree hypothesis, and powers are convex.

## Choosing the number of remaining targets

Set
$$
 D=1+\ln(6z/s),\quad
 r=\lceil 10^{13}s+10^9\ln n\rceil,\quad
 \rho=r/t,\quad j=t-r .
$$
Here $1\le D\le2\ln n$, $sD\le 6z$ by $1+\ln x\le x$, and $rD\le 10^{-6} n$ for large $n$. Thus $\rho\le\gamma$ and $q'=(q-\rho\pi)/(1-\rho)$ is a probability law. Moreover
$$
 M\max_i\pi_i\le 6z/s\le e^{100D},\qquad
 r M\max_i\pi_i\le 6z(10^{13}+1+10^9\ln n/s)\le10^{14} z L. \tag{4}
$$
The last inequality uses the lower bound on $s$ for the relevant case. Use the avoidance lemma for this law and form its exceptional set $E_\pi$. By (3), $\sum_{i\in E_\pi} w_i^t\le n^{3000}6\lambda/M=o(1)$.

## A prefix and its remaining rows

Draw $j$ independent targets of law $q'$ and let $F$ consist of all their common predecessors in $Y$. Put $x_i=\pi(B_i)$, $y_i=q'(B_i)$. Then
$$
 \Pr(i\in F)x_i^r=y_i^j x_i^r\le q(B_i)^t\le w_i^t
$$
by weighted AM–GM. By power means,
$$
 \mathbb E|F|\le(1-\rho)^{-j} M^{r/t} S^{j/t}\le 6\lambda(3e)^r .
$$
Here $M^{1/t}\le3$ for large $n$ and $(1-\rho)^{-j}\le e^r$. By (3) and Markov's inequality with factor five for four quantities, fix a prefix for which
$$
 \sum_{i\in F}d_i x_i^r/M\le25\cdot10^{-21} n/(z L),\qquad
 \sum_{i\in F} x_i^r\le5ns,\qquad
 \sum_{i\in F\cap E_\pi} x_i^r=o(1),\qquad
 |F|\le30\lambda(3e)^r.
$$
Write $b_i=10^{15}z L d_i/M$ and $C=\{i\in F\setminus E_\pi:b_i<1\}$. For $i\in C$,
$$
 |x_i-1/2|\le n^{-1000}+d_i\max_k\pi_k\le n^{-1000}+0.1/r
$$
by (4). Thus $x_i\ge0.4$ and $x_i^r\ge 2^{-r}/2$ for large $n$. Therefore
$$
 |C|\le10ns 2^r\le10^{-11}nr2^r .
$$

## The remaining targets

Use the lemma with these rows $C$ and the family $B_i$, enlarging each member of mass below $0.1$ to one of mass at most $0.101$ and at least $0.1$. The expected number of rows of $F$ beating $T$ in $Y$ among those with $x_i<0.1$ is at most
$$
 30\lambda(3e)^r (0.101)^r (1+n^{-5})=o(1).
$$
Among $i\in F$ with $x_i\ge0.1$, the exceptional rows contribute $o(1)$ by the prefix choice. For every other row, if $i\notin C$ then $b_i\ge1$, and if $i\in C$ then
$$
 r\pi(B_i\setminus O_i)/x_i\le 10^{15} z L d_i/M=b_i
$$
by (4). The lemma bounds their total contribution by
$$
 \sum_{i\in F} (b_i+n^{-5})x_i^r\le25\cdot10^{-6} n+o(1).
$$
Thus the concatenated list of $t$ targets has fewer than $n+1$ common predecessors in expectation, a contradiction.

## Finite checks

The [test program](distance.py) checks the single-row overlap formula of [the packing argument](packing.md) in 49 cases and compares 12 weighted tensor integrals by exact enumeration and a separate expansion. It also computes the minimum distance to $S_2$ for every labelled tournament of order seven by a distance transform on the 21-dimensional cube. Exactly 240 of the 2,097,152 tournaments have the property. The largest distance is seven. These checks do not enter the asymptotic proof. Run `make distance` for [the histogram](distance.txt).
