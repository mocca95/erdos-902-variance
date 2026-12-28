# Prescribing how a test becomes dominating

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament on $M\ge n$ players has property $S_n$ if every $n$ players have a common predecessor. Denote the minimum possible order by $f(n)$. A set $T$ of players is dominating if it beats every outside player at least once, equivalently if its set of common predecessors $D(T)$ is empty. Put $L=\ln 2$ and use natural logarithms except in $\log_2$.

**Theorem.** Fix $a,b,d>0$ with $a+b+d<1$. Let
$$
 s=\lfloor n^b\rfloor,\quad h=\lfloor d\log_2 n\rfloor,\quad
 k=\left\lfloor\frac{Ln^2}{a\ln n}\right\rfloor .
$$
For a set of integers $n$ of natural density one, the following holds in every $S_n$ tournament of order $M=f(n)$. It also holds at record lows of $f(n)/(n^u2^n)$ for any fixed $u>2$.

Choose disjoint sets $P,Q$ of $s,h$ players uniformly. With probability tending to one, **simultaneously for all $I\subseteq Q$**, there are at least
$$
 (1-o(1))M2^{-s-h}
$$
different sets $H=D(T)$ with the following properties.

* The test $T$ has $n$ players, contains $P$ and misses $Q$. Every member of $T\setminus P$ beats all of $P$.
* $1\le |H|\le k$. Each member of $H$ loses to every member of $I$ and beats every member of $Q\setminus I$.

Consequently $T\cup J$ dominates precisely when $I\cap J\ne\varnothing$, for **every** $J\subseteq Q$. Otherwise its common predecessors are still exactly $H$. For each $x\in I$, $T\cup\{x\}$ is a minimum dominating set because $S_n$ excludes every dominating set of at most $n$ players.

One can also choose an inclusion-maximal disjoint family of such sets $H$ for each $I$. Every such family covers all but $o(M2^{-s-h})$ players of $D(P)\setminus Q$ having the indicated outcomes against $Q$.

## Almost all prefixes

We use [the sampling inequality](product.md) and [thinning](thinning.md). Let $r=n-s$, $F=M2^{-s}$, $x_j=\ln(f(j)/2^j)$, $v=x_n-x_{n-1}$, $w_j=x_n-x_{n-j}$ and $t=\lceil(\ln n)^4\rceil$. For the indices in the statement we can impose
$$
 v\le(\ln n)^2/n,\qquad w_s\le s(\ln n)^2/n,\qquad
 w_{s+t}\le(s+t)(\ln n)^2/n.                                                        \tag{1}
$$
Indeed $x_j$ increases since $f(j)\ge2f(j-1)+1$ by considering indegrees, and $x_j=O(\ln j)$ by the classical upper bound. On $N\le n<2N$ the sum of $w_{m(n)}$ is $O(\max_{N\le n<2N}m(n)\cdot\ln N)$, by summing increments in the moving windows. For $m=1,s,s+t$ each maximum is within a fixed factor of the corresponding minimum, so at most $O(N/\ln N)$ indices are lost. Sum over dyadic intervals. At record lows use $w_j\le u\ln(n/(n-j))$ instead.

Write $W=D(P)$, $m=|W|$. Appending targets shows that $m\ge f(r)=Fe^{-w_s}$. Every player beats a fraction at most $(2-e^{-v})/2\le e^v/2$ of the whole tournament by the same argument with one target. Thus, averaging over $P$,
$$
 \mathbb E(m-f(r))\le F(e^{sv}-e^{-w_s})=O(Fs(\ln n)^2/n).
$$
Discarding a fraction $o(1)$ of prefixes, we may fix any $P$ satisfying
$$
 0\le m-f(r)\le F s(\ln n)^3/n.                                                     \tag{2}
$$
In particular $m=(1+o(1))F$.

## Splitting with all additional targets

Use the rows $W$ and **all** $M$ players as targets with uniform law. Every $t$ targets have at least $f(r-t)$ common winners in $W$ by appending to $P$. The constant called $H$ in the sampling construction at the end of [the product note](product.md) is at most
$$
 \frac{m(e^v/2)^t}{f(r-t)}
 =\frac mF\exp(tv+w_{s+t})=1+o(1).
$$
Thus the construction retains $(1-o(1))m$ rows and on them $|2a_y-1|=O(1/t)$, with bounded density constants in that note. Since $h=o(\sqrt t)$, its inequality (8) gives, with probability tending to one over $Q$, the simultaneous lower bounds
$$
 |U_I|\ge(1-o(1))F2^{-h},\qquad
 U_I=\{y\in W\setminus Q:y\text{ loses to } I,\ y\text{ beats }Q\setminus I\}.
$$
Indeed, the chance of repeats or meeting $P$ in independent draws is $O(h(h+s)/M)$, and the chance of meeting $W$ is at most $hm/M=o(1)$. We may require $Q\cap W=\varnothing$.

## Restoring only missed sets

Consider the distinct sets $D(P\cup A)$ with $A\subseteq W$, $|A|=r$. Since $Q$ misses $P\cup W$, all these tests miss $Q$. Call a set in this family small if its size is at most $k$. Any subset $U$ of $W$ containing no small member satisfies
$$
 |U|\le (m-f(r))/p+\binom mr p^k,\qquad 0<p<1.
$$
This is (6) of the thinning note. Remove each player of $U$ independently with probability $p$. Restoring one player of each wholly removed member costs at most $\binom mr p^{k+1}$ in expectation. The remaining players hit every set of predecessors in the family, so must number at least $f(r)$. Otherwise we could append at most $r$ of them to $P$ so that no remaining player wins, and pad inside $W$.

Take $p=n^{-a}$. By (2) the first term is at most $F n^{a+b-1}(\ln n)^3=o(F2^{-h})$. The logarithm of the second term is at most $Lr^2+O(n\ln n)-Ln^2$, which tends to minus infinity since $s/\ln n\to\infty$.

From $U_I$ delete one player for each distinct small member contained in $U_I$. The remainder contains no small member, proving the count. The complement in $U_I$ of any maximal disjoint packing of those members also contains no small member. The bound just proved applies to every such complement. This proves the theorem.

The cutoff $k$ can exceed the typical multiplicity at orders close to $n2^n$. The extra conclusion here is unanimity across all surviving players against a uniform set of additional targets outside the prefix. The argument does not determine $f(n)$.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
