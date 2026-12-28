# Many tests below the nominal multiplicity, even after excluding players

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament on $M\ge n$ players has $S_n$ if every $n$-set $T$ has a common predecessor. Write $D(T)$ for the set of players beating all members of $T$, and $O_y$ for the players beaten by $y$. Put $C=M/(n2^n)$ and $L=\ln 2$. The value $Cn=M2^{-n}$ is a reference value. In a tournament with uneven degrees the actual mean need not equal it.

**Theorem.** Assume $S_n$ and $M\le n^2 2^n$. Take an integer $8\le t\le n$ and set $b=t/n$. For every set $B$ of at most $b^2 M/(512 C^2)$ players there are at least
$$
 \exp\big((n-t)nL-O(n\ln n)\big)                                      \tag{1}
$$
different $n$-sets $T$ with
$$
 D(T)\cap B=\varnothing,\qquad |D(T)|<(C-b/16)n .                     \tag{2}
$$
The constant in (1) is absolute. If $b^2 n/(10 C)>\ln(Cn)$ the count improves to
$$
 \binom Mn \exp\big(-O(n\ln(2+C/b))\big).                             \tag{3}
$$

For bounded $C$ take $t=n$. A fraction at least $\exp(-O_C(n))$ of all tests then have fewer than $(C-1/16)n$ predecessors, even after requiring them to have no predecessor in any prescribed set of at most $M/(512C^2)$ players. At arbitrary $C\le n$ take $t=\lceil n/\ln n\rceil$. There are at least $\exp((L-o(1))n^2)$ tests with fewer than $M2^{-n}-n/(16\ln n)$ predecessors. For a loss of a fixed fraction in the exponent one can take $t=\lceil n/2\rceil$ and get a saving of at least $n/32$.

Each of (1) and (3) also gives a bound for individual players. With $h=\lfloor b^2 M/(512 C^2)\rfloor$, more than $h$ players are each a predecessor of at least the displayed count divided by $M$ tests below the cutoff. Otherwise exclude all such players and sum over those left. Every maximal disjoint family of sets $D(T)$ below the cutoff covers more than $h$ players, by taking $B$ to be its union.

These conclusions require no minimality hypothesis. They constrain any candidate of order $O(n2^n)$ but do not rule one out.

## Sampling many lists

We use a weighted power fixed point, related to the arguments of [equilibrium.tex](equilibrium.tex) and [dense.md](dense.md). Let $v_y>0$, $V_0=\sum_y v_y$, $\rho_y=v_y/V_0$ and $0\le u_y\le1$. For a probability $p$ set $a_y=p(O_y)$ and
$$
 Z(p)=\sum_y\rho_y u_y (2a_y)^d .
$$
Here $d\ge1$ is an integer. Assume $Z(p)\ge z_*>0$ for every $p$. Brouwer's theorem gives a fixed point of the continuous map with components $\rho_y u_y(2a_y)^d/Z(p)$. At this fixed point, with $Z=Z(p)$, antisymmetry gives $\sum_y 2p_y a_y=1-\sum_y p_y^2\le1$. Jensen then implies
$$
 0\le D(p\Vert\rho)=\sum_{p_y>0} p_y\ln u_y
    +d\sum_{p_y>0}p_y\ln(2a_y)-\ln Z\le -\ln Z .                      \tag{4}
$$
In particular $Z\le1$.

Suppose an event $E$ on lists of length $d$ has probability $P$ under $p^{\otimes d}$, with $P\ge1-Z$ and $P\ge\epsilon>0$. By projecting relative entropy to its indicator,
$$
 P\ln(1/\rho^{\otimes d}(E))\le d\ln(1/Z)+H(P),
$$
where $H$ is binary entropy in nats. Since $\ln(1/Z)/(1-Z)\le1+\ln(1/Z)$ for $0<Z<1$ and $H(P)\le P\ln(e/P)$, this gives
$$
 |E|\ge
 \left(\frac{V_0}{\max_y v_y}\right)^d
 \exp\big(-d(1+\ln(1/z_*))-\ln(e/\epsilon)\big).                       \tag{5}
$$
The case $Z=1$ follows directly as the first cost in the entropy projection vanishes. We will count lists that *can* be completed successfully, so the probability of success including auxiliary random choices is a lower bound for $P$.

## First sample and a weighted prefix

Every list of at most $n-1$ players has at least $n+1$ predecessors. Otherwise pad its predecessors to an $n$-set and append a player beating that set. No predecessor remains, contrary to $S_n$ by padding. Starting with the empty list and successively appending a player of maximum outdegree among the current predecessors at least halves the number at every step. Thus $M\ge (n+1)2^{n-1}$, so $1/2<C\le n$.

Apply (4) with $d=n-1$, $u_y=1$ and
$$
 v_y=1+(2C/b)\mathbf1_{y\in B}.
$$
For a list $P_0$ of $d$ independent targets of law $p$, put $R=D(P_0)$. Its expected total weight is $2^{-d}V_0 Z(p)$, so $Z(p)\ge z_*=2^d(n+1)/V_0$ for every law. As $V_0\le M(1+b/(256C))$, at the fixed point
$$
 \mathbb E\sum_{y\in R}v_y\le (2C+b/128)nZ.
$$
Call the list good when the weight is at most $(2C+b/16)n$. Markov gives a probability at least $1-Z$ and at least $b/(64C)$. Formula (5) gives at least
$$
 M^{n-1}\exp\big(-O(n\ln(2+C/b))\big)                                \tag{6}
$$
good lists.

If every good list can be extended by one target to satisfy (2), extend them and pad repeated entries to $n$ distinct players. Padding only shrinks the predecessor set. Each resulting test comes from at most $n^{n-1}$ ordered lists. This proves (3) using $n!\ge(n/e)^n$ and $\ln M=O(n)$, and also (1).

## If one good list has no such extension

Fix that list and set
$$
 x=|R|/n,\qquad z=|B\cap R|/n,\qquad k=C-b/16.
$$
We have $x\ge1$ and
$$
 x\le2C(1-z/b)+b/16,\qquad z<b .
$$
Choose a random $t$-set $U$ in $R$ by including $B\cap R$ and sampling the other $(b-z)n$ players uniformly without replacement from $R\setminus B$. Let $w_y$ be the probability that $y$ beats all of $U$. If $w_y>0$, the extension by $y$ has no predecessor in $B$. Therefore $H_y=R\cap D(\{y\})$ has at least $kn$ members, all outside $B$. The sampled players must miss all these members for $y$ to beat $U$.

Write $g(u)=-\ln(1-u)$ for $0\le u<1$. The successive factors of the avoidance probability, Jensen for the convex function $q\mapsto g(k/q)$ on $q>k$, and $1/(2n)\le b/16$ give
$$
 -\frac1n\ln w_y
 \ge (b-z)g\left(\frac{k}{x-(b+z)/2+1/(2n)}\right)
 \ge b g\left(\frac{k}{2C-3b/8}\right)
 \ge bL+\frac{b^2}{8C}.                                             \tag{7}
$$
Indeed, the average denominator is at most $(1-z/b)(2C-3b/8)$, so the second inequality uses $g(0)=0$ and convexity. For the last, $k/(2C-3b/8)\ge1/2+b/(16C)$ and the tangent slope at $1/2$ is two. All successive denominators divided by $n$ exceed $k$ when $w_y>0$. Hence, for all $y$,
$$
 w_y\le w_*:=2^{-t}\exp(-b^2 n/(8C)).
$$

## The remaining targets

Take $d=n-t$ further independent targets, independent of $U$. Charge a predecessor $y$ weight $v_y=1+Cn\mathbf1_{y\in B}$, so that a total weight below $kn$ implies (2). Here $V_0\le M(1+b^2n/(512 C))$.

When $d>0$, use (4) with $u_y=w_y/w_*$. The expected total weight of the common predecessors is
$$
 2^{-d}w_* V_0 Z(p)\le Cn\exp(-b^2n/(10C)) Z(p).                      \tag{8}
$$
It is at least one for every law by $S_n$, so $z_*=1/(Cn)$ is valid. Take the fixed point. When $d=0$ the expectation has the same upper bound with $Z=1$.

If $b^2n/(10C)>\ln(Cn)$ this is less than one, a contradiction. Thus in that range every good list admitted an extension and (3) holds. This includes $t=n$ for bounded $C$ and large $n$.

Otherwise, since $b/(16C)<1/8$ and $bn\ge8$,
$$
 \ln\frac Ck\le \frac b{8C}\le \frac{b^2n}{64C}.
$$
The probability of total weight below $kn$ is at least $1-Z\exp(-b^2n/(16C))$ by Markov. It is positive even for $d=0$, which gives at least one test in that case. For $d>0$ the event on the last $d$ targets of admitting some successful $U$ has probability at least $1-Z$ and at least $1-\exp(-b^2n/(16C))\gg n^{-2}$. By (5) there are $M^d\exp(-O(n\ln n))$ or more such ordered lists. Complete them and pad to $n$ distinct players. There are at most $n^d$ lists per test. Since $\ln M\ge Ln$, this proves (1).

## Finite checks

Run `make spread` for [the program](spread.py) and [the expected output](spread.txt). The program checks two weighted sampling identities for prescribed laws and matching weights in the Paley tournaments of orders 7 and 19. It also checks the avoidance estimates and a finite grid of rational inequalities used in (7). The tests choose their own weights to obtain exact fixed points. They do not test the asymptotic counts or the limiting integrals in [the fixed-ratio refinement](onecut.md) and [its extension excluding targets](avoidtargets.md).

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
