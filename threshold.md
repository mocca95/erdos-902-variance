# The order within a random block model of Schütte tournaments

Tony Montero Canete · 30 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament on at least $n$ vertices has $S_n$ if every $n$ vertices have a common predecessor. We determine the order needed to achieve $S_n$ with probability bounded away from zero in a particular family of random block constructions. This is a result about the model. The least possible order of an arbitrary $S_n$ tournament remains open.

## Statement

Take the model of [the bias note](bias.md#model-and-statement), including its auxiliary game and level assumptions, with $32n\le Q\le Cn$. In the main result take the maps $U_i,D_z$ independently and uniformly at random and the domains $H_{i,d}$ independently and uniformly over distinct pairs $(i,d)$, independently of the maps. All these choices precede the random games.

In particular, $Q=rp$ sites are divided into $r$ blocks, local labels have $g$ bits, and at level $x$ a group has $2^{d_x}$ players with $d_x=n-D_x$. Its domain has codimension $k$ in the common coordinate space of dimension $d_x+k$. There are $N_x$ such groups for each site and local label. We have $g\le p=o(n)$, $k=o(n)$, $\ln n=o(\min(g,D))$, $D=o(n)$, $D_x\ge D$, and $D_x=O_x(D)$ for fixed $x$. The main part $A$ has levels of size at most $CnD 2^{n-x}$, with $N_0\ge2^{D/2}$. The parameters $\delta,\omega$ of the comparisons with $B$ satisfy $\delta n/\ln n\to\infty$ and $\omega\lceil n/r\rceil\le\delta n/2$. We use precisely the games and independence in the linked statement.

**Theorem.** If the probability of $S_n$ is bounded away from zero along a sequence, then along that sequence
$$
      D=\Omega(n^{2/3}),\qquad
      |A|\ge(1-o(1))n\ln(N_0)\,2^n=\Omega(n^{5/3}2^n).             \tag{1}
$$
In particular, orders $o(n^{5/3}2^n)$ give success probability tending to zero. If the total order is $O(n^{5/3}2^n)$ with success probability bounded away from zero, the parameters necessarily satisfy
$$
  D,p=\Theta(n^{2/3}),\qquad r,g,k=\Theta(n^{1/3}),\qquad
                  \delta=\Theta(n^{-2/3}).                          \tag{2}
$$
Here a shared order symbol applies separately to every listed parameter. We do not assume any budget for the number of bits in a proof of success.

This order is attained within the family. [Korsky's Theorem 1.1 and its proof](https://hexagonmath.org/pdf/2612.10986v2#page=1) use $r=k=g=32\lceil n^{1/3}\rceil$, $p=D=g^2$, $D_x=\min(4(x+1)p,n)$, $\delta=32/p$, $\omega=1/g$, and $N_x=Kp\,2^{D_x-x-g}$ for $0\le x\le g$. These satisfy the stated size and bias conditions for a fixed sufficiently large integer $K$. Although the maps and domains can be fixed after the rank lemma there, its proof by three union bounds gives probability $1-o(1)$ for the rank property under the independent sampling here. The subsequent estimates of failure hold uniformly once that property holds. Thus this instance has success probability tending to one. The restriction (1) leaves open other distributions, exceptional realizations of the maps or games, and changes of the level or auxiliary rules.

## The necessary population

First we prove the bound involving $N_0$ in (1). This part holds even with arbitrary fixed maps and domains. It sharpens the [second moment over copies](kblockdet.md#varying-the-copies).

Suppose for some fixed $0<\epsilon<1$ that
$$
                    |A|2^{-n}\le(1-\epsilon)n\ln N_0.
$$
Fix $n$ distinct sites balanced across the blocks. Reserve $\lfloor\epsilon n/8\rfloor$ of them. On the other sites choose nonzero labels with disjoint row relations as in the [bias note](bias.md#targets-in-b-force-a-minimum-bias). In brief, take $\lfloor p/g\rfloor+1$ unused sites in the same block and find a nonzero kernel vector of the sum of their maps $U_i$ on the direct sum of their local spaces. Fix its nonzero components as the labels at the corresponding sites. Mark only those sites as used and repeat. This leaves at most $rp/g=Q/g=o(n)$ unreserved sites unused. The disjoint supports thus cover at least $(1-\epsilon/4)n$ sites. Each has size at most $2p/g$, and the sum of the label images on it is zero.

Complete the unreserved sites with arbitrary nonzero labels. With probability tending to one the reserved sites can be filled with nonzero labels so that no $E$ vertex beats all the groups, for any choices of copies at these labels. Indeed the pair formula (7) of the [block note](kblock.md#choosing-the-target-groups) applies, and the distance between two independent uniform fillings tends to infinity in probability even with only the reserved positions varying. Make this choice using only the $E$ forms.

The pool consists of all $nN_0$ groups at these sites and chosen labels at level zero. An assignment uses the zero vertex of one copy at each site. A group $j$ outside the pool at level $x$ has probability $q_j\le 2^{d_x-n}\le2^{-D}$ of supplying a winner against a fixed assignment. This probability is independent of the assignment since the vector of fair bits must lie in the same linear image. In particular
$$
             \sum_{j\text{ outside}}q_j\le |A|2^{-n}.
$$
For two independent uniform assignments write $T$ for the set of coincident copies and $q'_j$ for the joint probability. Always $q'_j\le q_j$. When $|T|<(1-\epsilon/2)n$, at least $u=\epsilon ng/(8p)$ disjoint supports meet the complement of $T$. Conditional on the first vector of bits each of those supports imposes an even parity on the second, involving a fresh bit disjoint from all other such tests. Thus $q'_j\le q_j2^{-u}$.

Let $Z$ count assignments with no outside winner. For the independent external tests the second moment factor for group $j$ is
$$
       \frac{1-2q_j+q'_j}{(1-q_j)^2}
                 \le \exp\big((1-2^{-D})^{-2}q'_j\big).
$$
Write $\lambda=(1-2^{-D})^{-2}|A|2^{-n}\le(1-\epsilon+o(1))n\ln N_0$. Multiplying and averaging the factors gives
$$
 \frac{\mathbb E Z^2}{(\mathbb E Z)^2}
       \le \exp(\lambda 2^{-u})
          +2^n N_0^{-(1-\epsilon/2)n}\exp(\lambda)=1+o(1).
$$
Here $\lambda=O(nD)$ by the level sizes, $u/\ln n\to\infty$, and $\ln N_0\ge(\ln 2)D/2$. Hence with probability tending to one a successful assignment exists. Choose it before exposing games within the pool or the games of $B$.

Even ignoring its own target if selected, a pool group has probability at most $2^{1-D_0}$ of supplying a winner. Summing this bound gives
$$
                nN_0 2^{1-D_0}\le 2Cn^2D/(Q2^g)=o(1)
$$
by the level-zero size bound. The expected number of $B$ winners is at most $r2^{\omega m-\delta(n-m)}=o(1)$, where $m=\lceil n/r\rceil$. This proves failure with probability tending to one, establishing the claimed lower bound by passing to subsequences.

## Combining the restrictions

By the [two auxiliary tests](bias.md) we must have $\delta D=\Omega(1)$ and $g\ge(2-o(1))\delta n$. Thus $g=\Omega(n/D)$. The estimate on $B$ just given verifies the auxiliary hypothesis of the [random-domain theorem](projection.md). The necessary scales there give
$$
        kg=O(D),\qquad D/g=\Omega(n^{1/3}),\qquad
        ng/D=O(p),\qquad pg/D=O(k+\ln n).
$$
It follows that $D^2=\Omega(n^{4/3})$. With $N_0\ge2^{D/2}$ the population bound proves (1).

If the total order is $O(n^{5/3}2^n)$, (1) implies $D=O(n^{2/3})$. Now $g$ lies between a constant times $n/D$ and a constant times $D/n^{1/3}$, giving the asserted scale for $g$ and hence also for $\delta$. Then $k=O(n^{1/3})$, while $p$ lies between a constant times $ng/D$ and a constant times $D(k+\ln n)/g$. These give $p=\Theta(n^{2/3})$, $r=\Theta(n^{1/3})$ and $k=\Omega(n^{1/3})$. This proves (2).

## Reproducing the checks

Run `make threshold` with Python 3.10 or later. This checks the [auxiliary games](bias.py), [domain projections](projection.py), [joint rank calculation](kblock.py), [second moment over copies](kblockdet.py) and [common directions](kblockcover.py) against the reference outputs. The asymptotic argument is independent of these finite examples.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
