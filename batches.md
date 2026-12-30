# Affine comparisons with missing binary labels

Tony Montero Canete · 30 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

An $S_n$ tournament has at least $n$ players, and any $n$ players have a common predecessor. Thus every list of at most $n$ players has a common predecessor, by padding. Partition the players into $m$ teams. Team $i$ has one player at each point of an arbitrary set $X_i$ affinely spanning $L_i=\mathbb F_2^{d_i}$. Its games with any different team $j$ are given by
$$
 A_{ij}(x,y)=x^\top B_{ij}y+a_{ij}^\top x+b_{ij}^\top y+c_{ij}
$$
in the binary field, equal to one for a win by $x$. Reverse games are complementary. This extends to virtual points by affinity in each variable and the spanning assumption. Games within each team are arbitrary. A point anywhere in $L_i$ is called a virtual player. Write
$$
 D=\max_i d_i,\qquad u=1+\max_i(d_i-\log_2 |X_i|).
$$

**Theorem.** Fix $0<\delta<1$. Suppose $D\le n+(1-\delta)\log_2 n$ and $u=o(\ln n)$. Then
$$
                    m\ge(1/2-o(1))n\ln n.                              \tag{1}
$$
If moreover for some fixed $C$ each nonconstant affine binary function on each $L_i$ takes each value on at least a fraction $(\ln n)^{-C}$ of $X_i$, then
$$
                    m\ge(1-o(1))n\ln n.                                \tag{2}
$$
In particular even arbitrarily chosen domains of at least $c2^n$ labels each in dimension $n+O(1)$ cannot give order $O(n2^n)$ for $c>0$ fixed. The unrestricted order problem remains open.

The two estimates remain valid if $D\le n+O(\ln n)$ and $u=O(\ln n)$, **provided every team has a blocker of length $o(n)$ uniformly over the teams**. This additional assumption will be used only for one possible exceptional team. In the proof a blocker means a list no member of the team beats in full.

The [earlier harmonic bound](teams.tex) handles full teams in the ordinary setting. In the bipartite case it allows missing labels on one side while requiring full teams on the other. Here the main issue is that choosing a virtual point with favorable games need not give an actual point with those games. We use groups of targets in a single source team and control a fractional power of the size of each surviving affine space.

## Replacing virtual points

A list of virtual points can be replaced by any list of actual points in the same team whose affine span contains them. Indeed any outsider beating all the replacements also beats the virtual list. We use only this implication and always ignore games within a team in this calculation.

In the span of a nonempty binary set $X$ of affine dimension $d$, every virtual point is an odd sum of at most $K=3\lceil d-\log_2|X|\rceil+3$ members. Here and below ‘span’ for points means affine span. To see the estimate, translate one member to zero. If any vector requires $s\ge3$ terms in a shortest sum, those vectors are independent. In each coset of their linear span two members of the set differ in at most two of those coordinates, by minimality. A binary set of diameter two in dimension $s\ge3$ has size at most $s+1$. Translate one member to zero. The two-element supports meet pairwise and every singleton must meet each pair. The pairs, if present, consist of one pair, a star or a triangle, giving the claim. Passing to the quotient reduces the dimension minus the binary logarithm of the size by at least $s-\log_2(s+1)\ge s/3$. Record the $s$ lifts. At the end every request requires at most two further lifts and zero can correct its parity. This is the diameter argument in [the earlier proof](teams.tex).

For a batch of $k$ arbitrary virtual points we need at most
$$
                         k+O(u+\ln(2k))                               \tag{3}
$$
actual points. Take $g=\lceil u+\log_2(k+1)\rceil+2$ independent uniform directions in $L_i$. For each request, its translates by distinct nonzero coefficient vectors in $\mathbb F_2^g$ are pairwise independent uniform points. The expected number in $X_i$ is $(2^g-1)|X_i|/2^{d_i}>2k$. By the variance bound and the union bound choose directions for which every request has a translate in $X_i$. Use the $k$ successful translates. To generate the directions as differences, translate $X_i$ to contain zero and apply the preceding quotient procedure once. Use all recorded lifts, at most two further lifts per direction, and the origin. This proves (3).

## Blocking a team

A blocker of a team is a list that no player of the team beats in full. Assume $m\le n\ln n$, since otherwise the conclusions already hold. In the ordinary problem all but at most one team have an external blocker of size at most $2K$, using the common integer $K=3\lceil u\rceil+3$. Indeed for virtual $x$ in team $i$ consider the equations requiring $x$ to beat every virtual point of team $j$. A solution gives a virtual blocker of $j$. Otherwise some sum of equations gives $0=1$, and the augmented equation vectors vary affinely with the virtual opponent. Thus the sum is one such equation or the sum of two, according to parity. Replace these at most two virtual points by at most $2K$ actual points to block $i$.

Under the extra blocker hypothesis, take $p=o(n)$ to bound the cost of the possible exception and proceed to the next section. We need the following argument only under the original hypotheses.

Even the possible exception $T$ has an external blocker of size
$$
 p=\lceil 32 K n/(\delta\log_2 n)\rceil=o(n).
$$
Suppose otherwise. Use the equations of actual opponents for the following rank calculation and count of restrictions. Collect whole outside teams, adding one whenever its equations for a virtual point of $T$ to beat it increase the rank of the linear parts by at least $a=\lceil\delta\log_2 n/4\rceil$. At most $D/a$ are added. Their equations jointly have a nonempty affine solution space $F$ of virtual points, even if we also impose any $p-2KD/a$ further actual equations (with integer counts understood). Otherwise a contradictory sum compresses to at most two virtual terms per collected team plus the additional actual equations. Its replacements would be a blocker. Here $F$ refers to the solutions before the extra equations.

On $F$ count only the restricted equations corresponding to actual opponents in each remaining team. Each such team has at most $2^a$ distinct restricted equations including constants, since their linear parts have rank less than $a$. Each equation is satisfied by at least half the points of $F$. For $l=\lceil\delta\log_2 n/2\rceil$ independent uniform draws from $F$, at most $m2^{a-l}=o(p)$ equations are missed in expectation. Take such a list with at most this many misses and one more point of $F$ satisfying the missed equations, using one actual representative per miss. These $l+1$ virtual points together beat all outsiders. By (3) they can be replaced by $l+o(\ln n)$ actual points. An outsider beating all replacements would beat every original virtual point, impossible. But any list of length $b<n$ has at least $(n+1)2^{n-1-b}$ common predecessors. For $b=n-1$ otherwise append a player beating all of them. Earlier we can at least halve the set by appending a player of maximum outdegree in it. At $b=l+o(\ln n)$ this count exceeds $|T|\le 2^D$, a contradiction.

## Tracking the survivors

Write $L=\ln n$. Use batch length $k=\lceil\sqrt n\rceil$ for (1) and $k=\lceil L^{2C+12}\rceil$ for (2), enlarging $C$ to at least one. After $t$ virtual targets, with replacements already fixed, let $U_i$ be the affine span of the actual players of team $i$ beating all actual replacements in other teams. Ignore all games with replacements of team $i$. Empty sets are left empty. Call a nonempty team at this stage active. We record
$$
       W=\sum_i |U_i|^{1/k},\qquad w_i=|U_i|^{1/k}/W.
$$
This is defined whenever the replacements use at most $n$ targets. At least one team remains active by $S_n$. On appending a batch of virtual targets from a source team $j$ with valid replacements, the new span for $i\ne j$ is contained in the part of $U_i$ satisfying all the virtual equations.

We first describe how to select the source. Fix a group $P$ of active teams with
$$
                  \sum_{i\in P}(\dim U_i+1+2K)
                       \le N=n-p-\lceil 10 n/L\rceil.                 \tag{4}
$$
For each of them prescribe a basis of actual surviving players, so that a source beating the bases eliminates all those teams. Exclude every source in $P$. The allowed source teams $j$ have an affine solution space $V_j=V_j(P)$ of virtual points beating those bases, possibly empty.

When $V_j$ is nonempty and $i\ne j$ is active, let $r_{ij}$ be the rank of the linear part of the affine map
$$
                    x\in U_i \longmapsto A_{ij}(x,\cdot)|_{V_j}.
$$
The values are affine functions on $V_j$. Call $i$ bad for this choice if $r_{ij}\le 2k$ and some $x\in U_i$ beats all of $V_j$. Also count $j$ as bad when active. At a nonbad $i$ the fraction of $x\in U_i$ beating all of $V_j$ is at most $2^{-2k}$, by the size of a fibre.

There are at least $b=\lfloor n/L^3\rfloor$ different sources $j$ outside $P$ with $V_j\ne\varnothing$ and bad weight at most
$$
                      \epsilon=O(kL^4/n).                            \tag{5}
$$
To prove it, exclude up to $b$ further sources arbitrarily, also the possible exception and all teams with $w_j>1/b$. Include their blockers and those of $P$ in an auxiliary test list with the bases. This costs at most $N+p+4Kb\le n-2n/L$ places for large $n$. Draw $s=\lfloor n/(20K k L)\rfloor$ independent active indices $i$ with law $w_i$. At each draw take $2k+3$ independent uniform virtual points of $U_i$ and replace each by at most $K$ actual points of $X_i$. The total list has length at most $n$. A winner must belong to an eligible source and to $V_j$. If the drawn $i\ne j$ is bad, then with probability at least $1/2$ the sampled images span the image of the displayed map. Indeed failure requires that all samples lie in one proper affine hyperplane, of which there are fewer than $2^{2k+1}$. On spanning, a winner in $V_j$ would need every image to vanish at it, even the constant one function, impossible. Tests from the source itself can be ignored. Consequently a source with bad weight more than $1/b+4\ln(2m)/s$ survives with probability at most $(2m)^{-2}$. Some eligible source with weight below the threshold must exist by $S_n$ and the union bound. This proves (5) since exclusions were arbitrary.

## One batch

Choose many disjoint groups $P$ satisfying (4). If there are at least $\lceil km/b\rceil$ groups, some one source $j$ works for $k$ of them by double counting. Use independently one uniform virtual point from the space $V_j(P)$ for each of these groups. In the empty group case we may just repeat that group. For (2) we will replace $g=o(k)$ of these draws by independent uniform virtual points from the entire $L_j$ and omit the corresponding eliminations. These points satisfy the same estimate for nonbad teams, since $V_j(P)\subseteq L_j$.

For each active team $i$ let $a_i$ count how many of the $k$ choices are bad for it, so $\sum_iw_i a_i\le k\epsilon$. Let $Z_i$ be the fraction of $U_i$ retained by the virtual tests, using one for the ignored source. Apart from a fraction at most $k2^{-2k}$ of $U_i$, each point beats at most half the available virtual targets at each of its nonbad choices. Thus
$$
                   \mathbb E Z_i\le 2^{-k+a_i}+k2^{-2k}.
$$
By concavity and $2^v\le1+v$ on $[0,1]$,
$$
     \mathbb E\sum_i w_i Z_i^{1/k}
       \le \tfrac12(1+k2^{-k})^{1/k}\sum_i w_i(1+a_i/k)
       \le \tfrac12(1+O(\epsilon)).                                 \tag{6}
$$
For (1) fix a draw at or below this upper bound. Use (3) for its actual replacements. For (2) we show below that with probability at least $1-n^{-3}$ the batch admits at most $k$ actual replacements. Condition on this event in (6), increasing the bound by at most the factor $(1-n^{-3})^{-1}$. Fix a draw satisfying that conditional estimate. In either case
$$
               W_{\rm new}\le \tfrac12(1+O(\epsilon))W .
$$
Each group whose draw is retained is eliminated.

## The sum

Over at most $n/k$ batches, $W_0\le m2^{D/k}$ gives
$$
                  \dim U_i\le D-t+O(k\ln m+n\epsilon)
                           \le n-t+O(kL^4)
$$
whenever the span is nonempty. Put $B=\lceil kL^8\rceil$. Run full batches as long as $t\le n-2B$. The cost of the replacements never exceeds $t+O(nL/k)$ for (1) and $t$ for (2), so throughout we have at least $B$ spare places before a batch for large $n$.

At each step partition the active indices into full groups of size
$$
                    h=\left\lfloor N/(n-t+B)\right\rfloor
$$
and a leftover group if needed. If $h=0$ use just repeated empty groups with zero eliminations. Otherwise (4) holds. If the number of full groups is less than $\lceil km/b\rceil=O(kL^4)$ we can eliminate all remaining groups successively using one actual target per group. For each group use $S_n$ on just the prescribed bases and the blockers of its own teams, guaranteed to fit by (4). All the resulting targets together fit in the spare places, a contradiction. Hence the batch is always possible.

There are at least $k-g$ disjoint groups of size $h$ eliminated per batch, taking $g=0$ in (1). Thus
$$
 m\ge (1-g/k)\sum_{t=0,k,2k,\ldots}^{t\le n-2B} k
            \left(\frac{N}{n-t+B}-1\right)
   \ge (1-o(1))n\ln(n/B)-O(n).
$$
For the last inequality compare the sum to the integral of the increasing reciprocal function, losing $O(k/B)$ before multiplication by $N$. The choices of $k$ give (1) and (2).

The proof also works for a bipartite tournament in which both sides have at least $n$ players and every $n$ players on either side have a common predecessor on the opposite side. Assume both sides have $D\le n+O(\ln n)$ and $u=O(\ln n)$, and each cross-side game has the stated form. To obtain the conclusions for the number of teams $m$ on the first side, assume the second side has $O(n\ln n)$ teams each with a blocker on the opposite side of length $O(\ln n)$, and for (2) impose the additional condition on affine functions on the second side. Use the second side as sources, with $p=0$. No sources need be excluded for belonging to $P$ or for their weight, as the sides are disjoint. Excluding $b$ arbitrary sources costs $O(n/L^2)$ places. In the union bound of (5) and the count $\lceil km/b\rceil$ replace $m$ by the source count. All the remaining estimates apply verbatim.

## No overhead under the additional hypothesis

Here $u=O(L)$. For a domain $X$ in $L_j$ write $f=\mathbf1_X$ with density $\alpha\ge 2^{-O(L)}$. Every nonzero normalized Fourier coefficient obeys
$$
                      |\widehat f(\xi)|\le (1-2 L^{-C})\alpha.
$$
Put $s=\lceil L^{C+3}\rceil$ and $q=\lceil L^{C+6}\rceil$. If $\phi$ is a uniform random affine map from $\mathbb F_2^q$ to $L_j$, then with probability at least $1-n^{-6}$ the set $\phi^{-1}(X)$ affinely spans $\mathbb F_2^q$. To see this let $F=f\circ\phi$. For any real function $G$ on a binary vector space, $\sum_\xi\widehat G(\xi)^{2s}$ is the expected product at $2s-1$ independent uniform points and their sum, by character orthogonality. Except with probability $O(2^{2s-q})$ these points before the sum are affinely independent in $\mathbb F_2^q$. On this event their images are independent and uniform, with the sum mapped to the sum of the images. Hence by Parseval
$$
  \mathbb E \sum_{\xi\ne0}\widehat F(\xi)^{2s}
   \le (1-2 L^{-C})^{2s-2}\alpha^{2s-1}+O(2^{2s-q}),
$$
since $\mathbb E\widehat F(0)^{2s}\ge \alpha^{2s}$. Pairwise independence gives
$$
 \Pr(\widehat F(0)<(1-1/s)\alpha)\le s^2/(2^q\alpha).
$$
If the preimage fails to span and has at least this density, some nonzero coefficient has modulus at least $(1-1/s)\alpha$. Divide the moment bound by $((1-1/s)\alpha)^{2s}$ and add the last probability. Their sum is $o(n^{-6})$, proving the claim.

Use $g=q+1$ independent unrestricted uniform virtual draws for the batch. Their affine span is the image of a uniform affine map $\phi$ as above. With the stated probability it is spanned by at most $g$ actual points. Each remaining batch point $y$ has a translate by a linear combination of the $q$ directions of $\phi$ lying in $X$ with failure probability at most $1/((2^q-1)\alpha)$ as in (3), conditionally on $y$. By the union bound these replacements all exist with probability at least $1-n^{-3}$. They require at most $k$ actual points in total.

## Finite checks

Run `make batches` with Python 3.10 or later for the [program](batches.py) and [output](batches.txt). In dimension three the checks cover 149 spanning domains and 610,304 pairs of domains and affine maps, including 211,744 failures of the preimage to span. They test the fourth moment and the translation argument. A separate computation tests the batch estimate on 36,864 pairs of maps and counts probe lists in five dimensions. The checks are independent of the asymptotic arguments.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
