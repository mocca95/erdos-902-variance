# Blocking whole tags with the possible exception of one team

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let $f(n)$ be the minimum order $M\ge n$ of a tournament with $S_n$, the property that every $n$ players have a common predecessor. We study constructions with main players on teams and an arbitrary reserve set $R$. Each main team is partitioned into nonempty tags. There are $s\ge1$ tags in total. All games within teams and within $R$ are arbitrary.

For example, consider the [matrix translation construction](hyperplanes.md) with full vector labels, nonzero team vectors and one reserve profile per tag. Allow **any** rule at a pair of tags on different teams as a function of the projection difference, including constant rules. When there are $2^{o(n)}$ tags and the field is fixed, $S_n$ requires
$$
      |R|+\max_{\text{team }J}|J|\ \ge\ (.776632-o(1))n2^n .             \tag{1}
$$
This includes independent bits for the different offsets as well as deterministic choices. It rules out a direct extension to dimension $n-o(n)$ over the binary field at order $2^{n+o(n)}$ with $O(2^n)$ reserves and largest team of size $o(n2^n)$. The known construction over eleven elements has exponentially many tags and does not fall in this range. The unrestricted order problem remains open.

## A blocking lemma

Call a list of targets a blocker of a set if no player in that set beats the whole list. Suppose that for each tag $A$ we have a probability distribution $\mu_A$ on its players. For tags on distinct teams, orient the pair $A\to B$ in one direction so that
$$
             \Pr_{x\sim\mu_A}(x\to y)\ge\delta
                    \quad\text{for every }y\in B,                    \tag{2}
$$
where $0<\delta\le1/2$. In each such direction suppose there are at most $q\ge1$ different strings of results against $A$ among the players of $B$. The same law $\mu_A$ must work in all directions out of $A$.

There is a team $J$ and a blocker of all main players outside $J$ of length at most
$$
 b=k l,\qquad
 k=\left\lceil\frac{\ln(2q)}{-\ln(1-\delta)}\right\rceil,\qquad
 l=\left\lceil\frac{\ln(2s)}{\ln(8/7)}\right\rceil .                    \tag{3}
$$

To prove this, use the skew matrix on tags with entry $+1$ for an arrow, $-1$ for its reverse and $0$ for tags on the same team. By finite minimax there is a distribution $p$ on tags with expected entry nonnegative against each column. The value is zero by skew symmetry. Let $J$ have largest team mass. For any tag $B$ outside $J$, its own team has mass at most $1/2$, so
$$
                  \Pr_{A\sim p}(A\to B)\ge1/4 .
$$
Choose $A$ from $p$ and draw $k$ targets independently from $\mu_A$. Given $A\to B$, any one representative in $B$ escapes with probability at most $(1-\delta)^k$. By the bound on strings, with probability at least $1-q(1-\delta)^k\ge1/2$ this batch blocks **all** of $B$. Thus each tag outside $J$ is blocked in a batch with probability at least $1/8$. After $l$ independent batches the probability of missing any such tag is at most $s(7/8)^l\le1/2$. This proves (3). The argument also permits a single team, when the required blocker is empty.

Two ways to obtain the orientations are useful.

* If between two tags the fraction of $A$ beating $y$ is independent of $y\in B$, and conversely, orient by the larger win fraction and use uniform draws with $\delta=1/2$.
* More generally suppose that in each tag, for each opposing tag on a different team, every string of results against that tag which occurs has frequency at least $\delta$. Use uniform draws. If every member of $B$ loses to someone in $A$, choose $A\to B$. Otherwise one member of $B$ beats all of $A$, so choose $B\to A$. Every nonempty set of winners against a player of the other tag has frequency at least $\delta$. Here $q=\lfloor1/\delta\rfloor$ suffices. No regularity of the win fractions is required.

## Moving one team to the reserve set

Assume the tournament has $S_n$. Suppose that on each tag the games against the original reserves use one profile, a binary string of results indexed by $R$, with at most $d$ errors in total among all main players at each reserve. For every tag and every other team, assume there are at most $Q$ distinct strings against that **whole team** on the tag. This latter assumption is separate from the pairwise bound by $q$.

Put $R'=R\cup J$. The remaining main players have at most $sQ$ profiles against $R'$, by appending the exact string against $J$ to their old profile. The error bound is unchanged. With $b$ as in (3), suppose
$$
                   b+\ln(sQ+d+2)=o(n).                                 \tag{4}
$$
Apply the [reserve bound](blockers.md) with parameter $1/n$ for its error probability. For some $t=o(n)$, $t\ge20\log_2 n$, we have
$$
 |R|+|J|\ge(1-1/n)2^t\tau_{n-t}(R')\ge(1-1/n)2^t f(n-t),               \tag{5}
$$
where $\tau_j$ is the least size of a set of players containing a common predecessor for every $j$ targets in the indicated tournament. The [unrestricted lower bound](affinity.md) gives (1). At indices where $f(n)/(2^n n^w)$ is a new minimum for fixed $w>0$, the right hand side of (5) is at least $(1-o(1))f(n)$. Thus in tournaments of order $(1+o(1))f(n)$ at those indices, all but $o(f(n))$ players belong to the reserves and a single team together. The allowance of one team is necessary in general, as all players could be on that team.

## Projection differences

Take a finite field of order $q$, with full label space $\mathbb F_q^D$ in each tag and nonzero vectors $v_i$ attached to teams. Between tags on different teams $i,j$ fix any binary rule on $v_j^T x-v_i^T y$ with an ordering of the two tags fixed in advance. For fixed $y$ the difference is uniform over the field under uniform $x$, and conversely. This gives the first orientation rule. In a tag on team $i$ the evaluation $v_j^T x$ alone determines the entire string against team $j$, so $Q=q$ works. Thus (1) holds whenever $\ln(2q)\ln(2s)=o(n)$ and $\ln(d+2)=o(n)$. In the binary example in the introduction, $s\le M/2^D=2^{o(n)}$.

With at least two main teams the [two-value argument](blockers.md) for balanced binary rules blocks even the exceptional team and does not need a bound on team size. Without balance, one team may win every game against all the others.

## Checks

Run `make tags` for the [program](tags.py) and [recorded results](tags.txt). The program enumerates all rules on each cross-team tag pair in two examples over the fields of order two and three. It checks the distributions on tags, the numbers of strings against whole teams, and exact probabilities for one batch in each arrow direction. It also checks the second orientation rule on every binary matrix of size three by three. These examples test the blocking lemma independently of the asymptotic argument.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
