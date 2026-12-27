# Tournament teams with nonlinear functions of individual labels

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament on at least $n$ vertices has $S_n$ if every $n$ vertices have a common predecessor. Shorter lists, including repeated vertices, may be used by padding. Partition the tournament into $m$ teams $T_i$, each consisting of all binary vectors of some dimension $d_i\le n$. Games within each team are arbitrary. Between teams let the win bit be

$$
 A((i,x),(j,y))=x^\top B_{ij}y+g_{ij}(x)+g_{ji}(y)+c_{ij}
 \qquad (i\ne j)
$$

over $\mathbb F_2$, with $B_{ji}=B_{ij}^\top$ and $c_{ji}=1+c_{ij}$. Each $g_{ij}$ is an arbitrary function on the label space of $T_i$. Its distance to the affine functions is the least fraction of labels on which it disagrees with one.

**Theorem.** Suppose each $g_{ij}$ is affine or has distance at least $\eta$ to the affine functions, where $0<\eta\le1$ and $n\eta\to\infty$. Write $z=\sqrt{n\eta}$. Suppose also that every team with all incoming functions $g_{ji}$ affine has at most $n/z$ nonaffine outgoing functions $g_{ij}$. Then $S_n$ implies

$$
 m\ge \tfrac12 n\ln(n\eta)-n\ln\ln(n\eta)-O(n).
$$

The second assumption holds in particular when on each pair both functions are affine or both are nonaffine. Keeping that assumption, for fixed $0<\delta\le1$, if all $g_{ij}$ have binary polynomial degree at most $(1-\delta)\log_2 n$, then $m\ge (\delta/2-o(1))n\ln n$ with $\eta=n^{-1+\delta}$. For any fixed degree and pairwise matching of affine status the coefficient is $1/2-o(1)$. A nonzero multilinear polynomial of degree at most $d$ is nonzero on at least a $2^{-d}$ fraction of its inputs. To see this, choose a monomial of maximum degree and fix all variables outside it. The sum over the remaining inputs is one in the binary field. Apply this to the difference from each affine function when $d\ge2$.

Under the distance assumption alone, the bound holds unless there is a unique team $T_i$ with no external blocker of size at most $p=\lceil16n/\log_2 z\rceil$. A list blocks a team if no vertex of that team beats the entire list. A blocker is external if it uses no vertex of the team it blocks. Such an exceptional team, if the bound fails, must have every incoming function affine and more than $n/z$ nonaffine outgoing functions.

For teams all of dimension $n$ the theorem excludes order $O(n2^n)$ under its two assumptions. The bound for wholly affine rules in [the earlier note](teams.tex) has a larger coefficient. The argument below extends its blocking and weighted selection methods. The general growth problem remains open.

## Removing interactions with nonzero second differences

Assume $m\le n\ln z$, since a larger value suffices.

In any team $i$ take four labels $a,b,c,a+b+c$. For every fixed member of another team $j$, the sum of its win bits against these four targets equals

$$
 g_{ij}(a)+g_{ij}(b)+g_{ij}(c)+g_{ij}(a+b+c).
$$

Thus a sum of one blocks $j$. For independent uniform $a,b,c$ this has probability at least $\eta$ whenever $g_{ij}$ is nonaffine. Indeed, put $f=(-1)^{g_{ij}}$ and $\widehat f(u)=\mathbb E_x f(x)(-1)^{u\cdot x}$. By orthogonality the expectation of the product of the four signs is $\sum_u\widehat f(u)^4$. This is at most $\max_u|\widehat f(u)|^2$ by Parseval. The maximum absolute coefficient is $1-2\rho$ for distance $\rho\le1/2$, so the rejection probability is at least $2\rho(1-\rho)\ge \rho$.

Put $t=\lceil z\rceil$. As long as four such labels block at least $t$ remaining outside teams by the parity test, record the four targets and discard those teams. The source of a test may be any original team. At most $4m/t$ targets have been recorded. For **every** source $i$ there are now fewer than $t/\eta$ remaining $j\ne i$ for which $g_{ij}$ is nonaffine, by taking expectations.

At most one original team admits no external blocker of size at most four. Indeed if either function of a pair is nonaffine, the parity test blocks one of the teams. If both functions are affine, the equations requiring $x$ in one team to beat all $y$ in the other either have a common solution or are inconsistent. In the first case one point blocks the other team. In the second, a sum of equations gives $0=1$, and the augmented equation vectors form an affine space as $y$ varies. An odd sum is one such vector and an even sum is a sum of two, so at most two targets suffice.

On the remaining indices draw an arc $i\to j$ if $g_{ij}$ is nonaffine. Put $H=\lceil n\ln z/z\rceil$. Discard all indices of indegree greater than $H$ using the following joint choice of blockers. For one trial choose the source uniformly among the $m$ original teams and the three labels independently and uniformly in that source. Record its four targets as in the parity test. Each index of indegree greater than $H$ is blocked in this trial with probability at least $\eta H/m$ because the source may be any one of its incoming neighbors. Use $\lceil m\ln z/(\eta H)\rceil$ independent trials. Each such index has probability at most $1/z$ of escaping all trials. Thus some choice leaves at most $m/z$ of the high-indegree indices unblocked. Record a four-point blocker from an incoming neighbor for each of these. Other indices blocked incidentally by these trials may be kept.

Write $s$ for the total recorded length. Then

$$
 s\le 4m/t+4\lceil m\ln z/(\eta H)\rceil+4m/z=O(n\ln z/z).
$$

Call the remaining teams retained. On them declare a pair bad if it is joined by at least one arc. The maximum number of bad neighbors is at most $D=H+\lceil t/\eta\rceil=O(n\ln z/z)$. Every other pair has a rule affine in each label separately.

## Blocking the possible exceptional team

If a team $T$ has no external blocker of size at most four, it is retained. By the parity test all its incoming functions are affine. Suppose at most $n/z$ of its outgoing functions are nonaffine, as guaranteed by the second assumption of the theorem. We prove that it has an external blocker of length at most

$$
 p=\left\lceil\frac{16n}{\log_2 z}\right\rceil.
$$

Suppose otherwise. Use all other original teams whose pair with $T$ has both functions affine, including any such teams discarded earlier. In this section call these the good teams. For each of these teams collect its affine equations on $x\in T$ saying that $x$ beats every vertex in it. Starting with an empty collection, add whole teams whenever the rank of the linear parts increases by at least $k=\lceil(\log_2 z)/4\rceil$. At most $n/k$ teams are added. Their equations, even with any additional list of at most $p-2n/k$ individual equations from good pairs, are consistent. Otherwise a contradiction compresses to at most two equations from each collected team as above, plus the individual equations.

Let $F$ be the nonempty affine solution space of the collected teams. Each remaining good team has fewer than $k$ independent linear parts on $F$, hence at most $2^k$ distinct equations there including constants. Each is satisfied by at least half the points of $F$, by consistency for one additional equation. Take $l=\lceil(\log_2 z)/2\rceil$ independent uniform points of $F$. The expected number of distinct restrictions missed by all of them, counted separately per team, is at most

$$
 m2^{k-l}=O(n\ln z/z^{1/4})=o(p).
$$

Fix such a choice with at most this many missed restrictions. One more point of $F$ satisfies all missed equations since $2n/k+o(p)\le p$ for large $z$. Therefore the $l+1$ points together beat every vertex in the good teams.

Every list of $a\le n-1$ targets in an $S_n$ tournament has at least $(n+1)2^{n-1-a}$ common predecessors. At $a=n-1$ a set of at most $n$ predecessors would itself admit a common predecessor, and appending that vertex would eliminate them all. For shorter lists, append a vertex of maximum outdegree among the current common predecessors, leaving at most half. At $a=l+1$ this gives $\Omega(n2^n/\sqrt z)$ predecessors. Yet they can lie only in $T$ or in the at most $n/z$ original teams excluded because of a nonaffine outgoing function of $T$. Their total size is $O(n2^n/z)$, a contradiction.

## Weighted selection on the retained teams

From here on we require only that the possible exceptional team has an external blocker of size at most $p$. The $s$ recorded targets are part of the final list. Their effects on retained teams are ignored. Use up to $n-s$ further targets, all from retained teams. After $u$ further targets let $U_i$ be the points of retained team $i$ beating all those targets whose source forms a good pair with $i$. Ignore same-team and bad-pair games. Each $U_i$ is affine or empty. Every genuine common predecessor belongs to one of these sets. For nonempty sets, called active, let

$$
 w_i=2^{u+\dim U_i-d_i},\qquad W=\sum_i w_i.
$$

Let $\mu$ be the mixture of the uniform laws on the active $U_i$ with weights $w_i/W$. For retained points let $B(x,y)=2A(x,y)-1$ on good pairs and $B(x,y)=0$ otherwise. On each active space forming a good pair with the source of $y$, the mean of $B(x,y)$ over $x$ is $-1,0$ or $1$ according as the weight vanishes, stays fixed or doubles on appending $y$. For an ignored pair the weight doubles. Writing $I(y)$ for the total weight of active teams equal to the source of $y$ or in bad pairs with it gives

$$
 W_{\rm next}=W(1+\mathbb E_{x\sim\mu}B(x,y))+I(y).
$$

Put $r=n-s-u$, $q=\lceil\sqrt{nr}\rceil$, $N=n-s-p$, and $b=\lfloor\min(q,N)/10\rfloor$. For large $z$ one has $N\ge n/2$, $b\ge q/25$. Select any active teams of combined charge at most $(N-q)_+=\max(0,N-q)$, charging $\dim U_i+1+4(D+1)$ for team $i$. Include in an auxiliary list an affine basis of each selected space.

An eligible source must be retained, different from the possible exceptional team, and in a good pair with every selected team. Exclude also sources $j$ for which the total weight of active teams equal to $j$ or in bad pairs with $j$ exceeds $(D+1)W/b$. There are fewer than $b$ such sources since each active weight is counted at most $D+1$ times. Include in the auxiliary list blockers of all excluded sources, using the original $s$ targets for discarded teams, at most $p$ for the possible exception, and at most four per remaining excluded team. Counting also $b$ further tests, this costs at most

$$
 s+p+(N-q)_++5b\le n.
$$

There exists an eligible $y$ beating all bases with

$$
 \mathbb E_{x\sim\mu}B(x,y)\le\ln(2m)/b.
$$

Indeed take the $b$ further tests independently from $\mu$. In each eligible source track its solutions to the bases and to the tests from good pairs with that source, ignoring blockers and all other tests. These solutions are affine or empty. If the displayed inequality fails for every eligible point satisfying the bases, average over the current nonempty solution space of one source. For each fixed test $x$, the mean of $B(x,y)$ over this space is $1$ when the test from a good pair beats the entire space, $-1$ when it loses to all on a good pair, and zero otherwise. The conditional probability of eliminating this space at the next test is therefore greater than $\ln(2m)/b$. A union bound over sources gives positive probability that every tracked space vanishes, contradicting $S_n$ for the auxiliary list since the blockers exclude all ineligible sources.

Append this $y$ to the final list. Affinity removes every selected team. We have

$$
 W_{\rm next}\le W(1+(\ln(2m)+D+1)/b).
$$

Since $\sum_{r=1}^{n-s}1/b\le50$, we get $W\le2^L$ with $L=O(D+\ln n)$, uniformly over all permitted selections. Thus every active space satisfies $\dim U_i\le n+L-u=r+s+L$.

At each step select as many active teams as guaranteed by this dimension bound, or all if fewer. Removing all would contradict $S_n$. With $a=s+L+1+4(D+1)$ we conclude

$$
 m>\sum_{r=1}^{n-s}\left\lfloor\frac{(N-\lceil\sqrt{nr}\rceil)_+}{r+a}\right\rfloor
 \ge N\ln\frac{n-s+a+1}{a+1}-O(n).
$$

Here the floors and the square-root terms each cost $O(n)$. We have $a=O(n\ln z/z)$, $N=n-O(n/\ln z)$ and $z\le n^{1/2}$. Consequently $m\ge n\ln z-n\ln\ln z-O(n)$ as asserted.

OpenAI Codex (GPT-6) developed this argument under the submitter’s direction.
