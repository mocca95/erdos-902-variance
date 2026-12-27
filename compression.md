# Simultaneous compression in a least-order Schütte tournament

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament has $S_n$ if it has at least $n$ players and every set $T$ of $n$ players has a common predecessor. Denote by $D(P)$ all players beating every member of $P$, and set $D(\varnothing)=V$. Put $M=f(n)$ for the least order with $S_n$ and let $B_r$ count the $n$-sets with at most $r$ common predecessors. Write $\log_2$ for the binary logarithm.

**Theorem.** For any $h=h(n)\to\infty$ with $h\le n^{O(1)}$, every tournament of order $f(n)$ with $S_n$ satisfies
$$
 B_{hn}\ \ge\ 2^{-24} M h\,
 \frac{2^{\sqrt{\log_2 h}}}{\sqrt{\log_2 h}}
 \qquad\text{for all sufficiently large }n.
$$
Thus the factor multiplying $Mh$ tends to infinity, even for arbitrarily slowly growing $h$. For example, taking $h=n/\ln n$ shows that more than $nM$ sets have at most $n^2/\ln n$ predecessors for all sufficiently large $n$. A sharper dichotomy concerns private tests, those with exactly one predecessor. With $z=\sqrt{\log_2 h}$, if
$$
 B_{hn}\le M 2^{n 2^{-2z}},
$$
then all but fewer than $M2^{-n2^{-z}}$ players each have more than $2^{-23}h 2^z/z$ private tests. The threshold on $B_{hn}$ exceeds $M$ times any fixed power of $n$. The theorem does not determine the size of $M$.

## Setup

Padding and the greedy step of appending a vertex of largest outdegree inside the subtournament induced by the current common predecessors give $|D(P)|\ge 2^{n-|P|}$ for $|P|\le n$. Every $(n-1)$-set in fact has at least $n+1$ predecessors. Otherwise a player beating all of them could be appended. We use $2^n\le M\le 2^n n^{O(1)}$. The upper bound follows from the first moment in a fair tournament.

Take
$$
 r=hn,\quad z=\sqrt{\log_2 h},\quad t=\lceil z\rceil,\quad
 K=\lfloor h2^{z-16}/t\rfloor,\quad
 s=\lfloor n2^{12-z}\rfloor,\quad
 \epsilon=s/(64n).
$$
All parameters below are used only for sufficiently large $n$. In particular $s=o(n)$, $s=n^{1-o(1)}$, $K=n^{O(1)}$, $t=o(h)$, and
$$
 tKs\le r/16,\qquad tKn\le 2^{z-16}r,\qquad
 h\epsilon^t\ge 2^{z^2+(z+1)(5-z)}=2^{4z+5}.                         \tag{1}
$$
The last inequality uses $\epsilon\ge2^{5-z}$.

Put $b=n2^{-2z}$. Suppose $B=B_r\le M 2^b$, and let $\mathcal B$ be the counted $n$-sets. Suppose there is a set $W$ of $m\ge M2^{-n2^{-z}}$ players each with at most $K/32$ private tests. Call a set $P$ of $n-1$ players small if $|D(P)|\le r$. The number $q$ of small sets is at most $nB/(M-n+1)\le 2n2^b$, since every completion is in $\mathcal B$. Consequently every set of size $n-2$ has more than $r$ predecessors, since otherwise all its $M-n+2$ one-step extensions would be small. By greedy halving,
$$
 |D(P)|>2^{j-2}r\qquad (|P|=n-j,\ j\ge2).                         \tag{2}
$$

## Delete many players

There is a set $X$ of players such that, with $p=2^{-s/8}$,
* $|X|\ge pm/2$, and $X$ misses $D(P)$ for every small $P$.
* For every $P$ of size at most $n$ with $|D(P)|>r$, the set $X$ contains less than half of $D(P)$.
* At most $pmK/8$ members $T$ of $\mathcal B$ have $D(T)\subseteq X$.

Indeed, include each member of $W$ independently with probability $p$. With probability tending to one the size is at least $3pm/4$. For each of the at most $(n+1)M^n$ sets to check in the second condition the failure probability is at most $(2\sqrt p)^r$. This suffices since $rs/n^2\to\infty$. The count in the third condition has expectation at most $pmK/32+p^2 B\le pmK/16$ for large $n$, using $b=o(s)$ and $M/m\le 2^{s/1024}$, so Markov's inequality suffices. Finally remove from $X$ the at most $qr$ players in the predecessor sets of small prefixes. Since $qr\le 2^{o(n)}$ and $pm\ge 2^{n-o(n)}$, at least $pm/2$ players remain. This only helps the other conditions.

Delete $X$ and form the list $\mathcal C$ of $n$-sets $C$ of surviving players that lost every predecessor. All lie in $\mathcal B$ and $|\mathcal C|\le pmK/8$. The plan is to assign these sets to fewer than $|X|$ new players, each assigned at most $K$ sets. A new player beats precisely the union of its assigned sets among the surviving players. Edges between new players can be arbitrary.

## Sets used to group the repairs

Write $\mathcal R=\{D(P):P\text{ small}\}$. We construct a collection of subsets of surviving players, called templates. Some templates are associated with a player $y$ of the original tournament. Each $C\in\mathcal C$ must lie in an eligible template. For an associated template, eligibility also requires that $y$ beat all but at most $s$ players in $C$. We require the following properties.
1. The number of templates is $o(pm)$. Each template misses at least one member of each $R\in\mathcal R$.
2. In an unassociated template there is a fixed set $F$ of at most $n$ players, and each eligible $C$ in it has at most $s$ members outside $F$.
3. For $1\le j\le t$, whenever $P$ is an $(n-j)$-subset of some $T\in\mathcal B$ and $|D(P)|>r$, no union of at most $j$ templates contains $D(P)\setminus X$.

We prove existence using random subsets. A template is sampled with certain forced elements $F$, at most $n$, and all other surviving players admitted independently with a common probability at most $1-\epsilon$. Different draws are independent. Far sets below may only be assigned to associated templates, and close sets only to unassociated templates of their own group. Ultimately we discard any draw that contains some member of $\mathcal R$. All of those members are disjoint from $X$.

**Sets far from the small predecessor sets.** First consider $C$ such that $|R\setminus C|>s$ for all $R\in\mathcal R$. Choose a list of at most $2M2^{-s/2}$ original players so that for each such $C$ some $y$ on the list beats all but at most $s$ of its members. One may fix an $(n-s)$-subset of each $C$. It has at least $2^s$ predecessors. Selecting players independently with probability $2^{-s/2}$ misses any one of these prescribed sets of predecessors with probability at most $\exp(-2^{s/2})$. The union bound and Markov's inequality give the list.

For each listed $y$, make $\lceil 2^{s/4}\rceil$ draws with $F=\varnothing$ and inclusion probability $1-\epsilon$, associated with $y$. For a given far $C$ and a suitable $y$, each draw contains $C$ and survives discarding with probability at least
$$
 (1-\epsilon)^n [1-q(1-\epsilon)^s]\ge \tfrac12\exp(-s/32).
$$
Indeed, condition on containing $C$ and use a union bound. Here $\epsilon s\ge 2^{16}b$ for large $n$ and $b/\ln n\to\infty$. These draws cover all far sets with probability tending to one, since the failure probability for each is at most $\exp(-2^{s/4} e^{-s/32}/2)$ and $|\mathcal C|\le M K$. Their total number is $O(M2^{-s/4})=o(pm)$.

**Sets close to a small predecessor set.** For each remaining $C$ choose $R\in\mathcal R$ minimizing $k=|R\setminus C|$, so $1\le k\le s$ by $|R|\ge n+1$. Group by $(R,F)$ with $F=C\cap R$. Then $|R|\le n+s$ and $|C\setminus F|\le k$. The number of groups is at most
$$
 q\sum_{k=1}^s\binom{n+s}{k}\le 2^{o(n)}.
$$
For each group take $\lceil 2^{s/4}\rceil$ unassociated draws with this $F$ forced and inclusion probability $a=\min(1-\epsilon,(2q)^{-1/k})$ elsewhere. Here $q\ge1$ whenever this case arises. A member of this group is eligible only in draws for its own group. Each such draw contains a given $C$ in the group and survives discarding with probability at least
$$
 a^k(1-q a^k)\ge \tfrac12\min(e^{-s/32},1/(2q)).
$$
The conditional estimate uses the minimizing choice of $k$ for every $R'$ on the list. Since $\ln(2q)=o(s)$, again all sets are covered with probability tending to one. The total number of these draws is $2^{o(n)}=o(pm)$.

**Avoiding unions.** Before discarding, the total number of draws is less than $M$. For a fixed $P$ in property 3, at least $r/2-jn\ge r/3$ members of $D(P)\setminus X$ lie outside all forced sets of any chosen list of at most $j$ draws. Each such member independently misses their union with probability at least $\epsilon^j$, using the distinct draws in the list. Hence the probability the union contains all of $D(P)\setminus X$ is at most $\exp(-r\epsilon^t/3)$. The number of choices of $P$ and lists is at most $2^n B(t+1)M^t$. By (1) the union bound tends to zero. Discarding can only help this property. This proves all requirements simultaneously.

## Replace the deleted players

Assign each $C$ to one eligible template, splitting each template's assigned sets into groups of at most $K$ sets. Use one new player per nonempty group. The number added is at most
$$
 |\mathcal C|/K+o(pm)\le pm/8+o(pm)<|X|.
$$
The new order is at least $n$ because $X$ contains less than half of $D(\varnothing)=V$. Write $O_i$ for the union beaten by new player $i$ among the survivors. Thus $|O_i|\le Kn$. For an associated group all but at most $Ks$ members of $O_i$ lose to its original player $y_i$. For an unassociated group $|O_i|\le n+Ks$.

Tests using only surviving players have been repaired. Suppose a failing test uses $j\ge1$ new players and write $P$ for its $n-j$ surviving players. Then
$$
 D(P)\setminus X\subseteq\bigcup_{i=1}^{j} O_i.                     \tag{3}
$$
For $j>t$, (2) makes the left side larger than $2^{j-3}r>jKn$ by (1) and monotonicity of $2^j/j$, which is impossible. For $j\le t$, append to $P$ the associated players $y_i$ of all the associated groups, taking their union in the original tournament, and call this set $P'$. Repeated or already present players can simply be omitted. By (3),
$$
 |D(P')\setminus X|\le j(n+Ks)\le tn+r/16<r/2.
$$
Consequently $|D(P')|\le r$ by the choice of $X$. Pad $P'$ to any $n$-set $T$ of original players. It belongs to $\mathcal B$ and contains $P$.

If $|D(P)|>r$, (3) contradicts property 3 of the templates. Otherwise (2) forces $j=1$ and $P$ is small. Its predecessors are disjoint from $X$, and the single template misses a member of $D(P)$, again contradicting (3).

We have produced a smaller tournament with $S_n$, a contradiction. Thus no such $W$ exists under the bound on $B_r$. Since $K\ge h2^{z-18}/z$ for sufficiently large $n$, this proves the private-test assertion. Summing over the players gives the first assertion as private tests at different players are distinct.

OpenAI Codex (GPT-6) developed this argument under the submitter’s direction.
