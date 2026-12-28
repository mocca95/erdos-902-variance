# Poisson limits in random Cayley tournaments

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let $G$ have odd order $M\ge n$. Form $D$ by independently choosing one element uniformly from each pair $\{a,a^{-1}\}$ outside the identity. Give $G$ the tournament
$$
 u\to v\quad\Longleftrightarrow\quad u^{-1}v\in D.
$$
Property $S_n$ says that every $n$-set has a common predecessor. Equivalently, $D$ contains a left translate of every $n$-set. Thus we ask for an $n$-universal set in the sense of [Alon, Bukh and Sudakov](https://arxiv.org/abs/0711.1604), with a prescribed relation between inverse elements. In terms of [covering by translates](https://doi.org/10.1002/rsa.20346), failure means that $n$ left translates of $G\setminus D^{-1}$ cover $G$. Indeed, a target $a$ rules out precisely the players in $a(G\setminus D^{-1})$.

Translation symmetry saves a factor $M$ in the number of typical tests. This changes the threshold by about $(\ln 2)n2^n$ vertices relative to the union bound for independent games. Under the large element order hypothesis below the leading term remains $(\ln 2)n^2 2^n$. The [general group threshold](subgroups.md) can be higher. The random results leave open the possibility of much smaller specially chosen examples. See also [obstructions for certain deterministic choices](singer.md).

## Results

Write $\mu=M2^{-n}$, $L=\ln 2$, and let $n\to\infty$ with $2^n\le M\le Cn^2 2^n$ for a fixed $C$. Below $2^n$ even counting the $n$-subsets of the $M$ outneighborhoods of size $(M-1)/2$ rules out $S_n$.

**Common predecessors.** Put
$$
 N_S=\binom{M}{n}/M,\qquad z=\mu-\ln N_S .
$$

* If $z\to-\infty$, the probability of $S_n$ tends to zero on **every** sequence of groups of odd order, including nonabelian groups. In particular this holds throughout $M\le (L-\epsilon)n^2 2^n$ for each fixed $\epsilon>0$.
* Suppose every nonidentity element has order greater than $2n$, as for a cyclic group of prime order in this range. If $z\to+\infty$, the probability tends to one. If $z\to c\in\mathbb R$, the number of left translation orbits of $n$-sets without a common predecessor converges to $\operatorname{Poisson}(e^{-c})$. Thus the probability of $S_n$ tends to $\exp(-e^{-c})$.

For example, write $a=1+\ln L-L$. The choice
$$
 \mu=Ln^2+n\ln n+an+(1/L-5/2)\ln n+a/L-\ln L-\tfrac12\ln(2\pi)+o(1)
$$
gives $z=o(1)$ by substituting $\ln\mu=2\ln n+\ln L+(\ln n+a)/(Ln)+o(1/n)$ in $\ln N_S=(n-1)\ln M-\ln(n!)+o(1)$ and using Stirling's formula. Hence cyclic tournaments exist at these orders under the order condition. This is a more restricted construction than [repairing independent games](simultaneous.md), which gives a smaller unrestricted upper bound.

**All patterns.** Now assume $G$ is abelian and every nonidentity element has order greater than $2n$. The tournament is $n$-existentially closed if every assignment of wins and losses against $n$ targets is realized by some player outside the targets. [Bonato, Gordinowicz and Prałat, Theorem 2.1](https://doi.org/10.55016/ojs/cdm.v5i2.62061) obtain this property with high probability in the fair cyclic model at order $O(n^4 2^n)$. Here we obtain the following transition. Set
$$
 N_F=\frac{2^n}{2M}\binom{M}{n},\qquad
 N_R=2^{n/2}\binom{(M-1)/2}{n/2}\quad(n\text{ even}),
$$
$$
 z=
 \begin{cases}
 \mu-\ln N_F & (n\text{ odd}),\\
 \mu/2-\ln N_R & (n\text{ even}).
 \end{cases}
$$
The probability tends to zero or one as $z$ tends to $-\infty$ or $+\infty$, respectively. For $z\to c\in\mathbb R$ the number of unrealized pattern orbits, under translations and reflection with sign reversal, tends in distribution to $\operatorname{Poisson}(e^{-c})$. Again the limiting success probability is $\exp(-e^{-c})$.

Both thresholds have $\mu\sim Ln^2$. In the second theorem the parity effect comes from the patterns fixed by a reflection with sign reversal. They can exist only for even $n$. There are far fewer such patterns, but their possible witnesses occur in pairs except possibly at the center.

The order condition allows sequences in all these windows. In any interval of length $2^{n/2}$, inclusion and exclusion over primes up to $2n$ counts integers coprime to their product with main term at least $2^{n/2}/(2n)$ and error at most $2^{\pi(2n)}$, smaller by the standard estimate $\pi(t)=O(t/\ln t)$. For the main term use $\prod_{j=2}^{2n}(1-1/j)=1/(2n)$. Near $\mu\sim Ln^2$, changing $M$ by $O(2^{n/2})$ changes each displayed $z$ by $o(1)$. Taking cyclic groups of the resulting orders suffices.

## Avoiding dependent events

Let $B_i$ be events determined by independent variables, with probabilities $q_i\le p$. Join two distinct indices if their events use a common variable. Suppose the maximum degree is at most $b$ with $bp=o(1)$ and $p=o(1)$. Write
$$
 \lambda=\sum_i q_i,\qquad
 \Delta=\sum_{\{i,j\}\text{ joined}}\Pr(B_i\cap B_j)
$$
with **unordered** pairs. Then
$$
 -\lambda-O((b+1)p\lambda)
 \ \le\ \ln\Pr(\text{none})\
 \le\ -\lambda+\frac{\Delta}{1-4bp}.                              \tag{1}
$$

To prove this, condition on avoidance of any subfamily omitting $i$. The conditional probability of $B_i$ is at most $q_i/(1-2bp)\le 2p$. Indeed, split that subfamily into the nonneighbors $U$ and neighbors $V$ of $i$. Avoidance of $U$ leaves $B_i$ independent of the conditioning, and the conditional probability of avoiding $V$ is at least $1-2bp$ by the union bound and induction on the size of the subfamily. If $V$ is empty use independence directly. The same induction gives positivity of all avoidance probabilities, by adding one event at a time. This proves the lower bound in (1) by taking logs of successive avoidance probabilities.

Likewise, for any additional event $E$ touching at most $d$ events of a conditioning subfamily with $2dp<1$, the conditional probability is at most $\Pr(E)/(1-2dp)$. Given avoidance of $U$, apply this to $B_i\cap B_j$ for $j\in V$, with $d\le 2b$. Subtracting these conditional probabilities from $q_i$ gives a lower bound for the probability of $B_i$ and avoidance of $V$ given avoidance of $U$. Dividing by the conditional probability of avoiding $V$ can only increase the latter probability. Multiplying the resulting upper bounds on successive avoidance probabilities gives (1).

## Witnesses and their overlaps

For $S_n$ represent a test by an $n$-set $A$ and write $T_x A=xA$. The witness event at $x$ is $xA\subseteq D$, corresponding to player $x^{-1}$. For all patterns use additive notation and identify $A$ with $n$ pairs $(a,\sigma)$ at distinct positions $a$, with $\sigma=\pm1$ prescribing a win or loss for the witness. The event at $x$ requires $x+a\in D$ for $\sigma=1$ and $-(x+a)\in D$ for $\sigma=-1$, with every $x+a\ne0$. It corresponds to player $-x$. On signed tests use the group of transformations
$$
 T_b(a,\sigma)=(b+a,\sigma),\qquad R_b(a,\sigma)=(b-a,-\sigma).
$$
Indeed $R_0$ preserves the requirements on $D$ and $T_x R_b=R_0 T_{-x-b}$. Thus realization is constant on each orbit. On unsigned tests we use only translations.

A candidate $x$ is ordinary if its translated positions avoid the identity and no two are inverses. At most $O(n^2)$ candidates per test are exceptional. In the nonabelian case $(xa)^{-1}=xb$ implies $(xa)^2=b^{-1}a$, which determines $x$ uniquely since squaring is bijective in a group of odd order. Each ordinary event has probability $p=2^{-n}$. Each exceptional event either is impossible or has probability at most $2^{-n/2}$, since any inverse pair accounts for at most two positions.

For a fixed number $k$ of tests, each event touches at most $2kn^2$ ordinary events, as matching one position directly or by inversion fixes the other candidate. We may choose any subfamily of ordinary events and apply (1) with $b=2kn^2$. The lower error in (1) is $o(1)$ since $\lambda\le k\mu$. The extra-event estimate following (1) shows that additionally excluding all exceptional witnesses changes an avoidance probability by a factor $1+o(1)$, uniformly.

Use the distance $d(A,B)=n-|A\cap B|$ on tests, counting the signs in the signed case. This is half the symmetric difference. For two ordinary events at $x,y$ for tests $A,B$, an inverse match of positions is incompatible in the unsigned case. In the signed case a direct match requires equal signs and an inverse match requires opposite signs. If both types of positional match occur in the signed case, the equations
$$
 x+a=y+b,\qquad x+a'=-(y+b')
$$
fix $x,y$ since doubling is bijective. Such pairs contribute $O_k(n^4p)=o(1)$ to $\Delta$. For every remaining compatible joined pair the joint probability is
$$
 p\,2^{-d(A,hB)},\qquad
 h=T_x^{-1}T_y\ \text{for direct matches},\qquad
 h=T_x^{-1}R_0T_y\ \text{for inverse matches}.                       \tag{2}
$$
In the second formula we are in the signed case. This follows by counting distinct fair bits used. For each fixed $x$, a transformation $h$ determines $y$ in its respective formula. Put $s=\lceil 8\log_2 n\rceil$. Pairs with distance greater than $s$ contribute at most $O_k(Mn^2p\,2^{-s})=o(1)$. All error terms here and below are uniform for fixed $k$.

## Tests with few close copies

We consider three families of orbits.

* For $S_n$, take all $A$ with $d(A,T_g A)>4s$ for every $g\ne 1_G$.
* For all patterns, take first the $A$ with $d(A,T_g A)>4s$ for all $g\ne0$ and $d(A,R_g A)>2s$ for every $g$.
* When $n$ is even take also, as a separate family, the $A$ satisfying the same translation condition and fixed by some $R_b$. Two different such reflections would give a nontrivial translation fixing $A$. Translate the unique center $b/2$ to zero to represent each orbit. In this representation $R_0 A=A$ and $d(A,R_g A)=d(A,T_g A)$.

Within each family write $r$ for the stabilizer size, respectively $1,1,2$. Every transformation not fixing $A$ moves it by distance greater than $2s$. In the last family the events for $x$ and $-x$ coincide. Keep one ordinary event per pair, since $x=0$ is exceptional there. In the first two families keep every ordinary event. Each orbit then contributes
$$
 \lambda=\mu/r+o(1)=v+o(1),\qquad v=\mu/r.
$$
For one orbit all contributions to $\Delta$ sum to $o(1)$. Indeed a transformation from (2) fixing $A$ would give the same retained candidate.

Call two distinct orbits close if $d(A,hB)\le s$ for some allowed $h$. For a given $A,B$, all such $h$ differ by right multiplication by a stabilizer of $B$, by the triangle inequality. Hence each retained $x$ for $A$ has at most one retained $y$ for $B$ giving such a match. For the centered third family use $T_x^{-1}T_y R_0=T_x^{-1}R_0T_{-y}$. The two possibilities differ by replacing $y$ by $-y$, and only one was retained. Each such pair in (2) has joint probability at most $p/2$ by distinctness of the orbits. Therefore a close pair contributes at most $v/2+o(1)$ to $\Delta$ between its two members. Other pairs contribute $o(1)$.

For $k$ distinct orbits in one family with no close pair, the probability of missing them all is
$$
 \exp(-kv+o(1)).                                                     \tag{3}
$$
This uses both sides of (1). If their graph of close pairs has $j<k$ components, select one close pair from a nontrivial component and one orbit from every other component. Applying the upper bound in (1) to just those $j+1$ tests gives at most
$$
 \exp(-(j+1/2)v+o(1))                                                \tag{4}
$$
for missing the original list.

## Counting the orbits and taking moments

In any odd order group, the number of unsigned tests violating the translation condition is at most
$$
 M(nM)^{\lfloor n/3\rfloor+4s+1}.
$$
Indeed for a fixed nonidentity $g$, the cycles of left multiplication by $g$ have length at least three. Record the occupied full cycles, at most $\lfloor n/3\rfloor$, by one point per cycle. The remaining occupied runs on cycles have at most $4s$ starting points, since each start belongs to $A\setminus T_g A$. Record their starts and lengths. A list of at most $\lfloor n/3\rfloor+4s$ point-length pairs suffices, using the cycle length for a full cycle. The bound is $o(\binom{M}{n})$. Thus the first family has $(1+o(1))N_S$ orbits.

When all nonidentity elements have order greater than $2n$, there are no full cycles. Even allowing signs, at most
$$
 2^n M(nM)^{4s+1}=\exp(O(n\ln n))                                  \tag{5}
$$
tests violate the translation condition. A signed violation implies an unsigned violation on the positions. For a fixed $R_b$, the signed letters in a test within $2s$ of its reflection consist of at most $n/2$ complete pairs and at most $2s$ unmatched letters. This reflection has no fixed signed letter. Over all $b$, the number of such tests is at most
$$
 M(2M)^{\lceil n/2\rceil+2s+1}=\exp((L/2+o(1))n^2).                 \tag{6}
$$
It follows that the second family has $(1+o(1))N_F$ orbits. An exact reflection symmetry requires even $n$. After centering at zero, choose $n/2$ opposite pairs of nonzero positions and choose opposite signs within each pair. This gives exactly $N_R$ centered tests before excluding (5). Every remaining orbit has a unique centered test since $R_0$ fixes it and no nonzero translation does. Thus the third family has $(1+o(1))N_R$ orbits.

In any one family let $N$ be the corresponding $N_S,N_F$ or $N_R$. Then $\ln N\sim Ln^2/r$. Each orbit has at most $\exp(O(n\ln n))$ close neighbors, since one can choose a representative of any such neighbor by changing at most $s$ letters. For fixed $k$, ordered lists with $j$ connected components number at most
$$
 N^j\exp(O_k(n\ln n)),
$$
by choosing roots and extending along a spanning forest. Thus $(1+o(1))N^k$ ordered lists have $k$ components.

Let $X$ count missed orbits in this family. By (3), $\mathbb EX=(1+o(1))Ne^{-v}$. If $v-\ln N\to c$, (3) gives a contribution tending to $e^{-kc}$ to the $k$th factorial moment, and (4) makes every other contribution $o(1)$. This proves the Poisson limit by factorial moments. If $v-\ln N\to+\infty$, the first moment gives $X=0$ with high probability. If $v-\ln N\to-\infty$, the mean diverges. For $k=2$ the contribution of (4) divided by the squared mean is at most
$$
 N^{-1}\exp(v/2+O(n\ln n))=o(1).
$$
Thus the variance is $o((\mathbb EX)^2)$ and $X>0$ with high probability. Applied to the first family this already proves the failure assertion on every group of odd order.

## Tests with many close copies

Assume for the rest of the proof that every nonidentity element has order greater than $2n$ and that $\mu\ge (L-o(1))n^2$, as needed in the windows and on the success side. We first give a uniform bound even when a test has many nearly identical translates.

For any test put $B_t=\{g:d(A,T_g A)\le t\}$, using signs when present. For $1\le t\le 2s$,
$$
 |B_t|\le 24t.                                                       \tag{7}
$$
Indeed $B_t$ is symmetric and contains the identity. For $m=\lfloor n/(2t)\rfloor$ its $m$-fold product lies in $B_{mt}$ by the triangle inequality. Also $\sum_g|A\cap T_g A|\le n^2$ by counting ordered pairs, so $|B_t^m|\le 2n$. If $B_t$ is nontrivial, its generated subgroup has more than $2n$ elements. In the Cayley graph generated by $B_t$, take a shortest path from the identity to a point outside the ball of radius $m$. At distances $0,3,6,\ldots$ up to $m-1$ along this path, the radius-one balls are disjoint and lie inside the ball of radius $m$. Thus $(m/3)|B_t|\le 2n$, proving (7). The trivial case is immediate.

In the signed case the number of reflections moving $A$ by at most $t$ is at most $|B_{2t}|$, by composing with any one of them. At distance zero there is just the identity and at most one reflection. Hence the sum of $2^{-d(A,hA)}$ over transformations of distance at most $s$ is at most
$$
 2+\sum_{t=1}^s 72t\,2^{-t}\le146.
$$
Keep all ordinary events of this test, even duplicates. By (2) their $\Delta$ is at most $146\mu+o(1)$. Now independently retain each event with probability $\theta=1/400$, using a separate auxiliary bit of that bias per candidate. This multiplies $\lambda$ by $\theta$ and $\Delta$ by $\theta^2$. Missing the test implies no retained event occurs, so (1) bounds its probability by
$$
 \exp(-\mu/800+o(1)).
$$
By (5) with high probability no test violating the translation condition is missed. This finishes the common predecessor theorem.

For signed tests satisfying the translation condition but within $2s$ of a reflection without being fixed by it, there is at most one such reflection. Two would give a nontrivial translation at distance at most $4s$. By (2) the only pairs still to bound correspond to that reflection, say $R_b$, giving $y=-x-b$. There are at most $M/2$ unordered pairs of distinct candidates of this form. Each contributes at most $p/2$. Consequently $\Delta\le\mu/4+o(1)$ and (1) bounds the probability of missing this test by $\exp(-3\mu/4+o(1))$. The count (6) makes their total probability $o(1)$.

For the signed problem only the second family remains when $n$ is odd. For even $n$, the third family governs the transition, since
$$
 \frac{N_R^2}{N_F}
 =(1+o(1))\,2M\,\frac{\binom{n}{n/2}}{2^n}\longrightarrow\infty .
$$
Here the binomial approximations use $n^2/M=o(1)$. Thus if $\mu/2-\ln N_R$ is bounded below, the expected number missed in the second family tends to zero. On the failure side the third family alone suffices. This proves the all-patterns theorem.

## Finite checks

Run `make cayley` from this directory. The [program](cayley.py) checks inverse pairs and overlaps in an odd nonabelian group and compares the orbit counts and witness events with exhaustive enumeration in small cyclic tournaments. The [recorded output](cayley.txt) includes the cyclic group of order 25. Of 4096 connection sets, 4076 give $S_2$ and 4060 realize all patterns on pairs. Each result is checked both on translation orbits and by reconstructing all games. The proofs do not use the computations.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
