# How many reserve players must remain after blocking the main teams?

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let a tournament with at least $n$ players have $S_n$, meaning that every $n$ of them have a common predecessor. Write $D(Y)$ for the players beating all of $Y$, and $f(n)$ for the least possible order. A set of targets **blocks** a player if that player is not in $D(Y)$. This includes the targets themselves.

Partition the players into a main set $P$ and reserves $R$. We prove a restriction on schemes with a short list blocking $P$ and simple comparisons across the partition. In particular, just moving the [two-translation construction](hyperplanes.md) to balanced binary projections of dimension $n-o(n)$ with few tags and keeping the same reserve mechanism cannot give the order $O(n2^n)$. This restriction concerns the specified mechanisms. The general order of growth remains open.

## A finite bound

Suppose some list of $b$ targets anywhere in the tournament blocks all of $P$. To every main player assign one of $s\ge1$ binary strings indexed by $R$, called profiles. For every $y\in R$, suppose that among the main players at most $d$ have a profile whose entry at $y$ differs from their actual result against $y$ (one for a win). Here $b,d$ are nonnegative integers. The reserve games are arbitrary.

Let $0<\eta<1$, and take
$$
 u=\left\lceil\log_{8/7}(2s/\eta)\right\rceil,\qquad
 v=\left\lceil\log_{4/3}\big(2\max(1,9du)/\eta\big)\right\rceil,\qquad
 t_0=2b+u+v .
$$
For each $t_0\le t<n$ there is a $t$-set $Y$ with
$$
              D(Y)\subseteq R,\qquad |D(Y)|\le \frac{|R|2^{-t}}{1-\eta}.       \tag{1}
$$
In particular, writing $\tau_j(R)$ for the minimum size of a set in the induced reserve tournament meeting every common predecessor set there of $j$ targets, we obtain
$$
             |R|\ge(1-\eta)2^t\tau_{n-t}(R)
                       \ge (1-\eta)2^t f(n-t).                            \tag{2}
$$
Indeed, appending arbitrary tests of $n-t$ players to $Y$ shows that $D(Y)$ meets every such predecessor set, by padding repeated targets. There are more than $n-t$ members of $D(Y)$, since otherwise one could append them all and leave none. In particular the size requirement for $\tau_{n-t}(R)$ holds. Any transversal for those tests also induces $S_{n-t}$ by testing its own players, and must have more than $n-t$ members.

### The reserve process

Keep $A$ equal to the reserves beating the targets so far. Use at most $b$ forced steps and at most $u+v$ random steps, stopping as soon as either limit is reached or $A$ is empty.

* If any main player beats more than $3/4$ of $A$, choose one such player as target. This is a forced step, even if the player is already blocked. It leaves at most $|A|/4$ reserves.
* Otherwise choose a uniform member of $A$ as target. This leaves $(|A|-1)/2$ reserves in expectation by the tournament identity. Every still unblocked main player has conditional probability at most $3/4$ of remaining unblocked.

If $A$ becomes empty, append the prescribed $b$ targets blocking the main players. This would contradict $S_n$ after padding, so this case cannot occur. Let $j$ be the number of steps and $h$ the number of forced steps. Then $2^{j+h}|A|$ is a nonnegative supermartingale, with expectation at most $|R|$ at the bounded stop. If $h=b$, append the $b$ prescribed targets. The extra moves do not enlarge $A$, and the normalization $2^{j+h}$ already accounts for them. If $h<b$, append nothing yet. In both cases continue to $t$ steps by taking a reserve of maximum outdegree within $A$ whenever possible, thereby at least halving $|A|$ at each step. If $A$ is empty, fill arbitrarily. This proves $\mathbb E 2^t|A|\le |R|$ for the final reserve count. Repetitions in the list can be removed and the list padded to $t$ distinct targets without adding survivors.

### Controlling the main players

If $b=0$ there are no main players, so suppose $b>0$. On a path stopping with $h=b$ every main player is blocked after the appended list. To bound the probability of failure on the other paths, keep all still unblocked main players at first in their profile classes. During the first $u$ random steps perform the following updates just before or after each random choice.

Before choosing, remove from tracking all classes whose profile predicts wins against more than $7/8$ of the current $A$. At most $8d$ still tracked players are removed this way per random step. In fact each of them differs from its profile on more than $|A|/8$ members of $A$ since this is a random step. Summing the disagreements by reserve gives at most $d|A|$. After choosing, drop every class whose profile predicts a loss to the chosen reserve. At most $d$ actual survivors are dropped by this second rule. Removing a player from tracking here does not block the player in the tournament.

At each random step the conditional probability of retaining any given tracked class is at most $7/8$. Forced steps cannot revive a dropped class. Consequently the probability of reaching the first $u$ random steps with any tracked class left is at most $s(7/8)^u\le\eta/2$. This multiplication only uses the conditional bounds just before each random choice, with early termination counting as zero for the event. When none remain, at most $9du$ main players can be unblocked since each is among the players dropped on some step. The probability of reaching another $v$ random steps with any of them still unblocked is at most $9du(3/4)^v\le\eta/2$. Thus all main players are blocked with probability at least $1-\eta$. Conditional on this event the expected final reserve count is at most $|R|2^{-t}/(1-\eta)$, proving (1).

## Consequences

Suppose $b+\ln(s+d+2)=o(n)$. We may take $\eta=1/n$ and $t=o(n)$ with $t\ge t_0$ and $t\ge20\log_2 n$. Three consequences follow.

1. The [unrestricted lower bound](affinity.md) gives $|R|\ge(.776632-o(1))n2^n$.
2. At indices $n$ such that $f(n)/(2^n n^w)$ is a new minimum for some fixed $w>0$, a tournament of order $(1+o(1))f(n)$ must have $|P|=o(f(n))$. Indeed $2^t f(n-t)\ge (1-t/n)^w f(n)$. In particular such record indices exist arbitrarily far out for $w>2$ by the known upper bound.
3. Suppose first that the reserve tournament is sampled independently and fairly on a prescribed set of size $r_n$. Even if the remaining games are all chosen after seeing it, with high probability an extension satisfying the hypotheses and $S_n$ requires $r_n\ge(\ln2-o(1))n^2 2^n$. To see this we may assume $r_n\le n^2 2^n$ and $r_n\ge.7n2^n$, by the first assertion. Put $N=\lfloor\log_2 r_n\rfloor$. The [simultaneous random transversal theorem](typical.md) applies at $n-t\le N-14\log_2 N$. It gives $\tau_{n-t}(R)=(\ln2+o(1))(n-t)N2^{n-t}$ there with high probability. Use (2). The bound remains valid with parameter choices after seeing the games, subject to a common $o(n)$ bound on $b+\ln(s+d+2)$.

## Balanced binary projections

Consider main teams with tags as in [the construction over eleven elements](hyperplanes.md). Suppose there are at least two teams, with $s=2^{o(n)}$ tags in total, each containing all vectors in $\mathbb F_2^D$. Let every team vector $v_j$ be nonzero. Suppose that between two different teams $i,j$, a game depends on the two tags and the bit $v_j^T x-v_i^T y$ by a balanced rule, meaning that the two bit values give opposite winners. Games within teams are unrestricted. Against reserves assume one profile per tag, allowing at most $d=2^{o(n)}$ errors per reserve or no errors at all.

Use one tag in the first team. The origin and $\lceil\log_2(2s)\rceil$ further vectors in this tag suffice to block all other main teams. Indeed if the further vectors are independent uniform, the probability of missing a one on any of the at most $s$ nonzero projections is at most $1/2$. Both bit values then occur against every outside main player. Two vectors in one tag of a different team similarly block the first team. This gives $b=o(n)$. Consequently (2) applies, including all three asymptotic consequences. For instance, setting $D=n-o(n)$ in a tournament of order $2^{n+o(n)}$ gives at most $2^{o(n)}$ tags. A reserve population of at most $2^n$ players as in the original mechanism is then insufficient.

The balanced hypothesis is important. Independent fair bits for the two possible projection values sometimes give a constant game rule at a pair of tags. The two-value blocking argument need not work there.

## Finite checks

Run `make blockers` for the [program](blockers.py) and [output](blockers.txt). Two auxiliary games on 53 reserves enumerate the state transitions with exact rational probabilities and check both kinds of losses from tracking, the stopping cost and the error bound. The examples test the process separately from the tournament property. They allow extra main players to survive forced steps and count the event of exhausting the reserves as a successful stop, since the fixed list can then be used. The program also checks the two-value blocking test on all nonzero directions in four small binary dimensions. The proof does not depend on these numerical checks.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
