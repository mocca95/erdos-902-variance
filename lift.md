# A growth restriction on successive duplications of a Schütte tournament

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order at least $n$ has $S_n$ if every $n$ players have a common predecessor. Write $f(n)$ for the minimum possible order. A recurrence $f(n+1)\le 2f(n)+O(2^n)$ would give $f(n)=O(n2^n)$. We give an obstruction to proving such a recurrence by iterating a particular construction.

Consider a sequence of tournaments $T_i$ of orders $M_i$ with $S_i$, starting at any fixed index. At each step replace every player by two copies. Keep every game between copies of different players in the direction of the original game. Play each game between siblings arbitrarily and add any number of extra players, called reserves. All games involving the new reserves are arbitrary. At the next step every player, including every reserve, is duplicated.

**Theorem.** Suppose
$$
                       M_i-f(i)=O(M_i/i).
$$
Then
$$
 \liminf_{i\to\infty}\frac{\ln(M_i/2^i)}{\ln i}\ge \xi,
 \qquad 1.460463<\xi<1.460464.                                   \tag{1}
$$
Here $t=4/9$, $F(t)=1-t+t\ln t$, and $\xi$ is the unique root in $(1,2)$ of
$$
                 \xi(\xi-1)F(t)=(2-\xi)(1-t\xi)\ln 2.
$$
The left side increases and the right side decreases on this interval. The parameter $t$ controls the number of reserves sampled. We chose a simple fraction near the best value for this estimate.

In particular this method cannot maintain orders within $O(2^i)$ of $f(i)$ using $O(2^i)$ new players per step. The first assumption implies the hypothesis since $f(i)\ge (i+1)2^{i-1}$, and the second implies $M_i=O(i2^i)$ by summation.

The result also holds without the order hypothesis if the maximum outdegree of each $T_i$ is at most $(1/2+O(1/i))M_i$. With neither hypothesis the argument below gives a degree constraint. The theorem leaves open the unrestricted recurrence, including constructions in which games between copies are changed or each stage starts over with a different minimum tournament.

## Without reserves

Suppose a tournament with $S_b$, $b\ge2$, has a $b$-set $H$ with a unique predecessor $p$. This always holds at minimum order, since the order is at least $b+1$ and deleting a player must destroy $S_b$. If some $h\in H$ beats the rest of $H$, take $q$ beating $p,h$ by $S_2$. Otherwise take any $q$ beating $p$. In both cases $q\notin H$ and $q\ne p$. The set $H\cup\{q\}$ beats every player at least once, **including all its own members**. Indeed $H$ beats every outside player except $p$, and $q$ beats $p$ and the only possible member of $H$ unbeaten by the others. Therefore replacing every player by any nonempty tournament while keeping the original games between groups always fails $S_{b+1}$. One arbitrary representative of each of the $b+1$ groups suffices to witness the failure.

## Two last targets

For any tournament with $S_i$, every set of size at most $i$ has a common predecessor by padding. Each $(i-1)$-set has at least $i+1$ common predecessors. Otherwise a single player beating them all could be appended. Inside the set of common predecessors of a shorter list we can append a player of maximum outdegree, thereby at least halving the number left. This proves $f(i)\ge(i+1)2^{i-1}$. Moreover the predecessors of a single player induce a tournament with $S_{i-1}$ by appending targets within that set. Thus the maximum outdegree $d_i$ satisfies
$$
                         d_i\le M_i-1-f(i-1).                        \tag{2}
$$

Fix $2\le b<n$ in the sequence. Write $k=n-b$ and let $O$ be the old players in $T_n$, those descended from $T_b$. Every player $z$ in $T_b$ has a class of $2^k$ descendants in $O$. Its internal tournament is transitive, by induction, so it has a player $v_z$ beating every other member of the class. Put $R=V(T_n)\setminus O$. For any probability law $p$ on $T_b$ write
$$
 a_z=\sum_{x\colon z\to x}p_x,\qquad
 c_r=\sum_{x\colon r\to v_x}p_x\quad (r\in R).
$$
Then
$$
            \frac{\sum_z a_z^{n-2}}{b+1}+
            \frac{\sum_{r\in R} c_r^{n-2}}{n+1}\ge1.                \tag{3}
$$

Draw $n-2$ indices independently from $p$ and take their representatives as targets. If $L$ is the set of old classes containing any common predecessor, its expected size is the first numerator. No class can beat its own representative. The number of surviving reserves has expectation the second numerator. For every realization we must have $|L|\ge b+1$ or at least $n+1$ surviving reserves. Otherwise use $S_b$ in $T_b$ to find one more old target whose original beats all the indices in $L$, eliminating every surviving old player. Use $S_n$ in $T_n$ to find a target beating every surviving reserve. The list of at most $n$ players would then have no predecessor. Taking expectations proves (3).

## Sampling both groups

For the degree application assume $R\ne\varnothing$. Sample $n-2-\ell$ targets uniformly in $O$ and $\ell$ uniformly in $R$, independently with replacement. Here $0\le \ell\le n-2$. For the old players count classes using just the targets in $O$. A class can survive only if each such draw comes from a class beaten by the original or from its own class.

For each reserve $r$ write $c'_r$ for the fraction of $O$ it beats and $q_r$ for the fraction of $R$ it beats, counting a self-game as a loss. The argument of (3) gives
$$
 1\le
 \frac{M_b}{b+1}\left(\frac{d_b+1}{M_b}\right)^{n-2-\ell}
 +\frac{1}{n+1}\sum_{r\in R}(c'_r)^{n-2-\ell}q_r^\ell,             \tag{4}
$$
with $0^0=1$. This holds also for $R=\varnothing$ with $\ell=0$ and an empty sum. The two fractions are linked by
$$
        (1-\eta)c'_r+\eta q_r\le d_n/M_n,\qquad \eta=|R|/M_n.       \tag{5}
$$
Sampling some reserves penalizes precisely the rows with a high score against old players if the overall scores are close to half. Equations (4) and (5) remain valid for arbitrary old classes of equal size $2^k$ with all games between classes prescribed by $T_b$, even if there are no intermediate stages.

## Growth

Put $g_i=M_i/2^i$. This is nondecreasing. Suppose for some $1<\theta<\xi$ there are arbitrarily large $n$ with $g_n\le n^\theta$ at which $g_n/n^\theta$ is a running minimum. Such a $\theta$ and such indices exist if (1) fails. For $j$ in the sequence up to $n$ we have
$$
                  1\le g_n/g_j\le(n/j)^\theta.                      \tag{6}
$$
Choose fixed constants
$$
        \frac{\theta-1}{(1-t\theta)\ln2} < \beta_1 < \beta_2 < \frac{2-\theta}{\theta F(t)} .
$$
We can take an integer $k$ between $\beta_1\ln n$ and $\beta_2\ln n$ such that $b=n-k$ satisfies $g_b/g_{b-1}=1+O(1/n)$. Indeed the sum of the nonnegative logarithms of these successive ratios over that interval is $O((\ln n)/n)$ by (6), and there are $\Omega(\ln n)$ choices. Also $g_n/g_{n-1}=1+O(1/n)$ directly.

By the hypothesis and (2), for $i=b,n$ we obtain
$$
 \frac{d_i+1}{M_i}\le
  1-\frac{g_{i-1}}{2g_i}(1-O(1/i))\le\frac12+O(1/n).
$$
This is also immediate under the alternative score hypothesis.
Set $u=n\eta$, $\ell=\lfloor tu\rfloor$. By (6),
$$
      u=n(1-g_b/g_n)\le n(1-(1-k/n)^\theta)\le \theta k.
$$
The first term on the right of (4) is therefore
$$
              O(n^{\theta-1}2^{-k+\ell})
              =O(n^{\theta-1}2^{-(1-t\theta)k})=o(1).
$$

For a reserve put $a=2q_r\in[0,2]$. By (5),
$$
 2c'_r\le 1+\frac{(1-a)\eta+O(1/n)}{1-\eta}.
$$
Since $u,\ell=O(\ln n)$, the bound $1+x\le e^x$ gives uniformly
$$
 (c'_r)^{n-2-\ell}q_r^\ell
    \le O(2^{-n})e^{(1-a)u}a^\ell
    \le O(2^{-n})e^{u F(t)}.                                       \tag{7}
$$
For the last inequality, if $\ell=0$ use $u<1/t$. Otherwise the maximum over $a\ge0$ occurs at $a=\ell/u$, with logarithm $uF(\ell/u)$. Because $t/2\le\ell/u\le t$, the derivative $F'(s)=\ln s$ is bounded on this range, and replacing $\ell/u$ by $t$ changes the logarithm by $O(1)$.

There are $|R|=O(2^n n^{\theta-1}\ln n)$ reserves. By (7), the second term on the right of (4) is
$$
   O(n^{\theta-2}\ln n)\exp(\theta k F(t))
      = O(n^{\theta-2+\theta\beta_2 F(t)}\ln n)=o(1).
$$
This contradicts (4) and proves (1).

## Checks

The [finite checks](lift.py) test the argument without reserves on Paley tournaments and verify the bracket for $\xi$ by rational arithmetic. For (3) with uniform $p$ and (4) with $\ell=0,1$, the program checks two positive examples and one negative example. In the positive examples seven players in the Paley tournament of order 67 or 331 induce the Paley tournament of order seven. Each of the seven is replaced by a transitive group, giving endpoint examples of orders 88 and 380. The remaining players serve as reserves. The negative example of order 60 has four reserves that split every group. These computations test the inequalities at the two endpoints, independently of any intermediate stages. They are supplementary to the proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
