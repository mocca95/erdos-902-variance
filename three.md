# Binary comparisons and three groups of reserves in Schütte tournaments

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Write $f(n)$ for the least order $M\ge n$ of a tournament where every $n$ players have a common predecessor, one player who beats them all. For all sufficiently large $n$ we prove
$$
                         \boxed{f(n)\le .5342\,n^2 2^n .}               \tag{1}
$$
This is a partial result on the order of growth.

We use the linear maps and translations of the [two-population construction](guards.md). Moving to binary vectors makes the orbits larger. It also makes two main candidates more likely to use the same bit. We take negatively correlated outcomes at the two possible bit indices. This helps to separate the candidates, but can penalize a common predecessor when the targets include several members of one tag. We balance the loss by averaging the logarithm of the success probability over all teams. An additional population of reserves controls the remaining correlations when there are many repeated tags.

## Construction

Set
$$
 a=.479,\quad C=.53415,\quad d=\lfloor an\rfloor,\quad
 V=\mathbb F_2^d,\quad H=2^d,\quad B=\left\lfloor Cn^2 2^n/H^2\right\rfloor .
$$
There is a main team for each $i\in V$, including $0$. Its players are $(i,t,x)$ with $t\in[B]$ and $x\in V$. A tag is a pair $(i,t)$. Fix any total order on teams. For each pair of tags on teams $i<j$, choose independently a table of two outcomes $(b_0,b_1)$ with probabilities
$$
            \Pr(00)=\Pr(11)=1/8,\qquad \Pr(01)=\Pr(10)=3/8 .
$$
Player $(i,t,x)$ beats $(j,s,y)$ exactly when $b_{j^Tx-i^Ty}=1$ for their table. Within teams use arbitrary games.

There are three more groups of players.

* For each nonzero $z\in V$ there are $2^n/H$ **hyperplane reserves** of type $z$. Each beats the entire main tag $(i,t)$ with probability $\alpha=.697$ if $i^Tz=0$, and $\alpha/4$ otherwise.
* There are $2^n$ **reserves for repetitions**. Each beats an entire main tag with probability $p_0=.499999$.
* There are $2^n$ **guards**. For guard $u$ use a linear map $A_u:V\to\mathbb F_2^k$, where $k=\lceil n^{1/4}\rceil$. Its probability of beating $(i,t,x)$ is $p=.4999999$, with one outcome per index $(u,i,t,A_u x)$.

The first two groups will be called reserves, counted separately from guards. Games among reserves and games among guards are fair. Each guard beats each reserve with probability $.51$. Random choices are independent for distinct tag-pair tables, reserve-player and main-tag pairs, guard indices, and unordered pairs among reserves and guards, including across all four kinds of choices. The order $M=BH^2+O(2^n)=(C+o(1))n^2 2^n$ satisfies the size claim since $2a<1$.

Before sampling games choose the maps so that, with $\ell=\lceil n^{9/10}\rceil$, for every set $U$ of at most $n$ guards,
$$
             \#\{z\in V:\#\{u\in U:A_u z=0\}\ge\ell\}\le 2^\ell .        \tag{2}
$$
For independent uniform linear maps, failure requires $\ell$ independent vectors and for each a specified subset of $\ell$ guards of $U$ annihilating it. Images of independent vectors are independent uniform values under each map. Thus the failure probability is at most
$(n+1)2^{n^2}H^\ell 2^{n\ell}2^{-k\ell^2}=o(1)$,
counting the possible guard sets, vectors and subsets. Fix such maps.

Put
$$
 L=\log_2(2\alpha),\qquad \kappa=-\log_2(.98),\qquad
 c=-\log_2(2p_0),\qquad J=-\log_2(1-p).
$$
We use the following comparisons.
$$
 \begin{split}
 &.4792<L<.48,\qquad 0<\kappa<.03,\qquad
           0<c<.000003,\qquad J>.99,\\
 &1+\tfrac12\log_2(1-\alpha)+\tfrac12\log_2(1-\alpha/4)>.0005,
       \qquad \ln(2p)+\ln(1.02)/10000>0,\\
 &.48+.03+1.48\cdot .03<.56,\qquad
   .4792(1-.0001)-1.48\cdot .00001-.56\cdot .0001>a,\qquad
   (\ln 2)(1-a^2)< C.
 \end{split}                                                            \tag{3}
$$

## Testing lists with reserves and guards

Fix an ordered list of $n$ distinct players. We test as candidates the guards and reserves outside it and all main players on unoccupied teams. Let $h$ be the number of reserves on the list, counting both kinds, $U$ the set of listed guards, $g=|U|$, $s$ the number of distinct main tags present and $e=n-h-g-s$. Each of the following tests uses independent trials within its candidate group, because all tested games join an eligible candidate to a listed player. Repeated indices within one trial against a main tag require the same outcome.

A guard outside the list has success probability at least
$$
                   2^{-n}(2p)^n(1.02)^h
$$
since it uses at most $n-h-g$ independent outcomes against main targets. If $h\ge .0001n$, (3) gives an exponentially large expected number of successful guards.

A reserve for repetitions outside the list has success probability
$$
                   2^{-n}2^{e-cs-\kappa g}.
$$
If $e>.00001n+\kappa g$, the expected number of such successes is exponentially large as well. In both cases the probability of failure is $\exp(-2^{\Omega(n)})$ or smaller, summable over at most $M^n$ lists.

For $z\ne0$, let $D_z$ count the distinct listed main tags with team index $j$ such that $j^Tz\ne0$. A hyperplane reserve of type $z$ outside the list has success probability
$$
                  2^{-n}2^{e+Ls-\kappa g}4^{-D_z}.
$$
As there are at least $2^n/(2H)$ available per type, failure has probability at most $\exp(-n^4/2)$ unless
$$
                 K:=\sum_{z\ne0}4^{-D_z}\le
                         H n^4 2^{-e-Ls+\kappa g}.                     \tag{4}
$$
Again the exceptional contribution to the union bound tends to zero. From now on assume $h<.0001n$, $e\le .00001n+\kappa g$ and (4). These conditions are deterministic given the list.

## One main tag

Fix a main tag $(i,t)$ on an unoccupied team. For every listed main tag $(j,s')$ form the set of values $i^Ty$ on its listed vectors $y$. Let $f_i$ count tags for which both binary values occur. A single value requires one prescribed outcome of probability $1/2$. Both require two equal outcomes of joint probability $1/8$, in either team order. Thus for any $x\in V$ the success event $E_x$ for $(i,t,x)$ has probability
$$
 p_i=2^{-n+e-2f_i}[2(1-p)]^g\prod_{w\text{ listed reserve}}(2p_{iw}),       \tag{5}
$$
where $p_{iw}$ is the probability that a member of team $i$ beats reserve $w$.

For $x+z$, $z\ne0$, the conditional success probability given $E_x$ at a listed main tag is $1/4$ if its projection set has one value and $j^Tz\ne0$. Indeed the other outcome must now agree with the first. In every other case the conditional probability there is one. Put $b_z=\#\{u\in U:A_u z\ne0\}$. The second player must beat $b_z$ guards with fresh outcomes, and uses the same games against reserves. Since $f_i\le e$, the sum of the conditional probabilities is bounded by
$$
 \sum_{z\ne0}\Pr(E_{x+z}\mid E_x)
       \le \sum_{z\ne0} \min(1,4^{e-D_z})\,2^{-J b_z}=:T_U .           \tag{6}
$$
Keeping the minimum with one is important for differences annihilated by many guards.

By (4),
$$
 \begin{split}
 4^e K &\le n^4 2^{an-L(n-h)+(L+\kappa)g+(1+L)e}\\
       &\le n^4 2^{an-.4792(1-.0001)n+1.48\cdot .00001n+.56g}.
 \end{split}                                                            \tag{7}
$$
If $g\le .0001n$, (3) implies $T_U\le4^e K\le 2^{-\Omega(n)}$. This forces the listed main team vectors to span $V$, since otherwise a nonzero $z$ would have $D_z=0$. If $g>.0001n$, (2) gives
$$
                   T_U\le 2^\ell+2^{-J(g-\ell)}4^e K\le 2^{o(n)}
$$
by (7), since $J>.56$ and $\ell=o(n)$.

The number $N$ of successes at the candidate tag has mean $Hp_i$ and second moment at most $Hp_i(1+T_U)$ by (6). Hence
$$
                      \Pr(N>0)\ge Hp_i/(1+T_U).                        \tag{8}
$$

## Averaging the cost of the tables

The projection formula for $f_i$ is defined even on the occupied teams. For $i$ uniform on **all** team indices,
$$
                            \mathbb E_i(e-2 f_i)\ge0.                   \tag{9}
$$
A tag with one entry contributes zero. A tag with exactly two entries contributes $1-2\mathbf1_{\{i^T(y_1-y_2)\ne0\}}$, with mean zero because the vectors are distinct. A tag with three or more entries contributes at least $2-2=0$ pointwise.

For each listed hyperplane reserve $w$, the mean of $\log_2(2p_{iw})$ is at least $.0005$ by (3), since exactly half the team vectors lie in the relevant hyperplane. For a reserve for repetitions it is $\log_2(2(1-p_0))>0$. Removing the occupied teams changes the mean of the sum of these logarithms and the quantity in (9) by $O(n^2/H)=o(1)$, uniformly over lists.

Outcomes determining success at distinct eligible main tags are independent. In particular every table used against a main target has just one tag on an unoccupied team, so it is used for testing only that candidate tag. Using the arithmetic-geometric mean inequality on (5), then (8) and $(H-n)BH2^{-n}=(C+o(1))n^2$, the probability that **all eligible main candidates fail** is at most
$$
             \exp\left(-(C-o(1))n^2\frac{[2(1-p)]^g}{1+T_U}\right).      \tag{10}
$$
For $g>.0001n$ the fraction grows exponentially since $1-J=\log_2(2(1-p))>0$ and $T_U\le2^{o(n)}$. For $\sqrt n<g\le .0001n$ it tends uniformly to infinity. Thus we can sum over all lists with $g>\sqrt n$ satisfying the screening conditions. For the remaining lists the probability is bounded by $\exp(-(C-o(1))n^2)$.

## Final count

For each set $U$ with $g\le\sqrt n$ use the additive space of $d$ by $d$ binary matrices $W$ with $A_u W^T=0$ for every $u\in U$. Its dimension is at least $d^2-gkd=d^2-o(n^2)$. Translate listed main players by $(j,s',y)\mapsto(j,s',y+Wj)$, fixing guards and reserves. Match the eligible main candidates by $(i,t,x)\mapsto(i,t,x+W^Ti)$. Their table indices are unchanged since $j^TW^Ti=i^TWj$. Their games against reserves depend only on tags, and their games against listed guards are unchanged by the equations on $W$. Therefore the event bounded in (10) is identical throughout each orbit. No invariance of the success of guard candidates is needed.

The screening conditions and $U$ are constant on the orbit. Since the listed team vectors span $V$, a matrix fixing the ordered list is zero. Thus every remaining orbit has at least $2^{d^2-o(n^2)}$ lists. Using one representative per orbit, the logarithm of the final union bound is at most
$$
 n\ln M-d^2\ln 2-(C-o(1))n^2=\big((1-a^2)\ln 2-C+o(1)\big)n^2.
$$
By (3) this tends to minus infinity. All contributions vanish, which proves (1).

## Checks

Run `make three` with Python 3.10+ for the [program](three.py) and [output](three.txt). The numerical comparisons are certified using rational arithmetic. The finite examples test identities from the proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
