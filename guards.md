# Two populations of reserves for Schütte tournaments

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let $f(n)$ be the least order $M\ge n$ of a tournament with $S_n$, meaning that every $n$ players have a common predecessor, one player who beats them all. For all sufficiently large $n$ we prove
$$
                         \boxed{f(n)\le .5695\,n^2 2^n.}                  \tag{1}
$$
This improves the [two-direction bound](directions.md). The order of growth remains open.

The [single-direction construction](hyperplanes.md) gains a factor in the number of cases to check by translating vectors. Its reserves handle lists concentrated on certain teams. They also create a difficulty. When there are many reserves on a list, there are fewer main targets to distinguish the candidates in a main tag. The old argument requires a large geometric mean of the main players' winning probabilities against reserves to compensate for this.

We add a second population, called guards, with a small advantage against the first reserves. This takes care of lists with many first reserves. When there are many guards on a list, their games distinguish candidates by means of linear maps. Few differences can lie in the kernels of many of those maps. When there are very few guards, we retain almost the entire saving from translations by imposing some linear constraints on the translating matrices.

## Parameters and players

Put
$$
 q=7,\quad a=.708,\quad C=.56945,\quad
 d=\lfloor an/\log_2 q\rfloor,\quad V=\mathbb F_q^d,\quad H=q^d,
 \qquad m=n^6,\quad B=\left\lfloor\frac{Cn^2 2^n}{mH}\right\rfloor .
$$

* The main players are $(i,t,x)$ with team $i\in[m]$, tag $(i,t)$ for $t\in[B]$ and vector $x\in V$. Choose a team vector $v_i\in V$ for each team.
* The first reserves are of types $z\in V\setminus\{0\}$, with $\lfloor 2^n/H\rfloor$ players of each type.
* There are $2^n$ guards. For each guard $u$ choose a linear map $A_u:V\to\mathbb F_q^k$ with $k=\lceil n^{1/4}\rceil$.

The total order $M=mBH+O(2^n)=(C+o(1))n^2 2^n$ is at most the right hand side of (1) for large $n$.

For every nonzero $z$ require that the fraction of $i$ with $v_i^Tz=0$ differs from $1/q$ by at most $n^{-2}$. Independent uniform team vectors work with probability tending to one, by Hoeffding's inequality and a union bound over $H-1$ vectors. Even after deleting at most $n$ teams the fraction differs from $1/q$ by at most $2n^{-2}$ and is at most $.143$.

Put $\ell=\lceil n^{9/10}\rceil$. Require for **every** set $U$ of at most $n$ guards that
$$
 \#\{z\in V:\#\{u\in U:A_u z=0\}\ge\ell\}\le q^\ell .                  \tag{2}
$$
To see existence, use independent uniform linear maps. If (2) fails there are $\ell$ linearly independent such $z$ and for each we may specify $\ell$ guards of $U$ killing it. Each map sends the independent vectors to independent uniform values, even when the map occurs for several vectors. Hence the probability for a specification is $q^{-k\ell^2}$. There are at most $(n+1)2^{n^2}H^\ell 2^{n\ell}$ choices of the set, vectors and subsets, so the union bound tends to zero since $k\ell^2\ge n^{2.05}$. Fix vectors and maps meeting these requirements before choosing any games.

## Random games

All choices at different indices in the following rules are independent.

* For $i<j$, the outcome between $(i,t,x)$ and $(j,s,y)$ uses a fair bit with index $(i,t,j,s,v_j^Tx-v_i^Ty)$. The same index always gives the same result. Within each team the games are arbitrary.
* A first reserve of type $z$ has one outcome against an entire main tag $(i,t)$, independently for each reserve player and tag. Its winning probability is $\alpha=.817$ when $v_i^Tz=0$ and $\alpha/2$ otherwise.
* Guard $u$ wins against $(i,t,x)$ with probability $p=.499999$. There is one random choice at each index $(u,i,t,A_u x)$.
* Games within the first reserves and within the guards are fair, independently for every unordered pair. A guard wins against a first reserve with probability $.51$, independently for each pair.

Write
$$
 L=\log_2(2\alpha),\quad \kappa=-\log_2(.98),\qquad J=-\log_2(1-p).
$$
Here are the numerical comparisons we use.
$$
 \begin{split}
 &.7084<L,\quad 0<\kappa<.03,\quad L+\kappa<.75,\quad J>.99,\\
 &1+.143\log_2(1-\alpha)+.857\log_2(1-\alpha/2)>.0004,\\
 &\ln(2p)+\ln(1.02)/4000>0,\\
 &.7084(1-1/4000)-.75/10000>a,\qquad
                   \ln 2\,(1-a^2/\log_2 q)< C .
 \end{split}                                                            \tag{3}
$$

## Testing a list with the two populations

Use ordered lists of $n$ distinct players. Eligible main candidates have a team absent from the list. Eligible first reserves and guards are those not on the list. Failure means that no eligible candidate beats the entire list.

Fix a list containing $h$ first reserves and $g$ guards. Let $s$ be the number of distinct main tags present and $e=n-h-g-s$. Each eligible guard succeeds with probability at least
$$
             2^{-n}\,(2p)^n(1.02)^h .
$$
Indeed, a guard uses at most $n-h-g$ independent choices of probability $p$ against the main entries. The repeated indices all require the same result. The choices against the listed guards and first reserves are independent of these. Different eligible guards use disjoint games for this test. By (3), when $h\ge n/4000$ the expected number of successful guards is exponentially large and the failure probability is at most $\exp(-2^{\Omega(n)})$. The sum over at most $M^n$ such lists is $o(1)$.

For $z\ne0$, let $D_z$ count the distinct main tags on the list whose team $j$ has $v_j^Tz\ne0$. Each eligible first reserve of type $z$ succeeds with probability
$$
               2^{-n} F_z,\qquad F_z=2^{e+Ls-D_z-\kappa g}.
$$
There are at least $2^n/(2H)$ eligible candidates of each type for large $n$, with independent successes among all eligible first reserves. Thus if $\sum_{z\ne0} F_z> H n^4$, the failure probability is at most $\exp(-n^4/2)$ and again the sum over such lists tends to zero.

For the remaining lists $h<n/4000$, and since $L<1$ we have
$$
 K:=\sum_{z\ne0} 2^{-D_z}\le
 H n^4 2^{-e-Ls+\kappa g}
 \le n^4 2^{an-L(n-h)+(L+\kappa)g}.                                    \tag{4}
$$
The screening conditions only concern the lists and the fixed vectors. They do not condition the game outcomes.

## Distinguishing main candidates

For the set $U$ of listed guards write $b_z=\#\{u\in U:A_u z\ne0\}$ and
$$
                      K_U=\sum_{z\ne0} 2^{-D_z-Jb_z}.
$$
We will use two bounds.

1. If $g\le n/10000$, (3) and (4) yield $K_U\le K\le 2^{-\Omega(n)}$. This also forces the team vectors of listed main players to span $V$, since otherwise a nonzero $z$ would have $D_z=0$.
2. If $g>n/10000$, by (2) at most $q^\ell$ differences have $b_z<g-\ell$. Thus
$$
 \begin{split}
 K_U &\le q^\ell+2^{-J(g-\ell)}K\\
     &\le q^\ell+n^4 2^{an-L(n-h)+(L+\kappa-J)g+J\ell}
      \le 2^{o(n)} .
 \end{split}                                                            \tag{5}
$$
Indeed $a<L(1-1/4000)$, $L+\kappa<J$ and $\ell=o(n)$.

Fix an eligible main tag $(i,t)$. For every listed main tag $(j,s')$ with $m_{js'}$ entries define
$$
 P_{js'}(i)=\{v_i^T y:(j,s',y)\text{ occurs in the list}\},\quad
 c_i=\sum_{j,s'}(m_{js'}-|P_{js'}(i)|),\quad
 t_i=\#\{(j,s'):|P_{js'}(i)|=q\},
$$
where only listed main tags are counted. Let $p_{iw}$ be the probability that a player of team $i$ beats listed first reserve $w$. Success $E_x$ for $(i,t,x)$ has probability
$$
 p_i=2^{-n+c_i}\,[2(1-p)]^g\prod_{w\text{ listed first reserve}}(2p_{iw}).
$$
Indeed each distinct projection within a listed tag requires one fair bit. A second candidate $x+z$, $z\ne0$, needs at least one new bit at each of the $D_z$ tags except possibly the $t_i$ full projection sets. The bit indices shift by $\pm v_j^Tz$ and a nonempty proper subset of the additive group of prime order cannot be invariant under a nonzero shift. The candidate uses the same results against the first reserves, and requires $b_z$ new independent wins of probability $1-p$ against guards. Hence
$$
           \sum_{z\ne0}\Pr(E_{x+z}\mid E_x)\le 2^{t_i} K_U.
$$
The count $N$ of successes in this main tag satisfies $\mathbb EN=Hp_i$ and $\mathbb EN^2\le Hp_i(1+2^{t_i}K_U)$. By Cauchy–Schwarz,
$$
               \Pr(N>0)\ge\frac{H p_i\,2^{-t_i}}{1+K_U}.                 \tag{6}
$$

## Averaging over teams

Average over the eligible teams. As in the [two-direction argument](directions.md),
$$
                              \mathbb E_i(c_i-t_i)\ge-o(1).
$$
For fewer than $q$ entries at a tag the full-set penalty is zero. For more than $q$ entries there is a collision. For exactly $q$, count the last $q-1$ projections which equal the first. This undercounts collisions or counts them exactly, with mean at least $(q-1)(1/q-2n^{-2})$ since the differences of the vectors with the first are nonzero. A full projection set requires the first two projections to differ, of probability at most $1-1/q+2n^{-2}$. The error is at most $2q n^{-2}$ per tag.

By (3), for each first reserve $w$ the average of $\log_2(2p_{iw})$ is at least $.0004$. Successes of distinct eligible main tags are independent, since all the indices used to test each tag identify that eligible tag. By (6), the arithmetic-geometric mean inequality and $(m-n)BH2^{-n}=(C+o(1))n^2$, the probability of failure is at most
$$
 \exp\left(-(C-o(1)) n^2
             \frac{2^{.0004 h}[2(1-p)]^g}{1+K_U}\right).               \tag{7}
$$
When $g>n/10000$ the fraction grows exponentially by (5), since $2(1-p)>1$. When $\sqrt n<g\le n/10000$ it tends uniformly to infinity by the first bound on $K_U$. Summing over at most $M^n$ lists in these ranges gives $o(1)$. For $g\le\sqrt n$ failure has probability at most $\exp(-(C-o(1))n^2)$.

## Translations that preserve guard games

In this last range, fix the set $U$ of guards appearing on the list. Consider the vector space of $d$ by $d$ matrices $W$ over the field satisfying
$$
                              A_u W^T=0\quad (u\in U).
$$
Its dimension is at least $d^2-gkd=d^2-o(n^2)$. Translate players on occupied main teams by $(j,s',y)\mapsto(j,s',y+Wv_j)$. Match eligible main candidates by $(i,t,x)\mapsto(i,t,x+W^T v_i)$. First reserves and guards stay fixed. All main comparisons needed in this test are unchanged since $v_j^TW^Tv_i=v_i^TWv_j$. Games against a **listed guard** are unchanged for the matched main candidates by the constraints on $W$. Games against listed first reserves depend only on main tags.

Games of **eligible guards** against translated targets could change. For this reason take the event used in (7), namely that no eligible **main** candidate succeeds. This event is identical throughout the orbit, contains the event of failure, and has the bound in (7) by its proof. The screening conditions and the set of occupied teams do not change under the translations. The action on ordered lists has trivial stabilizer because the main team vectors span $V$. Thus each remaining orbit has size at least $q^{d^2-o(n^2)}$, uniformly in $U$. These orbits partition the remaining lists as $U$ itself stays fixed.

Taking one representative per orbit, the logarithm of the last union bound is at most
$$
 n\ln M-d^2\ln q-(C-o(1))n^2
       =\left(\ln 2\,(1-a^2/\log_2 q)-C+o(1)\right)n^2.
$$
It tends to minus infinity by (3). All contributions vanish, proving (1).

## Checks

Run `make guards` with Python 3.10+ for the [program](guards.py) and [recorded output](guards.txt). The numerical inequalities in (3) are checked by rational arithmetic. The finite examples test parts of the construction independently of the asymptotic proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
