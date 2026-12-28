# A constant saving in the upper bound for Schütte tournaments

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let $f(n)$ be the minimum order $M\ge n$ of a tournament in which every $n$ players have a common predecessor, a player beating all of them. We prove that, for all sufficiently large $n$,
$$
                   \boxed{\quad f(n)\le .66\, n^2 2^n .\quad}              \tag{1}
$$
This lowers the coefficient in the [classical random bound](https://arxiv.org/abs/2604.08790) from $\ln 2= .693147\ldots$. The order of growth remains open.

The main population uses a matrix translation on targets and the transpose translation on candidates. This reduces the number of cases in the union bound. Over a fixed field the saving is a constant fraction of the logarithm of the number of tests. Some lists, however, can lie almost entirely in a hyperplane of the team vectors. Their possible predecessors may have highly correlated games. For each hyperplane we add reserve players favoured against teams in that hyperplane and at a disadvantage outside. If the combined chances of the reserves are small, a power mean bounds the correlations of the main players. In the other direction the geometric mean of the main players' winning probabilities against any reserve is strictly larger than one half. This matters when many reserves appear as targets.

## Parameters and games

Use natural logarithms except for $\log_2$. Set
$$
 q=11,\quad a=.407,\quad C=.65998,\quad m=n^4,\qquad
 d=\lfloor an/\log_2 q\rfloor,\quad H=q^d,\quad
 B=\left\lfloor\frac{C n^2 2^n}{mH}\right\rfloor,\quad
 R=\lfloor 2^n/H\rfloor .
$$
We work with sufficiently large $n$. There are $m$ teams of main players $(i,t,x)$ with $i\in[m]$, $t\in[B]$, $x\in\mathbb F_q^d$. Call $(i,t)$ a tag. For each nonzero $z\in\mathbb F_q^d$ there are $R$ reserve players of type $z$, with separate players even for proportional types. The total order
$$
 M=mBH+(H-1)R=(C+o(1))n^2 2^n
$$
is at most the right hand side of (1). For each team fix a vector $v_i\in\mathbb F_q^d$ so that for every nonzero $z$ at most $.0911m$ of the teams have $v_i^T z=0$. Independent uniform vectors work with high probability by Hoeffding's inequality and a union bound, since $1/q<.0911$ and $\ln H=O(n)$.

All random choices specified at different indices below are independent.

* For two main teams $i<j$, the outcome between $(i,t,x)$ and $(j,u,y)$ is a fair bit with index
$$
                     (i,t,j,u,\ v_j^T x-v_i^T y).
$$
  The same index always uses the same bit. Within a team orient games arbitrarily.
* For each reserve player of type $z$ and each main tag $(i,t)$ choose one outcome against the entire tag. The reserve wins with probability $\alpha=.82$ if $v_i^T z=0$, and $\beta=.244$ otherwise.
* Each game between reserves is fair.

Only main candidates from teams absent from the target list and reserve candidates outside the list will be used. Call them eligible. We say an ordered list of $n$ distinct players fails if none of its eligible candidates beats all entries.

Use the constants
$$
 L=\log_2(2\alpha),\quad b=-\log_2(2\beta),\quad
 \lambda=\frac1{L+b},\qquad \gamma=.4075 .
$$
We use the numerical inequalities
$$
 \begin{split}
 &0<\lambda<1,\quad \lambda L>\gamma,\quad \lambda-1/(q-1)>\gamma,\\
 &.0912\log_2(2(1-\alpha))+.9088\log_2(2(1-\beta))>\gamma,\\
 &\ln2-\frac{a^2\ln2}{\log_2 q}< C .
 \end{split}                                                          \tag{2}
$$

## Testing a fixed list with the reserves

Let $r$ be the number of reserve entries, $h$ the number of distinct main tags present and $e=n-r-h$. For each nonzero $z$ let $D_z$ count the distinct main tags on teams with $v_j^T z\ne0$. Against the list, any eligible reserve of type $z$ succeeds with probability
$$
         2^{-r}\alpha^{h-D_z}\beta^{D_z}
              =2^{-n} F_z,\qquad F_z=2^{e+Lh-(L+b)D_z}.
$$
These events are independent for distinct eligible reserves, since the target list is fixed and contains none of those candidates. At least $R-n$ candidates per type are available. If $H^{-1}\sum_{z\ne0}F_z> n^4$, the failure probability is at most $\exp(-n^4/2)$, since $(R-n)2^{-n}\ge1/(2H)$. Even after summing over $M^n$ lists this contributes $o(1)$.

For the rest of the proof consider lists satisfying
$$
                       \sum_{z\ne0} F_z\le H n^4.                          \tag{3}
$$
This condition is deterministic given the list and team vectors. We have not conditioned any game outcomes.

## Testing with one main tag

Fix an eligible main tag $(i,t)$, and for $x\in\mathbb F_q^d$ let $E_x$ be success of that player. Its probability $p_i$ is independent of $x$ and $t$. In fact, for each main target tag $(j,u)$ form the nonempty set
$$
 A_{j,u}=\{v_i^T y:(j,u,y)\text{ occurs in the list}\}\subseteq\mathbb F_q .
$$
Each distinct value requires one favourable bit. Coincidences at the same tag require the same orientation. Different target tags use different bits. Thus
$$
 p_i\ge 2^{-n}\prod_{\text{reserve entries }w}(2p_{iw}),
$$
where $p_{iw}$ equals $1-\alpha$ or $1-\beta$ according to whether the team vector of $i$ is orthogonal to the type of $w$ or not.

The two main candidates $x,x+z$ for $z\ne0$ use identical bits against the reserve entries. In the group of bits for $(j,u)$ the latter candidate needs
$$
 |A_{j,u}|-|A_{j,u}\cap(A_{j,u}+v_j^T z)|
$$
additional bits, regardless of which team comes first. If $v_j^Tz\ne0$ this is at least one unless $A_{j,u}=\mathbb F_q$, because the additive group has prime order. There are at most $e/(q-1)$ full sets, since each costs at least $q-1$ repeated entries beyond the first. Consequently
$$
 \begin{split}
 \sum_{z\ne0}\Pr(E_{x+z}\mid E_x)
 &\le \sum_{z\ne0}2^{-D_z+e/(q-1)}\\
 &= 2^{-\lambda Lh-(\lambda-1/(q-1))e}
                                  \sum_{z\ne0}F_z^\lambda\\
 &\le H n^{4\lambda} 2^{-\gamma(n-r)}=:K_r.                              \tag{4}
 \end{split}
$$
This uses (2), (3) and concavity, including a zero term at the origin. If $N$ counts successful candidates of this tag, $\mathbb E N=Hp_i$ and $\mathbb E N^2\le Hp_i(1+K_r)$. Cauchy–Schwarz gives $\Pr(N>0)\ge Hp_i/(1+K_r)$.

## Combining main tags

The events that distinct eligible main tags have a success are independent. Indeed every bit used joins an eligible tag to a target, so the eligible tag can be read from its index. Write $m'$ for the number of eligible teams, at least $m-n$. After removal of the occupied teams, the fraction orthogonal to any nonzero type is at most $.0911m/(m-n)\le .0912$. By (2), for each reserve entry $w$ the average of $\log_2(2p_{iw})$ over eligible teams is at least $\gamma$. Taking the geometric mean first and then using the arithmetic mean gives
$$
 \sum_{i\text{ eligible}} p_i\ge m'2^{-n}2^{\gamma r}.
$$
Thus the probability of list failure is at most
$$
             \exp\left(-m'BH2^{-n}\frac{2^{\gamma r}}{1+K_r}\right).        \tag{5}
$$
Here $m'BH2^{-n}=(C+o(1))n^2$ uniformly. If $r\ge n/2000$, the fraction is exponentially large, since its reciprocal is
$$
         2^{-\gamma r}+ H n^{4\lambda}2^{-\gamma n}
           \le 2^{-\gamma r}+ n^{4\lambda}2^{-(\gamma-a)n}.
$$
Summing (5) over at most $M^n$ such lists still gives $o(1)$.

## The remaining lists and the two translations

If $r<n/2000$, then $K_r$ is exponentially small since $\gamma(1-1/2000)>a$. By (5) the failure probability is at most $\exp(-(C-o(1))n^2)$. The vectors $v_j$ for occupied main teams span $\mathbb F_q^d$. Otherwise for some $z\ne0$ we would have $D_z=0$, so the sum of powers of two in the first line of (4) would be at least one, giving $1\le\sum_{z\ne0}2^{-D_z+e/(q-1)}\le K_r<1$.

Let $W$ be **any** $d$ by $d$ matrix over the field. Act on ordered target lists by translating the main entries by
$$
                     (j,u,y)\longmapsto(j,u,y+Wv_j)
$$
and fixing reserves. For each fixed list, match eligible candidates before and after the translation using **a different map** on the main candidates,
$$
                     (i,t,x)\longmapsto(i,t,x+W^T v_i),
$$
again fixing reserves. This is a bijection of the eligible sets since the occupied teams do not change. All candidate-versus-target bits are identical under this matching. Indeed $v_j^T W^T v_i=v_i^T Wv_j$, so the changes cancel in the projection difference for either ordering of the teams. Reserve games use only tags or the individual reserves. No games within a main team are needed. The candidate matching need not preserve games between candidates, and the translations on the list need not preserve games between listed players.

Thus failure is identical throughout each orbit of target lists under the additive group of matrices. The parameters $D_z,r,e,h$ are preserved. Fixing an ordered list under this action requires $Wv_j=0$ on a spanning set, so $W=0$. Each remaining orbit therefore has size $q^{d^2}$. Requiring a single translation for all players as in the [symmetric matrix construction](symmetry.md) would lose almost half of the logarithm of this orbit size.

The logarithm of the union bound on failure for the remaining lists is at most
$$
 \begin{split}
 n\ln M-d^2\ln q-(C-o(1))n^2
  &=\left(\ln2-\frac{a^2\ln2}{\log_2 q}-C+o(1)\right)n^2.
 \end{split}
$$
By (2) this tends to minus infinity. All three contributions together tend to zero. A tournament with the claimed property therefore exists.

## Finite checks

Run `make hyperplanes` to compare [the program](hyperplanes.py) with its [output](hyperplanes.txt). Rational arithmetic using the series for twice the inverse hyperbolic tangent checks (2). In dimension two the program enumerates the orbits of ordered lists of two different ranks and verifies preservation of all the tested candidate-versus-target indices. It compares second moments by two methods, includes repeated projections and full sets, and enumerates all main bit assignments for the smaller examples. The small fields and list sizes test identities independently of the asymptotic proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
