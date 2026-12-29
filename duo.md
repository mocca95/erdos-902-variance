# Two independent projections for Schütte tournaments

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order at least $n$ has $S_n$ if every $n$ players have a common predecessor. Denote the minimum such order by $f(n)$. Put
$$
 A=\log_2(3/2),\qquad
 (1-3r)^6(1-2r)^9=2^{-32},\quad .30052<r<.30053,\qquad B=3r-A .
$$
We prove
$$
 \boxed{\displaystyle
 \limsup_n\frac{f(n)}{n^2 2^n}\le(1-A^2-B^2)\ln2<.386484.}             \tag{1}
$$
This improves the [guard map bound](guardmaps.md). The order of growth remains open.

Split the vector label into two parts. Independently for each pair of tags we can use the first comparison bit, the second, their sum, or a constant game. Each part admits its own pair of translations. The savings in the union bound therefore add. A reserve is needed only for a direction in a single part, even though differences between two possible winners can have two nonzero parts. For the latter we first control pairs of directions independent in both parts and then fix one part and use independence in the other. The equation for $r$ comes from three targets on one tag.

## Players and parameters

Fix $a_1<A$, $a_2<B$ sufficiently close to the endpoints and $C>(1-a_1^2-a_2^2)\ln2$. Use the following fixed parameters.
* Choose $1/2<\alpha<3/4$ with $L=\log_2(2\alpha)>a_1$, then $0<\beta<1/2$ with $4(1-\alpha)(1-\alpha\beta)>1$. Put $K=\log_2(1/\beta)$.
* Choose $\epsilon>0$ small enough that $a_1+a_2+4\epsilon<3r$ and $a_1+4\epsilon<2r$. Choose $0<\lambda<\epsilon$ small enough that $L(1-2\lambda)-a_1-\lambda>2\lambda K$. Take $0<c<\lambda/4$, $0<\rho<\min(c\epsilon/3,1-a_1-a_2)$, $0<\delta<\rho/4$.
* Choose $w>1/2$ with $\kappa=-\log_2(2(1-w))<\lambda/4$, then $p<1/2$ with $J=-\log_2(1-p)>.99$ and $\ln(2p)+\delta\ln(2w)>0$.

Put $d_j=\lfloor a_j n\rfloor$, $V_j=\mathbb F_2^{d_j}$ for $j=1,2$, $V=V_1\oplus V_2$, $H=|V|$, $m=\lceil 2^{\rho n}\rceil$, $R=\lfloor Cn^2 2^n/(mH)\rfloor$. Main players $(i,t,x)$ have team $i\in[m]$, tag $(i,t)$, $t\in[R]$, and label $x=(x_1,x_2)\in V$. Each team has a fixed vector $v_i=(v_{i1},v_{i2})\in V$.

For each pair of tags on teams $i<i'$ draw a fair bit $b$ and an independent selector $s\in\mathbb F_2^2$ of mass $r$ on each of $10,01,11$ and $1-3r$ on $00$. The first player beats the second when
$$
       b+\sum_{j=1}^2 s_j(v_{i'j}^Tx_j+v_{ij}^T y_j)=1,
$$
where $x,y$ are their labels, respectively. Matches within a team are arbitrary.

Use the [whole-team reserves](whole.md) and guards with the following changes to the directions.

* Each of $2^n$ team reserves has one fair result per whole main team.
* Call a direction **pure** if it is nonzero in exactly one part $V_j$. For each pure $z$ in $V_j$ use $2^{n-d_j}$ hyperplane reserves of this type. Such a reserve beats each whole main tag on team $i$ with probability $\alpha$ if $v_i^Tz=0$, and $\alpha\beta$ otherwise.
* There are $2^n$ guards $u$ with fixed linear maps $A_u:V\to\mathbb F_2^k$, $k=\lceil n^{1/4}\rceil$. A guard beats a main player with probability $p$ per index $(u,i,t,A_u x)$.

Guards beat reserves with probability $w$. Games among guards and games among reserves are fair. Draw independently at distinct indices, treating the bit and selector as a single draw for each pair of tags. The order $M$ is $(C+o(1))n^2 2^n$.

## Choosing the vectors

Require every nontrivial binary character of $V$ to have mean of absolute value at most $n^{-3}$ over the team vectors. We also need a uniform estimate on pairs of potential winners.

For a set $S$ of at most $n$ teams choose an independent selector $s_i$ for each. Let $Q$ require that at least $3r|S|-n^{3/4}$ selectors are nonzero and, for each $j=1,2$, at least $2r|S|-n^{3/4}$ have $s_{ij}=1$. For $z\ne0$ define
$$
 W_z(S)=\Pr\left(Q,\ \sum_{j=1}^2 s_{ij}v_{ij}^T z_j=0\text{ for every }i\in S\right).
$$
If $D$ teams in $S$ have $v_{ij}^Tz_j\ne0$ for some $j$, then $W_z(S)\le(1-2r)^D$, since each nonzero pair of evaluations excludes two selectors.

Put $l=\lceil cn\rceil$. For every $S$ we may choose vectors simultaneously so that, after deleting at most $2^{2l+1}$ exceptional directions depending on $S$,
$$
 \sum_{\rm remaining} W_z(S)
 \le H2^{-3r|S|+\epsilon n}
      + 2^l\sum_{j=1}^2 2^{d_j-2r|S|+\epsilon n}.                     \tag{2}
$$

To see this take independent uniform vectors, which satisfy the character condition with high probability by Hoeffding. For fixed $S$, the expected sum of products of weights over ordered $l$-tuples whose first parts are linearly independent and whose second parts are also linearly independent is at most
$$
         (H2^{-3r|S|+n^{3/4}})^l .
$$
Use independent selector draws for the factors of the product when expanding it. Evaluation columns are independent for such tuples. For each pair, condition on the selectors. Every nonzero selector requires an independent fair bit to vanish. If no pair of subspaces $U_j\subseteq V_j$ of dimensions at most $l$ leaves total weight at most $H2^{-3r|S|+\epsilon n}$ on $z_1\notin U_1, z_2\notin U_2$, then after each shorter independent prefix take the two spans so far. Summing over the next pair gives more than that weight. Thus the product sum exceeds its $l$th power.

For each $j$ and fixed value of the other part of $z$, condition on the team vectors in the other part. Over $l$-tuples of linearly independent $z_j$ the expected product sum is now at most
$$
          (2^{d_j-2r|S|+n^{3/4}})^l.
$$
This follows because $s_{ij}=1$ requires a fresh fair bit to take a prescribed value. The same argument leaves weight at most $2^{d_j-2r|S|+\epsilon n}$ outside a subspace of dimension at most $l$ in this part.

By Markov's inequality, failure of either estimate anywhere costs at most
$$
        (m+1)^n(1+2^{d_1}+2^{d_2})2^{-l(\epsilon n-n^{3/4})}=o(1).
$$
Use the second estimate on each of the at most $2^l$ fixed values in each of the two subspaces from the first estimate. Each such value costs at most $2^l$ exceptions, including zero if needed. This proves (2).

Choose the guard maps so that, for every set $U$ of at most $n$ guards, at most $2^b$ directions are killed by at least $b=\lceil n^{9/10}\rceil$ of these maps. With independent uniform maps, a failure requires $b$ independent directions each killed by $b$ specified maps in one such set, of probability in total at most $(n+1)2^{n^2}H^b 2^{nb-kb^2}=o(1)$.

For every set $P$ of at most $\delta n$ team reserves require that the teams beating all of $P$ number $(1+o(1))m2^{-|P|}$, and still satisfy the character bound with $O(n^{-3})$ error even after deleting any $n$ teams. This event has probability $1-o(1)$ by multiplicative Chernoff with relative tolerance $n^{-3}$ applied to the total and perpendicular counts, of means at least $2^{(\rho-\delta)n}/3$. There are at most $2^{O(n^2)}$ tests. Pay the probability of failure just once.

## Preliminary tests

For a list of $n$ distinct players let $h$ count reserves of both kinds, $g$ count guards in a set $U$, $s$ count distinct main tags, $q$ count distinct main teams, $e=n-h-g-s$, $E=n-h-g-q$. Candidates are guards or reserves outside the list and main players on unoccupied teams. Use unconditional probabilities for the preliminary tests. If $h\ge \delta n$, each eligible guard succeeds with probability at least $2^{-n}(2p)^n(2w)^h$, so their independent trials have exponentially growing expected successes. The failure probability is summable over $M^n$ lists.

For $h<\delta n$ the success probabilities of a team reserve and a type-$z$ hyperplane reserve are respectively
$$
 2^{-n}2^{E-\kappa g},\qquad
 2^{-n}2^{e+Ls-\kappa g-KD_z},
$$
where $D_z$ counts distinct listed tags whose team vectors are not perpendicular to $z$. Trials are independent within each kind and type. Each population retains at least half its members. Unless
$$
 E\le\kappa g+4\log_2 n,\qquad e+Ls-\kappa g-KD_z\le d_j+4\log_2 n
       \quad(z\text{ pure in }V_j),                                    \tag{3}
$$
failure has probability at most $\exp(-n^4/2)$. These inequalities select the remaining lists, without conditioning on a failure of any preliminary test.

Let $S$ be the teams containing exactly one listed main player. Then $|S|\ge n-h-g-2E$ and $D_z(S)\ge D_z-2E$, where $D_z(S)$ counts the teams of $S$ not perpendicular to $z$. For large $n$, $2E<\lambda n$ by (3). If $g\le\lambda n$, the second inequality and $e+Ls\ge L(n-h-g)$ imply $D_z>2\lambda n$, hence $D_z(S)>\lambda n$ for every pure direction. In particular, in each part the vectors from $S$ span that part. Also $W_z(S)\le(1-2r)^{\lambda n}$ for every nonzero $z$, by applying the condition to one nonzero part of $z$.

## Several targets on one tag

Condition on the team-reserve array satisfying the stated estimates. Retain the unoccupied main teams beating all listed team reserves $P$. For a candidate on a retained team $i$, consider a target tag containing $j$ listed labels $y^1,\ldots,y^j$. Form two binary rows
$$
      u_t=(v_{it}^T(y^a_t+y^1_t))_{a=2}^j,\qquad t=1,2 .
$$
If their rank is $k'$, then the probability the candidate beats all $j$ targets is $F_{k'}/2$, where
$$
          F_0=1,\qquad F_1=1-2r,\qquad F_2=1-3r .
$$
The selector must annihilate the rows' combination, after which the fair bit must agree. For $i$ uniform over retained teams, we claim
$$
               \mathbb E_i\log_2 F_{k'}\ge -(j-1)-O(n^{-3}).           \tag{4}
$$
For $j\ge5$ even $16F_2>1$. For $j\le4$, the joint row law differs in total variation by $O(n^{-3})$ from that for uniform $v_i$ on $V$. Indeed each of the at most 64 characters of the row pair pulls back to either a trivial character or one with the stated error. With a uniform vector the two rows are independent and uniform on subspaces of $\mathbb F_2^{j-1}$. Enlarging either subspace to the full space can only increase the rank stochastically. Given the other row, this follows because the proportion in its span cannot increase on enlarging the subspace. Thus use two independent full rows.

For $j=1$ the result is immediate. For $j=2,3,4$ the numbers of ordered row pairs of ranks zero, one and two are respectively $(1,3,0)$, $(1,9,6)$, $(1,21,42)$. The needed comparisons are
$$
       F_1^3\ge2^{-4},\qquad F_1^9 F_2^6=2^{-32},\qquad
                    F_1^{21} F_2^{42}\ge2^{-192}.
$$
The middle equation defines $r$ uniquely by strict decrease, and the others hold even at $.30053$. This proves (4).

## Main successes and translations

For a fixed label $x$ on a retained tag of team $i$ let $E_x$ denote success and $p_i$ its probability. Let $p_{iu}$ be the main win probability against each listed hyperplane reserve $u$. By independence,
$$
 p_i=2^{-n+|P|}[2(1-p)]^g\prod_{u}(2p_{iu})
                    \prod_{\rm listed\ main\ tags}2^{j-1}F_{k'} .
$$
For each hyperplane reserve the mean over retained teams of $\log_2(2p_{iu})$ is nonnegative for large $n$ by the choice of $\alpha,\beta$ and the character bound. By (4) the arithmetic mean of $p_i$ is therefore at least $(1-o(1))2^{-n+|P|}[2(1-p)]^g$.

Given $E_x$, the selectors on teams of $S$ have their original independent laws, since each single success requires only a fair bit given the selector. The common cutoff $Q$ of (2) has conditional probability $1-o(1)$ by Hoeffding, uniformly. A second winner $x+z$ must satisfy the equations defining $W_z(S)$ and win fresh choices against the $b_z=\#\{u\in U:A_u z\ne0\}$ separating guards. Consequently
$$
 \sum_{z\ne0}\Pr(Q\cap E_{x+z}\mid E_x)
       \le T=\sum_{z\ne0}W_z(S)2^{-J b_z}.
$$
The right side of (2) times $2^{-Jg}$ is exponentially small for all $g$, since $|S|\ge n-g-2\lambda n$, $J>3r>2r$, and the dimension inequalities have slack $4\epsilon$. For $g\le\lambda n$, use (2) without the guard factor, which still gives an exponentially small bound since $|S|\ge(1-3\lambda)n$. The exceptions contribute at most $2^{2l+1}(1-2r)^{\lambda n}=o(1)$. For $g>\lambda n$, charge the guard map exceptions by $2^b$ and all other terms by (2) plus $2^{2l+1}$, multiplied by $2^{-J(g-b)}$. This gives $T\le2^{o(n)}$.

For $X=\mathbf1_Q\sum_x\mathbf1_{E_x}$ we have $\mathbb EX\ge (1-o(1))Hp_i$ and $\mathbb EX^2\le Hp_i(1+T)$. Cauchy–Schwarz shows that the probability of a successful tag is at least $(1-o(1))Hp_i/(1+T)$. The retained team count $(1+o(1))m2^{-|P|}$ cancels the factor $2^{|P|}$ in the mean bound. The tests for different retained tags are independent after conditioning on the team-reserve array. Thus the probability of no main success is at most
$$
              \exp\left(-(C-o(1))n^2\frac{[2(1-p)]^g}{1+T}\right).
$$
For $g>\sqrt n$ the fraction tends to infinity uniformly by the two ranges just proved, so summing over $M^n$ lists costs $o(1)$.

For $g\le\sqrt n$ the bound is at most $\exp(-(C-o(1))n^2)$. Translate listed main labels $y$ on team $i'$ by adding $W_j v_{i'j}$ to each $y_j$, where $W_j$ is a binary $d_j$ by $d_j$ matrix with $(A_u|_{V_j})W_j^T=0$ for every listed guard. Match main candidate labels $x$ on team $i$ by adding $W_j^T v_{ij}$ to each $x_j$. The changes cancel for each of the two comparison bits separately, preserve the guard indices and leave all reserve games required for main candidates unchanged. The retained teams and preliminary inequalities do not change. Only failure of the main tests needs to be invariant. The spanning conclusion after (3) implies a trivial stabilizer of an ordered list. The number of allowed pairs of matrices is at least $2^{\sum_j (d_j^2-gkd_j)}=2^{d_1^2+d_2^2-o(n^2)}$. The union bound over orbits has logarithm at most $((1-a_1^2-a_2^2)\ln2-C+o(1))n^2$. Adding the preliminary errors and taking $a_1,a_2$ to their endpoints proves (1).

## Checks

Run `make duo` with Python 3.10+ for rational comparisons and finite tests of the rank estimates, selector counts and translations. The asymptotic proof is independent of the finite examples.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
