# Random team marks and the upper bound for Schütte tournaments

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let $f(n)$ be the minimum order $M\ge n$ of a tournament in which every $n$ players have a common predecessor, one player who beats them all. For all sufficiently large $n$ we prove
$$
                         \boxed{f(n)\le .5088\,n^2 2^n .}               \tag{1}
$$
This strengthens the [binary bound with matched probabilities](matched.md). The order of growth remains open.

The binary game in the [three-group construction](three.md) has conditional probability $1/4$ of winning the other table entry given a win at one entry. Previously the same factor reduced a hyperplane reserve's chance of winning outside its hyperplane. This made a sum of correlations accessible term by term, but restricted the dimension.

Here we keep the table's conditional probability at $1/4$ and change the factor for hyperplane reserves to $1/100$. We estimate the sum by testing products of weights on linearly independent directions. This leaves a small exceptional set, which the hyperplane reserves can still handle. For the other directions, the estimate depends on how many distinct tags are listed from each team. A second group of reserves independently marks teams and has a lower chance of beating the teams it marks. The resulting success probabilities control exactly the multiplicities that are troublesome for the estimate.

## Main players and three other groups

Put
$$
 a=.516,\quad C=.5087,\quad d=\lfloor an\rfloor,\quad
 V=\mathbb F_2^d,\quad H=2^d,\qquad
 m=n^6,\quad B=\left\lfloor\frac{Cn^2 2^n}{mH}\right\rfloor .
$$
Main players $(i,t,x)$ have team $i\in[m]$, tag $(i,t)$ with $t\in[B]$, and vector $x\in V$. Each team has a vector $v_i\in V$ chosen below. For each pair of tags on teams $i<j$ use a table $(b_0,b_1)$ with probabilities $1/8,3/8,3/8,1/8$ for $00,01,10,11$ respectively. Player $(i,t,x)$ beats $(j,t',y)$ when $b_{v_j^Tx-v_i^Ty}=1$. Games within teams are arbitrary.

* For each nonzero $z\in V$ use $2^n/H$ **hyperplane reserves** of type $z$. One of these beats a whole main tag on team $i$ with probability $\alpha=.74$ if $v_i^Tz=0$, and $\alpha\beta$ with $\beta=.01$ otherwise.
* There are $2^n$ **reserves with team marks**. Each independently marks each team with probability $\varepsilon=.001$. Given its marks, it beats a whole main tag on team $i$ with probability $t_0=.5002585$ if team $i$ is unmarked and $t_0 r$ if marked, where $r=.322$. The marks are shared across tags of a team for this reserve. Conditional on the marks the games are sampled separately for each tag.
* There are $2^n$ **guards**. For guard $u$ fix a linear map $A_u:V\to\mathbb F_2^k$, $k=\lceil n^{1/4}\rceil$. Its probability of beating $(i,t,x)$ is $p=.49999999999$, with one result per index $(u,i,t,A_u x)$.

Count both kinds of reserves separately from guards. Guards beat reserves with probability $w=.500001$. Games among reserves and games among guards are fair. Choose the marks independently first. Conditional on these marks, the choices for distinct tables, reserve-player and main-tag pairs, guard indices, and unordered pairs among reserves and guards are all independent. The order $M=mBH+O(2^n)$ is $(C+o(1))n^2 2^n$.

## A uniform estimate for the team vectors

For nonnegative integers $j_i$ with $s=\sum_i j_i\le n$, set
$$
 D_z=\sum_{i:v_i^Tz\ne0} j_i,\qquad W_z=4^{-D_z},\qquad
 E=\sum_i\left(1-\log_2(1+4^{-j_i})\right).
$$
We can fix team vectors with the following two properties.

1. For each $z\ne0$ the fraction with $v_i^Tz=0$ differs from $1/2$ by at most $n^{-2}$.
2. For every choice of $(j_i)$, after removing at most $2^{\lceil\sqrt n\rceil}$ exceptional nonzero directions, the remaining weights obey
$$
                   \sum_{\text{remaining } z\ne0} W_z
                              \le H2^{-E+n^{3/4}} .                    \tag{2}
$$

To prove this choose the $v_i$ independently and uniformly. The first property holds with high probability by Hoeffding's inequality and a union bound. For fixed multiplicities, $\mathbb E W_z=2^{-E}$ for each $z\ne0$. Let $b=\lceil\sqrt n\rceil$. For linearly independent $z_1,\ldots,z_b$ the weights are independent, since for each team all $b$ evaluations are independent uniform bits. Thus
$$
 \mathbb E\sum_{z_1,\ldots,z_b\text{ independent}}\prod_{l=1}^b W_{z_l}
                 \le (H2^{-E})^b
$$
for the sum over ordered tuples. If after removing the $2^b$ heaviest directions the sum still exceeds $Y=H2^{-E+n^{3/4}}$, then after any independent prefix of length less than $b$ the sum of weights outside its span exceeds $Y$. Iterating the sums gives more than $Y^b$ for the displayed random variable. Markov's inequality bounds the probability by $2^{-bn^{3/4}}$. There are at most $(m+1)^n$ choices of multiplicities by encoding them as lists with padding. This proves existence simultaneously. Fix the vectors.

As in [the binary construction](three.md), put $\ell=\lceil n^{9/10}\rceil$ and fix guard maps so that for every set $U$ of at most $n$ guards,
$$
            \#\{z:\#\{u\in U:A_u z=0\}\ge\ell\}\le 2^\ell .               \tag{3}
$$
Indeed, a violation gives $\ell$ independent vectors with $\ell$ specified guards annihilating each. For independent uniform maps this has probability at most $(n+1)2^{n^2}H^\ell 2^{n\ell}2^{-k\ell^2}=o(1)$ by summing over sets, vectors and specifications.

## Numerical comparisons

Use
$$
 L=\log_2(2\alpha),\quad \kappa=-\log_2(2(1-w)),\quad J=-\log_2(1-p),
 \qquad D=999\ln(2t_0).
$$
We use the following strict inequalities.
$$
 \begin{split}
 &.56<L<1,\quad 0<\kappa<.000003,\quad .99<J<1,\quad
        \ln(2p)+.0001\ln(2w)>0,\\
 &1+.50001\log_2(1-\alpha)+.49999\log_2(1-\alpha\beta)>0,\\
 &1+.999001\log_2(1-t_0)+.000999\log_2(1-t_0r)>0,\\
 &.5163<D<.517,\quad 999\ln 2>690,\quad 999\kappa\ln 2<.003,\\
 &\frac{.56(1-.0002)-a-.000003}{\log_2 100}>.005,\quad
        .5163(1-.0001)-.52\cdot .0001>.5161,\\
 &(1-a^2)\ln 2<C.
 \end{split}                                                            \tag{4}
$$
Also
$$
                   \log_2(1+4^{-j})\le r^j\qquad(j\ge0).               \tag{5}
$$
For $j=0$ this is equality. For $j=1$ use $\log_2(5/4)<.322$, and for $j\ge2$ use $4^{-j}/\ln2\le r^j$, checked at $j=2$ and then by ratios.

## Testing with guards and reserves

For an ordered list of $n$ distinct players, let $h$ count reserves, $U$ the set of listed guards, $g=|U|$, $j_i$ the number of distinct listed tags on team $i$, and $e=n-h-g-s$ the number of main entries beyond the first in each tag. Only guards and reserves outside the list and main candidates on unoccupied teams are eligible.

First take probabilities **without conditioning on the marks**. Each eligible guard succeeds with probability at least $2^{-n}(2p)^n(2w)^h$, since there are at most $n-h-g$ independent guard games against main targets and repeated indices require the same result. If $h\ge .0001 n$ the expected number of successful guards grows exponentially by (4). These trials are independent for distinct eligible guards, so the probability of failure summed over at most $M^n$ such lists is $o(1)$.

For an eligible reserve with marks, success has probability $2^{-n} F$, where
$$
 F=2^{e-\kappa g}(2t_0)^s
               \prod_i (1-\varepsilon+\varepsilon r^{j_i}).
$$
Indeed, on a marked team all $j_i$ distinct tags incur the probability ratio $r$. Each eligible hyperplane reserve of type $z$ succeeds with probability $2^{-n}F_z$ where
$$
                       F_z=2^{e+Ls-\kappa g}\beta^{D_z}.
$$
The trials are independent for distinct eligible reserves, since the mark vectors are sampled independently across players and each tested game involves one listed player. Each group has at least half the original number eligible, including within each hyperplane type, for all large $n$. Thus if either of
$$
                       F\le n^4,\qquad \sum_{z\ne0}F_z\le H n^4        \tag{6}
$$
fails, the probability of no success is at most $\exp(-n^4/2)$ and is again summable.

Assume $h<.0001n$ and (6) from now on. These conditions concern the list, team vectors and numerical parameters alone. Since
$\ln(1-\varepsilon(1-r^j))\ge -(1-r^j)/999$,
the first test and (5) imply
$$
 \begin{split}
 E&\ge\sum_i(1-r^{j_i})\\
  &\ge Ds+999\ln2\,(e-\kappa g)-3996\ln n\\
  &\ge .5163(n-h)-.52g+689e-3996\ln n .
 \end{split}                                                            \tag{7}
$$
In particular $e\le .002n$ for large $n$, since $E\le n$ and the first two terms of the last line together are at least $-.004n$.

## Controlling individual and collective correlations

For nonzero $z$ put $b_z=\#\{u\in U:A_u z\ne0\}$ and
$$
             T_U=\sum_{z\ne0}\min(1,4^{e-D_z})\,2^{-J b_z}.
$$
If $g\le .0001n$, the second test in (6) gives
$$
        D_z\log_2 100\ge L(n-h-g)-\kappa g-\log_2 H-4\log_2 n .
$$
Here $e+Ls\ge L(n-h-g)$. By (4) all $D_z>.005n$ for large $n$. Thus the exceptional directions in (2) contribute at most $2^{\lceil\sqrt n\rceil}4^{-.003n}$. All others together contribute at most $4^e H2^{-E+n^{3/4}}$, exponentially small by (4) and (7). Hence $T_U\le 2^{-\Omega(n)}$. The team vectors of listed main players span $V$, since otherwise some nonzero direction would have $D_z=0$.

If $g>.0001n$, allow both exceptional sets in (2) and (3), bounding each summand there by one. This gives
$$
          T_U\le 2^{\lceil\sqrt n\rceil}+2^\ell+
                  2^{-J(g-\ell)}4^e H2^{-E+n^{3/4}}\le 2^{o(n)}.        \tag{8}
$$
Indeed the exponent in the last term is at most
$[a-.5163(1-.0001)]n+(.52-J)g-687e+o(n)$.

## Testing the main tags

Now condition on **all** team marks. With probability $1-o(1)$, every reserve with marks has marked at least a fraction $.000999$ of the teams even after deleting any $n$ teams. This follows by requiring the fraction before deletion to be at least $.0009995$ and using Hoeffding's inequality and a union bound over $2^n$ players. This error is paid once, outside the union over lists. Fix any realization with this property.

In an eligible main tag $(i,t)$, let $f_i$ count listed main tags for which both values of $v_i^Ty$ occur among their listed vectors $y$. Let $p_{iw}$ be the conditional probability of beating listed reserve $w$ in this team. A main candidate $(i,t,x)$ has success probability
$$
               p_i=2^{-n+e-2f_i}[2(1-p)]^g
                      \prod_{w\text{ listed reserve}}(2p_{iw}).
$$
A tag with one projection value requires a result of probability $1/2$ and a tag with both values requires two equal results of probability $1/8$. Given success at $x$, the candidate $x+z$ needs a new win with conditional probability $1/4$ at every tag counted by $D_z$ except possibly the $f_i\le e$ tags with both values. It also needs $b_z$ fresh wins against guards. The sum of its conditional probabilities over $z\ne0$ is therefore at most $T_U$. As in [the binary proof](three.md), the second moment of the number of successes within the tag is at most $Hp_i(1+T_U)$, so the probability of at least one success is at least $Hp_i/(1+T_U)$.

Over eligible teams the mean of $e-2f_i$ is at least $-o(1)$ uniformly. Only target tags of size two can give negative contributions. Each contributes one minus twice the indicator that the projections differ. By the first team-vector property, even after deleting the occupied teams this indicator has mean at most $1/2+2n^{-2}$. The mean of $\log_2(2p_{iw})$ is nonnegative for each listed reserve by (4) and our conditions on the vectors and marks.

For distinct eligible main tags, conditional independence holds because each used game index or table identifies the eligible tag. By arithmetic-geometric mean and $(m-n)BH2^{-n}=(C+o(1))n^2$, the probability that no eligible main candidate succeeds is at most
$$
                 \exp\left(-(C-o(1))n^2\frac{[2(1-p)]^g}{1+T_U}\right).
$$
For $g>\sqrt n$ the fraction tends uniformly to infinity by the two bounds on $T_U$ and $2(1-p)>1$. Summing over those lists costs $o(1)$. For $g\le\sqrt n$ the bound is at most $\exp(-(C-o(1))n^2)$.

## Counting the remaining lists

As in the binary proof, for the fixed set of listed guards $U$ take the space of $d$ by $d$ binary matrices $W$ satisfying $A_u W^T=0$ for every $u\in U$. Its dimension is at least $d^2-gkd=d^2-o(n^2)$. Translate listed main players by $(j,t',y)\mapsto(j,t',y+Wv_j)$ and match eligible main candidates by $(i,t,x)\mapsto(i,t,x+W^Tv_i)$. All other types of players stay fixed. Table indices are preserved since $v_j^TW^Tv_i=v_i^TWv_j$. Reserve games depend only on tags and the guard constraints preserve all results needed against listed guards. Thus the absence of a successful eligible main candidate is constant throughout each orbit, for every realization of the marks. The screening conditions and $U$ stay fixed. As the listed team vectors span $V$, the stabilizer of an ordered list is trivial.

There are at most $M^n 2^{-d^2+o(n^2)}$ remaining orbits, so the logarithm of their union bound is at most
$$
                    ((1-a^2)\ln2-C+o(1))n^2.
$$
This tends to minus infinity by (4). The estimates for main candidates are uniform over the allowed mark realizations. Adding the single probability of bad marks and the earlier unconditional bounds for guards and reserves proves (1).

## Checks

Run `make teammarks` with Python 3.10+ for the [program](teammarks.py) and [recorded output](teammarks.txt). The numerical comparisons are certified using rational arithmetic. The small examples test mark probabilities and the independent-direction estimate separately from the asymptotic proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
