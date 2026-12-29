# Active teams in a binary construction for Schütte tournaments

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let $f(n)$ be the minimum order $M\ge n$ of a tournament with $S_n$, the property that every $n$ players have a common predecessor, one player who beats them all. Put $A=\ln(7/4)$. We prove
$$
     \boxed{\displaystyle
       \limsup_{n\to\infty}\frac{f(n)}{n^2 2^n}
                   \le (1-A^2)\ln 2=.4760743957\ldots .}                 \tag{1}
$$
In particular $f(n)\le .47608\,n^2 2^n$ for all sufficiently large $n$. We also show that $A$ is a dimension threshold under the hypotheses in the last section. That converse concerns a random construction. The general order of growth remains open.

The key change from the [team mark proof](teammarks.md) is in counting simultaneous successes. A target team is active when at least one of its tags with exactly one listed target uses a nonconstant table against the candidate tag. Given a successful player, a team with $j$ such single-target tags is active with probability $1-4^{-j}$. We count only successes having a typical number of active teams. This small loss in the first moment removes a much larger contribution to the second moment. The same probabilities $1-4^{-j}$ occur in a test by a separate population of players.

## Parameters

Fix
$$
 0<a<b<b'<A,\qquad C>(1-a^2)\ln 2,\qquad
 0<\delta<\min(10^{-5},(b-a)/10).
$$
Use natural logarithms except for $\log_2$. Put $\alpha=.74$, $\beta=.01$, $L=\log_2(2\alpha)$. We use
$$
 L>.565,\qquad A<.56,\qquad
 1+.50001\log_2(1-\alpha)+.49999\log_2(1-\alpha\beta)>0.                \tag{2}
$$
For small fixed $\varepsilon>0$ put
$$
        t_0=(1+b'\varepsilon)/2,\qquad R=(1-\varepsilon)/\varepsilon.
$$
Choose it small enough that
$$
 b<R\ln(2t_0)<A,\quad R\ln2>10^5,\quad
 (1-\varepsilon)\ln(2(1-t_0))+
          \varepsilon\ln(2(1-t_0/4))>0.                               \tag{3}
$$
The first expression tends to $b'$ and the last expression divided by $\varepsilon$ tends to $A-b'>0$. Ensure $t_0<1$. Choose $w>1/2$ sufficiently close to $1/2$, then $p<1/2$ sufficiently close to $1/2$, so that
$$
 \kappa=-\log_2(2(1-w))>0,\quad R\kappa\ln2<.001,\quad
 \ln(2p)+\delta\ln(2w)>0,\quad .99<J=-\log_2(1-p)<1.                   \tag{4}
$$
We take $n$ large with all these parameters fixed.

## Players and tables

Use
$$
 d=\lfloor an\rfloor,\quad V=\mathbb F_2^d,\quad H=2^d,\quad m=n^6,\quad
 B=\left\lfloor\frac{Cn^2 2^n}{mH}\right\rfloor .
$$
Main players $(i,t,x)$ have team $i\in[m]$, tag $(i,t)$ for $t\in[B]$, and vector $x\in V$. Each team has a fixed vector $v_i\in V$. For each pair of tags on teams $i<j$ use a table $(b_0,b_1)$ with probabilities $1/8,3/8,3/8,1/8$ for $00,01,10,11$. Player $(i,t,x)$ beats $(j,t',y)$ when $b_{v_j^Tx-v_i^Ty}=1$. Games within teams are arbitrary.

* For each nonzero $z\in V$ there are $2^n/H$ **hyperplane reserves** of type $z$. One of these beats a whole main tag on team $i$ with probability $\alpha$ if $v_i^Tz=0$, and $\alpha\beta$ otherwise.
* There are $2^n$ **reserves with team marks**. Each independently marks each team with probability $\varepsilon$. Given the marks, it beats a whole main tag with probability $t_0$ if the team is unmarked and $t_0/4$ if marked. The mark is shared across tags for that reserve and team, but tag outcomes are sampled separately.
* There are $2^n$ **guards**. For guard $u$ fix a linear map $A_u:V\to\mathbb F_2^k$, $k=\lceil n^{1/4}\rceil$. Its probability of beating $(i,t,x)$ is $p$, with one result per index $(u,i,t,A_u x)$.

Count both kinds of reserves separately from guards. Guards beat reserves with probability $w$. Games among reserves and games among guards are fair. After drawing the marks independently, sample independently at all distinct tag-pair tables, reserve-player and main-tag pairs, guard indices, and unordered pairs among reserves and guards. In particular only the **two entries within a table** are dependent among the main table bits. The order $M=mBH+O(2^n)$ is $(C+o(1))n^2 2^n$.

## Fixing the team vectors and guard maps

For any profile $\mathbf j=(j_i)_{i\in[m]}$ of nonnegative integers of sum at most $n$, put
$$
 D_z(\mathbf j)=\sum_{i:v_i^Tz\ne0}j_i,\qquad
 G(\mathbf j)=\sum_i(1-4^{-j_i}).
$$
In an auxiliary experiment, independently activate each team $i$ with probability $1-4^{-j_i}$. For fixed vectors let
$$
 W_z(\mathbf j)=\Pr\left(
 \begin{array}{l}
  \text{at least }G(\mathbf j)-n^{3/4}\text{ teams are active and}\\
  v_i^Tz=0\text{ for every active team }i
 \end{array}\right).
$$
In particular $W_z(\mathbf j)\le 4^{-D_z(\mathbf j)}$.

Choose vectors with both of the following properties.

1. For each nonzero $z$ the fraction of $i$ with $v_i^Tz=0$ differs from $1/2$ by at most $n^{-2}$.
2. For every profile, after removing at most $2^{\lceil\sqrt n\rceil}$ exceptional nonzero directions, we have
$$
            \sum_{\text{remaining } z\ne0} W_z(\mathbf j)
                           \le H2^{-G(\mathbf j)+2n^{3/4}} .            \tag{5}
$$
The exceptional directions may depend on the profile.

For independent uniform $v_i$ the first property holds with high probability by Hoeffding's inequality. For fixed $\mathbf j$ and $z\ne0$, averaging first over $v_i$ given the auxiliary active set gives $\mathbb E W_z(\mathbf j)\le 2^{-G(\mathbf j)+n^{3/4}}$. For linearly independent directions the weights are independent random variables. Indeed each weight is a function only of its column $(v_i^Tz)_i$ of evaluations, and the columns for these directions are independent.

Write $l=\lceil\sqrt n\rceil$. The expected sum of the products of the weights over ordered independent $l$-tuples is at most $(H2^{-G(\mathbf j)+n^{3/4}})^l$. If after removing the $2^l$ heaviest directions the sum still exceeds the right hand side of (5), then after every independent prefix of length less than $l$ the sum of weights outside its span exceeds that right hand side. Iteration gives a sum of products exceeding its $l$-th power. Markov's inequality bounds the probability by $2^{-l n^{3/4}}$. There are at most $(m+1)^n$ profiles by encoding them as lists with padding. This proves existence simultaneously. In particular (5) will apply to profiles selected using the vectors themselves.

Also fix the guard maps so that, with $\ell=\lceil n^{9/10}\rceil$, for every set $U$ of at most $n$ guards,
$$
             \#\{z:\#\{u\in U:A_u z=0\}\ge\ell\}\le 2^\ell.             \tag{6}
$$
For independent uniform maps a violation requires $\ell$ independent vectors with $\ell$ specified guards annihilating each. Images of independent vectors are independent uniform values under each map. Summing over the guard sets, vectors and specifications bounds the failure probability by $(n+1)2^{n^2}H^\ell 2^{n\ell}2^{-k\ell^2}=o(1)$.

## Testing with guards and reserves

For an ordered list of $n$ distinct players, let $h$ count reserves, $U$ the set of listed guards, $g=|U|$, $j_i$ the number of distinct listed tags on team $i$, $s=\sum_i j_i$ and $e=n-h-g-s$. Eligible candidates are guards and reserves outside the list and main players on unoccupied teams.

Take probabilities here **without conditioning on the marks**. Each eligible guard succeeds with probability at least $2^{-n}(2p)^n(2w)^h$, since there are at most $n-h-g$ independent choices against the main targets. If $h\ge\delta n$ the expected number of successful guards grows exponentially by (4). These trials are independent for distinct eligible guards, so the probability of failure summed over at most $M^n$ such lists is $o(1)$.

Eligible reserves with marks and eligible hyperplane reserves of type $z$ have respective success probabilities $2^{-n} F$ and $2^{-n} F_z$, where
$$
 \begin{split}
 F &= 2^{e-\kappa g}(2t_0)^s
               \prod_i (1-\varepsilon+\varepsilon 4^{-j_i}),\\
 F_z &= 2^{e+Ls-\kappa g}\beta^{D_z(\mathbf j)} .
 \end{split}
$$
A mark reduces the probability by a factor $4^{-j_i}$ for the whole team. All trials among eligible reserves are independent because mark vectors are sampled independently across players and each tested game involves a listed player. Each group has at least half the original number eligible, including within each hyperplane type, for all large $n$. Thus if either of
$$
                      F\le n^4,\qquad \sum_{z\ne0}F_z\le Hn^4           \tag{7}
$$
fails, the probability of no success is at most $\exp(-n^4/2)$ and is summable.

Assume $h<\delta n$ and (7). These conditions are deterministic given the list and the team vectors. Since $\ln(1-\varepsilon(1-4^{-j}))\ge -(1-4^{-j})/R$, we have
$$
 \begin{split}
 G(\mathbf j)&\ge Rs\ln(2t_0)+R\ln2\,(e-\kappa g)-4R\ln n\\
             &\ge b(n-h)-.57g+10^4 e-4R\ln n .
 \end{split}                                                            \tag{8}
$$
In particular $e<.0002n$ for large $n$, since $G(\mathbf j)\le n$. If $g\le\delta n$, the second test yields, uniformly over $z\ne0$,
$$
   D_z(\mathbf j)\log_2 100\ge L(n-h-g)-\kappa g-\log_2 H-4\log_2 n,
       \qquad D_z(\mathbf j)>.0007n .                                  \tag{9}
$$
Indeed $e+Ls\ge L(n-h-g)$, $L>.565$, $a<A<.56$, $\delta<10^{-5}$ and $\kappa<.001$, so the limiting lower rate before division exceeds $.00498>.0007\log_2 100$. This also forces the team vectors of listed main players to span $V$.

## Successes with many active teams

Now condition on **all** team marks. By (3) and continuity choose $\varepsilon_0<\varepsilon$ positive such that the last inequality in (3) still holds with the mixing weights $1-\varepsilon_0,\varepsilon_0$ and the same $t_0$. With probability $1-o(1)$ every reserve with marks has marked at least a fraction $\varepsilon_0$ of the teams even after deleting any $n$ teams. This follows by requiring the fraction before deletion to be at least $(\varepsilon+\varepsilon_0)/2$ and using Hoeffding's inequality and a union bound over $2^n$ players. This error is paid once, outside the union over lists. Fix such a realization.

For an eligible main tag on team $i$, every listed main tag on team $j$ has a projection set, the values $v_i^Ty$ on its listed vectors $y$. Let $f_i$ count tags with both values. Write $p_{iu}$ for the conditional probability of beating listed reserve $u$ in this team. A main candidate of vector $x$ has success event $E_x$ with probability
$$
                  p_i=2^{-n+e-2f_i}[2(1-p)]^g
                          \prod_{u\text{ listed reserve}}(2p_{iu}).
$$
A tag with one projection value requires a result of probability $1/2$ and a tag with both values requires two equal results of probability $1/8$.

Let $j'_l$ count main tags on team $l$ having exactly **one** listed player. This profile ignores at most $e$ tags, so
$$
             G(\mathbf j')\ge G(\mathbf j)-e,\qquad
             D_z(\mathbf j')\ge D_z(\mathbf j)-e .
$$
For the present candidate tag, declare a target team active if at least one of its $j'_l$ tables against this tag is nonconstant. Given $E_x$, each such table is constant with probability $1/4$, independently. Indeed exactly one index has been tested and the probability that both entries have its required result is $1/8$. Thus conditional on $E_x$ the active teams have precisely the auxiliary law for $\mathbf j'$.

Let $Q$ be the event of at least $G(\mathbf j')-n^{3/4}$ active teams. This event is the same for all $x$ in the candidate tag. We have $\Pr(Q\mid E_x)=1-o(1)$ uniformly, by Hoeffding applied to at most $n$ nontrivial indicators. If $x+z$ also succeeds, every active team's vector is perpendicular to $z$. In addition $x+z$ must win a fresh game against each of the $b_z=\#\{u\in U:A_u z\ne0\}$ guards separating the pair. These fresh choices are independent of $E_x$ and of the tables. Ignoring any additional restrictions from other main targets gives
$$
       \sum_{z\ne0}\Pr(Q\cap E_{x+z}\mid E_x)
       \le \sum_{z\ne0}W_z(\mathbf j')\,2^{-J b_z}=:T_U .                \tag{10}
$$

For $g\le\delta n$, (9) gives $D_z(\mathbf j')>.0005n$. The exceptional directions in (5) contribute at most $2^{\lceil\sqrt n\rceil}4^{-.0005n}$. The rest contribute at most
$$
                  H2^{-G(\mathbf j)+e+2n^{3/4}}=2^{-\Omega(n)}
$$
by (8) and $b(1-\delta)-.57\delta>a$. For $g>\delta n$, bound the summands in both exceptional sets in (5) and (6) by one. This yields
$$
             T_U\le 2^{\lceil\sqrt n\rceil}+2^\ell+
               H2^{-G(\mathbf j)+e+2n^{3/4}-J(g-\ell)}
                          \le 2^{o(n)}
$$
by (8) and $J>.57$.

Count only the successes on $Q$ by putting $N=\mathbf1_Q\sum_x\mathbf1_{E_x}$. We have $\mathbb EN\ge(1-o(1))Hp_i$ and by (10), $\mathbb EN^2\le Hp_i(1+T_U)$. Therefore the probability of at least one success in the tag is at least $(1-o(1))Hp_i/(1+T_U)$ by Cauchy–Schwarz. This is the step that benefits from discarding the atypical successes.

## Averaging and counting orbits

Over eligible teams the mean of $e-2f_i$ is at least $-o(1)$ uniformly. Only target tags with two entries can give negative contributions. Each contributes one minus twice the indicator that the projections differ. By the first team-vector property, even after deleting the occupied teams this indicator has mean at most $1/2+2n^{-2}$. The mean of $\log_2(2p_{iu})$ is nonnegative for each listed reserve by (2), (3) and our conditions on the vectors and marks. Here the orthogonal fraction is at most $.50001$ after deletions.

For distinct eligible main tags, conditional independence holds because each used game index or table identifies the eligible tag. By arithmetic-geometric mean and $(m-n)BH2^{-n}=(C+o(1))n^2$, the probability that no eligible main candidate succeeds is at most
$$
                 \exp\left(-(C-o(1))n^2\frac{[2(1-p)]^g}{1+T_U}\right).
$$
For $g>\sqrt n$ the fraction tends uniformly to infinity by the two bounds on $T_U$ and $2(1-p)>1$. Summing over those lists costs $o(1)$. For $g\le\sqrt n$ the bound is at most $\exp(-(C-o(1))n^2)$.

In the last range, for the fixed set of listed guards $U$, take the space of $d$ by $d$ binary matrices $W$ satisfying $A_u W^T=0$ for every $u\in U$. Its dimension is at least $d^2-gkd=d^2-o(n^2)$. Translate listed main players by $(j,t',y)\mapsto(j,t',y+Wv_j)$ and match eligible main candidates by $(i,t,x)\mapsto(i,t,x+W^Tv_i)$. Other types of players stay fixed. Table indices are preserved since $v_j^TW^Tv_i=v_i^TWv_j$. Reserve games depend only on tags and the guard constraints preserve all results needed against listed guards. Thus the absence of a successful eligible main candidate is constant throughout each orbit. No invariance for guard candidates is needed. The screening conditions and $U$ stay fixed. As the listed team vectors span $V$, the stabilizer of an ordered list is trivial.

There are at most $M^n 2^{-d^2+o(n^2)}$ remaining orbits, so the logarithm of their union bound is at most
$$
                    ((1-a^2)\ln2-C+o(1))n^2 .
$$
This tends to minus infinity. The estimates for main candidates are uniform over the allowed mark realizations. Adding the single probability of bad marks and the earlier unconditional bounds for guards and reserves proves existence. We can now let $C$ decrease to $(1-a^2)\ln2$ and $a$ increase to $A$, which proves (1).

## Why the same number occurs in a converse

Consider the same main players with any $m\ge n^4$ teams and at least $n$ full tags per team, any fixed team vectors, $d=\lfloor an\rfloor$ with $0<a<1$, and the same independent binary tables. Assume the total order is $O(n^2 2^n)$. Allow any additional players with the following property. Conditional on fixed parameters, each such player has probability $R_i/2$ of beating a vector-zero player in a tag on team $i$, with independent outcomes across distinct tags for that player. The numbers $R_i\in[0,2)$ may depend on the additional player. Assume for some fixed $\eta>0$ uniformly for every additional player
$$
                    \frac1m\sum_i\ln(2-R_i)\ge\eta .                    \tag{11}
$$
This includes the guards, hyperplane reserves and reserves with fixed good marks above. The main table law is required to hold conditional on the parameters. Games within main teams can be chosen arbitrarily, even adaptively. We claim that if $a>A$, the probability of $S_n$ tends to zero. This statement concerns dimension and does not give a lower bound matching (1).

Put $x_j=1/(j2^j)$ for $j\ge1$. Then
$$
        \sum_j j x_j=1,\qquad
        \sum_j x_j(1-r^j)=\ln(2-r)\quad(0\le r<2)
$$
by the logarithmic series. In particular $\sum_j x_j(1-4^{-j})=A$. For each $j\ge2$ choose $\lfloor nx_j\rfloor$ groups of $j$ targets, filling the remaining places up to $n$ with singleton groups. Write $n_j$ for the group counts. Then
$$
                  \sum_j n_j(1-4^{-j})=(A+o(1))n                       \tag{12}
$$
since the discarded weight in $\sum_j j x_j$ tends to zero by dominated convergence. Each group has size at most $O(\log n)$. Choose an independent uniform team for each group and take vector zero in each of its first $j$ distinct tags. With probability $1-o(1)$ the chosen teams are distinct. We bound the probability of a successful candidate and distinct teams, treating collisions as an error.

For a fixed additional player let $R$ be its $R_i$ for a uniform team. By (11),
$$
      \sum_j x_j(\mathbb E R^j-1)\le-\eta .
$$
The sum is well defined by averaging the series over a finite set. Since $\mathbb E R^j-1\ge j(\mathbb ER-1)$ by convexity, rounding down the non-singleton counts and filling with singletons gives
$$
            \sum_j n_j(\mathbb E R^j-1)\le -n\eta .
$$
On distinct teams the success probability conditional on the teams is $2^{-n}$ times the product of $R_i^j$ over the groups. Dropping the distinctness indicator on this product and averaging bounds the joint probability by $2^{-n}\prod_j(\mathbb E R^j)^{n_j}\le 2^{-n}e^{-n\eta}$.

For a main candidate tag and fixed distinct target teams, ignore the possible group on its own team. Any one candidate has probability at most $2^{-n+O(\log n)}$ of passing the remaining tests. Given this success, every other tested group of size $j$ is active independently with probability $1-4^{-j}$. By (12) and Hoeffding, for $\xi=(a-A)/3$ the probability of more than $(A+\xi)n$ active teams given success is exponentially small. We can sum over all individual players for these atypical successes.

Otherwise a successful player forces at least $2^{d-(A+\xi)n}$ successes in its tag in the relaxed test. Indeed shifts perpendicular to all active team vectors preserve all required outcomes, and the inactive tables are constant. The number of active teams is common to the tag. Markov's inequality and the sum of the expected relaxed successes over all main players, including any listed players on their own team, at most $O(n^2)2^{O(\log n)}$, give probability $o(1)$ of any such success. Consequently with high probability the list has no predecessor even with the own-team tests ignored. Since $S_n$ would require a predecessor for every list of distinct targets, the converse follows.

## Checks

Run `make active` with Python 3.10+ for the [program](active.py) and [output](active.txt). The numerical comparisons are certified using rational arithmetic. Finite examples test the conditional moment estimates and the series identities separately from the proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
