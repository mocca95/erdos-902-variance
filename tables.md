# Dependent projection tables for Schütte tournaments

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let $f(n)$ denote the least order $M\ge n$ of a tournament in which every $n$ players have a common predecessor. For all sufficiently large $n$ we prove
$$
                     \boxed{f(n)\le .55\,n^2 2^n.}
$$
This strengthens the [two-population construction](guards.md). The order of growth remains open.

The five outcomes for a pair of main tags have a joint law chosen to reduce simultaneous successes of two candidates. This also reduces the chance of beating several targets in one tag. We compensate for that loss by counting collisions of the targets' projections. Repeated tags also help the first reserves, leaving room for a weaker bound on the conditional probability of a second success.

## The construction

Use the players, eligible candidates, team vectors and guard maps of the [two-population construction](guards.md) with
$$
 q=5,\qquad a=.69255,\qquad C=.54998 .
$$
Thus $d=\lfloor an/\log_2 q\rfloor$, $V=\mathbb F_q^d$, $H=q^d$, $m=n^6$ and $B=\lfloor Cn^2 2^n/(mH)\rfloor$. Main teams $i\in[m]$ have vectors $v_i\in V$ and players $(i,t,x)$ with tag $(i,t)$, $t\in[B]$, and $x\in V$. Each nonzero $z\in V$ is the type of $\lfloor 2^n/H\rfloor$ first reserves. There are $2^n$ guards. We retain the following properties, whose existence was proved there.

* Even after removing up to $n$ teams the fraction with $v_i^Tz=0$ differs from $1/5$ by at most $2n^{-2}$ for each $z\ne0$. In particular this fraction is at most $.20001$ for large $n$.
* Guard $u$ has a linear map $A_u:V\to\mathbb F_q^k$ with $k=\lceil n^{1/4}\rceil$. For any set of at most $n$ guards, at most $q^\ell$ vectors are killed by at least $\ell=\lceil n^{9/10}\rceil$ of their maps.

For each pair of tags $(i,t),(j,s')$ with $i<j$, choose a subset of $\mathbb F_5$ uniformly given its size. The probabilities of sizes $0,1,2,3,4,5$ in that order are
$$
                        (.030,.038,.432,.432,.038,.030).
$$
The first player $(i,t,x)$ beats $(j,s',y)$ when $v_j^Tx-v_i^Ty$ belongs to this subset. Different tag pairs use independent subsets. Games within a team are arbitrary.

A first reserve of type $z$ wins against an entire main tag $(i,t)$ with probability $\alpha=.80815$ if $v_i^Tz=0$, and $\alpha\beta$ otherwise, where $\beta=.4512$. Guard $u$ wins against $(i,t,x)$ with probability $p=.4999999$ using one outcome per index $(u,i,t,A_u x)$. Guards beat first reserves with probability $.51$. Games within each reserve population are fair. All these choices at distinct indices or pairs are independent of one another and of the main tables.

## Two properties of the table

Let $P_b$ be the probability that a given set of $b$ values lies in the chosen subset. By symmetry this is also the probability it lies in the complement. Averaging $\binom{j}{b}/\binom{5}{b}$ over the size $j$ gives
$$
 (P_1,P_2,P_3,P_4,P_5)=(.5,.2256,.0884,.0376,.030).
$$
Put $R_b=P_{b+1}/P_b$ for $1\le b<5$, $R_5=1$. The two properties used below are
$$
 P_b\ge 2^{-b-(b-1)/4},\qquad R_b\le\beta\,2^{.30(b-1)}
                  \qquad(1\le b\le 5).                                 \tag{1}
$$
These are rational comparisons upon raising to powers four and ten respectively.

For a listed main tag with $t'$ targets, let $b_i$ be the number of distinct projections $v_i^T y$ of its target vectors $y$. Average over teams $i$ absent from the list. Each of the last $t'-1$ projections agrees with the first on a fraction at least $1/5-2n^{-2}$ of these teams. Such agreements count at most $t'-b_i$ collisions. Thus
$$
 \mathbb E_i[t'+\log_2 P_{b_i}]
 \ge \tfrac54\mathbb E_i(t'-b_i)-\tfrac14(t'-1)
 \ge -\tfrac52(t'-1)n^{-2}.                                            \tag{2}
$$
For two candidates in one tag with vector difference $z$, the two sets of required indices against this target tag differ by translation by $\pm v_j^Tz$, where $j$ is the target team. If $v_j^Tz\ne0$ and $b_i<5$, the second requires at least one additional favorable value since a proper nonempty subset of $\mathbb F_5$ cannot be invariant under this translation. Thus conditional on the first winning against those targets, the second wins against them with probability at most $R_{b_i}$. This includes the case $b_i=5$ by definition. For $v_j^Tz=0$ the two requirements are identical.

## Testing the reserves

Write $L=\log_2(2\alpha)$, $\kappa=-\log_2(.98)$ and $J=-\log_2(1-p)$. Use
$$
 \begin{split}
 &.69269<L<.70,\quad 0<\kappa<.03,\quad L+\kappa<.75,\quad J>.99,\\
 &1+.20001\log_2(1-\alpha)+.79999\log_2(1-\alpha\beta)>.0001,\\
 &\ln(2p)+\ln(1.02)/10000>0,\\
 &.69269(1-1/10000)-.75/20000>a,\qquad \ln 2\,(1-a^2/\log_2 q)<C.         \tag{3}
 \end{split}
$$

For an ordered list of $n$ distinct players, let $h$ count first reserves, $g$ guards, $s$ distinct main tags and $e=n-h-g-s$. Each guard outside the list has success probability at least $2^{-n}(2p)^n(1.02)^h$. These trials are independent, so by (3) the sum of failure probabilities over lists with $h\ge n/10000$ tends to zero, as in the two-population proof.

Let $D_z$ count the listed main tags with $v_j^Tz\ne0$. An eligible first reserve of type $z$ succeeds with probability
$$
                   2^{-n}F_z,\qquad F_z=2^{e+Ls-\kappa g}\beta^{D_z}.
$$
At least $2^n/(2H)$ candidates per type are available and all these trials are independent. If $\sum_{z\ne0}F_z>Hn^4$, the failure probability is at most $\exp(-n^4/2)$, negligible even after summing over all lists.

Hence consider only lists with $h<n/10000$ and $\sum_{z\ne0}F_z\le Hn^4$. Define
$$
 K=2^{.30 e}\sum_{z\ne0}\beta^{D_z}
    \le Hn^4 2^{-.70e-Ls+\kappa g}
    \le n^4 2^{an-L(n-h)+(L+\kappa)g}.                                \tag{4}
$$
The last inequality uses $L<.70$.

## Testing the main tags

Take a tag $(i,t)$ on an absent team. Write $E_x$ for success of its player with vector $x$, and $b_z'$ for the number of listed guards with $A_u z\ne0$. By independence between tables and the conditional estimate in (1), the sum $S_i=\sum_{z\ne0}\Pr(E_{x+z}\mid E_x)$ is bounded by
$$
 S_i\le \sum_{z\ne0}\min\{1,\ 2^{.30e}\beta^{D_z}2^{-Jb_z'}\}.
$$
Indeed $b_i-1\le t'-1$ at every listed main tag, and these last quantities sum to $e$. First reserves impose no additional requirements on the second candidate. Each guard that distinguishes the two candidates gives a factor $1-p$.

* If $g\le n/20000$, then $S_i\le K\le 2^{-\Omega(n)}$ by (3) and (4). In this range the listed main team vectors span $V$, since $D_z=0$ for any nonzero $z$ would give $K\ge1$.
* If $g>n/20000$, use the bound one on the at most $q^\ell$ exceptional differences with $b_z'<g-\ell$. The rest give
$$
 S_i\le q^\ell+2^{-J(g-\ell)}K\le 2^{o(n)}
$$
by (3) and (4). In particular the factor $2^{.30e}$ does not multiply the exceptional count.

Write $S$ for the uniform bound in the relevant range. The success probability of one player of this tag is
$$
 p_i=(1-p)^g \prod_{w\text{ listed first reserve}}p_{iw}
                  \prod_{\text{listed main tags}}P_{b_i},
$$
where $p_{iw}$ is the probability of beating $w$ and the projection count $b_i$ in each factor belongs to its own target tag. The second moment argument of the two-population proof gives a success probability at least $Hp_i/(1+S)$ for the whole candidate tag. By (2) summed over tags and the reverse comparison in (3),
$$
                 \mathbb E_i\log_2(2^n p_i)
          \ge .0001 h +g\log_2(2(1-p))-O(n^{-1}).
$$
Different eligible main tags have independent trials since each used index specifies the eligible tag. The arithmetic-geometric mean inequality therefore bounds the probability of no eligible main success by
$$
 \exp\left(-(C-o(1))n^2\frac{2^{.0001 h}[2(1-p)]^g}{1+S}\right).
$$
For $g>\sqrt n$ the fraction tends uniformly to infinity by the two bounds on $S$ and $2(1-p)>1$. Summing over at most $M^n$ lists contributes $o(1)$, where $M=(C+o(1))n^2 2^n$ is the order.

For $g\le\sqrt n$, the probability is at most $\exp(-(C-o(1))n^2)$. The translations from the two-population proof still apply. Use matrices $W$ with $A_u W^T=0$ for every listed guard, translate the main target vectors by $Wv_j$ and match eligible main candidates by adding $W^Tv_i$. The indices in the five-element tables are identical, and games of these candidates against listed guards and first reserves are unchanged. The event used here is absence of a successful **eligible main** candidate. All screening conditions remain fixed. Since the listed team vectors span, the orbits of ordered lists have size at least $q^{d^2-gkd}=q^{d^2-o(n^2)}$. The logarithm of the final union bound is at most
$$
 n\ln M-d^2\ln q-(C-o(1))n^2
  =\left(\ln 2\,(1-a^2/\log_2 q)-C+o(1)\right)n^2.
$$
This tends to minus infinity by (3), proving existence at order at most $.55\,n^2 2^n$.

## Checks

Run `make tables` with Python 3.10+ for the [program](tables.py) and [output](tables.txt). The program verifies (1) and (3) by rational arithmetic. It enumerates the five-bit tables and translations, tests (2) by exact products over five-element field vectors in dimension two, and compares exact first and second moments for five examples. These examples are independent of the asymptotic proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
