# Recomputing multiplicities on arbitrary subsets

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

The [individual-probability game](margins.md) used the minimum number of witnesses over the entire tournament. After some targets have been chosen we could compute multiplicities on just the surviving rows, or on *any* subset. We give a sharp bound for the largest average multiplicity near depth $n$ in a fair random tournament. It yields an example separating a game using even these local probability guarantees from the actual search for a dominating set.

For the related problem of the largest all-one submatrix of an independent Bernoulli matrix, including fixed aspect ratios, see [Sun and Nobel (2008)](https://www.jmlr.org/papers/v9/sun08a.html). Here the statistic also counts partial wins in the entire tournament. We include the rectangle argument to account for the game orientations and the simultaneous average over smaller sets.

## Extremal averages

Use $D(T)$ for the common predecessors of $T$, and for $1\le t\le |U|$ define
$$
 A_t(U)=\binom{|U|}t^{-1}\sum_{T\in\binom Ut}|D(T)|,\qquad
 m_t(U)=\min_{T\in\binom Ut}|D(T)|.
$$
In a tournament of order $M$ with all matches independent and fair, let $M=2^n n^{O(1)}$ with $\ln M=n\ln2+O(\ln n)$. Fix $K>1$, put $h=\lfloor Kn\rfloor$, $a=K/(K-1)$ and $\mu_t=M2^{-t}$.

**Theorem.** Write $\xi=\log_2(M/(n2^n))=O(\ln n)$ and $r_*=an+a^2\xi$. For some $\delta_K>0$, with probability tending to one
$$
 \max_{|U|\ge h} A_t(U)=\mu_t+r_*+O_K(1)
 \qquad ((1-\delta_K)n\le t\le n). \tag{1}
$$
The same $h$-set can witness all the lower bounds. Moreover, $\max_{|U|=h}|D(U)|=r_*+O_K(1)$. Also simultaneously
$$
 m_t(U)\le A_t(U)\le (1+n^{-3})\mu_t+(a+o(1))n
 \qquad (|U|\ge h,\ 1\le t\le n). \tag{2}
$$
The sharpness in (1) is for averages. The minimum need not be close to that average.

### Uniform upper bound

It is enough to consider $|U|=h$ since the average on a larger set is the expectation of the average on a uniform $h$-subset. Write $d_i$ for the number of vertices of $U$ beaten by player $i$. Player $i$ contributes $Y_{it}=\binom{d_i}t/\binom ht$ to $A_t(U)$, with the binomial coefficient zero for $d_i<t$.

Say $i$ is exceptional if $d_i\ge (1-n^{-1/2})h$. Inside $U$ there are at most $2hn^{-1/2}+1$ such players by counting losses among them. Outside $U$ their number is uniformly at most $(a+o(1))n$ with high probability. Indeed the probability for a given outside player is at most $2^{-h+o(n)}$ by the binomial tail sum, independently across these players. For fixed $\epsilon>0$ the probability of some $U$ with $r=\lceil(a+\epsilon)n\rceil$ such players outside is at most
$$
 M^{h+r}2^{-hr+o(n^2)}=2^{(-(K-1)\epsilon+o(1))n^2}.
$$
Let $\epsilon$ tend to zero sufficiently slowly. Exceptional players together cost at most $(a+o(1))n$ for every $t$.

For $i\notin U$, $\mathbb E Y_{it}=2^{-t}$. Also
$$
 \mathbb E Y_{it}^2
 =2^{-2t}\mathbb E 2^{|T\cap T'|}
 =2^{-2t}\sum_{j=0}^t\binom tj\frac{(t)_j}{(h)_j}
 \le 2^{-2t}(1+t/h)^t,
$$
where $T,T'$ are independent uniform $t$-sets in $U$ and $(x)_j$ is a falling factorial. The sum counts all subsets of the intersection. For $t\ge(1-\delta_K)n$ we can choose $0<\delta_K<1/2$ sufficiently small that
$$
 M\mathbb E Y_{it}^2\le\mu_t((1+t/h)/2)^t\le e^{-\beta n}
$$
for some $\beta>0$, since $(1+1/K)/2<1$.

Zero the exceptional contributions for the moment. The remaining outside terms, each multiplied by the indicator that its player is not exceptional, are independent, lie between zero and $e^{-t/\sqrt n}$ and have total mean at most $\mu_t$. In the range of (1) their summed variance is at most $e^{-\beta n}$. Bernstein's inequality at additive deviation one gives failure probability at most $\exp(-e^{\Omega(\sqrt n)})$. The inside nonexceptional terms sum to $o(1)$ in this range. At smaller $t$ use the bound one on the outside terms and total variance at most $\mu_t$. Bernstein at deviation $\mu_t/(2n^3)$ has failure probability $\exp(-\Omega(\mu_t/n^6))$, and the inside terms cost at most $h<\mu_t/(2n^3)$. Here $\mu_t$ is exponentially large in $n$. Both estimates allow a union bound over $nM^h$ choices. This proves (2).

### Counting nearly complete rectangles

We refine the exceptional contribution at the depths in (1). Work on the event that there are at most $2an$ exceptional players for each $h$-set. If there are $r$ exceptional players and $l$ of these do not beat all of $U$, they contribute at most $r-\rho l$, with $\rho=1/(2K)$, since missing a single target costs at least $t/h$ in the fraction of $t$-sets beaten. We show that with high probability
$$
 r-\rho l\le r_*+D_K \tag{3}
$$
for a sufficiently large constant $D_K$.

For a fixed $U$ and set $R$ of $r$ players, let $q=|R\cap U|$. For this event to be possible we must have $q\le l$ and $q\le2h/\sqrt n+1$ by the inside count. There are $hr-q(q+1)/2$ different unordered games involving a specified row in $R$ and a target in $U$. Specifying the missed targets of each player determines all those games if the specifications are consistent. The $l$ incomplete players can be selected in $\binom rl$ ways and each can miss at most $h/\sqrt n$ targets, giving at most $2^{O_K(l\sqrt n\ln n)}$ specifications, including their selection. The saving $q(q+1)/2$ is also $O_K(l\sqrt n)$. The probability for fixed $U,R$ is thus at most $2^{-hr+O_K(l\sqrt n\ln n)}$.

For $r\ge r_*+D_K$ with $r\le2an$, the number of choices of $U,R$ is at most
$$
 \binom Mh\binom Mr\le 2^{(h+r)(n+\xi+C_K)}
$$
for a constant $C_K$ by the elementary binomial bound. Put $g(r)=hr/(h+r)$. As $h=Kn+O(1)$ and $\xi=O(\ln n)$, expansion at $h=Kn$, $r=an$ gives
$$
 g(r_*+D_K)=n+\xi+D_K/a^2+O_K(1)+o(1),
$$
where the bounded term comes from rounding $h$, independently of the fixed $D_K$, and the second-order error tends to zero. Also $g'(r)$ is bounded below by a positive constant depending on $K$ for $0\le r\le2an$. Choose $D_K$ so that $g(r_*+D_K)\ge n+\xi+C_K+1$. If (3) fails then $g(r)\ge n+\xi+C_K+1+\Omega_K(l)$, so after the union bound the exponent is at most $-(h+r)-\Omega_K(nl)+O_K(l\sqrt n\ln n)$. Summing over the $O_K(n^2)$ choices of $r,l$ proves (3). Together with the nonexceptional estimate this proves the refined upper bound in (1), and it bounds $|D(U)|$ since full wins are exceptional.

### A matching family of common wins

Split the vertices into two fixed parts of sizes differing by at most one. Count pairs of an $h$-set $U$ in the first part and an $r$-set $R$ in the second, with $r=\lfloor r_*-D_K\rfloor$, in which every vertex of $R$ beats all of $U$. Let $N$ be the count and $l=\lfloor M/2\rfloor$. For two pairs sharing $i$ vertices in the first part and $j$ in the second, the ratio of the joint probability to the product is $2^{ij}$. If $I,J$ are the respective intersection sizes for two independent uniformly drawn pairs, then $I,J$ are independent and
$$
 \frac{\operatorname{Var}N}{(\mathbb EN)^2}\le
 \sum_{i=1}^{h}\sum_{j=1}^r \Pr(I=i)\Pr(J=j)2^{ij}.
$$
By choosing the shared vertices in the first pair and bounding their inclusion probabilities in the other,
$\Pr(I=i)\le\binom hi(h/l)^i\le(h^2/l)^i$, and the analogous bound holds for $J$. For $\min(i,j)<n/2$, use $ij/(i+j)\le n/2$ and $\log_2 l=n+O(\ln n)$ to see that these terms sum to $o(1)$.

When both $i,j\ge n/2$, improve the bound to $\Pr(I=i)\le(eh^2/(il))^i\le(C'_K n/M)^i$, and similarly for $J$. Since $h\le Kn$, concavity in $r$ and the tangent at $an$ give
$$
 ij/(i+j)\le hr/(h+r)\le n+(r-an)/a^2\le n+\xi-D_K/a^2.
$$
Increasing $D_K$ if needed, each such summand is at most $2^{-(i+j)}$. Thus the relative variance is $o(1)$.

For a **fixed** pair conditioned on these common wins, players outside $U\cup R$ still have independent fair games against $U$. Their contributions at every depth in (1) sum to $\mu_t+O(1)$ except with conditional probability $o(1)$, by the second moment bound above, Chebyshev and a union bound, using $(h+r)2^{-t}=o(1)$. Thus the expected number of counted pairs failing any such estimate is $o(\mathbb EN)$. By Markov and concentration of $N$, with high probability at least one pair succeeds simultaneously. Its $r$ designated predecessors give the remaining contribution in (1), and also the lower bound for $|D(U)|$. This avoids conditioning on a pair selected after observing all matches.

## An adaptive game allowing local multiplicities

Given the tournament, permit the first player in [the earlier game](margins.md) to use any of its profiles, or choose any $U$ and $1\le t\le\min(n,|U|)$ with $m=m_t(U)\ge1$. On $U$ allow a profile $c\le b_y\le1$, $0<c<1$, subject only to
$$
 \sum_{y\in U}D(b_y\Vert c)\le t\ln(1/c)-\ln(M/m). \tag{4}
$$
Outside $U$ take $b_y=0$. This even waives the correction in [the finite criterion](clocks.md). As before only the retention probabilities are imposed on the second player. The game is about using these margins, without a rule ending the game upon learning that a multiplicity is zero. Such a zero could itself certify failure of $S_n$ by other means.

**Separation.** If $M\ge Cn2^n$ for fixed $C>1+\sqrt5$, with $\ln M=n\ln2+O(\ln n)$, then with high probability the second player can retain a nonempty set on every path of $n$ rounds. When also $\limsup M/(n^22^n)<\ln2$, with high probability there really is a choice of $n$ targets leaving no common predecessor, by [the independent-orientation theorem](noise.tex) with fair matches. Thus even access to all these local margin tests is insufficient to model the actual joint outcomes.

To prove this choose any fixed $L>\ln(1+2/C)$ sufficiently close to that endpoint so that $Ce^{-L}>2$, and write $c_0=e^{L/n}/2$. On the high-probability event (2) with $K=2$,
$$
 m_t(U)\le M c_0^t \qquad (|U|\ge 2n,\ 1\le t\le n).
$$
For $t\le n-\sqrt n$ the ratio to $\mu_t$ is at most $1+n^{-3}+O(2^{-\sqrt n})\le e^{L/n}$. At larger $t$ it is at most $1+2/C+o(1)<e^{Lt/n}$. Thus (4) implies $c\le c_0$ and total divergence at most $t\ln(c_0/c)$. The original profiles have the same last bound with $t=n$. For $c<c_0$ and $b_y>c_0$,
$$
 D(b_y\Vert c)=D(b_y\Vert c_0)+D(c_0\Vert c)
 +(b_y-c_0)\ln\frac{c_0(1-c)}{c(1-c_0)}
 \ge (b_y-c_0)\ln(c_0/c).
$$
Consequently $\sum_y(b_y-c_0)_+\le n$. This also holds if $c=c_0$ by zero divergence, and when $|U|<2n$ it follows simply from $2n(1-c_0)<n$.

Apply the same interval rounding as before. From $s$ rows the second player retains at least $(1-c_0)s-n-1$ on every path. Iterating leaves at least
$$
 M(1-c_0)^n-(n+1)/c_0\ge (Ce^{-L}-2-o(1))n>0,
$$
as claimed.

The [local game theorem](localgame.md) sharpens the separation to the exact leading threshold by controlling intersections of winning sets during early rounds.

OpenAI Codex (GPT-6) developed this proof under the submitter's direction.
