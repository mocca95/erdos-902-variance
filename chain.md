# A full chain of small common predecessor sets

Tony Montero Canete · 27 December 2026 · Research note for Erdős problem 902

A tournament on $M\ge n$ players has $S_n$ if every $n$ vertices have a common predecessor. Write $D(T)$ for the vertices beating all members of $T$, and $m_r$ for the least size of $D(T)$ over sets of size $n-r$. Greedy halving gives $m_r\ge 2m_{r-1}$, and $m_1\ge n+1$ since otherwise one could append a player beating all the predecessors. Put $L=\ln 2$.

## Statement

Set
$$
 M=\lceil(L+K/\sqrt n)n^2 2^n\rceil,\qquad
 b=n-\lceil 4\log_2 n\rceil,\qquad K=10^4 .
$$
Choose either of two sequences on $2\le r\le b$.

* Take $g_r=r$.
* Start with $c_1=2$, put $c_{j+1}=c_j+\lfloor c_j^{1/4}\rfloor$, and let $g_r$ be the largest $c_j$ at most $r$ when $r<n-n^{3/4}$. Set $g_r=r$ for $r\ge n-n^{3/4}$.

Put $h_r=Lg_r+K\sqrt r$. For each choice and all sufficiently large $n$ there is an $S_n$ tournament of order $M$ with
$$
 m_0=1,\qquad m_1=n+1,\qquad
 m_r=n+1+\lceil n2^r h_r\rceil \quad(2\le r\le b).              \tag{1}
$$
**Every minimizer at levels $1$ through $b$ is unique and these minimizers are nested.** Write $P_r$ for them and $F_r=D(P_r)$. Then $m_r=(L+o(1))nr2^r$ uniformly as $r\to\infty$ in this interval. The global multiplicity bounds $m_r\ge M2^{r-n}r/n$ hold for $2\le r\le n$, and $m_r\ge M2^{r-n}(r/n)^2$ holds for every $0\le r\le n$. At every level $2\le r\le b$ the player of $P_{r-1}\setminus P_r$ uniquely maximizes the number of wins against $F_r$. With $O_y$ the players beaten by $y$, all other players have
$$
 |O_y\cap F_r|/m_r \le 1/2+3\cdot 2^{-r/4}.                    \tag{2}
$$

The two approximation errors in the main tests of the [higher powers note](powers.md) are both $1-o(1)$ on this chain, for all the choices specified below. Even the alternative using the product weights in that note has error $1-o(1)$ in the second example except at levels of vanishing total harmonic weight as the lower cutoff tends to infinity. The first example has a different behavior with the product weights. We give the exact asymptotics below.

These tournaments have the classical probabilistic order. Their construction does not address minimality. It tests methods that use common predecessor multiplicities without assuming minimality.

## The nested sets and the games

Use the numbers on the right of (1) for the desired sizes. Take a list $P_1=(p_1,\ldots,p_{n-1})$ and let $P_s$ denote its initial $n-s$ entries. Earlier entries beat later entries. Disjointly from $P_1$, take sets
$$
 F_1\subset F_2\subset\cdots\subset F_b,\qquad |F_s|=m_s .
$$
Write $G_s=F_s\setminus F_{s-1}$ for $2\le s\le b$, $N_s=|F_s\setminus F_1|$ and $N_1=0$. We have $|G_s|\ge N_s/2$ by $n 2^s(h_s-h_{s-1})\ge n2^s K/(2\sqrt{s})>2$ for $s\ge3$, which absorbs rounding. At $s=2$ this follows from $N_1=0$. The remaining set $Q$ has size $M-(n-1)-m_b=(1-O(n^{-4}))M$.

Every member of $F_1$ beats all of $P_1$. Each member of $G_s$ beats every player in $P_1$ except $p_{n-s+1}$, to whom it loses. Each member of $Q$ loses to a uniform single player of $P_b$ and beats all others in $P_1$. This gives $D(P_s)=F_s$ for all $1\le s\le b$. Every player outside $P_1\cup F_1$ loses to one uniform member of $F_1$ and beats the others. All these random choices are independent. Inside $F_1$ use any tournament of minimum indegree at least one, and orient all games on $Q\cup(F_b\setminus F_1)$ independently and fairly, also independently of the previous choices.

Every $n$-set containing $P_1$ has a common predecessor in $F_1$, and exactly one if its remaining target is outside $F_1$. This gives $m_0=1$ once $S_n$ has been checked.

## Tests missing some of the first $n-b$ positions

Let $T$ have size $n-r$ and not contain $P_b$. Each player of $Q\setminus T$ beats $T$ independently with probability
$$
  (1-u/|P_b|)(1-v/(n+1))\,2^{-(|T|-w-v)}
  \ \ge\ 2^{-|T|},
$$
where $u=|T\cap P_b|$, $w=|T\cap P_1|$, $v=|T\cap F_1|$. Indeed $1-i/k\ge 2^{-i}$ for $0\le i<k$, by successive ratios, and $u\le w$. Thus the number of such predecessors dominates a binomial variable of mean
$$
 \mu_r=(|Q|-n)2^{r-n}\ge 2^r(Ln^2+K n^{3/2}-1)
$$
for large $n$. We show that, simultaneously for $0\le r\le b$, this count exceeds the corresponding number in (1). There are at most $(n+1)M^n=\exp(Ln^2+O(n\ln n))$ tests.

For $r=0$, the probability of at most one success is at most $(1+2\mu_0)e^{-\mu_0}$. For $1\le r\le\log_2 n$ the desired size is $o(\mu_r)$ uniformly, so the binomial lower tail has probability at most $\exp(-(1-o(1))\mu_r)$, using the bound $\exp(-\mu+x+x\ln(\mu/x))$ at $x\le\mu$. For $r>\log_2 n$, since $h_r\le Lr+K\sqrt n$ and $n-r\ge4\log_2 n$, the gap is at least $2^{r-1}Ln(n-r)$. The quadratic Chernoff bound gives failure probability at most $\exp(-\Omega(2^r(n-r)^2))$. For $r\le n/2$ in this range the exponent has order at least $n^3$, and for $r>n/2$ it grows exponentially. All bounds pay for the union with room to spare.

We will also use the simultaneous estimate
$$
 |D(T)\cap Q|\ge(1-n^{-2})M2^{-|T|}\qquad
 (|T|\le n/2,\ P_b\not\subseteq T).                           \tag{3}
$$
It follows from the same binomial comparison since the mean is then at least $(|Q|-n)2^{-n/2}$ and the relative error allowed is at least $n^{-2}/2$. In particular (3) applies to all tests of rows in any $F_s$, including lists with repeats by dropping the repetitions.

## Tests containing an initial segment

For a test $T$ of size $n-r$ containing $P_b$, let $P_s$ be the longest segment in the chain that it contains. The cases $s=1$ and $T=P_s$ have been checked. Otherwise $2\le s\le b$, $d=s-r>0$ and $T=P_s\cup U$ for $|U|=d$, with $p_{n-s+1}\notin U$. Let $j=|U\cap P_1|$.

* When $j=0$, use as potential predecessors all of $F_s\setminus F_1$ outside $U$.
* When $j>0$, use just $G_s$ outside $U$. Every such row beats all $j$ additional entries of $P_1$ since the only position where it loses is missing.

These candidates pass independently with probability at least $2^{-(d-j)}$. This includes tests meeting $F_1$, by the same inequality $1-i/k\ge 2^{-i}$ for $i<k$. The independent games are distinct because all candidates lie outside $T$. Since $|G_s|\ge N_s/2$, the mean of the count is at least
$$
 (N_s-2d)2^{-d}\ge n2^r h_s-1=:\lambda .
$$
There are at most $M^d$ choices for $U$ at fixed $s,r$.

When $r=0$, the probability of no predecessor is at most $e^{-nh_s+1}$. Here $h_s\ge Ls+(K-1)\sqrt s$ since $0\le s-g_s\le s^{1/4}$. Thus $n(h_s-Ls)\gg s\ln n$ with the ratio tending uniformly to infinity. When $r=1$, the required threshold $n+1$ is at most $\lambda/100$ for large $n$ by the choice of $K$. The lower-tail probability is at most $e^{-0.9\lambda}$, again sufficient since $\lambda\ge 2nLs-1$.

For $r\ge2$ write $H=h_s-h_r$. We have $H\ge Kd/(2\sqrt s)$. Uniformly for $s>r\ge2$,
$$
 \lambda-m_r\ge n2^r H-n-3\ge0.99 n2^r H,
$$
since $2^r d/\sqrt{r+d}\ge4/\sqrt3$. The quadratic lower-tail exponent is therefore at least
$$
 0.49 n2^r H^2/h_s.                                             \tag{4}
$$
If $d<2r$, then $s<3r$ and $h_s\le(K+1)s$. Dividing (4) by $nd$ gives at least
$$
 \frac{0.49 K^2}{36(K+1)}\frac{2^r}{r^2}>2
$$
since $2^r/r^2\ge 8/9$ for integers $r\ge2$.

If $d\ge 2r$, then $s\ge3r$ and
$$
 H\ge Ld-Ls^{1/4}+K(\sqrt s-\sqrt r)
 \ge Ld+(K-2)d/(2\sqrt s).
$$
Indeed $Ls^{1/4}\le2(\sqrt s-\sqrt r)$ in this range. Using $h_s\le s(L+K/\sqrt s)$ we get
$$
 \frac{H^2}{h_s}\ge\frac{d^2}{s}
 \frac{(L+(K-2)/(2\sqrt s))^2}{L+K/\sqrt s}
 \ge 0.99L\frac{d^2}{s}.
$$
The last inequality follows by expanding the square and using $K-2\ge0.99K$. Thus (4) is at least $1.29Lnd$, since $d/s\ge2/3$ and $2^r\ge4$. Each bound pays for $M^d$ choices with exponential room. A union bound over the pairs $r,s$ completes the proof of (1), including uniqueness at every positive level through $b$.

For completeness, consider the global bound $m_r\ge M2^{r-n}r/n$. For $b<r<n$ use (3), since tests this short miss a position of $P_b$ and $1-n^{-2}\ge r/n$. For $2\le r\le b$ it suffices by (1) to verify
$$
 K\sqrt r\,(1-\sqrt{r/n})\ge L(r-g_r).
$$
For $r\le n/2$ this follows from $r-g_r\le r^{1/4}$. For $n/2<r<n-n^{3/4}$ the left side is at least $Kn^{1/4}/(2\sqrt2)$, and for larger $r$ the right side is zero. At $r=n$ the bound is equality. This proves the claimed linear bound over $2\le r\le n$. The quadratic version then follows throughout since $M2^{1-n}/n^2=2L+o(1)<n+1=m_1$ and the right side vanishes at $r=0$. This verifies in particular the multiplicity hypotheses used in the higher powers note.

## One exceptional player per level

For $2\le r\le b$ let $a_y=|O_y\cap F_r|/m_r$ and
$$
 \delta_r=1-2m_{r-1}/m_r,\qquad b_r=(1+\delta_r)/2 .
$$
The player $p_{n-r+1}$ has $a_y=b_r$ by construction. For every other player the extension of $P_r$ leaves strictly more than $m_{r-1}$ predecessors by uniqueness or repetition, so $a_y<b_r$. This uses the inequality $|O_y\cap F_r|\le m_r-|D(P_r\cup\{y\})|$, also valid for $y\in F_r$. Other players of $P_1$ beat at most $m_{r-1}$ members of $F_r$.

For every $y$ outside $P_1\cup F_1$, the games against $F_r\setminus(F_1\cup\{y\})$ are independent fair games. For $y\in F_1$, the corresponding wins are independent with probability $1/(n+1)$. The contribution from $F_1$ is at most $n+1$. Hoeffding's inequality with additive error $2^{-r/4}m_r$ and a union bound over $r$ and $y$ give (2) and also
$$
 |a_y-1/2|\le 3\cdot 2^{-r/4}\qquad(y\in Q).                     \tag{5}
$$
Indeed the exponents are at least $2m_r 2^{-r/2}\ge 2Kn 2^{r/2}\sqrt r$, and $(n+2)/m_r\le 2^{-r/4}$ for large $n$. We fix a realization with all the stated simultaneous properties.

## Consequences for product approximation

Let $r\to\infty$, $2\le r\le b$, $t=\lceil Ar\rceil\le n/2$ for fixed $A>0$. Use the definitions of the [higher powers note](powers.md) on $F=F_r$, writing $b_r$ for its parameter $b$. For the stratified test allow any product probes whose average law is uniform on $F$, and any subspace of the central band of dimension at most $2^t/t$. For the homogeneous test use $j=\lfloor t/2-\sqrt t\rfloor$ and any subspace of dimension at most $2^t/t^{3/2}$. Denote the two left sides in (1) and (3) of that note by $E_1,E_3$ and the alternative using $w_y/b_r^t$ instead of $e^{-L_y}$ in (1) by $E_w$. Then uniformly over all those choices,
$$
 E_1=1-O_A(r^{-1/2}),\qquad E_3=1-O_A(r^{-1/2}),\qquad
 E_w=(1+\delta_r)^{-t}(1+O_A(r^{-1/2})).                          \tag{6}
$$

To see this, restrict the sums in the two proofs to $Q$, retaining the denominator $M$. The only multiplicity needed is the number of winners in the sum for each list of $t$ probes, which is at least $(1-n^{-2})M2^{-t}$ by (3). By (5) use the cap $b'=1/2+3\cdot2^{-r/4}$ on $Q$. For the product version the dimension loss $\sqrt{d(b')^t}$ is $O_A(t^{-1/2})$, and $(2b')^t=1+O_A(r2^{-r/4})$. The same error bound follows for the version with $e^{-L_y}$ computed at $b'$. For the homogeneous version, $j\le(1-b')t$, so its restriction constant is one and its dimension denominator is $\gg_A 2^t/\sqrt t$ by Stirling. This proves the matching lower estimates for all three restricted sums at $b'$. All three are at most one there by the norm and weight bounds.

In the original stratified test $L_y(c)=\frac12\sum_i(a_{iy}-c)^2$. Changing the cap gives
$$
 L_y(b_r)-L_y(b')=t(b_r-b')(b'-a_y)+\tfrac12 t(b_r-b')^2.
$$
From (1), $\delta_r=O(r^{-3/4})$ for both sequences, since $g_r-g_{r-1}=O(r^{1/4})$. Thus the change on $Q$ is $O_A(r^{-1/2})$ by (5). The homogeneous vectors and their subspaces do not depend on the cap. This proves the first two estimates using nonnegativity off $Q$. For the product weights on $Q$ the change is exactly the factor $(b'/b_r)^t$. For the upper bound use $w_y\le a_y^t\le (b')^t$ for all but the one exceptional player by (2). That player's contribution is at most $1/M$, negligible even relative to $(1+\delta_r)^{-t}\ge2^{-n/2}$. This proves (6).

In the first sequence $\delta_r=r^{-1}+O(r^{-3/2})$, so $E_w=e^{-A}(1+O_A(r^{-1/2}))$. In the second sequence $\delta_r=O(r^{-3/2})$ away from the indices $c_j$ and the final segment $r\ge n-n^{3/4}$, so $E_w=1-O_A(r^{-1/2})$ there. The exceptional indices above $R$ have total harmonic weight $O(R^{-1/4})$, by counting $O(X^{3/4})$ in each dyadic interval $[X,2X)$ and adding $O(n^{-1/4})$ for the final segment. Hence even the stronger product error can stay near one throughout almost the entire range in this precise sense, with the growth of $m_r/2^r$ concentrated at the exceptional steps. In this second example the clipped logarithms in the higher powers test are then summable after weighting by $1/r$ with any fixed clipping level.

## Finite checks and scope

The [finite checks](chain.py) enumerate 143,158 tests on three small templates with shell sizes chosen only to satisfy the doubling rule. They count the allowed single-loss choices, verify the prefix identities and check the bounds on the candidate means, including the case with later prefix positions present. They also enclose $\ln 2$ and the square roots by rationals to test (4) and the associated inequalities on 1,016,294 pairs of levels across the two profiles. The [output](chain.txt) is supplementary. The templates are checks of the local counting rules and do not certify tournaments with $S_n$.

The examples realize these restrictions at order $(\ln2+o(1))n^2 2^n$. They give no lower bound for the minimum order and do not rule out using minimality or an order assumption to obtain a different conclusion. OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
