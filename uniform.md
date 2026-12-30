# Uniform lower bounds for the number of players with few losses

Tony Montero Canete · 30 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order $M\ge n$ has $S_n$ if every $n$ players have a common predecessor. For an $n$-set $T$ write $N_k(T)$ for the number of players **outside** $T$ who lose to at most $k$ members of $T$.

**Theorem.** For every fixed $0<\alpha_0<1/2$ and all sufficiently large $n$ there is a tournament of order $M=\Theta_{\alpha_0}(n^{5/3}2^n)$ such that simultaneously for every $n$-set $T$ and every integer $0\le k\le\alpha_0 n$,
$$
            N_k(T)\ \ge\ c_{\alpha_0}\,M\,2^{-n}\sum_{j=0}^k\binom nj .
$$
Here and below the positive constants may depend on $\alpha_0$. Thus at the order achieved by [Korsky](https://hexagonmath.org/pdf/2612.10986v2#page=1), a constant fraction of the fair independent expectation can be retained uniformly. Taking $k=0$ gives $S_n$. The asymptotic minimum order for $S_n$ remains open.

**Consequence for prescribed losses.** For fixed $0<\alpha<1/2$ and $I=\ln 2-H(\alpha)$, with $H$ binary entropy in nats, a group of
$$
                       O_\alpha(n^{5/2} e^{In})
$$
players can be enough that every $n$-set gives at least one group member fewer than $\alpha n$ losses. This replaces the exponential slack in the [earlier counterexamples](stability.md#sharp-exponent-for-prescribed-losses) by a polynomial factor. Take $\alpha_0=\alpha$, $k=\lceil\alpha n\rceil-1$. The theorem and Stirling give $N_k(T)/M\ge c n^{-1/2}e^{-In}$. Take $\lceil L n^{5/2}e^{In}\rceil$ independent uniform samples with replacement. For a fixed $T$ the miss probability is at most $\exp(-cLn^2)$, summable over $M^n$ sets with $L$ sufficiently large. Discard duplicates. The [universal guarantee](stability.md#the-endpoint-for-losses-alone) for losses alone goes up to $c_\alpha n^{3/2}(4C)^{-(1-2\alpha)}e^{In}$ for $S_n$ tournaments with $C=M/(n2^n)=O(n^{2/3})$. The polynomial factors remain different.

## A matching bound in every tournament

For any tournament on $M\ge n$ vertices and any fixed integer $0\le k\le n$, some $n$-set $T$ satisfies
$$
             N_k(T)\le M2^{-n}\sum_{j=0}^k\binom nj .
$$
Thus the theorem attains the largest possible order of the minimum over $T$ simultaneously for the indicated $k$. The set in this upper bound can depend on $k$.

To prove this, build a set of distinct targets successively. With $r$ choices left put $P_r(i)=\Pr(\operatorname{Bin}(r,1/2)\le k-i)$ and give each remaining player with $i$ losses to the targets so far potential $P_r(i)$. For the next choice let
$$
       w_y=P_{r-1}(i_y)-P_{r-1}(i_y+1)\ge0
$$
for each remaining player $y$ with loss count $i_y$. When choosing $x$, a different remaining player $y$ changes potential by $w_y/2$ if it beats $x$ and by $-w_y/2$ otherwise, by the binomial recursion. Multiply the sum of these changes by $w_x$ and sum over choices $x$. Each pair cancels. Some choice has nonpositive total change among the other players, also true when every weight vanishes. Removing the chosen player's own potential can only help. The total starts at the proposed bound and ends at $N_k(T)$.

## Construction and estimates used

We give the changes to [Korsky, §§2–4](https://hexagonmath.org/pdf/2612.10986v2#page=3). To control the contribution of a single group we shall use the distribution of weights in a translate of a binary code. For small $k$ we use the records in his Lemma 2.1 to control the number of different tests. Write
$$
      \eta_0=1-2\alpha_0,\qquad
      g=C_0\lceil n^{1/3}\rceil,\quad p=g^2,\quad Q=g^3.
$$
Here $C_0$ is a sufficiently large even integer, at least $32$. Choose an integer $D\ge10$ and a sufficiently large fixed $K$, in that order. For $0\le x\le g$ put
$$
       s_x=\min(n,D(x+1)p),\quad d_x=n-s_x,\quad
       N_x=\left\lceil Kp\,2^{s_x-g-\eta_0 x}\right\rceil .
$$

Here is the model in detail. Use $g$ blocks of $p$ sites each. Site $i$ has a map $U_i$ from $g$ local bits to the $p$-dimensional summand of its block $z(i)$ in $W=\bigoplus_z\mathbb F_2^p$. There is a map $D_z:W\to\mathbb F_2^{n+g}$ for each block, and at each site a domain $H_{i,d}$ of dimension $d$ in the first $d+g$ coordinates $V_d$ for every $0\le d\le n$. All maps here are linear over $\mathbb F_2$. At each level $x$, site $i$ and local label $\ell\in\mathbb F_2^g$, use $N_x$ distinct groups of players. Each group consists of all $u\in H_{i,d_x}$. Denote this main population by $A$. For group $j$ use $i_j,z_j,\ell_j,x_j$ for its site, block, local label and level, and set $w_j=U_{i_j}\ell_j$.

Take the maps and domains supplied by Korsky's Lemma 2.2. For a list of at most $n$ main targets define its local rank $\lambda$ as the sum over sites of the ranks of the local labels there. Use the map
$$
        A_z u=(u\cdot D_z w_j)_{(j,y)\text{ in the list}} .
$$
If the list has at most $p/2$ entries in each block and $\lambda\ge d+3p/2$, at least $3Q/4$ sites $i$ have $A_{z(i)}$ injective on $H_{i,d}$. Increasing the constant from 32 to $C_0$ preserves the proof of that lemma. Its inequalities use $Q\ge 2^{15}n$, $p^2=Qg$, and $\log Q=o(g)$, which still hold.

For distinct groups $j,l$ a player $(j,u)$ beats $(l,v)$ precisely when
$$
           u\cdot D_{z_j}w_l+v\cdot D_{z_l}w_j=c_{jl}.
$$
Use a fair bit per unordered group pair with $c_{lj}=1-c_{jl}$. Games within groups are arbitrary. There are also $2^n$ players in each of $E,B_1,\ldots,B_g$, and $B=\bigcup_z B_z$. Auxiliary games are as in Korsky's §3.2.

* Inside $B$ and inside $E$ use fair games. A $B$ player wins against an $E$ player with probability $2^{-1+1/4}$.
* Each $B_z$ player has one game per main group. It wins with probability $2^{-1+1/g}$ in its own block. Outside that block the main group wins with probability $2^{-1+32/p}$.
* Each player $v\in E$ uses a uniform linear form $f_{v,i}$ on the $g$ local bits at each site. It beats a whole main group $j$ when $f_{v,i_j}(\ell_j)=0$ or when its extra coin for that group succeeds. The probability of that coin is $2^{\rho_{x_j}}-1$ with $\rho_y=y/(4g)$.

All choices in the games are independent except for the sharing indicated. The total population is $\Theta_{\alpha_0}(K Qp\,2^n)$ by summing the geometric series and using $N_x\to\infty$ uniformly.

## Tests

Fix $T,k$ and put $L=\binom nk$. It suffices to obtain at least $c K Qp L$ players, since consecutive binomial coefficients going left from $k$ have ratio at most $\alpha_0/(1-\alpha_0)<1$. Write $a,b,e$ for the numbers of targets in $A,B,E$. Let $h$ be $a$ minus the number of occupied main groups, and $m_z$ the number of occupied groups in block $z$. Take
$$
                      x=\lfloor b/p\rfloor,\qquad q=(x+1)p .
$$
All expectations for auxiliary candidates are unconditional. If any one part $E$ or $B_z$ has mean at least $n^4L$ players outside $T$ with at most $k$ losses, Chernoff gives at least $n^4 L/2$ except with probability $\exp(-\Omega(n^4 L))$. Indeed the trials are independent for those players. This error is summable over the tests. For the other tests we use only the deterministic upper bounds on these means. We do not condition on the realized counts.

Put $m=a-h$, $b_z=|T\cap B_z|$, $\alpha=k/n$, $\eta=1-2\alpha$, $I_\alpha=1-H(\alpha)/\ln2$ and $H(0)=0$. Take $C_0$ large enough that
$$
      64/C_0^3\le\delta,\qquad
      \delta=\min\{I_{\alpha_0}/32,\eta_0^2/512,\eta_0/8\}>0.
$$

## Counts in the block reserves

Suppose one of $h>g/16$, $e>g/16$, $\max_z m_z>p/2$ holds. Take a block $z$ maximizing $m_z$. Each player in $B_z\setminus T$ has probability at least
$$
    (n+1)^{-O(1)}
       2^{-nI_\alpha+h I_\alpha+\eta^2e/16+\eta m_z/(2g)-64n/p}
$$
of losing at most $k$ games. Indeed consider four classes of trials. There are $m_z$ occupied groups at home, $m-m_z$ outside, $b$ targets in $B$ and $e$ in $E$. Count each trial with the multiplicity of the corresponding targets. In the last class decrease the probability of a win to $(1+\eta/8)/2$ by coupling. We obtain a lower bound for the probability of at most $k$ losses.

In a nonempty class with $l$ trials of total multiplicity $w$, ask for exactly $j=\max(0,\lfloor\alpha l\rfloor-1)$ lost trials. Given this number the expected lost weight is $jw/l$. For $j>0$ this is at most $\alpha w-1$, so Markov gives conditional probability at least $1/n$ of lost weight at most $\alpha w$. For $j=0$ the weight is zero. The fair probability of that trial count is at least $(n+1)^{-O(1)}2^{-l I_\alpha}$ by the binomial entropy bounds. Changing $\alpha l$ by at most two costs $O(\ln(n+1))$ in $l H(\alpha)$, including at the endpoints by integrating the logarithmic derivative.

With win probability $(1+t)/2$ for $0\le t\le\eta/2$, the log likelihood ratio in base two at this count is at least
$$
        l[(1-\alpha)\log_2(1+t)+\alpha\log_2(1-t)]
                     \ge l\eta t/(2\ln2)
$$
by integrating $(\eta-u)/(1-u^2)$ from zero to $t$. At home $t=2^{1/g}-1\ge(\ln2)/g$ is at most $\eta/2$ for large $n$. In the last class $t=\eta/8$. The outside games each cost at most $64/p$ bits by [Korsky's inequality (4)](https://hexagonmath.org/pdf/2612.10986v2#page=5), which states $2-2^r\ge2^{-2r}$ for $0\le r\le1/4$. The $B$ games are fair. Multiplying the four estimates proves the bound, using $m+b+e=n-h$.

Since $64n/p\le\delta g$, the exponent is at least $-nI_\alpha+\delta g$. With $2^n-n$ or more candidates and $L\le2^{n(1-I_\alpha)}$, this gives a mean above $n^4L$. Thus for the rest of the proof we may take
$$
                 h,e\le g/16,\qquad \max_z m_z\le p/2 .
$$

## A mean estimate in $A$

Suppose $h,e\le g/16$. Expose only the forms $f_{v,i}$, retaining a uniform surjectivity conclusion from the proof of Korsky's Lemma 4.1. For every $0\le l\le g/16$, every linear $F:W\to\mathbb F_2^l$ and every $Y\subset E$ of size at most $g/16$, at least $7Q/8$ sites $i$ satisfy
$$
 \ell\mapsto(f_{v,i}(\ell))_{v\in Y}
 \quad\text{maps }\ker(FU_i)\text{ onto }\mathbb F_2^Y.
 \tag{1}
$$
Indeed at one site the probability of failure is at most $2^{|Y|+l-g}\le2^{-7g/8}$. Independence across sites gives probability at most $2^{Q-7Qg/64}$ for at least $Q/8$ failures. There are at most $(g+1)^2 2^{g(Q+n)/16}$ choices of $l,F,Y$, so (1) holds with probability $1-o(1)$.

For the given set let $F$ record the $a-m$ linear differences between target evaluations within each occupied group. Its entries are $w\mapsto(y+y_0)\cdot D_{z_j}w$ for the other targets $(j,y)$ in each occupied group with first target $(j,y_0)$. Let $Y=T\cap E$. Use any set of at least $Q/2$ sites satisfying (1) for this $F,Y$ as well as $b_{z(i)}\le8b/g$. These two tests alone retain at least $3Q/4$ sites. Additional restrictions on the sites must be fixed before exposing the coins. At each chosen site test every unoccupied group at level $x$. Let $Z$ count the players in these groups with exactly $k$ losses. Uniformly in the set, $k$ and the exposed forms,
$$
 \mathbb E[Z\mid(f_{v,i})]\ \ge\ c KQp\,\binom nk\,2^{18\eta x}
 \tag{2}
$$
for a constant $c>0$ independent of $K$ and all sufficiently large $n$ depending on $\alpha_0$ and the fixed parameters. Neither the rank of the target matrix nor the distribution of the occupied groups among blocks enters this estimate.

### Averaging over the local label

Fix one chosen site $i$ in block $z$ and one $u\in H_{i,d_x}$. For each local label $\ell$ take the law of the losses of $(r,u)$ in any unoccupied group $r$ with this label at the site and level. The law is the same for every such $r$. Average these laws over uniform $\ell\in\mathbb F_2^g$.

Let $\mathcal D$ contain all entries from groups in $A$ with at least two targets and all entries in $E$. Write $s=|\mathcal D|\le2h+e=O(g)$. Under the averaged law the following two parts of $\mathcal D$ are independent.

* The loss vector of its $A$ entries is uniform on a binary linear subspace $C$. Indeed each occupied group has a fresh fair comparison bit. Its first loss bit absorbs the fixed $u$ term and the evaluation at the first target. Conditional on $\ell$, these first bits are independent and fair, so they are independent of $\ell$. The remaining bits in a group equal the first bit plus the corresponding coordinate of $FU_i\ell$. This describes a linear image of uniform bits.
* Each target in $E$ gives a loss of probability $\pi=2^{-1+\rho_x}$. These trials are independent of each other and of the preceding vector, since (1) makes the form values independent and uniform conditional on $FU_i\ell$, and the extra coins are fresh.

The other $n-s$ entries give independent trials independent of $\mathcal D$. The singleton $A$ entries use fair bits. The loss probability in $B_z$ is $2^{-1+1/g}$ and that in $B\setminus B_z$ is $1-2^{-1+32/p}$.

### The singleton trials

Given $j$ losses on $\mathcal D$, restrict to $0\le j\le\min(s,\sqrt k)$. Compare the law of the other losses with fair independent bits conditioned to have $k-j$ ones. Under this conditional fair law every position has marginal $t=(k-j)/(n-s)=\alpha+O(g/n)$. For the likelihood ratio $R$ of the actual unconditioned law to the fair one, $\log_2(2-2^r)=-r+O(r^2)$ gives
$$
\begin{aligned}
 \mathbb E_{\rm fair}[\log_2 R\mid k-j]
 &= (1-2t)\left(\frac{32(b-b_z)}{p}
                         -\frac{b_z}g\right)
     + O\left(\frac b{p^2}+\frac{b_z}{g^2}\right)\\
 &\ge 20\eta b/p.
\end{aligned}
$$
Indeed $b_z\le8b/g$ and $g^2=p$, so the bracket is at least $(24-256/g)b/p$. The error is $O(b/(pg))$ and $\eta\ge\eta_0>0$. Jensen's inequality now bounds the probability of $k-j$ losses on these entries below by
$$
        2^{20\eta b/p}\, 2^{-(n-s)}\binom{n-s}{k-j}.
$$
Writing $(v)_r=v(v-1)\cdots(v-r+1)$, we have uniformly
$$
 \frac{2^{-(n-s)}\binom{n-s}{k-j}}{2^{-n}\binom nk}
 =2^s\frac{(k)_j(n-k)_{s-j}}{(n)_s}
 \ge c_1(1-\eta)^j(1+\eta)^{s-j}.
 \tag{3}
$$
Here $c_1>0$ is absolute for sufficiently large $n$ and $0^0=1$. Indeed $(n-k)_{s-j}/(n-k)^{s-j}=1+O(s^2/n)$, while $(k)_j/k^j\ge e^{-1}$ for $k\ge1$ since $j\le\sqrt k$ and $\ln(1-u)\ge-2u$ for $0\le u\le1/2$. For $k=0$ the only index considered is $j=0$.

### Averaging the correction in (3)

For loss bits $X_i$ on $\mathcal D$ the product in (3) is $\prod_i(1+\eta(-1)^{X_i})$. On the $A$ entries its expectation is
$$
           \sum_{w\in C^\perp}\eta^{|w|}\ge1
$$
by expansion and character orthogonality. Each target in $E$ contributes $1-\eta(2^{\rho_x}-1)$. For $0\le r\le1/4$,
$$
 \log_2(1-\eta(2^r-1))\ge\eta\log_2(2-2^r)\ge-2\eta r
$$
by concavity and Korsky's inequality (4). The $E$ contribution is at least $2^{-2\eta e\rho_x}\ge 2^{-\eta x/32}$.

Restricting this expectation to $j\le\sqrt k$ retains a fraction $1-o(1)$ uniformly in $k$. For $k=0$ the product vanishes for $j>0$. Otherwise put $v=k/(n-k)$. Reweight the joint law of the loss bits on $\mathcal D$ by the product in (3), equivalently by $v^j$, normalizing to total mass one. The two parts remain independent. For $r=s-e$ the weight enumerator $P(v)=\sum_{c\in C}v^{|c|}$ satisfies
$$
 P(v)=|C|\left(\frac{1+v}2\right)^r
        \sum_{w\in C^\perp}\left(\frac{1-v}{1+v}\right)^{|w|}.
$$
This follows from the same expansion with $\eta=(1-v)/(1+v)$. The sum is nonincreasing on $[0,1]$, so the mean number of losses in the first part after reweighting is $vP'(v)/P(v)\le rv/(1+v)$. Each $E$ bit has reweighted mean $\pi v/(1-\pi+\pi v)\le2v$. Hence the reweighted probability of $j>\sqrt k$ is at most $2sv/\sqrt k=O(g/\sqrt n)=o(1)$ by Markov's inequality.

Consequently, for the fixed $u$, the averaged probability of exactly $k$ losses is at least a constant times
$$
             2^{-n}\binom nk\,2^{20\eta b/p-\eta x/32}.
$$
There are at least $N_x/2$ unoccupied groups for every label. Summing over the $2^g$ labels, $2^{d_x}$ choices of $u$ and at least $Q/2$ sites proves (2), using $s_x+d_x=n$, $b/p\ge x$ and $\eta\ge\eta_0$. Conditional on the forms, different unoccupied candidate groups use disjoint coins, so the summands of $Z$ indexed by groups are independent. The estimate (2) itself makes no claim about their maximum size.

## Comparing balls in translates of a binary code

Write $|u|$ for Hamming weight and let $P_v(k)$ be the fraction of $v+C$ of weight at most $k$. Suppose $C\le\mathbb F_2^a$ is a direct product on disjoint coordinate blocks of length at most $p$, with $a\le n$. For all integers $0\le k\le n$ and $n\ge 1$,
$$
       P_v(k)\le 2^{p+1}(n+1)^8 P_0(k)                         \tag{4}
$$
for every translate. This is immediate at $k=0$ since $C$ contains the zero word.

Let $Z_v(t)$ be the average of $t^{|u|}$ on $v+C$. Expanding the factors $t^{u_j}=(1+t)/2+(-1)^{u_j}(1-t)/2$ and averaging characters gives, for $0<t\le1$,
$$
 Z_v(t)=\left(\frac{1+t}{2}\right)^a
         \sum_{w\in C^\perp}(-1)^{v\cdot w}
              \left(\frac{1-t}{1+t}\right)^{|w|}
        \le Z_0(t).
$$
If uniform weight on $C$ has mean at most $k$, then $P_0(k)\ge1/(k+1)$ by Markov. Otherwise for $k>0$ tilt the uniform law on $C$ by the factor $t^{|u|}/Z_0(t)$, choosing $t\in(0,1)$ so the mean weight is exactly $k$. This exists by continuity since the mean tends to zero as $t$ tends to zero.

Under the tilted law the weight $X$ is a sum of independent block weights. Set
$$
     R=\min\left\{p,\left\lfloor
        \frac{p\ln 2+5\ln(n+1)}{\ln(1/t)}
                      \right\rfloor\right\}.
$$
Then $t^R\ge2^{-p}(n+1)^{-5}$. If $R<p$, each block has probability at most $2^p t^{R+1}\le(n+1)^{-5}$ of weight above $R$, as there are at most $2^p$ words in the block and its all-zero word has unnormalized mass one. For $R=p$ this event is impossible.

For two independent copies, $\Pr(X_1\le k\le X_2)\ge(n+1)^{-2}$ by Markov applied to $X_1$ and $n-X_2$, using integrality. Requiring in addition that all block weights in both words are at most $R$ leaves probability at least $(n+1)^{-2}-2n(n+1)^{-5}\ge1/(2(n+1)^2)$. Replace the blocks of the first word by those of the second, one at a time in a fixed order. On this event some intermediate weight, including the endpoints, lies in $[k-R,k]$ since a step changes the weight by at most $R$. Each intermediate word has the tilted law before conditioning, so a union bound over at most $n+1$ words gives $\Pr(k-R\le X\le k)\ge1/(2(n+1)^3)$. Undoing the tilt,
$$
 P_0(k)\ge \frac{t^{R-k} Z_0(t)}{2(n+1)^3}
       \ge \frac{t^R P_v(k)}{2(n+1)^3},
$$
where $P_v(k)\le t^{-k}Z_v(t)$. This proves (4).

## Bounding the contribution of one main group

Fix an $n$-set $T$ with $h,e\le g/16$ and $\max_z m_z\le p/2$. Let $x=\lfloor b/p\rfloor$, $q=(x+1)p$, $s=\min\{D q,n\}$ and $d=n-s$, with our choice $D\ge10$. For $0\le k\le\lfloor n/2\rfloor$ write $L=\binom nk$. Let $\mu_E$ be the unconditional expected number of vertices of $E\setminus T$ with at most $k$ losses to $T$. If $\mu_E\le n^4 L$, then at least $3Q/4$ sites have the following property. Every unoccupied group of dimension $d$ there contributes at most
$$
           L\begin{cases}
            2^{-p}, & d>0,\quad\lambda<d+3p/2,\\
            (n+1)\exp(-ks/n), & \text{otherwise}
           \end{cases}                                                \tag{5}
$$
such vertices, for every outcome of the games. In the second case the contribution for exactly $k$ losses is also at most $L$ by injectivity. In particular, given any fixed $m_0>0$ both bounds are at most $Ln^{-m_0}$ when $k\ge (m_0+2)n\ln(n)/p$ and $n$ is sufficiently large, since $s\ge p$.

Form the binary code $C$ on all $a$ targets in $A$ by taking the evaluation of arbitrary linear forms $f_i$ on their local labels, independently at each site. This includes repeated coordinates for targets in a common group. It has dimension $\lambda$ and is a product over the blocks $z$ with each length at most $m_z+h\le p$. For any vertex in $E\setminus T$, before the extra coins its losses against $A$ have the uniform law on $C$. Those coins can only remove losses. Requiring wins over all targets in $B\cup E$ costs at most a factor $2^{3b/2+e}$ by Korsky's (4). Since $|E|=2^n$,
$$
            \mu_E\ge 2^{n-1-3b/2-e} P_0(k).                        \tag{6}
$$

For an unoccupied main group at site $i$ in block $z$, let $r$ be the rank of $A_z$ on $H_{i,d}$. The losses to the $a$ main targets, for a uniform vertex of this group and fixed coins, are uniform on a translate of the image $C_i=A_zH_{i,d}$. This follows from Korsky's (3). The image lies in $C$ since each row evaluates the linear form $\ell\mapsto u\cdot D_z U_{i_j}\ell$ at the site $i_j$ of target $(j,y)$. Ignoring losses to auxiliary targets, the group's contribution is bounded by
$$
                      2^d\,2^{\lambda-r}\max_v P_v(k),              \tag{7}
$$
as a translate of $C_i$ occupies a fraction $2^{r-\lambda}$ of the corresponding translate of $C$.

Suppose first $d>0$ and $\lambda<d+3p/2$. Take $d'=\max\{0,\lambda-3p/2\}$. If $d'>0$, apply Korsky's Lemma 2.2 at dimension $d'$ after keeping one entry per occupied group, preserving $\lambda$ and the kernels. The reduced list has at most $p/2$ entries per block. At least $3Q/4$ sites have rank $d'$ on $H_{i,d'}\subseteq V_{d'}\subseteq V_d$. Since $H_{i,d}$ has codimension $g$ in $V_d$, the rank on it is at least $d'-g$. Thus $\lambda-r\le 3p/2+g$ at those sites. For $d'=0$ this inequality holds everywhere. By (4), (6) and (7) the group's contribution is at most
$$
        n^4 L (n+1)^8
             2^{-Dq+2+3b/2+e+5p/2+g}.
$$
Since $b<q$, $q\ge p$, $e+g=o(p)$ and $\log n=o(p)$, this is at most $L2^{-p}$ for large $n$.

If $\lambda\ge d+3p/2$, the same lemma at dimension $d$, again retaining one entry per occupied group, gives $r=d$ at at least $3Q/4$ sites. For $d=0$ this rank equality holds everywhere. Projecting the losses to $d$ independent rows is bijective on the group. With $t=k/(n-k)$ the contribution is therefore at most
$$
      \sum_{j=0}^{\min(k,d)}\binom dj
         \le t^{-k}(1+t)^d
         \le(n+1)L(1-k/n)^s,
$$
where $k=0$ follows by continuity. The last inequality uses that $k$ is a mode of $\operatorname{Bin}(n,k/n)$ and hence has probability at least $1/(n+1)$. This proves (5).

## Concentration and records

Condition only on the forms, assumed to have the simultaneous surjectivity property. In the mean estimate use all sites satisfying its two tests and the rank requirement in the preceding section. There are at least $Q/2$ of them. Use a fixed rule for the rank requirement, namely include all sites injective at the dimension required by that section (all sites if the dimension is zero). Let $Z$ be the sum of the numbers with exactly $k$ losses over the unoccupied level-$x$ groups tested there. The group contributions are independent. If the bound per group is $U$, a multiplicative Chernoff bound applied to the contributions divided by $U$ gives
$$
          \Pr(Z<\mu/2)\le\exp(-\mu/(8U)),\qquad
          \mu=\mathbb E[Z\mid(f_{v,i})]\ge c K Qp L\,2^{18\eta_0 x}.
$$

If $k\ge 6n\ln(n)/p$, the per-group bounds give $U\le L n^{-4}$ for large $n$. Summing over the at most $(n+1)M^n$ tests costs $o(1)$. For the other $k$,
$$
                        \log_2 L=O(n\ln^2 n/p)=o(p).
$$
Here small auxiliary means imply both
$$
                a-\lambda\le q,\qquad
                \sum_{j\text{ occupied}}\rho_{x_j}\le q .
$$
Indeed, a vertex of $E$ outside $T$ beats all the targets in $A$ whenever its forms vanish on their local labels. This costs a factor $2^\lambda$. Alternatively, after exposing its extra coins, it suffices to vanish at the occupied groups not covered by a successful coin. If $v$ coins succeed among the occupied groups the latter probability is at least $2^{-(a-h)+v}$. Taking the expectation of $2^v$ gives $2^{\sum_j \rho_{x_j}}$. Including the auxiliary games gives a lower bound for $\mu_E$ of
$$
            2^{-1-b/2}\max\{2^{a-\lambda},\,2^{h+\sum_j \rho_{x_j}}\}.
$$
If either displayed restriction fails this exceeds $n^4L$, since $q\ge p$ and $b<q$.

Consequently, when $d=d_x>0$ the rank requirement is injectivity at $d$ itself, since $\lambda\ge n-b-e-q\ge d+3p/2$. This gives injectivity for every tested group also when $d=0$. Each vector of $n$ losses occurs at most once in such a group, so $U=L$ works. We now show that for each $x$ only $2^{O(nq)}$ different events need to be considered, with constant independent of $K$ when $n$ is sufficiently large relative to it.

Record $k$, the auxiliary targets and the ordered main target groups. The auxiliaries cost $O(n(b+e))$ bits since the order has logarithm $O(n)$. Naming a group at level $y$ takes at most $s_y+O(\log n)$ bits. The sum of those leading costs, counting each occupied group once, is at most
$$
        Dp\left(n+\sum_{j\text{ occupied}}x_j\right)
                    \le Dp(n+4gq)=O(nq).
$$
An index in the list of distinct groups suffices at repeated positions. Also record the difference map $F$, at cost $hQ=O(nq)$. This fixes the tested groups since the forms are exposed. It fixes the auxiliary losses of each such group as functions of the remaining coins.

The remaining information is needed to count main losses. For each tested block $z$ let $A_z$ be the map on $V_d$ already specified by the list of groups. Write $T_z$ for the map from its $p$ label coordinates to the $a$ main positions, with entry $y\cdot D_{z_j}w$ at target $(j,y)$ for input $w$ in that block. For a tested group of label $w=U_i\ell$ the main loss vector is
$$
                       A_z u + c + T_z w,\qquad u\in H_{i,d},
$$
where $c$ is its list of comparison bits. We need the whole set of possible vectors for every $c$. As in Korsky's Lemma 2.1, pick the first tested site in the block and a canonical complement of the image of its domain. Write $T_z=T_0+A_z X$ by projecting onto this complement and the image and lifting through that site. Record $T_0$ in $p(a-d)$ bits and $XU_i$ modulo $H_{i,d}$ at each tested site in $g^2$ bits per site. This determines all the affine images above, since $u+Xw$ runs over the specified coset. By injectivity it determines every count. The cost over all blocks is at most $g(p(a-d)+p^2)=O(nq)$.

Thus tests with the same record have the same $Z$ as a function of the remaining randomness. The probability of failure for the common lower threshold $cKQp L\,2^{18\eta_0 x}/2$ is at most $\exp(-cKQp\,2^{18\eta_0 x}/8)$ per record. Since $2^{18\eta_0 x}\ge c'(1+x)$ for a positive constant $c'$ and $Q\ge n$, summing over the records and levels costs $o(1)$ for sufficiently large fixed $K$. Adding the unconditional errors from the auxiliary trials and the forms proves the theorem.

## Reproducible checks

Run `make uniform` for the [program](uniform.py) and the [expected output](uniform.txt). The program checks the potential over all 1,024 labelled tournaments of order five, 47,872 weight identities for binary subspaces and their translates, 80,000 comparisons of ball sizes for products of three short codes and 3,840 loss histograms obtained from the records. The translated ball is strictly larger than the central one in 3,829 comparisons, so simply removing the factor in (4) would fail. These finite checks are independent of the asymptotic proof.

See also the [minimum over tournaments and target sets](planted.md). There we construct tournaments of this same order with one exceptional set having exponentially fewer players with few losses.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
