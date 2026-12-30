# Common predecessors after changing targets in Schütte tournaments

Tony Montero Canete · 30 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament on $M\ge n$ players has $S_n$ if every $n$ players have a common predecessor. For a list or set $T$ let $D(T)$ be the set of its common predecessors, and put $s(T)=|D(T)|$. Repetitions are permitted in intermediate lists. We establish an unrestricted statement about many tests in such a tournament. It strengthens the numerical cutoff for the [one-step argument](onecut.md) and its [extension with exclusions](avoidtargets.md). The order of growth of the minimum tournament remains open.

## Statement

Let $C=M/(n2^n)$, assume $C=O(n^{2/3})$, and let $K\ge1$ be any integer with $CK=o(n)$. Then at least
$$
                 \binom Mn \exp(-o(n^2))                              \tag{1}
$$
different $n$-sets $T$ have all the following properties. Put $s=s(T)$.

* We have $s\le (C-1/2+o(1))n$.
* Any list formed by changing at most $K$ entries of $T$, to arbitrary players and allowing repetitions, has at least $s-o(n)$ common predecessors.
* For **every** $J\subseteq T$ of size $1\le j\le K$,
$$
      2^{-j}s(T\setminus J)\ge s+\tfrac12(1-2^{-j})n-o(n).             \tag{2}
$$

In fact the estimates below give a strictly sharper bound for bounded $C$. The errors above are absolute after division by $n$, even when $C$ grows. For bounded $C$ one can take $K=o(n)$. For the full range of $C$ one can take $K=o(n^{1/3})$. With fixed positive error tolerance instead of $o(1)$ and fixed $K,C=O(1)$, the fraction in (1) can be increased to $\exp(-O(n))$. For the cutoff on $s$ alone, even in the stronger form (4) below with error $o(1)$, the fraction is at least $\exp(-O(n\ln(2C+1)))$.

**Prescribed losses.** Fix $0<\alpha<1/2$ and $0<c<\ln2-H(\alpha)$, where $H(u)=-u\ln u-(1-u)\ln(1-u)$. All these conclusions hold simultaneously with the following extra requirement, for any prescribed group $B$ of at most $e^{cn}$ players. Each player in $B$ must lose to at least $\alpha n$ members of $T$, including when the player belongs to $T$. In particular no member of $B$ can be a common predecessor even after arbitrary changes in $K$ positions. Over the class $C=O(n^{2/3})$ the supremum of possible universal exponents $c$ is exactly $\ln 2-H(\alpha)$. For the requirement on losses alone we include the endpoint and a polynomial factor below. For the simultaneous conclusions we leave the endpoint open.

For the original test each $y\in T$ has at least $s+n/2-o(n)$ opponents outside $T$ losing to $y$ and beating all other members of $T$. To see this, subtract $s$ from $s(T\setminus\{y\})$ and allow for $y$ itself.

## A sharper profile

Use natural logarithms and let $F(x)=x\ln x-(x-1)\ln(x-1)$ for $x\ge1$, with $F(1)=0$. Extend the function $G$ of the [individual-probability game](margins.md) to all $z\ge0$ by
$$
 G(z)=\min\{x\ge z+1:F(x)-F(x-z)\le\ln 2\}.
$$
Thus $G(z)=1+z$ when $F(1+z)\le\ln2$. Otherwise the defining inequality is an equality with $x>1+z$. Indeed
$$
 H_z(x)=F(x)-F(x-z)=\int_0^1\ln\frac{x-u}{x-z-u}\,du
$$
is strictly decreasing in $x$ when $z>0$, with an integrable endpoint at $x=z+1$. The function $G$ is increasing and
$$
 2z+1/2<G(z)\le 2z+1,\qquad
          |G(z)-G(w)|\le2|z-w|.                                      \tag{3}
$$
For the first inequality apply strict Jensen in $u$ at $x=G(z)$ if $z>0$. The upper bound follows by taking $x=2z+1$. To check the Lipschitz bound in the implicit branch put $x=G(z)$. The ratio $F'(x-z)/F'(x)$ is the average of $(x-u)/(x-z-u)$ with weights $1/(x-u)$. Both functions increase, so this is at least the unweighted average, which exceeds $\exp H_z(x)=2$ by strict Jensen. Implicit differentiation gives $0<G'(z)=F'(x-z)/(F'(x-z)-F'(x))<2$. The explicit branch has derivative one and the branches join continuously.

Write
$$
 A_j(z)=2^{-j}G^{\circ j}(z), \qquad A(z)=\lim_{j\to\infty} A_j(z).
$$
All these functions are nondecreasing and $1$-Lipschitz. By (3),
$$
 z+\tfrac12(1-2^{-j})<A_j(z)\le z+1-2^{-j}\quad(j\ge1),\qquad
 0\le A(z)-A_j(z)\le 2^{-j}.
$$
The stronger assertions for the same sets in (1) are
$$
      A(s/n)\le C+o(1),\qquad
      \frac{s(T\setminus J)}{n2^j}\ge A_j(s/n)-o(1).                   \tag{4}
$$
In particular $A(0)$ is the limiting constant from the counting recursion in the earlier note. The estimates and prescribed losses also work with sets $T$ of size $n-1$, replacing $C$ by $2C$ on the right of the first estimate in (4), and replacing the denominator count in (1) by $\binom M{n-1}$. In that case $s\ge n+1$.

## Running the counting inequality backwards

Starting with any list of length less than $n$, take its $m$ common predecessors. There are at least $n+1$ of them. Otherwise append a player beating all of them by $S_n$ and pad the resulting list, which contradicts $S_n$. Append a target minimizing the new number $m'$ of common predecessors. In particular $m'\le m/2$ by choosing a player of maximum outdegree among the current predecessors. Greedy halving up to length $n-1$ gives $C\ge(n+1)/(2n)$. Also
$$
             M\binom{m-m'}n\ge\binom mn.                               \tag{5}
$$
Every $n$-subset of these $m$ players is beaten by a target, each of which can beat at most $m-m'$ of them.

For $x=m/n$ and $z=m'/n$ we have $x\ge z+1$ and
$$
                  H_z(x)\le\ln 2 + O(\ln n/n).                         \tag{6}
$$
To see this uniformly even for exponential $m$, Stirling gives
$\ln\binom mn=nF(m/n)+O(\ln n)$ for every $m\ge n$. For $m>n$ the square-root correction in Stirling is a fixed constant times $\sqrt{m/(n(m-n))}$, between constant multiples of $n^{-1/2}$ and $1$. Apply this estimate twice in (5), using $\ln M\le n\ln 2+O(\ln n)$.

Consequently, for some absolute constant $c_*$ and all sufficiently large $n$,
$$
                    x\ge(1-\eta)G(z),\qquad \eta=c_*\ln n/n.              \tag{7}
$$
Only $x<G(z)$ needs proof. In this case $F(1+z)>\ln2$, so $z$ is bounded below by a positive constant. On the interval from $x$ to $G(z)$,
$-H_z'(v)\ge z/G(z)^2$, by differentiating the integral in the interior. Use $G(z)\le 2z+1$ and (6) to prove (7).

For $j$ successive appendings chosen by this greedy rule, write $x_0,\ldots,x_j$ for the successive counts divided by $n$. Apply (7) only in the last $h=\min(j,\lceil\log_2 n\rceil)$ steps. The other steps at least halve the count. We obtain
$$
               x_0/2^j\ge A_j(x_j)-
                     O\left((x_j+1)\frac{\ln^2 n}{n}\right).           \tag{8}
$$
Indeed, iterate $z\mapsto(1-\eta)G(z)$ backwards from $x_j$ for $h$ steps. At step $i$ the accumulated error relative to $G^{\circ i}(x_j)$ is at most twice the preceding error plus $\eta 2^i(x_j+1)$ by (3). Divide by $2^h$ and add $2^{-h}$ only when $h<j$. This proves (8). When $j$ is bounded, the same comparison using all $j$ steps has error $O_j((x_j+1)\ln n/n)$.

## Many initial lists

We work with $d=n$ or $n-1$, and write $C_d=M/(n2^d)$. First construct many lists of length $d$ for which $A(s/n)\le C_d+o(1)$. Put $h=\lceil\log_2 n\rceil$ and $l=d-h$. We choose exponentially large weights in the [counting argument](spread.md). We include it to control the number of lists.

Choose $\beta$ with $\alpha<\beta<1/2$ and $c+H(\beta)<\ln2$. Fix $\tau>0$ with $c+\tau+H(\beta)<\ln2$. Set
$$
     L=\exp((\ln2-c-\tau)n),\quad v_y=1+L\mathbf1_{y\in B},
     \quad V=\sum_y v_y,\quad \rho_y=v_y/V.
$$
Now $V/M=1+O(e^{-\tau n})$. For a distribution $p$ write $a_y$ for the mass beaten by $y$. By Brouwer choose a fixed point of the continuous map
$$
        p_y=\rho_y(2a_y)^l/Z,\qquad Z=\sum_y\rho_y(2a_y)^l .
$$
Indeed every list of $l$ targets has at least $(n+1)2^{n-1-l}$ common predecessors by halving until length $n-1$. Thus the expected sum of weights on the common predecessors of $l$ independent samples is $2^{-l}VZ\ge (n+1)2^{n-1-l}$ and $Z\gg1/C$ on the whole simplex. At the fixed point, with $D(p\Vert\rho)$ denoting relative entropy, Jensen gives
$$
 0\le D(p\Vert\rho)=l\sum_{y:p_y>0}p_y\ln(2a_y)-\ln Z
 \le l\ln(1-\sum_y p_y^2)-\ln Z\le-\ln Z
$$
by antisymmetry. Since $\rho(B)\le 2e^{-\tau n}$, binary data processing gives
$$
               p(B)=O_\tau(\ln(2C+1)/n).
$$
Consequently $D(p\Vert u)\le D(p\Vert\rho)+p(B)\ln(1+L)=O_\tau(\ln(2C+1))$, for $u$ uniform.

For $l$ independent samples of law $p$, the expected residual weight is $2^{-l}VZ$. Markov gives probability at least $1/(2^{-l}V+1)$ for weight at most $2^{-l}V+1$. The event that some $x\in B$ has at most $\beta l$ nonwins has exponentially small probability. Indeed
$$
        \sum_{x\in B} a_x^l=\frac{VZ p(B)}{(1+L)2^l}
                  \le \exp((c+\tau-\ln2+o(1))n).
$$
For $t=\beta/(1-\beta)\in(0,1)$, Markov applied to $t$ raised to the number of nonwins, followed by the triangle inequality for the $\ell^l$ norm, bounds the failure probability by
$$
 \begin{aligned}
 t^{-\beta l}\sum_{x\in B}\big((1-t)a_x+t\big)^l
   &\le t^{-\beta l}\left((1-t)\left(\sum_{x\in B}a_x^l\right)^{1/l}
                           +t |B|^{1/l}\right)^l\\
   &\le \exp((c+\tau-\ln2+H(\beta)+o(1))n).
 \end{aligned}
$$

For counting prefixes we need a slightly more precise comparison with the uniform law. When $r=p(B)\ge e^{-\tau n/2}$, binary data processing gives
$$
         D(p\Vert\rho)\ge r\ln(r/\rho(B))-r\ge \tfrac13 \tau n r
$$
for large $n$. In the complementary case $r\ln(1+L)$ is exponentially small. Thus
$$
 D(p\Vert u)\le O_\tau(-\ln Z+e^{-\tau n/3}).
$$
The event that the residual weight is at most $2^{-l}V+1$ and every player of $B$ has more than $\beta l$ nonwins has probability $P$ at least inverse polynomial and at least $1-Z-e^{-\Omega(n)}$ by Markov and the tail bound. Therefore $(1-Z)/P\le 1+o(1)$. If its probability under uniform sampling is $U$, binary data processing gives $P\ln(1/U)\le lD(p\Vert u)+P\ln(e/P)$. Using $-\ln Z\le(1-Z)(1+\ln(1/Z))$ we obtain $M^l\exp(-O_\tau(n\ln(2C+1)))$ prefixes. Each has unweighted count at most $2^{-l}V+1\le nC_d2^h+2$.

To count the possible extensions we relax the greedy rule. When the current count is $m$, draw a uniform $n$-subset of the common predecessors. Pick one player beating every member of that sample by any fixed rule. Denote the resulting law by $q$. Keep the players with $q(y)\ge1/(2M)$ and condition $q$ on this set, which has mass at least $1/2$. For any retained player, let $m'$ be the new count after appending that player. Then
$$
         \frac1{2M}\le q(y)\le\frac{\binom{m-m'}n}{\binom mn}
                          \le (1-m'/m)^n .
$$
Thus (6) and (7) still hold since we only replace $M$ by $2M$ in (5). Use these choices at each of the $h$ remaining steps. Each resulting list satisfies
$$
                A(s/n)\le C_d+o(1), \qquad s/n=O(C).
$$
Indeed (8) uses only (7) when $j=h$. First use $A_h(s/n)\ge s/n$ in (8) to obtain the second estimate, and then use $A-A_h\le2^{-h}$ and $C\ln^2 n/n=o(1)$ to get the first.

The conditional probability of an individual choice, multiplied by $M$, is at most
$$
 2M(1-m'/m)^n\le 2M2^{-n}\left(\frac m{2m'}\right)^n
$$
by $4v(1-v)\le1$ at $v=m'/m$. Multiply these bounds up to length $d-1$. The successive count ratios telescope. The initial count is at most $nC_d2^h+2$ and the penultimate count is at least $n+1$. The last step alone costs at most $M$. Consequently the probability of any given suffix is at most
$$
 M^{-h}(2M2^{-n})^{h-1}
         \left(\frac{nC_d2^h+2}{2^{h-1}(n+1)}\right)^n M
      \le M^{-h}\exp(O(n\ln(2C+1))).
$$
Taking the reciprocal and using the count of prefixes above, we obtain at least
$$
                     M^d\exp(-O(n\ln(2C+1)))                           \tag{9}
$$
ordered lists satisfying the cutoff in (4). The suffix can only increase the number of nonwins. We may discard all lists with at least $(\beta-\alpha)n/4$ repetitions, counting as repetitions the positions equal to an earlier one. Under uniform sampling their probability is at most $2^d(d/M)^{(\beta-\alpha)n/4}=\exp(-\Omega(n^2))$ by a union bound over the positions. Pad after removing duplicates to get $d$ distinct players. This only decreases the count. At most one remaining nonwin of each player is a tie. Hence every resulting set gives each player in $B$ at least $(\alpha+(\beta-\alpha)/2)n$ actual losses for large $n$. Any $d$-set accounts for at most $d^d$ lists. Since $d^d/d!=\exp(O(n))$, this proves the claimed fraction for the cutoff alone.

## A distance penalty for simultaneous changes

We give a quantitative statement. Choose any real $R$ with
$$
      1\le R\le(\beta-\alpha)n/4 .
$$
For each of the initial $d$-sets $T_0$ just obtained, take a $d$-set $T$ minimizing
$$
          s(T)+L_0\,\mathrm{dist}(T,T_0),\qquad
          L_0=(2C+1)n/R,\qquad \mathrm{dist}(T,T_0)=|T\setminus T_0|.
$$
The distance is half the size of the symmetric difference. Since $s(T_0)\le (2C+1)n$, we have $\mathrm{dist}(T,T_0)\le R$, the loss condition for $B$ is retained and $s(T)\le s(T_0)$. For every $d$-set $U$, the triangle inequality gives
$$
           s(U)\ge s(T)-L_0\,\mathrm{dist}(T,U).                        \tag{10}
$$
This bound also holds with $j$ in place of the distance for any list formed by changing $j$ entries of $T$. Pad the set of its distinct entries to a $d$-set, which shares at least $d-j$ players with $T$ and has no more common predecessors. Each resulting $T$ can come from at most $2^d M^{\lfloor R\rfloor}$ starting sets, by specifying the removed players and their replacements. Thus the fraction of $d$-sets with the cutoff, prescribed losses and (10) is at least
$$
                 \exp\big(-O_{\alpha,c}(n(\ln(2C+1)+R))\big).
$$
Take $R=\sqrt{CKn}$, so $R=o(n)$ and $L_0 K/n=o(1)$. This proves (1) and the assertion about changes. For fixed $K$ and bounded $C$ one may instead take $R$ a sufficiently large constant for any fixed tolerance, obtaining a fraction $\exp(-O(n))$.

For every $J$ in (2), greedily extend $T\setminus J$ by $j$ targets. The final count $nx_j$ is at least $s-L_0 j$ by (10). If $x_j>s/n+1$ then (4) follows by ordinary halving and $A_j(s/n)\le s/n+1$. Otherwise $x_j=O(C)$ and (8) and the Lipschitz estimate give
$$
       \frac{s(T\setminus J)}{n2^j}\ge
          A_j(s/n)-L_0 j/n-O\big((C+1)\ln^2 n/n\big).
$$
This proves the theorem, with the same choice of $R$ for a fixed tolerance if needed.

## The endpoint for losses alone

Let $I=\ln2-H(\alpha)$, where $0<\alpha<1/2$ is fixed. With $C=O(n^{2/3})$, for all sufficiently large $n$ and for every group $B$ of size
$$
          |B|\le c_\alpha\,n^{3/2}(4C)^{-(1-2\alpha)} e^{In}           \tag{11}
$$
there is an $n$-set $T$ giving every player of $B$ at least $\alpha n$ actual losses. Here $c_\alpha>0$ depends only on $\alpha$. This includes $|B|\le n^{5/6}e^{In}$ for large $n$, since $3/2-(2/3)(1-2\alpha)>5/6$. This assertion concerns only the losses. The threshold for sufficiently large $n$ may depend on $\alpha$ and on the bound for $C/n^{2/3}$.

We will choose the targets successively. With $r$ choices left, the next target must beat every opponent still needing $r$ losses. We control how many of these obligations can accumulate.

### Laws for compulsory opponents

Set $t=n-\lceil5\log_2 n\rceil$, $m=(n+1)2^{n-1-t}$ and $p=(m/(2M))^{1/t}$. For any set $F$ of $f\le n/4$ compulsory opponents, there is a law on players supported on $D(F)$ with each atom at most $2/m$ and win probability against each player at least
$$
                        p_f=\left(\frac{m}{2M}\right)^{1/(t-f)} .
$$
Indeed, for any law on opponents draw $t-f$ independent opponents and include $F$. They have at least $m$ common predecessors. If the win probabilities of the players in $D(F)$ against this law are listed in decreasing order, their $(t-f)$-th powers sum to at least $m$ by taking expectations. Thus the entry of rank $m/2$ is at least $p_f$. Take the uniform law on the first $m/2$ players and apply finite minimax over all such uniform laws. Also,
$$
 p=\tfrac12\left(\frac{n+1}{4Cn}\right)^{1/t}
     =\tfrac12-\frac{\ln(4C)}{2n}+O((\ln n)^2/n^2).
$$

### Adaptive choices

Let $k=\lceil\alpha n\rceil$ and let $W_x(j)$ count the first $j$ targets that beat $x$. With $r=n,n-1,\ldots,1$ choices remaining put
$$
           F_r=\{x\in B:W_x(n-r)\le k-r\},\qquad
           b_r=\left\lfloor n/(4(r+1)^2)\right\rfloor .
$$
If $|F_r|>b_r$, record a failure and use the law for the empty set at that step. Otherwise use the law for $F_r$. Continue the process in both cases. Without failures every player in $B$ has $W_x(n-r)\ge k-r$ throughout, by induction from $r=n$. Equality at any step forces the next target to beat that player. Thus all final counts are at least $k$. The probability of any repeated target is at most $n^2/m=o(1)$.

For each fixed $x$, conditional on any past, the win probability against $x$ is at least $p_{b_r}$. By using independent uniform random numbers at successive steps, the win count on every prefix stochastically dominates the sum of independent Bernoulli variables with these lower probabilities on that prefix. This comparison is needed separately for each $x$. Under this independent law the probability of any specific sequence of bits is at most a constant times its probability under independent trials of probability $p$. Indeed $p_{b_r}\le p$ and
$$
 0\le p-p_{b_r}
       =p\big(1-\exp((\ln p)b_r/(t-b_r))\big)=O(b_r/n).
$$
A zero bit increases the ratio by a factor at most $1+O(b_r/n)$, and $\sum_r b_r/n=O(1)$. Thus for a constant $L$,
$$
             \Pr(x\in F_r)\le L\,\Pr(\operatorname{Bin}(n-r,p)\le k-r).
$$

### Bounding all failures at once

For $r\le j\le k$ the ratio of the mass at $j-r$ for $\operatorname{Bin}(n-r,p)$ to the mass at $j$ for $\operatorname{Bin}(n,p)$ is
$$
                   p^{-r}\prod_{i=0}^{r-1}\frac{j-i}{n-i}
                   \le (k/(np))^r .
$$
Fix $2\alpha<\rho<1$. Summing gives
$$
       \Pr(\operatorname{Bin}(n-r,p)\le k-r)
               \le \rho^r\,\Pr(\operatorname{Bin}(n,p)\le k)
$$
for large $n$, including $r>k$ when the left side vanishes. By Stirling and a geometric sum of the point probabilities to the left of $k$,
$$
       \Pr(\operatorname{Bin}(n,p)\le k)
                  =O_\alpha\left(n^{-1/2} e^{-In}(4C)^{1-2\alpha}\right).
$$
Indeed for fair trials the mass at $k$ is $O_\alpha(n^{-1/2}e^{-In})$. Changing the probability multiplies it by $(2p)^k(2-2p)^{n-k}$ with logarithm $(1-2\alpha)\ln(4C)+o(1)$. The ratio of consecutive masses going left is at most $k(1-p)/((n-k+1)p)$, bounded away from one for large $n$.

Markov's inequality and $b_r+1\ge n/(4(r+1)^2)$ now bound the probability of any failure by
$$
       \sum_{r=1}^n\frac{\mathbb E|F_r|}{b_r+1}
              \le O_\alpha(c_\alpha)\sum_{r\ge1}(r+1)^2\rho^r.
$$
Choose $\rho=(1+2\alpha)/2$ and $c_\alpha$ sufficiently small to make this less than $1/2$. With positive probability there are no failures or repetitions. This proves (11).

## Sharp exponent for prescribed losses

Fix $0<\alpha<1/2$ and $c>\ln2-H(\alpha)$. For all sufficiently large $n$ there exists an $S_n$ tournament of order $O(n^{5/3}2^n)$ containing a group of at most $e^{cn}$ players such that **every** $n$-set gives at least one member of the group fewer than $\alpha n$ losses.

Take the construction of [Korsky, Theorem 1.1 and §3.2](https://hexagonmath.org/pdf/2612.10986v2#page=6), which has $S_n$ with probability tending to one for its stated parameters and a sufficiently large construction constant. Fix $\ln2-H(\alpha)<c'<\min(c,\ln2)$ and choose $\lfloor e^{c'n}\rfloor$ specified players of one auxiliary part $B_z$. For any fixed $n$-set $T$ use only members of this group outside $T$. Their games against $T$ are independent between members. For one member there is one trial per occupied main group, shared across all targets in that main group, and one trial per auxiliary target. These trials are independent, with each win probability at least $1/2-o(1)$ uniformly, since the outside-block win probability is $1-2^{-1+32/p}$ with $p\to\infty$.

Suppose there are $m$ trials, with positive integer multiplicities summing to $n$. For fair trials take $k=\max(0,\lfloor\alpha m\rfloor-1)$. Given exactly $k$ lost trials the expected number of actual losses is $kn/m$. For $k>0$, Markov therefore gives probability at least $1-k/(\alpha m)$ for fewer than $\alpha n$ losses. The conditional probability is therefore at least $1/m$, including when $k=0$. Thus the fair probability is at least
$$
          \frac{\binom mk}{m2^m}
              \ge \exp\big(-m(\ln2-H(\alpha))-O_\alpha(\ln(n+1))\big).
$$
Couple the actual trials to independent trials at the common lower win probability. Compared with fair trials, the latter assign every outcome at least $\exp(-o(n))$ times its fair probability, uniformly for $m\le n$. Fewer losses are favoured by increasing the win probabilities. Each member therefore succeeds with probability at least $\exp(-n(\ln2-H(\alpha))-o(n))$. The probability that none succeeds for this $T$ is at most $\exp(-\exp(\Omega(n)))$, summable over $M^n$ possible lists. This and $S_n$ hold simultaneously with positive probability, proving the assertion.

## Excluding winners and targets for the cutoff

Suppose $C\le C_0$ for a fixed constant $C_0$, and fix $\delta>0$. There is $c=c(C_0,\delta)>0$ such that for every $B,Y$ with $|B|\le cM$ and $|Y|\le e^{cn}$ at least $\binom Mn\exp(-O_{C_0,\delta}(n))$ different $n$-sets $T$ satisfy
$$
       D(T)\cap B=\varnothing,\qquad T\cap Y=\varnothing,\qquad
                           A(s(T)/n)\le C+\delta .
$$
Here we only require the cutoff. Consequently one can choose $\exp(\Omega_{C_0,\delta}(n))$ such tests with pairwise disjoint $T\cup D(T)$ by forbidding previous unions on both sides. To retain any initial exclusions too, prove the result with a constant twice the advertised one. The earlier unions each cost at most $(1+C_0+\delta)n$ players and fit in the reserved space for a sufficiently small exponential rate.

Fix an integer $h\ge1$ with $2^{-h}<\delta/4$ and let $l=n-h$. For a small constant $\gamma>0$ we need prefixes avoiding $Y$ with common predecessor set $R$ satisfying
$$
              |R|\le 2^h(C+\delta/4)n,\qquad |R\cap B|\le \gamma n .
$$
Use weights $v_y=1+L\mathbf1_{y\in B}$ for a fixed $L>2^h(C_0+\delta/4)/\gamma$. The [prefix argument with exclusions](avoidtargets.md#a-sample-avoiding-a-small-set-of-targets) works with length $l$ and these bounded weights. We give details. Write $V=\sum_y v_y$, $\rho_y=v_y/V$ and choose a fixed point of $p_y=\rho_y(2a_y)^l/Z$, where $Z=\sum_y\rho_y(2a_y)^l$. As before,
$$
                  1\ge Z\ge \frac{1}{2C(1+cL)},\qquad
                        D(p\Vert\rho)\le-\ln Z .
$$
Assume $c<\ln(2)/4$ and $cL\le1$. With $r=p(Y)$ and $b=\rho(Y)$, we have $b\le(1+L)e^{cn}/M$, so binary data processing gives $r=O_{C_0}(1/n)$ for large $n$. If $r\ge n^{-2}$, conditioning $l\ln(2a_y)=\ln Z+\ln(p_y/\rho_y)$ on $Y$ under $p$ and using Jensen gives
$$
               v:=\mathbb E_p[2a_y\mid Y]\ge(Zr/b)^{1/l}
                                     \ge 2e^{-c-o(1)} .
$$
The same estimate on the complement, together with $\mathbb E_p2a_y\le1$, implies
$$
 \ln\frac{Z}{(1-r)^l}
 \le l\ln\left(1-\frac{r(v-1)}{1-r}\right)+\ln\frac{1-b}{1-r}-l\ln(1-r)
 \le\frac{lr(2-v)+r}{1-r}=O_{C_0}(c)+o(1).
$$
If $r<n^{-2}$ the bound follows from $Z\le1$. For $l$ independent samples of law $p$, the conditional expected sum of weights in $R$ given that the list avoids $Y$ is therefore at most
$$
        2^{-l}V Z/(1-r)^l \le 2^h Cn(1+cL)e^{O_{C_0}(c)+o(1)} .
$$
Choose $c$ small enough that this is at most $2^h(C+\delta/8)n$. The conditioning event has probability bounded away from zero. Markov gives both requested bounds with probability bounded away from zero, and $D(p\Vert u)\le D(p\Vert\rho)+\ln(1+L)=O_{C_0,L}(1)$. Project to this event to obtain $M^l\exp(-O_{C_0,\delta,L}(n))$ prefixes.

As in the proof of [simultaneous exclusions](avoidtargets.md), select $P\subseteq Y$ with $|P|\le cn/\ln2+1$ such that no player of $Y$ beats all of $P$. It suffices to keep choosing a maximum-outdegree player among those still beating all prior choices in $Y$. At each of the $h$ steps choose a target beating $P$ and also a random uniform sample of $t=n-|P|$ distinct current predecessors. In the last step require it also to beat $R\cap B$, reducing $t$ by $|R\cap B|$. The union has at most $n$ entries, even if some overlap. Thus such targets exist, all outside $Y$. At each step take a target minimizing the new count among those possible for at least one sample. Then (5) holds with $t$ in place of the lower index $n$ in both binomial coefficients. Indeed every sample has at least one eligible target.

Put $a=t/n\ge 1-\gamma-c/\ln2-1/n$. With $x=m/n$ and $z=m'/n$, the Stirling argument gives $x/a\ge z/a+1$ and
$$
             H_{z/a}(x/a)\le \frac{\ln2+O(\ln n/n)}a.
$$
The proof of (7) now gives
$$
         x\ge a(1-O(\gamma+c+\ln n/n))G(z/a)
                      \ge (1-O(\gamma+c+\ln n/n))G(z).
$$
All counts divided by $n$ are bounded in terms of $h,C_0,\delta$. Iterate this last inequality over $h$ steps as in (8) to obtain
$$
              A_h(s/n)\le C+\delta/4+O_{h,C_0,\delta}(\gamma+c)+o(1).
$$
Choose $\gamma$ sufficiently small, then $L$ as above and $c$ sufficiently small. The bound $A-A_h\le2^{-h}$ proves the desired cutoff. All common predecessors still belong to $R$, and the final target eliminates $R\cap B$. Pad outside $Y$ after removing any duplicates. The count of prefixes divided by $n^n$ suffices for the claimed number of sets because $h$ is fixed.

## Summing over a growing group of changed positions

For $I\subseteq T$ let $N_I$ be the number of players whose positions of nonwins against $T$ are exactly $I$, counting a tie as a nonwin. Put $N_i=\sum_{|I|=i}N_I$ so that $N_0=s$. Summing (4) over all $J$ of size $j$ yields
$$
          2^{-j}\sum_{i=0}^j \binom ji\frac{N_i}{\binom di}
                    \ge nA_j(s/n)-o(n)\qquad(1\le j\le K).             \tag{12}
$$
Indeed each $I$ occurs in $\binom{d-i}{j-i}$ of the sets $J$. This provides constraints even for $j\to\infty$.

The constraints (4) on the deletion counts, including their pointwise form before summing, do not by themselves force $C$ to diverge. For example take $d=n$, set $s=n$ and give every nonempty $I$ exactly $3n$ players. The total is $M=3n2^n-2n$, and for each $J$ the normalized deletion count divided by $n$ is $3-2^{1-j}$. This is at least $2$ for every $j\ge1$, whereas $A_j(1)\le 2-2^{-j}$. These are scalar data for a single list. They do not model simultaneous replacement lists or the orientation constraints of a tournament.

## Finite checks

Run `python3 stability.py` with Python 3.10 or later for the [program](stability.py) and compare the [output](stability.txt). All finite checks illustrate the argument. They include 21,420 exact comparisons of binomial tails. The program also enumerates choices meeting all compulsory requests for two opponents at a time, checking the deterministic invariant without the probabilistic cap on those requests. On Paley tournaments of orders 7 and 19 we test the finite counting inequalities and (10) with three distance penalties. For the weighted fair trials we check the conditional bound for 2,713 integer partitions and five choices of the loss threshold. The last lines use floating-point bisection to illustrate the inverse cutoffs for one, eight and fourteen steps. For example, at $C=1$ the cutoff on $s/n$ changes from about $0.70618$ in one step to about $0.41271$ after fourteen. These decimals are not used in the proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
